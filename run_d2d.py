"""Simulate a causal loop diagram (CLD) with Diagrams-to-Dynamics (D2D), in six runs.

    .venv/bin/python run_d2d.py                        every run, on data/cld_dataset.xlsx
    .venv/bin/python run_d2d.py A C                    only runs A and C
    .venv/bin/python run_d2d.py PATH/TO/DATASET.xlsx   every run, on another dataset

D2D (Uleman et al., 2026) turns a CLD into a system dynamics model without data on how strong its connections
are: it draws each strength at random, many times, and looks at what holds across the draws. This script
  1. reads the CLD from the dataset (its form: README.md),
  2. lets the authors' package `systemdynamics` draw the strengths and run the simulations,
  3. checks each run,
  4. answers one question per run (RUNS, at the end of this file) and saves each answer in results/.

The package does step 2. Everything else here is our own code. Page numbers refer to the article:
Uleman, J. F., et al. (2026). Diagrams-to-Dynamics (D2D): Exploring causal loop diagram leverage points
under uncertainty. BMC Medicine, 24, 443. https://doi.org/10.1186/s12916-026-04971-0
"""
import contextlib
import hashlib
import io
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from funcs.cld import Extract  # the authors' package: reads a CLD from an Excel file
from funcs.d2d import D2D      # the authors' package: samples the strengths and simulates
from scipy.linalg import expm
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
DATASET = HERE / "data" / "cld_dataset.xlsx"
RESULTS = HERE / "results"

# --- Settings -------------------------------------------------------------------------------------
YEARS = 24                  # the timeframe, 2026 to 2050
STEP = 3                    # the base time unit, in years: one year can be an exception, three show the trend
STEPS = YEARS // STEP       # the timeframe in time steps
STRENGTH_STOCK = 2 / STEPS  # the strongest connection into a Stock, per time step. The article's heuristic: the
#                             change expected in the outcome over the timeframe, here 2 standard deviations
#                             (SD), divided by the number of time units (p. 6)
STRENGTH_AUX = 0.3          # the strongest connection into an Auxiliary. The article suggests 0.3 to 0.5 and
#                             uses 0.3 in its own example (p. 6)
SAMPLES = 200               # how many times all strengths are drawn
SEED = 2026                 # fixes the random draws, so a run can be repeated exactly
TOO_LARGE, TOO_SMALL = 10, 0.5  # an outcome that moves more, or never as much, points to unsuitable strengths (p. 6)

# Run B, robustness: what run A is repeated with
OTHER_TYPES = {"Farmers' perceived urgency to adapt": "Stock",     # the two elements whose type is a judgement
               "Farmers' perceived norm to adapt": "Auxiliary"}    # call (p. 3); skipped where a dataset lacks them
OTHER_STOCK, OTHER_AUX = 4 / STEPS, 0.5  # the upper end of what the article suggests (p. 6)
MORE_SAMPLES, OTHER_SEED = 1000, 2027
# Run D, stronger maxima: the two maxima it runs over, from the standard ones upwards
STOCK_RANGE = [2 / STEPS, 4 / STEPS, 6 / STEPS, 8 / STEPS, 12 / STEPS]
AUX_RANGE = [0.3, 0.5, 0.7, 0.9]
A_TENTH = 0.1               # from this change in a lever's effect on, a loop counts as mattering
# Run E, pairs: the element each lever is also raised with
THREAT = "Summer drought and heat"


# --- 1. The dataset -------------------------------------------------------------------------------
class CLD:
    """The dataset's sheets as tables, and what the runs share: a run made once is kept for the next."""

    def __init__(self, path):
        if not path.exists():
            sys.exit(f"No dataset at {path}.")
        sheets = pd.read_excel(path, sheet_name=None)
        table = lambda name, columns: sheets.get(name, pd.DataFrame(columns=columns)).fillna("")
        self.elements = table("Elements", [])
        self.connections = table("Connections", [])
        self.loops = table("Loops", ["Loop", "Name", "Type", "Closing connection from", "Closing connection to", "Path"])
        self.interactions = table("Interaction terms", ["From 1", "From 2", "Sign", "To"])
        self.actors = table("Actors", ["Actor", "Lever"])
        if "Side effect" not in self.elements:
            self.elements["Side effect"] = "no"
        self.check()
        self.graph = as_graph(self.elements, self.connections)
        marked = lambda column: list(self.elements.loc[self.elements[column] == "yes", "Element"])
        self.outcomes, self.side_effects, self.levers = marked("Outcome"), marked("Side effect"), marked("Lever")
        self.checksum, self.commit = version(path)
        self.kept = {}

    def check(self):
        """Stop with a message where the dataset cannot be used."""
        elements, connections = self.elements, self.connections
        errors = []
        names = set(elements["Element"])
        pairs = set(zip(connections["From"], connections["To"]))
        if len(names) < len(elements):
            errors.append("two elements share a name")
        errors += [f"{name}: unknown type {kind!r}" for name, kind in zip(elements["Element"], elements["Type"])
                   if kind not in ("Constant", "Stock", "Auxiliary")]
        errors += [f"a connection names {end!r}, which is no element" for side in ("From", "To")
                   for end in connections[side] if end not in names]
        errors += [f"unknown sign {sign!r}" for sign in [*connections["Sign"], *self.interactions["Sign"]]
                   if sign not in ("+", "-")]
        if not (elements["Outcome"] == "yes").any():
            errors.append("no element is marked as an outcome")
        errors += [f"loop {loop}: no connection {a} → {b}" for loop, a, b in
                   zip(self.loops["Loop"], self.loops["Closing connection from"], self.loops["Closing connection to"])
                   if (a, b) not in pairs]
        errors += [f"interaction term into {to}: no connection {a} → {to}" for one, two, to in
                   zip(self.interactions["From 1"], self.interactions["From 2"], self.interactions["To"])
                   for a in (one, two) if (a, to) not in pairs]
        errors += [f"actor {actor}: {lever!r} is no element" for actor, lever in
                   zip(self.actors["Actor"], self.actors["Lever"]) if lever not in names]
        if errors:
            sys.exit("The dataset has errors:\n  " + "\n  ".join(errors))
        stop_on_loop_without_stock(elements, connections)

    def base(self):
        """Run A's simulation, which runs C, D and F build on."""
        if "base" not in self.kept:
            self.kept["base"] = simulate(self)
        return self.kept["base"]


def stop_on_loop_without_stock(elements, connections):
    """An Auxiliary takes its value at once from its causes, so a loop of Auxiliaries alone would be circular;
    every loop needs a Stock (p. 3). The package tests loops of up to five elements, so we test all of them."""
    auxiliaries = as_graph(elements, connections).subgraph(elements.loc[elements["Type"] == "Auxiliary", "Element"])
    if not nx.is_directed_acyclic_graph(auxiliaries):
        loop = " -> ".join(a for a, _ in nx.find_cycle(auxiliaries))
        sys.exit(f"This loop holds no Stock: {loop}")


def as_graph(elements, connections):
    """The CLD as a directed graph."""
    graph = nx.DiGraph(zip(connections["From"], connections["To"]))
    graph.add_nodes_from(elements["Element"])
    return graph


def version(path):
    """(the dataset's checksum, the code's commit): with the two, a result can be traced to what made it."""
    checksum = hashlib.sha256(path.read_bytes()).hexdigest()[:12]
    git = ["git", "-C", str(HERE)]
    try:
        commit = subprocess.check_output([*git, "rev-parse", "--short", "HEAD"], text=True, stderr=subprocess.DEVNULL).strip()
        changed = subprocess.run([*git, "diff", "--quiet", "HEAD"]).returncode
    except (OSError, subprocess.CalledProcessError):
        return checksum, "unknown"  # downloaded without git
    return checksum, commit + (" with changes" if changed else "")


# --- 2. The simulations ---------------------------------------------------------------------------
class Simulation:
    """One call of the package: the model it built, the strengths it drew, and every element's value in 2050.

    ends[sample, raised, element] is the element's value in 2050, in SD, in the simulation where `raised` went up
    by one SD. `raised` names what went up: one element, or two joined by " + ".
    """

    def __init__(self, settings, d2d, raised):
        self.settings, self.d2d, self.raised = settings, d2d, raised
        self.variables = list(settings.variables)
        self.at = {name: i for i, name in enumerate(self.variables)}
        self.ends = np.array([[run.iloc[-1][self.variables].to_numpy(float) for run in runs]
                              for runs in d2d.df_sol_per_sample])
        self.peaks = np.array([[run[self.variables].abs().max().to_numpy(float) for run in runs]
                               for runs in d2d.df_sol_per_sample])  # the furthest each element got from its start
        # W[sample, to, from]: the strength drawn for each connection
        self.W = np.zeros((settings.N, len(self.at), len(self.at)))
        for target, sources in d2d.param_samples[d2d.intervention_variables[0]].items():
            for source, values in sources.items():
                if source != "Intercept":
                    self.W[:, self.at[target], self.at[source]] = values
        self.groups = [[self.at[v] for v in group]
                       for group in (settings.stocks, settings.auxiliaries, settings.constants)]

    def effects(self, element):
        """A table of the element's value in 2050: a row per sample, a column per thing raised."""
        return pd.DataFrame(self.ends[:, :, self.at[element]], columns=self.raised)


def simulate(cld, types=None, stock=STRENGTH_STOCK, aux=STRENGTH_AUX, samples=SAMPLES, seed=SEED,
             interactions=False, together=None):
    """Let the package draw the strengths and simulate; returns a Simulation.

    types         {element: type} to replace an element's type (run B)
    interactions  whether the dataset's interaction terms are in the model (run E)
    together      what is raised: a list of one or two elements each. Left out, every element in turn.

    The package reads an Excel file in the layout of a Kumu export, with the outcomes marked "VOI", variable
    of interest. We write the dataset in that layout to a temporary file and hand it over.
    """
    elements = cld.elements.copy()
    for name, kind in (types or {}).items():
        elements.loc[elements["Element"] == name, "Type"] = kind
    stop_on_loop_without_stock(elements, cld.connections)
    sheets = {
        "Elements": pd.DataFrame({
            "Label": elements["Element"], "Type": elements["Type"].str.lower(),
            "Tags": 1,  # every element is raised in turn, by one SD
            "Description": ["VOI" if outcome == "yes" else None for outcome in elements["Outcome"]]}),
        "Connections": cld.connections[["From", "Sign", "To"]].rename(columns={"Sign": "Type"})}
    if interactions:
        sheets["Interaction terms"] = cld.interactions.rename(
            columns={"From 1": "From1", "From 2": "From2", "Sign": "Type"})[["From1", "From2", "Type", "To"]]
    with tempfile.TemporaryDirectory() as folder, contextlib.redirect_stdout(io.StringIO()), \
            contextlib.redirect_stderr(io.StringIO()):  # the package prints its progress; our checks say what matters
        file = Path(folder) / "cld.xlsx"
        with pd.ExcelWriter(file) as writer:
            for name, sheet in sheets.items():
                sheet.to_excel(writer, sheet_name=name, index=False)
        settings = Extract(str(file)).extract_settings()
        settings.N, settings.t_end, settings.seed, settings.time_unit = samples, STEPS, seed, f"time steps of {STEP} years"
        settings.parameter_value_stocks, settings.parameter_value_aux = stock, aux
        d2d = D2D(settings)
        if together:
            # The package raises one element at a time, or two at half strength each. To raise two at full strength
            # we hand it the list ourselves, in its own form: per element its kind (0 a Stock's start, 1 a Constant,
            # 2 a steady push on an Auxiliary), its place and the size of the raise. It takes at most two at once.
            assert max(map(len, together)) <= 2, "the package raises at most two elements at once"
            kind = {v: k for k, group in enumerate((settings.stocks, settings.constants, settings.auxiliaries)) for v in group}
            d2d.intervention_variables = [" + ".join(group) for group in together]
            d2d.intervention_specs = [[{"type": kind[v], "idx": d2d.var_to_idx[v], "val": 1.0} for v in group]
                                      for group in together]
        d2d.run_simulations()
    return Simulation(settings, d2d, list(d2d.intervention_variables))


# --- 3. The exact solution, and the checks -------------------------------------------------------
def exact(W, groups, steps=STEPS):
    """One sample's state in 2050 for each element raised, solved exactly: ends[raised, element].

    The package solves the model step by step. Without interaction terms the model is linear, so it also has an
    exact solution, and the two must agree. With W the sampled strengths, S the Stocks, A the Auxiliaries and K
    the Constants:
        A      = W_AS S + W_AA A + W_AK K + push    (at every moment)
        dS/dt  = W_SS S + W_SA A + W_SK K
    Solving the first line for A and filling it in leaves dS/dt = M S + drift, which a matrix exponential solves:
    S(t) = e^(Mt) S(0) + (the integral of e^(Ms) from 0 to t) drift. Runs C and D use this solution, as it lets us
    cut a connection or scale the strengths while every other draw stays the same.
    """
    S, A, K = groups
    n = len(W)
    solve_aux = np.linalg.inv(np.eye(len(A)) - W[np.ix_(A, A)])
    M = W[np.ix_(S, S)] + W[np.ix_(S, A)] @ solve_aux @ W[np.ix_(A, S)]
    # one exponential gives both e^(Mt), top left, and the integral, top right
    block = np.zeros((2 * len(S), 2 * len(S)))
    block[:len(S), :len(S)], block[:len(S), len(S):] = M, np.eye(len(S))
    block = expm(block * steps)
    growth, integral = block[:len(S), :len(S)], block[:len(S), len(S):]

    raised = np.eye(n)  # a row per element raised by one SD: a Stock at its start, a Constant throughout, an
    start, constants = raised[:, S], raised[:, K]            # Auxiliary as a steady push
    push = raised[:, A] + constants @ W[np.ix_(A, K)].T
    drift = push @ solve_aux.T @ W[np.ix_(S, A)].T + constants @ W[np.ix_(S, K)].T
    stocks = start @ growth.T + drift @ integral.T
    ends = np.zeros((n, n))
    ends[:, S], ends[:, K] = stocks, constants
    ends[:, A] = (stocks @ W[np.ix_(A, S)].T + push) @ solve_aux.T
    return ends


def check(cld, sim, label="", linear=True, graph=None):
    """Print a simulation's checks; return whether its results may be saved."""
    graph = graph or cld.graph
    ok = True
    print(f"  Checks{label}:")
    if linear:
        # a. The package's answer against the exact solution, in three samples
        gap = 0
        for sample in range(3):
            own = exact(sim.W[sample], sim.groups)
            gap = max(gap, np.max(np.abs(sim.ends[sample] - own) / np.maximum(1, np.abs(own))))
        print(f"    package against the exact solution: largest difference {gap:.1e}")
        ok &= bool(gap < 0.01)
    for outcome in cld.outcomes:
        table = sim.effects(outcome).drop(columns=outcome, errors="ignore")
        # b. Raising something moves the outcome exactly when the CLD has a path from it to the outcome
        finite = bool(np.isfinite(table.values).all())
        wrong = sum((table[v].abs().max() > 1e-6) != any(nx.has_path(graph, one, outcome) for one in v.split(" + "))
                    for v in table)
        # c. Enough samples: both halves give the same ranking
        half = len(table) // 2
        stable = spearmanr(table[:half].abs().median(), table[half:].abs().median())[0]
        # d. Suitable strengths: the outcome stays within the article's limits
        peaks = sim.peaks[:, [i for i, v in enumerate(sim.raised) if v != outcome], sim.at[outcome]]
        print(f"    {outcome}: every value finite {finite}; moved without a path, or the reverse: {wrong}; "
              f"two halves of the samples rank alike: {stable:.2f}; runs past {TOO_LARGE} SD: "
              f"{(peaks > TOO_LARGE).mean():.1%}; past {TOO_SMALL} SD at least once: {bool((peaks > TOO_SMALL).any())}")
        ok &= finite and wrong == 0
    return ok


def size(table):
    """What an element is ranked by: the median size of its effect across the samples."""
    return table.abs().median()


# --- 4. The runs ----------------------------------------------------------------------------------
def route(cld, start, end, fewest="Auxiliaries"):
    """(Auxiliaries, Stocks) on the shortest route from start to end: the elements after start, end included.

    Of equally short routes it takes the one with the fewest Auxiliaries. The standard maxima let an Auxiliary
    pass on at most 0.3 of a change, while a Stock gains up to 2/8 a time step for 8 time steps, so that is the route
    that passes on most. With fewest="Stocks" it takes the other one, to show what the choice does.
    """
    kind = dict(zip(cld.elements["Element"], cld.elements["Type"]))
    try:
        routes = list(nx.all_shortest_paths(cld.graph, start, end))
    except nx.NetworkXNoPath:
        return "", ""
    counts = [(sum(kind[e] == "Auxiliary" for e in r[1:]), sum(kind[e] == "Stock" for e in r[1:])) for r in routes]
    return min(counts) if fewest == "Auxiliaries" else min(counts, key=lambda count: (count[1], count[0]))


def explained_by_route(sizes, counts):
    """How far the two counts on a lever's route explain how far the levers move one outcome: `sizes` holds each
    lever's median size, `counts` its (Auxiliaries, Stocks).

    Each element on the route multiplies the effect, so the logarithm of the effect falls by a fixed step per
    element. We fit a straight line: log(median size) = a × Auxiliaries + b × Stocks + c. The share explained is
    1 - (what the line leaves unexplained ÷ the differences between the levers), known as R².
    """
    y = np.log(np.array(sizes, float))
    X = np.column_stack([np.array(counts, float), np.ones(len(y))])
    a, b, c = np.linalg.lstsq(X, y, rcond=None)[0]
    unexplained = ((y - X @ [a, b, c]) ** 2).sum()
    differences = ((y - y.mean()) ** 2).sum()
    return {"levers": len(y), "share of the differences between levers the two counts explain": 1 - unexplained / differences,
            "one more Auxiliary multiplies the effect by": np.exp(a), "one more Stock multiplies the effect by": np.exp(b)}


def run_a(cld):
    """Every element raised in turn; a row per outcome or side effect and element. A second table says, per
    outcome, how far the levers' effects follow from the Auxiliaries and Stocks on each lever's route."""
    sim = cld.base()
    if not check(cld, sim):
        return None
    lever = dict(zip(cld.elements["Element"], cld.elements["Lever"]))
    rows = []
    for measured in cld.outcomes + cld.side_effects:
        table = sim.effects(measured).drop(columns=measured)
        steps = nx.shortest_path_length(cld.graph, target=measured)
        for rank, name in enumerate(size(table).sort_values(ascending=False).index, 1):
            auxiliaries, stocks = route(cld, name, measured)
            rows.append({"measured": measured, "as": "outcome" if measured in cld.outcomes else "side effect",
                         "rank": rank, "element": name, "lever": lever[name],
                         "median size": table[name].abs().median(),  # what the rank goes by
                         "median effect": table[name].median(),
                         "5%": table[name].quantile(0.05), "95%": table[name].quantile(0.95),
                         "share of draws in which it raises it": (table[name] > 0).mean(),
                         # each connection on the way multiplies the effect by a strength well below one, so a
                         # lever further away tends to rank lower: to be read beside the rank
                         "connections to it": steps.get(name, ""),
                         "Auxiliaries on its route": auxiliaries, "Stocks on its route": stocks})
    result = pd.DataFrame(rows)
    fits = []
    for outcome in cld.outcomes:
        rows = result[(result["measured"] == outcome) & (result["lever"] == "yes")]
        print(f"\n  {outcome}: the levers, by how far each moves it (SD)")
        print(rows.drop(columns=["measured", "as", "lever"]).round(3).to_string(index=False))
        reached = rows[(rows["connections to it"] != "") & (rows["median size"] > 0)]
        if len(reached) > 3:  # the line has three numbers to fit, so it needs more levers than that
            for fewest in ("Auxiliaries", "Stocks"):  # the first is the route the table above shows
                counts = [route(cld, name, outcome, fewest) for name in reached["element"]]
                fit = explained_by_route(reached["median size"], counts)
                fits.append({"outcome": outcome, "of equally short routes, the one with the fewest": fewest, **fit})
                print(f"\n  Of equally short routes the one with the fewest {fewest}: the Auxiliaries and Stocks on a "
                      f"lever's route explain {fit['share of the differences between levers the two counts explain']:.0%} "
                      f"of the differences between the {fit['levers']} levers' effects on it. One more Auxiliary multiplies "
                      f"a lever's effect by {fit['one more Auxiliary multiplies the effect by']:.2f}, one more Stock by "
                      f"{fit['one more Stock multiplies the effect by']:.2f}.")
    return {"": result, "_routes": pd.DataFrame(fits)} if fits else result


def run_b(cld):
    """Run A again, each time with one choice made differently; a row per variant and outcome."""
    base = cld.base()
    types = {name: kind for name, kind in OTHER_TYPES.items() if name in set(cld.elements["Element"])}
    variants = {
        f"maxima {OTHER_AUX} and {OTHER_STOCK * STEPS:.0f}/{YEARS}": dict(stock=OTHER_STOCK, aux=OTHER_AUX),
        f"{MORE_SAMPLES} samples": dict(samples=MORE_SAMPLES),
        f"seed {OTHER_SEED}": dict(seed=OTHER_SEED)}
    if types:
        variants = {"; ".join(f"{name} as {kind}" for name, kind in types.items()): dict(types=types), **variants}
    rows, ok = [], True
    for variant, settings in variants.items():
        sim = simulate(cld, **settings)
        ok &= check(cld, sim, f", {variant}")
        for outcome in cld.outcomes:
            a, b = (size(s.effects(outcome).drop(columns=outcome)) for s in (base, sim))
            top = lambda ranked: set(ranked[cld.levers].sort_values(ascending=False).index[:5])
            rows.append({"variant": variant, "outcome": outcome,
                         "rank correlation with A, all elements": spearmanr(a, b[a.index])[0],
                         "rank correlation with A, levers": spearmanr(a[cld.levers], b[cld.levers])[0],
                         "of A's five highest levers, in its five highest": len(top(a) & top(b))})
    result = pd.DataFrame(rows)
    print("\n" + result.round(3).to_string(index=False))
    return result if ok else None


def named_loops(cld):
    """{label: (names, the closing connections)}: loops that share their closing connections are cut together."""
    loops = {}
    for (loop, name), rows in cld.loops.groupby(["Loop", "Name"], sort=False):
        closing = frozenset(zip(rows["Closing connection from"], rows["Closing connection to"]))
        loops.setdefault(closing, []).append((loop, name))
    return {", ".join(loop for loop, _ in group): ("; ".join(name for _, name in group), sorted(closing))
            for closing, group in loops.items()}


def on_the_way(graph, lever, outcome, closing):
    """Whether a route from the lever to the outcome that passes no element twice uses a closing connection. Cutting
    it then also cuts one of the lever's own routes, so the comparison shows more than the loop feeding back."""
    return any(step in closing for path in nx.all_simple_paths(graph, lever, outcome) for step in zip(path, path[1:]))


def with_and_without(cld, sim, closing, stock=1.0, aux=1.0):
    """(with, cut): each lever's effect on each outcome, [sample, lever, outcome], with all connections and with the
    closing connections cut, on the same draws; `stock` and `aux` multiply the strengths into Stocks and Auxiliaries."""
    S, A, _ = sim.groups
    levers, outcomes = [sim.at[v] for v in cld.levers], [sim.at[v] for v in cld.outcomes]
    W = sim.W.copy()
    W[:, S, :] *= stock
    W[:, A, :] *= aux
    cut = W.copy()
    for a, b in closing:
        cut[:, sim.at[b], sim.at[a]] = 0
    solve = lambda strengths: np.array([exact(w, sim.groups)[np.ix_(levers, outcomes)] for w in strengths])
    return solve(W), solve(cut)


def loop_rows(cld, sim, stock=1.0, aux=1.0):
    """A row per loop, outcome and lever: the lever's effect with the loop divided by its effect with the loop cut."""
    rows = []
    for label, (name, closing) in named_loops(cld).items():
        whole, cut = with_and_without(cld, sim, closing, stock, aux)
        graph = cld.graph.copy()
        graph.remove_edges_from(closing)
        for j, outcome in enumerate(cld.outcomes):
            for i, lever in enumerate(cld.levers):
                if not nx.has_path(cld.graph, lever, outcome):
                    continue
                reaches = nx.has_path(graph, lever, outcome)
                # the structure is respected with the loop cut too
                assert reaches == bool(np.abs(cut[:, i, j]).max() > 1e-9), (label, lever, outcome)
                ratio = whole[:, i, j] / cut[:, i, j] if reaches else np.full(len(whole), np.nan)
                rows.append({"loop": label, "name": name, "outcome": outcome, "lever": lever,
                             "closing connection on the lever's own route": "yes" if cld.kept["way"][label, lever, outcome] else "no",
                             "median effect": np.median(whole[:, i, j]),
                             "median effect, loop cut": np.median(cut[:, i, j]),
                             "with the loop ÷ loop cut, median": np.median(ratio),
                             "5%": np.quantile(ratio, 0.05), "95%": np.quantile(ratio, 0.95),
                             "runs past the limit": (np.abs(whole[:, :, j]).max(axis=1) > TOO_LARGE).mean()})
    return pd.DataFrame(rows)


def routes(cld):
    """Keep, per loop, lever and outcome, whether the loop's closing connection is on the lever's own route."""
    if "way" not in cld.kept:
        cld.kept["way"] = {(label, lever, outcome): on_the_way(cld.graph, lever, outcome, closing)
                           for label, (_, closing) in named_loops(cld).items()
                           for lever in cld.levers for outcome in cld.outcomes if nx.has_path(cld.graph, lever, outcome)}


def by_loop(rows):
    """Per loop and outcome, how far the loop changes a lever's effect: over the levers that reach the outcome
    without the closing connection, so that only the loop feeding back is measured."""
    rows = rows.assign(change=(rows["with the loop ÷ loop cut, median"] - 1).abs())
    fed_back = rows[rows["closing connection on the lever's own route"] == "no"]
    out = []
    for (loop, name, outcome), group in fed_back.groupby(["loop", "name", "outcome"], sort=False):
        most = group.loc[group["change"].idxmax()]
        out.append({"loop": loop, "name": name, "outcome": outcome, "levers compared": len(group),
                    "median change of a lever's effect": group["change"].median(),
                    "largest change": most["change"], "in the effect of": most["lever"],
                    "its effect with the loop ÷ loop cut": most["with the loop ÷ loop cut, median"]})
    return pd.DataFrame(out)


def run_c(cld):
    """Per named loop, each lever's effect with the loop divided by its effect with the closing connection cut."""
    if cld.loops.empty:
        return print("  The dataset names no loops: skipped.")
    sim = cld.base()
    routes(cld)
    result = loop_rows(cld, sim)
    print("  How far each loop changes a lever's effect (0.01 is 1%), over the levers whose own routes do not use\n"
          "  its closing connection:\n")
    print(by_loop(result).drop(columns="name").round(4).to_string(index=False))
    return result.drop(columns="runs past the limit")


def run_d(cld):
    """Run C over a range of the two maxima; a row per loop, outcome and pair of maxima."""
    if cld.loops.empty:
        return print("  The dataset names no loops: skipped.")
    sim = cld.base()
    routes(cld)
    parts = []
    for stock, aux in itertools.product(STOCK_RANGE, AUX_RANGE):
        rows = loop_rows(cld, sim, stock / STRENGTH_STOCK, aux / STRENGTH_AUX)
        past = rows.groupby(["loop", "outcome"], sort=False)["runs past the limit"].first().reset_index()
        part = by_loop(rows).merge(past, on=["loop", "outcome"])
        part.insert(3, "strongest connection into a Stock, per year", round(stock / STEP, 4))
        part.insert(4, "strongest connection into an Auxiliary", aux)
        parts.append(part)
    result = pd.concat(parts, ignore_index=True)
    print(f"  From which maxima a loop changes a lever's effect by more than a tenth (Stock maximum × {YEARS}, "
          f"Auxiliary maximum):\n")
    for (loop, outcome), group in result.groupby(["loop", "outcome"], sort=False):
        over = group[group["largest change"] > A_TENTH]
        cells = ", ".join(f"({s * YEARS:.0f}, {a})" for s, a in zip(over.iloc[:, 3], over.iloc[:, 4]))
        print(f"    {loop:7} {outcome}: {cells or 'nowhere in the range'}")
    return result


def run_e(cld):
    """Every pair of levers raised together, with the interaction terms in the model; a row per outcome and pair."""
    if cld.interactions.empty:
        return print("  The dataset names no interaction terms: skipped.")
    if "pairs" in cld.kept:
        return cld.kept["pairs"]
    singles = cld.levers + [THREAT] * (THREAT in set(cld.elements["Element"]) and THREAT not in cld.levers)
    pairs = [list(pair) for pair in itertools.combinations(cld.levers, 2)] + [[lever, THREAT] for lever in cld.levers
                                                                               if THREAT in singles]
    together = [[one] for one in singles] + pairs

    # Our list of what is raised is right: without the interaction terms the model is linear, so raising two
    # levers must give exactly the sum of raising each
    plain = simulate(cld, samples=20, together=together)
    gap = max(np.abs(plain.effects(o)[" + ".join(p)] - plain.effects(o)[p[0]] - plain.effects(o)[p[1]]).max()
              for o in cld.outcomes for p in pairs)
    print(f"  Check: without the interaction terms a pair gives the sum of its two levers; largest difference {gap:.1e}")
    sim = simulate(cld, interactions=True, together=together)
    if not (check(cld, sim, ", with the interaction terms", linear=False) and gap < 1e-3):
        return None

    rows = []
    for outcome in cld.outcomes:
        table = sim.effects(outcome)
        for first, second in pairs:
            both, apart = table[f"{first} + {second}"], table[first] + table[second]
            rows.append({"outcome": outcome, "first": first, "second": second,
                         "first alone": table[first].median(), "second alone": table[second].median(),
                         "sum of the two": apart.median(), "both together": both.median(),
                         "together minus the sum": (both - apart).median(),
                         "5%": (both - apart).quantile(0.05), "95%": (both - apart).quantile(0.95),
                         "runs in which together gives more": ((both - apart) > 1e-9).mean()})
    result = pd.DataFrame(rows)
    result["as a share of the sum"] = result["together minus the sum"] / result["sum of the two"].abs().where(lambda x: x > 1e-9)
    for outcome, group in result.groupby("outcome", sort=False):
        levers = group[group["second"] != THREAT]
        most = levers.reindex(levers["together minus the sum"].abs().sort_values(ascending=False).index).head(8)
        print(f"\n  {outcome}: the pairs of levers that differ most from the sum of their two levers (SD)")
        print(most.drop(columns=["outcome", "5%", "95%"]).round(5).to_string(index=False))
        print(f"\n  {outcome}: each lever with more {THREAT}")
        print(group[group["second"] == THREAT].drop(columns=["outcome", "second", "5%", "95%"]).round(5).to_string(index=False))
    cld.kept["pairs"] = result
    return result


def run_f(cld):
    """Per actor its levers raised together, and the pairs of run E whose two levers two different actors hold."""
    if cld.actors.empty:
        return print("  The dataset names no actors: skipped.")
    sim = cld.base()
    holds = cld.actors.groupby("Actor", sort=False)["Lever"].apply(list)
    rows = []
    for outcome in cld.outcomes:
        table = sim.effects(outcome)
        # run A's model is linear, so levers raised together give the sum of each raised alone, in every sample
        together = pd.DataFrame({actor: table[levers].sum(axis=1) for actor, levers in holds.items()})
        for rank, actor in enumerate(size(together).sort_values(ascending=False).index, 1):
            best = size(table[holds[actor]]).idxmax()
            rows.append({"outcome": outcome, "rank": rank, "actor": actor, "levers": len(holds[actor]),
                         "median size": together[actor].abs().median(), "median effect": together[actor].median(),
                         "5%": together[actor].quantile(0.05), "95%": together[actor].quantile(0.95),
                         "its strongest lever": best, "that lever alone, median size": size(table[best])})
    result = pd.DataFrame(rows)
    for outcome, group in result.groupby("outcome", sort=False):
        print(f"\n  {outcome}: the actors, by how far their levers together move it (SD)")
        print(group.drop(columns=["outcome", "5%", "95%"]).round(3).to_string(index=False))

    pairs = cld.kept.get("pairs")
    if pairs is None:
        pairs = run_e(cld)
    if pairs is None:
        return result
    holders = cld.actors.groupby("Lever")["Actor"].apply(list)
    across = [{"actor of the first": a, "actor of the second": b, **row}
              for row in pairs[pairs["second"] != THREAT].to_dict("records")
              for a in holders[row["first"]] for b in holders[row["second"]] if a != b]
    across = pd.DataFrame(across)
    print(f"\n  {len(across) // len(cld.outcomes)} combinations of two actors and a pair of levers; the pairs that differ most "
          "from the sum of their two levers:")
    for outcome, group in across.groupby("outcome", sort=False):
        most = group.reindex(group["together minus the sum"].abs().sort_values(ascending=False).index)
        most = most.drop_duplicates(["first", "second"]).head(5)
        print(f"\n  {outcome}")
        print(most[["first", "second", "sum of the two", "both together", "together minus the sum"]].round(5).to_string(index=False))
    return {"": result, "_pairs": across}


# Each run: its letter, its name, the question it answers, and the function that answers it. A run's result is
# saved as results/<letter>_<name>.csv.
RUNS = [
    ("A", "whole map", "Which elements, raised by one SD, move each outcome most by 2050, and how do the levers rank?", run_a),
    ("B", "robustness", "Does run A's ranking hold when the choices behind it are made differently?", run_b),
    ("C", "loops", "How far does each named feedback loop change a lever's effect?", run_c),
    ("D", "stronger maxima", "From which maxima of the strengths does a loop change a lever's effect by more than a tenth?", run_d),
    ("E", "pairs", "Do two levers raised together do more than the sum of the two, and does a lever do more in drier summers?", run_e),
    ("F", "actor view", "How far can each actor move the outcomes with its levers together, and which pairs of levers need two actors?", run_f),
]


def main():
    letters = [letter for letter, *_ in RUNS]
    chosen = [a for a in sys.argv[1:] if a in letters]
    paths = [a for a in sys.argv[1:] if a not in letters]
    if len(paths) > 1 or paths in (["-h"], ["--help"]):
        sys.exit(__doc__)
    cld = CLD(Path(paths[0]) if paths else DATASET)
    print(f"Dataset {cld.checksum}: {len(cld.elements)} elements, {len(cld.connections)} connections, "
          f"{len(cld.levers)} levers, {cld.loops['Loop'].nunique()} loops, {len(cld.interactions)} interaction terms; "
          f"code {cld.commit}")

    RESULTS.mkdir(exist_ok=True)
    failed = []
    for letter, name, question, run in RUNS:
        if chosen and letter not in chosen:
            continue
        print(f"\n{'=' * 100}\nRun {letter}, {name}. {question}\n")
        result = run(cld)
        if result is None:
            failed.append(letter)
            continue
        for suffix, table in (result if isinstance(result, dict) else {"": result}).items():
            out = RESULTS / f"{letter}_{name.replace(' ', '_')}{suffix}.csv"
            table.assign(dataset=cld.checksum, code=cld.commit).round(6).to_csv(out, index=False)
            print(f"\n  Saved: {out.relative_to(HERE)}")
    if failed:
        sys.exit(f"\nNot saved, as a check failed or the dataset lacks what the run needs: {', '.join(failed)}")


if __name__ == "__main__":
    main()

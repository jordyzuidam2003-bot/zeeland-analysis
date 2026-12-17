"""Rank the levers of a causal loop diagram (CLD) with Diagrams-to-Dynamics (D2D).

    .venv/bin/python run_d2d.py                        read data/cld_dataset.xlsx
    .venv/bin/python run_d2d.py PATH/TO/DATASET.xlsx   read another dataset

D2D (Uleman et al., 2026) turns a CLD into a linear system dynamics model without data on how strong
its connections are: it draws each strength at random, many times, and looks at what holds across the
draws. This script
  1. reads the CLD from the dataset (its form: README.md),
  2. lets the authors' package `systemdynamics` run the simulations,
  3. checks the outcome in four ways,
  4. ranks every element by how far raising it moves each outcome, and saves that in results/.

The package does step 2. Everything else here is our own code. Page numbers refer to the article:
Uleman, J. F., et al. (2026). Diagrams-to-Dynamics (D2D): Exploring causal loop diagram leverage points
under uncertainty. BMC Medicine, 24, 443. https://doi.org/10.1186/s12916-026-04971-0
"""
import hashlib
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
YEARS = 24                  # the timeframe, 2026 to 2050; the base time unit is one year
STRENGTH_STOCK = 2 / YEARS  # the strongest connection into a Stock, per year. The article's heuristic: the
#                             change expected in the outcome over the timeframe, here 2 standard deviations
#                             (SD), divided by the number of time units (p. 6)
STRENGTH_AUX = 0.3          # the strongest connection into an Auxiliary. The article suggests 0.3 to 0.5 and
#                             uses 0.3 in its own example (p. 6)
SAMPLES = 200               # how many times all strengths are drawn
SEED = 2026                 # fixes the random draws, so a run can be repeated exactly
TOO_LARGE, TOO_SMALL = 10, 0.5  # an outcome that moves more, or never as much, points to unsuitable strengths (p. 6)


# --- 1. The dataset -------------------------------------------------------------------------------
def load(path):
    """The dataset's two sheets, as tables. Stops with a message where the dataset cannot be used."""
    if not path.exists():
        sys.exit(f"No dataset at {path}.")
    elements = pd.read_excel(path, sheet_name="Elements").fillna("")
    connections = pd.read_excel(path, sheet_name="Connections").fillna("")

    errors = []
    names = set(elements["Element"])
    if len(names) < len(elements):
        errors.append("two elements share a name")
    errors += [f"{name}: unknown type {kind!r}" for name, kind in zip(elements["Element"], elements["Type"])
               if kind not in ("Constant", "Stock", "Auxiliary")]
    errors += [f"a connection names {end!r}, which is no element" for side in ("From", "To")
               for end in connections[side] if end not in names]
    errors += [f"unknown sign {sign!r}" for sign in connections["Sign"] if sign not in ("+", "-")]
    if not (elements["Outcome"] == "yes").any():
        errors.append("no element is marked as an outcome")
    if errors:
        sys.exit("The dataset has errors:\n  " + "\n  ".join(errors))

    # An Auxiliary takes its value at once from its causes, so a loop of Auxiliaries alone would be circular;
    # every loop needs a Stock (p. 3). The package tests loops of up to five elements, so we test all of them.
    graph = as_graph(elements, connections)
    auxiliaries = graph.subgraph(elements.loc[elements["Type"] == "Auxiliary", "Element"])
    if not nx.is_directed_acyclic_graph(auxiliaries):
        loop = " -> ".join(a for a, _ in nx.find_cycle(auxiliaries))
        sys.exit(f"This loop holds no Stock: {loop}")
    return elements, connections


def as_graph(elements, connections):
    """The CLD as a directed graph."""
    graph = nx.DiGraph(zip(connections["From"], connections["To"]))
    graph.add_nodes_from(elements["Element"])
    return graph


# --- 2. The simulations ---------------------------------------------------------------------------
def simulate(elements, connections):
    """(the settings, the simulations), both objects of the authors' package.

    The package reads an Excel file in the layout of a Kumu export, with the outcomes marked "VOI", variable
    of interest. We write the dataset in that layout to a temporary file and hand it over.
    """
    sheet_elements = pd.DataFrame({
        "Label": elements["Element"], "Type": elements["Type"].str.lower(),
        "Tags": 1,  # every element is raised in turn, not only the levers
        "Description": ["VOI" if outcome == "yes" else None for outcome in elements["Outcome"]]})
    sheet_connections = connections[["From", "Sign", "To"]].rename(columns={"Sign": "Type"})
    with tempfile.TemporaryDirectory() as folder:
        file = Path(folder) / "cld.xlsx"
        with pd.ExcelWriter(file) as writer:
            sheet_elements.to_excel(writer, sheet_name="Elements", index=False)
            sheet_connections.to_excel(writer, sheet_name="Connections", index=False)
        settings = Extract(str(file)).extract_settings()
    settings.N, settings.t_end, settings.seed, settings.time_unit = SAMPLES, YEARS, SEED, "years"
    settings.parameter_value_stocks, settings.parameter_value_aux = STRENGTH_STOCK, STRENGTH_AUX
    d2d = D2D(settings)
    d2d.run_simulations()
    return settings, d2d


# --- 3. The checks --------------------------------------------------------------------------------
def exact(settings, d2d, sample):
    """One sample's state in 2050 for each element raised, solved exactly: a row per element raised.

    The package solves the model step by step. The model is linear, so it also has an exact solution, and the
    two must agree. With W the sampled strengths, S the Stocks, A the Auxiliaries and K the Constants:
        A      = W_AS S + W_AA A + W_AK K + push    (at every moment)
        dS/dt  = W_SS S + W_SA A + W_SK K
    Solving the first line for A and filling it in leaves dS/dt = M S + drift, which a matrix exponential solves.
    """
    at = {name: i for i, name in enumerate(settings.variables)}
    W = np.zeros((len(at), len(at)))
    for target, sources in d2d.param_samples[settings.intervention_variables[0]].items():
        for source, values in sources.items():
            if source != "Intercept":
                W[at[target], at[source]] = values[sample]
    S, A, K = ([at[v] for v in group] for group in (settings.stocks, settings.auxiliaries, settings.constants))
    solve_aux = np.linalg.inv(np.eye(len(A)) - W[np.ix_(A, A)])
    M = W[np.ix_(S, S)] + W[np.ix_(S, A)] @ solve_aux @ W[np.ix_(A, S)]

    ends = []
    for raised in settings.intervention_variables:
        z = np.zeros(len(at))
        z[at[raised]] = 1  # one SD up: a Stock at its start, a Constant throughout, an Auxiliary as a steady push
        start, constants = z[S], z[K]
        push = z[A] + W[np.ix_(A, K)] @ constants
        drift = W[np.ix_(S, A)] @ solve_aux @ push + W[np.ix_(S, K)] @ constants
        system = np.zeros((len(S) + 1, len(S) + 1))  # the drift as an extra column, so one exponential solves both
        system[:-1, :-1], system[:-1, -1] = M, drift
        stocks = (expm(system * YEARS) @ np.append(start, 1))[:-1]
        end = np.zeros(len(at))
        end[S], end[K] = stocks, constants
        end[A] = solve_aux @ (W[np.ix_(A, S)] @ stocks + push)
        ends.append(end)
    return np.array(ends)


def check(settings, d2d, effects, graph, outcomes):
    """Print the checks; return whether the ranking may be saved."""
    ok = True

    # a. The package's answer against the exact solution, in three samples
    gap = 0
    for sample in range(3):
        ends = exact(settings, d2d, sample)
        for outcome in outcomes:
            package = np.array([effects[outcome][v][sample] for v in settings.intervention_variables])
            own = ends[:, settings.variables.index(outcome)]
            gap = max(gap, np.max(np.abs(package - own) / np.maximum(1, np.abs(own))))
    print(f"Package against the exact solution: largest difference {gap:.1e}")
    ok &= bool(gap < 0.01)

    for outcome in outcomes:
        table = pd.DataFrame(effects[outcome]).drop(columns=outcome)
        # b. An element moves the outcome exactly when the CLD has a path from the one to the other
        finite = bool(np.isfinite(table.values).all())
        wrong = sum((table[v].abs().max() > 1e-6) != nx.has_path(graph, v, outcome) for v in table)
        # c. Enough samples: both halves give the same ranking
        half = SAMPLES // 2
        stable = spearmanr(table[:half].abs().median(), table[half:].abs().median())[0]
        # d. Suitable strengths: the outcome stays within the article's limits
        own = settings.intervention_variables.index(outcome)
        peaks = np.array([[run[outcome].abs().max() for i, run in enumerate(runs) if i != own]
                          for runs in d2d.df_sol_per_sample])
        print(f"\n{outcome}\n"
              f"  every value finite: {finite}\n"
              f"  elements that move it without a path to it, or the reverse: {wrong}\n"
              f"  rank correlation between two halves of the samples: {stable:.2f}\n"
              f"  runs that move it more than {TOO_LARGE} SD: {(peaks > TOO_LARGE).mean():.1%}\n"
              f"  moved more than {TOO_SMALL} SD in at least one run: {bool((peaks > TOO_SMALL).any())}")
        ok &= finite and wrong == 0
    return ok


# --- 4. The ranking -------------------------------------------------------------------------------
def ranking(effects, elements, graph, outcomes):
    """A row per outcome and element: the outcome's change by 2050, in SD, when the element is raised by one SD."""
    lever = dict(zip(elements["Element"], elements["Lever"]))
    rows = []
    for outcome in outcomes:
        table = pd.DataFrame(effects[outcome]).drop(columns=outcome)
        steps = nx.shortest_path_length(graph, target=outcome)
        order = table.abs().median().sort_values(ascending=False).index
        for rank, name in enumerate(order, 1):
            rows.append({"outcome": outcome, "rank": rank, "element": name, "lever": lever[name],
                         "median size": table[name].abs().median(),  # what the rank goes by
                         "median effect": table[name].median(),
                         "5%": table[name].quantile(0.05), "95%": table[name].quantile(0.95),
                         # each connection on the way multiplies the effect by a strength well below one, so a
                         # lever further away tends to rank lower: to be read beside the rank
                         "connections to the outcome": steps.get(name, "")})
    return pd.DataFrame(rows)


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


def main():
    if len(sys.argv) > 2 or sys.argv[1:] in (["-h"], ["--help"]):
        sys.exit(__doc__)
    path = Path(sys.argv[1]) if len(sys.argv) == 2 else DATASET
    elements, connections = load(path)
    graph = as_graph(elements, connections)
    outcomes = list(elements.loc[elements["Outcome"] == "yes", "Element"])
    checksum, commit = version(path)
    print(f"Dataset {checksum}: {len(elements)} elements, {len(connections)} connections, "
          f"{(elements['Lever'] == 'yes').sum()} levers; code {commit}")

    settings, d2d = simulate(elements, connections)
    effects = d2d.get_intervention_effects()
    if not check(settings, d2d, effects, graph, outcomes):
        sys.exit("\nA check failed: nothing saved.")

    table = ranking(effects, elements, graph, outcomes)
    table["dataset"], table["code"] = checksum, commit
    RESULTS.mkdir(exist_ok=True)
    out = RESULTS / f"ranking_{checksum}.csv"
    table.round(4).to_csv(out, index=False)
    for outcome, rows in table[table["lever"] == "yes"].groupby("outcome", sort=False):
        print(f"\n{outcome}: the levers, by how far each moves it (SD)")
        print(rows.drop(columns=["outcome", "lever", "dataset", "code"]).round(3).to_string(index=False))
    print(f"\nSaved: {out.relative_to(HERE)}")


if __name__ == "__main__":
    main()

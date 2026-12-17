# Which levers get farms to adapt? A Diagrams-to-Dynamics analysis

The analysis code for a report by Jordy Zuidam and Lenne Steeghs, written for Challenge-Based Project I of the MSc Complex Systems & Policy at the University of Amsterdam (2026–2027).

The report asks which barriers hold back the adaptation of arable farming on Schouwen-Duiveland, an island in the south-west of the Netherlands, to salinisation and freshwater scarcity towards 2050, and which levers could overcome them. Its causal loop diagram (CLD) draws how farmers come to adapt or not. This code simulates that diagram to see which levers may matter most.

## The method

A CLD says what influences what, and in which direction, but not how strongly. Diagrams-to-Dynamics (D2D) deals with that by drawing every strength at random, simulating the diagram, and repeating this many times (Uleman et al., 2026). What holds across the draws follows from the diagram's structure.

1. Each element is a **Constant** (it stays as it is), a **Stock** (it takes three years or more to follow its causes) or an **Auxiliary** (it follows within three years).
2. Every connection gets a random strength, with the sign the diagram gives it.
3. Each element in turn is raised by one standard deviation (SD), and the model runs from 2026 to 2050.
4. The elements are ranked by how far they move each outcome: the number of farms with freshwater storage, and the number of farms with other adaptation measures.

## The runs

`run_d2d.py` holds six runs, each with its question and its own file in `results/`.

| Run | Question | How | Result |
| --- | --- | --- | --- |
| A, whole map | Which elements, raised by one SD, move each outcome most by 2050, and how do the levers rank? | Every element raised in turn. The same is reported for the two side effects, farm profitability and the salinity of groundwater and ditches. Each row also gives the share of draws in which the element raises what is measured, and the number of Auxiliaries and of Stocks on its shortest route there. A second file says, per outcome, how far those two counts explain the levers' effects. | `A_whole_map.csv`, `A_whole_map_routes.csv` |
| B, robustness | Does run A's ranking hold when the choices behind it are made differently? | Run A again with two elements given the other type, with the maxima 0.5 and 4 ÷ 24, with 1,000 samples, and with a second seed. Each reports its rank correlation with A. | `B_robustness.csv` |
| C, loops | How far does each named feedback loop change a lever's effect? | Per loop, each lever's effect with the loop divided by its effect with the loop's closing connection cut, on the same samples. | `C_loops.csv` |
| D, stronger maxima | From which maxima of the strengths does a loop change a lever's effect by more than a tenth? | Run C over a range of the two maxima. | `D_stronger_maxima.csv` |
| E, pairs | Do two levers raised together do more than the sum of the two, and does a lever do more in drier summers? | The 120 pairs of levers, and each lever with more summer drought and heat, with the interaction terms in the model. | `E_pairs.csv` |
| F, actor view | How far can each actor move the outcomes with its levers together, and which pairs of levers need two actors? | Per actor the effects of its levers added up, and the pairs of run E whose levers two different actors hold. | `F_actor_view.csv`, `F_actor_view_pairs.csv` |

**A loop's closing connection.** Each named loop has one connection, per path, that closes it. Cutting it shows what the loop adds. For some levers that connection is also on the lever's own route to the outcome, so cutting it removes more than the feedback; `C_loops.csv` marks those, and the summary leaves them out.

**Interaction terms.** A linear model adds causes up. An interaction term lets two causes of one element strengthen (+) or weaken (-) each other's effect on it, with a random strength of at most half the maximum of a connection. Runs A to D and F leave them out; run E has them in.

| Setting | Value | Why |
| --- | --- | --- |
| Base time unit, timeframe | 3 years, 24 years | one year can be an exception, three years show the trend a farm invests on; 2026 to 2050, the report's horizon, in 8 time steps |
| Strongest connection into a Stock | 2 ÷ 8 per time step | the article's heuristic: the change expected in the outcome, here 2 SD, divided by the number of time units (p. 6); the result files give it per year, 2 ÷ 24 |
| Strongest connection into an Auxiliary | 0.3 | the article suggests 0.3 to 0.5 and uses 0.3 in its own example (p. 6) |
| Samples | 200 | both halves of the samples give nearly the same ranking; the script prints how nearly |
| Random seed | 2026 | a run can be repeated exactly |

## Running it

You need git and Python 3.13 or 3.14, the two versions this was run on, with the same result.

```sh
git clone https://github.com/jordyzuidam2003-bot/zeeland-analysis.git
cd zeeland-analysis
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

Then:

```sh
.venv/bin/python run_d2d.py                          # every run, on the report's CLD, data/cld_dataset.xlsx
.venv/bin/python run_d2d.py A C                      # only runs A and C
.venv/bin/python run_d2d.py PATH/TO/ANOTHER.xlsx     # any other CLD in the same form
```

All six runs take about a minute. The script prints each run's checks and its answer, and saves the full tables in `results/`. Each row names the dataset's checksum and the version of the code, so a result can be traced to what made it.

## The dataset

`data/cld_dataset.xlsx` is the CLD as the analysis uses it: its elements and connections, the same tables as in the report. It holds no personal data: nothing in it quotes or describes a participant of the group model building session. Where each element and connection comes from is in the report.

It has five sheets; a dataset without the last three runs A and B only.

| Sheet | Column | Holds |
| --- | --- | --- |
| Elements | Element | its name |
| | Type | Constant, Stock or Auxiliary |
| | Role | its part in the report's conceptual framework; not used by the code |
| | SETS domain | Social, Ecological, Technological; not used by the code |
| | Lever | yes where an actor other than the farmers sets it |
| | Outcome | yes for what the levers are measured by |
| | Side effect | yes for what run A reports beside the outcomes |
| Connections | From, To | the names of two elements |
| | Sign | + where both change in the same direction, - where they change in opposite directions |
| | Delayed | yes where the effect takes years to show; not used by the code, as D2D takes slowness from the Stocks |
| Loops | Loop, Name | a row per path of a named feedback loop |
| | Type | Reinforcing or Balancing, counted from the signs on the path |
| | Closing connection from, to | the connection that runs C and D cut |
| | Path | the path's elements, back at the first; not used by the code |
| Interaction terms | From 1, From 2, To | two causes of one element |
| | Sign | + where the two strengthen each other's effect, - where they weaken it |
| Actors | Actor, Lever | a row for each lever an actor holds |

## The checks

A run saves nothing unless the first two hold.

- **The simulation is right:** the model is linear, so it also has an exact solution. The script computes that itself and compares it with the package's answer.
- **The structure is respected:** an element moves an outcome exactly when the diagram has a path from the one to the other.
- **Enough samples:** the two halves of the samples give nearly the same ranking.
- **Suitable strengths:** the outcome stays within the limits the article gives, 0.5 and 10 SD (p. 6).

- **Runs C and D:** they use the exact solution, which the first check holds against the package. With a loop cut, the structure is respected too.
- **Run E:** without the interaction terms, raising two levers gives exactly the sum of raising each.

It also stops on a dataset with a loop that holds no Stock, which D2D cannot solve.

## Reading the results

- **They are about the diagram, not a forecast.** The strengths are random. A high rank says that the structure gives a lever much to work through, not that it was measured to work on the island.
- **Rank partly reflects position.** Every connection on the way passes on only part of a change, so a lever further from the outcome tends to rank lower. The results therefore show, beside the rank, the number of connections and the Auxiliaries and Stocks on the lever's shortest route; of equally short routes, the one with the fewest Auxiliaries, which pass on least. `A_whole_map_routes.csv` gives the share of the differences between the levers' effects that those two counts explain, from a straight line through the logarithm of each lever's effect. It gives that share a second time for the other choice among equally short routes, the one with the fewest Stocks, to show how far the choice moves it. Where that share is high, the ranking says more about where a lever sits in the diagram than about the lever itself.
- **The model is linear, except in run E.** It cannot show a threshold, such as how many neighbours a shared store needs. Two causes that only work together show only in run E, through its interaction terms. Every element starts at its average and a lever is raised by one SD, so two changes that are each small multiply into a much smaller one: run E shows whether pairs differ from the sum at that size of change, not what a large change would do.

## Whose code is what

| Part | By |
| --- | --- |
| The D2D method | Uleman et al. (2026) |
| The sampling and the simulation: the Python package [`systemdynamics`](https://github.com/jerul/systemdynamics), installed at a fixed version and not copied here | Jeroen F. Uleman, licensed [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/): free for non-commercial use, with attribution |
| `run_d2d.py`: reading the dataset, the settings, the checks, the exact solution and the six runs | Jordy Zuidam and Lenne Steeghs, written with the help of Claude (Anthropic) |

## Reference

Uleman, J. F., Crielaard, L., Elsenburg, L. K., Veldhuis, G. A., Rod, N. H., Quax, R., & Vasconcelos, V. V. (2026). Diagrams-to-Dynamics (D2D): Exploring causal loop diagram leverage points under uncertainty. *BMC Medicine*, *24*, 443. https://doi.org/10.1186/s12916-026-04971-0

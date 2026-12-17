# Which levers get farms to adapt? A Diagrams-to-Dynamics analysis

The analysis code for a report by Jordy Zuidam and Lenne Steeghs, written for Challenge-Based Project I of the MSc Complex Systems & Policy at the University of Amsterdam (2026–2027).

The report asks which barriers hold back the adaptation of arable farming on Schouwen-Duiveland, an island in the south-west of the Netherlands, to salinisation and freshwater scarcity towards 2050, and which levers could overcome them. Its causal loop diagram (CLD) draws how farmers come to adapt or not. This code simulates that diagram to see which levers may matter most.

## The method

A CLD says what influences what, and in which direction, but not how strongly. Diagrams-to-Dynamics (D2D) deals with that by drawing every strength at random, simulating the diagram, and repeating this many times (Uleman et al., 2026). What holds across the draws follows from the diagram's structure.

1. Each element is a **Constant** (it stays as it is), a **Stock** (it takes a year or more to follow its causes) or an **Auxiliary** (it follows within the year).
2. Every connection gets a random strength, with the sign the diagram gives it.
3. Each element in turn is raised by one standard deviation (SD), and the model runs from 2026 to 2050.
4. The elements are ranked by how far they move each outcome: the number of farms with freshwater storage, and the number of farms with other adaptation measures.

| Setting | Value | Why |
| --- | --- | --- |
| Base time unit, timeframe | 1 year, 24 years | 2026 to 2050, the report's horizon |
| Strongest connection into a Stock | 2 ÷ 24 per year | the article's heuristic: the change expected in the outcome, here 2 SD, divided by the number of time units (p. 6) |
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
.venv/bin/python run_d2d.py                          # the report's CLD, data/cld_dataset.xlsx
.venv/bin/python run_d2d.py PATH/TO/ANOTHER.xlsx     # any other CLD in the same form
```

The script prints its checks and the ranking of the levers, and saves the ranking of every element in `results/`. Each row names the dataset's checksum and the version of the code, so a result can be traced to what made it.

## The dataset

`data/cld_dataset.xlsx` is the CLD as the analysis uses it: its elements and connections, the same tables as in the report. It holds no personal data: nothing in it quotes or describes a participant of the group model building session. Where each element and connection comes from is in the report.

It has two sheets:

| Sheet | Column | Holds |
| --- | --- | --- |
| Elements | Element | its name |
| | Type | Constant, Stock or Auxiliary |
| | Role | its part in the report's conceptual framework; not used by the code |
| | SETS domain | Social, Ecological, Technological; not used by the code |
| | Lever | yes where an actor other than the farmers sets it |
| | Outcome | yes for what the levers are measured by |
| Connections | From, To | the names of two elements |
| | Sign | + where both change in the same direction, - where they change in opposite directions |
| | Delayed | yes where the effect takes years to show; not used by the code, as D2D takes slowness from the Stocks |

## The checks

The script saves nothing unless the first two hold.

- **The simulation is right:** the model is linear, so it also has an exact solution. The script computes that itself and compares it with the package's answer.
- **The structure is respected:** an element moves an outcome exactly when the diagram has a path from the one to the other.
- **Enough samples:** the two halves of the samples give nearly the same ranking.
- **Suitable strengths:** the outcome stays within the limits the article gives, 0.5 and 10 SD (p. 6).

It also stops on a dataset with a loop that holds no Stock, which D2D cannot solve.

## Reading the results

- **They are about the diagram, not a forecast.** The strengths are random. A high rank says that the structure gives a lever much to work through, not that it was measured to work on the island.
- **Rank partly reflects position.** Every connection on the way passes on only part of a change, so a lever further from the outcome tends to rank lower. The results therefore show the number of connections beside the rank.
- **The model is linear.** It cannot show a threshold, such as how many neighbours a shared store needs, or two causes that only work together.

## Whose code is what

| Part | By |
| --- | --- |
| The D2D method | Uleman et al. (2026) |
| The sampling and the simulation: the Python package [`systemdynamics`](https://github.com/jerul/systemdynamics), installed at a fixed version and not copied here | Jeroen F. Uleman, licensed [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/): free for non-commercial use, with attribution |
| `run_d2d.py`: reading the dataset, the settings, the checks, the exact solution and the ranking | Jordy Zuidam and Lenne Steeghs, written with the help of Claude (Anthropic) |

## Reference

Uleman, J. F., Crielaard, L., Elsenburg, L. K., Veldhuis, G. A., Rod, N. H., Quax, R., & Vasconcelos, V. V. (2026). Diagrams-to-Dynamics (D2D): Exploring causal loop diagram leverage points under uncertainty. *BMC Medicine*, *24*, 443. https://doi.org/10.1186/s12916-026-04971-0

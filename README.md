# Which levers get farms to adapt? A Diagrams-to-Dynamics analysis

The analysis code and dataset for a report by Lenne Steeghs and Jordy Zuidam, written for Challenge-Based Project I of the MSc Complex Systems & Policy at the University of Amsterdam (2026–2027).

## What it is for

The report's causal loop diagram (CLD) draws how arable farmers on Schouwen-Duiveland, in the south-west of the Netherlands, come to adapt or not to salinisation and freshwater scarcity. This code simulates that diagram with Diagrams-to-Dynamics (D2D; Uleman et al., 2026), to see which levers may matter most. D2D draws every connection's strength at random, with the sign the diagram gives it, runs the model from 2026 to 2050, and repeats this many times. What holds across the draws follows from the diagram's structure; it is not a forecast.

`run_d2d.py` holds six runs:

| Run | Question |
| --- | --- |
| A | Which elements, raised by one standard deviation, move each outcome most by 2050? |
| B | Does run A's ranking hold when the choices behind it are made differently? |
| C | How far does each named feedback loop change a lever's effect? |
| D | From which maximum strengths does a loop change a lever's effect by more than a tenth? |
| E | Do two levers raised together do more than the sum of the two, and does a lever do more in drier summers? |
| F | How far can each actor move the outcomes with its levers together? |

The settings and the checks are at the top of `run_d2d.py`.

## How to run it

You need git and Python 3.13 or 3.14.

```sh
git clone https://github.com/jordyzuidam2003-bot/zeeland-analysis.git
cd zeeland-analysis
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt

.venv/bin/python run_d2d.py                          # every run, on data/cld_dataset.xlsx
.venv/bin/python run_d2d.py A C                      # only runs A and C
.venv/bin/python run_d2d.py PATH/TO/ANOTHER.xlsx     # any other CLD in the same form
```

All six runs take about a minute. The script prints each run's checks and saves its tables in `results/`.

## The dataset

`data/cld_dataset.xlsx` is the report's CLD as the analysis uses it. It holds no personal data. Another CLD can be run in the same form; one without the last three sheets runs A and B only.

- **Elements:** Element; Type (Constant, Stock or Auxiliary); Lever, Outcome and Side effect (yes or empty). Role and SETS domain are not used by the code.
- **Connections:** From, To; Sign (+ or -). Delayed is not used by the code.
- **Loops:** Loop, Name, Type, Closing connection from, Closing connection to, Path: a row per path of a named feedback loop.
- **Interaction terms:** From 1, From 2, To, Sign.
- **Actors:** Actor, Lever: a row for each lever an actor holds.

## Whose code is what

| Part | By |
| --- | --- |
| The D2D method | Uleman et al. (2026) |
| The sampling and the simulation: the Python package [`systemdynamics`](https://github.com/jerul/systemdynamics), installed at a fixed version and not copied here | Jeroen F. Uleman, licensed [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/): free for non-commercial use, with attribution |
| `run_d2d.py`: reading the dataset, the settings, the checks and the six runs | Lenne Steeghs and Jordy Zuidam, written with the help of Claude (Anthropic) |

## Reference

Uleman, J. F., Crielaard, L., Elsenburg, L. K., Veldhuis, G. A., Rod, N. H., Quax, R., & Vasconcelos, V. V. (2026). Diagrams-to-Dynamics (D2D): Exploring causal loop diagram leverage points under uncertainty. *BMC Medicine*, *24*, 443. <https://doi.org/10.1186/s12916-026-04971-0>

# How the zovegalisib PK/PD model is built: a teaching notebook

This folder holds a standalone teaching notebook. It builds the model of the main report (version 39, folder
`zovegalisib_v39`) again from the start, one step at a time. Each step shows:

- the data that go in;
- the maths, written out in full;
- a toy example with round numbers;
- the code, with a comment on every line;
- the intermediate numbers it prints;
- one chart.

The notebook holds all its own data and does not need the main report to run. At the end, it checks that it reproduces
the main report's levels and forecasts.

## Files

| File | What it is |
|---|---|
| `zovegalisib_pkpd_teaching.py` | The teaching script (cells marked `# %%`): run it cell by cell in Positron or VS Code, or as `python zovegalisib_pkpd_teaching.py` |
| `zovegalisib_pkpd_teaching.ipynb` | The same notebook, already run: opens with every chart, table and result in place |
| `zovegalisib_pkpd_teaching.html` | The run notebook as a web page, code included (open it in any browser) |
| `zovegalisib_pkpd_teaching_report.pdf` | A 36-page reading copy: the text, maths, results and charts, with the code left out |
| `figures_teaching/` | The 20 charts (Figures T1 to T20), each as PNG (300 dpi) and PDF |
| `sources/` | Screenshots of the 6 source pages used (Relay deck slides 11 and 16, Shen ACCP 2026, Varkaris ESMO 2026 and AACR 2023, Sisk ISSVA 2026) |
| `fonts/` | The brand fonts, loaded by the notebook (no installation needed) |
| `requirements.txt` | The Python libraries needed |

## How to run

1. Install the libraries once: `pip install -r requirements.txt`.
2. Open `zovegalisib_pkpd_teaching.py` or `.ipynb` in Positron, and choose *Run All*.
3. Keep the `fonts` and `sources` folders next to the notebook.

The run takes about 15 seconds. It was tested with Python 3.11 (NumPy 1.26, pandas 2.1, SciPy 1.11, matplotlib 3.8) and
with Python 3.13 (NumPy 2.5, pandas 3.0 and 3.1, SciPy 1.18, matplotlib 3.11).

Each number in the text was written from a run. The `check(...)` lines stop the run if a quoted number changes. To try
other settings (for example `CV_EXPOSURE` or `SLOPE_PRIOR` in Section 0), set `CHECK_NUMBERS = False` first.

## The steps

| Part | Step | What it builds | Main result |
|---|---|---|---|
| A. PK | 1 | A 24-hour level curve from 7 readings (straight lines; area by trapezoids) | 100 / 300 / 400 mg BID average 1,738 / 4,663 / 7,181 ng/mL |
| | 2 | The shape of one dose (log-scale lines; least-squares half-life) | Half-life 23.0 h |
| | 3 | Doses add up (superposition); build-up to steady state | Day 1 / 3 / 5: 39% / 84% / 96% of steady state |
| | 4 | 400 mg once daily, rebuilt from 400 mg twice daily | Average 3,591 ng/mL with food (exactly half of 400 mg BID) |
| | 5 | Food (divide by 1.5) and the share of the dose taken | Fasted 2,394; 400 mg BID as taken 5,530 |
| | 6 | Level against dose (power line on log scales) | Once daily = 212 mg BID |
| | 7 | 10,000 virtual patients with a 30% log-normal spread | Once daily: 16.2 h a day above IC80, on average |
| B. PD | 8 | The Emax curve; why IC80 = 4 x IC50 | Once daily: 82% of the maximum inhibition |
| C. Exposure-response | 9 | The 20 patients' week-12 results | 2 of 7, 6 of 6, 4 of 7 (300 mg left out of the fit) |
| | 10 | Two inputs on one scale (z-scores) | One step = x 1.68 in level, x 3.83 in lesion volume |
| | 11 | Chance, odds and log-odds; the S-curve | p = 1 / (1 + e^-score) |
| | 12 | The likelihood of one candidate curve, patient by patient | Best curve 3.47 times as likely as a flat one |
| | 13 | The prior: a mild preference for flat slopes | SD 1.5 |
| | 14 | All 41^3 = 68,921 candidates, weighed | Best (a, b, c) = (-0.2, 0.4, -0.6), 0.23% of the weight |
| | 15 | 20,000 curves drawn by weight | A band of plausible curves |
| | 16 | The once-daily forecast | 44.8% (80% range 28% to 62%) |
| | 17 | From a rate to a count at ASH (binomial mixture) | 9 scanned: 2 to 6 responders |
| D. Side effects | 18 | The same tools with one input: dose reductions | Once daily about 29% |

The forecast for all 32 Part 1 patients, the other side effects and the comparison with alpelisib are in the main
report (`zovegalisib_v39`); the notebook's last section says where.

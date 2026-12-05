# Zovegalisib PK/PD model, version 24

Everything for version 24 is in this folder. Version 24 has the same two notebooks as version 23, the **main report**
and the **appendix**, with much fuller explanations and new charts that carry the argument. It also adds a **report
without code**, written like a research commentary, that tells the same story in about 20 pages. The results are
unchanged.

**To read the findings, download `zovegalisib_ash_preview_v24.pdf`** (or the `.html` version, which opens in any
browser). It has the key message, nine numbered arguments with 22 figures, what we do not yet know, a checklist to score
the forecast on 14 December, the method in brief and the sources.

**To run the code, download `zovegalisib_v24_run.zip`** (24 MB): click it in the file list, then the download button
(*Download raw file*) at the top right. It holds both notebooks, saved with all their charts and tables (so they can be
read without running anything), the same code as `.py` files, `requirements.txt`, `fonts/`, `sources/` and
`HOW_TO_RUN.md` with the Mac and Windows steps. All the data are typed into the notebooks, so nothing else is needed.

| File or folder | What it is |
|---|---|
| `zovegalisib_ash_preview_v24.pdf`, `.html` | The report without code: the argument, the figures and the sources (new in version 24) |
| `zovegalisib_v24_run.zip` | Everything needed to run the code, in one download (see above) |
| `zovegalisib_pkpd_model_v24.ipynb` | The main report: summary of the findings, then Sections 0 to 8 |
| `zovegalisib_pkpd_appendix_v24.ipynb` | The appendix: Sections A0 to A12 (version 10 in full, behind the frozen forecast) |
| `zovegalisib_pkpd_model_v24.html`, `zovegalisib_pkpd_appendix_v24.html` | The same notebooks as web pages, with all outputs and the brand fonts; open in any browser |
| `zovegalisib_pkpd_model_v24.py`, `zovegalisib_pkpd_appendix_v24.py` | The same code as plain Python files |
| `requirements.txt` | Libraries needed: `python3 -m pip install -r requirements.txt` (Mac) or `py -m pip install -r requirements.txt` (Windows) |
| `fonts/` | The brand fonts the charts use (Roboto, Roboto Condensed, Merriweather; free fonts under the SIL Open Font License, licences included). The notebooks load them from here, so nothing needs installing |
| `sources/` | Screenshots of the source documents, shown inside the notebooks (31) |
| `figures/` | Every chart as `.png` and `.pdf` (the appendix's charts have an A, e.g. `plot_A2.5`) |
| `*_gen24.csv`, `*_gen10.csv` | Result tables written by the main report (gen24) and the appendix (gen10) |

## The findings in short

**Data and method.** The model forecasts the zovegalisib (RLY-2608) data that Relay will show at ASH on 14 December
2026. It uses only public summary data. The main data are the MRI results of 20 patients, the blood levels on three
twice-daily doses (100, 300 and 400 mg) and one inhibition curve. The model rebuilds one day on 400 mg once daily from
the measured twice-daily curves, adds the differences between patients, and fits a yes/no response model to the 20
patients with a scan. The data set is small, so read every number as a range.

**Exposure.** With food, 400 mg once daily gives an average blood level of about 3,591 ng/mL: the exposure of about
212 mg twice daily, between the 100 mg and 300 mg twice-daily doses. The level is 1.2 times Relay's IC80 line and stays
above it for about 16 hours a day. Without food it falls to about 2,394 ng/mL, below IC80. All of Relay's public
statements on the drug's PK agree with these results.

**Response.** For 400 mg once daily with food, the model gives a week-12 response chance of about 62% (80% range 47% to
75%). The frozen forecast of 2 December is 64% (50% to 77%), and it stays the official forecast. Of the 32 Part 1
patients, about 20 will respond at the first scan, about 25 will have responded by the update and about 22 will have a
confirmed response. Only about 9 once-daily patients will have a scan at the data cut, so 3 to 8 responders of 9 would
fit the forecast.

**Side effects and dose.** Dose reductions rise steeply with exposure: 1 of 11 patients on 100 mg, 4 of 11 on 300 mg
and 7 of 10 on 400 mg twice daily. The model puts the chance of a dose reduction at about 29% on 400 mg once daily,
against 41% on 300 mg twice daily. Counting a dose reduction as heavily as a response, once daily beats 300 mg twice
daily in 79% of draws.

**Against alpelisib.** On paper, counted the same way and at the same ages, the two drugs are within ten points. In
practice zovegalisib is far ahead: only about 12% of Vijoice fills are the 250 mg adult dose, and patients stay on
alpelisib for about 4 months at a time. Of 100 adults who start, about 7 respond on alpelisib at week 24, against about
53 on zovegalisib once daily if patients stay on it as they did in its trial. Lesion size does not explain the headline
gap. The forecast rests most on food and on the size of the once-daily patients' lesions; the model's own choices move
it by about 3 points or less.

## What changed in version 24

- **Fuller text in both notebooks.** Each section now opens with the question it answers, why the question matters and
  what the section does, and ends with what it showed. Charts come with a note on how to read them (in the appendix,
  generated from each chart's own description). A glossary of terms is in Section 0. The text follows ASD-STE100 Simplified
  Technical English loosely.
- **Seven new charts that carry the argument:** the argument in one chart (Plot 0.0), the response by dose arm with what
  small counts can mean (1.1a), how to read the ASH result (3.11), benefit against cost (5.6), the four comparisons with
  alpelisib (6.17), what the forecast rests on (8.2) and, in the appendix, where each frozen number is worked out (A0.2).
- **New built-in checks** for the new charts, and two new findings in Section 8b.
- **A report without code** (`zovegalisib_ash_preview_v24.pdf` and `.html`), about 20 pages, built from the notebooks'
  charts and numbers.
- **Sources** are cited without the names of the brokers whose notes were used, and the screenshots are cropped to the
  cited content.
- **Results unchanged.** Every result table matches version 23 number for number; only source names in three tables'
  text columns changed.

## Tested

Both notebooks were run from the zip in an empty folder, with a Python 3.13 environment installed from
`requirements.txt` (NumPy 2.5, pandas 3.1, SciPy 1.18, matplotlib 3.11): no errors, both built-in check lists pass,
all 220 charts are saved, and all 13 result tables match the build in this folder byte for byte. The computing takes
about 1 minute for the main report and 2.5 minutes for the appendix.

If Positron shows *Error rendering markdown*, the notebook has opened in Positron's new notebook editor: in Settings,
untick `positron.notebook.enabled` and reopen the notebook.

# Zovegalisib PK/PD model, version 25

Everything for version 25 is in this folder. Version 25 makes the once-daily forecast **more conservative**. The main
report's response curve now leaves out the 300 mg twice-daily arm's 6 of 6: its patients had the smallest lesions, and
Relay's CEO has said that the 100% "won't stay at 100% as you get more patients". Once daily with food is read between
the two arms whose blood levels bracket it, 100 mg and 400 mg twice daily: **about 45%** (80% range 28% to 62%), down
from 62%. The earlier estimate is kept in the appendix (new Section A13), with two middle ways.

**To read the findings, download `zovegalisib_ash_preview_v25.pdf`** (or the `.html` version, which opens in any
browser): key message, nine numbered arguments with 23 figures, what we do not yet know, a checklist to score the
forecast on 14 December, the method in brief and the sources.

**To run the code, download `zovegalisib_v25_run.zip`** (24 MB): click it in the file list, then the download button
(*Download raw file*) at the top right. It holds both notebooks, saved with all their charts and tables (so they can be
read without running anything), the same code as `.py` files, `requirements.txt`, `fonts/`, `sources/` and
`HOW_TO_RUN.md` with the Mac and Windows steps. All the data are typed into the notebooks, so nothing else is needed.

| File or folder | What it is |
|---|---|
| `zovegalisib_ash_preview_v25.pdf`, `.html` | The report without code: the argument, the figures and the sources |
| `zovegalisib_v25_run.zip` | Everything needed to run the code, in one download (see above) |
| `zovegalisib_pkpd_model_v25.ipynb` | The main report: summary of the findings, then Sections 0 to 8 |
| `zovegalisib_pkpd_appendix_v25.ipynb` | The appendix: Sections A0 to A12 (version 10 in full, behind the frozen forecast) and A13 (the main report's curve with and without the 300 mg arm) |
| `zovegalisib_pkpd_model_v25.html`, `zovegalisib_pkpd_appendix_v25.html` | The same notebooks as web pages, with all outputs and the brand fonts; open in any browser |
| `zovegalisib_pkpd_model_v25.py`, `zovegalisib_pkpd_appendix_v25.py` | The same code as plain Python files |
| `requirements.txt` | Libraries needed: `python3 -m pip install -r requirements.txt` (Mac) or `py -m pip install -r requirements.txt` (Windows) |
| `fonts/` | The brand fonts the charts use (Roboto, Roboto Condensed, Merriweather; free fonts under the SIL Open Font License, licences included). The notebooks load them from here, so nothing needs installing |
| `sources/` | Screenshots of the source documents, shown inside the notebooks (34) |
| `figures/` | Every chart as `.png` and `.pdf` (the appendix's charts have an A, e.g. `plot_A2.5`) |
| `*_gen25.csv`, `*_gen10.csv` | Result tables written by the main report (gen25) and the appendix (gen10) |

## The forecast

| What Relay will report at ASH | Version 25 | 80% range | With the 300 mg arm (v24) | Frozen, 2 December |
|---|---|---|---|---|
| Part 1: responders at the first scan (of 32) | 17.8 | 15 to 20 | 19.6 | 19.6 |
| Part 1: ever responded by the update | 24.3 | 21 to 27 | 25.5 | 25.1 |
| Part 1: confirmed by the update | 20.4 | 17 to 23 | 21.9 | 21.9 |
| 400 mg once daily with food: week-12 response | 45% | 28% to 62% | 62% | 64% |
| 400 mg once daily: responders if 10 are evaluable | 4.5 | 2 to 7 | 6.1 | 6.4 |

With the 300 mg patients at half weight the once-daily forecast is 55%; a 50:50 mix of the two curves gives 53%
(Appendix A13). At ASH about 9 once-daily patients should have a scan, and 2 to 6 responders among them fit the forecast.
The frozen forecast is kept as the record of what was predicted before the data.

## What changed in version 25

- **Response curve without the 300 mg arm** (main report, Section 3b): fitted to the 14 patients of the 100 mg and
  400 mg arms and read at their lesion sizes. Why: the 6 of 6 sits above both neighbours, its lesions were the smallest
  (median 0.2 L against 0.8 to 0.9 L), and management does not expect it to hold (two new transcript screenshots).
- **Part 1** (Section 4a): the 5 unscanned 300 mg patients respond with the curve's chance at 300 mg (about 50%)
  instead of borrowing from the 6 of 6 (87%); switch `NEW_300_FROM_CURVE` restores the old rule.
- **Appendix A13**: the curve with the 300 mg arm in full (v24, 62%), at half weight (55%) and a 50:50 mix (53%), with
  two charts.
- **Charts**: Plot 2.14 adds 100 mg twice daily and a dashed line at the daily AUC of a patient held at IC80 all day
  (in place of the percentile lines); Plot 2.15 adds the 100 mg overlaps; Plot 4.3 draws its lines at 18 and 19 of 32
  with whole-number ticks; Plot 3.2 shows both curves; Plot 6.9 is rebased on the forecast's lesion sizes; Plot 8.2 adds
  the 300 mg choice; Plots 3.6, 3.7 and 8.1 have wider axes. A switch `SHOW_400_BID` in Section 0b leaves 400 mg twice
  daily out of the regimen charts; the report's figures are drawn with it off, the notebooks with it on.
- **Natural history**: the full text of Fraissenon et al. 2026 is now cited: in 30 untreated patients every target
  lesion grew and none shrank, so a 20% fall is a drug effect.
- **Unchanged**: the appendix's version-10 results (all gen10 tables byte for byte) and the frozen forecast.

## Tested

Both notebooks were run from the zip in an empty folder, with a Python 3.13 environment installed from
`requirements.txt` (NumPy 2.5, pandas 3.1, SciPy 1.18, matplotlib 3.11): no errors, all built-in checks pass (main
report, A11 and A13), all 222 charts are saved, and all 13 result tables match the build in this folder byte for byte.

If Positron shows *Error rendering markdown*, the notebook has opened in Positron's new notebook editor: in Settings,
untick `positron.notebook.enabled` and reopen the notebook.

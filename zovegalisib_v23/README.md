# Zovegalisib PK/PD model, version 23

Everything for version 23 is in this folder. Version 23 is two notebooks again: the **main report** and the
**appendix**. Each runs on its own.

**To run the code, download `zovegalisib_v23_run.zip`** (23 MB): click it in the file list, then the download button
(*Download raw file*) at the top right. It holds both notebooks, saved with all their charts and tables (so they can be
read without running anything), the same code as `.py` files, `requirements.txt`, `fonts/`, `sources/` and
`HOW_TO_RUN.md` with the Mac and Windows steps. All the data are typed into the notebooks, so nothing else is needed.
To read the results in a browser, download the `.html` files below.

| File or folder | What it is |
|---|---|
| `zovegalisib_v23_run.zip` | Everything needed to run the code, in one download (see above) |
| `zovegalisib_pkpd_model_v23.ipynb` | The main report: summary of the findings, then Sections 0 to 8 |
| `zovegalisib_pkpd_appendix_v23.ipynb` | The appendix: Sections A0 to A12 (version 10 in full, behind the frozen forecast) |
| `zovegalisib_pkpd_model_v23.html`, `zovegalisib_pkpd_appendix_v23.html` | The same notebooks as web pages, with all outputs and the brand fonts; open in any browser |
| `zovegalisib_pkpd_model_v23.py`, `zovegalisib_pkpd_appendix_v23.py` | The same code as plain Python files |
| `requirements.txt` | Libraries needed: `python3 -m pip install -r requirements.txt` (Mac) or `py -m pip install -r requirements.txt` (Windows) |
| `fonts/` | The brand fonts the charts use (Roboto, Roboto Condensed, Merriweather; free fonts under the SIL Open Font License, licences included). The notebooks load them from here, so nothing needs installing |
| `sources/` | Screenshots of the source documents, shown inside the notebooks (31) |
| `figures/` | Every chart as `.png` and `.pdf` (the appendix's charts have an A, e.g. `plot_A2.5`) |
| `*_gen23.csv`, `*_gen10.csv` | Result tables written by the main report (gen23) and the appendix (gen10) |

## The findings in short

**Data and method.** The model forecasts the zovegalisib (RLY-2608) data that Relay will show at ASH on 14 December
2026. It uses only public summary data. The main data are the MRI results of 20 patients, the blood levels on three
twice-daily doses (100, 300 and 400 mg) and one inhibition curve. The model has five steps. It rebuilds one day on
400 mg once daily from the measured twice-daily curves, and it adds the differences between patients. Then it fits a
yes/no response model to the 20 patients with a scan. The data set is small, so read every number as a range.

**Exposure.** With food, 400 mg once daily gives an average blood level of about 3,591 ng/mL. This is the same exposure
as about 212 mg twice daily, so once daily falls between the 100 mg and 300 mg twice-daily doses. The level is 1.2
times Relay's IC80 line, and it stays above that line for about 16 hours each day. Without food, the level falls to
about 2,394 ng/mL, which is below IC80. Each regimen gets to steady state in about one week. All of Relay's public
statements on the drug's PK agree with these results.

**Response.** For 400 mg once daily with food, the model gives a week-12 response chance of about 62% (80% range: 47%
to 75%). The frozen forecast of 2 December is 64% (50% to 77%), and it stays the official forecast. Of the 32 Part 1
patients, about 20 will respond at the first scan, about 25 will have responded by the update, and about 22 will have
a confirmed response. Only about 9 once-daily patients will have a scan at the data cut. Thus their observed rate can
be anywhere from about 33% to 88% (80% range).

**Side effects and dose.** Side effects increase with exposure. Dose reductions occurred in 1 of 11 patients on 100 mg,
4 of 11 on 300 mg and 7 of 10 on 400 mg twice daily. The model puts the chance of a dose reduction at about 29% on
400 mg once daily, against 41% on 300 mg twice daily. A dose reduction is not the same as dose intensity: the median
dose intensity of 99% at 300 mg shows only the middle patient, so it does not show the 4 patients with a cut. If that
arm took only 90% of its dose, the once-daily forecast changes by +0.6 points. The rate of high blood sugar at 300 mg
is probably too high, because 6 of the 8 patients with pre-diabetes were in that arm.

**Against alpelisib.** On paper, zovegalisib once daily and alpelisib at its full adult dose give similar response
rates. In practice, zovegalisib is far ahead. Only about 12% of Vijoice fills are the 250 mg adult dose, and the
prescription data show that patients stay on alpelisib for only about 4 months at a time. Of 100 adults who start,
about 7 respond on alpelisib at week 24, against about 53 on zovegalisib once daily if patients stay on it as they did
in its trial. Lesion size does not explain the main difference, because the median lesions were about the same size
(0.65 L for zovegalisib, 0.73 L for alpelisib). The 15% regulatory bar needs only 7 responders of 20. The main limits
are the small number of patients and the use of summary data only.

## What changed in version 23

- **Two notebooks again.** The appendix (Sections A0 to A12) is back in a notebook of its own. Kept in one file
  (versions 19 to 22), the notebook had 539 cells and 238 charts: slow to open and run, and too large for Positron's
  newer notebook editor, which gives each text cell 5 seconds to draw. Both notebooks start with the same Section 0 (one
  shared block), so the appendix runs on its own and gives the same results as before.
- **Summary of the findings** at the top of the main report (above).
- **Dose cuts against dose intensity** (new part of Section 5a, Plots 5.1a to 5.1c): why 4 of 11 patients with a dose
  reduction at 300 mg fits a median dose intensity of 99%, what is known about whether the cuts were temporary (with
  screenshots of the 19 May 2026 call transcript), and a check that the once-daily forecast barely moves (+0.6 points)
  if the 300 mg arm took 90% of its dose.
- **Charts:** titles are centred, and each chart is saved as `.png` and `.pdf` only (no `.svg`; add `"svg"` to
  `PLOT_FORMATS` in Section 0b to get it back).
- **No pandas warning** under three tables with pandas 3.1.
- **Results unchanged.** Every result table is identical to version 22.

## Tested

Both notebooks were run from the zip in an empty folder, with a new Python 3.13 environment installed from
`requirements.txt` (NumPy 2.5, pandas 3.1, SciPy 1.18, matplotlib 3.11): no errors or warnings, both built-in check lists
pass, all 213 charts are saved, and all 13 result tables match version 22 byte for byte. The computing takes about 1
minute for the main report and 2.5 minutes for the appendix.

If Positron shows *Error rendering markdown*, the notebook has opened in Positron's new notebook editor: in Settings,
untick `positron.notebook.enabled` and reopen the notebook.

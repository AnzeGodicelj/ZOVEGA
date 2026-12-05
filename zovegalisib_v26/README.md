# Zovegalisib PK/PD model, version 26

Everything for version 26 is in this folder. The forecast numbers are those of version 25: once daily with food
**about 45%** at week 12 (80% range 28% to 62%), read between the 100 mg and 400 mg twice-daily arms, with the 300 mg
arm's 6 of 6 left out of the response curve. Version 26 adds explanations and checks that were asked for, and some of
them change how the comparisons should be read (below).

**To read the findings, download `zovegalisib_ash_preview_v26.pdf`** (or the `.html` version, which opens in any
browser): key message, nine numbered arguments with 30 figures, what we do not yet know, a checklist to score the
forecast on 14 December, the method in brief and the sources.

**To run the code, download `zovegalisib_v26_run.zip`** (25 MB): click it in the file list, then the download button
(*Download raw file*) at the top right. It holds both notebooks, saved with all their charts and tables (so they can be
read without running anything), the same code as `.py` files, `requirements.txt`, `fonts/`, `sources/` and
`HOW_TO_RUN.md` with the Mac and Windows steps. All the data are typed into the notebooks, so nothing else is needed.

| File or folder | What it is |
|---|---|
| `zovegalisib_ash_preview_v26.pdf`, `.html` | The report without code: the argument, the figures and the sources |
| `zovegalisib_full_report_v26.pdf`, `.html` | The whole main notebook as a report without code (118 pages): every section's text, chart, table and printed result, the source screenshots where they are used, clickable links to the primary sources, and a list of every linked reference at the end |
| `zovegalisib_appendix_report_v26.pdf`, `.html` | The same for the appendix notebook (179 pages) |
| `zovegalisib_v26_run.zip` | Everything needed to run the code, in one download (see above) |
| `zovegalisib_pkpd_model_v26.ipynb` | The main report: summary of the findings, then Sections 0 to 8 |
| `zovegalisib_pkpd_appendix_v26.ipynb` | The appendix: Sections A0 to A12 (version 10 in full, behind the frozen forecast) and A13 (the main report's curve with and without the 300 mg arm) |
| `zovegalisib_pkpd_model_v26.html`, `zovegalisib_pkpd_appendix_v26.html` | The same notebooks as web pages, with all outputs and the brand fonts; open in any browser |
| `zovegalisib_pkpd_model_v26.py`, `zovegalisib_pkpd_appendix_v26.py` | The same code as plain Python files |
| `requirements.txt` | Libraries needed: `python3 -m pip install -r requirements.txt` (Mac) or `py -m pip install -r requirements.txt` (Windows) |
| `fonts/` | The brand fonts the charts use (Roboto, Roboto Condensed, Merriweather; free fonts under the SIL Open Font License, licences included). The notebooks load them from here, so nothing needs installing |
| `sources/` | Screenshots of the source documents, shown inside the notebooks (36) |
| `figures/` | Every chart as `.png` and `.pdf` (the appendix's charts have an A, e.g. `plot_A2.5`) |
| `*_gen25.csv`, `*_gen10.csv` | Result tables written by the main report and the appendix. The model did not change in version 26, so the tables keep their version 25 and version 10 names and contents |

## The forecast (unchanged from version 25)

| What Relay will report at ASH | Version 26 | 80% range | Same model, 300 mg arm in | Frozen forecast, 2 December |
|---|---|---|---|---|
| Part 1: responders at the first scan (of 32) | 17.8 | 15 to 20 | 19.6 | 19.6 |
| Part 1: ever responded by the update | 24.3 | 21 to 27 | 25.5 | 25.1 |
| Part 1: confirmed by the update | 20.4 | 17 to 23 | 21.9 | 21.9 |
| 400 mg once daily with food: week-12 response | 45% | 28% to 62% | 62% | 64% |
| 400 mg once daily: responders if 10 are evaluable | 4.5 | 2 to 7 | 6.1 | 6.4 |

The **frozen forecast** is the forecast written down on 2 December 2026, before the data, and not changed since, so that
it can be scored fairly. Each count is the average over 20,000 simulated worlds, and the 80% range is the middle 80% of
those worlds.

## What changed in version 26

- **How the drug behaves in the blood.** New Plot 1.3a: one 600 mg dose in healthy volunteers rises for about 4 hours
  and then halves about once a day, with little fall between hours 12 and 24. The report has a new opening part for
  Argument 2 with five charts: one dose, once against twice daily, build-up to steady state, the measured day-15 levels,
  and how the once-daily day is rebuilt from the measured 400 mg twice-daily curve.
- **400 mg arm as taken.** The 400 mg arm sits at its level as taken: 7,181 ng/mL measured × 77% median dose taken =
  5,530 ng/mL (daily AUC 132,710 rather than 172,350 ng·h/mL). A new table in Section 3b: across shares of 65% to 100%
  the once-daily forecast moves only between 47% and 42%.
- **About 9 scanned once-daily patients** (Section 3h): the three assumptions (cohort opened mid-May; about 4 patients
  a month; data cut mid-September to mid-November) and a table by enrolment rate and cut date. A broker note expects
  about 10.
- **PROS against LM** (Section 3b): 9 of 15 PROS and 3 of 4 LM patients responded. The three LM responders were all on
  300 mg with lesions of 0.1 to 0.2 L, and blood level and lesion size alone predict about 3, so there is no sign of a
  difference by diagnosis. Two transcript screenshots added.
- **Net benefit on depth** (Section 5, Plot 5.6a): median and mean week-12 shrinkage by regimen against the chance of a
  dose cut, with lines of equal net benefit. Once daily (about -5) trails 100 mg (+3) and 300 mg as measured (+3); it
  leads 300 mg only if that arm's depth is set where the 100 mg and 400 mg arms predict (-14).
- **Alpelisib numbers made specific** (report, Argument 6): a table of the 60%, 27%, 38%, 50% and 52% with each
  number's patients, time point, counting rule and source; the medians 0.65 L (zovegalisib's 20 scanned patients) and
  735 mL (alpelisib's 37 label patients).
- **Size for size** (Section 6b, Plot 6.9 now marks alpelisib's rates): with every once-daily lesion scaled to the
  2.1 L median of alpelisib's adults, the forecast is about 35%, below the 56% (5 of 9) of adults on alpelisib's full
  250 mg dose at week 24 (ahead in 18% of draws); with the adults' sizes rebuilt from their range, 45% (29%).
- **Week 12 against week 24** (Section 6b, Plot 6.7a): from the FDA review's Table 21, alpelisib's EPIK-P1 median change
  in lesion volume was -17% at week 12 (18 patients; adults on 250 mg -19%, 4 patients) and did not deepen by week 24;
  zovegalisib's was -27% at week 12, and its lesions kept shrinking (-38% to -54% for the 8 with two scans). So the
  week-12 against week-24 comparison does not flatter zovegalisib.
- **Glossary**: "simulated world" and a clearer "frozen forecast".
- **Full reports without code**: `zovegalisib_full_report_v26` and `zovegalisib_appendix_report_v26` (PDF and HTML)
  turn the executed notebooks into reports in the style of the ASH preview, with the equations of Section 0d set as
  formulas. Private sources (broker notes, conference transcripts) appear only as screenshots; public ones also as links.
- **Fix**: in versions 25 and earlier, the "What changed" note at the top of the main notebook ran into the first cell of
  Section 0 (a missing line break in the code that builds the notebook). Fixed.

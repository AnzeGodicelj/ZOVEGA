# Zovegalisib PK/PD model, version 28

Everything for version 28 is in this folder. The forecast is unchanged: 400 mg once daily with food, **about 45%** at
week 12 (80% range 28% to 62%), read between the 100 mg and 400 mg twice-daily arms, with the 300 mg arm's 6 of 6 left
out of the response curve. Version 28 puts the model beside what Part 1 observed, arm by arm, and adds screenshots of
the FDA review of Vijoice.

**To read the findings:**

| File | What it is |
|---|---|
| `zovegalisib_ash_preview_v28.pdf`, `.html` | **The ASH preview** (16 pages): 8 figures, from exposure to the response forecast with its lesion-size caveat, the comparison with alpelisib, and what ASH and later data may show. Made from `ash_preview_v28.ipynb` |
| `zovegalisib_full_report_v28.pdf`, `.html` | The whole main notebook as a report without code (137 pages): each section opens with a summary, every chart has its title and legend under it, source screenshots where they are used, and every linked primary source listed at the end |
| `zovegalisib_appendix_report_v28.pdf`, `.html` | The same for the appendix notebook (191 pages) |

**To run or change the code, download `zovegalisib_v28_run.zip`** (33 MB): click it in the file list, then the
download button (*Download raw file*). It holds all three notebooks, saved with their charts and tables, the same code
as `.py` files, `requirements.txt`, `fonts/`, `sources/` and `HOW_TO_RUN.md` with the Mac and Windows steps.

| File or folder | What it is |
|---|---|
| `ash_preview_v28.ipynb` | The ASH preview as a standalone notebook with editable code: its own data, the PK rebuild, the response curve, the forecast and the 8 figures. Its last cell checks that its numbers match the main report |
| `zovegalisib_pkpd_model_v28.ipynb` | The main report: summary of the findings, then Sections 0 to 8 |
| `zovegalisib_pkpd_appendix_v28.ipynb` | The appendix: Sections A0 to A12 (version 10 in full, behind the frozen forecast) and A13 (the main report's curve with and without the 300 mg arm) |
| `*.html` (same names) | The notebooks as web pages, with all outputs |
| `*.py` (same names) | The same code as plain Python files |
| `figures/` | Every chart of the main report and the appendix, as PNG (300 dpi) and PDF |
| `figures_preview/` | The 8 figures of the ASH preview, as PNG (300 dpi) and PDF |
| `sources/` | Screenshots of the source documents (47), shown inside the notebooks |
| `fonts/` | The brand fonts the charts use (SIL Open Font License; licences included) |
| `*_gen25.csv`, `*_gen10.csv` | Result tables. The model did not change, so they keep their version 25 and version 10 names |

## What changed in version 28

- **Observed against modelled, arm by arm (Plot 3.3a; preview Figure 6).** Beside each Part 1 arm's observed count and
  its exact 95% range, the chart now shows the rate the model gives for that arm at its own lesion sizes: the centre (open
  diamond), the 80% range (thick line) and the 95% range (thin line). A table under the chart gives the same numbers:

  | Arm | Observed (exact 95% range) | Model: centre (80% range; 95% range) | In the fit |
  |---|---|---|---|
  | 100 mg BID | 2 of 7, 29% (4% to 71%) | 30% (12% to 51%; 6% to 62%) | yes |
  | 300 mg BID | 6 of 6, 100% (54% to 100%) | 60% (38% to 77%; 27% to 84%) | no |
  | 400 mg BID | 4 of 7, 57% (18% to 90%) | 56% (34% to 77%; 23% to 86%) | yes |
  | 400 mg QD with food | (to be read out) | 45% (28% to 62%) | forecast |

  The curve matches the two arms it is fitted to. For 300 mg it predicts 60%, well below the 6 of 6 seen: this is the
  conservative choice of leaving that arm out. Plot 1.1a's legend points to Plot 3.3a.
- **FDA review screenshots.** The FDA's multidisciplinary review of Vijoice (NDA 215039) is now shown where it is used:
  Table 7 (by age, printed p. 58) and Table 19 (the label's 10 of 37, p. 90) in 6a; Table 21 (lesion volume at weeks 12
  and 24, p. 93) and the review's remark on week 12 (p. 59) in the week-12 part of 6b; the dose changes (p. 52) in 6c;
  Tables 11 (p. 78) and 27 (p. 123) in 6e. Every typed-in value was checked against the tables. The preview's Sources
  section adds Tables 7 and 21.
- **Week-12 wording.** The review says EPIK-P1 had too little data on responses at week 12 to tell whether a response can
  be seen by then; the report now says exactly that (it said "too few week-12 scans"), and adds the review's note that
  clinical improvement was seen by day 90 in the earlier compassionate-use programme.
- No forecast number changes.

## What changed in version 27

- **Chart titles moved under the charts.** No chart has a title inside the picture any more. The title and a legend are
  printed under each chart as text that can be copied, in the notebooks and in all three reports. The PNG files are 300
  dots per inch.
- **IC50 lines** beside the IC80 lines on the PK charts (Plots 1.3a, 2.2, 2.3, 2.5, 2.6, 2.9 and 2.14).
- **10,000 virtual patients** per regimen for the spread of exposure between patients (was 1,000). Shares move by less
  than 0.2 points. The appendix (the frozen version 10 analysis) is unchanged.
- **Plot 3.3a**: Plot 1.1a (response rate by arm) with the once-daily forecast added, after the forecast is made.
- **Lesion size is explicit.** The response curve gives each lesion its own chance of response: at the same blood level,
  a lesion ten times as large has about a quarter of the odds of responding (80% range 0.05 to 1.4). On once daily with
  food the chance runs from about 68% for a 0.1 L lesion to 23% for 10 L. Section 3b of the main report and Figure 5 of
  the preview say so plainly, with what follows from it.
- **Alpelisib primary sources**: screenshots of the EPIK-P1 paper (Canaud et al., *Genet Med* 2023: 12 of 32, 5 of 9
  adults, median change -9.0% at week 24) and the FDA approval summary (Singh et al., *Clin Cancer Res* 2024: the label's
  10 of 37, the week-24 waterfall). The FDA review itself could not be downloaded here (the FDA site blocks automated
  downloads), so Tables 7 and 21 are still typed from its text.
- **Section 0d equations** (steps 4 and 5) split onto single lines, so every notebook app shows them.
- **Full reports**: an "In brief" box at the top of each section, a "How to read this report" box, captions under charts.
- **New standalone ASH preview notebook** (`ash_preview_v27.ipynb`), from which the preview PDF is made.

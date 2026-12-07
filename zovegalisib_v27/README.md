# Zovegalisib PK/PD model, version 27

Everything for version 27 is in this folder. The forecast is unchanged: 400 mg once daily with food, **about 45%** at
week 12 (80% range 28% to 62%), read between the 100 mg and 400 mg twice-daily arms, with the 300 mg arm's 6 of 6 left
out of the response curve. Version 27 is about clarity and presentation.

**To read the findings:**

| File | What it is |
|---|---|
| `zovegalisib_ash_preview_v27.pdf`, `.html` | **The ASH preview** (14 pages): 8 figures, from exposure to the response forecast with its lesion-size caveat, the comparison with alpelisib, and what ASH and later data may show. Made from `ash_preview_v27.ipynb` |
| `zovegalisib_full_report_v27.pdf`, `.html` | The whole main notebook as a report without code (135 pages): each section opens with a summary, every chart has its title and legend under it, source screenshots where they are used, and every linked primary source listed at the end |
| `zovegalisib_appendix_report_v27.pdf`, `.html` | The same for the appendix notebook (191 pages) |

**To run or change the code, download `zovegalisib_v27_run.zip`** (31 MB): click it in the file list, then the
download button (*Download raw file*). It holds all three notebooks, saved with their charts and tables, the same code
as `.py` files, `requirements.txt`, `fonts/`, `sources/` and `HOW_TO_RUN.md` with the Mac and Windows steps.

| File or folder | What it is |
|---|---|
| `ash_preview_v27.ipynb` | **New.** The ASH preview as a standalone notebook with editable code: its own data, the PK rebuild, the response curve, the forecast and the 8 figures. Its last cell checks that its numbers match the main report |
| `zovegalisib_pkpd_model_v27.ipynb` | The main report: summary of the findings, then Sections 0 to 8 |
| `zovegalisib_pkpd_appendix_v27.ipynb` | The appendix: Sections A0 to A12 (version 10 in full, behind the frozen forecast) and A13 (the main report's curve with and without the 300 mg arm) |
| `*.html` (same names) | The notebooks as web pages, with all outputs |
| `*.py` (same names) | The same code as plain Python files |
| `figures/` | Every chart of the main report and the appendix, as PNG (300 dpi) and PDF |
| `figures_preview/` | The 8 figures of the ASH preview, as PNG (300 dpi) and PDF |
| `sources/` | Screenshots of the source documents (40), shown inside the notebooks |
| `fonts/` | The brand fonts the charts use (SIL Open Font License; licences included) |
| `*_gen25.csv`, `*_gen10.csv` | Result tables. The model did not change, so they keep their version 25 and version 10 names |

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

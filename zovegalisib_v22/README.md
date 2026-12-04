# Zovegalisib PK/PD model, version 22

Everything for version 22 is in this folder.

**To run the code, download `zovegalisib_v22_run.zip`** (23 MB): click it in the file list, then the download button
(*Download raw file*) at the top right. It holds the notebook (saved with all its charts and tables, so it can be read
without running anything), the same code as a `.py`, `requirements.txt`, `fonts/`, `sources/` and `HOW_TO_RUN.md` with
the Mac and Windows steps. All the data are typed into the notebook, so nothing else is needed. The `.html` file below
shows the same notebook in any browser.

If Positron shows *Error rendering markdown*, the notebook has opened in Positron's new notebook editor, which is still
being tested: in Settings, untick `positron.notebook.enabled` and reopen the notebook.

| File or folder | What it is |
|---|---|
| `zovegalisib_v22_run.zip` | Everything needed to run the code, in one download (see above) |
| `zovegalisib_pkpd_model_v22.ipynb` | The notebook: main report (Sections 0 to 8), then the appendix (Sections A0 to A12) |
| `zovegalisib_pkpd_model_v22.html` | The same notebook as a web page, with all outputs and the brand fonts; opens in any browser |
| `zovegalisib_pkpd_model_v22.py` | The same code as a plain Python file |
| `requirements.txt` | Libraries needed: `py -m pip install -r requirements.txt` |
| `fonts/` | The brand fonts the charts use (Roboto, Roboto Condensed, Merriweather; free fonts under the SIL Open Font License, licences included). The notebook loads them from here, so nothing needs installing |
| `sources/` | Screenshots of the source documents, shown inside the notebook |
| `figures/` | Every chart as `.png`, `.pdf` and `.svg` (the appendix's charts have an A, e.g. `plot_A2.5`) |
| `*_gen22.csv`, `*_gen10.csv` | Result tables written by the main report (gen22) and the appendix (gen10) |

## Running it on Windows

1. Install Python 3.11 or later from python.org (tick *Add python.exe to PATH* in the installer).
2. Download `zovegalisib_v22_run.zip` and unzip it (right-click, *Extract All...*). Keep `fonts/` and `sources/` next to
   the notebook.
3. Open a terminal in the unzipped folder (File Explorer: right-click the folder, *Open in Terminal*) and run
   `py -m pip install -r requirements.txt`.
4. Open the notebook in Positron, VS Code or JupyterLab (`py -m jupyter lab`) and run all cells. A full run takes about
   four minutes and rewrites `figures/` and the tables.

The first code cells print the fonts in use and whether `fonts/` and `sources/` were found. To edit the `.svg` or
`.pdf` charts with the brand fonts in Illustrator or PowerPoint, install the fonts once: right-click each `.ttf` file in
`fonts/`, then *Install*.

## What changed in version 22

- **P11 in the waterfall (Plots 1.1 and A1.1).** The bars now show each patient's best change *by the 15 April cutoff*,
  as on Relay's waterfall. P11's -53% comes from its case-study slide, a scan taken after the cutoff that is not in the
  ISSVA table; it had been drawn as its bar. Its bar is now its week-12 value, -31.4%, with the -53% as a separate open
  dot. All other patients' values were checked again against the ISSVA table and match it.
- **Once daily fasted left out of the charts.** ReInspire's once-daily patients take the drug with food, so charts no
  longer draw the 400 mg once-daily fasted projection (setting `SHOW_FASTED = False` in Section 0b; set it to `True` to
  draw it again). The fasted numbers stay in the tables, and the charts of published fasted data, which show the model
  matching them (Sections A1 and A2), are unchanged.
- **Results unchanged.** Every result table is identical to version 21.

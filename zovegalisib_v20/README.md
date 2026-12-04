# Zovegalisib PK/PD model, version 20

Everything for version 20 is in this folder.

| File or folder | What it is |
|---|---|
| `zovegalisib_pkpd_model_v20.ipynb` | The notebook: main report (Sections 0 to 8), then the appendix (Sections A0 to A12) |
| `zovegalisib_pkpd_model_v20.html` | The same notebook as a web page, with all outputs and the brand fonts; opens in any browser |
| `zovegalisib_pkpd_model_v20.py` | The same code as a plain Python file |
| `requirements.txt` | Libraries needed: `py -m pip install -r requirements.txt` |
| `fonts/` | The brand fonts the charts use (Roboto, Roboto Condensed, Merriweather; free fonts under the SIL Open Font License, licences included). The notebook loads them from here, so nothing needs installing |
| `sources/` | Screenshots of the source documents, shown inside the notebook |
| `figures/` | Every chart as `.png`, `.pdf` and `.svg` (the appendix's charts have an A, e.g. `plot_A2.5`) |
| `*_gen20.csv`, `*_gen10.csv` | Result tables written by the main report (gen20) and the appendix (gen10) |

## Running it on Windows

1. Install Python 3.11 or later from python.org (tick *Add python.exe to PATH* in the installer).
2. Download this folder and keep `fonts/` and `sources/` next to the notebook.
3. Open a terminal in the folder (File Explorer: right-click the folder, *Open in Terminal*) and run
   `py -m pip install -r requirements.txt`.
4. Open the notebook in Positron, VS Code or JupyterLab (`py -m jupyter lab`) and run all cells. A full run takes about
   four minutes and rewrites `figures/` and the tables.

The first code cells print the fonts in use and whether `fonts/` and `sources/` were found. To edit the `.svg` or
`.pdf` charts with the brand fonts in Illustrator or PowerPoint, install the fonts once: right-click each `.ttf` file in
`fonts/`, then *Install*.

## What changed in version 20

- **Brand style.** Every chart follows the Guggenheim brand guidelines: the ten chart colours in their fixed order
  (zovegalisib in Velvet Plum, alpelisib in Stone Gold), tonal shades for doses, Roboto Condensed text, Merriweather
  Black titles, Medium Grey axis text, and charts drawn at the size they are pasted (6.5 x 3.7 inches, 7 to 9 pt
  text). All of it is set in Section 0b, with the alternatives listed. The web page uses the same fonts and colours.
- **Sources checked with the new connectors.** EPIK-P2's alpelisib numbers now come from the results posted on
  ClinicalTrials.gov (adults 9 of 54 confirmed, not "17% of 56"; children 13 of 56; no responders on placebo). The
  ReInspire registry entry is summarised in 7c. Section 8c lists the published papers with DOIs checked against Crossref.
- **New checks.** The notebook's exact confidence interval reproduces the intervals Novartis posted for EPIK-P2 (7c).
  The EPIK-P2 placebo arm caps MRI reading error at about 10% (appendix A6f). New checks confirm that every file name is
  valid on Windows.
- **Simpler code.** The appendix's duplicate style block is gone; it uses Section 0b.
- **Results unchanged.** Every result table is identical to version 19.

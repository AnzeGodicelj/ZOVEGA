# Zovegalisib PK/PD model, version 21

Everything for version 21 is in this folder.

| File or folder | What it is |
|---|---|
| `zovegalisib_pkpd_model_v21.ipynb` | The notebook: main report (Sections 0 to 8), then the appendix (Sections A0 to A12) |
| `zovegalisib_pkpd_model_v21.html` | The same notebook as a web page, with all outputs and the brand fonts; opens in any browser |
| `zovegalisib_pkpd_model_v21.py` | The same code as a plain Python file |
| `requirements.txt` | Libraries needed: `py -m pip install -r requirements.txt` |
| `fonts/` | The brand fonts the charts use (Roboto, Roboto Condensed, Merriweather; free fonts under the SIL Open Font License, licences included). The notebook loads them from here, so nothing needs installing |
| `sources/` | Screenshots of the source documents, shown inside the notebook |
| `figures/` | Every chart as `.png`, `.pdf` and `.svg` (the appendix's charts have an A, e.g. `plot_A2.5`) |
| `*_gen21.csv`, `*_gen10.csv` | Result tables written by the main report (gen21) and the appendix (gen10) |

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

## What changed in version 21

- **Is the size effect really blood level in disguise?** A new part of the bear-case section, *Claim 2, continued*
  (Section 6b, Plots 6.6a to 6.6e). The 300 mg arm had the smallest lesions and the 100 mg arm the largest, so
  "small lesions do better" could partly be "more drug does better". The new part:
  - shows with a toy example how this can fake a size effect, and how fitting blood level and size together removes it;
  - fits both on the 20 patients: a tenfold larger lesion shrinks about 16 points less at week 12, against 20 with
    size alone, and each patient's change is restated at the once-daily blood level (Plot 6.6c);
  - counts responders by size band against what blood level alone predicts: 7 against about 5 under 0.5 L (Plot 6.6d);
  - checks without any model, comparing only patients on the same dose: size barely separates responders;
  - refits the size effect six ways (log-scale outcome, inhibition, interaction, median regression, within arm): all
    agree that larger lesions shrink less (Plot 6.6e).
- **Results unchanged.** Every result table is identical to version 20.

Version 20 added the brand style, the Windows-ready fonts and the checked sources; see its folder.

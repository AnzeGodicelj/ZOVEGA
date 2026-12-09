# How to run

You need Python 3.9 or later.

1. Unzip the folder and open a terminal inside it.
2. Install the packages:

   ```
   pip install -r requirements.txt
   ```

3. Either open the notebook:

   ```
   jupyter notebook zovegalisib_vs_tersolisib_sabcs2026.ipynb
   ```

   and choose Run All (each chart appears under its cell, after its source screenshots), or run the script:

   ```
   python zovegalisib_vs_tersolisib_sabcs2026.py
   ```

Both read `screenshots/` and `fonts/` and rewrite the nine charts in `figures_main/` at 600 dpi; the script prints each chart's caption and source line. It takes well under a minute.

The notebook already holds its outputs, so you can read it, charts included, without running anything.

The first lines print "figure helpers not loaded (normal outside Claude Science)". That is expected: it only skips an automatic layout check that runs inside Claude Science. The charts are drawn the same way.

If the charts come out in a different font, matplotlib has an old font cache: delete the folder that `python -c "import matplotlib; print(matplotlib.get_cachedir())"` prints, then run again.

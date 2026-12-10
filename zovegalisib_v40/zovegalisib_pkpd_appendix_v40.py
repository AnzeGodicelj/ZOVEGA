# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Zovegalisib PK/PD model, appendix (version 40): the full analysis of version 10, Sections A0 to A12, the main report's alternative curves (A13), how its ranges are calculated (A14), and maps of blood level and lesion size (A15)
#
# **What this appendix is.** The main report, `zovegalisib_pkpd_model_v40.ipynb`, makes one argument with one model per
# step. This appendix keeps everything behind it: every alternative model, every sensitivity test and side analysis, and
# the machinery that produced the **frozen forecast** of 2 December 2026 (first scan 19.6 of 32; ever responded 25.1;
# confirmed 21.9; 64% for 400 mg once daily with food; 6.4 of 10). Its analysis and numbers are those of version 10.
#
# **Why it is kept.** A forecast should show what was tried and set aside, not only what was kept. Many choices in the
# main report (one response model instead of ten, one rebuild of the once-daily day instead of four, one reading of IC80
# instead of three) are justified here: the alternatives were run, and they move the answer little. Where an alternative
# *does* move the answer, this appendix shows by how much.
#
# **How to use it.** There are six ways in:
#
# 1. **To check a number in the main report**, find its section in the table below and go to the matching appendix part.
# 2. **To see what was tried and set aside**, start with Section A8, which sorts every conclusion into robust, depends on
#    assumptions, and cannot be inferred.
# 3. **To see how a frozen number was produced**, use Plot A0.2 (Section A0c): it shows which sections feed each number.
# 4. **To see how much the main report's once-daily forecast rests on the 300 mg arm**, go to Section A13 at the end:
#    since version 25 the main report leaves that arm's 6 of 6 out of its response curve (45%); A13 keeps the curve with
#    it (62%, version 24), with its patients at half weight (55%), and a 50:50 mix (53%).
# 5. **To see how the ranges in the main report's Plot 3.3a are calculated**, go to Section A14: the exact 95% range of
#    each observed count, what "95%" promises, the model's range for each arm, and the counts the model expects.
# 6. **To see what the main report's models expect for any blood level and lesion size**, go to Section A15: two maps
#    (the chance of a response, and the week-12 change) with the patients drawn on them. Section A13e shows each arm and
#    once daily with the 300 mg arm left out of the curve, at half weight and in full.
#
# Each section opens with its question, why it matters and what it does, and ends with what it showed; every chart has a
# note on how to read it. Sections, charts and cross-references carry an **A** (Section A4d, Plot A2.5) so they cannot be
# confused with the main report's; charts are saved as `figures_appendix/plot_A2.5.png` and so on.
#
# **Running it.** Run it from the top. It starts with the same Section 0 as the main report (libraries, settings and the
# chart style, from one shared block), then sets its own settings and random numbers in Section A0, so it gives exactly
# the results of version 10 and does not depend on the main report having been run.
#
# **Where each part of the main report is worked out in more depth here**
#
# | Main report section | Appendix sections | What only the appendix has |
# |---|---|---|
# | 1. Data | A1a-A1f | Subgroup response rates and the mix of the 12 unscanned patients (A1b); breast-cancer PK (A1e); tests of the inhibition curve's maximum (A1f) |
# | 2. Exposure on once-daily dosing | A2a-A2d, A3a-A3h | Four rebuilds of the once-daily day; three food-effect estimates; 600 simulated PK "worlds"; three readings of IC80; build-up to steady state |
# | 3. Week-12 response | A4a-A4i, A13, A15 | Eleven regressions; bell-curve, borrowed-residual and recalibrated fits; four exposure drivers; the ten-view mix behind the frozen 64%; the main report's curve with the 300 mg arm in full, at half weight and as a 50:50 mix (A13); how the observed and model ranges of Plot 3.3a are calculated (A14) |
# | 4. Part 1 patients | A5, A6a-A6e | Case-mix sensitivities; empirical, stop-or-go and plateau models side by side; MRI error; data-cut timing; per-patient chances |
# | 5. Side effects and the sweet spot | A4j, A4k | Six individual side effects; net benefit under several weightings and harms |
# | 6. Alpelisib | A7a-A7f, A12b-A12f | Age-group chart; potency per unit of free drug (A7d); mutation and diagnosis (A7e); rolling time-on-drug; market arithmetic (A12f) |
# | 7. Relay and investors | A12a, A12g, A12h | Lesion-size refit per model; Part 1 and once-daily count charts |
# | 8. Summary | A8-A11 | Generation-by-generation comparison, scoring checklist, full source table, built-in checks |
#
# **How the numbers and their ranges are made.** Each method is explained in words, with a toy example, in the section
# where it is first used; later sections repeat the short form. This list only says where to look.
#
# | Method | In a few words | Explained in |
# |---|---|---|
# | **Exact 95% range of a count** | The true rates that one group's count does not rule out, from that count alone | A12h, A14a |
# | **Plausible lines and curves**, and their **80% range** | Candidate fits weighed by how well they explain the data; the middle 80% of the answers | A4a, A4d (continued), A4e |
# | **Re-drawn samples** (bootstrap) | Patients drawn again at random, with repeats, many times | A2c |
# | **Virtual patients** | Imaginary patients whose levels vary by about 30% | A3b |
# | **PK worlds** | Every uncertain PK input drawn once per world; 600 worlds | A3d |
# | **Mixing views; luck of the draw** | Plausible rates pooled across views; counts drawn around each rate | A4i |
# | **Simulated worlds, borrowing results** | Every unknown drawn once per world; unscanned patients borrow results | A5, A6c |
# | **Plausible true rate from a count** | A beta curve: every rate equally likely, updated with the count | A7b |
# | **Net-benefit index** | Response minus side effect, equal weights (version 10) | A4k |
#
#
# The main report also has material that is **not** in this appendix: source screenshots next to each input, the model
# written as equations (0d), the parameter-source table (0e), the build-up to steady state for every regimen (2f), the
# AUC analysis (2g, 3e to 3g), the overlap with 300 mg BID (2h), the once-daily follow-up at the data cut (3h), the
# measure-by-measure dose comparison (5c) and the lesion-size bear case (6b). The analysis and numbers here are unchanged
# from version 10; since then only the text, the A numbering, the source links in Section A10, the chart display and file saving
# (Section A0b) and the map chart (Plot A0.2) changed.

# %%
NOTEBOOK = "appendix"                                    # which notebook this is: its charts are saved in the folder figures_appendix
# %% [markdown]
# ## 0. Setup
#
# **What this section is for.** Section 0 prepares what the later sections use: the libraries and every number that the
# model assumes (0a), and the look of the charts (0b). In the main report it then shows the model at a glance (0c),
# writes it out as equations (0d) and lists where each parameter value comes from (0e). The appendix has the same 0a and
# 0b, then its own settings in Section A0. **If you only want the results, read 0c and go on to Section 1.**
#
# ### 0a. Libraries and model settings
#
# Every number that the model assumes is set here, with a note on where it comes from. To test a different assumption,
# change the number and run the notebook again. This setup is the same block in the main report and in the appendix
# notebook.

# %%
# ---- Libraries ---------------------------------------------------------------------------------------------------------
import io                                   # lets us read a table typed in as text
import itertools                            # lists every combination of a few values (for the yes/no model's grid)
import numpy as np                          # arrays and maths
import pandas as pd                         # tables
import matplotlib.pyplot as plt             # charts
from scipy.stats import norm                # the normal (bell-curve) distribution
from scipy.stats import beta as beta_dist   # the beta distribution (uncertainty about a percentage)
from scipy.stats import binom               # the binomial distribution (counts of responders out of n)
from scipy.optimize import curve_fit        # fits a curve to points
import os                                   # file paths (for saving a copy of each chart)
import sys                                  # the Python version (printed in Section 0b, to help if something goes wrong)
import matplotlib                           # the chart library itself (its version and its drawing "backend")
from PIL import Image as PictureFile       # reads and shrinks the source screenshots (Pillow comes with matplotlib)
import scipy                                # the maths library (its version)
try:                                                                           # find out whether this runs in a notebook
    from IPython.display import display     # nicer table output in a notebook
    from IPython.display import Image as ShowPicture   # shows a picture (the source screenshots) under a cell
except ImportError:                         # IPython is not installed (plain Python): print tables instead
    display = print                                                            # tables are then printed as plain text
# ---- Make the charts appear on any machine -------------------------------------------------------------------------------
# Inside Jupyter, JupyterLab, VS Code, Colab or Spyder, the two lines at the bottom ask for each chart to be drawn under its
# cell (the same as typing %matplotlib inline). Without them, a machine whose matplotlib is set to a "backend" with no
# screen (common on servers and in some company set-ups), or whose IPython and matplotlib versions do not match, runs
# every cell and shows no charts at all.
try:
    notebook_shell = get_ipython()          # this name exists only when the code runs inside IPython
except NameError:                                                              # get_ipython is missing: a plain 'python file.py'
    notebook_shell = None                   # plain "python file.py": nothing to do here
if notebook_shell is not None and hasattr(notebook_shell, "kernel"):   # a notebook (not the plain IPython terminal)
    notebook_shell.run_line_magic("matplotlib", "inline")              # draw charts under each cell

# ---- Random numbers: fixed seeds, so every run gives the same results ---------------------------------------------------
rng = np.random.default_rng(2608)           # main stream
rng_toy = np.random.default_rng(1)          # toy examples only
N_SIM = 20000                               # simulated "what-if" worlds for the 32-patient forecast
N_DRAWS = 20000                             # plausible response curves drawn from each fitted model

# ---- Drug levels and potency (Sections 1-2) ------------------------------------------------------------------------------
IC80 = 2980.0                               # ng/mL: the "IC80" line on Relay's 2026 slides (80% of the maximum effect)
IC50 = 745.0                                # ng/mL: the "IC50" line on the same slides
FOOD_EFFECT = 1.5                           # exposure with food / without food (Relay: 600 mg fasted ~ 400 mg fed)
CV_EXPOSURE = 0.30                          # how much exposure differs between patients (coefficient of variation)
N_VIRTUAL = 10000                           # virtual patients per regimen, to show that spread (Sections 2d, 2g, 2h)
DOSE_TAKEN = {100: 1.00, 300: 0.99, 400: 0.77}   # median share of the planned dose actually taken, by twice-daily arm (Relay)
DOSE_TAKEN_QD = 1.0                         # the same for 400 mg once daily (assumed: taken in full)

# ---- Response model (Section 3) -------------------------------------------------------------------------------------------
GRID_POINTS = 41                            # candidate values tried for each coefficient of the yes/no model
SLOPE_PRIOR = 1.5                           # yes/no model: how far from zero a slope may plausibly be (in scaled units)
# ---- Results of the main report that the appendix's Sections A13 to A15 need, typed in so each notebook runs on its own ----
# (the main report checks in Sections 3b and 6 that it computes the same numbers)
MAIN_ARM_LEVEL = {100: 1737.92, 300: 4616.29, 400: 5529.56}   # average blood level as taken, by twice-daily arm (ng/mL)
MAIN_QD_LEVEL = {"fed": 3590.62, "fasted": 2393.75}         # 400 mg once daily, average level at steady state (ng/mL)
MAIN_ARM_MODEL = {100: (30, 12, 51), 300: (60, 38, 77), 400: (56, 34, 77)}   # model rate by arm: centre, 80% range (%), Plot 3.3a
MAIN_SIZE_LEVEL_FIT = (-10.9, 15.9)          # two-input fit (Section 6): points per doubling of blood level, per tenfold larger lesion

# ---- Part 1 forecast (Section 4) -------------------------------------------------------------------------------------------
ARM_PRIOR = 3.0                             # extra "tickets" shared by all 20 patients when a new patient borrows a result
P_SCAN_DONE = 0.95                          # chance that a scheduled MRI is done and readable
MAY_CUT, MAY_RELEASE = "2026-04-15", "2026-05-19"   # May update: data cut (ISSVA call) and release, 34 days apart
ASH_TALK = "2026-12-14"                     # Relay's ASH oral presentation (abstract 878, Q3 2026 release)
CUT_DATES = ("2026-10-27", "2026-11-24")    # ASH data cut (assumed): 34 days before the talk as in May (10 Nov), give or take 2 weeks
CUT_WEEKS = tuple((pd.Timestamp(day) - pd.Timestamp(MAY_CUT)).days / 7 for day in CUT_DATES)   # the same window in weeks (main report; A6c keeps version 10's own)
PERSISTENCE = [0.75, 0.50, 0.50]            # each further 12-week change is this share of a borrowed change (slowing down)
OWN_HISTORY_WEIGHT = 0.5                    # how much a patient's own last change counts, against a borrowed one
P_STOPPED_SHRINKING = 0.2                   # chance that a lesion has stopped changing for good (1 of the 8 followed did)
STOP_TREATMENT = 0.03                       # chance per 12 weeks that a patient stops treatment for good
P11_CONFIRMED = 0.95                        # chance that central review confirms P11's week-24 case-study value

# ---- Once-daily cohort at the data cut (Section 3h) ------------------------------------------------------------------------------
QD_START_RANGE = ("2026-04-15", "2026-05-15")   # the once-daily cohort opened in this window (after Part 1 filled; enrolling by 19 May)
QD_START = "2026-05-01"                     # the middle of that window (used in the main report's Section 3h)
QD_PER_MONTH = 4.0                          # once-daily patients enrolled per month (assumed; broker note: 6 or more a month in all, about 65% once daily)
FIRST_SCAN_WEEKS = 12                       # the first MRI comes 12 weeks after the first dose (MRIs every 12 weeks)

# ---- Side effects (Section 5) -------------------------------------------------------------------------------------------------
SAFETY_PATIENTS = {100: 11, 300: 11, 400: 10}   # patients in the side-effect table, by twice-daily arm
BENEFIT_WEIGHT = 1.5                        # in the net benefit, one point of benefit (response chance or shrinkage) counts 1.5 times ...
DOSE_CUT_WEIGHT = 1.0                       # ... one point of dose-reduction chance (version 29 and earlier: 1 and 1)

# ---- Alpelisib in practice (Section 6) and the regulatory bar (Section 7) -------------------------------------------------------
ADULT_SHARE = 1 / 3                         # share of Vijoice prescriptions written for adults (not public; EPIK-P1: 18 of 57)
ADULT_SHARE_TESTS = [0.25, 1 / 3, 0.5]      # other guesses tried for that share
VIJOICE_PRICE = 32500.0                     # list price of one 28-day Vijoice pack ($), used only to check the prescription data
RECENT_MONTHS = 12                          # months of prescription data averaged for "today"
REGULATORY_BAR = 0.15                       # the lower end of the confidence interval must clear this response rate
CI_LEVEL = 0.95                             # confidence level of that interval

# %% [markdown]
# ### 0b. Plot style: the brand guidelines, in one block
#
# This part sets only how the charts look; it changes no result. Every chart follows one set of brand guidelines
# (their *Color Palette* and *Typography* pages):
#
# - **Colours in a fixed order.** The ten chart colours are used in their brand order, starting with Chart 1 (Velvet
#   Plum). Zovegalisib, the subject of the notebook, is always Velvet Plum; alpelisib is always Stone Gold, the second
#   primary colour. Shades of one thing (zovegalisib's three twice-daily doses, alpelisib's three tablet strengths) use
#   the tonal palette of that thing's colour, at most five shades, as the guidelines ask. Red, amber and green are the
#   guidelines' status colours and are never used for data.
# - **Fonts.** Chart text is Roboto Condensed; chart titles are Merriweather Black in Velvet Plum, centred over the chart. The guidelines allow
#   Roboto or Roboto Condensed in charts, one or the other throughout a deck; Condensed fits more labels in a small chart.
#   Axis numbers and axis titles are Medium Grey (143-143-143), as the guidelines specify for "axis fonts on charts";
#   other chart text is black, notes are Dark Grey.
# - **Sizes.** Each chart is drawn 6.5 x 3.7 inches, so pasted into a report or slide at 100% its text is the size the
#   guidelines give for charts: 7 pt for numbers, legends and notes, 8 pt for axis titles, 9 pt for titles. The guidelines
#   also allow 6 pt; this notebook stays at 7 pt or more so every label can be read on screen.
# - **Bars** get a thin white border, as the guidelines ask for chart segments, so neighbouring bars stay apart.
#
# **Fonts on Windows.** Roboto, Roboto Condensed and Merriweather do not come with Windows. The notebook therefore ships
# them in a `fonts` folder (free fonts from Google Fonts, SIL Open Font License, licence files included) and loads them
# from there, so nothing needs installing. If the folder is missing, the charts fall back to Segoe UI or Arial (text) and
# Georgia (titles), which every Windows PC has, and the settings cell says so. To edit the `.pdf` copies with the
# brand fonts, install them once: right-click each `.ttf` file in `fonts`, then *Install* (no administrator rights needed).
#
# | Setting | What it does | Other choices |
# |---|---|---|
# | `FIG_WIDTH`, `FIG_HEIGHT` | Chart size in inches: the size at which it is pasted, so the text sizes are real | 6.5 x 3.7 (a page or half-slide); 9 x 5 (a full slide; raise the text sizes to match) |
# | `FIG_DPI`, `SAVE_DPI` | Sharpness on screen, and of the saved `.png` files | 100 (smaller notebook) to 200 (sharper on screen); 200 (smaller files) or 600 (print) |
# | `CHART_FONT`, `TITLE_FONT` | Typeface of chart text and of titles | `"Roboto"` instead of Roboto Condensed (allowed by the guidelines; use one throughout); `"Roboto Condensed"` for titles too |
# | `FALLBACK_FONTS`, `TITLE_FALLBACK`, `FONT_FOLDER` | Fonts used if a brand font is missing, and where the brand font files are | `["Calibri", "Arial"]`; `"Cambria"`; another folder |
# | `FONT_SIZE`, `NOTE_SIZE`, `LABEL_SIZE`, `TITLE_SIZE` | Numbers and legends; labels inside charts; axis titles; titles (points) | 6 / 6 / 7 / 8 (smallest the guidelines allow); 10 / 10 / 11 / 12 (for screen only) |
# | `TITLE_WEIGHT`, `TITLE_SIDE`, `TITLE_COLOR` | Title weight, position and colour | `"bold"`; `"left"` (like the headers in the brand decks); `INK` (black) |
# | `LINE_WIDTH`, `THIN_LINE`, `REFERENCE_STYLE` | Data lines, reference lines and their dash pattern | 1 to 2; 0.5 to 1; `":"` dotted or `"-."` |
# | `MARKER`, `MARKER_SIZE`, `MARKER_EDGE`, `MARKER_EDGE_WIDTH` | Marker shape, size and the white ring that keeps overlapping markers apart | `"s"`, `"^"`, `"D"`; 4 to 7; `"none"` |
# | `BAR_SIZE`, `BAR_EDGE_WIDTH`, `BAND_ALPHA`, `THIN_ALPHA` | Bar thickness; the white border around bars; opacity of shaded ranges and of many thin lines | 0.4 to 0.9; 0 (no border) to 1; 0.1 to 0.4 |
# | `GRID_ON`, `GRID_COLOR`, `FRAME_COLOR`, `SHOW_TOP_RIGHT_FRAME`, `LEGEND_BOX` | Gridlines, axis lines, closed box, legend frame | `False`; any grey from `GREY_TONES`; `True`; `True` |
# | `CHART_COLORS` | The ten brand chart colours, in brand order (charts without colours of their own take them in this order) | Change only if the guidelines change |
# | `PLUM_TONES`, `GOLD_TONES`, `GREY_TONES` | The tonal palettes, darkest first | The guidelines' five shades each; use at most five in one chart |
# | `STATUS_RED`, `STATUS_AMBER`, `STATUS_GREEN` | Status colours, for pass / watch / fail marks only | Keep them out of data series |
# | `PLUM`, `GOLD`, `TEAL`, `SIENNA`, `GREY`, `INK`, `INK_SOFT`, `AXIS_INK` | Short names: chart colours 1 to 4, Medium Grey for background data, black and Dark Grey text, Medium Grey axis text | `AXIS_INK = INK_SOFT` for darker axis text |
# | `COLOR_ZOVEGA`, `COLOR_ALPELISIB`, `COLOR_ARM`, `COLOR_QD_FED`, `COLOR_QD_FASTED`, `COLOR_MODEL` | Which colour each recurring idea uses: the two drugs, the twice-daily doses (plum tones, darker = higher), once daily with and without food, model curves | Swap freely, but keep colours that share a chart different |
# | `COLOR_VIJOICE_DOSE`, `COLOR_NEW_START`, `COLOR_REFILL` | Alpelisib tablet strengths (gold tones, darker = higher) and new against repeat prescriptions | Any three gold tones; any two contrasting colours |
# | `SHOW_PLOTS`, `SAVE_PLOTS`, `PLOT_FOLDER`, `PLOT_FORMATS` | Whether each chart is drawn on screen, whether copies of it are saved (Plot 2.5 becomes `figures_main/plot_2.5.png` and `.pdf`; Plot A2.5 of the appendix `figures_appendix/plot_A2.5.png`), and in which file types | `SHOW_PLOTS = False` to only save the files (useful when running the .py file as a script, where each chart opens a window that must be closed before the next one); `SAVE_PLOTS = False`; any folder name; `PLOT_FORMATS = ["png"]` for pictures only, or add `"svg"` (editable in PowerPoint) or `"eps"` |
# | `SHOW_SOURCES`, `SOURCE_FOLDER`, `SOURCE_WIDTH`, `SOURCE_COLOURS` | Whether the source screenshots are shown, the folder they are read from, their largest width on screen in pixels (1,000), and the colours kept in each (64; fewer makes the notebook smaller) | `False` to hide them; another folder; 600 (small) to 1200 (large) |
# | `BENEFIT_WEIGHT`, `DOSE_CUT_WEIGHT` | The net benefit of Section 5: `BENEFIT_WEIGHT` x benefit (response chance or shrinkage, in points) minus `DOSE_CUT_WEIGHT` x dose-reduction chance (in points). 1.5 and 1: a point of benefit counts 1.5 times a point of dose cuts | 1 and 1 (equal weights, as up to version 29); 1 and 2 (a dose cut counts double) |
# | `SHOW_IN_PLOT_5_6` (in the Plot 5.6 cell) | Which crosses Plot 5.6 draws: one `True`/`False` switch per regimen and alpelisib point | `False` to leave a cross out; `True` to draw it (400 mg BID and 400 mg QD fasted are off by default) |
# | `plot_source` (in each chart cell) | The source line printed under the chart: where its data come from | Any text; `None` for no line |
# | `SHOW_FASTED` | Whether charts draw the projection for 400 mg once daily taken **fasted**. Off, because ReInspire's once-daily patients take the drug with food. The fasted numbers stay in the tables; charts of published fasted data (Sections A1 and A2: the breast-cancer cohorts and the food-effect estimates) always show them | `True` to draw the fasted projection again |
#
# Each chart cell starts with a comment: what the chart shows, why that chart type, and what else would work.
#
# **Running on another machine.** The settings cell below prints the library versions, the fonts in use and where the
# charts go. In a notebook (Jupyter, JupyterLab, VS Code, Positron, Colab) the charts appear under each cell. Run as a
# plain script (`python zovegalisib_pkpd_model_v40.py`, or the appendix's `.py`), each chart opens in its own window if the computer has a screen.
# Either way, every chart is saved as a picture (`.png`) and as a vector file (`.pdf`), each notebook in its own folder:
# `figures_main` for the main report, `figures_appendix` for the appendix and `figures_preview` for the ASH preview.
# File and folder names use only letters, digits, dots and underscores, so they work on Windows as on Mac and Linux.
#
# **Editing a chart.** The `.pdf` files are vector drawings: lines, bars and text stay separate objects, and the text
# stays text. Open them in Adobe Illustrator, Inkscape (free) or Affinity Designer to change colours, labels or fonts.
# In PowerPoint, insert the `.png`; to edit a chart piece by piece there, add `"svg"` to `PLOT_FORMATS`, insert the `.svg`
# and choose *Convert to Shape*. For changes to the data
# or the layout, it is usually quicker to change the plot settings in this section, or the chart's own cell, and re-run.
# The source screenshots are photographs of pages, so they stay pictures; the linked PDFs in Section 8c are the originals.
#
# **Folder layout.** Keep the `sources` and `fonts` folders next to the notebooks (the GitHub folder `zovegalisib_v40`
# and the zip `zovegalisib_v40_run.zip` already have this layout):
#
# ```
# any_folder/
#     zovegalisib_pkpd_model_v40.ipynb      (main report, Sections 0 to 8)
#     zovegalisib_pkpd_appendix_v40.ipynb   (appendix, Sections A0 to A15)
#     ash_preview_v40.ipynb                 (the short ASH preview: 9 figures, standalone)
#     sources/        (48 .jpg screenshots of the source pages)
#     fonts/          (10 .ttf brand fonts and their licences)
#     figures_main/, figures_appendix/, figures_preview/   (made when the notebooks run: each notebook's charts)
# ```
#
# The `.ipynb` file already contains the screenshots and charts, so it shows them as soon as it is opened; the folders
# matter when re-running. The settings cell says whether it found each folder, and where it looked. The notebook was run
# (version 20) with Python 3.11, NumPy 1.26, pandas 2.1, SciPy 1.11 and matplotlib 3.8, and with Python 3.13, NumPy 2.5,
# pandas 3.0, SciPy 1.18 and matplotlib 3.11: the main report's results are identical, and a few of the appendix's
# simulated figures differ in the last digit. Versions 23 and 24 were run with Python 3.13 and pandas 3.0 and 3.1.

# %%
# ---- Brand colours (brand guidelines, Color Palette pages) ------------------------------------------------------
CHART_COLORS = ["#442142", "#B4A87D", "#3F8373", "#A34726", "#BFBFBF",       # Chart 1 to 5: Velvet Plum, Stone Gold, Verdigris Teal,
                "#881C56", "#0071A4", "#B6D2BC", "#D7675A", "#2C3E50"]       #   Burnt Sienna, Light Grey; Chart 6 to 10: Crimson Violet,
                                                                             #   Cerulean Slate, Dusty Sage, Coral Rose, Ink Blue
PLUM_TONES = ["#442142", "#5F3A58", "#8A6E84", "#B7A6B6", "#D7CED7"]         # Velvet Plum, Iron Plum, Smoky Orchid, Mauve Dust, Plum Veil
GOLD_TONES = ["#5E4F32", "#7A6843", "#998453", "#B4A87D", "#D1C7A4"]         # Burnt Ochre, Earth Brass, Faded Ochre, Stone Gold, Pale Gold
GREY_TONES = ["#000000", "#585858", "#8F8F8F", "#BFBFBF", "#DDDEDF"]         # Black, Dark Grey, Medium Grey, Light Grey, Pale Grey
BACKGROUND_PLUM = "#F2EDF0"                                                  # Porcelain Mauve, the plum background tone
STATUS_RED, STATUS_AMBER, STATUS_GREEN = "#D0312D", "#D6A843", "#3BAA5C"     # status colours: pass / watch / fail marks only

# ---- Short names, and which colour each recurring idea uses -------------------------------------------------------------
PLUM, GOLD, TEAL, SIENNA = CHART_COLORS[0], CHART_COLORS[1], CHART_COLORS[2], CHART_COLORS[3]   # chart colours 1 to 4
GREY = GREY_TONES[2]                         # Medium Grey: background data (single patients, other scenarios)
INK, INK_SOFT = GREY_TONES[0], GREY_TONES[1] # chart text: black for labels, Dark Grey for notes and reference lines
AXIS_INK = GREY_TONES[2]                     # axis numbers and axis titles: Medium Grey, as the guidelines ask
TITLE_COLOR = PLUM                           # chart titles: Velvet Plum, like the guidelines' headers
COLOR_ZOVEGA, COLOR_ALPELISIB = PLUM, GOLD   # the two drugs: the two primary brand colours
COLOR_ARM = {100: PLUM_TONES[3], 300: PLUM_TONES[2], 400: PLUM_TONES[0]}   # zovegalisib twice daily: plum tones, darker = higher dose
COLOR_QD_FED, COLOR_QD_FASTED = TEAL, SIENNA # 400 mg once daily with food / fasted (chart colours 3 and 4)
COLOR_MODEL = INK_SOFT                       # a model curve drawn over the arms' data (Dark Grey, so it never matches an arm)
COLOR_VIJOICE_DOSE = {50: GOLD_TONES[4], 125: GOLD_TONES[2], 250: GOLD_TONES[0]}   # alpelisib tablet strengths: gold tones
COLOR_NEW_START, COLOR_REFILL = GOLD, GREY_TONES[3]   # alpelisib new-to-brand prescriptions (gold) and repeats (Light Grey)

# ---- Size and type (Typography pages: "Charts & Tables" and headers) -------------------------------------------------------
FIG_WIDTH, FIG_HEIGHT = 6.5, 3.7             # chart size in inches: the size at which it is pasted, so text sizes are real
FIG_DPI, SAVE_DPI = 120, 300                 # sharpness on screen (v37: 120, was 200, for a smaller notebook file), and of the saved .png files
CHART_FONT = "Roboto Condensed"              # all chart text
TITLE_FONT = "Merriweather"                  # chart titles (in its Black weight, below)
FALLBACK_FONTS = ["Segoe UI", "Arial", "DejaVu Sans"]   # used only if the brand font is missing (Segoe UI and Arial come with Windows)
TITLE_FALLBACK = "Georgia"                   # title font if Merriweather is missing (comes with Windows)
FONT_FOLDER = "fonts"                        # folder holding the brand font files, next to the notebook
FONT_SIZE = 7                                # axis numbers and legends (points)
NOTE_SIZE = 7                                # labels inside charts
LABEL_SIZE = 8                               # axis titles
TITLE_SIZE, TITLE_WEIGHT, TITLE_SIDE = 9, "black", "center"   # chart titles: Merriweather Black, centred

# ---- Lines, markers, bars, grid ------------------------------------------------------------------------------------------
LINE_WIDTH, THIN_LINE = 1.5, 0.75            # data lines; reference lines
REFERENCE_STYLE = "--"                       # dash pattern of reference lines
MARKER, MARKER_SIZE = "o", 5                 # marker shape and size
MARKER_EDGE, MARKER_EDGE_WIDTH = "white", 0.8   # ring around markers
BAR_SIZE, BAR_EDGE_WIDTH = 0.6, 0.5          # bar thickness as a share of its slot; white border around each bar
BAND_ALPHA, THIN_ALPHA = 0.20, 0.25          # opacity of shaded ranges; of many thin lines
GRID_ON, GRID_COLOR, GRID_WIDTH = True, GREY_TONES[4], 0.5   # light gridlines (Pale Grey)
FRAME_COLOR, FRAME_WIDTH, SHOW_TOP_RIGHT_FRAME = GREY_TONES[3], 0.6, False   # axis lines (Light Grey); closed box or not
LEGEND_BOX = False                           # frame around legends

# ---- Where the charts go -------------------------------------------------------------------------------------------------
SHOW_PLOTS = True                            # draw each chart on screen (under its cell in a notebook; in a window in a script)
SAVE_PLOTS = True                            # also save each chart as files, e.g. figures_main/plot_2.5.png for Plot 2.5
PLOT_FORMATS = ["png", "pdf"]                # file types: png = picture; pdf = vector file you can edit (add "svg" if needed)
PLOT_FOLDER = "figures_" + NOTEBOOK         # folder for those files, next to the notebook: figures_main or figures_appendix
SHOW_SOURCES = True                          # show the screenshots of the source documents
SOURCE_FOLDER = "sources"                    # folder holding them, next to the notebook
SOURCE_WIDTH = 1000                          # their largest width on screen (pixels)
SOURCE_COLOURS = 64                          # colours kept in each screenshot (fewer = smaller notebook; text stays sharp)
CHART_COLOURS = 256                          # colours kept in each chart on screen (None = all; the saved files always keep all)
SHOW_FASTED = False                          # draw the 400 mg once-daily FASTED projection in charts? (no: dosing is with food)
SHOW_400_BID = True                          # draw 400 mg twice daily as a regimen in exposure and safety charts? (False for the report)

# ---- Fonts: load the brand fonts from the "fonts" folder (they are not installed on most Windows PCs) ---------------------
from matplotlib import font_manager          # matplotlib's list of the fonts it can use
if os.path.isdir(FONT_FOLDER):               # the folder of font files shipped with the notebook
    for file_name in sorted(os.listdir(FONT_FOLDER)):                          # every file in the fonts folder
        if file_name.lower().endswith((".ttf", ".otf")):                       # a font file
            font_manager.fontManager.addfont(os.path.join(FONT_FOLDER, file_name))   # make it known to matplotlib
known_fonts = {font.name for font in font_manager.fontManager.ttflist}         # every font matplotlib can now use
chart_fonts = [name for name in [CHART_FONT] + FALLBACK_FONTS if name in known_fonts] or ["sans-serif"]   # brand font first
title_font = next((name for name in [TITLE_FONT, TITLE_FALLBACK] if name in known_fonts), chart_fonts[0])   # brand font first

# ---- Hand the settings to matplotlib (no need to edit below this line) ---------------------------------------------------
plt.rcParams.update({
    "figure.figsize": (FIG_WIDTH, FIG_HEIGHT), "figure.dpi": FIG_DPI, "savefig.dpi": SAVE_DPI,       # size, sharpness
    "figure.facecolor": "white", "axes.facecolor": "white",                                           # white page and plot area
    "font.family": chart_fonts, "font.size": FONT_SIZE,                                               # chart text
    "axes.titlesize": TITLE_SIZE, "axes.titleweight": TITLE_WEIGHT, "axes.titlelocation": TITLE_SIDE,   # titles
    "axes.titlecolor": TITLE_COLOR,
    "axes.labelsize": LABEL_SIZE, "axes.labelcolor": AXIS_INK,                                        # axis titles
    "xtick.labelsize": FONT_SIZE, "ytick.labelsize": FONT_SIZE, "xtick.color": AXIS_INK, "ytick.color": AXIS_INK,   # axis numbers
    "legend.fontsize": FONT_SIZE, "legend.title_fontsize": FONT_SIZE, "legend.labelcolor": INK,      # legends
    "legend.frameon": LEGEND_BOX,
    "axes.edgecolor": FRAME_COLOR, "axes.linewidth": FRAME_WIDTH,                                     # frame
    "xtick.major.width": FRAME_WIDTH, "ytick.major.width": FRAME_WIDTH,
    "axes.spines.top": SHOW_TOP_RIGHT_FRAME, "axes.spines.right": SHOW_TOP_RIGHT_FRAME,
    "axes.grid": GRID_ON, "grid.color": GRID_COLOR, "grid.linewidth": GRID_WIDTH, "axes.axisbelow": True,   # gridlines behind data
    "axes.prop_cycle": matplotlib.cycler(color=CHART_COLORS),                                         # default colours, brand order
    "patch.force_edgecolor": True, "patch.edgecolor": "white", "patch.linewidth": BAR_EDGE_WIDTH,    # white border on bars
    "lines.linewidth": LINE_WIDTH, "lines.markersize": MARKER_SIZE,                                   # lines and markers
    "lines.markeredgecolor": MARKER_EDGE, "lines.markeredgewidth": MARKER_EDGE_WIDTH,
    "figure.constrained_layout.use": True, "figure.max_open_warning": 0,                             # margins; many charts
    "svg.fonttype": "none",                  # SVG files, if switched on, keep text as text (editable), not as drawn outlines
    "pdf.fonttype": 42,                      # PDF files embed fonts as TrueType, so editors can change the text
})
pd.set_option("display.width", 220)          # wide tables
pd.set_option("display.max_columns", 30)     # show all columns
pd.set_option("display.max_colwidth", 110)   # show long text in full

# ---- Finish a chart: title font, save a copy, then show it ----------------------------------------------------------------
# Every chart cell ends with show_plot("2.5") (the chart's number) instead of plt.show().
PLOT_CAPTIONS = {}                                                             # plot name -> (title, legend), for the reports


def show_plot(name, legend=None, source=None):                                 # a small function, used below (what it does is in the next line)
    """Save and show the chart, then print its title, legend and source as text under it (charts carry no title of their own)."""
    fig = plt.gcf()                                                            # the chart just drawn
    title = ""                                                                 # 1. take the title out of the chart
    for ax in fig.axes:                                                        #    (centre, left and right title slots)
        for slot in [ax.title, ax._left_title, ax._right_title]:               # the centre, left and right title slots
            if slot.get_text() and not title:                                  # the first title found is the chart's title
                title = slot.get_text()                                        #    the first title found is the chart's title
            slot.set_text("")                                                  #    and every slot is emptied
    fig._caption_title = title                                                 #    (kept on the figure for the test runner)
    PLOT_CAPTIONS[name] = (title, legend or "")                                #    kept for the reports
    if SAVE_PLOTS:                                                             # 2. copies of the chart
        os.makedirs(PLOT_FOLDER, exist_ok=True)                                #    make the folder the first time
        for file_type in PLOT_FORMATS:                                         #    one file per type: png (300 dpi) and pdf
            plt.savefig(os.path.join(PLOT_FOLDER, f"plot_{name}.{file_type}"), bbox_inches="tight")   # trimmed to the chart
    if SHOW_PLOTS and notebook_shell is not None and CHART_COLOURS:            # 3. the chart on screen, in a notebook:
        png_file = io.BytesIO()                                                #    a file in memory
        fig.savefig(png_file, format="png", dpi=FIG_DPI, bbox_inches="tight")  #    the chart as a PNG at screen sharpness
        picture = PictureFile.open(png_file).convert("RGB").quantize(colors=CHART_COLOURS)   #    keep only the most used colours
        png_file = io.BytesIO()                                                #    a fresh file in memory
        picture.save(png_file, format="PNG", optimize=True)                    #    the smaller PNG (about 40% of the size)
        display(ShowPicture(data=png_file.getvalue(), format="png"))           #    show it under the cell
    elif SHOW_PLOTS:                                                           #    as a plain script, or with CHART_COLOURS = None:
        plt.show()                                                             #    draw it the usual way
    plt.close("all")                                                           # 4. free the memory (many charts are drawn)
    caption_title = title.rstrip(".") + "." if title else ""                  # 5. the caption, as text that can be copied
    legend_text = (legend[0].upper() + legend[1:]) if legend else ""          #    the legend starts with a capital
    caption = f"**Plot {name}.** {caption_title} {legend_text}".strip()        # title and legend as one caption
    if source:                                                                 #    the source, on its own line
        caption += f"\n\nSource: {source.rstrip('.')}."                        # the source after a blank line
    if notebook_shell is not None:                                             #    in a notebook: formatted text under the chart
        from IPython.display import Markdown                                   # part of a library
        display(Markdown(caption))                                             # show the table
    else:                                                                      #    as a plain script: printed
        print(caption.replace("**", "").replace("\n\n", "\n"))                 # show the result as a sentence


# ---- Show a screenshot of a source document --------------------------------------------------------------------------------
# Each source cell is one line, show_source("file.jpg", "caption"). The screenshot is shown as a PNG picture: some
# notebook apps, Positron among them, do not show JPEG pictures or pictures written into text cells, but every app shows
# PNG pictures, as it does the charts. Since version 37 the PNG keeps only SOURCE_COLOURS colours (64) and is at most
# SOURCE_WIDTH pixels wide (1,000). The text stays sharp, and each screenshot takes about a third of the space it took
# when it was drawn as a chart, so the notebook file is much smaller and opens faster.
def show_source(file_name, caption):
    """Show a screenshot from the sources folder as a small PNG picture, with its caption under it."""
    if not SHOW_SOURCES or notebook_shell is None:                             # switched off, or a plain script: nothing to show
        return                                                                 # leave the function here
    path = os.path.join(SOURCE_FOLDER, file_name)                              # where the picture should be
    if not os.path.exists(path):                                               # the picture file is missing
        print(f"Screenshot not found: {os.path.abspath(path)}. Copy the sources folder next to the notebook.")   # show the result as a sentence
        return                                                                 # nothing to show
    picture = PictureFile.open(path).convert("RGB")                            # the screenshot, as red-green-blue pixels
    if picture.width > SOURCE_WIDTH:                                           # wider than we want on screen:
        new_height = round(picture.height * SOURCE_WIDTH / picture.width)      # the height that keeps its shape
        picture = picture.resize((SOURCE_WIDTH, new_height), PictureFile.LANCZOS)   # shrink it (LANCZOS keeps text sharp)
    picture = picture.quantize(colors=SOURCE_COLOURS)                          # keep only the most used colours: a much smaller file
    png_file = io.BytesIO()                                                    # a file in memory
    picture.save(png_file, format="PNG", optimize=True)                        # write the picture into it as a PNG
    display(ShowPicture(data=png_file.getvalue(), format="png"))               # show the PNG under the cell
    print(caption)                                                             # what it is

# ---- Report the set-up, so a problem on another machine is easy to spot ---------------------------------------------------
print(f"Python {sys.version.split()[0]}, numpy {np.__version__}, pandas {pd.__version__}, scipy {scipy.__version__}, "
      f"matplotlib {matplotlib.__version__}; charts drawn by: {matplotlib.get_backend()}")
print(f"Chart font: {chart_fonts[0]}; title font: {title_font}"                # show the result as a sentence
      + ("" if chart_fonts[0] == CHART_FONT and title_font == TITLE_FONT else
         f"  (brand fonts not found: copy the {FONT_FOLDER} folder next to the notebook; looked in {os.path.abspath(FONT_FOLDER)})"))
if SAVE_PLOTS:                                                                 # save copies of the charts:
    print(f"Every chart is saved as {', '.join(PLOT_FORMATS)} in: {os.path.abspath(PLOT_FOLDER)}")   # show the result as a sentence
if SHOW_PLOTS and notebook_shell is None and matplotlib.get_backend().lower() == "agg":   # a plain script on a computer with no screen: charts cannot be shown
    print("No screen was found for chart windows, so the charts are only saved as files (folder above).")   # show the result as a sentence
if SHOW_SOURCES and notebook_shell is not None:                                # show the source screenshots:
    found = os.path.isdir(SOURCE_FOLDER)                                     # is the screenshot folder there?
    print(f"Source screenshots: {'found in' if found else 'NOT found; looked in'} {os.path.abspath(SOURCE_FOLDER)}")   # show the result as a sentence

# %% [markdown]
# **Forecast frozen on 2 December 2026**, ahead of the ASH oral presentation on 14 December 2026 (abstract 878).
# The table below is the forecast (the "fifth generation"). It is typed in, so it stays fixed; Section A11 checks that a
# fresh run of the notebook still reproduces it. **Versions 6 to 9 add analyses and explanation and change nothing in the forecast.**

# %%
import pandas as pd                         # tables (the other libraries are loaded in Section A0)
try:                                                                           # find out whether this runs in a notebook
    from IPython.display import display     # shows a table neatly inside a notebook
except ImportError:                         # IPython is not installed (plain Python): print tables instead
    display = print                                                            # tables are then printed as plain text
FROZEN_FORECAST = pd.DataFrame([            # forecast, central value, 80% range, where it is worked out
    ["Part 1: responders at the first scan (of 32)", 19.6, "17 to 22", "Section A5"],
    ["Part 1: ever responded by the update (of 32)", 25.1, "22 to 28", "Section A6d"],
    ["Part 1: confirmed by the update (of 32)", 21.9, "19 to 25", "Section A6d"],
    ["400 mg once daily with food: week-12 response chance (%)", 64.0, "50 to 77", "Section A4i"],
    ["400 mg once daily: responders if 10 are evaluable", 6.4, "4 to 9", "Section A4i"],
], columns=["forecast", "central value", "80% range", "where"])
display(FROZEN_FORECAST)                    # show the frozen forecast

# %% [markdown]
# **New in version 9: side effects against exposure, and the sweet-spot question (Sections A4j and A4k).**
#
# * Dose reductions for a side effect, high blood sugar and Grade 3 side effects become more common as exposure rises
#   (odds about 3 to 5 times higher per doubling). Fatigue, diarrhea and decreased appetite do not.
# * For 400 mg once daily with food the curves predict dose reductions in about 29% of patients (17 to 42) and high
#   blood sugar in about 20% (10 to 31): between the 100 mg and 300 mg twice-daily arms.
# * **Sweet spot: not shown.** 400 mg BID is clearly past it. 400 mg once daily is in between on benefit and on harm;
#   the estimates lean its way against 300 mg BID and are a toss-up against 100 mg BID. Three dose arms cannot settle it.
#
# **New in version 8: the model explained.** Section A0c says what kind of PK/PD model this is, how each block was
# built and where its numbers come from, with a diagram. Section A3h takes two rows that are easy to confuse,
# "400 mg BID fed, as delivered" and "400 mg QD fed (projected)", and builds each number by number.
#
# **New in version 7: which disclosed dose is 400 mg once daily most like? (Sections A3e to A3g).**
#
# * At steady state with food, 400 mg once daily is projected to average 3,360 to 3,590 ng/mL (AUC over 24 hours
#   81,000 to 86,000 ng.h/mL). Among the disclosed fed doses it is **closest to 300 mg twice daily, at about
#   three-quarters of its exposure**, and worth about 200 to 210 mg twice daily.
# * On time above IC80 it is also closest to 300 mg twice daily, but 6 to 8 hours a day short (14 to 16 hours against
#   22). Fasted, it is closest to 100 mg twice daily on both yardsticks.
# * **IC80 is 80% of the maximum inhibition.** The maximum is about 89%, so the pathway is about 71% suppressed at the
#   IC80 line, not 80%. Thresholds are unaffected and the forecast moves by less than 0.01 percentage points.
#
# **New in version 6: zovegalisib against alpelisib (Section A7).** Relay sets zovegalisib's 60% response rate beside
# alpelisib's 27%. Section A7 asks whether that gap is the drug, the lesion size, or the patients. In short:
#
# * The two trials started from lesions of similar size overall (median 0.65 L and 0.74 L), so lesion size does not
#   explain the gap. Counting rules and age do: counted the same way and in patients aged 12 and over, alpelisib's rate
#   is 50% (9 of 18).
# * At comparable lesion sizes the drugs cannot be told apart: lesions of 1 L and over respond in 4 of 7 on zovegalisib
#   and in 5 of 9 on full-dose alpelisib (adults, median 2.1 L), both with a median shrinkage of about 21%.
# * Nothing public shows zovegalisib to be more potent at equal target coverage. Alpelisib does worst where its dose is
#   lowest (children on 50 mg); zovegalisib's small lesions shrink most.
# * One hint of a real difference: zovegalisib responded outside CLOVES (8 of 16), where alpelisib had no confirmed
#   response (0 of 9, all children on 50 mg).
#
# **What the forecast version is.** The fourth generation stays the analytical model. The fifth added the targeted
# refinements from a third external review and then stopped: the reviewer's advice, which I share, is that the readout
# will teach more than another round of assumptions fitted to the same 20 patients.
#
# **Where to find things**
#
# | Section | Question it answers | Main result |
# |---|---|---|
# | 0 | Which settings can I change? What kind of model is this? | Every model setting, scenario and plot style in one place; the model as six blocks, with the source of each number (0c) |
# | 1 | What data are there? | 20 scanned patients, 12 still to scan; blood levels; the inhibition curve behind "IC80" |
# | 2 | How much drug is in the blood on once-daily dosing? | Average about 3,400-3,600 ng/mL with food; four reconstructions of the day |
# | 3 | Does that cover IC80? Which disclosed dose is 400 mg once daily most like? | Depends on which of three IC80 readings is right: most of the day, a few hours, or none. Closest to 300 mg twice daily, at about three-quarters of its exposure (3e to 3g) |
# | 4 | What share of once-daily patients respond at week 12? Do side effects rise with exposure, and is 400 mg once daily a sweet spot? | About 64% with food (50-77), from ten views of the data. Dose reductions and high blood sugar rise with exposure; a sweet spot is not shown (4j, 4k) |
# | 5 | How many of the 32 Part 1 patients respond at the first scan? | About 20 |
# | 6 | How many will have responded, and confirmed, by the update? | About 25 and 22; three models of later scans |
# | 7 | Is zovegalisib better than alpelisib, or were its patients different? | Most of the published gap is counting and age; at equal lesion size the drugs cannot be told apart |
# | 8 | What is robust, what depends on assumptions, what cannot be known? | One table |
# | 9 | How do the generations compare, and how will this be scored? | Tables, sentences, a scoring checklist |
# | 10, 11 | Where does each input come from? Does the notebook still hold together? | Sources; built-in checks |
# | 12 | Do the model's assumptions match what Relay has said? What do investors most want to know, and what can this model answer? How is alpelisib really used? | Assumptions agree with Relay on dose equivalence, food and IC80; prescription data suggest most adults take a reduced alpelisib dose and stay on it for months, not years |
#
# Toy examples are marked "Toy example" in the text and "(toy)" in chart headings. They can be skipped without losing
# the thread.
#
# **What is new in version 10 (Section A12): Relay's own statements, investors' questions, and alpelisib in practice**
#
# | Topic | Finding | Effect on the model |
# |---|---|---|
# | Assumptions against 14 management transcripts and broker notes | Once daily = 198-212 mg BID by exposure (Relay: 200 mg BID); food effect 1.5 (Relay: 600 mg fasted = 400 mg fed); once daily just above IC80 (Relay: "right on top of the 80% line"); 6 of the 8 pre-diabetic patients at 300 mg BID (Relay) | None: every assumption agrees; the forecast is unchanged |
# | Lesion size | Relay sees no significant size effect; the model has a tendency (odds x 0.65 per doubling) that is not significant | Dropping size moves the once-daily forecast by +0.3 points |
# | Alpelisib doses in practice (IQVIA, read off a broker note's 12 Mar 2026 charts) | 250 mg is about 12% of fills; if adults are a third of fills, about 37% of adults take the full dose (78% in EPIK-P1) | Adults on the real-world dose mix: about 31% respond (24-39), against 64% for once daily |
# | Time on alpelisib | About 690 on drug and 190 new to brand a month: episodes average about 4 months (median about 3). EPIK-P1 implies a median of about 14 years; Novartis is quoted at 42 months | Of 100 adults starting alpelisib, about 7 respond and are still on drug at week 24; once daily about 60 with trial-like persistence, 15 at the same 4-month stay |
# | Investors' questions | Eleven recurring questions answered from the model; the accelerated-approval bar (lower end above 15%) needs 7 of 20 responders | New tables saved as CSV files |
#
# **What changed from the fourth to the fifth generation (third review)**
#
# | Reviewer's point | What was done | Effect |
# |---|---|---|
# | Investigate the calibration gap (models expect 14 of 20, 12 seen) with real residuals and a yes/no model | Both added and compared with the bell curve and with recalibration (4d) | The bell curve's shape explains the gap only for the simplest model. With lesion size in the model the real misses still expect 13.5: three small-lesion patients fell short, which is within chance. The mix grows from six views to ten; the once-daily forecast stays at 64% |
# | Carry PK uncertainty into the final mix | The PK/PD members of the mix are now drawn from the PK simulation (4h, 4i) | Range a little wider (50-77, was 52-76) |
# | Fed against fasted was not like for like | Fasted now uses the same ten views; the food benefit is reported within each model (4e, 4i) | Fasted 60%. Food benefit 11 points (2 to 21) if exposure drives response, none if not |
# | Fit the inhibition curve directly; test the maximum | Direct fit; the absolute-80% level for a range of maxima; a check on how well Relay's scattered data pin the maximum down (1f, 3c) | Absolute-80% level about 6,500 ng/mL but soft: 5,500 to 8,500 |
# | PK uncertainty for all three IC80 readings | Done (3d) | Hours above: 19 (7-24), 2 (0-16) and 0 |
# | Later scans: both models are extremes; add one in between | A third, **stop-or-go** model: the empirical model with a 20% chance that a lesion has stopped for good (6b). The working forecast gives the three models equal weight | Ever responded 25.1 (was 25.0 with two models) |
# | Bootstrap donors by patient, not by scan | Done; the old weighting and a same-status weighting are sensitivities (6b) | 0.3 patients |
# | MRI measurement error | Illustrative errors of 3%, 5% and 10% as sensitivities; base stays at zero for lack of data (6b, 6d) | At 5%: "ever" up by as much as 0.6, "confirmed" down by as much as 0.9 |
# | Permanent discontinuation | Added. No patient had stopped by the cutoff, which supports about 3% per 12 weeks; 10-20% as a sensitivity (6b) | Base: confirmed about half a patient lower. Pessimistic: about 2 lower |
# | Case mix: also diagnosis and prior treatment | Three sensitivities, one characteristic at a time (5) | 0.3 patients at most |
# | Report chances of reaching thresholds | Tables and "at least k" charts for Part 1 and once daily (4i, 6d) | New |
# | Notebook too long; centralize settings | Frozen forecast and a contents table at the top; every setting and scenario in Section A0. The toy examples and charts were **not** moved to a supplement, because this notebook was asked to carry both | Navigation only |
#
# **How to read it.** Each section starts with plain-language text. Each statistical idea is introduced with a
# **toy example** before it is applied to the real data. Almost every line of code carries a comment. There are thirteen
# small functions (repeated dosing, a once-daily day, exposure summaries, the day summary, the levelling-off curve,
# the line fit, the yes/no fit, the event curve, a lottery draw, the lesion-size curve, two text formatters, and the lower end of an exact confidence interval);
# everything else runs top to bottom.
# Nothing outside this file is needed.
#
# **Health warning.** Public summary data only. Every concentration was read off a slide image. Only 20 patients
# have an MRI, in three dose groups. Read every output as a range.

# %% [markdown]
# ## A0. Setup and settings
#
# ### A0a. Libraries and model settings

# %%
# ---- Libraries -------------------------------------------------------------------------------
import io                                   # lets us read a table that is typed in as text
import itertools                            # lists every combination of a few values (used for the yes/no model's grid)
import numpy as np                          # arrays and maths
import pandas as pd                         # tables (already loaded for the frozen forecast above; repeated so this cell stands alone)
import matplotlib.pyplot as plt             # charts
from scipy.stats import norm                # the normal (bell-curve) distribution
from scipy.stats import t as student_t      # Student's t distribution (a bell curve with heavier tails)
from scipy.stats import beta as beta_dist   # the beta distribution (uncertainty about a percentage)
from scipy.optimize import curve_fit        # fits a curve to points by trying parameter values until the miss is smallest
from scipy.integrate import trapezoid      # area under a curve by the trapezoid rule (works with old and new NumPy)
import os                                   # file paths (for saving a copy of each chart)
import sys                                  # the Python version (printed in Section A0b, to help if something goes wrong)
import matplotlib                           # the chart library itself (its version and its drawing "backend")
import scipy                                # the maths library (its version)
try:                                                                           # find out whether this runs in a notebook
    from IPython.display import display     # nicer table output inside a notebook
except ImportError:                         # IPython is not installed (plain Python): print tables instead
    display = print                                                            # tables are then printed as plain text
# ---- Make the charts appear on any machine -------------------------------------------------------------------------------
# Inside Jupyter, JupyterLab, VS Code, Colab or Spyder, the two lines at the bottom ask for each chart to be drawn under its
# cell (the same as typing %matplotlib inline). Without them, a machine whose matplotlib is set to a "backend" with no
# screen (common on servers and in some company set-ups), or whose IPython and matplotlib versions do not match, runs
# every cell and shows no charts at all.
try:
    notebook_shell = get_ipython()          # this name exists only when the code runs inside IPython
except NameError:                                                              # get_ipython is missing: a plain 'python file.py'
    notebook_shell = None                   # plain "python file.py": nothing to do here
if notebook_shell is not None and hasattr(notebook_shell, "kernel"):   # a notebook (not the plain IPython terminal)
    notebook_shell.run_line_magic("matplotlib", "inline")              # draw charts under each cell

# ---- Reproducibility ---------------------------------------------------------------------------
rng = np.random.default_rng(2608)           # random-number generator with a fixed seed: same results on every run
rng_forecast = np.random.default_rng(2609)  # a separate one for Sections A5-A6, so editing Section A4 does not shift their draws
rng_toy = np.random.default_rng(1)          # a third one for the toy examples
N_SIM = 20000                               # simulated "what-if" worlds for the 32-patient forecast
PD_DRAWS = 2000                             # plausible exposure-response lines drawn per fit
N_PK_WORLDS = 600                           # simulated PK "worlds" when PK inputs are varied together (Sections A3d and A4h)

# ---- Model settings you may want to change (each is explained where it is first used) ----------
IC80 = 2980.0                               # ng/mL: the "IC80" line on Relay's 2026 slides (base case)
IC50 = 745.0                                # ng/mL: the "IC50" line on the same slides
FOOD_EFFECT = 1.5                           # fed / fasted exposure for a 400 mg dose (three estimates in Section A2b)
CV_EXPOSURE = 0.30                          # how much exposure differs between patients (evidence in Section A2b)
HALF_LIFE = 23.6                            # hours: terminal half-life in healthy volunteers
TMAX = 4.0                                  # hours: time of peak after one dose in healthy volunteers
RDI_400 = 0.77                              # share of the nominal dose actually taken in the 400 mg BID arm (median)
ARM_PRIOR = 3.0                             # weight (in "patients") given to all 20 patients when borrowing outcomes for a new patient
CASEMIX_BOOST = 3.0                         # case-mix sensitivity: a donor with the same mutation class counts this many times
P_SCAN_DONE = 0.95                          # chance that a scheduled MRI is done and readable
OWN_HISTORY_WEIGHT = 0.5                    # how much a patient's own last change counts versus other patients' changes
P11_CONFIRMED_BY_BICR = 0.95                # chance that central review confirms P11's week-24 case-study value
RESPONSE_CUT = -np.log(0.8)                 # a 20% volume reduction on the log scale (0.223)
EMAX_TESTS = [84.0, 86.0, 88.0, 90.0, 92.0, 95.0, 100.0]   # maximum pAKT inhibition (%) to try in Sections A1f and A3c (the fit gives about 89)
READING_ERROR = 0.5                         # points: how precisely the human inhibition curve can be read off the slide (Section A1f)
DOT_SCATTER = 8.0                           # points: scatter of Relay's individual measurements around that curve, judged by eye (Section A1f)
YES_NO_GRID_POINTS = 41                     # candidate values tried for each coefficient of the yes/no model (Section A4d)
YES_NO_SLOPE_PRIOR = 1.5                    # yes/no model: how far from zero a slope may plausibly be (in scaled units)

# ---- Steady state and the closest disclosed dose (Sections A3e to A3g) ----------------------------------------------
DOSE_TAKEN = {100: 1.0, 300: 1.0, 400: RDI_400}   # share of the nominal dose actually taken in each twice-daily arm (reported medians: 100%, 99% and 77%; the 99% is treated as a full dose)
DOSE_TAKEN_QD = 1.0                         # the same share for 400 mg once daily (assumed: taken in full)
MAIN_RECON = "AB: rebuilt, measured tail"   # the once-daily reconstruction shown as the main line (the other three give the range)
BUILD_UP_DAYS = 14                          # days simulated from the first dose in the build-up chart
EQUIVALENT_DOSES = np.arange(50, 501)       # twice-daily doses (mg) tried when looking for the one that matches once-daily dosing

# ---- Side effects against exposure, and the sweet-spot question (Sections A4j and A4k) ---------------------------------
SAFETY_PATIENTS = {100: 11, 300: 11, 400: 10}   # patients in the side-effect table, by arm (all 32 Part 1 patients)
SAFETY_EXPOSURE = "full dose"               # the 400 mg arm in the side-effect models: "full dose" (side effects come before dose cuts) or "as delivered"
NET_BENEFIT_WEIGHT = 1.0                    # in the net-benefit index, how many responses one side-effect event counts for (1 = equal weight)
SAFETY_DRAWS = 4000                         # plausible curves drawn for each outcome

# ---- Comparison with alpelisib (Section A7) ---------------------------------------------------------------------
SIZE_BANDS = [0.5, 1.0]                     # lesion-size bands for zovegalisib's patients: under 0.5 L, 0.5 to 1 L, 1 L and over
ALPELISIB_AUC_300 = 33224.0                 # alpelisib exposure over a day on 300 mg once daily, steady state (ng.h/mL; SOLAR-1 population PK)
ALPELISIB_IC50_CELL_NM = 74.0               # alpelisib IC50 for PI3K-alpha in cells (nM)
ALPELISIB_MOLAR_MASS = 441.5                # alpelisib molar mass (g/mol), to turn nM into ng/mL
ALPELISIB_PROTEIN_BOUND = 0.89              # share of alpelisib bound to plasma protein (only the free 11% acts on cells)
ALPELISIB_IC50_TUMOUR = 100.0               # alpelisib IC50 from a population model of tumour growth in cancer patients (ng/mL)

# ---- Relay's statements and the alpelisib prescription data (Section A12) ---------------------------------------
ADULT_SHARE = 1 / 3                         # share of Vijoice prescriptions written for adults (not public; EPIK-P1 had 18 adults of 57)
ADULT_SHARE_TESTS = [0.25, 1 / 3, 0.5]      # other guesses tried for that share
VIJOICE_PRICE = 32500.0                     # list price of one 28-day Vijoice pack ($; quoted in the Sep 2025 initiation; Relay quotes ~$36k a month)
RECENT_MONTHS = 12                          # months of prescription data averaged for "today" (the last 12 shown)
STAY_TESTS = [4, 12, 24, 42]                # average months on drug tried in the market arithmetic (today, 1 year, 2 years, Novartis's median)
REGULATORY_BAR = 0.15                       # lower end of the confidence interval must clear this response rate (EPIK-P2's bar, per Relay)
CI_LEVEL = 0.95                             # confidence level for that interval (EPIK-P2 used 97.5%; tried too)

# ---- Later scans (Section A6): three models, their weights, and every scenario ------------------------------
P_PERMANENT_STOP = 0.2                      # stop-or-go model: chance that a lesion has stopped shrinking for good (1 of 8 observed; Section A6b)
MRI_CV = 0.0                                # measurement error of one MRI volume in the base case (0 = readings taken as exact)
MRI_CV_TESTS = [0.03, 0.05, 0.10]           # illustrative measurement errors for the sensitivity runs (no reproducibility data are public)
STOP_TREATMENT = {100: 0.03, 300: 0.03, 400: 0.03}   # chance per 12 weeks that a patient stops treatment for good, by arm (evidence in Section A6b)
STOP_TREATMENT_HIGH = {100: 0.10, 300: 0.10, 400: 0.20}   # a pessimistic version for the sensitivity runs
STATUS_BOOST = 3.0                          # sensitivity: a donor with the same week-12 status (responder or not) counts this many times
LATER_SCAN_WEIGHTS = {"EMPIRICAL": 1.0, "STOP-OR-GO": 1.0, "PLATEAU": 1.0}   # weights of the three models in the working forecast
PART1_THRESHOLDS = [20, 22, 24, 26, 28]     # head counts (of 32) whose chance of being reached is reported

BASE_SETTINGS = {"model": "empirical",                 # "empirical" or "plateau"
                 "stop_shrinking": 0.0,                # empirical model: chance that a lesion has stopped changing for good
                 "cut_weeks": (22, 30),                # window for the data cut, weeks after 15 April
                 "persistence": [0.75, 0.50, 0.50],    # empirical model: slowing-down factor for the 1st, 2nd and 3rd further scan
                 "p_scan": P_SCAN_DONE,                # chance that a scheduled scan is done
                 "zero_chance": 0.0,                   # empirical model: chance of no change in a single interval
                 "drop_p11": False,                    # ignore P11's case-study scan (as a donor and for P11 itself)?
                 "donors": "all eleven",               # or "week 12 to 24 only"
                 "donor_weighting": "by patient",      # one ticket per donor patient; "by scan" = one per observed change (fourth generation)
                 "status_boost": 1.0,                  # tickets of donors with the same week-12 status as the patient (1 = no boost)
                 "first_scan": "by arm",               # or "mutation", "diagnosis", "prior" (case-mix tickets, Section A5)
                 "mri_cv": MRI_CV,                     # measurement error of one MRI volume
                 "stop_treatment": STOP_TREATMENT,     # chance per 12 weeks of stopping treatment for good, by arm
                 "group": "variant"}                   # "headline", "variant" or "sweep": only decides where the run is reported
VERSION_4 = {"donor_weighting": "by scan", "stop_treatment": {100: 0.0, 300: 0.0, 400: 0.0}}   # the two base settings that differ from the fourth generation
SCENARIOS = [
    {**BASE_SETTINGS, "name": "EMPIRICAL", "group": "headline"},
    {**BASE_SETTINGS, "name": "STOP-OR-GO", "stop_shrinking": P_PERMANENT_STOP, "group": "headline"},
    {**BASE_SETTINGS, "name": "PLATEAU", "model": "plateau", "group": "headline"},
    {**BASE_SETTINGS, "name": "Cutoff data plus the 12 first scans", "cut_weeks": (0, 0)},
    {**BASE_SETTINGS, "name": "Empirical: early cut, slow pace", "cut_weeks": (14, 22), "persistence": [0.50, 0.25, 0.25]},
    {**BASE_SETTINGS, "name": "Empirical: late cut, full pace", "cut_weeks": (28, 34), "persistence": [1.00, 1.00, 1.00]},
    {**BASE_SETTINGS, "name": "Empirical: reviewer's conservative case", "persistence": [0.50, 0.25, 0.25], "zero_chance": 0.25, "p_scan": 0.85},
    {**BASE_SETTINGS, "name": "Empirical: without P11's case-study scan", "drop_p11": True},
    {**BASE_SETTINGS, "name": "Empirical: week-12-to-24 donors only", "donors": "week 12 to 24 only"},
    {**BASE_SETTINGS, "name": "Empirical: donors weighted by scan, not by patient", "donor_weighting": "by scan"},
    {**BASE_SETTINGS, "name": "Empirical: same-status donors count triple", "status_boost": STATUS_BOOST},
    {**BASE_SETTINGS, "name": "Empirical: first scans matched on mutation class", "first_scan": "mutation"},
    {**BASE_SETTINGS, "name": "Empirical: first scans matched on diagnosis", "first_scan": "diagnosis"},
    {**BASE_SETTINGS, "name": "Empirical: first scans matched on prior treatment", "first_scan": "prior"},
    {**BASE_SETTINGS, "name": "Empirical: more patients stop treatment", "stop_treatment": STOP_TREATMENT_HIGH},
    {**BASE_SETTINGS, "name": "Empirical: fourth-generation settings", **VERSION_4},
    {**BASE_SETTINGS, "name": "Stop-or-go: more patients stop treatment", "stop_shrinking": P_PERMANENT_STOP, "stop_treatment": STOP_TREATMENT_HIGH},
    {**BASE_SETTINGS, "name": "Plateau: early cut", "model": "plateau", "cut_weeks": (14, 22)},
    {**BASE_SETTINGS, "name": "Plateau: late cut", "model": "plateau", "cut_weeks": (28, 34)},
    {**BASE_SETTINGS, "name": "Plateau: without P11's case-study scan", "model": "plateau", "drop_p11": True},
    {**BASE_SETTINGS, "name": "Plateau: 85% of scans done", "model": "plateau", "p_scan": 0.85},
    {**BASE_SETTINGS, "name": "Plateau: more patients stop treatment", "model": "plateau", "stop_treatment": STOP_TREATMENT_HIGH},
    {**BASE_SETTINGS, "name": "Plateau: fourth-generation settings", "model": "plateau", **VERSION_4},
]                                                                              # the Part 1 scenarios: one dictionary of settings each
MODEL_SETTINGS = {"EMPIRICAL": {}, "STOP-OR-GO": {"stop_shrinking": P_PERMANENT_STOP}, "PLATEAU": {"model": "plateau"}}   # what makes each headline model
SWEEP_WEEKS = [14, 18, 22, 26, 30, 34]                 # fixed data-cut weeks, for the timing charts
SWEEP_STOP = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]            # stop-or-go: chances of a permanent stop to try
for model_name, settings in MODEL_SETTINGS.items():    # sweeps that are run for each of the three models
    for week in SWEEP_WEEKS:                           # data cut fixed at one week
        SCENARIOS.append({**BASE_SETTINGS, **settings, "name": f"cut week {week}, {model_name}", "cut_weeks": (week, week), "group": "sweep"})   # add this row to the list
    for cv in MRI_CV_TESTS:                            # MRI measurement error
        SCENARIOS.append({**BASE_SETTINGS, **settings, "name": f"MRI error {cv:.0%}, {model_name}", "mri_cv": cv, "group": "sweep"})   # add this row to the list
for chance in SWEEP_STOP:                              # the stop-or-go model at other chances of a permanent stop
    SCENARIOS.append({**BASE_SETTINGS, "name": f"permanent stop {chance:.0%}", "stop_shrinking": chance, "group": "sweep"})   # add this row to the list

# ---- Once-daily forecast (Section A4i): the views that are mixed, each with its weight -----------------------
MIX_WEIGHTS = {                                                # (model group, version) -> weight
    ("PK/PD: all four drivers", "as fitted"): 1.0,             # exposure models, bell curve
    ("PK/PD: all four drivers", "recalibrated"): 1.0,          # ... with the response bar raised
    ("PK/PD: all four drivers", "borrowed residuals"): 1.0,    # ... with the real misses instead of a bell curve
    ("Yes/no: all four drivers", "as fitted"): 1.0,            # ... modelled as responded-or-not
    ("Lesion size only", "as fitted"): 1.0,                    # no exposure term, the same four ways
    ("Lesion size only", "recalibrated"): 1.0,
    ("Lesion size only", "borrowed residuals"): 1.0,
    ("Yes/no: lesion size only", "as fitted"): 1.0,
    ("Count: all arms pooled", "as fitted"): 1.0,              # 12 of 20, whatever the dose
    ("Count: placed by dose", "as fitted"): 1.0,               # between the 100 mg and 300 mg arms
}
JOINT_DRAWS = 50                            # plausible lines per fit inside each PK world (kept small: there are thousands of fits)
QD_COHORT_SIZES = [4, 6, 8, 10, 12, 15, 20] # candidate numbers of evaluable once-daily patients
QD_RATE_THRESHOLDS = [0.4, 0.5, 0.6, 0.7, 0.8]   # response rates whose chance of being reached is reported

# ---- PK uncertainty ranges (Sections A3d and A4h): a "primary" set and a wider "stress" set -----------
PK_RANGES = {
    "primary": {"cv": (0.20, 0.40),         # spread between patients: data say 21-34%
                "food": (1.3, 1.8),         # food effect at 400 mg: estimates 1.4, 1.5, 1.7
                "half_life": (19.0, 28.0),  # hours: 23.6 h with the 20% spread seen in volunteers
                "tmax": (3.0, 6.0),         # hours to peak
                "shared_sd": 0.10,          # error common to every measured level (digitizing, assay, which patients were sampled)
                "qd_sd": 0.10},             # extra error from converting twice-daily data to once-daily
    "stress":  {"cv": (0.20, 0.50),         # reviewer's wider stress range
                "food": (1.0, 2.0),         # includes "no food effect at all" as a downside test
                "half_life": (16.0, 36.0),  # reviewer's stress range
                "tmax": (2.0, 8.0),         # reviewer's stress range
                "shared_sd": 0.25,          # as large as the gap between ReInspire and breast-cancer patients at 400 mg fed
                "qd_sd": 0.20},             # twice the primary value
}

# %% [markdown]
# ### A0b. Plot style: the same as Section 0b
#
# The appendix draws its charts in the style of Section 0b (the brand guidelines): the same colours, fonts,
# sizes and `show_plot`, so its charts look like the main report's. Section 0b is the same block at the top of both
# notebooks: to change the look of the appendix's charts, change Section 0b in this notebook and re-run (and do the same
# in the main report to keep the two alike). The cell below only names the colours of ideas that appear in the
# appendix alone. Charts are saved in their own folder, `figures_appendix`, with an A in their names (Plot A2.5 becomes
# `figures_appendix/plot_A2.5.png` and `.pdf`).
#
# | Setting | What it does | Other choices |
# |---|---|---|
# | `COLOR_FED`, `COLOR_FASTED` | With food / fasted in the PK sections (A1, A2) | any two chart colours not used for the arms in the same chart |
# | `COLOR_EMPIRICAL`, `COLOR_PLATEAU`, `COLOR_STOP_OR_GO` | The three models of later scans (A6) | chart colours 1 to 3, in brand order |
# | `COLOR_PRIMARY`, `COLOR_STRESS` | Primary and stress uncertainty ranges (A4i) | any two chart colours |
# | `COLOR_AS_FITTED`, `COLOR_RECALIBRATED`, `COLOR_BORROWED`, `COLOR_YES_NO` | The four ways of turning shrinkage into a response chance (A4c to A4g) | chart colours 1 to 3 and black |
# | `COLOR_HIGHLIGHT` | One item picked out from the rest | any chart colour other than the rest's |
# | `PLUM_SHADES` | A plum scale, light to dark, for a chart with more doses than the five plum tones (Plot A1.8) | a gold scale from `GOLD_TONES` |

# %%
COLOR_FED, COLOR_FASTED = PLUM, SIENNA               # with food / fasted (A1, A2)
COLOR_EMPIRICAL, COLOR_PLATEAU = PLUM, GOLD          # two of the three models for later scans (A6)
COLOR_STOP_OR_GO = TEAL                              # the third model for later scans (A6)
COLOR_PRIMARY, COLOR_STRESS = PLUM, GOLD             # primary and stress uncertainty ranges (A4i)
COLOR_AS_FITTED, COLOR_RECALIBRATED = PLUM, GOLD     # a model as fitted / after recalibration (A4)
COLOR_BORROWED, COLOR_YES_NO = TEAL, INK             # the two other ways of turning shrinkage into a response chance (A4d)
COLOR_HIGHLIGHT = GOLD                               # one item picked out from the rest
PLUM_SHADES = matplotlib.colors.LinearSegmentedColormap.from_list("plum_shades", [PLUM_TONES[4], PLUM_TONES[0]])   # light to dark plum
pd.set_option("display.max_rows", 80)                # show all rows of the appendix's small tables
print(f"Appendix charts use the Section 0b style: {chart_fonts[0]} text, {title_font} titles, saved in {os.path.abspath(PLOT_FOLDER)}")   # show the result as a sentence
# %% [markdown]
# ### A0c. The model at a glance: what kind of PK/PD model this is
#
# **In one sentence.** This is a *sequential, empirical* PK/PD model built from published summary data. It works out
# blood levels first (PK), then what those levels do to the target (PD), then how exposure relates to lesion shrinkage
# in the 20 scanned patients, and finally simulates the patients not yet reported.
#
# **What it is not.** It is not a population PK/PD model fitted to individual patients' blood samples. No such data
# are public. Every level was read off a chart of *arm means*, PK cannot be linked to individual MRI results, and the
# once-daily dose has not been measured in patients at all. Section A10 lists every input with its source.
#
# **The six blocks**
#
# | Block | Kind of model | How it was built | Main numbers and where they come from | Section |
# |---|---|---|---|---|
# | 1. Blood levels on twice-daily dosing | None needed: these are measured | Arm-mean levels at 0, 1, 2, 4, 6, 8 and 12 hours on day 15 with food, joined by straight lines and repeated for the second dose of the day | Averages of 1,738, 4,663 and 7,181 ng/mL on 100, 300 and 400 mg BID (investor deck of 19 May 2026, slide 11; 6, 6 and 7 patients). Exposure rises in proportion to dose (exponent 0.99) | 1c, 2b |
# | 2. Blood levels on 400 mg once daily | Superposition: every dose leaves the same curve behind, and the curves add up | Four reconstructions. Two add up a single-dose shape (the healthy volunteers' curve, or a one-compartment curve with a half-life of 23.6 h and a peak at 4 h). Two take the measured 400 mg BID curve apart into "this dose" and "what is left of the previous dose". The daily amount is half that of 400 mg BID | Average 3,360 to 3,590 ng/mL and trough 2,400 to 2,930 with food. Single-dose shape: Shen et al., ACCP 2026 poster 704 (600 mg, 8 healthy men), used for shape only, never for level | 2a, 2d |
# | 3. Differences between patients, and food | Log-normal multipliers | 200 virtual patients, each running a fixed percentage above or below the average curve. Fasted levels are fed levels divided by the food effect | Spread (CV) of 30%, from error bars and quartiles on Relay's slides. Food effect 1.5 (three estimates, 1.4 to 1.7) | 2c, 3b |
# | 4. Effect on the target (PD) | Levelling-off (Emax) curve with no delay: inhibition follows the blood level hour by hour | Relay's IC50 and IC80 lines define the base curve. A curve fitted to the 2023 human plasma data gives the maximum | IC50 745 and IC80 2,980 ng/mL (2026 slides). Human curve: maximum 88.8%, half-maximal level 711 ng/mL (AACR 2023, slide 10). IC80 is 80% of the maximum | 1f, 3a, 3e |
# | 5. Exposure to shrinkage to response | Linear regression on the log of shrinkage, then a rule for "20% or more" | 11 regressions on the 20 scanned patients: no exposure at all, daily dose, and four exposure summaries (average level, trough, pathway inhibition, time above IC80), each with lesion size. Four ways of turning predicted shrinkage into a response chance; ten views are averaged | Week-12 volume change in 20 patients, 12 of them responders (ISSVA 2026 slides). Share of dose taken in the 400 mg arm: 77% (slide 10) | 4 |
# | 6. Forecast | Simulation | The 12 unscanned Part 1 patients are drawn from the fitted models; later scans follow three models of how responses deepen over time | The frozen forecast at the top | 5, 6 |
#
# **The assumptions that carry the most weight**
#
# * *Blood levels scale with dose and doses add up* (linear PK). Supported on twice-daily dosing with food (exponent
#   0.99 across 100 to 400 mg); assumed for once-daily dosing.
# * *Day 15 is steady state.* With a half-life of about a day, levels settle within a week (Section A3f).
# * *400 mg once daily carries half the daily exposure of 400 mg twice daily.* This follows from the first point.
# * *Inhibition follows the blood level without delay.* Standard for a reversible kinase inhibitor; not tested here.
# * *The link from exposure to response rests on three dose arms.* PK was measured in 19 patients who cannot be matched
#   to their scans, so each patient is given the average exposure of their arm.
#
# Sections A3f to A3h apply blocks 1 to 4 to every regimen; 3h walks through two of them number by number.

# %%
# ---- PLOT A0.1: the model as a chain of six blocks ------------------------------------------------------------------
plot_legend = ("the version 10 model as a chain of six blocks, read in order. Each box names a block, says in a line "
               "what it does, and gives the appendix section that holds it; the arrows show which block passes its "
               "result to the next. The chain runs from the measured blood levels, through the rebuilt once-daily "
               "day and the response models, to the Part 1 and once-daily forecasts.")   # the legend, printed under the chart
# Chart type: a flow diagram drawn with boxes and arrows. Alternatives: the table above.
blocks = [    # (title, what it is, where to find it, colour)
    ("1. Blood levels on twice-daily dosing", "Measured arm means on day 15 with food: 100, 300 and 400 mg BID", "Sections A1c, A2b", PLUM),
    ("2. Blood levels on 400 mg once daily", "Projected by adding up doses (superposition): four reconstructions", "Sections A2a, A2d", PLUM),
    ("3. Patients differ, and food matters", "200 virtual patients with a 30% spread; fasted = fed / 1.5", "Sections A2c, A3b", PLUM),
    ("4. Effect on the target", "Levelling-off curve without delay; IC80 = 80% of the maximum", "Sections A1f, A3a, A3e", TEAL),
    ("5. Exposure to shrinkage to response", "11 regressions on the 20 scanned patients; ten views averaged", "Section A4", GOLD),
    ("6. Forecast", "The 32 Part 1 patients and the 400 mg once-daily cohort", "Sections A5, A6", GOLD),
]
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 2.4))                 # one tall chart
for position, (title, what, where, colour) in enumerate(blocks):              # one box per block
    top = len(blocks) - position                                              # boxes run from the top down
    ax.add_patch(plt.Rectangle((0.0, top - 0.80), 1.0, 0.68, facecolor=colour, edgecolor=colour, alpha=0.14, linewidth=THIN_LINE))   # the box
    ax.text(0.025, top - 0.33, title, fontsize=FONT_SIZE + 1, fontweight="bold", color=INK, va="center")   # what the block is called
    ax.text(0.025, top - 0.61, what, fontsize=NOTE_SIZE, color=INK, va="center")   # what it does
    ax.text(0.975, top - 0.33, where, fontsize=NOTE_SIZE, color=INK_SOFT, va="center", ha="right")   # where to find it
    if position < len(blocks) - 1:                                            # an arrow to the next box
        ax.annotate("", xy=(0.5, top - 1.12), xytext=(0.5, top - 0.80), arrowprops={"arrowstyle": "->", "color": INK_SOFT, "linewidth": THIN_LINE})   # a label joined to its point by a line
for colour, label in [(PLUM, "PK: blood levels"), (TEAL, "PD: effect on the target"), (GOLD, "Response and forecast")]:   # what the colours mean
    ax.plot([], [], "s", color=colour, alpha=0.5, markersize=MARKER_SIZE + 2, label=label)   # an empty line, only to add a legend entry
ax.set_xlim(-0.02, 1.02)                                                      # a little margin left and right
ax.set_ylim(-0.25, len(blocks) + 0.05)                                        # room at the bottom for the colour key
ax.axis("off")                                                                # no axes: this is a diagram
ax.set_title("The model as a chain of six blocks")                            # chart title
ax.legend(loc="lower center", ncol=3)                                         # the colour key
plot_source = ('This appendix: a diagram of the version 10 model (data sources in Section A10)')   # where the data come from, printed under the chart
show_plot("A0.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)
# %% [markdown]
# **Where each frozen number is worked out.** Plot A0.2 shows which appendix sections feed each number of the frozen
# forecast. The Part 1 counts rest on the data (A1) and on the simulations of the first and later scans (A5, A6); the
# once-daily forecast rests on the data, the PK (A2), target coverage (A3) and the response models (A4). Sections A7 and
# A12 add context (alpelisib, Relay's statements, investors' questions) but do not change any frozen number.

# %%
# ---- PLOT A0.2: which appendix sections feed each frozen number ----------------------------------------------------------------
plot_legend = ("each row is an appendix section; each column is one number of the frozen forecast. A large dot "
               "means that the section feeds that number (plum for the Part 1 counts, teal for the once-daily "
               "forecast); a faint dot means it does not. Grey dots in the last column mark sections that give "
               "context but change no frozen number. Sections A8 to A11 (summary, results, sources and checks) "
               "collect the others and are not shown.")   # the legend, printed under the chart
# Chart type: a dot matrix. Alternatives: the table in the title cell.
feeds_rows = [                                                                # (section, columns it feeds)
    ("A1. Data", [0, 1, 2, 3, 4]),
    ("A2. Blood levels (PK)", [3, 4]),
    ("A3. Target coverage (IC80)", [3, 4]),
    ("A4. Response and side effects", [3, 4]),
    ("A5. Part 1: first scan", [0, 1, 2]),
    ("A6. Part 1: later scans", [1, 2]),
    ("A7. Alpelisib", [5]),
    ("A12. Relay and investors", [5]),
]
feeds_columns = ["First scan\n19.6 of 32", "Ever\nresponded\n25.1", "Confirmed\n21.9", "Once daily\nfed 64%", "6.4 of 10\nonce daily", "Context\nonly"]   # one column per frozen number, and a last one for context
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for y, (section, columns) in zip(range(len(feeds_rows))[::-1], feeds_rows):   # first section at the top
    for x in range(len(feeds_columns)):                                        # each column
        if x in columns:                                                      # this section feeds this number
            colour = GREY if x == len(feeds_columns) - 1 else (COLOR_QD_FED if x >= 3 else PLUM)   # colour by kind: plum for Part 1, teal for once daily, grey for context
            ax.plot(x, y, MARKER, color=colour, markersize=MARKER_SIZE + 4)   # a filled dot
        else:                                                                  # the section does not feed this number
            ax.plot(x, y, MARKER, color=GREY_TONES[4], markersize=MARKER_SIZE - 2)   # a pale dot: not used
ax.set_xticks(range(len(feeds_columns)))                                      # one column per frozen number
ax.set_xticklabels(feeds_columns, fontsize=NOTE_SIZE)                         # their names
ax.xaxis.tick_top()                                                           # names above the dots
ax.set_yticks(range(len(feeds_rows)))                                         # one row per section
ax.set_yticklabels([row[0] for row in feeds_rows][::-1])                      # their names
ax.set_xlim(-0.6, len(feeds_columns) - 0.4)                                   # room around the dots
ax.set_ylim(-0.6, len(feeds_rows) - 0.4)                                       # y-axis range
ax.grid(False)                                                                # the dots carry it
for side in ("top", "right", "bottom", "left"):                                # each side of the frame
    ax.spines[side].set_visible(False)                                        # no frame
ax.tick_params(length=0)                                                      # no tick marks
ax.set_title("Where each frozen number is worked out", pad=48)                # chart title, above the column names
plot_source = ('This appendix: a diagram of the version 10 model (data sources in Section A10)')   # where the data come from, printed under the chart
show_plot("A0.2", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# ## A1. Data
#
# **The question.** What has been published about ReInspire's Part 1 patients, their blood levels and the drug's effect
# on its target, and how far can each number be trusted?
#
# **Why it matters.** Every later section starts from these numbers. Most were read off slides, so each is typed in once
# here, with its source and any doubt about it.
#
# **What this section does.** It sets out the 20 scanned patients (A1a) and what is known about the 12 not yet scanned
# (A1b), then the three sets of blood levels: ReInspire patients with food (A1c), healthy volunteers after one fasted dose
# (A1d) and breast-cancer patients (A1e). It ends with the inhibition curve measured with patients' plasma (A1f).
#
# ### A1a. The 20 patients with an MRI by 15 April 2026
#
# One row per column of the waterfall slide (ISSVA 2026; the same chart is slide 12 of the 19 May investor deck).
#
# * **Two diagnosis labels.** Relay's investor slide labels four patients differently from the ISSVA and
#   PeDRA slides (P03, P11, P12, P13). Both are kept. Diagnosis is not used in the model.
# * **P06** crossed the 20% line at its next scan, after the cutoff (arrow on slide 12, asterisk on slide 13).
#   The depth was not published.
# * **P08** is the case-study patient on slide 18: -19.8% at week 24.
# * **P11** has a week-24 value of -53% from its case-study slide (slide 20). That scan was taken after the cutoff, and
#   the slide does not say it was read by the central reviewers (BICR). It is used, with caution (Section A6).
# * `mutation`: K = kinase-domain, NK = non-kinase, Unk = none documented.
#   `prior`: A = alpelisib, S = sirolimus.

# %%
# The patient table, typed in as comma-separated text (blank = no scan yet, or not applicable)
patient_text = """ID,dose_BID,ISSVA_dx,investor_dx,PROS_subtype,mutation,prior,baseline_L,W12,W24,W36,April_BOR,note
P01,100,LM,LM,,NK,S,0.4,6.3,,,SD,
P02,100,PROS,PROS,KTS,NK,A+S,5.4,-2.5,3.5,8.9,SD,Growing at three scans
P03,400,VeM,PROS,,NK,S,0.5,-3.5,,,SD,
P04,400,PROS,PROS,FAO,NK,No prior,0.9,-6.4,,,SD,
P05,400,PROS,PROS,KTS,Unk,A+S,1.2,-15.9,,,SD,
P06,100,PROS,PROS,FAO,K,No prior,0.4,-18.2,,,SD,Crossed 20% at its next scan after the cutoff (depth not published)
P07,100,PROS,PROS,FAVA,Unk,A+S,0.8,-1.4,-19.5,,SD,
P08,100,PROS,PROS,KTS,NK,No prior,18.0,-12.7,-19.8,,SD,Case-study patient: -19.8% at week 24
P09,300,PROS,PROS,CLOVES,NK,S,3.4,-20.7,,,uVR,
P10,100,PROS,PROS,CLOVES,K,A,0.9,-21.8,,,uVR,
P11,300,LM,PROS,,NK,A+S,0.2,-31.4,-53.0,,uVR,W24 value from a case-study slide; scan after the cutoff
P12,400,PROS,VeM,KTS,Unk,No prior,2.7,-36.7,,,uVR,
P13,100,PROS,LM,KTS,K,No prior,0.4,-38.1,,,uVR,
P14,300,PROS,PROS,KTS,NK,No prior,1.0,-41.0,,,uVR,
P15,400,PROS,PROS,CLOVES,K,A+S,1.2,-53.7,,,uVR,
P16,400,PROS,PROS,FAVA,NK,A+S,0.1,-44.1,-54.2,,cVR,
P17,300,PROS,PROS,CLOVES,NK,A+S,0.2,-49.0,-55.5,,cVR,
P18,400,PROS,PROS,KTS,NK,S,0.3,-50.7,-54.4,-61.2,cVR,
P19,300,LM,LM,,K,No prior,0.1,-69.3,,,uVR,
P20,300,LM,LM,,Unk,S,0.1,-70.9,-75.6,-85.0,cVR,
"""
patients = pd.read_csv(io.StringIO(patient_text))             # turn the text into a table
N_KNOWN = len(patients)                                       # 20 patients with at least one scan
ARMS = [100, 300, 400]                                        # the three randomised dose arms (mg, twice daily)
arm_of_patient = patients["dose_BID"].values                  # each patient's dose arm
display(patients.astype(object).fillna(""))                   # show the table, missing values blank

# Sanity checks against the slide: 2/7, 6/6 and 4/7 responders at week 12
week12_response = patients["W12"] <= -20                                       # True for a week-12 responder
check = week12_response.groupby(patients["dose_BID"]).agg(["sum", "count"])    # responders and patients per arm
check.columns = ["week-12 responders", "patients"]                             # friendlier column names
print(check)                                                                   # should show 2/7, 6/6 and 4/7
assert check["week-12 responders"].tolist() == [2, 6, 4]                       # stop if the table was mistyped

# %%
# ---- PLOT A1.1: best lesion change so far, one bar per patient ("waterfall") ---------------------------------
plot_legend = ('how far each lesion had shrunk at its best scan by the cutoff. Bars that reach the dashed line are '
               "responders. P11's later week-24 value (after the cutoff, from its case-study slide) is the open dot, "
               'not its bar.')   # the legend, printed under the chart
# Chart type: vertical bars, coloured by dose arm. Alternatives: sort the bars by arm, or use dots instead of bars.
best_change = patients[["W12", "W24", "W36"]].min(axis=1).values             # most negative change in the table
best_by_cutoff = best_change.copy()                                           # Relay's waterfall shows the best change BY THE CUTOFF
p11 = int(np.where(patients["ID"] == "P11")[0][0])                            # P11's week-24 scan came after the cutoff (case-study
best_by_cutoff[p11] = patients["W12"].iloc[p11]                               # slide), so its bar is its week-12 value, -31.4%
assert np.all(np.diff(best_by_cutoff) <= 0)                                   # the bars now fall steadily, as on Relay's waterfall
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for arm in ARMS:                                                              # draw one arm at a time so each gets a legend entry
    in_arm = arm_of_patient == arm                                            # which patients are in this arm
    ax.bar(np.arange(N_KNOWN)[in_arm], best_by_cutoff[in_arm], width=BAR_SIZE, color=COLOR_ARM[arm], label=f"{arm} mg BID")   # bars
ax.plot(p11, patients["W24"].iloc[p11], MARKER, markerfacecolor="white", markeredgecolor=COLOR_ARM[300], markeredgewidth=1.2,
        markersize=MARKER_SIZE + 1.5, linestyle="none", label="P11 at week 24 (case-study slide, after the cutoff)")   # the later value
ax.axhline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response threshold
p06_position = int(np.where(patients["ID"] == "P06")[0][0])                   # where P06 sits on the x axis
ax.annotate("P06 crossed after the cutoff", xy=(p06_position, 0.5), xytext=(p06_position + 0.8, 8), color=INK,
            fontsize=NOTE_SIZE, arrowprops={"arrowstyle": "-", "color": INK_SOFT, "linewidth": 0.8})   # pointer to P06, in the empty space above
ax.set_ylim(-90, 14)                                                          # room above zero for the note
ax.set_xticks(np.arange(N_KNOWN))                                             # one tick per patient
ax.set_xticklabels(patients["ID"], rotation=90)                               # patient labels, turned to fit
ax.set_ylabel("Best change by the cutoff (%)")                                # y-axis title
ax.set_title("Best lesion change by the cutoff (dashed line = 20% response threshold)")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="lower left")                                                   # arm colours
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); Relay, Vascular '
               'Anomalies Update, May 2026, slides 12 and 13')   # where the data come from, printed under the chart
show_plot("A1.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A1.2 (three charts, one per arm): every patient's scans over time ----------------------------------
plot_legend = ("one line per patient in this arm: the change in lesion volume from the start (vertical axis) at each "
               "scan, by weeks on treatment (horizontal axis). The horizontal line at -20% is the response line. "
               "Lines that keep falling are lesions still shrinking; P02 (100 mg) rises. P02 and P06 are drawn in "
               "gold where shown.")   # the legend, printed under the chart
# Chart type: line per patient. Alternatives: all arms on one chart coloured by arm (busier), or a table.
label_nudge = {"P07": 2.5, "P08": -2.5, "P06": 2.0, "P10": -2.0, "P11": 2.0, "P17": -2.0, "P19": 2.5, "P15": -2.5, "P03": 1.5, "P04": -1.5}   # move a few ID labels up or down so they do not sit on each other
for arm in ARMS:                                                              # one separate chart per arm
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                   # a new single chart
    for i in np.where(arm_of_patient == arm)[0]:                              # each patient in this arm
        row = patients.iloc[i]                                                # this patient's record
        weeks = np.array([0, 12, 24, 36])                                     # baseline and the three scan times
        changes = np.array([0, row["W12"], row["W24"], row["W36"]], dtype=float)   # % change at each (blank = not scanned)
        seen = ~np.isnan(changes)                                             # which scans exist
        highlighted = row["ID"] in ["P06", "P02"]                             # the two patients worth pointing out
        ax.plot(weeks[seen], changes[seen], marker=MARKER, color=COLOR_HIGHLIGHT if highlighted else COLOR_ARM[arm])   # the line
        ax.text(weeks[seen][-1] + 0.6, changes[seen][-1] + label_nudge.get(row["ID"], 0), row["ID"], color=INK_SOFT,
                fontsize=NOTE_SIZE, va="center")                          # ID at the line's end
    ax.axhline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response threshold
    ax.set_xticks([0, 12, 24, 36])                                            # scan weeks
    ax.set_xlim(-1, 40)                                                       # room for the ID labels
    ax.set_ylim(-92, 14)                                                      # same scale on all three charts
    ax.set_xlabel("Weeks on treatment")                                       # x-axis title
    ax.set_ylabel("Lesion volume change from baseline (%)")                   # y-axis title
    ax.set_title(f"{arm} mg BID: each patient's scans" + (" (gold: P02 and P06)" if arm == 100 else ""))   # chart title
    plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); Relay, Vascular '
               'Anomalies Update, May 2026, slides 12 and 13')   # where the data come from, printed under the chart
    show_plot(f"A1.2_{arm}mg", plot_legend, plot_source)                                                     # draw the chart (and save a copy)

# %%
# ---- PLOT A1.3: does lesion size matter? --------------------------------------------------------------------
plot_legend = ("one dot per patient: the change in lesion volume at week 12 (vertical axis) against the starting "
               "lesion volume (horizontal axis, litres on a log scale, 0.1 to 18 L), coloured by dose arm (darker = "
               "higher dose). The horizontal line at -20% is the response line. Small lesions tend to shrink more.")   # the legend, printed under the chart
# Chart type: scatter. Alternatives: bars of average shrinkage for small / medium / large lesions.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for arm in ARMS:                                                              # one colour per arm
    in_arm = arm_of_patient == arm                                            # patients in this arm
    ax.plot(patients["baseline_L"][in_arm], patients["W12"][in_arm], MARKER, color=COLOR_ARM[arm], label=f"{arm} mg BID")   # dots
ax.axhline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response threshold
ax.set_xscale("log")                                                          # volumes span 0.1 to 18 litres, so use a log axis
ax.set_xlabel("Lesion volume at baseline (litres, log scale)")                # x-axis title
ax.set_ylabel("Change at week 12 (%)")                                        # y-axis title
ax.set_title("Smaller lesions shrank more by week 12")                        # chart title
ax.legend(loc="upper left")                                                   # arm colours
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); Relay, Vascular '
               'Anomalies Update, May 2026, slides 12 and 13')   # where the data come from, printed under the chart
show_plot("A1.3", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### A1b. The 12 patients not yet scanned at the cutoff, and what is known about them
#
# 32 patients were randomised (11 / 11 / 10). Subtracting the 20 above leaves 4, 5 and 3 patients.
# The ISSVA demographics slide gives each arm's totals for diagnosis, mutation class and prior treatment.
# Subtracting the 20 scanned patients from those totals tells us the **mix** of the remaining 12, though not who is who.

# %%
# Arm totals for all 32 randomised patients (ISSVA 2026, slide 6)
demographics_text = """group,category,100,300,400
diagnosis,PROS,8,6,8
diagnosis,LM,3,4,1
diagnosis,VeM,0,1,1
mutation,K,4,4,2
mutation,NK,4,6,6
mutation,Unk,3,1,2
prior,Prior A or S,8,8,7
prior,No prior,3,3,3
"""
demographics = pd.read_csv(io.StringIO(demographics_text))                    # turn the text into a table
arm_size = {100: 11, 300: 11, 400: 10}                                        # patients randomised to each arm

# The same categories for each of the 20 scanned patients
category_of_patient = {
    "diagnosis": patients["ISSVA_dx"].values,                                 # PROS, LM or VeM (ISSVA labels)
    "mutation": patients["mutation"].values,                                  # K, NK or Unk
    "prior": np.where(patients["prior"].values == "No prior", "No prior", "Prior A or S"),   # any prior alpelisib or sirolimus
}

rows = []                                                                     # start an empty list of table rows
remaining_count = {}                                                          # (arm, group, category) -> patients not yet scanned
for _, line in demographics.iterrows():                                       # one line of the demographics table at a time
    entry = {"group": line["group"], "category": line["category"]}            # start a table row
    for arm in ARMS:                                                          # each arm
        scanned = np.sum((arm_of_patient == arm) & (category_of_patient[line["group"]] == line["category"]))   # among the 20
        remaining_count[(arm, line["group"], line["category"])] = int(line[str(arm)] - scanned)   # randomised minus scanned
        entry[f"{arm} mg: scanned"] = int(scanned)                            # known patients
        entry[f"{arm} mg: remaining"] = int(line[str(arm)] - scanned)         # patients still to be scanned
    rows.append(entry)                                                        # add the row
remaining_table = pd.DataFrame(rows)                                          # collect into a table
display(remaining_table)                                                      # show it
assert min(remaining_count.values()) >= 0                                     # a negative count would mean a mistyped table

# Labels for the 12 new patients: dose arm, and each characteristic in the known proportions.
# Within an arm the order is arbitrary, and the three characteristics are labelled independently of one another
# (the slide gives each total separately, not who has which combination), so they are only ever used one at a time.
new_arms = np.array([arm for arm in ARMS for _ in range(arm_size[arm] - int(np.sum(arm_of_patient == arm)))])   # 4, 5 and 3 new patients
new_labels = {}                                                               # characteristic -> label of each new patient
for group in ["diagnosis", "mutation", "prior"]:                              # the three characteristics
    labels = []                                                               # labels in arm order
    for arm in ARMS:                                                          # one arm at a time
        for category in demographics.loc[demographics["group"] == group, "category"]:   # each category of this characteristic
            labels += [category] * remaining_count[(arm, group, category)]    # that many remaining patients have it
    new_labels[group] = np.array(labels)                                      # as an array, for easy comparisons
    assert len(labels) == len(new_arms)                                       # every new patient got a label
new_mutation = new_labels["mutation"]                                         # short name used in the charts
new_ids = [f"P{i}" for i in range(21, 33)]                                    # labels P21 to P32
N_NEW = len(new_arms)                                                         # 12
N_ALL = N_KNOWN + N_NEW                                                       # 32
assert [int(np.sum(new_arms == arm)) for arm in ARMS] == [4, 5, 3]            # 4, 5 and 3 new patients per arm
print("New patients:", dict(zip(new_ids, [f"{a} mg, {m}" for a, m in zip(new_arms, new_mutation)])))   # arm and assumed mutation class

# %%
# ---- Response rate at week 12 in each subgroup of the 20 scanned patients (matches Relay's subgroup slide) ----
subgroup_rows = []                                                            # start an empty list of table rows
subgroups = [("All patients", np.ones(N_KNOWN, dtype=bool))]                  # (label, which patients)
subgroups += [(f"{arm} mg BID", arm_of_patient == arm) for arm in ARMS]       # by arm
subgroups += [("PROS", category_of_patient["diagnosis"] == "PROS"), ("LM or VeM", category_of_patient["diagnosis"] != "PROS")]   # add the subgroups by diagnosis
subgroups += [("Kinase mutation", category_of_patient["mutation"] == "K"), ("Non-kinase mutation", category_of_patient["mutation"] == "NK"),
              ("No mutation documented", category_of_patient["mutation"] == "Unk")]   # ... by mutation class
subgroups += [("Prior alpelisib or sirolimus", category_of_patient["prior"] == "Prior A or S"), ("No prior", category_of_patient["prior"] == "No prior")]   # ... by earlier treatment
for label, members in subgroups:                                              # one row per subgroup
    subgroup_rows.append({"subgroup": label, "responders": int(week12_response[members].sum()), "patients": int(members.sum()),
                          "rate (%)": week12_response[members].mean() * 100})   # responders, patients and rate
subgroup_table = pd.DataFrame(subgroup_rows)                                  # collect into a table
display(subgroup_table.round(0))                                              # show it

# ---- PLOT A1.4: response rate by subgroup ----------------------------------------------------------------------
plot_legend = ("one row per subgroup of the 20 scanned patients: all patients, each dose arm, diagnosis (PROS; LM or "
               "VeM), mutation class (kinase, non-kinase, none documented) and prior treatment (alpelisib or "
               "sirolimus, or none). The dot is the subgroup's week-12 response rate at the cutoff, with the count "
               "beside it; the vertical line is the rate of all 20 (60%). Only dose arm and mutation class differ "
               "much, and each subgroup has very few patients.")   # the legend, printed under the chart
# Chart type: horizontal dots with "responders / patients" written beside them. Alternatives: bars; a table.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.5))                 # one chart, a little taller for 11 rows
positions = np.arange(len(subgroup_table))                                    # one row per subgroup
ax.plot(subgroup_table["rate (%)"], positions, MARKER, color=PLUM)            # the rates
for position, row in zip(positions, subgroup_rows):                           # write the counts beside each dot
    ax.text(row["rate (%)"] + 3, position, f"{row['responders']}/{row['patients']}", color=INK, fontsize=NOTE_SIZE, va="center")   # a label written on the chart
ax.axvline(60, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the overall rate, for reference
ax.set_yticks(positions)                                                      # one tick per subgroup
ax.set_yticklabels(subgroup_table["subgroup"])                                # subgroup names
ax.invert_yaxis()                                                             # first subgroup on top
ax.set_xlim(0, 112)                                                           # room for the labels
ax.set_xlabel("Week-12 response rate at the cutoff (%)")                      # x-axis title
ax.set_title("Response rate by subgroup (dashed line = all 20 patients)")     # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); Relay, Vascular '
               'Anomalies Update, May 2026, slide 10 (arm sizes and demographics)')   # where the data come from, printed under the chart
show_plot("A1.4", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A1.5: mutation mix, scanned 20 versus remaining 12 ------------------------------------------------------
plot_legend = ("the mix of PIK3CA mutation classes among the 20 scanned patients (left bar of each pair) and the 12 "
               "patients not yet scanned at the cutoff (right bar), as shares of each group. The remaining patients "
               "include relatively more kinase-domain mutations, the best-responding class so far.")   # the legend, printed under the chart
# Chart type: grouped bars. Alternatives: two stacked bars; a table.
classes = ["K", "NK", "Unk"]                                                  # the three mutation classes
class_names = ["Kinase", "Non-kinase", "None documented"]                     # readable names
share_scanned = [np.mean(category_of_patient["mutation"] == c) * 100 for c in classes]   # % of the 20 scanned
share_remaining = [np.mean(new_mutation == c) * 100 for c in classes]         # % of the 12 remaining
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
positions = np.arange(3)                                                      # three groups of bars
ax.bar(positions - 0.2, share_scanned, width=0.36, color=PLUM, label="20 scanned patients")       # left bar of each pair
ax.bar(positions + 0.2, share_remaining, width=0.36, color=GOLD, label="12 remaining patients")   # right bar of each pair
for position, a, b in zip(positions, share_scanned, share_remaining):         # value labels above the bars
    ax.text(position - 0.2, a + 1.5, f"{a:.0f}%", ha="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
    ax.text(position + 0.2, b + 1.5, f"{b:.0f}%", ha="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xticks(positions)                                                      # one tick per class
ax.set_xticklabels(class_names)                                               # class names
ax.set_ylabel("Share of patients (%)")                                        # y-axis title
ax.set_title("PIK3CA mutation class: scanned versus remaining patients")      # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper right")                                                  # which bar is which
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); Relay, Vascular '
               'Anomalies Update, May 2026, slide 10 (arm sizes and demographics)')   # where the data come from, printed under the chart
show_plot("A1.5", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### A1c. Blood levels in ReInspire patients (fed, day 15)
#
# Mean plasma concentration and standard deviation over one 12-hour dosing interval at steady state, by dose arm.
# Source: Relay's 19 May 2026 investor deck, slide 11. The chart was digitized from two copies of the deck
# (the image in the SEC filing and the chart image inside Relay's own PDF); the two readings agree within 1%.
# PK was measured in 6, 6 and 7 patients and cannot be linked to individual MRI results.
# On the slide the 12-hour point repeats the 0-hour (pre-dose) value.

# %%
pk_hours = np.array([0, 1, 2, 4, 6, 8, 12], dtype=float)      # hours after the morning dose
pk_means = {                                                  # mean concentration (ng/mL) at those hours, by arm
    100: np.array([1720, 1560, 1810, 1930, 1720, 1660, 1720], dtype=float),   # 100 mg BID (6 patients)
    300: np.array([4800, 4240, 4650, 5320, 4510, 4360, 4800], dtype=float),   # 300 mg BID (6 patients)
    400: np.array([7100, 6750, 6730, 7750, 6940, 7400, 7100], dtype=float),   # 400 mg BID (7 patients)
}
pk_sd = {                                                     # standard deviation (top of each error bar minus the mean)
    100: np.array([500, 580, 420, 600, 520, 600, 500], dtype=float),
    300: np.array([1080, 870, 1040, 1580, 1120, 1060, 1080], dtype=float),
    400: np.array([2510, 2060, 2180, 2700, 2570, 2370, 2510], dtype=float),
}
pk_patients = {100: 6, 300: 6, 400: 7}                        # patients with PK in each arm
display(pd.DataFrame(pk_means, index=pd.Index(pk_hours, name="hour")).T)   # show the mean readings

# %%
# ---- PLOT A1.6: measured levels on twice-daily dosing, with the spread between patients ---------------------
plot_legend = ("one line per arm (100, 300 and 400 mg twice daily, with food): the mean blood level over the 12 "
               "hours after the morning dose on day 15. Each bar reaches one standard deviation above the mean, "
               "which shows how much patients differ. The dashed line is Relay's IC80 (2,980 ng/mL). The levels "
               "hardly move between doses.")   # the legend, printed under the chart
# Chart type: lines with one-sided error bars. Alternatives: bars both ways (yerr=pk_sd[arm]), or shaded bands (ax.fill_between).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for arm in ARMS:                                                              # one line per arm
    ax.errorbar(pk_hours, pk_means[arm], yerr=[np.zeros(len(pk_hours)), pk_sd[arm]], marker=MARKER, color=COLOR_ARM[arm],
                capsize=3, elinewidth=THIN_LINE, label=f"{arm} mg BID")       # mean, with a bar reaching one SD above it (as on the slide)
for level, name in [(IC80, "IC80"), (IC50, "IC50")]:                          # the two reference levels on Relay's slide
    ax.axhline(level, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # dashed line
    ax.text(12.25, level, name, color=INK_SOFT, fontsize=NOTE_SIZE, va="center")        # name it at the right edge
ax.set_xlim(-0.4, 12.2)                                                       # one dosing interval
ax.set_ylim(0, 11500)                                                         # room for the legend above the data
ax.set_xticks(np.arange(0, 13, 2))                                            # tick every 2 hours
ax.set_xlabel("Hours after the morning dose (day 15, with food)")             # x-axis title
ax.set_ylabel("Plasma concentration (ng/mL), mean + SD")                      # y-axis title
ax.set_title("Measured levels in ReInspire patients on twice-daily dosing")   # chart title
ax.legend(loc="upper center", ncol=3)                                         # arm colours
plot_source = ("Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Relay's IC80 "
               'and IC50 lines (May 2026 update, slide 11)')   # where the data come from, printed under the chart
show_plot("A1.6", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### A1d. Single-dose curve in healthy volunteers (fasted)
#
# Source: Shen et al., ACCP 2026 poster 704, Figure 4, digitized. One 600 mg dose, 8 healthy men.
# It is used only for the **shape** of the curve over time, never for the level (Section A2b explains why).

# %%
hv_hours = np.array([1, 2, 3, 4, 5, 6, 7, 8, 12, 24, 48, 72, 96, 120, 144], dtype=float)   # hours after the dose
hv_conc = np.array([48, 241, 347, 417, 361, 328, 306, 289, 256, 247, 149, 77, 38.9, 19.0, 8.8])   # mean ng/mL
HV_DOSE_MG = 600.0                                            # the single dose given (mg)
HV_AUC = 15300.0                                              # poster's geometric-mean exposure after that dose (h*ng/mL)

# ---- PLOT A1.7: one dose in healthy volunteers ------------------------------------------------------------------
plot_legend = ("the mean blood level of 8 healthy volunteers after one 600 mg fasted dose, on a log scale (digitized "
               "points, joined). The level peaks at about 4 hours and then falls slowly; between 12 and 24 hours it "
               "barely moves, and that slow fade is what the rebuild of the once-daily day uses.")   # the legend, printed under the chart
# Chart type: line on a log y-axis (a straight line on this axis means a constant half-life).
# Alternatives: a plain y-axis (ax.set_yscale("linear")) makes the early peak clearer but hides the tail.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(hv_hours, hv_conc, marker=MARKER, color=PLUM)                         # the digitized points, joined
ax.set_yscale("log")                                                          # log axis
ax.set_xticks(np.arange(0, 145, 24))                                          # a tick every day
ax.set_xlabel("Hours after a single 600 mg dose (fasted)")                    # x-axis title
ax.set_ylabel("Plasma concentration (ng/mL, log scale)")                      # y-axis title
ax.set_title("Healthy volunteers: one dose followed for six days")            # chart title
plot_source = ('Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers)')   # where the data come from, printed under the chart
show_plot("A1.7", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### A1e. Blood levels in breast-cancer patients (ReDiscover)
#
# Relay's first-in-human study in breast cancer reports day-15 levels on twice-daily dosing, mostly **fasted**.
#
# * **AACR 2023, slide 9:** early dose cohorts, alone or with fulvestrant, 1 to 7 patients each, all fasted.
#   Read by eye against a calibrated grid (to about 50 ng/mL). On the "alone" chart the 100 mg and 400 mg lines
#   are both orange; the higher line is taken to be 400 mg.
# * **ESMO TAT 2026, slide 5:** box plots for 600 mg fasted (44 patients) and 400 mg fed (13 patients), with one
#   open circle per patient. **New in this version:** the circles were located by image analysis.
#   All 13 fed troughs, 12 of 13 fed exposures and 37 of 44 fasted values were found. The ones not found are hidden
#   under other circles in the crowded middle of the distribution, so the tails are complete.

# %%
onc_hours = np.array([0, 0.5, 1, 2, 4, 6, 8, 12], dtype=float)   # sampling hours on the 2023 charts
onc_profiles = [                                                  # (group, mg BID, patients, mean ng/mL at those hours)
    ("2023, alone",            50, 2, [850, 800, 750, 650, 850, 700, 800, 850]),
    ("2023, alone",           100, 1, [2400, 2400, 2400, 2500, 2350, 2200, 2200, 2400]),
    ("2023, alone",           200, 3, [3050, 2950, 2800, 3150, 2750, 2900, 2950, 3050]),
    ("2023, alone",           300, 3, [3000, 2950, 3100, 3250, 4100, 3650, 3300, 3100]),
    ("2023, alone",           400, 4, [4950, 4450, 4350, 4150, 3600, 3250, 3200, 4950]),
    ("2023, + fulvestrant",   100, 3, [1750, 1700, 1700, 1700, 1600, 1350, 1550, 1750]),
    ("2023, + fulvestrant",   200, 3, [2150, 2200, 2200, 2200, 2050, 1750, 1850, 2150]),
    ("2023, + fulvestrant",   400, 4, [3100, 3150, 3300, 3350, 2550, 2650, 2500, 3100]),
    ("2023, + fulvestrant",   600, 7, [5600, 6650, 5450, 5300, 3600, 4650, 4550, 5600]),
    ("2023, + fulvestrant",   800, 6, [7300, 7050, 7300, 7050, 6000, 6100, 6200, 7300]),
]
esmo_box = {                                                      # ESMO 2026 exposure box plots: (patients, Q1, median, Q3) in h*ng/mL
    "600 mg fasted": (44, 53500, 66500, 79600),
    "400 mg fed":    (13, 61600, 68300, 81600),
}
# Individual patients read off the ESMO chart. Exposure over one 12-hour interval (AUCtau, h*ng/mL):
esmo_auc_points = {
    "600 mg fasted": np.array([22200, 25400, 29900, 33000, 36600, 38000, 42500, 45600, 47900, 48800, 52400, 54200, 54200,
                               55500, 56000, 59100, 61400, 62700, 63600, 67200, 67200, 69500, 70400, 70400, 71300, 71700,
                               76200, 79300, 80200, 81100, 82900, 87000, 90100, 93700, 98700, 103200, 108600], dtype=float),   # 37 of 44
    "400 mg fed":    np.array([28500, 48300, 54600, 61400, 66300, 68100, 69900, 76200, 81600, 96000, 109900, 111700], dtype=float),   # 12 of 13
}
# ... and pre-dose (trough) concentration (ng/mL):
esmo_trough_points = {
    "600 mg fasted": np.array([1820, 2940, 3120, 3120, 3660, 3930, 4060, 4110, 4470, 4780, 5100, 5140, 5280, 5320, 5500, 5550,
                               5590, 5860, 5910, 6220, 6270, 6540, 6760, 6990, 7120, 7350, 7440, 7480, 7570, 8070, 8290, 8610,
                               8650, 8970, 9010, 9640, 10000], dtype=float),   # 37 of 44
    "400 mg fed":    np.array([2850, 4020, 4510, 5460, 5640, 6450, 6490, 7080, 7710, 7980, 8020, 8470, 10990], dtype=float),   # 13 of 13
}

rows = []                                                         # start an empty list of table rows
for group, dose, n, values in onc_profiles:                       # one row per 2023 cohort
    average = trapezoid(values, onc_hours) / 12                # time-averaged level over the 12-hour interval
    rows.append({"source": "AACR 2023", "group": group, "mg BID": dose, "food": "fasted",
                 "patients": n, "average (ng/mL)": average})      # add the row
for label, (n, q1, median, q3) in esmo_box.items():               # the two ESMO 2026 cohorts
    rows.append({"source": "ESMO 2026", "group": "2025, + fulvestrant", "mg BID": int(label.split()[0]),
                 "food": label.split()[-1], "patients": n, "average (ng/mL)": median / 12})   # median exposure spread over 12 hours
onc_table = pd.DataFrame(rows)                                    # collect into a table
display(onc_table.round({"average (ng/mL)": 0}))                  # show the table

# %%
# ---- PLOT A1.8 (two charts): the 2023 fasted profiles in breast-cancer patients -----------------------------------
# What they show: mean level over a 12-hour interval in each early dose cohort, alone and with fulvestrant.
# Chart type: one line per dose, darker = higher dose, labelled at the right end. Alternatives: a legend; one chart per dose.
for group_name in ["2023, alone", "2023, + fulvestrant"]:                     # one separate chart per group
    cohorts = [c for c in onc_profiles if c[0] == group_name]                 # this group's dose cohorts
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                   # a new single chart
    label_height = 0.0                                                        # height of the previous label
    for index, (_, dose, n, values) in enumerate(cohorts):                    # lowest dose first
        shade = PLUM_SHADES(0.25 + 0.75 * index / (len(cohorts) - 1))       # one plum shade per dose, light to dark
        ax.plot(onc_hours, values, marker=MARKER, color=shade)                # the profile
        label_height = max(values[-1], label_height + 420)                    # keep labels at least 420 ng/mL apart
        ax.text(12.3, label_height, f"{dose} mg (n={n})", color=INK, fontsize=NOTE_SIZE, va="center")   # dose and cohort size
    ax.set_xlim(-0.3, 12.2)                                                   # one dosing interval
    ax.set_ylim(0, 8000)                                                      # same scale on both charts
    ax.set_xticks(np.arange(0, 13, 2))                                        # tick every 2 hours
    ax.set_xlabel("Hours after dose (day 15, fasted, twice-daily dosing)")    # x-axis title
    ax.set_ylabel("Mean plasma concentration (ng/mL)")                        # y-axis title
    ax.set_title(f"Breast-cancer patients, fasted ({group_name.replace('2023, ', '').replace('+ ', 'with ')}): AACR 2023")   # chart title
    plot_source = ('Varkaris et al., AACR 2023, slide 9 (breast-cancer patients, day-15 levels, fasted); Varkaris et '
               'al., ESMO TAT 2026, slide 5 (food effect)')   # where the data come from, printed under the chart
    plot_legend = (f"one line per early dose cohort of breast-cancer patients given zovegalisib {'alone' if group_name == '2023, alone' else 'with fulvestrant'} "
                   "(AACR 2023): the mean blood level over a 12-hour interval on day 15 of twice-daily dosing, fasted. "
                   "The label gives the dose and the number of patients (1 to 7 per cohort). These fasted levels are "
                   "used only to check the food effect and the dose pattern.")   # the legend, printed under the chart
    show_plot("A1.8_alone" if group_name == "2023, alone" else "A1.8_with_fulvestrant", plot_legend, plot_source)   # draw the chart (and save a copy)

# %%
# ---- PLOT A1.9: individual cancer patients' average level (ESMO 2026) ----------------------------------------
plot_legend = ("one dot per breast-cancer patient (ESMO 2026), in two groups (600 mg twice daily fasted, 400 mg "
               "twice daily with food): the average blood level over a dosing interval (exposure over 12 hours "
               "divided by 12). The short line marked median is the median from the slide's box plot. The dots show "
               "how much exposure differs between patients on the same dose.")   # the legend, printed under the chart
# Chart type: strip of dots with a line at the group median. Alternatives: box plots (as on the slide), histograms.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for position, (label, colour) in enumerate([("600 mg fasted", COLOR_FASTED), ("400 mg fed", COLOR_FED)]):   # two groups
    values = esmo_auc_points[label] / 12                                      # average concentration, ng/mL
    sideways = rng_toy.uniform(-0.15, 0.15, len(values))                      # spread the dots sideways so they do not overlap
    ax.plot(position + sideways, values, MARKER, color=colour, alpha=0.8)     # the patients
    ax.hlines(esmo_box[label][2] / 12, position - 0.3, position + 0.3, color=INK, linewidth=LINE_WIDTH)   # median from the slide's box
    ax.text(position + 0.33, esmo_box[label][2] / 12, "median", color=INK_SOFT, fontsize=NOTE_SIZE, va="center")   # name the line
ax.set_xticks([0, 1])                                                         # two groups
ax.set_xticklabels(["600 mg BID fasted\n(37 of 44 patients found)", "400 mg BID fed\n(12 of 13 patients found)"])   # group names
ax.set_xlim(-0.6, 1.7)                                                        # room for the "median" labels
ax.set_ylim(0, 10000)                                                         # y-axis range
ax.set_ylabel("Average concentration over 12 h (ng/mL)")                      # y-axis title
ax.set_title("Breast-cancer patients: 400 mg with food matches 600 mg fasted")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
plot_source = ('Varkaris et al., AACR 2023, slide 9 (breast-cancer patients, day-15 levels, fasted); Varkaris et '
               'al., ESMO TAT 2026, slide 5 (food effect)')   # where the data come from, printed under the chart
show_plot("A1.9", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A1.10: individual cancer patients' trough level (ESMO 2026) ------------------------------------------
plot_legend = ("one dot per breast-cancer patient (ESMO 2026), in the same two groups: the pre-dose (trough) level "
               "on twice-daily dosing. The dashed line is Relay's IC80 (2,980 ng/mL), and the number at the bottom "
               "of each group counts the patients below it. A few patients sit at or below the IC80 line even on "
               "these higher twice-daily doses.")   # the legend, printed under the chart
# Chart type: strip of dots with a reference line. Alternatives: cumulative curve (share of patients below each level).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for position, (label, colour) in enumerate([("600 mg fasted", COLOR_FASTED), ("400 mg fed", COLOR_FED)]):   # two groups
    values = esmo_trough_points[label]                                        # trough concentrations, ng/mL
    sideways = rng_toy.uniform(-0.15, 0.15, len(values))                      # spread the dots sideways
    ax.plot(position + sideways, values, MARKER, color=colour, alpha=0.8)     # the patients
    below = int(np.sum(values < IC80))                                        # how many are below the IC80 line
    ax.text(position, 500, f"{below} below IC80", color=INK, fontsize=NOTE_SIZE, ha="center")   # write the count
ax.axhline(IC80, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the IC80 line
ax.text(1.62, IC80 + 150, "IC80", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name it
ax.set_xticks([0, 1])                                                         # two groups
ax.set_xticklabels(["600 mg BID fasted\n(37 of 44 patients found)", "400 mg BID fed\n(13 of 13 patients found)"])   # group names
ax.set_xlim(-0.6, 1.7)                                                        # same layout as the chart above
ax.set_ylim(0, 12000)                                                         # y-axis range
ax.set_ylabel("Pre-dose (trough) concentration (ng/mL)")                      # y-axis title
ax.set_title("Breast-cancer patients: trough levels against IC80")            # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
plot_source = ('Varkaris et al., AACR 2023, slide 9 (breast-cancer patients, day-15 levels, fasted); Varkaris et '
               'al., ESMO TAT 2026, slide 5 (food effect)')   # where the data come from, printed under the chart
show_plot("A1.10", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# ### A1f. Pathway inhibition measured with patients' plasma (AACR 2023, slide 10)
#
# Relay exposed PIK3CA-mutant **cancer cells** to plasma taken from patients before a dose, and plotted how strongly
# the pathway marker (pAKT) was suppressed against the drug level in that plasma. The slide shows a fitted curve.
# The points below were read off that fitted curve (not the individual grey dots).
#
# **Toy example: a curve that levels off.** Many drug effects follow `effect = maximum x level / (level + EC50)`.
# EC50 is the level giving half the maximum. With a maximum of 100% and EC50 = 1: level 1 gives 50%, level 4 gives 80%,
# level 9 gives 90%. Each further gain needs a much bigger rise in level, and 100% is never quite reached.
# If the maximum is only 90%, the same levels give 45%, 72% and 81%: *80% of the maximum* (72%) is reached at 4 x EC50,
# but *80% in absolute terms* needs a level of 8.

# %%
# Toy example in code: the two meanings of "80%"
toy_ec50, toy_max = 1.0, 90.0                                                 # half-maximal level and maximum effect (%)
toy_levels = np.array([1.0, 4.0, 8.0, 9.0])                                   # some drug levels to try
toy_effect = toy_max * toy_levels / (toy_levels + toy_ec50)                   # the levelling-off curve
print("Toy: effect (%) at levels 1, 4, 8, 9 =", np.round(toy_effect, 1))      # 45, 72, 80, 81
print(f"Toy: 80% of the maximum ({0.8 * toy_max:.0f}%) is reached at level {4 * toy_ec50:.0f}; "
      f"an absolute 80% needs level {toy_ec50 * 80 / (toy_max - 80):.0f}")   # 4 versus 8

# The real curve: points read off the fitted line on the slide (plasma level in ng/mL, pAKT inhibition in %)
human_level = np.array([250, 500, 750, 1000, 1500, 2000, 3000, 4000, 5000, 6000, 8000, 10000, 11500], dtype=float)
human_inhibition = np.array([23.2, 36.8, 45.5, 52.0, 60.3, 65.2, 71.6, 75.4, 77.8, 79.4, 81.5, 83.0, 83.7])   # inhibition (%) read off the curve at those levels



def emax_curve(level, maximum, half_level):                                    # a small function, used below (what it does is in the next line)
    """The levelling-off curve: the effect at a drug level, given the maximum effect and the level that gives half of it."""
    return maximum * level / (level + half_level)                              # the result


# Fit 1 (as in the fourth generation). Trick: 1/effect is a straight line in 1/level, so an ordinary line fit does the job.
# Weakness (reviewer): taking 1/effect stretches the low-level points, so they get more say than the high-level ones.
line_slope, line_intercept = np.polyfit(1 / human_level, 1 / human_inhibition, 1)   # straight line through (1/level, 1/effect)
max_line = 1 / line_intercept                                                 # maximum inhibition (%) from the straight-line trick
half_line = line_slope * max_line                                             # half-maximal level (ng/mL) from the same fit
# Fit 2 (reviewer's request): fit the curve itself. curve_fit tries values of the two numbers until the curve passes
# as close as possible to the points, giving every point the same say.
(max_direct, half_direct), _ = curve_fit(emax_curve, human_level, human_inhibition, p0=[90.0, 700.0])   # start the search at 90% and 700 ng/mL
fit_rows = []                                                                 # compare the two fits
for label, top, half in [("Straight-line trick (fourth generation)", max_line, half_line), ("Direct curve fit (used from here on)", max_direct, half_direct)]:   # the two ways of fitting the curve
    fit_rows.append({"fit": label, "maximum (%)": top, "half-maximal level (ng/mL)": half,   # add this row to the list
                     "largest miss (points)": np.abs(emax_curve(human_level, top, half) - human_inhibition).max(),
                     "80% of maximum at (ng/mL)": 4 * half, "absolute 80% at (ng/mL)": half * 80 / (top - 80)})
display(pd.DataFrame(fit_rows).round({"maximum (%)": 1, "half-maximal level (ng/mL)": 0, "largest miss (points)": 2,
                                      "80% of maximum at (ng/mL)": 0, "absolute 80% at (ng/mL)": 0}))   # the two fits side by side
HUMAN_MAX, HUMAN_EC50 = max_direct, half_direct                               # the direct fit is used from here on
fitted = emax_curve(human_level, HUMAN_MAX, HUMAN_EC50)                       # the fitted curve at the same levels
LEVEL_80_OF_MAX = 4 * HUMAN_EC50                                              # level for 80% of the maximum
LEVEL_80_ABSOLUTE = HUMAN_EC50 * 80 / (HUMAN_MAX - 80)                        # level for an absolute 80% inhibition
LEVEL_50_ABSOLUTE = HUMAN_EC50 * 50 / (HUMAN_MAX - 50)                        # level for an absolute 50% inhibition
print(f"\nHuman curve: maximum {HUMAN_MAX:.1f}%, half-maximal level {HUMAN_EC50:,.0f} ng/mL; largest miss of the fit {np.abs(fitted - human_inhibition).max():.1f} points")   # show the result as a sentence
print(f"  80% of the maximum is reached at {LEVEL_80_OF_MAX:,.0f} ng/mL  (Relay's 2026 'IC80' line: {IC80:,.0f}; 'IC50' line: {IC50:,.0f})")   # show the result as a sentence
print(f"  an absolute 80% needs {LEVEL_80_ABSOLUTE:,.0f} ng/mL; an absolute 50% needs {LEVEL_50_ABSOLUTE:,.0f} ng/mL")   # show the result as a sentence

# %%
# ---- PLOT A1.11: the human inhibition curve and the two meanings of "IC80" ------------------------------------
plot_legend = ("the pathway inhibition in PIK3CA-mutant cancer cells (vertical axis) against the drug level in "
               "patients' plasma (horizontal axis): the values read off the 2023 slide's curve (dots), the fitted "
               "levelling-off curve (line) and its maximum (horizontal line). The two marks show where 80% is "
               "reached under each meaning of IC80: 80% of the maximum, and an absolute 80%.")   # the legend, printed under the chart
# Chart type: line with markers and reference lines. Alternatives: log x-axis (spreads out the low levels).
smooth_level = np.linspace(0, 12000, 400)                                     # a fine grid of levels for a smooth line
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(smooth_level, HUMAN_MAX * smooth_level / (smooth_level + HUMAN_EC50), color=PLUM, label="Fitted levelling-off curve")   # the fit
ax.plot(human_level, human_inhibition, MARKER, color=INK, markersize=MARKER_SIZE - 2, label="Read off the slide's curve")   # the readings
ax.axhline(HUMAN_MAX, color=GREY, linestyle=":", linewidth=THIN_LINE)         # the maximum
ax.text(11900, HUMAN_MAX + 1.5, f"maximum {HUMAN_MAX:.0f}%", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name it
ax.plot([LEVEL_80_OF_MAX, LEVEL_80_OF_MAX], [0, 0.8 * HUMAN_MAX], color=GOLD, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # 80% of maximum
ax.text(LEVEL_80_OF_MAX + 150, 8, f"80% of maximum\n{LEVEL_80_OF_MAX:,.0f} ng/mL\n(2026 'IC80' is {IC80:,.0f})", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.plot([LEVEL_80_ABSOLUTE, LEVEL_80_ABSOLUTE], [0, 80], color=TEAL, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # absolute 80%
ax.text(LEVEL_80_ABSOLUTE + 150, 8, f"absolute 80%\n{LEVEL_80_ABSOLUTE:,.0f} ng/mL", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xlim(0, 12000)                                                         # x-axis range
ax.set_ylim(0, 100)                                                           # y-axis range
ax.set_xlabel("Drug level in patient plasma (ng/mL)")                         # x-axis title
ax.set_ylabel("pAKT inhibition in PIK3CA-mutant cancer cells (%)")            # y-axis title
ax.set_title("Human ex vivo inhibition curve (AACR 2023): what 'IC80' can mean")   # chart title
ax.legend(loc="center right")                                                 # which line is which
plot_source = ("Varkaris et al., AACR 2023, slide 10 (inhibition measured with patients' plasma); Relay's IC80 and "
               'IC50 lines (May 2026 update, slide 11)')   # where the data come from, printed under the chart
show_plot("A1.11", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **How firm is the "absolute 80%" level?** Not very. It is `half-maximal level x 80 / (maximum - 80)`, and the maximum
# is only about 9 points above 80, so the answer is a division by a small number. **Toy example:** with a half-maximal
# level of 700, a maximum of 90% gives 700 x 80 / 10 = 5,600; a maximum of 88% gives 7,000; a maximum of 85% gives
# 11,200. Three points of maximum double the answer. Two checks follow.
#
# 1. **A table** of the absolute-80% level for a range of maxima, holding the half-maximal level fixed.
# 2. **Reading error.** Each point was read off the slide's curve to perhaps half a point. The readings are jiggled by
#    that much and the curve refitted 1,000 times. This covers only *my reading* of Relay's curve.
# 3. **Scatter of Relay's own measurements.** The slide shows roughly 90 grey dots (one per plasma sample) scattered
#    about 8 points either side of the curve. The dots were not digitized one by one. Instead, 90 pretend dots are placed
#    at roughly the levels seen on the slide, scattered by 8 points around the fitted curve, and the curve is refitted;
#    this is repeated 1,000 times. It answers: *how well can about 90 dots this noisy pin down the maximum?*
#    The dot count, their levels and the scatter are eyeballed, so read the result as an order of magnitude.

# %% [markdown]
# **How the ranges here are made.** Each check refits the curve 1,000 times. Each 80% range below is the
# middle 80% of the 1,000 refits: 1 refit in 10 gives a lower value, 1 in 10 a higher one.

# %%
# ---- 1. The absolute-80% level for different maxima (half-maximal level held at the fitted value) -------------------
rows = []                                                                     # start an empty list of table rows
for maximum in EMAX_TESTS + [round(HUMAN_MAX, 1)]:                            # the test values from Section A0, plus the fitted one
    rows.append({"maximum inhibition (%)": maximum,
                 "80% of maximum reached at (ng/mL)": 4 * HUMAN_EC50,          # does not depend on the maximum
                 "absolute 80% reached at (ng/mL)": HUMAN_EC50 * 80 / (maximum - 80) if maximum > 80 else np.inf})   # never, if the maximum is 80 or less
emax_table = pd.DataFrame(rows).sort_values("maximum inhibition (%)").reset_index(drop=True)   # in order of the maximum
display(emax_table.round({"80% of maximum reached at (ng/mL)": 0, "absolute 80% reached at (ng/mL)": 0}))   # show the table

# ---- 2 and 3. Jiggle, refit, repeat: once for my reading error, once for the scatter of Relay's dots -----------------
rng_curve = np.random.default_rng(2611)                                       # its own random stream
dot_level = np.concatenate([np.linspace(800, 1200, 12), np.linspace(1500, 2500, 25), np.linspace(2500, 4000, 20),
                            np.linspace(4000, 5000, 12), np.linspace(5000, 7000, 12), np.linspace(7000, 10500, 9)])   # about 90 levels, as on the slide
N_REFITS = 1000                                                               # refits per check
refits = {}                                                                   # check name -> (maxima, half-maximal levels, absolute-80% levels)
for check in ["reading error", "dot scatter"]:                                # the two checks
    maxima, halves = np.zeros(N_REFITS), np.zeros(N_REFITS)                   # results of the refits
    for i in range(N_REFITS):                                                 # one refit at a time
        if check == "reading error":                                           # this check moves each read-off point within the reading error
            levels = human_level                                              # the 13 readings ...
            values = human_inhibition + rng_curve.normal(0, READING_ERROR, len(levels))   # ... each moved by about half a point
        else:                                                                  # this check scatters the points as the measurements on the slide do
            levels = dot_level                                                # 90 pretend dots ...
            values = emax_curve(levels, HUMAN_MAX, HUMAN_EC50) + rng_curve.normal(0, DOT_SCATTER, len(levels))   # ... scattered around the curve
        (maxima[i], halves[i]), _ = curve_fit(emax_curve, levels, values, p0=[HUMAN_MAX, HUMAN_EC50])   # refit the curve
    absolute = np.where(maxima > 80, halves * 80 / np.maximum(maxima - 80, 1e-9), np.inf)   # the absolute-80% level (never reached if the maximum is 80 or less)
    refits[check] = (maxima, halves, absolute)                                # keep for the charts
    print(f"{check}: maximum {np.percentile(maxima, 10):.1f} to {np.percentile(maxima, 90):.1f}%; "   # show the check
          f"absolute 80% at {np.percentile(absolute, 10):,.0f} to {np.percentile(absolute, 90):,.0f} ng/mL; "
          f"80% of maximum at {np.percentile(4 * halves, 10):,.0f} to {np.percentile(4 * halves, 90):,.0f} ng/mL (80% ranges)")
refit_max, refit_half, refit_absolute = refits["dot scatter"]                 # the wider, more realistic check is used in the charts
ABSOLUTE_80_RANGE = np.percentile(refit_absolute, [10, 90])                   # 80% range of the absolute-80% level

# %%
# ---- PLOT A1.12: the absolute-80% level against the assumed maximum ----------------------------------------------------
plot_legend = ("the drug level needed (vertical axis) against the assumed maximum inhibition (horizontal axis): for "
               "an absolute 80% inhibition (steep curve) and for 80% of the maximum (flat line). The dot is the "
               "fitted maximum, and the shaded band is the plausible maximum given the scatter of about 90 dots (80% "
               "range). The level for an absolute 80% climbs steeply as the maximum falls toward 80%.")   # the legend, printed under the chart
# Chart type: line with a marker and a band. Alternatives: a log y-axis; the table above.
maximum_axis = np.linspace(82, 100, 200)                                      # maxima from 82% to 100%
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.axvspan(np.percentile(refit_max, 10), np.percentile(refit_max, 90), color=GREY, alpha=BAND_ALPHA, label="Plausible maximum given the dots' scatter (80% range)")   # a shaded vertical band
ax.plot(maximum_axis, HUMAN_EC50 * 80 / (maximum_axis - 80), color=PLUM, label="Level for an absolute 80%")   # the steep curve
ax.plot(maximum_axis, np.full(len(maximum_axis), 4 * HUMAN_EC50), color=GOLD, label="Level for 80% of the maximum")   # the flat line
ax.plot(HUMAN_MAX, LEVEL_80_ABSOLUTE, MARKER, color=INK, label=f"Fitted maximum {HUMAN_MAX:.1f}%")   # the fitted point
ax.set_ylim(0, 20000)                                                         # y-axis range
ax.set_xlabel("Maximum achievable pAKT inhibition (%)")                       # x-axis title
ax.set_ylabel("Drug level needed (ng/mL)")                                    # y-axis title
ax.set_title("The absolute-80% level is very sensitive to the maximum")       # chart title
ax.legend(loc="upper right")                                                  # which line is which
plot_source = ("Varkaris et al., AACR 2023, slide 10 (inhibition measured with patients' plasma); Relay's IC80 and "
               'IC50 lines (May 2026 update, slide 11)')   # where the data come from, printed under the chart
show_plot("A1.12", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A1.13: the absolute-80% level across the refits ---------------------------------------------------------------
plot_legend = ("two histograms of the level needed for an absolute 80% inhibition over 1,000 refits each: moving the "
               "read-off points within my reading error (gold outline, a few hundred ng/mL) and scattering about 90 "
               "measurements as on the slide (plum, thousands of ng/mL). The vertical line is the fitted value; "
               "refits beyond the right edge are piled into the last bar.")   # the legend, printed under the chart
# Chart type: a filled histogram and an outline. Alternatives: two box plots; cumulative curves.
bins = np.linspace(3000, 15000, 41)                                           # bins of 300 ng/mL
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.hist(np.clip(refits["dot scatter"][2], 3000, 14999), bins=bins, color=PLUM, alpha=0.75, label="Scatter of about 90 measurements")   # wide
ax.hist(np.clip(refits["reading error"][2], 3000, 14999), bins=bins, histtype="step", color=GOLD, linewidth=LINE_WIDTH,
        weights=np.full(N_REFITS, 0.25), label="My reading error only (bars shown at a quarter height)")   # narrow; scaled down to fit the chart
ax.axvline(LEVEL_80_ABSOLUTE, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the fitted value
ax.set_xlabel("Level needed for an absolute 80% inhibition (ng/mL)")          # x-axis title
ax.set_ylabel("Number of refits")                                             # y-axis title
ax.set_title("The absolute-80% level is not a precise number")                # chart title
ax.legend(loc="upper right")                                                  # which shape is which
plot_source = ("Varkaris et al., AACR 2023, slide 10 (inhibition measured with patients' plasma); Relay's IC80 and "
               'IC50 lines (May 2026 update, slide 11)')   # where the data come from, printed under the chart
show_plot("A1.13", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.** The 2026 slides draw IC50 at 745 and IC80 at about 2,980 ng/mL, exactly four times higher.
# A four-fold gap is what a levelling-off curve gives between half and 80% **of its maximum**, and the human curve
# above puts those two points at about 700 and 2,800 ng/mL. So the 2026 "IC80" most likely means 80% of the maximum
# achievable inhibition (about 71% in absolute terms), not the mouse-based 4,100 ng/mL line of 2023.
# This is an inference from two slides; Relay has not said so. An absolute 80% on the same curve needs about 6,500 ng/mL,
# but that number is soft: it moves by thousands of ng/mL for a few points of maximum inhibition, and it does not exist
# at all if the true maximum is 80% or less. The "80% of maximum" level does not depend on the maximum.
# The curve was measured in cancer cells, not in vascular-malformation tissue. All three readings are carried forward
# (Section A3b); the third should be read as "somewhere well above the once-daily levels", not as a precise line.

# %% [markdown]
# **What Section A1 showed.** The data are few and small. Twenty patients had a scan by the cutoff and 12 responded:
# 2 of 7 on 100 mg, 6 of 6 on 300 mg and 4 of 7 on 400 mg twice daily. The only subgroups that differ much are dose arm and
# mutation class, and each has very few patients. The 12 patients not yet scanned are in the same three arms, with
# relatively more kinase-domain mutations. Blood levels come from three different populations, measured in different ways,
# and the inhibition curve from patients' plasma in 2023. Section A2 puts the blood levels on one footing.

# %% [markdown]
# ## A2. PK: how much drug, and what shape through the day
#
# **The question.** How much drug does each regimen put in the blood, and how does the level move through the day? Above
# all: what does a day on 400 mg once daily with food look like, a regimen whose blood levels have not been published?
#
# **Why it matters.** Target coverage (A3), the response forecast (A4) and the side-effect forecast (A4j) all start from
# the blood level. A wrong once-daily day would carry into every forecast.
#
# **What this section does.** It shows how repeated doses add up to a steady state (A2a), checks the measured levels on
# twice-daily dosing and whether they rise in proportion to dose (A2b), works out why the healthy-volunteer levels were too
# low, how large the food effect is and how much patients differ (A2c), and rebuilds the once-daily day in four ways (A2d).
#
# ### A2a. Repeated doses add up
#
# **Toy example.** Take a drug whose level halves every 12 hours, given every 12 hours, each dose adding 100 units.
# Just after dose 1 the level is 100. By dose 2 half is left (50), so the level jumps to 150. Then 175, 187.5, and so on:
# it settles at 200. At that point each interval loses exactly what the next dose adds. That is **steady state**, and the
# rule "the level is the sum of what is left of every earlier dose" is called **superposition**.

# %%
# Toy example in code: add up what is left of each dose, hour by hour
toy_hours = np.arange(0, 97)                                                  # 0 to 96 hours, one point per hour
toy_level = np.zeros(len(toy_hours))                                          # start with nothing in the blood
for dose_time in np.arange(0, 96, 12):                                        # a dose every 12 hours
    hours_since = toy_hours - dose_time                                       # time since this dose, at every hour
    toy_level += np.where(hours_since >= 0, 100 * 0.5 ** (hours_since / 12), 0)   # what is left of this dose (zero before it is given)
print("Toy: level just after doses 1 to 8:", np.round(toy_level[::12][:8], 1))   # 100, 150, 175, ... heading for 200

# ---- PLOT A2.1 (toy): build-up to steady state --------------------------------------------------------------------
plot_legend = ("the drug level (vertical axis, toy units) when a dose is given every 12 hours "
               "(horizontal axis). The saw-tooth rises for a few doses and then repeats; the dashed line is the "
               "steady-state peak. The repeating part is called steady state.")   # the legend, printed under the chart
# Chart type: line. Alternatives: bars of the level just after each dose.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(toy_hours, toy_level, color=PLUM)                                     # the saw-tooth
ax.axhline(200, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the steady-state peak
ax.text(1, 204, "steady-state peak", color=INK_SOFT, fontsize=NOTE_SIZE)      # name the dashed line
ax.set_xticks(np.arange(0, 97, 12))                                           # a tick at every dose
ax.set_ylim(0, 225)                                                           # y-axis range
ax.set_xlabel("Hours (a dose every 12 hours)")                                # x-axis title
ax.set_ylabel("Drug level (toy units)")                                       # y-axis title
ax.set_title("Toy example: repeated doses add up until losses match the next dose")   # chart title
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A2.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **The real thing.** The same adding-up is applied to the measured healthy-volunteer curve. The function below
# returns the level across one day at steady state for any single-dose curve, for dosing once or twice a day.

# %%
DT = 0.05                                    # grid spacing in hours (3 minutes)
STEPS_PER_DAY = 480                          # grid points in 24 hours
HALF_DAY = 240                               # grid points in 12 hours
t_day = np.arange(STEPS_PER_DAY) * DT        # clock time within one day: 0, 0.05, ... 23.95 h
t_grid = np.arange(0, 20001) * DT            # 0 to 1000 hours in 3-minute steps (long enough for a dose to vanish)

# ---- The volunteers' single-dose curve on the fine grid: join the measured points, extend both ends -----------
hv_curve = np.exp(np.interp(t_grid, hv_hours, np.log(hv_conc)))         # straight lines between points on a log scale
before_first = t_grid < hv_hours[0]                                     # the first hour, before the first sample
hv_curve[before_first] = hv_conc[0] * t_grid[before_first] / hv_hours[0]   # rise in a straight line from zero
slope, _ = np.polyfit(hv_hours[-4:], np.log(hv_conc[-4:]), 1)           # terminal slope from the last four points
after_last = t_grid > hv_hours[-1]                                      # after the last sample at 144 h
hv_curve[after_last] = hv_conc[-1] * np.exp(slope * (t_grid[after_last] - hv_hours[-1]))   # keep falling at that slope


def steady_state_day(single_dose_curve, doses_per_day):                        # a small function, used below (what it does is in the next line)
    """Level across one day at steady state: add up what is left of every earlier dose (curve is on the 3-minute grid)."""
    steps_between_doses = STEPS_PER_DAY // doses_per_day               # 240 grid points for BID, 480 for QD
    day = np.zeros(STEPS_PER_DAY)                                       # start with nothing in the blood
    first_dose = -(len(single_dose_curve) // steps_between_doses) * steps_between_doses   # go back about 1000 hours
    for dose_time in range(first_dose, STEPS_PER_DAY, steps_between_doses):   # every dose from long ago to the end of today
        time_since_dose = np.arange(STEPS_PER_DAY) - dose_time          # for each moment of today: grid steps since that dose
        counts = (time_since_dose >= 0) & (time_since_dose < len(single_dose_curve))   # only after the dose, while it lasts
        day[counts] += single_dose_curve[time_since_dose[counts]]       # add what is left of that dose
    return day                                                          # same units as the single-dose curve


# ---- PLOT A2.2: the volunteers' curve given once a day for ten days -------------------------------------------------
plot_legend = ("the healthy volunteers' curve given once a day for ten days (one line) against a single dose (the "
               "other line), on the volunteers' scale (ng/mL). With a half-life of about a day, the level keeps "
               "building for about a week before the pattern repeats.")   # the legend, printed under the chart
# Chart type: line, with the single dose for comparison. Alternatives: show only days 9-10 (steady state).
ten_days = np.zeros(10 * STEPS_PER_DAY)                                       # ten days on the 3-minute grid
for day_number in range(10):                                                  # one dose at the start of each day
    start = day_number * STEPS_PER_DAY                                        # grid position of this dose
    ten_days[start:] += hv_curve[:len(ten_days) - start]                      # add this dose's curve from then on
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(np.arange(len(ten_days)) * DT / 24, ten_days, color=PLUM, label="A dose every day")          # build-up
ax.plot(np.arange(len(ten_days)) * DT / 24, hv_curve[:len(ten_days)], color=GREY, label="One dose only")   # single dose
ax.set_xticks(np.arange(0, 11))                                               # a tick per day
ax.set_xlabel("Days")                                                         # x-axis title
ax.set_ylabel("Plasma concentration (ng/mL), volunteers' scale")              # y-axis title
ax.set_title("Healthy-volunteer curve, 600 mg once a day: build-up to steady state")   # chart title
ax.legend(loc="center right")                                                 # which line is which
plot_source = ("Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); version 10's "
               'PK rebuild (Section A2)')   # where the data come from, printed under the chart
show_plot("A2.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)
last_day = ten_days[-STEPS_PER_DAY:]                                          # day 10
print(f"Day 10 from the loop above: average {last_day.mean():.0f} ng/mL; from steady_state_day(): {steady_state_day(hv_curve, 1).mean():.0f} ng/mL")   # the function agrees

# %% [markdown]
# ### A2b. Measured levels on twice-daily dosing, and whether exposure rises in proportion to dose
#
# **Toy example: the dose exponent.** If doubling the dose doubles the level, a plot of log(level) against log(dose) is a
# straight line with slope 1. If doubling the dose raises the level by only 60%, the slope is about 0.7. The slope is
# called the dose exponent: 1 means proportional, below 1 means higher doses give diminishing returns.

# %%
# Toy example in code
toy_doses = np.array([100, 200, 400])                                         # three doses
print("Toy: slope when the level doubles with dose:", round(np.polyfit(np.log(toy_doses), np.log([10, 20, 40]), 1)[0], 2))     # 1.0
print("Toy: slope when the level rises 60% per doubling:", round(np.polyfit(np.log(toy_doses), np.log([10, 16, 25.6]), 1)[0], 2))   # 0.68

# ---- The real data: ReInspire patients, with food -------------------------------------------------------------
bid_day = {}                                 # 24-hour fed profile for each BID arm
rows = []                                    # start an empty list of table rows
for arm in ARMS:                             # the three randomised arms
    first_12h = np.interp(t_day[:HALF_DAY], pk_hours, pk_means[arm])    # join the readings over the first 12 hours
    bid_day[arm] = np.concatenate([first_12h, first_12h])               # the evening dose repeats the same pattern
    rows.append({"arm": f"{arm} mg BID", "average (ng/mL)": bid_day[arm].mean(), "trough (ng/mL)": bid_day[arm].min(),
                 "peak (ng/mL)": bid_day[arm].max(), "peak / trough": bid_day[arm].max() / bid_day[arm].min()})   # one row per arm
display(pd.DataFrame(rows).round({"average (ng/mL)": 0, "trough (ng/mL)": 0, "peak (ng/mL)": 0, "peak / trough": 2}))   # show the table

arm_doses = np.array(ARMS)                                              # mg per dose
arm_averages = np.array([bid_day[arm].mean() for arm in ARMS])          # average level of each arm
exponent, intercept = np.polyfit(np.log(arm_doses), np.log(arm_averages), 1)   # straight line on log-log axes
pooled_average_400 = np.exp(intercept + exponent * np.log(400))         # what that line says for 400 mg BID
print(f"Fed dose exponent (ReInspire): {exponent:.2f}")                 # close to 1 = proportional
print(f"400 mg BID average: {bid_day[400].mean():,.0f} ng/mL measured, {pooled_average_400:,.0f} ng/mL from the line through all three arms")   # show the result as a sentence

# ---- Breast-cancer patients, fasted -------------------------------------------------------------------------------
fasted = (onc_table["food"] == "fasted").values                         # the fasted cohorts
fasted_exponent, fasted_intercept = np.polyfit(np.log(onc_table["mg BID"].values[fasted]), np.log(onc_table["average (ng/mL)"].values[fasted]),
                                               1, w=np.sqrt(onc_table["patients"].values[fasted]))   # bigger cohorts count more
print(f"Fasted dose exponent (breast cancer): {fasted_exponent:.2f}")   # well below 1

# %%
# ---- PLOT A2.3: average level against dose, fed and fasted ---------------------------------------------------------
plot_legend = ("the average blood level (vertical axis, log scale) against the twice-daily dose (horizontal axis, "
               "log scale) for each cohort: ReInspire with food, breast-cancer patients with food (ESMO 2026) and "
               "fasted (AACR 2023), with a fitted line for fed and for fasted. On log scales the slope is the power "
               "of the dose: with food it is near 1 (level in step with dose); fasted it is near 0.7.")   # the legend, printed under the chart
# Chart type: scatter on log-log axes with fitted lines. Alternatives: plain axes (curved lines); level per mg against dose.
dose_axis = np.array([50, 800])                                               # ends of the fitted lines
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(dose_axis, np.exp(intercept + exponent * np.log(dose_axis)), color=COLOR_FED, linewidth=THIN_LINE)   # fed line
ax.plot(dose_axis, np.exp(fasted_intercept + fasted_exponent * np.log(dose_axis)), color=COLOR_FASTED, linewidth=THIN_LINE)   # fasted line
ax.plot(arm_doses, arm_averages, MARKER, color=COLOR_FED, label=f"ReInspire, fed (slope {exponent:.2f})")   # fed points
ax.plot(onc_table["mg BID"][fasted], onc_table["average (ng/mL)"][fasted], MARKER, color=COLOR_FASTED,
        label=f"Breast cancer, fasted (slope {fasted_exponent:.2f})")         # fasted points
ax.plot(onc_table["mg BID"][~fasted], onc_table["average (ng/mL)"][~fasted], "D", color=TEAL, label="Breast cancer, fed (ESMO 2026)")   # the fed cancer cohort
ax.set_xscale("log")                                                          # log x-axis
ax.set_yscale("log")                                                          # log y-axis
ax.set_xticks([50, 100, 200, 300, 400, 600, 800])                             # doses that were actually given
ax.set_xticklabels(["50", "100", "200", "300", "400", "600", "800"])          # plain numbers instead of powers of ten
ax.set_yticks([500, 1000, 2000, 5000, 10000])                                 # round levels
ax.set_yticklabels(["500", "1,000", "2,000", "5,000", "10,000"])              # plain numbers
ax.minorticks_off()                                                           # no extra unlabeled ticks
ax.set_xlabel("Dose (mg, twice daily, log scale)")                            # x-axis title
ax.set_ylabel("Average concentration (ng/mL, log scale)")                     # y-axis title
ax.set_title("Exposure against dose: proportional with food, flatter when fasted")   # chart title
ax.legend(loc="lower right")                                                  # which series is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2)")   # where the data come from, printed under the chart
show_plot("A2.3", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### A2c. Why the healthy-volunteer scale was wrong, how big the food effect is, and how much patients differ
#
# The first-generation model predicted patient levels from the healthy-volunteer single dose. The code below repeats that
# prediction for every cohort and compares it with what was measured.

# %% [markdown]
# **How the ranges here are made.** Way 3's 80% range comes from re-drawing the patients
# (a bootstrap): the fed patients and the fasted patients are each drawn again at random, with repeats, 4,000 times, and
# the food effect is worked out each time. The 80% range is the middle 80% of those 4,000 values. It shows how much the
# answer depends on which patients happened to be measured. The toy example in the code shows the idea on five numbers.

# %%
hv_curve_per_mg = hv_curve * (HV_AUC / (hv_curve.sum() * DT)) / HV_DOSE_MG   # volunteers' curve scaled to their reported exposure, per mg
hv_fasted_per_mg = steady_state_day(hv_curve_per_mg, 2).mean()          # volunteer-based fasted BID average, ng/mL per mg
onc_table["volunteer prediction (ng/mL)"] = hv_fasted_per_mg * onc_table["mg BID"]                 # prediction for each cancer cohort
onc_table["measured / predicted"] = onc_table["average (ng/mL)"] / onc_table["volunteer prediction (ng/mL)"]   # the gap
display(onc_table.round({"average (ng/mL)": 0, "volunteer prediction (ng/mL)": 0, "measured / predicted": 1}))   # show it
fasted_high = fasted & (onc_table["mg BID"].values >= 400)              # the larger, higher-dose fasted cohorts (4 to 44 patients)
gap_low = onc_table.loc[fasted_high, "measured / predicted"].min()      # smallest gap among them
gap_high = onc_table.loc[fasted_high, "measured / predicted"].max()     # largest gap among them
reinspire_gap = arm_averages / (hv_fasted_per_mg * arm_doses)           # the same ratio for the three ReInspire arms (fed)
print(f"Fasted cancer patients on 400-800 mg BID: {gap_low:.1f} to {gap_high:.1f} times the volunteer prediction")   # show the result as a sentence
print(f"ReInspire patients (fed): {reinspire_gap.min():.1f} to {reinspire_gap.max():.1f} times")   # show the result as a sentence

# %%
# ---- PLOT A2.4: how far each cohort sits above the healthy-volunteer prediction -----------------------------------
plot_legend = ("for each cohort and dose, the measured level divided by the level predicted from the healthy "
               "volunteers (vertical axis, log scale): breast-cancer patients fasted and fed, and ReInspire's three "
               "arms fed. The horizontal line at 1 is exactly as predicted. Fasted cancer patients are also several "
               "times above the prediction, so food is not the main reason for the gap.")   # the legend, printed under the chart
# Chart type: dots on a log y-axis with a reference line at 1. Alternatives: horizontal bars, one per cohort.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(onc_table["mg BID"][fasted], onc_table["measured / predicted"][fasted], MARKER, color=COLOR_FASTED, label="Breast cancer, fasted")   # draw a line or dots
ax.plot(onc_table["mg BID"][~fasted], onc_table["measured / predicted"][~fasted], "D", color=TEAL, label="Breast cancer, fed")   # draw a line or dots
ax.plot(arm_doses, reinspire_gap, MARKER, color=COLOR_FED, label="ReInspire, fed")   # the three ReInspire arms
ax.axhline(1, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # exactly as predicted
ax.text(805, 1.06, "healthy-volunteer prediction", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name the line
ax.set_yscale("log")                                                          # ratios are best read on a log scale
ax.set_yticks([1, 2, 3, 5, 10])                                               # round ratios
ax.set_yticklabels(["1x", "2x", "3x", "5x", "10x"])                           # plain labels
ax.minorticks_off()                                                           # no extra unlabeled ticks
ax.set_ylim(0.8, 14)                                                          # y-axis range
ax.set_xlabel("Dose (mg, twice daily)")                                       # x-axis title
ax.set_ylabel("Measured level / volunteer prediction")                        # y-axis title
ax.set_title("Every patient cohort runs far above the healthy-volunteer prediction")   # chart title
ax.legend(loc="upper right")                                                  # which series is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); breast-cancer "
               'levels from Varkaris et al., AACR 2023, slide 9')   # where the data come from, printed under the chart
show_plot("A2.4", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What this means.** Cancer patients who took the drug *fasted* also run about four times above the volunteer
# prediction at 400-800 mg. So the volunteer study is the outlier, and food explains only a small part of the gap.
# Something about the single radiolabelled dose in eight healthy men (formulation, build-up on repeated dosing, or a
# difference between volunteers and patients) gives much lower levels. The public data cannot say which. The volunteer
# curve is therefore used only for its shape.
#
# **The food effect at 400 mg, three ways.** None is a clean comparison of the same people fed and fasted.
#
# 1. *Same dose, different studies:* 400 mg fed (ESMO 2026) against 400 mg fasted (two small 2023 cohorts).
# 2. *Same study, medians:* ESMO's 400 mg fed against its 600 mg fasted, scaled down to 400 mg with the fasted dose exponent.
# 3. *Same study, individual patients:* as 2, using the individual patients read off the chart, which also gives a range.
#
# All three use the same 13 fed patients, so they are not independent.
#
# **Toy example: the bootstrap.** How sure can we be of an average of five numbers, say 4, 5, 6, 7 and 20? One answer
# needs no formula: draw five numbers *from those five*, with repeats allowed, take the average, and do this thousands of
# times. Sometimes the 20 is drawn twice, sometimes not at all. The spread of those averages shows how much the result
# depends on which patients happened to be in the sample.

# %%
# Toy example in code
toy_values = np.array([4.0, 5.0, 6.0, 7.0, 20.0])                             # five observations, one of them extreme
toy_resampled = rng_toy.choice(toy_values, size=(4000, 5)).mean(axis=1)       # 4,000 re-drawn samples of five, and their averages
print(f"Toy: average {toy_values.mean():.1f}; 80% of re-drawn averages fall between {np.percentile(toy_resampled, 10):.1f} and {np.percentile(toy_resampled, 90):.1f}")   # show the toy's result

# ---- The three food-effect estimates -------------------------------------------------------------------------------
fasted_400 = onc_table.loc[fasted & (onc_table["mg BID"].values == 400), "average (ng/mL)"].mean()   # two 2023 cohorts, 4 patients each
fed_400 = onc_table.loc[~fasted, "average (ng/mL)"].iloc[0]             # ESMO 2026, 13 patients (median)
fasted_600 = onc_table.loc[fasted & (onc_table["source"].values == "ESMO 2026"), "average (ng/mL)"].iloc[0]   # ESMO 2026, 44 patients (median)
dose_scaling = (600 / 400) ** fasted_exponent                           # how much lower a fasted 400 mg dose is than a fasted 600 mg dose
food_same_dose = fed_400 / fasted_400                                   # way 1
food_same_study = fed_400 / fasted_600 * dose_scaling                   # way 2
log_fed = np.log(esmo_auc_points["400 mg fed"])                         # way 3: individual patients, on a log scale
log_fasted = np.log(esmo_auc_points["600 mg fasted"])                          # log exposure of the fasted patients
food_individual = np.exp(log_fed.mean() - log_fasted.mean()) * dose_scaling   # ratio of typical (geometric-mean) exposures, scaled to 400 mg
boot_fed = rng.choice(log_fed, size=(4000, len(log_fed))).mean(axis=1)        # bootstrap: re-draw the fed patients ...
boot_fasted = rng.choice(log_fasted, size=(4000, len(log_fasted))).mean(axis=1)   # ... and the fasted patients
food_boot = np.exp(boot_fed - boot_fasted) * dose_scaling               # the food effect in each re-drawn sample
print(f"\nWay 1, same dose across studies:        {food_same_dose:.2f}")       # show the result as a sentence
print(f"Way 2, same study, medians:             {food_same_study:.2f}")        # show the result as a sentence
print(f"Way 3, same study, individual patients: {food_individual:.2f} (80% range {np.percentile(food_boot, 10):.2f} to {np.percentile(food_boot, 90):.2f})")   # show the result as a sentence
print(f"ESMO 2026 without any scaling: 400 mg fed / 600 mg fasted = {fed_400 / fasted_600:.2f} (Relay says these give about the same exposure)")   # show the result as a sentence
print(f"Used here: {FOOD_EFFECT}; primary range {PK_RANGES['primary']['food']}, stress range {PK_RANGES['stress']['food']}")   # show the result as a sentence

# %%
# ---- PLOT A2.5: the food-effect estimates and the ranges used ---------------------------------------------------
plot_legend = ("the food effect at 400 mg (fed exposure divided by fasted exposure): the three estimates (dots; the "
               "third with its bootstrap 80% range from re-drawn patients), the value used (1.5, vertical line), and "
               "the two ranges carried forward: the primary range (narrow band) and the stress range (wide band).")   # the legend, printed under the chart
# Chart type: dots with a range bar, over shaded bands. Alternatives: a table.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT - 1))                   # one chart, a little flatter (three rows)
ax.axvspan(*PK_RANGES["stress"]["food"], color=COLOR_STRESS, alpha=BAND_ALPHA / 2, label="Stress range")       # wide band
ax.axvspan(*PK_RANGES["primary"]["food"], color=COLOR_PRIMARY, alpha=BAND_ALPHA, label="Primary range")         # narrow band
ax.axvline(FOOD_EFFECT, color=INK, linewidth=THIN_LINE)                       # the value used
ax.text(FOOD_EFFECT + 0.01, -0.62, "used: 1.5", color=INK, fontsize=NOTE_SIZE)   # name the line
ax.plot([np.percentile(food_boot, 10), np.percentile(food_boot, 90)], [2, 2], color=INK_SOFT)   # bootstrap 80% range for way 3
ax.plot([food_same_dose, food_same_study, food_individual], [0, 1, 2], MARKER, color=INK)   # the three estimates
ax.set_yticks([0, 1, 2])                                                      # three rows
ax.set_yticklabels(["Same dose, different studies", "Same study, medians", "Same study, individual patients"])   # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_ylim(2.6, -0.8)                                                        # room for the note
ax.set_xlim(0.9, 2.1)                                                         # x-axis range
ax.set_xlabel("Food effect at 400 mg (fed exposure / fasted exposure)")       # x-axis title
ax.set_title("Food effect at 400 mg: three estimates")                        # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="upper left")                                                   # the bands
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); breast-cancer "
               'levels from Varkaris et al., AACR 2023, slide 9')   # where the data come from, printed under the chart
show_plot("A2.5", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **How much do patients differ?** The usual measure is the coefficient of variation (CV): the standard deviation as a
# percentage of the mean. A CV of 30% means a typical patient is about 30% above or below the average.
# The cell below collects every public estimate.

# %%
cv_rows = []                                                                  # start an empty list of estimates
for arm in ARMS:                                                              # ReInspire error bars: SD / mean, averaged over the day
    cv_rows.append({"source": f"ReInspire {arm} mg BID, error bars (n={pk_patients[arm]})", "CV (%)": np.mean(pk_sd[arm] / pk_means[arm]) * 100})   # add this row to the list
for label, (n, q1, median, q3) in esmo_box.items():                           # ESMO box plots: spread implied by the quartiles
    sigma = np.log(q3 / q1) / (2 * norm.ppf(0.75))                            # log-scale spread, if the distribution were log-normal
    cv_rows.append({"source": f"Cancer {label}, exposure quartiles (n={n})", "CV (%)": np.sqrt(np.exp(sigma ** 2) - 1) * 100})   # add this row to the list
for measure, points in [("exposure", esmo_auc_points), ("trough", esmo_trough_points)]:   # ESMO individual patients
    for label, values in points.items():                                      # fasted and fed
        n_total = esmo_box[label][0]                                          # patients in the cohort
        filled = np.concatenate([values, np.full(n_total - len(values), np.median(values))])   # put the hidden patients at the median
        cv_rows.append({"source": f"Cancer {label}, {measure}, individuals (n={n_total})", "CV (%)": filled.std(ddof=1) / filled.mean() * 100})   # add this row to the list
cv_rows.append({"source": "Healthy volunteers, single dose (n=8)", "CV (%)": 39.7})   # ACCP poster
cv_table = pd.DataFrame(cv_rows)                                              # collect into a table
display(cv_table.round(0))                                                    # show it
print(f"Used here: {CV_EXPOSURE * 100:.0f}%; primary range {PK_RANGES['primary']['cv']}, stress range {PK_RANGES['stress']['cv']}")   # show the result as a sentence

# ---- PLOT A2.6: every estimate of between-patient spread ---------------------------------------------------------
plot_legend = ("every estimate of how much exposure differs between patients (coefficient of variation, %), one dot "
               "each, with the value used (30%, vertical line), the primary range (narrow band) and the stress range "
               "(wide band). Patient estimates cluster between about 20% and 35%; the box-plot quartiles understate "
               "the tails.")   # the legend, printed under the chart
# Chart type: horizontal dots over shaded bands. Alternatives: bars; a table.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.5))                 # one chart, a little taller for 10 rows
ax.axvspan(PK_RANGES["stress"]["cv"][0] * 100, PK_RANGES["stress"]["cv"][1] * 100, color=COLOR_STRESS, alpha=BAND_ALPHA / 2, label="Stress range")   # a shaded vertical band
ax.axvspan(PK_RANGES["primary"]["cv"][0] * 100, PK_RANGES["primary"]["cv"][1] * 100, color=COLOR_PRIMARY, alpha=BAND_ALPHA, label="Primary range")   # a shaded vertical band
ax.axvline(CV_EXPOSURE * 100, color=INK, linewidth=THIN_LINE)                 # the value used
ax.plot(cv_table["CV (%)"], np.arange(len(cv_table)), MARKER, color=INK)      # the estimates
ax.set_yticks(np.arange(len(cv_table)))                                       # one row per estimate
ax.set_yticklabels(cv_table["source"])                                        # where each comes from
ax.invert_yaxis()                                                             # first row on top
ax.set_xlim(10, 55)                                                           # x-axis range
ax.set_xlabel("Between-patient spread of exposure (CV, %)")                   # x-axis title
ax.set_title("How much patients differ (line = value used)")                  # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower left")                                                   # the bands
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); breast-cancer "
               'levels from Varkaris et al., AACR 2023, slide 9')   # where the data come from, printed under the chart
show_plot("A2.6", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading these.** ReInspire's own error bars give 24-34%. In cancer patients the box-plot quartiles suggest 21-30%, but
# the individual patients give 31-33%: a few low values stretch the lower tail (two fasted troughs and one fed trough sit
# below the IC80 line in Plot A1.10). 30% stays the base case, 20-40% is the primary range, and 20-50% the stress range.
#
# **One mismatch to keep in mind.** At 400 mg BID fed, ReInspire patients (7,181 ng/mL, 7 patients) run about a quarter
# higher than breast-cancer patients (5,692, 13 patients, with fulvestrant). ReInspire's values are used, since the
# once-daily expansion is in the same kind of patient; the gap sets the size of the "shared error" in the stress range.
#
# ### A2d. The shape of a once-daily day
#
# The patient data cover hours 0 to 12 after a dose. Once-daily dosing needs hours 12 to 24 as well, because that is
# where the trough falls. Two candidate shapes can be tested against the twice-daily profiles we have:
#
# * **A: healthy-volunteer curve**, added up dose on dose.
# * **B1: one-compartment curve** (absorb, then eliminate at a single rate) with the volunteers' half-life and time of peak.

# %%
# ---- B1: a one-compartment single-dose curve with the right half-life and time of peak ----------------
ke = np.log(2) / HALF_LIFE                                              # elimination rate (per hour)
ka_candidates = np.linspace(0.05, 5, 50000)                             # candidate absorption rates to try
tmax_of_candidate = np.log(ka_candidates / ke) / (ka_candidates - ke)   # time of peak each candidate would give
ka = ka_candidates[np.argmin(np.abs(tmax_of_candidate - TMAX))]         # keep the one whose peak falls at 4 hours
one_cpt_curve = np.exp(-ke * t_grid) - np.exp(-ka * t_grid)             # absorb-then-eliminate curve (level not yet set)

# ---- Twice-daily shapes (average = 1) for both candidates, and the volunteers' once-daily shape ---------------
shape_bid = {}                                                          # BID shapes, by name
for name, curve in [("A: healthy-volunteer curve", hv_curve), ("B1: one-compartment", one_cpt_curve)]:   # the two shapes
    day_bid = steady_state_day(curve, 2)                                # twice-daily pattern
    shape_bid[name] = day_bid / day_bid.mean()                          # scale to an average of 1
day_qd = steady_state_day(hv_curve, 1)                                  # the volunteers' curve given once a day
shape_qd_volunteer = day_qd / day_qd.mean()                             # scaled to an average of 1
fade_measured = shape_qd_volunteer[HALF_DAY:] / shape_qd_volunteer[HALF_DAY]   # level from hour 12 to 24, relative to hour 12
fade_measured_end = shape_qd_volunteer[0] / shape_qd_volunteer[HALF_DAY]       # hour 24 (= hour 0 of the next day) relative to hour 12

rows = []                                                               # start an empty list of table rows
for name in shape_bid:                                                  # each candidate shape
    misses = []                                                         # one miss per arm
    for arm in ARMS:                                                    # each arm
        measured_shape = pk_means[arm][:-1] / bid_day[arm].mean()       # measured points, scaled to an average of 1 (12 h repeats 0 h)
        predicted_shape = np.interp(pk_hours[:-1], t_day, shape_bid[name])   # the candidate at the same hours
        misses.append(np.sqrt(np.mean((measured_shape - predicted_shape) ** 2)) * 100)   # root-mean-square miss, in %
    rows.append({"shape": name, "typical miss vs measured BID profiles (%)": np.mean(misses),
                 "peak / trough on BID": shape_bid[name].max() / shape_bid[name].min()})   # one row per shape
display(pd.DataFrame(rows).round(2))                                    # show the table

# %%
# ---- PLOT A2.7: the two candidate shapes against the patients' twice-daily profiles ---------------------------
plot_legend = ("the level relative to the daily average (vertical axis) over a twice-daily dosing interval at steady "
               "state: the two candidate shapes for the once-daily day (A: the healthy-volunteer curve; B1: a "
               "one-compartment curve) against each arm's measured profile, all scaled to an average of 1. The "
               "measured profiles are flatter than both candidates; shape A is somewhat closer.")   # the legend, printed under the chart
# Chart type: lines (candidates) with dots (measurements), all scaled to an average of 1. Alternatives: one chart per arm.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(t_day[:HALF_DAY], shape_bid["A: healthy-volunteer curve"][:HALF_DAY], color=GOLD, label="A: healthy-volunteer curve")   # shape A
ax.plot(t_day[:HALF_DAY], shape_bid["B1: one-compartment"][:HALF_DAY], color=TEAL, label="B1: one-compartment")                   # shape B1
for arm in ARMS:                                                              # measured points, one colour per arm
    ax.plot(pk_hours, pk_means[arm] / bid_day[arm].mean(), MARKER, color=COLOR_ARM[arm], label=f"Measured, {arm} mg BID")   # scaled to an average of 1
ax.set_xlim(-0.3, 12.3)                                                       # one dosing interval
ax.set_ylim(0.75, 1.2)                                                        # zoom in on the swing around the average
ax.set_xticks(np.arange(0, 13, 2))                                            # tick every 2 hours
ax.set_xlabel("Hours after dose (twice-daily dosing, steady state)")          # x-axis title
ax.set_ylabel("Level relative to the daily average")                          # y-axis title
ax.set_title("Shape check: two candidate curves against the patients' profiles")   # chart title
ax.legend(ncol=2, loc="lower center")                                         # legend in the empty space at the bottom
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2)")   # where the data come from, printed under the chart
show_plot("A2.7", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Four reconstructions of a day on 400 mg once daily.** With exposure proportional to dose, 400 mg once daily
# delivers half the daily exposure of 400 mg twice daily. The four differ in the average they start from and the shape:
#
# | Name | Daily average | Shape |
# |---|---|---|
# | A: healthy-volunteer curve | half of the pooled 400 mg BID average | measured single-dose curve, added up |
# | B1: one-compartment | half of the pooled 400 mg BID average | one-compartment curve |
# | B2: rebuilt, assumed tail | half of the measured 400 mg BID average | the measured BID curve minus the previous dose's leftover; the leftover is assumed to fall at the terminal half-life |
# | AB: rebuilt, measured tail | half of the measured 400 mg BID average | the same rebuild, but the leftover falls the way the volunteers' curve does between 12 and 24 hours |
#
# **The rebuild in words.** On twice-daily dosing the level at any hour is "this dose" plus "the dose 12 hours earlier".
# Subtract the earlier dose's leftover and what remains is one dose alone. The only thing supplied from outside is how
# fast that leftover fades between hours 12 and 24. B2 assumes it; AB takes it from the volunteers. Plot A2.8 shows the split.
#
# The function below builds any of the four. It is used here for the base case and again in Section A3d, where the
# level, half-life and time of peak are varied.

# %%
RECONS = ["A: healthy-volunteer curve", "B1: one-compartment", "B2: rebuilt, assumed tail", "AB: rebuilt, measured tail"]   # names, in a fixed order


def build_qd_day(recon, bid_400, pooled_average, half_life, tmax):             # a small function, used below (what it does is in the next line)
    """One day (with food) on 400 mg once daily at steady state, rebuilt in one of four ways. Returns 480 levels."""
    rate_out = np.log(2) / half_life                                    # elimination rate for this half-life
    if recon == "A: healthy-volunteer curve":                           # ---- A: volunteers' shape at the pooled level
        return pooled_average / 2 * shape_qd_volunteer                         # the result
    if recon == "B1: one-compartment":                                  # ---- B1: one-compartment shape at the pooled level
        peak_times = np.log(ka_candidates / rate_out) / (ka_candidates - rate_out)   # time of peak for each candidate absorption rate
        rate_in = ka_candidates[np.argmin(np.abs(peak_times - tmax))]   # the absorption rate that peaks at tmax
        day = steady_state_day(np.exp(-rate_out * t_grid) - np.exp(-rate_in * t_grid), 1)   # that curve given once a day
        return pooled_average / 2 * day / day.mean()                           # the result
    if recon == "B2: rebuilt, assumed tail":                            # ---- B2: leftover fades at the terminal half-life
        fade = np.exp(-rate_out * t_day[:HALF_DAY])                     # from 1.0 at hour 12 down to about 0.7 at hour 24
        fade_end = np.exp(-rate_out * 12)                               # what is left after the full 12 hours
    else:                                                               # ---- AB: leftover fades as measured in volunteers
        fade = fade_measured                                            # from 1.0 at hour 12 down to about 0.83 at hour 24
        fade_end = fade_measured_end                                           # use the fade measured in patients
    level_12h = bid_400[0] / (1 + fade_end)                             # BID trough = (a 12-hour-old dose) + (a 24-hour-old dose)
    leftover = level_12h * fade                                         # the older dose over the following 12 hours
    return np.concatenate([bid_400[:HALF_DAY] - leftover, leftover])    # hours 0-12: BID curve minus leftover; hours 12-24: the leftover


qd_day = {}                                                             # (reconstruction, food) -> 24-hour profile
rows = []                                                               # start an empty list of table rows
for recon in RECONS:                                                    # the four reconstructions
    qd_day[(recon, "fed")] = build_qd_day(recon, bid_day[400], pooled_average_400, HALF_LIFE, TMAX)   # with food
    qd_day[(recon, "fasted")] = qd_day[(recon, "fed")] / FOOD_EFFECT    # fasted: same shape, lower level
    assert qd_day[(recon, "fed")].min() > 0                             # a rebuilt curve must never go negative
    for food in ["fed", "fasted"]:                                      # one table row per reconstruction and food state
        day = qd_day[(recon, food)]                                     # the 24-hour profile
        rows.append({"400 mg QD": food, "reconstruction": recon, "average (ng/mL)": day.mean(),   # add this row to the list
                     "trough (ng/mL)": day.min(), "peak (ng/mL)": day.max()})
qd_exposure_table = pd.DataFrame(rows).sort_values("400 mg QD", ascending=False, kind="stable").reset_index(drop=True)   # fed rows first
display(qd_exposure_table.round(0))                                     # show the table
print(f"Share of the hour-12 level still there at hour 24: assumed {np.exp(-ke * 12):.2f} (B2), measured in volunteers {fade_measured_end:.2f} (AB)")   # show the result as a sentence

# %%
# ---- PLOT A2.8: how the rebuild splits the twice-daily curve -----------------------------------------------------
plot_legend = ("the measured 400 mg twice-daily curve (black) is the sum of the previous dose's leftover (grey, "
               "hours 12 to 24 of the older dose) and the newest dose alone (plum, the measured curve minus the "
               "leftover). The plum and grey pieces, laid end to end, are one day on once-daily dosing.")   # the legend, printed under the chart
# Chart type: lines. Alternatives: stacked areas (ax.stackplot) for the two pieces.
ab_day = qd_day[("AB: rebuilt, measured tail", "fed")]                        # the AB reconstruction
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(t_day[:HALF_DAY], bid_day[400][:HALF_DAY], color=INK, label="Measured on 400 mg BID")                  # the measured curve
ax.plot(t_day[:HALF_DAY], ab_day[HALF_DAY:], color=GREY, linestyle=REFERENCE_STYLE, label="Leftover of the previous dose")   # hours 12-24 of the older dose
ax.plot(t_day[:HALF_DAY], ab_day[:HALF_DAY], color=PLUM, label="Newest dose alone (measured minus leftover)")   # hours 0-12 of the newest dose
ax.set_xlim(0, 12)                                                            # one dosing interval
ax.set_ylim(0, 9500)                                                          # room for the legend
ax.set_xticks(np.arange(0, 13, 2))                                            # tick every 2 hours
ax.set_xlabel("Hours after the newest dose")                                  # x-axis title
ax.set_ylabel("Plasma concentration (ng/mL)")                                 # y-axis title
ax.set_title("The rebuild: a twice-daily level is the newest dose plus the one before")   # chart title
ax.legend(loc="upper center", ncol=1)                                         # which line is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2)")   # where the data come from, printed under the chart
show_plot("A2.8", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A2.9 and 2.10 (two charts): a day on 400 mg once daily, fed and then fasted ------------------------------
# What they show: the four reconstructions against the IC80 line. With food the curves straddle the line late in the day;
# fasted they sit below it.
# Chart type: lines. The two rebuilds share a colour; dotted = assumed tail, solid = measured tail.
# Alternatives: a shaded band between the lowest and highest reconstruction (ax.fill_between).
recon_color = {RECONS[0]: GOLD, RECONS[1]: TEAL, RECONS[2]: PLUM, RECONS[3]: PLUM}   # colour of each reconstruction
recon_style = {RECONS[0]: "-", RECONS[1]: "-", RECONS[2]: ":", RECONS[3]: "-"}         # line pattern of each
for food in (["fed", "fasted"] if SHOW_FASTED else ["fed"]):                 # one chart per food state (fasted only if SHOW_FASTED)
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                   # a new single chart
    for recon in RECONS:                                                      # one line per reconstruction
        ax.plot(t_day, qd_day[(recon, food)], color=recon_color[recon], linestyle=recon_style[recon], label=recon)   # the day
    ax.axhline(IC80, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the IC80 line
    ax.text(24.2, IC80, "IC80", color=INK_SOFT, fontsize=NOTE_SIZE, va="center")   # name it outside the plot
    ax.set_xlim(0, 24)                                                        # one day
    ax.set_ylim(0, 5500)                                                      # same scale on both charts
    ax.set_xticks(np.arange(0, 25, 4))                                        # tick every 4 hours
    ax.set_xlabel("Hours after dose (steady state)")                          # x-axis title
    ax.set_ylabel("Plasma concentration (ng/mL)")                             # y-axis title
    ax.set_title(f"400 mg once daily, {'with food' if food == 'fed' else 'fasted'}: four reconstructions of one day")   # chart title
    ax.legend(loc="lower left" if food == "fed" else "upper right", ncol=2)   # legend where the lines are not
    plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2)")   # where the data come from, printed under the chart
    plot_legend = (f"one steady-state day on 400 mg once daily {'with food' if food == 'fed' else 'fasted'} (vertical "
                   "axis: ng/mL; horizontal: hours after the dose) for each of the four reconstructions of the "
                   "once-daily day, against Relay's IC80 line (2,980 ng/mL). With food the curves straddle the line late "
                   "in the day; fasted they sit below it.")   # the legend, printed under the chart
    show_plot("A2.9" if food == "fed" else "A2.10", plot_legend, plot_source)                                 # draw the chart (and save a copy)

# %% [markdown]
# **Reading the charts.** B2 (dotted) climbs again after hour 6 and is highest at hour 12, which is at odds with the
# 4-hour peak seen after single doses. That is a side effect of assuming the leftover fades quickly. With the measured,
# slower fade (AB, solid plum) the day is flatter from hour 8 on, with a higher trough. The dip at hour 6 in both
# rebuilt curves is copied from the measured means of 7 patients and is probably noise.
#
# **Still missing.** No once-daily concentration curve has been published. The 2023 study had 200 mg and 400 mg
# once-daily cohorts, but only twice-daily curves were shown.

# %% [markdown]
# **What Section A2 showed.** Patients' blood levels are several times higher than the healthy-volunteer study predicts,
# so the model scales from patients, not volunteers. On twice-daily dosing with food the levels rise in proportion to dose.
# Food raises exposure by about 1.5 times at 400 mg (three estimates: 1.37, 1.53 and 1.71). The four rebuilds of the
# once-daily day agree on its average level (3,364 to 3,591 ng/mL with food) and differ mainly on the trough (2,397 to
# 2,929 ng/mL). Section A3 asks what those levels mean for the target.

# %% [markdown]
# ## A3. Target coverage: time above IC80
#
# **The question.** For how many hours a day does 400 mg once daily keep the pathway inhibited by at least 80% (above
# "IC80")? Which disclosed twice-daily dose is it most like?
#
# **Why it matters.** Relay's case for once daily is that its level sits "right on top of the 80% inhibition line". Whether
# that is true depends on which IC80 is meant, and Relay has shown three different numbers.
#
# **What this section does.** It sets out the three readings of IC80 (A3a), counts hours above each in 200 virtual
# patients (A3b, A3c) and with every PK input varied together (A3d). It then works out what Relay's IC80 means (A3e), puts
# all fed doses on the same footing at steady state (A3f), finds the nearest disclosed dose (A3g) and walks through one
# comparison number by number (A3h).
#
# ### A3a. Three readings of "IC80"
#
# "IC80" is the drug level that suppresses the pathway by 80%. Relay has shown three different numbers for it,
# and they imply very different pictures of how well a once-daily dose covers the target:
#
# | Reading | Threshold | Where it comes from |
# |---|---|---|
# | **2026 slides (base case)** | 2,980 ng/mL, with IC50 at 745 | Lines on the ReInspire and ESMO 2026 slides. Most likely 80% *of the maximum* inhibition (Section A1f) |
# | **2023 mouse-based line** | 4,100 ng/mL, with IC50 near 900 | AACR 2023 slide 9: "predicted from mouse PK/PD models" |
# | **Human curve, absolute 80%** | about 6,500 ng/mL | The level at which the 2023 human curve reaches a true 80% (Section A1f). Quoted as about 6,400 in my reply to the review; the curve is so flat there that reading error moves it by a few hundred |
#
# Each reading is a full inhibition curve, not just a threshold. The curve is
# `inhibition = maximum / (1 + (IC50 / level) ^ steepness)`.

# %%
BIOLOGY = [                                                                   # the three readings, as inhibition curves
    {"name": "2026 slides (base)",        "ic50": IC50,       "hill": 1.0, "max": 1.0, "threshold": IC80},
    {"name": "2023 mouse-based line",     "ic50": 900.0,      "hill": np.log(4) / np.log(4100.0 / 900.0), "max": 1.0, "threshold": 4100.0},
    {"name": "Human curve, absolute 80%", "ic50": HUMAN_EC50, "hill": 1.0, "max": HUMAN_MAX / 100, "threshold": LEVEL_80_ABSOLUTE},
]
BASE_BIOLOGY = BIOLOGY[0]                                                     # the base case used everywhere unless stated
biology_color = [PLUM, GOLD, TEAL]                                          # one colour per reading

# ---- PLOT A3.1: the three inhibition curves ---------------------------------------------------------------------
plot_legend = ("the predicted pathway inhibition (vertical axis) at each drug level (horizontal axis) under the "
               "three readings of \"IC80\" (one curve each). The grey band is the range of levels during a day on 400 "
               "mg once daily with food, and the dot on each curve marks that reading's IC80 threshold.")   # the legend, printed under the chart
# Chart type: lines with a shaded band. Alternatives: log x-axis; a table of inhibition at a few levels.
level_axis = np.linspace(1, 9000, 500)                                        # drug levels from near 0 to 9,000 ng/mL
qd_low = min(qd_day[(recon, "fed")].min() for recon in RECONS)                # lowest level of any reconstruction during the day
qd_high = max(qd_day[(recon, "fed")].max() for recon in RECONS)               # highest level of any reconstruction
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.axvspan(qd_low, qd_high, color=GREY, alpha=BAND_ALPHA, label="Levels on 400 mg QD with food")   # the once-daily range
for biology, colour in zip(BIOLOGY, biology_color):                           # one curve per reading
    curve = biology["max"] / (1 + (biology["ic50"] / level_axis) ** biology["hill"]) * 100   # inhibition (%) at each level
    ax.plot(level_axis, curve, color=colour, label=biology["name"])           # the curve
    at_threshold = biology["max"] / (1 + (biology["ic50"] / biology["threshold"]) ** biology["hill"]) * 100   # inhibition at its "IC80"
    ax.plot(biology["threshold"], at_threshold, MARKER, color=colour)         # mark the threshold on the curve
ax.set_xlim(0, 9000)                                                          # x-axis range
ax.set_ylim(0, 100)                                                           # y-axis range
ax.set_xlabel("Drug level (ng/mL)")                                           # x-axis title
ax.set_ylabel("Predicted pathway inhibition (%)")                             # y-axis title
ax.set_title("Three readings of the inhibition curve (dots = each reading's IC80)")   # chart title
ax.legend(loc="lower right")                                                  # which curve is which
plot_source = ("Varkaris et al., AACR 2023, slide 10 (inhibition measured with patients' plasma); Relay's IC80 and "
               'IC50 lines (May 2026 update, slide 11)')   # where the data come from, printed under the chart
show_plot("A3.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### A3b. Virtual patients and hours above the threshold
#
# **Toy example.** Suppose the average patient's level falls from 4,000 to 2,500 over a day and the threshold is 3,000.
# The average patient is above it for part of the day. A patient who runs 40% higher (5,600 to 3,500) is above it all
# day; one who runs 30% lower (2,800 to 1,750) never is. So "hours above IC80" needs a whole population, not one curve.

# %% [markdown]
# **How the ranges here are made.** Each virtual patient is the average patient times a personal
# multiplier. The multipliers are drawn so that levels vary by about 30% between patients (`CV_EXPOSURE`), with a
# log-normal spread, so that nobody goes below zero (the usual pattern for drug levels). The tables give the middle 80% of
# the patients (10th to 90th percentile) as their range: it is a spread between patients, not uncertainty about the
# average patient.

# %%
# Toy example in code: three patients, one falling curve
toy_curve = np.linspace(4000, 2500, 25)                                       # the average patient's level, hour 0 to hour 24
for multiplier in [0.7, 1.0, 1.4]:                                            # a low, an average and a high patient
    hours_above = np.sum(multiplier * toy_curve[:-1] > 3000)                  # hours (of 24) spent above 3,000
    print(f"Toy: a patient at {multiplier:.1f} times the average is above 3,000 for {hours_above} of 24 hours")   # show the toy's result

# ---- The real thing: 200 virtual patients ---------------------------------------------------------------------------
# Each virtual patient has a personal multiplier. The multipliers follow a log-normal distribution (a bell curve on the
# log scale: no one can go below zero, and a few people run high) with the chosen spread and an average of exactly 1.
quantiles = (np.arange(200) + 0.5) / 200                                      # 200 evenly spaced positions from low to high
sigma_ln = np.sqrt(np.log(1 + CV_EXPOSURE ** 2))                              # a 30% CV expressed on the log scale
patient_scale = np.exp(sigma_ln * norm.ppf(quantiles))                        # log-normal multipliers at those positions
patient_scale = patient_scale / patient_scale.mean()                          # the slide shows arithmetic means, so centre on 1
print(f"Virtual patients: lowest {patient_scale.min():.2f}, 10th percentile {np.percentile(patient_scale, 10):.2f}, "   # show the result as a sentence
      f"median {np.median(patient_scale):.2f}, 90th percentile {np.percentile(patient_scale, 90):.2f}, highest {patient_scale.max():.2f}")


def exposure_drivers(day, scale, biology):                                     # a small function, used below (what it does is in the next line)
    """Four summaries of a 24-hour profile that might drive lesion shrinkage. 'scale' holds the virtual patients' multipliers."""
    everyone = scale[:, None] * day[None, :]                                  # each virtual patient's own day (200 x 480)
    inhibition = biology["max"] / (1 + (biology["ic50"] / everyone) ** biology["hill"])   # pathway inhibition at every moment (0 to 1)
    return {
        "log_mean": np.log(day.mean()),                                       # log of the average level
        "log_trough": np.log(day.min()),                                      # log of the trough
        "inhibition": inhibition.mean(),                                      # average inhibition over patients and time
        "time_above": np.mean(everyone > biology["threshold"]),               # share of patient-hours above the threshold
    }


# %%
# ---- PLOT A3.2: the 200 virtual patients on 400 mg once daily with food -----------------------------------------
plot_legend = ("one steady-state day on 400 mg once daily with food (reconstruction AB): each thin line is one of "
               "50 of the 200 virtual patients (every fourth, so the lines stay readable), whose levels vary by about "
               "30%, and the bold line is the average patient. The dashed line is Relay's IC80. Some patients stay "
               "above it all day and some never reach it.")   # the legend, printed under the chart
# Chart type: many thin lines. Alternatives: shaded bands for the middle 50% and 80% of patients (ax.fill_between).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for multiplier in patient_scale[::4]:                                         # every fourth virtual patient (50 lines keep it readable)
    ax.plot(t_day, multiplier * ab_day, color=PLUM, linewidth=0.6, alpha=THIN_ALPHA)   # one patient's day
ax.plot(t_day, ab_day, color=INK, label="Average patient")                    # the average patient
ax.axhline(IC80, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the IC80 line
ax.text(24.2, IC80, "IC80", color=INK_SOFT, fontsize=NOTE_SIZE, va="center")  # name it
ax.set_xlim(0, 24)                                                            # one day
ax.set_ylim(0, 9000)                                                          # y-axis range
ax.set_xticks(np.arange(0, 25, 4))                                            # tick every 4 hours
ax.set_xlabel("Hours after dose (steady state)")                              # x-axis title
ax.set_ylabel("Plasma concentration (ng/mL)")                                 # y-axis title
ax.set_title("400 mg once daily with food: 50 of the 200 virtual patients")   # chart title
ax.legend(loc="upper right")                                                  # the bold line
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); virtual patients "
               "(Section A3b); Relay's IC80 and IC50 lines (May 2026 update, slide 11)")   # where the data come from, printed under the chart
show_plot("A3.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- Time above IC80 (base reading) for every regimen ---------------------------------------------------------
regimen_day = {f"{arm} mg BID fed (measured)": bid_day[arm] for arm in ARMS}  # the three measured BID arms
for food in ["fed", "fasted"]:                                                # then 400 mg QD, fed and fasted ...
    for recon in RECONS:                                                      # ... under each reconstruction
        regimen_day[f"400 mg QD {food} | {recon}"] = qd_day[(recon, food)]     # keep this day under its own name

rows = []                                                                     # start an empty list of table rows
hours_by_patient = {}                                                         # label -> hours above IC80 for each virtual patient
for label, day in regimen_day.items():                                        # one row per regimen
    everyone = patient_scale[:, None] * day[None, :]                          # each virtual patient's own day
    hours = np.mean(everyone > IC80, axis=1) * 24                             # hours above IC80, per virtual patient
    hours_by_patient[label] = hours                                           # keep for the chart
    rows.append({"regimen": label,
                 "hours above IC80, average-exposure patient": np.mean(day > IC80) * 24,   # the average curve
                 "median patient (h)": np.median(hours),                      # the middle virtual patient
                 "% of patients above all day": np.mean(hours > 23.9) * 100,  # effectively 24 hours
                 "% of patients never above": np.mean(hours < 0.1) * 100,     # effectively 0 hours
                 "average inhibition (%)": exposure_drivers(day, patient_scale, BASE_BIOLOGY)["inhibition"] * 100})
time_above_table = pd.DataFrame(rows)                                         # collect into a table
display(time_above_table.round(1))                                            # show the table

# ---- PLOT A3.3: what share of patients gets at least H hours a day above IC80? -----------------------------------
plot_legend = ("the share of virtual patients on 400 mg once daily with food (vertical axis) who spend at least the "
               "number of hours on the horizontal axis above IC80 each day. Read across from an hour count to see "
               "the share of patients covered at least that long.")   # the legend, printed under the chart
# Chart type: two lines (fed, fasted), pooled over the four reconstructions. Alternatives: histograms of hours.
hours_axis = np.arange(0, 25)                                                 # 0 to 24 hours
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for food, colour in [("fed", COLOR_FED), ("fasted", COLOR_FASTED)]:           # one line per food state
    if food == "fasted" and not SHOW_FASTED:                                # the fasted projection only if SHOW_FASTED is on (Section 0b)
        continue                                                               # skip to the next one
    pooled_hours = np.concatenate([hours_by_patient[f"400 mg QD {food} | {recon}"] for recon in RECONS])   # all four reconstructions
    share = [np.mean(pooled_hours >= h) * 100 for h in hours_axis]            # % of patients with at least h hours
    ax.plot(hours_axis, share, color=colour, label="With food" if food == "fed" else "Fasted")   # the line
ax.set_xlim(0, 24)                                                            # x-axis range
ax.set_ylim(0, 105)                                                           # y-axis range
ax.set_xticks(np.arange(0, 25, 4))                                            # tick every 4 hours
ax.set_xlabel("Hours per day above IC80 (at least)")                          # x-axis title
ax.set_ylabel("Patients (%)")                                                 # y-axis title
ax.set_title("400 mg once daily: share of patients covered for at least H hours")   # chart title
ax.legend(loc="upper right")                                                  # which line is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); virtual patients "
               "(Section A3b); Relay's IC80 and IC50 lines (May 2026 update, slide 11)")   # where the data come from, printed under the chart
show_plot("A3.3", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Worth noticing.** 100 mg BID sits below IC80 for almost every patient, yet 2 of 7 patients on it had responded by
# the cutoff, a third (P06) responded at the next scan, and two more were within half a point of the threshold.
# Lesion shrinkage does not require IC80 coverage. Section A4 therefore fits exposure against the actual MRI results.
#
# ### A3c. The same question under the three readings

# %%
rows = []                                                                     # start an empty list of table rows
coverage = {}                                                                 # (reading, what) -> numbers for the charts
for biology in BIOLOGY:                                                       # the three readings
    threshold = biology["threshold"]                                          # this reading's IC80
    average_hours = [np.mean(qd_day[(recon, "fed")] > threshold) * 24 for recon in RECONS]   # average patient, each reconstruction
    all_patients = np.concatenate([np.mean(patient_scale[:, None] * qd_day[(recon, "fed")][None, :] > threshold, axis=1) * 24
                                   for recon in RECONS])                      # every virtual patient under every reconstruction
    hours_text = f"{min(average_hours):.0f} to {max(average_hours):.0f}" if max(average_hours) >= 0.5 else "0"   # e.g. "16 to 23", or just "0"
    coverage[biology["name"]] = {"low": min(average_hours), "high": max(average_hours), "text": hours_text,
                                 "all_day": np.mean(all_patients > 23.9) * 100, "never": np.mean(all_patients < 0.1) * 100}   # the range across the four rebuilds, for the text
    entry = {"reading": biology["name"], "threshold (ng/mL)": round(threshold),
             "400 QD fed, average patient (h)": hours_text,
             "400 QD fed, patients above all day (%)": np.mean(all_patients > 23.9) * 100,
             "400 QD fed, patients never above (%)": np.mean(all_patients < 0.1) * 100}   # a new table row for this reading
    for arm in ARMS:                                                          # the measured BID arms, for comparison
        hours = np.mean(patient_scale[:, None] * bid_day[arm][None, :] > threshold, axis=1) * 24   # hours per virtual patient
        entry[f"{arm} BID, patients above all day (%)"] = np.mean(hours > 23.9) * 100   # share of patients above the threshold all day
    rows.append(entry)                                                        # add the row
threshold_table = pd.DataFrame(rows)                                          # collect into a table
display(threshold_table.round(0))                                             # show the table

# %%
# ---- PLOT A3.4: hours above the threshold for the average patient, under each reading ------------------------------
plot_legend = ("one bar per reading of \"IC80\": the hours a day above that reading's threshold for the average "
               "patient on 400 mg once daily with food. Each bar spans the four reconstructions of the once-daily "
               "day (a sliver if they agree), with the numbers beside it. The answer swings from most of the day to "
               "none.")   # the legend, printed under the chart
# Chart type: horizontal range bars. Alternatives: one dot per reconstruction; a table.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT - 1))                   # one chart, flatter (three rows)
for position, (biology, colour) in enumerate(zip(BIOLOGY, biology_color)):    # one bar per reading
    span = coverage[biology["name"]]                                          # lowest and highest reconstruction
    ax.barh(position, max(span["high"] - span["low"], 0.15), left=span["low"], height=BAR_SIZE, color=colour)   # the range (a sliver if zero)
    ax.text(span["high"] + 0.5, position, f"{span['text']} h", color=INK, fontsize=NOTE_SIZE, va="center")   # the numbers
ax.set_yticks(np.arange(3))                                                   # three rows
ax.set_yticklabels([f"{b['name']}\n{b['threshold']:,.0f} ng/mL" for b in BIOLOGY])   # reading and threshold
ax.invert_yaxis()                                                             # first reading on top
ax.set_xlim(0, 28)                                                            # room for the labels
ax.set_xticks(np.arange(0, 25, 6))                                            # tick every 6 hours
ax.set_xlabel("Hours per day above the threshold (average patient, 400 mg QD with food)")   # x-axis title
ax.set_title("Target coverage depends on which IC80 is right")                # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); Relay's IC80 and "
               'IC50 lines (May 2026 update, slide 11); Varkaris et al., AACR 2023, slide 10 (inhibition measured '
               "with patients' plasma)")   # where the data come from, printed under the chart
show_plot("A3.4", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A3.5: share of patients covered all day, or never, under each reading -------------------------------------
plot_legend = ("for each reading of \"IC80\", two bars: the share of virtual patients on 400 mg once daily with food "
               "who are above the threshold all day (left) and the share who are never above it (right), with all "
               "four reconstructions pooled.")   # the legend, printed under the chart
# Chart type: grouped bars. Alternatives: stacked bars adding the "part of the day" group.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
positions = np.arange(3)                                                      # three readings
all_day = [coverage[b["name"]]["all_day"] for b in BIOLOGY]                   # % above all day
never = [coverage[b["name"]]["never"] for b in BIOLOGY]                       # % never above
ax.bar(positions - 0.2, all_day, width=0.36, color=PLUM, label="Above all day")   # left bar of each pair
ax.bar(positions + 0.2, never, width=0.36, color=GOLD, label="Never above")     # right bar of each pair
for position, a, b in zip(positions, all_day, never):                         # value labels
    ax.text(position - 0.2, a + 1.5, f"{a:.0f}%", ha="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
    ax.text(position + 0.2, b + 1.5, f"{b:.0f}%", ha="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xticks(positions)                                                      # one tick per reading
ax.set_xticklabels([f"{b['name']}\n{b['threshold']:,.0f} ng/mL" for b in BIOLOGY])   # reading and threshold
ax.set_ylim(0, 105)                                                           # y-axis range
ax.set_ylabel("Patients on 400 mg QD with food (%)")                          # y-axis title
ax.set_title("Patients covered all day, or never, under each IC80 reading")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper center")                                                 # which bar is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); Relay's IC80 and "
               'IC50 lines (May 2026 update, slide 11); Varkaris et al., AACR 2023, slide 10 (inhibition measured '
               "with patients' plasma)")   # where the data come from, printed under the chart
show_plot("A3.5", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **How firm is the third reading?** Section A1f showed that the absolute-80% level moves by thousands of ng/mL for a few
# points of maximum inhibition. The chart below repeats the coverage question for each maximum in `EMAX_TESTS`.

# %%
# ---- PLOT A3.6: hours above the absolute-80% level, for different maxima of the human curve --------------------------
plot_legend = ("one row per assumed maximum of the human inhibition curve: the range of hours a day above the "
               "absolute-80% level on 400 mg once daily with food, across the reconstructions. With the fitted "
               "maximum (about 89%) once daily never reaches an absolute 80%; a few points higher it does for part "
               "of the day; at 100% the third reading becomes the first.")   # the legend, printed under the chart
# Chart type: range bars (lowest to highest of the four reconstructions). Alternatives: one line per reconstruction.
rows = []                                                                     # start an empty list of table rows
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
test_maxima = sorted(EMAX_TESTS + [round(HUMAN_MAX, 1)])                      # the test values plus the fitted one, in order
for position, maximum in enumerate(test_maxima):                              # one bar per maximum
    level_needed = HUMAN_EC50 * 80 / (maximum - 80) if maximum > 80 else np.inf   # the absolute-80% level for this maximum
    hours = [np.mean(qd_day[(recon, "fed")] > level_needed) * 24 for recon in RECONS]   # average patient, each reconstruction
    colour = COLOR_HIGHLIGHT if maximum == round(HUMAN_MAX, 1) else PLUM      # highlight the fitted maximum
    ax.plot([min(hours), max(hours)], [position, position], color=colour, linewidth=LINE_WIDTH * 3, solid_capstyle="round")   # the range bar
    ax.text(max(hours) + 0.6, position, f"{min(hours):.0f} to {max(hours):.0f} h" if max(hours) >= 0.5 else "0 h", color=INK, fontsize=NOTE_SIZE, va="center")   # a label written on the chart
    rows.append({"maximum inhibition (%)": maximum, "absolute-80% level (ng/mL)": level_needed,   # add this row to the list
                 "hours above, average patient, lowest": min(hours), "highest": max(hours)})
ax.set_yticks(np.arange(len(test_maxima)))                                    # one row per maximum
ax.set_yticklabels([f"maximum {m:g}%" + (" (fitted)" if m == round(HUMAN_MAX, 1) else "") for m in test_maxima])   # row names
ax.set_xlim(0, 28)                                                            # room for the labels
ax.set_xticks(np.arange(0, 25, 4))                                            # ticks every 4 hours
ax.set_xlabel("Hours per day above the absolute-80% level (400 mg QD with food)")   # x-axis title
ax.set_title("Third reading: coverage depends on the assumed maximum")        # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); Relay's IC80 and "
               'IC50 lines (May 2026 update, slide 11); Varkaris et al., AACR 2023, slide 10 (inhibition measured '
               "with patients' plasma)")   # where the data come from, printed under the chart
show_plot("A3.6", plot_legend, plot_source)                                                              # draw the chart (and save a copy)
emax_coverage_table = pd.DataFrame(rows)                                      # the same numbers as a table
display(emax_coverage_table.round({"absolute-80% level (ng/mL)": 0, "hours above, average patient, lowest": 0, "highest": 0}))   # show the table

# %% [markdown]
# **Reading the result.** Whether 400 mg once daily "covers IC80" cannot be settled from public data: the answer runs
# from most of the day to none of it, depending on which threshold is right. What this does to the *response* forecast
# is tested in Section A4f.
#
# ### A3d. Varying the PK inputs together
#
# So far the four reconstructions were the only PK uncertainty. Several other inputs are uncertain too, and the reviewer
# asked for them to be varied **together**, with three kinds of error in the measured levels kept apart:
#
# * **Arm-specific sampling error.** Each arm's mean comes from 6 or 7 patients who differ by about 30%, so each mean is
#   uncertain by about 30% / sqrt(6), roughly 12%, independently for each arm.
# * **Shared error.** Anything that shifts every measured level the same way: reading the slide, the assay, or the
#   PK subgroup not being typical. 10% in the primary set; 25% in the stress set (the gap to breast-cancer patients).
# * **Once-daily conversion error.** "Half the twice-daily exposure" assumes exposure stays proportional to dose and
#   time. 10% primary, 20% stress, on top of the four curve shapes.
#
# Half-life and time of peak are varied too; they only matter for the two reconstructions that assume a shape (B1, B2).
#
# **Toy example: Monte Carlo.** If a trough is "average level times a ratio", and the average is 3,500 give or take 10%
# while the ratio is 0.8 give or take 0.05, what range does the trough have? Draw both inputs at random many times,
# multiply, and look at the spread of the results. That is all a Monte Carlo simulation is: repeat a calculation
# with inputs drawn from their plausible ranges.

# %% [markdown]
# **How the ranges here are made.** A PK "world" draws every uncertain PK input once, within the
# primary or the stress ranges listed below, and rebuilds the once-daily day from them. 600 worlds are run under each set
# of ranges (`N_PK_WORLDS`). A result is given as its middle value (median) or average over the worlds, and its 80% range
# is the middle 80% of the worlds.

# %%
# Toy example in code
toy_average = 3500 * np.exp(rng_toy.normal(0, 0.10, 5000))                    # 5,000 plausible averages (about 10% spread)
toy_ratio = rng_toy.normal(0.80, 0.05, 5000)                                  # 5,000 plausible trough-to-average ratios
toy_trough = toy_average * toy_ratio                                          # one trough per draw
print(f"Toy: trough {np.median(toy_trough):,.0f} ng/mL (80% range {np.percentile(toy_trough, 10):,.0f} to {np.percentile(toy_trough, 90):,.0f}); "   # show the toy's result
      f"chance it is above 3,000: {np.mean(toy_trough > 3000) * 100:.0f}%")

# ---- PLOT A3.7 (toy): the spread of the toy trough -----------------------------------------------------------------
plot_legend = ("a histogram of the toy trough level over 5,000 draws, each with every uncertain input "
               "drawn once. Each bar counts the draws that gave a trough in that range; the vertical line is the "
               "threshold in the toy question. The spread shows how input uncertainty becomes output uncertainty.")   # the legend, printed under the chart
# Chart type: histogram. Alternatives: a cumulative curve; a box plot.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.hist(toy_trough, bins=40, color=PLUM)                                      # the histogram
ax.axvline(3000, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the threshold in the toy question
ax.set_xlabel("Toy trough (ng/mL)")                                           # x-axis title
ax.set_ylabel("Number of draws")                                              # y-axis title
ax.set_title("Toy example: Monte Carlo turns uncertain inputs into a range of results")   # chart title
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A3.7", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- The real thing: 600 PK "worlds" under the primary ranges, and 600 under the stress ranges ------------------
rng_pk = np.random.default_rng(2610)                                          # its own random stream, so other sections are unaffected
arm_se = {arm: np.mean(pk_sd[arm] / pk_means[arm]) / np.sqrt(pk_patients[arm]) for arm in ARMS}   # sampling error of each arm mean
print("Sampling error of each arm's mean level:", {arm: f"{value * 100:.0f}%" for arm, value in arm_se.items()})   # show the result as a sentence

world_table = {}                                                              # "primary" / "stress" -> table of inputs and results
world_days = {}                                                               # "primary" / "stress" -> the curves of each world (reused in Section A4h)
for label, ranges in PK_RANGES.items():                                       # the two sets of ranges
    rows = []                                                                 # one row of numbers per world
    days = []                                                                 # the curves of each world
    for world in range(N_PK_WORLDS):                                          # one simulated world at a time
        recon = RECONS[world % 4]                                             # cycle through the four reconstructions equally
        cv = rng_pk.uniform(*ranges["cv"])                                    # spread between patients in this world
        food = rng_pk.uniform(*ranges["food"])                                # food effect
        half_life = rng_pk.uniform(*ranges["half_life"])                      # half-life (used by B1 and B2)
        tmax = rng_pk.uniform(*ranges["tmax"])                                # time of peak (used by B1)
        shared = np.exp(rng_pk.normal(0, ranges["shared_sd"]))                # one multiplier on every measured level
        qd_error = np.exp(rng_pk.normal(0, ranges["qd_sd"]))                  # extra multiplier on the once-daily level only
        arm_error = {arm: np.exp(rng_pk.normal(0, arm_se[arm])) for arm in ARMS}   # a separate multiplier for each arm's mean

        bid_world = {arm: bid_day[arm] * arm_error[arm] * shared for arm in ARMS}   # this world's twice-daily curves
        slope_w, intercept_w = np.polyfit(np.log(arm_doses), np.log([bid_world[arm].mean() for arm in ARMS]), 1)   # dose line in this world
        pooled_w = np.exp(intercept_w + slope_w * np.log(400))                # pooled 400 mg BID average in this world
        fed = build_qd_day(recon, bid_world[400], pooled_w, half_life, tmax) * qd_error   # this world's once-daily day with food
        scale = np.exp(np.sqrt(np.log(1 + cv ** 2)) * norm.ppf(quantiles))    # this world's virtual patients ...
        scale = scale / scale.mean()                                          # ... centred on an average of 1
        hours = np.mean(scale[:, None] * fed[None, :] > IC80, axis=1) * 24    # hours above IC80 for each virtual patient

        days.append({"bid": bid_world, "fed": fed, "fasted": fed / food, "scale": scale})   # keep the curves
        entry = {"reconstruction": recon, "CV": cv, "food effect": food, "half-life (h)": half_life, "time of peak (h)": tmax,
                 "shared error": shared, "QD conversion error": qd_error, "400 mg arm error": arm_error[400],
                 "QD fed average": fed.mean(), "QD fed trough": fed.min(),
                 "hours above IC80, average patient": np.mean(fed > IC80) * 24,
                 "hours above IC80, median patient": np.median(hours),
                 "% above all day": np.mean(hours > 23.9) * 100, "% never above": np.mean(hours < 0.1) * 100,
                 "fasted: % never above": np.mean(np.mean(scale[:, None] * (fed / food)[None, :] > IC80, axis=1) < 0.1 / 24) * 100}   # a new table row for this PK world
        for biology in BIOLOGY:                                               # the same questions under each of the three readings
            hours_reading = np.mean(scale[:, None] * fed[None, :] > biology["threshold"], axis=1) * 24   # hours above, each virtual patient
            entry[f"{biology['name']}: hours above, average patient"] = np.mean(fed > biology["threshold"]) * 24   # hours above the threshold for the average patient
            entry[f"{biology['name']}: % above all day"] = np.mean(hours_reading > 23.9) * 100   # share of patients above it all day
            entry[f"{biology['name']}: % never above"] = np.mean(hours_reading < 0.1) * 100   # share of patients never above it
        rows.append(entry)                                                    # add this world's row
    world_table[label] = pd.DataFrame(rows)                                   # collect this set's worlds into a table
    world_days[label] = days                                                   # keep this set of worlds' days

# ---- Summary: fixed PK (Section A2) against the two joint versions -------------------------------------------------
outputs = ["QD fed average", "QD fed trough", "hours above IC80, average patient", "hours above IC80, median patient",
           "% above all day", "% never above", "fasted: % never above"]      # the results to summarise
rows = []                                                                     # start an empty list of table rows
for output in outputs:                                                        # one row per result
    entry = {"400 mg QD": output}                                             # start the row
    for label in ["primary", "stress"]:                                       # the two sets
        values = world_table[label][output]                                   # this result in every world
        entry[f"{label}: median"] = np.median(values)                         # middle world
        entry[f"{label}: 80% range"] = f"{np.percentile(values, 10):,.0f} to {np.percentile(values, 90):,.0f}"   # 80% of worlds
    rows.append(entry)                                                        # add the row
joint_pk_table = pd.DataFrame(rows)                                           # collect into a table
display(joint_pk_table.round(0))                                              # show the table
for label in ["primary", "stress"]:                                           # one headline per set
    print(f"{label}: chance that the average patient's trough is above IC80 = {np.mean(world_table[label]['QD fed trough'] > IC80) * 100:.0f}%")   # show the result as a sentence

# ---- The same joint analysis under each of the three readings (reviewer's request) -------------------------------------
rows = []                                                                     # start an empty list of table rows
for biology in BIOLOGY:                                                       # one row per reading
    reading = biology["name"]                                                 # this reading's name (used in the column names)
    entry = {"reading": reading, "threshold (ng/mL)": round(biology["threshold"])}   # start the row
    for label in ["primary", "stress"]:                                       # the two sets of PK ranges
        table = world_table[label]                                            # this set's worlds
        hours = table[reading + ": hours above, average patient"]             # hours above this reading's threshold, per world
        entry[f"{label}: hours above, average patient"] = f"{np.median(hours):.0f} ({np.percentile(hours, 10):.0f}-{np.percentile(hours, 90):.0f})"   # median hours and their 80% range, as text
        entry[f"{label}: patients above all day (%)"] = round(np.median(table[reading + ": % above all day"]))   # median world
        entry[f"{label}: patients never above (%)"] = round(np.median(table[reading + ": % never above"]))   # median share never above
        entry[f"{label}: trough above threshold (% of worlds)"] = round(np.mean(table["QD fed trough"] > biology["threshold"]) * 100)   # share of worlds whose trough is above the threshold
    rows.append(entry)                                                        # add the row
reading_pk_table = pd.DataFrame(rows)                                         # collect into a table
display(reading_pk_table)                                                     # show it: median, with the 80% range in brackets

# %%
# ---- PLOT A3.8: hours above each reading's threshold when all PK inputs vary together ----------------------------------
plot_legend = ("for the average patient on 400 mg once daily with food, the hours a day above each reading's "
               "threshold when all PK inputs vary together: the dot is the median PK world and the line the middle "
               "80% of the 600 worlds, for the primary and the stress ranges. Under the first reading the answer "
               "runs from a few hours to all day; under the other two it is short or zero in most worlds.")   # the legend, printed under the chart
# Chart type: dots with range lines, primary and stress side by side. Alternatives: three histograms.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for position, biology in enumerate(BIOLOGY):                                  # one group per reading
    for label, colour, offset in [("primary", COLOR_PRIMARY, -0.13), ("stress", COLOR_STRESS, 0.13)]:   # two sets per group
        hours = world_table[label][biology["name"] + ": hours above, average patient"]   # hours above, per world
        ax.plot([np.percentile(hours, 10), np.percentile(hours, 90)], [position + offset] * 2, color=colour)   # 80% range
        ax.plot(np.median(hours), position + offset, MARKER, color=colour, label=f"{label.capitalize()} PK ranges" if position == 0 else None)   # draw a line or dots
ax.set_yticks(np.arange(3))                                                   # three rows
ax.set_yticklabels([f"{b['name']}\n{b['threshold']:,.0f} ng/mL" for b in BIOLOGY])   # row names with the threshold
ax.invert_yaxis()                                                             # first reading on top
ax.set_xlim(-0.5, 24.5)                                                       # a full day
ax.set_xticks(np.arange(0, 25, 4))                                            # ticks every 4 hours
ax.set_xlabel("Hours per day above the threshold (average patient, 400 mg QD with food)")   # x-axis title
ax.set_title("PK uncertainty under each IC80 reading")                        # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower right")                                                  # which colour is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); 600 PK worlds "
               "(Section A3d); Relay's IC80 and IC50 lines (May 2026 update, slide 11)")   # where the data come from, printed under the chart
show_plot("A3.8", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A3.9: the once-daily trough when all PK inputs vary together -----------------------------------------
plot_legend = ("histograms of the trough of the average patient on 400 mg once daily with food across the 600 PK "
               "worlds, for the primary ranges and the stress ranges. The vertical line is the base IC80 (2,980 "
               "ng/mL). The trough straddles IC80 in both sets.")   # the legend, printed under the chart
# Chart type: two outline histograms on one axis. Alternatives: filled histograms with transparency; box plots.
bins = np.linspace(1000, 6000, 41)                                            # common bin edges for both sets
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.hist(world_table["stress"]["QD fed trough"], bins=bins, histtype="step", linewidth=LINE_WIDTH, color=COLOR_STRESS, label="Stress ranges")   # a histogram: how many values fall in each bin
ax.hist(world_table["primary"]["QD fed trough"], bins=bins, histtype="step", linewidth=LINE_WIDTH, color=COLOR_PRIMARY, label="Primary ranges")   # a histogram: how many values fall in each bin
ax.axvline(IC80, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the base IC80
ax.text(IC80 + 60, ax.get_ylim()[1] * 0.93, "IC80", color=INK_SOFT, fontsize=NOTE_SIZE)   # name it
ax.set_xlabel("Trough of the average patient on 400 mg QD with food (ng/mL)") # x-axis title
ax.set_ylabel("Number of simulated worlds")                                   # y-axis title
ax.set_title("Once-daily trough with all PK inputs varied together")          # chart title
ax.legend(loc="upper right")                                                  # which outline is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); 600 PK worlds "
               "(Section A3d); Relay's IC80 and IC50 lines (May 2026 update, slide 11)")   # where the data come from, printed under the chart
show_plot("A3.9", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A3.10: hours above IC80 for the median patient, all PK inputs varied together -------------------------------
plot_legend = ("histograms of the hours a day above IC80 for the median patient on 400 mg once daily with food "
               "across the 600 PK worlds, for the primary and the stress ranges. The answer is spread over the whole "
               "day: many worlds give 24 hours, many give far fewer.")   # the legend, printed under the chart
# Chart type: two outline histograms. Alternatives: cumulative curves.
bins = np.linspace(0, 24, 25)                                                 # one bin per hour
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.hist(world_table["stress"]["hours above IC80, median patient"], bins=bins, histtype="step", linewidth=LINE_WIDTH, color=COLOR_STRESS, label="Stress ranges")   # a histogram: how many values fall in each bin
ax.hist(world_table["primary"]["hours above IC80, median patient"], bins=bins, histtype="step", linewidth=LINE_WIDTH, color=COLOR_PRIMARY, label="Primary ranges")   # a histogram: how many values fall in each bin
ax.set_xticks(np.arange(0, 25, 4))                                            # tick every 4 hours
ax.set_xlabel("Hours per day above IC80, median patient, 400 mg QD with food")   # x-axis title
ax.set_ylabel("Number of simulated worlds")                                   # y-axis title
ax.set_title("Hours above IC80 with all PK inputs varied together")           # chart title
ax.legend(loc="upper center")                                                 # which outline is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); 600 PK worlds "
               "(Section A3d); Relay's IC80 and IC50 lines (May 2026 update, slide 11)")   # where the data come from, printed under the chart
show_plot("A3.10", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A3.11: which PK input matters most? ------------------------------------------------------------------------
plot_legend = ("one bar per PK input: the worlds are split into the half with a high value of that input and the "
               "half with a low value, and the bar is the difference in the median patient's hours above IC80 "
               "between the two halves (primary ranges). The longest bars mark the inputs that matter most; the "
               "vertical line is zero.")   # the legend, printed under the chart
# Chart type: horizontal bars sorted by size (a "tornado" chart). Alternatives: scatter of result against each input.
primary = world_table["primary"]                                              # the primary worlds
result = primary["hours above IC80, median patient"]                          # the result we care about
impact = {}                                                                   # input -> difference between high and low halves
input_names = {"400 mg arm error": "Level of the 400 mg arm", "shared error": "Shared level error",
               "QD conversion error": "Once-daily conversion", "CV": "Spread between patients",
               "half-life (h)": "Half-life", "time of peak (h)": "Time of peak"}   # table column -> readable name
for column, name in input_names.items():                                      # the numeric inputs
    high_half = primary[column] > primary[column].median()                    # worlds where this input is above its median
    impact[name] = result[high_half].mean() - result[~high_half].mean()       # hours gained when the input is high
by_recon = result.groupby(primary["reconstruction"]).mean()                   # average result under each reconstruction
impact["Curve shape (best vs worst)"] = by_recon.max() - by_recon.min()        # how much the choice of curve shape moves the answer
impact_table = pd.Series(impact).sort_values(key=np.abs, ascending=False)     # biggest effect first
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.barh(np.arange(len(impact_table)), impact_table.values, height=BAR_SIZE, color=PLUM)   # the bars
for position, value in enumerate(impact_table.values):                        # value labels
    ax.text(value + (0.15 if value >= 0 else -0.15), position, f"{value:+.1f} h", color=INK, fontsize=NOTE_SIZE,   # a label written on the chart
            va="center", ha="left" if value >= 0 else "right")
ax.axvline(0, color=INK_SOFT, linewidth=THIN_LINE)                            # zero line
ax.set_yticks(np.arange(len(impact_table)))                                   # one row per input
ax.set_yticklabels(impact_table.index)                                        # input names
ax.invert_yaxis()                                                             # biggest on top
ax.set_xlim(impact_table.min() - 2.5, impact_table.max() + 2.5)               # room for the labels
ax.set_xlabel("Hours above IC80: high half minus low half")                   # x-axis title
ax.set_title("Which PK inputs move target coverage most")                     # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); 600 PK worlds "
               "(Section A3d); Relay's IC80 and IC50 lines (May 2026 update, slide 11)")   # where the data come from, printed under the chart
show_plot("A3.11", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.** With every PK input varied together, the average patient's once-daily trough is above the
# base IC80 in roughly three worlds in ten (primary) to four in ten (stress), and hours above IC80 can be anything from
# a few hours to the whole day. The overall level (the 400 mg arm's mean, the shared error, the conversion to once
# daily) matters more than the curve shape, the half-life or the time of peak.
# The firm statement is the narrow one: **on once-daily dosing with food, the level stays close to the 2026 IC80 line
# around the clock**; whether it is just above or just below cannot be told.
# %% [markdown]
# ### A3e. What "IC80" means: 80% of the maximum, about 71% in absolute terms
#
# A question raised about the earlier versions: is "IC80" the level that suppresses the pathway by 80%, or the level
# that gives 80% of the most the drug can do? **It is the second.** Three observations point the same way:
#
# 1. **Relay's two lines are exactly a factor of four apart** (IC80 2,980 and IC50 745 ng/mL). On a levelling-off
#    curve the level needed for a given share of the maximum is `EC50 x share / (1 - share)`: half the maximum needs
#    1 x EC50, 80% needs 4 x, 90% needs 9 x. A ratio of four is the signature of "80% of the maximum".
# 2. **The human curve tops out at about 89%** (88.8% fitted in Section A1f). 80% of that is 71%, and the fitted curve
#    reaches it at about 2,840 ng/mL, within 5% of Relay's line.
# 3. **A true 80% would need about 6,500 ng/mL**, more than twice Relay's line. That level is the curve's *IC90*.
#
# So at the IC80 line the pathway is about 71% suppressed, not 80%. "Time above IC80" is unaffected: the threshold
# is the same 2,980 ng/mL either way. What changes is how inhibition figures should be read. The base curve of
# Section A3a runs from 0 to 100% *of the maximum*; multiply by 0.89 for absolute inhibition.
#
# **Toy example.** EC50 = 1 and a maximum of 90%. Levels 1, 4 and 9 give 50%, 80% and 90% of the maximum, which is
# 45%, 72% and 81% in absolute terms.

# %%
# Toy example in code: the level needed for a share of the maximum is EC50 x share / (1 - share)
for share in [0.5, 0.8, 0.9]:                                                 # half, 80% and 90% of the maximum
    print(f"Toy: {share:.0%} of the maximum needs {share / (1 - share):.0f} x EC50; with a maximum of 90% that is {share * 90:.0f}% in absolute terms")   # show the toy's result

# ---- The same ladder for the real curve ---------------------------------------------------------------------------
rows = []                                                                     # start an empty list of table rows
for share in [0.5, 0.8, 0.9, 0.95]:                                           # shares of the maximum
    multiple = share / (1 - share)                                            # how many times EC50 that share needs
    rows.append({"share of the maximum (%)": share * 100, "level needed (x EC50)": multiple,
                 "level on the fitted human curve (ng/mL)": multiple * HUMAN_EC50,   # EC50 = 711 ng/mL (Section A1f)
                 "level from Relay's IC50 line (ng/mL)": multiple * IC50,            # IC50 line = 745 ng/mL
                 "absolute inhibition (%)": share * HUMAN_MAX})                      # the maximum is 88.8%
ic_ladder = pd.DataFrame(rows)                                                # collect into a table
display(ic_ladder.round({"level needed (x EC50)": 0, "level on the fitted human curve (ng/mL)": 0, "level from Relay's IC50 line (ng/mL)": 0,
                         "absolute inhibition (%)": 1}))                      # show it
inhibition_at_ic80 = emax_curve(IC80, HUMAN_MAX, HUMAN_EC50)                  # what the fitted human curve gives at Relay's IC80 line
print(f"Relay's lines: IC80 / IC50 = {IC80:,.0f} / {IC50:,.0f} = {IC80 / IC50:.2f}")   # show the result as a sentence
print(f"At the IC80 line ({IC80:,.0f} ng/mL) the fitted human curve gives {inhibition_at_ic80:.1f}% inhibition, "   # show the result as a sentence
      f"which is {inhibition_at_ic80 / HUMAN_MAX * 100:.0f}% of its maximum of {HUMAN_MAX:.1f}%")
print(f"80% of the maximum = {0.8 * HUMAN_MAX:.1f}% absolute; an absolute 80% = {80 / HUMAN_MAX * 100:.0f}% of the maximum, reached at {LEVEL_80_ABSOLUTE:,.0f} ng/mL")   # show the result as a sentence

# %%
# ---- PLOT A3.12: what the IC50 and IC80 lines mean on the human curve -------------------------------------------------
plot_legend = ("the fitted human inhibition curve on the absolute scale (Section A1f), with its maximum (horizontal "
               "line). Each dot is a level that Relay or this notebook uses (such as IC50 and IC80), dropped to the "
               "horizontal axis; its label gives the absolute inhibition there and the same number as a share of the "
               "maximum.")   # the legend, printed under the chart
# Chart type: one curve with labelled points. Alternatives: the table above; a log x-axis.
ic_axis = np.linspace(0, 9000, 400)                                           # drug levels from 0 to 9,000 ng/mL
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.4))                 # one chart
ax.plot(ic_axis, emax_curve(ic_axis, HUMAN_MAX, HUMAN_EC50), color=PLUM, label="Fitted human curve (Section A1f)")   # the curve
ax.axhline(HUMAN_MAX, color=GREY, linestyle=":", linewidth=THIN_LINE)         # the most the drug can do
ax.text(8900, HUMAN_MAX + 1.5, f"maximum {HUMAN_MAX:.1f}%", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name it
for level, name in [(IC50, "IC50 line"), (IC80, "IC80 line"), (LEVEL_80_ABSOLUTE, "Absolute 80%")]:   # the three levels to mark
    value = emax_curve(level, HUMAN_MAX, HUMAN_EC50)                          # inhibition at that level (%)
    ax.plot([level, level], [0, value], color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # drop a line to the x-axis
    ax.plot(level, value, MARKER, color=GOLD, markersize=MARKER_SIZE + 2)   # the point on the curve
    ax.text(level + 150, value - 4, f"{name}: {level:,.0f} ng/mL\n{value:.0f}% inhibition\n= {value / HUMAN_MAX * 100:.0f}% of the maximum",
            color=INK, fontsize=NOTE_SIZE, va="top")                          # what it means
ax.set_xlim(0, 9000)                                                          # x-axis range
ax.set_ylim(0, 100)                                                           # y-axis range
ax.set_xlabel("Drug level in plasma (ng/mL)")                                 # x-axis title
ax.set_ylabel("Pathway inhibition (%), absolute")                             # y-axis title
ax.set_title("IC80 is 80% of the maximum, not 80% inhibition")                # chart title
ax.legend(loc="lower right")                                                  # the curve
plot_source = ("Varkaris et al., AACR 2023, slide 10 (inhibition measured with patients' plasma); Relay's IC80 and "
               'IC50 lines (May 2026 update, slide 11)')   # where the data come from, printed under the chart
show_plot("A3.12", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# ### A3f. Steady state: the disclosed fed doses and 400 mg once daily on the same footing
#
# **Steady state** is reached when each day's blood-level curve repeats the previous day's (toy example in 2a).
# The ReInspire profiles were taken on day 15 of twice-daily dosing with food, well past that point, so they are
# steady-state measurements. 400 mg once daily has not been measured in patients; its steady state is projected
# from the twice-daily data (the four reconstructions of 2d).
#
# **Step 1: how long does steady state take?** The chart below simulates the first 14 days from the first dose. It
# uses the healthy volunteers' single-dose shape (half-life about 24 hours), scaled to the level seen in ReInspire
# patients with food, and adds the doses up one by one, as in 2a.
#
# **Step 2: the steady-state day for every regimen**, measured or projected, with the same yardsticks for each:
# average level, exposure over 24 hours (AUC, which is the average level x 24), trough, peak and hours above IC80.
#
# **Dose intensity.** Patients in the 400 mg twice-daily arm took a median of 77% of their dose (ISSVA 2026). That arm
# is shown both at its full dose and as delivered. The 100 and 300 mg arms took a median of 100% and 99% (investor deck
# of 19 May 2026, slide 16), so they are shown as measured. The once-daily dose is assumed to be taken in full
# (settings `DOSE_TAKEN` and `DOSE_TAKEN_QD` in Section A0).
#
# **Two rows that are easy to confuse.** "400 mg BID fed, as delivered" and "400 mg QD fed" both say 400 mg, but 400 mg
# is the size of one dose: the first is two doses a day (measured), the second one dose a day (projected).
# Section A3h builds both rows number by number.

# %%
# ---- Step 1: build-up from the first dose (model) -------------------------------------------------------------------
level_per_mg = pooled_average_400 / 400 / steady_state_day(hv_curve, 2).mean()   # scales the volunteers' curve so 400 mg BID with food averages the ReInspire level
build_up_list = [("100 mg BID", 100, 2, COLOR_ARM[100]), ("300 mg BID", 300, 2, COLOR_ARM[300]), ("400 mg BID", 400, 2, COLOR_ARM[400]),
                 ("400 mg QD", 400, 1, COLOR_QD_FED)]                         # (name, mg per dose, doses per day, colour)
build_up = {}                                                                 # regimen -> level over the first 14 days
rows = []                                                                     # start an empty list of table rows
for name, dose, doses_per_day, colour in build_up_list:                       # one regimen at a time
    levels = np.zeros(BUILD_UP_DAYS * STEPS_PER_DAY)                          # 14 days on the 3-minute grid, starting with no drug
    for dose_start in range(0, len(levels), STEPS_PER_DAY // doses_per_day):  # one dose every 12 or 24 hours
        levels[dose_start:] += dose * level_per_mg * hv_curve[:len(levels) - dose_start]   # add this dose's curve from then on
    build_up[name] = levels                                                   # keep for the chart
    daily_average = levels.reshape(BUILD_UP_DAYS, STEPS_PER_DAY).mean(axis=1) # average level on each of the 14 days
    steady = dose * level_per_mg * steady_state_day(hv_curve, doses_per_day).mean()   # the average once steady state is reached
    rows.append({"regimen (with food)": name, "day 1 average (ng/mL)": daily_average[0], "steady-state average (ng/mL)": steady,   # add this row to the list
                 "build-up (steady state / day 1)": steady / daily_average[0],
                 "first day within 10% of steady state": int(np.argmax(daily_average >= 0.9 * steady)) + 1})
build_up_table = pd.DataFrame(rows)                                           # collect into a table
display(build_up_table.round({"day 1 average (ng/mL)": 0, "steady-state average (ng/mL)": 0, "build-up (steady state / day 1)": 1}))   # show it

# %%
# ---- PLOT A3.13: build-up to steady state, twice-daily arms and 400 mg once daily ------------------------------------
plot_legend = ("the modelled blood level from the first dose (horizontal axis: days) for each twice-daily arm and "
               "for 400 mg once daily, against the IC80 line. Every regimen settles within about a week; once-daily "
               "dosing swings more through the day than twice-daily dosing does.")   # the legend, printed under the chart
# Chart type: lines over time. Alternatives: daily averages only; a log y-axis.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.4))                 # one chart
for name, dose, doses_per_day, colour in build_up_list:                       # one line per regimen
    ax.plot(np.arange(len(build_up[name])) * DT / 24, build_up[name], color=colour, label=name)   # level against time in days
ax.axhline(IC80, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label=f"IC80 ({IC80:,.0f} ng/mL)")   # the IC80 line
ax.set_xticks(np.arange(0, BUILD_UP_DAYS + 1, 2))                             # a tick every two days
ax.set_xlim(0, BUILD_UP_DAYS)                                                 # the simulated period
ax.set_ylim(0, 10000)                                                         # room above the top line for the legend
ax.set_xlabel("Days since the first dose")                                    # x-axis title
ax.set_ylabel("Plasma concentration (ng/mL)")                                 # y-axis title
ax.set_title("Build-up to steady state with food (model)")                    # chart title
ax.legend(loc="upper center", ncol=3, fontsize=NOTE_SIZE)                     # which line is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); build-up from "
               'the half-life of Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy '
               'volunteers)')   # where the data come from, printed under the chart
show_plot("A3.13", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- Step 2: the steady-state day of every regimen, with the same yardsticks ----------------------------------------


def summarise_day(day, threshold):                                             # a small function, used below (what it does is in the next line)
    """Exposure yardsticks for one 24-hour steady-state profile (ng/mL on the 3-minute grid) and one threshold."""
    everyone = patient_scale[:, None] * day[None, :]                          # each of the 200 virtual patients' own day (Section A3b)
    hours = np.mean(everyone > threshold, axis=1) * 24                        # hours above the threshold, per virtual patient
    return {"average level (ng/mL)": day.mean(),                              # the time-averaged level
            "AUC over 24 h (ng.h/mL)": day.mean() * 24,                       # exposure over a day = average level x 24 hours
            "trough (ng/mL)": day.min(), "peak (ng/mL)": day.max(),           # lowest and highest level of the day
            "hours above, average patient": np.mean(day > threshold) * 24,    # for a patient with exactly average exposure
            "hours above, all patients": hours.mean(),                        # averaged over the 200 virtual patients
            "patients above all day (%)": np.mean(hours > 23.9) * 100,        # effectively 24 hours
            "patients never above (%)": np.mean(hours < 0.1) * 100}           # effectively 0 hours


regimen_list = [    # (name, mg per day at the nominal dose, share of the dose taken, 24-hour profile as taken, colour, where the profile comes from)
    ("100 mg BID fed", 200, DOSE_TAKEN[100], bid_day[100] * DOSE_TAKEN[100], COLOR_ARM[100], "measured, day 15"),
    ("300 mg BID fed", 600, DOSE_TAKEN[300], bid_day[300] * DOSE_TAKEN[300], COLOR_ARM[300], "measured, day 15"),
    ("400 mg BID fed, as delivered", 800, DOSE_TAKEN[400], bid_day[400] * DOSE_TAKEN[400], COLOR_ARM[400], "measured x share of dose taken"),
    ("400 mg BID fed, full dose", 800, 1.0, bid_day[400], COLOR_ARM[400], "measured, day 15"),
    ("400 mg QD fed", 400, DOSE_TAKEN_QD, qd_day[(MAIN_RECON, "fed")] * DOSE_TAKEN_QD, COLOR_QD_FED, "projected (2d)"),
    ("400 mg QD fasted", 400, DOSE_TAKEN_QD, qd_day[(MAIN_RECON, "fasted")] * DOSE_TAKEN_QD, COLOR_QD_FASTED, "projected (2d)"),
]
disclosed = [name for name, _, _, _, _, _ in regimen_list[:4]]                # the four disclosed twice-daily options to compare against
regimen_summary = {}                                                          # regimen -> its yardsticks
rows = []                                                                     # start an empty list of table rows
for name, mg_per_day, taken, day, colour, basis in regimen_list:              # one regimen at a time
    regimen_summary[name] = summarise_day(day, IC80)                          # yardsticks against the base IC80
    row = {"regimen": name, "profile": basis, "mg per day, nominal": mg_per_day, "share of dose taken": taken, "mg per day, delivered": mg_per_day * taken}   # a new table row for this regimen
    row.update(regimen_summary[name])                                         # add the yardsticks to the row
    rows.append(row)                                                          # add the row to the table
steady_table = pd.DataFrame(rows)                                             # collect into a table
display(steady_table.round({"mg per day, delivered": 0, "average level (ng/mL)": 0, "AUC over 24 h (ng.h/mL)": 0, "trough (ng/mL)": 0, "peak (ng/mL)": 0,   # show the table
                            "hours above, average patient": 1, "hours above, all patients": 1, "patients above all day (%)": 0, "patients never above (%)": 0}))

# The once-daily projection under each of the four reconstructions (the main one is AB)
rows = []                                                                     # start an empty list of table rows
qd_summary = {}                                                               # (reconstruction, food) -> yardsticks
for food in ["fed", "fasted"]:                                                # with food, then fasted
    for recon in RECONS:                                                      # the four reconstructions of 2d
        qd_summary[(recon, food)] = summarise_day(qd_day[(recon, food)] * DOSE_TAKEN_QD, IC80)   # its yardsticks
        row = {"400 mg QD": food, "reconstruction": recon}                    # start the row
        row.update(qd_summary[(recon, food)])                                 # add the yardsticks
        rows.append(row)                                                      # add the row to the table
qd_recon_table = pd.DataFrame(rows)                                           # collect into a table
display(qd_recon_table.round({"average level (ng/mL)": 0, "AUC over 24 h (ng.h/mL)": 0, "trough (ng/mL)": 0, "peak (ng/mL)": 0, "hours above, average patient": 1,   # show the table
                              "hours above, all patients": 1, "patients above all day (%)": 0, "patients never above (%)": 0}))
qd_fed_averages = [qd_summary[(recon, "fed")]["average level (ng/mL)"] for recon in RECONS]   # the four fed averages
qd_fed_hours = [qd_summary[(recon, "fed")]["hours above, all patients"] for recon in RECONS]  # the four fed hours above IC80
onc_fed_average = onc_table.loc[onc_table["food"] == "fed", "average (ng/mL)"].iloc[0]        # 400 mg BID with food in breast cancer (ESMO 2026, 13 patients)

# %%
# ---- PLOT A3.14: one steady-state day for every regimen -----------------------------------------------------------------
plot_legend = ("one steady-state day (vertical axis: ng/mL) for a patient with average exposure on every regimen. "
               "Plum lines are the measured twice-daily days (day 15); the teal band spans the four once-daily "
               "reconstructions with food, and the teal line is the main one. The dashed line is Relay's IC80.")   # the legend, printed under the chart
# Chart type: lines with a band. Alternatives: a log y-axis; separate charts per regimen.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.6))                 # one chart
for name, mg_per_day, taken, day, colour, basis in regimen_list:              # one line per regimen
    if "fasted" in name and not SHOW_FASTED:                                # the fasted projection only if SHOW_FASTED is on (Section 0b)
        continue                                                               # skip to the next one
    style = "--" if name.endswith("as delivered") else "-"                    # dashed for the 400 mg arm at 77% of its dose
    ax.plot(t_day, day, color=colour, linestyle=style, label=name)            # the day
qd_fed_stack = np.array([qd_day[(recon, "fed")] * DOSE_TAKEN_QD for recon in RECONS])   # the four once-daily days with food
ax.fill_between(t_day, qd_fed_stack.min(axis=0), qd_fed_stack.max(axis=0), color=COLOR_QD_FED, alpha=BAND_ALPHA)   # their range
ax.axhline(IC80, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label=f"IC80 ({IC80:,.0f} ng/mL)")   # the IC80 line
ax.set_xlim(0, 24)                                                            # one day
ax.set_ylim(0, 11000)                                                         # room above the top line for the legend
ax.set_xticks(np.arange(0, 25, 4))                                            # a tick every 4 hours
ax.set_xlabel("Hours after the morning dose (steady state)")                  # x-axis title
ax.set_ylabel("Plasma concentration (ng/mL)")                                 # y-axis title
ax.set_title("One day at steady state: disclosed fed doses and 400 mg once daily")   # chart title
ax.legend(loc="upper center", ncol=4, fontsize=NOTE_SIZE)                     # which line is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); build-up from "
               'the half-life of Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy '
               'volunteers)')   # where the data come from, printed under the chart
show_plot("A3.14", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A3.15: average level (and AUC) of every regimen ---------------------------------------------------------------
plot_legend = ('the time-averaged level at steady state. The label also gives the exposure over 24 hours (AUC). The '
               'thin black line on the once-daily fed bar spans the four reconstructions. The grey bar is the only '
               'other fed cohort Relay has shown (breast cancer).')   # the legend, printed under the chart
# Chart type: horizontal bars. Alternatives: dots; a log axis.
shown_regimens = [r for r in regimen_list if SHOW_FASTED or "fasted" not in r[0]]   # regimens drawn (Section 0b, SHOW_FASTED)
bar_names = [name for name, _, _, _, _, _ in shown_regimens] + ["400 mg BID fed, breast cancer"]   # row names (the last is ESMO 2026, 13 patients)
bar_values = [regimen_summary[name]["average level (ng/mL)"] for name, _, _, _, _, _ in shown_regimens] + [onc_fed_average]   # bar lengths
bar_colors = [colour for _, _, _, _, colour, _ in shown_regimens] + [GREY]      # bar colours
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.4))                 # one chart
ax.barh(np.arange(len(bar_names)), bar_values, height=BAR_SIZE, color=bar_colors)   # the bars
qd_row = bar_names.index("400 mg QD fed")                                     # the row of the once-daily fed projection
ax.plot([min(qd_fed_averages), max(qd_fed_averages)], [qd_row, qd_row], color=INK, linewidth=LINE_WIDTH)   # range across reconstructions
for position, value in enumerate(bar_values):                                 # value labels
    ax.text(value + 120, position, f"{value:,.0f} ng/mL (AUC {value * 24 / 1000:,.0f} thousand)", color=INK, fontsize=NOTE_SIZE, va="center")   # a label written on the chart
ax.axvline(regimen_summary["400 mg QD fed"]["average level (ng/mL)"], color=COLOR_QD_FED, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # once-daily level
ax.set_yticks(np.arange(len(bar_names)))                                      # one tick per row
ax.set_yticklabels(bar_names)                                                 # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_xlim(0, 14500)                                                         # room for the labels
ax.set_xticks(np.arange(0, 8001, 2000))                                       # ticks stop where the bars do
ax.set_xlabel("Average level at steady state (ng/mL); AUC over 24 h in ng.h/mL")   # x-axis title
ax.set_title("Exposure at steady state, every regimen")                       # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); build-up from "
               'the half-life of Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy '
               'volunteers)')   # where the data come from, printed under the chart
show_plot("A3.15", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A3.16: hours a day above IC80 for every regimen ---------------------------------------------------------------
plot_legend = ("one bar per regimen: the hours a day above IC80 (2,980 ng/mL), averaged over the 200 virtual "
               "patients; the label adds the hours for a patient with exactly average exposure. The thin black line "
               "on the once-daily (fed) bar spans the four reconstructions.")   # the legend, printed under the chart
# Chart type: horizontal bars. Alternatives: share of patients above all day; the cumulative curves of Plot A3.3.
hour_names = [name for name, _, _, _, _, _ in regimen_list]                   # row names
hour_values = [regimen_summary[name]["hours above, all patients"] for name in hour_names]   # bar lengths
shown = [k for k, name in enumerate(hour_names) if SHOW_FASTED or "fasted" not in name]   # rows drawn (Section 0b, SHOW_FASTED)
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.2))                 # one chart
ax.barh(np.arange(len(shown)), [hour_values[k] for k in shown], height=BAR_SIZE, color=[regimen_list[k][4] for k in shown])   # the bars
qd_row = [hour_names[k] for k in shown].index("400 mg QD fed")              # the row of the once-daily fed projection
ax.plot([min(qd_fed_hours), max(qd_fed_hours)], [qd_row, qd_row], color=INK, linewidth=LINE_WIDTH)   # range across reconstructions
for position, name in enumerate([hour_names[k] for k in shown]):              # value labels
    ax.text(max(hour_values[hour_names.index(name)], max(qd_fed_hours) if name == "400 mg QD fed" else 0) + 0.4, position,   # a label written on the chart
            f"{hour_values[hour_names.index(name)]:.1f} h (average patient: {regimen_summary[name]['hours above, average patient']:.0f} h)",
            color=INK, fontsize=NOTE_SIZE, va="center")
ax.set_yticks(np.arange(len(shown)))                                          # one tick per row
ax.set_yticklabels([hour_names[k] for k in shown])                                                # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_xlim(0, 36)                                                            # 24 hours plus room for the labels
ax.set_xticks(np.arange(0, 25, 4))                                            # ticks stop at 24 hours
ax.set_xlabel(f"Hours a day above IC80 ({IC80:,.0f} ng/mL), averaged over patients")   # x-axis title
ax.set_title("Time above IC80 at steady state")                               # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); build-up from "
               'the half-life of Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy '
               'volunteers)')   # where the data come from, printed under the chart
show_plot("A3.16", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.**
#
# * *Steady state comes quickly.* On the model every regimen is within 10% of its steady-state average by day 4. The
#   day-15 profiles are therefore steady-state measurements, and a week-12 scan reflects steady-state exposure almost
#   throughout. From day 1 the daily average builds up about 3.4-fold on twice-daily dosing and 2.6-fold on once-daily.
# * *Dose intensity.* 400 mg once daily is 400 mg a day. The disclosed arms are 200 mg a day (100 mg BID), 600 mg a
#   day (300 mg BID) and 800 mg a day (400 mg BID), of which a median of 616 mg was actually taken.
# * *Exposure.* 400 mg once daily with food is projected to average 3,360 to 3,590 ng/mL, an AUC over 24 hours of
#   81,000 to 86,000 ng.h/mL. The disclosed fed doses average 1,738 (100 mg BID), 4,663 (300 mg BID) and 7,181 ng/mL
#   (400 mg BID at full dose; 5,530 as delivered).
# * *Time above IC80, averaged over patients.* 0.6 hours a day on 100 mg BID, 21.9 on 300 mg BID and 24 on 400 mg BID,
#   against 14 to 16 hours on 400 mg once daily with food and 4 to 5 hours fasted.
# * *Swing through the day.* Once-daily dosing peaks at 1.4 to 1.8 times its trough; twice-daily dosing at 1.15 to
#   1.25 times. The once-daily trough (2,400 to 2,930 ng/mL) sits at or just under the IC80 line.
#
# ### A3g. Which disclosed dose is 400 mg once daily most like?
#
# Two yardsticks, as asked: **exposure** (average level, or equivalently AUC over 24 hours) and **time above IC80**.
#
# **Toy example: "closest" on a ratio scale.** Two disclosed doses give levels of 100 and 400; a new dose gives 200.
# By subtraction it is nearer 100 (100 away, against 200). But drug levels act in proportions: 200 is double 100 and
# half of 400, so it is equally far from both. Exposure is therefore compared as a ratio. Hours above IC80 run from
# 0 to 24 and are compared by simple difference.
#
# **Toy example: the equivalent dose.** If 100 mg gives a level of 10 and 300 mg gives 30, a regimen that gives 20 is
# "worth" 200 mg. Reading a dose off the dose-level line turns "somewhere between two arms" into a number.
#
# For exposure the line is the dose line of 2b (average level against twice-daily dose with food). For time above IC80,
# a twice-daily profile is built at every dose from 50 to 500 mg (the average shape of the three measured profiles, at
# the level the line gives) and its hours above IC80 are worked out for the 200 virtual patients.

# %% [markdown]
# **How the ranges here are made.** The ranges
# come from the 600 PK worlds of Section A3d: each world gives its own dose line and its own once-daily day, and the 80%
# range is the middle 80% of the worlds.

# %%
# Toy examples in code
print(f"Toy: 200 against 100 and 400. Differences: {200 - 100} and {400 - 200}. Ratios: {200 / 100:.1f} x and {400 / 200:.1f} x")
toy_equivalent = np.interp(20, [10, 30], [100, 300])                          # read the dose for a level of 20 off the line
print(f"Toy: 100 mg gives 10 and 300 mg gives 30; a level of 20 is worth {toy_equivalent:.0f} mg")   # show the toy's result

# ---- PLOT A3.17 (toy): reading an equivalent dose off a line -------------------------------------------------------------
plot_legend = ("reading an equivalent dose off a dose line. The line runs through two doses and their "
               "levels; go across from the new regimen's level (20) to the line, then down to the dose axis (200 "
               "mg). The same reading, on the real dose line, gives once daily's equivalent twice-daily dose.")   # the legend, printed under the chart
# Chart type: line with two guide lines. Alternatives: none needed.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot([100, 300], [10, 30], color=PLUM, label="Dose line")                  # the line through the two doses
ax.plot([100, 300], [10, 30], MARKER, color=PLUM, markersize=MARKER_SIZE + 2) # the two doses themselves
ax.plot([50, toy_equivalent], [20, 20], color=GOLD, linestyle=REFERENCE_STYLE)   # across from the new level ...
ax.plot([toy_equivalent, toy_equivalent], [0, 20], color=GOLD, linestyle=REFERENCE_STYLE, label="New regimen: level 20 = 200 mg")   # ... and down
ax.set_xlim(50, 350)                                                          # x-axis range
ax.set_ylim(0, 35)                                                            # y-axis range
ax.set_xlabel("Dose (mg)")                                                    # x-axis title
ax.set_ylabel("Level")                                                        # y-axis title
ax.set_title("Toy example: the equivalent dose")                              # chart title
ax.legend(loc="upper left")                                                   # which line is which
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A3.17", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- Every twice-daily dose from 50 to 500 mg: its average level and its hours above IC80 ----------------------------
dose_slope, dose_intercept = np.polyfit(np.log(arm_doses), np.log(arm_averages), 1)   # the fed dose line of 2b (fitted again so this section stands alone)
line_average = np.exp(dose_intercept + dose_slope * np.log(EQUIVALENT_DOSES)) # average level at each dose from 50 to 500 mg BID
bid_shape = np.mean([bid_day[arm] / bid_day[arm].mean() for arm in ARMS], axis=0)   # average shape of the three measured days (its own average is 1)
line_hours = np.array([summarise_day(level * bid_shape, IC80)["hours above, all patients"] for level in line_average])   # hours above IC80 at each dose

# ---- The comparison: each once-daily projection against the four disclosed options -------------------------------------
targets = [(f"400 mg QD fed, {recon.split(':')[0]}", qd_day[(recon, "fed")] * DOSE_TAKEN_QD) for recon in RECONS]   # with food, four reconstructions
targets.append(("400 mg QD fasted, AB", qd_day[(MAIN_RECON, "fasted")] * DOSE_TAKEN_QD))                           # fasted, main reconstruction
rows = []                                                                     # start an empty list of table rows
for name, day in targets:                                                     # one once-daily projection at a time
    summary = summarise_day(day, IC80)                                        # its yardsticks
    ratios = [summary["average level (ng/mL)"] / regimen_summary[option]["average level (ng/mL)"] for option in disclosed]   # exposure as a multiple of each option
    gaps = [summary["hours above, all patients"] - regimen_summary[option]["hours above, all patients"] for option in disclosed]   # hours more (+) or fewer (-)
    by_exposure = int(np.argmin(np.abs(np.log(ratios))))                      # the option with the ratio closest to 1
    by_hours = int(np.argmin(np.abs(gaps)))                                   # the option with the smallest difference in hours
    rows.append({"once-daily projection": name, "average level (ng/mL)": summary["average level (ng/mL)"],   # add this row to the list
                 "AUC over 24 h (ng.h/mL)": summary["AUC over 24 h (ng.h/mL)"],
                 "closest by exposure": disclosed[by_exposure], "exposure relative to it": ratios[by_exposure],
                 "equivalent BID dose by exposure (mg)": np.interp(summary["average level (ng/mL)"], line_average, EQUIVALENT_DOSES),
                 "hours above IC80": summary["hours above, all patients"],
                 "closest by hours above IC80": disclosed[by_hours], "hours relative to it": gaps[by_hours],
                 "equivalent BID dose by hours (mg)": np.interp(summary["hours above, all patients"], line_hours, EQUIVALENT_DOSES)})
nearest_table = pd.DataFrame(rows)                                            # collect into a table
display(nearest_table.round({"average level (ng/mL)": 0, "AUC over 24 h (ng.h/mL)": 0, "exposure relative to it": 2, "equivalent BID dose by exposure (mg)": 0,
                             "hours above IC80": 1, "hours relative to it": 1, "equivalent BID dose by hours (mg)": 0}))   # show it

# %%
# ---- PLOT A3.18: exposure and time above IC80 on one map ----------------------------------------------------------------
plot_legend = ('every regimen placed by its average level (across) and its hours above IC80 (up). The grey line is '
               'where a twice-daily dose of any size would fall, with the dose marked every 100 mg. 400 mg once '
               'daily with food (teal: four reconstructions) lies on that line, a little under 300 mg BID.')   # the legend, printed under the chart
# Chart type: scatter with a guide curve. Alternatives: the two bar charts above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.6))                 # one chart
ax.plot(line_average, line_hours, color=GREY, label="Any twice-daily dose with food (50 to 500 mg)")   # the guide curve
for dose in [100, 200, 300, 400, 500]:                                        # mark the curve every 100 mg
    at = int(np.argmin(np.abs(EQUIVALENT_DOSES - dose)))                      # position of that dose on the curve
    ax.plot(line_average[at], line_hours[at], "|", color=GREY, markeredgecolor=GREY, markeredgewidth=1.5, markersize=10)   # a tick on the curve
    ax.text(line_average[at], line_hours[at] - 1.6, f"{dose}", color=INK_SOFT, fontsize=NOTE_SIZE, ha="center")   # its dose
for name, mg_per_day, taken, day, colour, basis in regimen_list[:4]:          # the four disclosed options
    ax.plot(regimen_summary[name]["average level (ng/mL)"], regimen_summary[name]["hours above, all patients"], MARKER, color=colour,
            markersize=MARKER_SIZE + 3, markerfacecolor="white" if name.endswith("as delivered") else colour, markeredgecolor=colour,
            label=name)                                                       # hollow for the 400 mg arm as delivered
ax.plot(qd_fed_averages, qd_fed_hours, "D", color=COLOR_QD_FED, markersize=MARKER_SIZE + 1, label="400 mg QD fed (four reconstructions)")   # once daily, fed
if SHOW_FASTED:                                                               # fasted only if switched on (Section 0b)
    ax.plot(regimen_summary["400 mg QD fasted"]["average level (ng/mL)"], regimen_summary["400 mg QD fasted"]["hours above, all patients"], "D",
            color=COLOR_QD_FASTED, markersize=MARKER_SIZE + 1, label="400 mg QD fasted")   # once daily, fasted
ax.set_xscale("log")                                                          # exposure compared in proportions
ax.set_xticks([1000, 2000, 3000, 5000, 8000])                                 # readable ticks
ax.set_xticklabels(["1,000", "2,000", "3,000", "5,000", "8,000"])             # as plain numbers
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on the small in-between ticks
ax.set_ylim(-3, 26)                                                           # 0 to 24 hours with a little room
ax.set_yticks(np.arange(0, 25, 4))                                            # a tick every 4 hours
ax.set_xlabel("Average level at steady state (ng/mL, log scale)")             # x-axis title
ax.set_ylabel("Hours a day above IC80, averaged over patients")               # y-axis title
ax.set_title("Exposure and time above IC80: where 400 mg once daily sits")    # chart title
ax.legend(loc="lower right", fontsize=NOTE_SIZE)                              # which mark is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); 600 PK worlds "
               '(Section A3d)')   # where the data come from, printed under the chart
show_plot("A3.18", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A3.19: the equivalent twice-daily dose ---------------------------------------------------------------------
plot_legend = ("for each once-daily projection, the twice-daily dose with food (horizontal axis, mg per dose) that "
               "would match it: by exposure (circle) and by hours above IC80 (diamond). The dashed vertical lines "
               "mark the doses Relay has disclosed (100, 300 and 400 mg).")   # the legend, printed under the chart
# Chart type: dots on a dose axis. Alternatives: the table above.
shown_table = nearest_table if SHOW_FASTED else nearest_table[~nearest_table["once-daily projection"].str.contains("fasted")]   # (Section 0b)
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for arm in ARMS:                                                              # the three disclosed doses
    ax.axvline(arm, color=COLOR_ARM[arm], linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # a guide line at each
    ax.text(arm, -0.75, f"{arm} mg BID", color=INK_SOFT, fontsize=NOTE_SIZE, ha="center")   # name it above the rows
for position, (_, row) in enumerate(shown_table.iterrows()):                # one row per once-daily projection
    colour = COLOR_QD_FASTED if "fasted" in row["once-daily projection"] else COLOR_QD_FED   # colour by food state
    ax.plot(row["equivalent BID dose by exposure (mg)"], position - 0.12, MARKER, color=colour, markersize=MARKER_SIZE + 2,
            label="Matched on exposure (AUC)" if position == 0 else None)     # by exposure
    ax.plot(row["equivalent BID dose by hours (mg)"], position + 0.12, "D", color=colour, markersize=MARKER_SIZE + 1,
            label="Matched on hours above IC80" if position == 0 else None)   # by hours above IC80
ax.set_yticks(np.arange(len(shown_table)))                                  # one tick per row
ax.set_yticklabels(shown_table["once-daily projection"])                    # row names
ax.set_ylim(len(shown_table) - 0.4, -1.1)                                   # first row on top, room for the dose names
ax.set_xlim(50, 450)                                                          # the dose axis
ax.set_xlabel("Equivalent twice-daily dose with food (mg per dose)")          # x-axis title
ax.set_title("400 mg once daily expressed as a twice-daily dose")             # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower right")                                                  # which marker is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); 600 PK worlds "
               '(Section A3d)')   # where the data come from, printed under the chart
show_plot("A3.19", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- Does the answer hold when the PK inputs are varied together? (the 600 + 600 worlds of 3d) -----------------------
rows = []                                                                     # one row per world
for label in ["primary", "stress"]:                                           # the two sets of ranges
    for world in world_days[label]:                                           # one world at a time
        scale_w = world["scale"]                                              # this world's 200 virtual patients
        qd_w = world["fed"] * DOSE_TAKEN_QD                                   # this world's once-daily day with food
        option_days = [world["bid"][100] * DOSE_TAKEN[100], world["bid"][300] * DOSE_TAKEN[300],
                       world["bid"][400] * DOSE_TAKEN[400], world["bid"][400]]   # the four disclosed options, in the order of 'disclosed'
        qd_hours_w = np.mean(scale_w[:, None] * qd_w[None, :] > IC80) * 24    # once daily: hours above IC80, averaged over patients
        log_distance = [abs(np.log(qd_w.mean() / option.mean())) for option in option_days]   # distance in exposure (ratio scale)
        hour_distance = [abs(qd_hours_w - np.mean(scale_w[:, None] * option[None, :] > IC80) * 24) for option in option_days]   # distance in hours
        world_slope, world_intercept = np.polyfit(np.log(arm_doses), np.log([world["bid"][arm].mean() for arm in ARMS]), 1)   # this world's dose line
        rows.append({"ranges": label, "closest by exposure": disclosed[int(np.argmin(log_distance))],   # add this row to the list
                     "closest by hours above IC80": disclosed[int(np.argmin(hour_distance))],
                     "exposure relative to 300 mg BID": qd_w.mean() / option_days[1].mean(),
                     "equivalent BID dose by exposure (mg)": np.exp((np.log(qd_w.mean()) - world_intercept) / world_slope)})
world_nearest = pd.DataFrame(rows)                                            # collect into a table
rows = []                                                                     # start an empty list of table rows
for label in ["primary", "stress"]:                                           # one block per set of ranges
    block = world_nearest[world_nearest["ranges"] == label]                   # this set's worlds
    for option in disclosed:                                                  # share of worlds in which each option is the closest
        rows.append({"ranges": label, "disclosed dose": option, "closest by exposure (% of worlds)": np.mean(block["closest by exposure"] == option) * 100,   # add this row to the list
                     "closest by hours above IC80 (% of worlds)": np.mean(block["closest by hours above IC80"] == option) * 100})
    print(f"{label}: exposure relative to 300 mg BID {block['exposure relative to 300 mg BID'].median():.2f} "   # show the result as a sentence
          f"(80% range {np.percentile(block['exposure relative to 300 mg BID'], 10):.2f} to {np.percentile(block['exposure relative to 300 mg BID'], 90):.2f}); "
          f"equivalent BID dose by exposure {block['equivalent BID dose by exposure (mg)'].median():.0f} mg "
          f"({np.percentile(block['equivalent BID dose by exposure (mg)'], 10):.0f} to {np.percentile(block['equivalent BID dose by exposure (mg)'], 90):.0f})")
world_share_table = pd.DataFrame(rows)                                        # collect into a table
display(world_share_table.round(0))                                           # show it

# %%
# ---- PLOT A3.20: which disclosed dose is closest, across the PK worlds --------------------------------------------------
plot_legend = ("for each disclosed twice-daily dose, the share of the 600 primary PK worlds in which it is the "
               "closest match to 400 mg once daily with food: by exposure (AUC, one bar) and by hours above IC80 "
               "(the other bar).")   # the legend, printed under the chart
# Chart type: grouped horizontal bars. Alternatives: the table above (which also has the stress ranges).
primary_share = world_share_table[world_share_table["ranges"] == "primary"].reset_index(drop=True)   # the primary worlds
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
positions = np.arange(len(primary_share))                                     # one group per disclosed dose
ax.barh(positions - 0.19, primary_share["closest by exposure (% of worlds)"], height=0.34, color=PLUM, label="Closest by exposure (AUC)")   # exposure
ax.barh(positions + 0.19, primary_share["closest by hours above IC80 (% of worlds)"], height=0.34, color=GOLD, label="Closest by hours above IC80")   # hours
for position in positions:                                                    # value labels
    ax.text(primary_share["closest by exposure (% of worlds)"][position] + 1.5, position - 0.19,   # a label written on the chart
            f"{primary_share['closest by exposure (% of worlds)'][position]:.0f}%", color=INK, fontsize=NOTE_SIZE, va="center")
    ax.text(primary_share["closest by hours above IC80 (% of worlds)"][position] + 1.5, position + 0.19,   # a label written on the chart
            f"{primary_share['closest by hours above IC80 (% of worlds)'][position]:.0f}%", color=INK, fontsize=NOTE_SIZE, va="center")
ax.set_yticks(positions)                                                      # one tick per group
ax.set_yticklabels(primary_share["disclosed dose"])                           # group names
ax.invert_yaxis()                                                             # first group on top
ax.set_xlim(0, 112)                                                           # 0 to 100% with room for the labels
ax.set_xticks(np.arange(0, 101, 20))                                          # ticks stop at 100%
ax.set_xlabel("Share of PK worlds (%)")                                       # x-axis title
ax.set_title("Closest disclosed dose to 400 mg once daily with food")         # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower right")                                                  # which bar is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); 600 PK worlds "
               '(Section A3d)')   # where the data come from, printed under the chart
show_plot("A3.20", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- Pathway inhibition through the day, in absolute terms (human curve of 1f, maximum 88.8%) --------------------------
rows = []                                                                     # start an empty list of table rows
for name, mg_per_day, taken, day, colour, basis in regimen_list:              # one regimen at a time
    average_patient = emax_curve(day, HUMAN_MAX, HUMAN_EC50)                  # inhibition through the day for the average patient (%)
    everyone = emax_curve(patient_scale[:, None] * day[None, :], HUMAN_MAX, HUMAN_EC50)   # the same for the 200 virtual patients
    rows.append({"regimen": name, "inhibition at trough (%)": average_patient.min(), "inhibition at peak (%)": average_patient.max(),   # add this row to the list
                 "day average, all patients (%)": everyone.mean(), "the same as a share of the maximum (%)": everyone.mean() / HUMAN_MAX * 100})
inhibition_table = pd.DataFrame(rows)                                         # collect into a table
display(inhibition_table.round(1))                                            # show it

# ---- PLOT A3.21: absolute pathway inhibition through the day ------------------------------------------------------------
plot_legend = ("the absolute pathway inhibition through a steady-state day for the average patient on each regimen. "
               "The dashed line is the inhibition at the IC80 line (80% of the maximum); the dotted line is the "
               "maximum itself. Once daily swings more through the day than the twice-daily arms.")   # the legend, printed under the chart
# Chart type: lines. Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.6))                 # one chart
for name, mg_per_day, taken, day, colour, basis in regimen_list:              # one line per regimen
    if "fasted" in name and not SHOW_FASTED:                                # the fasted projection only if SHOW_FASTED is on (Section 0b)
        continue                                                               # skip to the next one
    style = "--" if name.endswith("as delivered") else "-"                    # dashed for the 400 mg arm at 77% of its dose
    ax.plot(t_day, emax_curve(day, HUMAN_MAX, HUMAN_EC50), color=colour, linestyle=style, label=name)   # inhibition through the day
ax.axhline(inhibition_at_ic80, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # inhibition at the IC80 line
ax.text(23.9, inhibition_at_ic80 - 1.6, f"at IC80: {inhibition_at_ic80:.0f}%", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name it
ax.axhline(HUMAN_MAX, color=GREY, linestyle=":", linewidth=THIN_LINE)         # the maximum
ax.text(23.9, HUMAN_MAX + 0.6, f"maximum {HUMAN_MAX:.1f}%", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name it
ax.set_xlim(0, 24)                                                            # one day
ax.set_ylim(50, 100)                                                          # the range the regimens cover, with room for the legend
ax.set_xticks(np.arange(0, 25, 4))                                            # a tick every 4 hours
ax.set_xlabel("Hours after the morning dose (steady state)")                  # x-axis title
ax.set_ylabel("Pathway inhibition (%), absolute")                             # y-axis title
ax.set_title("Pathway inhibition through the day, average patient")           # chart title
ax.legend(loc="upper center", ncol=3, fontsize=NOTE_SIZE)                     # which line is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); 600 PK worlds "
               '(Section A3d)')   # where the data come from, printed under the chart
show_plot("A3.21", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- The same comparison under each of the three readings of the threshold (Section A3a) ------------------------------
reading_hours = {}                                                            # reading -> hours above its threshold for each regimen
rows = []                                                                     # start an empty list of table rows
for biology in BIOLOGY:                                                       # the three readings
    hours_here = [summarise_day(day, biology["threshold"])["hours above, all patients"] for _, _, _, day, _, _ in regimen_list]   # every regimen
    reading_hours[biology["name"]] = hours_here                               # keep for the chart
    qd_here = hours_here[hour_names.index("400 mg QD fed")]                   # the once-daily fed projection
    distance = [abs(qd_here - hours_here[hour_names.index(option)]) for option in disclosed]   # distance to each disclosed option
    row = {"reading": biology["name"], "threshold (ng/mL)": biology["threshold"]}   # start the row
    for name, value in zip(hour_names, hours_here):                           # one column per regimen
        row[name + " (h)"] = value                                             # hours above the threshold for this reading
    row["closest disclosed dose to 400 mg QD fed"] = disclosed[int(np.argmin(distance))]   # the closest option under this reading
    rows.append(row)                                                          # add the row to the table
reading_table = pd.DataFrame(rows)                                            # collect into a table
display(reading_table.round(1))                                               # show it

# ---- PLOT A3.22: hours above the threshold under the three readings ---------------------------------------------------
plot_legend = ("one row per regimen: the hours a day above each reading's threshold (one mark per reading of "
               "\"IC80\"), averaged over the virtual patients. The spread between the marks of a row shows how much "
               "the reading matters for that regimen.")   # the legend, printed under the chart
# Chart type: dots, three per row. Alternatives: grouped bars; the table above.
shown = [k for k, name in enumerate(hour_names) if SHOW_FASTED or "fasted" not in name]   # rows drawn (Section 0b, SHOW_FASTED)
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.4))                 # one chart
for biology, colour, marker in zip(BIOLOGY, biology_color, ["o", "D", "s"]):  # one colour and marker shape per reading
    ax.plot([reading_hours[biology["name"]][k] for k in shown], np.arange(len(shown)), marker, linestyle="none", color=colour, markersize=MARKER_SIZE + 2,
            label=f"{biology['name']}: {biology['threshold']:,.0f} ng/mL")    # this reading's dots
ax.set_yticks(np.arange(len(shown)))                                          # one tick per row
ax.set_yticklabels([hour_names[k] for k in shown])                                                # row names
ax.set_ylim(len(shown) + 0.6, -0.5)                                      # first row on top; an empty strip at the bottom for the legend
ax.set_xlim(-1, 25)                                                           # 0 to 24 hours
ax.set_xticks(np.arange(0, 25, 4))                                            # a tick every 4 hours
ax.set_xlabel("Hours a day above the threshold, averaged over patients")      # x-axis title
ax.set_title("Time above the threshold under the three readings")             # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower center", ncol=1, fontsize=NOTE_SIZE)                     # which marker is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); 600 PK worlds "
               '(Section A3d)')   # where the data come from, printed under the chart
show_plot("A3.22", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.**
#
# * **By exposure (average level or AUC), 400 mg once daily with food is closest to 300 mg twice daily, at about
#   three-quarters of its exposure** (0.72 to 0.77 across the four reconstructions). It is about twice the 100 mg BID
#   arm. Read off the dose line, it is worth **about 200 to 210 mg twice daily**.
# * **By time above IC80 it is also closest to 300 mg twice daily, but 6 to 8 hours a day short of it** (14 to 16
#   hours against 22). On this yardstick it is worth about 195 to 210 mg twice daily: the same answer as for exposure.
# * **How sure is "closest to 300 mg"?** With all PK inputs varied together, 300 mg BID is the closest disclosed dose
#   in 77% of worlds by exposure and 68% by hours (69% and 58% under the stress ranges). In the rest it is 100 mg BID
#   (10 to 16% by exposure, 22 to 29% by hours) or the 400 mg arm as delivered (10 to 14%).
# * **Without food the answer flips.** 400 mg once daily fasted is closest to 100 mg twice daily on both yardsticks
#   (1.4 times its exposure, 4 more hours a day above IC80), and is worth about 140 mg twice daily.
# * **The second yardstick depends on the threshold.** Against the 2023 line of 4,100 ng/mL, once-daily dosing with
#   food spends about 7 hours above, midway between the 100 mg arm (0) and the 300 mg arm (15). Against an absolute
#   80% (6,474 ng/mL) only the 400 mg arm at full dose spends more than half the day above.
# * **In inhibition terms the gap to 300 mg twice daily is small.** Using the human curve in absolute terms, the
#   day-average inhibition is 73% on 400 mg once daily with food, 76% on 300 mg BID, 62% on 100 mg BID and 80% on
#   400 mg BID. The curve is flat at these levels: a quarter less exposure costs about three points of inhibition.
#
# **What this means.** The two arms that bracket 400 mg once daily had very different week-12 results: 6 of 6
# responders on 300 mg BID and 2 of 7 on 100 mg BID. Once-daily dosing with food lands between them, nearer the
# 300 mg arm on every yardstick; fasted, it lands near the 100 mg arm. The response forecast of Section A4 (64% with
# food, 60% fasted) is this position turned into a response chance, and the food instruction is what moves it.
#
# **On IC80.** Reading it as 80% of the maximum changes no threshold. Re-running the whole notebook with the base
# curve capped at 88.8% moves the once-daily response forecast by less than 0.01 percentage points and still
# reproduces the frozen forecast. It does change how the figures should be quoted: the pathway is about 71% suppressed
# at the IC80 line, and no regimen studied so far holds it above 82%.

# %% [markdown]
# ### A3h. Worked example: "400 mg BID fed, as delivered" against "400 mg QD fed (projected)"
#
# These two rows of the table in 3f are easy to mix up because both say "400 mg". **400 mg is the size of one dose.**
# The first regimen gives it twice a day and was measured in patients. The second gives it once a day and is a
# projection.
#
# **Toy example.** Suppose one tablet a day leaves an average of 10 units in the blood.
#
# * Two tablets a day: 20 units. If patients end up taking about three-quarters of them: 15 units "as delivered".
# * One tablet a day, none skipped: 10 units.
#
# Same tablet, different number per day. And with one tablet a day the level has 24 hours to fall before the next one
# instead of 12, so it dips further below its own average.
#
# **Where each number comes from**
#
# 1. *The starting point is a measured curve.* Seven patients on 400 mg twice daily with food had blood taken on
#    day 15 at 0, 1, 2, 4, 6, 8 and 12 hours after a dose (investor deck of 19 May 2026, slide 11). The mean readings
#    average 7,181 ng/mL over the day.
# 2. *Row "400 mg BID fed, as delivered".* Over the first 12 weeks, patients in this arm took a median of 77% of the
#    planned dose (ISSVA 2026, slide 10), because of dose reductions and interruptions. Exposure is proportional to
#    dose, so the whole curve is multiplied by 0.77: 7,181 x 0.77 = 5,530 ng/mL. Its shape does not change.
# 3. *Row "400 mg QD fed (projected)".* Nobody has been measured on it. One 400 mg dose a day is half the daily
#    amount of 400 mg twice a day, so the average is half: 7,181 / 2 = 3,591 ng/mL. A second estimate starts from the
#    dose line through all three arms (6,728 ng/mL for 400 mg BID) and gives 3,364. That is the range in the table.
#    It is assumed to be taken in full. The *shape* of the day needs one more ingredient that twice-daily data cannot
#    give: how fast the level falls between hours 12 and 24. That comes from healthy volunteers or from the
#    half-life (Section A2d, Plot A2.8), which is why there are four versions.
# 4. *AUC over 24 hours* is the average level x 24, for both rows.
# 5. *Hours above IC80.* Each of the 200 virtual patients runs a fixed percentage above or below the average curve
#    (Section A3b). Hours above 2,980 ng/mL are counted for each patient and then averaged.

# %%
# Toy example in code
toy_per_tablet = 10                                                           # average level left by one tablet a day
print(f"Toy: two tablets a day {2 * toy_per_tablet}; with three-quarters taken {2 * toy_per_tablet * 0.75:.0f}; one tablet a day {toy_per_tablet}")   # show the toy's result

# ---- The two rows, built step by step ----------------------------------------------------------------------------------
measured_400 = bid_day[400]                                                   # step 1: the measured day on 400 mg BID at full dose
delivered_400 = measured_400 * DOSE_TAKEN[400]                                # step 2: the same day at the dose actually taken
qd_main = qd_day[(MAIN_RECON, "fed")] * DOSE_TAKEN_QD                         # step 3: 400 mg once daily, main reconstruction
print(f"Step 1: mean readings at hours {pk_hours.astype(int).tolist()}: {pk_means[400].astype(int).tolist()} ng/mL; average over the day {measured_400.mean():,.0f}")   # show the result as a sentence
print(f"Step 2: {measured_400.mean():,.0f} x {DOSE_TAKEN[400]:.2f} = {delivered_400.mean():,.0f} ng/mL (400 mg BID as delivered)")   # show the result as a sentence
print(f"Step 3: {measured_400.mean():,.0f} / 2 = {measured_400.mean() / 2:,.0f} ng/mL (400 mg QD from the measured arm); "   # show the result as a sentence
      f"{pooled_average_400:,.0f} / 2 = {pooled_average_400 / 2:,.0f} ng/mL (from the dose line through all three arms)")
print(f"Step 4: AUC over 24 h = {delivered_400.mean():,.0f} x 24 = {delivered_400.mean() * 24:,.0f} and {qd_main.mean():,.0f} x 24 = {qd_main.mean() * 24:,.0f} ng.h/mL")   # show the result as a sentence
print(f"Once daily against twice daily as delivered: exposure {qd_main.mean() / delivered_400.mean():.2f} x, "   # show the result as a sentence
      f"the same as the amounts taken ({400 * DOSE_TAKEN_QD:.0f} / {800 * DOSE_TAKEN[400]:.0f} mg a day = {400 * DOSE_TAKEN_QD / (800 * DOSE_TAKEN[400]):.2f})")

# ---- The two rows side by side -----------------------------------------------------------------------------------------
left = regimen_summary["400 mg BID fed, as delivered"]                        # yardsticks of the twice-daily row
fed_rows = [qd_summary[(recon, "fed")] for recon in RECONS]                   # yardsticks of the four once-daily reconstructions
fed_inhibition = [emax_curve(patient_scale[:, None] * qd_day[(recon, "fed")][None, :] * DOSE_TAKEN_QD, HUMAN_MAX, HUMAN_EC50).mean() for recon in RECONS]   # average inhibition over the day, for each rebuild, over the virtual patients
left_inhibition = emax_curve(patient_scale[:, None] * delivered_400[None, :], HUMAN_MAX, HUMAN_EC50).mean()   # day-average inhibition, all patients


def text_span(values, digits=0):                                               # a small function, used below (what it does is in the next line)
    """Lowest and highest of a few numbers as text, for example '3,364 to 3,591'."""
    return f"{min(values):,.{digits}f} to {max(values):,.{digits}f}"           # the result


side_rows = [    # (what, 400 mg BID fed as delivered, 400 mg QD fed projected)
    ("Doses a day", "2 (every 12 hours)", "1 (every 24 hours)"),
    ("Planned amount (mg a day)", "800", "400"),
    ("Share of the dose taken", f"{DOSE_TAKEN[400]:.0%} (median, reported)", f"{DOSE_TAKEN_QD:.0%} (assumed)"),
    ("Amount taken (mg a day)", f"{800 * DOSE_TAKEN[400]:.0f}", f"{400 * DOSE_TAKEN_QD:.0f}"),
    ("Where the curve comes from", "Measured on day 15 in 7 patients, x share taken", "Projected from the 400 mg BID curve, four ways"),
    ("Average level (ng/mL)", f"{left['average level (ng/mL)']:,.0f}", text_span([row["average level (ng/mL)"] for row in fed_rows])),
    ("AUC over 24 h (ng.h/mL)", f"{left['AUC over 24 h (ng.h/mL)']:,.0f}", text_span([row["AUC over 24 h (ng.h/mL)"] for row in fed_rows])),
    ("Trough (ng/mL)", f"{left['trough (ng/mL)']:,.0f}", text_span([row["trough (ng/mL)"] for row in fed_rows])),
    ("Peak (ng/mL)", f"{left['peak (ng/mL)']:,.0f}", text_span([row["peak (ng/mL)"] for row in fed_rows])),
    ("Peak / trough", f"{left['peak (ng/mL)'] / left['trough (ng/mL)']:.2f}", text_span([row["peak (ng/mL)"] / row["trough (ng/mL)"] for row in fed_rows], 2)),
    ("Average level / IC80", f"{left['average level (ng/mL)'] / IC80:.2f}", text_span([row["average level (ng/mL)"] / IC80 for row in fed_rows], 2)),
    ("Hours a day above IC80, averaged over patients", f"{left['hours above, all patients']:.1f}", text_span([row["hours above, all patients"] for row in fed_rows], 1)),
    ("Patients above IC80 all day (%)", f"{left['patients above all day (%)']:.0f}", text_span([row["patients above all day (%)"] for row in fed_rows])),
    ("Patients never above IC80 (%)", f"{left['patients never above (%)']:.0f}", text_span([row["patients never above (%)"] for row in fed_rows])),
    ("Day-average pathway inhibition, absolute (%)", f"{left_inhibition:.0f}", text_span(fed_inhibition)),
]
side_table = pd.DataFrame(side_rows, columns=["", "400 mg BID fed, as delivered", "400 mg QD fed (projected)"])   # collect into a table
display(side_table)                                                           # show it

# %%
# ---- PLOT A3.23: from the measured curve to each of the two rows ---------------------------------------------------------
plot_legend = ("three steps from the measured curve to each row of the worked example: the measured day on 400 mg "
               "twice daily (solid dark plum), the same day at 77% of the dose, as delivered (dashed), and the "
               "projected day on 400 mg once daily (teal line = main reconstruction, band = all four). The "
               "horizontal line is Relay's IC80.")   # the legend, printed under the chart
# Chart type: lines with direct labels. Alternatives: Plot A3.14, which shows every regimen.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.6))                 # one chart
ax.plot(t_day, measured_400, color=COLOR_ARM[400])                            # step 1: measured, full dose
ax.plot(t_day, delivered_400, color=COLOR_ARM[400], linestyle="--")           # step 2: as delivered
ax.fill_between(t_day, qd_fed_stack.min(axis=0), qd_fed_stack.max(axis=0), color=COLOR_QD_FED, alpha=BAND_ALPHA)   # step 3: the four reconstructions
ax.plot(t_day, qd_main, color=COLOR_QD_FED)                                   # step 3: the main reconstruction
ax.axhline(IC80, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the IC80 line
ax.text(24.3, measured_400[-1], f"1. Measured: 400 mg BID,\nfull dose (800 mg a day)\naverage {measured_400.mean():,.0f}", color=INK, fontsize=NOTE_SIZE, va="center")   # a label written on the chart
ax.text(24.3, delivered_400[-1], f"2. x {DOSE_TAKEN[400]:.2f}: 400 mg BID as\ndelivered ({800 * DOSE_TAKEN[400]:.0f} mg a day)\naverage {delivered_400.mean():,.0f}", color=INK, fontsize=NOTE_SIZE, va="center")   # a label written on the chart
ax.text(24.3, qd_main[-1] + 250, f"3. Half the daily amount, once\na day: 400 mg QD (400 mg a day)\naverage {text_span(qd_fed_averages)}", color=INK, fontsize=NOTE_SIZE, va="center")   # a label written on the chart
ax.text(24.3, IC80 - 550, f"IC80: {IC80:,.0f}", color=INK_SOFT, fontsize=NOTE_SIZE, va="center")   # name the reference line
ax.set_xlim(0, 33.5)                                                          # one day, plus room on the right for the labels
ax.set_ylim(0, 9000)                                                          # y-axis range
ax.set_xticks(np.arange(0, 25, 4))                                            # ticks stop at 24 hours
ax.set_xlabel("Hours after the morning dose (steady state, with food)")       # x-axis title
ax.set_ylabel("Plasma concentration (ng/mL)")                                 # y-axis title
ax.set_title("Two regimens from one measured curve")                          # chart title
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); doses taken from "
               'Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity)')   # where the data come from, printed under the chart
show_plot("A3.23", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A3.24: the arithmetic behind the average levels ---------------------------------------------------------------
plot_legend = ("the arithmetic behind the average levels, as a ladder of bars: the measured 400 mg twice-daily "
               "average with food at full dose; times 0.77, the share of the dose taken (400 mg twice daily as "
               "delivered); divided by 2, one dose a day (400 mg once daily from the measured arm); and the dose "
               "line through all arms divided by 2 (400 mg once daily, the main estimate). Each value is written "
               "beside its bar; the vertical line is Relay's IC80 (2,980 ng/mL).")   # the legend, printed under the chart
# Chart type: horizontal bars with the sum written on each. Alternatives: a table.
ladder = [    # (row name, average level, colour)
    ("Measured: 400 mg BID with food, full dose", measured_400.mean(), COLOR_ARM[400]),
    (f"x {DOSE_TAKEN[400]:.2f} (dose taken): 400 mg BID as delivered", delivered_400.mean(), COLOR_ARM[400]),
    ("/ 2 (one dose a day): 400 mg QD, from the measured arm", measured_400.mean() / 2, COLOR_QD_FED),
    (f"Dose line through all arms ({pooled_average_400:,.0f}) / 2: 400 mg QD", pooled_average_400 / 2, COLOR_QD_FED),
]
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.barh(np.arange(len(ladder)), [value for _, value, _ in ladder], height=BAR_SIZE, color=[colour for _, _, colour in ladder])   # the bars
for position, (name, value, colour) in enumerate(ladder):                     # value labels
    ax.text(value + 120, position, f"{value:,.0f} ng/mL", color=INK, fontsize=NOTE_SIZE, va="center")   # a label written on the chart
ax.axvline(IC80, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label=f"IC80 ({IC80:,.0f} ng/mL)")   # the IC80 line
ax.set_yticks(np.arange(len(ladder)))                                         # one tick per row
ax.set_yticklabels([name for name, _, _ in ladder], fontsize=NOTE_SIZE)       # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_xlim(0, 9000)                                                          # room for the labels
ax.set_xlabel("Average level at steady state (ng/mL)")                        # x-axis title
ax.set_title("Where the two average levels come from")                        # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower right")                                                  # the reference line
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); doses taken from "
               'Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity)')   # where the data come from, printed under the chart
show_plot("A3.24", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A3.25: hours above IC80, patient by patient ---------------------------------------------------------------------
plot_legend = ("the 200 virtual patients lined up from the lowest exposure to the highest, with each one's hours "
               'above IC80. On twice-daily dosing as delivered almost everyone is above all day. On once-daily '
               'dosing the lowest fifth never gets above, the top two-fifths are above all day, and the rest fall in '
               'between.')   # the legend, printed under the chart
# Chart type: two lines. Alternatives: histograms; the cumulative curves of Plot A3.3.
patient_rank = (np.arange(len(patient_scale)) + 0.5) / len(patient_scale) * 100   # each virtual patient's position, 0 to 100%
hours_delivered = np.mean(patient_scale[:, None] * delivered_400[None, :] > IC80, axis=1) * 24   # twice daily as delivered
hours_qd = np.mean(patient_scale[:, None] * qd_main[None, :] > IC80, axis=1) * 24                # once daily, main reconstruction
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(patient_rank, hours_delivered, color=COLOR_ARM[400], linestyle="--", label=f"400 mg BID fed, as delivered (average {hours_delivered.mean():.1f} h)")   # draw a line or dots
ax.plot(patient_rank, hours_qd, color=COLOR_QD_FED, label=f"400 mg QD fed, projected (average {hours_qd.mean():.1f} h)")   # draw a line or dots
ax.set_xlim(0, 100)                                                           # all patients
ax.set_ylim(-0.5, 28.5)                                                       # 0 to 24 hours, with room for the legend
ax.set_yticks(np.arange(0, 25, 4))                                            # a tick every 4 hours
ax.set_xlabel("Virtual patients, from lowest to highest exposure (%)")        # x-axis title
ax.set_ylabel("Hours a day above IC80")                                       # y-axis title
ax.set_title("Hours above IC80, patient by patient")                          # chart title
ax.legend(loc="upper left")                                                   # which line is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); doses taken from "
               'Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity)')   # where the data come from, printed under the chart
show_plot("A3.25", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A3.26: from blood level to pathway inhibition for the two rows ----------------------------------------------------
plot_legend = ('the human curve (dark grey) turns a blood level into an inhibition. The shaded bands are the range '
               'of levels through a day for a patient with average exposure; the horizontal lines carry the two ends '
               'across to the inhibition axis.')   # the legend, printed under the chart
# Chart type: one curve with two shaded bands. Alternatives: Plot A3.21 (inhibition against time of day).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.4))                 # one chart
ax.plot(ic_axis, emax_curve(ic_axis, HUMAN_MAX, HUMAN_EC50), color=COLOR_MODEL, label="Human curve (Section A1f)")   # level -> inhibition
for day, colour, name in [(delivered_400, COLOR_ARM[400], "400 mg BID fed, as delivered"), (qd_main, COLOR_QD_FED, "400 mg QD fed (projected)")]:   # the two days of the worked example
    low, high = emax_curve(day.min(), HUMAN_MAX, HUMAN_EC50), emax_curve(day.max(), HUMAN_MAX, HUMAN_EC50)   # inhibition at trough and at peak
    ax.axvspan(day.min(), day.max(), color=colour, alpha=BAND_ALPHA, label=f"{name}: {day.min():,.0f} to {day.max():,.0f} ng/mL")   # levels through the day
    ax.plot([1150, day.min()], [low, low], color=colour, linewidth=THIN_LINE) # across towards the axis from the trough
    ax.plot([1150, day.max()], [high, high], color=colour, linewidth=THIN_LINE)   # across towards the axis from the peak
    ax.text(80, (low + high) / 2, f"{low:.0f} to {high:.0f}%", color=INK, fontsize=NOTE_SIZE, va="center")   # the inhibition range, next to the axis
ax.axvline(IC80, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label=f"IC80 ({IC80:,.0f} ng/mL)")   # the IC80 line
ax.set_xlim(0, 9000)                                                          # x-axis range
ax.set_ylim(40, 100)                                                          # the part of the curve that matters here
ax.set_xlabel("Drug level in plasma (ng/mL)")                                 # x-axis title
ax.set_ylabel("Pathway inhibition (%), absolute")                             # y-axis title
ax.set_title("From blood level to inhibition: the two regimens")              # chart title
ax.legend(loc="lower right", fontsize=NOTE_SIZE)                              # which band is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Shen et al., '
               'ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); food effect from Varkaris '
               "et al., ESMO TAT 2026, slide 5 (food effect); version 10's PK rebuild (Section A2); doses taken from "
               'Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity)')   # where the data come from, printed under the chart
show_plot("A3.26", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.**
#
# * **They are two different regimens, not two estimates of the same one.** "400 mg BID fed, as delivered" is about
#   616 mg a day in two doses, and its curve was measured. "400 mg QD fed" is 400 mg a day in one dose, and its curve
#   is projected.
# * **Exposure.** Once daily carries 0.65 times the exposure of twice daily as delivered (about 3,590 against 5,530
#   ng/mL). That is exactly the ratio of the amounts taken, 400 to 616 mg a day, because the model treats exposure as
#   proportional to dose.
# * **Shape.** On twice-daily dosing the level stays within about 15% through the day (peak 1.15 times trough). On
#   once-daily dosing the peak is 1.4 to 1.8 times the trough.
# * **Position relative to IC80.** Twice daily as delivered averages 1.9 times IC80, so 96% of patients are above it
#   all day: 23.4 hours on average. Once daily averages 1.1 to 1.2 times IC80 with its trough at or just under the
#   line, so patients split three ways: 10 to 18% never get above it, 19 to 42% are above all day, and the rest are
#   above for part of the day. That averages 14 to 16 hours.
# * **Inhibition.** 78% against 72 to 73% as a day average. A third less exposure costs five to six points, because
#   the curve is nearly flat at these levels (Plot A3.26).
# * **How far to trust each row.** The twice-daily row rests on a measurement in seven patients and a reported median
#   for the share of dose taken; that median covers 12 weeks and is applied here to a day-15 curve, and individual
#   patients took more or less. The once-daily row rests on two assumptions: that exposure halves when the daily
#   amount halves, and how the level falls between hours 12 and 24.

# %% [markdown]
# **What Section A3 showed.** The answer depends almost entirely on which IC80 is meant. Against the 2026 slides' line
# (2,980 ng/mL) the average patient on once daily with food is above it for 16 to 23 hours a day across the four rebuilds;
# against the 2023 mouse-based line (4,100 ng/mL), for 0 to 5 hours; against a true 80% (about 6,500 ng/mL), never. The
# 2026 line is 80% of the *maximum* inhibition, about 72% in absolute terms, and it is the one the base case uses. On that
# line the once-daily trough is above IC80 in only 28% of the PK worlds, so "right on top of the line" describes the day's
# average, not its low point. Among the disclosed fed doses, 400 mg once daily is closest to 300 mg twice daily: about three
# quarters of its average level (worth 198 to 212 mg twice daily) and 6 to 8 fewer hours a day above IC80.

# %% [markdown]
# ## A4. From exposure to lesion shrinkage at week 12
#
# **The question.** What chance of a response at week 12 should a patient on 400 mg once daily have, and what side
# effects should they expect?
#
# **Why it matters.** The once-daily cohort is the new data at ASH. It was not part of the randomised Part 1, so its
# result has to be predicted from the three arms that were, linked by exposure.
#
# **What this section does.** It builds the method up from a toy example (A4a), then fits the 20 scanned patients with
# four candidate exposure drivers (A4b, A4c). It tests how well each model predicts patients it has not seen (A4d), reads
# each model at 400 mg once daily (A4e, A4f), adds each patient's own exposure and all PK uncertainty (A4g, A4h), and mixes
# ten views into the working forecast behind the frozen 64% (A4i). Sections A4j and A4k turn to side effects and to
# whether once daily is a "sweet spot".
#
# ### A4a. The method, built up from a toy example
#
# **The outcome.** Shrinkage is measured as `-log(volume at week 12 / volume at baseline)`. A 20% reduction is 0.223,
# a 50% reduction is 0.693, and 6% growth is -0.06. This scale treats changes as multiplicative and can never
# predict more than 100% shrinkage.
#
# **Toy example, step 1: fit a line.** Six made-up patients at three exposure levels. The ordinary "least squares"
# line is the one with the smallest total squared distance to the points.
#
# **Step 2: a mild prior.** With so few patients a line tilts easily. A *prior* is a starting belief that is combined
# with the data. Here the starting belief is "no effect of exposure", held as firmly as if one extra patient had
# shown exactly that. The fitted slope is pulled slightly toward zero; with more data the pull fades.
#
# **Step 3: many plausible lines.** Six patients cannot pin the line down. Instead of one line we draw thousands of
# lines that are all consistent with the data, steeper and flatter, higher and lower.
#
# **Step 4: the chance of a response.** For a new patient, each plausible line gives an expected shrinkage, and
# patients scatter around it in a bell curve. The chance of a response is the part of that bell curve above 0.223.

# %%
def fit_line(X, y):                                                            # a small function, used below (what it does is in the next line)
    """Straight-line fit with a mild prior. Returns best coefficients, their covariance, and two noise-level numbers."""
    n_coef = X.shape[1]                                                # number of coefficients (intercept + slopes)
    prior_mean = np.zeros(n_coef)                                      # prior guess: every slope is zero ...
    prior_mean[0] = 0.25                                               # ... and average shrinkage is about 0.25
    prior_weight = np.eye(n_coef)                                      # each slope's prior counts like one patient ...
    prior_weight[0, 0] = 0.1                                           # ... the intercept's prior like a tenth of a patient
    weight = prior_weight + X.T @ X                                    # information from the prior plus the data
    covariance = np.linalg.inv(weight)                                 # uncertainty of the coefficients (before scaling by noise)
    estimate = covariance @ (prior_weight @ prior_mean + X.T @ y)      # best coefficients: a blend of prior and data
    residual = y - X @ estimate                                        # what the line does not explain
    shift = estimate - prior_mean                                      # how far the data pulled away from the prior
    noise_shape = 2 + len(y) / 2                                       # shape of the noise-variance distribution
    noise_scale = 0.09 + (residual @ residual + shift @ prior_weight @ shift) / 2   # its scale
    return estimate, covariance, noise_shape, noise_scale                      # the result


# Toy example in code
toy_x = np.array([1.0, 1.0, 2.0, 2.0, 3.0, 3.0])                              # exposure of six made-up patients
toy_y = np.array([0.10, 0.30, 0.25, 0.45, 0.35, 0.75])                        # their shrinkage
ls_slope, ls_intercept = np.polyfit(toy_x, toy_y, 1)                          # step 1: the least-squares line
toy_scaled = (toy_x - toy_x.mean()) / toy_x.std()                             # exposure centred and scaled (mean 0, spread 1)
toy_X = np.column_stack([np.ones(6), toy_scaled])                             # a column of ones (for the intercept) and the exposure
toy_estimate, toy_cov, toy_shape, toy_scale = fit_line(toy_X, toy_y)          # step 2: the fit with the mild prior
print(f"Toy: slope per unit of exposure: least squares {ls_slope:.3f}, with the mild prior {toy_estimate[1] / toy_x.std():.3f}")   # show the toy's result

toy_variance = toy_scale / rng_toy.gamma(toy_shape, size=2000)                # step 3: plausible noise levels ...
toy_lines = toy_estimate + rng_toy.multivariate_normal(np.zeros(2), toy_cov, size=2000) * np.sqrt(toy_variance)[:, None]   # ... and plausible lines
new_scaled = (2.5 - toy_x.mean()) / toy_x.std()                               # a new patient at exposure 2.5, on the same scale
toy_expected = toy_lines[:, 0] + toy_lines[:, 1] * new_scaled                 # expected shrinkage under each plausible line
toy_chance = norm.sf((RESPONSE_CUT - toy_expected) / np.sqrt(toy_variance))   # step 4: chance of clearing 0.223, per line
print(f"Toy: chance that a new patient at exposure 2.5 responds: {toy_chance.mean() * 100:.0f}% "   # show the toy's result
      f"(80% of plausible lines say {np.percentile(toy_chance, 10) * 100:.0f}% to {np.percentile(toy_chance, 90) * 100:.0f}%)")

# %%
# ---- PLOT A4.1 (toy): the least-squares line, the line with a prior, and 100 plausible lines --------------------
plot_legend = ("six toy patients (dots), shrinkage (vertical axis, log scale) against exposure "
               "(horizontal axis). The least-squares line (step 1) and the line with a mild prior on the slope (step "
               "2) are close; the thin lines are 100 plausible lines, which show how much freedom six patients "
               "leave. The horizontal line is the response threshold.")   # the legend, printed under the chart
# Chart type: scatter with lines. Alternatives: a shaded band for the middle 80% of plausible lines.
x_axis = np.linspace(0.5, 3.5, 50)                                            # exposures to draw the lines over
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for line in toy_lines[:100]:                                                  # 100 of the 2,000 plausible lines
    ax.plot(x_axis, line[0] + line[1] * (x_axis - toy_x.mean()) / toy_x.std(), color=PLUM, linewidth=0.6, alpha=THIN_ALPHA)   # draw a line or dots
ax.plot(x_axis, ls_intercept + ls_slope * x_axis, color=GREY, linestyle=REFERENCE_STYLE, label="Least-squares line")   # step 1
ax.plot(x_axis, toy_estimate[0] + toy_estimate[1] * (x_axis - toy_x.mean()) / toy_x.std(), color=PLUM, label="Line with the mild prior")   # step 2
ax.plot(toy_x, toy_y, MARKER, color=INK, label="Six toy patients")            # the data
ax.axhline(RESPONSE_CUT, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)  # the response threshold
ax.text(3.5, RESPONSE_CUT - 0.045, "20% response line", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name it
ax.set_ylim(-0.3, 1.0)                                                        # y-axis range
ax.set_xlabel("Exposure (toy units)")                                         # x-axis title
ax.set_ylabel("Shrinkage (log scale)")                                        # y-axis title
ax.set_title("Toy example: one fitted line, and 100 lines the data cannot rule out")   # chart title
ax.legend(loc="upper left")                                                   # which line is which
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A4.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A4.2 (toy): the chance of a response is the area above the threshold -----------------------------------
plot_legend = ("where a new patient at exposure 2.5 is expected to land, as a bell curve of possible "
               "shrinkage (horizontal axis, log scale). The vertical line is the response threshold, and the shaded "
               "part of the curve beyond it is the chance of a response.")   # the legend, printed under the chart
# Chart type: bell curve with a shaded area. Alternatives: a histogram of simulated patients.
centre = toy_estimate[0] + toy_estimate[1] * new_scaled                       # expected shrinkage on the best line
spread = np.sqrt(np.median(toy_variance))                                     # a typical patient-to-patient scatter
y_axis = np.linspace(-0.6, 1.4, 300)                                          # shrinkage values to draw the curve over
density = norm.pdf(y_axis, centre, spread)                                    # height of the bell curve
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(y_axis, density, color=PLUM)                                          # the bell curve
ax.fill_between(y_axis, density, where=y_axis >= RESPONSE_CUT, color=PLUM, alpha=BAND_ALPHA)   # the part above the threshold
ax.axvline(RESPONSE_CUT, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)       # the threshold
ax.text(RESPONSE_CUT - 0.03, density.max() * 0.95, "20% response line", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name it
ax.text(0.75, density.max() * 0.3, f"shaded area = {norm.sf((RESPONSE_CUT - centre) / spread) * 100:.0f}% chance\nof a response on the best line\n({toy_chance.mean() * 100:.0f}% averaged over all\nplausible lines)", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xlabel("Shrinkage of a new toy patient (log scale)")                   # x-axis title
ax.set_ylabel("Relative likelihood")                                          # y-axis title
ax.set_title("Toy example: the chance of a response is the area past the threshold")   # chart title
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A4.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### A4b. The real data: shrinkage, lesion size, and four candidate exposure drivers
#
# Nobody knows which feature of exposure drives shrinkage, so four are tried, one at a time:
#
# 1. the average level (log),
# 2. the trough (log),
# 3. the average pathway inhibition,
# 4. the share of time above IC80.
#
# Drivers 3 and 4 are averaged over the 200 virtual patients. All Part 1 arms were dosed twice daily, where the four
# move together, so the data cannot pick a winner. They differ for once-daily dosing.
#
# **The 400 mg BID arm.** Patients on it took a median of 77% of their dose. Whether the arm should count at its
# delivered exposure (77%) or its nominal exposure is a judgment call that barely changes the fit (Section A4d), so
# **both versions are run and mixed equally**.
#
# **Lesion size.** Small lesions shrank more (Plot A1.3), and the 300 mg arm happened to have small lesions.
# Adding log baseline volume to the fit keeps that from being mistaken for a dose effect.

# %%
DRIVERS = ["log_mean", "log_trough", "inhibition", "time_above"]       # the four candidate drivers
DRIVER_LABEL = {"log_mean": "Average level", "log_trough": "Trough level",
                "inhibition": "Pathway inhibition", "time_above": "Time above IC80"}   # readable names
QD_KEYS = [(recon, food) for food in ["fed", "fasted"] for recon in RECONS]   # the eight once-daily cases

shrinkage = -np.log1p(patients["W12"].values / 100)                    # week-12 shrinkage on the log scale, per patient
log_volume = np.log10(patients["baseline_L"].values)                   # log10 of baseline lesion volume
observed_responders = int(week12_response.sum())                       # 12 of the 20

arm_drivers = {}                                                       # (dose version, arm) -> the four driver values
for version, factor in [("delivered", RDI_400), ("nominal", 1.0)]:     # the 400 mg arm at 77% or at 100% of its exposure
    for arm in ARMS:                                                   # the three arms
        arm_drivers[(version, arm)] = exposure_drivers(bid_day[arm] * (factor if arm == 400 else 1.0), patient_scale, BASE_BIOLOGY)   # each arm's exposure drivers, with the 400 mg arm at its delivered dose
qd_drivers = {key: exposure_drivers(qd_day[key], patient_scale, BASE_BIOLOGY) for key in QD_KEYS}   # the once-daily cases

rows = []                                                              # a table of driver values, to see where once-daily sits
for label, values in [("100 mg BID", arm_drivers[("delivered", 100)]), ("300 mg BID", arm_drivers[("delivered", 300)]),
                      ("400 mg BID, delivered", arm_drivers[("delivered", 400)]), ("400 mg BID, nominal", arm_drivers[("nominal", 400)]),
                      ("400 mg QD fed (AB)", qd_drivers[(RECONS[3], "fed")]), ("400 mg QD fasted (AB)", qd_drivers[(RECONS[3], "fasted")])]:   # the three arms and once daily, one row each
    rows.append({"regimen": label, "average level (ng/mL)": np.exp(values["log_mean"]), "trough (ng/mL)": np.exp(values["log_trough"]),   # add this row to the list
                 "pathway inhibition (%)": values["inhibition"] * 100, "time above IC80 (%)": values["time_above"] * 100})
display(pd.DataFrame(rows).round(0))                                   # show the table

# %%
# ---- PLOT A4.3 (four charts, one per driver): week-12 shrinkage against each exposure driver ------------------------
# What they show: each dot is a patient, placed at the driver value of their arm (400 mg arm at its delivered dose).
# The line is the fit for a lesion of average size; the grey band is where 400 mg once daily with food falls.
# Chart type: scatter with a fitted line. Alternatives: box plots by arm; one chart with all drivers rescaled.
for driver in DRIVERS:                                                        # one separate chart per driver
    raw = np.array([arm_drivers[("delivered", arm)][driver] for arm in arm_of_patient])   # each patient's arm-level driver value
    raw_columns = np.column_stack([raw, log_volume])                          # driver and lesion size
    centre, spread = raw_columns.mean(axis=0), raw_columns.std(axis=0)        # used to centre and scale both columns
    X = np.column_stack([np.ones(N_KNOWN), (raw_columns - centre) / spread])  # intercept, scaled driver, scaled lesion size
    estimate, _, _, _ = fit_line(X, shrinkage)                                # the fit
    line_x = np.linspace(raw.min(), raw.max(), 50)                            # driver values to draw the line over
    line_y = estimate[0] + estimate[1] * (line_x - centre[0]) / spread[0]     # fitted shrinkage for a lesion of average size
    as_units = (lambda v: np.exp(v)) if driver.startswith("log") else (lambda v: v * 100)   # show ng/mL or % on the axis
    qd_values = [qd_drivers[(recon, "fed")][driver] for recon in RECONS]      # where the four once-daily reconstructions fall

    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                   # a new single chart
    ax.axvspan(as_units(min(qd_values)), as_units(max(qd_values)), color=GREY, alpha=BAND_ALPHA, label="400 mg QD with food")   # once-daily band
    for arm in ARMS:                                                          # dots, one colour per arm
        in_arm = arm_of_patient == arm                                        # patients in this arm
        sideways = 1 + (np.arange(in_arm.sum()) - in_arm.sum() / 2) * 0.006   # nudge dots apart so they do not hide each other
        ax.plot(as_units(raw[in_arm]) * sideways, shrinkage[in_arm], MARKER, color=COLOR_ARM[arm], label=f"{arm} mg BID")   # draw a line or dots
    ax.plot(as_units(line_x), line_y, color=INK, linewidth=THIN_LINE, label="Fit (average-size lesion)")   # the fitted line
    ax.axhline(RESPONSE_CUT, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response threshold
    if driver.startswith("log"):                                              # levels are best shown on a log axis
        ax.set_xscale("log")                                                   # log scale on the x-axis
        ax.set_xticks([1500, 2000, 3000, 4000, 5000, 7000])                   # round levels
        ax.set_xticklabels(["1,500", "2,000", "3,000", "4,000", "5,000", "7,000"])   # x-axis tick labels
        ax.minorticks_off()                                                   # no extra unlabeled ticks
    ax.set_xlabel(f"{DRIVER_LABEL[driver]} of the patient's arm ({'ng/mL, log scale' if driver.startswith('log') else '%'})")   # x-axis title
    ax.set_ylabel("Shrinkage at week 12 (log scale)")                         # y-axis title
    ax.set_title(f"Shrinkage against {DRIVER_LABEL[driver].lower().replace('ic80', 'IC80')} (dashed = 20% response line)")   # chart title
    ax.legend(loc="upper left", ncol=2)                                       # which mark is which
    plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); exposures from '
               'Sections A2 and A3')   # where the data come from, printed under the chart
    plot_legend = ("one chart per exposure driver: each dot is a patient's week-12 shrinkage (vertical axis, log scale), "
                   "placed at the driver value of their arm (the 400 mg arm at its delivered dose) and coloured by arm. "
                   "The line is the fit for a lesion of average size, the grey band is where 400 mg once daily with food "
                   "falls, and the horizontal line is the response threshold.")   # the legend, printed under the chart
    show_plot(f"A4.3_{driver}", plot_legend, plot_source)                                                    # draw the chart (and save a copy)

# %% [markdown]
# **Reading the charts.** The fitted lines rise, but look at what they rest on: three clusters of 6 or 7 patients, with the
# middle-dose cluster (300 mg) highest and the top-dose cluster below it. The once-daily regimen falls between the
# 100 mg and 300 mg clusters on every driver, which is why the forecast is an interpolation.
#
# ### A4c. The candidate models
#
# The reviewer's central criticism was that the exposure model had not been compared with simpler alternatives.
# Eleven regression models are now fitted with the same method, in three families:
#
# | Family | Model | What it knows |
# |---|---|---|
# | No exposure | Intercept only | Nothing: every patient has the same expected shrinkage |
# | No exposure | Lesion size only | Baseline lesion volume |
# | Dose only | Daily dose + lesion size | The nominal daily dose (mg), not the schedule, food or blood levels |
# | PK/PD | One of four drivers + lesion size, with the 400 mg arm at its delivered or nominal dose (8 models) | Blood levels |
#
# Two count-based benchmarks, which use only "responded or not", join them in Section A4e.

# %%
models = []                                                                   # every regression model, as a dictionary
no_columns = np.zeros((N_KNOWN, 0))                                           # a table with 20 rows and no columns (for "intercept only")
size_column = log_volume[:, None]                                             # lesion size as a one-column table
log_daily_dose = np.log(arm_of_patient * 2.0)                                 # log of the nominal daily dose (200, 600 or 800 mg)

models.append({"name": "Intercept only", "family": "No exposure", "raw": no_columns,
               "raw_qd": {key: no_columns for key in QD_KEYS}})               # predicts the same for everyone
models.append({"name": "Lesion size only", "family": "No exposure", "raw": size_column,
               "raw_qd": {key: size_column for key in QD_KEYS}})              # once-daily patients differ only by lesion size
models.append({"name": "Daily dose + lesion size", "family": "Dose only", "raw": np.column_stack([log_daily_dose, log_volume]),
               "raw_qd": {key: np.column_stack([np.full(N_KNOWN, np.log(400.0)), log_volume]) for key in QD_KEYS}})   # 400 mg a day, fed or fasted alike
for driver in DRIVERS:                                                        # the eight PK/PD models
    for version in ["delivered", "nominal"]:                                  # 400 mg arm at 77% or 100%
        raw_driver = np.array([arm_drivers[(version, arm)][driver] for arm in arm_of_patient])   # each patient's arm-level driver value
        models.append({"name": f"{DRIVER_LABEL[driver]} ({version} dose) + lesion size", "family": "PK/PD", "driver": driver, "version": version,   # add this row to the list
                       "raw": np.column_stack([raw_driver, log_volume]),
                       "raw_qd": {key: np.column_stack([np.full(N_KNOWN, qd_drivers[key][driver]), log_volume]) for key in QD_KEYS}})
print(f"{len(models)} regression models:", [m["name"] for m in models])        # show the result as a sentence

# %% [markdown]
# ### A4d. How well does each model predict patients it has not seen, and is it calibrated?
#
# **Toy example: leaving one out.** Take five numbers: 2, 4, 5, 7, 12. Predict each from the average of the other four:
# the 12 is predicted as 4.5 (a miss of 7.5), the 5 as 6.25 (a miss of 1.25). The typical miss over all five is an honest
# measure of how well "the average" predicts a *new* number, because each number was hidden when it was predicted.
#
# Three tests are run on every model:
#
# 1. **Leave one patient out.** Fit on 19 patients, predict the 20th, repeat. Reports the typical miss in shrinkage.
# 2. **Leave one arm out.** Fit on two dose arms, predict how many patients respond in the third. This is the harder
#    and more relevant test, because the once-daily forecast is about a regimen nobody in the data received.
# 3. **Calibration.** Does the model, asked about the very patients it was fitted on, expect the 12 responders that
#    were observed? **Toy example:** a forecaster who says "70% chance of rain" on 20 days expects 14 wet days. If only
#    12 are wet, the forecasts ran a little high. One simple repair is to shift every forecast down by the same amount
#    until the expected total is 12. That is *recalibration*.
#
# In every refit, the inputs are centred and scaled using only the patients the model is allowed to see.

# %%
# Toy example in code: leave one out
toy_numbers = np.array([2.0, 4.0, 5.0, 7.0, 12.0])                            # five observations
toy_misses = [toy_numbers[i] - np.delete(toy_numbers, i).mean() for i in range(5)]   # each one minus the average of the other four
print("Toy: leave-one-out misses", np.round(toy_misses, 2), "-> typical miss", round(float(np.sqrt(np.mean(np.square(toy_misses)))), 2))   # show the toy's result

# ---- The three tests, for every model ---------------------------------------------------------------------------
candidate_shifts = np.linspace(-0.3, 0.6, 901)                                # recalibration shifts to try (in shrinkage units)
for model in models:                                                          # one model at a time
    raw = model["raw"]                                                        # its inputs for the 20 patients

    # ---- fit on all 20 patients ----
    centre, spread = raw.mean(axis=0), raw.std(axis=0)                        # centre and scale of each input
    X = np.column_stack([np.ones(N_KNOWN), (raw - centre) / spread])          # a column of ones, then the scaled inputs
    estimate, covariance, noise_shape, noise_scale = fit_line(X, shrinkage)   # the fit
    model.update({"centre": centre, "spread": spread, "X": X, "estimate": estimate, "covariance": covariance,
                  "noise_shape": noise_shape, "noise_scale": noise_scale})    # keep everything for later sections

    # ---- test 3, calibration: how many of the 20 does the model expect to respond? ----
    expected = X @ estimate                                                   # expected shrinkage of each patient
    forecast_sd = np.array([np.sqrt(noise_scale / noise_shape * (1 + X[i] @ covariance @ X[i])) for i in range(N_KNOWN)])   # forecast spread per patient
    chance = student_t.sf(RESPONSE_CUT, df=2 * noise_shape, loc=expected, scale=forecast_sd)   # each patient's chance of a response
    model["expected_in_sample"] = chance.sum()                                # expected number of responders among the 20
    simulated_counts = (rng.random((10000, N_KNOWN)) < chance).sum(axis=1)    # 10,000 simulated sets of 20 patients
    model["chance_of_12_or_fewer"] = np.mean(simulated_counts <= observed_responders)   # how surprising is the observed 12?
    expected_by_shift = [student_t.sf(RESPONSE_CUT + s, df=2 * noise_shape, loc=expected, scale=forecast_sd).sum() for s in candidate_shifts]   # expected responders for each candidate shift of the response line
    model["shift"] = candidate_shifts[np.argmin(np.abs(np.array(expected_by_shift) - observed_responders))]   # the shift that gives exactly 12

    # ---- test 1: leave one patient out ----
    hidden_prediction = np.zeros(N_KNOWN)                                     # the model's prediction for each patient while hidden
    for left_out in range(N_KNOWN):                                           # hide each patient in turn
        keep = np.arange(N_KNOWN) != left_out                                 # the other 19
        X_fold = np.column_stack([np.ones(N_KNOWN), (raw - raw[keep].mean(axis=0)) / raw[keep].std(axis=0)])   # scaled using the 19 only
        estimate_fold, _, _, _ = fit_line(X_fold[keep], shrinkage[keep])      # fit on the 19
        hidden_prediction[left_out] = X_fold[left_out] @ estimate_fold        # predict the hidden patient
    model["loo_prediction"] = hidden_prediction                               # keep for the chart
    model["loo_miss"] = np.sqrt(np.mean((shrinkage - hidden_prediction) ** 2))   # typical miss
    model["loo_residual"] = shrinkage - hidden_prediction                     # each patient's miss while hidden ("residual"), reused below

    # ---- test 3 again, with borrowed residuals instead of a bell curve (explained after the table) ----
    borrowed = expected[:, None] + model["loo_residual"][None, :]             # every patient's expected shrinkage plus every observed miss
    model["expected_in_sample_borrowed"] = (borrowed >= RESPONSE_CUT).mean(axis=1).sum()   # expected responders among the 20

    # ---- test 2: leave one arm out ----
    model["arm_expected"] = {}                                                # held-out arm -> expected responders (bell curve, as fitted)
    model["arm_expected_recalibrated"] = {}                                   # the same with the response bar raised (shift found on the two visible arms)
    model["arm_expected_borrowed"] = {}                                       # the same with borrowed residuals (from the two visible arms)
    for held_out in ARMS:                                                     # hide each arm in turn
        train = arm_of_patient != held_out                                    # patients in the other two arms
        X_fold = np.column_stack([np.ones(N_KNOWN), (raw - raw[train].mean(axis=0)) / raw[train].std(axis=0)])   # scaled using those only
        estimate_fold, covariance_fold, shape_fold, scale_fold = fit_line(X_fold[train], shrinkage[train])     # fit on two arms
        expected_fold = X_fold @ estimate_fold                                # expected shrinkage of all 20 under this fit
        sd_fold = np.array([np.sqrt(scale_fold / shape_fold * (1 + X_fold[i] @ covariance_fold @ X_fold[i])) for i in range(N_KNOWN)])   # forecast spread
        model["arm_expected"][held_out] = student_t.sf(RESPONSE_CUT, df=2 * shape_fold, loc=expected_fold[~train], scale=sd_fold[~train]).sum()   # the hidden arm's expected responders, from the fit to the other two arms
        seen_by_shift = [student_t.sf(RESPONSE_CUT + s, df=2 * shape_fold, loc=expected_fold[train], scale=sd_fold[train]).sum() for s in candidate_shifts]   # expected responders in the fitted arms, for each candidate shift
        shift_fold = candidate_shifts[np.argmin(np.abs(np.array(seen_by_shift) - week12_response[train].sum()))]   # the shift that matches the visible arms
        model["arm_expected_recalibrated"][held_out] = student_t.sf(RESPONSE_CUT + shift_fold, df=2 * shape_fold, loc=expected_fold[~train], scale=sd_fold[~train]).sum()   # ... the same with the recalibration shift
        residual_fold = (shrinkage - expected_fold)[train]                    # the visible patients' distances from the line
        model["arm_expected_borrowed"][held_out] = (expected_fold[~train][:, None] + residual_fold[None, :] >= RESPONSE_CUT).mean(axis=1).sum()   # ... and with borrowed residuals
    observed_by_arm = {arm: int(week12_response[arm_of_patient == arm].sum()) for arm in ARMS}   # 2, 6 and 4
    model["arm_miss"] = np.mean([abs(model["arm_expected"][arm] - observed_by_arm[arm]) for arm in ARMS])   # average miss in patients
    model["arm_miss_recalibrated"] = np.mean([abs(model["arm_expected_recalibrated"][arm] - observed_by_arm[arm]) for arm in ARMS])   # average miss in responders per hidden arm, recalibrated
    model["arm_miss_borrowed"] = np.mean([abs(model["arm_expected_borrowed"][arm] - observed_by_arm[arm]) for arm in ARMS])   # ... and with borrowed residuals

validation_table = pd.DataFrame([{
    "model": m["name"], "family": m["family"],
    "leave-one-patient-out miss": m["loo_miss"],
    "held-out 100 mg (observed 2)": m["arm_expected"][100], "held-out 300 mg (observed 6)": m["arm_expected"][300],
    "held-out 400 mg (observed 4)": m["arm_expected"][400], "leave-one-arm-out miss (patients)": m["arm_miss"],
    "expects among the 20 (observed 12)": m["expected_in_sample"], "chance of 12 or fewer (%)": m["chance_of_12_or_fewer"] * 100,
    "recalibration shift": m["shift"]} for m in models])                      # one row per model
display(validation_table.round({"leave-one-patient-out miss": 3, "held-out 100 mg (observed 2)": 1, "held-out 300 mg (observed 6)": 1,   # show the table
                                "held-out 400 mg (observed 4)": 1, "leave-one-arm-out miss (patients)": 2,
                                "expects among the 20 (observed 12)": 1, "chance of 12 or fewer (%)": 0, "recalibration shift": 3}))

# %%
# ---- PLOT A4.4: leave-one-patient-out miss, every model -------------------------------------------------------------
plot_legend = ("one bar per model: the typical miss when each patient in turn is hidden, the model is fitted to the "
               "other 19, and the hidden patient is predicted (lower is better). Adding lesion size helps; adding "
               "exposure on top helps a little more. The differences are small.")   # the legend, printed under the chart
# Chart type: horizontal bars, coloured by family. Alternatives: dots; a table.
family_color = {"No exposure": GREY, "Dose only": TEAL, "PK/PD": PLUM}        # one colour per family
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.6))                 # one chart, taller for 11 rows
positions = np.arange(len(models))                                            # one row per model
ax.barh(positions, validation_table["leave-one-patient-out miss"], height=BAR_SIZE,
        color=[family_color[m["family"]] for m in models])                    # the bars
for position, value in zip(positions, validation_table["leave-one-patient-out miss"]):   # value labels
    ax.text(value + 0.002, position, f"{value:.3f}", color=INK, fontsize=NOTE_SIZE, va="center")   # a label written on the chart
ax.set_yticks(positions)                                                      # one tick per model
ax.set_yticklabels(validation_table["model"])                                 # model names
ax.invert_yaxis()                                                             # first model on top
ax.set_xlim(0.30, 0.40)                                                       # zoomed in: the differences are small
for family, colour in family_color.items():                                   # empty bars, only to create legend entries
    ax.barh([0], [0], color=colour, label=family)                              # horizontal bars
ax.set_xlabel("Typical miss on a hidden patient (lower is better)")           # x-axis title
ax.set_title("Leave one patient out: every model")                            # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower right")                                                  # the three families
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.4", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A4.5: hidden patients: predicted against observed shrinkage -------------------------------------------------
plot_legend = ('each dot is a patient, predicted while hidden. A perfect model would put every dot on the diagonal. '
               'The predictions span about 0.2 to 0.75 while the patients span -0.06 to 1.2, and the dots are widely '
               'scattered: most of what separates one patient from another is not explained by arm exposure and '
               'lesion size.')   # the legend, printed under the chart
# Chart type: scatter with a diagonal. Alternatives: bars of each patient's miss.
example = [m for m in models if m["name"].startswith("Average level (delivered")][0]   # the average-level PK/PD model
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot([-0.1, 1.3], [-0.1, 1.3], color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the diagonal: prediction = outcome
for arm in ARMS:                                                              # dots, one colour per arm
    in_arm = arm_of_patient == arm                                            # patients in this arm
    ax.plot(example["loo_prediction"][in_arm], shrinkage[in_arm], MARKER, color=COLOR_ARM[arm], label=f"{arm} mg BID")   # draw a line or dots
ax.axhline(RESPONSE_CUT, color=GREY, linestyle=":", linewidth=THIN_LINE)      # the response threshold
ax.set_xlim(0.0, 0.8)                                                         # x-axis range
ax.set_xlabel("Shrinkage predicted while the patient was hidden (average-level PK/PD model)")   # x-axis title
ax.set_ylabel("Shrinkage observed at week 12")                                # y-axis title
ax.set_title("Leave one patient out: predicted against observed")             # chart title
ax.legend(loc="upper left")                                                   # arm colours
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.5", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A4.6: leave one arm out: expected against observed responders ----------------------------------------------
plot_legend = ("for each arm left out in turn, the number of responders that each model, fitted to the other two "
               "arms, expects in the hidden arm (marks), against the number observed. No model predicts a hidden arm "
               "well: all expect too many responders at 100 mg and too few at 300 mg.")   # the legend, printed under the chart
# Chart type: dots, one group per hidden arm. Alternatives: grouped bars; a table.
pkpd_models = [m for m in models if m["family"] == "PK/PD"]                   # the eight PK/PD models
series = [("Lesion size only", [models[1]["arm_expected"][arm] for arm in ARMS], GREY),
          ("Daily dose + lesion size", [models[2]["arm_expected"][arm] for arm in ARMS], TEAL),
          ("PK/PD (average of 8 models)", [np.mean([m["arm_expected"][arm] for m in pkpd_models]) for arm in ARMS], PLUM)]   # (label, values, colour)
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
positions = np.arange(3)                                                      # three hidden arms
for offset, (label, values, colour) in zip([-0.15, 0.0, 0.15], series):       # three models, nudged apart
    ax.plot(positions + offset, values, MARKER, color=colour, label=label)    # expected responders
ax.plot(positions + 0.3, [observed_by_arm[arm] for arm in ARMS], "D", color=INK, label="Observed")   # what actually happened
ax.set_xticks(positions)                                                      # one tick per arm
ax.set_xticklabels([f"{arm} mg BID hidden\n({int(np.sum(arm_of_patient == arm))} patients)" for arm in ARMS])   # arm labels
ax.set_xlim(-0.5, 2.6)                                                        # room at both ends
ax.set_ylim(0, 7.5)                                                           # y-axis range
ax.set_ylabel("Responders in the hidden arm")                                 # y-axis title
ax.set_title("Leave one arm out: what each model expected, and what happened")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
ax.legend(loc="lower right")                                                  # which mark is which
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.6", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading the two tests.** On single hidden patients the PK/PD models are marginally best on average (a typical miss of
# 0.328 against 0.334 for lesion size alone), a difference far too small to matter. On hidden arms every model
# does poorly, and the lesion-size-only model does least badly: the PK/PD and dose models are thrown furthest when the
# 100 mg arm is hidden, because they must then extrapolate *below* the doses they saw. The one test that resembles the
# once-daily question, a hidden arm *inside* the tested range (300 mg), is the one where PK/PD is least wrong, but it
# still expects 4.4 responders against 6.
#
# The reviewer's conclusion stands: the clinical data cannot establish a reliable exposure-response relationship.
# The PK/PD model is kept for what only it can do (say something about food and schedule), but its forecast is reported
# next to the simpler models, and every model's skill on these tests is shown beside its forecast.
#
# **Calibration.** Every regression model expects about 14 of the 20 patients to respond; 12 did.

# %%
# ---- PLOT A4.7: why the regression models expect about 14 responders -------------------------------------------------
plot_legend = ("a histogram of the week-12 shrinkage of the 20 patients (horizontal axis, log scale: 0.223 = 20% "
               "smaller, 0.69 = 50% smaller), with a bell curve of the same mean and spread and the response "
               "threshold (vertical line). Eight patients sit in a tight group just short of the line while the "
               "twelve responders are spread out; the smooth bell curve puts some of that tight group over the line.")   # the legend, printed under the chart
# Chart type: histogram with the fitted bell curve. Alternatives: a strip of dots.
bins = np.arange(-0.2, 1.41, 0.1)                                             # bins of 0.1 shrinkage units
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.hist(shrinkage, bins=bins, color=PLUM, label="20 patients")                # the patients
curve_x = np.linspace(-0.6, 1.6, 300)                                         # values to draw the bell curve over
ax.plot(curve_x, norm.pdf(curve_x, shrinkage.mean(), shrinkage.std(ddof=1)) * N_KNOWN * 0.1, color=INK, label="Bell curve with the same mean and spread")   # draw a line or dots
ax.axvline(RESPONSE_CUT, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response threshold
ax.text(RESPONSE_CUT - 0.02, 4.6, "20% response line", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name it
ax.set_ylim(0, 5)                                                             # y-axis range
ax.set_xlabel("Shrinkage at week 12 (log scale; 0.223 = 20% smaller, 0.69 = 50% smaller)")   # x-axis title
ax.set_ylabel("Patients")                                                     # y-axis title
ax.set_title("Week-12 shrinkage of the 20 patients against a bell curve")     # chart title
ax.legend(loc="upper right")                                                  # which mark is which
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.7", plot_legend, plot_source)                                                              # draw the chart (and save a copy)
print(f"Bell curve with the patients' mean and spread: {norm.sf(RESPONSE_CUT, shrinkage.mean(), shrinkage.std(ddof=1)) * 100:.0f}% above the line; observed {observed_responders}/20 = 60%")   # show the result as a sentence

# %%
# ---- PLOT A4.8: is 12 of 20 surprising for the PK/PD model? ---------------------------------------------------------
plot_legend = ("one bar per possible number of responders among the 20 scanned patients, over 10,000 simulated "
               "repeats of the average-level PK/PD model (the luck of the draw for each patient). The gold bar is "
               "the observed 12, on the low side but well within the range.")   # the legend, printed under the chart
# Chart type: bars of simulated counts with the observed count highlighted. Alternatives: a cumulative curve.
example = pkpd_models[0]                                                      # the average-level model, delivered dose
expected = example["X"] @ example["estimate"]                                 # expected shrinkage of each patient
forecast_sd = np.array([np.sqrt(example["noise_scale"] / example["noise_shape"] * (1 + example["X"][i] @ example["covariance"] @ example["X"][i]))
                        for i in range(N_KNOWN)])                             # forecast spread per patient
chance = student_t.sf(RESPONSE_CUT, df=2 * example["noise_shape"], loc=expected, scale=forecast_sd)   # each patient's chance
simulated_counts = (rng.random((10000, N_KNOWN)) < chance).sum(axis=1)        # 10,000 simulated sets of 20 patients
values = np.arange(6, 21)                                                     # counts to show
share = [np.mean(simulated_counts == v) * 100 for v in values]                # % of repeats giving each count
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(values, share, width=BAR_SIZE, color=[COLOR_HIGHLIGHT if v == observed_responders else PLUM for v in values])   # the bars; gold = observed
ax.text(observed_responders, share[observed_responders - 6] + 0.6, "observed", color=INK, fontsize=NOTE_SIZE, ha="center")   # name the gold bar
ax.set_xticks(values)                                                         # a tick for every count
ax.set_xlabel("Responders among the 20 scanned patients")                     # x-axis title
ax.set_ylabel("Simulated repeats (%)")                                        # y-axis title
ax.set_title(f"The model expects {chance.sum():.1f} responders among the 20; 12 were seen")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.8", plot_legend, plot_source)                                                              # draw the chart (and save a copy)
print(f"Chance of seeing 12 or fewer if the model were exactly right: {np.mean(simulated_counts <= observed_responders) * 100:.0f}%")   # show the result as a sentence

# %% [markdown]
# **What to make of it.** A gap of two patients in twenty is not proof of bias: if the model were exactly right, 12 or
# fewer responders would still turn up about one time in five. But the direction has a visible cause (the tight group
# just short of the line), and the reviewer asked for it to be investigated rather than only patched.
#
# ### 4d (continued). Where the gap comes from, and three ways to repair it
#
# The regression predicts *how much* a lesion shrinks, then asks how often that lands past the 20% line. To do so it
# assumes that patients scatter around the fitted line in a symmetric **bell curve**. If the real scatter is lopsided,
# the model can be right about the average shrinkage and still wrong about the share of responders.
#
# **Toy example: lopsided misses.** Six patients are all predicted to shrink by 0.30 (log scale; the response line is
# 0.223). Their actual misses are -0.30, -0.25, -0.20, -0.15, +0.10 and +0.80: four fall a little short and one
# overshoots a lot. The misses average zero, so the prediction is right on average. A bell curve with the same spread
# says 58% of such patients respond. Counting directly, only the two patients with misses above -0.077 do: 33%.

# %%
# Toy example in code
toy_prediction = 0.30                                                         # predicted shrinkage of every toy patient
toy_miss = np.array([-0.30, -0.25, -0.20, -0.15, 0.10, 0.80])                 # actual minus predicted ("residuals"); they average zero
toy_spread = np.sqrt(np.mean(toy_miss ** 2))                                  # their spread (standard deviation)
bell_answer = norm.sf(RESPONSE_CUT, loc=toy_prediction, scale=toy_spread)     # bell curve: chance of landing past the response line
count_answer = np.mean(toy_prediction + toy_miss >= RESPONSE_CUT)             # counting: share of the six that actually land past it
print(f"Toy: bell curve says {bell_answer * 100:.0f}% respond; counting the six misses says {count_answer * 100:.0f}%")   # show the toy's result

# ---- PLOT A4.9 (toy): a bell curve laid over lopsided misses ----------------------------------------------------------
plot_legend = ("six toy patients (dots) and a bell curve with the same centre and spread (horizontal "
               "axis: shrinkage, log scale). The vertical line is the response line, and the shaded part of the "
               "curve beyond it is the share that the bell curve puts past the line: far more than the dots do.")   # the legend, printed under the chart
# Chart type: curve with dots on the baseline. Alternatives: a histogram of the dots.
y_axis = np.linspace(-0.8, 1.6, 300)                                          # shrinkage values to draw the curve over
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(y_axis, norm.pdf(y_axis, toy_prediction, toy_spread), color=PLUM, label="Bell curve with the same centre and spread")   # the bell curve
ax.fill_between(y_axis, norm.pdf(y_axis, toy_prediction, toy_spread), where=y_axis >= RESPONSE_CUT, color=PLUM, alpha=BAND_ALPHA)   # its share past the line
ax.plot(toy_prediction + toy_miss, np.zeros(6), MARKER, color=INK, markersize=MARKER_SIZE + 2, clip_on=False, zorder=5, label="The six toy patients")   # draw a line or dots
ax.axvline(RESPONSE_CUT, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response line
ax.text(RESPONSE_CUT - 0.03, 0.55, "20% response line", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name it
ax.set_xlabel("Shrinkage (log scale)")                                        # x-axis title
ax.set_ylabel("Relative likelihood")                                          # y-axis title
ax.set_title(f"Toy example: bell curve says {bell_answer * 100:.0f}% respond, the dots say {count_answer * 100:.0f}%")   # chart title
ax.legend(loc="upper right")                                                  # which mark is which
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A4.9", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A4.10 and 4.11 (two charts): the real misses of the 20 patients, each measured while that patient was hidden ----
# What they show (two charts): the real misses under the intercept-only model, then under the lesion-size-only model.
# With no inputs the misses are lopsided, as in the toy: most patients a little short, a few far beyond. Once lesion
# size is in the model they are close to symmetric. Dots are coloured by dose arm.
# Chart type: curve with dots on the baseline. Alternatives: a histogram; a normal-probability plot.
for example in [models[0], models[1]]:                                        # intercept only, then lesion size only
    miss = example["loo_residual"]                                            # each patient's miss while hidden
    miss_axis = np.linspace(-1.0, 1.2, 300)                                   # misses to draw the curve over
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                   # a new single chart
    ax.plot(miss_axis, norm.pdf(miss_axis, 0, miss.std()), color=GREY, label="Bell curve with the same spread")   # what the regression assumes
    for arm in ARMS:                                                          # dots, one colour per arm
        in_arm = arm_of_patient == arm                                        # patients in this arm
        ax.plot(miss[in_arm], np.zeros(in_arm.sum()), MARKER, color=COLOR_ARM[arm], markersize=MARKER_SIZE + 2, clip_on=False, zorder=5, label=f"{arm} mg BID")   # draw a line or dots
    ax.axvline(0, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # zero: prediction exactly right
    ax.set_xlabel("Actual minus predicted shrinkage, patient hidden (log scale)")   # x-axis title
    ax.set_ylabel("Relative likelihood")                                      # y-axis title
    ax.set_title(f"{example['name']}: {np.sum(miss < 0)} of 20 fall short; median miss {np.median(miss):+.2f}")   # chart title
    ax.legend(loc="upper right")                                              # which mark is which
    plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
    plot_legend = (f"the real misses of the 20 patients under the {'intercept-only' if example is models[0] else 'lesion-size-only'} "
                   "model (actual minus predicted shrinkage, each measured while that patient was hidden; dots coloured "
                   "by arm), against the bell curve with the same spread that the regression assumes (grey). The "
                   "vertical line at zero is a prediction exactly right. "
                   + ("With no inputs the misses are lopsided: most patients a little short, a few far beyond."
                      if example is models[0] else
                      "With lesion size as the input, about half the patients fall short and the median miss is near zero."))   # the legend, printed under the chart
    show_plot("A4.10" if example is models[0] else "A4.11", plot_legend, plot_source)                         # draw the chart (and save a copy)
    print(f"{example['name']}: misses below zero {np.sum(miss < 0)} of 20 (a bell curve expects 10); median miss {np.median(miss):+.2f}; "   # show the result as a sentence
          f"largest shortfall {miss.min():+.2f}, largest overshoot {miss.max():+.2f}; expects {example['expected_in_sample_borrowed']:.1f} "
          f"responders among the 20 with borrowed misses, {example['expected_in_sample']:.1f} with the bell curve")

# Where the remaining gap sits (lesion-size-only model): the small-lesion half against the large-lesion half
example = models[1]                                                           # the lesion-size-only model
expected = example["X"] @ example["estimate"]                                 # each patient's expected shrinkage
chance_borrowed = (expected[:, None] + example["loo_residual"][None, :] >= RESPONSE_CUT).mean(axis=1)   # each patient's response chance with borrowed misses
small = log_volume < np.median(log_volume)                                    # the ten smallest lesions
for label, group in [("Ten smallest lesions", small), ("Ten largest lesions", ~small)]:   # the two halves
    print(f"{label}: expected responders {chance_borrowed[group].sum():.1f}, observed {int(week12_response.values[group].sum())}")   # show the result as a sentence

# %% [markdown]
# **How to read Plots A4.10 and A4.11** (The real misses of the 20 patients, each measured while that patient was hidden). What they show (two charts): the real misses under the intercept-only model, then under the lesion-size-only model. With no inputs the misses are lopsided, as in the toy: most patients a little short, a few far beyond. Once lesion size is in the model they are close to symmetric. Dots are coloured by dose arm.

# %% [markdown]
# **Three repairs**, all carried forward next to the model as fitted:
#
# 1. **Recalibrated.** Keep the bell curve but raise the response bar until the model expects exactly 12 of the 20
#    (the shift in the last column of the table above, about 0.1, as if a response needed a 27% reduction).
#    Simple, but it treats the symptom.
# 2. **Borrowed residuals** (the reviewer's "empirical residual" model). Keep the fitted line, drop the bell curve.
#    A new patient's shrinkage is the line's prediction plus a miss borrowed at random from the 20 real ones. The
#    response bar stays at 20%. Each miss is measured with its patient hidden, so no patient has pulled the line toward
#    itself. Twenty misses are a small sample, so how common each one is is treated as uncertain (the "ticket" idea
#    explained with a toy example in Section A5).
# 3. **Yes/no model.** Skip the shrinkage altogether and model "responded or not" directly:
#    `chance of response = 1 / (1 + exp(-(a + b x exposure + c x lesion size)))`, an S-shaped curve between 0 and 100%
#    (a *logistic regression*). The near misses cannot throw it, because it only sees which side of the line each
#    patient fell on. The price is that it ignores how deep the responses were.
#
# **Toy example: fitting by trying every candidate.** Start with one unknown, a response rate, after 2 responders in 7
# patients. Try every rate from 1% to 99%. A candidate rate r gives the observed result a chance of r x r x (1-r)^5.
# Candidates that make the observed result likelier get more weight. The weights trace the same curve as the *beta
# distribution* used for the count benchmarks in Section A4e. The yes/no model does the same with two or three unknowns
# (a, b, c) instead of one, on a grid of every combination, with a mild preference for slopes near zero.

# %%
def fit_yes_no(X, responded, grid):                                            # a small function, used below (what it does is in the next line)
    """Weigh every candidate in 'grid' (one row = one set of coefficients) by how well it explains who responded.
    X has one row per patient: a 1, then the scaled inputs. Returns one weight per candidate; the weights add up to 1."""
    chance = 1 / (1 + np.exp(-(grid @ X.T)))                                  # each candidate's chance of response for each patient
    log_fit = np.where(responded, np.log(chance), np.log(1 - chance)).sum(axis=1)   # log of the chance it gave to what actually happened
    log_prior = -0.5 * ((grid[:, 1:] / YES_NO_SLOPE_PRIOR) ** 2).sum(axis=1)  # mild preference for slopes near zero
    weight = np.exp(log_fit + log_prior - (log_fit + log_prior).max())        # back from logs (the best candidate gets weight 1 ...)
    return weight / weight.sum()                                              # ... then scaled so the weights add up to 1


# Toy example in code: one unknown rate, 2 responders in 7 patients
toy_rates = np.linspace(0.01, 0.99, 99)                                       # candidate response rates
toy_weight = toy_rates ** 2 * (1 - toy_rates) ** 5                            # chance each candidate gives to "2 of 7"
toy_weight = toy_weight / toy_weight.sum()                                    # scaled to add up to 1
print(f"Toy: after 2 of 7, the grid puts the rate at {np.sum(toy_rates * toy_weight) * 100:.0f}% on average "   # show the toy's result
      f"(the beta distribution says {beta_dist.mean(3, 6) * 100:.0f}%)")

# ---- PLOT A4.12 (toy): weights on a grid of candidate rates -------------------------------------------------------------
plot_legend = ("the weight that the data (2 of 7) give each candidate response rate on a grid (bars), with the exact "
               "beta curve for 2 of 7 drawn on the same scale (line). The grid weights trace the curve: trying every "
               "candidate is all that fitting means here.")   # the legend, printed under the chart
# Chart type: bars with a curve. Alternatives: the curve alone.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(toy_rates * 100, toy_weight, width=0.8, color=PLUM, label="Weight of each candidate rate")   # the grid weights
ax.plot(toy_rates * 100, beta_dist.pdf(toy_rates, 3, 6) / 100, color=GOLD, label="Beta curve for 2 of 7")   # the exact curve, same scale
ax.set_xlabel("Candidate response rate (%)")                                  # x-axis title
ax.set_ylabel("Weight")                                                       # y-axis title
ax.set_title("Toy example: fitting by weighing every candidate")              # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper right")                                                  # which mark is which
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A4.12", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- The yes/no models: one twin for the lesion-size-only model and one for each of the eight PK/PD models -------------
responded = week12_response.values                                            # True for the 12 week-12 responders
grid_values = np.linspace(-4, 4, YES_NO_GRID_POINTS)                          # candidate values for each coefficient
yes_no_models = []                                                            # every yes/no model, as a dictionary
for twin in [models[1]] + pkpd_models:                                        # the regression model whose inputs it shares
    X = twin["X"]                                                             # a 1, then the same scaled inputs as the twin
    grid = np.array(list(itertools.product(grid_values, repeat=X.shape[1])))  # every combination of candidate values (one row each)
    weight = fit_yes_no(X, responded, grid)                                   # how plausible each combination is
    chance = 1 / (1 + np.exp(-(grid @ X.T)))                                  # each combination's chance of response for each of the 20
    yes_no = {"name": "Yes/no: " + twin["name"], "twin": twin, "grid": grid, "weight": weight,
              "expected_in_sample": (weight @ chance).sum(),                  # expected responders among the 20 (calibration)
              "arm_expected": {}}                                             # held-out arm -> expected responders
    for held_out in ARMS:                                                     # the hidden-arm test, as for the regression models
        train = arm_of_patient != held_out                                    # patients in the other two arms
        raw = twin["raw"]                                                     # unscaled inputs
        X_fold = np.column_stack([np.ones(N_KNOWN), (raw - raw[train].mean(axis=0)) / raw[train].std(axis=0)])   # scaled using those only
        weight_fold = fit_yes_no(X_fold[train], responded[train], grid)       # fit on two arms
        yes_no["arm_expected"][held_out] = (weight_fold @ (1 / (1 + np.exp(-(grid @ X_fold[~train].T))))).sum()   # expected responders in the hidden arm
    yes_no["arm_miss"] = np.mean([abs(yes_no["arm_expected"][arm] - observed_by_arm[arm]) for arm in ARMS])   # average miss in patients
    yes_no_models.append(yes_no)                                              # keep it
yes_no_lesion, yes_no_pkpd = yes_no_models[0], yes_no_models[1:]              # short names: the lesion-size twin and the eight PK/PD twins

# ---- The four approaches side by side ---------------------------------------------------------------------------------
APPROACHES = ["Bell curve, as fitted", "Bell curve, recalibrated", "Borrowed residuals", "Yes/no model"]   # in this order everywhere
pooled_arm_expected = {arm: week12_response[arm_of_patient != arm].mean() * np.sum(arm_of_patient == arm) for arm in ARMS}   # pooled count: other arms' rate
pooled_arm_miss = np.mean([abs(pooled_arm_expected[arm] - observed_by_arm[arm]) for arm in ARMS])   # its hidden-arm miss
rows = []                                                                     # start an empty list of table rows
for family, members, twins in [("Intercept only", [models[0]], None), ("Lesion size only", [models[1]], [yes_no_lesion]),
                               ("PK/PD (average of 8)", pkpd_models, yes_no_pkpd)]:   # (family, regression models, yes/no twins)
    values = {"Bell curve, as fitted": (np.mean([m["expected_in_sample"] for m in members]), np.mean([m["arm_miss"] for m in members])),
              "Bell curve, recalibrated": (float(observed_responders), np.mean([m["arm_miss_recalibrated"] for m in members])),   # 12 by construction
              "Borrowed residuals": (np.mean([m["expected_in_sample_borrowed"] for m in members]), np.mean([m["arm_miss_borrowed"] for m in members])),
              "Yes/no model": (np.mean([t["expected_in_sample"] for t in twins]), np.mean([t["arm_miss"] for t in twins])) if twins
                              else (observed_responders * 1.0, pooled_arm_miss)}   # intercept only: the yes/no twin is the pooled count
    for approach in APPROACHES:                                               # one row per family and approach
        rows.append({"model family": family, "approach": approach, "expects among the 20 (observed 12)": values[approach][0],   # add this row to the list
                     "hidden-arm miss (patients)": values[approach][1]})
approach_table = pd.DataFrame(rows)                                           # collect into a table
display(approach_table.round(1))                                              # show it

# %%
# ---- PLOT A4.13: does each approach expect the 12 responders that were seen? --------------------------------------------
plot_legend = ("one bar per approach: the number of responders among the 20 scanned patients that the approach "
               "expects, against the 12 observed (horizontal line). The bell curve as fitted expects about 14; "
               "recalibration gives 12 by construction, and the yes/no model by design. Borrowed residuals close the "
               "gap only for the intercept-only model; with inputs they still expect 13.5.")   # the legend, printed under the chart
# Chart type: grouped bars with a reference line. Alternatives: dots; the table above.
approach_color = {"Bell curve, as fitted": COLOR_AS_FITTED, "Bell curve, recalibrated": COLOR_RECALIBRATED,
                  "Borrowed residuals": COLOR_BORROWED, "Yes/no model": COLOR_YES_NO}   # one colour per approach
families = ["Intercept only", "Lesion size only", "PK/PD (average of 8)"]     # three groups of bars
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for index, approach in enumerate(APPROACHES):                                 # four bars per group
    heights = [approach_table[(approach_table["model family"] == f) & (approach_table["approach"] == approach)]["expects among the 20 (observed 12)"].iloc[0]
               for f in families]                                             # this approach's value in each family
    ax.bar(np.arange(3) + (index - 1.5) * 0.2, heights, width=0.18, color=approach_color[approach], label=approach)   # the bars
ax.axhline(observed_responders, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the 12 observed
ax.text(-0.48, observed_responders - 0.3, "12 observed", color=INK_SOFT, fontsize=NOTE_SIZE, ha="left")   # name the line
ax.set_xticks(np.arange(3))                                                   # one tick per family
ax.set_xticklabels(families)                                                  # family names
ax.set_ylim(10, 15.5)                                                         # zoomed in: the differences are one or two patients
ax.set_ylabel("Responders the model expects among the 20")                    # y-axis title
ax.set_title("Calibration: responders each approach expects among the 20")    # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper center", ncol=2)                                         # which bar is which
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.13", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A4.14: the hidden-arm test under each approach ------------------------------------------------------------------
plot_legend = ("one bar per approach: how far off it is, on average, when asked how many patients respond in an arm "
               "it has not seen (the hidden-arm test, in patients). No approach makes the exposure models pass this "
               "test; the repairs fix calibration, not the dose pattern.")   # the legend, printed under the chart
# Chart type: grouped bars. Alternatives: dots; the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for index, approach in enumerate(APPROACHES):                                 # four bars per group
    heights = [approach_table[(approach_table["model family"] == f) & (approach_table["approach"] == approach)]["hidden-arm miss (patients)"].iloc[0]
               for f in families]                                             # this approach's miss in each family
    ax.bar(np.arange(3) + (index - 1.5) * 0.2, heights, width=0.18, color=approach_color[approach], label=approach)   # the bars
ax.set_xticks(np.arange(3))                                                   # one tick per family
ax.set_xticklabels(families)                                                  # family names
ax.set_ylim(0, 4)                                                             # room for the legend
ax.set_ylabel("Average miss per hidden arm (patients)")                       # y-axis title
ax.set_title("Hidden-arm test: the repairs do not rescue the exposure models")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper left", ncol=2)                                           # which bar is which
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.14", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A4.15: the yes/no model's fitted S-curve against the average blood level --------------------------------------
plot_legend = ("the chance of a week-12 response (vertical axis) against the arm's average blood level (horizontal "
               "axis, log scale), from the yes/no model with the dose as delivered, for a lesion of typical size. "
               "The band holds the middle 80% of plausible curves; the dots are the three arms' observed rates, and "
               "the vertical line marks 400 mg once daily with food.")   # the legend, printed under the chart
# Chart type: line with a band and dots. Alternatives: one thin line per plausible curve.
example = yes_no_pkpd[0]                                                      # the yes/no twin of the average-level model (delivered dose)
twin = example["twin"]                                                        # its regression twin (for centre and scale)
level_axis = np.linspace(np.log(1200), np.log(8000), 60)                      # log average levels to draw over
scaled_level = (level_axis - twin["centre"][0]) / twin["spread"][0]           # scaled like the model's input
picks = rng.choice(len(example["grid"]), size=3000, p=example["weight"])      # 3,000 plausible coefficient sets, drawn by weight
curves = 1 / (1 + np.exp(-(example["grid"][picks, 0][:, None] + example["grid"][picks, 1][:, None] * scaled_level[None, :])))   # lesion size at its average
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.fill_between(np.exp(level_axis), np.percentile(curves, 10, axis=0) * 100, np.percentile(curves, 90, axis=0) * 100, color=COLOR_MODEL, alpha=BAND_ALPHA,
                label="80% of plausible curves")                              # the band
ax.plot(np.exp(level_axis), curves.mean(axis=0) * 100, color=COLOR_MODEL, label="Yes/no model")   # the average curve
for arm in ARMS:                                                              # the three arms' observed rates
    arm_level = arm_drivers[("delivered", arm)]["log_mean"]                   # this arm's log average level
    in_arm = arm_of_patient == arm                                            # patients in this arm
    ax.plot(np.exp(arm_level), week12_response[in_arm].mean() * 100, MARKER, color=COLOR_ARM[arm], markersize=MARKER_SIZE + 2,   # draw a line or dots
            label=f"{arm} mg BID: {int(week12_response[in_arm].sum())} of {int(in_arm.sum())}")
qd_level = np.mean([qd_drivers[(recon, "fed")]["log_mean"] for recon in RECONS])   # 400 mg once daily with food (average of the reconstructions)
ax.axvline(np.exp(qd_level), color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # mark it
ax.text(np.exp(qd_level) * 1.03, 4, "400 mg QD\nwith food", color=INK_SOFT, fontsize=NOTE_SIZE)   # name it
ax.set_xscale("log")                                                          # log x-axis: the model works on log levels
ax.set_xticks([1500, 2500, 4000, 6000, 8000])                                 # readable ticks
ax.set_xticklabels(["1,500", "2,500", "4,000", "6,000", "8,000"])             # as plain numbers
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on the small in-between ticks
ax.set_ylim(0, 105)                                                           # y-axis range
ax.set_xlabel("Average blood level of the arm (ng/mL, log scale)")            # x-axis title
ax.set_ylabel("Chance of a week-12 response (%)")                             # y-axis title
ax.set_title("Yes/no model: response chance against average level")           # chart title
ax.legend(loc="lower right")                                                  # which mark is which
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.15", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.** The reviewer's question was whether the gap comes from the *shape* of the scatter rather than
# from a biased exposure-response line. The answer is: only partly.
#
# * *For the simplest model, yes.* With no inputs, the 20 outcomes are lopsided (most patients a little below the
#   average, a few far above), and replacing the bell curve by the real misses removes the gap (11 to 12 expected).
# * *Once lesion size is in the model, mostly no.* The real misses are then fairly symmetric (10 of 20 on each side),
#   and borrowing them still gives 13.5 expected responders against 12 seen. The remaining gap sits in the small-lesion
#   half of the patients, where the model expects 8.3 responders and 7 were seen: P01, P03 and P06 had small lesions,
#   were expected to respond, and did not. One or two patients out of twenty is well within chance.
# * *The yes/no model is calibrated by design*, and recalibration by construction. Neither tells us why.
# * *No repair rescues the exposure models.* On the hidden-arm test every approach still misses by about three patients
#   per arm when an exposure term is included. The dose pattern (2 of 7, 6 of 6, 4 of 7) stays irregular.
#
# So there is no single "right" repair. All four approaches are carried into the once-daily forecast, and the spread
# between them (roughly 59% to 70%) is reported as what it is: uncertainty the data cannot resolve.
# %% [markdown]
# ### A4e. What each model predicts for 400 mg once daily, fed and fasted
#
# For every regression model: draw 2,000 plausible versions of the fitted line, and for each one work out the chance that
# a new once-daily patient shrinks by 20% or more at week 12. A new patient's lesion size is unknown, so the chance is
# averaged over the 20 known lesion sizes. PK/PD models do this for each of the four reconstructions of the once-daily day.
#
# Each regression forecast is produced three ways (Section A4d): **as fitted** (bell curve), **recalibrated** (bell curve,
# raised bar) and with **borrowed residuals** (the real misses instead of a bell curve). Each of those also exists with
# a **whole-arm shift** (used only in Section A4i: in Part 1 each arm ended up above or below its fitted line as a
# group, and the once-daily cohort may do the same). The **yes/no models** give one forecast each.
#
# Only models with an exposure term can tell fed from fasted. The other models give the same forecast for both.

# %% [markdown]
# **How the ranges here are made.** Each
# forecast is the average over the 2,000 plausible lines (or curves) drawn for its model, and its 80% range is the middle
# 80% of them. Benchmarks that are only counts (for example 2 of 7 on 100 mg) get a beta curve of plausible rates: start
# from "every rate equally likely" (for a single arm, pulled gently toward the rate of all 20 patients, `ARM_PRIOR`) and
# update it with the count; their 80% range is the middle 80% of that curve.

# %%
KINDS = ["as fitted", "recalibrated", "borrowed residuals",
         "as fitted, arm shift", "recalibrated, arm shift", "borrowed residuals, arm shift"]   # the versions of every regression forecast
for model in models:                                                          # one regression model at a time
    variance = model["noise_scale"] / rng.gamma(model["noise_shape"], size=PD_DRAWS)             # plausible noise variances
    wiggle = rng.multivariate_normal(np.zeros(len(model["estimate"])), model["covariance"], size=PD_DRAWS)   # plausible coefficient errors
    coefficients = model["estimate"] + wiggle * np.sqrt(variance)[:, None]    # 2,000 plausible sets of coefficients
    noise_sd = np.sqrt(variance)[:, None]                                     # patient-to-patient scatter under each
    residual = shrinkage - model["X"] @ model["estimate"]                     # each patient's distance from the fitted line
    arm_shift = np.array([residual[arm_of_patient == arm].mean() for arm in ARMS])   # average distance of each arm
    arm_shift = arm_shift - arm_shift.mean()                                  # centred on zero
    shift_draw = rng.choice(arm_shift, size=(PD_DRAWS, 1))                    # give the once-daily cohort one of the three shifts, at random
    tickets = rng.dirichlet(np.ones(N_KNOWN), size=PD_DRAWS)                  # borrowed residuals: how common each of the 20 misses is (uncertain; see Section A5)
    misses = model["loo_residual"][None, None, :]                             # the 20 real misses, shaped so they can be added to every prediction
    model.update({"coefficients": coefficients, "noise_sd": noise_sd, "arm_shift": arm_shift})   # keep for later sections

    model["p"] = {}                                                           # (once-daily case, version) -> 2,000 response chances
    for key in QD_KEYS:                                                       # the eight once-daily cases
        X_qd = np.column_stack([np.ones(N_KNOWN), (model["raw_qd"][key] - model["centre"]) / model["spread"]])   # once-daily inputs, one row per known lesion size
        expected = coefficients @ X_qd.T                                      # expected shrinkage: 2,000 lines x 20 lesion sizes
        model["p"][(key, "as fitted")] = norm.sf((RESPONSE_CUT - expected) / noise_sd).mean(axis=1)                      # chance of 20% or more
        model["p"][(key, "recalibrated")] = norm.sf((RESPONSE_CUT + model["shift"] - expected) / noise_sd).mean(axis=1)   # with the raised bar
        model["p"][(key, "as fitted, arm shift")] = norm.sf((RESPONSE_CUT - expected - shift_draw) / noise_sd).mean(axis=1)   # chance of a response with a whole-arm shift added
        model["p"][(key, "recalibrated, arm shift")] = norm.sf((RESPONSE_CUT + model["shift"] - expected - shift_draw) / noise_sd).mean(axis=1)   # ... the same, recalibrated
        crosses = (expected[:, :, None] + misses >= RESPONSE_CUT).mean(axis=1)   # for each line and each borrowed miss: share of lesion sizes that respond
        model["p"][(key, "borrowed residuals")] = (crosses * tickets).sum(axis=1)   # averaged over the misses, weighted by their tickets
        crosses = ((expected + shift_draw)[:, :, None] + misses >= RESPONSE_CUT).mean(axis=1)   # the same with the whole-arm shift
        model["p"][(key, "borrowed residuals, arm shift")] = (crosses * tickets).sum(axis=1)   # ... the same, with borrowed residuals

# ---- The yes/no models: the same once-daily cases --------------------------------------------------------------------
for yes_no in yes_no_models:                                                  # one yes/no model at a time
    twin = yes_no["twin"]                                                     # its regression twin (same inputs, centre and scale)
    picks = rng.choice(len(yes_no["grid"]), size=PD_DRAWS, p=yes_no["weight"])   # 2,000 plausible coefficient sets, drawn by weight
    yes_no["p"] = {}                                                          # (once-daily case, version) -> 2,000 response chances
    for key in QD_KEYS:                                                       # the eight once-daily cases
        X_qd = np.column_stack([np.ones(N_KNOWN), (twin["raw_qd"][key] - twin["centre"]) / twin["spread"]])   # once-daily inputs, one row per lesion size
        chance = (1 / (1 + np.exp(-(yes_no["grid"][picks] @ X_qd.T)))).mean(axis=1)   # chance of response, averaged over lesion sizes
        for kind in KINDS:                                                    # a yes/no model has one version; store it under every name
            yes_no["p"][(key, kind)] = chance                                  # store this yes/no model's chance

# ---- Group the models for reporting: each PK/PD driver pools its delivered-dose and nominal-dose versions -------------
groups = {"Intercept only": [models[0]], "Lesion size only": [models[1]], "Daily dose + lesion size": [models[2]]}   # group name -> its models
for driver in DRIVERS:                                                        # one group per driver
    groups[f"PK/PD: {DRIVER_LABEL[driver].lower().replace('ic80', 'IC80')}"] = [m for m in pkpd_models if m["driver"] == driver]   # the regressions that use this driver
groups["PK/PD: all four drivers"] = pkpd_models                               # and one group with all eight PK/PD models
groups["Yes/no: lesion size only"] = [yes_no_lesion]                          # the yes/no models, grouped the same way
for driver in DRIVERS:                                                         # each exposure driver
    groups[f"Yes/no: {DRIVER_LABEL[driver].lower().replace('ic80', 'IC80')}"] = [y for y in yes_no_pkpd if y["twin"]["driver"] == driver]   # the yes/no models that use this driver
groups["Yes/no: all four drivers"] = yes_no_pkpd                               # all yes/no exposure models together

forecast = {}                                                                 # (group, food, version) -> pooled response chances
for name, members in groups.items():                                          # each group
    for food in ["fed", "fasted"]:                                            # each food state
        for kind in KINDS:                                                    # each version
            forecast[(name, food, kind)] = np.concatenate([m["p"][((recon, food), kind)] for m in members for recon in RECONS])   # pool the members' plausible chances, over the four rebuilds

# %% [markdown]
# **Two benchmarks that only count responders.** They ignore how much each lesion shrank, so they cannot be thrown by
# the tight group of near misses.
#
# **Toy example: how sure can a count be?** If 2 of 7 patients respond, the true response rate is unlikely to be exactly
# 29%. The **beta distribution** describes which rates are plausible: start from "any rate is equally likely", add the
# 2 responders and the 5 non-responders, and it gives a curve over rates from 0 to 100%. With 2 of 7 the curve is wide;
# with 20 of 70 (the same rate, ten times the data) it is narrow.

# %%
# Toy example in code
for responders, patients_seen in [(2, 7), (20, 70)]:                          # the same rate with little and with more data
    low, high = beta_dist.ppf([0.1, 0.9], responders + 1, patients_seen - responders + 1)   # 80% range of plausible rates
    print(f"Toy: {responders} of {patients_seen} responders -> the true rate is plausibly {low * 100:.0f}% to {high * 100:.0f}%")   # show the toy's result

# ---- PLOT A4.16 (toy): plausible response rates after 2 of 7, and after 20 of 70 ------------------------------------
plot_legend = ("two curves of plausible true response rates: after 2 of 7 (wide) and after 20 of 70 (narrow), each a "
               "beta curve (every rate equally likely, updated with the count). The observed rate is the same, 29%, "
               "but ten times as many patients pin it down far more tightly.")   # the legend, printed under the chart
# Chart type: two curves. Alternatives: two range bars.
rate_axis = np.linspace(0, 1, 300)                                            # response rates from 0 to 100%
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(rate_axis * 100, beta_dist.pdf(rate_axis, 3, 6), color=PLUM, label="After 2 of 7")        # wide curve
ax.plot(rate_axis * 100, beta_dist.pdf(rate_axis, 21, 51), color=GOLD, label="After 20 of 70")  # narrow curve
ax.set_xlabel("True response rate (%)")                                       # x-axis title
ax.set_ylabel("Relative plausibility")                                        # y-axis title
ax.set_title("Toy example: what a count says about the true rate")            # chart title
ax.legend(loc="upper right")                                                  # which curve is which
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A4.16", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- The two count benchmarks for once-daily dosing ------------------------------------------------------------
N_COUNT_DRAWS = 8000                                                          # plausible rates to draw for each benchmark
# 1. All arms pooled: 12 of 20 responded, whatever the dose.
count_pooled = rng.beta(observed_responders + 1, N_KNOWN - observed_responders + 1, size=N_COUNT_DRAWS)
# 2. Placed by dose: 400 mg a day sits between 100 mg BID (200 mg a day) and 300 mg BID (600 mg a day).
pooled_rate = observed_responders / N_KNOWN                                   # 60%
rate_100 = rng.beta(2 + ARM_PRIOR * pooled_rate, 5 + ARM_PRIOR * (1 - pooled_rate), size=N_COUNT_DRAWS)   # 100 mg BID: 2 of 7, pulled gently toward 60%
rate_300 = rng.beta(6 + ARM_PRIOR * pooled_rate, 0 + ARM_PRIOR * (1 - pooled_rate), size=N_COUNT_DRAWS)   # 300 mg BID: 6 of 6, pulled gently toward 60%
position = np.log(400 / 200) / np.log(600 / 200)                              # where 400 mg a day sits between 200 and 600 (log scale): 0.63
count_by_dose = (1 - position) * rate_100 + position * rate_300               # straight-line interpolation
for food in ["fed", "fasted"]:                                                # counts know nothing about food
    for kind in KINDS:                                                        # nor about recalibration or arm shifts
        forecast[("Count: all arms pooled", food, kind)] = count_pooled        # count benchmark: all arms pooled
        forecast[("Count: placed by dose", food, kind)] = count_by_dose        # count benchmark: placed by dose

# ---- One table: every model's forecast next to its skill on the hidden-patient and hidden-arm tests --------------
count_arm_miss = pooled_arm_miss                                              # pooled count on the hidden-arm test (from Section A4d)
REPORT_GROUPS = ["Intercept only", "Lesion size only", "Daily dose + lesion size", "PK/PD: average level", "PK/PD: trough level",
                 "PK/PD: pathway inhibition", "PK/PD: time above IC80", "Count: all arms pooled", "Count: placed by dose"]   # the rows of version 4
YES_NO_GROUPS = ["Yes/no: lesion size only", "Yes/no: average level", "Yes/no: trough level", "Yes/no: pathway inhibition", "Yes/no: time above IC80"]   # the yes/no groups, in chart order
rows = []                                                                     # start an empty list of table rows
difference = {}                                                               # group -> fed-minus-fasted chances as fitted (paired draws)
for name in REPORT_GROUPS + YES_NO_GROUPS:                                    # one row per model group
    fed = forecast[(name, "fed", "as fitted")] * 100                          # fed forecast (%)
    recal = forecast[(name, "fed", "recalibrated")] * 100                     # recalibrated fed forecast (%)
    borrowed = forecast[(name, "fed", "borrowed residuals")] * 100            # fed forecast with borrowed residuals (%)
    difference[name] = fed - forecast[(name, "fasted", "as fitted")] * 100    # same draws, so this is a paired difference
    members = groups.get(name, [])                                            # the models in this group (none for counts)
    is_regression = name in REPORT_GROUPS and not name.startswith("Count")    # only regressions have three versions
    sees_food = name.startswith("PK/PD") or (name.startswith("Yes/no") and "lesion" not in name)   # does the model have an exposure term?
    rows.append({"model": name,                                                # add this row to the list
                 "fed: as fitted, or the only version (%)": f"{fed.mean():.0f} ({np.percentile(fed, 10):.0f}-{np.percentile(fed, 90):.0f})",
                 "fed, recalibrated (%)": f"{recal.mean():.0f} ({np.percentile(recal, 10):.0f}-{np.percentile(recal, 90):.0f})" if is_regression else "",
                 "fed, borrowed residuals (%)": f"{borrowed.mean():.0f} ({np.percentile(borrowed, 10):.0f}-{np.percentile(borrowed, 90):.0f})" if is_regression else "",
                 "fed minus fasted (points)": f"{difference[name].mean():.0f} ({np.percentile(difference[name], 10):.0f} to {np.percentile(difference[name], 90):.0f})"
                                              if sees_food else "cannot tell",
                 "hidden-patient miss": round(np.mean([m["loo_miss"] for m in members]), 3) if is_regression else "",
                 "hidden-arm miss (patients)": round(np.mean([m["arm_miss"] for m in members]), 1) if members
                                               else (round(count_arm_miss, 1) if "pooled" in name else "")})
qd_model_table = pd.DataFrame(rows)                                           # collect into a table
display(qd_model_table)                                                       # show it (brackets are 80% ranges)

# %%
# ---- PLOT A4.17: the once-daily forecast (with food) from every model --------------------------------------------------
plot_legend = ('each row is a model. Plum = bell curve as fitted, gold = recalibrated, teal = borrowed residuals, '
               'black = yes/no models, grey = count benchmarks. Lines span 80% of plausible values.')   # the legend, printed under the chart
# Chart type: dots with range lines (a "forest plot"). Alternatives: box plots; a table.
plot_rows = REPORT_GROUPS + YES_NO_GROUPS                                     # every model group
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 2.2))                 # one chart, taller for 14 rows
for position, name in enumerate(plot_rows):                                   # one row per model group
    if name.startswith("Count"):                                              # counts have a single version
        versions = [("as fitted", GREY, 0.0)]                                  # count benchmarks: one version, in grey
    elif name.startswith("Yes/no"):                                           # so do the yes/no models
        versions = [("as fitted", COLOR_YES_NO, 0.0)]                          # yes/no models: one version
    else:                                                                     # regressions have three: (version, colour, vertical offset)
        versions = [("as fitted", COLOR_AS_FITTED, -0.24), ("recalibrated", COLOR_RECALIBRATED, 0.0), ("borrowed residuals", COLOR_BORROWED, 0.24)]   # regressions: three versions side by side
    for kind, colour, offset in versions:                                     # draw each version
        values = forecast[(name, "fed", kind)] * 100                          # plausible response chances (%)
        ax.plot([np.percentile(values, 10), np.percentile(values, 90)], [position + offset] * 2, color=colour)   # 80% range
        ax.plot(values.mean(), position + offset, MARKER, color=colour)       # the mean
ax.plot([], [], MARKER, color=COLOR_AS_FITTED, label="Bell curve, as fitted") # legend entries
ax.plot([], [], MARKER, color=COLOR_RECALIBRATED, label="Bell curve, recalibrated")   # an empty line, only to add a legend entry
ax.plot([], [], MARKER, color=COLOR_BORROWED, label="Borrowed residuals")      # an empty line, only to add a legend entry
ax.plot([], [], MARKER, color=COLOR_YES_NO, label="Yes/no model")              # an empty line, only to add a legend entry
ax.plot([], [], MARKER, color=GREY, label="Count benchmark")                   # an empty line, only to add a legend entry
ax.set_yticks(np.arange(len(plot_rows)))                                      # one tick per model group
ax.set_yticklabels(plot_rows)                                                 # model names
ax.invert_yaxis()                                                             # first model on top
ax.set_xlim(5, 100)                                                           # x-axis range (room for the legend on the left)
ax.set_xlabel("Chance that a 400 mg QD patient (with food) responds at week 12 (%)")   # x-axis title
ax.set_title("Once-daily forecast, model by model")                           # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower left")                                                   # which colour is which
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table); once-daily exposures from Section A2')   # where the data come from, printed under the chart
show_plot("A4.17", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Fed against fasted, like for like (reviewer's request).** The fourth generation quoted a fed forecast from a mix
# of six views and a fasted forecast from the PK/PD models alone. Subtracting one from the other is not a clean
# estimate of the food effect, because the two numbers come from different sets of models. The table below compares
# fed and fasted **within the same model**, for each exposure driver and each of the four approaches. The draws are
# paired (the same plausible line is used for fed and fasted), so the difference has its own honest range.

# %%
# ---- Matched fed and fasted forecasts: same model, same plausible lines ------------------------------------------------
rows = []                                                                     # start an empty list of table rows
food_benefit = {}                                                             # (driver, approach) -> paired fed-minus-fasted differences (points)
for driver in DRIVERS:                                                        # one block of rows per driver
    label = DRIVER_LABEL[driver].lower().replace("ic80", "IC80")              # e.g. "average level"
    for approach, group_name, kind in [("Bell curve, as fitted", f"PK/PD: {label}", "as fitted"),
                                       ("Bell curve, recalibrated", f"PK/PD: {label}", "recalibrated"),
                                       ("Borrowed residuals", f"PK/PD: {label}", "borrowed residuals"),
                                       ("Yes/no model", f"Yes/no: {label}", "as fitted")]:   # (approach, forecast group, version)
        fed = forecast[(group_name, "fed", kind)] * 100                       # fed chances (%)
        fasted = forecast[(group_name, "fasted", kind)] * 100                 # fasted chances (%), same draws
        food_benefit[(driver, approach)] = fed - fasted                       # paired differences
        rows.append({"exposure driver": DRIVER_LABEL[driver], "approach": approach, "fed (%)": fed.mean(), "fasted (%)": fasted.mean(),   # add this row to the list
                     "food benefit (points)": (fed - fasted).mean(),
                     "80% range of the benefit": f"{np.percentile(fed - fasted, 10):.0f} to {np.percentile(fed - fasted, 90):.0f}"})
matched_food_table = pd.DataFrame(rows)                                       # collect into a table
display(matched_food_table.round(0))                                          # show it
all_benefits = np.concatenate(list(food_benefit.values()))                    # every driver and approach pooled
print(f"Food benefit if exposure drives response, all drivers and approaches pooled: {all_benefits.mean():.0f} points "   # show the result as a sentence
      f"(80% range {np.percentile(all_benefits, 10):.0f} to {np.percentile(all_benefits, 90):.0f})")

# %%
# ---- PLOT A4.18: the food benefit, like for like ---------------------------------------------------------------------------
plot_legend = ("the food benefit, like for like: the fed minus the fasted once-daily response chance within the same "
               "model, in points. One row per exposure driver, one colour per approach; the dot is the mean and the "
               "line the middle 80% of plausible values. The vertical line is zero; every range reaches down to "
               "about zero.")   # the legend, printed under the chart
# Chart type: dots with range lines. Alternatives: bars; the table above.
if SHOW_FASTED:                                                               # this chart is all about fasted dosing: only if switched on (Section 0b)
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.6))                 # one chart
    for position, driver in enumerate(DRIVERS):                                   # one group per driver
        for index, approach in enumerate(APPROACHES):                             # four approaches per group
            values = food_benefit[(driver, approach)]                             # paired differences (points)
            height = position + (index - 1.5) * 0.18                              # vertical place within the group
            ax.plot([np.percentile(values, 10), np.percentile(values, 90)], [height] * 2, color=approach_color[approach])   # 80% range
            ax.plot(values.mean(), height, MARKER, color=approach_color[approach], label=approach if position == 0 else None)   # the mean
    ax.axvline(0, color=INK_SOFT, linewidth=THIN_LINE)                            # zero: no difference
    ax.set_yticks(np.arange(len(DRIVERS)))                                        # one tick per driver
    ax.set_yticklabels([DRIVER_LABEL[d] for d in DRIVERS])                        # driver names
    ax.invert_yaxis()                                                             # first driver on top
    ax.set_xlim(-1, 48)                                                           # extra room on the right for the legend
    ax.set_xlabel("Fed minus fasted response chance (points), if exposure drives response")   # x-axis title
    ax.set_title("Food benefit within the same model")                            # chart title
    ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
    ax.legend(loc="center right")                                                 # which colour is which
    plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table); once-daily exposures from Section A2')   # where the data come from, printed under the chart
    show_plot("A4.18", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading the two charts.**
#
# * *The fed forecast does not depend on the model family.* With or without an exposure term, the models land together.
#   That agreement is less impressive than it looks: the once-daily exposure sits near the middle of the Part 1 range,
#   where every sensible model predicts something close to the overall average.
# * *It does depend on the approach.* Bell curve as fitted: 67-72%. Borrowed residuals: 64-68% (58% with no inputs).
#   Recalibrated: 56-61%. Yes/no models: 55-61%. Counts: 59% and 69%.
# * *The food benefit is conditional.* Within a model that has an exposure term, fed beats fasted by 7 to 17 points
#   depending on driver and approach, and every range reaches down to about zero. A model without an exposure term says
#   zero. Since the exposure models did worst on the hidden-arm test, the benefit should be quoted as "about 10 points
#   **if** exposure drives response", not as a forecast.
#
# **A check on the slope.** Nothing in the fit forces more exposure to mean more shrinkage. The cell below counts how
# many plausible lines slope the wrong way, and what the forecast would be without them.

# %%
rows = []                                                                     # start an empty list of table rows
for driver in DRIVERS:                                                        # one row per driver
    members = [m for m in pkpd_models if m["driver"] == driver]               # its two models
    slopes = np.concatenate([m["coefficients"][:, 1] for m in members])       # the exposure slope in every plausible line
    fed_all = np.concatenate([np.mean([m["p"][((recon, "fed"), "as fitted")] for recon in RECONS], axis=0) for m in members])   # fed chance per line
    rows.append({"driver": DRIVER_LABEL[driver], "lines sloping the wrong way (%)": np.mean(slopes < 0) * 100,   # add this row to the list
                 "fed forecast, all lines (%)": fed_all.mean() * 100, "fed forecast, upward lines only (%)": fed_all[slopes >= 0].mean() * 100})
display(pd.DataFrame(rows).round(1))                                          # show the table

# ---- PLOT A4.19: the fitted exposure slope and its uncertainty ----------------------------------------------------------
plot_legend = ("a histogram of the plausible values of the exposure slope (the extra shrinkage per "
               "one-standard-deviation rise in the average level), from 2,000 plausible lines of the average-level "
               "model. The vertical line is zero: most plausible slopes are positive, a few are not.")   # the legend, printed under the chart
# Chart type: histogram. Alternatives: a range bar.
slopes = np.concatenate([m["coefficients"][:, 1] for m in pkpd_models if m["driver"] == "log_mean"])   # slopes of the average-level models
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.hist(slopes, bins=50, color=PLUM)                                          # the histogram
ax.axvline(0, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE) # zero = no effect of exposure
ax.text(-0.01, ax.get_ylim()[1] * 0.9, "no effect", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name it
ax.set_xlabel("Extra shrinkage per one-standard-deviation rise in average level")   # x-axis title
ax.set_ylabel("Number of plausible lines")                                    # y-axis title
ax.set_title(f"The exposure slope is positive in {np.mean(slopes > 0) * 100:.0f}% of plausible lines")   # chart title
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table); once-daily exposures from Section A2')   # where the data come from, printed under the chart
show_plot("A4.19", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# ### A4f. Does the IC80 reading change the response forecast?
#
# Section A3c showed that target coverage swings from "most of the day" to "none" across the three IC80 readings.
# Here the two drivers that depend on the inhibition curve (pathway inhibition and time above the threshold) are
# **refitted** under each reading. The two level-based drivers do not use the curve and are unchanged.

# %%
rows = []                                                                     # start an empty list of table rows
ic80_refit = {}                                                               # (reading, driver) -> fed and fasted forecasts
for biology in BIOLOGY:                                                       # the three readings
    for driver in ["inhibition", "time_above"]:                               # the two drivers that depend on the curve
        fed_all, fasted_all, misses = [], [], []                              # collect over the delivered and nominal versions
        for version, factor in [("delivered", RDI_400), ("nominal", 1.0)]:    # 400 mg arm at 77% or 100%
            by_arm = {arm: exposure_drivers(bid_day[arm] * (factor if arm == 400 else 1.0), patient_scale, biology)[driver] for arm in ARMS}   # each arm's value of this driver under this reading of IC80
            raw = np.column_stack([np.array([by_arm[arm] for arm in arm_of_patient]), log_volume])   # driver under this reading, and lesion size
            centre, spread = raw.mean(axis=0), raw.std(axis=0)                # centre and scale
            X = np.column_stack([np.ones(N_KNOWN), (raw - centre) / spread])  # design table
            estimate, covariance, noise_shape, noise_scale = fit_line(X, shrinkage)   # refit
            variance = noise_scale / rng.gamma(noise_shape, size=500)         # 500 plausible noise levels
            coefficients = estimate + rng.multivariate_normal(np.zeros(3), covariance, size=500) * np.sqrt(variance)[:, None]   # 500 plausible lines
            for recon in RECONS:                                              # the four reconstructions
                for food, collect in [("fed", fed_all), ("fasted", fasted_all)]:   # both food states
                    value = exposure_drivers(qd_day[(recon, food)], patient_scale, biology)[driver]   # once-daily driver under this reading
                    X_qd = np.column_stack([np.ones(N_KNOWN), np.full(N_KNOWN, (value - centre[0]) / spread[0]), (log_volume - centre[1]) / spread[1]])   # once daily's inputs for every patient's lesion
                    collect.append(norm.sf((RESPONSE_CUT - coefficients @ X_qd.T) / np.sqrt(variance)[:, None]).mean(axis=1))   # response chances
            for left_out in range(N_KNOWN):                                   # leave-one-patient-out miss under this reading
                keep = np.arange(N_KNOWN) != left_out                         # the other 19
                X_fold = np.column_stack([np.ones(N_KNOWN), (raw - raw[keep].mean(axis=0)) / raw[keep].std(axis=0)])   # the inputs for this fold, scaled on the patients kept
                estimate_fold, _, _, _ = fit_line(X_fold[keep], shrinkage[keep])   # refit the line without the hidden patient
                misses.append((shrinkage[left_out] - X_fold[left_out] @ estimate_fold) ** 2)   # add this row to the list
        fed_all, fasted_all = np.concatenate(fed_all) * 100, np.concatenate(fasted_all) * 100   # pool and convert to %
        ic80_refit[(biology["name"], driver)] = (fed_all.mean(), fasted_all.mean())   # store the fed and fasted forecasts for this reading and driver
        rows.append({"IC80 reading": biology["name"], "driver": DRIVER_LABEL[driver].replace("IC80", "the threshold"),   # add this row to the list
                     "QD fed (%)": fed_all.mean(), "QD fasted (%)": fasted_all.mean(), "fed minus fasted": fed_all.mean() - fasted_all.mean(),
                     "hidden-patient miss": np.sqrt(np.mean(misses))})
ic80_table = pd.DataFrame(rows)                                               # collect into a table
display(ic80_table.round({"QD fed (%)": 0, "QD fasted (%)": 0, "fed minus fasted": 0, "hidden-patient miss": 3}))   # show the table
level_based = np.mean([forecast[(f"PK/PD: {name}", "fed", "as fitted")].mean() for name in ["average level", "trough level"]]) * 100   # average of the two level-based drivers' forecasts (%)
print(f"For comparison, the two level-based drivers (unaffected by the reading): QD fed {level_based:.0f}%")   # show the result as a sentence

# %%
# ---- PLOT A4.20: the once-daily response forecast under the three IC80 readings ----------------------------------------
plot_legend = ("one row per reading of \"IC80\" and exposure driver: the chance that a 400 mg once-daily patient (with "
               "food) responds at week 12. The vertical line marks the level-based drivers' forecast. Target "
               "coverage changes enormously between readings (Plot A3.4); the response forecast changes far less.")   # the legend, printed under the chart
# Chart type: grouped dots. Alternatives: grouped bars; a table.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for row, driver in enumerate(["inhibition", "time_above"]):                   # two rows
    for offset, (biology, colour) in zip([-0.2, 0.0, 0.2], zip(BIOLOGY, biology_color)):   # three readings per row
        ax.plot(ic80_refit[(biology["name"], driver)][0], row + offset, MARKER, color=colour,
                label=f"{biology['name']} ({biology['threshold']:,.0f} ng/mL)" if row == 0 else None)   # fed forecast
ax.axvline(level_based, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the level-based drivers
ax.text(level_based - 0.5, 1.55, "level-based drivers", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name the line
ax.set_yticks([0, 1])                                                         # two rows
ax.set_yticklabels(["Driver: pathway inhibition", "Driver: time above the threshold"])   # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_ylim(1.7, -1.3)                                                        # room for the legend above and the note below
ax.set_xlim(40, 90)                                                           # x-axis range
ax.set_xlabel("Chance that a 400 mg QD patient (with food) responds at week 12 (%)")   # x-axis title
ax.set_title("Refitting the response model under each IC80 reading")          # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="upper left")                                                   # the three readings
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table); IC80 readings of Section A3')   # where the data come from, printed under the chart
show_plot("A4.20", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.** The readings disagree wildly about target coverage, yet the refitted response forecast barely
# moves. With pathway inhibition as the driver it stays at 71-72%. With time above the threshold it drops from 71% to
# 64-66% under the two higher thresholds, because once-daily dosing then looks more like the 100 mg arm, and the
# fed-versus-fasted gap shrinks toward zero. As the reviewer anticipated, this is informative in itself: **the clinical
# data cannot show that IC80 coverage is what drives lesion shrinkage.** Patients on 100 mg BID, almost never above
# any of the three thresholds, shrank too.
# %% [markdown]
# ### A4g. Each patient's own exposure: why the simpler model is kept, and a test of when that matters
#
# The model places every patient at their **arm's average** exposure, because individual blood levels cannot be linked to
# individual MRI results. The first review suggested modelling each patient's own (unknown) exposure. After discussion the
# reviewer agreed the simpler model can stay, on stated conditions. In symbols, if a patient's exposure is the arm
# average times a personal factor R:
#
# `shrinkage = a + b x log(arm average) + b x log(R) + scatter`
#
# The `b x log(R)` term has the same average and the same spread in every arm, so it merges into the intercept and the
# scatter. Statisticians call this **Berkson error**: using a group average in place of each person's own value does not
# bias the slope of a straight-line fit.
#
# | Condition | Does the argument hold? |
# |---|---|
# | The spread of R is the same on once-daily and twice-daily dosing | Yes, for the two log-level drivers |
# | The spread of R differs between schedules | Not exactly: tested below |
# | Shrinkage is a straight line in log exposure | Yes |
# | The true relationship is curved | Not exactly. The two curved drivers (inhibition, time above IC80) are already averaged over 200 virtual patients |
# | We forecast the *average* shrinkage | Yes |
# | We forecast the *chance of crossing a threshold* | Only if the scatter is carried through correctly, which the fitted scatter does when the spreads match |
#
# Adding individual exposure *on top of* the fitted scatter would count the same variability twice.
#
# **Toy example.** 12,000 simulated patients in three arms, each with a personal exposure about 30% above or below the
# arm average, and a true slope of 0.20. Fitting against each patient's own exposure and against the arm average gives the
# same slope.

# %%
# Toy example in code
toy_sigma = np.sqrt(np.log(1 + 0.30 ** 2))                                    # a 30% spread on the log scale
toy_arm_average = np.repeat([1000.0, 3000.0, 5000.0], 4000)                   # three arms of 4,000 patients
toy_own = toy_arm_average * np.exp(rng_toy.normal(-toy_sigma ** 2 / 2, toy_sigma, 12000))   # each patient's own exposure (average factor = 1)
toy_shrink = 0.20 * np.log(toy_own) - 1.2 + rng_toy.normal(0, 0.30, 12000)    # true slope 0.20, plus patient-to-patient scatter
slope_own, intercept_own = np.polyfit(np.log(toy_own), toy_shrink, 1)         # fit against each patient's own exposure
slope_arm, intercept_arm = np.polyfit(np.log(toy_arm_average), toy_shrink, 1) # fit against the arm average
scatter_own = np.std(toy_shrink - (intercept_own + slope_own * np.log(toy_own)))            # scatter around the first line
scatter_arm = np.std(toy_shrink - (intercept_arm + slope_arm * np.log(toy_arm_average)))    # scatter around the second line
print(f"Toy: true slope 0.20; fitted with own exposure {slope_own:.3f}; fitted with the arm average {slope_arm:.3f}")   # show the toy's result
print(f"Toy: scatter around the line: {scatter_own:.3f} with own exposure, {scatter_arm:.3f} with the arm average (slightly larger: it absorbs the exposure differences)")   # show the toy's result

# ---- PLOT A4.21 (toy): fitting against the arm average gives the same slope ----------------------------------------
plot_legend = ("shrinkage against exposure (log scale) for the same patients placed at their own "
               "exposure (pale dots) and at their arm's average exposure (dark dots), with a fitted line for each "
               "(slopes in the legend). The two lines lie on top of each other: fitting against the arm average "
               "gives the same slope.")   # the legend, printed under the chart
# Chart type: scatter with two lines, log x-axis. Alternatives: two separate charts.
shown = rng_toy.choice(12000, size=300, replace=False)                        # 300 patients keep the chart readable
line_x = np.array([500.0, 9000.0])                                            # ends of the fitted lines
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(toy_own[shown], toy_shrink[shown], MARKER, color=PLUM, alpha=0.35, markersize=MARKER_SIZE - 2, label="At each patient's own exposure")   # draw a line or dots
ax.plot(toy_arm_average[shown], toy_shrink[shown], MARKER, color=INK, alpha=0.35, markersize=MARKER_SIZE - 3, label="At the arm average")   # draw a line or dots
ax.plot(line_x, intercept_own + slope_own * np.log(line_x), color=PLUM, label=f"Fit to own exposure (slope {slope_own:.2f})")   # draw a line or dots
ax.plot(line_x, intercept_arm + slope_arm * np.log(line_x), color=INK, linestyle=REFERENCE_STYLE, label=f"Fit to arm average (slope {slope_arm:.2f})")   # draw a line or dots
ax.set_xscale("log")                                                          # log x-axis
ax.set_xticks([500, 1000, 3000, 5000, 9000])                                  # round exposures
ax.set_xticklabels(["500", "1,000", "3,000", "5,000", "9,000"])               # plain numbers
ax.minorticks_off()                                                           # no extra unlabeled ticks
ax.set_xlabel("Exposure (toy units, log scale)")                              # x-axis title
ax.set_ylabel("Shrinkage (toy)")                                              # y-axis title
ax.set_title("Toy example: arm averages give the same slope")                 # chart title
ax.legend(loc="upper left")                                                   # which mark is which
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A4.21", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **The test the reviewer asked for: what if patients differ more (or less) on once-daily dosing?**
# With the average-level driver the adjustment can be written down directly. If the spread on once-daily dosing differs
# from the 30% assumed for twice-daily dosing, two things change for a once-daily patient: the scatter around the line
# (the exposure part of it is swapped for the new spread), and the typical patient's level (a wider spread with the
# same average means the typical patient sits a little lower).

# %%
sigma2_bid = np.log(1 + CV_EXPOSURE ** 2)                                     # twice-daily exposure spread, squared, on the log scale
level_models = [m for m in pkpd_models if m["driver"] == "log_mean"]          # the two average-level models
rows = []                                                                     # start an empty list of table rows
for cv_qd in [0.20, 0.30, 0.40, 0.50, 0.60]:                                  # candidate spreads on once-daily dosing
    sigma2_qd = np.log(1 + cv_qd ** 2)                                        # the same on the log scale
    chances = []                                                              # response chances pooled over models and reconstructions
    for model in level_models:                                                # delivered-dose and nominal-dose versions
        slope_per_log = model["coefficients"][:, [1]] / model["spread"][0]    # extra shrinkage per unit of log exposure, per plausible line
        typical_shift = slope_per_log * (sigma2_bid - sigma2_qd) / 2          # the typical patient moves when the spread changes
        variance = np.maximum(model["noise_sd"] ** 2 + slope_per_log ** 2 * (sigma2_qd - sigma2_bid), 1e-6)   # swap the exposure part of the scatter
        for recon in RECONS:                                                  # the four reconstructions, with food
            X_qd = np.column_stack([np.ones(N_KNOWN), (model["raw_qd"][(recon, "fed")] - model["centre"]) / model["spread"]])   # once daily's inputs for this rebuild, scaled as in the fit
            expected = model["coefficients"] @ X_qd.T + typical_shift         # expected shrinkage with the adjustment
            chances.append(norm.sf((RESPONSE_CUT - expected) / np.sqrt(variance)).mean(axis=1))   # chance of a response
    rows.append({"spread on once-daily dosing (CV, %)": cv_qd * 100, "QD fed response chance (%)": np.concatenate(chances).mean() * 100})   # add this row to the list
qd_spread_table = pd.DataFrame(rows)                                          # collect into a table
display(qd_spread_table.round(1))                                             # show it

# ---- PLOT A4.22: does a different spread on once-daily dosing matter? ---------------------------------------------
plot_legend = ("the once-daily (with food) response chance (vertical axis) against the assumed spread of exposure "
               "between patients on once-daily dosing (horizontal axis, coefficient of variation). The vertical line "
               "is the twice-daily spread. The forecast is flat: the exposure slope is too shallow for the spread to "
               "matter.")   # the legend, printed under the chart
# Chart type: line with markers. Alternatives: bars.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(qd_spread_table["spread on once-daily dosing (CV, %)"], qd_spread_table["QD fed response chance (%)"], marker=MARKER, color=PLUM)   # draw a line or dots
ax.axvline(CV_EXPOSURE * 100, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the twice-daily spread
ax.text(CV_EXPOSURE * 100 + 0.6, 42, "spread assumed for\ntwice-daily dosing", color=INK_SOFT, fontsize=NOTE_SIZE)   # name it
ax.set_ylim(40, 100)                                                          # y-axis range
ax.set_xlabel("Between-patient spread of exposure on once-daily dosing (CV, %)")   # x-axis title
ax.set_ylabel("QD fed response chance (%)")                                   # y-axis title
ax.set_title("A different spread on once-daily dosing moves the forecast little")   # chart title
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table); virtual patients (Section A3b)')   # where the data come from, printed under the chart
show_plot("A4.22", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Result.** Anywhere in the 20-40% primary range the forecast moves by less than a point. Doubling the once-daily
# spread from 30% to 60% lowers it by about 3 points. The simpler model is kept as the primary model, as agreed with
# the reviewer.
#
# ### A4h. PK and response uncertainty together
#
# Section A4e held the PK fixed and varied only the response model. Here the 600 PK worlds of Section A3d are fed through
# the PK/PD models: in each world the three arms' exposures change (so the fitted slope changes) and so does the
# once-daily exposure. A shared error moves every exposure together and largely cancels in a log-level fit; an
# arm-specific error does not, which is why the two were kept apart.
#
# All three versions of the regression forecast are produced in every world (as fitted, recalibrated, borrowed
# residuals), because **the working forecast in Section A4i now draws its PK/PD members from this simulation**
# (reviewer's point: the fourth generation computed it but mixed the fixed-PK version). Two shortcuts keep it fast:
#
# * the recalibration shift of each model is taken from Section A4d instead of being re-derived in every world;
# * the borrowed misses are the ordinary ones (patient not hidden), stretched by the standard factor
#   sqrt(20 / 17) that makes up for the line having been fitted to these same 20 patients with three coefficients.

# %% [markdown]
# **How the ranges here are made.** Each of the 600 PK worlds of Section A3d gets 50 plausible
# lines per fit (`JOINT_DRAWS`). The forecast is the average over all (world, line) pairs, and its 80% range is the middle
# 80% of them, so it carries both kinds of uncertainty at once.

# %%
shift_of = {(m["driver"], m["version"]): m["shift"] for m in pkpd_models}     # each PK/PD model's recalibration shift from Section A4d
stretch = np.sqrt(N_KNOWN / (N_KNOWN - 3))                                    # makes ordinary misses about as wide as hidden-patient misses
joint = {}                                                                    # "primary" / "stress" -> {(food, version): response chances}
for label in ["primary", "stress"]:                                           # the two sets of PK ranges
    collect = {(food, kind): [] for food in ["fed", "fasted"] for kind in KINDS}   # chances over worlds, drivers and dose versions
    for world in world_days[label]:                                           # one PK world at a time
        scale = world["scale"]                                                # this world's virtual patients
        drivers_low = {arm: exposure_drivers(world["bid"][arm], scale, BASE_BIOLOGY) for arm in [100, 300]}   # 100 and 300 mg arms
        drivers_400 = {"delivered": exposure_drivers(world["bid"][400] * RDI_400, scale, BASE_BIOLOGY),
                       "nominal": exposure_drivers(world["bid"][400], scale, BASE_BIOLOGY)}                 # 400 mg arm, both versions
        drivers_qd = {"fed": exposure_drivers(world["fed"], scale, BASE_BIOLOGY),
                      "fasted": exposure_drivers(world["fasted"], scale, BASE_BIOLOGY)}                     # once daily, with food and fasted
        for version in ["delivered", "nominal"]:                              # 400 mg arm at 77% or 100%
            for driver in DRIVERS:                                            # the four drivers
                by_arm = {100: drivers_low[100][driver], 300: drivers_low[300][driver], 400: drivers_400[version][driver]}   # this world's arm values
                raw = np.column_stack([np.array([by_arm[arm] for arm in arm_of_patient]), log_volume])   # driver and lesion size
                centre, spread = raw.mean(axis=0), raw.std(axis=0)            # centre and scale
                X = np.column_stack([np.ones(N_KNOWN), (raw - centre) / spread])   # design table
                estimate, covariance, noise_shape, noise_scale = fit_line(X, shrinkage)   # refit in this world
                variance = noise_scale / rng_pk.gamma(noise_shape, size=JOINT_DRAWS)      # plausible noise levels
                coefficients = estimate + rng_pk.multivariate_normal(np.zeros(3), covariance, size=JOINT_DRAWS) * np.sqrt(variance)[:, None]   # plausible coefficients for this PK world
                noise_sd = np.sqrt(variance)[:, None]                         # patient-to-patient scatter under each plausible line
                residual = shrinkage - X @ estimate                           # each patient's distance from this world's line
                misses = (residual * stretch)[None, None, :]                  # the misses to borrow, shaped to add to every prediction
                tickets = rng_pk.dirichlet(np.ones(N_KNOWN), size=JOINT_DRAWS)   # how common each miss is (uncertain)
                arm_shift = np.array([residual[arm_of_patient == arm].mean() for arm in ARMS])   # each arm's average distance from the line
                shift_draw = rng_pk.choice(arm_shift - arm_shift.mean(), size=(JOINT_DRAWS, 1))  # one of the three, for the "arm shift" versions
                raised_bar = RESPONSE_CUT + shift_of[(driver, version)]       # the recalibrated response bar for this model
                for food in ["fed", "fasted"]:                                # both food states, with the same plausible lines
                    X_qd = np.column_stack([np.ones(N_KNOWN), np.full(N_KNOWN, (drivers_qd[food][driver] - centre[0]) / spread[0]),
                                            (log_volume - centre[1]) / spread[1]])   # once-daily inputs, one row per known lesion size
                    expected = coefficients @ X_qd.T                          # expected shrinkage: lines x lesion sizes
                    for suffix, extra in [("", 0.0), (", arm shift", shift_draw)]:   # without and with the whole-arm shift
                        collect[(food, "as fitted" + suffix)].append(norm.sf((RESPONSE_CUT - expected - extra) / noise_sd).mean(axis=1))   # chance of a response, as fitted
                        collect[(food, "recalibrated" + suffix)].append(norm.sf((raised_bar - expected - extra) / noise_sd).mean(axis=1))   # ... recalibrated
                        crosses = ((expected + extra)[:, :, None] + misses >= RESPONSE_CUT).mean(axis=1)   # share of lesion sizes that respond, per miss
                        collect[(food, "borrowed residuals" + suffix)].append((crosses * tickets).sum(axis=1))   # ... with borrowed residuals
    joint[label] = {key: np.concatenate(values) for key, values in collect.items()}   # pooled over everything

PKPD_GROUP = "PK/PD: all four drivers"                                        # the group whose forecasts now come from the PK worlds
rows = []                                                                     # start an empty list of table rows
for kind in ["as fitted", "recalibrated", "borrowed residuals"]:              # the three regression versions
    for label, source in [("PK fixed (Section A4e)", None), ("PK varied, primary ranges", "primary"), ("PK varied, stress ranges", "stress")]:   # PK fixed, then varied over two sets of ranges
        fed = (forecast[(PKPD_GROUP, "fed", kind)] if source is None else joint[source][("fed", kind)]) * 100        # fed chances (%)
        fasted = (forecast[(PKPD_GROUP, "fasted", kind)] if source is None else joint[source][("fasted", kind)]) * 100   # fasted, same draws
        rows.append({"PK/PD forecast": kind, "PK": label,                      # add this row to the list
                     "QD fed (%)": f"{fed.mean():.0f} ({np.percentile(fed, 10):.0f}-{np.percentile(fed, 90):.0f})",
                     "QD fasted (%)": f"{fasted.mean():.0f} ({np.percentile(fasted, 10):.0f}-{np.percentile(fasted, 90):.0f})",
                     "fed minus fasted (points)": f"{(fed - fasted).mean():.0f} ({np.percentile(fed - fasted, 10):.0f} to {np.percentile(fed - fasted, 90):.0f})"})
joint_table = pd.DataFrame(rows)                                              # collect into a table
display(joint_table)                                                          # show it (brackets are 80% ranges)

# %%
# ---- PLOT A4.23: the PK/PD forecast with PK fixed, and with PK varied ------------------------------------------------
plot_legend = ("one row per model and dosing (with food and fasted): the chance that a 400 mg once-daily patient "
               "responds at week 12, with the PK held fixed and with all PK inputs varied (600 PK worlds). Dot = "
               "mean, line = 80% range. Adding PK uncertainty widens the ranges a little and leaves the centres "
               "where they were.")   # the legend, printed under the chart
# Chart type: dots with 80% range lines, fed and fasted. Alternatives: outline histograms.
pk_versions = [("PK fixed (Section A4e)", forecast[(PKPD_GROUP, "fed", "as fitted")], forecast[(PKPD_GROUP, "fasted", "as fitted")]),
               ("PK varied, primary ranges", joint["primary"][("fed", "as fitted")], joint["primary"][("fasted", "as fitted")]),
               ("PK varied, stress ranges", joint["stress"][("fed", "as fitted")], joint["stress"][("fasted", "as fitted")])]   # (label, fed, fasted)
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT - 0.5))                 # one chart
for position, (label, fed, fasted) in enumerate(pk_versions):                 # three rows
    for values, colour, offset in [(fed, COLOR_FED, -0.14), (fasted, COLOR_FASTED, 0.14)]:   # fed above, fasted below
        if colour == COLOR_FASTED and not SHOW_FASTED:                      # the fasted projection only if SHOW_FASTED is on (Section 0b)
            continue                                                           # skip to the next one
        ax.plot([np.percentile(values, 10) * 100, np.percentile(values, 90) * 100], [position + offset] * 2, color=colour)   # 80% range
        ax.plot(values.mean() * 100, position + offset, MARKER, color=colour) # the mean
ax.plot([], [], MARKER, color=COLOR_FED, label="With food")                   # legend entries
if SHOW_FASTED:                                                               # fasted only if switched on (Section 0b)
    ax.plot([], [], MARKER, color=COLOR_FASTED, label="Fasted")                # an empty line, only to add a legend entry
ax.set_yticks(np.arange(3))                                                   # three rows
ax.set_yticklabels([label for label, _, _ in pk_versions])                    # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_xlim(20, 100)                                                          # x-axis range
ax.set_xlabel("Chance that a 400 mg QD patient responds at week 12 (%)")      # x-axis title
ax.set_title("PK/PD forecast (as fitted) with PK uncertainty added")          # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower left")                                                   # fed and fasted
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table); 600 PK worlds (Section A3d)')   # where the data come from, printed under the chart
show_plot("A4.23", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Result.** PK uncertainty matters a great deal for *target coverage* (Section A3d) and very little for the *response
# forecast*. The reason is the same as in Section A4f: the fitted exposure slope is shallow, so moving the exposure
# around moves the forecast only slightly. The fasted forecast widens most under the stress ranges, where the food
# effect runs from none to two-fold.
#
# ### A4i. One working forecast: mixing the models, then counting responders
#
# **Toy example: mixing two forecasters.** One says 70% (plausibly 60 to 80), the other says 60% (plausibly 45 to 72).
# If neither has earned more trust, draw half of the plausible values from each. The mixture is centred at 65% and its
# range covers both views. Mixing does not make a forecast more accurate; it stops us from pretending we know which
# model is right.
#
# **The mix used here** gives equal weight to ten views (`MIX_WEIGHTS`, Section A0):
#
# * the **PK/PD family**, four ways: bell curve as fitted, recalibrated, borrowed residuals, and the yes/no model;
# * the **lesion-size-only model**, the same four ways;
# * the two **count benchmarks**.
#
# The three PK/PD regression views are drawn from the PK worlds of Section A4h (primary ranges), so PK uncertainty is
# inside the working forecast. The yes/no PK/PD view is the one exception: refitting its grid in every PK world would
# take minutes, and Section A4h shows PK uncertainty moves these forecasts by about a point.
# Lesion-size-only is included because it did least badly on the hidden-arm test; the dose-only model is left out
# because it did worst and adds nothing the others lack.
#
# A second, **wide** version adds the whole-arm shift of Section A4e to the regression members.
#
# **Fasted, like for like.** The fasted forecast uses the *same ten views*. Six of them have no exposure term and say
# the same for fed and fasted, so the mix's food benefit is smaller than that of the exposure models alone.
# Both are reported: the benefit *if exposure drives response*, and the benefit *averaged over what we do not know*.

# %% [markdown]
# **How the ranges here are made.** The working forecast pools the plausible
# rates of the ten views, each view in proportion to its weight (`MIX_WEIGHTS`), and its 80% range is the middle 80% of
# the pool. A count of responders in a cohort adds the luck of the draw: for each plausible rate, one cohort is simulated
# (each patient responds with that rate, a binomial count). The count's 80% range is the middle 80% of those cohorts, so it
# is wider than the range of the rate.

# %%
MIX_DRAWS = 30000                                                             # plausible values in each mixture
total_weight = sum(MIX_WEIGHTS.values())                                      # used to turn weights into shares
parts = {(food, width): [] for food in ["fed", "fasted"] for width in ["base", "wide"]}   # draws from each member
sees_food = []                                                                # for each draw: does its member have an exposure term?
for (name, kind), weight in MIX_WEIGHTS.items():                              # each member of the mix
    share = int(round(MIX_DRAWS * weight / total_weight))                     # its number of draws
    for width, suffix in [("base", ""), ("wide", ", arm shift")]:             # without and with the whole-arm shift
        if name == PKPD_GROUP:                                                # PK/PD regressions: from the PK worlds (Section A4h)
            fed_pool, fasted_pool = joint["primary"][("fed", kind + suffix)], joint["primary"][("fasted", kind + suffix)]   # PK/PD members: draws from the PK worlds
        else:                                                                 # everything else: from Section A4e
            fed_pool, fasted_pool = forecast[(name, "fed", kind + suffix)], forecast[(name, "fasted", kind + suffix)]   # other members: draws from Section A4e
        picks = rng.integers(0, len(fed_pool), size=share)                    # the same draws for fed and fasted: a like-for-like pair
        parts[("fed", width)].append(fed_pool[picks])                          # this member's fed draws
        parts[("fasted", width)].append(fasted_pool[picks])                    # ... and the matching fasted draws
    sees_food.append(np.full(share, name.startswith("PK/PD") or name == "Yes/no: all four drivers"))   # exposure-aware member?
mixed = {key: np.concatenate(values) for key, values in parts.items()}        # (food, "base" or "wide") -> mixed response chances
sees_food = np.concatenate(sees_food)                                         # one flag per draw of the mix

p_fed, p_fed_wide, p_fasted = mixed[("fed", "base")], mixed[("fed", "wide")], mixed[("fasted", "base")]   # short names
mix_food_benefit = (p_fed - p_fasted) * 100                                   # paired fed-minus-fasted, all ten views (points)
exposure_food_benefit = mix_food_benefit[sees_food]                           # the same, exposure-aware views only
for label, values in [("QD with food, mix of ten views", p_fed), ("QD with food, mix with whole-arm shift", p_fed_wide),
                      ("QD fasted, the same ten views", p_fasted)]:           # the headline forecasts
    print(f"{label}: {values.mean() * 100:.0f}% (80% range {np.percentile(values, 10) * 100:.0f}-{np.percentile(values, 90) * 100:.0f}%)")   # show the result as a sentence
print(f"Food benefit if exposure drives response (the four exposure-aware views): {exposure_food_benefit.mean():.0f} points "   # show the result as a sentence
      f"(80% range {np.percentile(exposure_food_benefit, 10):.0f} to {np.percentile(exposure_food_benefit, 90):.0f})")
print(f"Food benefit averaged over all ten views: {mix_food_benefit.mean():.0f} points")   # show the result as a sentence

rows = []                                                                     # one row per member of the mix
for (name, kind), weight in MIX_WEIGHTS.items():                              # each member
    pool = joint["primary"][("fed", kind)] if name == PKPD_GROUP else forecast[(name, "fed", kind)]   # its fed chances
    label = name + ("" if name.startswith(("Count", "Yes/no")) else ", " + kind)   # readable name
    rows.append({"view": label, "weight": weight, "QD fed (%)": pool.mean() * 100,   # add this row to the list
                 "80% range": f"{np.percentile(pool, 10) * 100:.0f}-{np.percentile(pool, 90) * 100:.0f}"})
mix_member_table = pd.DataFrame(rows)                                         # collect into a table
display(mix_member_table.round(0))                                            # show it

# %%
# ---- PLOT A4.24: the mixed once-daily forecast and its ten members ----------------------------------------------------
plot_legend = ("a histogram of the plausible once-daily (with food) response chances in the mix of ten views "
               "(filled), and the same with a whole-arm shift added (outline). Each black triangle on the baseline "
               "is one member's average.")   # the legend, printed under the chart
# Chart type: histogram plus an outline for the wide version. Alternatives: the forest plot above with a "mix" row added.
bins = np.linspace(0.2, 1.0, 41)                                              # bins of 2 percentage points
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.hist(p_fed * 100, bins=bins * 100, color=PLUM, alpha=0.75, label="Mix of ten views")          # the base mix
ax.hist(p_fed_wide * 100, bins=bins * 100, histtype="step", color=GOLD, linewidth=LINE_WIDTH, label="Same, with a whole-arm shift")   # the wide mix
for value in mix_member_table["QD fed (%)"]:                                  # a black triangle at each member's average
    ax.plot(value, 0, "^", color=INK, markersize=MARKER_SIZE + 2, clip_on=False, zorder=5)   # draw a line or dots
ax.set_xlabel("Chance that a 400 mg QD patient (with food) responds (%); triangles = the ten members")   # x-axis title
ax.set_ylabel("Plausible values")                                             # y-axis title
ax.set_title(f"Working forecast for 400 mg once daily with food: {p_fed.mean() * 100:.0f}%")   # chart title
ax.legend(loc="upper left")                                                   # which shape is which
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table); the ten-view mix (Section A4i)')   # where the data come from, printed under the chart
show_plot("A4.24", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A4.25: the ten members of the mix, one row each ---------------------------------------------------------------
plot_legend = ("one row per member of the ten-view mix: where that view puts the once-daily (with food) response "
               "chance (dot = average, line = 80% range of its plausible values), and the mix itself at the bottom "
               "(diamond and line).")   # the legend, printed under the chart
# Chart type: dots with range lines. Alternatives: the histogram above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 1.0))                 # one chart, taller for 11 rows
for position, ((name, kind), weight) in enumerate(MIX_WEIGHTS.items()):       # one row per member
    pool = (joint["primary"][("fed", kind)] if name == PKPD_GROUP else forecast[(name, "fed", kind)]) * 100   # its fed chances (%)
    colour = GREY if name.startswith("Count") else COLOR_YES_NO if name.startswith("Yes/no") else \
             {"as fitted": COLOR_AS_FITTED, "recalibrated": COLOR_RECALIBRATED, "borrowed residuals": COLOR_BORROWED}[kind]   # colour by approach
    ax.plot([np.percentile(pool, 10), np.percentile(pool, 90)], [position, position], color=colour)   # 80% range
    ax.plot(pool.mean(), position, MARKER, color=colour)                      # the mean
ax.plot([np.percentile(p_fed, 10) * 100, np.percentile(p_fed, 90) * 100], [len(MIX_WEIGHTS)] * 2, color=INK, linewidth=LINE_WIDTH * 2)   # the mix
ax.plot(p_fed.mean() * 100, len(MIX_WEIGHTS), "D", color=INK, markersize=MARKER_SIZE + 2)   # its mean, as a diamond
ax.set_yticks(np.arange(len(MIX_WEIGHTS) + 1))                                # one tick per row
ax.set_yticklabels(list(mix_member_table["view"]) + ["WORKING MIX"])          # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_xlim(30, 90)                                                           # x-axis range
ax.set_xlabel("Chance that a 400 mg QD patient (with food) responds at week 12 (%)")   # x-axis title
ax.set_title("The ten views behind the working forecast")                     # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table); the ten-view mix (Section A4i)')   # where the data come from, printed under the chart
show_plot("A4.25", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **From a chance to a head count.** Relay has not said how many once-daily patients will have a week-12 scan.
#
# **Toy example.** If each of 10 patients has a 65% chance of responding, the number of responders is not always 6 or 7.
# Chance alone spreads it from about 5 to 8 in most cohorts (the *binomial* distribution). On top of that, the 65% is itself uncertain.
# The simulation below does both: draw a plausible response chance from the mix, then let N patients respond or not.

# %%
# Toy example in code: chance alone, with the response chance known exactly
toy_counts = rng_toy.binomial(10, 0.65, size=10000)                           # 10,000 cohorts of 10 patients at exactly 65%
print(f"Toy: 10 patients at exactly 65%: {np.percentile(toy_counts, 10):.0f} to {np.percentile(toy_counts, 90):.0f} responders in 80% of cohorts")   # show the toy's result

# ---- The real thing ---------------------------------------------------------------------------------------------------
rows = []                                                                     # start an empty list of table rows
qd_counts = {}                                                                # (cohort size, version) -> simulated responder counts
for cohort_size in QD_COHORT_SIZES:                                           # candidate numbers of evaluable once-daily patients (Section A0)
    entry = {"evaluable QD patients": cohort_size}                            # start the row
    for label, chances in [("fed", p_fed), ("fed, wide", p_fed_wide), ("fasted", p_fasted)]:   # three versions
        counts = rng.binomial(cohort_size, chances)                           # one simulated cohort per plausible chance
        qd_counts[(cohort_size, label)] = counts                              # keep for the charts
        entry[f"{label}: expected"] = counts.mean()                           # average number of responders
        entry[f"{label}: 80% range"] = f"{np.percentile(counts, 10, method='nearest')}-{np.percentile(counts, 90, method='nearest')}"   # whole patients
    rows.append(entry)                                                        # add the row
qd_count_table = pd.DataFrame(rows)                                           # collect into a table
display(qd_count_table.round(1))                                              # show the table

# ---- Chance of reaching a given response rate (reviewer's request: thresholds, not only expected counts) ---------------
rows = []                                                                     # start an empty list of table rows
for cohort_size in QD_COHORT_SIZES:                                           # one row per cohort size
    entry = {"evaluable QD patients": cohort_size}                            # start the row
    for rate in QD_RATE_THRESHOLDS:                                           # response rates to test (Section A0)
        needed = int(np.ceil(rate * cohort_size - 1e-9))                      # responders needed to reach that rate
        entry[f"at least {rate * 100:.0f}% ({needed}+)"] = np.mean(qd_counts[(cohort_size, "fed")] >= needed) * 100   # chance of reaching it (%)
    rows.append(entry)                                                        # add the row
qd_threshold_table = pd.DataFrame(rows)                                       # collect into a table
print("Chance (%) that the observed once-daily response rate (with food) reaches each level; in brackets, the responders needed")   # show the result as a sentence
display(qd_threshold_table.round(0))                                          # show the table

# %%
# ---- PLOT A4.26: responders if 10 once-daily patients are evaluable ------------------------------------------------------
plot_legend = ("one bar per possible number of responders among 10 evaluable once-daily patients (with food): its "
               "chance in the mix of ten views, with the luck of the draw for each patient. The outline adds the "
               "whole-arm shift.")   # the legend, printed under the chart
# Chart type: bars with an outline. Alternatives: a cumulative curve ("at least k responders", next chart).
values = np.arange(0, 11)                                                     # 0 to 10 responders
share_base = [np.mean(qd_counts[(10, "fed")] == v) * 100 for v in values]     # % of simulated cohorts, base mix
share_wide = [np.mean(qd_counts[(10, "fed, wide")] == v) * 100 for v in values]   # same, wide mix
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(values, share_base, width=BAR_SIZE, color=PLUM, label="Mix of ten views")   # the bars
ax.step(values, share_wide, where="mid", color=GOLD, label="Same, with a whole-arm shift")   # the outline
for v, s in zip(values, share_base):                                          # value labels on the taller bars
    if s >= 3:                                                                 # only bars of 3% or more get a label
        ax.text(v, s + 0.5, f"{s:.0f}%", ha="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xticks(values)                                                         # a tick for every count
ax.set_xlabel("Responders among 10 evaluable once-daily patients (with food)")   # x-axis title
ax.set_ylabel("Chance (%)")                                                   # y-axis title
ax.set_title(f"If 10 are evaluable: about {qd_counts[(10, 'fed')].mean():.1f} responders expected")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper left")                                                   # which shape is which
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table); the ten-view mix (Section A4i)')   # where the data come from, printed under the chart
show_plot("A4.26", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A4.27: chance of at least k responders among 10 -----------------------------------------------------------------
plot_legend = ("the same forecast read as \"what is the chance of seeing at least k responders among 10?\": with food "
               "(bars) and fasted (outline). This is the chart to hold the 14 December result against: a result in "
               "the flat top-left or bottom-right would be a surprise.")   # the legend, printed under the chart
# Chart type: bars. Alternatives: a stepped line; the table above.
at_least = [np.mean(qd_counts[(10, "fed")] >= v) * 100 for v in values]       # chance of v or more responders, fed
at_least_fasted = [np.mean(qd_counts[(10, "fasted")] >= v) * 100 for v in values]   # the same if dosing is fasted
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(values, at_least, width=BAR_SIZE, color=PLUM, label="With food")       # the bars
if SHOW_FASTED:                                                               # fasted only if switched on (Section 0b)
    ax.step(values, at_least_fasted, where="mid", color=GOLD, label="Fasted (same ten views)")   # the outline
for v, s in zip(values, at_least):                                            # value labels
    ax.text(v, s + 1.5, f"{s:.0f}", ha="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xticks(values)                                                         # a tick for every count
ax.set_ylim(0, 112)                                                           # room for the labels
ax.set_xlabel("k = responders among 10 evaluable once-daily patients")        # x-axis title
ax.set_ylabel("Chance of at least k responders (%)")                          # y-axis title
ax.set_title("Once daily: chance of at least k responders out of 10")         # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper right")                                                  # which shape is which
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table); the ten-view mix (Section A4i)')   # where the data come from, printed under the chart
show_plot("A4.27", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A4.28: expected responders against cohort size --------------------------------------------------------------
plot_legend = ("the expected number of responders with food (line) against the number of evaluable once-daily "
               "patients (horizontal axis), with bands holding 80% of simulated cohorts (with and without a "
               "whole-arm shift). The reference line is half the cohort.")   # the legend, printed under the chart
# Chart type: line with shaded bands. Alternatives: the table above.
sizes = qd_count_table["evaluable QD patients"].values                        # cohort sizes
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.fill_between(sizes, [np.percentile(qd_counts[(n, "fed, wide")], 10) for n in sizes], [np.percentile(qd_counts[(n, "fed, wide")], 90) for n in sizes],
                color=GOLD, alpha=BAND_ALPHA, label="80% range with a whole-arm shift")   # wide band
ax.fill_between(sizes, [np.percentile(qd_counts[(n, "fed")], 10) for n in sizes], [np.percentile(qd_counts[(n, "fed")], 90) for n in sizes],
                color=PLUM, alpha=BAND_ALPHA + 0.1, label="80% range, mix of ten views")    # base band
ax.plot(sizes, qd_count_table["fed: expected"], marker=MARKER, color=PLUM, label="Expected responders")   # the line
ax.plot(sizes, sizes / 2, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label="Half the cohort")   # reference line
ax.set_xticks(sizes)                                                          # a tick at each cohort size
ax.set_xlabel("Evaluable once-daily patients")                                # x-axis title
ax.set_ylabel("Responders at week 12")                                        # y-axis title
ax.set_title("Once-daily responders against cohort size (with food)")         # chart title
ax.legend(loc="upper left")                                                   # which mark is which
plot_source = ("version 10's exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking "
               'presentation, slide 7 (per-patient table); the ten-view mix (Section A4i)')   # where the data come from, printed under the chart
show_plot("A4.28", plot_legend, plot_source)                                                             # draw the chart (and save a copy)
# %% [markdown]
# ### A4j. Side effects against exposure
#
# **What is public.** Relay's investor deck of 19 May 2026 (slide 16) gives *treatment-related* side effects seen in
# at least 15% of patients, by dose arm and worst grade, for all 32 Part 1 patients (11, 11 and 10 per arm). It also
# gives the number of patients whose dose was reduced because of a side effect, and the median share of the dose taken.
# Side effects of any cause (TEAE) are not shown by arm, so "side effect" below always means a treatment-related one
# (TRAE). No patient stopped treatment because of a side effect, and there was no rash or stomatitis at any dose.
#
# **The question.** Do side effects become more common as blood levels rise, and what does that imply for 400 mg
# once daily, which has no safety data yet?
#
# **The method** is the yes/no model of Section A4d with a single input: the log of the arm's average blood level.
# Individual blood levels are not public, so every patient in an arm is given that arm's average. The 400 mg arm is
# entered at its full-dose level, because side effects come first and dose cuts follow (setting `SAFETY_EXPOSURE`).
#
# **Toy example.** Three groups of 10 patients at blood levels 1, 2 and 4. One, four and seven of them have the event.
# The model draws an S-shaped curve through those three rates and can then be read at a level nobody was given, say 3.
#
# **Health warning.** There are three dose groups, so "exposure" and "dose arm" are the same thing here. With 10 or 11
# patients per arm, two patients move a rate by about 18 to 20 points. Only side effects seen in at least 15% of
# patients are listed on the slide.

# %% [markdown]
# **How the ranges here are made.** Each side effect gets its own yes/no curve against exposure,
# fitted by weighing candidate curves as in Section A4d; 4,000 curves are drawn by weight (`SAFETY_DRAWS`), and each band
# or 80% range is the middle 80% of them. Each arm's observed rate gets the 80% range of its plausible true rates from the
# count alone (a beta curve: every rate equally likely, updated with the count).

# %%
# Toy example in code: three groups of 10 at levels 1, 2 and 4, with 1, 4 and 7 events
toy_level = np.repeat(np.log([1.0, 2.0, 4.0]), 10)                            # the log level of each of the 30 toy patients
toy_event = np.concatenate([np.arange(10) < count for count in [1, 4, 7]])    # True for the patients with the event
toy_X = np.column_stack([np.ones(30), (toy_level - toy_level.mean()) / toy_level.std()])   # a 1, then the scaled log level
safety_grid = np.array(list(itertools.product(np.linspace(-4, 4, 81), repeat=2)))   # candidate (intercept, slope) pairs: 81 x 81
toy_weight = fit_yes_no(toy_X, toy_event, safety_grid)                        # how plausible each candidate curve is (Section A4d)


def event_chance(levels, intercepts, slopes, centre, spread):                  # a small function, used below (what it does is in the next line)
    """Chance of a yes/no event at the given blood levels: one row per candidate curve, one column per level."""
    scaled = (np.log(np.atleast_1d(levels)) - centre) / spread                # the levels on the scale the model was fitted on
    return 1 / (1 + np.exp(-(intercepts[:, None] + slopes[:, None] * scaled[None, :])))   # the result


toy_axis = np.linspace(0.8, 5, 100)                                           # levels at which to draw the toy curve
toy_curve = toy_weight @ event_chance(toy_axis, safety_grid[:, 0], safety_grid[:, 1], toy_level.mean(), toy_level.std())   # weighted average curve
toy_at_3 = float(toy_weight @ event_chance(3.0, safety_grid[:, 0], safety_grid[:, 1], toy_level.mean(), toy_level.std())[:, 0])   # read at level 3
print(f"Toy: observed 10%, 40%, 70% at levels 1, 2, 4; the fitted curve gives {toy_at_3 * 100:.0f}% at level 3")   # show the toy's result

# ---- PLOT A4.29 (toy): a curve through three groups ---------------------------------------------------------------------
plot_legend = ("three groups of 10 patients at three blood levels (dots: observed rates), the fitted "
               "yes/no curve through them, and the reading at level 3, where nobody was dosed (up from level 3, then "
               "across). A curve lets three groups say something about a level in between.")   # the legend, printed under the chart
# Chart type: points with a curve. Alternatives: a straight line between the dots.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(toy_axis, toy_curve * 100, color=GOLD, label="Fitted curve")        # the curve
ax.plot([1, 2, 4], [10, 40, 70], MARKER, color=PLUM, markersize=MARKER_SIZE + 2, label="Observed in three groups of 10")   # the data
ax.plot([3, 3], [0, toy_at_3 * 100], color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # up from level 3 ...
ax.plot([0.8, 3], [toy_at_3 * 100] * 2, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label=f"Read at level 3: {toy_at_3 * 100:.0f}%")   # ... and across
ax.set_xlim(0.8, 5)                                                           # x-axis range
ax.set_ylim(0, 100)                                                           # 0 to 100%
ax.set_xlabel("Blood level (toy units)")                                      # x-axis title
ax.set_ylabel("Patients with the event (%)")                                  # y-axis title
ax.set_title("Toy example: a curve through three dose groups")                # chart title
ax.legend(loc="upper left")                                                   # which mark is which
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A4.29", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- The side-effect table, typed in from the slide (percent of patients, by worst grade) ---------------------------
safety_text = """event,arm,all,grade1,grade2,grade3
Any related side effect,100,82,36,45,0
Any related side effect,300,91,55,18,18
Any related side effect,400,90,20,50,20
Headache,100,18,18,0,0
Headache,300,73,73,0,0
Headache,400,50,30,20,0
Fatigue,100,18,9,9,0
Fatigue,300,55,36,18,0
Fatigue,400,20,10,10,0
Nausea,100,27,18,9,0
Nausea,300,45,36,9,0
Nausea,400,70,40,30,0
Diarrhea,100,27,27,0,0
Diarrhea,300,18,18,0,0
Diarrhea,400,10,0,10,0
High blood sugar,100,0,0,0,0
High blood sugar,300,45,18,27,0
High blood sugar,400,40,20,10,10
Decreased appetite,100,18,9,9,0
Decreased appetite,300,18,9,9,0
Decreased appetite,400,20,10,10,0
"""
safety = pd.read_csv(io.StringIO(safety_text))                                # one row per side effect and arm
safety["patients"] = safety["arm"].map(SAFETY_PATIENTS)                       # 11, 11 or 10 patients in the arm
for column in ["all", "grade1", "grade2", "grade3"]:                          # turn each percentage back into a number of patients
    safety[column + "_n"] = np.round(safety[column] / 100 * safety["patients"]).astype(int)   # each percentage back to a number of patients
assert np.all(safety["grade1_n"] + safety["grade2_n"] + safety["grade3_n"] == safety["all_n"])   # the grades add up to the total in every row
DOSE_REDUCTIONS = {100: 1, 300: 4, 400: 7}                                    # patients whose dose was reduced because of a side effect (same slide)
DOSE_TAKEN_REPORTED = {100: 1.00, 300: 0.99, 400: 0.77}                       # median share of the planned dose taken (same slide)

any_rows = safety[safety["event"] == "Any related side effect"].set_index("arm")   # the "any side effect" rows, by arm
event_counts = {    # side effect -> number of patients with it in the 100, 300 and 400 mg arms
    "Any related side effect": [int(any_rows.loc[arm, "all_n"]) for arm in ARMS],
    "Grade 2 or higher": [int(any_rows.loc[arm, "grade2_n"] + any_rows.loc[arm, "grade3_n"]) for arm in ARMS],
    "Grade 3 or higher": [int(any_rows.loc[arm, "grade3_n"]) for arm in ARMS],
    "Dose reduction for a side effect": [DOSE_REDUCTIONS[arm] for arm in ARMS],
}
for event in ["High blood sugar", "Nausea", "Headache", "Fatigue", "Diarrhea", "Decreased appetite"]:   # the individual side effects
    event_rows = safety[safety["event"] == event].set_index("arm")            # this side effect's rows, by arm
    event_counts[event] = [int(event_rows.loc[arm, "all_n"]) for arm in ARMS] # patients with it at any grade
EVENT_NAMES = list(event_counts)                                              # the ten yes/no outcomes, in a fixed order

# %%
# ---- PLOT A4.30: side effects by dose arm, as observed ------------------------------------------------------------------
plot_legend = ("one row per outcome: the share of patients with it in each arm (100, 300 and 400 mg twice daily; "
               "11, 11 and 10 patients), one mark per arm. Dose reductions (1, 4 and 7 patients) and nausea rise from "
               "arm to arm; high blood sugar and headache jump from 100 to 300 mg but not further; diarrhea and "
               "decreased appetite do not rise.")   # the legend, printed under the chart
# Chart type: dots, three per row. Alternatives: grouped bars; a table.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 1.0))                 # one chart
for arm_index, arm in enumerate(ARMS):                                        # one colour per arm
    rates = [event_counts[event][arm_index] / SAFETY_PATIENTS[arm] * 100 for event in EVENT_NAMES]   # % of patients, per side effect
    ax.plot(rates, np.arange(len(EVENT_NAMES)) + (arm_index - 1) * 0.2, MARKER, color=COLOR_ARM[arm], markersize=MARKER_SIZE + 2,
            label=f"{arm} mg BID (n={SAFETY_PATIENTS[arm]})")                 # the dots, nudged apart so they do not hide each other
ax.set_yticks(np.arange(len(EVENT_NAMES)))                                    # one tick per row
ax.set_yticklabels(EVENT_NAMES)                                               # row names
ax.set_ylim(len(EVENT_NAMES) + 0.3, -0.6)                                     # first row on top; an empty strip at the bottom for the legend
ax.set_xlim(-3, 103)                                                          # 0 to 100%
ax.set_xlabel("Patients with the side effect (%)")                            # x-axis title
ax.set_title("Treatment-related side effects by dose arm, as observed")       # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower center", ncol=3)                                         # which colour is which
plot_source = ('Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity); side-effect curves '
               'fitted in Section A4j')   # where the data come from, printed under the chart
show_plot("A4.30", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- One yes/no model per side effect: chance of the event against the log of the arm's average blood level ----------
safety_level = {arm: bid_day[arm].mean() for arm in ARMS}                     # each arm's average level at full dose (ng/mL)
if SAFETY_EXPOSURE == "as delivered":                                         # optional: the 400 mg arm at the dose actually taken
    safety_level[400] = safety_level[400] * RDI_400                            # the 400 mg arm at the share of the dose taken
log_level_safety = np.concatenate([np.full(SAFETY_PATIENTS[arm], np.log(safety_level[arm])) for arm in ARMS])   # one value per patient (32 in all)
level_centre, level_spread = log_level_safety.mean(), log_level_safety.std()  # used to put the input on a standard scale
X_safety = np.column_stack([np.ones(len(log_level_safety)), (log_level_safety - level_centre) / level_spread])   # a 1, then the scaled log level
rng_safety = np.random.default_rng(2613)                                      # its own random stream, so the forecast is untouched
one_doubling = np.log(2) / level_spread                                       # what a doubling of exposure is on the scaled axis

safety_fit = {}                                                               # side effect -> (intercepts, slopes) of its plausible curves
rows = []                                                                     # start an empty list of table rows
for event in EVENT_NAMES:                                                     # one side effect at a time
    happened = np.concatenate([np.arange(SAFETY_PATIENTS[arm]) < count for arm, count in zip(ARMS, event_counts[event])])   # True for patients with it
    weight = fit_yes_no(X_safety, happened, safety_grid)                      # how plausible each candidate curve is
    picks = rng_safety.choice(len(safety_grid), size=SAFETY_DRAWS, p=weight)  # draw plausible curves by weight
    safety_fit[event] = (safety_grid[picks, 0], safety_grid[picks, 1])        # keep their intercepts and slopes
    odds_ratio = np.exp(safety_grid[picks, 1] * one_doubling)                 # how the odds change when exposure doubles
    row = {"side effect": event}                                              # start the row
    for arm, count in zip(ARMS, event_counts[event]):                         # observed counts
        row[f"{arm} mg BID"] = f"{count} of {SAFETY_PATIENTS[arm]} ({count / SAFETY_PATIENTS[arm] * 100:.0f}%)"   # the count in this arm
    row["odds x per doubling of exposure"] = np.median(odds_ratio)            # 1 = no link; 2 = odds double
    row["80% range"] = f"{np.percentile(odds_ratio, 10):.1f} to {np.percentile(odds_ratio, 90):.1f}"   # 80% range of the odds ratio
    row["chance it rises with exposure (%)"] = np.mean(safety_grid[picks, 1] > 0) * 100   # share of plausible curves that rise with exposure
    rows.append(row)                                                          # add the row to the table
safety_slope_table = pd.DataFrame(rows)                                       # collect into a table
display(safety_slope_table.round({"odds x per doubling of exposure": 1, "chance it rises with exposure (%)": 0}))   # show it

# %%
# ---- PLOT A4.31: which side effects rise with exposure? ----------------------------------------------------------------
plot_legend = ("one row per side effect: how much its odds change when exposure doubles (horizontal axis, log scale; "
               "dot = median, line = middle 80% of the plausible curves). The vertical line at 1 means no link with "
               "exposure; to its right, the side effect becomes more common as exposure rises.")   # the legend, printed under the chart
# Chart type: dots with range lines on a log axis. Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.6))                 # one chart
for position, event in enumerate(EVENT_NAMES):                                # one row per side effect
    odds_ratio = np.exp(safety_fit[event][1] * one_doubling)                  # odds ratio per doubling, for each plausible curve
    ax.plot([np.percentile(odds_ratio, 10), np.percentile(odds_ratio, 90)], [position, position], color=PLUM)   # 80% range
    ax.plot(np.median(odds_ratio), position, MARKER, color=PLUM, markersize=MARKER_SIZE + 2)   # the median
ax.axvline(1.0, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # no link with exposure
ax.set_xscale("log")                                                          # odds ratios are compared in proportions
ax.set_xticks([0.25, 0.5, 1, 2, 4, 8])                                        # readable ticks
ax.set_xticklabels(["0.25", "0.5", "1", "2", "4", "8"])                       # as plain numbers
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on the small in-between ticks
ax.set_xlim(0.2, 16)                                                          # room for the widest range
ax.set_yticks(np.arange(len(EVENT_NAMES)))                                    # one tick per row
ax.set_yticklabels(EVENT_NAMES)                                               # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_xlabel("Change in odds when exposure doubles (1 = no link)")           # x-axis title
ax.set_title("Which side effects rise with exposure")                         # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity); side-effect curves '
               'fitted in Section A4j')   # where the data come from, printed under the chart
show_plot("A4.31", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- What the curves predict for each regimen ----------------------------------------------------------------------------
compare_level = {    # regimen -> average blood level at steady state (ng/mL)
    "100 mg BID fed": safety_level[100],
    "400 mg QD fasted": qd_day[(MAIN_RECON, "fasted")].mean(),
    "400 mg QD fed": qd_day[(MAIN_RECON, "fed")].mean(),
    "300 mg BID fed": safety_level[300],
    "400 mg BID fed": safety_level[400],
}
COMPARE_NAMES = list(compare_level)                                           # the five regimens, from lowest to highest exposure
compare_values = np.array([compare_level[name] for name in COMPARE_NAMES])    # their levels, in the same order
safety_predicted = {}                                                         # side effect -> chance at each regimen, for every plausible curve
rows = []                                                                     # start an empty list of table rows
for event in EVENT_NAMES:                                                     # one side effect at a time
    safety_predicted[event] = event_chance(compare_values, safety_fit[event][0], safety_fit[event][1], level_centre, level_spread)   # draws x regimens
    row = {"side effect": event}                                              # start the row
    for column, name in enumerate(COMPARE_NAMES):                             # the model's chance at each regimen
        row[name + " (%)"] = safety_predicted[event][:, column].mean() * 100   # the model's chance at each regimen
    qd_column = safety_predicted[event][:, COMPARE_NAMES.index("400 mg QD fed")] * 100   # once daily with food
    row["400 mg QD fed, 80% range"] = f"{np.percentile(qd_column, 10):.0f} to {np.percentile(qd_column, 90):.0f}"   # once daily's 80% range
    rows.append(row)                                                          # add the row to the table
safety_prediction_table = pd.DataFrame(rows)                                  # collect into a table
display(safety_prediction_table.round(0))                                     # show it (the arm columns are the fitted values, not the observed ones)

# %%
# ---- PLOTS A4.32 to 4.35: chance of four key outcomes against blood level -----------------------------------------------
# What they show: the fitted curve with its band (80% of plausible curves), the observed rate in each arm with its own
# 80% range, and where 400 mg once daily falls, with food and fasted.
# Chart type: curve with a band and points on a log axis. Alternatives: a table (above).
level_axis_safety = np.exp(np.linspace(np.log(1200), np.log(8500), 120))      # blood levels from 1,200 to 8,500 ng/mL
KEY_EVENTS = ["Dose reduction for a side effect", "High blood sugar", "Nausea", "Grade 3 or higher"]   # the four charted outcomes
for event in KEY_EVENTS:                                                      # one chart per outcome
    curves = event_chance(level_axis_safety, safety_fit[event][0], safety_fit[event][1], level_centre, level_spread) * 100   # every plausible curve (%)
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.4))             # one chart
    ax.fill_between(level_axis_safety, np.percentile(curves, 10, axis=0), np.percentile(curves, 90, axis=0), color=GREY, alpha=BAND_ALPHA)   # the band
    ax.plot(level_axis_safety, curves.mean(axis=0), color=INK, label="Fitted curve (band: 80% of plausible curves)")   # the curve
    for arm, count in zip(ARMS, event_counts[event]):                         # the three observed arms
        low, high = beta_dist.ppf([0.1, 0.9], 1 + count, 1 + SAFETY_PATIENTS[arm] - count) * 100   # 80% range of the true rate
        ax.plot([safety_level[arm]] * 2, [low, high], color=COLOR_ARM[arm])   # the range
        ax.plot(safety_level[arm], count / SAFETY_PATIENTS[arm] * 100, MARKER, color=COLOR_ARM[arm], markersize=MARKER_SIZE + 2,
                label=f"{arm} mg BID: {count} of {SAFETY_PATIENTS[arm]}")      # the observed rate
    for name, colour in [("400 mg QD fed", COLOR_QD_FED), ("400 mg QD fasted", COLOR_QD_FASTED)]:   # where once-daily dosing falls
        if "fasted" in name and not SHOW_FASTED:                            # the fasted projection only if SHOW_FASTED is on (Section 0b)
            continue                                                           # skip to the next one
        predicted = safety_predicted[event][:, COMPARE_NAMES.index(name)] * 100   # the model's chance there
        ax.axvline(compare_level[name], color=colour, linestyle=REFERENCE_STYLE,   # a vertical reference line
                   label=f"{name}: {predicted.mean():.0f}% ({np.percentile(predicted, 10):.0f} to {np.percentile(predicted, 90):.0f})")
    ax.set_xscale("log")                                                      # exposure compared in proportions
    ax.set_xticks([1500, 2000, 3000, 5000, 8000])                             # readable ticks
    ax.set_xticklabels(["1,500", "2,000", "3,000", "5,000", "8,000"])         # as plain numbers
    ax.xaxis.set_minor_formatter(plt.NullFormatter())                         # no labels on the small in-between ticks
    ax.set_ylim(0, 128)                                                       # 0 to 100%, with room at the top for the legend
    ax.set_yticks(np.arange(0, 101, 20))                                      # ticks stop at 100%
    ax.set_xlabel("Average blood level at steady state (ng/mL, log scale)")   # x-axis title
    ax.set_ylabel("Patients with the event (%)")                              # y-axis title
    ax.set_title(f"{event}: chance against blood level")                      # chart title
    ax.legend(loc="upper left", ncol=2, fontsize=NOTE_SIZE)                   # which mark is which
    plot_source = ('Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity); side-effect curves '
               'fitted in Section A4j')   # where the data come from, printed under the chart
    plot_legend = ("one chart per key outcome: the chance of the outcome (vertical axis) against the average blood level "
                   "at steady state (horizontal axis, log scale). The line is the fitted curve and the band the middle "
                   "80% of plausible curves; the dots are the arms' observed rates, each with its own 80% range from the "
                   "count; the vertical lines mark 400 mg once daily with food and fasted.")   # the legend, printed under the chart
    show_plot(f"A4.{32 + KEY_EVENTS.index(event)}", plot_legend, plot_source)                                # draw the chart (and save a copy)

# %%
# One more fact from the same deck (slide 10): how many patients in each arm were pre-diabetic before treatment
PREDIABETIC = {100: 1, 300: 6, 400: 1}                                        # patients with pre-diabetes at baseline, by arm
for arm_index, arm in enumerate(ARMS):                                        # set it beside the high-blood-sugar counts
    print(f"{arm} mg BID: {PREDIABETIC[arm]} of {SAFETY_PATIENTS[arm]} pre-diabetic at baseline; "   # show the result as a sentence
          f"{event_counts['High blood sugar'][arm_index]} of {SAFETY_PATIENTS[arm]} had high blood sugar on treatment")

# %% [markdown]
# **Reading the result.**
#
# * **Three outcomes clearly rise with exposure.** The odds of a *dose reduction for a side effect* go up about
#   4.6-fold for each doubling of exposure (1 of 11, 4 of 11 and 7 of 10 patients), of *high blood sugar* about 4-fold
#   (0, 5 and 4 patients) and of a *Grade 3 or higher* side effect about 3-fold (0, 2 and 2 patients). Nausea and
#   headache rise about 2.3-fold per doubling.
# * **Others do not.** Some side effect is seen in 82 to 91% of patients at every dose. Grade 2 or higher, fatigue and
#   decreased appetite show no clear trend, and diarrhea, if anything, falls with dose.
# * **What that implies for 400 mg once daily with food** (average level about 3,590 ng/mL): dose reductions in about
#   29% of patients (17 to 42), high blood sugar in about 20% (10 to 31), a Grade 3 or higher side effect in about 8%
#   (3 to 15), nausea and headache in about 45% each. Fasted, the figures are lower: 16% and 11% for the first two.
# * **Three cautions.** (1) The model uses the average level. Once-daily dosing peaks higher relative to its average
#   than twice-daily dosing; if side effects follow the peak, it will look somewhat more like 300 mg BID than this.
#   (2) High blood sugar is tied to who was treated: 6 of the 11 patients on 300 mg were pre-diabetic at the start,
#   against 1 of 11 and 1 of 10 on the other arms, and Relay says most cases were in those patients. The 400 mg arm
#   still had 4 cases with one pre-diabetic patient, so exposure matters too. (3) Follow-up was a median of about
#   3.5 months; later side effects are not in these numbers.
#
# ### A4k. Is 400 mg once daily a sweet spot between 100 mg and 300 mg twice daily?
#
# A sweet spot would be a dose that keeps most of the benefit of the higher dose with clearly fewer side effects.
# Three checks follow, from the least to the most model-dependent.
#
# 1. **Where does 400 mg once daily sit between the two arms?** No model needed: for each yardstick, 0 means "same as
#    100 mg BID" and 1 means "same as 300 mg BID".
# 2. **What do the curves predict for it?** Side effects from 4j, and response from the same kind of curve fitted to the
#    20 scanned patients.
# 3. **Net benefit.** Chance of a response minus the chance of a side-effect outcome, at every blood level.
#
# **Toy example for the third check.** Suppose a response has a 30%, 60% and 70% chance at a low, a middle and a high
# dose, and a dose reduction a 10%, 20% and 60% chance. Response minus dose reduction is 20, 40 and 10 points: the
# middle dose is the sweet spot, because benefit has levelled off while harm keeps rising. If benefit and harm rose in
# step instead (30/60/90% against 10/40/70%), every dose would score 20 and there would be no sweet spot at all.
# The index weighs one response against one event equally. That is a judgment, so other weights are shown too
# (setting `NET_BENEFIT_WEIGHT`).

# %% [markdown]
# **How the ranges here are made.** The net-benefit index is worked out once for each pair of drawn
# curves (one for response, one for the side effect). Its 80% range is the middle 80% of the pairs, and "best in X%" is the
# share of pairs in which a regimen scores highest. This section keeps version 10's index, which counts a response and a
# side effect equally (`NET_BENEFIT_WEIGHT` = 1); since version 30 the main report counts a point of benefit 1.5 times a
# point of dose cuts.

# %%
# Toy example in code
print("Toy: benefit levels off, harm keeps rising:", [benefit - harm for benefit, harm in [(30, 10), (60, 20), (70, 60)]], "-> the middle dose wins")
print("Toy: benefit and harm rise in step:        ", [benefit - harm for benefit, harm in [(30, 10), (60, 40), (90, 70)]], "-> no sweet spot")   # show the toy's result

# ---- Check 1: where 400 mg once daily with food sits between 100 mg BID (0) and 300 mg BID (1), without any model --------
low_arm, high_arm = regimen_summary["100 mg BID fed"], regimen_summary["300 mg BID fed"]   # yardsticks of the two arms (Section A3f)
low_inhibition, high_inhibition = inhibition_table["day average, all patients (%)"][0], inhibition_table["day average, all patients (%)"][1]   # 100 and 300 mg BID
rows = []                                                                     # start an empty list of table rows
position_values = {}                                                          # yardstick -> position under each of the four reconstructions
for yardstick, low, high, once_daily in [
        ("Amount per day (mg)", 200, 600, [400] * 4),
        ("Trough level", low_arm["trough (ng/mL)"], high_arm["trough (ng/mL)"], [row["trough (ng/mL)"] for row in fed_rows]),
        ("Average level (AUC)", low_arm["average level (ng/mL)"], high_arm["average level (ng/mL)"], [row["average level (ng/mL)"] for row in fed_rows]),
        ("Peak level", low_arm["peak (ng/mL)"], high_arm["peak (ng/mL)"], [row["peak (ng/mL)"] for row in fed_rows]),
        ("Hours above IC80", low_arm["hours above, all patients"], high_arm["hours above, all patients"], [row["hours above, all patients"] for row in fed_rows]),
        ("Pathway inhibition", low_inhibition, high_inhibition, fed_inhibition)]:   # each yardstick: (name, 100 mg value, 300 mg value, once-daily values)
    positions = [(value - low) / (high - low) for value in once_daily]        # 0 = same as 100 mg BID, 1 = same as 300 mg BID
    position_values[yardstick] = positions                                    # keep for the chart
    rows.append({"yardstick": yardstick, "100 mg BID": low, "400 mg QD fed": text_span(once_daily, 0 if max(once_daily) > 100 else 1), "300 mg BID": high,   # add this row to the list
                 "position of 400 mg QD (0 to 1)": text_span(positions, 2)})
position_table = pd.DataFrame(rows)                                           # collect into a table
display(position_table.round({"100 mg BID": 1, "300 mg BID": 1}))             # show it

# %%
# ---- PLOT A4.36: where 400 mg once daily sits between the two arms --------------------------------------------------------
plot_legend = ("one row per yardstick (amount per day, trough, average and peak level, hours above IC80, pathway "
               "inhibition): how far 400 mg once daily with food has moved from 100 mg twice daily (left line, 0%) "
               "towards 300 mg twice daily (right line, 100%). The line spans the four reconstructions of the "
               "once-daily day; the dot is the main one.")   # the legend, printed under the chart
# Chart type: dots with range lines on a 0-to-1 axis. Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for position, yardstick in enumerate(position_values):                        # one row per yardstick
    values = position_values[yardstick]                                       # its position under the four reconstructions
    ax.plot([min(values), max(values)], [position, position], color=COLOR_QD_FED)   # the range
    ax.plot(values[RECONS.index(MAIN_RECON)], position, MARKER, color=COLOR_QD_FED, markersize=MARKER_SIZE + 2)   # the main reconstruction
ax.axvline(0, color=COLOR_ARM[100], linewidth=LINE_WIDTH)                     # same as 100 mg BID
ax.axvline(1, color=COLOR_ARM[300], linewidth=LINE_WIDTH)                     # same as 300 mg BID
ax.text(0, -0.75, "same as 100 mg BID", color=INK_SOFT, fontsize=NOTE_SIZE, ha="center")   # name the left line
ax.text(1, -0.75, "same as 300 mg BID", color=INK_SOFT, fontsize=NOTE_SIZE, ha="center")   # name the right line
ax.set_yticks(np.arange(len(position_values)))                                # one tick per row
ax.set_yticklabels(list(position_values))                                     # row names
ax.set_ylim(len(position_values) - 0.5, -1.1)                                 # first row on top, room for the two names
ax.set_xlim(-0.15, 1.15)                                                      # a little beyond both arms
ax.set_xlabel("Position of 400 mg once daily with food between the two arms") # x-axis title
ax.set_title("400 mg once daily between 100 mg and 300 mg twice daily")       # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ("Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity); version 10's "
               'exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.36", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- Check 2: response against blood level, with the same kind of curve as the side effects -----------------------------
log_level_scanned = np.log(np.array([safety_level[arm] for arm in arm_of_patient]))   # the 20 scanned patients, each at the arm's average level
response_centre, response_spread = log_level_scanned.mean(), log_level_scanned.std()   # used to put the input on a standard scale
X_response = np.column_stack([np.ones(N_KNOWN), (log_level_scanned - response_centre) / response_spread])   # a 1, then the scaled log level
response_weight = fit_yes_no(X_response, week12_response.values, safety_grid) # how plausible each candidate curve is
picks = rng_safety.choice(len(safety_grid), size=SAFETY_DRAWS, p=response_weight)   # draw plausible curves by weight
response_intercepts, response_slopes = safety_grid[picks, 0], safety_grid[picks, 1]   # their intercepts and slopes
response_predicted = event_chance(compare_values, response_intercepts, response_slopes, response_centre, response_spread)   # draws x regimens
rows = []                                                                     # start an empty list of table rows
for column, name in enumerate(COMPARE_NAMES):                                 # one row per regimen
    values = response_predicted[:, column] * 100                              # the simple curve's response chance (%)
    rows.append({"regimen": name, "average level (ng/mL)": compare_values[column], "response chance, simple curve (%)": values.mean(),   # add this row to the list
                 "80% range": f"{np.percentile(values, 10):.0f} to {np.percentile(values, 90):.0f}"})
response_curve_table = pd.DataFrame(rows)                                     # collect into a table
display(response_curve_table.round(0))                                        # show it
response_odds = np.exp(response_slopes * np.log(2) / response_spread)         # how the odds of a response change when exposure doubles
print(f"Odds of a response per doubling of exposure: x {np.median(response_odds):.1f} (80% range {np.percentile(response_odds, 10):.1f} to {np.percentile(response_odds, 90):.1f}); "   # show the result as a sentence
      f"chance that response rises with exposure {np.mean(response_slopes > 0) * 100:.0f}%")
print(f"For comparison, the frozen forecast for 400 mg QD with food (ten views, with lesion size): {p_fed.mean() * 100:.0f}% "   # show the result as a sentence
      f"({np.percentile(p_fed, 10) * 100:.0f} to {np.percentile(p_fed, 90) * 100:.0f}); observed: 100 mg BID {observed_by_arm[100]} of 7, "
      f"300 mg BID {observed_by_arm[300]} of 6, 400 mg BID {observed_by_arm[400]} of 7")

# %%
# ---- PLOT A4.37: 400 mg once daily between the two arms, outcome by outcome -------------------------------------------------
plot_legend = ("one row per outcome, response at the top and side effects below the rule: the rate observed on 100 "
               "mg and 300 mg twice daily (plum dots) and what the fitted curves predict for 400 mg once daily with "
               "food (teal dot, with a line for the middle 80% of plausible curves).")   # the legend, printed under the chart
# Chart type: dots, three per row. Alternatives: the tables above.
between_rows = [("Response at week 12", observed_by_arm[100] / 7 * 100, observed_by_arm[300] / 6 * 100, response_predicted[:, COMPARE_NAMES.index("400 mg QD fed")] * 100)]
for event in EVENT_NAMES:                                                     # then the ten side-effect outcomes
    between_rows.append((event, event_counts[event][0] / SAFETY_PATIENTS[100] * 100, event_counts[event][1] / SAFETY_PATIENTS[300] * 100,   # add this row to the list
                         safety_predicted[event][:, COMPARE_NAMES.index("400 mg QD fed")] * 100))
# A second, cruder reading that uses no curve: a straight line between the two observed rates, on the log of the average level
log_position = (np.log(compare_level["400 mg QD fed"]) - np.log(safety_level[100])) / (np.log(safety_level[300]) - np.log(safety_level[100]))   # 0 to 1
rows = []                                                                     # start an empty list of table rows
for name, rate_100, rate_300, predicted in between_rows:                      # one row per outcome
    rows.append({"outcome": name, "100 mg BID, observed (%)": rate_100, "300 mg BID, observed (%)": rate_300,   # add this row to the list
                 "400 mg QD fed, fitted curve (%)": predicted.mean(), "80% range": f"{np.percentile(predicted, 10):.0f} to {np.percentile(predicted, 90):.0f}",
                 "400 mg QD fed, straight line between the arms (%)": rate_100 + log_position * (rate_300 - rate_100)})
between_table = pd.DataFrame(rows)                                            # collect into a table
display(between_table.round(0))                                               # show it
print(f"On the log of the average level, 400 mg QD with food is {log_position:.2f} of the way from 100 mg BID to 300 mg BID")   # show the result as a sentence

fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 1.2))                 # one chart
for position, (name, rate_100, rate_300, predicted) in enumerate(between_rows):   # one row per outcome
    ax.plot([np.percentile(predicted, 10), np.percentile(predicted, 90)], [position, position], color=COLOR_QD_FED)   # 80% range for once daily
    ax.plot(predicted.mean(), position, "D", color=COLOR_QD_FED, markersize=MARKER_SIZE + 1, label="400 mg QD fed, fitted curve" if position == 0 else None)   # draw a line or dots
    ax.plot(rate_100 + log_position * (rate_300 - rate_100), position, "x", color=INK, markersize=MARKER_SIZE, markeredgecolor=INK, markeredgewidth=1.5,   # draw a line or dots
            label="400 mg QD fed, straight line between the arms" if position == 0 else None)
    ax.plot(rate_100, position, MARKER, color=COLOR_ARM[100], markersize=MARKER_SIZE + 2, label="100 mg BID, observed" if position == 0 else None)   # draw a line or dots
    ax.plot(rate_300, position, MARKER, color=COLOR_ARM[300], markersize=MARKER_SIZE + 2, label="300 mg BID, observed" if position == 0 else None)   # draw a line or dots
ax.axhline(0.5, color=INK_SOFT, linewidth=THIN_LINE)                          # a rule between benefit (top row) and side effects
ax.set_yticks(np.arange(len(between_rows)))                                   # one tick per row
ax.set_yticklabels([name for name, _, _, _ in between_rows])                  # row names
ax.set_ylim(len(between_rows) + 0.9, -0.6)                                    # first row on top; an empty strip at the bottom for the legend
ax.set_xlim(-3, 103)                                                          # 0 to 100%
ax.set_xlabel("Patients (%)")                                                 # x-axis title
ax.set_title("400 mg once daily between the two arms")                        # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower center", ncol=2, fontsize=NOTE_SIZE)                     # which mark is which
plot_source = ("Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity); version 10's "
               'exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.37", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A4.38: benefit and harm against blood level on one chart -----------------------------------------------------------
plot_legend = ("the chance of a week-12 response (plum) and of three side-effect outcomes (other colours) against "
               "the average blood level (log scale). Thin vertical lines mark the five regimens. A sweet spot needs "
               "the plum curve to flatten while the others keep climbing.")   # the legend, printed under the chart
# Chart type: lines sharing one percentage axis. Alternatives: Plots A4.32 to A4.35, one outcome at a time.
response_curves = event_chance(level_axis_safety, response_intercepts, response_slopes, response_centre, response_spread) * 100   # response, every curve
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.6))                 # one chart
ax.plot(level_axis_safety, response_curves.mean(axis=0), color=PLUM, label="Response at week 12")   # benefit
for event, colour, style in [("Dose reduction for a side effect", GOLD, "-"), ("High blood sugar", TEAL, "-"), ("Grade 3 or higher", INK, "--")]:   # three harms against response, one line each
    harm = event_chance(level_axis_safety, safety_fit[event][0], safety_fit[event][1], level_centre, level_spread) * 100   # this outcome, every curve
    ax.plot(level_axis_safety, harm.mean(axis=0), color=colour, linestyle=style, label=event)   # harm
for name in COMPARE_NAMES:                                                    # mark the five regimens
    if "fasted" in name and not SHOW_FASTED:                                # the fasted projection only if SHOW_FASTED is on (Section 0b)
        continue                                                               # skip to the next one
    ax.axvline(compare_level[name], color=GREY, linewidth=THIN_LINE)          # a thin line at its level
    ax.text(compare_level[name], 101, name.replace(" fed", "").replace("400 mg QD fasted", "QD fasted").replace("400 mg QD", "QD fed"),
            color=INK_SOFT, fontsize=NOTE_SIZE, rotation=90, va="bottom", ha="center")   # its name, written upwards
ax.set_xscale("log")                                                          # exposure compared in proportions
ax.set_xticks([1500, 2000, 3000, 5000, 8000])                                 # readable ticks
ax.set_xticklabels(["1,500", "2,000", "3,000", "5,000", "8,000"])             # as plain numbers
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on the small in-between ticks
ax.set_ylim(0, 140)                                                           # 0 to 100%, with room for the regimen names
ax.set_yticks(np.arange(0, 101, 20))                                          # ticks stop at 100%
ax.set_xlabel("Average blood level at steady state (ng/mL, log scale)")       # x-axis title
ax.set_ylabel("Patients (%)")                                                 # y-axis title
ax.set_title("Benefit and harm against blood level (fitted curves)")          # chart title
ax.legend(loc="center left", fontsize=NOTE_SIZE)                              # which line is which
plot_source = ("Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity); version 10's "
               'exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.38", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- Check 3: net benefit = chance of a response minus weight x chance of a side-effect outcome --------------------------
NET_EVENTS = ["Dose reduction for a side effect", "Grade 2 or higher", "High blood sugar", "Grade 3 or higher"]   # harms to weigh against response
net_at_regimen = {}                                                           # (harm, weight) -> net benefit at each regimen, for every draw
rows = []                                                                     # start an empty list of table rows
for event in NET_EVENTS:                                                      # one harm at a time
    for weight in [0.5, 1.0, 2.0]:                                            # one response against half, one or two events
        net = (response_predicted - weight * safety_predicted[event]) * 100   # net benefit in points: draws x regimens
        net_at_regimen[(event, weight)] = net                                 # keep for the charts
        best = np.argmax(net, axis=1)                                         # which regimen scores highest in each draw
        qd, low, high = COMPARE_NAMES.index("400 mg QD fed"), COMPARE_NAMES.index("100 mg BID fed"), COMPARE_NAMES.index("300 mg BID fed")   # column numbers
        row = {"harm weighed against response": event, "weight": weight}      # start the row
        for column, name in enumerate(COMPARE_NAMES):                         # share of draws in which each regimen is best
            row[name + ": best (%)"] = np.mean(best == column) * 100           # share of draws in which this regimen is best
        row["QD fed beats 100 mg BID (%)"] = np.mean(net[:, qd] > net[:, low]) * 100   # share of draws in which once daily beats 100 mg
        row["QD fed beats 300 mg BID (%)"] = np.mean(net[:, qd] > net[:, high]) * 100   # ... and 300 mg
        row["QD fed minus 300 mg BID (points)"] = f"{np.mean(net[:, qd] - net[:, high]):+.0f} ({np.percentile(net[:, qd] - net[:, high], 10):+.0f} to {np.percentile(net[:, qd] - net[:, high], 90):+.0f})"   # the difference with 300 mg, and its 80% range
        rows.append(row)                                                      # add the row to the table
net_table = pd.DataFrame(rows)                                                # collect into a table
display(net_table.round({column: 0 for column in net_table.columns if column.endswith("(%)")}))   # show it (shares rounded; weights left as they are)
main_net = net_at_regimen[("Dose reduction for a side effect", NET_BENEFIT_WEIGHT)]   # the main index: response minus dose reduction
harm_curves = event_chance(level_axis_safety, safety_fit["Dose reduction for a side effect"][0], safety_fit["Dose reduction for a side effect"][1], level_centre, level_spread) * 100   # the dose-reduction curve at every level
net_curves = response_curves - NET_BENEFIT_WEIGHT * harm_curves               # the main index at every blood level, for every draw
best_level = level_axis_safety[np.argmax(net_curves, axis=1)]                 # the level at which each draw's index peaks
print(f"Level at which response minus dose reduction peaks: median {np.median(best_level):,.0f} ng/mL "   # show the result as a sentence
      f"(80% of draws: {np.percentile(best_level, 10):,.0f} to {np.percentile(best_level, 90):,.0f}); "
      f"400 mg QD fed is at {compare_level['400 mg QD fed']:,.0f}, 300 mg BID at {compare_level['300 mg BID fed']:,.0f}")

# %%
# ---- PLOT A4.39: net benefit against blood level ----------------------------------------------------------------------------
plot_legend = ("the chance of a response minus the chance of a dose reduction, with equal weights (version 10's "
               "index), at every blood level (line = average, band = middle 80% of draws), with the five regimens "
               "marked and their scores in the legend. The horizontal line at zero means benefit and harm equally "
               "likely. A peak in the middle would be a sweet spot.")   # the legend, printed under the chart
# Chart type: line with a band. Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.6))                 # one chart
ax.fill_between(level_axis_safety, np.percentile(net_curves, 10, axis=0), np.percentile(net_curves, 90, axis=0), color=COLOR_MODEL, alpha=BAND_ALPHA)   # the band
ax.plot(level_axis_safety, net_curves.mean(axis=0), color=COLOR_MODEL, label="Response minus dose reduction (band: 80% of draws)")   # the index
for column, name in enumerate(COMPARE_NAMES):                                 # mark the five regimens
    if "fasted" in name and not SHOW_FASTED:                                # the fasted projection only if SHOW_FASTED is on (Section 0b)
        continue                                                               # skip to the next one
    colour = COLOR_QD_FED if name == "400 mg QD fed" else (COLOR_QD_FASTED if name == "400 mg QD fasted" else COLOR_ARM[int(name[:3])])   # colour by regimen
    ax.plot(compare_level[name], main_net[:, column].mean(), MARKER, color=colour, markersize=MARKER_SIZE + 3, label=f"{name}: {main_net[:, column].mean():+.0f} points")   # draw a line or dots
ax.axhline(0, color=INK_SOFT, linewidth=THIN_LINE)                            # zero: benefit and harm equally likely
ax.set_xscale("log")                                                          # exposure compared in proportions
ax.set_xticks([1500, 2000, 3000, 5000, 8000])                                 # readable ticks
ax.set_xticklabels(["1,500", "2,000", "3,000", "5,000", "8,000"])             # as plain numbers
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on the small in-between ticks
ax.set_ylim(-60, 110)                                                         # room at the top for the legend
ax.set_xlabel("Average blood level at steady state (ng/mL, log scale)")       # x-axis title
ax.set_ylabel("Net benefit (percentage points)")                              # y-axis title
ax.set_title("Net benefit against blood level: is there a peak?")             # chart title
ax.legend(loc="upper center", ncol=2, fontsize=NOTE_SIZE)                     # which mark is which
plot_source = ("Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity); version 10's "
               'exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.39", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A4.40: how often each regimen comes out best ------------------------------------------------------------------------
plot_legend = ('the share of draws in which each regimen has the highest net benefit, for four choices of the harm '
               'that is weighed against response (equal weight). Only the regimens drawn are compared: without '
               'SHOW_FASTED (Section 0b) the fasted projection is left out, so the shares differ from the table '
               'above, which includes it.')   # the legend, printed under the chart
# Chart type: grouped horizontal bars. Alternatives: the table above, which also has other weights.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.8))                 # one chart
bar_height = 0.19                                                             # thickness of each bar within a group
shown_columns = [k for k, name in enumerate(COMPARE_NAMES) if SHOW_FASTED or "fasted" not in name]   # regimens compared (Section 0b, SHOW_FASTED)
for event_index, (event, colour) in enumerate(zip(NET_EVENTS, [PLUM, GOLD, TEAL, GREY])):   # one colour per harm
    best = np.array(shown_columns)[np.argmax(net_at_regimen[(event, NET_BENEFIT_WEIGHT)][:, shown_columns], axis=1)]   # best of those, each draw
    shares = [np.mean(best == column) * 100 for column in shown_columns]      # share of draws, per regimen
    ax.barh(np.arange(len(shown_columns)) + (event_index - 1.5) * bar_height, shares, height=bar_height * 0.9, color=colour, label=f"Response minus: {event.lower()}")   # horizontal bars
ax.set_yticks(np.arange(len(shown_columns)))                                  # one tick per regimen
ax.set_yticklabels([COMPARE_NAMES[k] for k in shown_columns])                                             # regimen names
ax.set_ylim(len(shown_columns) + 0.9, -0.6)                                   # first regimen on top; room at the bottom for the legend
ax.set_xlim(0, 100)                                                           # 0 to 100%
ax.set_xlabel("Share of draws in which the regimen has the highest net benefit (%)")   # x-axis title
ax.set_title("Which regimen comes out best, and how often")                   # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower center", ncol=2, fontsize=NOTE_SIZE)                     # which bar is which
plot_source = ("Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity); version 10's "
               'exposure-response models (Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A4.40", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.**
#
# * **Check 1: 400 mg once daily sits between the two arms on every yardstick, a third to four-fifths of the way up.**
#   Half-way by amount per day, 0.3 to 0.5 by trough, about 0.6 by average level, 0.6 to 0.8 by peak, and 0.7 to 0.8
#   by pathway inhibition. A sweet spot would need benefit to follow a yardstick on which it is near the top (such as
#   inhibition) and harm to follow one on which it is near the middle (such as amount per day or trough). The data
#   cannot say which yardstick each follows; the opposite pairing would make it the worst of both.
# * **Check 2: the curves put it in between on every outcome.** Response about 59% on the simple curve (44 to 75;
#   the frozen forecast, which also uses lesion size, says 64%), against 2 of 7 and 6 of 6 observed in the two arms.
#   Dose reductions about 29% against 9% and 36%; high blood sugar about 20% against 0% and 45%. On these estimates
#   harm rises about twice as steeply with exposure as benefit does (odds x 4 to 5 per doubling for dose reductions and
#   high blood sugar, x 2.2 for response), which is the precondition for a lower dose to come out ahead. The ranges
#   overlap, so this is a lean, not a finding.
# * **Check 3: net benefit is flat from 100 mg BID to 400 mg once daily, then falls.** Response minus dose reduction
#   scores about +30 points on 100 mg BID, +32 on 400 mg once daily fasted, +30 with food, +24 on 300 mg BID and +11
#   on 400 mg BID. 400 mg once daily with food beats 300 mg BID in 82% of draws, by about 6 points (-3 to +14), and
#   beats 100 mg BID in about half. It is the single best regimen in 23% of draws. The level at which the index peaks
#   is anywhere from below 100 mg BID to above 300 mg BID.
# * **The answer depends on what is counted as harm and how heavily.** Weighing response against high blood sugar,
#   400 mg once daily with food comes out best most often (28% of draws). Against Grade 2 or Grade 3 side effects,
#   which barely change with dose, 400 mg BID comes out best. Counting a dose reduction as twice as bad as a response
#   is good makes 100 mg BID best in 71% of draws; counting it half as bad favours the higher doses.
#
# **So, is 400 mg once daily the sweet spot?**
#
# * **Shown:** 400 mg BID is past it. It brought more dose reductions (7 of 10) and more nausea without more responses
#   (4 of 7), and patients ended up taking 77% of the dose.
# * **Shown:** 400 mg once daily with food should land between 100 mg and 300 mg BID on both benefit and harm.
# * **Not shown:** that it is better than both neighbours. With three dose arms the shape of each curve between 100 and
#   300 mg BID is unknown, and a sweet spot is a statement about exactly that shape. The estimates lean its way
#   against 300 mg BID (similar response chance, fewer dose reductions and less high blood sugar) and are a toss-up
#   against 100 mg BID.
# * **What would show it:** the once-daily cohort itself. A response rate near the forecast (about 6 of 10) together
#   with dose reductions and high blood sugar each in about 2 of 10 patients or fewer would put it ahead of 300 mg BID
#   on tolerability at little cost in response. Relay is running both 400 mg once daily and 300 mg BID as expansion
#   doses (investor deck, slide 21), which is the direct test.

# %% [markdown]
# **What Section A4 showed.** The ten views give a week-12 response chance on 400 mg once daily with food of 64% (80%
# range 50 to 77%): the frozen forecast. The views differ mainly in how patients scatter around the fitted line (bell curve
# as fitted 67 to 72%, recalibrated 56 to 61%, borrowed residuals 58 to 68%, yes/no models 55 to 61%). No model predicts a
# held-out dose arm well, which is why the views are mixed rather than one being chosen. Fasted, the forecast is 60% (42 to
# 75%); the food benefit is not validated. If 10 once-daily patients are evaluable, about 6.4 respond (4 to 9). Dose
# reductions, high blood sugar and Grade 3 side effects rise steeply with exposure (dose reductions: odds about 4.6 times
# higher per doubling); once daily with food is predicted to need a dose reduction in 29% of patients. Counting a dose
# reduction as heavily as a response, once daily with food beats 300 mg twice daily in 82% of draws but only matches 100 mg
# twice daily (52%), so the data cannot tell a sweet spot from a simple trade-off.

# %% [markdown]
# ## A5. All 32 Part 1 patients: the first scan
#
# **The question.** How many of all 32 Part 1 patients respond at their first scan? **Why it matters.** Relay will
# report all 32 at ASH, and the first-scan count is the simplest number to check. **What this section does.** Each of the
# 12 unscanned patients borrows the week-12 result of a known patient in the same arm, by a weighted lottery, with tests
# of how the 12 might differ from the 20.
#
# The first 20 week-12 results are known (12 responders). The 12 remaining patients are in the same three arms, so no
# exposure model is needed: each new patient **borrows the week-12 result of a known patient**.
#
# **Toy example: a lottery with tickets.** Three known patients shrank by 10%, 25% and 40%. Give them 1, 1 and 2 tickets
# and draw one: the new patient gets the 40% result half the time, and responds (20% or more) with chance 3/4.
# Now admit that three patients are only a sample: perhaps results like the 10% one are really more common than one in
# four. The **Dirichlet distribution** produces plausible ticket *shares* that wobble around 1 : 1 : 2, more wildly when
# there are few tickets. Each simulated world gets its own shares, so the uncertainty of a small sample is carried along.
#
# The small function below runs the lottery for all simulated worlds at once.

# %% [markdown]
# **How the ranges here are made.** The first-scan count is
# worked out in each of 20,000 simulated worlds (`N_SIM`). In each world the ticket shares, the lottery draws and the
# borrowed results are drawn once. The forecast is the average over the worlds, its 80% range is the middle 80% of them,
# and "the chance of X or more" is the share of worlds with X or more.

# %%
def lottery(weights, random_numbers):                                          # a small function, used below (what it does is in the next line)
    """Draw one ticket per simulated world. 'weights' has one row per world; a bigger weight means more tickets."""
    running_share = np.cumsum(weights, axis=1) / weights.sum(axis=1, keepdims=True)   # running share of tickets along each row, ending at 1
    return (running_share[:, :-1] < random_numbers[:, None]).sum(axis=1)              # the first ticket whose running share reaches the random number


# Toy example in code
toy_results = np.array([-10.0, -25.0, -40.0])                                 # three known patients' changes (%)
toy_tickets = np.array([1.0, 1.0, 2.0])                                       # their tickets
fixed_shares = np.tile(toy_tickets, (20000, 1))                               # the same shares in every simulated world
toy_draw = toy_results[lottery(fixed_shares, rng_toy.random(20000))]          # 20,000 draws
print(f"Toy, fixed shares: the new patient responds in {np.mean(toy_draw <= -20) * 100:.0f}% of draws (exact answer 75%)")   # show the toy's result
wobbly_shares = rng_toy.dirichlet(toy_tickets, size=20000)                    # plausible shares, a new set per world
print("Toy, three sets of plausible shares:", np.round(wobbly_shares[:3], 2).tolist())   # show the toy's result
toy_draw = toy_results[lottery(wobbly_shares, rng_toy.random(20000))]         # 20,000 draws with uncertain shares
chance_by_world = wobbly_shares[:, 1] + wobbly_shares[:, 2]                   # each world's chance of a response
print(f"Toy, uncertain shares: still {np.mean(toy_draw <= -20) * 100:.0f}% on average, but single worlds range from "   # show the toy's result
      f"{np.percentile(chance_by_world, 10) * 100:.0f}% to {np.percentile(chance_by_world, 90) * 100:.0f}%")

# %% [markdown]
# **The real thing.** For a new patient in a given arm:
#
# * every known patient in the **same arm** gets one ticket;
# * all 20 known patients share 3 extra tickets, so that six-out-of-six in the 300 mg arm is not taken as a certainty;
# * the ticket shares vary from world to world, as in the toy.
#
# **Case-mix sensitivities (reviewer's request).** The base case treats new patients as exchangeable with known patients
# in the same arm. Section A1b showed what is known about the remaining 12, one characteristic at a time:
#
# | Characteristic | First 20 | Remaining 12 | Response rate among the 20 |
# |---|---|---|---|
# | Diagnosis PROS | 15 of 20 | 7 of 12 | PROS 60%, LM or VeM 60% |
# | Prior alpelisib or sirolimus | 13 of 20 | 10 of 12 | prior 62%, none 57% |
# | Kinase-domain mutation | 5 of 20 | 5 of 12 | kinase 80%, non-kinase 55%, none documented 50% |
#
# Three sensitivities are run, **one characteristic at a time** (the slide gives each total separately, not who has
# which combination, and 20 patients are too few to fit several at once). In each, a donor who shares the new
# patient's category gets three times the tickets (`CASEMIX_BOOST`). The known totals per arm are respected; which new
# patient is which is arbitrary and does not affect the totals.

# %%
known_w12 = patients["W12"].values                                     # the 20 known week-12 changes (%)
mutation_of_patient = patients["mutation"].values                      # each known patient's mutation class
new_w12 = np.zeros((N_SIM, N_NEW))                                     # simulated week-12 change of each new patient: base case
CASEMIX_GROUPS = ["mutation", "diagnosis", "prior"]                    # the three characteristics, tested one at a time
CASEMIX_LABEL = {"mutation": "mutation class", "diagnosis": "diagnosis", "prior": "prior treatment"}   # readable names
new_w12_casemix = {group: np.zeros((N_SIM, N_NEW)) for group in CASEMIX_GROUPS}   # the same with case-mix tickets, per characteristic
arm_shares = {}                                                        # arm -> plausible ticket shares (one row per world)
for arm in ARMS:                                                       # one arm at a time
    tickets = (arm_of_patient == arm).astype(float) + ARM_PRIOR / N_KNOWN   # 1 per same-arm patient + a small share for everyone
    arm_shares[arm] = rng_forecast.dirichlet(tickets, size=N_SIM)      # uncertain shares, shared by the arm's new patients within a world
for slot in range(N_NEW):                                              # each new patient
    shares = arm_shares[new_arms[slot]]                                # their arm's shares
    random_numbers = rng_forecast.random(N_SIM)                        # one lottery number per world (reused for the sensitivity)
    new_w12[:, slot] = known_w12[lottery(shares, random_numbers)]      # base case: borrow a same-arm result
    for group in CASEMIX_GROUPS:                                       # the three sensitivities, one characteristic at a time
        boost = np.where(category_of_patient[group] == new_labels[group][slot], CASEMIX_BOOST, 1.0)   # triple the tickets of same-category donors
        new_w12_casemix[group][:, slot] = known_w12[lottery(shares * boost, random_numbers)]          # borrow with the boosted tickets

first_scan_count = observed_responders + (new_w12 <= -20).sum(axis=1)                  # 12 known responders + new ones, per world
first_scan_count_casemix = {group: observed_responders + (new_w12_casemix[group] <= -20).sum(axis=1) for group in CASEMIX_GROUPS}   # with case-mix tickets
rows = []                                                              # start an empty list of table rows
for slot in range(N_NEW):                                              # one row per new patient
    entry = {"ID": new_ids[slot], "arm": new_arms[slot], "chance of a week-12 response, base (%)": np.mean(new_w12[:, slot] <= -20) * 100}   # a new table row for this new patient
    for group in CASEMIX_GROUPS:                                       # one column per sensitivity
        entry[f"matched on {CASEMIX_LABEL[group]} (%)"] = np.mean(new_w12_casemix[group][:, slot] <= -20) * 100   # the chance when matched on one more characteristic
    rows.append(entry)                                                 # add the row
new_patient_table = pd.DataFrame(rows)                                 # collect into a table
display(new_patient_table.round(0))                                    # show it
for label, counts in [("Base", first_scan_count)] + [(f"Matched on {CASEMIX_LABEL[group]}", first_scan_count_casemix[group]) for group in CASEMIX_GROUPS]:   # the base case and the case-mix checks
    print(f"{label}: responders at the first scan, all 32: average {counts.mean():.1f}, median {np.median(counts):.0f}, "   # show the result as a sentence
          f"80% range {np.percentile(counts, 10):.0f}-{np.percentile(counts, 90):.0f}")

# %%
# ---- PLOT A5.1: whose result can a new patient borrow? ---------------------------------------------------------------
plot_legend = ("for a new 300 mg patient with a kinase-domain mutation, the average share of the lottery tickets "
               "held by each known patient: base case (plum, the same arm counts most) and the case-mix check (gold, "
               "the same mutation class counts three times). The new patient borrows the week-12 result of the "
               "patient whose ticket is drawn.")   # the legend, printed under the chart
# Chart type: grouped bars. Alternatives: two separate charts; a table.
example_slot = int(np.where((new_arms == 300) & (new_mutation == "K"))[0][0])   # the first new 300 mg patient with a kinase mutation
shares = arm_shares[300]                                                      # base shares for the 300 mg arm
boost = np.where(mutation_of_patient == "K", CASEMIX_BOOST, 1.0)              # case-mix boost for a kinase-mutation patient
base_share = shares.mean(axis=0) * 100                                        # average share of each donor (%)
casemix_share = (shares * boost / (shares * boost).sum(axis=1, keepdims=True)).mean(axis=0) * 100   # the same after the boost
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
positions = np.arange(N_KNOWN)                                                # one group per known patient
ax.bar(positions - 0.2, base_share, width=0.38, color=PLUM, label="Base: same arm")                       # left bar of each pair
ax.bar(positions + 0.2, casemix_share, width=0.38, color=GOLD, label="Case mix: same arm, same class x 3")   # right bar of each pair
ax.set_xticks(positions)                                                      # one tick per known patient
ax.set_xticklabels([f"{pid}\n{arm}\n{mut}" for pid, arm, mut in zip(patients["ID"], arm_of_patient, mutation_of_patient)], fontsize=NOTE_SIZE)   # ID, arm, class
ax.set_ylabel("Share of tickets (%)")                                         # y-axis title
ax.set_title(f"Donors for {new_ids[example_slot]} (new, 300 mg BID, kinase mutation)")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper left")                                                   # which bar is which
plot_source = ('Simulation of Section A5 (20,000 worlds) from Sisk et al., ISSVA 2026, late-breaking presentation, '
               'slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A5.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A5.2: each new patient's chance of responding at the first scan -------------------------------------------
plot_legend = ("one pair of bars per new (unscanned) patient: the chance of responding at the first scan in the base "
               "case (borrowing from the same arm) and when matching on one more characteristic. The chance is set "
               "mostly by the arm; matching moves single patients by a few points.")   # the legend, printed under the chart
# Chart type: grouped bars. Alternatives: dots joined by a line for each patient.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
positions = np.arange(N_NEW)                                                  # one group per new patient
casemix_color = {"mutation": GOLD, "diagnosis": TEAL, "prior": INK}         # one colour per sensitivity
ax.bar(positions - 0.3, new_patient_table["chance of a week-12 response, base (%)"], width=0.19, color=PLUM, label="Base: same arm")   # bars
for index, group in enumerate(CASEMIX_GROUPS):                                # three more bars per patient
    ax.bar(positions - 0.1 + 0.2 * index, new_patient_table[f"matched on {CASEMIX_LABEL[group]} (%)"], width=0.19, color=casemix_color[group],   # bars
           label=f"Matched on {CASEMIX_LABEL[group]}")
ax.set_xticks(positions)                                                      # one tick per new patient
ax.set_xticklabels([f"{pid}\n{arm} mg" for pid, arm in zip(new_ids, new_arms)], fontsize=NOTE_SIZE)   # ID and arm
ax.set_ylim(0, 115)                                                           # room for the legend
ax.set_ylabel("Chance of a week-12 response (%)")                             # y-axis title
ax.set_title("New patients: chance of responding at the first scan")          # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper left", ncol=2)                                           # which bar is which
plot_source = ('Simulation of Section A5 (20,000 worlds) from Sisk et al., ISSVA 2026, late-breaking presentation, '
               'slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A5.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A5.3: responders at the first scan among all 32 ------------------------------------------------------------
plot_legend = ("the chance of each possible number of first-scan responders among all 32 Part 1 patients, over "
               "20,000 simulated worlds: base case (bars) and the three case-mix checks (outlines).")   # the legend, printed under the chart
# Chart type: bars with outlines. Alternatives: sets of bars side by side.
values = np.arange(12, 25)                                                    # possible totals (12 are already known)
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(values, [np.mean(first_scan_count == v) * 100 for v in values], width=BAR_SIZE, color=PLUM, label="Base: same arm")   # base
for group in CASEMIX_GROUPS:                                                  # one outline per sensitivity
    ax.step(values, [np.mean(first_scan_count_casemix[group] == v) * 100 for v in values], where="mid", color=casemix_color[group],   # a step outline
            label=f"Matched on {CASEMIX_LABEL[group]}: {first_scan_count_casemix[group].mean():.1f}")
ax.set_xticks(values)                                                         # a tick for every total
ax.set_xlabel("Responders at the first (week-12) scan among the 32 Part 1 patients")   # x-axis title
ax.set_ylabel("Chance (%)")                                                   # y-axis title
ax.set_title(f"First scan, all 32: {first_scan_count.mean():.1f} responders on average")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper left")                                                   # which shape is which
plot_source = ('Simulation of Section A5 (20,000 worlds) from Sisk et al., ISSVA 2026, late-breaking presentation, '
               'slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A5.3", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.** The remaining 12 include relatively more kinase-domain mutations (5 of 12 against 5 of 20) and
# more previously treated patients (10 of 12 against 13 of 20). Neither moves the first-scan total by more than a
# fraction of a patient: three of the five kinase-mutation patients are in the 300 mg arm, where every known patient
# responded anyway, and prior treatment and diagnosis barely separate responders among the 20. With four or five
# patients per category and arm the data could hardly show more. The base case is kept; the three matched versions are
# carried into Section A6 as scenarios.

# %% [markdown]
# **What Section A5 showed.** About 19.6 of the 32 respond at their first scan (80% range 17 to 22); 12 of them are
# already known. Matching the borrowed results on mutation class, diagnosis or prior treatment leaves the answer at 19.6,
# so the case mix of the 12 unscanned patients barely matters.

# %% [markdown]
# ## A6. All 32 Part 1 patients: later scans
#
# **The question.** By the ASH data cut, how many of the 32 will have *ever* responded, and how many will have a
# *confirmed* response (two scans in a row)?
#
# **Why it matters.** Later scans can turn a non-responder into a responder and an unconfirmed response into a confirmed
# one. These counts are what Relay will report, and they depend on what lesions do between scans, which only eleven
# observed changes show.
#
# **What this section does.** It sets out the eleven observed 12-week changes (A6a), builds three models of what happens
# next (empirical, stop-or-go and plateau; A6b), simulates all 32 patients to the data cut (A6c), and reports the results,
# the working forecast and the sensitivities (A6d), patient by patient (A6e). Section A6f asks whether a response could be
# MRI noise.
#
# The first review named this section as the weakest part of the forecast, and the second asked for a **plateau model**
# to be shown beside the original one with equal prominence. Both are below, run on the same patients, data cut and
# scan schedule.
#
# ### A6a. What has been seen so far between scans
#
# Eight patients have week-12 and week-24 scans; three of them also have a week-36 scan. That gives eleven observed
# 12-week changes. (Correction to my earlier statement: of the three patients with a week-36 scan, **two kept
# shrinking and one, P02, kept growing**.)
#
# **Where these values come from.** Ten of the eleven changes come from the rows W24 and W36 of the ISSVA per-patient
# table (Sisk et al., ISSVA 2026, slide 7): week-24 values for P02, P07, P08, P16, P17, P18 and P20, and week-36 values
# for P02, P18 and P20. The eleventh is P11's week-24 value (-53%), from Relay's case-study slide (*Vascular Anomalies
# Update*, May 2026, slide 20); that scan came after the cutoff and has not yet been centrally reviewed. Nine of the
# eleven changes are further falls; without P11, eight of ten. Both slides follow.

# %%
show_source("sisk_issva2026_s7_patient_table.jpg", "Sisk, ISSVA 2026, slide 7: per-patient table (rows W24 and W36: the later scans)")   # screenshot of the source

# %%
show_source("relay_may2026_s20_vignette_P11.jpg", "Relay, May 2026 deck, slide 20: P11 case study (week-24 value -53%, after the cutoff)")   # screenshot of the source

# %%
rows = []                                                                     # one row per observed 12-week change
for _, row in patients.iterrows():                                            # each known patient
    for label, first, second in [("week 12 to 24", "W12", "W24"), ("week 24 to 36", "W24", "W36")]:   # the two possible intervals
        if not np.isnan(row[second]):                                         # only if the later scan exists
            log_change = np.log((1 + row[second] / 100) / (1 + row[first] / 100))   # log of (volume after / volume before)
            from_p11_slide = row["ID"] == "P11" and second == "W24"           # P11's week-24 value is from deck slide 20
            rows.append({"ID": row["ID"], "interval": label, "from (%)": row[first], "to (%)": row[second],   # add this row to the list
                         "change in remaining volume (%)": np.expm1(log_change) * 100, "log change": log_change,
                         "source": "deck slide 20 (after the cutoff)" if from_p11_slide else "ISSVA slide 7"})
interval_table = pd.DataFrame(rows)                                           # collect into a table
display(interval_table.round({"change in remaining volume (%)": 1, "log change": 3}))   # show it
fell = interval_table["log change"] < 0                                       # True where the lesion shrank further
without_p11 = interval_table["ID"] != "P11"                                   # the changes read off the ISSVA table alone
print(f"Further falls: {fell.sum()} of {len(fell)} changes; without P11's week-24 scan: {(fell & without_p11).sum()} of {without_p11.sum()}")   # show the result as a sentence
assert (fell.sum(), len(fell), (fell & without_p11).sum(), without_p11.sum()) == (9, 11, 8, 10)   # the numbers in the text
donor_change = interval_table["log change"].values                            # the eleven observed changes (log scale)
donor_id = interval_table["ID"].values                                        # whose change each one is
donor_is_first = (interval_table["interval"] == "week 12 to 24").values       # True for week-12-to-24 changes

# ---- PLOT A6.1: the eleven observed 12-week changes --------------------------------------------------------------
plot_legend = ("one bar per observed 12-week change after the first scan (eleven changes): how much each lesion "
               "changed over 12 further weeks, as a share of what was left. Bars below zero shrank further; nine of "
               "eleven did, eight of ten without P11. Plain bars are week 12 to 24, hatched bars week 24 to 36; the "
               "gold bar is P11's value from the case-study slide (deck slide 20, after the cutoff); the others are "
               "from the ISSVA per-patient table (slide 7).")   # the legend, printed under the chart
# Chart type: bars. Alternatives: dots; two charts (one per interval).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
positions = np.arange(len(interval_table))                                    # one bar per observed change
for position, (_, row) in zip(positions, interval_table.iterrows()):          # draw each bar
    ax.bar(position, row["change in remaining volume (%)"], width=BAR_SIZE,    # bars
           color=COLOR_HIGHLIGHT if row["ID"] == "P11" else PLUM,
           hatch="//" if row["interval"] == "week 24 to 36" else None, edgecolor="white")
ax.bar([0], [0], color=PLUM, label="Week 12 to 24")                           # empty bars, only to create legend entries
ax.bar([0], [0], color=PLUM, hatch="//", edgecolor="white", label="Week 24 to 36")   # bars
ax.bar([0], [0], color=COLOR_HIGHLIGHT, label="P11 (case-study slide, after the cutoff)")   # bars
ax.axhline(0, color=INK_SOFT, linewidth=THIN_LINE)                            # zero line
ax.set_xticks(positions)                                                      # one tick per bar
ax.set_xticklabels(interval_table["ID"])                                      # patient labels
ax.set_ylabel("Change in remaining lesion volume over 12 weeks (%)")          # y-axis title
ax.set_title("The eleven observed 12-week changes after week 12")             # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="lower left")                                                   # which bar is which
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); Relay, May 2026 '
               'update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
show_plot("A6.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### A6b. Models of what happens next
#
# **Model 1, empirical (the base case so far).** A lesion's next 12-week change is borrowed from the eleven observed
# changes, with two adjustments.
#
# * *Own history.* If the patient already has two scans, half the next change is their own last change and half is
#   borrowed. (**Toy example:** a patient whose lesion last changed by -6% borrows a -18% change. Their next change is
#   the average on the log scale, about -12%.)
# * *Slowing down.* The change is multiplied by a persistence factor: 0.75 for the next scan and 0.5 after that.
#   (**Toy example:** -12% at full pace becomes about -9% at 0.75 and -6% at 0.5.) The factors are a judgment, not a
#   measurement: of the three patients with a third scan, the two shrinking ones sped up and the growing one kept
#   growing, but they are only three.
#
# **Model 2, plateau.** Each lesion approaches a limit it cannot go beyond, quickly at first and then ever more slowly:
#
# `change at week t = limit x (1 - exp(-rate x t))`
#
# This is plausible biology for a malformation that mixes drug-responsive tissue with structural tissue that will not
# regress. **Toy example** (the reviewer's numbers): a limit of -65% and a half-time of 12 weeks give -32.5% at week
# 12, -48.8% at week 24 and -56.9% at week 36. Each 12-week step is half the one before.
#
# That last property lets two scans reveal the rate. **Toy example:** -30% at week 12 and -45% at week 24. The second
# step (15 points) is half the first (30 points), so the half-time is 12 weeks and the limit is -60%.

# %%
# Toy example in code: a plateau curve, and reading its rate back from two scans
toy_limit, toy_half_time = -65.0, 12.0                                        # limit (%) and half-time (weeks)
toy_rate = np.log(2) / toy_half_time                                          # rate per week
toy_weeks = np.arange(0, 73)                                                  # weeks 0 to 72
toy_path = toy_limit * (1 - np.exp(-toy_rate * toy_weeks))                    # the plateau curve
print("Toy: change at weeks 12, 24, 36 =", np.round(toy_path[[12, 24, 36]], 1))   # -32.5, -48.8, -56.9
step_ratio = (-45.0 - -30.0) / -30.0                                          # second step as a share of the first: 0.5
print(f"Toy: from -30% and -45%: half-time {np.log(2) / (-np.log(step_ratio) / 12):.0f} weeks, limit {-30.0 / (1 - step_ratio):.0f}%")   # show the toy's result

# ---- PLOT A6.2 (toy): a lesion approaching its limit ----------------------------------------------------------------
plot_legend = ("the change in lesion volume from the start (vertical axis) over weeks on treatment for "
               "a lesion that approaches a limit: fast early shrinkage that levels off (curve), with dots at the "
               "scan weeks. The horizontal lines are the limit and the 20% response line.")   # the legend, printed under the chart
# Chart type: line with markers. Alternatives: bars at the scan weeks.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(toy_weeks, toy_path, color=COLOR_PLATEAU)                             # the curve
ax.plot([12, 24, 36], toy_path[[12, 24, 36]], MARKER, color=COLOR_PLATEAU)    # the scan weeks
for week in [12, 24, 36]:                                                     # label the three scans
    ax.text(week + 1.5, toy_path[week] + 4, f"{toy_path[week]:.1f}%", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.axhline(toy_limit, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the limit
ax.text(72, toy_limit - 6, "limit: -65%", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # name it
ax.axhline(-20, color=GREY, linestyle=":", linewidth=THIN_LINE)               # the response threshold
ax.set_xticks(np.arange(0, 73, 12))                                           # a tick at every scan week
ax.set_ylim(-100, 5)                                                          # y-axis range
ax.set_xlabel("Weeks on treatment")                                           # x-axis title
ax.set_ylabel("Lesion volume change from baseline (%)")                       # y-axis title
ax.set_title("Toy example: a lesion approaching a limit of -65%, half-time 12 weeks")   # chart title
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A6.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Rates from the real patients.** A rate can be read from a patient's week-12 and week-24 scans when both show
# shrinkage and the second step is smaller than the first. That works for six of the eight patients. It fails for P02
# (growing) and for P07 (-1.4% then -19.5%: a late responder, which a plateau curve cannot produce).

# %%
rows = []                                                                     # one row per patient with week-12 and week-24 scans
for _, row in patients[patients["W24"].notna()].iterrows():                   # the eight patients
    step_ratio = (row["W24"] - row["W12"]) / row["W12"] if row["W12"] < 0 else np.nan   # second step as a share of the first
    valid = bool(row["W12"] < 0 and 0 < step_ratio < 1)                       # a plateau curve needs shrinkage that slows
    rate = -np.log(step_ratio) / 12 if valid else np.nan                      # rate per week
    rows.append({"ID": row["ID"], "W12 (%)": row["W12"], "W24 (%)": row["W24"], "second step / first step": step_ratio,   # add this row to the list
                 "rate (per week)": rate, "half-time (weeks)": np.log(2) / rate if valid else np.nan,
                 "limit (%)": row["W12"] / (1 - step_ratio) if valid else np.nan})
rate_table = pd.DataFrame(rows)                                               # collect into a table
display(rate_table.round({"second step / first step": 2, "rate (per week)": 3, "half-time (weeks)": 1, "limit (%)": 0}))   # show the table
usable = rate_table["rate (per week)"].notna().values                         # the six patients with a usable rate
plateau_rate = rate_table["rate (per week)"].values[usable]                   # the six donor rates
rate_id = rate_table["ID"].values[usable]                                     # whose rate each one is
own_rate_of = dict(zip(rate_id, plateau_rate))                                # patient ID -> their own rate

# ---- PLOT A6.3: how fast each lesion approaches its limit ---------------------------------------------------------
plot_legend = ("one bar per patient with two or more scans: the half-time (in weeks) of the approach to that "
               "lesion's limit, from the plateau model. Half-times range from 3 to 22 weeks: deep early responders "
               "level off fast; P08 and P11 are slower.")   # the legend, printed under the chart
# Chart type: horizontal bars. Alternatives: dots on a log axis.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT - 0.5))                 # one chart
half_times = np.log(2) / plateau_rate                                         # weeks to get halfway to the limit
ax.barh(np.arange(len(rate_id)), half_times, height=BAR_SIZE, color=[COLOR_HIGHLIGHT if pid == "P11" else COLOR_PLATEAU for pid in rate_id],
        alpha=0.85)                                                           # the bars
for position, (value, pid) in enumerate(zip(half_times, rate_id)):            # value labels
    ax.text(value + 0.4, position, f"{value:.1f} weeks" + (" (case-study slide)" if pid == "P11" else ""), color=INK, fontsize=NOTE_SIZE, va="center")   # a label written on the chart
ax.set_yticks(np.arange(len(rate_id)))                                        # one row per patient
ax.set_yticklabels([f"{pid} ({w12:.0f}% at week 12)" for pid, w12 in zip(rate_id, rate_table["W12 (%)"].values[usable])])   # ID and depth
ax.invert_yaxis()                                                             # first patient on top
ax.set_xlim(0, 32)                                                            # room for the labels
ax.set_xlabel("Half-time of the approach to the limit (weeks)")               # x-axis title
ax.set_title("Plateau model: the six rates that can be read from two scans")  # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); Relay, May 2026 '
               'update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
show_plot("A6.3", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **A check on both models: predict the three week-36 scans from the two before.**
# This is the only out-of-sample test the public data allow, and it has three patients.

# %%
rows = []                                                                     # one row per patient with a week-36 scan
for _, row in patients[patients["W36"].notna()].iterrows():                   # P02, P18, P20
    pid = row["ID"]                                                           # patient label
    own_change = np.log((1 + row["W24"] / 100) / (1 + row["W12"] / 100))      # their own week-12-to-24 change
    others = donor_change[(donor_id != pid) & donor_is_first]                 # other patients' week-12-to-24 changes
    empirical = np.expm1(np.log1p(row["W24"] / 100) + 0.75 * (0.5 * own_change + 0.5 * others)) * 100   # one prediction per borrowed change
    if pid in own_rate_of:                                                    # plateau: use the patient's own rate ...
        rates_used = np.array([own_rate_of[pid]])                              # a patient with two scans: their own rate
    else:                                                                     # ... or every donor rate if they have none
        rates_used = plateau_rate                                              # otherwise: every donor rate
    limit = row["W24"] / (1 - np.exp(-rates_used * 24))                       # the limit implied by the week-24 scan
    plateau = limit * (1 - np.exp(-rates_used * 36))                          # prediction for week 36
    rows.append({"ID": pid, "W12": row["W12"], "W24": row["W24"], "W36 observed": row["W36"],   # add this row to the list
                 "empirical: mean": empirical.mean(), "empirical: low": empirical.min(), "empirical: high": empirical.max(),
                 "plateau: mean": plateau.mean(), "plateau: low": plateau.min(), "plateau: high": plateau.max()})
check_table = pd.DataFrame(rows)                                              # collect into a table
display(check_table.round(1))                                                 # show it

# ---- PLOT A6.4: week-36 scans, predicted and observed --------------------------------------------------------------
plot_legend = ("for the three patients with a week-36 scan: the change from the start predicted at week 36 by the "
               "empirical and the plateau models (marks with 80% ranges), against the value observed at week 36 and "
               "the week-24 starting point. Both models predicted too little further shrinkage for the two shrinking "
               "patients; for the growing patient the empirical model was too hopeful.")   # the legend, printed under the chart
# Chart type: dots with range lines, one group per patient. Alternatives: a table.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for position, row in enumerate(rows):                                         # one group per patient
    ax.plot([position - 0.2] * 2, [row["empirical: low"], row["empirical: high"]], color=COLOR_EMPIRICAL)   # empirical range
    ax.plot(position - 0.2, row["empirical: mean"], MARKER, color=COLOR_EMPIRICAL, label="Empirical model" if position == 0 else None)   # draw a line or dots
    ax.plot([position] * 2, [row["plateau: low"], row["plateau: high"]], color=COLOR_PLATEAU)               # plateau range
    ax.plot(position, row["plateau: mean"], MARKER, color=COLOR_PLATEAU, label="Plateau model" if position == 0 else None)   # draw a line or dots
    ax.plot(position + 0.2, row["W36 observed"], "D", color=INK, label="Observed at week 36" if position == 0 else None)   # what happened
    ax.plot(position + 0.2, row["W24"], "D", color="white", markeredgecolor=GREY, label="Week 24 (starting point)" if position == 0 else None)   # draw a line or dots
ax.set_xticks(np.arange(len(rows)))                                           # one tick per patient
ax.set_xticklabels([row["ID"] for row in rows])                               # patient labels
ax.set_xlim(-0.6, 2.6)                                                        # room at both ends
ax.set_ylabel("Lesion volume change from baseline at week 36 (%)")            # y-axis title
ax.set_title("Predicting the three week-36 scans from the two scans before")  # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
ax.legend(loc="lower left")                                                   # which mark is which
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); Relay, May 2026 '
               'update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
show_plot("A6.4", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading the check.** Continued shrinkage does not contradict a plateau, as the reviewer noted. But a plateau
# predicts that each step is *smaller* than the last, and for P18 and P20 the week-24-to-36 step was *larger* than
# the week-12-to-24 step, so the plateau model under-predicted both. The empirical model missed in the same direction
# by less, and was too hopeful for the growing patient. Three patients cannot choose between the models.
# What the plateau model adds is a different answer to the question that matters for the forecast: **can a patient who
# was just short of 20% at week 12 still get there?**
#
# **Both models on one patient.** P05 was at -15.9% at week 12. The two charts below show where each model thinks
# P05 could be at weeks 24 and 36.

# %%
# ---- PLOT A6.5 and 6.6 (two charts): possible paths for P05 under each model -----------------------------------------
# What they show: 40 simulated paths under the empirical model, and the six possible paths under the plateau model
# (one per donor rate). Under the plateau model the fast rates leave P05 short of the line for good.
# Chart type: thin lines. Alternatives: a histogram of the week-36 value.
p05_w12 = float(patients.loc[patients["ID"] == "P05", "W12"].iloc[0])         # -15.9%
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # the empirical chart
for _ in range(40):                                                           # 40 simulated paths
    step_1 = 0.75 * rng_toy.choice(donor_change)                              # first further change: borrowed, at 0.75 pace
    step_2 = 0.50 * rng_toy.choice(donor_change)                              # second further change: borrowed, at 0.5 pace
    w24 = np.expm1(np.log1p(p05_w12 / 100) + step_1) * 100                    # week-24 value
    w36 = np.expm1(np.log1p(w24 / 100) + step_2) * 100                        # week-36 value
    ax.plot([12, 24, 36], [p05_w12, w24, w36], color=COLOR_EMPIRICAL, linewidth=0.8, alpha=0.5)   # one path
ax.plot(12, p05_w12, MARKER, color=INK)                                       # the known scan
ax.axhline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response threshold
ax.set_xticks([12, 24, 36])                                                   # scan weeks
ax.set_ylim(-45, 0)                                                           # same scale on both charts
ax.set_xlabel("Weeks on treatment")                                           # x-axis title
ax.set_ylabel("Lesion volume change from baseline (%)")                       # y-axis title
ax.set_title("P05 under the empirical model: 40 possible paths")              # chart title
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); Relay, May 2026 '
               'update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
plot_legend = ("possible paths for patient P05 under the empirical model: 40 simulated paths of the change in lesion "
               "volume from the start (vertical axis) over weeks on treatment, from P05's known scan. The horizontal "
               "line is the 20% response line.")   # the legend, printed under the chart
show_plot("A6.5", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # the plateau chart
weeks_axis = np.linspace(12, 36, 50)                                          # weeks 12 to 36
label_height = -100.0                                                         # height of the previous label (start far below the chart)
for rate, pid in sorted(zip(plateau_rate, rate_id)):                          # one path per donor rate, slowest (deepest) first
    limit = p05_w12 / (1 - np.exp(-rate * 12))                                # the limit implied by -15.9% at week 12
    path = limit * (1 - np.exp(-rate * weeks_axis))                           # the plateau curve from week 12 on
    ax.plot(weeks_axis, path, color=COLOR_PLATEAU, linewidth=1.2)             # one path
    label_height = max(path[-1], label_height + 1.8)                          # keep labels at least 1.8 points apart
    ax.text(36.4, label_height, f"rate of {pid}", color=INK_SOFT, fontsize=NOTE_SIZE, va="center")   # whose rate
ax.plot(12, p05_w12, MARKER, color=INK)                                       # the known scan
ax.axhline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response threshold
ax.set_xticks([12, 24, 36])                                                   # scan weeks
ax.set_xlim(11, 41)                                                           # room for the labels
ax.set_ylim(-45, 0)                                                           # same scale on both charts
ax.set_xlabel("Weeks on treatment")                                           # x-axis title
ax.set_ylabel("Lesion volume change from baseline (%)")                       # y-axis title
ax.set_title("P05 under the plateau model: one path per donor rate")          # chart title
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); Relay, May 2026 '
               'update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
plot_legend = ("possible paths for patient P05 under the plateau model: the six possible paths, one per donor rate "
               "(labelled with whose rate it is), from P05's known scan. The horizontal line is the 20% response "
               "line; the fast rates leave P05 short of the line for good.")   # the legend, printed under the chart
show_plot("A6.6", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### A6b (continued). A third model, and three things neither model had
#
# The reviewer's point: the empirical model lets every lesion keep improving (P03 and P04, hardly changed at week 12,
# get a better-than-even chance of responding), while the plateau model gives the same patients no chance at all.
# Neither extreme is supported by eight patients with a second scan.
#
# **Model 3, stop-or-go.** The empirical model, except that each lesion has a chance (`P_PERMANENT_STOP`) of having
# stopped shrinking for good after its latest scan. The only evidence: of the eight patients with a second scan, seven
# shrank further and one (P02) did not. The rule of succession (explained below for treatment stops) turns "1 of 8"
# into (1 + 1) / (8 + 2) = **20%**, which is the value used. A coin flip would be hard to square with the data: if half
# of all lesions stopped after week 12, seeing at most one of eight stall would happen only about 4% of the time.
# The evidence covers a single 12-week step, so Plot A6.17 shows every value from 0 (the empirical model) to 100%.
# **Toy example:** a patient the empirical model gives a 60% chance of crossing 20% gets 0.8 x 60% = 48% here.
#
# **Donors are now weighted by patient, not by scan (reviewer's point).** Three patients (P02, P18, P20) contribute two
# observed changes each, and two changes from one patient are not two independent pieces of evidence. Each donor
# *patient* now holds one ticket, split between their changes. **Toy example:** with donors A (changes -30% and -40%)
# and B (-5%), "by scan" draws each change one time in three (average -25%); "by patient" draws B's change half the
# time and each of A's a quarter of the time (average -20%). A sensitivity keeps the old weighting, and another gives triple tickets to donors
# with the same week-12 status as the patient (responders borrow mostly from responders).
#
# **MRI measurement error (reviewer's point).** So far each MRI volume was treated as exact. In reality
# `measured volume = true volume x measurement error`, and a patient at -19.5% or -20.7% could land on either side of the
# line on a repeat reading. **Toy example:** a lesion truly at -21% read with a 5% error (as a share of the remaining
# volume) is recorded anywhere from about -16% to -26% in 80% of readings; it is read as a response
# only about 60% of the time. No reproducibility figure for this trial's central volumetric read is public, so the
# base case stays at zero and three illustrative errors (3%, 5%, 10%) are run as sensitivities. One caution: the
# borrowed 12-week changes were themselves measured with error, so adding error on top overstates it a little.
#
# **Stopping treatment (reviewer's point).** A missed scan and a permanent stop are different things: after a stop there
# are no further scans at all. What is public: **none of the 32 patients had stopped by the cutoff**, although 7 of the
# 10 patients in the 400 mg arm had a dose reduction. The 20 scanned patients had completed 31 twelve-week intervals between them without
# a stop. **Toy example (the rule of succession):** after 0 events in 31 tries, a fair guess for the chance at the next
# try is (0 + 1) / (31 + 2) = 3%, and anything up to about 7% is plausible. The base case uses 3% per 12 weeks in every
# arm; a pessimistic sensitivity uses 10% (20% in the 400 mg arm). Stops before a patient's first scan are not
# modelled: such a patient might not count as response-evaluable at all, which would shrink the denominator below 32.

# %%
# Toy examples in code
toy_changes = np.array([-30.0, -40.0, -5.0])                                  # donor A's two changes, then donor B's one
by_scan = np.array([1, 1, 1]) / 3                                             # one ticket per change
by_patient = np.array([0.5 / 2, 0.5 / 2, 0.5])                                # one ticket per patient, split between their changes
print(f"Toy: average borrowed change, by scan {np.sum(toy_changes * by_scan):.1f}%, by patient {np.sum(toy_changes * by_patient):.1f}%")   # show the toy's result
toy_true = np.log(1 - 0.21)                                                   # a lesion truly at -21% (log of the remaining volume)
toy_read = np.expm1(toy_true + rng_toy.normal(0, 0.05, 20000)) * 100          # 20,000 readings with a 5% measurement error
print(f"Toy: true -21%, 5% measurement error: read between {np.percentile(toy_read, 10):.0f}% and {np.percentile(toy_read, 90):.0f}% "   # show the toy's result
      f"in 80% of readings; read as a response {np.mean(toy_read <= -20) * 100:.0f}% of the time")
print(f"Toy: if half of all lesions stopped, the chance that at most 1 of 8 stalls is {(1 + 8) / 2 ** 8 * 100:.0f}%; "   # show the toy's result
      f"rule of succession for 1 of 8: {(1 + 1) / (8 + 2) * 100:.0f}%")
intervals_completed = int(patients[["W12", "W24", "W36"]].notna().sum().sum())   # twelve-week intervals completed by the 20 scanned patients
print(f"Completed 12-week intervals without a permanent stop: {intervals_completed}; rule of succession: {1 / (intervals_completed + 2) * 100:.0f}% "   # show the result as a sentence
      f"per interval; 90% sure it is below {(1 - 0.1 ** (1 / (intervals_completed + 1))) * 100:.0f}%")

# ---- PLOT A6.7 (toy): what a 5% measurement error does to a lesion truly at -21% ---------------------------------------
plot_legend = ("a histogram of repeat MRI readings of one lesion that is truly 21% smaller, with a 5% "
               "reading error. The vertical line is the 20% response line: the readings fall on both sides of it, so "
               "one lesion can read as a response at one scan and not at the next.")   # the legend, printed under the chart
# Chart type: histogram. Alternatives: a bell curve; a box plot.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.hist(toy_read, bins=np.linspace(-36, -6, 41), color=PLUM)                  # the readings
ax.axvline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response line
top = ax.get_ylim()[1]                                                        # height of the tallest bar (with matplotlib's margin)
ax.set_ylim(0, top * 1.12)                                                    # a little head-room for the two labels
ax.text(-20.4, top * 1.03, "read as a response", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # left of the line
ax.text(-19.6, top * 1.03, "read as no response", color=INK_SOFT, fontsize=NOTE_SIZE, ha="left")   # right of the line
ax.set_xlabel("Recorded change from baseline (%)")                            # x-axis title
ax.set_ylabel("Number of readings")                                           # y-axis title
ax.set_title("Toy example: a lesion truly at -21%, read with 5% error")       # chart title
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A6.7", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### A6c. The simulation for all 32 patients
#
# **How many further scans?** MRIs are every 12 weeks. A window is assumed for the new data cut (base: 22 to 30 weeks
# after 15 April, that is mid-September to mid-November 2026; this is version 10's window, kept here as a record; from
# version 40 the main report assumes 27 October to 24 November). Each known patient's last scan fell somewhere in the
# 12 weeks before the cutoff, and each new patient's first scan somewhere in the 12 weeks after it. The number of
# further scans follows by arithmetic. Each scheduled scan has a 95% chance of being done.
#
# **Counting.** *Ever responded* = 20% or more at any scan. *Confirmed* = 20% or more at two scans in a row.
#
# **New in this generation:** donors weighted by patient; the stop-or-go model; MRI error and permanent stops as described
# above. Every scenario is defined in Section A0 (`SCENARIOS`).
#
# **Changes made in the fourth generation (code review items)**
#
# * **P06** crossed 20% at its week-24 scan, taken up to five weeks after the cutoff. Its depth is unknown, so it is
#   simulated, keeping only outcomes in which it crossed. P06 then continues like any other patient and can confirm at
#   whichever later scan is done.
# * **P11**'s week-24 value comes from a case-study slide. It counts as a confirmed response with 95% chance (central
#   review pending); a later centrally-read response settles it either way. One scenario drops the slide value.
# * **Missed scans** no longer freeze the lesion: it keeps changing, and only the measurement is missed.
# * **Donors** now include the three week-24-to-36 changes. One scenario goes back to the eight used before.
# * The scenario with no follow-up is named for what it is: the cutoff data plus the twelve first scans.

# %% [markdown]
# **How the ranges here are made.** Every unknown above is
# drawn again in each of 20,000 simulated worlds per scenario: the ticket shares (a Dirichlet distribution, so that the
# shares are themselves uncertain), the borrowed changes, the data-cut week, whether each scan is done and, where set, each
# MRI reading error. Counts are averages over the worlds; 80% ranges are the middle 80% of them.

# %%
# ---- PLOT A6.8: how many further scans fit before the data cut? ------------------------------------------------------
plot_legend = ("the chance of each number of further scans before the data cut (base window, 22 to 30 weeks after "
               "the cutoff): for a patient scanned before the cutoff (one bar) and for a new patient after their "
               "first scan (the other). Known patients get one to three more scans, new patients none to two.")   # the legend, printed under the chart
# Chart type: grouped bars. Alternatives: a timeline.
cut_example = rng_toy.uniform(22, 30, 20000)                                  # the data cut, weeks after 15 April (base window)
scans_known = np.floor((cut_example + rng_toy.uniform(0, 12, 20000)) / 12)    # known patient: last scan 0-12 weeks before the cutoff
scans_new = np.floor((cut_example - rng_toy.uniform(0, 12, 20000)) / 12)      # new patient: first scan 0-12 weeks after the cutoff
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
values = np.arange(0, 4)                                                      # 0 to 3 further scans
ax.bar(values - 0.2, [np.mean(scans_known == v) * 100 for v in values], width=0.38, color=PLUM, label="A patient scanned before the cutoff")   # bars
ax.bar(values + 0.2, [np.mean(scans_new == v) * 100 for v in values], width=0.38, color=GOLD, label="A new patient (after their first scan)")   # bars
ax.set_xticks(values)                                                         # a tick per count
ax.set_ylim(0, 100)                                                           # room for the legend above the bars
ax.set_xlabel("Further scans scheduled before the data cut (base window)")    # x-axis title
ax.set_ylabel("Chance (%)")                                                   # y-axis title
ax.set_title("How much follow-up the assumed data cut allows")                # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper right")                                                  # which bar is which
plot_source = ('Simulation of Section A6c from Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 '
               '(per-patient table) and Relay, May 2026 update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
show_plot("A6.8", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
LOG_CUT = np.log(0.8)                                                         # the 20% line on the log-volume scale
results = {}                                                                  # scenario name -> who responded in each simulated world

for scenario in SCENARIOS:                                                    # run the whole simulation once per scenario
    is_plateau = scenario["model"] == "plateau"                               # which model this run uses

    # ---- what this scenario may borrow from ----
    use = np.ones(len(donor_change), dtype=bool)                              # start with all eleven observed changes
    if scenario["drop_p11"]:                                                   # the scenario leaves P11's change out
        use = use & (donor_id != "P11")                                       # without P11's change
    if scenario["donors"] == "week 12 to 24 only":                             # the scenario uses week 12 to 24 changes only
        use = use & donor_is_first                                            # without the three week-24-to-36 changes
    changes = donor_change[use]                                               # the changes available to borrow
    change_owner = donor_id[use]                                              # whose change each one is
    if scenario["donor_weighting"] == "by patient":                           # one ticket per donor PATIENT, split between their changes
        owners = list(dict.fromkeys(change_owner))                            # the donor patients, each named once
        owner_shares = rng_forecast.dirichlet(np.ones(len(owners)), size=N_SIM)   # how common each patient's kind of course is (uncertain)
        change_shares = np.zeros((N_SIM, len(changes)))                       # to be filled: the share of each single change
        for column, owner in enumerate(owners):                               # one donor patient at a time
            theirs = change_owner == owner                                    # this patient's one or two changes
            change_shares[:, theirs] = owner_shares[:, [column]] / theirs.sum()   # their share, split equally
    else:                                                                     # "by scan": one ticket per observed change (fourth generation)
        change_shares = rng_forecast.dirichlet(np.ones(len(changes)), size=N_SIM)   # how common each change is: one set of shares per world
    owner_responded = np.array([week12_response[(patients["ID"] == owner).values].iloc[0] for owner in change_owner])   # donor's week-12 status
    rates = plateau_rate[rate_id != "P11"] if scenario["drop_p11"] else plateau_rate   # the plateau rates available to borrow
    rate_shares = rng_forecast.dirichlet(np.ones(len(rates)), size=N_SIM)     # how common each rate is, per world
    cut_week = rng_forecast.uniform(scenario["cut_weeks"][0], scenario["cut_weeks"][1], N_SIM)   # the data-cut week, one per world
    first_scans = new_w12 if scenario["first_scan"] == "by arm" else new_w12_casemix[scenario["first_scan"]]   # the new patients' week-12 results
    mri_sd = scenario["mri_cv"]                                               # measurement error of one MRI volume (log scale; equal to the CV when small)

    ever = np.zeros((N_SIM, N_ALL), dtype=bool)                               # responder at any scan, per world and patient
    confirmed = np.zeros((N_SIM, N_ALL), dtype=bool)                          # responder at two scans in a row

    for slot in range(N_ALL):                                                 # one patient at a time
        # ---------- step 1: what is known about this patient ----------
        if slot < N_KNOWN:                                                    # a patient scanned before the cutoff
            row = patients.iloc[slot]                                         # their record
            patient_id = row["ID"]                                            # their label
            arm = int(row["dose_BID"])                                        # their dose arm
            known = [v for v in [row["W12"], row["W24"], row["W36"]] if not np.isnan(v)]   # scans seen so far (%)
            p11_scan_used = patient_id == "P11" and not scenario["drop_p11"]  # is P11's case-study scan in play?
            if patient_id == "P11" and scenario["drop_p11"]:                   # this scenario leaves P11 out
                known = known[:1]                                             # keep only P11's week-12 scan
            latest = np.full(N_SIM, known[-1])                                # the latest scan value, in every world
            previous = np.full(N_SIM, known[-2]) if len(known) >= 2 else None # the scan before it, if any
            weeks_on_drug = 12.0 * len(known)                                 # treatment week of the latest scan
            positive = [v <= -20 for v in known]                              # which known scans were responses
            is_ever = np.full(N_SIM, any(positive))                           # already a responder?
            last_positive = np.full(N_SIM, positive[-1])                      # was the latest scan a response?
            is_confirmed = np.full(N_SIM, any(a and b for a, b in zip(positive[:-1], positive[1:])))   # two responses in a row already?
            weeks_since_scan = rng_forecast.uniform(0, 12, N_SIM)             # latest scan fell 0-12 weeks before the cutoff
            if p11_scan_used:                                                 # P11's week-24 scan came 0-5 weeks AFTER the cutoff ...
                weeks_since_scan = -rng_forecast.uniform(0, 5, N_SIM)          # P11's scan came 0 to 5 weeks after the cutoff
                is_confirmed = rng_forecast.random(N_SIM) < P11_CONFIRMED_BY_BICR   # ... and awaits central review
            own_rate = own_rate_of.get(patient_id) if (patient_id != "P11" or p11_scan_used) else None   # their own plateau rate, if readable
        else:                                                                 # a new patient
            patient_id = new_ids[slot - N_KNOWN]                              # their label
            arm = int(new_arms[slot - N_KNOWN])                               # their dose arm
            latest = first_scans[:, slot - N_KNOWN].copy()                    # their simulated week-12 value
            previous = None                                                   # no earlier scan
            weeks_on_drug = 12.0                                              # the latest scan is week 12
            is_ever = latest <= -20                                           # responder at the first scan?
            last_positive = is_ever.copy()                                    # the latest scan is that first scan
            is_confirmed = np.zeros(N_SIM, dtype=bool)                        # one scan cannot confirm
            weeks_since_scan = -rng_forecast.uniform(0, 12, N_SIM)            # their week-12 scan fell 0-12 weeks after the cutoff
            own_rate = None                                                   # no rate of their own
        week12_status = np.full(N_SIM, bool(positive[0])) if slot < N_KNOWN else is_ever.copy()   # responder at the first scan? (per world)
        same_status = owner_responded[None, :] == week12_status[:, None]      # which donors share this patient's week-12 status
        my_shares = change_shares * np.where(same_status, scenario["status_boost"], 1.0)   # optionally give those donors more tickets

        # ---------- step 2: P06's week-24 scan (after the cutoff): simulate its depth, knowing it crossed 20% ----------
        if patient_id == "P06":
            if is_plateau:                                                     # plateau model:
                crosses = known[0] * (1 + np.exp(-12 * rates)) <= -20         # donor rates that take -18.2% past -20% by week 24
                own_rate = rates[lottery(rate_shares * crosses, rng_forecast.random(N_SIM))]   # one of those rates, per world
                week_24 = latest * (1 + np.exp(-12 * own_rate))               # the week-24 value that rate implies
            else:                                                              # empirical model:
                crosses = np.log1p(known[0] / 100) + changes <= LOG_CUT       # donor changes that take -18.2% past -20%
                step = changes[lottery(my_shares * crosses, rng_forecast.random(N_SIM))]   # one of those changes, per world
                week_24 = np.expm1(np.log1p(latest / 100) + step) * 100       # the week-24 value that change implies
            previous, latest, weeks_on_drug = latest, week_24, 24.0           # week 24 is now the latest scan
            is_ever[:] = True                                                 # P06 is a responder ...
            last_positive[:] = True                                           # ... and its latest scan is a response
            weeks_since_scan = -rng_forecast.uniform(0, 5, N_SIM)             # that scan came 0-5 weeks after the cutoff
        n_future = np.floor((cut_week + weeks_since_scan) / 12)               # further scans that fit before the data cut

        # ---------- step 3: set up the model for this patient ----------
        # MRI error: the latest reading is the true size times an unknown error, so the true size is the reading with that error taken off.
        true_log = np.log1p(latest / 100) - rng_forecast.normal(0, mri_sd, N_SIM)   # log of the TRUE remaining volume at the latest scan
        if is_plateau:                                                         # plateau model: the lesion's own rate, or a borrowed one
            rate = own_rate if own_rate is not None else rates[lottery(rate_shares, rng_forecast.random(N_SIM))]   # own rate, or a borrowed one
            limit = np.maximum(np.expm1(true_log) * 100 / (1 - np.exp(-rate * weeks_on_drug)), -99.0)   # where this lesion is heading (not past -99%)
        else:                                                                  # empirical model: its own last change, if any
            own_change = np.log((1 + latest / 100) / (1 + previous / 100)) if previous is not None else None   # their own last change
            log_remaining = true_log                                          # the lesion's true size, which the model moves forward
        stopped = rng_forecast.random(N_SIM) < scenario["stop_shrinking"]     # stop-or-go: has this lesion stopped changing for good?
        on_treatment = np.ones(N_SIM, dtype=bool)                             # nobody had stopped treatment at the cutoff

        # ---------- step 4: up to three further scans ----------
        for scan_number in [1, 2, 3]:
            if is_plateau:                                                     # plateau model:
                value = limit * (1 - np.exp(-rate * (weeks_on_drug + 12 * scan_number)))   # the plateau curve at that week
            else:                                                              # empirical model:
                change = changes[lottery(my_shares, rng_forecast.random(N_SIM))]           # borrow an observed change
                if own_change is not None:                                     # a patient with an own last change
                    change = OWN_HISTORY_WEIGHT * own_change + (1 - OWN_HISTORY_WEIGHT) * change   # blend with their own last change
                change = np.where(rng_forecast.random(N_SIM) < scenario["zero_chance"], 0.0, change)   # optional: no change in this one interval
                change = np.where(stopped, 0.0, change)                       # stop-or-go: no change in any interval
                log_remaining = log_remaining + scenario["persistence"][scan_number - 1] * change   # the lesion moves on, scanned or not
                value = np.expm1(log_remaining) * 100                         # as a % change from baseline
            on_treatment = on_treatment & (rng_forecast.random(N_SIM) >= scenario["stop_treatment"][arm])   # still on treatment 12 weeks on?
            happens = (n_future >= scan_number) & (rng_forecast.random(N_SIM) < scenario["p_scan"]) & on_treatment   # scheduled, done, and still treated
            measured = np.expm1(np.log1p(value / 100) + rng_forecast.normal(0, mri_sd, N_SIM)) * 100   # what the MRI reads: true size times a new error
            now_positive = measured <= -20                                    # would this scan be read as a response?
            is_confirmed = is_confirmed | (happens & last_positive & now_positive)   # two measured responses in a row
            is_ever = is_ever | (happens & now_positive)                      # a measured response at any scan
            last_positive = np.where(happens, now_positive, last_positive)    # the latest *measured* scan

        ever[:, slot] = is_ever                                               # store this patient's results
        confirmed[:, slot] = is_confirmed                                      # store who has a confirmed response in each world

    results[scenario["name"]] = {"ever": ever, "confirmed": confirmed}        # store this scenario
print(f"Ran {len(SCENARIOS)} scenarios x {N_SIM:,} simulated worlds x {N_ALL} patients")   # show the result as a sentence
# %% [markdown]
# ### A6d. Results: three models and the working forecast
#
# The **working forecast** draws its simulated worlds from the three models in the proportions set by
# `LATER_SCAN_WEIGHTS` (equal by default), as the reviewer recommended: there is not enough validation to put most of
# the weight on any one of them.

# %% [markdown]
# **How the ranges here are made.** Each model's count is the average over its
# 20,000 worlds, with the middle 80% as its range. The working forecast takes its worlds from the three models in the
# proportions of `LATER_SCAN_WEIGHTS` (equal by default) and pools them, so its 80% range is the middle 80% of the pooled
# worlds.

# %%
# ---- The working forecast: worlds drawn from the three models by weight -------------------------------------------
all_arms = np.concatenate([arm_of_patient, new_arms])                  # dose arm of all 32 patients
MODEL_NAMES = list(LATER_SCAN_WEIGHTS)                                 # the three headline models, in a fixed order
MODEL_COLOR = {"EMPIRICAL": COLOR_EMPIRICAL, "STOP-OR-GO": COLOR_STOP_OR_GO, "PLATEAU": COLOR_PLATEAU}   # one colour per model
MODEL_LABEL = {"EMPIRICAL": "Empirical", "STOP-OR-GO": "Stop-or-go", "PLATEAU": "Plateau"}               # names for chart legends
WORKING = "WORKING FORECAST (three models)"                            # the name of the mixed run
total_weight = sum(LATER_SCAN_WEIGHTS.values())                        # used to turn weights into shares
parts = {"ever": [], "confirmed": []}                                  # worlds taken from each model
for name, weight in LATER_SCAN_WEIGHTS.items():                        # each model
    picks = rng_forecast.integers(0, N_SIM, size=int(round(N_SIM * weight / total_weight)))   # which of its worlds to take
    for what in ["ever", "confirmed"]:                                 # the same worlds for both ways of counting
        parts[what].append(results[name][what][picks])                         # this model's draws for the working forecast
results[WORKING] = {what: np.concatenate(values) for what, values in parts.items()}   # stored like any other run
working = results[WORKING]                                             # short name

# ---- Scenario table: responders out of 32 --------------------------------------------------------------------
report_names = MODEL_NAMES + [WORKING] + [scenario["name"] for scenario in SCENARIOS if scenario["group"] == "variant"]   # rows to report
rows = []                                                              # start an empty list of table rows
for name in report_names:                                              # one row per run
    ever_count = results[name]["ever"].sum(axis=1)                     # ever-responders out of 32, per world
    confirmed_count = results[name]["confirmed"].sum(axis=1)           # confirmed responders, per world
    rows.append({"scenario": name,
                 "ever responded: average": ever_count.mean(),         # average over all worlds
                 "ever: 80% range": f"{np.percentile(ever_count, 10):.0f}-{np.percentile(ever_count, 90):.0f}",
                 "ever: rate (%)": ever_count.mean() / N_ALL * 100,    # as a response rate
                 "confirmed: average": confirmed_count.mean(),
                 "confirmed: 80% range": f"{np.percentile(confirmed_count, 10):.0f}-{np.percentile(confirmed_count, 90):.0f}",
                 "confirmed: rate (%)": confirmed_count.mean() / N_ALL * 100})
scenario_table = pd.DataFrame(rows)                                    # collect into a table
display(scenario_table.round({"ever responded: average": 1, "ever: rate (%)": 0, "confirmed: average": 1, "confirmed: rate (%)": 0}))   # show the table
scenario_table.to_csv("zovega_scenarios_gen10.csv", index=False)        # keep a CSV copy

# %%
# ---- PLOT A6.9 and 6.10 (two charts): how many of the 32 respond ---------------------------------------------------------
# What they show: the chance of each possible total by the data cut. Bars = working forecast; outlines = the three
# models it is made of. The models differ far more on "ever responded" than on "confirmed".
# Chart type: bars with three outlines. Alternatives: grouped bars; cumulative curves (Plots A6.11 and A6.12).
for what, title in [("ever", "Ever responded by the data cut"), ("confirmed", "Confirmed response by the data cut")]:   # one chart each
    values = np.arange(14, 33)                                                # totals to show
    count_working = working[what].sum(axis=1)                                 # totals per world, working forecast
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                   # a new single chart
    ax.bar(values, [np.mean(count_working == v) * 100 for v in values], width=BAR_SIZE, color=GREY, alpha=0.55,
           label=f"Working forecast: average {count_working.mean():.1f}")     # the bars
    for name in MODEL_NAMES:                                                  # one outline per model
        counts = results[name][what].sum(axis=1)                              # totals per world
        ax.step(values, [np.mean(counts == v) * 100 for v in values], where="mid", color=MODEL_COLOR[name],   # a step outline
                label=f"{MODEL_LABEL[name]} model: average {counts.mean():.1f}")
    ax.set_xticks(values[::2])                                                # a tick at every second total
    ax.set_xlabel("Responders among the 32 Part 1 patients")                  # x-axis title
    ax.set_ylabel("Chance (%)")                                               # y-axis title
    ax.set_title(title)                                                       # chart title
    ax.grid(axis="x", visible=False)                                          # no vertical gridlines behind bars
    ax.legend(loc="upper left" if what == "ever" else "upper right")          # in whichever corner is empty
    plot_source = ('Simulation of Section A6c (20,000 worlds per model) from Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table) and Relay, May 2026 update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
    plot_legend = (f"the chance of each possible number of Part 1 patients (out of 32) who {'ever responded' if what == 'ever' else 'had a confirmed response (two responses in a row)'} "
                   "by the data cut, over the simulated worlds: the working forecast (bars) and the three models it is "
                   "made of (outlines). The models differ far more on ever responded than on confirmed.")   # the legend, printed under the chart
    show_plot("A6.9" if what == "ever" else "A6.10", plot_legend, plot_source)                                # draw the chart (and save a copy)

# %%
# ---- Chance of reaching a given head count (reviewer's request: thresholds, not only expected counts) ------------------
rows = []                                                                     # start an empty list of table rows
for what, label in [("ever", "ever responded"), ("confirmed", "confirmed")]:  # both ways of counting
    for name in [WORKING] + MODEL_NAMES:                                      # the working forecast, then each model
        counts = results[name][what].sum(axis=1)                              # totals per world
        entry = {"count": label, "run": name}                                 # start the row
        for threshold in PART1_THRESHOLDS:                                    # head counts from Section A0
            entry[f"at least {threshold} ({threshold / N_ALL * 100:.0f}%)"] = np.mean(counts >= threshold) * 100   # chance of reaching it (%)
        rows.append(entry)                                                    # add the row
part1_threshold_table = pd.DataFrame(rows)                                    # collect into a table
print("Chance (%) that at least this many of the 32 Part 1 patients are reported as responders")   # show the result as a sentence
display(part1_threshold_table.round(0))                                       # show it

# ---- PLOT A6.11 and 6.12 (two charts): chance of at least k responders among the 32 -------------------------------------
# What they show: the forecast read as "what is the chance of seeing at least this many?". These are the charts to hold
# the 14 December numbers against.
# Chart type: bars for the working forecast with a line per model. Alternatives: the table above.
for what, title in [("ever", "Ever responded: chance of at least k of 32"), ("confirmed", "Confirmed: chance of at least k of 32")]:   # one chart each
    values = np.arange(16, 32)                                                # head counts to show
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                   # a new single chart
    count_working = working[what].sum(axis=1)                                 # totals per world, working forecast
    at_least = [np.mean(count_working >= v) * 100 for v in values]            # chance of v or more
    ax.bar(values, at_least, width=BAR_SIZE, color=GREY, alpha=0.55, label="Working forecast")   # the bars
    for v, share in zip(values, at_least):                                    # value labels
        ax.text(v, share + 1.5, f"{share:.0f}", ha="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
    for name in MODEL_NAMES:                                                  # one line per model
        counts = results[name][what].sum(axis=1)                              # totals per world
        ax.plot(values, [np.mean(counts >= v) * 100 for v in values], color=MODEL_COLOR[name], label=f"{MODEL_LABEL[name]} model")   # draw a line or dots
    ax.set_xticks(values)                                                     # a tick for every head count
    ax.set_ylim(0, 112)                                                       # room for the labels
    ax.set_xlabel("k = responders among the 32 Part 1 patients")              # x-axis title
    ax.set_ylabel("Chance of at least k (%)")                                 # y-axis title
    ax.set_title(title)                                                       # chart title
    ax.grid(axis="x", visible=False)                                          # no vertical gridlines behind bars
    ax.legend(loc="upper right")                                              # which mark is which
    plot_source = ('Simulation of Section A6c (20,000 worlds per model) from Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table) and Relay, May 2026 update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
    plot_legend = (f"the chance of seeing at least k Part 1 patients (out of 32) who {'ever responded' if what == 'ever' else 'had a confirmed response (two responses in a row)'} "
                   "by the data cut: the working forecast (bars) and each model (lines). These are the charts to hold "
                   "the 14 December numbers against.")   # the legend, printed under the chart
    show_plot("A6.11" if what == "ever" else "A6.12", plot_legend, plot_source)                               # draw the chart (and save a copy)

# %%
# ---- PLOT A6.13 and 6.14 (two charts): every scenario ---------------------------------------------------------------
# What they show: the average (dot) and 80% range (line) of the number of responders in each scenario.
# Black = working forecast; other colours = the model the scenario is built on.
# Chart type: dots with range lines. Alternatives: a table (above).
settings_of = {scenario["name"]: scenario for scenario in SCENARIOS}          # look a scenario's settings up by name
for what, title in [("ever", "Ever responded"), ("confirmed", "Confirmed response")]:   # one chart each
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 3.2))             # a new single chart, taller for about 25 rows
    for position, name in enumerate(report_names):                            # one row per run
        counts = results[name][what].sum(axis=1)                              # totals per world
        if name == WORKING:                                                    # the working forecast in black
            colour = INK                                                      # the working forecast in black
        elif settings_of[name]["model"] == "plateau":                          # plateau-model scenarios
            colour = COLOR_PLATEAU                                            # plateau-based runs
        else:                                                                  # empirical and stop-or-go scenarios
            colour = COLOR_STOP_OR_GO if settings_of[name]["stop_shrinking"] > 0 else COLOR_EMPIRICAL   # stop-or-go or empirical
        ax.plot([np.percentile(counts, 10), np.percentile(counts, 90)], [position, position], color=colour)   # 80% range
        ax.plot(counts.mean(), position, MARKER, color=colour)                # the average
        ax.text(np.percentile(counts, 90) + 0.3, position, f"{counts.mean():.1f}", color=INK, fontsize=NOTE_SIZE, va="center")   # value label
    ax.set_yticks(np.arange(len(report_names)))                               # one tick per scenario
    ax.set_yticklabels(report_names, fontsize=NOTE_SIZE)                      # scenario names
    ax.invert_yaxis()                                                         # first scenario on top
    ax.set_xlim(2 if what == "confirmed" else 15, 33)                         # x-axis range
    ax.set_xlabel("Responders among the 32 Part 1 patients")                  # x-axis title
    ax.set_title(f"{title}: every scenario")                                  # chart title
    ax.grid(axis="y", visible=False)                                          # no horizontal gridlines
    plot_source = ('Simulation of Section A6c (20,000 worlds per model) from Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table) and Relay, May 2026 update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
    plot_legend = (f"one row per scenario tested: the average number of Part 1 patients who {'ever responded' if what == 'ever' else 'had a confirmed response (two responses in a row)'} "
                   "(dot) and its 80% range over the simulated worlds (line). Black is the working forecast; other "
                   "colours mark the model each scenario is built on.")   # the legend, printed under the chart
    show_plot("A6.13" if what == "ever" else "A6.14", plot_legend, plot_source)                               # draw the chart (and save a copy)

# %%
# ---- PLOT A6.15 and 6.16 (two charts): how the answer depends on the date of the data cut ----------------------------
# What they show: each point is a run with the data cut fixed at that week. Later cuts mean more scans, so more
# patients have had the chance to respond and to confirm. Confirmed counts are far more sensitive to timing.
# Chart type: lines with markers. Alternatives: bars per cut week.
cut_dates = ["22 Jul", "19 Aug", "16 Sep", "14 Oct", "11 Nov", "9 Dec"]       # calendar dates of weeks 14, 18, ... 34 after 15 April 2026
for what, title in [("ever", "Ever responded"), ("confirmed", "Confirmed response")]:   # one chart each
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                   # a new single chart
    for name in MODEL_NAMES:                                                  # one line per model
        averages = [results[f"cut week {week}, {name}"][what].sum(axis=1).mean() for week in SWEEP_WEEKS]   # average total at each cut week
        ax.plot(SWEEP_WEEKS, averages, marker=MARKER, color=MODEL_COLOR[name], label=f"{MODEL_LABEL[name]} model")   # the line
    ax.set_xticks(SWEEP_WEEKS)                                                # a tick at each tested week
    ax.set_xticklabels([f"week {week}\n{date}" for week, date in zip(SWEEP_WEEKS, cut_dates)])   # week and calendar date
    ax.set_ylim(10, 32)                                                       # y-axis range
    ax.set_xlabel("Date of the data cut (weeks after 15 April 2026)")         # x-axis title
    ax.set_ylabel("Responders among 32 (average)")                            # y-axis title
    ax.set_title(f"{title}: sensitivity to the date of the data cut")         # chart title
    ax.legend(loc="lower right")                                              # which line is which
    plot_source = ('Simulation of Section A6c (20,000 worlds per model) from Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table) and Relay, May 2026 update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
    plot_legend = (f"the average number of Part 1 patients who {'ever responded' if what == 'ever' else 'had a confirmed response (two responses in a row)'} "
                   "for each week of the data cut after 15 April 2026, one line per model. Later cuts mean more scans, so more patients have had the chance to respond and to "
                   "confirm. Confirmed counts move far more with the date than ever-responded counts.")   # the legend, printed under the chart
    show_plot("A6.15" if what == "ever" else "A6.16", plot_legend, plot_source)                               # draw the chart (and save a copy)

# %%
# ---- PLOT A6.17: the stop-or-go model at every chance of a permanent stop -------------------------------------------------
plot_legend = ("the average number of Part 1 patients who ever responded and who had a confirmed response (two "
               "lines), against the chance that a lesion has stopped changing for good (stop-or-go model). At 0% the "
               "model is the empirical model; at 100% no lesion changes after its latest scan. The vertical line is "
               "the base value, 20%. The answer moves in a straight line, so any other value can be read off.")   # the legend, printed under the chart
# Chart type: two lines with markers. Alternatives: a table.
stop_table = pd.DataFrame([{"chance of a permanent stop (%)": chance * 100,
                            "ever responded": results[f"permanent stop {chance:.0%}"]["ever"].sum(axis=1).mean(),
                            "confirmed": results[f"permanent stop {chance:.0%}"]["confirmed"].sum(axis=1).mean()} for chance in SWEEP_STOP])
display(stop_table.round(1))                                                  # the numbers behind the chart
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(stop_table["chance of a permanent stop (%)"], stop_table["ever responded"], marker=MARKER, color=PLUM, label="Ever responded")   # draw a line or dots
ax.plot(stop_table["chance of a permanent stop (%)"], stop_table["confirmed"], marker=MARKER, color=GOLD, label="Confirmed")   # draw a line or dots
ax.axvline(P_PERMANENT_STOP * 100, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the base value
ax.set_xticks(stop_table["chance of a permanent stop (%)"])                   # a tick at each tested value
ax.set_ylim(14, 30)                                                           # y-axis range
ax.set_xlabel("Chance that a lesion has stopped changing for good (%)")       # x-axis title
ax.set_ylabel("Responders among 32 (average)")                                # y-axis title
ax.set_title("Stop-or-go model: sensitivity to the chance of a permanent stop")   # chart title
ax.legend(loc="lower left")                                                   # which line is which
plot_source = ('Simulation of Section A6c (20,000 worlds per model) from Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table) and Relay, May 2026 update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
show_plot("A6.17", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A6.18 and 6.19 (two charts): MRI measurement error ----------------------------------------------------------------
# What they show: the average number of responders under each model as the assumed measurement error grows.
# The errors are illustrative; no reproducibility figure for the central read is public.
# Chart type: lines with markers. Alternatives: grouped bars.
mri_values = [0.0] + MRI_CV_TESTS                                             # 0 (the base case) and the test values
rows = []                                                                     # the numbers behind the charts
for what, title in [("ever", "Ever responded"), ("confirmed", "Confirmed response")]:   # one chart each
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                   # a new single chart
    for name in MODEL_NAMES:                                                  # one line per model
        averages = [results[name if cv == 0 else f"MRI error {cv:.0%}, {name}"][what].sum(axis=1).mean() for cv in mri_values]   # average total
        ax.plot(np.array(mri_values) * 100, averages, marker=MARKER, color=MODEL_COLOR[name], label=f"{MODEL_LABEL[name]} model")   # the line
        rows.append({"count": title, "model": MODEL_LABEL[name], **{f"error {cv:.0%}": average for cv, average in zip(mri_values, averages)}})   # add this row to the list
    ax.set_xticks(np.array(mri_values) * 100)                                 # a tick at each tested error
    ax.set_ylim(16, 30)                                                       # y-axis range
    ax.set_xlabel("Measurement error of one MRI volume (%, illustrative)")    # x-axis title
    ax.set_ylabel("Responders among 32 (average)")                            # y-axis title
    ax.set_title(f"{title}: sensitivity to MRI measurement error")            # chart title
    ax.legend(loc="lower left")                                               # which line is which
    plot_source = ('Simulation of Section A6c (20,000 worlds per model) from Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table) and Relay, May 2026 update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
    plot_legend = (f"the average number of Part 1 patients who {'ever responded' if what == 'ever' else 'had a confirmed response (two responses in a row)'} "
                   "under each model, as the assumed MRI measurement error grows. The errors are illustrative: no reproducibility figure for the trial's central read is public.")   # the legend, printed under the chart
    show_plot("A6.18" if what == "ever" else "A6.19", plot_legend, plot_source)                               # draw the chart (and save a copy)
mri_table = pd.DataFrame(rows)                                                # collect into a table
display(mri_table.round(1))                                                   # show it

# %%
# ---- By arm, three models ---------------------------------------------------------------------------------------------
rows = []                                                                     # start an empty list of table rows
arm_summary = {}                                                              # (model, arm, what) -> counts per world
for arm in ARMS:                                                              # one row per arm
    in_arm = all_arms == arm                                                  # which of the 32 are in this arm
    entry = {"arm": f"{arm} mg BID", "patients": arm_size[arm], "known responders (with P06)": int(observed_by_arm[arm]) + (1 if arm == 100 else 0)}   # 100 mg includes P06
    for name in MODEL_NAMES + [WORKING]:                                      # the three models and the working forecast
        for what in ["ever", "confirmed"]:                                    # both ways of counting
            counts = results[name][what][:, in_arm].sum(axis=1)               # totals in this arm, per world
            arm_summary[(name, arm, what)] = counts                            # keep the counts for the chart
            entry[f"{MODEL_LABEL.get(name, 'Working')}: {what}"] = f"{counts.mean():.1f} ({np.percentile(counts, 10):.0f}-{np.percentile(counts, 90):.0f})"   # average and 80% range, as text
    rows.append(entry)                                                        # add the row
arm_table = pd.DataFrame(rows)                                                # collect into a table
display(arm_table)                                                            # show it (average, with the 80% range in brackets)

# ---- PLOT A6.20 and 6.21 (two charts): responders by arm, ever and confirmed ----------------------------------------------
# What they show: the models agree on the 300 mg arm and differ most on the 100 and 400 mg arms, where the near
# misses are.
# Chart type: dots with 80% range lines. Alternatives: grouped bars.
for what, title in [("ever", "Ever responded"), ("confirmed", "Confirmed response")]:   # one chart each
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                   # a new single chart
    for position, arm in enumerate(ARMS):                                     # one group per arm
        for index, name in enumerate(MODEL_NAMES):                            # three models per group
            counts = arm_summary[(name, arm, what)]                           # totals per world
            offset = (index - 1) * 0.16                                       # place within the group
            ax.plot([position + offset] * 2, [np.percentile(counts, 10), np.percentile(counts, 90)], color=MODEL_COLOR[name])   # 80% range
            ax.plot(position + offset, counts.mean(), MARKER, color=MODEL_COLOR[name], label=f"{MODEL_LABEL[name]} model" if position == 0 else None)   # draw a line or dots
        ax.plot([position - 0.3, position + 0.3], [arm_size[arm]] * 2, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # arm size
    ax.set_xticks(np.arange(3))                                               # one tick per arm
    ax.set_xticklabels([f"{arm} mg BID\n({arm_size[arm]} patients)" for arm in ARMS])   # arm names
    ax.set_ylim(0, 12)                                                        # y-axis range
    ax.set_ylabel("Responders (dashed = all patients in the arm)")            # y-axis title
    ax.set_title(f"{title} by arm")                                           # chart title
    ax.grid(axis="x", visible=False)                                          # no vertical gridlines
    ax.legend(loc="lower right")                                              # which colour is which
    plot_source = ('Simulation of Section A6c (20,000 worlds per model) from Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table) and Relay, May 2026 update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
    plot_legend = (f"for each arm, the number of patients who {'ever responded' if what == 'ever' else 'had a confirmed response (two responses in a row)'} "
                   "by the data cut under each model (dot with its 80% range); the dashed mark is the number of patients "
                   "in the arm. The models agree on the 300 mg arm and differ most on the 100 and 400 mg arms, where the "
                   "near misses are.")   # the legend, printed under the chart
    show_plot("A6.20" if what == "ever" else "A6.21", plot_legend, plot_source)                               # draw the chart (and save a copy)

# %% [markdown]
# ### A6e. Patient by patient

# %%
rows = []                                                                     # start an empty list of table rows
for slot in range(N_ALL):                                                     # all 32 patients
    if slot < N_KNOWN:                                                        # a known patient
        row = patients.iloc[slot]                                             # their record
        entry = {"ID": row["ID"], "dose_BID": int(row["dose_BID"]), "best change so far (%)": np.nanmin([row["W12"], row["W24"], row["W36"]])}   # a scanned patient's row
        note = row["note"] if isinstance(row["note"], str) else ""            # the note from the patient table
    else:                                                                     # a new patient
        entry = {"ID": new_ids[slot - N_KNOWN], "dose_BID": int(new_arms[slot - N_KNOWN]), "best change so far (%)": np.nan}   # a new patient's row
        note = f"Not scanned at cutoff; first-scan chance {np.mean(new_w12[:, slot - N_KNOWN] <= -20):.2f}"   # their first-scan chance, as a note
    for what in ["ever", "confirmed"]:                                        # both ways of counting
        for name in MODEL_NAMES + [WORKING]:                                  # three models, then the working forecast
            entry[f"P {what}: {MODEL_LABEL.get(name, 'working')}"] = results[name][what][:, slot].mean()   # share of worlds
    entry["note"] = note                                                      # the note goes last
    rows.append(entry)                                                        # add the finished row
patient_forecast = pd.DataFrame(rows).round(2)                                # collect into a table, two decimals
patient_forecast.to_csv("zovega_patient_forecast_gen10.csv", index=False)      # keep a CSV copy
display(patient_forecast.astype(object).fillna(""))                           # show the table, missing values blank

# %%
# ---- PLOT A6.22: chance of ever responding, for every patient who had not responded at the cutoff --------------------
plot_legend = ("one row per patient who had not responded at the cutoff: the chance of ever reaching a 20% reduction "
               "by the data cut under each of the three models (one bar each). The models agree on the clear cases "
               "and split on the near misses and on patients who had hardly changed; the stop-or-go model sits "
               "between the other two.")   # the legend, printed under the chart
# Chart type: grouped horizontal bars. Alternatives: dots joined by a line for each patient.
undecided = [slot for slot in range(N_ALL) if slot >= N_KNOWN or not week12_response.iloc[slot]]   # non-responders at week 12, and new patients
positions = np.arange(len(undecided))                                         # one row per patient
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 2.6))                 # one chart, taller for 20 rows
for index, name in enumerate(MODEL_NAMES):                                    # three bars per patient
    ax.barh(positions + (index - 1) * 0.27, [results[name]["ever"][:, slot].mean() * 100 for slot in undecided], height=0.25,   # horizontal bars
            color=MODEL_COLOR[name], label=f"{MODEL_LABEL[name]} model")
ax.set_yticks(positions)                                                      # one tick per patient
ax.set_yticklabels([f"{patient_forecast['ID'].iloc[slot]} ({patient_forecast['dose_BID'].iloc[slot]} mg"   # y-axis tick labels
                    + (f", {patient_forecast['best change so far (%)'].iloc[slot]:+.1f}%)" if slot < N_KNOWN else ", new)") for slot in undecided])
ax.set_ylim(len(undecided) + 2.6, -1)                                         # first patient on top; empty rows at the bottom for the legend
ax.set_xlim(0, 100)                                                           # 0 to 100%
ax.set_xlabel("Chance of ever reaching a 20% reduction by the data cut (%)")  # x-axis title
ax.set_title("Patients without a response at the cutoff: chance of responding")   # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower right", ncol=3)                                          # which bar is which
plot_source = ('Simulation of Section A6c; Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient '
               'table)')   # where the data come from, printed under the chart
show_plot("A6.22", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A6.23: chance of a confirmed response, for every patient not confirmed at the cutoff ------------------------
plot_legend = ("one row per patient without a confirmed response at the cutoff: the chance of a confirmed response "
               "(a 20% reduction at two scans in a row) by the data cut under each of the three models (one bar "
               "each).")   # the legend, printed under the chart
# Chart type: grouped horizontal bars. Alternatives: dots joined by a line for each patient.
unconfirmed = [slot for slot in range(N_ALL) if slot >= N_KNOWN or patients["April_BOR"].iloc[slot] != "cVR"]   # everyone except the four confirmed
positions = np.arange(len(unconfirmed))                                       # one row per patient
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 4.0))                 # one chart, taller for 28 rows
for index, name in enumerate(MODEL_NAMES):                                    # three bars per patient
    ax.barh(positions + (index - 1) * 0.27, [results[name]["confirmed"][:, slot].mean() * 100 for slot in unconfirmed], height=0.25,   # horizontal bars
            color=MODEL_COLOR[name], label=f"{MODEL_LABEL[name]} model")
ax.set_yticks(positions)                                                      # one tick per patient
ax.set_yticklabels([f"{patient_forecast['ID'].iloc[slot]} ({patient_forecast['dose_BID'].iloc[slot]} mg"   # y-axis tick labels
                    + (f", {patient_forecast['best change so far (%)'].iloc[slot]:+.1f}%)" if slot < N_KNOWN else ", new)") for slot in unconfirmed],
                   fontsize=NOTE_SIZE)
ax.set_ylim(len(unconfirmed) + 2.6, -1)                                       # first patient on top; empty rows at the bottom for the legend
ax.set_xlim(0, 100)                                                           # 0 to 100%
ax.set_xlabel("Chance of a confirmed response by the data cut (%)")           # x-axis title
ax.set_title("Patients not confirmed at the cutoff: chance of confirming")    # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower right", ncol=3)                                          # which bar is which
plot_source = ('Simulation of Section A6c; Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient '
               'table)')   # where the data come from, printed under the chart
show_plot("A6.23", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **How to read Plot A6.23** (Chance of a confirmed response, for every patient not confirmed at the cutoff). The same comparison for confirmation (a 20% reduction at two scans in a row).

# %% [markdown]
# ### A6f. Could a response be MRI noise? What the EPIK-P2 placebo arm says (added in version 20)
#
# The base case treats each MRI volume as exact (setting `MRI_CV = 0`), and Section A6d tests reading errors of 3%, 5%
# and 10%, because no reproducibility figure for the trial's central read is public. A placebo arm measures the same thing
# from the other side: if readings were noisy, some lesions that did not change would still *read* 20% smaller and count
# as responses. EPIK-P2, alpelisib's placebo-controlled trial, used the same rule as ReInspire (a fall of 20% or more in
# the summed volume of up to three target lesions, read centrally on MRI) and posted its results on ClinicalTrials.gov:
# at week 16, **0 of 27 adults and 0 of 28 children on placebo responded**. Untreated lesions in this disease tend to
# grow, not shrink (in a natural-history series, 26 of 30 grew between two MRIs a median of six years apart), so a
# placebo response would have had to come from noise.
#
# **Toy example: noise between two scans.** Say each reading is off by about 10% (a coefficient of variation, CV, of
# 10%). The change between two readings of an unchanged lesion then has a spread of about √2 × 10% = 14% on the log
# scale. Reading 20% smaller means a log change of ln(0.8) = −0.22, which is 0.22 / 0.14 = 1.6 spreads below zero, and a
# bell curve puts 5.7% of readings that far down. Among 55 placebo patients, about 3 false "responders" would be
# expected; seeing none would happen only (1 − 0.057)^55 = 4% of the time.
#
# **On the real numbers.** The cell below does this for a range of errors. Zero of 55 puts the false-response rate below
# 6.5% (upper end of the exact 95% interval), which caps the reading error at about 10%. The appendix's test values (3%,
# 5%, 10%) sit at or under that cap, and the base case's exact readings fit the placebo arm best. Two cautions: placebo
# patients without a readable week-16 scan were counted as non-responders, and summing up to three lesions averages
# some noise away, so the cap is approximate. Even at the cap, noise alone would make few unchanged lesions
# read as a response (about 1 in 15), against 12 of 20 on zovegalisib.
#
# **Sources.** EPIK-P2 results posted on ClinicalTrials.gov ([NCT04589650](https://clinicaltrials.gov/study/NCT04589650),
# outcome "Proportion of participants with response at week 16 by BIRC"), read with the trial-registry connector.
# Natural history: [Fraissenon et al. 2026](https://doi.org/10.1016/j.ejrad.2026.113108), full text read as the
# [medRxiv preprint](https://doi.org/10.64898/2026.03.09.26347786) of March 2026. In 30 untreated patients scanned a
# median of 6.3 years apart, every target lesion grew (by 2.6% to 233%, median +38%) and none shrank, so the lesions
# themselves do not drift down: a fall of 20% needs the drug, or a reading error of the size bounded above.

# %% [markdown]
# **How the ranges here are made.** The cap on false responses is the upper end of the exact 95%
# range of the placebo count, worked out from that count alone (responders out of patients on placebo): the true rate at
# which a count as low as the one seen, or lower, would happen only 2.5% of the time.

# %%
# ---- Toy example in code: a 10% reading error --------------------------------------------------------------------------
toy_cv = 0.10                                                                 # each MRI reading off by about 10%
toy_false = norm.cdf(np.log(0.8) / (toy_cv * np.sqrt(2)))                    # share of unchanged lesions read 20% smaller
print(f"Toy: {toy_false:.1%} of unchanged lesions read as a response; chance of none in 55: {(1 - toy_false) ** 55:.0%}")   # show the toy's result

# ---- The real numbers: which reading errors fit 0 placebo responders out of 55? -----------------------------------------
PLACEBO_RESPONDERS, PLACEBO_PATIENTS = 0, 27 + 28                             # EPIK-P2 placebo arms at week 16 (adults + children)
false_rate_cap = beta_dist.ppf(0.975, PLACEBO_RESPONDERS + 1, PLACEBO_PATIENTS - PLACEBO_RESPONDERS)   # upper end, exact 95% interval
cv_grid = np.linspace(0.01, 0.20, 191)                                        # reading errors from 1% to 20%
false_rate = norm.cdf(np.log(0.8) / (cv_grid * np.sqrt(2)))                   # share of unchanged lesions read 20% smaller
chance_none = (1 - false_rate) ** PLACEBO_PATIENTS                            # chance that no placebo patient reads as a response
cv_cap = cv_grid[np.argmax(false_rate > false_rate_cap)]                      # the smallest error that breaks the cap
placebo_table = pd.DataFrame({"reading error (CV, %)": [0, 3, 5, 10, 15, 20]})   # base case, the A6d tests, and two larger errors
placebo_rate = norm.cdf(np.log(0.8) / (np.maximum(placebo_table["reading error (CV, %)"], 1e-9) / 100 * np.sqrt(2)))   # 0% CV -> rate 0
placebo_table["false responses per 100 unchanged lesions"] = placebo_rate * 100   # false responses per 100 unchanged lesions
placebo_table["expected among the 55 on placebo"] = placebo_rate * PLACEBO_PATIENTS   # expected false responses among the 55 placebo patients
placebo_table["chance of seeing none (%)"] = (1 - placebo_rate) ** PLACEBO_PATIENTS * 100   # chance that none of the 55 reads as a response
display(placebo_table.round(2))                                               # show it
print(f"0 of {PLACEBO_PATIENTS} on placebo: false-response rate below {false_rate_cap:.1%} (95%), so the reading error is at most about {cv_cap:.0%}")   # show the result as a sentence

# %%
# ---- PLOT A6.24: how likely is a placebo arm with no responders, for each reading error? --------------------------------
plot_legend = ("the chance that none of 55 unchanged placebo lesions reads as 20% smaller (vertical axis), against "
               "the MRI reading error (horizontal axis, coefficient of variation). The vertical lines mark the "
               "appendix's test values; above about 10%, a placebo arm with no responders becomes unlikely.")   # the legend, printed under the chart
# Chart type: a line over the unknown error. Alternatives: the table above alone.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(cv_grid * 100, chance_none * 100, color=PLUM)                         # chance of zero placebo responders
for index, cv in enumerate(MRI_CV_TESTS):                                     # the appendix's test values
    ax.axvline(cv * 100, color=GREY, linestyle=":", linewidth=THIN_LINE,
               label="Test values in A6d (3%, 5%, 10%)" if index == 0 else None)   # one legend entry for all three
ax.axvline(cv_cap * 100, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE,
           label=f"Largest error that fits 0 of 55 (about {cv_cap:.0%})")     # the cap from 0 of 55
ax.set_xlim(0, 20)                                                            # errors
ax.set_ylim(0, 105)                                                           # chances
ax.legend(loc="upper right")                                                  # which line is which
ax.set_xlabel("MRI reading error (coefficient of variation, %)")              # x-axis title
ax.set_ylabel("Chance that no placebo patient reads as a response (%)")       # y-axis title
ax.set_title("EPIK-P2's placebo arm rules out MRI errors much above 10%")      # chart title
plot_source = ('EPIK-P2 results on ClinicalTrials.gov (NCT04589650) (placebo arm); Sisk et al., ISSVA 2026, '
               'late-breaking presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A6.24", plot_legend, plot_source)                                                            # draw the chart (and save a copy)
# %% [markdown]
# **What Section A6 showed.** The three models agree on confirmed responses (21.3 to 22.5 of 32) and differ more on
# "ever responded" (23.2 to 26.8). The working forecast is 25.1 ever responded (80% range 22 to 28) and 21.9 confirmed
# (19 to 25). The date of the data cut matters most for confirmed counts: an early cut with a slow scan pace gives about
# 17, a late cut about 25. P11's case-study scan, donor weighting and case mix each move "ever responded" by under one
# patient. The chance of at least 22 confirmed is 58%, and of at least 24, 24%. In EPIK-P2, none of 55 placebo patients
# responded, which caps the MRI reading error at about 10%; even at that cap, noise alone would make about 1 in 15
# unchanged lesions read as a response, against 12 of 20 on zovegalisib.

# %% [markdown]
# ## A7. Zovegalisib against alpelisib: the drug, the lesion size, or the patients?
#
# **Why it matters.** Alpelisib (Vijoice) is the only approved drug for PROS, so zovegalisib's value depends on how much
# better it is. A trial-to-trial comparison can mislead when the trials count differently or treat different patients.
#
# **What this section does.** It checks whether zovegalisib's lesions are smaller (A7a), compares the two drugs at the
# same ages and with the same way of counting (A7b), then at comparable lesion sizes (A7c) and at comparable target
# inhibition (A7d), looks at mutation and diagnosis (A7e), and adds it all up (A7f). The main report's Section 6 carries
# the short version, with the drug as patients actually take it.
#
# Relay's slides set zovegalisib's 60% response rate beside 27% for alpelisib (the only approved drug for PROS).
# The question asked here: **is that gap the drug, or could it come from who was treated?** In particular, are
# zovegalisib's lesions smaller, and do the two drugs look alike once lesions of similar size are compared?
#
# **The alpelisib data** come from EPIK-P1, a look-back at 57 patients treated under compassionate use. Thirty-seven had
# a measurable target lesion and 32 of those had a scan at week 24. Sources: the FDA's multi-discipline review of
# NDA 215039, the FDA approval summary (Singh et al., Clin Cancer Res 2024) and the trial publication (Canaud et al.,
# Genet Med 2023). **No patient-by-patient list of lesion size and response is public for alpelisib**; the FDA review
# gives them by age group. That limits what can be done, and every comparison below is between two different trials.
#
# **How the two trials differ**
#
# | | Alpelisib (EPIK-P1) | Zovegalisib (ReInspire Part 1) |
# |---|---|---|
# | Design | Look-back at compassionate use; severe or life-threatening disease | Prospective, randomised between three doses |
# | Ages | 2 to 38 (median 14); 16 of 37 under 12 | 12 to 63 (median 24.5); nobody under 12 |
# | Dose | Under 18: started on 50 mg once daily (under a third of adult exposure). Adults: 250 mg | 100, 300 or 400 mg twice daily |
# | Scan used for response | Week 24 | Week 12 |
# | Response | 20% or more off the summed target-lesion volume, with no lesion growing 20% and no new lesion | 20% or more off the target-lesion volume |
# | Headline count | 10 of 37 (confirmed; no scan = no response) or 12 of 32 (unconfirmed, scanned patients) | 12 of 20 (unconfirmed, scanned patients) |

# %%
# ---- The alpelisib data, typed in from the FDA review (Table 7 of its clinical pharmacology section, and Table 21) ----
alpelisib_text = """group,dose_mg,n_baseline,size_median_mL,size_min_mL,size_max_mL,n_week24,responders,change_median,change_min,change_max
Age 2-5,50,8,333,3,1000,7,2,-9.0,-57,15
Age 6-11,50,8,993,50,4453,7,1,-0.5,-34,9
Age 12-17,50,10,531,15,4719,9,4,-4.0,-49,5
Adults,250,11,2106,17,6942,9,5,-21.0,-46,1
"""
alpelisib = pd.read_csv(io.StringIO(alpelisib_text))                          # one row per age group
display(alpelisib)                                                            # sizes are the summed target-lesion volume at the start
assert alpelisib["n_baseline"].sum() == 37 and alpelisib["n_week24"].sum() == 32 and alpelisib["responders"].sum() == 12   # matches the publications

# Percent change in lesion volume over time (FDA review, Table 21): n, mean, SD, lowest, median, highest
alpelisib_change = pd.DataFrame([
    ["Under 18", "week 12", 14, -18.59, 16.84, -51.2, -14.09, 0.4], ["Adults", "week 12", 4, -19.77, 5.13, -26.2, -19.31, -14.2],
    ["All", "week 12", 18, -18.85, 14.89, -51.2, -17.17, 0.4],
    ["Under 18", "week 24", 22, -11.20, 19.99, -57.1, -3.58, 15.0], ["Adults", "week 24", 9, -19.69, 15.38, -45.8, -20.93, 1.4],
    ["All", "week 24", 31, -13.66, 18.92, -57.1, -9.01, 15.0],
], columns=["patients", "scan", "n", "mean", "SD", "lowest", "median", "highest"])
display(alpelisib_change)                                                     # show it
ALPELISIB_CONFIRMED = {"Adults": (3, 11), "Under 18": (7, 26)}                # FDA's confirmed responders (approval summary, supplementary table 1)

# Zovegalisib by age: Relay's subgroup slide gives 64% for adults and 50% for ages 12-17 among the 20 scanned patients.
# The only whole numbers that fit both percentages and the 12 responders are 9 of 14 adults and 3 of 6 adolescents.
ZOVEGA_BY_AGE = {"Adults": (9, 14), "Age 12-17": (3, 6)}                      # (responders, patients)
assert sum(r for r, n in ZOVEGA_BY_AGE.values()) == observed_responders and sum(n for r, n in ZOVEGA_BY_AGE.values()) == N_KNOWN   # a check: the run stops here if this is not true

# %% [markdown]
# ### A7a. Are zovegalisib's lesions smaller?
#
# Zovegalisib's 20 starting volumes are known one by one (Section A1). For alpelisib only the lowest, middle and
# highest value of each age group are public.
#
# **Toy example: rebuilding a group from three numbers.** Five patients; the smallest lesion is 10 mL, the median 100 mL
# and the largest 1,000 mL. Lesion sizes spread evenly on a *log* scale (each step multiplies the size), so the two
# missing patients are placed halfway in log terms: about 32 mL and 316 mL. The rebuilt group is 10, 32, 100, 316,
# 1,000. This is a guess at the shape, used only to draw the groups and to average a curve over them later. The check
# after the code compares the rebuilt groups with further numbers the FDA published. The means come out within 10%
# (1,011 against 1,089 mL under 18; 2,380 against 2,483 mL in adults); the under-18 median less well (462 against 644 mL).

# %%
# Toy example in code
toy_sizes = 10 ** np.interp(np.linspace(0, 1, 5), [0, 0.5, 1], np.log10([10, 100, 1000]))   # five sizes through lowest, median, highest
print("Toy: rebuilt sizes (mL):", np.round(toy_sizes).astype(int))             # show the toy's result

# ---- Rebuild each alpelisib age group from its lowest, median and highest starting volume ----------------------------
rebuilt = {}                                                                  # age group -> rebuilt starting volumes (litres)
for _, row in alpelisib.iterrows():                                           # one age group at a time
    positions = np.linspace(0, 1, int(row["n_baseline"]))                     # evenly spaced places from smallest (0) to largest (1)
    log_sizes = np.interp(positions, [0, 0.5, 1], np.log10([row["size_min_mL"], row["size_median_mL"], row["size_max_mL"]]))   # straight lines on a log scale
    rebuilt[row["group"]] = 10 ** log_sizes / 1000                            # back from logs, and from mL to litres
rebuilt_children = np.concatenate([rebuilt[g] for g in ["Age 2-5", "Age 6-11", "Age 12-17"]])   # everyone under 18
print(f"Check, under 18: rebuilt median {np.median(rebuilt_children) * 1000:.0f} mL and mean {rebuilt_children.mean() * 1000:.0f} mL "   # show the check
      f"(published: 644 and 1,089)")
print(f"Check, adults: rebuilt mean {rebuilt['Adults'].mean() * 1000:.0f} mL (published: 2,483)")   # show the check

zovega_sizes = patients["baseline_L"].values                                  # zovegalisib's 20 starting volumes (litres)
assert np.allclose(np.log10(zovega_sizes), log_volume)                        # the same numbers the lesion-size models were fitted to
rebuilt_all = np.concatenate(list(rebuilt.values()))                          # all 37 rebuilt alpelisib patients
size_rows = [{"group": "Zovegalisib, all 20 (ages 12-63)", "patients": N_KNOWN, "median (L)": np.median(zovega_sizes),
              "smallest (L)": zovega_sizes.min(), "largest (L)": zovega_sizes.max(), "share under 0.5 L (%)": np.mean(zovega_sizes < 0.5) * 100}]   # one row per group: patients and lesion-size summary
size_rows.append({"group": "Alpelisib, all 37 (ages 2-38)", "patients": 37, "median (L)": 0.735, "smallest (L)": 0.0026, "largest (L)": 6.94,
                  "share under 0.5 L (%)": np.mean(rebuilt_all < 0.5) * 100})   # median and range as published; the share is from the rebuilt groups
for _, row in alpelisib.iterrows():                                           # the four alpelisib age groups
    size_rows.append({"group": f"Alpelisib, {row['group'].lower()}", "patients": int(row["n_baseline"]), "median (L)": row["size_median_mL"] / 1000,   # add this row to the list
                      "smallest (L)": row["size_min_mL"] / 1000, "largest (L)": row["size_max_mL"] / 1000,
                      "share under 0.5 L (%)": np.mean(rebuilt[row["group"]] < 0.5) * 100})
size_table = pd.DataFrame(size_rows)                                          # collect into a table
display(size_table.round({"median (L)": 2, "smallest (L)": 3, "largest (L)": 1, "share under 0.5 L (%)": 0}))   # show it

# %%
# ---- PLOT A7.1: starting lesion volumes in the two trials --------------------------------------------------------------
plot_legend = ('each zovegalisib patient is a dot. For alpelisib, the line runs from the smallest to the largest '
               'lesion of the age group, the large dot is the median, and the small ticks are the rebuilt patients '
               '(a guess at the shape).')   # the legend, printed under the chart
# Chart type: dots and range lines on a log axis. Alternatives: box plots; histograms.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(zovega_sizes, np.zeros(N_KNOWN), MARKER, color=COLOR_ZOVEGA, alpha=0.7, label="Zovegalisib patient")   # the 20 known patients
ax.plot(np.median(zovega_sizes), 0, "D", color=INK, markersize=MARKER_SIZE + 1, label="Median")   # their median
for position, (_, row) in enumerate(alpelisib.iterrows(), start=1):           # one row per alpelisib age group
    ax.plot([row["size_min_mL"] / 1000, row["size_max_mL"] / 1000], [position, position], color=COLOR_ALPELISIB, linewidth=THIN_LINE)   # smallest to largest
    ax.plot(rebuilt[row["group"]], np.full(len(rebuilt[row["group"]]), position), "|", color=COLOR_ALPELISIB, markeredgecolor=COLOR_ALPELISIB,
            markeredgewidth=1.8, markersize=12, label="Alpelisib patient (rebuilt)" if position == 1 else None)   # the rebuilt patients
    ax.plot(row["size_median_mL"] / 1000, position, "D", color=INK, markersize=MARKER_SIZE + 1)   # the published median
ax.set_xscale("log")                                                          # log axis: sizes span four orders of magnitude
ax.set_xticks([0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10])                        # readable ticks
ax.set_xticklabels(["3 mL", "10 mL", "30 mL", "0.1 L", "0.3 L", "1 L", "3 L", "10 L"])   # as plain sizes
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on the small in-between ticks
ax.set_yticks(np.arange(5))                                                   # five rows
ax.set_yticklabels(["Zovegalisib\n(ages 12-63)"] + [f"Alpelisib\n{g.lower()}" for g in alpelisib["group"]])   # row names
ax.set_ylim(5.2, -0.5)                                                        # zovegalisib on top; an empty strip at the bottom for the legend
ax.set_xlabel("Target-lesion volume at the start of treatment (log scale)")   # x-axis title
ax.set_title("Lesion sizes at the start: zovegalisib and alpelisib")          # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower center", ncol=3)                                         # which mark is which, in one row under the data
plot_source = ('Alpelisib: FDA review of Vijoice (NDA 215039), Table 7. Zovegalisib: Sisk et al., ISSVA 2026, '
               'late-breaking presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A7.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.** Taken as a whole, the two trials started from similar lesions: a median of 0.65 L for
# zovegalisib against 0.74 L for alpelisib. So "zovegalisib treats smaller lesions" is not true across the board.
# It **is** true against alpelisib's *adults* (median 2.1 L), and that matters, because the adults are the only alpelisib
# patients who received the full dose. Most of alpelisib's small lesions were in children on a fifth of the adult dose.
# Lesion size, age and dose are tangled together in the alpelisib data, and the next two subsections try to pull them apart.
#
# ### A7b. First the patients: the same ages, the same way of counting
#
# **Toy example: two clinics, one drug.** A drug helps 60% of adults and 20% of children, everywhere. Clinic A treats
# 80 adults and 20 children: 52% respond. Clinic B treats 20 adults and 80 children: 28% respond. The drug is the same;
# the mix of patients is not. To compare fairly, give clinic B's rates clinic A's mix: 0.8 x 60% + 0.2 x 20% = 52%.
# This is called *standardising*. Here, alpelisib's response rate in each age group is weighted by zovegalisib's
# age mix (14 adults and 6 adolescents).
#
# **Toy example: is 6 of 10 really better than 5 of 10?** Each count leaves the true rate uncertain (the beta curve of
# Section A4e). Draw a plausible true rate for each drug many times and count how often the first is higher. For 6 of 10
# against 5 of 10 the answer is about two times in three: far from proof.

# %% [markdown]
# **How the ranges here are made.** Each count (for example 5 of 9) gets a beta curve of plausible true rates: start
# from "every rate equally likely" and update it with the count. 200,000 plausible rates are drawn from each curve
# (`N_COMPARE`); a rate's 80% range is the middle 80% of its draws, and a difference between two groups is worked out draw
# by draw, so "higher in X%" is the share of draws in which the first rate is the higher one.

# %%
# Toy examples in code
print(f"Toy: clinic A {0.8 * 60 + 0.2 * 20:.0f}%, clinic B {0.2 * 60 + 0.8 * 20:.0f}%, clinic B with clinic A's mix {0.8 * 60 + 0.2 * 20:.0f}%")
rng_compare = np.random.default_rng(2612)                                     # random stream for this section
N_COMPARE = 200000                                                            # plausible rates drawn per comparison
toy_first = rng_compare.beta(1 + 6, 1 + 4, N_COMPARE)                         # plausible true rates after 6 of 10
toy_second = rng_compare.beta(1 + 5, 1 + 5, N_COMPARE)                        # plausible true rates after 5 of 10
print(f"Toy: chance that the drug with 6 of 10 is truly better than the one with 5 of 10: {np.mean(toy_first > toy_second) * 100:.0f}%")   # show the toy's result

# ---- PLOT A7.2 (toy): what 6 of 10 and 5 of 10 leave open ----------------------------------------------------------------
plot_legend = ("two curves of plausible true response rates: after 6 of 10 and after 5 of 10, each a beta curve "
               "(every rate equally likely, updated with the count). They overlap almost completely: 6 of 10 is "
               "better than 5 of 10 only about two times in three.")   # the legend, printed under the chart
# Chart type: two curves. Alternatives: two histograms.
rate_axis = np.linspace(0, 1, 201)                                            # true rates from 0 to 100%
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(rate_axis * 100, beta_dist.pdf(rate_axis, 7, 5), color=COLOR_ZOVEGA, label="After 6 of 10")   # first drug
ax.plot(rate_axis * 100, beta_dist.pdf(rate_axis, 6, 6), color=COLOR_ALPELISIB, label="After 5 of 10")   # second drug
ax.set_xlabel("True response rate (%)")                                       # x-axis title
ax.set_ylabel("Relative likelihood")                                          # y-axis title
ax.set_title(f"Toy example: the first is truly better {np.mean(toy_first > toy_second) * 100:.0f}% of the time")   # chart title
ax.legend(loc="upper left")                                                   # which curve is which
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A7.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- Response counts, like for like ---------------------------------------------------------------------------------
alp = alpelisib.set_index("group")                                            # look an alpelisib age group up by name
counts = {                                                                    # label -> (responders, patients)
    "Alpelisib: confirmed, all 37, no scan = no response (label)": (10, 37),
    "Alpelisib: unconfirmed, the 32 with a week-24 scan": (12, 32),
    "Alpelisib: ages 2-11 (50 mg)": (int(alp.loc["Age 2-5", "responders"] + alp.loc["Age 6-11", "responders"]),
                                     int(alp.loc["Age 2-5", "n_week24"] + alp.loc["Age 6-11", "n_week24"])),
    "Alpelisib: ages 12-17 (50 mg)": (int(alp.loc["Age 12-17", "responders"]), int(alp.loc["Age 12-17", "n_week24"])),
    "Alpelisib: adults (250 mg)": (int(alp.loc["Adults", "responders"]), int(alp.loc["Adults", "n_week24"])),
    "Alpelisib: ages 12 and over": (int(alp.loc["Age 12-17", "responders"] + alp.loc["Adults", "responders"]),
                                    int(alp.loc["Age 12-17", "n_week24"] + alp.loc["Adults", "n_week24"])),
    "Zovegalisib: ages 12-17": ZOVEGA_BY_AGE["Age 12-17"],
    "Zovegalisib: adults": ZOVEGA_BY_AGE["Adults"],
    "Zovegalisib: all 20, week 12": (int(observed_responders), N_KNOWN),
    "Zovegalisib: all 20, by week 24 (with P06)": (int(observed_responders) + 1, N_KNOWN),
}
plausible = {label: rng_compare.beta(1 + r, 1 + n - r, N_COMPARE) for label, (r, n) in counts.items()}   # plausible true rates for each count
weight_adult = ZOVEGA_BY_AGE["Adults"][1] / N_KNOWN                           # zovegalisib's share of adults (14 of 20)
plausible["Alpelisib: ages 12 and over, weighted to zovegalisib's age mix"] = (
    weight_adult * plausible["Alpelisib: adults (250 mg)"] + (1 - weight_adult) * plausible["Alpelisib: ages 12-17 (50 mg)"])   # standardised rate
rows = []                                                                     # start an empty list of table rows
for label, values in plausible.items():                                       # one row per count
    r, n = counts.get(label, (np.nan, np.nan))                                # the standardised rate has no single count
    rows.append({"group": label, "responders": "" if np.isnan(r) else f"{r} of {n}",   # add this row to the list
                 "response rate (%)": values.mean() * 100 if np.isnan(r) else r / n * 100,
                 "80% range of the true rate": f"{np.percentile(values, 10) * 100:.0f}-{np.percentile(values, 90) * 100:.0f}"})
rate_table = pd.DataFrame(rows)                                               # collect into a table
display(rate_table.round(0))                                                  # show it

comparisons = [("As published: 12 of 20 against the label's 10 of 37", "Zovegalisib: all 20, week 12", "Alpelisib: confirmed, all 37, no scan = no response (label)"),
               ("Same way of counting: against 12 of 32", "Zovegalisib: all 20, week 12", "Alpelisib: unconfirmed, the 32 with a week-24 scan"),
               ("Same ages (12 and over): against 9 of 18", "Zovegalisib: all 20, week 12", "Alpelisib: ages 12 and over"),
               ("Same ages, same age mix", "Zovegalisib: all 20, week 12", "Alpelisib: ages 12 and over, weighted to zovegalisib's age mix"),
               ("Adults only: 9 of 14 against 5 of 9", "Zovegalisib: adults", "Alpelisib: adults (250 mg)"),
               ("Ages 12-17 only: 3 of 6 against 4 of 9", "Zovegalisib: ages 12-17", "Alpelisib: ages 12-17 (50 mg)")]   # (label, zovegalisib, alpelisib)
rows = []                                                                     # start an empty list of table rows
for label, ours, theirs in comparisons:                                       # one row per comparison
    gap = (plausible[ours] - plausible[theirs]) * 100                         # plausible differences in percentage points
    rows.append({"comparison": label, "zovegalisib (%)": plausible[ours].mean() * 100, "alpelisib (%)": plausible[theirs].mean() * 100,   # add this row to the list
                 "difference (points)": gap.mean(), "80% range": f"{np.percentile(gap, 10):.0f} to {np.percentile(gap, 90):.0f}",
                 "chance zovegalisib is truly better (%)": np.mean(gap > 0) * 100})
comparison_table = pd.DataFrame(rows)                                         # collect into a table
display(comparison_table.round(0))                                            # show it (rates here are the averages of the plausible true rates)

# %%
# ---- PLOT A7.3: how the gap narrows as the comparison is made fairer --------------------------------------------------
plot_legend = ("one row per way of counting alpelisib's response rate, each fairer to it than the last: the label "
               "(27%, confirmed), counted like zovegalisib, the same ages, the same age mix; zovegalisib's 12 of 20 "
               "at the bottom. The dot is the rate and the line the middle 80% of its plausible true rates (beta "
               "curves).")   # the legend, printed under the chart
# Chart type: dots with range lines. Alternatives: bars; a "bridge" chart.
bridge = [("Alpelisib as on the label:\nconfirmed, all 37, no scan = no response", "Alpelisib: confirmed, all 37, no scan = no response (label)", COLOR_ALPELISIB),
          ("Alpelisib, counted like zovegalisib:\nunconfirmed, patients with a scan", "Alpelisib: unconfirmed, the 32 with a week-24 scan", COLOR_ALPELISIB),
          ("Alpelisib, same ages as zovegalisib:\n12 and over", "Alpelisib: ages 12 and over", COLOR_ALPELISIB),
          ("Alpelisib, same ages and age mix:\n14 adults to 6 adolescents", "Alpelisib: ages 12 and over, weighted to zovegalisib's age mix", COLOR_ALPELISIB),
          ("Zovegalisib, week 12", "Zovegalisib: all 20, week 12", COLOR_ZOVEGA)]   # (row name, key, colour)
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.6))                 # one chart
for position, (label, key, colour) in enumerate(bridge):                      # one row each
    values = plausible[key] * 100                                             # plausible true rates (%)
    centre = counts[key][0] / counts[key][1] * 100 if key in counts else values.mean()   # the observed rate (or the weighted average)
    ax.plot([np.percentile(values, 10), np.percentile(values, 90)], [position, position], color=colour)   # 80% range
    ax.plot(centre, position, MARKER, color=colour, markersize=MARKER_SIZE + 2)   # the rate
    count_text = f" ({counts[key][0]} of {counts[key][1]})" if key in counts else ""   # the count behind it, where there is one
    ax.text(np.percentile(values, 90) + 1.5, position, f"{centre:.0f}%{count_text}", color=INK, fontsize=NOTE_SIZE, va="center")   # value label
ax.set_yticks(np.arange(len(bridge)))                                         # one tick per row
ax.set_yticklabels([label for label, _, _ in bridge], fontsize=NOTE_SIZE)     # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_xlim(0, 100)                                                           # 0 to 100%
ax.set_xlabel("Response rate (%): at least 20% off the lesion volume")        # x-axis title
ax.set_title("The gap narrows as the comparison is made fairer")              # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Alpelisib: FDA review of Vijoice (NDA 215039), Table 7, Canaud et al., Genet Med 2023 (EPIK-P1) and '
               'Singh et al., Clin Cancer Res 2024 (FDA approval summary). Zovegalisib: Sisk et al., ISSVA 2026, '
               'late-breaking presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A7.3", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A7.4: response by age group, both drugs ------------------------------------------------------------------------
plot_legend = ("one pair of marks per age group: alpelisib's response rate at week 24 and zovegalisib's at week 12, "
               "each with the middle 80% of its plausible true rates. Within the same age group the two drugs are a "
               "few points apart, with ranges that overlap almost fully; nobody under 12 has been scanned on "
               "zovegalisib.")   # the legend, printed under the chart
# Chart type: dots with range lines. Alternatives: grouped bars.
age_rows = [("Ages 2-11", "Alpelisib: ages 2-11 (50 mg)", None), ("Ages 12-17", "Alpelisib: ages 12-17 (50 mg)", "Zovegalisib: ages 12-17"),
            ("Adults", "Alpelisib: adults (250 mg)", "Zovegalisib: adults")]  # (age group, alpelisib key, zovegalisib key)
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for position, (label, theirs, ours) in enumerate(age_rows):                   # one group per age band
    for key, colour, offset, name in [(theirs, COLOR_ALPELISIB, -0.12, "Alpelisib (week 24)"), (ours, COLOR_ZOVEGA, 0.12, "Zovegalisib (week 12)")]:   # the two drugs side by side
        if key is None:                                                       # no zovegalisib patients under 12
            continue                                                           # skip to the next one
        values = plausible[key] * 100                                         # plausible true rates (%)
        ax.plot([position + offset] * 2, [np.percentile(values, 10), np.percentile(values, 90)], color=colour)   # 80% range
        ax.plot(position + offset, counts[key][0] / counts[key][1] * 100, MARKER, color=colour, markersize=MARKER_SIZE + 2,
                label=name if position == 1 else None)                        # the observed rate
        ax.text(position + offset + 0.05, counts[key][0] / counts[key][1] * 100 + 2, f"{counts[key][0]} of {counts[key][1]}", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xticks(np.arange(3))                                                   # three age bands
ax.set_xticklabels(["Ages 2-11\n(alpelisib 50 mg)", "Ages 12-17\n(alpelisib 50 mg)", "Adults\n(alpelisib 250 mg)"])   # band names
ax.set_xlim(-0.5, 2.6)                                                        # a little room on the right for the labels
ax.set_ylim(0, 100)                                                           # 0 to 100%
ax.set_ylabel("Response rate (%)")                                            # y-axis title
ax.set_title("Response by age group: the two drugs side by side")             # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
ax.legend(loc="upper left")                                                   # which colour is which
plot_source = ('Alpelisib: FDA review of Vijoice (NDA 215039), Table 7, Canaud et al., Genet Med 2023 (EPIK-P1) and '
               'Singh et al., Clin Cancer Res 2024 (FDA approval summary). Zovegalisib: Sisk et al., ISSVA 2026, '
               'late-breaking presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A7.4", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.** Most of the published gap is not about the drug.
#
# * The label's 27% counts only *confirmed* responses and treats five patients without a week-24 scan as failures.
#   Counted the way zovegalisib's 60% is counted, alpelisib's rate is 12 of 32 (38%).
# * Sixteen of alpelisib's 37 patients were under 12 and on a fifth of the adult dose; only 3 of the 14 scanned responded.
#   Zovegalisib has no patient under 12. Among patients aged 12 and over, alpelisib's rate is 9 of 18 (50%).
# * Within the same age band the drugs are close: adults 64% against 56%; adolescents 50% against 44%.
#
# What remains is a gap of seven to ten points with a wide range either side of zero. On these numbers there is roughly a
# two-in-three to three-in-four chance that zovegalisib's true rate is higher: suggestive, nowhere near proof.
# Two things lean the other way and are *not* corrected for: zovegalisib's responses were read at week 12 and
# alpelisib's at week 24 (zovegalisib's count had already risen to 13 of 20 by week 24), and EPIK-P1 patients were
# chosen for severe or life-threatening disease.
#
# ### A7c. Then the lesion size: responses at comparable sizes
#
# Within zovegalisib's own 20 patients, smaller lesions shrank more (Section A4). The yes/no model with lesion size as
# its only input (Section A4d) turns that into a curve: the chance of a response for a lesion of a given size. Two uses:
#
# 1. **Place alpelisib's age groups on the same chart**, each at its median lesion size.
# 2. **Standardise for size.** Ask zovegalisib's curve what response rate it would expect in a group with *alpelisib's*
#    lesion sizes (the rebuilt groups of 7a), and compare that with what alpelisib actually achieved. Lesions smaller
#    than zovegalisib's smallest (0.1 L) are treated as 0.1 L, because the curve knows nothing below that.
#
# The second step assumes that the size curve seen in adults and adolescents on zovegalisib would hold in another
# trial's patients. For children under 12 that is a leap: no such patient has been scanned on zovegalisib.

# %% [markdown]
# **How the ranges here are made.** "Zovegalisib expected at these sizes" is the average over 4,000
# response curves drawn by weight, with the middle 80% as its range. Alpelisib's observed rate gets the 80% range of its
# plausible true rates from the count (a beta curve, as in A7b).

# %%
# ---- Zovegalisib's responses in three size bands -----------------------------------------------------------------------
week12_change = patients["W12"].values                                        # each patient's change at week 12 (%)
band_edges = [0.0] + SIZE_BANDS + [np.inf]                                    # band limits in litres (Section A0)
band_names = [f"under {SIZE_BANDS[0]:g} L", f"{SIZE_BANDS[0]:g} to {SIZE_BANDS[1]:g} L", f"{SIZE_BANDS[1]:g} L and over"]   # readable names
rows = []                                                                     # start an empty list of table rows
band_summary = []                                                             # (median size, responders, patients) per band, for the chart
for name, low, high in zip(band_names, band_edges[:-1], band_edges[1:]):      # one band at a time
    in_band = (zovega_sizes >= low) & (zovega_sizes < high)                   # patients whose lesion falls in this band
    band_summary.append((np.median(zovega_sizes[in_band]), int(week12_response.values[in_band].sum()), int(in_band.sum())))   # add this row to the list
    rows.append({"zovegalisib, lesion size": name, "patients": int(in_band.sum()), "responders at week 12": int(week12_response.values[in_band].sum()),   # add this row to the list
                 "response rate (%)": week12_response.values[in_band].mean() * 100, "median change at week 12 (%)": np.median(week12_change[in_band]),
                 "median size (L)": np.median(zovega_sizes[in_band])})
size_band_table = pd.DataFrame(rows)                                          # collect into a table
display(size_band_table.round({"response rate (%)": 0, "median change at week 12 (%)": 1, "median size (L)": 2}))   # show it

# ---- Zovegalisib's size curve: chance of a week-12 response against lesion size (yes/no model, lesion size only) --------
size_twin = yes_no_lesion["twin"]                                             # the lesion-size-only regression (for its centre and scale)
size_axis = np.logspace(-1, np.log10(18), 80)                                 # sizes from 0.1 L to 18 L (zovegalisib's range)
picks = rng_compare.choice(len(yes_no_lesion["grid"]), size=4000, p=yes_no_lesion["weight"])   # 4,000 plausible curves, drawn by weight
intercepts, slopes = yes_no_lesion["grid"][picks, 0][:, None], yes_no_lesion["grid"][picks, 1][:, None]   # their two coefficients


def size_curve(sizes_litres):                                                  # a small function, used below (what it does is in the next line)
    """Chance of a week-12 response on zovegalisib for lesions of the given sizes: one row per plausible curve."""
    scaled = (np.log10(np.clip(sizes_litres, 0.1, 18.0)) - size_twin["centre"][0]) / size_twin["spread"][0]   # sizes outside 0.1-18 L are pulled to the edge
    return 1 / (1 + np.exp(-(intercepts + slopes * scaled[None, :])))          # the result


curve = size_curve(size_axis)                                                 # 4,000 curves over the size axis
print(f"Zovegalisib's size curve: chance of a response {curve.mean(axis=0)[0] * 100:.0f}% at 0.1 L, "
      f"{size_curve(np.array([0.65])).mean() * 100:.0f}% at 0.65 L, {size_curve(np.array([2.1])).mean() * 100:.0f}% at 2.1 L, "
      f"{curve.mean(axis=0)[-1] * 100:.0f}% at 18 L")                          # show the result as a sentence

# ---- Standardise for size: what zovegalisib's curve expects in each alpelisib age group ----------------------------------
rows = []                                                                     # start an empty list of table rows
size_adjusted = {}                                                            # age group -> (zovegalisib's expected rates, alpelisib's plausible rates)
for _, row in alpelisib.iterrows():                                           # one alpelisib age group at a time
    group = row["group"]                                                      # its name
    expected = size_curve(rebuilt[group]).mean(axis=1)                        # zovegalisib's expected response rate at this group's sizes
    observed = rng_compare.beta(1 + row["responders"], 1 + row["n_week24"] - row["responders"], len(expected))   # alpelisib's plausible true rates
    size_adjusted[group] = (expected, observed)                               # keep for the chart
    rows.append({"alpelisib age group": group, "median lesion (L)": row["size_median_mL"] / 1000,   # add this row to the list
                 "lesions under 0.1 L, treated as 0.1 L": int(np.sum(rebuilt[group] < 0.1)),
                 "alpelisib observed": f"{int(row['responders'])} of {int(row['n_week24'])} ({row['responders'] / row['n_week24'] * 100:.0f}%)",
                 "zovegalisib expected at these sizes (%)": f"{expected.mean() * 100:.0f} ({np.percentile(expected, 10) * 100:.0f}-{np.percentile(expected, 90) * 100:.0f})",
                 "chance zovegalisib is truly better at these sizes (%)": np.mean(expected > observed) * 100,
                 "note": "no zovegalisib patient under 12" if group in ["Age 2-5", "Age 6-11"] else ""})
size_adjusted_table = pd.DataFrame(rows)                                      # collect into a table
display(size_adjusted_table.round({"median lesion (L)": 2, "chance zovegalisib is truly better at these sizes (%)": 0}))   # show it

# %%
# ---- PLOT A7.5: response against lesion size, both drugs --------------------------------------------------------------
plot_legend = ("the plum curve is zovegalisib's chance of a week-12 response against lesion size (band = 80% of "
               "plausible curves); plum dots are zovegalisib's three size bands. Gold diamonds are alpelisib's four "
               'age groups, each placed at its median lesion size.')   # the legend, printed under the chart
# Chart type: curve with a band, and labelled points. Alternatives: a table (above).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.4))                 # one chart
ax.fill_between(size_axis, np.percentile(curve, 10, axis=0) * 100, np.percentile(curve, 90, axis=0) * 100, color=COLOR_ZOVEGA, alpha=BAND_ALPHA)   # the band
ax.plot(size_axis, curve.mean(axis=0) * 100, color=COLOR_ZOVEGA, label="Zovegalisib: fitted size curve (week 12)")   # the curve
for median_size, responders, n in band_summary:                               # zovegalisib's three size bands
    ax.plot(median_size, responders / n * 100, MARKER, color=COLOR_ZOVEGA, markersize=MARKER_SIZE + 3,   # draw a line or dots
            label="Zovegalisib: size band" if median_size == band_summary[0][0] else None)
    ax.text(median_size, responders / n * 100 + 4, f"{responders} of {n}", color=INK, fontsize=NOTE_SIZE, ha="center")   # the count
for _, row in alpelisib.iterrows():                                           # alpelisib's four age groups
    rate = row["responders"] / row["n_week24"] * 100                          # observed response rate (%)
    ax.plot(row["size_median_mL"] / 1000, rate, "D", color=COLOR_ALPELISIB, markersize=MARKER_SIZE + 2,   # draw a line or dots
            label="Alpelisib: age group at its median size (week 24)" if row["group"] == "Age 2-5" else None)
    on_left = row["group"] == "Age 2-5"                                       # this one label goes left of its point, clear of a zovegalisib dot
    ax.text(row["size_median_mL"] / 1000 * (0.9 if on_left else 1.12), rate - 1.5,   # a label written on the chart
            f"{row['group'].lower()}, {int(row['dose_mg'])} mg:\n{int(row['responders'])} of {int(row['n_week24'])}",
            color=INK, fontsize=NOTE_SIZE, va="top", ha="right" if on_left else "left")
ax.set_xscale("log")                                                          # log axis for sizes
ax.set_xticks([0.1, 0.3, 1, 3, 10])                                           # readable ticks
ax.set_xticklabels(["0.1 L", "0.3 L", "1 L", "3 L", "10 L"])                  # as plain sizes
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on the small in-between ticks
ax.set_ylim(0, 118)                                                           # y-axis range, with room at the top for the legend
ax.set_yticks(np.arange(0, 101, 20))                                          # ticks stop at 100%
ax.set_xlabel("Lesion volume at the start of treatment (log scale)")          # x-axis title
ax.set_ylabel("Response rate (%)")                                            # y-axis title
ax.set_title("Response against lesion size: zovegalisib and alpelisib")       # chart title
ax.legend(loc="upper right")                                                  # which mark is which
plot_source = ('Alpelisib: FDA review of Vijoice (NDA 215039), Tables 7 and 21. Zovegalisib: Sisk et al., ISSVA '
               "2026, late-breaking presentation, slide 7 (per-patient table); version 10's exposure-response models "
               '(Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient '
               'table)')   # where the data come from, printed under the chart
show_plot("A7.5", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A7.6: alpelisib's observed rate against what zovegalisib's size curve expects at the same sizes ---------------
plot_legend = ("for each alpelisib age group, two marks: what alpelisib achieved (gold) and what zovegalisib's own "
               "size curve predicts for lesions of those sizes (plum), each with the middle 80% of its plausible "
               "values.")   # the legend, printed under the chart
# Chart type: paired dots with range lines. Alternatives: grouped bars.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for position, (_, row) in enumerate(alpelisib.iterrows()):                    # one pair per age group
    expected, observed = size_adjusted[row["group"]]                          # zovegalisib expected, alpelisib plausible
    ax.plot([position - 0.12] * 2, [np.percentile(observed, 10) * 100, np.percentile(observed, 90) * 100], color=COLOR_ALPELISIB)   # 80% range
    ax.plot(position - 0.12, row["responders"] / row["n_week24"] * 100, MARKER, color=COLOR_ALPELISIB, markersize=MARKER_SIZE + 2,
            label="Alpelisib, observed (week 24)" if position == 0 else None)  # what alpelisib achieved
    ax.plot([position + 0.12] * 2, [np.percentile(expected, 10) * 100, np.percentile(expected, 90) * 100], color=COLOR_ZOVEGA)   # 80% range
    ax.plot(position + 0.12, expected.mean() * 100, MARKER, color=COLOR_ZOVEGA, markersize=MARKER_SIZE + 2,
            label="Zovegalisib, expected at the same lesion sizes (week 12)" if position == 0 else None)   # what zovegalisib's curve expects
ax.set_xticks(np.arange(4))                                                   # four age groups
ax.set_xticklabels([f"{row['group']}\n{int(row['dose_mg'])} mg, median {row['size_median_mL'] / 1000:.1f} L" for _, row in alpelisib.iterrows()])   # group names
ax.set_ylim(0, 115)                                                           # 0 to 100%, with room at the top for the legend
ax.set_yticks(np.arange(0, 101, 20))                                          # ticks stop at 100%
ax.set_ylabel("Response rate (%)")                                            # y-axis title
ax.set_title("At alpelisib's lesion sizes: alpelisib observed, zovegalisib expected")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
ax.legend(loc="upper left")                                                   # which colour is which
plot_source = ('Alpelisib: FDA review of Vijoice (NDA 215039), Tables 7 and 21. Zovegalisib: Sisk et al., ISSVA '
               "2026, late-breaking presentation, slide 7 (per-patient table); version 10's exposure-response models "
               '(Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient '
               'table)')   # where the data come from, printed under the chart
show_plot("A7.6", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A7.7: how deep the shrinkage is, both drugs -------------------------------------------------------------------
plot_legend = ("the change in lesion volume from the start (horizontal axis): each zovegalisib patient at week 12 "
               "(dots, by lesion-size band, with each band's median), and alpelisib's published summaries at week 12 "
               "and week 24 (the line runs from the best to the worst patient; the diamond is the median). The "
               "dashed line is the 20% response line.")   # the legend, printed under the chart
# Chart type: dots and range lines. Alternatives: box plots (alpelisib's quartiles are not public).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.8))                 # one chart
for position, (name, low, high) in enumerate(zip(band_names, band_edges[:-1], band_edges[1:])):   # zovegalisib's three size bands
    in_band = (zovega_sizes >= low) & (zovega_sizes < high)                   # patients in this band
    ax.plot(week12_change[in_band], np.full(in_band.sum(), position), MARKER, color=COLOR_ZOVEGA, markersize=MARKER_SIZE + 1, alpha=0.8,
            label="Zovegalisib patient" if position == 0 else None)           # one dot per patient
    ax.plot(np.median(week12_change[in_band]), position, "D", color=INK, markersize=MARKER_SIZE + 1)   # the band's median
row_names = [f"Zovegalisib week 12\nlesion {name} (n={int(((zovega_sizes >= low) & (zovega_sizes < high)).sum())})"
             for name, low, high in zip(band_names, band_edges[:-1], band_edges[1:])]   # row labels so far
for position, (_, row) in enumerate(alpelisib_change[alpelisib_change["patients"] != "All"].iterrows(), start=3):   # alpelisib's four summaries
    ax.plot([row["lowest"], row["highest"]], [position, position], color=COLOR_ALPELISIB,
            label="Alpelisib: best to worst patient" if position == 3 else None)   # best to worst patient
    ax.plot(row["median"], position, "D", color=INK, markersize=MARKER_SIZE + 1, label="Median" if position == 3 else None)   # the median
    row_names.append(f"Alpelisib {row['scan']}\n{row['patients'].lower()} (n={int(row['n'])})")   # add this row to the list
ax.axvline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response line
ax.set_yticks(np.arange(len(row_names)))                                      # one tick per row
ax.set_yticklabels(row_names, fontsize=NOTE_SIZE)                             # row names
ax.set_ylim(7.4, -0.5)                                                        # first row on top; an empty strip at the bottom for the legend
ax.set_xlim(-80, 20)                                                          # x-axis range
ax.set_xlabel("Change in lesion volume from the start (%); dashed line = 20% response")   # x-axis title
ax.set_title("Depth of shrinkage: zovegalisib patients and alpelisib summaries")   # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower center", ncol=3)                                         # which mark is which, in one row under the data
plot_source = ('Alpelisib: FDA review of Vijoice (NDA 215039), Tables 7 and 21. Zovegalisib: Sisk et al., ISSVA '
               "2026, late-breaking presentation, slide 7 (per-patient table); version 10's exposure-response models "
               '(Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient '
               'table)')   # where the data come from, printed under the chart
show_plot("A7.7", plot_legend, plot_source)                                                              # draw the chart (and save a copy)
print(f"Median change: zovegalisib week 12, all 20: {np.median(week12_change):.1f}%; lesions of {SIZE_BANDS[1]:g} L and over: "   # show the result as a sentence
      f"{np.median(week12_change[zovega_sizes >= SIZE_BANDS[1]]):.1f}%. Alpelisib: week 12 (n=18) -17.2%; week 24 adults (n=9) -20.9%; week 24 under 18 (n=22) -3.6%")

# %% [markdown]
# **Reading the result.**
#
# * *Size matters a great deal within zovegalisib.* Lesions under 0.5 L: 7 of 9 respond, typically shrinking by more
#   than 40%. Lesions of 1 L and over: 4 of 7 respond, typically by about 20%.
# * *At comparable sizes the drugs look alike in the one group where the comparison is fair.* Alpelisib's adults (full
#   dose, median lesion 2.1 L) responded in 5 of 9 cases with a median shrinkage of 21% at week 24. Zovegalisib's
#   lesions of 1 L and over: 4 of 7, median 21% at week 12. At the adults' lesion sizes zovegalisib's size curve
#   expects 54% (41 to 67), against the 56% alpelisib achieved. (The 54% leans on the rebuilt group, which includes a
#   few small lesions; at the adults' median size alone the curve gives 43%.)
# * *Size seems to matter for alpelisib too.* Among its patients under 18, all started on 50 mg, the age group with the
#   largest lesions (ages 6 to 11, median 1.0 L) did worst: 1 of 7. The FDA review makes the same observation.
# * *Where alpelisib falls short, dose is the obvious suspect, not size.* Its patients under 18 had smaller lesions
#   than its adults and lower response rates, the opposite of what lesion size alone would predict. They were on 50 mg.
#   For ages 12 to 17 zovegalisib's curve expects 63% at their lesion sizes; alpelisib achieved 44%.
# * *Zovegalisib's deepest responses are mostly in small lesions.* Five of the six patients who shrank by 44% or more
#   at week 12 had lesions of 0.3 L or less (the sixth, P15, had 1.2 L). Alpelisib's best published week-24 change is
#   57%, in a child aged 2 to 5 (lesions of 1 L or less).
#
# So the answer to "equally efficacious for same-sized lesions?" is: **the public data cannot tell them apart.** With
# nine alpelisib adults and seven large zovegalisib lesions, a real difference of 20 points either way would not show.
#
# ### A7d. Then the dose: how hard does each drug hit the target?
#
# The other explanation is that zovegalisib simply reaches higher above the level needed to shut the pathway down.
# A common yardstick is **coverage: the average blood level divided by the drug's own IC80**.
#
# * *Zovegalisib:* average levels with food from Section A2; IC80 2,980 ng/mL (Section A1f).
# * *Alpelisib:* 300 mg once daily gives an exposure (AUC) of 33,224 ng.h/mL over a day, proportional to dose, so 250 mg
#   averages about 1,150 ng/mL. Children on 50 mg are predicted to reach less than a third of the adult exposure (FDA
#   review). Alpelisib's IC80 is **not** known on the same footing as zovegalisib's. Two public anchors for its IC50 are
#   used as a range: 74 nM in cells, which is about 300 ng/mL of plasma after allowing for 89% protein binding, and
#   100 ng/mL from a model of tumour growth in cancer patients. IC80 is taken as four times IC50, as for zovegalisib.
#
# **Health warning.** The two IC80s come from different experiments. Dividing each drug's level by its own IC80 puts
# them on one axis, but a factor of two or three of error in the alpelisib figure cannot be excluded. Read the chart for
# its broad shape only.

# %% [markdown]
# **How the ranges here are made.** Each observed response rate gets the 80% range of its plausible true rates from the
# count alone (a beta curve, as in A7b).

# %%
ALPELISIB_AVERAGE_300 = ALPELISIB_AUC_300 / 24                                # average level on 300 mg once daily (ng/mL)
alpelisib_ic50 = [ALPELISIB_IC50_TUMOUR, ALPELISIB_IC50_CELL_NM * ALPELISIB_MOLAR_MASS / 1000 / (1 - ALPELISIB_PROTEIN_BOUND)]   # the two anchors (ng/mL)
alpelisib_ic80 = [4 * value for value in alpelisib_ic50]                      # IC80 = 4 x IC50 (a simple levelling-off curve)
print(f"Alpelisib IC50 anchors: {alpelisib_ic50[0]:.0f} and {alpelisib_ic50[1]:.0f} ng/mL; IC80 range {alpelisib_ic80[0]:.0f} to {alpelisib_ic80[1]:.0f} ng/mL")   # show the result as a sentence
rows = []                                                                     # start an empty list of table rows
for arm in ARMS:                                                              # zovegalisib's three arms
    level = bid_day[arm].mean() * (RDI_400 if arm == 400 else 1.0)            # average level; the 400 mg arm at its delivered dose (77%)
    r, n = int(observed_by_arm[arm]), int(np.sum(arm_of_patient == arm))      # week-12 responders and patients
    rows.append({"drug": "Zovegalisib", "group": f"{arm} mg twice daily" + (" (77% delivered)" if arm == 400 else ""), "average level (ng/mL)": level,   # add this row to the list
                 "coverage, low": level / IC80, "coverage, high": level / IC80, "responders": r, "patients": n})
for group, dose, share, key in [("Adults, 250 mg once daily", 250, 1.0, "Alpelisib: adults (250 mg)"),
                                ("Ages 12-17, 50 mg (at most a third of adult exposure)", 250, 1 / 3, "Alpelisib: ages 12-17 (50 mg)"),
                                ("Ages 2-11, 50 mg (at most a third of adult exposure)", 250, 1 / 3, "Alpelisib: ages 2-11 (50 mg)")]:   # each alpelisib dose group: (name, dose, share, key)
    level = ALPELISIB_AVERAGE_300 * dose / 300 * share                        # average level (ng/mL)
    rows.append({"drug": "Alpelisib", "group": group, "average level (ng/mL)": level, "coverage, low": level / max(alpelisib_ic80),   # add this row to the list
                 "coverage, high": level / min(alpelisib_ic80), "responders": counts[key][0], "patients": counts[key][1]})
coverage_table = pd.DataFrame(rows)                                           # collect into a table
coverage_table["response rate (%)"] = coverage_table["responders"] / coverage_table["patients"] * 100   # observed response rate
display(coverage_table.round({"average level (ng/mL)": 0, "coverage, low": 2, "coverage, high": 2, "response rate (%)": 0}))   # show it

# %%
# ---- PLOT A7.8: response against coverage (average level divided by the drug's own IC80) --------------------------------
plot_legend = ('one point per dose group. Vertical lines span 80% of plausible true response rates. For alpelisib '
               'the horizontal line spans the two IC80 anchors, and the dot sits in the middle (on the log scale).')   # the legend, printed under the chart
# Chart type: points with range lines on a log axis. Alternatives: a table (above).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.4))                 # one chart
for _, row in coverage_table.iterrows():                                      # one point per dose group
    colour = COLOR_ZOVEGA if row["drug"] == "Zovegalisib" else COLOR_ALPELISIB   # colour by drug
    middle = np.sqrt(row["coverage, low"] * row["coverage, high"])            # middle of the coverage range on a log scale
    low, high = beta_dist.ppf([0.1, 0.9], 1 + row["responders"], 1 + row["patients"] - row["responders"]) * 100   # 80% range of the true rate
    ax.plot([row["coverage, low"], row["coverage, high"]], [row["response rate (%)"]] * 2, color=colour, linewidth=THIN_LINE)   # IC80 uncertainty
    ax.plot([middle, middle], [low, high], color=colour)                      # response-rate uncertainty
    ax.plot(middle, row["response rate (%)"], MARKER if row["drug"] == "Zovegalisib" else "D", color=colour, markersize=MARKER_SIZE + 2)   # the point
    short = row["group"].split(" (")[0].replace(" twice daily", " BID").replace(" once daily", "")   # a short label
    label = f"{short}: {int(row['responders'])} of {int(row['patients'])}"       # the label with its count
    if row["drug"] == "Zovegalisib":                                          # zovegalisib labels: right of the point and a little above
        ax.text(middle * 1.07, row["response rate (%)"] + 4, label, color=INK, fontsize=NOTE_SIZE, ha="left")   # a label written on the chart
    elif row["group"].startswith("Adults"):                                   # alpelisib adults: right of the end of the horizontal line
        ax.text(row["coverage, high"] * 1.05, row["response rate (%)"], label, color=INK, fontsize=NOTE_SIZE, ha="left", va="center")   # a label written on the chart
    else:                                                                     # alpelisib under 18: left of the start of the horizontal line
        ax.text(row["coverage, low"] * 0.95, row["response rate (%)"], label, color=INK, fontsize=NOTE_SIZE, ha="right", va="center")   # a label written on the chart
ax.plot([], [], MARKER, color=COLOR_ZOVEGA, label="Zovegalisib (week 12)")    # legend entries
ax.plot([], [], "D", color=COLOR_ALPELISIB, label="Alpelisib (week 24)")       # an empty line, only to add a legend entry
ax.axvline(1.0, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # average level equal to IC80
ax.set_xscale("log")                                                          # log axis for a ratio
ax.set_xticks([0.1, 0.2, 0.5, 1, 2, 5])                                       # readable ticks
ax.set_xticklabels(["0.1", "0.2", "0.5", "1", "2", "5"])                      # as plain numbers
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on the small in-between ticks
ax.set_xlim(0.07, 9)                                                          # x-axis range
ax.set_ylim(0, 112)                                                           # y-axis range
ax.set_yticks(np.arange(0, 101, 20))                                          # ticks stop at 100%
ax.set_xlabel("Coverage: average blood level divided by the drug's own IC80 (log scale)")   # x-axis title
ax.set_ylabel("Response rate (%)")                                            # y-axis title
ax.set_title("Response against target coverage, both drugs")                  # chart title
ax.legend(loc="upper left")                                                   # which marker is which
plot_source = ('Zovegalisib: levels of Section A2 and Varkaris et al., AACR 2023, slide 10 (inhibition measured with '
               "patients' plasma). Alpelisib: exposure from FDA review of Vijoice (NDA 215039) and SOLAR-1 "
               'population PK (Novartis protocol, NCT03056755); IC50 anchors as stated in Section A7d')   # where the data come from, printed under the chart
show_plot("A7.8", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.**
#
# * *Both drugs do worst where coverage is lowest.* Alpelisib in children on 50 mg and zovegalisib at 100 mg twice daily
#   sit at or below their IC80 on average and have the lowest response rates (21 to 44%).
# * *Adult alpelisib is not obviously under-dosed.* On either IC80 anchor, 250 mg puts the average level at about one to
#   three times IC80, the same region as zovegalisib's 300 and 400 mg arms (1.6 and 1.9 times). Its 56% response rate
#   matches zovegalisib's 400 mg arm (4 of 7) and is below the 300 mg arm (6 of 6).
# * *Nothing here shows zovegalisib to be the more potent drug at equal coverage.* Its case rests on something this
#   chart cannot show: being selective for the mutant enzyme, it may allow that coverage to be held without the high
#   blood sugar that limits alpelisib, and in children, where alpelisib is given at a fifth of the adult dose.
#
# ### A7e. One more difference between the patients: mutation and diagnosis
#
# The FDA approval summary lists all 37 alpelisib patients with their mutation, diagnosis, adult or child, and whether
# they had a *confirmed* response (supplementary table 1). It gives no lesion sizes, so it cannot help with 7c, but it
# shows who did not respond. Zovegalisib's 20 patients are split the same ways below. The two columns are **not**
# counted alike (alpelisib: confirmed, no scan = no response; zovegalisib: week 12, unconfirmed), so compare the
# pattern down each column, not the level across.

# %% [markdown]
# **How the ranges here are made.** Each subgroup's rate gets the 80% range of its plausible
# true rates from the count alone (a beta curve, as in A7b). With subgroups this small, the ranges are wide.

# %%
# ---- Alpelisib's 37 patients (Singh et al., supplementary table 1). Each row is a group of identical patients ---------
alpelisib_patient_text = """mutation,frequency,domain,diagnosis,age,confirmed,patients
C420R,frequent,non-kinase,CLOVES,Adult,Yes,1
C420R,frequent,non-kinase,CLOVES,Child,No,2
C420R,frequent,non-kinase,FIL,Child,No,2
E542K,frequent,non-kinase,CLOVES,Adult,No,4
E542K,frequent,non-kinase,CLOVES,Child,Yes,2
E542K,frequent,non-kinase,CLOVES,Child,No,1
E542K,frequent,non-kinase,Other,Child,No,1
E545K,frequent,non-kinase,CLOVES,Adult,Yes,1
E545K,frequent,non-kinase,CLOVES,Child,Yes,2
E545K,frequent,non-kinase,CLOVES,Child,No,1
H1047L,frequent,kinase,CLOVES,Child,Yes,2
H1047R,frequent,kinase,CLOVES,Adult,Yes,1
H1047R,frequent,kinase,CLOVES,Adult,No,1
H1047R,frequent,kinase,CLOVES,Child,Yes,1
H1047R,frequent,kinase,CLOVES,Child,No,1
H1047R,frequent,kinase,FIL,Child,No,1
E542K + H1047R,frequent,both,CLOVES,Child,No,1
P104L,less frequent,non-kinase,CLOVES,Adult,No,1
G106V,less frequent,non-kinase,CLOVES,Child,No,1
E110del,less frequent,non-kinase,KTS,Child,No,1
N345K,less frequent,non-kinase,CLOVES,Adult,No,1
N345K,less frequent,non-kinase,CLOVES,Child,No,1
E545A,less frequent,non-kinase,CLOVES,Child,No,1
E545G,less frequent,non-kinase,CLOVES,Adult,No,1
Q546R,less frequent,non-kinase,MCAP,Child,No,1
E726K,less frequent,non-kinase,CLOVES/MCAP,Child,No,1
T1025A,less frequent,kinase,CLOVES/MCAP,Child,No,1
N1044K,less frequent,kinase,CLOVES,Child,No,1
H1047A,less frequent,kinase,Other,Child,No,1
"""
alpelisib_groups = pd.read_csv(io.StringIO(alpelisib_patient_text))           # one row per group of identical patients
alpelisib_patients = alpelisib_groups.loc[alpelisib_groups.index.repeat(alpelisib_groups["patients"])].reset_index(drop=True)   # one row per patient
alpelisib_yes = (alpelisib_patients["confirmed"] == "Yes").values             # True for a confirmed responder
assert len(alpelisib_patients) == 37 and alpelisib_yes.sum() == 10            # the label's 10 of 37
for age, name in [("Adult", "Adults"), ("Child", "Under 18")]:                # adults 3 of 11, under 18: 7 of 26, as the FDA reports
    assert (alpelisib_yes[alpelisib_patients["age"] == age].sum(), (alpelisib_patients["age"] == age).sum()) == ALPELISIB_CONFIRMED[name]   # a check: the run stops here if this is not true

zovega_kinase = category_of_patient["mutation"]                               # K, NK or Unk for each zovegalisib patient
zovega_cloves = (patients["PROS_subtype"] == "CLOVES").values                 # True for the four CLOVES patients
zovega_yes = week12_response.values                                           # True for a week-12 responder
splits = [                                                                    # (row name, alpelisib patients in it, zovegalisib patients in it or None)
    ("Frequent (hotspot) mutation", alpelisib_patients["frequency"] == "frequent", None),
    ("Less-frequent mutation", alpelisib_patients["frequency"] == "less frequent", None),
    ("Kinase-domain mutation", alpelisib_patients["domain"] == "kinase", zovega_kinase == "K"),
    ("Non-kinase mutation", alpelisib_patients["domain"] == "non-kinase", zovega_kinase == "NK"),
    ("CLOVES", alpelisib_patients["diagnosis"] == "CLOVES", zovega_cloves),
    ("Any other diagnosis", alpelisib_patients["diagnosis"] != "CLOVES", ~zovega_cloves),
]
rows = []                                                                     # start an empty list of table rows
split_counts = []                                                             # (row name, alpelisib count, zovegalisib count or None), for the chart
for name, theirs, ours in splits:                                             # one row per way of splitting the patients
    their_count = (int(alpelisib_yes[theirs.values].sum()), int(theirs.sum()))   # alpelisib: confirmed responders, patients
    our_count = None if ours is None else (int(zovega_yes[ours].sum()), int(ours.sum()))   # zovegalisib: week-12 responders, patients
    split_counts.append((name, their_count, our_count))                       # keep for the chart
    rows.append({"patients": name, "alpelisib, confirmed": f"{their_count[0]} of {their_count[1]} ({their_count[0] / their_count[1] * 100:.0f}%)",   # add this row to the list
                 "of whom adults (250 mg)": int((alpelisib_patients["age"][theirs.values] == "Adult").sum()),
                 "zovegalisib, week 12": "not published" if our_count is None else f"{our_count[0]} of {our_count[1]} ({our_count[0] / our_count[1] * 100:.0f}%)"})
split_table = pd.DataFrame(rows)                                              # collect into a table
display(split_table)                                                          # show it
print(f"Zovegalisib, no mutation documented: {int(zovega_yes[zovega_kinase == 'Unk'].sum())} of {int((zovega_kinase == 'Unk').sum())} responded at week 12")   # show the result as a sentence
zovega_diagnosis = patients["PROS_subtype"].fillna("lymphatic or venous malformation").values   # patients without a PROS subtype have one of these
for name in ["KTS", "FAO", "FAVA", "lymphatic or venous malformation"]:      # zovegalisib's diagnoses other than CLOVES
    in_group = zovega_diagnosis == name                                       # patients with this diagnosis
    print(f"Zovegalisib, {name}: {int(zovega_yes[in_group].sum())} of {int(in_group.sum())} responded at week 12")   # show the result as a sentence

# %%
# ---- PLOT A7.9: response by mutation and diagnosis, both drugs ----------------------------------------------------------
plot_legend = ("one row per way of splitting the patients (mutation class, diagnosis): alpelisib's confirmed "
               "response rate (gold) and, where Relay reports the split, zovegalisib's week-12 rate (plum), each "
               "with the middle 80% of its plausible true rates and the count beside it.")   # the legend, printed under the chart
# Chart type: dots with range lines. Alternatives: grouped bars; the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.6))                 # one chart
for position, (name, their_count, our_count) in enumerate(split_counts):      # one row per split
    for count, colour, offset, label in [(their_count, COLOR_ALPELISIB, -0.14, "Alpelisib (confirmed, all 37)"),
                                         (our_count, COLOR_ZOVEGA, 0.14, "Zovegalisib (week 12, 20 scanned)")]:   # the two drugs side by side
        if count is None:                                                     # Relay does not report hotspot status
            continue                                                           # skip to the next one
        low, high = beta_dist.ppf([0.1, 0.9], 1 + count[0], 1 + count[1] - count[0]) * 100   # 80% range of the true rate
        ax.plot([low, high], [position + offset] * 2, color=colour)           # the range
        ax.plot(count[0] / count[1] * 100, position + offset, MARKER, color=colour, markersize=MARKER_SIZE + 2,
                label=label if position == 2 else None)                       # the observed rate
        ax.text(max(high, count[0] / count[1] * 100) + 3, position + offset, f"{count[0]} of {count[1]}", color=INK, fontsize=NOTE_SIZE, va="center")   # the count
ax.set_yticks(np.arange(len(split_counts)))                                   # one tick per row
ax.set_yticklabels([name for name, _, _ in split_counts])                     # row names
ax.set_ylim(len(split_counts) + 0.2, -0.5)                                    # first row on top; an empty strip at the bottom for the legend
ax.set_xlim(-3, 114)                                                          # 0 to 100%, with room for the dots at the ends and the counts
ax.set_xticks(np.arange(0, 101, 20))                                          # ticks stop at 100%
ax.set_xlabel("Response rate (%)")                                            # x-axis title
ax.set_title("Response by mutation and diagnosis, both drugs")                # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower center", ncol=2)                                         # which colour is which
plot_source = ('Alpelisib: Singh et al., Clin Cancer Res 2024 (FDA approval summary) (supplementary table 1) and '
               'Canaud et al., Genet Med 2023 (EPIK-P1). Zovegalisib: Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("A7.9", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading the result.**
#
# * *A third of alpelisib's patients (12 of 37) carried less-frequent mutations, and none had a confirmed response.*
#   Among patients with a frequent (hotspot) mutation the confirmed rate is 10 of 25 (40%). Relay does not publish this
#   split, so the two trials cannot be matched on it. If ReInspire enrolled mostly hotspot mutations, that alone would
#   lift its response rate relative to EPIK-P1.
# * *Both drugs do better in kinase-domain mutations* (alpelisib 4 of 10 against 6 of 26; zovegalisib 4 of 5 against
#   6 of 11). The same ranking in two trials makes it more believable, and it matters for the forecast: the patients
#   still to be scanned include relatively more kinase-domain mutations (Section A1). One alpelisib patient with a
#   mutation in both domains, and four zovegalisib patients with no mutation documented, are left out of this split.
# * *Alpelisib had no confirmed response outside CLOVES (0 of 9); zovegalisib had 8 of 16.* This is the one place where
#   the public data hint at a real difference. It comes with a warning: every one of those nine alpelisib patients was
#   under 18 and started on 50 mg, so diagnosis is again tangled with dose.
#
# ### A7f. What this adds up to
#
# | Question | Answer from public data |
# |---|---|
# | Is zovegalisib treating smaller lesions? | Not overall (median 0.65 L against 0.74 L). Yes compared with alpelisib's adults (2.1 L), the only alpelisib patients on full dose |
# | Does lesion size explain the gap between 60% and 27%? | No. Most of the gap is counting rules and age: 27% becomes 38% counted the same way, and 50% in patients aged 12 and over |
# | Are the drugs equally effective at the same lesion size? | Cannot be told apart. Large lesions: 4 of 7 on zovegalisib, 5 of 9 on full-dose alpelisib, both with a median shrinkage of about 21% |
# | Is zovegalisib more potent? | Not shown. Response tracks coverage for both drugs, and adult alpelisib reaches similar coverage |
# | Do the patients differ in other ways? | Yes. A third of alpelisib's patients had less-frequent mutations (0 of 12 responded); zovegalisib responded outside CLOVES (8 of 16), where low-dose alpelisib did not (0 of 9) |
# | What would settle it? | Zovegalisib responses in lesions over 1 L and in children under 12; week-24 data read the same way; patient-level alpelisib data (EPIK-P2) |
#
# **For the forecast.** Nothing in this section changes the frozen forecast, which uses zovegalisib data only. It does
# sharpen one expectation: the 12 patients still to be scanned, and any later cohort, will respond more or less often
# depending on how large their lesions are, and the published comparison with alpelisib's 27% overstates the difference
# between the drugs.
# %% [markdown]
# ## A8. What is robust, what depends on assumptions, and what cannot be inferred
#
# **What this section is for.** It sorts the conclusions of Sections A1 to A7 into three groups: **robust** (it holds
# under every reasonable assumption tested), **depends on assumptions** (the answer moves with a choice the data cannot
# settle) and **cannot be inferred** (the data cannot answer it). A reader who wants the bottom line of the appendix can
# start here.
#
# The table is built from the numbers computed above, so it stays in step with the code.

# %% [markdown]
# The ranges in this section are explained in the sections they come from: PK worlds in A3d, plausible lines and the mix
# of views in A4e and A4i, simulated worlds in A5 and A6, and plausible rates from counts in A7b.

# %%
weighted_rate = plausible["Alpelisib: ages 12 and over, weighted to zovegalisib's age mix"].mean()                              # alpelisib's rate at zovegalisib's age mix
regression_groups = [name for name in REPORT_GROUPS if not name.startswith("Count")]                                           # the seven regression rows
fed_models = [forecast[(name, "fed", "as fitted")].mean() * 100 for name in regression_groups]                                 # bell curve, as fitted
fed_recal = [forecast[(name, "fed", "recalibrated")].mean() * 100 for name in regression_groups]                               # recalibrated
fed_borrowed = [forecast[(name, "fed", "borrowed residuals")].mean() * 100 for name in regression_groups]                      # borrowed residuals
fed_yes_no = [forecast[(name, "fed", "as fitted")].mean() * 100 for name in YES_NO_GROUPS]                                     # yes/no models
ever_by_model = {name: results[name]["ever"].sum(axis=1) for name in MODEL_NAMES}                                              # ever-responders per world, each model
confirmed_by_model = {name: results[name]["confirmed"].sum(axis=1) for name in MODEL_NAMES}                                    # confirmed, each model
ever_working, confirmed_working = working["ever"].sum(axis=1), working["confirmed"].sum(axis=1)                                # the working forecast
conf_early = results["Empirical: early cut, slow pace"]["confirmed"].sum(axis=1).mean()                                        # confirmed, early cut
conf_late = results["Empirical: late cut, full pace"]["confirmed"].sum(axis=1).mean()                                          # confirmed, late cut
conf_stop_high = results["Empirical: more patients stop treatment"]["confirmed"].sum(axis=1).mean()                            # confirmed, pessimistic stops
trough_primary = world_table["primary"]["QD fed trough"]                                                                       # once-daily trough across PK worlds
casemix_text = ", ".join(f"{first_scan_count_casemix[group].mean():.1f} matched on {CASEMIX_LABEL[group]}" for group in CASEMIX_GROUPS)   # the three sensitivities
mri_shift_ever = max(abs(results[f"MRI error 5%, {name}"]["ever"].sum(axis=1).mean() - ever_by_model[name].mean()) for name in MODEL_NAMES)   # largest move at 5%
mri_shift_conf = max(abs(results[f"MRI error 5%, {name}"]["confirmed"].sum(axis=1).mean() - confirmed_by_model[name].mean()) for name in MODEL_NAMES)   # how far a 5% MRI error moves the confirmed count

conclusions = pd.DataFrame([
    ["ROBUST", "Patients' blood levels are several times higher than the healthy-volunteer study predicts",
     f"Fasted cancer patients on 400-800 mg run {gap_low:.1f}-{gap_high:.1f} times above it (2c)"],
    ["ROBUST", "About 20 of the 32 Part 1 patients respond at their first scan",
     f"{first_scan_count.mean():.1f} (80% range {np.percentile(first_scan_count, 10):.0f}-{np.percentile(first_scan_count, 90):.0f}); {casemix_text} (5)"],
    ["ROBUST", "The once-daily response chance with food is somewhere between the mid-50s and about 70%",
     f"Bell curve as fitted {min(fed_models):.0f}-{max(fed_models):.0f}%, recalibrated {min(fed_recal):.0f}-{max(fed_recal):.0f}%, borrowed residuals "
     f"{min(fed_borrowed):.0f}-{max(fed_borrowed):.0f}%, yes/no models {min(fed_yes_no):.0f}-{max(fed_yes_no):.0f}%, counts "
     f"{count_pooled.mean() * 100:.0f}% and {count_by_dose.mean() * 100:.0f}%; PK uncertainty and the IC80 reading move it by a few points (4e-4h)"],
    ["ROBUST", "On once-daily dosing with food the level stays near the 2026 IC80 line around the clock",
     f"Average patient's trough {np.percentile(trough_primary, 10):,.0f}-{np.percentile(trough_primary, 90):,.0f} ng/mL against {IC80:,.0f} (3d)"],
    ["ROBUST", "Case mix of the remaining 12, donor weighting and P11's case-study scan barely move the Part 1 totals",
     f"Each changes 'ever responded' by at most "
     f"{max(abs(results[name]['ever'].sum(axis=1).mean() - ever_by_model['EMPIRICAL'].mean()) for name in report_names if name.startswith('Empirical: first scans') or 'weighted by scan' in name or 'without P11' in name and name.startswith('Empirical')):.1f} patients (6d)"],
    ["DEPENDS ON ASSUMPTIONS", "How many Part 1 patients ever respond by the update",
     "; ".join(f"{MODEL_LABEL[name].lower()} model {ever_by_model[name].mean():.1f}" for name in MODEL_NAMES) + f"; working forecast {ever_working.mean():.1f} (6d)"],
    ["DEPENDS ON ASSUMPTIONS", "How many have a confirmed response",
     f"Mostly the date of the data cut ({conf_early:.0f} with an early cut, {conf_late:.0f} with a late one), then how many stop treatment "
     f"({conf_stop_high:.0f} if 10-20% stop per 12 weeks) (6d)"],
    ["DEPENDS ON ASSUMPTIONS", "Whether the once-daily forecast is nearer 60% or 70%",
     "How patients scatter around the fitted line: bell curve, the real misses, or a raised bar (4d)"],
    ["DEPENDS ON ASSUMPTIONS", "Hours per day above IC80 on once-daily dosing",
     "; ".join(f"{b['threshold']:,.0f} ng/mL: {coverage[b['name']]['text']} h" for b in BIOLOGY) +
     f"; the third threshold itself is soft ({ABSOLUTE_80_RANGE[0]:,.0f} to {ABSOLUTE_80_RANGE[1]:,.0f}) (1f, 3c)"],
    ["DEPENDS ON ASSUMPTIONS", "How MRI measurement error changes the counts",
     f"At an illustrative 5% error, 'ever responded' moves by up to {mri_shift_ever:.1f} patients (up) and 'confirmed' by up to {mri_shift_conf:.1f} (down) (6d)"],
    ["CANNOT BE INFERRED", "Whether exposure, or IC80 coverage, is what drives lesion shrinkage",
     f"Hidden-arm test: PK/PD misses by {np.mean([m['arm_miss'] for m in pkpd_models]):.1f} patients per arm, lesion size alone by {models[1]['arm_miss']:.1f}; "
     f"no repair of the calibration changes that (4d)"],
    ["CANNOT BE INFERRED", "How much worse fasted dosing would be",
     f"If exposure drives response: {exposure_food_benefit.mean():.0f} points (80% range {np.percentile(exposure_food_benefit, 10):.0f} to "
     f"{np.percentile(exposure_food_benefit, 90):.0f}); if it does not: none; averaged over the ten views: {mix_food_benefit.mean():.0f} (4e, 4i)"],
    ["CANNOT BE INFERRED", "Whether the once-daily trough is above or below IC80",
     f"Above in {np.mean(trough_primary > IC80) * 100:.0f}% of PK worlds (primary), {np.mean(world_table['stress']['QD fed trough'] > IC80) * 100:.0f}% (stress) (3d)"],
    ["CANNOT BE INFERRED", "Which model of later scans is right",
     "Only three patients have a third scan; eight have a second (6b)"],
    ["CANNOT BE INFERRED", "Why the regressions expect about 14 of the 20 to respond when 12 did",
     f"The bell-curve shape explains it fully only for the intercept-only model; with lesion size in the model the real misses still give "
     f"{models[1]['expected_in_sample_borrowed']:.1f}. Three small-lesion patients fell short; that is within chance (4d)"],
    ["ROBUST", "Most of the published gap between zovegalisib (60%) and alpelisib (27%) is counting rules and patient age, not lesion size",
     f"Alpelisib counted the same way: 12 of 32 (38%); aged 12 and over: 9 of 18 (50%); weighted to zovegalisib's age mix: "
     f"{weighted_rate * 100:.0f}%. "
     f"Median starting lesion {np.median(zovega_sizes):.2f} L against 0.74 L (7a, 7b)"],
    ["DEPENDS ON ASSUMPTIONS", "How much lesion size will shape later zovegalisib results",
     "; ".join(f"{row['zovegalisib, lesion size']}: {row['responders at week 12']} of {row['patients']}" for _, row in size_band_table.iterrows()) + " (7c)"],
    ["DEPENDS ON ASSUMPTIONS", "Zovegalisib may reach patients alpelisib did not: responses outside CLOVES",
     "Zovegalisib 8 of 16 at week 12; alpelisib 0 of 9 confirmed, but all nine were under 18 and started on 50 mg (7e)"],
    ["CANNOT BE INFERRED", "Whether zovegalisib works better than full-dose alpelisib in lesions of the same size, or is more potent at equal coverage",
     f"Lesions of 1 L and over on zovegalisib: 4 of 7; alpelisib adults (median 2.1 L): 5 of 9; zovegalisib's size curve expects "
     f"{size_adjusted['Adults'][0].mean() * 100:.0f}% at the adults' sizes. Two different trials, summary data only for alpelisib (7c, 7d)"],
    ["ROBUST", "Among disclosed fed doses, 400 mg once daily with food is closest to 300 mg twice daily, at about three-quarters of its exposure",
     f"Average level {min(qd_fed_averages):,.0f} to {max(qd_fed_averages):,.0f} ng/mL against {regimen_summary['300 mg BID fed']['average level (ng/mL)']:,.0f}; "
     f"worth {nearest_table['equivalent BID dose by exposure (mg)'][:4].min():.0f} to {nearest_table['equivalent BID dose by exposure (mg)'][:4].max():.0f} mg BID; "
     f"closest in {primary_share['closest by exposure (% of worlds)'][1]:.0f}% of PK worlds (3g)"],
    ["DEPENDS ON ASSUMPTIONS", "How far once-daily dosing falls short of 300 mg twice daily on time above IC80",
     f"{min(qd_fed_hours):.0f} to {max(qd_fed_hours):.0f} hours a day against {regimen_summary['300 mg BID fed']['hours above, all patients']:.0f} at the 2,980 line; "
     f"depends on the threshold reading and on food (fasted: closest to 100 mg BID) (3g)"],
    ["ROBUST", "IC80 is 80% of the maximum inhibition, about 71% in absolute terms",
     f"IC80 / IC50 = {IC80 / IC50:.1f} on Relay's slides; human curve maximum {HUMAN_MAX:.1f}%; fitted curve gives {inhibition_at_ic80:.0f}% at the IC80 line (3e)"],
    ["ROBUST", "Dose reductions for a side effect, high blood sugar and Grade 3 side effects become more common as exposure rises",
     "; ".join(f"{event.lower()}: {' / '.join(str(count) for count in event_counts[event])} patients of 11 / 11 / 10, odds x "
               f"{safety_slope_table.set_index('side effect').loc[event, 'odds x per doubling of exposure']:.1f} per doubling"
               for event in ["Dose reduction for a side effect", "High blood sugar", "Grade 3 or higher"]) + " (4j)"],
    ["DEPENDS ON ASSUMPTIONS", "400 mg once daily with food should fall between 100 mg and 300 mg BID on side effects",
     f"Dose reductions {safety_predicted['Dose reduction for a side effect'][:, 2].mean() * 100:.0f}% "
     f"({np.percentile(safety_predicted['Dose reduction for a side effect'][:, 2], 10) * 100:.0f} to {np.percentile(safety_predicted['Dose reduction for a side effect'][:, 2], 90) * 100:.0f}); "
     f"high blood sugar {safety_predicted['High blood sugar'][:, 2].mean() * 100:.0f}%; assumes side effects follow the average level, not the peak (4j)"],
    ["CANNOT BE INFERRED", "Whether 400 mg once daily is a sweet spot between 100 mg and 300 mg BID, or a simple trade-off",
     f"Response minus dose reduction: {main_net[:, 0].mean():+.0f} points on 100 mg BID, {main_net[:, 2].mean():+.0f} on 400 mg QD fed, {main_net[:, 3].mean():+.0f} on 300 mg BID, "
     f"{main_net[:, 4].mean():+.0f} on 400 mg BID; QD fed is best in {np.mean(np.argmax(main_net, axis=1) == 2) * 100:.0f}% of draws. Three dose arms cannot fix the curve shapes (4k)"],
], columns=["status", "conclusion", "evidence (section)"])                     # one row per conclusion: what, how sure, where
display(conclusions)                                                          # show the table
conclusions.to_csv("zovega_conclusions_gen10.csv", index=False)                # keep a CSV copy

# %% [markdown]
# **Other things that could make this wrong**
#
# * **Slide readings.** Every concentration and threshold was read off a slide image. The ReInspire chart was read
#   twice (within 1%); the 2023 charts by eye to about 50 ng/mL; the ESMO patient markers by image analysis, with the
#   crowded middle of the larger cohort incomplete.
# * **No once-daily PK has been published**, although the 2023 study had once-daily cohorts.
# * **Whether the once-daily expansion is dosed with food is not public.** Part 1 was.
# * **P11.** Its week-24 value comes from a case-study slide chosen by the company, and the slide does not say the scan
#   was centrally read. The deck's footnote says no other patient's response status had changed by 19 May, although P11's
#   week-24 scan would have changed it from unconfirmed to confirmed. The likeliest reading is that post-cutoff scans
#   had not yet been centrally read, so the footnote is not used to limit later shrinkage.
# * **The denominator.** The forecasts count responders out of 32. A patient who stopped before a first scan might be
#   left out of the response-evaluable set, which would make the denominator smaller.
# * **Not modelled:** dose changes after April, and any difference between expansion patients and Part 1 patients.

# %% [markdown]
# ## A9. Results
#
# **What this section is for.** It sets the forecasts of the third, fourth and fifth generations side by side (A9a),
# restates every result in sentences printed from the code (A9b), and lists how to score the forecast against the
# 14 December release (A9c).
#
# ### A9a. Third, fourth and fifth generation side by side
#
# The earlier generations' numbers are typed in below (copied from those notebooks' output), so this notebook needs no
# other file to run.

# %%
fed_rows = time_above_table[time_above_table["regimen"].str.startswith("400 mg QD fed")]         # the four fed reconstructions
fed_exposure = qd_exposure_table[qd_exposure_table["400 mg QD"] == "fed"]                         # fed exposure rows

def text_range(values, scale=1.0, digits=1):                                   # a small function, used below (what it does is in the next line)
    """Format simulated values as 'average (10th-90th percentile)', e.g. '25.1 (22-28)'."""
    return f"{np.mean(values) * scale:.{digits}f} ({np.percentile(values, 10) * scale:.0f}-{np.percentile(values, 90) * scale:.0f})"   # the result


comparison = pd.DataFrame([                                                   # [output, third generation, fourth generation, this notebook]
    ["400 mg QD fed, trough (ng/mL)", "2,397 to 2,929", "2,397 to 2,929; 2,115 to 3,414 with PK inputs varied together",
     f"{fed_exposure['trough (ng/mL)'].min():,.0f} to {fed_exposure['trough (ng/mL)'].max():,.0f}; "
     f"{np.percentile(trough_primary, 10):,.0f} to {np.percentile(trough_primary, 90):,.0f} with PK inputs varied together"],
    ["Hours/day above IC80, 400 mg QD fed, average patient", "16 to 23 (IC80 2,980)", "16 to 23 at 2,980; 0 to 5 at 4,100; 0 at 6,547",
     "; ".join(f"{coverage[b['name']]['text']} at {b['threshold']:,.0f}" for b in BIOLOGY)],
    ["Week-12 response chance, 400 mg QD fed (%)", "70 (61-80)", "64 (52-76)", text_range(p_fed, 100, 0)],
    ["Week-12 response chance, 400 mg QD fasted (%)", "59 (45-72)", "54 (39-69), PK/PD models only", text_range(p_fasted, 100, 0) + ", same ten views as fed"],
    ["Food benefit if exposure drives response (points)", "11", "8 to 14 across drivers", text_range(exposure_food_benefit, 1, 0)],
    ["Responders if 10 QD patients are evaluable (fed)", "7 (5-9)", "6.4 (4-9)",
     f"{qd_counts[(10, 'fed')].mean():.1f} ({np.percentile(qd_counts[(10, 'fed')], 10, method='nearest')}-{np.percentile(qd_counts[(10, 'fed')], 90, method='nearest')})"],
    ["Part 1: responders at the first scan, of 32", "19.6 (17-22)", "19.6 (17-22)", text_range(first_scan_count)],
    ["Part 1: ever responded by the update, of 32", "26.4 (24-29)", "empirical 26.7 (24-29); plateau 23.2 (21-26); both 25.0 (22-28)",
     "; ".join(f"{MODEL_LABEL[name].lower()} {text_range(ever_by_model[name])}" for name in MODEL_NAMES) + f"; working {text_range(ever_working)}"],
    ["Part 1: confirmed by the update, of 32", "22.8 (20-26)", "empirical 22.9 (20-26); plateau 21.9 (19-24); both 22.4 (20-25)",
     "; ".join(f"{MODEL_LABEL[name].lower()} {text_range(confirmed_by_model[name])}" for name in MODEL_NAMES) + f"; working {text_range(confirmed_working)}"],
], columns=["output", "Third generation", "Fourth generation", "Fifth generation (this notebook)"])
comparison.to_csv("model_comparison_gen10.csv", index=False)                   # keep a CSV copy
display(comparison)                                                           # show the table (brackets are 80% ranges)

# %%
# ---- PLOT A9.1: Part 1 head counts across the three generations -------------------------------------------------------
plot_legend = ("one row per Part 1 forecast (first scan, ever responded, confirmed): the working forecast of each "
               "model generation (third, fourth and fifth), with the average (dot) and the 80% range over the "
               "simulated worlds (line), as patients out of 32.")   # the legend, printed under the chart
# Chart type: dots with 80% range lines. Alternatives: the table above.
PREVIOUS = {"Third generation": {"first": (19.6, 17, 22), "ever": (26.4, 24, 29), "confirmed": (22.8, 20, 26), "qd_fed": (70, 61, 80)},
            "Fourth generation (both models)": {"first": (19.6, 17, 22), "ever": (25.0, 22, 28), "confirmed": (22.4, 20, 25), "qd_fed": (64, 52, 76)}}   # typed in
current = {"first": first_scan_count, "ever": ever_working, "confirmed": confirmed_working}   # this notebook's working forecasts
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for position, (key, label) in enumerate([("first", "Responders at the first scan"), ("ever", "Ever responded by the update"), ("confirmed", "Confirmed by the update")]):   # one row per Part 1 count
    for index, (generation, colour) in enumerate([("Third generation", GREY), ("Fourth generation (both models)", GOLD)]):   # the two earlier ones
        average, low, high = PREVIOUS[generation][key]                        # typed-in values
        ax.plot([low, high], [position - 0.22 + 0.22 * index] * 2, color=colour)   # 80% range
        ax.plot(average, position - 0.22 + 0.22 * index, MARKER, color=colour, label=generation if position == 0 else None)   # the average
    counts = current[key]                                                     # this notebook
    ax.plot([np.percentile(counts, 10), np.percentile(counts, 90)], [position + 0.22] * 2, color=PLUM)   # 80% range
    ax.plot(counts.mean(), position + 0.22, MARKER, color=PLUM, label="Fifth generation (working forecast)" if position == 0 else None)   # draw a line or dots
ax.set_yticks(np.arange(3))                                                   # three rows
ax.set_yticklabels(["Responders at\nthe first scan", "Ever responded\nby the update", "Confirmed\nby the update"])   # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_xlim(14, 32)                                                           # x-axis range
ax.set_xlabel("Patients, out of 32")                                          # x-axis title
ax.set_title("Part 1 forecast across three generations")                      # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="upper right")                                                  # which colour is which
plot_source = ("This appendix's forecasts (Sections A4 to A6), model generations 3 to 5 side by side")   # where the data come from, printed under the chart
show_plot("A9.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT A9.2: the once-daily forecast across the three generations ---------------------------------------------------
plot_legend = ("one row per model generation (third: PK/PD only; fourth: a mix of six views; fifth: a mix of ten "
               "views, and the same with a whole-arm shift): the once-daily (with food) week-12 response chance, "
               "with the average (dot and number) and the 80% range (line). The chart shows how the forecast moved and "
               "how much wider the honest range became.")   # the legend, printed under the chart
# Chart type: dots with 80% range lines. Alternatives: the table above.
rows_to_plot = [("Third generation: PK/PD only", PREVIOUS["Third generation"]["qd_fed"], GREY),
                ("Fourth generation: mix of six views", PREVIOUS["Fourth generation (both models)"]["qd_fed"], GOLD),
                ("Fifth generation: mix of ten views", (p_fed.mean() * 100, np.percentile(p_fed, 10) * 100, np.percentile(p_fed, 90) * 100), PLUM),
                ("Fifth generation: with a whole-arm shift", (p_fed_wide.mean() * 100, np.percentile(p_fed_wide, 10) * 100, np.percentile(p_fed_wide, 90) * 100), PLUM),
                ("Fifth generation: fasted, same ten views", (p_fasted.mean() * 100, np.percentile(p_fasted, 10) * 100, np.percentile(p_fasted, 90) * 100), TEAL)]
if not SHOW_FASTED:                                                           # fasted only if switched on (Section 0b)
    rows_to_plot = [row for row in rows_to_plot if "fasted" not in row[0]]     # fasted rows only with the fasted setting on
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for position, (label, (average, low, high), colour) in enumerate(rows_to_plot):   # one row each
    ax.plot([low, high], [position, position], color=colour)                  # 80% range
    ax.plot(average, position, MARKER, color=colour)                          # the average
    ax.text(high + 1.5, position, f"{average:.0f}%", color=INK, fontsize=NOTE_SIZE, va="center")   # value label
ax.set_yticks(np.arange(len(rows_to_plot)))                                   # one tick per row
ax.set_yticklabels([label for label, _, _ in rows_to_plot])                   # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_xlim(30, 95)                                                           # x-axis range
ax.set_xlabel("Chance that a 400 mg QD patient responds at week 12 (%)")      # x-axis title
ax.set_title("Once-daily forecast across three generations")                  # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ("This appendix's forecasts (Sections A4 to A6), model generations 3 to 5 side by side")   # where the data come from, printed under the chart
show_plot("A9.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### A9b. The same results in sentences

# %% [markdown]
# Each range below is explained in the section it comes from: PK worlds in A3d, plausible lines and the mix of views in A4e
# and A4i, simulated worlds in A5 and A6, plausible rates from counts in A7b.

# %%
print("PK (400 mg once daily, with food)")                             # section heading
print(f"  Average {fed_exposure['average (ng/mL)'].min():,.0f}-{fed_exposure['average (ng/mL)'].max():,.0f} ng/mL, "   # show the result as a sentence
      f"trough {fed_exposure['trough (ng/mL)'].min():,.0f}-{fed_exposure['trough (ng/mL)'].max():,.0f} ng/mL across the four reconstructions.")
print(f"  With every PK input varied together: trough {np.percentile(trough_primary, 10):,.0f}-{np.percentile(trough_primary, 90):,.0f} ng/mL (primary ranges); "   # show the result as a sentence
      f"above the 2026 IC80 of {IC80:,.0f} in {np.mean(trough_primary > IC80) * 100:.0f}% of worlds.")
print(f"  Food effect at 400 mg: {FOOD_EFFECT} used; three estimates {food_same_study:.2f}, {food_individual:.2f} and {food_same_dose:.2f}.")   # show the result as a sentence

print("\nTime above IC80 (400 mg once daily, with food, average patient)")   # section heading
for biology in BIOLOGY:                                                # one line per reading
    span = coverage[biology["name"]]                                           # the range of hours above for this reading
    hours = world_table["primary"][biology["name"] + ": hours above, average patient"]   # with PK inputs varied together
    print(f"  {biology['name']} ({biology['threshold']:,.0f} ng/mL): {span['text']} hours a day across the four reconstructions; "   # show the result as a sentence
          f"{np.median(hours):.0f} ({np.percentile(hours, 10):.0f}-{np.percentile(hours, 90):.0f}) with all PK inputs varied; "
          f"{span['all_day']:.0f}% of patients above all day, {span['never']:.0f}% never.")
print(f"  The third threshold is soft: {ABSOLUTE_80_RANGE[0]:,.0f} to {ABSOLUTE_80_RANGE[1]:,.0f} ng/mL given the scatter of the underlying measurements.")   # show the result as a sentence

print("\nWeek-12 response at 400 mg once daily")                       # section heading
print(f"  With food, working mix of ten views: {p_fed.mean() * 100:.0f}% per patient (80% range {np.percentile(p_fed, 10) * 100:.0f}-{np.percentile(p_fed, 90) * 100:.0f}%); "   # show the result as a sentence
      f"with a whole-arm shift like Part 1's, {np.percentile(p_fed_wide, 10) * 100:.0f}-{np.percentile(p_fed_wide, 90) * 100:.0f}%.")
print(f"  Bell curve as fitted {min(fed_models):.0f}-{max(fed_models):.0f}%; recalibrated {min(fed_recal):.0f}-{max(fed_recal):.0f}%; "   # show the result as a sentence
      f"borrowed residuals {min(fed_borrowed):.0f}-{max(fed_borrowed):.0f}%; yes/no models {min(fed_yes_no):.0f}-{max(fed_yes_no):.0f}%; "
      f"counts {count_pooled.mean() * 100:.0f}% (pooled) and {count_by_dose.mean() * 100:.0f}% (placed by dose).")
print(f"  Fasted, the same ten views: {p_fasted.mean() * 100:.0f}% (80% range {np.percentile(p_fasted, 10) * 100:.0f}-{np.percentile(p_fasted, 90) * 100:.0f}%).")   # show the result as a sentence
print(f"  Food benefit: {exposure_food_benefit.mean():.0f} points (80% range {np.percentile(exposure_food_benefit, 10):.0f} to {np.percentile(exposure_food_benefit, 90):.0f}) "   # show the result as a sentence
      f"if exposure drives response, none if it does not; {mix_food_benefit.mean():.0f} points averaged over the ten views. Not validated.")
for cohort_size in [6, 10, 15]:                                        # a few cohort sizes
    counts, wide = qd_counts[(cohort_size, "fed")], qd_counts[(cohort_size, "fed, wide")]   # counts with and without the whole-arm shift
    print(f"  If {cohort_size} QD patients are evaluable (fed): about {counts.mean():.1f} responders "   # show the result as a sentence
          f"(80% range {np.percentile(counts, 10, method='nearest')}-{np.percentile(counts, 90, method='nearest')}; "
          f"{np.percentile(wide, 10, method='nearest')}-{np.percentile(wide, 90, method='nearest')} with a whole-arm shift); "
          f"chance that at least half respond {np.mean(counts >= np.ceil(cohort_size / 2)) * 100:.0f}%.")

print("\nSide effects against exposure, and the sweet-spot question")   # section heading
for _, row in safety_slope_table.iterrows():                           # one line per side-effect outcome
    print(f"  {row['side effect']}: {row['100 mg BID']}, {row['300 mg BID']}, {row['400 mg BID']}; odds x {row['odds x per doubling of exposure']:.1f} per doubling "   # show the result as a sentence
          f"({row['80% range']}); rises with exposure in {row['chance it rises with exposure (%)']:.0f}% of plausible curves.")
print(f"  400 mg QD fed, predicted: dose reductions {safety_predicted['Dose reduction for a side effect'][:, 2].mean() * 100:.0f}%, "   # show the result as a sentence
      f"high blood sugar {safety_predicted['High blood sugar'][:, 2].mean() * 100:.0f}%, Grade 3 or higher {safety_predicted['Grade 3 or higher'][:, 2].mean() * 100:.0f}%.")
print(f"  Response minus dose reduction: " + ", ".join(f"{name} {main_net[:, column].mean():+.0f}" for column, name in enumerate(COMPARE_NAMES)) + " points; "   # show the result as a sentence
      f"QD fed beats 300 mg BID in {np.mean(main_net[:, 2] > main_net[:, 3]) * 100:.0f}% of draws and 100 mg BID in {np.mean(main_net[:, 2] > main_net[:, 0]) * 100:.0f}%.")

print("\n400 mg once daily against the disclosed fed doses (steady state)")   # section heading
print(f"  With food: average {min(qd_fed_averages):,.0f} to {max(qd_fed_averages):,.0f} ng/mL (AUC over 24 h {min(qd_fed_averages) * 24:,.0f} to {max(qd_fed_averages) * 24:,.0f} ng.h/mL); "   # show the result as a sentence
      f"{min(qd_fed_hours):.0f} to {max(qd_fed_hours):.0f} hours a day above IC80, averaged over patients.")
for _, row in nearest_table.iterrows():                                # one line per once-daily projection
    print(f"  {row['once-daily projection']}: closest by exposure {row['closest by exposure']} ({row['exposure relative to it']:.2f} x), "   # show the result as a sentence
          f"worth {row['equivalent BID dose by exposure (mg)']:.0f} mg BID; closest by hours above IC80 {row['closest by hours above IC80']} "
          f"({row['hours relative to it']:+.1f} h), worth {row['equivalent BID dose by hours (mg)']:.0f} mg BID.")
print(f"  IC80 = 80% of the maximum ({HUMAN_MAX:.1f}%): {inhibition_at_ic80:.0f}% absolute inhibition at the {IC80:,.0f} ng/mL line.")   # show the result as a sentence

print("\nZovegalisib against alpelisib (two different trials; alpelisib from summary tables)")   # section heading
print(f"  Starting lesion size: median {np.median(zovega_sizes):.2f} L on zovegalisib (20 patients) against 0.74 L on alpelisib (37); alpelisib adults 2.1 L.")   # show the result as a sentence
for _, row in comparison_table.iterrows():                             # the like-for-like comparisons of Section A7b
    print(f"  {row['comparison']}: difference {row['difference (points)']:.0f} points (80% range {row['80% range']}); "   # show the result as a sentence
          f"chance zovegalisib is truly better {row['chance zovegalisib is truly better (%)']:.0f}%.")
print("  Zovegalisib by lesion size: " + "; ".join(f"{row['zovegalisib, lesion size']} {row['responders at week 12']} of {row['patients']}"   # show the result as a sentence
                                                  for _, row in size_band_table.iterrows()) + ".")
print(f"  At alpelisib adults' lesion sizes, zovegalisib's size curve expects {size_adjusted['Adults'][0].mean() * 100:.0f}% "   # show the result as a sentence
      f"({np.percentile(size_adjusted['Adults'][0], 10) * 100:.0f}-{np.percentile(size_adjusted['Adults'][0], 90) * 100:.0f}); alpelisib achieved 5 of 9 (56%).")

print("\nAll 32 Part 1 patients")                                      # section heading
print(f"  First scan: {first_scan_count.mean():.1f} on average (80% range {np.percentile(first_scan_count, 10):.0f}-{np.percentile(first_scan_count, 90):.0f}); 12 are already known.")   # show the result as a sentence
for _, row in scenario_table.iterrows():                               # every reported scenario
    print(f"  {row['scenario']}: ever {row['ever responded: average']:.1f} ({row['ever: 80% range']}), "   # show the result as a sentence
          f"confirmed {row['confirmed: average']:.1f} ({row['confirmed: 80% range']})")
print("  Working forecast, chance of at least: " + "; ".join(f"{t} ever responded {np.mean(ever_working >= t) * 100:.0f}%" for t in PART1_THRESHOLDS))   # show the result as a sentence
print("  Working forecast, chance of at least: " + "; ".join(f"{t} confirmed {np.mean(confirmed_working >= t) * 100:.0f}%" for t in PART1_THRESHOLDS))   # show the result as a sentence

# %% [markdown]
# ### A9c. How to score this on 14 December 2026
#
# 1. **Part 1, all 32:** responders at the first scan, ever, and confirmed, overall and by arm, against the
#    "at least k" charts (Plots A6.11 and A6.12). *Ever responded* is the number that separates the later-scan models:
#    about 27 favours the empirical model, about 23 the plateau model.
# 2. **Patients who had not responded:** did P05 and P07 cross 20%? Did P03 or P04? (Empirical: better than even;
#    plateau: never.) Did P06 confirm? Did P08 cross?
# 3. **400 mg once daily:** responders out of N at week 12 against Plot A4.27, and whether dosing was with food.
# 4. **Any once-daily blood levels**, especially a trough, against the ranges above.
# 5. **The data-cut date** against the assumed window of mid-September to mid-November, and **how many patients have
#    stopped treatment** (assumed: about 3% per 12 weeks).
# 6. **The denominator:** whether all 32 are counted as response-evaluable.
# 7. **For the comparison with alpelisib (Section A7):** responses by lesion size (above and below 1 L) and by age, and
#    any week-24 response rate read the way alpelisib's was.
# 8. **Once-daily PK, if shown:** the average level and trough on 400 mg once daily, against 3,360 to 3,590 and 2,400 to
#    2,930 ng/mL with food (Section A3f).
# 9. **Once-daily safety, if shown:** dose reductions for a side effect (model: 17 to 42% of patients), high blood sugar
#    (10 to 31%) and Grade 3 or higher side effects (3 to 15%) on 400 mg once daily with food (Section A4j).

# %% [markdown]
# ## A10. Assumptions and sources
#
# **What this section is for.** It lists every assumption with the value used, the evidence and the source, so that
# each input can be checked or replaced.
#
# Evidence classes: **Reported** = a number printed on a slide or poster. **Digitized** = read off a chart image.
# **Derived** = calculated here from reported or digitized values. **Assumption** = a choice made here.
# Slide numbers refer to the PDF files named in the source column. Links are given where they could be confirmed.
#
# **Every source document, with links** (links confirmed on 3 December 2026; internal files cited by name and page).
#
# | Document | What it supplies | Link or file |
# |---|---|---|
# | Relay, *Vascular Anomalies Update*, May 2026 (Exhibit 99.2 to the 19 May 2026 8-K) | Demographics, pre-diabetes (slide 10); day-15 PK (11); waterfall (12); response over time (13); side effects, dose intensity, dose reductions (16); vignettes (18-20) | [Deck PDF](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d); [8-K](https://ir.relaytx.com/static-files/befbc4dd-7b8f-4586-a415-a44aa7860389); [press release](https://ir.relaytx.com/news-releases/news-release-details/relay-therapeutics-announces-initial-clinical-data-0) |
# | Relay, *Webinar: Vascular Anomalies*, March 2026 | Fed dosing in Part 1 (slide 26) | [PDF](https://ir.relaytx.com/static-files/abd69036-e24e-414e-b314-89a89470bb92) |
# | Sisk et al., ISSVA World Congress 2026, late-breaking abstract 488 | Per-patient table (slide 7); design, definitions, subgroups | [PDF](https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf) |
# | Polubothu et al., PeDRA 2026 poster | Later ReInspire update | [PDF](https://relaytx.com/wp-content/uploads/2026/10/Polubothu-PeDRA-2026-Zovega-clinical-poster-7Oct2026.pdf) |
# | Shen et al., ACCP 2026, poster 704 | Single-dose curve, half-life, AUC (Fig. 4, Table 3) | [PDF](https://relaytx.com/wp-content/uploads/2026/09/ACCP-2026_Shen_Zovega-Poster_FINAL_22sept2026.pdf) |
# | Varkaris et al., AACR 2023 | Fasted cancer-patient PK (slide 9); inhibition curve (slide 10) | [PDF](https://relaytx.com/wp-content/uploads/2023/04/Varkaris-AACR-2023-RLY-2608_vPRESENT_17april2023.pdf) |
# | Varkaris et al., ESMO Targeted Anticancer Therapies 2026 | 400 mg fed = 600 mg fasted; IC80 line (slide 5) | [PDF](https://relaytx.com/wp-content/uploads/2026/03/Pres-90O_Varkaris-ESMO-TAT-2026_12mar2026_FINALr.pdf) |
# | Relay publications and events pages | Where the above are posted | [Publications](https://relaytx.com/publications/); [Events and presentations](https://ir.relaytx.com/news-events/events-presentations) |
# | ReInspire and EPIK-P2 trial registries | Trial designs | [NCT06789913](https://clinicaltrials.gov/study/NCT06789913); [NCT04589650](https://clinicaltrials.gov/study/NCT04589650) |
# | FDA multidisciplinary review of Vijoice (NDA 215039) | Alpelisib by age and lesion size (printed p. 58), label count (p. 90), dose changes (pp. 52, 56), disposition (p. 78), time on drug (p. 123) | [PDF](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000MultidisciplineR.pdf); [2022 label](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000lbl.pdf) |
# | Broker initiation report, 3 September 2025 | Alpelisib by age, 42-month median time on drug, list price (p. 45) | File: *20250903 initiation report on RLAY* |
# | Broker notes on RLAY, Oct 2025 to Nov 2026 | IQVIA prescriptions and EPIK-P2 benchmarks (12 Mar 2026, pp. 6, 7, 15); pre-diabetes (19 May 2026); once-daily cohort (27 Oct 2026) | File: *20261203 - Anze Godicelj - 20 Documents* (bundle pp. 7, 32, 76, 77, 85) |
# | Relay management at investor conferences, Nov 2025 to Nov 2026 | Once daily = 200 mg BID (Goldman, p. 41); food (Barclays, p. 93); inhibition and the 80% line (ISSVA call, pp. 66, 72); about 5,000 treated (Jefferies, p. 54); cycling (investor conference, p. 12); 15% bar (TD Cowen, p. 102) | File: *20261203 - Anze Godicelj - 14 Documents* |
#
# Screenshots of these pages are in the main report (`zovegalisib_pkpd_model_v40.ipynb`), next to each input.

# %%
assumptions = pd.DataFrame([                                           # item, value used, evidence class, source, link
    ["Patient MRI data", "20 patients, weeks 12/24/36", "Digitized",
     "ISSVA 2026 late-breaking slides (abstract 488), slide 7; PeDRA 2026 poster; investor deck 19 May 2026, slides 12-13", "https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf"],
    ["Arm totals for diagnosis, mutation class, prior treatment", "32 patients by arm", "Reported", "ISSVA 2026 slides, slide 6", "https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf"],
    ["Remaining 12 patients' mix", "By subtraction from arm totals", "Derived", "Section A1b", ""],
    ["P06 post-cutoff response", "Responder at week 24; depth simulated", "Reported",
     "Investor deck 19 May 2026: footnote and arrow on slide 12, asterisk on slide 13; Form 8-K of the same date",
     "https://www.sec.gov/Archives/edgar/data/0001812364/000119312526229770/rlay-20260519.htm"],
    ["P08 week-24 value", "-19.8%", "Reported", "Investor deck 19 May 2026, slide 18 (case study)", "https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d"],
    ["P11 week-24 value", f"-53%; counted as confirmed with {P11_CONFIRMED_BY_BICR:.0%} chance", "Reported (case study, central review not stated)",
     "Investor deck 19 May 2026, slide 20", "https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d"],
    ["Response definition", "20% or greater volume reduction by central review", "Reported", "ISSVA 2026 slides, slide 5", "https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf"],
    ["Patient concentrations (fed, day 15)", "Means and SDs at 7 time points, 3 arms", "Digitized (two copies agree within 1%)",
     "Investor deck 19 May 2026, slide 11 (image in the SEC 8-K exhibit and in Relay's PDF)", "https://ir.relaytx.com/static-files/befbc4dd-7b8f-4586-a415-a44aa7860389"],
    ["IC80 / IC50, base reading", f"{IC80:,.0f} / {IC50:,.0f} ng/mL", "Digitized", "Same slide; ESMO TAT 2026 slide 5 draws IC80 at about 3,030", "https://relaytx.com/wp-content/uploads/2026/03/Pres-90O_Varkaris-ESMO-TAT-2026_12mar2026_FINALr.pdf"],
    ["IC80, 2023 reading", "4,100 ng/mL (IC50 about 900)", "Digitized", "AACR 2023, Varkaris et al., slide 9 ('predicted from mouse PK/PD models')", "https://relaytx.com/wp-content/uploads/2023/04/Varkaris-AACR-2023-RLY-2608_vPRESENT_17april2023.pdf"],
    ["Human ex vivo inhibition curve", f"Maximum {HUMAN_MAX:.1f}%, half-maximal level {HUMAN_EC50:,.0f} ng/mL (direct curve fit)", "Digitized, then fitted", "AACR 2023, slide 10", "https://relaytx.com/wp-content/uploads/2023/04/Varkaris-AACR-2023-RLY-2608_vPRESENT_17april2023.pdf"],
    ["IC80, absolute reading", f"{LEVEL_80_ABSOLUTE:,.0f} ng/mL; plausibly {ABSOLUTE_80_RANGE[0]:,.0f} to {ABSOLUTE_80_RANGE[1]:,.0f}", "Derived (soft)",
     f"Section A1f; range from about 90 data points scattered by {DOT_SCATTER:.0f} points (both judged by eye)", ""],
    ["Meaning of the 2026 IC80 (80% of maximum)", "Inferred from the 4:1 ratio and the human curve", "Derived (not confirmed by Relay)", "Section A1f", ""],
    ["Dosing with food in Part 1", "Yes", "Reported", "Relay webinar March 2026, slide 26: 'BID fed dosing'", "https://ir.relaytx.com/static-files/abd69036-e24e-414e-b314-89a89470bb92"],
    ["Single-dose curve shape", "15 mean points, 600 mg fasted, 8 healthy men", "Digitized", "ACCP 2026 poster 704 (Shen et al.), Figure 4", "https://relaytx.com/wp-content/uploads/2026/09/ACCP-2026_Shen_Zovega-Poster_FINAL_22sept2026.pdf"],
    ["Half-life and time of peak", f"{HALF_LIFE} h (CV 20%) and {TMAX:.0f} h", "Reported", "ACCP 2026 poster 704, Table 3", "https://relaytx.com/wp-content/uploads/2026/09/ACCP-2026_Shen_Zovega-Poster_FINAL_22sept2026.pdf"],
    ["Fasted cancer-patient levels", "10 cohorts, 1-7 patients each", "Digitized by eye", "AACR 2023, slide 9", "https://relaytx.com/wp-content/uploads/2023/04/Varkaris-AACR-2023-RLY-2608_vPRESENT_17april2023.pdf"],
    ["Fed and fasted cancer patients, individual values", "37 of 44 fasted and 12-13 of 13 fed", "Digitized by image analysis", "ESMO TAT 2026 (Varkaris et al.), slide 5",
     "https://relaytx.com/wp-content/uploads/2026/03/Pres-90O_Varkaris-ESMO-TAT-2026_12mar2026_FINALr.pdf"],
    ["Food effect at 400 mg", f"{FOOD_EFFECT} (primary {PK_RANGES['primary']['food']}, stress {PK_RANGES['stress']['food']})", "Derived",
     f"Three estimates in Section A2c: {food_same_study:.2f}, {food_individual:.2f}, {food_same_dose:.2f}", ""],
    ["Between-patient spread", f"{CV_EXPOSURE:.0%} (primary {PK_RANGES['primary']['cv']}, stress {PK_RANGES['stress']['cv']})", "Derived", "Section A2c", ""],
    ["Exposure proportional to dose and time (fed)", "400 mg QD = half the daily exposure of 400 mg BID", "Assumption",
     "Fed arm averages are dose-proportional (exponent about 1.0); 10-20% conversion error added in Section A3d", ""],
    ["Shared and arm-specific level errors", "10% / 25% shared; about 12% per arm", "Assumption / Derived", "Section A3d", ""],
    ["400 mg BID exposure for efficacy", "Equal mix of delivered (77%) and nominal dose", "Reported / Assumption", "ISSVA 2026 slides, slide 10: median relative dose intensity 77%", "https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf"],
    ["Regression prior", "Mean shrinkage 0.25 held loosely; slopes zero with the weight of one patient", "Assumption", "Section A4a (as in the companion notebook)", ""],
    ["Recalibration", "Response bar raised until the model expects 12 of 20", "Assumption", "Section A4d", ""],
    ["Yes/no model prior", f"Slopes near zero preferred (spread {YES_NO_SLOPE_PRIOR} in scaled units); grid of {YES_NO_GRID_POINTS} values per coefficient", "Assumption", "Section A4d", ""],
    ["Mix of models for the once-daily forecast", f"{len(MIX_WEIGHTS)} views, equal weight; PK/PD regressions drawn from the PK worlds", "Assumption", "Section A4i (MIX_WEIGHTS in Section A0)", ""],
    ["Borrowing weight for new patients", f"{ARM_PRIOR:.0f} patients' worth from all 20", "Assumption", "Section A5", ""],
    ["Case-mix sensitivities", f"Same category counts x {CASEMIX_BOOST:.0f}; mutation class, diagnosis and prior treatment, one at a time", "Assumption", "Section A5", ""],
    ["Own-history weight for later scans", f"{OWN_HISTORY_WEIGHT}", "Assumption", "Section A6b", ""],
    ["Persistence of shrinkage (empirical model)", "0.75 then 0.5 (base)", "Assumption", "Section A6b; the two shrinking patients with a third scan did not slow, the third kept growing", ""],
    ["Plateau rates", "Six rates read from week-12 and week-24 scans", "Derived", "Section A6b", ""],
    ["Donor weighting for later scans", "One ticket per donor patient, split between that patient's changes", "Assumption", "Section A6b; sensitivities: by scan, and same-status donors x 3", ""],
    ["Stop-or-go model: chance of a permanent stop", f"{P_PERMANENT_STOP:.0%}", "Derived / Assumption", "1 of 8 patients with a second scan did not shrink further; rule of succession (Section A6b)", ""],
    ["Weights of the three later-scan models", "Equal", "Assumption", "Section A6d (LATER_SCAN_WEIGHTS in Section A0)", ""],
    ["MRI measurement error", f"{MRI_CV:.0%} in the base case; {', '.join(f'{cv:.0%}' for cv in MRI_CV_TESTS)} as sensitivities", "Assumption (illustrative)",
     "No reproducibility figure for the trial's central read is public. A study of venous-malformation volumetry reports inter-observer agreement (ICC) of 0.87-0.99, which does not translate directly into a percentage error",
     "https://doi.org/10.1007/s00330-013-3066-9"],
    ["Treatment status at the cutoff", "All 32 patients on treatment; no discontinuations for any reason", "Reported",
     "ISSVA 2026 slides (safety slide); Form 8-K of 19 May 2026", "https://www.sec.gov/Archives/edgar/data/0001812364/000119312526229770/rlay-20260519.htm"],
    ["Chance of stopping treatment for good", f"{STOP_TREATMENT[400]:.0%} per 12 weeks (sensitivity: {STOP_TREATMENT_HIGH[100]:.0%}, and {STOP_TREATMENT_HIGH[400]:.0%} in the 400 mg arm)",
     "Derived / Assumption", "0 stops in 31 completed 12-week intervals; rule of succession (Section A6b)", ""],
    ["Data-cut window", "22 to 30 weeks after 15 Apr 2026 (base)", "Assumption", "ASH oral presentation is on 14 Dec 2026", ""],
    ["Chance a scheduled scan is done", f"{P_SCAN_DONE:.0%}", "Assumption", "", ""],
    ["Trial registration", "NCT06789913", "Reported", "ISSVA 2026 slides, slide 12", "https://clinicaltrials.gov/study/NCT06789913"],
    ["Share of dose taken in the 100 and 300 mg BID arms", "Medians of 100% and 99%, treated as full dose (setting DOSE_TAKEN)", "Reported", "Investor deck 19 May 2026, slide 16", "https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d"],
    ["Share of dose taken on 400 mg once daily", "100% (setting DOSE_TAKEN_QD)", "Assumption", "Section A3f", ""],
    ["Treatment-related side effects by arm and worst grade; dose reductions for a side effect", "11, 11 and 10 patients; events in at least 15% of patients",
     "Reported", "Investor deck 19 May 2026, slide 16 (data as of 15 April 2026)", "https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d"],
    ["Pre-diabetic at baseline, by arm", "1 of 11, 6 of 11, 1 of 10", "Reported", "Investor deck 19 May 2026, slide 10", "https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d"],
    ["Side effects against exposure", "Yes/no model on the log of the arm's average level; the 400 mg arm at full dose", "Assumption", "Section A4j", ""],
    ["Net-benefit index", "Chance of a response minus the chance of a side-effect outcome, equal weight (setting NET_BENEFIT_WEIGHT)", "Assumption", "Section A4k", ""],
    ["Meaning of IC80", "80% of the maximum inhibition, about 71% absolute", "Derived",
     "IC80 / IC50 = 4.0 on Relay's slides; human curve maximum 88.8% (Sections A1f and A3e)", ""],
    ["Alpelisib (EPIK-P1): response and lesion volume by age group", "Four age groups: patients, responders, median and range of starting volume and of change",
     "Reported", "FDA multi-discipline review of NDA 215039: clinical pharmacology Table 7; efficacy Table 21",
     "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000TOC.cfm"],
    ["Alpelisib response counts", "12 of 32 (unconfirmed, scanned patients); 10 of 37 (confirmed, FDA label)", "Reported",
     "Canaud et al., Genet Med 2023;25:100969; Singh et al., Clin Cancer Res 2024;30:23-28", "https://doi.org/10.1016/j.gim.2023.100969"],
    ["Alpelisib patient list: mutation, diagnosis, adult or child, confirmed response", "37 patients, typed in as 29 groups", "Reported",
     "Singh et al., Clin Cancer Res 2024;30:23-28, supplementary table 1", "https://doi.org/10.1158/1078-0432.CCR-23-1270"],
    ["Alpelisib real-world evidence beyond EPIK-P1", "26 of 55 with a 20% reduction across 17 reports (not used in the calculations)", "Reported",
     "Pellegrino et al., Cells 2026;15:788", "https://doi.org/10.3390/cells15090788"],
    ["Alpelisib benchmarks on Relay's slides", "27% (EPIK-P1 label) and 16.7% (EPIK-P2, adults started on 125 mg)", "Reported (by Relay)",
     "ISSVA 2026 slides, slide 3; investor deck 19 May 2026", "https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf"],
    ["Zovegalisib responders by age", "9 of 14 adults, 3 of 6 aged 12-17", "Derived", "Relay's subgroup slide gives 64% and 50%; the only whole numbers that fit", ""],
    ["Alpelisib age groups rebuilt from lowest, median and highest lesion volume", "Evenly spaced on a log scale", "Assumption", "Section A7a", ""],
    ["Zovegalisib's lesion-size curve applied to another trial's patients", "Sizes under 0.1 L treated as 0.1 L", "Assumption", "Section A7c", ""],
    ["Alpelisib exposure", f"AUC {ALPELISIB_AUC_300:,.0f} ng.h/mL per day on 300 mg, dose-proportional; children on 50 mg below a third of adult exposure",
     "Reported", "SOLAR-1 population PK as quoted in a Novartis protocol; FDA review of NDA 215039", "https://cdn.clinicaltrials.gov/large-docs/55/NCT03056755/Prot_000.pdf"],
    ["Alpelisib IC50 anchors", f"{ALPELISIB_IC50_CELL_NM:.0f} nM in cells ({ALPELISIB_PROTEIN_BOUND:.0%} protein bound); {ALPELISIB_IC50_TUMOUR:.0f} ng/mL in a tumour-growth model",
     "Reported / Derived", "Novartis protocol (cell IC50); DrugBank (protein binding); De Buck et al., Br J Clin Pharmacol 2014;78:543",
     "https://pmc.ncbi.nlm.nih.gov/articles/PMC4243905"],
], columns=["item", "value used", "evidence class", "source", "link"])
assumptions.to_csv("assumptions_and_sources_gen10.csv", index=False)    # keep a CSV copy
display(assumptions)                                                   # show the table

# %% [markdown]
# ## A11. Built-in checks
#
# **What this section is for.** Each check stops the notebook with an error if a number no longer holds together, so a
# later change cannot silently break a result. If the notebook reaches "All built-in checks passed.", every number above is
# consistent.
#
# These lines stop the notebook with an error if a basic relationship is broken, which makes it safer to edit.
# The last block compares this run with the frozen forecast shown at the top of the notebook.

# %%
# A confirmed response always implies that a response occurred, in every scenario.
for name, run in results.items():
    assert np.all(~run["confirmed"] | run["ever"]), name                       # a check: the run stops here if this is not true
# Every known week-12 responder, and P06, counts as having responded in every scenario.
for name, run in results.items():
    assert run["ever"][:, :N_KNOWN][:, week12_response.values].all(), name     # a check: the run stops here if this is not true
    assert run["ever"][:, p06_position].all(), name                            # a check: the run stops here if this is not true
# With no follow-up, "ever responded" is the 13 known responders plus the new patients' first scans.
no_follow_up = results["Cutoff data plus the 12 first scans"]
assert np.all(no_follow_up["ever"].sum(axis=1) == 13 + (new_w12 <= -20).sum(axis=1))   # a check: the run stops here if this is not true
assert np.all(no_follow_up["confirmed"].sum(axis=1) <= 5)                      # a check: the run stops here if this is not true
# Under the plateau model a lesion never changes direction, so nobody on course to grow can respond.
assert results["PLATEAU"]["ever"][:, int(np.where(patients["ID"] == "P02")[0][0])].sum() == 0
# The stop-or-go model sits between the empirical model and "nothing changes any more".
assert results["permanent stop 100%"]["ever"].sum(axis=1).mean() < results["STOP-OR-GO"]["ever"].sum(axis=1).mean() < results["EMPIRICAL"]["ever"].sum(axis=1).mean()
# With the fourth generation's settings the simulation reproduces the fourth generation's results (26.7 / 22.9 and 23.2 / 21.9).
assert abs(results["Empirical: fourth-generation settings"]["ever"].sum(axis=1).mean() - 26.7) < 0.15
assert abs(results["Empirical: fourth-generation settings"]["confirmed"].sum(axis=1).mean() - 22.9) < 0.15   # a check: the run stops here if this is not true
assert abs(results["Plateau: fourth-generation settings"]["ever"].sum(axis=1).mean() - 23.2) < 0.15   # a check: the run stops here if this is not true
assert abs(results["Plateau: fourth-generation settings"]["confirmed"].sum(axis=1).mean() - 21.9) < 0.15   # a check: the run stops here if this is not true
# Changing from twice daily to once daily at the same dose halves the daily exposure (rebuilt days), and the rebuilt
# day adds back to the measured twice-daily curve.
for recon in ["B2: rebuilt, assumed tail", "AB: rebuilt, measured tail"]:
    day = qd_day[(recon, "fed")]                                               # this rebuild's day with food
    assert np.isclose(day.mean(), bid_day[400].mean() / 2, rtol=0.01)          # a check: the run stops here if this is not true
    assert np.allclose(day[:HALF_DAY] + day[HALF_DAY:], bid_day[400][:HALF_DAY])   # a check: the run stops here if this is not true
# Fasted profiles are the fed ones divided by the food effect.
for recon in RECONS:
    assert np.allclose(qd_day[(recon, "fasted")] * FOOD_EFFECT, qd_day[(recon, "fed")])   # a check: the run stops here if this is not true
# Every response chance is between 0 and 1, and a model without an exposure term says the same for fed and fasted.
tiny = 1e-9                                                                   # allowance for rounding inside the computer
for key, values in forecast.items():                                           # every forecast in Section A4
    assert np.all((values >= -tiny) & (values <= 1 + tiny)), key               # a check: the run stops here if this is not true
for values in list(joint["primary"].values()) + [p_fed, p_fasted, p_fed_wide]:   # every mixed and PK-world forecast
    assert np.all((values >= -tiny) & (values <= 1 + tiny))                    # a check: the run stops here if this is not true
assert np.all(mix_food_benefit[~sees_food] == 0)                               # a check: the run stops here if this is not true
# The yes/no weights add up to 1, and a yes/no model expects about the 12 responders it was shown.
for yes_no in yes_no_models:
    assert np.isclose(yes_no["weight"].sum(), 1.0) and abs(yes_no["expected_in_sample"] - observed_responders) < 0.6, yes_no["name"]   # a check: the run stops here if this is not true
# The virtual patients average exactly 1, and the recalibrated models expect 12 of the 20.
assert np.isclose(patient_scale.mean(), 1.0)
for model in models:                                                           # each regression model
    expected = model["X"] @ model["estimate"]                                  # its expected shrinkage for each patient
    forecast_sd = np.array([np.sqrt(model["noise_scale"] / model["noise_shape"] * (1 + model["X"][i] @ model["covariance"] @ model["X"][i])) for i in range(N_KNOWN)])   # its forecast spread for each patient
    recalibrated_total = student_t.sf(RESPONSE_CUT + model["shift"], df=2 * model["noise_shape"], loc=expected, scale=forecast_sd).sum()   # responders it expects after recalibration
    assert abs(recalibrated_total - observed_responders) < 0.05, model["name"]   # a check: the run stops here if this is not true
# The patient table still matches the slide: 2/7, 6/6 and 4/7 responders at week 12, and 4 + 5 + 3 new patients.
assert [observed_by_arm[arm] for arm in ARMS] == [2, 6, 4] and N_ALL == 32

# The steady-state comparison (3e to 3g): the two lines are a factor of four apart; the day summary agrees with direct
# calculations; more dose never gives fewer hours above IC80; reconstruction A is worth exactly half the pooled 400 mg dose.
assert np.isclose(IC80 / IC50, 4.0)
assert np.isclose(regimen_summary["300 mg BID fed"]["average level (ng/mL)"], bid_day[300].mean())   # a check: the run stops here if this is not true
main_fed_day = qd_day[(MAIN_RECON, "fed")] * DOSE_TAKEN_QD                     # the main rebuild's day with food, at the dose taken
assert np.isclose(regimen_summary["400 mg QD fed"]["AUC over 24 h (ng.h/mL)"], trapezoid(np.append(main_fed_day, main_fed_day[0]), dx=DT), rtol=0.002)   # a check: the run stops here if this is not true
assert np.all(np.diff(line_hours) >= -1e-9)                                    # a check: the run stops here if this is not true
assert abs(nearest_table["equivalent BID dose by exposure (mg)"][0] - 400 * 0.5 ** (1 / dose_slope)) < 1.0   # a check: the run stops here if this is not true
assert all(nearest_table["closest by exposure"][:4] == "300 mg BID fed") and nearest_table["closest by exposure"][4] == "100 mg BID fed"   # a check: the run stops here if this is not true
# Side effects and the sweet spot (4j, 4k): all 32 patients are in the table; the regimens are in order of exposure;
# dose reductions rise with exposure in nearly every plausible curve; chances stay between 0 and 1.
assert sum(SAFETY_PATIENTS.values()) == 32 and COMPARE_NAMES.index("400 mg QD fed") == 2 and np.all(np.diff(compare_values) > 0)
assert np.mean(safety_fit["Dose reduction for a side effect"][1] > 0) > 0.95   # a check: the run stops here if this is not true
assert all(0 <= safety_predicted[event].min() and safety_predicted[event].max() <= 1 for event in EVENT_NAMES)   # a check: the run stops here if this is not true
assert 0 < log_position < 1                                                    # a check: the run stops here if this is not true

# The worked example of 3h: as delivered = measured x share taken; once daily (main reconstruction) = half the measured average
assert np.isclose(delivered_400.mean(), bid_day[400].mean() * DOSE_TAKEN[400]) and np.isclose(qd_main.mean(), bid_day[400].mean() / 2 * DOSE_TAKEN_QD)
assert np.isclose(qd_main.mean() / delivered_400.mean(), 400 * DOSE_TAKEN_QD / (800 * DOSE_TAKEN[400]))   # a check: the run stops here if this is not true

# The alpelisib comparison: rebuilt groups keep the published lowest, median and highest volume; the age-weighted rate
# lies between the two age groups it is made from; zovegalisib's size curve falls as lesions get larger.
for _, row in alpelisib.iterrows():
    group_sizes = rebuilt[row["group"]] * 1000                                 # this group's rebuilt sizes, in mL
    assert np.isclose(group_sizes.min(), row["size_min_mL"]) and np.isclose(group_sizes.max(), row["size_max_mL"])   # a check: the run stops here if this is not true
    assert abs(np.median(group_sizes) / row["size_median_mL"] - 1) < 0.35, row["group"]   # a check: the run stops here if this is not true
weighted = plausible["Alpelisib: ages 12 and over, weighted to zovegalisib's age mix"].mean()   # the age-weighted alpelisib rate
assert plausible["Alpelisib: ages 12-17 (50 mg)"].mean() < weighted < plausible["Alpelisib: adults (250 mg)"].mean()   # a check: the run stops here if this is not true
assert np.all(np.diff(curve.mean(axis=0)) < 0)                                 # a check: the run stops here if this is not true
assert int(size_band_table["patients"].sum()) == N_KNOWN and int(size_band_table["responders at week 12"].sum()) == observed_responders   # a check: the run stops here if this is not true

# ---- This run against the frozen forecast at the top of the notebook --------------------------------------------------
this_run = {"Part 1: responders at the first scan (of 32)": first_scan_count.mean(),
            "Part 1: ever responded by the update (of 32)": ever_working.mean(),
            "Part 1: confirmed by the update (of 32)": confirmed_working.mean(),
            "400 mg once daily with food: week-12 response chance (%)": p_fed.mean() * 100,
            "400 mg once daily: responders if 10 are evaluable": qd_counts[(10, "fed")].mean()}   # the five frozen numbers, recomputed
for _, row in FROZEN_FORECAST.iterrows():                                     # compare each with the typed-in value
    difference = this_run[row["forecast"]] - row["central value"]             # this run minus the frozen value
    print(f"{row['forecast']}: frozen {row['central value']}, this run {this_run[row['forecast']]:.1f}")   # show the result as a sentence
    assert abs(difference) < (1.0 if "%" in row["forecast"] else 0.25), row["forecast"]   # stop if they have drifted apart
print("All built-in checks passed.")                                           # show the check

# %% [markdown]
# ## A12. Relay's own statements, investors' questions, and how alpelisib is really used
#
# **Why it matters.** A model that disagreed with the company's own measurements would need a reason, and investors'
# questions show which numbers matter to the people who price the stock. How alpelisib is used outside trials sets the
# real bar that zovegalisib has to clear.
#
# This section reads the model against three sets of documents:
#
# * **14 conference transcripts** of Relay's management, November 2025 to November 2026 (Jefferies,
#   TD Cowen, Barclays, Goldman Sachs, Morgan Stanley and Wells Fargo conferences; the 27 April 2026 business update;
#   the ISSVA call of May 2026).
# * **Broker notes on Relay**, October 2025 to November 2026, including the alpelisib prescription analysis
#   of 12 March 2026 and two KOL write-ups (22 March and 25 May 2026).
# * **A broker's initiation report** of 3 September 2025.
#
# Management statements are claims, not data. Each one is checked against what the model computes from the
# published numbers. **Nothing here changes the frozen forecast at the top**: the forecast is read, not refitted.
#
# | Part | Question |
# |---|---|
# | 12a | Do the model's assumptions match what Relay has said? |
# | 12b | Which alpelisib doses do patients actually take? |
# | 12c | What response should alpelisib give at those doses? |
# | 12d | How long do patients stay on alpelisib outside trials? |
# | 12e | Counting everyone who starts: zovegalisib once daily against alpelisib as it is used |
# | 12f | What time on drug means for the size of the market |
# | 12g | Investors' questions the model can answer, with numbers |
# | 12h | The regulatory bar: how many responders does a cohort need? |
# | 12i | Tables to keep, and checks for this section |
#
# ### A12a. The model's assumptions against what Relay has said
#
# **Where each statement comes from** (page numbers refer to the transcript bundle and the notes bundle)
#
# | Short name | Document |
# |---|---|
# | ISSVA call | Relay at the ISSVA World Congress, May 2026: prepared remarks and Q&A |
# | Goldman, Jun 2026 | Goldman Sachs Global Healthcare Conference, 8 June 2026 |
# | Barclays, Mar 2026 | Barclays Global Healthcare Conference, 11 March 2026 |
# | TD Cowen, Mar 2026 | TD Cowen Health Care Conference, 2 March 2026 |
# | Jefferies, Jun 2026 / Nov 2026 | Jefferies Global Healthcare Conferences, 3 June 2026 and November 2026 |
# | Investor conf., Nov 2026 | Healthcare investor conference, November 2026 |
# | Broker note, date | Broker research note on RLAY of that date |
#
# The code first collects the model's own numbers (all computed earlier in the notebook), then lays each statement
# next to them.

# %%
# ---- 12a. The model's numbers that Relay's statements can be checked against ----------------------------------------
fed_rows = nearest_table[nearest_table["once-daily projection"].str.contains("fed")]   # the four fed once-daily reconstructions (Section A3f)
equivalent_bid = fed_rows["equivalent BID dose by exposure (mg)"]               # twice-daily dose giving the same exposure (mg), one per reconstruction
qd_fed_level = fed_rows["average level (ng/mL)"]                                # once-daily average level with food (ng/mL)
qd_hours = fed_rows["hours above IC80"]                                         # hours a day above IC80, averaged over the 200 virtual patients
share_of_max = inhibition_table.set_index("regimen")["the same as a share of the maximum (%)"]   # day-average inhibition, as a share of the maximum (Section A3g)
absolute_inhibition = inhibition_table.set_index("regimen")["day average, all patients (%)"]   # the same on the absolute scale (maximum about 89%)
arm_level = {arm: bid_day[arm].mean() for arm in ARMS}                          # measured day-15 average level of each twice-daily arm (ng/mL, Section A1)
qd_fasted_level = qd_exposure_table.query("`400 mg QD` == 'fasted'")["average (ng/mL)"]   # once-daily average level without food (ng/mL)

print("Once daily with food is equivalent to", text_span(equivalent_bid), "mg twice daily (by exposure)")   # show the result as a sentence
print("Once daily with food, average level against IC80:", text_span(qd_fed_level / IC80, 2), "x IC80;",   # show the result as a sentence
      text_span(qd_hours, 1), "hours a day above it")
print("100 mg twice daily against IC80:", f"{arm_level[100] / IC80:.2f}", "x IC80 (below the line)")   # show the result as a sentence
print("Once daily fasted against IC80:", text_span(qd_fasted_level / IC80, 2), "x IC80")   # show the result as a sentence

# ---- Relay's stated mutant PI3K-alpha inhibition per regimen (ISSVA call; once daily: 'right on top of the 80% line') ----
RELAY_INHIBITION = {"100 mg BID fed": 60, "300 mg BID fed": 80, "400 mg BID fed, full dose": 90, "400 mg QD fed": 80}   # (%); 300 mg was "above 80%"
for regimen, stated in RELAY_INHIBITION.items():                                # print the two side by side
    print(f"{regimen}: Relay {stated}%, model {share_of_max[regimen]:.0f}% of the maximum ({absolute_inhibition[regimen]:.0f}% absolute)")   # show the result as a sentence

# %% [markdown]
# **Relay says zovegalisib works whatever the lesion size.** On the ISSVA call, management said several cuts of
# starting volume against response showed no significant difference between large and small lesions. Every response
# model in this notebook has lesion size as a second input (Section A4b), because small lesions shrank more in the 20
# scanned patients. Two questions follow: how strong is the size effect in the model, and does the once-daily
# forecast depend on it?
#
# **How the size effect is read.** In a yes/no model, each input multiplies the *odds* of response (odds = chance of
# response / chance of no response). Toy example: a chance of 60% is odds of 60/40 = 1.5. If a lesion twice as large
# multiplies the odds by 0.65, the odds become 1.5 x 0.65 = 0.98, a chance of 0.98 / 1.98 = 49%. A multiplier of 1
# means size makes no difference.
#
# The code refits each of the eight PK/PD yes/no models without lesion size (same grid, same mild prior) and
# forecasts once-daily dosing with food both ways.

# %%
# ---- Toy example in code: what an odds multiplier does --------------------------------------------------------------
toy_chance = 0.60                                                               # a 60% chance of response
toy_odds = toy_chance / (1 - toy_chance)                                        # as odds: 1.5
toy_new_odds = toy_odds * 0.65                                                  # a lesion twice as large, if the multiplier is 0.65
print(f"Toy: 60% chance = odds {toy_odds:.2f}; x 0.65 = odds {toy_new_odds:.2f} = chance {toy_new_odds / (1 + toy_new_odds) * 100:.0f}%")   # show the toy's result

# ---- The size effect in each PK/PD yes/no model, and the once-daily forecast with and without it -------------------
qd_key = (MAIN_RECON, "fed")                                                    # once daily with food, main reconstruction
grid_two = np.array(list(itertools.product(grid_values, repeat=2)))             # candidate (intercept, slope) pairs for a one-input model
size_rows = []                                                                  # one row per PK/PD model
for twin_model in yes_no_pkpd:                                                  # the eight yes/no PK/PD models of Section A4d
    inputs = twin_model["twin"]["raw"]                                          # unscaled inputs of the 20 patients: [exposure driver, log10 lesion volume]
    qd_inputs = twin_model["twin"]["raw_qd"][qd_key]                            # the same for 400 mg once daily with food (20 virtual patients)
    centre, spread = inputs.mean(axis=0), inputs.std(axis=0)                    # the scaling used when the model was fitted
    # (1) With lesion size, as fitted in Section A4d
    X_qd = np.column_stack([np.ones(len(qd_inputs)), (qd_inputs - centre) / spread])   # a 1, then the scaled once-daily inputs
    chance_with = twin_model["weight"] @ (1 / (1 + np.exp(-(twin_model["grid"] @ X_qd.T))))   # weighted chance for each virtual patient
    size_per_doubling = twin_model["grid"][:, 2] * np.log10(2) / spread[1]      # each candidate's size slope, per doubling of lesion volume (log odds)
    multiplier = np.exp(twin_model["weight"] @ size_per_doubling)               # weighted average, turned into an odds multiplier
    smaller_better = twin_model["weight"][size_per_doubling < 0].sum()          # weight on "smaller lesions respond more"
    # (2) Without lesion size: the exposure driver alone, refitted on the same 20 patients
    driver = inputs[:, :1]                                                      # exposure driver only (one column)
    X_driver = np.column_stack([np.ones(N_KNOWN), (driver - driver.mean()) / driver.std()])   # a 1, then the scaled driver
    weight_driver = fit_yes_no(X_driver, responded, grid_two)                   # weigh every (intercept, slope) pair
    X_driver_qd = np.column_stack([np.ones(len(qd_inputs)), (qd_inputs[:, :1] - driver.mean()) / driver.std()])   # once-daily driver, same scaling
    chance_without = weight_driver @ (1 / (1 + np.exp(-(grid_two @ X_driver_qd.T))))   # weighted chance for each virtual patient
    size_rows.append({"PK/PD model": twin_model["twin"]["name"].replace(" + lesion size", ""),   # add this row to the list
                      "odds x for a lesion twice as large": multiplier,
                      "chance smaller lesions respond more (%)": smaller_better * 100,
                      "QD fed, with lesion size (%)": chance_with.mean() * 100,
                      "QD fed, without lesion size (%)": chance_without.mean() * 100})
size_effect_table = pd.DataFrame(size_rows)                                     # collect into a table
size_effect_table["difference (points)"] = size_effect_table["QD fed, without lesion size (%)"] - size_effect_table["QD fed, with lesion size (%)"]   # how far the forecast moves without the size term
display(size_effect_table.round(2))                                             # show it
size_shift = size_effect_table["difference (points)"].mean()                    # average change in the once-daily forecast (points)
print(f"Dropping lesion size moves the once-daily forecast by {size_shift:+.1f} points on average")   # show the result as a sentence

# %% [markdown]
# **Reading the table.** In the model, a lesion twice as large has its odds of response multiplied by about 0.65,
# and nine times in ten the data lean towards small lesions responding more. That is a tendency in 20 patients,
# not a firm finding, so it fits Relay's statement that there is **no significant** difference. More important: the
# once-daily forecast barely moves when size is dropped (under one point), because the once-daily patients are
# given the same lesion sizes as the 20 scanned patients. **No change to the model is needed.** Size matters only
# for comparisons across trials with different lesions (Section A7c).
#
# **Plot A12.1** sets Relay's inhibition numbers beside the model's.

# %%
# ---- PLOT A12.1: Relay's stated inhibition against the model's, per regimen --------------------------------------------
plot_legend = ("for each regimen, the pathway inhibition over the day: the number Relay quotes (gold), and the "
               "model's day-average inhibition as a share of the maximum (plum) and on the absolute scale (grey). "
               "The dashed line is 80%.")   # the legend, printed under the chart
# Chart type: a dot plot (few categories, values to compare). Alternatives: grouped bars; a table.
regimens = list(RELAY_INHIBITION.keys())                                        # the four regimens, in dose order
positions = np.arange(len(regimens))                                            # one slot per regimen
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
ax.scatter(positions, [share_of_max[r] for r in regimens], s=MARKER_SIZE ** 2 * 1.5, color=PLUM, edgecolor=MARKER_EDGE,
           linewidth=MARKER_EDGE_WIDTH, zorder=3, label="Model: share of the maximum")   # model, share of the maximum
ax.scatter(positions, [absolute_inhibition[r] for r in regimens], s=MARKER_SIZE ** 2 * 1.5, color=GREY, edgecolor=MARKER_EDGE,
           linewidth=MARKER_EDGE_WIDTH, zorder=3, label="Model: absolute (maximum about 89%)")   # model, absolute scale
ax.scatter(positions, [RELAY_INHIBITION[r] for r in regimens], s=MARKER_SIZE ** 2 * 1.5, color=GOLD, marker="D",
           edgecolor=MARKER_EDGE, linewidth=MARKER_EDGE_WIDTH, zorder=4, label="Relay's statement")   # Relay
ax.axhline(80, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)  # the 80% line
ax.text(len(regimens) - 0.55, 80.6, "80%", color=INK_SOFT, fontsize=NOTE_SIZE)  # name it
ax.set_xticks(positions)                                                        # one tick per regimen
ax.set_xticklabels([r.replace(", full dose", "\n(full dose)").replace(" fed", "\nwith food") for r in regimens])   # readable names
ax.set_xlim(-0.5, len(regimens) - 0.3)                                          # room for the "80%" label
ax.set_ylim(50, 100)                                                            # the range that matters
ax.set_ylabel("Mutant PI3K-alpha inhibition over the day (%)")                  # y-axis title
ax.set_title("Relay's inhibition numbers sit on the model's, except at 100 mg BID")   # chart title
ax.legend(loc="lower right")                                                    # which marker is which
plot_source = ("Relay's statements in 14 investor-conference transcripts (Nov 2025 to Nov 2026); this appendix's "
               'model')   # where the data come from, printed under the chart
show_plot("A12.1", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# Relay's 300 mg and 400 mg twice-daily numbers and its once-daily "on the 80% line" match the model's day-average
# inhibition expressed as a share of the maximum. At 100 mg twice daily Relay quotes about 60%, the model about 70%:
# Relay may be quoting the trough for that dose, or using a slightly different potency. Either way, 100 mg twice
# daily is below IC80 and once daily with food is just above it, which is what matters for the forecast.

# %%
# ---- PLOT A12.2: the once-daily forecast with and without lesion size, per PK/PD model --------------------------------
plot_legend = ("one row per PK/PD yes/no model (eight in all): the once-daily (with food) week-12 response chance as "
               "fitted, with lesion size (plum), and refitted without lesion size (gold), joined by a line. The two "
               "dots nearly touch: the forecast does not depend on the size term.")   # the legend, printed under the chart
# Chart type: a dumbbell-style dot plot. Alternatives: a table (above); bars side by side.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
rows_y = np.arange(len(size_effect_table))[::-1]                                # first model at the top
ax.hlines(rows_y, size_effect_table["QD fed, with lesion size (%)"], size_effect_table["QD fed, without lesion size (%)"],
          color=GRID_COLOR, linewidth=LINE_WIDTH * 2, zorder=1)                 # a bar joining each pair
ax.scatter(size_effect_table["QD fed, with lesion size (%)"], rows_y, s=MARKER_SIZE ** 2 * 1.5, color=PLUM,
           edgecolor=MARKER_EDGE, linewidth=MARKER_EDGE_WIDTH, zorder=3, label="With lesion size (as fitted)")   # as fitted
ax.scatter(size_effect_table["QD fed, without lesion size (%)"], rows_y, s=MARKER_SIZE ** 2 * 1.5, color=GOLD,
           edgecolor=MARKER_EDGE, linewidth=MARKER_EDGE_WIDTH, zorder=3, label="Without lesion size")   # refitted
ax.set_yticks(rows_y)                                                           # one row per model
ax.set_yticklabels(size_effect_table["PK/PD model"])                            # model names
ax.set_xlim(50, 70)                                                             # the range that matters
ax.set_xlabel("400 mg once daily with food: chance of response at week 12 (%)")   # x-axis title
ax.set_title("Without lesion size, the QD forecast moves under a point")      # chart title
ax.legend(loc="lower left")                                                    # which marker is which
plot_source = ("Relay's statements in 14 investor-conference transcripts (Nov 2025 to Nov 2026); this appendix's "
               'model')   # where the data come from, printed under the chart
show_plot("A12.2", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **The full comparison.** Each row: what Relay or the notes say, the source, what the model has, and whether
# anything needs to change.

# %%
# ---- 12a. The alignment table --------------------------------------------------------------------------------------
confirmed_part1 = working["confirmed"].sum(axis=1)                              # confirmed responders among the 32, each simulated world (Section A6d)
qd_of_10 = qd_counts[(10, "fed")]                                               # once-daily responders if 10 are evaluable, each draw (Section A4i)
alignment = pd.DataFrame([
    ["Once-daily PK", "400 mg once daily gives the same PK as 200 mg twice daily", "Goldman, Jun 2026; ISSVA call",
     f"Equivalent twice-daily dose by exposure: {text_span(equivalent_bid)} mg", "Agrees", "None"],
    ["Food effect", "600 mg fasted translates to 400 mg fed (breast-cancer PK)", "Barclays, Mar 2026",
     f"FOOD_EFFECT = {FOOD_EFFECT} (600 / 400 = 1.5)", "Agrees", "None"],
    ["Once daily against IC80", "400 mg once daily lies right on top of the 80% inhibition line", "ISSVA call",
     f"Average {text_span(qd_fed_level / IC80, 2)} x IC80; {text_span(qd_hours, 1)} h a day above it", "Agrees (just above)", "None"],
    ["Inhibition per dose", "About 60% at 100 mg, over 80% at 300 mg, about 90% at 400 mg BID", "ISSVA call",
     f"{share_of_max['100 mg BID fed']:.0f}%, {share_of_max['300 mg BID fed']:.0f}%, {share_of_max['400 mg BID fed, full dose']:.0f}% (share of the maximum)",
     "Agrees at 300 and 400; model higher at 100", "None (Plot A12.1)"],
    ["100 mg BID and IC80", "100 mg BID is above IC50 but below IC80", "broker note, 19 May 2026",
     f"Average {arm_level[100] / IC80:.2f} x IC80", "Agrees", "Do not carry over the '100 mg BID above IC80' remark of the 27 Apr and 27 Oct notes: it is about the breast-cancer triplet with atirmociclib"],
    ["400 mg BID dose intensity", "Dose interruptions cut intensity; some missed a response at the first scan", "ISSVA call",
     f"Share of dose taken: {DOSE_TAKEN[400]:.0%} (reported median)", "Agrees", "None"],
    ["100 mg BID response", "43% (3 of 7) counting a responder after the data cut; 65% overall", "ISSVA call; broker note, 19 May 2026",
     "Week-12 input: 2 of 7 (12 of 20 overall); later conversions come from Section A6", "Agrees (different time points)", "None"],
    ["Lesion size", "No significant difference in response between large and small lesions", "ISSVA call",
     f"Odds x {size_effect_table['odds x for a lesion twice as large'].mean():.2f} per doubling; once-daily forecast moves {size_shift:+.1f} points without it",
     "Agrees (tendency, not significant)", "None (Plot A12.2)"],
    ["Pre-diabetes", "8 of 32 pre-diabetic, 6 of them at 300 mg BID", "broker note, 19 May 2026; ISSVA call",
     f"PREDIABETIC = {PREDIABETIC}", "Agrees", "The '5 of 11' in the Jefferies Nov 2026 Q&A is a slip. 300 mg BID high blood sugar is probably inflated, so the once-daily estimate is cautious"],
    ["Once-daily patients at ASH", "Majority of expansion on 400 mg QD; most with one scan; about 10 with a scan", "investor conf., Nov 2026; broker note, 27 Oct 2026",
     f"10 evaluable: {qd_of_10.mean():.1f} responders ({np.percentile(qd_of_10, 10):.0f} to {np.percentile(qd_of_10, 90):.0f})", "Agrees", "None"],
    ["Part 1 bar", "'Anything in and around 60%'; a broker expects no drop below 55% of 32 confirmed", "broker note, 27 Oct 2026",
     f"Confirmed {confirmed_part1.mean():.1f} of 32 ({confirmed_part1.mean() / 32:.0%}); chance of 18 or more: {np.mean(confirmed_part1 >= 18):.0%}", "Agrees", "None"],
    ["Alpelisib benchmark", "Alpelisib responds in the 'high 20s' (20 to 30%)", "investor conf., Nov 2026; Wells Fargo, 2026",
     "Label count used in Section A7: 10 of 37 (27%)", "Agrees", "None"],
    ["Alpelisib dose in practice", "50 and 125 mg tablets are about 90% of Vijoice prescriptions (IQVIA, Jan 2026)", "broker note, 12 Mar 2026",
     "Section A7 compares with alpelisib at label doses", "Gap", "Added: 12b and 12c"],
    ["Alpelisib time on drug", "Novartis: median 42 months on drug; IQVIA: flat prescriptions imply many stop; Relay: patients cycle on and off",
     "broker initiation, 3 Sep 2025; broker note, 12 Mar 2026; investor conf., Nov 2026", "Not modelled before. In EPIK-P1, 5 of 57 stopped over a mean 22 months on drug (FDA review)",
     "Gap", "Added: 12d to 12f"],
], columns=["topic", "Relay or the notes say", "source", "model", "verdict", "action"])   # one row per statement by Relay: what it says, the model's view, the source
display(alignment)                                                              # show it

# %% [markdown]
# ### A12b. Which alpelisib doses do patients actually take?
#
# Vijoice (alpelisib for PROS) comes as 50, 125 and 250 mg tablets. Under the label, children start on 50 mg and
# adults take 250 mg. The 125 mg tablet was added so that doses can move: in EPIK-P1, 10 of 28 children aged 6 or
# more had their dose raised, and 4 of 18 adults had theirs lowered (FDA review). So a 125 mg prescription can be a
# child stepped up or an adult stepped down, but **a 250 mg prescription can only be an adult on the full label dose**.
#
# **The data.** A broker note of 12 March 2026 (pages 6 and 7 of that note) charts IQVIA prescription counts
# for Vijoice by month, April 2022 to January 2026: all fills, the share that were new to the brand, and the share of
# each tablet strength. The numbers below were read off those charts by measuring bar heights in the image (the
# monthly totals are printed on the chart; the shares were measured to about half a percentage point).

# %%
# ---- The Vijoice prescription data, typed in (read off the 12 Mar 2026 note's IQVIA charts) -------------------------
# month: calendar month; fills: all prescriptions that month (TRx); new_to_brand_pct: share of fills for patients new
# to Vijoice (NBRx); dose50/125/250_pct: share of fills for each tablet strength
vijoice_text = """month,fills,new_to_brand_pct,dose50_pct,dose125_pct,dose250_pct
2022-04,5,100.0,100.0,0.0,0.0
2022-05,26,94.0,96.5,0.0,3.5
2022-06,60,68.7,86.8,10.2,3.0
2022-07,85,55.5,80.2,10.7,9.1
2022-08,159,43.0,70.5,22.2,7.3
2022-09,168,39.2,75.0,16.2,8.7
2022-10,203,31.3,73.5,17.0,9.6
2022-11,245,24.5,76.5,17.4,6.2
2022-12,260,31.9,72.0,21.3,6.7
2023-01,232,32.6,69.0,24.0,7.0
2023-02,255,35.2,69.7,21.8,8.5
2023-03,317,22.5,69.1,23.6,7.3
2023-04,293,25.8,71.4,22.1,6.5
2023-05,361,31.7,74.5,19.0,6.4
2023-06,391,30.2,69.7,24.8,5.4
2023-07,369,28.7,69.5,24.0,6.5
2023-08,406,27.7,71.3,22.8,5.9
2023-09,389,29.8,68.7,23.3,8.0
2023-10,420,28.9,66.5,24.3,9.2
2023-11,394,29.8,65.7,25.5,8.8
2023-12,452,25.5,65.1,27.0,7.9
2024-01,436,28.1,64.2,27.8,8.0
2024-02,467,27.4,64.7,25.7,9.6
2024-03,496,25.5,62.2,27.8,10.1
2024-04,513,22.0,65.7,24.6,9.7
2024-05,517,24.9,61.9,26.9,11.2
2024-06,495,25.2,60.6,29.3,10.1
2024-07,550,25.2,60.1,29.0,10.9
2024-08,608,25.0,62.3,26.7,11.0
2024-09,576,27.1,56.2,31.9,11.9
2024-10,684,22.2,57.3,30.8,11.9
2024-11,579,25.6,55.6,33.3,11.0
2024-12,663,25.0,55.1,33.1,11.8
2025-01,665,28.3,51.0,34.3,14.8
2025-02,635,28.9,53.8,33.0,13.2
2025-03,666,24.9,52.8,35.0,12.1
2025-04,705,24.8,51.3,35.5,13.2
2025-05,738,24.9,52.0,36.7,11.3
2025-06,743,27.6,52.6,36.1,11.3
2025-07,794,28.8,51.9,33.3,14.8
2025-08,606,29.4,55.5,32.6,11.9
2025-09,594,52.5,54.2,34.8,11.0
2025-10,689,27.7,54.8,31.9,13.3
2025-11,679,22.1,51.9,36.4,11.8
2025-12,774,22.7,51.2,36.0,12.8
2026-01,659,20.0,52.1,37.8,10.1
"""
vijoice = pd.read_csv(io.StringIO(vijoice_text), parse_dates=["month"])           # one row per month
vijoice["new_to_brand"] = vijoice["fills"] * vijoice["new_to_brand_pct"] / 100    # new-to-brand fills per month
assert len(vijoice) == 46 and vijoice["month"].iloc[-1] == pd.Timestamp("2026-01-01")   # April 2022 to January 2026
assert np.allclose(vijoice[["dose50_pct", "dose125_pct", "dose250_pct"]].sum(axis=1), 100, atol=0.2)   # the three strengths add up to 100%
recent = vijoice.tail(RECENT_MONTHS)                                              # the last 12 months (February 2025 to January 2026)
share_250 = recent["dose250_pct"].mean() / 100                                    # share of fills that are 250 mg, recently
share_50 = recent["dose50_pct"].mean() / 100                                      # the same for 50 mg
share_125 = recent["dose125_pct"].mean() / 100                                    # and 125 mg
print(f"Last {RECENT_MONTHS} months: 50 mg {share_50:.0%}, 125 mg {share_125:.0%}, 250 mg {share_250:.0%} of fills")   # show the result as a sentence
print(f"250 mg share in the first year (Jun 2022 to May 2023): {vijoice.iloc[2:14]['dose250_pct'].mean():.0f}%")   # show the result as a sentence
display(vijoice.tail(6))                                                          # the most recent rows

# %%
# ---- PLOT A12.3: share of Vijoice fills by tablet strength, month by month -------------------------------------------
plot_legend = ("each month's Vijoice prescriptions (IQVIA fills), April 2022 to January 2026, split by tablet "
               "strength: 50 mg (light, children's starting dose), 125 mg, and 250 mg (dark, adults on the full "
               "dose). The 250 mg slice has stayed between about 5% and 15% since launch; the shift over time is "
               "from 50 mg to 125 mg.")   # the legend, printed under the chart
# Chart type: stacked area (parts of a whole over time). Alternatives: three separate lines; stacked monthly bars.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
ax.stackplot(vijoice["month"], vijoice["dose50_pct"], vijoice["dose125_pct"], vijoice["dose250_pct"],
             colors=[COLOR_VIJOICE_DOSE[50], COLOR_VIJOICE_DOSE[125], COLOR_VIJOICE_DOSE[250]],
             labels=["50 mg (children's starting dose)", "125 mg (children stepped up, or adults stepped down)", "250 mg (adults, full label dose)"],
             edgecolor="white", linewidth=0.5)                                  # three bands stacked to 100%
ax.set_ylim(0, 100)                                                             # shares
ax.set_xlim(vijoice["month"].iloc[0], vijoice["month"].iloc[-1])                # April 2022 to January 2026
ax.set_ylabel("Share of Vijoice fills (%)")                                     # y-axis title
ax.set_title("Only about one Vijoice fill in eight is the 250 mg adult dose")    # chart title
ax.legend(loc="lower left", fontsize=NOTE_SIZE)                                 # which band is which
plot_source = ('Broker note, 12 Mar 2026, p. 7 (IQVIA Vijoice prescriptions by strength); FDA review of Vijoice (NDA '
               '215039), p. 52')   # where the data come from, printed under the chart
show_plot("A12.3", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **One correction to the note's reading.** The note describes a rising trend in 50 and 125 mg use. In the data the
# two low strengths together have been about 90% from the start; what changed is the mix between them. Avoidance of
# 250 mg is not new: it was there from launch.
#
# **What share of adults take the full dose?** IQVIA does not split prescriptions by age, so an assumption is
# needed. **Toy example:** out of 100 fills, suppose 33 are for adults. Twelve are 250 mg, and only adults take 250 mg.
# Then 12 / 33 = 36% of adults are on the full dose; the other 64% take 125 mg or 50 mg. If adults were half
# of the fills, the share on the full dose would be 12 / 50 = 24%. The fewer the adults, the larger the share of them
# on 250 mg, so the answer depends on the adult share. EPIK-P1 had 18 adults among 57 patients (32%), and the median
# patient at US vascular-anomaly centres is 10 to 11 years old (KOL, broker note 22 Mar 2026), so a third is the base guess.

# %%
# ---- Toy example in code: share of adults on the full dose -----------------------------------------------------------
toy_adult_fills, toy_250_fills = 33, 12                                         # of 100 fills
print(f"Toy: {toy_250_fills} of {toy_adult_fills} adult fills at 250 mg = {toy_250_fills / toy_adult_fills:.0%} of adults on the full dose")   # show the toy's result

# ---- The same with the real 250 mg share, for each guess of the adult share ----------------------------------------
full_dose_share = {}                                                            # adult share of fills -> share of adults on 250 mg
for adult_share in ADULT_SHARE_TESTS:                                           # each guess
    full_dose_share[adult_share] = min(1.0, share_250 / adult_share)            # cannot exceed 100%
    print(f"Adults {adult_share:.0%} of fills -> {full_dose_share[adult_share]:.0%} of adults on 250 mg, "   # show the result as a sentence
          f"{1 - full_dose_share[adult_share]:.0%} on a lower dose")
adults_full = full_dose_share[ADULT_SHARE]                                      # the base case, used below
EPIK_P1_ADULTS_REDUCED = (4, 18)                                                # adults with at least one dose reduction in EPIK-P1 (FDA review)
trial_full = 1 - EPIK_P1_ADULTS_REDUCED[0] / EPIK_P1_ADULTS_REDUCED[1]          # share of trial adults never reduced
print(f"EPIK-P1 (compassionate use): {trial_full:.0%} of adults never had a dose reduction")   # show the result as a sentence

# %%
# ---- PLOT A12.4: share of adults on the full 250 mg dose, by the assumed adult share of fills ---------------------------
plot_legend = ("the share of adults on the full 250 mg dose (vertical axis) for each assumed share of Vijoice fills "
               "written for adults (horizontal axis): the 250 mg share of fills divided by the adult share. The dots "
               "are the three guesses; the dashed line is EPIK-P1, where 78% of adults never had a dose reduction. "
               "In practice the share is two to four times lower.")   # the legend, printed under the chart
# Chart type: a line over the unknown input (a sensitivity curve). Alternatives: a small table of the three guesses.
adult_axis = np.linspace(0.15, 0.6, 100)                                        # possible adult shares of fills
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
ax.plot(adult_axis * 100, np.minimum(1, share_250 / adult_axis) * 100, color=COLOR_ALPELISIB, linewidth=LINE_WIDTH,
        label="Real world (IQVIA, last 12 months)")                             # the curve
ax.scatter([s * 100 for s in ADULT_SHARE_TESTS], [full_dose_share[s] * 100 for s in ADULT_SHARE_TESTS], s=MARKER_SIZE ** 2 * 1.5,
           color=COLOR_ALPELISIB, edgecolor=MARKER_EDGE, linewidth=MARKER_EDGE_WIDTH, zorder=3)   # the three guesses
for s in ADULT_SHARE_TESTS:                                                     # label each guess
    ax.text(s * 100 + 1, full_dose_share[s] * 100 + 2, f"{full_dose_share[s]:.0%}", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.axhline(trial_full * 100, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the trial
ax.text(16, trial_full * 100 + 2, f"EPIK-P1: {trial_full:.0%} of adults never reduced", color=INK_SOFT, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xlim(15, 60)                                                             # the plausible range
ax.set_ylim(0, 100)                                                             # shares
ax.set_xlabel("Assumed share of Vijoice fills that are for adults (%)")         # x-axis title
ax.set_ylabel("Adults on the full 250 mg dose (%)")                             # y-axis title
ax.set_title("In practice most adults on alpelisib take a reduced dose")        # chart title
ax.legend(loc="upper right")                                                    # which line is which
plot_source = ('Broker note, 12 Mar 2026, p. 7 (IQVIA Vijoice prescriptions by strength); FDA review of Vijoice (NDA '
               '215039), p. 52')   # where the data come from, printed under the chart
show_plot("A12.4", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading it.** With adults at a third of fills, about a third of adults take 250 mg and two thirds a lower dose;
# in the trial it was the other way round (78% never reduced). This matches the KOL commentary: patients do not
# tolerate 250 mg, many adults reduce, and real-world side effects are worse than the trials reported (broker notes,
# 22 March and 25 May 2026).
#
# ### A12c. What response should alpelisib give at those doses?
#
# Alpelisib has response data at both adult doses:
#
# | Group | Dose | Scan | Response | Source |
# |---|---|---|---|---|
# | Adults, EPIK-P1 | 250 mg | week 24 | 5 of 9 scanned (unconfirmed); 3 of 11 confirmed | FDA review (Section A7) |
# | Adults, EPIK-P2 | 125 mg | week 16 | 11% of 54 | Canaud et al., Blood 2024, via broker note 12 Mar 2026 |
# | Adults, EPIK-P2 | 125 mg | week 48 | 17% of 56 | Canaud et al., ASPHO 2025, via the same note |
#
# One flag on the source: the note's exhibit (page 15) gives 17% for adults and 23% for children at week 48, but its
# text on page 16 says 23% for adults. The exhibit is used here. (Added in version 20: the results Novartis posted on
# ClinicalTrials.gov, NCT04589650, confirm the exhibit, with adults at 9 of 54 and children at 13 of 56 confirmed by week
# 48. This appendix keeps the 17% of 56 it used when the forecast was frozen; the difference is under one responder.
# Section 6d uses the posted counts.)
#
# **Blending two uncertain rates.** Toy example: if a third of adults take 250 mg (response 56%) and two thirds take
# 125 mg (17%), the expected response is 1/3 x 56% + 2/3 x 17% = 30%. To carry the uncertainty, each rate is drawn
# from its beta curve (as in Section A7b) and the blend is worked out draw by draw. The blend uses the **unconfirmed
# week-24** count for 250 mg and the **week-48** count for 125 mg: both are generous to alpelisib against
# zovegalisib's week-12 count.

# %% [markdown]
# **How the ranges here are made.** Each
# published count gets a beta curve of plausible rates (every rate equally likely, updated with the count), drawn as many
# times as the once-daily forecast has draws. The real-world blend of doses is worked out draw by draw, so its 80% range
# is the middle 80% of the blended draws.

# %%
# ---- Toy example in code: a blended response rate ------------------------------------------------------------------
toy_blend = (1 / 3) * 0.56 + (2 / 3) * 0.17                                     # share on each dose x its response rate, added up
print(f"Toy: blended response {toy_blend:.0%}")                                # show the toy's result

# ---- Alpelisib response by dose, and the real-world adult blend ---------------------------------------------------------
rng_relay = np.random.default_rng(2613)                                         # random stream for this section
N_BLEND = len(p_fed)                                                            # as many draws as the once-daily forecast (Section A4i)
EPIK_P2 = {"Alpelisib 125 mg, week 16 (EPIK-P2)": (0.11, 54),         # (response rate, patients), broker note 12 Mar 2026, page 15
           "Alpelisib 125 mg, week 48 (EPIK-P2)": (0.17, 56)}
draws = {}                                                                      # label -> plausible true rates
for label, (rate, n) in EPIK_P2.items():                                        # beta curve from a published rate (responders = rate x patients)
    draws[label] = rng_relay.beta(1 + rate * n, 1 + (1 - rate) * n, N_BLEND)   # plausible rates from this count (beta curve)
adult_250 = (int(alp.loc["Adults", "responders"]), int(alp.loc["Adults", "n_week24"]))   # 5 of 9 scanned at week 24 (unconfirmed)
draws["Alpelisib 250 mg, week 24, confirmed (P1)"] = rng_relay.beta(1 + ALPELISIB_CONFIRMED["Adults"][0],
                                                                               1 + ALPELISIB_CONFIRMED["Adults"][1] - ALPELISIB_CONFIRMED["Adults"][0], N_BLEND)   # alpelisib adults, confirmed
draws["Alpelisib 250 mg, week 24, unconfirmed (P1)"] = rng_relay.beta(1 + adult_250[0], 1 + adult_250[1] - adult_250[0], N_BLEND)   # alpelisib adults, unconfirmed
draws["Alpelisib, real-world dose mix"] = (adults_full * draws["Alpelisib 250 mg, week 24, unconfirmed (P1)"]
                                                          + (1 - adults_full) * draws["Alpelisib 125 mg, week 48 (EPIK-P2)"])   # the blend
draws["Zovegalisib, week 12, observed (all doses)"] = rng_relay.beta(1 + ZOVEGA_BY_AGE["Adults"][0],
                                                                           1 + ZOVEGA_BY_AGE["Adults"][1] - ZOVEGA_BY_AGE["Adults"][0], N_BLEND)   # zovegalisib adults, as observed
draws["Zovegalisib 400 mg QD fed, week 12 (forecast, 12+)"] = p_fed            # the frozen once-daily forecast (Section A4i)
rows = []                                                                       # one row per group
for label, values in draws.items():                                             # summarise each
    rows.append({"group": label, "average (%)": values.mean() * 100, "80% range": text_span(np.percentile(values, [10, 90]) * 100)})   # add this row to the list
real_world_table = pd.DataFrame(rows)                                           # collect into a table
display(real_world_table.round(1))                                              # show it
blend = draws["Alpelisib, real-world dose mix"]                 # short name
qd_beats_blend = np.mean(p_fed > blend)                                         # chance the once-daily rate is higher
print(f"Chance zovegalisib 400 mg QD (week 12) beats alpelisib as used in adults (weeks 24-48): {qd_beats_blend:.0%}")   # show the result as a sentence
for adult_share in ADULT_SHARE_TESTS:                                           # the blend under the other adult-share guesses
    other = full_dose_share[adult_share] * draws["Alpelisib 250 mg, week 24, unconfirmed (P1)"] + \
            (1 - full_dose_share[adult_share]) * draws["Alpelisib 125 mg, week 48 (EPIK-P2)"]   # the real-world mix of the two doses
    print(f"  adults {adult_share:.0%} of fills: blend {other.mean():.0%}; chance QD beats it {np.mean(p_fed > other):.0%}")   # show the result as a sentence

# %%
# ---- PLOT A12.5: response rates by drug, dose and scan, with the real-world alpelisib blend ------------------------------
plot_legend = ('each bar is an average response rate in adults (the once-daily forecast: ages 12 and over), the '
               'whisker its 80% range. Gold: alpelisib; plum: zovegalisib. The darker gold bar is alpelisib as '
               'actually dosed in adults (a third on 250 mg, the rest on 125 mg).')   # the legend, printed under the chart
# Chart type: horizontal bars with ranges (long labels read best sideways). Alternatives: dots with ranges.
order = list(draws.keys())                                                      # rows in the order built above
bar_y = np.arange(len(order))[::-1]                                             # first row at the top
bar_colors = [COLOR_ZOVEGA if label.startswith("Zovegalisib") else COLOR_ALPELISIB for label in order]   # one colour per drug
bar_colors[order.index("Alpelisib, real-world dose mix")] = COLOR_VIJOICE_DOSE[250]   # pick out the blend
averages = [draws[label].mean() * 100 for label in order]                       # bar lengths
lows = [np.percentile(draws[label], 10) * 100 for label in order]               # 10th percentiles
highs = [np.percentile(draws[label], 90) * 100 for label in order]              # 90th percentiles
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 1.15))                  # one chart, a little taller for seven rows
ax.barh(bar_y, averages, height=BAR_SIZE, color=bar_colors)                     # the bars
ax.hlines(bar_y, lows, highs, color=INK, linewidth=THIN_LINE)                   # the 80% ranges
for y, value in zip(bar_y, averages):                                           # print each average beyond its range
    ax.text(highs[list(bar_y).index(y)] + 1.5, y, f"{value:.0f}%", va="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_yticks(bar_y)                                                            # one row per group
ax.set_yticklabels(order, fontsize=NOTE_SIZE)                                   # group names
ax.set_xlim(0, 100)                                                             # percentages
ax.set_xlabel("Volumetric response rate (%), bar = average, line = 80% range")  # x-axis title
ax.set_title("Adults: about 3 in 10 respond to alpelisib as dosed")  # chart title
ax.grid(axis="y", visible=False)                                                # no horizontal gridlines behind bars
plot_source = ('Canaud et al., Genet Med 2023 (EPIK-P1); FDA review of Vijoice (NDA 215039), Table 7; Singh et al., '
               'Clin Cancer Res 2024 (FDA approval summary); EPIK-P2 results on ClinicalTrials.gov (NCT04589650); '
               'Broker note, 12 Mar 2026, p. 7 (IQVIA Vijoice prescriptions by strength)')   # where the data come from, printed under the chart
show_plot("A12.5", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading it.** At the doses adults actually take, alpelisib's expected response is about three in ten, even counting
# generously (unconfirmed at week 24 on 250 mg, week 48 on 125 mg). Zovegalisib's once-daily forecast is about 64% at
# week 12. The gap is wider than against the label dose (Section A7), because most adults are not on the label dose.
# Children are left out: they take 50 mg on the label as well, so for them label and practice are the same (Section A7).

# %% [markdown]
# ### A12d. How long do patients stay on alpelisib outside trials?
#
# Three sources disagree:
#
# * **Trials.** In EPIK-P1 (compassionate use), 5 of 57 patients stopped over a mean 22 months on drug (FDA review).
# * **Novartis**, as quoted in a broker's initiation report (3 Sep 2025): a median of 42 months on Vijoice.
# * **Prescriptions.** A broker note of 12 March 2026: Vijoice fills went flat from late 2024 while new patients kept
#   arriving, so patients must be stopping. Relay says patients "cycle on and off" because of side effects
#   (investor conf., Nov 2026; ISSVA call), and the KOL says patients stop because alpelisib is not tolerable, not
#   because it fails (broker note, 25 May 2026).
#
# The prescription data can put a number on it.
#
# **The bathtub rule (toy example).** Picture a bathtub: water flows in at a steady rate and each drop stays a fixed
# time before draining. Once the level is steady, *level = inflow x time each drop stays*. For a drug: if 10 patients
# start each month and each stays 4 months, then after 4 months there are always 40 on drug, and
# 40 / 10 = 4 months recovers the stay. If stays vary at random, the same holds for the **average** stay. If the tub is
# still filling (more on drug each month), the outflow is the inflow minus the rise, so
# *average stay = patients on drug / (new starts - monthly rise)*. (In queueing theory this is Little's law.) In the code,
# patients are counted in the middle of each month, so a 4-month stay covers exactly four counts.

# %%
# ---- Toy example in code: the bathtub rule -------------------------------------------------------------------------
TOY_MONTHS = 24                                                                 # months simulated
toy_starts = 10                                                                 # new patients each month
toy_fixed = [min(month + 1, 4) * toy_starts for month in range(TOY_MONTHS)]    # each stays exactly 4 months: on drug each month
toy_stays = rng_toy.exponential(4.0, size=(TOY_MONTHS, toy_starts))             # random stays, 4 months on average, for every starter
toy_random = [np.sum(toy_stays[:month + 1] > (month - np.arange(month + 1) + 0.5)[:, None]) for month in range(TOY_MONTHS)]   # still on drug at mid-month
print(f"Toy: fixed 4-month stays -> {toy_fixed[-1]} on drug; random stays averaging 4 months -> {toy_random[-1]} on drug; "   # show the toy's result
      f"on drug / starts = {toy_fixed[-1] / toy_starts:.1f} and {np.mean(toy_random[12:]) / toy_starts:.1f} months")

# %%
# ---- PLOT A12.6 (toy): patients on drug when 10 start each month -----------------------------------------------------
plot_legend = ("patients on drug each month when 10 start every month. With fixed 4-month stays (plum) "
               "the count levels off at 40 = 10 x 4; with random stays averaging 4 months (gold) it wobbles around "
               "the same level (horizontal line). The level divided by the starts per month is the average stay.")   # the legend, printed under the chart
# Chart type: lines over time. Alternatives: a bar per month.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
ax.plot(np.arange(1, TOY_MONTHS + 1), toy_fixed, color=PLUM, linewidth=LINE_WIDTH, label="Every patient stays exactly 4 months")   # draw a line or dots
ax.plot(np.arange(1, TOY_MONTHS + 1), toy_random, color=GOLD, linewidth=LINE_WIDTH, label="Stays vary, 4 months on average")   # draw a line or dots
ax.axhline(40, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)  # the steady level
ax.text(5, 41.5, "10 starts a month x 4 months = 40", color=INK_SOFT, fontsize=NOTE_SIZE, ha="left")   # a label written on the chart
ax.set_ylim(0, 60)                                                              # room above the line
ax.set_xlabel("Month")                                                          # x-axis title
ax.set_ylabel("Patients on drug")                                               # y-axis title
ax.set_title("Toy example: patients on drug = starts per month x average stay (toy)")   # chart title
ax.legend(loc="lower right")                                                    # which line is which
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A12.6", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Applying it to Vijoice.** Two things are needed:
#
# 1. **Patients on drug each month.** One Vijoice fill is a 28-day pack, so fills per month is close to patients on
#    drug that month. Check: 2025 fills x the list price should come close to a broker's estimate of about
#    $259 million of Vijoice (vascular) sales in 2025 (12 Mar 2026 note). If fills were three-month supplies, it would
#    be three times too low.
# 2. **New starts each month.** IQVIA's new-to-brand count (NBRx). It also counts a patient who restarts after a
#    break, so the stay worked out here is per **treatment episode**. That is exactly the "cycling on and off" Relay
#    describes.

# %%
# ---- Check: one fill is about one month of drug -----------------------------------------------------------------------
BROKER_SALES_2025 = 259.0                                                        # a broker's estimate of 2025 Vijoice (vascular) sales ($ million, 12 Mar 2026 note)
fills_2025 = vijoice.loc[vijoice["month"].dt.year == 2025, "fills"].sum()       # all fills in 2025
print(f"2025: {fills_2025:,} fills x ${VIJOICE_PRICE:,.0f} = ${fills_2025 * VIJOICE_PRICE / 1e6:,.0f} million "   # show the result as a sentence
      f"(a broker's estimate ${BROKER_SALES_2025:.0f} million, after discounts)")

# ---- The bathtub rule on the last 12 months ------------------------------------------------------------------------------
previous = vijoice.iloc[-2 * RECENT_MONTHS:-RECENT_MONTHS]                      # the 12 months before those
on_drug = recent["fills"].mean()                                                # patients on drug per month (fills per month)
starts = recent["new_to_brand"].mean()                                          # new starts per month
rise = (recent["fills"].mean() - previous["fills"].mean()) / RECENT_MONTHS      # monthly rise in patients on drug
average_stay = on_drug / (starts - rise)                                        # the bathtub rule (months per treatment episode)
starts_median = recent["fills"].mean() * recent["new_to_brand_pct"].median() / 100   # the same without the September 2025 spike (52% new)
stay_median_share = on_drug / (starts_median - rise)                            # average stay with the typical new-to-brand share
print(f"Last {RECENT_MONTHS} months: {on_drug:.0f} on drug a month, {starts:.0f} new starts a month, rising {rise:.1f} a month")   # show the result as a sentence
print(f"Average stay per treatment episode: {average_stay:.1f} months ({stay_median_share:.1f} with the median new-to-brand share)")   # show the result as a sentence
print(f"If stays are random with a steady stopping rate, half have stopped by {average_stay * np.log(2):.1f} months")   # show the result as a sentence

# ---- A second check that does not use the new-to-brand count: Relay's about 5,000 treated (Jefferies, Jun 2026) ----------
RELAY_TREATED = 5000                                                            # patients treated with alpelisib since approval (Relay's estimate)
print(f"About {on_drug:.0f} on drug against ~{RELAY_TREATED:,} ever treated: {on_drug / RELAY_TREATED:.0%} of those who started are on it now")   # show the result as a sentence
print(f"New-to-brand fills added up, Apr 2022 to Jan 2026: {vijoice['new_to_brand'].sum():,.0f} (more than 5,000 if many are restarts)")   # show the result as a sentence

# ---- The same rule month by month, over a rolling 12-month window ------------------------------------------------
rolling_rows = []                                                               # one row per window end
for end in range(2 * RECENT_MONTHS, len(vijoice) + 1):                          # windows that have 12 months before them
    window, before = vijoice.iloc[end - RECENT_MONTHS:end], vijoice.iloc[end - 2 * RECENT_MONTHS:end - RECENT_MONTHS]   # the latest 12 months and the 12 before
    window_rise = (window["fills"].mean() - before["fills"].mean()) / RECENT_MONTHS   # monthly rise
    rolling_rows.append({"window ends": window["month"].iloc[-1],              # add this row to the list
                         "average stay (months)": window["fills"].mean() / (window["new_to_brand"].mean() - window_rise)})
rolling_stay = pd.DataFrame(rolling_rows)                                       # collect into a table
display(rolling_stay.tail(4).round({"average stay (months)": 1}))                                          # the latest windows

# %%
# ---- PLOT A12.7: Vijoice fills per month, new-to-brand and refills ------------------------------------------------------
plot_legend = ("monthly Vijoice fills (IQVIA), split into patients new to the brand (dark) and refills (light). "
               "Fills level off at about 700 a month from late 2024 while about 190 new patients still arrive each "
               "month: patients stop about as fast as they start.")   # the legend, printed under the chart
# Chart type: stacked monthly bars. Alternatives: two lines; the share of new patients alone.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
bar_width = 25                                                                  # days: a little under a month, so bars do not touch
ax.bar(vijoice["month"], vijoice["new_to_brand"], width=bar_width, color=COLOR_NEW_START, label="New to brand (NBRx)")   # new starts
ax.bar(vijoice["month"], vijoice["fills"] - vijoice["new_to_brand"], width=bar_width, bottom=vijoice["new_to_brand"],
       color=COLOR_REFILL, label="Refills")                                     # refills on top
ax.set_ylabel("Vijoice fills per month (IQVIA TRx)")                            # y-axis title
ax.set_title("Vijoice fills flattened while new patients kept arriving")       # chart title
ax.legend(loc="upper left")                                                     # which colour is which
ax.grid(axis="x", visible=False)                                                # no vertical gridlines behind bars
plot_source = ('FDA review of Vijoice (NDA 215039), Tables 11 and 27; Broker initiation report, 3 Sep 2025, p. 45 '
               '(Novartis: median 42 months on drug); Broker note, 12 Mar 2026, p. 6 (IQVIA Vijoice fills and new '
               'patients)')   # where the data come from, printed under the chart
show_plot("A12.7", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT A12.8: average months on alpelisib per treatment episode, rolling 12-month window ----------------------------
plot_legend = ("the average months on alpelisib per treatment episode (vertical axis), worked out from IQVIA fills "
               "and new starts with the bathtub rule (patients on drug = starts per month x average stay) for each "
               "12-month window (horizontal axis: the window's end). It has stayed at three to five months.")   # the legend, printed under the chart
# Chart type: a line over time. Alternatives: one bar per calendar year.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
ax.plot(rolling_stay["window ends"], rolling_stay["average stay (months)"], color=COLOR_ALPELISIB, linewidth=LINE_WIDTH,
        marker=MARKER, markersize=MARKER_SIZE * 0.6, markeredgecolor=MARKER_EDGE)   # the estimate
ax.set_ylim(0, 8)                                                               # months
ax.set_ylabel("Average months on drug per episode")                             # y-axis title
ax.set_xlabel("End of the 12-month window")                                     # x-axis title
ax.set_title("Outside trials, an alpelisib episode lasts about four months")    # chart title
plot_source = ('FDA review of Vijoice (NDA 215039), Tables 11 and 27; Broker initiation report, 3 Sep 2025, p. 45 '
               '(Novartis: median 42 months on drug); Broker note, 12 Mar 2026, p. 6 (IQVIA Vijoice fills and new '
               'patients)')   # where the data come from, printed under the chart
show_plot("A12.8", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- The three sources on one scale: the median time on drug (months) -----------------------------------------------
# A steady stopping rate turns any of them into a median: median = average x ln 2; and if a share S is still on drug
# after T months, the monthly stopping rate is -ln(S) / T, so the median is ln 2 / rate.
EPIK_P1_STOPPED, EPIK_P1_PATIENTS, EPIK_P1_MONTHS = 5, 57, 22.0                 # stopped, treated, mean months on drug (FDA review)
trial_rate = -np.log(1 - EPIK_P1_STOPPED / EPIK_P1_PATIENTS) / EPIK_P1_MONTHS   # monthly stopping rate in the trial
median_months = {"EPIK-P1 trial": np.log(2) / trial_rate,
                 "Novartis (quoted Sep 2025)": 42.0,
                 "IQVIA prescriptions, last 12 months": average_stay * np.log(2)}   # median months on drug implied by each source
for label, months in median_months.items():                                     # print them
    print(f"{label}: median about {months:.0f} months")                        # show the result as a sentence

# %%
# ---- PLOT A12.9: median months on alpelisib, three sources ---------------------------------------------------------------
plot_legend = ("one bar per source: the median months on alpelisib that it implies (horizontal axis, log scale, each "
               "gridline ten times the last). Trial patients (EPIK-P1; Novartis's 42 months) stay for years; "
               "prescriptions (IQVIA) point to months.")   # the legend, printed under the chart
# Chart type: horizontal bars on a log axis (the values span two orders of magnitude). Alternatives: a table.
labels = list(median_months.keys())                                             # the three sources
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 0.8))                   # one chart, a little shorter for three bars
ax.barh(np.arange(3)[::-1], [median_months[label] for label in labels], height=BAR_SIZE,
        color=[COLOR_REFILL, COLOR_VIJOICE_DOSE[125], COLOR_VIJOICE_DOSE[250]])  # light (trial) to dark (real world)
for y, label in zip(np.arange(3)[::-1], labels):                                # print each value
    ax.text(median_months[label] * 1.08, y, f"{median_months[label]:.0f} months", va="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xscale("log")                                                            # log axis
ax.set_xlim(1, 600)                                                             # 1 month to 50 years
ax.set_yticks(np.arange(3)[::-1])                                               # one row per source
ax.set_yticklabels(labels, fontsize=NOTE_SIZE)                                  # source names
ax.set_xlabel("Median months on alpelisib (log scale)")                         # x-axis title
ax.set_title("Time on alpelisib: years in trials, months in practice")   # chart title
ax.grid(axis="y", visible=False)                                                # no horizontal gridlines behind bars
plot_source = ('FDA review of Vijoice (NDA 215039), Tables 11 and 27; Broker initiation report, 3 Sep 2025, p. 45 '
               '(Novartis: median 42 months on drug); Broker note, 12 Mar 2026, p. 6 (IQVIA Vijoice fills and new '
               'patients)')   # where the data come from, printed under the chart
show_plot("A12.9", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **How much to trust the four months.** It rests on two IQVIA counts read off a chart, and on new-to-brand fills
# being real starts or restarts. Reasons it could be too short: IQVIA projects from a sample, and a patient switching
# tablet strength might be counted as new. Reasons it is probably about right: the revenue check matches (one fill is
# about one month of drug), and Relay's own figure of about 5,000 patients treated against about 700 on drug at any time says
# the same without using the new-to-brand count: only about one in seven who started is on drug now. **Even if half of
# all new-to-brand fills were miscounted, the average episode would be about eight months, not years.** Novartis's
# 42 months most likely describes trial and early-access patients, not the commercial market.
#
# This revises an earlier reading in this project, which took the trials' long persistence as the real-world
# pattern. Heavy stopping is not only a breast-cancer phenomenon: it shows up in the Vijoice prescriptions.
#
# ### A12e. Counting everyone who starts: zovegalisib once daily against alpelisib as it is used
#
# The fair question for a patient or a payer: **of 100 patients who start, how many are responding and still on
# drug at week 24?** That is the response rate times the share still on drug. With a steady stopping rate and an
# average stay of A months, the share still on drug after t months is exp(-t / A).
#
# **Toy example.** Alpelisib responds in 30% of adults as dosed (12c) and episodes average 4 months: at week 24
# (about 5.5 months) exp(-5.5 / 4) = 25% are still on drug, so 30% x 25% = about 8 of 100 starters are responding on
# drug. Zovegalisib once daily responds in 64%; with Section A6's 3% stopping per 12 weeks, 94% are still on drug at
# week 24, so about 60 of 100.
#
# Zovegalisib's real-world persistence is unknown. So Plot A12.10 draws both drugs against the **same** range of
# average stays: the vertical gap between the curves at any one stay is the drug; the gap between alpelisib today and
# zovegalisib at a long stay is the bull case.

# %% [markdown]
# **How the ranges here are made.** The share still on drug at week 24
# is a fixed number for each average stay. The response rate is not: each plausible rate is multiplied by the share still
# on drug, so the line is the average and the band the middle 80% of those products.

# %%
# ---- Toy example in code: responding and on drug at week 24 ---------------------------------------------------------------
WEEK_24_MONTHS = 24 * 7 / 30.44                                                 # week 24 in months (about 5.5)
toy_alpelisib = 0.30 * np.exp(-WEEK_24_MONTHS / 4)                              # response x share still on drug
toy_zovega = 0.64 * (1 - STOP_TREATMENT[300]) ** 2                              # two 12-week periods at Section A6's stopping chance
print(f"Toy: alpelisib {toy_alpelisib:.0%} of starters responding on drug at week 24; zovegalisib {toy_zovega:.0%}")   # show the toy's result

# ---- Both drugs over a range of average stays ---------------------------------------------------------------------------------
stay_axis = np.geomspace(1, 120, 200)                                           # average months on drug, 1 to 120
still_on = np.exp(-WEEK_24_MONTHS / stay_axis)                                  # share still on drug at week 24, each average stay
alpelisib_curve = np.outer(blend, still_on)                                     # every blend draw x every stay (draws x stays)
zovega_curve = np.outer(p_fed, still_on)                                        # the same for the once-daily forecast
zovega_trial_like = p_fed * (1 - STOP_TREATMENT[300]) ** 2                      # zovegalisib with Section A6's trial stopping chance
alpelisib_today = blend * np.exp(-WEEK_24_MONTHS / average_stay)                # alpelisib with today's prescription-based stay
print(f"Responding and on drug at week 24, per 100 starters: alpelisib as used today {alpelisib_today.mean() * 100:.0f} "   # show the result as a sentence
      f"({text_span(np.percentile(alpelisib_today, [10, 90]) * 100)}); zovegalisib QD with trial-like persistence "
      f"{zovega_trial_like.mean() * 100:.0f} ({text_span(np.percentile(zovega_trial_like, [10, 90]) * 100)})")
print(f"At the same 4-month stay, zovegalisib would be {(p_fed * np.exp(-WEEK_24_MONTHS / average_stay)).mean() * 100:.0f} per 100")   # show the result as a sentence

# %%
# ---- PLOT A12.10: responding and still on drug at week 24, per 100 starters, against the average stay ----------------------
plot_legend = ('for each average stay on drug (x, log scale), the share of starters who are responding and still on '
               'drug at week 24 (lines: average; bands: 80% range). The gold dot is alpelisib today (about 4-month '
               'episodes); the plum dot is zovegalisib once daily if patients stop as rarely as in its trial.')   # the legend, printed under the chart
# Chart type: lines with bands over an assumption. Alternatives: a table at a few stays.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
for curve, color, label in [(alpelisib_curve, COLOR_ALPELISIB, "Alpelisib, adults, as dosed in practice"),
                            (zovega_curve, COLOR_ZOVEGA, "Zovegalisib 400 mg once daily with food")]:   # one line per drug
    ax.fill_between(stay_axis, np.percentile(curve, 10, axis=0) * 100, np.percentile(curve, 90, axis=0) * 100,
                    color=color, alpha=BAND_ALPHA, linewidth=0)                 # the 80% band
    ax.plot(stay_axis, curve.mean(axis=0) * 100, color=color, linewidth=LINE_WIDTH, label=label)   # the average
ax.scatter([average_stay], [alpelisib_today.mean() * 100], s=MARKER_SIZE ** 2 * 2, color=COLOR_ALPELISIB,
           edgecolor=INK, linewidth=MARKER_EDGE_WIDTH, zorder=4)                # alpelisib today
ax.text(average_stay * 1.12, alpelisib_today.mean() * 100 - 4, "Alpelisib today\n(prescription data)", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
trial_like_stay = -WEEK_24_MONTHS / np.log((1 - STOP_TREATMENT[300]) ** 2)      # the average stay that matches trial stopping
ax.scatter([trial_like_stay], [zovega_trial_like.mean() * 100], s=MARKER_SIZE ** 2 * 2, color=COLOR_ZOVEGA,
           edgecolor=INK, linewidth=MARKER_EDGE_WIDTH, zorder=4)                # zovegalisib, trial-like
ax.text(trial_like_stay * 0.9, zovega_trial_like.mean() * 100 + 5, "Zovegalisib,\ntrial-like stopping", color=INK,   # a label written on the chart
        fontsize=NOTE_SIZE, ha="right")
ax.set_xscale("log")                                                            # log axis for months
ax.set_xlim(1, 120)                                                             # 1 month to 10 years
ax.set_ylim(0, 100)                                                             # per 100 starters
ax.set_xlabel("Average months on drug per episode (log scale)")                 # x-axis title
ax.set_ylabel("Responding and on drug at week 24 (per 100 starters)")           # y-axis title
ax.set_title("Counting everyone who starts, the gap is persistence as much as potency")   # chart title
ax.legend(loc="upper left")                                                     # which line is which
plot_source = ("Response rates of Section A12c; time on drug of Section A12d; version 10's exposure-response models "
               '(Section A4), fitted to Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient '
               'table)')   # where the data come from, printed under the chart
show_plot("A12.10", plot_legend, plot_source)                                                            # draw the chart (and save a copy)

# %% [markdown]
# ### A12f. What time on drug means for the size of the market
#
# The bathtub rule also works forwards: **patients on drug = new starts per month x average stay**, and yearly sales
# = patients on drug x 13 packs a year x the price. With today's about 190 new starts a month and four-month episodes,
# that is about 700 patients and roughly $300 million a year at list price, close to what Vijoice sells. The same
# starts with longer stays (a broker's "treatment chronicity" lever, 12 Mar 2026) scale the market in proportion.
# This holds the number of starts and the price fixed, ignores growth in diagnosis, and describes the level reached
# once the tub has filled (which takes a few multiples of the stay).

# %%
# ---- 12f. Market arithmetic ---------------------------------------------------------------------------------------------------
PACKS_PER_YEAR = 365 / 28                                                       # 28-day packs in a year (about 13)
market_rows = []                                                                # one row per average stay
for stay in [average_stay] + STAY_TESTS[1:]:                                    # today, then the longer stays to try
    patients = starts * stay                                                    # patients on drug at once
    market_rows.append({"average stay (months)": round(stay, 1), "patients on drug": patients,   # add this row to the list
                        "sales a year at list price ($ million)": patients * PACKS_PER_YEAR * VIJOICE_PRICE / 1e6})
market_table = pd.DataFrame(market_rows)                                        # collect into a table
display(market_table.round(0))                                                  # show it

# %%
# ---- PLOT A12.11: yearly sales at list price against the average stay, at today's new-start rate -----------------------------
plot_legend = ("yearly Vijoice sales at list price ($ billion, vertical axis) against the average months on drug per "
               "patient (horizontal axis), at today's rate of new starts. Sales rise in step with the average stay; "
               "the dots mark today's stay of about 4 months and the other stays tested in this section.")   # the legend, printed under the chart
# Chart type: a straight line (the arithmetic is a product). Alternatives: bars at the chosen stays only.
stay_line = np.linspace(1, 48, 100)                                             # months
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
ax.plot(stay_line, starts * stay_line * PACKS_PER_YEAR * VIJOICE_PRICE / 1e9, color=INK_SOFT, linewidth=LINE_WIDTH)   # the line ($ billion)
ax.scatter(market_table["average stay (months)"], market_table["sales a year at list price ($ million)"] / 1000,
           s=MARKER_SIZE ** 2 * 1.5, color=[COLOR_ALPELISIB] + [COLOR_ZOVEGA] * (len(market_table) - 1),
           edgecolor=MARKER_EDGE, linewidth=MARKER_EDGE_WIDTH, zorder=3)        # today (gold) and the longer stays (plum)
for _, row in market_table.iterrows():                                          # label each dot
    ax.text(row["average stay (months)"] + 0.8, row["sales a year at list price ($ million)"] / 1000 - 0.25,   # a label written on the chart
            f"{row['average stay (months)']:.0f} mo: ${row['sales a year at list price ($ million)'] / 1000:.1f}bn", fontsize=NOTE_SIZE, color=INK)
ax.set_xlim(0, 50)                                                              # months
ax.set_ylim(0, starts * 50 * PACKS_PER_YEAR * VIJOICE_PRICE / 1e9)              # up to the top of the line
ax.set_xlabel("Average months on drug per patient")                             # x-axis title
ax.set_ylabel("Sales a year at list price ($ billion)")                         # y-axis title
ax.set_title("At today's new starts, each extra year on drug adds about $0.9bn")   # chart title
plot_source = ('Broker note, 12 Mar 2026, p. 6 (IQVIA Vijoice fills and new patients); list price from Broker '
               'initiation report, 3 Sep 2025, p. 45')   # where the data come from, printed under the chart
show_plot("A12.11", plot_legend, plot_source)                                                            # draw the chart (and save a copy)

# %% [markdown]
# ### A12g. Investors' questions the model can answer, with numbers
#
# The questions below come up again and again in the transcripts (analysts' questions to management) and in the
# notes. Each answer is read from the notebook; the section that works it out is named. Two charts follow for the
# questions that ASH will settle first.

# %%
# ---- 12g. The model's answers to investors' questions ---------------------------------------------------------------------
from scipy.stats import binom                                                   # binomial distribution: counts of responders out of n
first_part1 = first_scan_count                                                  # responders at the first scan among the 32, each world (Section A5)
hours_300 = qd_hours - fed_rows["hours relative to it"]                         # hours above IC80 on 300 mg BID (QD hours minus the difference)
curve = response_curve_table.set_index("regimen")["response chance, simple curve (%)"]   # one simple exposure-response curve (Section A4j)
safety_qd = safety_prediction_table.set_index("side effect")                    # side-effect chances by regimen (Section A4j)
net_row = net_table[(net_table["harm weighed against response"] == "Dose reduction for a side effect") & (net_table["weight"] == 1.0)].iloc[0]   # the net-benefit row with dose cuts and equal weight
investor_questions = pd.DataFrame([
    ["Will Part 1 hold about 60% now that all 32 are scanned?",
     f"First scan: {first_part1.mean():.1f} of 32 ({first_part1.mean() / 32:.0%}). Confirmed by the update: {confirmed_part1.mean():.1f} "
     f"({confirmed_part1.mean() / 32:.0%}); chance of 18 or more (55%): {np.mean(confirmed_part1 >= 18):.0%}; 19 or more (about 60%): {np.mean(confirmed_part1 >= 19):.0%}",
     "5, 6d; Plot A12.12"],
    ["Is 400 mg once daily as good as 300 mg twice daily?",
     f"Exposure {text_span(fed_rows['exposure relative to it'] * 100)}% of 300 mg BID; {text_span(qd_hours, 0)} h above IC80 against {hours_300.mean():.0f} h. "
     f"On one simple curve: {curve['400 mg QD fed']:.0f}% against {curve['300 mg BID fed']:.0f}%. Ten-view forecast for QD: 64% (50 to 77)",
     "3f, 4i, 4j"],
    ["Can about 10 once-daily patients with one scan show a signal?",
     f"{qd_of_10.mean():.1f} responders expected ({np.percentile(qd_of_10, 10):.0f} to {np.percentile(qd_of_10, 90):.0f}); "
     f"chance of 3 or more (a broker's 30% signal): {np.mean(qd_of_10 >= 3):.0%}; 6 or more (60%): {np.mean(qd_of_10 >= 6):.0%}",
     "4i; Plot A12.13"],
    ["How much high blood sugar at 400 mg once daily, and is 300 mg BID's rate a pre-diabetes artefact?",
     f"Any-grade high blood sugar on QD with food {safety_qd.loc['High blood sugar', '400 mg QD fed (%)']:.0f}% "
     f"({safety_qd.loc['High blood sugar', '400 mg QD fed, 80% range']}); grade 3 or higher of any kind {safety_qd.loc['Grade 3 or higher', '400 mg QD fed (%)']:.0f}%. "
     f"Six of the 8 pre-diabetic patients were in the 300 mg arm, so its rate, and with it the once-daily estimate, is probably too high",
     "4j"],
    ["Is 400 mg once daily the 'Goldilocks' dose?",
     f"Counting a dose reduction as heavily as a response, QD with food beats 300 mg BID in {net_row['QD fed beats 300 mg BID (%)']:.0f}% of draws "
     f"and 100 mg BID in {net_row['QD fed beats 100 mg BID (%)']:.0f}%; which dose is best depends on that weighting",
     "4k"],
    ["Does once-daily dosing need food?",
     f"Fasted, the average level is {text_span(qd_fasted_level / IC80, 2)} x IC80 (below the line); with food {text_span(qd_fed_level / IC80, 2)} x (above). "
     "The trial doses with food; a label without food would give up exposure",
     "2b, 3e, 4e"],
    ["How does zovegalisib compare with alpelisib as it is actually used?",
     f"Adults on alpelisib's real-world dose mix: about {blend.mean():.0%} respond; zovegalisib QD forecast 64%; chance QD is higher: {qd_beats_blend:.0%}",
     "12b, 12c; Plot A12.5"],
    ["How long do patients stay on alpelisib, and what does that mean for the market?",
     f"About {average_stay:.0f} months per episode from prescriptions (median {average_stay * np.log(2):.0f}); about {on_drug:.0f} on drug at once. "
     f"At today's ~{starts:.0f} starts a month, each extra year of average stay adds about ${starts * 12 * PACKS_PER_YEAR * VIJOICE_PRICE / 1e9:.1f}bn a year at list price",
     "12d, 12f; Plots A12.8, A12.11"],
    ["What exposure must the weight-based dose for ages 6-11 match?",
     f"Relay targets the 400 mg once-daily exposure: average {text_span(qd_fed_level)} ng/mL with food, "
     f"{text_span(fed_rows['AUC over 24 h (ng.h/mL)'])} ng.h/mL over a day",
     "3e, 3f"],
    ["Do lesion size or earlier treatment change the response?",
     f"Size: a tendency (odds x {size_effect_table['odds x for a lesion twice as large'].mean():.2f} per doubling), not significant; "
     f"forecast moves {size_shift:+.1f} points without it. Earlier alpelisib or sirolimus: case-mix runs move the Part 1 count by 0.3 patients at most",
     "12a, 5, 7c"],
    ["How many responders does an accelerated-approval cohort need?", "15% bar: 7 of 20 or 12 of 40 responders. A lower end above alpelisib's 27%: 10 of 20 (50%) or 17 of 40 (43%); the forecast reaches the latter about 95% of the time",
     "12h; Plot A12.15"],
], columns=["question", "what the model says", "where"])                       # one row per investor question
display(investor_questions)                                                     # show it

# %%
# ---- PLOT A12.12: confirmed Part 1 responders by the update, out of 32 --------------------------------------------------------
plot_legend = ("one bar per possible count of confirmed Part 1 responders (out of 32) at the update: the share of "
               "the simulated worlds (Section A6d) that give it. The dashed lines mark 18 of 32 (55%, a broker's "
               "floor) and 19 of 32 (about 60%, Relay's \"in and around 60%\").")   # the legend, printed under the chart
# Chart type: bars of a count distribution. Alternatives: a cumulative "at least k" curve.
counts_axis = np.arange(10, 33)                                                 # possible counts shown
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
ax.bar(counts_axis, [np.mean(confirmed_part1 == k) * 100 for k in counts_axis], width=BAR_SIZE, color=COLOR_ZOVEGA)   # share of worlds
for threshold in [18, 19]:                                                      # the two bars investors use
    ax.axvline(threshold - 0.5, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # just left of the count
ax.text(32.5, ax.get_ylim()[1] * 0.88, "Dashed lines: 18 of 32 = 55%\n(a broker's floor) and 19 of 32 = 59%", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # a label written on the chart
ax.set_xlabel("Confirmed responders among the 32 Part 1 patients at the update")   # x-axis title
ax.set_ylabel("Share of simulated worlds (%)")                                   # y-axis title
ax.set_title(f"Part 1: {np.mean(confirmed_part1 >= 18):.0%} of worlds reach 18 confirmed responders or more")   # chart title
ax.grid(axis="x", visible=False)                                                # no vertical gridlines behind bars
plot_source = ("This appendix's forecasts (Sections A4i and A6d)")   # where the data come from, printed under the chart
show_plot("A12.12", plot_legend, plot_source)                                                            # draw the chart (and save a copy)

# %%
# ---- PLOT A12.13: once-daily responders if 10 patients have a first scan --------------------------------------------------------
plot_legend = ("one bar per possible count of responders among 10 once-daily patients at the first scan: the share "
               "of the Section A4i draws (a plausible rate, then 10 patients drawn around it) that give it. The "
               "dashed lines mark 3 (30%, a broker's signal bar) and 6 (60%, Part 1's headline rate).")   # the legend, printed under the chart
# Chart type: bars of a count distribution. Alternatives: a cumulative "at least k" curve.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
ax.bar(np.arange(11), [np.mean(qd_of_10 == k) * 100 for k in range(11)], width=BAR_SIZE, color=COLOR_QD_FED)   # share of draws
for threshold, label in [(3, "3 of 10 = 30%"), (6, "6 of 10 = 60%")]:            # the two bars
    ax.axvline(threshold - 0.5, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # a vertical reference line
    ax.text(threshold - 0.6, ax.get_ylim()[1] * 0.92, label, color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # a label written on the chart
ax.set_xticks(np.arange(11))                                                    # every count
ax.set_xlabel("Responders among 10 once-daily patients at the first scan")      # x-axis title
ax.set_ylabel("Share of draws (%)")                                             # y-axis title
ax.set_title(f"Once daily: {np.mean(qd_of_10 >= 6):.0%} chance of 6 or more responders out of 10")   # chart title
ax.grid(axis="x", visible=False)                                                # no vertical gridlines behind bars
plot_source = ("This appendix's forecasts (Sections A4i and A6d)")   # where the data come from, printed under the chart
show_plot("A12.13", plot_legend, plot_source)                                                            # draw the chart (and save a copy)

# %% [markdown]
# ### A12h. The regulatory bar: how many responders does a cohort need?
#
# Relay and analysts describe the bar for accelerated approval as EPIK-P2's: the **lower end of the confidence interval
# for the response rate must be above 15%** (EPIK-P2 used a 97.5% interval; TD Cowen, Mar 2026; Jefferies, Nov 2026).
#
# **The exact confidence interval (toy example).** Suppose 6 of 10 respond. Which true rates are still believable?
# Try a true rate of 26%: the chance of seeing 6 or more of 10 is only about 2.5%, so lower rates are ruled out at
# the 95% level, and 26% is the lower end of the interval. The calculation has a short form using the beta
# distribution: lower end = the 2.5th percentile of a beta curve with parameters (responders, non-responders + 1).
# This is the Clopper-Pearson interval, the one regulators usually see. With 12 of 20 (the ISSVA data) the lower
# end is about 36%, well above 15%, as Relay said.

# %% [markdown]
# **How the ranges here are made.** The
# exact range is worked out from the cohort's count alone: r responders out of n patients. The chance of clearing a bar
# uses the luck of the draw: for each plausible once-daily rate (Section A4i), the binomial distribution gives the chance
# that a cohort of n patients has at least the number of responders needed; the table gives the average of that chance
# over all the plausible rates. The plum band in Plot A12.15 is the forecast's 80% range.

# %%
# ---- Toy example in code: the lower end of an exact confidence interval -----------------------------------------------------
def lower_end(responders, patients, level=CI_LEVEL):
    """Lower end of the exact (Clopper-Pearson) two-sided confidence interval for a response rate."""
    return beta_dist.ppf((1 - level) / 2, responders, patients - responders + 1) if responders > 0 else 0.0   # the result


print(f"Toy: 6 of 10 -> lower end {lower_end(6, 10):.0%}; check: chance of 6+ of 10 at that rate = {binom.sf(5, 10, lower_end(6, 10)):.3f}")   # show the toy's result
print(f"ISSVA data, 12 of 20 -> lower end {lower_end(12, 20):.0%} (95%), {lower_end(12, 20, 0.975):.0%} (97.5%)")   # show the result as a sentence

# ---- Smallest number of responders that clears each bar, for cohorts of 10 to 80 -----------------------------------------
cohort_sizes = np.arange(10, 81)                                                # patients in the cohort
alpelisib_label_rate = 10 / 37                                                  # alpelisib's label count (27%)
bars = {f"Lower end above 15% (95% interval)": (REGULATORY_BAR, 0.95),
        f"Lower end above 15% (97.5% interval, EPIK-P2)": (REGULATORY_BAR, 0.975),
        f"Lower end above alpelisib's 27% (95% interval)": (alpelisib_label_rate, 0.95)}   # name -> (rate to beat, interval level)
needed = {}                                                                     # bar -> smallest responders for each cohort size
for name, (rate_to_beat, level) in bars.items():                                # each bar
    needed[name] = np.array([next(k for k in range(n + 1) if lower_end(k, n, level) > rate_to_beat) for n in cohort_sizes])   # smallest count whose exact range clears the bar, for each cohort size

# ---- Chance that a once-daily cohort of n clears each bar, using the frozen forecast's uncertainty ------------------------------
bar_rows = []                                                                   # one row per cohort size
for n in [20, 40, 60]:                                                          # cohort sizes to report
    row = {"once-daily patients": n}                                            # start the row
    for name in bars:                                                           # each bar
        k = needed[name][n - cohort_sizes[0]]                                   # responders needed
        row[f"{name}: responders needed"] = k                                   # how many
        row[f"{name}: chance (%)"] = np.mean(binom.sf(k - 1, n, p_fed)) * 100   # chance of k or more, averaged over the forecast draws
    bar_rows.append(row)                                                        # keep it
bar_table = pd.DataFrame(bar_rows)                                              # collect into a table
display(bar_table.round(1))                                                     # show it

# %%
# ---- PLOT A12.14 (toy): which true rates could produce 6 of 10? -----------------------------------------------------------
plot_legend = ("for each possible true response rate (horizontal axis), the chance of seeing 6 or more "
               "responders out of 10 (line). The horizontal line is 2.5%; where the curve crosses it (about 26%) is "
               "the lower end of the exact 95% range for 6 of 10, worked out from that count alone.")   # the legend, printed under the chart
# Chart type: a line over the unknown rate. Alternatives: a table of a few rates.
true_rates = np.linspace(0.01, 0.99, 200)                                       # possible true rates
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
ax.plot(true_rates * 100, binom.sf(5, 10, true_rates) * 100, color=PLUM, linewidth=LINE_WIDTH)   # chance of 6+ of 10
ax.axhline(2.5, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)  # the 2.5% line
ax.axvline(lower_end(6, 10) * 100, color=GOLD, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the lower end
ax.text(lower_end(6, 10) * 100 + 1.5, 50, f"lower end = {lower_end(6, 10):.0%}", color=GOLD_TONES[1], fontsize=NOTE_SIZE)   # a label written on the chart
ax.text(70, 5, "2.5% chance", color=INK_SOFT, fontsize=NOTE_SIZE)               # name the line
ax.set_xlim(0, 100)                                                             # rates
ax.set_ylim(0, 100)                                                             # chances
ax.set_xlabel("True response rate (%)")                                         # x-axis title
ax.set_ylabel("Chance of 6 or more responders out of 10 (%)")                   # y-axis title
ax.set_title("Toy example: the lower end of an exact 95% interval for 6 of 10 (toy)")   # chart title
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("A12.14", plot_legend, plot_source)                                                            # draw the chart (and save a copy)

# %%
# ---- PLOT A12.15: the smallest observed response rate that clears each bar, by cohort size --------------------------------------
plot_legend = ("for each cohort size (horizontal axis), the smallest observed response rate whose exact confidence "
               "interval clears each bar (lines: responders needed divided by patients). The plum band is the "
               "once-daily forecast's 80% range (50% to 77%): wherever it sits above a line, a cohort of that size "
               "would usually clear that bar.")   # the legend, printed under the chart
# Chart type: step lines over cohort size (whole patients make steps). Alternatives: a table at a few sizes (above).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                         # one chart
ax.axhspan(np.percentile(p_fed, 10) * 100, np.percentile(p_fed, 90) * 100, color=COLOR_ZOVEGA, alpha=BAND_ALPHA, linewidth=0)   # forecast range
ax.text(79, np.percentile(p_fed, 90) * 100 - 4, "400 mg QD forecast, 80% range", color=COLOR_ZOVEGA, fontsize=NOTE_SIZE, ha="right")   # a label written on the chart
for (name, values), color in zip(needed.items(), [GREY, INK, GOLD]):          # one step line per bar
    ax.step(cohort_sizes, values / cohort_sizes * 100, where="mid", color=color, linewidth=LINE_WIDTH, label=name)   # a step outline
ax.set_xlim(10, 80)                                                             # cohort sizes
ax.set_ylim(0, 100)                                                             # rates
ax.set_xlabel("Patients in the cohort")                                         # x-axis title
ax.set_ylabel("Smallest observed response rate that clears the bar (%)")        # y-axis title
ax.set_title("The 15% bar is easy; showing better than alpelisib needs a larger cohort")   # chart title
ax.legend(loc="lower left", fontsize=NOTE_SIZE)                                 # which line is which
plot_source = ("Bars: TD Cowen (Mar 2026) and Jefferies (Nov 2026) conference transcripts; alpelisib's 27% from "
               'Singh et al., Clin Cancer Res 2024 (FDA approval summary); forecast of Section A4i')   # where the data come from, printed under the chart
show_plot("A12.15", plot_legend, plot_source)                                                            # draw the chart (and save a copy)

# %% [markdown]
# **What Section A12 showed.** The model agrees with Relay's PK statements. Outside trials, alpelisib is mostly taken
# at reduced doses: in the last 12 months only 12% of Vijoice fills were the 250 mg adult dose, and on that dose mix about
# 31% of adults would respond. Prescriptions imply treatment episodes of about 4 months, against years in the trial. Per
# 100 adults who start, about 7 are responding and still on alpelisib at week 24; on zovegalisib once daily, with
# trial-like persistence, about 60. The 15% regulatory bar is easy for once daily; showing that it beats alpelisib needs a
# larger cohort, which the once-daily expansion provides.

# %% [markdown]
# **Reading it.** With 20 once-daily patients the 15% bar needs only 7 responders (35%), and the forecast clears it
# almost surely. A lower end above alpelisib's 27% needs a response rate near 50% at 20 patients and near 40% at 60
# patients; the forecast clears that most of the time at 40 or more. A broker note expects a 40-60 patient once-daily
# cohort with 24 weeks of follow-up by mid-to-late 2027 (broker note, 27 Oct 2026), which is in the comfortable zone.
#
# ### A12i. Tables to keep, and checks for this section

# %%
# ---- Save the section's tables -------------------------------------------------------------------------------------------
alignment.to_csv("relay_alignment_gen10.csv", index=False)                       # assumptions against Relay's statements
investor_questions.to_csv("investor_questions_gen10.csv", index=False)           # questions and the model's answers
vijoice.to_csv("vijoice_prescriptions_gen10.csv", index=False)                   # the digitised IQVIA data
real_world_table.to_csv("alpelisib_real_world_gen10.csv", index=False)           # response by dose and the real-world blend

# ---- Checks: the numbers this section relies on hold together -------------------------------------------------------------
assert 190 < equivalent_bid.min() and equivalent_bid.max() < 215                # once daily ~ 200 mg BID, as Relay says
assert 1.0 < (qd_fed_level / IC80).min() and (qd_fed_level / IC80).max() < 1.3  # just above IC80 with food
assert arm_level[100] < IC80 and (qd_fasted_level < IC80).all()                 # 100 mg BID and fasted once daily are below it
assert abs(size_shift) < 2                                                      # the lesion-size term barely moves the forecast
assert sum(PREDIABETIC.values()) == 8 and PREDIABETIC[300] == 6                 # Relay's pre-diabetes counts
assert 0.05 < share_250 < 0.20 and 0.85 < share_50 + share_125 < 0.95          # about 90% of fills are 50 or 125 mg
assert 0.85 < fills_2025 * VIJOICE_PRICE / 1e6 / BROKER_SALES_2025 < 1.25        # one fill is about one month of drug
assert 2 < average_stay < 8                                                     # episodes last months, not years
assert median_months["EPIK-P1 trial"] > 100     # trial persistence is years
assert blend.mean() < p_fed.mean() and qd_beats_blend > 0.9                     # once daily beats alpelisib as used
assert all(np.all(np.diff(v) >= 0) for v in needed.values())                    # more patients never need fewer responders
assert abs(lower_end(12, 20) - 0.36) < 0.01                                     # matches the textbook value for 12 of 20
first_bar, alpelisib_bar = list(needed.values())[0], list(needed.values())[2]  # responders needed: 15% bar (95%) and alpelisib's 27%
assert first_bar[20 - 10] == 7 and first_bar[40 - 10] == 12 and alpelisib_bar[20 - 10] == 10 and alpelisib_bar[40 - 10] == 17   # as quoted in 12g
for _, row in FROZEN_FORECAST.iterrows():                                       # the frozen forecast is untouched by this section
    assert row["central value"] in (19.6, 25.1, 21.9, 64.0, 6.4)               # a check: the run stops here if this is not true
print("Section A12 checks passed.")                                            # reached only if every check above holds
# %% [markdown]
# ## A13. The main report's response curve: with and without the 300 mg arm
#
# **The question.** How much does the main report's once-daily forecast depend on the 300 mg arm's 6 of 6?
#
# **Why it matters.** Since version 25 the main report fits its response curve to the 100 mg and 400 mg twice-daily
# arms only (main report, Section 3a). The 300 mg arm's 6 of 6 came from the patients with the smallest lesions (median
# 0.2 L, against 0.8 L on 100 mg and 0.9 L on 400 mg), and small lesions respond more often. Relay's management has also
# said that the 100% "won't stay at 100% as you get more patients" (investor conference, November 2026). So a curve
# pulled up by that arm probably overstates the once-daily response. This section keeps the earlier estimate of the main
# report (version 24, all three arms) and two ways of standing between the two.
#
# **What this section does.** It refits the main report's yes/no model (its Section 3b: chance of a week-12 response
# against the arm's average blood level as taken and the lesion size) in four ways, and reads each at 400 mg once daily
# with food:
#
# | | Patients in the fit | Each 300 mg patient counts | Where it is used |
# |---|---|---|---|
# | **A13a** | 100 and 400 mg arms (14) | not at all | the main report since version 25 |
# | **A13b** | all three arms (20) | fully | the main report in version 24 |
# | **A13c** | all three arms (20) | half | a middle way (this section only) |
# | **A13d** | a 50:50 mix of A13a and A13b | | a middle way (this section only) |
#
# Section A13e then shows, for the three weights, the rate each fit gives every twice-daily arm and once daily, beside
# the observed counts (table and Plot A13.3).
#
# **Toy example: what "half weight" means.** A fit adds up, for every patient, how well a candidate curve explains what
# happened to that patient. Giving a patient half weight adds only half of that patient's term. Six 300 mg patients at
# half weight then pull on the curve like three patients, and the 14 other patients pull as before. With weight 1 they
# pull like six; with weight 0 they are left out, as in A13a.
#
# **Inputs.** The blood levels are the main report's (its Section 3b), typed into Section 0 (`MAIN_ARM_LEVEL`,
# `MAIN_QD_LEVEL`) so that this notebook runs on its own; the main report checks that it computes the same numbers. The 20
# patients are those of Section A1a. Each forecast is read at the lesion sizes of the patients in its fit, weighted as in
# the fit (A13a: the 14 lesions of the 100 mg and 400 mg arms; A13b: all 20; A13c: all 20, the 300 mg lesions at half
# weight). The weights are used exactly, with no random draws, so this section changes no other result.

# %%
# ---- Inputs: the 20 patients of A1a and the main report's blood levels (Section 0) -------------------------------------------
a13_patients = pd.read_csv(io.StringIO(patient_text))                       # the same typed table as A1a
a13_arm = a13_patients["dose_BID"].values                                    # each patient's twice-daily arm
a13_responded = (a13_patients["W12"] <= -20).values                          # week-12 responders
assert [int(a13_responded[a13_arm == arm].sum()) for arm in (100, 300, 400)] == [2, 6, 4]   # 2 of 7, 6 of 6, 4 of 7
a13_log_volume = np.log10(a13_patients["baseline_L"].values)                 # lesion volume, log10 scale
a13_inputs = np.column_stack([np.log([MAIN_ARM_LEVEL[arm] for arm in a13_arm]), a13_log_volume])   # log level, log volume
a13_centre, a13_spread = a13_inputs.mean(axis=0), a13_inputs.std(axis=0)     # common scale, as in the main report
a13_X = np.column_stack([np.ones(len(a13_arm)), (a13_inputs - a13_centre) / a13_spread])   # a 1, then the two scaled inputs
a13_grid = np.array(list(itertools.product(np.linspace(-4, 4, GRID_POINTS), repeat=3)))   # every (a, b_level, b_size)
print("Median lesion volume by arm (L):",                                      # show the result as a sentence
      {arm: round(float(np.median(a13_patients["baseline_L"].values[a13_arm == arm])), 2) for arm in (100, 300, 400)})


def a13_fit(patient_weight):                                                   # a small function, used below (what it does is in the next line)
    """The main report's yes/no fit, with a weight per patient (1 = counts fully, 0.5 = half, 0 = left out)."""
    chance = 1 / (1 + np.exp(-(a13_grid @ a13_X.T)))                         # each candidate's chance for each patient
    log_fit = (patient_weight * np.where(a13_responded, np.log(chance), np.log(1 - chance))).sum(axis=1)   # weighted fit
    log_prior = -0.5 * ((a13_grid[:, 1:] / SLOPE_PRIOR) ** 2).sum(axis=1)    # the same mild preference for flat slopes
    weight = np.exp(log_fit + log_prior - (log_fit + log_prior).max())       # back from logs
    return weight / weight.sum()                                             # candidate weights, adding up to 1


def a13_rates(level, patient_weight):                                          # a small function, used below (what it does is in the next line)
    """Each candidate curve's response rate at a blood level, averaged over the lesions of the fit, weighted as in the fit."""
    scaled_level = (np.log(level) - a13_centre[0]) / a13_spread[0]           # the level on the fitted scale
    scaled_size = (a13_log_volume - a13_centre[1]) / a13_spread[1]           # every lesion on the fitted scale
    chance = 1 / (1 + np.exp(-(a13_grid[:, [0]] + a13_grid[:, [1]] * scaled_level + a13_grid[:, [2]] * scaled_size[None, :])))   # each candidate's chance for each lesion
    return chance @ patient_weight / patient_weight.sum()                    # one rate per candidate curve


def a13_summary(rates, weights):                                               # a small function, used below (what it does is in the next line)
    """Weighted mean and 80% range of a set of rates."""
    order = np.argsort(rates)                                                # rates from low to high
    cumulative = np.cumsum(weights[order]) / weights.sum()                   # weight gathered so far
    return (weights @ rates / weights.sum(), rates[order][np.searchsorted(cumulative, 0.1)],   # the result
            rates[order][np.searchsorted(cumulative, 0.9)])


# ---- The three fits --------------------------------------------------------------------------------------------------------------
a13_patient_weights = {                                                      # one weight per patient, per fit
    "A13a. 100 and 400 mg arms only (main report, v25)": np.where(a13_arm == 300, 0.0, 1.0),
    "A13c. 300 mg patients at half weight": np.where(a13_arm == 300, 0.5, 1.0),
    "A13b. All three arms (main report, v24)": np.ones(len(a13_arm)),
}
a13_weights, a13_qd = {}, {}                                                 # candidate weights; once-daily rates per candidate
a13_rows = []                                                                  # start an empty list: one entry per row of the table
for name, patient_weight in a13_patient_weights.items():                       # each of the three fits
    a13_weights[name] = a13_fit(patient_weight)                              # weigh every candidate curve
    a13_qd[name] = a13_rates(MAIN_QD_LEVEL["fed"], patient_weight)           # once daily with food, per candidate
    mean, low, high = a13_summary(a13_qd[name], a13_weights[name])             # centre and 80% range of the once-daily forecast
    fasted = a13_summary(a13_rates(MAIN_QD_LEVEL["fasted"], patient_weight), a13_weights[name])[0]   # the fasted forecast's centre
    expected_300 = a13_rates(MAIN_ARM_LEVEL[300], np.where(a13_arm == 300, 1.0, 0.0)) @ a13_weights[name] * 6   # of the 6
    a13_rows.append({"fit": name, "once daily, fed (%)": mean * 100, "80% low": low * 100, "80% high": high * 100,   # add this row to the list
                     "once daily, fasted (%)": fasted * 100, "300 mg arm: responders expected of 6": expected_300})

# ---- A13d: the 50:50 mix of A13a and A13b ------------------------------------------------------------------------------------------
main_name, all_name = "A13a. 100 and 400 mg arms only (main report, v25)", "A13b. All three arms (main report, v24)"
blend_rates = np.concatenate([a13_qd[main_name], a13_qd[all_name]])          # every candidate of both fits ...
blend_weights = np.concatenate([a13_weights[main_name], a13_weights[all_name]]) * 0.5   # ... each fit holding half the weight
mean, low, high = a13_summary(blend_rates, blend_weights)                      # centre and 80% range of the mix
a13_rows.insert(2, {"fit": "A13d. 50:50 mix of A13a and A13b", "once daily, fed (%)": mean * 100, "80% low": low * 100,
                    "80% high": high * 100, "once daily, fasted (%)": np.mean([a13_rows[0]["once daily, fasted (%)"],
                                                                                a13_rows[2]["once daily, fasted (%)"]]),
                    "300 mg arm: responders expected of 6": np.nan})           # add the mix as the third row
a13_table = pd.DataFrame(a13_rows).set_index("fit")                            # collect into a table
display(a13_table.round(1))                                                  # show it
a13_rate = a13_table["once daily, fed (%)"]                                  # central forecasts, by fit

# %% [markdown]
# **Reading the numbers.**
#
# * **A13a, the main report since version 25 (100 mg and 400 mg arms): about 45%** (80% range 28% to 62%). Once daily
#   sits between its two neighbours in blood level, and the forecast sits between their observed rates (2 of 7 and 4 of
#   7). The curve expects only about 3.6 of the 300 mg arm's 6 patients to respond: the 6 of 6 is far above it.
# * **A13b, version 24 (all three arms): about 62%** (47% to 75%). The 6 of 6 pulls the curve up between 100 mg and
#   400 mg, which is exactly where once daily sits.
# * **A13c, the 300 mg patients at half weight: about 55%** (40% to 70%). Counting the six patients as three moves the
#   forecast more than half of the way from A13a to A13b: the arm still pulls hard, because it sits right next to once daily.
# * **A13d, the 50:50 mix: about 53%** (34% to 71%). Mixing the two curves gives nearly the same centre as half weight,
#   but a wider range, because it keeps both answers as possible instead of a compromise between them.
#
# All four sit below the frozen forecast of 2 December (64%, Section A4i), which mixes ten views fitted to all three arms.

# %%
# ---- PLOT A13.1: the response curve with the 300 mg arm left out, at half weight, and in full -------------------------------
plot_legend = ('the chance of a week-12 response against blood level for a lesion of typical size in the 100 mg and '
               "400 mg arms, from the three fits (weighted average of the candidate curves); the arms' observed "
               'rates (the 300 mg dot open: it is left out of the main fit); and 400 mg once daily with food '
               '(dashed).')   # the legend, printed under the chart
# Chart type: three lines over the observed rates. Alternatives: three charts with 80% bands (harder to compare).
a13_level_axis = np.exp(np.linspace(np.log(1200), np.log(8000), 60))         # levels to draw over (ng/mL)
a13_typical = np.log10(a13_patients["baseline_L"].values[a13_arm != 300])    # the 14 lesions of the 100 mg and 400 mg arms
a13_typical_scaled = (a13_typical.mean() - a13_centre[1]) / a13_spread[1]    # their average (log) size, on the fitted scale
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                      # one chart
for name, color, style in [(main_name, PLUM, "-"), ("A13c. 300 mg patients at half weight", GOLD, "-"), (all_name, GREY, "--")]:   # one curve per fit
    scaled = (np.log(a13_level_axis) - a13_centre[0]) / a13_spread[0]         # levels on the fitted scale
    curve = 1 / (1 + np.exp(-(a13_grid[:, [0]] + a13_grid[:, [1]] * scaled[None, :] + a13_grid[:, [2]] * a13_typical_scaled)))   # each candidate's chance along the blood-level axis
    ax.plot(a13_level_axis, a13_weights[name] @ curve * 100, color=color, linestyle=style,
            label=f"{name.split('. ')[1]}: once daily {a13_rate[name]:.0f}%")  # the weighted average curve
for arm in (100, 300, 400):                                                  # the observed rates
    rate = a13_responded[a13_arm == arm].mean() * 100                        # responders / patients
    ax.plot(MAIN_ARM_LEVEL[arm], rate, MARKER, markersize=MARKER_SIZE + 2, color=COLOR_ARM[arm] if arm != 300 else "white",   # draw a line or dots
            markeredgecolor=COLOR_ARM[arm], markeredgewidth=MARKER_EDGE_WIDTH * 2)
    ax.text(MAIN_ARM_LEVEL[arm] * 1.05, rate - (8 if arm == 400 else 2), f"{arm} mg BID: {int(a13_responded[a13_arm == arm].sum())} of "
            f"{int((a13_arm == arm).sum())}", fontsize=NOTE_SIZE, color=INK, va="top")   # label each arm (400 mg below its line)
ax.axvline(MAIN_QD_LEVEL["fed"], color=COLOR_QD_FED, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # once daily with food
ax.text(MAIN_QD_LEVEL["fed"] * 1.02, 3, "QD fed", color=COLOR_QD_FED, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xscale("log")                                                         # the model works on log levels
ax.set_xticks([1500, 2500, 4000, 6000, 8000])                                # readable ticks
ax.set_xticklabels(["1,500", "2,500", "4,000", "6,000", "8,000"])              # x-axis tick labels
ax.xaxis.set_minor_formatter(plt.NullFormatter())                            # no labels on in-between ticks
ax.set_ylim(0, 105)                                                          # chances
ax.set_xlabel("Average blood level as taken (ng/mL, log scale)")             # x-axis title
ax.set_ylabel("Chance of a week-12 response (%)")                            # y-axis title
ax.set_title("The 300 mg arm's weight decides how high the curve runs at once daily")   # chart title
ax.legend(loc="upper left", fontsize=NOTE_SIZE)                              # which line is which
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); blood levels from '
               "the main report (Section 3b); the main report's response curve, refitted")   # where the data come from, printed under the chart
show_plot("A13.1", plot_legend, plot_source)                                                           # draw the chart (and save a copy)

# %% [markdown]
# **How to read Plot A13.1.** Each line is one fit, drawn for a lesion of typical size in the 100 mg and 400 mg arms:
# plum with the 300 mg arm left out (the main report), gold with its patients at half weight, grey dashed with them in
# full (version 24). The dots are the arms' observed rates; the 300 mg dot is open because the main fit leaves it out. The
# teal dashed line is 400 mg once daily with food; the legend gives each fit's once-daily forecast.
#
# **What it shows.** At 100 mg the three lines start together, because every fit has to explain 2 of 7. They part
# where once daily sits: the more weight the 6 of 6 gets, the higher the curve runs between 100 mg and 400 mg. Left out,
# the curve passes close to the 400 mg arm's 4 of 7 and well below the 300 mg dot.

# %%
# ---- PLOT A13.2: the once-daily forecast from each fit, with the frozen forecast ------------------------------------------------
plot_legend = ("one row per fit of the main report's response curve (the 300 mg arm left out, at half weight, in "
               "full, and a 50:50 mix): the once-daily (with food) forecast as a dot with its 80% range, and the "
               "frozen forecast of 2 December (Section A4i, ten views) for comparison. The main report's fit is "
               "highlighted in plum.")   # the legend, printed under the chart
# Chart type: dot-and-range rows. Alternatives: the table above.
a13_plot_rows = [(name.split(". ")[1], row["once daily, fed (%)"], row["80% low"], row["80% high"]) for name, row in a13_table.iterrows()]
a13_plot_rows.append(("Frozen forecast, 2 December (A4i, ten views)", FROZEN_FORECAST.iloc[3, 1],   # add this row to the list
                      *[float(x) for x in FROZEN_FORECAST.iloc[3, 2].split(" to ")]))
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 0.8))                # one chart, a little shorter (five rows)
rows_y = np.arange(len(a13_plot_rows))[::-1]                                 # first row at the top
for y, (label, centre_value, low, high) in zip(rows_y, a13_plot_rows):         # one row per fit
    main_row = label.startswith("100 and 400")                               # the main report's fit
    color = PLUM if main_row else GREY                                       # highlight the main report's fit
    ax.plot([low, high], [y, y], color=color, linewidth=LINE_WIDTH * 2, solid_capstyle="round")   # 80% range
    ax.plot(centre_value, y, MARKER, color=color, markersize=MARKER_SIZE + 3, markeredgecolor="white",
            markeredgewidth=MARKER_EDGE_WIDTH)                               # central forecast
    ax.text(high + 1.5, y, f"{centre_value:.0f}% ({low:.0f} to {high:.0f})", va="center", fontsize=NOTE_SIZE,
            color=INK, fontweight="bold" if main_row else "normal")          # its numbers
ax.set_yticks(rows_y)                                                        # one row per fit
ax.set_yticklabels([row[0] for row in a13_plot_rows])                          # y-axis tick labels
ax.set_xlim(0, 100)                                                          # rates
ax.set_xlabel("Week-12 response, 400 mg once daily with food (%); dot = central value, line = 80% range")   # x-axis title
ax.set_title(f"Leaving out the 300 mg arm lowers the forecast by about {a13_rate[all_name] - a13_rate[main_name]:.0f} points")   # chart title
ax.grid(axis="y", visible=False)                                             # no horizontal gridlines through the rows
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); blood levels from '
               "the main report (Section 3b); the main report's response curve, refitted")   # where the data come from, printed under the chart
show_plot("A13.2", plot_legend, plot_source)                                                           # draw the chart (and save a copy)

# %% [markdown]
# ### A13e. Every arm and once daily under the three weights (added in version 35)
#
# **The question.** A13a to A13c give the 300 mg arm's six patients a weight of 0 (left out), 0.5 (half) and 1 (full).
# Where does each fit put each twice-daily arm, and once daily, beside what was observed?
#
# **How the numbers here are made.** For each fit and each arm, every candidate curve gives a response rate at that arm's
# blood level as taken, averaged over that arm's own lesions (as in the main report's Plot 3.3a). The fit's weights give
# the centre (weighted average) and the 80% range (the rates that hold the middle 80% of the weight). The once-daily row
# is read as in the A13 table: at the lesions of the patients in each fit. A second once-daily row reads every fit at the
# same 14 lesions (the 100 mg and 400 mg arms), so that only the weight differs. The observed column is each arm's count
# with its exact 95% range (Section A14a).
#
# **Toy example: what a weight does to the curve.** Suppose two arms sit on either side of a third: 2 of 7 respond at a
# low level, 4 of 7 at a high level, and 6 of 6 at a level just below the high one. With the middle arm left out, a smooth
# curve runs from about 30% to about 55% and passes the middle level at about 50%. Counted in full, the 6 of 6 pulls the
# curve up near its own level, towards 100%, and the once-daily level just below it is pulled up with it. At half weight
# the pull is about half as strong. The curve cannot bend sharply, so the pull spreads to the neighbouring levels: that
# is why the once-daily forecast moves as much as it does.

# %%
# ---- A13e: each arm's rate and the once-daily forecast under the three weights --------------------------------------------------
A13E_FITS = {"Left out (A13a)": main_name,                                    # weight 0: the main report since version 25
             "Half weight (A13c)": "A13c. 300 mg patients at half weight",    # weight 0.5
             "Full weight (A13b)": all_name}                                  # weight 1: version 24
A13E_COLORS = {"Left out (A13a)": PLUM, "Half weight (A13c)": GOLD, "Full weight (A13b)": GREY}   # as in Plot A13.1
a13e_values = {}                                                              # (group, fit) -> (centre, 80% low, 80% high), in %
a13e_rows = []                                                                # one table row per group
for arm in (100, 300, 400):                                                   # the three twice-daily arms
    in_arm = np.where(a13_arm == arm, 1.0, 0.0)                               # read the curve at this arm's lesions only
    r, n = int(a13_responded[a13_arm == arm].sum()), int(in_arm.sum())        # responders and patients
    low_obs = beta_dist.ppf(0.025, r, n - r + 1) if r > 0 else 0.0            # exact 95% range: lower end (A14a)
    high_obs = beta_dist.ppf(0.975, r + 1, n - r) if r < n else 1.0           # ... and upper end
    row = {"group": f"{arm} mg BID", "observed": f"{r} of {n} = {100 * r / n:.0f}% ({100 * low_obs:.0f} to {100 * high_obs:.0f})"}   # a new table row for this arm
    a13e_values[(f"{arm} mg BID", "observed")] = (100 * r / n, 100 * low_obs, 100 * high_obs)   # the observed rate and its exact range
    for label, name in A13E_FITS.items():                                     # each weight of the 300 mg arm
        centre, low, high = a13_summary(a13_rates(MAIN_ARM_LEVEL[arm], in_arm), a13_weights[name])   # this fit's rate for the arm
        a13e_values[(f"{arm} mg BID", label)] = (100 * centre, 100 * low, 100 * high)   # this fit's rate for the arm
        row[label] = f"{100 * centre:.0f} ({100 * low:.0f} to {100 * high:.0f})"   # as text for the table
    a13e_rows.append(row)                                                     # add the row
same_lesions = np.where(a13_arm == 300, 0.0, 1.0)                             # the 14 lesions of the 100 mg and 400 mg arms
for group, use_same in [("400 mg QD with food", False), ("400 mg QD with food, same 14 lesions", True)]:   # once daily, read two ways
    row = {"group": group, "observed": "not yet"}                             # no once-daily data before ASH
    for label, name in A13E_FITS.items():                                     # each weight
        rates = a13_rates(MAIN_QD_LEVEL["fed"], same_lesions) if use_same else a13_qd[name]   # once daily, per candidate curve
        centre, low, high = a13_summary(rates, a13_weights[name])             # centre and 80% range
        a13e_values[(group, label)] = (100 * centre, 100 * low, 100 * high)    # this fit's once-daily rate
        row[label] = f"{100 * centre:.0f} ({100 * low:.0f} to {100 * high:.0f})"   # as text for the table
    a13e_rows.append(row)                                                     # add the row
a13e_table = pd.DataFrame(a13e_rows).set_index("group")                       # collect into a table
print("Week-12 response rate (%): observed with its exact 95% range; each fit's centre with its 80% range")   # show what the table holds
display(a13e_table)                                                           # show it

# %%
# ---- PLOT A13.3: each arm and once daily, observed and under the three weights -----------------------------------------------------
plot_legend = ("week-12 response rate for each twice-daily arm and for 400 mg once daily with food. Black: what was "
               "observed (dot = the count, line = its exact 95% range). Coloured: the main report's response curve "
               "with the 300 mg arm's six patients left out (plum, the main report), at half weight (gold) and in full "
               "(grey); dot = centre, line = 80% range of plausible rates, each arm read at its own lesions and blood "
               "level as taken. The more weight the 6 of 6 gets, the higher the curve runs at 300 mg, 400 mg and once "
               "daily; at 100 mg the fits barely differ.")   # the legend, printed under the chart
# Chart type: grouped dot-and-range. Alternatives: the table above; one curve per fit (Plot A13.1).
a13e_groups = ["100 mg BID", "300 mg BID", "400 mg BID", "400 mg QD with food"]   # one column of marks per group
a13e_offsets = {"observed": -0.27, "Left out (A13a)": -0.09, "Half weight (A13c)": 0.09, "Full weight (A13b)": 0.27}   # where each mark sits within its group
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for x, group in enumerate(a13e_groups):                                       # each group
    for label, offset in a13e_offsets.items():                                # observed, then the three fits
        if (group, label) not in a13e_values:                                 # no observed count for once daily yet
            continue                                                           # skip to the next one
        centre, low, high = a13e_values[(group, label)]                       # the mark and its range
        colour = INK if label == "observed" else A13E_COLORS[label]           # black for the observed count
        ax.plot([x + offset] * 2, [low, high], color=colour, linewidth=LINE_WIDTH * 2, solid_capstyle="round")   # the range
        ax.plot(x + offset, centre, MARKER, color=colour, markersize=MARKER_SIZE + 2, markeredgecolor="white",
                markeredgewidth=MARKER_EDGE_WIDTH, zorder=3)                  # the centre
    if group.startswith("400 mg QD"):                                         # write the three forecasts beside them
        for label in A13E_FITS:                                                # each fit's forecast
            ax.text(x + 0.38, a13e_values[(group, label)][0], f"{a13e_values[(group, label)][0]:.0f}%",
                    va="center", ha="left", fontsize=NOTE_SIZE, color=A13E_COLORS[label])   # right of the group, in the fit's colour
ax.axvline(2.5, color=GREY_TONES[3], linewidth=THIN_LINE)                     # twice daily | once daily
for label, colour in [("Observed (exact 95% range)", INK)] + [(label, A13E_COLORS[label]) for label in A13E_FITS]:   # one legend entry per mark
    ax.plot([], [], MARKER, color=colour, label=label)                        # legend entries
ax.set_xticks(range(len(a13e_groups)))                                        # one tick per group
ax.set_xticklabels(["100 mg BID\n(2 of 7)", "300 mg BID\n(6 of 6)", "400 mg BID\n(4 of 7)", "400 mg QD\nwith food"])   # x-axis tick labels
ax.set_xlim(-0.55, 3.75)                                                      # room at the sides and for the labels
ax.set_ylim(0, 105)                                                           # rates (%)
ax.set_ylabel("Week-12 response rate (%)")                                    # y-axis title
ax.set_title("The more weight the 6 of 6 gets, the higher the curve runs above 100 mg")   # chart title
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=4, fontsize=NOTE_SIZE, frameon=False, borderaxespad=0)   # above the chart
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); blood levels from '
               "the main report (Section 3b); the main report's response curve, refitted with the 300 mg arm at three "
               'weights (A13a to A13c)')   # where the data come from, printed under the chart
show_plot("A13.3", plot_legend, plot_source)                                  # draw the chart (and save a copy)

# %% [markdown]
# **What A13e shows.** At 100 mg the three fits agree (30% to 34%), because every fit must explain 2 of 7. More weight on
# the 6 of 6 lifts the curve from there upward: at 300 mg from 60% (left out) to 69% (half) and 75% (full), and at 400 mg
# from 56% to 66% and 73%. So at full weight the curve runs well above the 400 mg arm's 4 of 7 (57%). Once daily, between
# the arms in blood level, goes from 45% to 55% and 62%. Read at the same 14 lesions it goes from 45% to 53% and 58%: of
# the 17 points between left out and full weight, about 13 come from the weight itself, and the other 4 from reading the
# forecast also at the 300 mg arm's small lesions. No fit matches all three arms. Left out, the curve matches 100 mg and
# 400 mg and sits below the 6 of 6; in full, it comes closer to the 6 of 6 but overshoots the 400 mg arm.

# %% [markdown]
# **What Section A13 showed.** The once-daily forecast rests more on the 300 mg arm than on any other single choice in
# the main report. Left out, it is about 45%; at half weight about 55%; in full about 62%. The main report uses the
# lowest of these because the 6 of 6 came from the smallest lesions and management itself does not expect it to hold, so
# it is the more conservative forecast, not a more certain one: the 80% ranges of all fits overlap widely. The ASH data
# on 400 mg once daily will show which is closer.

# %%
# ---- Checks of Section A13 ---------------------------------------------------------------------------------------------------------
assert abs(a13_rate[main_name] - 45) < 2 and abs(a13_rate[all_name] - 62) < 2   # the main report's v25 and v24 numbers
assert a13_rate[main_name] < a13_rate["A13c. 300 mg patients at half weight"] < a13_rate[all_name]   # half weight in between
assert abs(a13_rate["A13d. 50:50 mix of A13a and A13b"] - (a13_rate[main_name] + a13_rate[all_name]) / 2) < 1e-9   # mix = average
for arm in (100, 300, 400):                                                   # the left-out fit gives the main report's arm rates (Plot 3.3a)
    assert round(a13e_values[(f"{arm} mg BID", "Left out (A13a)")][0]) == MAIN_ARM_MODEL[arm][0]   # a check: the run stops here if this is not true
assert all(a13e_values[("300 mg BID", "Left out (A13a)")][0] < a13e_values[("300 mg BID", label)][0]
           for label in ("Half weight (A13c)", "Full weight (A13b)"))           # more weight, higher at 300 mg
quoted = {(group, label): round(a13e_values[(group, label)][0]) for group in ("100 mg BID", "300 mg BID", "400 mg BID", "400 mg QD with food",
          "400 mg QD with food, same 14 lesions") for label in A13E_FITS}      # the numbers in the text above
assert [quoted[("300 mg BID", label)] for label in A13E_FITS] == [60, 69, 75] and [quoted[("400 mg BID", label)] for label in A13E_FITS] == [56, 66, 73]   # a check: the run stops here if this is not true
assert [quoted[("400 mg QD with food", label)] for label in A13E_FITS] == [45, 55, 62]   # a check: the run stops here if this is not true
assert [quoted[("400 mg QD with food, same 14 lesions", label)] for label in A13E_FITS] == [45, 53, 58]   # a check: the run stops here if this is not true
print("Section A13 checks passed.")                                            # reached only if every check above holds
# %% [markdown]
# ## A14. The two kinds of range in the main report's Plot 3.3a (added in version 29)
#
# **The question.** Plot 3.3a of the main report shows two ranges for each Part 1 arm. Beside the observed count (filled
# dot) is the exact 95% range of true rates that the count allows (thick line). Beside the model's rate for that arm (open
# diamond) are the model's 80% and 95% ranges (thick and thin lines). How is each range calculated, and why is the model's
# range so much narrower?
#
# **Why it matters.** The two ranges answer different questions. The observed range asks: which true rates could have
# given this count? The model's range asks: how much do the plausible response curves disagree about this arm's rate? If
# they are read as the same thing, the model looks more certain than it is.
#
# **What this section does.**
#
# * **A14a.** The exact 95% range of a count: what its two ends mean, a worked example (6 of 6), and why the textbook
#   "plus or minus 1.96 standard errors" formula is not used.
# * **A14b.** What "95%" promises: how often an exact range holds the true rate (its coverage), against the textbook
#   formula (Plot A14.1).
# * **A14c.** The model's range for each arm, calculated again here from the A13a fit, step by step.
# * **A14d.** The counts the model expects in each arm, and how likely the observed counts are under the model.
#
# This section uses the A13a fit (the main report's curve, fitted to the 100 mg and 400 mg arms). It changes no other
# result.

# %% [markdown]
# ### A14a. The exact 95% range of an observed count
#
# **The rule.** For r responders out of n patients, the main report (Section 1a) calculates:
#
# * **Lower end:** the true rate at which r or more responders out of n would be seen only 2.5% of the time. Any lower
#   rate makes the count too unlikely. (If r = 0, the lower end is 0.)
# * **Upper end:** the true rate at which r or fewer responders out of n would be seen only 2.5% of the time. Any higher
#   rate makes the count too unlikely. (If r = n, the upper end is 100%.)
#
# Each end leaves out 2.5%, so the range is a 95% range. This is the **Clopper-Pearson** interval. It is called "exact"
# because it uses the binomial distribution (the counts of responders out of n) directly, with no approximation. The
# code uses a short form with the beta distribution, which gives the same two rates:
#
# $$\text{low} = \text{the 2.5th percentile of Beta}(r,\; n-r+1)$$
#
# $$\text{high} = \text{the 97.5th percentile of Beta}(r+1,\; n-r)$$
#
# The code below checks that the two forms agree.
#
# **Toy example: 6 of 6 (the 300 mg arm).** The upper end is 100%, because no count can be above 6 of 6. For the lower
# end: at a true rate p, the chance that all 6 respond is p × p × p × p × p × p = p⁶. Set p⁶ = 0.025 (2.5%) and solve:
# p = 0.025^(1/6) ≈ 0.54. So a true rate as low as 54% still gives 6 of 6 in 2.5% of trials, and the range is 54% to
# 100%. Section A12h has a second toy example (6 of 10) with a chart.
#
# **Why not the textbook formula.** The usual formula is the observed rate plus or minus 1.96 standard errors,
# p̂ ± 1.96 × √(p̂(1 − p̂)/n) (the normal approximation, or "Wald" interval). It treats the count as if it came from a bell
# curve, which is a poor match for 6 or 7 patients. **Toy example:** for 6 of 6, p̂ = 1, so the standard error is 0 and
# the range is "100% to 100%", as if one could be sure that every patient responds. For 2 of 7 the lower end is below
# zero. The exact range has neither problem.

# %%
# ---- A14a: the exact 95% range of each Part 1 arm's count, the check against the binomial tails, and the textbook formula ----
def exact_range(responders, patients, level=0.95):
    """Exact (Clopper-Pearson) range of true rates for a count, as in the main report's Section 1a."""
    tail = (1 - level) / 2                                                       # 2.5% on each side for a 95% range
    low = beta_dist.ppf(tail, responders, patients - responders + 1) if responders > 0 else 0.0           # lower end
    high = beta_dist.ppf(1 - tail, responders + 1, patients - responders) if responders < patients else 1.0   # upper end
    return low, high                                                           # the result


def textbook_range(responders, patients, z=1.96):                              # a small function, used below (what it does is in the next line)
    """The normal-approximation (Wald) range: observed rate plus or minus z standard errors. Not used in the main report."""
    rate = responders / patients                                                 # observed rate
    half_width = z * np.sqrt(rate * (1 - rate) / patients)                       # 1.96 standard errors
    return rate - half_width, rate + half_width                                # the result


# ---- Toy example in code: 6 of 6 ---------------------------------------------------------------------------------------------------
print(f"Toy: 6 of 6 -> lower end 0.025^(1/6) = {0.025 ** (1 / 6):.3f}; exact_range gives {exact_range(6, 6)[0]:.3f}")
print(f"Toy: textbook formula for 6 of 6 -> {textbook_range(6, 6)[0]:.0%} to {textbook_range(6, 6)[1]:.0%}; "   # show the toy's result
      f"for 2 of 7 -> {textbook_range(2, 7)[0]:.0%} to {textbook_range(2, 7)[1]:.0%}")

# ---- The three Part 1 arms -------------------------------------------------------------------------------------------------------------
a14_counts = {arm: (int(a13_responded[a13_arm == arm].sum()), int((a13_arm == arm).sum())) for arm in (100, 300, 400)}   # (r, n)
a14_rows = []                                                                    # one row per arm
for arm, (r, n) in a14_counts.items():                                         # each arm's count
    low, high = exact_range(r, n)                                                # the exact 95% range
    chance_r_or_more_at_low = binom.sf(r - 1, n, low) if r > 0 else np.nan       # should be 2.5% (binomial tail at the lower end)
    chance_r_or_fewer_at_high = binom.cdf(r, n, high) if r < n else np.nan       # should be 2.5% (binomial tail at the upper end)
    wald_low, wald_high = textbook_range(r, n)                                   # the textbook formula, for comparison
    a14_rows.append({"arm": f"{arm} mg BID", "observed": f"{r} of {n}", "observed (%)": 100 * r / n,   # add this row to the list
                     "exact 95%: low (%)": 100 * low, "exact 95%: high (%)": 100 * high,
                     "chance of r or more at the low end (%)": 100 * chance_r_or_more_at_low,
                     "chance of r or fewer at the high end (%)": 100 * chance_r_or_fewer_at_high,
                     "textbook formula: low (%)": 100 * wald_low, "textbook formula: high (%)": 100 * wald_high})
a14_table = pd.DataFrame(a14_rows).set_index("arm")                              # collect into a table
display(a14_table.round(1))                                                      # show it (empty cells: that end is 0% or 100%)

# %% [markdown]
# **Reading the table.** The exact ranges are the ones drawn in Plots 1.1a and 3.3a of the main report: 4% to 71% for
# 2 of 7, 54% to 100% for 6 of 6, 18% to 90% for 4 of 7. At each end, the chance of a count at least as extreme as the one
# seen is 2.5%, which confirms that the beta short form gives the binomial answer. (For 6 of 6 the upper end is 100% by
# definition, so there is no tail to check there: the table shows NaN.) The textbook formula gives a lower end
# below zero for 2 of 7, an upper end above 90% for 4 of 7, and no range at all for 6 of 6.

# %% [markdown]
# ### A14b. What "95%" promises: coverage
#
# **Toy example: repeating the 100 mg arm.** Suppose the true rate on 100 mg is 30%. Treat 7 new patients, count the
# responders, and draw the exact 95% range for that count. Do it again and again. Some repeats give 1 of 7, some 2 of 7,
# some 4 of 7, and each count has its own range. The **coverage** is the share of repeats whose range holds the true 30%.
# A "95% range" is a recipe that should hold the true rate in at least 95% of repeats.
#
# The coverage can be calculated exactly, without simulation. With 7 patients there are only 8 possible counts (0 to 7).
# For each count, take the chance of that count at the true rate (binomial), and add it up over the counts whose range
# holds the true rate. Plot A14.1 does this for every true rate from 0% to 100%, for the exact range and for the textbook
# formula.

# %%
# ---- A14b: coverage of the exact range and of the textbook formula, with 7 patients ------------------------------------------------
COVERAGE_PATIENTS = 7                                                            # the size of the 100 mg and 400 mg arms
true_rates = np.linspace(0.005, 0.995, 199)                                      # true rates to test
possible_counts = np.arange(COVERAGE_PATIENTS + 1)                               # 0 to 7 responders
exact_ends = np.array([exact_range(k, COVERAGE_PATIENTS) for k in possible_counts])        # one (low, high) per count
textbook_ends = np.array([textbook_range(k, COVERAGE_PATIENTS) for k in possible_counts])  # the same for the textbook formula
chance_of_count = binom.pmf(possible_counts[None, :], COVERAGE_PATIENTS, true_rates[:, None])   # rows: true rates; columns: counts


def coverage(ends):                                                            # a small function, used below (what it does is in the next line)
    """Share of repeats whose range holds the true rate, for each true rate (exact, by adding up the chances of the counts)."""
    holds = (ends[None, :, 0] <= true_rates[:, None]) & (true_rates[:, None] <= ends[None, :, 1])   # does each count's range hold it?
    return (chance_of_count * holds).sum(axis=1)                                 # add up the chances of those counts


exact_coverage, textbook_coverage = coverage(exact_ends), coverage(textbook_ends)   # how often each range holds the true rate
print(f"Exact range, 7 patients: coverage at least {exact_coverage.min():.1%} at every true rate; "   # show the result as a sentence
      f"{exact_coverage.mean():.1%} on average over true rates from 0.5% to 99.5%")
print(f"Textbook formula, 7 patients: coverage as low as {textbook_coverage.min():.1%}; "   # show the result as a sentence
      f"{textbook_coverage.mean():.1%} on average; below 95% at {np.mean(textbook_coverage < 0.95):.0%} of the true rates")
print(f"At a true rate of 30%: exact {exact_coverage[np.argmin(abs(true_rates - 0.3))]:.1%}, "   # show the result as a sentence
      f"textbook {textbook_coverage[np.argmin(abs(true_rates - 0.3))]:.1%}")

# %%
# ---- PLOT A14.1: coverage of the exact range and of the textbook formula, with 7 patients --------------------------------------------
plot_legend = ("for each true response rate (x), the share of repeated 7-patient arms whose 95% range holds the true "
               "rate. Plum: the exact (Clopper-Pearson) range used in the main report; grey: the textbook formula "
               "(observed rate plus or minus 1.96 standard errors). Dashed: the promised 95%; a line on or above it "
               "keeps the promise. The lines jump because 7 patients give only 8 possible counts.")   # the legend, printed under the chart
# Chart type: two step-like lines over the true rate. Alternatives: a table of a few true rates.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                          # one chart
ax.plot(true_rates * 100, exact_coverage * 100, color=PLUM, linewidth=LINE_WIDTH,
        label="exact range (main report)")                                       # exact
ax.plot(true_rates * 100, textbook_coverage * 100, color=GREY, linewidth=LINE_WIDTH,
        label="textbook formula")                                                # textbook
ax.axhline(95, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label="promised: 95%")   # the promise
ax.set_xlim(0, 100)                                                              # true rates
ax.set_ylim(0, 102)                                                              # coverage
ax.set_xlabel("True response rate (%)")                                          # x-axis title
ax.set_ylabel("Share of repeats whose range holds it (%)")                       # y-axis title
ax.set_title("The exact range keeps its 95% promise with 7 patients; the textbook formula often does not")   # chart title
ax.legend(loc="lower center", fontsize=NOTE_SIZE)                                # the keys
plot_source = ('Calculation only: the binomial chances of each count out of 7 (no data)')   # where the data come from, printed under the chart
show_plot("A14.1", plot_legend, plot_source)                                                  # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** The exact range never falls below 95% (its lowest is 95.3%), and on average it holds the true rate
# more often than that: 98.7% across true rates, 99.6% at a true rate of 30%. Counts move in whole steps, and the recipe
# must keep its promise at every true rate, so with 7 patients it is wide on purpose. The textbook formula falls below 95%
# at nearly every true rate: 71.5% on average, about 89% at 30%, and as low as 3% near 0% and 100%, where a count of 0 or
# 7 gives a range of zero width. That is why the main report uses the exact range.

# %% [markdown]
# ### A14c. The model's range for each arm
#
# **What the model is.** The main report's response curve (its Section 3b, and A13a here) gives each patient a chance of a
# week-12 response from two inputs: the arm's average blood level (as taken) and the patient's lesion size, through a
# yes/no (logistic) curve. The curve has three numbers: a starting level and two slopes. The fit does not choose one set
# of three numbers. It tries every set on a grid (41 values each, 68,921 candidate curves) and gives each a **weight**: how
# well that curve explains which of the 14 patients in the 100 mg and 400 mg arms responded, times a mild preference for
# flat slopes. Weights add up to 1. (This is a Bayesian fit: the weights are the posterior over the candidate curves.)
#
# **How an arm's model rate is made.** For one candidate curve: take each patient of the arm, calculate that patient's
# chance at the arm's blood level and that patient's lesion size, and average over the arm's patients. That gives one
# rate per candidate curve. Then:
#
# * **Centre (open diamond):** the weighted average of these rates over all candidate curves.
# * **80% range (thick line):** from the rate below which 10% of the weight lies to the rate below which 90% lies.
# * **95% range (thin line):** the same, from 2.5% to 97.5% of the weight.
#
# The main report draws 10,000 curves at random with these weights and reads the same quantities from the draws. Here the
# weights are used exactly, with no random draws, so the numbers can differ from the main report by about one point.
#
# **Toy example: three candidate curves.** Suppose only three curves were possible. For the 100 mg arm they give 20%, 30%
# and 45%, and the fit gives them weights 0.25, 0.50 and 0.25. The centre is 0.25 × 20 + 0.50 × 30 + 0.25 × 45 = 31%.
# The range runs over the rates that carry the weight: here most of the weight is near 30%, and little of it is at 20% or
# 45%. With 68,921 curves the same idea gives a smooth range.

# %%
# ---- Toy example in code: three candidate curves ---------------------------------------------------------------------------------------
toy_rates, toy_weights = np.array([0.20, 0.30, 0.45]), np.array([0.25, 0.50, 0.25])   # three curves' rates and weights
print(f"Toy: centre = {toy_weights @ toy_rates:.1%}")                          # show the toy's result


def weighted_percentile(values, weights, share):                               # a small function, used below (what it does is in the next line)
    """The value below which a given share of the weight lies (the same rule as a13_summary)."""
    order = np.argsort(values)                                                   # values from low to high
    cumulative = np.cumsum(weights[order]) / weights.sum()                       # weight gathered so far
    return values[order][np.searchsorted(cumulative, share)]                     # first value that reaches the share


# ---- A14c: each arm's model rate, per candidate curve of the A13a fit ----------------------------------------------------------------
main_fit_weights = a13_weights[main_name]                                        # A13a: fitted to the 100 mg and 400 mg arms
a14_model_rows, a14_arm_rates = [], {}                                           # table rows; each arm's rate per candidate
for arm, (r, n) in a14_counts.items():                                         # each arm's count
    rates = a13_rates(MAIN_ARM_LEVEL[arm], np.where(a13_arm == arm, 1.0, 0.0))   # one rate per candidate, at this arm's lesions
    a14_arm_rates[arm] = rates                                                   # keep it for A14d
    low, high = exact_range(r, n)                                                # the observed range, for the table
    a14_model_rows.append({                                                    # add this row to the list
        "arm": f"{arm} mg BID", "observed": f"{r} of {n}",
        "observed: exact 95% range (%)": f"{100 * low:.0f} to {100 * high:.0f}",
        "model: centre (%)": 100 * main_fit_weights @ rates,
        "model: 80% range (%)": f"{100 * weighted_percentile(rates, main_fit_weights, 0.10):.0f} to "
                                f"{100 * weighted_percentile(rates, main_fit_weights, 0.90):.0f}",
        "model: 95% range (%)": f"{100 * weighted_percentile(rates, main_fit_weights, 0.025):.0f} to "
                                f"{100 * weighted_percentile(rates, main_fit_weights, 0.975):.0f}",
        "main report (Plot 3.3a)": f"{MAIN_ARM_MODEL[arm][0]}% ({MAIN_ARM_MODEL[arm][1]} to {MAIN_ARM_MODEL[arm][2]})",
        "used in the fit": "yes" if arm != 300 else "no"})
a14_model_table = pd.DataFrame(a14_model_rows).set_index("arm")                  # collect into a table
display(a14_model_table.round(0))                                                # show it

# %% [markdown]
# **Why the model's range is narrower.** Three reasons:
#
# 1. **It pools the arms.** The observed range for 100 mg uses only that arm's 7 patients. The model's rate for 100 mg
#    also depends on the 400 mg arm, because both arms must lie on one smooth curve. Fourteen patients pin the curve down
#    better than seven pin down one count.
# 2. **It uses more information.** Each patient's lesion size and the arm's blood level go into the model; the count
#    uses only "responded or not".
# 3. **It assumes a shape.** Only smooth yes/no curves in log blood level and log lesion size are allowed, with a mild
#    preference for flat slopes. Ruling out other shapes narrows the range. This is an assumption: the narrow range is
#    only as good as the curve. For the 300 mg arm, which is not in the fit, the model's rate is a prediction, and the
#    observed 6 of 6 sits above most of it.
#
# **Two kinds of "range".** The exact range is a **confidence interval**: a recipe that holds the true rate in at least
# 95% of repeats (A14b), using only the count. The model's range is a **credible range**: the spread of the arm's true rate
# across curves weighted by how well they fit, given the model's assumptions and its preference for flat slopes. Both
# describe plausible true rates, but in different senses, so they should not be compared line for line.
#
# **What the model's range is not.** It is a range for the arm's *true* rate. It is not the range of counts that a new
# group of 7 patients would show: a new group adds the luck of which patients respond. A14d adds that luck.

# %% [markdown]
# ### A14d. The counts the model expects, and how likely the observed counts are
#
# **Toy example: the luck of the draw.** Even if the true rate were known to be exactly 60%, 7 patients would not always
# give 4 responders. The binomial distribution gives the chance of each count: 3 to 6 responders cover about 88% of
# trials, and 7 of 7 comes up about 3% of the time.
#
# **For the model.** Each candidate curve gives each patient of an arm a chance of response; the chances differ between
# patients because their lesions differ. For each curve, the chance of each count (0 to n) follows by adding the patients
# one at a time (a "Poisson-binomial" count). Mixing these over the candidate curves, by weight, gives the model's chance
# of each count in the arm: both sources of uncertainty, the curve and the luck of the draw, together. Section 3d of the
# main report does the same for 10 once-daily patients.

# %%
# ---- Toy example in code: the luck of the draw at a true rate of 60%, 7 patients -------------------------------------------------------
print(f"Toy: true rate 60%, 7 patients: 3 to 6 responders in {binom.cdf(6, 7, 0.6) - binom.cdf(2, 7, 0.6):.0%} of trials; "
      f"7 of 7 in {binom.pmf(7, 7, 0.6):.0%}")


def count_chances(patient_chances):                                            # a small function, used below (what it does is in the next line)
    """Chance of 0, 1, ..., n responders when each patient has their own chance (rows: candidate curves; columns: patients)."""
    n_patients = patient_chances.shape[1]                                      # patients in this arm
    chances = np.zeros((patient_chances.shape[0], n_patients + 1))               # one row per candidate curve
    chances[:, 0] = 1.0                                                          # before anyone is counted: 0 responders, for sure
    for j in range(n_patients):                                                  # add the patients one at a time
        c = patient_chances[:, [j]]                                              # this patient's chance, for every curve
        chances = chances * (1 - c) + np.hstack([np.zeros((len(c), 1)), chances[:, :-1]]) * c   # did not / did respond
    return chances                                                             # the result


# ---- A14d: each arm's chance of each count under the A13a fit -----------------------------------------------------------------------
a14_count_rows = []                                                              # one row per arm
for arm, (r, n) in a14_counts.items():                                         # each arm's count
    in_arm = a13_arm == arm                                                      # this arm's patients
    scaled_level = (np.log(MAIN_ARM_LEVEL[arm]) - a13_centre[0]) / a13_spread[0]   # the arm's level on the fitted scale
    scaled_size = (a13_log_volume[in_arm] - a13_centre[1]) / a13_spread[1]       # its patients' lesions on the fitted scale
    patient_chances = 1 / (1 + np.exp(-(a13_grid[:, [0]] + a13_grid[:, [1]] * scaled_level + a13_grid[:, [2]] * scaled_size[None, :])))   # each candidate's chance for each patient in the arm
    chance_of_each_count = main_fit_weights @ count_chances(patient_chances)    # mixed over the candidate curves, by weight
    cumulative = np.cumsum(chance_of_each_count)                                 # chance of that count or fewer
    a14_count_rows.append({                                                    # add this row to the list
        "arm": f"{arm} mg BID", "observed": f"{r} of {n}",
        "model: expected responders": chance_of_each_count @ np.arange(n + 1),
        "model: 80% range of counts": f"{np.searchsorted(cumulative, 0.10)} to {np.searchsorted(cumulative, 0.90)}",
        "chance of the observed count or fewer (%)": 100 * cumulative[r],
        "chance of the observed count or more (%)": 100 * chance_of_each_count[r:].sum()})
    if arm == 300:                                                             # the arm left out of the fit
        chance_six_of_six = chance_of_each_count[n]                              # how likely 6 of 6 is under the model
a14_count_table = pd.DataFrame(a14_count_rows).set_index("arm")                  # collect into a table
display(a14_count_table.round(1))                                                # show it
print(f"Under the model, 6 of 6 on 300 mg has a chance of {chance_six_of_six:.1%}")   # show the result as a sentence

# %% [markdown]
# **Reading the table.** With the luck of the draw added, the model expects 2.1 responders of 7 on 100 mg (80% range of
# counts 0 to 4) and 3.9 of 7 on 400 mg (2 to 6). The counts seen, 2 and 4, are near the middle: in each arm the chance of
# a count at least as low is about 60%, and so is the chance of a count at least as high. On 300 mg the model expects 3.6
# of 6 (2 to 5), and the chance of 6 of 6 is about 6%, even though the model already gives these small lesions a higher
# chance. So the model does not rule out 6 of 6, but finds it unlikely: about a 1-in-16 event.
#
# **What Section A14 showed.** The observed ranges in Plot 3.3a are exact (Clopper-Pearson) 95% ranges: each end is the
# true rate at which a count at least as extreme as the one seen has a 2.5% chance. With 6 or 7 patients they are wide on
# purpose, and they keep their 95% promise where the textbook formula does not. The model's ranges are credible ranges
# across weighted candidate curves: narrower because they pool 14 patients, use lesion size and blood level, and assume a
# smooth curve. They describe the true rate, not the next count. With the luck of the draw added, the counts seen on
# 100 mg and 400 mg sit near the middle of what the model expects. On 300 mg, 6 of 6 has about a 6% chance under the
# model, even after its small lesions are allowed for: it is the arm the curve fits worst, and leaving it out of the fit
# is the conservative choice (A13).

# %%
# ---- Checks of Section A14 -----------------------------------------------------------------------------------------------------------
for arm, (r, n) in a14_counts.items():
    low, high = exact_range(r, n)                                              # the exact 95% range of this count
    if r > 0: assert abs(binom.sf(r - 1, n, low) - 0.025) < 1e-6                 # the beta short form gives the binomial tail
    if r < n: assert abs(binom.cdf(r, n, high) - 0.025) < 1e-6                   # ... at both ends
assert [tuple(round(100 * x) for x in exact_range(*a14_counts[arm])) for arm in (100, 300, 400)] == [(4, 71), (54, 100), (18, 90)]   # a check: the run stops here if this is not true
assert exact_coverage.min() >= 0.95                                              # the exact range keeps its promise
for arm in (100, 300, 400):                                                      # the model's centres match the main report's
    assert abs(100 * main_fit_weights @ a14_arm_rates[arm] - MAIN_ARM_MODEL[arm][0]) < 1.5   # a check: the run stops here if this is not true
print("Section A14 checks passed.")                                            # reached only if every check above holds
# %% [markdown]
# ## A15. Blood level and lesion size together: two maps (added in version 35)
#
# **The question.** The main report's models use two inputs at once: a patient's blood level and the size of their
# lesion. For any pair of the two, what do the models expect at week 12?
#
# **Why it matters.** In Part 1 the two inputs are tangled. The 300 mg arm had the smallest lesions and a high blood level;
# the 100 mg arm had large lesions and a low blood level. A chart with one input on its axis mixes the two effects. Also,
# the once-daily result at ASH will depend on how large the once-daily patients' lesions are, and Relay has not said.
# A map with both inputs shows the two effects side by side, and where once daily sits for any lesion size.
#
# **What this section does.**
#
# * **A15a.** The chance of a week-12 response (a fall of 20% or more), from the main report's response curve (the A13a
#   fit: 100 mg and 400 mg arms, blood level as taken and lesion size). Plot A15.1 and a table along the once-daily line.
# * **A15b.** The week-12 change in lesion volume, from the main report's two-input straight-line fit (its Section 6,
#   Step 3), with each patient's measured change drawn on the same colour scale. Plot A15.2.
#
# **How to read a map of two inputs.** Lesion size runs along the bottom and blood level up the side, both on log scales.
# The colour at each point is the model's answer for that pair. The thin white lines join points with the same answer,
# as lines of equal height do on a hill map.
#
# **Toy example: a line of equal chance.** Suppose that a doubling of blood level adds 10 points to the chance of a
# response, and a lesion ten times as large takes 10 points away. Then a 1 L lesion at 2,000 ng/mL and a 10 L lesion at
# 4,000 ng/mL have the same chance: the larger lesion loses 10 points, and the doubled blood level gives them back. The two
# points lie on one line of equal chance. On the maps below, the lines of equal chance slope up to the right for the same
# reason: a larger lesion needs more drug for the same result.
#
# Each patient is drawn at their arm's average blood level as taken (the main report's Section 3b), because individual
# levels are not public. So the 20 patients sit in three rows. This section changes no other result.

# %% [markdown]
# ### A15a. The chance of a week-12 response
#
# **How the numbers here are made.** The A13a fit gives a weight to each of the 68,921 candidate curves (41 values for each
# of the three coefficients; Section A13). At each point of the map, every candidate curve gives a chance, and the map
# shows their weighted average. This is the curve of the main report, so the once-daily forecast (45%) is this map
# averaged over the 14 lesions of the 100 mg and 400 mg arms along the once-daily line. The weights are used exactly, with
# no random draws.

# %%
# ---- A15a: the chance of a week-12 response at every blood level and lesion size (the A13a fit) -------------------------------
from matplotlib.colors import LinearSegmentedColormap, Normalize            # a colour scale made from the brand's plum tones
A15_LEVELS = np.geomspace(1400, 7000, 90)                                     # blood levels to map (ng/mL)
A15_SIZES = np.geomspace(0.08, 20, 90)                                        # lesion volumes to map (L)
a15_all_weights = a13_weights[main_name]                                      # the main report's curve: the A13a candidate weights
a15_keep = a15_all_weights > a15_all_weights.max() * 1e-9                     # candidates with any real weight (the rest add nothing)
a15_grid = a13_grid[a15_keep]                                                 # their coefficients (a, b_level, b_size), scaled as in A13
a15_weights = a15_all_weights[a15_keep] / a15_all_weights[a15_keep].sum()     # their weights, adding up to 1


def a15_chance_at(level, volumes):                                             # a small function, used below (what it does is in the next line)
    """Weighted average chance of a week-12 response at one blood level, for each lesion volume given (litres)."""
    scaled_level = (np.log(level) - a13_centre[0]) / a13_spread[0]           # the level on the fitted scale (as in A13)
    scaled_size = (np.log10(volumes) - a13_centre[1]) / a13_spread[1]        # the lesions on the fitted scale
    curves = 1 / (1 + np.exp(-(a15_grid[:, [0]] + a15_grid[:, [1]] * scaled_level + a15_grid[:, [2]] * scaled_size[None, :])))   # each candidate's chance for each lesion
    return a15_weights @ curves                                               # one chance per lesion volume


a15_chance = np.array([a15_chance_at(level, A15_SIZES) for level in A15_LEVELS]) * 100   # rows: blood levels; columns: lesion volumes (%)
A15_LABEL_LEVEL = 2600.0                                                      # line labels go at this blood level: no patient sits there


def a15_label_spots(values_along_row, wanted):                                 # a small function, used below (what it does is in the next line)
    """Where each wanted value falls along the label row (lesion volume, blood level), so line labels stay off the dots."""
    order = np.argsort(values_along_row)                                      # np.interp needs rising values
    return [(float(10 ** np.interp(value, values_along_row[order], np.log10(A15_SIZES)[order])), A15_LABEL_LEVEL)
            for value in wanted if values_along_row.min() <= value <= values_along_row.max()]   # only lines that cross the row

# ---- Along the once-daily line: the chance for a few lesion sizes ----------------------------------------------------------------
a15_qd_rows = []                                                              # one row per lesion size
for volume in [0.1, 0.2, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0]:                           # lesion volumes (L)
    a15_qd_rows.append({"lesion volume (L)": volume,                           # add this row to the list
                        "400 mg QD with food (%)": a15_chance_at(MAIN_QD_LEVEL["fed"], np.array([volume]))[0] * 100,
                        "100 mg BID (%)": a15_chance_at(MAIN_ARM_LEVEL[100], np.array([volume]))[0] * 100,
                        "300 mg BID (%)": a15_chance_at(MAIN_ARM_LEVEL[300], np.array([volume]))[0] * 100,
                        "400 mg BID, as taken (%)": a15_chance_at(MAIN_ARM_LEVEL[400], np.array([volume]))[0] * 100})
a15_qd_table = pd.DataFrame(a15_qd_rows).set_index("lesion volume (L)")      # collect into a table
display(a15_qd_table.round(0))                                                # show it
fit_lesions = 10 ** a13_log_volume[a13_arm != 300]                            # the 14 lesions of the 100 mg and 400 mg arms
a15_forecast = a15_chance_at(MAIN_QD_LEVEL["fed"], fit_lesions).mean() * 100  # the once-daily forecast, from the map
print(f"Once daily with food, averaged over the 14 fitted lesions: {a15_forecast:.1f}% "   # show the result as a sentence
      f"(Section A13a: {a13_summary(a13_qd[main_name], a13_weights[main_name])[0] * 100:.1f}%)")

# %%
# ---- PLOT A15.1: the chance of a week-12 response, by blood level and lesion size ----------------------------------------------
plot_legend = ("the chance of a week-12 response (a fall of 20% or more) from the main report's response curve (the A13a "
               "fit), for every pair of starting lesion volume (horizontal axis, log scale) and average blood level "
               "(vertical axis, log scale). Darker = higher chance; the white lines join pairs with the same chance. "
               "Dots are the 20 scanned patients at their arm's blood level as taken: filled = responded at week 12, "
               "open = did not; squares are the 300 mg arm, which the curve does not use. The dashed teal line is 400 mg "
               "once daily with food: along it the chance falls from about 62% for a 0.2 L lesion to about 30% for a 3 L "
               "lesion.")   # the legend, printed under the chart
# Chart type: a colour map with lines of equal chance. Alternatives: one curve per lesion size (A13); a 3D surface (harder to read).
A15_CMAP = LinearSegmentedColormap.from_list("plum_scale", ["#F4EFF3"] + PLUM_TONES[::-1][1:])   # pale = low, Velvet Plum = high
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
sizes_mesh, levels_mesh = np.meshgrid(A15_SIZES, A15_LEVELS)                  # every pair on the map
colours = ax.pcolormesh(sizes_mesh, levels_mesh, a15_chance, cmap=A15_CMAP, vmin=0, vmax=100, shading="auto", rasterized=True)   # the colour
lines = ax.contour(sizes_mesh, levels_mesh, a15_chance, levels=[20, 30, 40, 50, 60, 70, 80], colors="white", linewidths=0.6)   # equal chance
label_row = a15_chance[np.argmin(np.abs(A15_LEVELS - A15_LABEL_LEVEL))]   # the chances along the label row
ax.clabel(lines, fmt=lambda value: f"{value:.0f}%", fontsize=NOTE_SIZE, inline=True,
          manual=a15_label_spots(label_row, lines.levels))           # label each line, away from the dots
a15_patient_level = np.array([MAIN_ARM_LEVEL[arm] for arm in a13_arm])        # each patient at their arm's level
a15_patient_size = 10 ** a13_log_volume                                       # each patient's lesion volume (L)
for arm in (100, 300, 400):                                                   # one marker shape per group
    shape = "s" if arm == 300 else MARKER                                     # squares: the arm left out of the fit
    yes, no = (a13_arm == arm) & a13_responded, (a13_arm == arm) & ~a13_responded   # responders and non-responders in this arm
    ax.scatter(a15_patient_size[yes], a15_patient_level[yes], marker=shape, s=60, color=INK, edgecolors="white", linewidths=1.0, zorder=3)   # dots
    ax.scatter(a15_patient_size[no], a15_patient_level[no], marker=shape, s=60, facecolors="white", edgecolors=INK, linewidths=1.2, zorder=3)   # dots
ax.scatter([], [], marker=MARKER, s=50, color=INK, label="Responded at week 12")   # legend entries
ax.scatter([], [], marker=MARKER, s=50, facecolors="white", edgecolors=INK, label="Did not respond")   # dots
ax.scatter([], [], marker="s", s=50, facecolors="white", edgecolors=INK, label="Square: 300 mg arm (not in the fit)")   # dots
ax.axhline(MAIN_QD_LEVEL["fed"], color=COLOR_QD_FED, linestyle=REFERENCE_STYLE, linewidth=1.6)   # once daily with food
ax.text(21.5, MAIN_QD_LEVEL["fed"], "400 mg QD\nwith food", va="center", ha="left", fontsize=NOTE_SIZE, color=COLOR_QD_FED)   # a label written on the chart
for arm in (100, 300, 400):                                                   # name each row of patients
    ax.text(21.5, MAIN_ARM_LEVEL[arm], f"{arm} mg BID", va="center", ha="left", fontsize=NOTE_SIZE, color=INK)   # a label written on the chart
ax.set_xscale("log")                                                          # lesion volume: log scale
ax.set_yscale("log")                                                          # blood level: log scale
ax.set_xticks([0.1, 0.3, 1, 3, 10])                                           # readable ticks
ax.set_xticklabels(["0.1 L", "0.3 L", "1 L", "3 L", "10 L"])                   # x-axis tick labels
ax.set_yticks([1500, 2000, 3000, 4000, 6000])                                  # where the y-axis ticks go
ax.set_yticklabels(["1,500", "2,000", "3,000", "4,000", "6,000"])              # y-axis tick labels
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.yaxis.set_minor_formatter(plt.NullFormatter())                              # no labels on the small in-between ticks
ax.set_xlim(0.08, 20)                                                         # the mapped range
ax.set_ylim(1400, 7000)                                                        # y-axis range
ax.grid(False)                                                                # the colour carries the values
ax.set_xlabel("Starting lesion volume (log scale)")                           # x-axis title
ax.set_ylabel("Average blood level (ng/mL, log scale)")                       # y-axis title
ax.set_title("Chance of a week-12 response: larger lesions need more drug")   # chart title
ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=3, fontsize=NOTE_SIZE, frameon=False, borderaxespad=0)   # above the map
colour_bar = fig.colorbar(colours, ax=ax, pad=0.13, fraction=0.04)            # the colour scale
colour_bar.set_label("Chance of a week-12 response (%)")                       # the colour scale's title
colour_bar.ax.tick_params(labelsize=NOTE_SIZE)                                 # its tick size
plot_source = ("The main report's response curve (its Section 3b), refitted here as A13a: fitted to the 100 mg and 400 mg "
               'arms of Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); blood levels '
               'as taken from Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food) and '
               'slide 16 (dose intensity)')   # where the data come from, printed under the chart
show_plot("A15.1", plot_legend, plot_source)                                  # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** The lines of equal chance slope up to the right: a larger lesion needs more drug for the same chance.
# Along the once-daily line the chance falls from about 62% for a 0.2 L lesion to about 42% for a 1 L lesion and about
# 30% for a 3 L lesion (table above). The forecast of 45% is this line averaged over the 14 lesions of the 100 mg and
# 400 mg arms. If the once-daily patients have smaller lesions than those, their rate should be higher; if larger, lower.
# The 300 mg arm's six squares, all responders, sit in the dark top-left corner (small lesions, high blood level), where
# the curve gives a high chance. So its 6 of 6 is less surprising on this map than in a chart of blood level alone.

# %% [markdown]
# ### A15b. The week-12 change in lesion volume
#
# **How the numbers here are made.** This is the main report's two-input straight-line fit (its Section 6, Step 3), done
# again here on the 20 patients:
#
# change = c + b_level × (doublings of blood level above the once-daily level) + b_size × (tenfolds of lesion size)
#
# The three numbers c, b_level and b_size are the **least-squares** values: those that make the sum of the squared misses
# (measured minus fitted change) as small as possible.
#
# **Toy example: least squares.** Three points at x = 1, 2 and 3 have y = 1, 3 and 4. The line y = -0.33 + 1.5 x misses
# them by -0.17, +0.33 and -0.17; the squared misses add up to 0.17, and no other straight line does better. The real fit
# does the same with two inputs instead of one (the code checks the toy). The map shows the fitted change for every pair. Each patient's dot
# is filled with their **measured** change on the same colour scale. So a dot that blends into its background is a good
# fit, and a dot that stands out is a miss: lighter than the background means less shrinkage than fitted, darker means
# more. The main report (Section 6) shows the same fit as a scatter with each patient moved to the once-daily level
# ("restated"); this map shows it with nothing moved.

# %%
# ---- A15b: the two-input straight-line fit (the main report's Section 6) -------------------------------------------------------
toy_slope, toy_intercept = np.polyfit([1, 2, 3], [1, 3, 4], 1)              # toy: the least-squares line through three points
print(f"Toy: least-squares line y = {toy_intercept:.2f} + {toy_slope:.2f} x")   # show the toy's result
a15_change = a13_patients["W12"].values                                       # measured week-12 change (%)
a15_doublings = np.log2(a15_patient_level / MAIN_QD_LEVEL["fed"])            # doublings of blood level above once daily
a15_columns = np.column_stack([np.ones(len(a15_change)), a15_doublings, a13_log_volume])   # a 1 (for c), then the two inputs
a15_c, a15_b_level, a15_b_size = np.linalg.lstsq(a15_columns, a15_change, rcond=None)[0]   # least squares
print(f"Fit: change = {a15_c:+.1f}% {a15_b_level:+.1f} per doubling of blood level {a15_b_size:+.1f} per tenfold larger lesion "   # show the result as a sentence
      f"(main report, Section 6: {MAIN_SIZE_LEVEL_FIT[0]:+.1f} and {MAIN_SIZE_LEVEL_FIT[1]:+.1f})")
a15_fitted = a15_columns @ np.array([a15_c, a15_b_level, a15_b_size])        # each patient's fitted change
a15_misses = pd.DataFrame({"patient": a13_patients["ID"], "arm": a13_arm, "measured (%)": a15_change,
                           "fitted (%)": a15_fitted, "miss (%)": a15_change - a15_fitted})   # each patient's measured and fitted change, and the miss
print("Average miss by arm (measured minus fitted, points; negative = more shrinkage than fitted):",   # show the result as a sentence
      {arm: round(float(a15_misses.loc[a15_misses['arm'] == arm, 'miss (%)'].mean()), 1) for arm in (100, 300, 400)})
a15_change_map = (a15_c + a15_b_level * np.log2(levels_mesh / MAIN_QD_LEVEL["fed"])
                  + a15_b_size * np.log10(sizes_mesh))                        # fitted change at every pair (%)

# %%
# ---- PLOT A15.2: the fitted week-12 change, by blood level and lesion size, with each patient's measured change ---------------------
plot_legend = ("the week-12 change in lesion volume from the main report's two-input straight-line fit (Section 6), for "
               "every pair of starting lesion volume (horizontal axis, log scale) and average blood level (vertical axis, "
               "log scale). Darker = more shrinkage; the white lines join pairs with the same fitted change, and the dark "
               "line is -20%, the response line. Each dot is a scanned patient at their arm's blood level as taken, filled "
               "with their measured change on the same colour scale: a dot lighter than its background shrank less than "
               "fitted, a darker one more. The dashed teal line is 400 mg once daily with food.")   # the legend, printed under the chart
# Chart type: a colour map with the patients drawn on the same scale. Alternatives: fitted lines per arm over the raw scatter.
A15_CHANGE_CMAP = A15_CMAP.reversed()                                         # dark = more shrinkage (more negative)
change_scale = Normalize(vmin=-70, vmax=10)                                   # the colour range (%)
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
colours = ax.pcolormesh(sizes_mesh, levels_mesh, a15_change_map, cmap=A15_CHANGE_CMAP, norm=change_scale, shading="auto", rasterized=True)   # the colour: fitted change at every pair
lines = ax.contour(sizes_mesh, levels_mesh, a15_change_map, levels=[-50, -40, -30, -10, 0], colors="white",
                   linewidths=0.6, linestyles="solid")                        # equal fitted change
label_row = a15_change_map[np.argmin(np.abs(A15_LEVELS - A15_LABEL_LEVEL))]   # the fitted changes along the label row
ax.clabel(lines, fmt=lambda value: f"{value:.0f}%", fontsize=NOTE_SIZE, inline=True,
          manual=a15_label_spots(label_row, lines.levels))           # label each line, away from the dots
response_line = ax.contour(sizes_mesh, levels_mesh, a15_change_map, levels=[-20], colors=[INK], linewidths=1.4, linestyles="solid")   # the response line, -20%
ax.clabel(response_line, fmt=lambda value: "-20%: response", fontsize=NOTE_SIZE, inline=True,
          manual=a15_label_spots(label_row, [-20]))                  # name the response line
ax.scatter(a15_patient_size, a15_patient_level, c=a15_change, cmap=A15_CHANGE_CMAP, norm=change_scale, s=70,
           edgecolors=INK, linewidths=1.0, zorder=3)                          # each patient, filled with their measured change
ax.axhline(MAIN_QD_LEVEL["fed"], color=COLOR_QD_FED, linestyle=REFERENCE_STYLE, linewidth=1.6)   # once daily with food
ax.text(21.5, MAIN_QD_LEVEL["fed"], "400 mg QD\nwith food", va="center", ha="left", fontsize=NOTE_SIZE, color=COLOR_QD_FED)   # a label written on the chart
for arm in (100, 300, 400):                                                   # name each row of patients
    ax.text(21.5, MAIN_ARM_LEVEL[arm], f"{arm} mg BID", va="center", ha="left", fontsize=NOTE_SIZE, color=INK)   # a label written on the chart
ax.set_xscale("log")                                                          # lesion volume: log scale
ax.set_yscale("log")                                                          # blood level: log scale
ax.set_xticks([0.1, 0.3, 1, 3, 10])                                           # readable ticks
ax.set_xticklabels(["0.1 L", "0.3 L", "1 L", "3 L", "10 L"])                   # x-axis tick labels
ax.set_yticks([1500, 2000, 3000, 4000, 6000])                                  # where the y-axis ticks go
ax.set_yticklabels(["1,500", "2,000", "3,000", "4,000", "6,000"])              # y-axis tick labels
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.yaxis.set_minor_formatter(plt.NullFormatter())                              # no labels on the small in-between ticks
ax.set_xlim(0.08, 20)                                                         # the mapped range
ax.set_ylim(1400, 7000)                                                        # y-axis range
ax.grid(False)                                                                # the colour carries the values
ax.set_xlabel("Starting lesion volume (log scale)")                           # x-axis title
ax.set_ylabel("Average blood level (ng/mL, log scale)")                       # y-axis title
ax.set_title("Fitted week-12 change, with each patient's measured change on the same scale")   # chart title
colour_bar = fig.colorbar(colours, ax=ax, pad=0.13, fraction=0.04)            # the colour scale
colour_bar.set_label("Week-12 change in lesion volume (%)")                    # the colour scale's title
colour_bar.ax.tick_params(labelsize=NOTE_SIZE)                                 # its tick size
plot_source = ("The main report's two-input fit (its Section 6), on Sisk et al., ISSVA 2026, late-breaking presentation, "
               'slide 7 (per-patient table); blood levels as taken from Relay, Vascular Anomalies Update, May 2026, '
               'slide 11 (day-15 blood levels, with food) and slide 16 (dose intensity)')   # where the data come from, printed under the chart
show_plot("A15.2", plot_legend, plot_source)                                  # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** The fitted change gets deeper towards small lesions and high blood levels (top left), and the -20%
# response line crosses the once-daily line at a lesion of about 2.6 L: below that size the straight-line fit expects a
# response on once daily. Most dots blend into their background, but the misses follow the arms. The 300 mg dots are
# mostly darker than their background (more shrinkage than fitted, about 9 points on average), and several 400 mg dots
# are much lighter (less shrinkage than fitted, about 6 points on average). That is the same pattern as the main report's
# Plot 3.3a and the 6 of 6: the arms do not line up on blood level alone, and with 6 or 7 patients per arm this may be
# chance.
#
# **What Section A15 showed.** Both models say the same thing in two ways: a larger lesion needs more drug for the same
# result, so lesion size and blood level must be read together. Along the once-daily line the response chance falls from
# about 62% for a 0.2 L lesion to about 30% for a 3 L lesion, so the lesion sizes of the once-daily patients will move the
# ASH result as much as the blood level does. The patients' misses follow the arms: the 300 mg arm did better than its
# blood level and lesions predict, and the 400 mg arm worse.

# %%
# ---- Checks of Section A15 -----------------------------------------------------------------------------------------------------------
assert abs(a15_forecast - a13_summary(a13_qd[main_name], a13_weights[main_name])[0] * 100) < 0.05   # the map gives the A13a forecast
assert round(a15_forecast) == 45                                                # ... which is the main report's 45%
assert (round(a15_b_level, 1), round(a15_b_size, 1)) == MAIN_SIZE_LEVEL_FIT     # the main report's two-input fit
qd_row = a15_qd_table["400 mg QD with food (%)"]                               # the once-daily column of the table
assert (round(qd_row[0.2]), round(qd_row[1.0]), round(qd_row[3.0])) == (62, 42, 30)   # numbers in the text
miss_by_arm = a15_misses.groupby("arm")["miss (%)"].mean()                     # average miss per arm
assert round(miss_by_arm[300]) == -9 and round(miss_by_arm[400]) == 6           # the arm misses quoted in the text
crossing = 10 ** ((-20 - a15_c) / a15_b_size)                                 # lesion (L) where the once-daily line reaches -20%
assert abs(crossing - 2.6) < 0.1                                                # "about 2.6 L" in the text
print(f"Section A15 checks passed (once-daily line reaches -20% at a {crossing:.1f} L lesion).")   # show the check

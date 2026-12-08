# %% [markdown]
# # How the zovegalisib PK/PD model is built: a step-by-step teaching notebook
#
# **What this notebook is.** The main report (version 39) forecasts the week-12 response rate of zovegalisib 400 mg once
# daily. This notebook builds that model again from the start, one step at a time. Each step shows the data that go in,
# the maths written out in full, a small toy example with round numbers, the code, the numbers that come out, and one
# chart. The notebook holds all its own data. It does not need the main report to run.
#
# **What you will learn.** How a blood-level curve is made from a few published readings; how doses add up to a steady
# state; how a once-daily day is rebuilt from twice-daily data; how patients differ; how the level turns into target
# inhibition; and how 14 patients' yes/no results turn into a response curve and a forecast with a range.
#
# **How to use it.** Run the cells from top to bottom (in Positron, VS Code or Jupyter: *Run All*), or one at a time and
# read the text between them. Every line of code has a comment that says what it does. Each chart is saved at 300 dots
# per inch as PNG and as PDF in the folder `figures_teaching`; its title, legend and source are printed under it. Each
# number in the text was written from a run of this code. Checks (`assert` lines) stop the run if a change moves a number
# that the text quotes. Change a setting in Section 0 and run again to see what it does (the checks will then stop the
# run; delete them, or set `CHECK_NUMBERS = False`).
#
# **The chain of steps.** The model is a chain. Each step uses the result of the step before it.
#
# | Part | Step | What it makes | Main result |
# |---|---|---|---|
# | A. PK: what the body does to the drug | 1 | A 24-hour level curve from Relay's twice-daily readings | 100 / 300 / 400 mg average 1,738 / 4,663 / 7,181 ng/mL |
# | | 2 | The shape of one dose, from healthy volunteers | Half-life about 23 hours |
# | | 3 | Doses that add up: build-up and steady state | Steady state after about 5 days |
# | | 4 | One day on 400 mg once daily, rebuilt from 400 mg twice daily | Average 3,591 ng/mL with food |
# | | 5 | Food and the share of the dose actually taken | Fasted 2,394; 400 mg twice daily as taken 5,530 |
# | | 6 | Level against dose | Once daily = about 212 mg twice daily |
# | | 7 | 10,000 virtual patients who differ by 30% | Once daily: 16 hours a day above IC80, on average |
# | B. PD: what the drug does to the body | 8 | Target inhibition from the level | IC80 = 4 x IC50; once daily: 82% of the maximum |
# | C. Exposure-response | 9 | The 20 patients' week-12 results | 2 of 7, 6 of 6, 4 of 7 |
# | | 10 | Two inputs on one common scale | z-scores |
# | | 11 | The S-curve: chance, odds and log-odds | p = 1 / (1 + e^-score) |
# | | 12 | How well one candidate curve fits 14 patients | The likelihood |
# | | 13 | A mild preference for flatter curves | The prior |
# | | 14 | All 68,921 candidate curves, weighed | Best curve (a, b, c) = (-0.2, 0.4, -0.6) |
# | | 15 | 20,000 plausible curves, drawn by weight | A band of curves |
# | | 16 | The once-daily forecast | 44.8% (80% range 28% to 62%) |
# | | 17 | From a rate to a count of responders at ASH | 9 scanned: 2 to 6 responders |
# | D. The same tools for side effects | 18 | Chance of a dose reduction | Once daily about 29% |
#
# **Words used.** *Level* or *exposure*: the drug concentration in plasma (ng/mL). *BID*: twice daily. *QD*: once daily.
# *Fed*: taken with food. *IC80*: the level that gives 80% of the maximum target inhibition (Relay's line: 2,980 ng/mL).
# *Response*: the lesion volume falls by 20% or more on MRI at week 12.

# %% [markdown]
# ## 0. Setup
#
# This cell loads the libraries and sets every number that the model assumes, each with its source. It also sets the
# look of the charts. It changes no result by itself.

# %%
# ---- Libraries ----------------------------------------------------------------------------------------------------------------
import io                                                                     # reads a table that is typed in as text
import os                                                                     # files and folders
import itertools                                                              # lists every combination of a few values (the grid)
import numpy as np                                                            # numbers and arrays (whole columns at once)
import pandas as pd                                                           # tables with named columns
import matplotlib                                                             # the charting library
import matplotlib.pyplot as plt                                               # its drawing commands (figures, axes, lines)
from matplotlib.colors import LinearSegmentedColormap                         # a colour scale from white to plum (for the heat map)
from matplotlib.patches import Patch                                          # a coloured box for a legend entry
from matplotlib.ticker import StrMethodFormatter                              # axis numbers with thousands commas (2,000)
from scipy.stats import norm, binom                                           # the normal (bell-curve) and binomial distributions
from scipy.optimize import curve_fit, minimize                                # fits a curve to points; finds the lowest point of a function
from math import comb                                                         # "n choose k": the number of ways to pick k of n
from PIL import Image as PictureFile                                          # reads and shrinks pictures (Pillow comes with matplotlib)

try:                                                                          # find out whether this runs in a notebook
    notebook_shell = get_ipython()                                            # this name exists only inside IPython / Jupyter
    from IPython.display import display, Markdown                             # tables and formatted text under a cell
    from IPython.display import Image as ShowPicture                          # shows a picture under a cell
except NameError:                                                             # get_ipython is missing: a plain "python file.py"
    notebook_shell = None                                                     # remember that there is no notebook
    display = print                                                           # tables are then printed as plain text

# ---- Model settings: the same values as the main report (version 39), Section 0a --------------------------------------------
IC80, IC50 = 2980.0, 745.0                   # ng/mL: Relay's IC80 and IC50 lines (May 2026 deck, slide 11)
FOOD_EFFECT = 1.5                            # level with food / level without food (Relay: 600 mg fasted gives the same as 400 mg fed)
DOSE_TAKEN = {100: 1.00, 300: 0.99, 400: 0.77}   # median share of the planned dose actually taken, by twice-daily arm (slide 16)
DOSE_TAKEN_QD = 1.0                          # 400 mg once daily: assumed taken in full
CV_EXPOSURE = 0.30                           # how much the level differs between patients (coefficient of variation)
N_VIRTUAL = 10000                            # virtual patients per regimen
RESPONSE_CUT = -20                           # a response: the lesion volume falls by 20% or more
FIT_ARMS = (100, 400)                        # the arms that the response curve is fitted to (300 mg is left out: Step 9)
GRID_POINTS = 41                             # candidate values tried for each coefficient of the response curve
GRID_LOW, GRID_HIGH = -4.0, 4.0              # the lowest and highest candidate value
SLOPE_PRIOR = 1.5                            # how far from zero a slope may plausibly be (in scaled units)
N_DRAWS = 20000                              # plausible response curves drawn by weight
SEED = 2608                                  # random seed: the same seed gives the same numbers on every run
N_AT_ASH = 9                                 # about 9 once-daily patients with a scan at the ASH data cut (main report, Section 3h)
SAFETY_PATIENTS = {100: 11, 300: 11, 400: 10}   # patients in the side-effect table, by twice-daily arm (slide 16)
DOSE_CUTS = {100: 1, 300: 4, 400: 7}         # patients whose dose was reduced for a side effect, by arm (slide 16)
CHECK_NUMBERS = True                         # stop the run if a number quoted in the text changes
rng = np.random.default_rng(SEED)            # the random-number stream of the model

# ---- Chart style: brand colours and fonts (the same look as the main report) ---------------------------------------------------
PLUM, GOLD, TEAL, SIENNA = "#442142", "#B4A87D", "#3F8373", "#A34726"          # Velvet Plum, Stone Gold, Verdigris Teal, Burnt Sienna
PLUM_TONES = ["#442142", "#5F3A58", "#8A6E84", "#B7A6B6", "#D7CED7"]          # plum shades, darkest first
ARM_COLOR = {100: PLUM_TONES[3], 300: PLUM_TONES[2], 400: PLUM_TONES[0]}      # twice-daily arms: darker = higher dose
INK, INK_SOFT, GREY, LIGHT, PALE = "#000000", "#585858", "#8F8F8F", "#BFBFBF", "#DDDEDF"   # text, notes, background data, lines, grid
FONT_FOLDER, CHART_FONT = "fonts", "Roboto Condensed"                         # brand font files, next to the notebook
FIG_WIDTH, FIG_HEIGHT = 6.5, 3.7                                              # inches: the size at which a chart is pasted
FIGURE_FOLDER = "figures_teaching"                                            # where the PNG (300 dpi) and PDF copies go
CHART_COLOURS = 256                                                           # colours kept in each chart on screen (a smaller notebook file)
SOURCE_FOLDER, SOURCE_WIDTH, SOURCE_COLOURS = "sources", 1000, 64             # source screenshots: folder, largest width, colours kept
from matplotlib import font_manager                                           # matplotlib's list of the fonts it can use
if os.path.isdir(FONT_FOLDER):                                                # load the brand fonts shipped with the notebook
    for file_name in sorted(os.listdir(FONT_FOLDER)):                         # every file in the fonts folder
        if file_name.lower().endswith((".ttf", ".otf")):                      # font files only (not the licence texts)
            font_manager.fontManager.addfont(os.path.join(FONT_FOLDER, file_name))   # make the font known to matplotlib
known_fonts = {font.name for font in font_manager.fontManager.ttflist}        # every font matplotlib can now use
chart_fonts = [name for name in [CHART_FONT, "Segoe UI", "Arial", "DejaVu Sans"] if name in known_fonts] or ["sans-serif"]   # first one found
plt.rcParams.update({                                                         # the look of every chart, set once
    "figure.figsize": (FIG_WIDTH, FIG_HEIGHT), "figure.dpi": 120, "savefig.dpi": 300,   # 120 dpi on screen; 300 dpi files
    "font.family": chart_fonts, "font.size": 7, "axes.labelsize": 8, "legend.fontsize": 7,   # brand font; text sizes in points
    "axes.labelcolor": INK_SOFT, "xtick.color": INK_SOFT, "ytick.color": INK_SOFT,   # axis titles and numbers in dark grey
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": LIGHT, "axes.linewidth": 0.6,   # open frame
    "axes.grid": True, "grid.color": PALE, "grid.linewidth": 0.5, "axes.axisbelow": True,   # pale gridlines behind the data
    "legend.frameon": False, "lines.linewidth": 1.5, "lines.markersize": 5,   # legends without a box; line and dot sizes
    "lines.markeredgecolor": "white", "lines.markeredgewidth": 0.8,           # a thin white ring around every dot
    "figure.constrained_layout.use": True, "pdf.fonttype": 42,                # tidy spacing; text in PDFs stays editable
})
pd.set_option("display.width", 200)                                           # wide tables print on one line
pd.set_option("display.max_columns", 30)                                      # show every column
pd.set_option("display.max_colwidth", 120)                                    # show long text in full


def show_figure(number, title, legend, source=None):                         # a small function, used below (what it does is in the next line)
    """Save the chart (PNG at 300 dpi and PDF), show it, and print its title, legend and source as text under it."""
    os.makedirs(FIGURE_FOLDER, exist_ok=True)                                 # make the figures folder the first time
    for file_type in ["png", "pdf"]:                                          # one copy per file type
        plt.savefig(os.path.join(FIGURE_FOLDER, f"figure_{number}.{file_type}"), bbox_inches="tight")   # trimmed to the chart
    if notebook_shell is not None and CHART_COLOURS:                          # in a notebook: a smaller picture on screen
        png_file = io.BytesIO()                                               # a file in memory
        plt.savefig(png_file, format="png", dpi=120, bbox_inches="tight")     # the chart as a PNG at screen sharpness
        picture = PictureFile.open(png_file).convert("RGB").quantize(colors=CHART_COLOURS)   # keep only the most used colours
        png_file = io.BytesIO()                                               # a fresh file in memory
        picture.save(png_file, format="PNG", optimize=True)                   # the smaller PNG
        display(ShowPicture(data=png_file.getvalue(), format="png"))          # show it under the cell
    else:                                                                     # a plain script:
        plt.show()                                                            # draw it the usual way (a window, if there is a screen)
    plt.close("all")                                                          # free the memory
    caption = f"**Figure {number}.** {title.rstrip('.')}. {legend}"           # title and legend as one caption
    if source:                                                                # the source, on its own line
        caption += f"\n\nSource: {source.rstrip('.')}."                       # added after a blank line
    if notebook_shell is not None:                                            # in a notebook: formatted text
        display(Markdown(caption))                                            # show the caption under the chart
    else:                                                                     # as a plain script:
        print(caption.replace("**", "").replace("\n\n", "\n"))                # print it as plain text


def show_source(file_name, caption):                                         # a small function, used below (what it does is in the next line)
    """Show a screenshot of a source document (from the 'sources' folder) as a small PNG picture, with its caption."""
    path = os.path.join(SOURCE_FOLDER, file_name)                             # where the picture should be
    if notebook_shell is None or not os.path.exists(path):                    # a plain script, or the picture is missing:
        return                                                                # show nothing
    picture = PictureFile.open(path).convert("RGB")                           # the screenshot, as red-green-blue pixels
    if picture.width > SOURCE_WIDTH:                                          # wider than we want on screen:
        new_height = round(picture.height * SOURCE_WIDTH / picture.width)     # the height that keeps its shape
        picture = picture.resize((SOURCE_WIDTH, new_height), PictureFile.LANCZOS)   # shrink it (LANCZOS keeps text sharp)
    picture = picture.quantize(colors=SOURCE_COLOURS)                         # keep only the most used colours: a much smaller file
    png_file = io.BytesIO()                                                   # a file in memory
    picture.save(png_file, format="PNG", optimize=True)                       # write the picture into it as a PNG
    display(ShowPicture(data=png_file.getvalue(), format="png"))              # show it (every notebook app shows PNG pictures)
    print(caption)                                                            # its caption underneath


def check(condition, what):                                                  # a small function, used below (what it does is in the next line)
    """Stop the run if a number quoted in the text has changed (only when CHECK_NUMBERS is True)."""
    if CHECK_NUMBERS:                                                         # checks are switched on
        assert condition, f"A number quoted in the text has changed: {what}"  # stop, and say which number


print(f"Chart font: {chart_fonts[0]}; figures are saved in the folder {FIGURE_FOLDER}, next to this notebook")   # where to find the files

# %% [markdown]
# ---
# # Part A. PK: what the body does to the drug
#
# PK (pharmacokinetics) describes the drug level in the blood over time: how it rises after a dose, how it falls, and
# how doses add up. Part A ends with one 24-hour level curve for each regimen, and with 10,000 virtual patients per
# regimen.

# %% [markdown]
# ## Step 1. The measured twice-daily day
#
# **The data.** Relay measured the plasma level on day 15 of twice-daily dosing with food, at 0, 1, 2, 4, 6, 8 and 12
# hours after the morning dose (6, 6 and 7 patients on 100, 300 and 400 mg; May 2026 deck, slide 11). The chart on the
# slide shows the mean and one standard deviation (SD) above it. We read the numbers off the chart.
#
# **The problem.** We have 7 readings. We need the level at every moment of the day, to take averages and to count the
# hours above IC80.
#
# **The maths: a straight line between two readings (linear interpolation).** Between the reading $C_k$ at hour $t_k$
# and the next reading $C_{k+1}$ at hour $t_{k+1}$:
#
# $$C(t) = C_k + \left(C_{k+1} - C_k\right)\frac{t - t_k}{t_{k+1} - t_k}, \qquad t_k \le t \le t_{k+1}.$$
#
# The evening dose (hour 12) repeats the morning pattern, so the day is the 12-hour curve twice: $C(t + 12) = C(t)$.
# On day 15 the patients are at steady state (Step 3), so every 12 hours look the same.
#
# **Toy example 1a.** On 100 mg, the level is 1,810 at hour 2 and 1,930 at hour 4. Hour 3 is halfway, so the line gives
# $1{,}810 + (1{,}930 - 1{,}810) \times \tfrac{1}{2} = 1{,}870$ ng/mL.
#
# **The maths: the average level and the area under the curve (AUC).** The average level over a day is the area under
# the curve divided by the length of the day:
#
# $$\bar C = \frac{1}{24}\int_0^{24} C(t)\,dt = \frac{AUC_{0-24}}{24}.$$
#
# For a curve made of straight lines, the area is exactly a sum of trapezoids. The trapezoid between two readings has
# width $t_{k+1} - t_k$ and average height $(C_k + C_{k+1})/2$:
#
# $$\int_0^{12} C(t)\,dt = \sum_{k} \frac{C_k + C_{k+1}}{2}\,(t_{k+1} - t_k).$$
#
# **Toy example 1b.** The first trapezoid of the 100 mg arm runs from hour 0 (1,720) to hour 1 (1,560). Its area is
# $\tfrac{1{,}720 + 1{,}560}{2} \times 1 = 1{,}640$ ng·h/mL.
#
# **In the code.** The model puts the day on a grid of 480 points, one every 3 minutes (0.05 h), and takes the mean of
# the 480 values. Each reading falls on a grid point, and the day repeats, so this mean is exactly the trapezoid sum
# divided by the hours. The code checks this.
#
# **The spread between patients.** On the slide, the SD is on average 31%, 24% and 34% of the mean in the three arms.
# Step 7 uses a round 30% (the coefficient of variation, CV = SD / mean).

# %%
show_source("relay_may2026_s11_pk_day15.jpg", "Relay, May 2026 deck, slide 11: day-15 levels by dose, with food (the source of Step 1)")   # screenshot of the source

# %%
# ---- Data: day-15 levels on twice-daily dosing with food (Relay, May 2026 deck, slide 11; read off the chart) -------------------
pk_hours = np.array([0, 1, 2, 4, 6, 8, 12], dtype=float)                      # hours after the morning dose
pk_means = {                                                                  # mean level (ng/mL) at those hours, by arm
    100: np.array([1720, 1560, 1810, 1930, 1720, 1660, 1720], dtype=float),  # 100 mg twice daily (6 patients)
    300: np.array([4800, 4240, 4650, 5320, 4510, 4360, 4800], dtype=float),  # 300 mg twice daily (6 patients)
    400: np.array([7100, 6750, 6730, 7750, 6940, 7400, 7100], dtype=float),  # 400 mg twice daily (7 patients)
}                                                                             # end of the table of means
pk_sd = {                                                                     # one SD above the mean (ng/mL), read off the error bars
    100: np.array([500, 580, 420, 600, 520, 600, 500], dtype=float),         # 100 mg
    300: np.array([1080, 870, 1040, 1580, 1120, 1060, 1080], dtype=float),   # 300 mg
    400: np.array([2510, 2060, 2180, 2700, 2570, 2370, 2510], dtype=float),  # 400 mg
}                                                                             # end of the table of SDs
ARMS = [100, 300, 400]                                                        # the three twice-daily doses (mg)

# ---- Toy example 1a: a straight line between two readings ------------------------------------------------------------------------
toy_3h = 1810 + (1930 - 1810) * (3 - 2) / (4 - 2)                             # hour 3 lies halfway between hours 2 and 4
print(f"Toy 1a: 100 mg at hour 3 = {toy_3h:,.0f} ng/mL (numpy's interp gives {np.interp(3, pk_hours, pk_means[100]):,.0f})")   # the same number
check(toy_3h == np.interp(3, pk_hours, pk_means[100]) == 1870, "toy 1a")      # the hand formula and numpy agree

# ---- The 3-minute grid over one day ----------------------------------------------------------------------------------------------
DT, STEPS_PER_DAY, HALF_DAY = 0.05, 480, 240                                  # 3 minutes (0.05 h); grid points in 24 h and in 12 h
t_day = np.arange(STEPS_PER_DAY) * DT                                         # clock time: 0, 0.05, 0.10, ..., 23.95 hours
bid_day = {}                                                                  # arm -> level at each of the 480 grid points (full dose)
for arm in ARMS:                                                              # each twice-daily arm
    first_12h = np.interp(t_day[:HALF_DAY], pk_hours, pk_means[arm])          # straight lines between the readings, hours 0 to 12
    bid_day[arm] = np.concatenate([first_12h, first_12h])                     # the evening dose repeats the morning pattern

# ---- Toy example 1b and the full trapezoid sum for 100 mg ---------------------------------------------------------------------
trapezoids = pd.DataFrame({                                                   # one row per trapezoid between two readings
    "from hour": pk_hours[:-1], "to hour": pk_hours[1:],                      # where it starts and ends
    "width (h)": np.diff(pk_hours),                                           # t(k+1) - t(k)
    "level at start": pk_means[100][:-1], "level at end": pk_means[100][1:],  # the two readings
})                                                                            # end of the table
trapezoids["average height"] = (trapezoids["level at start"] + trapezoids["level at end"]) / 2   # (C(k) + C(k+1)) / 2
trapezoids["area (ng.h/mL)"] = trapezoids["average height"] * trapezoids["width (h)"]   # height x width
display(trapezoids)                                                           # show the six trapezoids
area_12h_100 = trapezoids["area (ng.h/mL)"].sum()                             # the area over 12 hours
print(f"Toy 1b: the first trapezoid has area {trapezoids['area (ng.h/mL)'].iloc[0]:,.0f}; all six add up to {area_12h_100:,.0f} ng.h/mL over 12 h")   # the sum
print(f"Average = area / hours = {area_12h_100:,.0f} / 12 = {area_12h_100 / 12:,.2f} ng/mL; mean of the 480 grid points = {bid_day[100].mean():,.2f}")   # the same
check(area_12h_100 == 20855 and np.isclose(bid_day[100].mean(), area_12h_100 / 12), "100 mg area and average")   # 20,855 and 1,737.92

# ---- The same for every arm: average, AUC over 24 h, and the spread between patients ---------------------------------------------
step1_rows = []                                                               # one table row per arm
for arm in ARMS:                                                              # each arm
    area_12h = np.sum((pk_means[arm][:-1] + pk_means[arm][1:]) / 2 * np.diff(pk_hours))   # the trapezoid sum over 12 hours
    step1_rows.append({"arm": f"{arm} mg BID",                                # the arm's name
                       "area over 12 h (ng.h/mL)": area_12h,                  # trapezoid sum
                       "average level (ng/mL)": bid_day[arm].mean(),          # the grid mean (the same as area / 12)
                       "AUC over 24 h (ng.h/mL)": bid_day[arm].mean() * 24,   # the area over a whole day = average x 24
                       "SD / mean on the slide (%)": np.mean(pk_sd[arm] / pk_means[arm]) * 100})   # the spread between patients
step1 = pd.DataFrame(step1_rows).set_index("arm")                             # collect into a table
display(step1.round(1))                                                       # show it
full_average = {arm: bid_day[arm].mean() for arm in ARMS}                     # each arm's average level at full dose (ng/mL)
check(np.allclose([full_average[arm] for arm in ARMS], [1737.9167, 4662.9167, 7181.25], atol=0.001), "arm averages")   # the numbers in the text
check([round(np.mean(pk_sd[arm] / pk_means[arm]) * 100) for arm in ARMS] == [31, 24, 34], "SD / mean")   # 31%, 24% and 34%

# %%
# ---- FIGURE T1: the measured readings and the 24-hour curves made from them --------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
for arm in ARMS:                                                              # one line per arm
    ax.plot(t_day, bid_day[arm], color=ARM_COLOR[arm], label=f"{arm} mg twice daily (average {full_average[arm]:,.0f})")   # the joined curve
    ax.plot(pk_hours, pk_means[arm], "o", color=ARM_COLOR[arm])               # the readings of the morning dose
    ax.plot(pk_hours[1:] + 12, pk_means[arm][1:], "o", color="white", markeredgecolor=ARM_COLOR[arm], markeredgewidth=1.2)   # the copies after the evening dose
for level, name, style in [(IC80, "IC80", "--"), (IC50, "IC50", ":")]:        # Relay's two reference lines
    ax.axhline(level, color=INK_SOFT, linestyle=style, linewidth=0.75)        # a horizontal line at that level
    ax.text(24.3, level, f"{name}\n{level:,.0f}", color=INK_SOFT, fontsize=7, va="center")   # its name at the right edge
ax.axvline(12, color=LIGHT, linewidth=0.75)                                   # the evening dose
ax.text(12.2, 250, "evening dose", color=INK_SOFT, fontsize=7)                # its label, at the bottom
ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))   # 2,000 rather than 2000
ax.set_xlim(0, 24); ax.set_xticks(np.arange(0, 25, 2))                        # one day, a tick every 2 hours
ax.set_ylim(0, 9800)                                                          # levels (ng/mL)
ax.set_xlabel("Hours after the morning dose (day 15, steady state)")          # x-axis title
ax.set_ylabel("Plasma level, mean of patients (ng/mL)")                       # y-axis title
ax.legend(loc="upper left", ncol=3)                                           # which line is which
show_figure("T1", "Step 1: seven readings per arm become a level at every moment of the day",   # save, show, caption
            "Filled dots: the mean day-15 levels read off Relay's chart at 0, 1, 2, 4, 6, 8 and 12 hours after the morning "
            "dose, for 100 mg (light plum), 300 mg (middle plum) and 400 mg (dark plum) twice daily with food. Lines: "
            "straight lines between the readings on a 3-minute grid. Open dots: the same readings 12 hours later; the "
            "evening dose repeats the morning pattern, because the patients are at steady state. The averages in the "
            "legend are the areas under the lines divided by 24 hours. Dashed: IC80 (2,980 ng/mL); dotted: IC50 (745 ng/mL).",
            "Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 levels, with food; read off the chart)")

# %%
# ---- FIGURE T2: the area under the 100 mg curve as six trapezoids -----------------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
for k, row in trapezoids.iterrows():                                          # one trapezoid at a time
    corners_x = [row["from hour"], row["to hour"], row["to hour"], row["from hour"]]   # bottom left, bottom right, top right, top left
    corners_y = [0, 0, row["level at end"], row["level at start"]]            # the matching heights
    ax.fill(corners_x, corners_y, color=PLUM_TONES[3] if k % 2 == 0 else PLUM_TONES[4], edgecolor="white", linewidth=1)   # the trapezoid
    ax.text((row["from hour"] + row["to hour"]) / 2, 700, f"{row['area (ng.h/mL)']:,.0f}", ha="center", fontsize=7,
            rotation=90 if row["width (h)"] < 1.5 else 0, color=INK)          # its area, written inside it
ax.plot(pk_hours, pk_means[100], "o-", color=PLUM, label="100 mg twice daily: readings joined by straight lines")   # the curve
ax.axhline(area_12h_100 / 12, color=TEAL, linestyle="--", linewidth=1,        # the average level
           label=f"average = {area_12h_100:,.0f} / 12 h = {area_12h_100 / 12:,.0f} ng/mL")   # its value in the legend
ax.set_xlim(0, 12); ax.set_xticks(pk_hours)                                   # the 12 hours after the morning dose, ticks at the readings
ax.set_ylim(0, 2600)                                                          # levels (ng/mL)
ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))   # 2,000 rather than 2000
ax.set_xlabel("Hours after the morning dose")                                 # x-axis title
ax.set_ylabel("Plasma level (ng/mL)")                                         # y-axis title
ax.legend(loc="upper right")                                                  # which line is which
show_figure("T2", "Step 1: the area under the curve is a sum of trapezoids; the average is that area divided by the hours",   # save, show, caption
            "The 12 hours after the morning dose on 100 mg twice daily. Each shaded band is one trapezoid between two "
            "readings; the number in it is its area (average height x width, in ng.h/mL). The six areas add up to "
            "20,855 ng.h/mL. Divided by 12 hours, that gives the average level of 1,738 ng/mL (dashed teal line): the "
            "flat level with the same area. Over 24 hours the area doubles (AUC over 24 h = 41,710 ng.h/mL), and the "
            "average stays the same.",
            "Relay, May 2026 deck, slide 11 (read off the chart); areas calculated here")

# %% [markdown]
# **What Step 1 gives.** A level at every moment of the day for each twice-daily arm. The averages at full dose are
# 1,738, 4,663 and 7,181 ng/mL on 100, 300 and 400 mg. The curves are almost flat, because the next dose comes before the
# level can fall far.

# %% [markdown]
# ## Step 2. The shape of one dose (healthy volunteers)
#
# **Why we need it.** No once-daily levels are published. To rebuild a once-daily day (Step 4), we must know how a dose
# fades between hours 12 and 24, and later. The patients' readings stop at hour 12, because the next dose comes then. A
# single 600 mg dose in 8 healthy volunteers (fasted) was followed for 144 hours (Shen et al., ACCP 2026, Figure 4). The
# model uses only the *shape* of this curve (how fast it rises and fades), never its level.
#
# **The maths: joining the readings on a log scale.** After the peak, a drug level usually falls by the same *share*
# each hour. A fall by a fixed share is a straight line on a log scale. So the model joins readings with straight
# lines in $\ln C$:
#
# $$\ln C(t) = \ln C_k + \left(\ln C_{k+1} - \ln C_k\right)\frac{t - t_k}{t_{k+1} - t_k}.$$
#
# In the first hour (before the first reading) the level rises in a straight line from zero.
#
# **Toy example 2a.** The level is 247 at hour 24 and 149 at hour 48. Halfway (hour 36), the log line gives
# $\sqrt{247 \times 149} = 192$ ng/mL (the geometric mean). A straight line on the normal scale would give
# $(247 + 149)/2 = 198$. The log line is lower, because a falling drug level curves downwards.
#
# **The maths: the half-life from the last readings (least squares).** The last four readings (hours 72 to 144) fall
# in a near-straight line on the log scale. The model fits the line $\ln C = \alpha + \beta t$ that is as close as
# possible to the four points: it makes the sum of the squared vertical gaps as small as possible (least squares). With
# $y = \ln C$, the slope and the half-life are:
#
# $$\beta = \frac{\sum_i (t_i - \bar t)(y_i - \bar y)}{\sum_i (t_i - \bar t)^2}, \qquad k = -\beta, \qquad t_{1/2} = \frac{\ln 2}{k}.$$
#
# After the last reading (144 h), the curve keeps falling at this rate: $C(t) = C(144)\,e^{-k (t - 144)}$.
#
# **Toy example 2b.** A drug with a half-life of 24 hours keeps $e^{-k \cdot 24} = 0.5$ of its level each day, so
# $k = \ln 2 / 24 = 0.0289$ per hour. If a fit gives $k = 0.0301$ per hour, the half-life is $0.693 / 0.0301 = 23.0$ hours.

# %%
show_source("shen_accp2026_fig4_table3_volunteer_pk.jpg", "Shen et al., ACCP 2026, poster 704, Figure 4 and Table 3: one 600 mg dose in 8 healthy volunteers (the source of Step 2)")   # screenshot of the source

# %%
# ---- Data: one 600 mg fasted dose in 8 healthy volunteers (Shen et al., ACCP 2026, poster 704, Figure 4) -----------------------
hv_hours = np.array([1, 2, 3, 4, 5, 6, 7, 8, 12, 24, 48, 72, 96, 120, 144], dtype=float)   # hours after the dose
hv_conc = np.array([48, 241, 347, 417, 361, 328, 306, 289, 256, 247, 149, 77, 38.9, 19.0, 8.8])   # mean ng/mL at those hours

# ---- Toy example 2a: halfway between 24 h and 48 h ----------------------------------------------------------------------------
toy_log_line = np.exp(np.interp(36, hv_hours, np.log(hv_conc)))               # the straight line on a log scale, at hour 36
print(f"Toy 2a: hour 36 on the log line = {toy_log_line:.0f} (= square root of 247 x 149 = {np.sqrt(247 * 149):.0f}); "
      f"on a straight line in ng/mL it would be {(247 + 149) / 2:.0f}")      # 192 against 198
check(round(toy_log_line) == 192, "toy 2a")                                   # the number in the text

# ---- The least-squares line through the last four readings, by hand ---------------------------------------------------------------
tail_t = hv_hours[-4:]                                                        # hours 72, 96, 120, 144
tail_y = np.log(hv_conc[-4:])                                                 # the natural log of the four levels
tail_table = pd.DataFrame({"hour t": tail_t, "level C": hv_conc[-4:], "y = ln C": tail_y,   # the four points
                           "t - mean t": tail_t - tail_t.mean(), "y - mean y": tail_y - tail_y.mean()})   # their distances from the means
tail_table["product"] = tail_table["t - mean t"] * tail_table["y - mean y"]   # the top line of the slope formula, one term per point
tail_table["(t - mean t) squared"] = tail_table["t - mean t"] ** 2            # the bottom line, one term per point
display(tail_table.round(4))                                                  # show the working
slope = tail_table["product"].sum() / tail_table["(t - mean t) squared"].sum()   # the least-squares slope (per hour)
intercept = tail_y.mean() - slope * tail_t.mean()                             # the line passes through (mean t, mean y)
half_life = np.log(2) / -slope                                                # hours for the level to halve
print(f"mean t = {tail_t.mean():.0f} h; mean y = {tail_y.mean():.4f}; sum of products = {tail_table['product'].sum():.2f}; "
      f"sum of squares = {tail_table['(t - mean t) squared'].sum():.0f}")    # the pieces of the formula
print(f"slope = {tail_table['product'].sum():.2f} / {tail_table['(t - mean t) squared'].sum():.0f} = {slope:.5f} per hour; "
      f"k = {-slope:.4f}; half-life = 0.693 / {-slope:.4f} = {half_life:.1f} hours (numpy's polyfit: slope {np.polyfit(tail_t, tail_y, 1)[0]:.5f})")   # the result
check(round(half_life, 1) == 23.0 and np.isclose(slope, np.polyfit(tail_t, tail_y, 1)[0]), "half-life")   # 23.0 hours

# ---- The whole single-dose curve on a 3-minute grid over 1,000 hours ------------------------------------------------------------
t_grid = np.arange(0, 20001) * DT                                             # 0 to 1,000 hours (long enough for a dose to vanish)
hv_curve = np.exp(np.interp(t_grid, hv_hours, np.log(hv_conc)))               # straight lines between readings, on a log scale
hv_curve[t_grid < 1] = hv_conc[0] * t_grid[t_grid < 1]                        # first hour: a straight rise from zero
hv_curve[t_grid > 144] = hv_conc[-1] * np.exp(slope * (t_grid[t_grid > 144] - 144))   # after 144 h: keep falling at the fitted rate
single_dose_auc = hv_curve.sum() * DT                                         # area under the whole curve (ng.h/mL)
print(f"Area under one dose, 0 to 1,000 h: {single_dose_auc:,.0f} ng.h/mL (the poster's Table 3 gives 15,300, a summary of "
      f"each volunteer's own area, so not exactly the area under the mean curve)")   # a sanity check against the poster
check(round(single_dose_auc, -1) == 16160, "single-dose area")                # the number in the text (16,156)

# %%
# ---- FIGURE T3: one dose in volunteers, on a log scale, with the fitted tail ------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
show_hours = t_grid <= 200                                                    # draw the first 200 hours
ax.plot(t_grid[show_hours], hv_curve[show_hours], color=PLUM, label="curve used by the model (log-scale lines between readings)")   # the model's curve
ax.plot(hv_hours, hv_conc, "o", color=INK, markersize=5, label="mean readings of 8 volunteers")   # the readings
fit_hours = np.linspace(60, 200, 50)                                          # where to draw the fitted line
ax.plot(fit_hours, np.exp(intercept + slope * fit_hours), color=GOLD, linestyle="--", linewidth=1.2,
        label=f"least-squares line through the last four readings: half-life {half_life:.1f} h")   # the tail fit
ax.axvspan(144, 200, color=PALE, alpha=0.5, linewidth=0)                      # the part made by extending the line
ax.text(172, 300, "after 144 h:\nthe line\ncontinues", ha="center", fontsize=7, color=INK_SOFT)   # its label
ax.set_yscale("log"); ax.set_ylim(1, 1000)                                    # log scale: each step is ten times higher
ax.set_yticks([1, 10, 100, 1000]); ax.set_yticklabels(["1", "10", "100", "1,000"])   # readable ticks
ax.set_xlim(0, 200); ax.set_xticks(np.arange(0, 201, 24))                     # hours, a tick every day
ax.set_xlabel("Hours after one 600 mg dose (fasted)")                         # x-axis title
ax.set_ylabel("Plasma level (ng/mL, log scale)")                              # y-axis title
ax.legend(loc="lower left")                                                   # which line is which
show_figure("T3", "Step 2: one dose rises for 4 hours, then halves about once a day",   # save, show, caption
            "Black dots: the mean level of 8 healthy volunteers after one 600 mg fasted dose. Plum line: the curve the "
            "model uses, made of straight lines between the readings on this log scale (and a straight rise from zero "
            "in the first hour). Gold dashes: the least-squares line through the last four readings (72 to 144 h); its "
            "slope gives a half-life of 23.0 hours. After 144 h (grey band) the curve follows that line. On a log scale, "
            "a fall by the same share each hour is a straight line. Only the shape of this curve is used, not its level.",
            "Shen et al., ACCP 2026, poster 704, Figure 4 (mean levels read off the chart); line fitted here")

# %% [markdown]
# **What Step 2 gives.** The shape of one dose: a peak at about hour 4, a slow fall over the first day, then a fall by
# half about every 23 hours. (The main report quotes 23.6 hours from the poster's Table 3; the slope of the last four
# mean readings gives 23.0 hours. The model uses the curve itself, so this small difference does not enter.)

# %% [markdown]
# ## Step 3. Doses add up: build-up and steady state
#
# **The idea (superposition).** If the body handles each dose on its own (linear PK: twice the dose gives twice the
# level), then the level after many doses is the sum of what is left of each dose. With one dose every $\tau$ hours
# ($\tau = 24$ for once daily, 12 for twice daily) and $g(t)$ the curve of one dose:
#
# $$C_N(t) = \sum_{n=0}^{N-1} g(t - n\tau) \quad \text{(only doses already taken count: } t \ge n\tau\text{)}.$$
#
# After many doses, every interval looks the same. This is **steady state**. The level at hour $t$ of an interval is the
# newest dose plus what is left of all the older ones:
#
# $$C_{ss}(t) = \sum_{n=0}^{\infty} g(t + n\tau), \qquad 0 \le t < \tau.$$
#
# **Toy example 3a: a geometric series.** Take a drug that halves every 24 hours, and say one dose adds 1 unit at once.
# Just after the $N$-th daily dose the level is $1 + \tfrac12 + \tfrac14 + \dots$, which approaches
# $\tfrac{1}{1 - 1/2} = 2$. So at steady state the level is twice that of one dose (the accumulation ratio). Twice daily,
# a dose keeps $2^{-12/24} = 0.707$ of its level by the next dose, so the ratio is $\tfrac{1}{1 - 0.707} = 3.41$.
#
# **A useful rule: the steady-state average equals the area of one dose divided by $\tau$.** Over one interval at steady
# state, the newest dose gives its first $\tau$ hours of area, the dose before it the next $\tau$ hours, and so on.
# Together they give the whole area of one dose:
#
# $$\bar C_{ss} = \frac{1}{\tau}\int_0^{\tau} C_{ss}(t)\,dt = \frac{1}{\tau}\int_0^{\infty} g(t)\,dt = \frac{AUC_{0-\infty}}{\tau}.$$
#
# **Toy example 3b.** One volunteer dose has an area of 16,156 ng·h/mL (Step 2). Given once a day, its steady-state
# average is $16{,}156 / 24 = 673$ ng/mL. The code checks this with the model's own function.
#
# **How fast steady state comes.** By the same argument, the average on day $N$ is the share of one dose's area that
# has passed by hour $24N$:
#
# $$\frac{\bar C_{\text{day } N}}{\bar C_{ss}} = \frac{\int_0^{24N} g(t)\,dt}{\int_0^{\infty} g(t)\,dt} \;\approx\; 1 - 2^{-24N / t_{1/2}}.$$
#
# The simple rule on the right ignores the slow first day; the model uses the full curve on the left.
#
# **In the code.** `steady_state_day` adds up what is left of every dose, from about 1,000 hours ago to now. It is the
# same function as in the main report.

# %%
# ---- The model's function: one steady-state day, from the curve of one dose ------------------------------------------------------
def steady_state_day(single_dose_curve, doses_per_day):                      # a small function, used below (what it does is in the next line)
    """Level over one day at steady state: add up what is left of every earlier dose (superposition)."""
    steps_between_doses = STEPS_PER_DAY // doses_per_day                      # 480 grid steps once daily, 240 twice daily
    day = np.zeros(STEPS_PER_DAY)                                             # start the day at zero, then add every dose
    first_dose = -(len(single_dose_curve) // steps_between_doses) * steps_between_doses   # the oldest dose that still counts (about 1,000 h ago)
    for dose_time in range(first_dose, STEPS_PER_DAY, steps_between_doses):   # every dose, from long ago to the end of today
        time_since_dose = np.arange(STEPS_PER_DAY) - dose_time                # how long ago that dose was, at each point of the day
        counts = (time_since_dose >= 0) & (time_since_dose < len(single_dose_curve))   # points the dose has reached and not yet left
        day[counts] += single_dose_curve[time_since_dose[counts]]             # add what is left of that dose
    return day                                                                # the level over one steady-state day


# ---- Toy example 3a: the geometric series --------------------------------------------------------------------------------------
toy_once = sum(0.5 ** n for n in range(200))                                  # 1 + 1/2 + 1/4 + ... (once daily, half-life 24 h)
toy_twice = sum((2 ** -0.5) ** n for n in range(200))                         # 1 + 0.707 + 0.5 + ... (twice daily)
print(f"Toy 3a: accumulation ratio once daily = {toy_once:.2f}; twice daily = {toy_twice:.2f}")   # 2.00 and 3.41
check(round(toy_once, 2) == 2.0 and round(toy_twice, 2) == 3.41, "toy 3a")    # the numbers in the text

# ---- Toy example 3b: steady-state average = area of one dose / 24 h ------------------------------------------------------------
volunteer_qd = steady_state_day(hv_curve, 1)                                  # the volunteers' dose, given once a day, at steady state
print(f"Toy 3b: area of one dose / 24 h = {single_dose_auc:,.0f} / 24 = {single_dose_auc / 24:,.1f} ng/mL; "
      f"the model's steady-state day has average {volunteer_qd.mean():,.1f} ng/mL")   # the same number
check(np.isclose(volunteer_qd.mean(), single_dose_auc / 24), "toy 3b")        # the rule holds exactly on the grid

# ---- Build-up: 7 days of once-daily dosing, dose by dose ---------------------------------------------------------------------------
BUILD_DAYS = 7                                                                # days to follow
n_steps = BUILD_DAYS * STEPS_PER_DAY                                          # 3-minute steps in 7 days
contributions = np.zeros((BUILD_DAYS, n_steps))                               # one row per dose: what that dose adds at each moment
for dose in range(BUILD_DAYS):                                                # each daily dose
    start = dose * STEPS_PER_DAY                                              # its grid step
    contributions[dose, start:] = hv_curve[:n_steps - start]                  # its curve, from its dosing time on
build_up = contributions.sum(axis=0)                                          # the level: the sum of all doses so far
days_axis = np.arange(n_steps) * DT / 24                                      # time in days
day_average = build_up.reshape(BUILD_DAYS, STEPS_PER_DAY).mean(axis=1)        # the average level on each day
share_of_steady = day_average / volunteer_qd.mean()                           # as a share of the steady-state average
share_by_area = np.array([hv_curve[:(n + 1) * STEPS_PER_DAY].sum() * DT / single_dose_auc for n in range(BUILD_DAYS)])   # the area rule
share_simple = 1 - 2 ** (-24 * np.arange(1, BUILD_DAYS + 1) / half_life)      # the simple half-life rule
display(pd.DataFrame({"day": np.arange(1, BUILD_DAYS + 1),                    # one row per day
                      "average level (ng/mL)": day_average.round(0),          # the day's average
                      "share of steady state (%)": (share_of_steady * 100).round(1),   # from the build-up
                      "share of one dose's area by the end of the day (%)": (share_by_area * 100).round(1),   # the area rule (the same)
                      "simple rule 1 - 2^(-24N / 23 h) (%)": (share_simple * 100).round(1)}).set_index("day"))   # the simple rule
check(np.allclose(share_of_steady, share_by_area), "area rule")               # the build-up and the area rule agree exactly
check([round(v * 100) for v in share_of_steady[[0, 2, 4, 6]]] == [39, 84, 96, 99], "build-up shares")   # the numbers in the text

# %%
# ---- FIGURE T4: build-up, dose by dose ---------------------------------------------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
for dose in range(BUILD_DAYS):                                                # each dose's own curve
    ax.plot(days_axis, contributions[dose], color=PLUM_TONES[3], linewidth=0.8,   # thin light line
            label="each dose on its own" if dose == 0 else None)              # one legend entry for all of them
ax.plot(days_axis, build_up, color=PLUM, linewidth=1.8, label="the level: the sum of all doses so far")   # the total
ax.axhline(volunteer_qd.mean(), color=TEAL, linestyle="--", linewidth=1, label=f"steady-state average ({volunteer_qd.mean():,.0f} ng/mL)")   # where the average ends up
ax.plot(np.arange(BUILD_DAYS) + 0.5, day_average, "D", color=TEAL, markersize=5, label="average of each day")   # each day's average
for day in [0, 2, 4]:                                                         # label three of them
    ax.text(day + 0.5, day_average[day] + 45, f"{share_of_steady[day]:.0%}", ha="center", fontsize=7, color=TEAL)   # share of steady state
ax.set_xlim(0, BUILD_DAYS); ax.set_ylim(0, 1000)                              # 7 days; levels
ax.set_xlabel("Days since the first dose (one dose every 24 hours)")          # x-axis title
ax.set_ylabel("Plasma level (ng/mL, volunteer scale)")                        # y-axis title
ax.legend(loc="upper left", ncol=2)                                           # which line is which
show_figure("T4", "Step 3: each new dose sits on top of what is left of the earlier ones",   # save, show, caption
            "The volunteers' single-dose curve (Step 2) given once a day for 7 days. Thin lines: each dose on its own. "
            "Thick line: their sum, the level in the blood. Teal diamonds: the average of each day, labelled with its "
            "share of the steady-state average (dashed). Day 1 reaches 39%, day 3 84%, day 5 96%. Each day's share is "
            "exactly the share of one dose's area that has passed by the end of that day.",
            "Shen et al., ACCP 2026, poster 704, Figure 4 (the shape of one dose); build-up calculated here")

# %%
# ---- FIGURE T5: how fast steady state comes: the exact area rule against the simple half-life rule ---------------------------------
fig, ax = plt.subplots()                                                      # one chart
day_numbers = np.arange(1, BUILD_DAYS + 1)                                    # days 1 to 7
ax.plot(day_numbers, share_of_steady * 100, "o-", color=PLUM, label="the model: share of one dose's area passed by the end of day N")   # exact
ax.plot(day_numbers, share_simple * 100, "s--", color=GOLD, label="simple rule: 1 - 2^(-24 N / 23.0 h)")   # the approximation
ax.axhline(90, color=LIGHT, linewidth=0.75)                                   # 90% of steady state
ax.text(7.25, 90.5, "90%", va="bottom", fontsize=7, color=INK_SOFT)           # its label, right of the last point
ax.set_xticks(day_numbers); ax.set_xlim(0.7, 7.4); ax.set_ylim(0, 105)        # days; shares
ax.set_xlabel("Day of once-daily dosing (N)")                                 # x-axis title
ax.set_ylabel("Day's average, share of steady state (%)")                     # y-axis title
ax.legend(loc="lower right")                                                  # which line is which
show_figure("T5", "Step 3: steady state comes in about 5 days; the simple half-life rule is a little fast on day 1",   # save, show, caption
            "The average level of each day of once-daily dosing, as a share of the steady-state average. Plum: the "
            "model, which adds up the full single-dose curve; this share equals the share of one dose's area that has "
            "passed by the end of the day. Gold: the textbook rule for a drug that falls by the same share each hour, "
            "with the 23-hour half-life. The rule runs ahead on day 1 because this drug falls slowly in its first day. "
            "By day 5 both are above 95%. Day 15, when Relay measured, is well past steady state.",
            "Shen et al., ACCP 2026, poster 704, Figure 4 (the shape of one dose); calculated here")

# %% [markdown]
# **What Step 3 gives.** A tool (`steady_state_day`) that turns the curve of one dose into a steady-state day for any
# dosing interval, and two rules to check it: the steady-state average equals the area of one dose divided by the
# interval, and steady state comes in about 5 days.

# %% [markdown]
# ## Step 4. One day on 400 mg once daily, rebuilt from 400 mg twice daily
#
# **The idea.** On 400 mg twice daily, the level at any hour is the sum of two parts: the newest dose, and what is left
# of the dose taken 12 hours earlier (older doses are inside that leftover). If we take the leftover away, the newest
# dose alone remains. One dose a day of 400 mg is that newest dose, followed by its own leftover over the next 12 hours.
# This keeps the patients' own measured early hours (with food), and uses the volunteers only for the fade.
#
# **The maths.** Let $V(t)$ be the volunteers' once-daily steady-state day (Step 3). It gives the fade of a dose between
# hours 12 and 24:
#
# $$f(t) = \frac{V(12 + t)}{V(12)}, \quad 0 \le t < 12, \qquad f_{24} = \frac{V(24)}{V(12)} = \frac{V(0)}{V(12)}.$$
#
# At the twice-daily trough (hour 0, just before a dose) the level $C_{400}(0)$ is the dose taken 12 hours ago, at level
# $x$, plus the dose taken 24 hours ago, which has faded to $f_{24}\,x$. So:
#
# $$x + f_{24}\,x = C_{400}(0) \quad \Rightarrow \quad x = \frac{C_{400}(0)}{1 + f_{24}}.$$
#
# The leftover of the older dose over the 12 hours after a twice-daily dose is $L(t) = x\,f(t)$. Then:
#
# $$C_{\text{QD}}(t) = \begin{cases} C_{400}(t) - L(t) & 0 \le t < 12 \quad \text{(the newest dose alone)} \\ L(t - 12) & 12 \le t < 24 \quad \text{(its own leftover)} \end{cases}$$
#
# **Why the once-daily average is exactly half.** Add up the once-daily day: the first half gives
# $\int_0^{12} (C_{400} - L)$ and the second half gives $\int_0^{12} L$. The $L$ parts cancel, so the whole day gives
# $\int_0^{12} C_{400}$: the area of half a twice-daily day. Spread over 24 hours instead of 12, the average halves:
#
# $$\bar C_{\text{QD}} = \frac{1}{24}\int_0^{12} C_{400}(t)\,dt = \frac{1}{2}\,\bar C_{400}.$$
#
# This is what it must be: once daily gives 400 mg a day, half of the 800 mg a day of 400 mg twice daily.
#
# **Toy example 4.** Say the twice-daily trough is 100 and a dose keeps 83% of its hour-12 level at hour 24. Then
# $x + 0.83\,x = 100$, so $x = 100 / 1.83 = 55$ comes from the dose 12 hours ago and 45 from the dose 24 hours ago.

# %%
# ---- The fade of a dose from hour 12 to hour 24 (volunteers, once daily at steady state) --------------------------------------------
fade = volunteer_qd[HALF_DAY:] / volunteer_qd[HALF_DAY]                       # f(t): hours 12 to 24, relative to hour 12
fade_end = volunteer_qd[0] / volunteer_qd[HALF_DAY]                           # f24: hour 24 (= hour 0 of the next day) relative to hour 12
print(f"V(12) = {volunteer_qd[HALF_DAY]:,.1f}; V(24) = V(0) = {volunteer_qd[0]:,.1f}; f24 = {volunteer_qd[0]:,.1f} / "
      f"{volunteer_qd[HALF_DAY]:,.1f} = {fade_end:.3f}")                    # a dose keeps 83% of its hour-12 level at hour 24

# ---- Toy example 4 -------------------------------------------------------------------------------------------------------------
toy_x = 100 / (1 + 0.83)                                                      # x + 0.83 x = 100
print(f"Toy 4: x = 100 / 1.83 = {toy_x:.0f} from the dose 12 h ago, {100 - toy_x:.0f} from the dose 24 h ago")   # 55 and 45

# ---- The rebuild, step by step ---------------------------------------------------------------------------------------------------
level_12h = bid_day[400][0] / (1 + fade_end)                                  # x: the 12-hour-old dose's share of the 7,100 trough
leftover = level_12h * fade                                                   # L(t): the older dose over the 12 hours after a dose
newest_dose = bid_day[400][:HALF_DAY] - leftover                              # C400(t) - L(t): the newest dose alone, hours 0 to 12
qd_fed = np.concatenate([newest_dose, leftover]) * DOSE_TAKEN_QD              # once daily: newest dose, then its own leftover
print(f"x = {bid_day[400][0]:,.0f} / (1 + {fade_end:.3f}) = {level_12h:,.1f} ng/mL")   # the split of the trough
rebuild_rows = []                                                             # one table row per hour shown
for hour in [0, 2, 4, 6, 8, 10]:                                              # a few hours of the first half-day
    i = int(round(hour / DT))                                                 # the grid point of that hour
    rebuild_rows.append({"hour": hour, "400 mg BID measured, C400(t)": bid_day[400][i],   # what was measured
                         "older dose's leftover, L(t)": leftover[i],          # what we take away
                         "newest dose alone = once daily, hours 0-12": newest_dose[i],   # what is left
                         "once daily 12 hours later = L(t)": leftover[i]})    # the second half of the once-daily day
display(pd.DataFrame(rebuild_rows).set_index("hour").round(0))                # show the working
print(f"Sum over the first half-day: newest dose {newest_dose.sum() * DT:,.0f} + leftover {leftover.sum() * DT:,.0f} = "
      f"{(newest_dose.sum() + leftover.sum()) * DT:,.0f} ng.h/mL = the area of 12 h of 400 mg BID ({bid_day[400][:HALF_DAY].sum() * DT:,.0f})")   # the L parts cancel
print(f"Once daily with food: average {qd_fed.mean():,.2f} = half of {bid_day[400].mean():,.2f}; trough {qd_fed.min():,.0f}; "
      f"peak {qd_fed.max():,.0f} ng/mL")                                     # the result
print(f"Check: the day ends where it starts (hour 23.95: {qd_fed[-1]:,.0f}; hour 0: {qd_fed[0]:,.0f}), as a steady-state day must")   # a smooth join
volunteer_shape_scaled = volunteer_qd * qd_fed.mean() / volunteer_qd.mean()   # the volunteers' shape alone, scaled to the same average
print(f"For comparison: the volunteers' fasted shape at the same average would peak at {volunteer_shape_scaled.max():,.0f} "
      f"(the rebuild, with the patients' own fed hours: {qd_fed.max():,.0f})")   # why the patients' hours are kept
check(round(fade_end, 2) == 0.83 and round(level_12h) == 3884, "fade and x")  # the numbers in the text
check(np.isclose(qd_fed.mean(), bid_day[400].mean() / 2 * DOSE_TAKEN_QD) and abs(qd_fed.mean() - 3590.625) < 0.001, "once-daily average")   # 3,590.625 = 7,181.25 / 2
check((round(qd_fed.min()), round(qd_fed.max())) == (2929, 4110), "once-daily trough and peak")   # 2,929 and 4,110

# %%
# ---- FIGURE T6: the rebuild of a once-daily day -------------------------------------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
half = t_day[:HALF_DAY]                                                       # hours 0 to 12
ax.plot(half, bid_day[400][:HALF_DAY], color=PLUM, linewidth=1.2, label="400 mg twice daily, measured: newest dose + older dose")   # what was measured
ax.plot(half, leftover, color=GOLD, linestyle="--", linewidth=1.4, label="older dose's leftover L(t), taken away")   # the leftover
ax.fill_between(half, leftover, bid_day[400][:HALF_DAY], color=PLUM_TONES[4], alpha=0.6, linewidth=0)   # the newest dose, as the gap
ax.plot(t_day, qd_fed, color=TEAL, linewidth=2.4, label="400 mg once daily, rebuilt: newest dose, then its leftover")   # the result
ax.plot(t_day, volunteer_shape_scaled, color=GREY, linestyle=":", linewidth=1.2, label="volunteers' fasted shape alone, same average (not used)")   # for comparison
ax.annotate("", xy=(6, newest_dose[120] + 80), xytext=(6, bid_day[400][120] - 80),   # an arrow from the measured curve down to the newest dose
            arrowprops={"arrowstyle": "->", "color": INK_SOFT, "linewidth": 0.8})   # its look
ax.text(6.3, (newest_dose[120] + bid_day[400][120]) / 2, "minus the\nleftover", fontsize=7, color=INK_SOFT, va="center")   # its label
ax.annotate("", xy=(18, leftover[120] + 120), xytext=(6.8, leftover[120] + 260),   # an arrow: the leftover moves 12 hours later
            arrowprops={"arrowstyle": "->", "color": GOLD, "linewidth": 0.8, "connectionstyle": "arc3,rad=-0.2"})   # its look
ax.text(12.4, leftover[120] + 1700, "the same leftover\nfills hours 12-24", fontsize=7, color=GOLD)   # its label, above the arrow
ax.axhline(IC80, color=INK_SOFT, linestyle="--", linewidth=0.75)              # Relay's IC80 line
ax.text(24.2, IC80, "IC80", fontsize=7, color=INK_SOFT, va="center")          # its label
ax.set_xlim(0, 24); ax.set_xticks(np.arange(0, 25, 2)); ax.set_ylim(0, 10500)   # one day; levels
ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))   # 2,000 rather than 2000
ax.set_xlabel("Hours after the morning dose (steady state)")                  # x-axis title
ax.set_ylabel("Plasma level (ng/mL)")                                         # y-axis title
ax.legend(loc="upper right", ncol=1)                                          # which line is which
show_figure("T6", "Step 4: once daily is the newest twice-daily dose alone, followed by its own leftover",   # save, show, caption
            "Plum: the measured 400 mg twice-daily level over the 12 hours after a dose (newest dose plus what is left "
            "of the dose 12 hours earlier). Gold dashes: that leftover, worked out from the 7,100 ng/mL trough and the "
            "volunteers' fade (x = 7,100 / 1.83 = 3,884 at hour 0). Shaded: the newest dose alone (plum minus gold). "
            "Teal: one day on 400 mg once daily with food, the newest dose for hours 0 to 12, then the same leftover "
            "for hours 12 to 24. Its average, 3,591 ng/mL, is exactly half the twice-daily average. Grey dots: the "
            "volunteers' fasted shape scaled to the same average, shown only to compare; it peaks higher, because a "
            "fasted dose is absorbed faster.",
            "Relay, May 2026 deck, slide 11 (400 mg twice daily, day 15, with food); Shen et al., ACCP 2026, poster 704, "
            "Figure 4 (the fade); rebuilt here")

# %% [markdown]
# **What Step 4 gives.** One steady-state day on 400 mg once daily with food: average 3,591 ng/mL, trough 2,929, peak
# 4,110. Its shape comes from the patients' own fed hours 0 to 12 and the volunteers' fade after hour 12.

# %% [markdown]
# ## Step 5. Food, and the share of the dose actually taken
#
# **Food.** Relay showed that 600 mg fasted gives about the same exposure as 400 mg with food: food raises the level by
# about 1.5 times (the food effect $F$). The model keeps the shape and divides the level:
#
# $$C_{\text{fasted}}(t) = \frac{C_{\text{fed}}(t)}{F}, \qquad F = 1.5.$$
#
# **The share of the dose taken.** Patients whose dose is cut or paused take less than the planned dose. Relay gives
# the median share taken (relative dose intensity) by arm: 100%, 99% and 77% on 100, 300 and 400 mg. With linear PK
# (Step 3) the level scales with the dose, so:
#
# $$C_{\text{taken}}(t) = r \cdot C_{\text{arm}}(t).$$
#
# **Toy example 5.** Once daily fasted: $3{,}591 / 1.5 = 2{,}394$ ng/mL. 400 mg twice daily as taken:
# $7{,}181 \times 0.77 = 5{,}530$ ng/mL. These are the levels the response model of Part C uses.

# %%
show_source("varkaris_esmo2026_s5_fed_vs_fasted.jpg", "Varkaris et al., ESMO TAT 2026, slide 5: 400 mg with food against 600 mg fasted (the food effect)")   # screenshot of the source

# %%
# ---- Food and the share of the dose taken ------------------------------------------------------------------------------------------
qd_fasted = qd_fed / FOOD_EFFECT                                              # without food: same shape, level divided by 1.5
arm_level = {arm: full_average[arm] * DOSE_TAKEN[arm] for arm in ARMS}        # each arm's average level as taken (ng/mL)
print(f"Toy 5: once daily fasted = {qd_fed.mean():,.0f} / {FOOD_EFFECT} = {qd_fasted.mean():,.2f}; 400 mg BID as taken = "
      f"{full_average[400]:,.2f} x {DOSE_TAKEN[400]} = {arm_level[400]:,.2f} ng/mL")   # 2,393.75 and 5,529.56
regimen_day = {                                                               # regimen -> its 24-hour level for the average patient
    "100 mg BID": bid_day[100] * DOSE_TAKEN[100],                             # measured x 100%
    "400 mg QD fasted": qd_fasted,                                            # rebuilt, without food
    "400 mg QD fed": qd_fed,                                                  # rebuilt, with food
    "300 mg BID": bid_day[300] * DOSE_TAKEN[300],                             # measured x 99%
    "400 mg BID as taken": bid_day[400] * DOSE_TAKEN[400],                    # measured x 77%
}                                                                             # end of the list of regimens
REGIMENS = list(regimen_day)                                                  # their names, lowest exposure first
REGIMEN_COLOR = {"100 mg BID": ARM_COLOR[100], "400 mg QD fasted": SIENNA, "400 mg QD fed": TEAL,   # colours: arms in plum tones,
                 "300 mg BID": ARM_COLOR[300], "400 mg BID as taken": ARM_COLOR[400]}   # once daily in teal (fed) and sienna (fasted)
regimen_rows = []                                                             # one table row per regimen
for name in REGIMENS:                                                         # each regimen
    day = regimen_day[name]                                                   # its level over the day
    regimen_rows.append({"regimen": name, "average (ng/mL)": day.mean(),      # the average level
                         "AUC over 24 h (ng.h/mL)": day.mean() * 24,          # the daily area = average x 24
                         "trough (ng/mL)": day.min(), "peak (ng/mL)": day.max(),   # lowest and highest level
                         "peak / trough": day.max() / day.min(),              # how much the day swings
                         "hours above IC80, average patient": np.mean(day > IC80) * 24})   # time above Relay's IC80 line
regimens = pd.DataFrame(regimen_rows).set_index("regimen")                    # collect into a table
display(regimens.round(2))                                                    # show it
check(np.allclose([regimens.loc[n, "average (ng/mL)"] for n in REGIMENS], [1737.9167, 2393.75, 3590.625, 4616.2875, 5529.5625], atol=0.001), "regimen averages")   # as in the main report

# %%
# ---- FIGURE T7: one steady-state day on each regimen ----------------------------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
for name in REGIMENS:                                                         # one line per regimen
    ax.plot(t_day, regimen_day[name], color=REGIMEN_COLOR[name], linewidth=2.2 if "QD fed" in name else 1.4,   # once daily with food a little thicker
            linestyle=":" if "fasted" in name else "-", label=f"{name} (average {regimen_day[name].mean():,.0f})")   # fasted dotted
for level, name, style in [(IC80, "IC80", "--"), (IC50, "IC50", ":")]:        # Relay's two reference lines
    ax.axhline(level, color=INK_SOFT, linestyle=style, linewidth=0.75)        # a horizontal line at that level
    ax.text(24.2, level, f"{name}\n{level:,.0f}", color=INK_SOFT, fontsize=7, va="center")   # its name at the right edge
ax.set_xlim(0, 24); ax.set_xticks(np.arange(0, 25, 4)); ax.set_ylim(0, 7900)  # one day; levels (room for the legend)
ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))   # 2,000 rather than 2000
ax.set_xlabel("Hours after the morning dose (steady state)")                  # x-axis title
ax.set_ylabel("Plasma level, average patient (ng/mL)")                        # y-axis title
ax.legend(loc="upper left", ncol=2)                                           # which line is which
show_figure("T7", "Step 5: the five regimens as patients take them; once daily with food sits between 100 mg and 300 mg twice daily",   # save, show, caption
            "One steady-state day for the average patient on each regimen. Twice-daily arms (plum shades): Relay's day-15 "
            "curves times the median share of the dose taken (100%, 99% and 77%). 400 mg once daily (teal, with food): "
            "the rebuild of Step 4. Sienna dots: the same without food (divided by 1.5). Averages in the legend. "
            "Dashed: IC80; dotted: IC50.",
            "Relay, May 2026 deck, slides 11 and 16; Shen et al., ACCP 2026, poster 704, Figure 4; food effect from "
            "Varkaris et al., ESMO TAT 2026, slide 5")

# %% [markdown]
# ## Step 6. Level against dose, and the twice-daily dose that matches once daily
#
# **The question.** Relay said that 400 mg once daily has about the same PK as 200 mg twice daily. Does the model agree?
#
# **The maths: a power line on log scales.** If the level rises as a power of the dose, $\bar C = c \cdot D^{s}$, then
# $\ln \bar C = \ln c + s \ln D$, a straight line in $\ln D$. The model fits that line through the three full-dose arm
# averages by least squares (the same formula as Step 2, with $\ln D$ in place of $t$). A slope $s = 1$ means
# proportional: twice the dose, twice the level. Then it solves for the twice-daily dose with the once-daily average:
#
# $$D_{\text{equivalent}} = \exp\!\left(\frac{\ln \bar C_{\text{QD}} - \ln c}{s}\right).$$
#
# **Toy example 6.** With $s = 1$, halving the daily dose halves the level. 400 mg once daily is half the daily dose of
# 400 mg twice daily, so it should match 200 mg twice daily. With $s$ a little below 1, it matches a little more.

# %%
# ---- The power line through the three arms, by hand ---------------------------------------------------------------------------------
log_dose = np.log(ARMS)                                                       # ln of 100, 300, 400
log_average = np.log([full_average[arm] for arm in ARMS])                     # ln of the full-dose averages
power_table = pd.DataFrame({"dose (mg BID)": ARMS, "ln dose": log_dose, "average (ng/mL)": [full_average[arm] for arm in ARMS],   # the three points
                            "ln average": log_average})                       # their logs
power_table["product"] = (log_dose - log_dose.mean()) * (log_average - log_average.mean())   # top line of the slope formula
power_table["square"] = (log_dose - log_dose.mean()) ** 2                     # bottom line
display(power_table.round(4))                                                 # show the working
power_slope = power_table["product"].sum() / power_table["square"].sum()      # s: the least-squares slope
power_intercept = log_average.mean() - power_slope * log_dose.mean()          # ln c: the line passes through the means
equivalent_bid = np.exp((np.log(qd_fed.mean()) - power_intercept) / power_slope)   # the matching twice-daily dose
print(f"s = {power_table['product'].sum():.4f} / {power_table['square'].sum():.4f} = {power_slope:.3f}; ln c = {power_intercept:.3f}")   # the line
print(f"Twice the dose gives {2 ** power_slope:.2f} times the level; 400 mg QD fed ({qd_fed.mean():,.0f} ng/mL) matches "
      f"{equivalent_bid:.0f} mg BID")                                        # the answer
check(round(power_slope, 2) == 0.99 and round(equivalent_bid) == 212, "power line")   # 0.99 and 212 mg

# %%
# ---- FIGURE T8: level against dose on log scales ----------------------------------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
dose_axis = np.linspace(80, 500, 100)                                         # doses to draw the line over
ax.plot(dose_axis, np.exp(power_intercept) * dose_axis ** power_slope, color=GREY, linewidth=1, label=f"least-squares line: level = c x dose^{power_slope:.2f}")   # the fit
for arm in ARMS:                                                              # the three measured arms
    ax.plot(arm, full_average[arm], "o", color=ARM_COLOR[arm], markersize=8, label=f"{arm} mg twice daily: {full_average[arm]:,.0f} ng/mL")   # a dot each
ax.plot([80, equivalent_bid], [qd_fed.mean()] * 2, color=TEAL, linestyle="--", linewidth=1)   # across from the once-daily level ...
ax.plot([equivalent_bid] * 2, [1000, qd_fed.mean()], color=TEAL, linestyle="--", linewidth=1)   # ... and down to the dose
ax.plot(equivalent_bid, qd_fed.mean(), "D", color=TEAL, markersize=7, label=f"400 mg once daily with food ({qd_fed.mean():,.0f}) = {equivalent_bid:.0f} mg twice daily")   # the match
ax.set_xscale("log"); ax.set_yscale("log")                                    # log scales: a power line becomes straight
ax.set_xticks([100, 200, 300, 400]); ax.set_xticklabels(["100", "200", "300", "400"]); ax.minorticks_off()   # readable dose ticks
ax.set_yticks([1000, 2000, 4000, 8000]); ax.set_yticklabels(["1,000", "2,000", "4,000", "8,000"])   # readable level ticks
ax.set_xlim(80, 500); ax.set_ylim(1000, 10000)                                # ranges
ax.set_xlabel("Twice-daily dose (mg, log scale)")                             # x-axis title
ax.set_ylabel("Average level at full dose (ng/mL, log scale)")                # y-axis title
ax.legend(loc="upper left")                                                   # which mark is which
show_figure("T8", "Step 6: the level rises in proportion to the dose, so once daily matches about 212 mg twice daily",   # save, show, caption
            "Dots: the full-dose average level of each twice-daily arm (Step 1). Grey line: the least-squares power line "
            "through them on log scales; its slope of 0.99 means that the level rises almost exactly in proportion to "
            "the dose. Teal: the once-daily average with food (Step 4) read across to the line and down to the dose: "
            "about 212 mg twice daily, close to Relay's 'same PK as 200 mg twice a day'.",
            "Relay, May 2026 deck, slide 11; line fitted here")

# %% [markdown]
# ## Step 7. Patients differ: 10,000 virtual patients
#
# **The idea.** Steps 1 to 6 describe the average patient. Real patients on the same dose have different levels. The
# model gives each virtual patient $i$ a personal multiplier $m_i$: that patient's level is $m_i \cdot C(t)$ all day.
#
# **The maths: a log-normal spread.** Drug levels between people usually follow a log-normal pattern: the logarithm of
# the multiplier follows a bell curve. Then a multiplier cannot go below zero, and a doubling is as likely as a halving.
# If $\ln m \sim \mathcal{N}(\mu, \sigma^2)$, then
#
# $$E[m] = e^{\mu + \sigma^2/2}, \qquad \text{CV}^2 = \frac{\text{Var}[m]}{E[m]^2} = e^{\sigma^2} - 1.$$
#
# We want an average of 1 and a CV of 30%. So $\sigma^2 = \ln(1 + \text{CV}^2) = \ln 1.09 = 0.0862$, $\sigma = 0.294$, and
# $\mu = -\sigma^2/2 = -0.043$.
#
# **Evenly spaced patients instead of random ones.** The model does not draw 10,000 random multipliers. It places
# patient $i$ at the middle of the $i$-th of 10,000 equal slices of the bell curve: position $p_i = (i + 0.5)/10{,}000$,
# value $m_i = e^{\sigma\,\Phi^{-1}(p_i)}$, where $\Phi^{-1}$ turns a position into a z-score. Then it divides by the
# mean, which has the same effect as $\mu = -\sigma^2/2$. This gives a smooth result with no random noise.
#
# **Toy example 7.** With 5 patients instead of 10,000, the positions are 0.1, 0.3, 0.5, 0.7 and 0.9. The code prints
# their multipliers: about 0.66, 0.83, 0.97, 1.13 and 1.41. The patient at 1.41 has 41% more drug than the average
# patient on the same dose.
#
# **What the model counts.** For each patient, the hours of the day above IC80:
#
# $$H_{80,i} = \int_0^{24} \mathbf{1}\left[m_i\,C(t) > IC_{80}\right]dt \;\approx\; 0.05 \times \#\{\text{grid points above } IC_{80}\}.$$

# %%
# ---- Toy example 7: five virtual patients -----------------------------------------------------------------------------------------
sigma_log = np.sqrt(np.log(1 + CV_EXPOSURE ** 2))                             # sigma: a 30% spread on the log scale
toy_positions = (np.arange(5) + 0.5) / 5                                      # the middle of five equal slices: 0.1, 0.3, 0.5, 0.7, 0.9
toy_multipliers = np.exp(sigma_log * norm.ppf(toy_positions))                 # the multiplier at each place in the bell curve
toy_multipliers = toy_multipliers / toy_multipliers.mean()                    # scaled to an average of 1
print(f"sigma^2 = ln(1 + 0.3^2) = {sigma_log ** 2:.4f}; sigma = {sigma_log:.3f}; mu = -sigma^2 / 2 = {-sigma_log ** 2 / 2:.4f}")   # the two parameters
print("Toy 7: z-scores", np.round(norm.ppf(toy_positions), 3), "-> multipliers", np.round(toy_multipliers, 2))   # five patients
check(list(np.round(toy_multipliers, 2)) == [0.66, 0.83, 0.97, 1.13, 1.41], "toy 7")   # the numbers in the text

# ---- 10,000 virtual patients ----------------------------------------------------------------------------------------------------------
positions = (np.arange(N_VIRTUAL) + 0.5) / N_VIRTUAL                          # 10,000 evenly spaced positions from low to high
raw_scale = np.exp(sigma_log * norm.ppf(positions))                           # log-normal multipliers with mu = 0
patient_scale = raw_scale / raw_scale.mean()                                  # centred on an average of 1
print(f"Mean before scaling {raw_scale.mean():.4f} (= e^(sigma^2 / 2) = {np.exp(sigma_log ** 2 / 2):.4f}); after: mean "
      f"{patient_scale.mean():.4f}, CV {patient_scale.std() / patient_scale.mean():.3f}")   # average 1, spread 30%
print("Multipliers at the 10th, 25th, 50th, 75th and 90th patient in 100:", np.round(np.percentile(patient_scale, [10, 25, 50, 75, 90]), 2))   # five reference patients
patient_rows = []                                                             # one table row per regimen
hours_above = {}                                                              # regimen -> each patient's hours above IC80
for name in REGIMENS:                                                         # each regimen
    everyone = patient_scale[:, None] * regimen_day[name][None, :]            # every patient's own day: 10,000 rows x 480 points
    hours_above[name] = np.mean(everyone > IC80, axis=1) * 24                 # each patient's hours above IC80
    patient_rows.append({"regimen": name,                                     # the regimen
                         "hours above IC80, average over patients": hours_above[name].mean(),   # the mean over 10,000 patients
                         "above IC80 all day (%)": np.mean(hours_above[name] > 23.9) * 100,   # never below IC80
                         "never above IC80 (%)": np.mean(hours_above[name] < 0.1) * 100,   # always below IC80
                         "share of maximum inhibition (%)": np.mean(everyone / (everyone + IC50)) * 100})   # used in Step 8
virtual = pd.DataFrame(patient_rows).set_index("regimen")                     # collect into a table
display(virtual.round(1))                                                     # show it
check(round(sigma_log, 3) == 0.294 and round(patient_scale.std() / patient_scale.mean(), 2) == 0.30, "spread")   # sigma and CV
qd_row = virtual.loc["400 mg QD fed"]                                         # the once-daily row
check((round(qd_row.iloc[0], 1), round(qd_row.iloc[1]), round(qd_row.iloc[2])) == (16.2, 42, 18), "once-daily hours above IC80")   # 16.2 h, 42%, 18%

# %%
# ---- FIGURE T9: one day on once daily for five reference patients ---------------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
reference = [(10, PLUM_TONES[4]), (25, PLUM_TONES[3]), (50, TEAL), (75, PLUM_TONES[2]), (90, PLUM_TONES[0])]   # (percentile, colour)
for percentile, color in reference:                                           # one line per reference patient
    multiplier = np.percentile(patient_scale, percentile)                     # that patient's multiplier
    level = multiplier * qd_fed                                               # that patient's day
    hours = np.mean(level > IC80) * 24                                        # hours above IC80
    ax.plot(t_day, level, color=color, linewidth=2.2 if percentile == 50 else 1.4,   # the middle patient a little thicker
            label=f"patient at the {percentile}th place in 100: x {multiplier:.2f}, {hours:.1f} h above IC80")   # its multiplier and hours
ax.axhline(IC80, color=INK_SOFT, linestyle="--", linewidth=0.75)              # Relay's IC80 line
ax.text(24.2, IC80, "IC80", fontsize=7, color=INK_SOFT, va="center")          # its label
ax.set_xlim(0, 24); ax.set_xticks(np.arange(0, 25, 4)); ax.set_ylim(0, 8300)  # one day; levels (room for the legend)
ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))   # 2,000 rather than 2000
ax.set_xlabel("Hours after the morning dose (steady state)")                  # x-axis title
ax.set_ylabel("Plasma level (ng/mL)")                                         # y-axis title
ax.legend(loc="upper left")                                                   # which line is which
show_figure("T9", "Step 7: on the same once-daily dose, a low-exposure patient sits below IC80 all day and a high one above it",   # save, show, caption
            "One steady-state day on 400 mg once daily with food for five of the 10,000 virtual patients: the patients "
            "at the 10th, 25th, 50th, 75th and 90th place in 100, from lowest to highest exposure. Each line is the "
            "average curve of Step 4 times the patient's multiplier (in the legend, with the hours above IC80). The "
            "multipliers follow a log-normal spread with an average of 1 and a CV of 30%. Dashed: IC80.",
            "Rebuilt once-daily day (Step 4); 30% spread from Relay's day-15 chart (slide 11); calculated here")

# %%
# ---- FIGURE T10: share of patients above IC80 for at least a given number of hours ---------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
hour_axis = np.linspace(0, 24, 241)                                           # 0 to 24 hours, every 6 minutes
for name in REGIMENS:                                                         # one line per regimen
    share = [np.mean(hours_above[name] >= h) * 100 for h in hour_axis]       # share of patients with at least h hours above IC80
    ax.plot(hour_axis, share, color=REGIMEN_COLOR[name], linewidth=2.2 if "QD fed" in name else 1.4,   # once daily with food thicker
            linestyle=":" if "fasted" in name else "-", label=f"{name} (average {hours_above[name].mean():.1f} h)")   # fasted dotted
ax.set_xlim(0, 24); ax.set_xticks(np.arange(0, 25, 4)); ax.set_ylim(0, 102)   # hours; shares
ax.set_xlabel("Hours a day above IC80 (at least)")                            # x-axis title
ax.set_ylabel("Virtual patients (%)")                                         # y-axis title
ax.legend(loc="center left", bbox_to_anchor=(0.05, 0.5))                     # which line is which, in the empty middle
show_figure("T10", "Step 7: once daily with food keeps most patients above IC80 for most of the day",   # save, show, caption
            "For each regimen, the share of the 10,000 virtual patients whose level stays above IC80 for at least the "
            "number of hours on the horizontal axis. Read at 12 hours: the share above IC80 for at least half the day. "
            "Read at 24 hours: the share above IC80 all day (42% once daily with food). The left end of each line "
            "shows the share that ever reaches IC80 (once daily with food: all but 18%). The average hours are in "
            "the legend.",
            "Regimen days of Step 5; 10,000 virtual patients with a 30% spread; Relay's IC80 line (slide 11)")

# %% [markdown]
# **What Part A gives.** For each regimen, the average level and a level curve for 10,000 virtual patients. The
# response model of Part C uses the **average level of each arm as taken**: 1,738, 4,616 and 5,530 ng/mL for the three
# twice-daily arms, and 3,591 ng/mL for 400 mg once daily with food.

# %% [markdown]
# ---
# # Part B. PD: what the drug does to the body
#
# ## Step 8. Target inhibition, and what IC80 means
#
# **The data.** Relay added patients' plasma to cells with a PIK3CA mutation and measured how much of the PI3K pathway
# was switched off (pAKT inhibition), at many drug levels (Varkaris et al., AACR 2023, slide 10). We read 13 points off
# the fitted line on the slide.
#
# **The maths: the Emax curve.** The effect rises with the level and levels off at a maximum:
#
# $$I(C) = I_{\max}\,\frac{C}{C + EC_{50}}.$$
#
# $I_{\max}$ is the largest effect; $EC_{50}$ is the level that gives half of it. The share of the maximum is
# $C/(C + EC_{50})$. The model finds $I_{\max}$ and $EC_{50}$ by least squares: it makes
# $\sum_j \left(I_j - I(C_j)\right)^2$ as small as possible over the 13 points (`curve_fit` does this by trying better
# and better values).
#
# **Why IC80 is four times IC50.** 80% of the maximum means $C / (C + IC_{50}) = 0.8$. Then $C = 0.8\,C + 0.8\,IC_{50}$,
# so $0.2\,C = 0.8\,IC_{50}$ and $C = 4\,IC_{50}$. Relay's lines agree: $4 \times 745 = 2{,}980$ ng/mL.
#
# **Toy example 8.** At levels of 1, 4 and 9 times $EC_{50}$, the share of the maximum is $1/2 = 50\%$, $4/5 = 80\%$
# and $9/10 = 90\%$. Going from 80% to 90% of the maximum needs more than twice the level: the curve flattens.

# %%
show_source("varkaris_aacr2023_s10_inhibition_curve.jpg", "Varkaris et al., AACR 2023, slide 10: pAKT inhibition against the drug level in patient plasma (the source of Step 8)")   # screenshot of the source

# %%
# ---- Toy example 8 --------------------------------------------------------------------------------------------------------------
toy_levels = np.array([1.0, 4.0, 9.0])                                        # levels in units of EC50
print("Toy 8: share of the maximum at 1, 4 and 9 x EC50:", [f"{v:.0%}" for v in toy_levels / (toy_levels + 1)])   # 50%, 80%, 90%

# ---- Data: points read off the slide's fitted line (plasma level in ng/mL, inhibition in %) ------------------------------------------
human_level = np.array([250, 500, 750, 1000, 1500, 2000, 3000, 4000, 5000, 6000, 8000, 10000, 11500], dtype=float)   # levels
human_inhibition = np.array([23.2, 36.8, 45.5, 52.0, 60.3, 65.2, 71.6, 75.4, 77.8, 79.4, 81.5, 83.0, 83.7])   # inhibition (%) at those levels


def emax_curve(level, maximum, half_level):                                   # a small function, used below (what it does is in the next line)
    """The levelling-off curve: the effect at a drug level, given the maximum effect and the level that gives half of it."""
    return maximum * level / (level + half_level)                             # I(C) = Imax x C / (C + EC50)


(I_MAX, EC50), _ = curve_fit(emax_curve, human_level, human_inhibition, p0=[90.0, 700.0])   # least-squares fit, starting from a guess
squared_gaps = lambda imax, ec50: np.sum((human_inhibition - emax_curve(human_level, imax, ec50)) ** 2)   # the quantity made small
print(f"Fitted: Imax = {I_MAX:.1f}%, EC50 = {EC50:,.0f} ng/mL; sum of squared gaps {squared_gaps(I_MAX, EC50):.2f}")   # the best values
print(f"Worse values give larger gaps: EC50 {EC50 - 100:,.0f} -> {squared_gaps(I_MAX, EC50 - 100):.1f}; EC50 {EC50 + 100:,.0f} -> "
      f"{squared_gaps(I_MAX, EC50 + 100):.1f}; Imax {I_MAX + 3:.1f} -> {squared_gaps(I_MAX + 3, EC50):.1f}")   # the fit is the lowest point
print(f"IC80 = 4 x IC50: 4 x {IC50:,.0f} = {4 * IC50:,.0f} (Relay's line: {IC80:,.0f}); at IC80 the inhibition is "
      f"0.8 x {I_MAX:.1f} = {0.8 * I_MAX:.0f}% absolute")                     # what IC80 means in absolute terms
display(virtual[["share of maximum inhibition (%)"]].round(1))                 # the share of the maximum, by regimen (from Step 7)
check((round(I_MAX, 1), round(EC50)) == (88.8, 711) and 4 * IC50 == IC80, "Emax fit")   # 88.8% and 711 ng/mL
check(round(virtual.loc["400 mg QD fed", "share of maximum inhibition (%)"]) == 82, "once-daily inhibition")   # 82% of the maximum
check(round(virtual.loc["400 mg QD fed", "share of maximum inhibition (%)"] * I_MAX / 100) == 73, "absolute inhibition")   # about 73% absolute
check([round(virtual.loc[n, "share of maximum inhibition (%)"]) for n in ["100 mg BID", "300 mg BID"]] == [69, 85], "arm inhibition")   # 69% and 85%

# %%
# ---- FIGURE T11: the inhibition curve, with each regimen's average level ------------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
smooth = np.linspace(1, 12000, 400)                                           # a fine grid of levels
ax.plot(smooth, emax_curve(smooth, I_MAX, EC50), color=PLUM, label=f"fitted Emax curve: max {I_MAX:.1f}%, EC50 {EC50:,.0f} ng/mL")   # the fit
ax.plot(human_level, human_inhibition, "o", color=INK, markersize=4, label="points read off the slide")   # the readings
for level, share, name in [(IC50, 0.5, "IC50"), (IC80, 0.8, "IC80")]:          # Relay's two lines
    ax.plot([level, level], [0, share * I_MAX], color=GOLD, linestyle="--", linewidth=0.8)   # from the axis up to the curve
    ax.text(level + 120, 4, f"{name}\n{level:,.0f}", fontsize=7, color=INK)   # its label
for name in ["100 mg BID", "400 mg QD fed", "300 mg BID", "400 mg BID as taken"]:   # the regimens of the response model
    level = regimen_day[name].mean()                                          # its average level
    ax.plot(level, emax_curve(level, I_MAX, EC50), "D", color=REGIMEN_COLOR[name], markersize=7, markeredgecolor="white",   # a diamond on the curve
            label=f"{name}: average {level:,.0f} ng/mL -> {emax_curve(level, I_MAX, EC50):.0f}% inhibition")   # its level and inhibition
ax.set_xlim(0, 12000); ax.set_ylim(0, 100)                                    # ranges
ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))                  # 2,000 rather than 2000
ax.set_xlabel("Drug level in patient plasma (ng/mL)")                         # x-axis title
ax.set_ylabel("pAKT inhibition in mutant cells (%)")                          # y-axis title
ax.legend(loc="lower right")                                                  # which mark is which
show_figure("T11", "Step 8: inhibition levels off; IC80 (four times IC50) gives about 71% absolute inhibition",   # save, show, caption
            "Black dots: pAKT inhibition read off Relay's fitted line (patient plasma on mutant cells). Plum: the Emax "
            "curve fitted to them by least squares (maximum 88.8%, half-maximal level 711 ng/mL). Gold dashes: Relay's "
            "IC50 (745) and IC80 (2,980) lines; IC80 is 80% of the maximum, which is four times IC50. Diamonds: each "
            "regimen's average level for the average patient, placed on the curve (the absolute inhibition at that one "
            "level; Step 7's table instead averages the share of the maximum over the day and over 10,000 patients, so its "
            "numbers differ a little). The higher regimens differ much more in level than in inhibition, because the curve "
            "flattens.",
            "Varkaris et al., AACR 2023, slide 10 (read off the chart); IC50 and IC80 lines from Relay, May 2026 deck, "
            "slide 11; curve fitted here")

# %% [markdown]
# **What Step 8 gives.** The link from level to target effect. Once daily with food switches off on average 82% of the
# maximum (about 73% absolute) over the day and across patients, against 69% on 100 mg and 85% on 300 mg twice daily.
# The response model in Part C does not use the inhibition curve directly: it uses the level. Because the curve is
# smooth and always rising, a higher level always means more inhibition, so the two orderings agree.

# %% [markdown]
# ---
# # Part C. Exposure-response: from the level to the chance of a response
#
# Part C links the level of Part A to the week-12 result of each patient. It fits an S-curve that gives the chance of a
# response from two inputs: the arm's average level (as taken) and the patient's starting lesion volume. Then it uses
# the curve to forecast once daily.
#
# ## Step 9. The patients' week-12 results
#
# **The data.** Relay published each Part 1 patient's dose arm, starting lesion volume and change in lesion volume at
# week 12 (Sisk et al., ISSVA 2026, slide 7). 20 of the 32 patients had a week-12 MRI by the 15 April 2026 cutoff. A
# **response** is a fall of at least 20% in lesion volume: $y_j = 1$ if the change is $-20\%$ or lower, else $y_j = 0$.
#
# **The result.** 2 of 7 on 100 mg, 6 of 6 on 300 mg and 4 of 7 on 400 mg twice daily responded.
#
# **Why the 300 mg arm is left out of the fit.** The 300 mg arm had the smallest lesions (median 0.2 L, against 0.8 L
# and 0.9 L), and small lesions respond more often. Its 6 of 6 would pull the curve up at its level. The model is
# therefore fitted to the 14 patients of the 100 mg and 400 mg arms (since version 25 of the main report). The 300 mg
# patients still count in the common scale of Step 10, and the model then predicts their arm as a check.
#
# **Toy example 9.** Each patient is one yes/no result. In the 100 mg arm, 2 of 7 said "yes": a rate of 29%. With so few
# patients, that rate is rough: the model therefore never fits one arm alone, but one curve through all 14 patients.

# %%
show_source("sisk_issva2026_s7_patient_table.jpg", "Sisk et al., ISSVA 2026, slide 7: the per-patient table (the source of Step 9)")   # screenshot of the source

# %%
# ---- Data: Part 1 patients with a week-12 MRI (Sisk et al., ISSVA 2026, slide 7) ----------------------------------------------------
patient_text = """ID,dose_BID,baseline_L,W12
P01,100,0.4,6.3
P02,100,5.4,-2.5
P03,400,0.5,-3.5
P04,400,0.9,-6.4
P05,400,1.2,-15.9
P06,100,0.4,-18.2
P07,100,0.8,-1.4
P08,100,18.0,-12.7
P09,300,3.4,-20.7
P10,100,0.9,-21.8
P11,300,0.2,-31.4
P12,400,2.7,-36.7
P13,100,0.4,-38.1
P14,300,1.0,-41.0
P15,400,1.2,-53.7
P16,400,0.1,-44.1
P17,300,0.2,-49.0
P18,400,0.3,-50.7
P19,300,0.1,-69.3
P20,300,0.1,-70.9
"""                                                                           # ID, arm (mg BID), starting volume (L), change at week 12 (%)
patients = pd.read_csv(io.StringIO(patient_text))                             # turn the text into a table
arm_of_patient = patients["dose_BID"].values                                  # each patient's arm
responded = (patients["W12"] <= RESPONSE_CUT).values                          # y = 1 (True) for a fall of 20% or more
in_fit = np.isin(arm_of_patient, FIT_ARMS)                                    # True for the 14 patients of the 100 and 400 mg arms
step9_rows = []                                                               # one table row per arm
for arm in ARMS:                                                              # each arm
    members = arm_of_patient == arm                                           # its patients
    step9_rows.append({"arm": f"{arm} mg BID", "patients": int(members.sum()),   # how many
                       "responders": int(responded[members].sum()),          # how many responded
                       "rate (%)": responded[members].mean() * 100,           # the observed rate
                       "median lesion (L)": np.median(patients["baseline_L"][members]),   # the arm's typical lesion
                       "average level as taken (ng/mL)": arm_level[arm],      # from Step 5
                       "in the fit?": "yes" if arm in FIT_ARMS else "no (smallest lesions)"})   # used for the curve or not
step9 = pd.DataFrame(step9_rows).set_index("arm")                             # collect into a table
display(step9.round(1))                                                       # show it
check([r["responders"] for r in step9_rows] == [2, 6, 4] and in_fit.sum() == 14, "week-12 results")   # 2, 6, 4; 14 in the fit
check([r["median lesion (L)"] for r in step9_rows] == [0.8, 0.2, 0.9], "median lesions")   # 0.8, 0.2 and 0.9 L

# %%
# ---- FIGURE T12: the data the curve is fitted to: level, lesion size and result --------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
for arm in ARMS:                                                              # one column of dots per arm
    members = np.where(arm_of_patient == arm)[0]                              # its patients
    offsets = np.linspace(-0.035, 0.035, len(members))                        # spread the dots sideways (log scale: a share of the level)
    for dx, j in zip(offsets, members):                                       # each patient
        x = arm_level[arm] * np.exp(dx)                                       # the arm's level, nudged sideways
        used = arm in FIT_ARMS                                                # in the fit or not
        ax.plot(x, patients["baseline_L"][j], "o" if used else "D",           # circles for the fit, diamonds for 300 mg
                color=(ARM_COLOR[arm] if used else GREY) if responded[j] else "white",   # filled = responded
                markeredgecolor=ARM_COLOR[arm] if used else GREY, markeredgewidth=1.4, markersize=7)   # coloured ring for everyone
    ax.text(arm_level[arm], 32, f"{arm} mg BID\n{step9.loc[f'{arm} mg BID', 'responders']} of {step9.loc[f'{arm} mg BID', 'patients']}",
            ha="center", fontsize=7, color=INK)                               # the arm's name and count above its column
ax.axvline(qd_fed.mean(), color=TEAL, linestyle="--", linewidth=1)            # the once-daily level, where the forecast is read
ax.text(qd_fed.mean() * 1.02, 0.065, "400 mg QD fed\n(forecast here)", fontsize=7, color=TEAL)   # its label
ax.plot([], [], "o", color=GREY, markeredgecolor=GREY, label="responded (fall of 20% or more)")   # legend entry (an empty plot)
ax.plot([], [], "o", color="white", markeredgecolor=GREY, markeredgewidth=1.4, label="did not respond")   # legend entry
ax.plot([], [], "D", color="white", markeredgecolor=GREY, markeredgewidth=1.4, label="300 mg arm: not used to fit the curve")   # legend entry
ax.set_xscale("log"); ax.set_yscale("log")                                    # both inputs enter the model as logs
ax.set_xticks([1500, 2000, 3000, 4000, 5000, 6000]); ax.set_xticklabels(["1,500", "2,000", "3,000", "4,000", "5,000", "6,000"]); ax.minorticks_off()   # readable ticks
ax.set_yticks([0.1, 0.3, 1, 3, 10]); ax.set_yticklabels(["0.1 L", "0.3 L", "1 L", "3 L", "10 L"])   # readable ticks
ax.set_xlim(1400, 6800); ax.set_ylim(0.06, 60)                                # ranges
ax.set_xlabel("Arm's average level as taken (ng/mL, log scale)")              # x-axis title
ax.set_ylabel("Starting lesion volume (log scale)")                           # y-axis title
ax.legend(loc="center", bbox_to_anchor=(0.45, 0.62))                         # which mark is which, in the empty middle
show_figure("T12", "Step 9: the response curve is fitted to 14 yes/no results, each with a level and a lesion size",   # save, show, caption
            "One mark per Part 1 patient with a week-12 MRI. Horizontal: the average level of the patient's arm as taken "
            "(Step 5; the dots of one arm are spread a little sideways so they do not overlap). Vertical: the starting "
            "lesion volume. Filled: responded at week 12 (lesion volume down by 20% or more); open: did not. Circles: "
            "the 14 patients of the 100 mg and 400 mg arms, used to fit the curve. Grey diamonds: the 300 mg arm (6 of "
            "6, the smallest lesions), left out of the fit. Teal dashes: the once-daily level, where the forecast is read.",
            "Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); levels from Step 5")

# %% [markdown]
# ## Step 10. Two inputs on one common scale
#
# **The inputs.** For patient $j$: the log of the arm's average level, $x_{C,j} = \ln \bar C_{\text{arm}(j)}$, and the
# log of the starting lesion volume, $x_{V,j} = \log_{10} V_j$. Logs, because a doubling of the level (or a tenfold
# larger lesion) should matter the same at any starting point.
#
# **The common scale (z-scores).** Each input is centred on its mean over all 20 scanned patients and divided by its
# standard deviation (SD):
#
# $$z_{C,j} = \frac{x_{C,j} - \mu_C}{s_C}, \qquad z_{V,j} = \frac{x_{V,j} - \mu_V}{s_V}.$$
#
# A z-score of 0 is an average patient; +1 is one SD above. This puts both inputs on the same scale, so the same grid of
# candidate slopes (Step 14) and the same mild preference for flat slopes (Step 13) suit both.
#
# **What one step means.** One step of $z_C$ is a level $e^{s_C}$ times higher; one step of $z_V$ is a lesion
# $10^{s_V}$ times larger. A tenfold larger lesion is $1/s_V$ steps.
#
# **Toy example 10.** Three patients with log levels 7, 8 and 9 have a mean of 8 and an SD of 0.816. Their z-scores are
# $-1.22$, 0 and $+1.22$.

# %%
# ---- Toy example 10 --------------------------------------------------------------------------------------------------------------
toy_x = np.array([7.0, 8.0, 9.0])                                             # three log levels
print(f"Toy 10: mean {toy_x.mean():.0f}, SD {toy_x.std():.3f}, z-scores {np.round((toy_x - toy_x.mean()) / toy_x.std(), 2)}")   # -1.22, 0, 1.22

# ---- The two inputs and their common scale -----------------------------------------------------------------------------------------
log_level = np.log([arm_level[arm] for arm in arm_of_patient])                # x_C: ln of the arm's level as taken, per patient
log_volume = np.log10(patients["baseline_L"].values)                          # x_V: log10 of the starting volume, per patient
inputs = np.column_stack([log_level, log_volume])                             # two inputs per patient (20 rows)
centre, spread = inputs.mean(axis=0), inputs.std(axis=0)                      # mu and s of each input, over all 20 patients
X = np.column_stack([np.ones(len(patients)), (inputs - centre) / spread])     # a 1 (for a), then z_C and z_V: one row per patient
print(f"Level: mean of ln = {centre[0]:.4f} (= {np.exp(centre[0]):,.0f} ng/mL), SD = {spread[0]:.4f}: one step = x {np.exp(spread[0]):.2f} in level")   # the level scale
print(f"Size: mean of log10 = {centre[1]:.4f} (= {10 ** centre[1]:.2f} L), SD = {spread[1]:.4f}: one step = x {10 ** spread[1]:.2f} in volume; "
      f"tenfold = {1 / spread[1]:.2f} steps")                                 # the size scale
j = 4                                                                         # worked example: P05 (row 5, counting from 1)
print(f"P05 (400 mg, {patients['baseline_L'][j]} L): z_C = (ln {arm_level[400]:,.1f} - {centre[0]:.4f}) / {spread[0]:.4f} = "
      f"({log_level[j]:.4f} - {centre[0]:.4f}) / {spread[0]:.4f} = {X[j, 1]:.3f}; "
      f"z_V = (log10 {patients['baseline_L'][j]} - ({centre[1]:.4f})) / {spread[1]:.4f} = {X[j, 2]:.3f}")   # one patient by hand
check((round(spread[1], 3), round(X[j, 1], 3), round(X[j, 2], 3)) == (0.584, 0.888, 0.435), "z-scores")   # the numbers in the text

# %% [markdown]
# ## Step 11. The S-curve: chance, odds and log-odds
#
# **Three ways to say the same thing.** A *chance* $p$ runs from 0 to 1 (0% to 100%). The *odds* compare yes to no:
# $p/(1-p)$, from 0 to infinity. The *log-odds* (the score) is the log of the odds, from minus to plus infinity:
#
# $$\text{odds} = \frac{p}{1-p}, \qquad \eta = \ln\frac{p}{1-p}, \qquad p = \frac{1}{1 + e^{-\eta}}.$$
#
# **The model.** The score of patient $j$ is a straight line in the two inputs, and the S-curve turns it into a chance:
#
# $$\eta_j = a + b\,z_{C,j} + c\,z_{V,j}, \qquad P(\text{response}_j) = \frac{1}{1 + e^{-\eta_j}}.$$
#
# $a$ is the score of a patient at the centre of both inputs. $b$ is how much the score rises for one step of level;
# $c$ for one step of lesion size (negative if larger lesions respond less). Each step multiplies the odds by $e^{b}$
# or $e^{c}$; a tenfold larger lesion multiplies them by $e^{c / s_V}$ (the odds ratio).
#
# **Toy example 11.** A chance of 60% is odds of $0.6/0.4 = 1.5$ and a score of $\ln 1.5 = 0.405$. A score of 0 is a
# chance of 50%; +1 is 73%; -1 is 27%; +2 is 88%. The S-curve keeps every chance between 0% and 100%, whatever the score.

# %%
# ---- Toy example 11 --------------------------------------------------------------------------------------------------------------
def s_curve(score):                                                           # a small function, used below (what it does is in the next line)
    """The logistic S-curve: turns a score (log-odds) into a chance between 0 and 1."""
    return 1 / (1 + np.exp(-score))                                           # p = 1 / (1 + e^-score)


print(f"Toy 11: 60% -> odds {0.6 / 0.4:.1f} -> score {np.log(1.5):.3f}; back: {s_curve(np.log(1.5)):.0%}")   # there and back
print("Toy 11: scores -2, -1, 0, 1, 2 give chances", [f"{s_curve(v):.0%}" for v in [-2, -1, 0, 1, 2]])   # 12%, 27%, 50%, 73%, 88%
check([round(s_curve(v) * 100) for v in [-1, 0, 1, 2]] == [27, 50, 73, 88], "toy 11")   # the numbers in the text

# %% [markdown]
# ## Step 12. How well one candidate curve fits the 14 patients: the likelihood
#
# **The idea.** Take one candidate $(a, b, c)$. It gives each patient a chance of a response. If the patient responded,
# the curve "bet" $p_j$ on what happened; if not, it bet $1 - p_j$. A good curve bets high on what actually happened.
# The **likelihood** is the chance that the curve gives to all 14 results together. The patients are independent, so the
# chances multiply:
#
# $$L(a, b, c) = \prod_{j \in F} p_j^{\,y_j}\,(1 - p_j)^{1 - y_j}, \qquad \ln L = \sum_{j \in F} \left[y_j \ln p_j + (1 - y_j)\ln(1 - p_j)\right].$$
#
# $F$ is the set of 14 patients of the 100 mg and 400 mg arms. The product of 14 numbers below 1 is very small, so the
# code adds logs instead (the same information, easier for a computer).
#
# **This is where each patient comes in.** Every patient puts one number into the product. A responder with a low
# chance under a curve (the curve did not expect the response) pulls that curve's likelihood down a lot.
#
# **Toy example 12.** A curve that gives every one of 7 patients a 30% chance, when 2 responded and 5 did not, has
# likelihood $0.3^2 \times 0.7^5 = 0.0151$. A curve that says 50% has $0.5^7 = 0.0078$: about half as likely.
#
# **Worked example.** Below: the best curve of Step 14, $(a, b, c) = (-0.2, 0.4, -0.6)$, patient by patient, against the
# flat curve $(0, 0, 0)$, which gives everyone 50%.

# %%
# ---- Toy example 12 --------------------------------------------------------------------------------------------------------------
print(f"Toy 12: 0.3^2 x 0.7^5 = {0.3 ** 2 * 0.7 ** 5:.4f}; 0.5^7 = {0.5 ** 7:.4f}")   # 0.0151 and 0.0078

# ---- One candidate, patient by patient -------------------------------------------------------------------------------------------
X_fit, y_fit = X[in_fit], responded[in_fit]                                   # the 14 patients of the fit: inputs and results
best_triple = np.array([-0.2, 0.4, -0.6])                                     # the candidate (a, b, c) to work through
score = X_fit @ best_triple                                                   # eta = a x 1 + b x z_C + c x z_V, per patient
chance = s_curve(score)                                                       # p: the curve's chance of a response, per patient
bet_on_what_happened = np.where(y_fit, chance, 1 - chance)                    # p if responded, 1 - p if not
worked = pd.DataFrame({"ID": patients["ID"][in_fit].values,                   # the patient
                       "arm": arm_of_patient[in_fit],                         # its arm
                       "z_C": X_fit[:, 1], "z_V": X_fit[:, 2],                # its two scaled inputs
                       "score a + b z_C + c z_V": score,                      # the straight line
                       "chance p": chance,                                    # through the S-curve
                       "responded": np.where(y_fit, "yes", "no"),             # what happened
                       "chance of what happened": bet_on_what_happened,       # p or 1 - p
                       "flat curve (0, 0, 0)": 0.5})                          # the flat curve gives everyone 50%
display(worked.round(3))                                                      # show the working
likelihood_best = np.prod(bet_on_what_happened)                               # the product of the 14 numbers
likelihood_flat = 0.5 ** len(y_fit)                                           # 0.5 multiplied 14 times
print(f"(-0.2, 0.4, -0.6): product = {likelihood_best:.6f}; log = {np.log(likelihood_best):.3f}")   # the likelihood and its log
print(f"(0, 0, 0): product = 0.5^14 = {likelihood_flat:.6f}; log = {np.log(likelihood_flat):.3f}")   # the flat curve
print(f"The data are {likelihood_best / likelihood_flat:.2f} times as likely under (-0.2, 0.4, -0.6) as under the flat curve")   # the likelihood ratio
print(f"Example: P16 (400 mg, 0.1 L): score {score[worked['ID'] == 'P16'][0]:.2f} -> chance {chance[worked['ID'] == 'P16'][0]:.0%}; "
      f"P08 (100 mg, 18 L): score {score[worked['ID'] == 'P08'][0]:.2f} -> chance {chance[worked['ID'] == 'P08'][0]:.0%}")   # two patients
check(round(likelihood_best, 6) == 0.000212 and round(np.log(likelihood_best), 2) == -8.46, "likelihood")   # the numbers in the text
check(round(likelihood_best / likelihood_flat, 2) == 3.47, "likelihood ratio")   # 3.47 times

# %%
# ---- FIGURE T13: the S-curve, with three patients under the best candidate ----------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
score_axis = np.linspace(-4, 4, 200)                                          # scores to draw over
ax.plot(score_axis, s_curve(score_axis) * 100, color=PLUM, linewidth=2, label="p = 1 / (1 + e^-score)")   # the S-curve
for pid, color in [("P08", ARM_COLOR[100]), ("P05", ARM_COLOR[400]), ("P16", ARM_COLOR[400])]:   # three patients
    k = np.where(worked["ID"] == pid)[0][0]                                   # its row in the worked table
    ax.plot(score[k], chance[k] * 100, "o", color=color, markersize=8, markeredgecolor=INK, markeredgewidth=0.6)   # its point on the curve
    row = patients[patients["ID"] == pid].iloc[0]                             # its data
    label_place = {"P08": (-3.9, 24), "P05": (1.15, 30), "P16": (-1.2, 84)}[pid]   # where its label goes, clear of the curve
    ax.annotate(f"{pid}: {row['dose_BID']} mg, {row['baseline_L']} L\nscore {score[k]:.2f} -> {chance[k]:.0%}",   # its label
                xy=(score[k], chance[k] * 100), xytext=label_place,           # from the label to the point
                fontsize=7, arrowprops={"arrowstyle": "-", "color": INK_SOFT, "linewidth": 0.6})   # a thin line
for value in [-1, 0, 1]:                                                      # three reference scores
    ax.plot([value, value], [0, s_curve(value) * 100], color=LIGHT, linestyle=":", linewidth=0.8)   # up to the curve
    ax.text(value, 2, f"{s_curve(value):.0%}", ha="center", fontsize=7, color=INK_SOFT)   # the chance there
ax.set_xlim(-4, 4); ax.set_ylim(0, 100)                                       # ranges
ax.set_xlabel("Score (log-odds) = a + b x z_C + c x z_V")                     # x-axis title
ax.set_ylabel("Chance of a response (%)")                                     # y-axis title
ax.legend(loc="upper left")                                                   # which line is which
show_figure("T13", "Step 11: the S-curve turns any score into a chance between 0% and 100%",   # save, show, caption
            "The logistic S-curve. Horizontal: the score (log of the odds); vertical: the chance. A score of 0 is 50%, "
            "+1 is 73%, -1 is 27% (dotted). Dots: three patients under the best candidate curve (a, b, c) = (-0.2, 0.4, "
            "-0.6). P16 (400 mg, smallest lesion) gets a high score; P08 (100 mg, largest lesion, 18 L) a low one; P05 "
            "(400 mg, 1.2 L) sits near 50%.",
            "Calculated here from the patients of Step 9")

# %%
# ---- FIGURE T14: the chance each candidate gives to what happened, patient by patient ---------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
positions_x = np.arange(len(worked))                                          # one slot per patient
ax.bar(positions_x - 0.2, worked["chance of what happened"], width=0.4, color=PLUM, label=f"best candidate (-0.2, 0.4, -0.6): product {likelihood_best:.6f}")   # the best curve
ax.bar(positions_x + 0.2, worked["flat curve (0, 0, 0)"], width=0.4, color=LIGHT, label=f"flat curve (0, 0, 0): product 0.5^14 = {likelihood_flat:.6f}")   # the flat curve
ax.set_xticks(positions_x)                                                    # one tick per patient
ax.set_xticklabels([f"{pid}\n{arm} mg\n{result}" for pid, arm, result in zip(worked["ID"], worked["arm"], worked["responded"])], fontsize=7)   # ID, arm and result
ax.set_ylim(0, 1); ax.set_xlim(-0.6, len(worked) - 0.4)                       # ranges
ax.set_ylabel("Chance the curve gave to what happened")                       # y-axis title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
ax.legend(loc="upper left", ncol=1)                                           # which bar is which
show_figure("T14", "Step 12: the likelihood multiplies, patient by patient, the chance a curve gave to what actually happened",   # save, show, caption
            "For each of the 14 patients in the fit (arm and result under the bars): the chance the candidate gave to "
            "the actual result, p for a responder and 1 - p for a non-responder. Plum: the best candidate (-0.2, 0.4, "
            "-0.6). Grey: the flat curve (0, 0, 0), which gives everyone 50%. The likelihood is the product of the 14 "
            "bars: 0.000212 for the best candidate and 0.000061 for the flat one, so the data are 3.47 times as likely "
            "under the best candidate. It wins most on the large-lesion non-responders (P02, P08) and the small-lesion "
            "responder P16; it loses on responders it did not expect (P10, P12, P13).",
            "Calculated here from the patients of Step 9")

# %% [markdown]
# ## Step 13. A mild preference for flatter curves (the prior)
#
# **Why.** 14 patients are few. With few data, the best-fitting curve can be very steep by chance. The model therefore
# gives every candidate a second factor that prefers slopes near zero, before it looks at the data:
#
# $$\pi(b, c) = \exp\!\left(-\frac{b^2 + c^2}{2 \cdot 1.5^2}\right).$$
#
# This is a bell curve with an SD of 1.5 for each slope (`SLOPE_PRIOR`). There is no preference on $a$. A slope of 1.5
# keeps $e^{-1/2} = 61\%$ of the weight of a flat slope; a slope of 3 keeps $e^{-2} = 14\%$.
#
# **Toy example 13.** For the best candidate, $b = 0.4$ and $c = -0.6$: $(0.16 + 0.36) / 4.5 = 0.116$, and
# $e^{-0.116} = 0.891$. For $b = 2$, $c = -2$: $8 / 4.5 = 1.78$ and $e^{-1.78} = 0.169$.

# %%
# ---- Toy example 13 ----------------------------------------------------------------------------------------------------------------
prior = lambda b, c: np.exp(-(b ** 2 + c ** 2) / (2 * SLOPE_PRIOR ** 2))      # the prior factor of a pair of slopes
prior_rows = [{"b": b, "c": c, "(b^2 + c^2) / 4.5": (b ** 2 + c ** 2) / (2 * SLOPE_PRIOR ** 2), "prior factor": prior(b, c)}   # one row per example
              for b, c in [(0, 0), (0.4, -0.6), (1, -1), (1.5, 0), (2, -2), (3, 0), (4, -4)]]   # a few pairs of slopes
display(pd.DataFrame(prior_rows).round(4))                                     # show them
check((round(prior(0.4, -0.6), 3), round(prior(2, -2), 3), round(prior(1.5, 0), 2), round(prior(3, 0), 2)) == (0.891, 0.169, 0.61, 0.14), "prior")   # numbers in the text

# %%
# ---- FIGURE T15: the prior factor for one slope ---------------------------------------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
slope_axis = np.linspace(-4, 4, 200)                                          # slopes from -4 to 4
ax.plot(slope_axis, prior(slope_axis, 0), color=PLUM, linewidth=2, label="prior factor exp(-slope^2 / 4.5), other slope at 0")   # the bell
ax.plot(np.linspace(-4, 4, GRID_POINTS), prior(np.linspace(-4, 4, GRID_POINTS), 0), "o", color=PLUM, markersize=3, label="the 41 grid values of Step 14")   # the grid
for value, name in [(0.4, "b = 0.4"), (-0.6, "c = -0.6"), (1.5, "1.5"), (3.0, "3")]:   # four reference slopes
    ax.plot([value, value], [0, prior(value, 0)], color=GOLD, linestyle="--", linewidth=0.8)   # up to the curve
    ax.text(value + (-0.12 if value < 0 else 0.12), prior(value, 0) + 0.05, f"{name}: {prior(value, 0):.2f}",   # its factor, beside the curve
            ha="right" if value < 0 else "left", fontsize=7)                  # left of negative slopes, right of positive ones
ax.set_xlim(-4.2, 4.2); ax.set_ylim(0, 1.12)                                  # ranges
ax.set_xlabel("Slope value (b or c, scaled units)")                           # x-axis title
ax.set_ylabel("Prior factor (1 = no penalty)")                                # y-axis title
ax.legend(loc="upper left")                                                   # which line is which
show_figure("T15", "Step 13: the prior keeps most of the weight for gentle slopes and little for steep ones",   # save, show, caption
            "The prior factor for one slope, with the other slope at zero: a bell curve with an SD of 1.5. A candidate's "
            "weight is its likelihood times this factor (for b and c together, the two factors multiply). The best "
            "candidate's slopes (b = 0.4, c = -0.6) lose little; a slope of 3 keeps 14%. Dots: the 41 grid values each "
            "slope can take.",
            "Model setting SLOPE_PRIOR = 1.5 (a modelling choice in the main report)")

# %% [markdown]
# ## Step 14. Every candidate curve, weighed
#
# **The grid.** Each of $a$, $b$ and $c$ can take 41 values: $-4, -3.8, \dots, 3.8, 4$ (steps of 0.2). Every combination
# is one candidate curve: $41^3 = 68{,}921$ candidates. Nobody chooses the best one by hand: the code works out the
# weight of each, and the data decide.
#
# **The weight.** Likelihood (Step 12) times prior (Step 13), then scaled so that all weights add up to 1:
#
# $$w(a, b, c) = \frac{L(a, b, c)\,\pi(b, c)}{\sum_{\text{all candidates}} L\,\pi}.$$
#
# In logs (as the code does it): $\ln w = \ln L + \ln \pi + \text{constant}$. The code subtracts the largest value before
# it takes $e^{(\cdot)}$, so no number gets too small for the computer; the scaling at the end removes that constant.
#
# **The best candidate.** $(-0.2, 0.4, -0.6)$ has the largest weight, but only 0.23% of the total: many other curves fit
# almost as well. That is why the model never uses one curve alone, but all of them with their weights.
#
# **Toy example 14.** With 3 values for each coefficient ($-1, 0, 1$), there would be $3^3 = 27$ candidates. The code
# lists the first five, in the order that `itertools.product` makes them.
#
# **A check with a smooth search.** `minimize` searches all real numbers, not only the grid. Without the prior it finds
# the maximum-likelihood curve; with the prior, the curve of largest weight. The grid's best candidate is the grid point
# nearest the second.

# %%
# ---- Toy example 14 ----------------------------------------------------------------------------------------------------------------
toy_grid = list(itertools.product([-1, 0, 1], repeat=3))                      # every (a, b, c) with values -1, 0, 1
print(f"Toy 14: {len(toy_grid)} candidates; the first five: {toy_grid[:5]}")  # 27 candidates

# ---- The grid and the weights --------------------------------------------------------------------------------------------------------
grid_values = np.linspace(GRID_LOW, GRID_HIGH, GRID_POINTS)                   # -4, -3.8, ..., 4
grid = np.array(list(itertools.product(grid_values, repeat=3)))               # every (a, b, c): 68,921 rows x 3 columns
all_scores = grid @ X_fit.T                                                   # each candidate's score for each patient: 68,921 x 14
all_chances = s_curve(all_scores)                                             # each candidate's chance for each patient
log_likelihood = np.where(y_fit, np.log(all_chances), np.log(1 - all_chances)).sum(axis=1)   # ln L, per candidate
log_prior = -0.5 * ((grid[:, 1:] / SLOPE_PRIOR) ** 2).sum(axis=1)             # ln pi, per candidate
log_weight = log_likelihood + log_prior                                       # ln of likelihood x prior
weight = np.exp(log_weight - log_weight.max())                                # back from logs (the best candidate gets 1)
weight = weight / weight.sum()                                                # scaled so that the weights add up to 1
order = np.argsort(weight)[::-1]                                              # candidates from heaviest to lightest
top = pd.DataFrame({"a": grid[order[:6], 0], "b": grid[order[:6], 1], "c": grid[order[:6], 2],   # the six heaviest candidates
                    "likelihood": np.exp(log_likelihood[order[:6]]), "prior": np.exp(log_prior[order[:6]]),   # their two factors
                    "weight (%)": weight[order[:6]] * 100})                   # their weights
display(top.round(5))                                                         # show them
flat = np.where((grid == 0).all(axis=1))[0][0]                                # the row of the flat curve (0, 0, 0)
print(f"{len(grid):,} candidates. Best: {tuple(grid[order[0]].round(1).tolist())} with {weight[order[0]]:.2%} of the weight; "
      f"flat (0, 0, 0): {weight[flat]:.3%}; ratio {weight[order[0]] / weight[flat]:.2f} (= likelihood ratio 3.47 x prior 0.891)")   # the best against flat
print(f"Share of the weight with b > 0 (higher level, better odds): {weight[grid[:, 1] > 0].sum():.0%}; "
      f"with c < 0 (larger lesion, worse odds): {weight[grid[:, 2] < 0].sum():.0%}")   # how sure the data are of each direction
print(f"Weighted average of (a, b, c): {tuple((weight @ grid).round(2).tolist())}")    # the centre of all candidates
negative_log_likelihood = lambda th: -np.sum(np.where(y_fit, np.log(s_curve(X_fit @ th)), np.log(1 - s_curve(X_fit @ th))))   # -ln L for any (a, b, c)
best_smooth = minimize(negative_log_likelihood, np.zeros(3)).x                # the maximum-likelihood curve
best_with_prior = minimize(lambda th: negative_log_likelihood(th) + 0.5 * np.sum((th[1:] / SLOPE_PRIOR) ** 2), np.zeros(3)).x   # with the prior
print(f"Smooth search: maximum likelihood {tuple(best_smooth.round(2).tolist())}; with the prior {tuple(best_with_prior.round(2).tolist())}")   # the two smooth answers
check(tuple(grid[order[0]].round(1)) == (-0.2, 0.4, -0.6) and round(weight[order[0]] * 100, 2) == 0.23, "best candidate")   # the numbers in the text
check((round(weight[grid[:, 1] > 0].sum() * 100), round(weight[grid[:, 2] < 0].sum() * 100)) == (78, 83), "direction shares")   # 78% and 83%
check(tuple(best_smooth.round(2)) == (-0.09, 0.45, -0.76) and tuple(best_with_prior.round(2)) == (-0.12, 0.41, -0.60), "smooth search")   # as in the text

# %%
# ---- FIGURE T16: the weight over the two slopes (added up over a) -------------------------------------------------------------------
weight_bc = weight.reshape(GRID_POINTS, GRID_POINTS, GRID_POINTS).sum(axis=0)   # weight[a, b, c] -> add up over a: weight[b, c]
plum_scale = LinearSegmentedColormap.from_list("plum_scale", ["white", PLUM_TONES[3], PLUM])   # white to plum
fig, ax = plt.subplots()                                                      # one chart
picture = ax.imshow(weight_bc.T * 100, origin="lower", cmap=plum_scale, aspect="auto",   # rows = c, columns = b
                    extent=[GRID_LOW - 0.1, GRID_HIGH + 0.1, GRID_LOW - 0.1, GRID_HIGH + 0.1])   # each cell centred on its grid value
colour_bar = fig.colorbar(picture, ax=ax, shrink=0.9)                         # the colour key
colour_bar.set_label("Share of all weight in the cell (%)")                   # its title
ax.axvline(0, color=INK_SOFT, linewidth=0.6); ax.axhline(0, color=INK_SOFT, linewidth=0.6)   # b = 0 and c = 0
ax.plot(0.4, -0.6, "s", color=GOLD, markersize=8, markeredgecolor=INK, label="best grid candidate (b, c) = (0.4, -0.6)")   # the best candidate
ax.plot(*best_with_prior[1:], "x", color=INK, markeredgecolor=INK, markersize=8, markeredgewidth=1.5, label=f"smooth search with the prior ({best_with_prior[1]:.2f}, {best_with_prior[2]:.2f})")   # MAP
ax.plot(*best_smooth[1:], "+", color=TEAL, markeredgecolor=TEAL, markersize=10, markeredgewidth=1.5, label=f"maximum likelihood, no prior ({best_smooth[1]:.2f}, {best_smooth[2]:.2f})")   # ML
ax.text(3.9, 3.7, f"b > 0: {weight[grid[:, 1] > 0].sum():.0%} of the weight", ha="right", fontsize=7)   # share right of b = 0
ax.text(3.9, -3.8, f"c < 0: {weight[grid[:, 2] < 0].sum():.0%} of the weight", ha="right", fontsize=7)   # share below c = 0
ax.set_xlim(GRID_LOW, GRID_HIGH); ax.set_ylim(GRID_LOW, GRID_HIGH)            # the grid's range
ax.grid(False)                                                                # no gridlines over the heat map
ax.set_xlabel("b: slope of the level (per step of z_C)")                      # x-axis title
ax.set_ylabel("c: slope of the lesion size (per step of z_V)")                # y-axis title
ax.legend(loc="upper left")                                                   # which mark is which
show_figure("T16", "Step 14: the data put most of the weight on a positive level slope and a negative size slope",   # save, show, caption
            "Heat map of the weight of the 68,921 candidate curves over the two slopes, added up over the 41 values of "
            "a. Darker cells hold more weight. Right of the vertical line: higher level, better odds (78% of the "
            "weight). Below the horizontal line: larger lesion, worse odds (83%). Gold square: the single best "
            "candidate on the grid; black cross: the best curve of a smooth search with the same prior (the grid's best "
            "is its nearest grid point); teal plus: the best curve without the prior, a little steeper. The weight is "
            "spread widely: 14 patients cannot pin the slopes down.",
            "Calculated here from the 14 patients of the 100 mg and 400 mg arms (Step 9)")

# %% [markdown]
# ## Step 15. 20,000 plausible curves, drawn by weight
#
# **The idea: a weighted lottery.** Each candidate gets lottery tickets in proportion to its weight. The model draws
# 20,000 tickets (with replacement). Heavy candidates come up often, light ones rarely. The 20,000 drawn curves are a
# sample of "curves that fit the data", in the right proportions. Their spread is the model's uncertainty.
#
# **Toy example 15.** Three candidates with weights 50%, 30% and 20%, drawn 10,000 times, come up about 5,000, 3,000 and
# 2,000 times.
#
# **Note.** Drawing is a shortcut. Any average over the drawn curves is close to the exact weighted average over all
# 68,921 candidates. Step 16 shows both.

# %%
# ---- Toy example 15 ----------------------------------------------------------------------------------------------------------------
toy_draws = np.random.default_rng(1).choice(3, size=10000, p=[0.5, 0.3, 0.2])   # 10,000 tickets from three candidates
print("Toy 15: drawn", np.bincount(toy_draws), "times (weights 50%, 30%, 20%)")   # about 5,000, 3,000, 2,000

# ---- The draws -----------------------------------------------------------------------------------------------------------------------
picks = rng.choice(len(grid), size=N_DRAWS, p=weight)                         # 20,000 rows of the grid, chosen by weight
coef = grid[picks]                                                            # their (a, b, c): 20,000 x 3
print(f"{N_DRAWS:,} draws; {len(np.unique(picks)):,} different candidates among them; the best candidate came up "
      f"{np.sum(picks == order[0])} times (expected {N_DRAWS * weight[order[0]]:.0f})")   # what the lottery did


def response_chance(level, log10_volumes, coefficients):                      # a small function, used below (what it does is in the next line)
    """Chance of a response at a level (ng/mL) for lesions of given log10 volume: one row per curve, one column per lesion."""
    z_level = (np.log(level) - centre[0]) / spread[0]                         # the level on the common scale
    z_size = (np.atleast_1d(log10_volumes) - centre[1]) / spread[1]           # the volumes on the common scale
    scores = coefficients[:, [0]] + coefficients[:, [1]] * z_level + coefficients[:, [2]] * z_size[None, :]   # a + b z_C + c z_V
    return s_curve(scores)                                                    # through the S-curve


forecast_volume = log_volume[in_fit]                                          # the 14 lesion sizes of the fitted arms
typical_size = np.array([forecast_volume.mean()])                             # their average log10 volume (a "typical" lesion)
print(f"A typical lesion of the fitted arms: log10 = {typical_size[0]:.3f} ({10 ** typical_size[0]:.2f} L)")   # its size

# %%
# ---- FIGURE T17: drawn curves against the level, for a typical lesion -----------------------------------------------------------------
level_axis = np.exp(np.linspace(np.log(1200), np.log(8000), 80))              # levels to draw over (ng/mL)
curves = np.column_stack([response_chance(level, typical_size, coef)[:, 0] for level in level_axis])   # 20,000 curves x 80 levels
fig, ax = plt.subplots()                                                      # one chart
for k in range(100):                                                          # the first 100 drawn curves
    ax.plot(level_axis, curves[k] * 100, color=PLUM_TONES[3], linewidth=0.5, alpha=0.5)   # thin, pale
ax.fill_between(level_axis, np.percentile(curves, 10, axis=0) * 100, np.percentile(curves, 90, axis=0) * 100,
                color=PLUM, alpha=0.15, linewidth=0, label="80% of the 20,000 drawn curves")   # the band
ax.plot(level_axis, curves.mean(axis=0) * 100, color=PLUM, linewidth=2, label="average of the drawn curves")   # the centre
ax.plot([], [], color=PLUM_TONES[3], linewidth=0.8, label="100 of the drawn curves")   # legend entry for the thin lines
for arm in ARMS:                                                              # the observed arm rates
    used = arm in FIT_ARMS                                                    # in the fit or not
    ax.plot(arm_level[arm], step9.loc[f"{arm} mg BID", "rate (%)"], "o" if used else "D", color=ARM_COLOR[arm] if used else "white",
            markeredgecolor=ARM_COLOR[arm], markeredgewidth=1.6, markersize=8,
            label=f"{arm} mg BID observed: {step9.loc[f'{arm} mg BID', 'responders']} of {step9.loc[f'{arm} mg BID', 'patients']}" + ("" if used else " (not in the fit)"))   # observed
ax.axvline(qd_fed.mean(), color=TEAL, linestyle="--", linewidth=1)            # the once-daily level
ax.text(qd_fed.mean() * 1.02, 4, "400 mg QD fed", color=TEAL, fontsize=7)     # its label
ax.set_xscale("log"); ax.minorticks_off()                                     # log scale, as the model uses
ax.set_xticks([1500, 2000, 3000, 4000, 6000, 8000]); ax.set_xticklabels(["1,500", "2,000", "3,000", "4,000", "6,000", "8,000"])   # readable ticks
ax.set_xlim(1200, 8000); ax.set_ylim(0, 105)                                  # ranges
ax.set_xlabel("Average level (ng/mL, log scale)")                             # x-axis title
ax.set_ylabel("Chance of a response at week 12 (%)")                          # y-axis title
ax.legend(loc="upper left")                                                   # which mark is which
show_figure("T17", "Step 15: the drawn curves agree that response rises with the level, but not on how steeply",   # save, show, caption
            f"The chance of a response against the level, for a lesion of typical size in the two fitted arms "
            f"({10 ** typical_size[0]:.2f} L). Thin lines: 100 of the 20,000 curves drawn by weight; band: the middle "
            "80% of all 20,000 at each level; thick line: their average. Dots: the observed rates of the arms at their "
            "levels (the 300 mg diamond is not in the fit, and its patients had smaller lesions than this typical one). "
            "Teal dashes: the once-daily level, where Step 16 reads the forecast.",
            "Calculated here from the 14 patients of the 100 mg and 400 mg arms (Step 9) and the levels of Step 5")

# %% [markdown]
# ## Step 16. The once-daily forecast
#
# **The idea.** A forecast for a group of patients must average over their lesion sizes. The model reads every curve at
# the once-daily level for each of the 14 lesions of the fitted arms, and averages over the 14. Each curve gives one
# plausible response rate:
#
# $$\hat p_{\text{QD}}(a, b, c) = \frac{1}{14}\sum_{j \in F} P\!\left(\bar C_{\text{QD}}, V_j \mid a, b, c\right).$$
#
# The forecast is the weighted average of $\hat p_{\text{QD}}$ over all candidates; its 80% range runs from the 10th to
# the 90th percentile of the weighted values:
#
# $$\bar p_{\text{QD}} = \sum_{\text{candidates}} w(a, b, c)\,\hat p_{\text{QD}}(a, b, c).$$
#
# **Toy example 16.** Under one curve, a 0.2 L lesion might have a 60% chance and a 3 L lesion a 30% chance. A group made
# of one of each responds at $(60\% + 30\%)/2 = 45\%$. The code prints the real numbers for these two sizes under the
# best candidate.

# %%
# ---- Toy example 16 ----------------------------------------------------------------------------------------------------------------
toy_two = response_chance(qd_fed.mean(), np.log10([0.2, 3.0]), best_triple[None, :])[0]   # the best candidate, two lesions
print(f"Toy 16 (best candidate, once daily): 0.2 L {toy_two[0]:.0%}, 3 L {toy_two[1]:.0%}; the group of two {toy_two.mean():.0%}")   # their average

# ---- The exact weighted forecast over all 68,921 candidates -----------------------------------------------------------------------
rate_qd_each = response_chance(qd_fed.mean(), forecast_volume, grid).mean(axis=1)   # p_hat for every candidate (average over 14 lesions)
forecast_exact = weight @ rate_qd_each                                        # the weighted average


def weighted_percentile(values, weights, share):                              # a small function, used below (what it does is in the next line)
    """The value below which the given share of the weight lies (for example share 0.1 gives the 10th percentile)."""
    sorted_index = np.argsort(values)                                         # values from low to high
    running_weight = np.cumsum(weights[sorted_index])                         # weight at or below each value
    return values[sorted_index][np.searchsorted(running_weight, share)]       # the first value that reaches the share


low_exact, high_exact = weighted_percentile(rate_qd_each, weight, 0.1), weighted_percentile(rate_qd_each, weight, 0.9)   # the 80% range
rate_qd_drawn = response_chance(qd_fed.mean(), forecast_volume, coef).mean(axis=1)   # p_hat for each of the 20,000 drawn curves
print(f"Exact over all candidates: {forecast_exact:.1%} (80% range {low_exact:.1%} to {high_exact:.1%})")   # the forecast
print(f"From the 20,000 drawn curves: {rate_qd_drawn.mean():.1%} (80% range {np.percentile(rate_qd_drawn, 10):.1%} to "
      f"{np.percentile(rate_qd_drawn, 90):.1%}): the same, within the noise of drawing")   # the shortcut
same_lesions = {}                                                             # regimen -> exact weighted rate at the same 14 lesions
for name, level in [("100 mg BID", arm_level[100]), ("400 mg QD fed", qd_fed.mean()), ("300 mg BID", arm_level[300]),
                    ("400 mg BID as taken", arm_level[400])]:                 # the four regimens of the response model
    same_lesions[name] = weight @ response_chance(level, forecast_volume, grid).mean(axis=1)   # read at the same 14 lesions
print("At the same 14 lesions:", ", ".join(f"{name} {rate:.0%}" for name, rate in same_lesions.items()))   # a fair comparison
check(round(forecast_exact * 100, 1) == 44.8 and (round(low_exact * 100), round(high_exact * 100)) == (28, 62), "forecast")   # 44.8% (28% to 62%)
check([round(v * 100) for v in same_lesions.values()] == [32, 45, 50, 53], "same-lesion rates")   # 32%, 45%, 50%, 53%

# %%
# ---- FIGURE T18: the spread of plausible once-daily response rates ---------------------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
bins = np.linspace(0, 1, 41)                                                  # bins 2.5 points wide
heights, edges = np.histogram(rate_qd_each, bins=bins, weights=weight)        # weight of the candidates in each bin
ax.bar(edges[:-1] * 100, heights * 100, width=2.5, align="edge", color=[TEAL if low_exact <= e < high_exact else PLUM_TONES[4] for e in edges[:-1]],
       edgecolor="white", linewidth=0.5)                                      # bars: teal inside the 80% range
ax.axvline(forecast_exact * 100, color=INK, linewidth=1.2)                    # the forecast
ax.text(forecast_exact * 100 + 1, heights.max() * 100 * 0.97, f"forecast {forecast_exact:.1%}", fontsize=7)   # its label
for value, name in [(low_exact, "10th percentile"), (high_exact, "90th percentile")]:   # the two ends of the 80% range
    ax.axvline(value * 100, color=TEAL, linestyle="--", linewidth=0.8)        # a dashed line at that rate
    ax.text(value * 100 + (-1 if value < forecast_exact else 1), heights.max() * 100 * 0.6, f"{name}\n{value:.0%}",   # its name and value
            ha="right" if value < forecast_exact else "left", fontsize=7, color=TEAL)   # outside the range
ax.set_xlim(0, 100); ax.set_ylim(bottom=0)                                    # rates
ax.set_xlabel("Once-daily week-12 response rate given by a candidate curve (%)")   # x-axis title
ax.set_ylabel("Share of all weight (%)")                                      # y-axis title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
ax.legend(handles=[Patch(color=TEAL, label="the middle 80% of the weight"), Patch(color=PLUM_TONES[4], label="the lowest and highest 10%")],
          loc="upper right")                                                  # which bar is which (coloured boxes)
show_figure("T18", "Step 16: 400 mg once daily with food: about 45% at week 12, with an 80% range of 28% to 62%",   # save, show, caption
            "Each of the 68,921 candidate curves gives one once-daily response rate: its chances at the once-daily level "
            "(3,591 ng/mL) for the 14 lesions of the fitted arms, averaged. The bars add up the weight of the candidates "
            "in each 2.5-point bin. Black line: the weighted average, 44.8%. Teal: the middle 80% of the weight (27.7% "
            "to 61.8%). The 20,000 drawn curves give the same answer within 0.1 point.",
            "Calculated here (Steps 9 to 15)")

# %% [markdown]
# ## Step 17. From a rate to a count of responders at ASH
#
# **The question.** At ASH, about 9 once-daily patients will have a week-12 scan. How many responders fit the forecast?
#
# **The maths: the binomial, then a mixture.** If the true rate were exactly $p$, the number of responders $R$ out of
# $n$ would follow the binomial distribution:
#
# $$P(R = k \mid p) = \binom{n}{k}\,p^k (1 - p)^{n-k}, \qquad \binom{n}{k} = \frac{n!}{k!\,(n-k)!}.$$
#
# But $p$ itself is uncertain (Step 16). So the model averages the binomial over all candidates, by weight:
#
# $$P(R = k) = \sum_{\text{candidates}} w(a, b, c)\,\binom{n}{k}\,\hat p_{\text{QD}}^{\,k}\,(1 - \hat p_{\text{QD}})^{n-k}.$$
#
# Two kinds of chance add up here: the luck of which 9 patients happen to respond, and the uncertainty about the true
# rate. That is why the range of counts is wide.
#
# **Toy example 17.** A fair coin tossed 9 times gives 4 or 5 heads only 49% of the time; 2 or fewer, or 7 or more, 18%
# of the time. Small groups give rough rates.

# %%
# ---- Toy example 17 ----------------------------------------------------------------------------------------------------------------
toy_heads = np.array([comb(9, k) * 0.5 ** 9 for k in range(10)])              # chance of 0, 1, ..., 9 heads in 9 tosses
print(f"Toy 17: 4 or 5 heads {toy_heads[4] + toy_heads[5]:.0%}; 2 or fewer, or 7 or more {toy_heads[:3].sum() + toy_heads[7:].sum():.0%}")   # 49% and 18%
check((round((toy_heads[4] + toy_heads[5]) * 100), round((toy_heads[:3].sum() + toy_heads[7:].sum()) * 100)) == (49, 18), "toy 17")   # the numbers in the text

# ---- The mixture: the chance of each count out of 9, exactly -------------------------------------------------------------------------
counts = np.arange(N_AT_ASH + 1)                                              # 0 to 9 responders
count_chance = np.array([weight @ binom.pmf(k, N_AT_ASH, rate_qd_each) for k in counts])   # P(R = k), averaged by weight
pure_binomial = binom.pmf(counts, N_AT_ASH, forecast_exact)                   # for comparison: the rate fixed at 44.8%
running = np.cumsum(count_chance)                                             # P(R <= k)
count_low, count_high = int(np.searchsorted(running, 0.1)), int(np.searchsorted(running, 0.9))   # 10th and 90th percentiles
display(pd.DataFrame({"responders k": counts, "P(R = k), with the uncertain rate (%)": count_chance * 100,   # the mixture
                      "P(R <= k) (%)": running * 100, "P(R = k) if the rate were exactly 44.8% (%)": pure_binomial * 100}).set_index("responders k").round(1))   # comparison
print(f"Expected responders: {(counts * count_chance).sum():.2f} of {N_AT_ASH}; 80% range {count_low} to {count_high} "
      f"({count_low / N_AT_ASH:.0%} to {count_high / N_AT_ASH:.0%})")        # the answer
check((count_low, count_high) == (2, 6), "count at ASH")                      # 2 to 6 responders

# %%
# ---- FIGURE T19: how many of 9 once-daily patients may respond ------------------------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
ax.bar(counts, count_chance * 100, width=0.7, color=[TEAL if count_low <= k <= count_high else PLUM_TONES[4] for k in counts])   # the mixture: teal inside the 80% range
ax.plot(counts, pure_binomial * 100, "o", color=INK, markersize=4, label="if the rate were exactly 44.8% (for comparison)")   # the pure binomial
for k in counts:                                                              # each bar's value above it
    ax.text(k, count_chance[k] * 100 + 0.6, f"{count_chance[k]:.0%}", ha="center", fontsize=7)   # its chance
ax.set_xticks(counts); ax.set_xlim(-0.6, N_AT_ASH + 0.6); ax.set_ylim(0, 27)  # counts; chances
ax.set_xlabel(f"Responders among {N_AT_ASH} once-daily patients scanned at week 12")   # x-axis title
ax.set_ylabel("Chance (%)")                                                   # y-axis title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
dot_handle = ax.get_legend_handles_labels()[0][0]                             # the legend entry of the black dots
ax.legend(handles=[Patch(color=TEAL, label="the model, middle 80% of counts"), Patch(color=PLUM_TONES[4], label="the model, lowest and highest 10%"), dot_handle],
          loc="upper right")                                                  # which mark is which (coloured boxes, then the dots)
show_figure("T19", "Step 17: with 9 patients at ASH, anything from 2 to 6 responders fits the forecast",   # save, show, caption
            "The chance of each number of responders among 9 once-daily patients with a week-12 scan. Bars: the model, "
            "which averages the binomial over all candidate rates by weight; teal bars hold the middle 80% (2 to 6 "
            "responders, 22% to 67%). Black dots: the binomial with the rate fixed at 44.8%, which is narrower because it "
            "ignores the uncertainty about the rate.",
            "Calculated here (Steps 16 and 17); 9 patients from the main report, Section 3h")

# %% [markdown]
# ---
# # Part D. The same tools for side effects
#
# ## Step 18. The chance of a dose reduction
#
# **The idea.** Side effects use the same machinery with one input: the arm's average level at **full** dose (the dose
# the patient was meant to take, because the cuts happen on that dose). All 32 patients count, because all of them were
# followed for side effects. Each patient is a yes/no: was the dose reduced for a side effect?
#
# $$\eta_j = a + b\,z_j, \qquad z_j = \frac{\ln \bar C_{\text{full},\text{arm}(j)} - \mu}{s}.$$
#
# The grid has $41^2 = 1{,}681$ candidates $(a, b)$, with the same prior on $b$ and the same weights as Step 14.
#
# **The data.** Dose reductions: 1 of 11 on 100 mg, 4 of 11 on 300 mg and 7 of 10 on 400 mg twice daily (May 2026 deck,
# slide 16).
#
# **Toy example 18.** With one input, the weight is the same product as in Step 12, over 32 patients instead of 14.

# %%
show_source("relay_may2026_s16_side_effects.jpg", "Relay, May 2026 deck, slide 16: side effects, dose reductions and the share of the dose taken (the source of Steps 5 and 18)")   # screenshot of the source

# %%
# ---- The data, one row per patient ------------------------------------------------------------------------------------------------
safety_log_level = np.concatenate([np.full(SAFETY_PATIENTS[arm], np.log(full_average[arm])) for arm in ARMS])   # ln of the full-dose level, per patient
dose_cut = np.concatenate([np.arange(SAFETY_PATIENTS[arm]) < DOSE_CUTS[arm] for arm in ARMS])   # True for a dose reduction (the first k of each arm)
safety_centre, safety_spread = safety_log_level.mean(), safety_log_level.std()   # the common scale over 32 patients
X_safety = np.column_stack([np.ones(len(dose_cut)), (safety_log_level - safety_centre) / safety_spread])   # a 1, then z
print(f"{len(dose_cut)} patients, {dose_cut.sum()} dose reductions; centre {np.exp(safety_centre):,.0f} ng/mL; one step = x {np.exp(safety_spread):.2f} in level")   # the inputs

# ---- The grid of (a, b), the weights, and the chance at each regimen ------------------------------------------------------------------
grid_two = np.array(list(itertools.product(grid_values, repeat=2)))           # every (a, b): 1,681 rows
safety_chances = s_curve(grid_two @ X_safety.T)                               # each candidate's chance for each patient
safety_log_weight = (np.where(dose_cut, np.log(safety_chances), np.log(1 - safety_chances)).sum(axis=1)   # ln L
                     - 0.5 * (grid_two[:, 1] / SLOPE_PRIOR) ** 2)             # + ln prior (on b only)
safety_weight = np.exp(safety_log_weight - safety_log_weight.max())           # back from logs
safety_weight = safety_weight / safety_weight.sum()                           # add up to 1
cut_at = {}                                                                   # regimen -> weighted chance of a dose reduction
for name, level in [("100 mg BID", full_average[100]), ("400 mg QD fed", qd_fed.mean()), ("300 mg BID", full_average[300]),
                    ("400 mg BID", full_average[400])]:                       # full-dose levels
    z = (np.log(level) - safety_centre) / safety_spread                       # on the common scale
    cut_at[name] = safety_weight @ s_curve(grid_two[:, 0] + grid_two[:, 1] * z)   # weighted average over all candidates
print("Chance of a dose reduction:", ", ".join(f"{name} {chance:.0%}" for name, chance in cut_at.items()))   # the answer
check([round(v * 100) for v in cut_at.values()] == [10, 29, 41, 64], "dose reductions")   # 10%, 29%, 41%, 64%

# %%
# ---- FIGURE T20: the chance of a dose reduction against the level --------------------------------------------------------------------
level_axis_s = np.exp(np.linspace(np.log(1200), np.log(9000), 80))            # levels to draw over
safety_curves = np.column_stack([s_curve(grid_two[:, 0] + grid_two[:, 1] * (np.log(level) - safety_centre) / safety_spread)
                                 for level in level_axis_s])                  # every candidate at every level: 1,681 x 80
safety_mean = safety_weight @ safety_curves                                   # the weighted average curve
safety_low = np.array([weighted_percentile(safety_curves[:, k], safety_weight, 0.1) for k in range(len(level_axis_s))])   # 10th percentile
safety_high = np.array([weighted_percentile(safety_curves[:, k], safety_weight, 0.9) for k in range(len(level_axis_s))])   # 90th percentile
fig, ax = plt.subplots()                                                      # one chart
ax.fill_between(level_axis_s, safety_low * 100, safety_high * 100, color=PLUM, alpha=0.15, linewidth=0, label="80% of the weight")   # the band
ax.plot(level_axis_s, safety_mean * 100, color=PLUM, linewidth=2, label="weighted average of 1,681 candidate curves")   # the centre
for arm in ARMS:                                                              # the observed rates
    ax.plot(full_average[arm], DOSE_CUTS[arm] / SAFETY_PATIENTS[arm] * 100, "o", color=ARM_COLOR[arm], markersize=8,
            markeredgecolor=INK, markeredgewidth=0.5, label=f"{arm} mg BID observed: {DOSE_CUTS[arm]} of {SAFETY_PATIENTS[arm]}")   # one dot per arm
ax.plot(qd_fed.mean(), cut_at["400 mg QD fed"] * 100, "D", color=TEAL, markersize=8, label=f"400 mg QD fed: {cut_at['400 mg QD fed']:.0%}")   # the forecast
ax.set_xscale("log"); ax.minorticks_off()                                     # log scale, as the model uses
ax.set_xticks([1500, 2000, 3000, 4000, 6000, 8000]); ax.set_xticklabels(["1,500", "2,000", "3,000", "4,000", "6,000", "8,000"])   # readable ticks
ax.set_xlim(1200, 9000); ax.set_ylim(0, 100)                                  # ranges
ax.set_xlabel("Average level at full dose (ng/mL, log scale)")                # x-axis title
ax.set_ylabel("Chance of a dose reduction (%)")                               # y-axis title
ax.legend(loc="upper left")                                                   # which mark is which
show_figure("T20", "Step 18: the same S-curve with one input puts once daily's chance of a dose reduction at about 29%",   # save, show, caption
            "The chance of a dose reduction for a side effect against the full-dose average level. Dots: the three "
            "twice-daily arms (1 of 11, 4 of 11, 7 of 10). Line: the weighted average of the 1,681 candidate curves "
            "(one input, the same grid and prior as Steps 13 and 14); band: the middle 80% of the weight at each level. "
            "Teal diamond: 400 mg once daily with food, about 29%, against about 10% on 100 mg and 41% on 300 mg twice "
            "daily.",
            "Relay, May 2026 deck, slide 16 (dose reductions by arm); levels from Steps 1 and 4; calculated here")

# %% [markdown]
# ---
# # Summary: the whole chain, with this run's numbers
#
# The table below collects the main number of each step, from this run. The checks under it compare them with the
# values in the main report (version 39).

# %%
# ---- The chain in one table ----------------------------------------------------------------------------------------------------------
chain = pd.DataFrame([                                                        # one row per step
    ("1", "Average level, 100 / 300 / 400 mg BID at full dose (ng/mL)", f"{full_average[100]:,.0f} / {full_average[300]:,.0f} / {full_average[400]:,.0f}"),
    ("2", "Half-life of the last four volunteer readings (h)", f"{half_life:.1f}"),
    ("3", "Share of steady state on day 1 / 3 / 5 (%)", " / ".join(f"{v:.0%}" for v in share_of_steady[[0, 2, 4]])),
    ("4", "400 mg QD fed: average, trough, peak (ng/mL)", f"{qd_fed.mean():,.0f}, {qd_fed.min():,.0f}, {qd_fed.max():,.0f}"),
    ("5", "400 mg QD fasted; 400 mg BID as taken (ng/mL)", f"{qd_fasted.mean():,.0f}; {arm_level[400]:,.0f}"),
    ("6", "Twice-daily dose with the same average as 400 mg QD fed (mg)", f"{equivalent_bid:.0f}"),
    ("7", "400 mg QD fed: hours above IC80 (average patient over 10,000)", f"{virtual.loc['400 mg QD fed'].iloc[0]:.1f}"),
    ("8", "400 mg QD fed: share of maximum inhibition (%)", f"{virtual.loc['400 mg QD fed', 'share of maximum inhibition (%)']:.0f}"),
    ("9", "Week-12 responders, 100 / 300 / 400 mg BID", " / ".join(f"{r['responders']} of {r['patients']}" for r in step9_rows)),
    ("10", "One step of level / of lesion size", f"x {np.exp(spread[0]):.2f} / x {10 ** spread[1]:.2f}"),
    ("12-14", "Best candidate (a, b, c) and its weight", f"{tuple(grid[order[0]].round(1).tolist())}, {weight[order[0]]:.2%}"),
    ("16", "400 mg QD fed: week-12 response (80% range)", f"{forecast_exact:.1%} ({low_exact:.0%} to {high_exact:.0%})"),
    ("17", f"Responders among {N_AT_ASH} at ASH (80% range)", f"{count_low} to {count_high}"),
    ("18", "400 mg QD fed: chance of a dose reduction", f"{cut_at['400 mg QD fed']:.0%}"),
], columns=["step", "quantity", "this run"]).set_index("step")                # collect into a table
display(chain)                                                                # show it

# ---- Checks against the main report (version 39, Section 0a and Sections 3 and 5) --------------------------------------------------
MAIN_ARM_LEVEL = {100: 1737.92, 300: 4616.29, 400: 5529.56}                   # main report: average level as taken, by arm
MAIN_QD_LEVEL = {"fed": 3590.62, "fasted": 2393.75}                           # main report: once daily at steady state
check(all(abs(arm_level[arm] - MAIN_ARM_LEVEL[arm]) < 0.01 for arm in ARMS), "arm levels against the main report")   # the same levels
check(abs(qd_fed.mean() - MAIN_QD_LEVEL["fed"]) < 0.01 and abs(qd_fasted.mean() - MAIN_QD_LEVEL["fasted"]) < 0.01, "once-daily levels against the main report")   # the same
check(round(forecast_exact * 100, 1) == 44.8 and round(cut_at["400 mg QD fed"] * 100) == 29, "forecasts against the main report")   # 44.8% and 29%
print("All checks passed: this notebook reproduces the main report's levels and forecasts." if CHECK_NUMBERS else "Checks are switched off.")   # the result

# %% [markdown]
# **What this notebook does not cover.** The main report goes further with the same building blocks:
#
# - *Section 3, parts b to h*: checks of the response curve (with the 300 mg arm put back in, without lesion size, and
#   with other shares of the dose taken), the response against daily AUC, trough and peak (3e to 3g), and how many
#   once-daily patients will have a scan by the data cut (3h, the source of the 9 in Step 17).
# - *Section 4 (4a and 4b) and the ASH preview, Section 6*: the forecast for all 32 Part 1 patients. New patients borrow the week-12
#   results of the 20 known ones (with extra "tickets" so that 6 of 6 is not taken as certain), and later scans move the
#   lesion volume further. That is a simulation built on Step 9, not a new PK/PD step.
# - *Section 5 (5a to 5d)*: the other side effects (grade 2 or higher, grade 3 or higher, high blood sugar), each fitted
#   like Step 18, and the net benefit.
# - *Section 6*: the comparison with alpelisib.
# - *The appendix*: version 10 of the model in full (the frozen forecast of 2 December); A13, the response curve with and
#   without the 300 mg arm; A14, the two kinds of range (an observed count's exact range and the model's range); A15,
#   maps of the chance of a response and of the week-12 change by level and lesion size together.
#
# **Sources.**
#
# - Relay Therapeutics, Vascular Anomalies Update, May 2026: [deck](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d), slides 11 (day-15 levels, IC50 and IC80 lines) and 16 (side effects, dose reductions, share of the dose taken).
# - Shen et al., ACCP 2026, poster 704: [one 600 mg dose in healthy volunteers](https://relaytx.com/wp-content/uploads/2026/09/ACCP-2026_Shen_Zovega-Poster_FINAL_22sept2026.pdf), Figure 4 and Table 3.
# - Varkaris et al., ESMO TAT 2026: [400 mg with food against 600 mg fasted](https://relaytx.com/wp-content/uploads/2026/03/Pres-90O_Varkaris-ESMO-TAT-2026_12mar2026_FINALr.pdf), slide 5.
# - Varkaris et al., AACR 2023: [pAKT inhibition with patient plasma](https://relaytx.com/wp-content/uploads/2023/04/Varkaris-AACR-2023-RLY-2608_vPRESENT_17april2023.pdf), slide 10.
# - Sisk et al., ISSVA 2026, late-breaking presentation: [the per-patient table](https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf), slide 7.

# %% [markdown]
# # Zovegalisib at ASH, 14 December 2026: what to expect from 400 mg once daily (preview, version 35)
#
# This notebook is the short, standalone version of the analysis. It holds all its own data and code, so every number
# and figure can be changed and re-run here. The full analysis (two longer notebooks and their reports) is in the same
# folder; this preview uses the same data and the same model, and checks at the end that its numbers match.
#
# **The question.** Relay Therapeutics will show the first data for zovegalisib (RLY-2608) 400 mg **once daily** in
# vascular anomalies (PROS and PIK3CA-related lymphatic and venous malformations) at ASH. Part 1 of the ReInspire trial
# tested 100, 300 and 400 mg **twice daily**. What response rate should we expect once daily, and how does it compare with
# alpelisib (Vijoice), the approved drug?
#
# **Key message.**
#
# * **Exposure.** 400 mg once daily with food gives an average blood level of about 3,591 ng/mL, the level of about 212 mg
#   twice daily: between the 100 mg (1,738) and 300 mg (4,616) twice-daily arms, and just above Relay's IC80 line
#   (Figures 1 and 2).
# * **Response.** Part 1 responded 2 of 7, 6 of 6 and 4 of 7 at week 12 on 100, 300 and 400 mg twice daily (Figure 3).
#   The 300 mg arm had the smallest lesions, and small lesions respond more often (Figures 4 and 5), so we leave its 6 of 6
#   out of the response curve.
# * **Forecast.** 400 mg once daily with food: **about 45% at week 12 (80% range 28% to 62%)**, between the 100 mg and
#   400 mg arms (Figure 6). With about 9 patients scanned at ASH, 2 to 6 responders (22% to 67%) would all fit this
#   forecast (Figure 8).
# * **Against alpelisib.** Counted the same way, alpelisib gave 38% at week 24 (12 of 32) and 56% in adults on the full
#   250 mg dose (5 of 9). A once-daily rate of about 45% at week 12 is in the same range; zovegalisib's case is that
#   patients can stay on a dose that works (Figure 7).
#
# **How to use this notebook.** Run it from top to bottom (in Positron, VS Code or Jupyter: *Run All*). Each figure is
# saved at 300 dots per inch as PNG and PDF in the folder `figures_preview`, and its title and legend are printed under it
# as text that can be copied. The numbers in the text were written from a run of this code; the checks at the end stop the
# run if a change moves them.
#
# **How to read the numbers.** Most numbers come with a range, and the figures use four kinds: the spread between
# virtual patients (Section 1, Figure 2); the exact 95% range of an observed count (Section 2, Figure 3); the 80% and 95%
# ranges of the model's plausible curves (Sections 2 and 3, Figures 5 and 6); and the range of a count still to come
# (Section 5, Figure 8). Each is explained in words where it is first used.


# %% [markdown]
# ## 0. Setup
#
# Settings first: the random seed, the number of plausible curves and virtual patients, and the values read from the
# sources. Change a value here and run the notebook again to see its effect. Every line of code below carries a comment
# that says what it does; the text cells say why.

# %%
# ---- Libraries ----------------------------------------------------------------------------------------------------------------
import io, os, itertools                                                       # io: read a text table; os: files and folders; itertools: all combinations
import numpy as np                                                            # numbers and arrays (whole columns at once)
import pandas as pd                                                           # tables with named columns
import matplotlib                                                             # the charting library
import matplotlib.pyplot as plt                                               # its drawing commands (figures, axes, lines)
from scipy.stats import norm, beta, binom                                     # the normal, beta and binomial distributions

try:                                                                          # find out whether this runs in a notebook
    notebook_shell = get_ipython()                                            # this name exists only inside IPython / Jupyter
    from IPython.display import display, Markdown                             # formatted text under the charts
except NameError:                                                             # get_ipython is missing: a plain "python file.py"
    notebook_shell = None                                                     # remember that there is no notebook
    display = print                                                           # tables are then printed as plain text

# ---- Model settings -------------------------------------------------------------------------------------------------------------
SEED = 2608                                  # random seed: the same seed gives the same numbers on every run
N_DRAWS = 20000                              # plausible response curves drawn from the fitted model
N_VIRTUAL = 10000                            # virtual patients per regimen, for the spread of exposure between patients
GRID_POINTS = 41                             # candidate values tried for each coefficient of the response curve
SLOPE_PRIOR = 1.5                            # how far from zero a slope may plausibly be (in scaled units)
CV_EXPOSURE = 0.30                           # how much exposure differs between patients (coefficient of variation)
FOOD_EFFECT = 1.5                            # exposure with food / without food (Relay: 600 mg fasted ~ 400 mg fed)
DOSE_TAKEN = {100: 1.00, 300: 0.99, 400: 0.77}   # median share of the planned dose actually taken, by twice-daily arm (Relay)
FIT_ARMS = (100, 400)                        # arms the response curve is fitted to (the 300 mg arm is left out, Section 2)
IC80, IC50 = 2980.0, 745.0                   # ng/mL: Relay's IC80 and IC50 lines (80% and 50% of the maximum effect)
RESPONSE_CUT = -20                           # a response: the lesion volume falls by 20% or more
N_AT_ASH = 9                                 # about 9 once-daily patients scanned by the data cut (full report, Section 3h)
rng = np.random.default_rng(SEED)            # the random-number stream of the model
rng_toy = np.random.default_rng(1)           # a separate stream for the toy examples, so they do not move the model's numbers

# ---- Chart style: brand colours and fonts ---------------------------------------------------------------------------------------
PLUM, GOLD, TEAL = "#442142", "#B4A87D", "#3F8373"                            # Velvet Plum, Stone Gold, Verdigris Teal
ARM_COLOR = {100: "#B7A6B6", 300: "#8A6E84", 400: "#442142"}                  # twice-daily arms: lighter = lower dose
INK, INK_SOFT, GREY, PALE = "#000000", "#585858", "#8F8F8F", "#DDDEDF"         # text, notes, background data, gridlines
FONT_FOLDER, CHART_FONT = "fonts", "Roboto Condensed"                         # brand font files, next to the notebook
FIG_WIDTH, FIG_HEIGHT = 6.5, 3.7                                              # inches: the size at which the chart is pasted
FIGURE_FOLDER = "figures_preview"                                             # where the PNG (300 dpi) and PDF copies go
from matplotlib import font_manager                                           # matplotlib's list of the fonts it can use
if os.path.isdir(FONT_FOLDER):                                                # load the brand fonts shipped with the notebook
    for file_name in sorted(os.listdir(FONT_FOLDER)):                         # every file in the fonts folder
        if file_name.lower().endswith((".ttf", ".otf")):                      # font files only (not the licence texts)
            font_manager.fontManager.addfont(os.path.join(FONT_FOLDER, file_name))   # make the font known to matplotlib
known_fonts = {font.name for font in font_manager.fontManager.ttflist}        # every font matplotlib can now use
chart_fonts = [name for name in [CHART_FONT, "Segoe UI", "Arial", "DejaVu Sans"] if name in known_fonts] or ["sans-serif"]   # first that exists
plt.rcParams.update({                                                         # the look of every chart, set once
    "figure.figsize": (FIG_WIDTH, FIG_HEIGHT), "figure.dpi": 200, "savefig.dpi": 300,   # sharp on screen; 300 dpi files
    "font.family": chart_fonts, "font.size": 7, "axes.labelsize": 8, "legend.fontsize": 7,   # brand font; text sizes in points
    "axes.labelcolor": INK_SOFT, "xtick.color": INK_SOFT, "ytick.color": INK_SOFT,   # axis titles and numbers in dark grey
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#BFBFBF", "axes.linewidth": 0.6,   # open frame
    "axes.grid": True, "grid.color": PALE, "grid.linewidth": 0.5, "axes.axisbelow": True,   # pale gridlines behind the data
    "legend.frameon": False, "lines.linewidth": 1.5, "lines.markersize": 5,   # legends without a box; line and dot sizes
    "lines.markeredgecolor": "white", "lines.markeredgewidth": 0.8,           # a thin white ring around every dot
    "figure.constrained_layout.use": True, "pdf.fonttype": 42,                # tidy spacing; text in PDFs stays editable
})


def show_figure(number, title, legend, source=None):                         # a small function, used below (what it does is in the next line)
    """Save the chart (PNG at 300 dpi and PDF), show it, and print its title and legend as text under it."""
    os.makedirs(FIGURE_FOLDER, exist_ok=True)                                 # make the figures folder the first time
    for file_type in ["png", "pdf"]:                                          # one copy per file type
        plt.savefig(os.path.join(FIGURE_FOLDER, f"figure_{number}.{file_type}"), bbox_inches="tight")   # trimmed to the chart
    plt.show()                                                                # draw it on screen
    plt.close("all")                                                          # free the memory
    caption = f"**Figure {number}.** {title.rstrip('.')}. {legend}"           # title and legend as one caption
    if source:                                                                # the source, on its own line
        caption += f"\n\nSource: {source.rstrip('.')}."                       # added after a blank line
    display(Markdown(caption)) if notebook_shell is not None else print(caption.replace("**", "").replace("\n\n", "\n"))   # notebook: formatted; script: plain


def show_source(file_name, caption):                                         # a small function, used below (what it does is in the next line)
    """Show a screenshot of a source document (from the 'sources' folder), with its caption."""
    path = os.path.join("sources", file_name)                                 # where the picture should be
    if notebook_shell is None or not os.path.exists(path):                    # a plain script, or the picture is missing:
        return                                                                # show nothing
    picture = plt.imread(path)                                                # read the picture as an array of pixels
    fig, ax = plt.subplots(figsize=(picture.shape[1] / 150, picture.shape[0] / 150), dpi=150)   # a chart the size of the picture
    ax.imshow(picture); ax.axis("off")                                        # draw the picture, with no axes
    plt.show(); plt.close("all")                                              # show it, then free the memory
    print(caption)                                                            # its caption underneath


print(f"Chart font: {chart_fonts[0]}; figures are saved in {os.path.abspath(FIGURE_FOLDER)}")   # where to find the files

# %% [markdown]
# ## 1. How the drug behaves in the blood
#
# **The data.** Relay measured the plasma level over one 12-hour interval on day 15 of twice-daily dosing with food (6, 6
# and 7 patients; May 2026 investor update, slide 11). A single 600 mg dose in 8 healthy volunteers (Shen et al., ACCP
# 2026, poster 704) shows the shape of one dose: the level rises for about 4 hours, then halves about once a day.
#
# **Steady state.** Taken every day, each new dose adds to what is left of the earlier ones. After about a week the level
# that is added each day equals the level that is lost, and each day looks the same: this is **steady state**. The code
# builds a steady-state day by adding up what is left of every earlier dose (`steady_state_day`).
#
# **Rebuilding a once-daily day.** No once-daily levels have been published. A twice-daily level is the newest dose plus
# what is left of the dose 12 hours earlier. The model takes the measured 400 mg twice-daily curve, subtracts the leftover
# of the earlier dose (whose fade comes from the volunteers' curve), and lets the newest dose fade on for another 12
# hours. The result is one day on 400 mg once daily, built from patients' own measured levels. The volunteers' readings
# stop at 144 hours; after that, the curve keeps falling at the rate of its last four readings (a straight line through
# their logarithms, drawn as close to them as possible: least squares).
#
# **Toy example 1: same daily dose, once or twice a day.** Give 200 units once a day or 100 units twice a day of a drug
# that halves once a day: both give the same average level, but once daily swings more between peak and trough. That is
# why the regimens are compared by their average level (or daily AUC), with the trough checked separately. The code cell
# below works this toy out with the same `steady_state_day` function that the real model uses.
#
# **Toy example 2: the rebuild.** Suppose that, at steady state on twice-daily dosing, the level just before a dose is
# 100, and that a dose keeps 83% of its hour-12 level at hour 24. That 100 is the sum of two leftovers: the dose taken 12
# hours ago (call its level x) and the dose taken 24 hours ago (0.83 x). So x + 0.83 x = 100, and x is about 55. The rest
# of the curve after a dose is the newest dose alone plus that leftover; taking the leftover away leaves the newest dose
# alone, and one dose a day is that newest dose followed by its own leftover for the next 12 hours.

# %%
# ---- Data: day-15 levels on twice-daily dosing with food (Relay, May 2026, slide 11; read off the chart) -----------------------
pk_hours = np.array([0, 1, 2, 4, 6, 8, 12], dtype=float)                      # hours after the morning dose
pk_means = {                                                                  # mean level (ng/mL) at those hours, by arm
    100: np.array([1720, 1560, 1810, 1930, 1720, 1660, 1720], dtype=float),  # 100 mg twice daily (6 patients)
    300: np.array([4800, 4240, 4650, 5320, 4510, 4360, 4800], dtype=float),  # 300 mg twice daily (6 patients)
    400: np.array([7100, 6750, 6730, 7750, 6940, 7400, 7100], dtype=float),  # 400 mg twice daily (7 patients)
}
# ---- Data: one 600 mg fasted dose in 8 healthy volunteers (Shen et al., ACCP 2026, poster 704, Figure 4) -----------------------
hv_hours = np.array([1, 2, 3, 4, 5, 6, 7, 8, 12, 24, 48, 72, 96, 120, 144], dtype=float)   # hours after the dose
hv_conc = np.array([48, 241, 347, 417, 361, 328, 306, 289, 256, 247, 149, 77, 38.9, 19.0, 8.8])   # mean ng/mL at those hours
ARMS = [100, 300, 400]                                                        # the three twice-daily doses (mg)

# ---- A 3-minute grid over one day, and over 1,000 hours for a single dose --------------------------------------------------------
DT, STEPS_PER_DAY, HALF_DAY = 0.05, 480, 240                                  # 3 minutes (0.05 h); points per 24 h and per 12 h
t_day = np.arange(STEPS_PER_DAY) * DT                                         # 0 to 23.95 hours
t_grid = np.arange(0, 20001) * DT                                             # 0 to 1,000 hours


def steady_state_day(single_dose_curve, doses_per_day):                      # a small function, used below (what it does is in the next line)
    """Level across one day at steady state: add up what is left of every earlier dose."""
    steps_between_doses = STEPS_PER_DAY // doses_per_day                      # 480 steps for once daily, 240 for twice daily
    day = np.zeros(STEPS_PER_DAY)                                             # start the day at zero, then add every dose
    first_dose = -(len(single_dose_curve) // steps_between_doses) * steps_between_doses   # the oldest dose that still counts
    for dose_time in range(first_dose, STEPS_PER_DAY, steps_between_doses):   # every dose, from long ago to today
        time_since_dose = np.arange(STEPS_PER_DAY) - dose_time                # how long ago that dose was, at each point of the day
        counts = (time_since_dose >= 0) & (time_since_dose < len(single_dose_curve))   # points the dose has reached and not yet left
        day[counts] += single_dose_curve[time_since_dose[counts]]             # add what is left of that dose
    return day                                                                # the level over one steady-state day


# ---- Toy example 1 in code: 200 units once a day against 100 units twice a day, for a drug that halves once a day ------------------
toy_dose_curve = 0.5 ** (t_grid / 24.0)                                       # one unit, at its peak at once, halving every 24 hours
toy_qd = steady_state_day(200 * toy_dose_curve, 1)                            # 200 units once a day
toy_bid = steady_state_day(100 * toy_dose_curve, 2)                           # 100 units twice a day
print(f"Toy 1: once daily average {toy_qd.mean():.0f}, from {toy_qd.min():.0f} to {toy_qd.max():.0f}; "
      f"twice daily average {toy_bid.mean():.0f}, from {toy_bid.min():.0f} to {toy_bid.max():.0f}")   # same average, bigger swing once daily

# ---- The twice-daily arms over 24 hours (full dose), and the volunteers' once-daily fade ----------------------------------------
bid_day = {arm: np.tile(np.interp(t_day[:HALF_DAY], pk_hours, pk_means[arm]), 2) for arm in ARMS}   # 12 measured hours, repeated for the evening dose
hv_curve = np.exp(np.interp(t_grid, hv_hours, np.log(hv_conc)))               # straight lines between points on a log scale
hv_curve[t_grid < 1] = hv_conc[0] * t_grid[t_grid < 1]                        # rise from zero in the first hour
tail_slope = np.polyfit(hv_hours[-4:], np.log(hv_conc[-4:]), 1)[0]            # falling rate over the last four points (least squares)
hv_curve[t_grid > 144] = hv_conc[-1] * np.exp(tail_slope * (t_grid[t_grid > 144] - 144))   # after 144 h: keep falling at that rate
volunteer_qd = steady_state_day(hv_curve, 1)                                  # the volunteers' curve given once a day
fade = volunteer_qd[HALF_DAY:] / volunteer_qd[HALF_DAY]                       # hours 12 to 24, relative to hour 12
fade_end = volunteer_qd[0] / volunteer_qd[HALF_DAY]                           # hour 24 relative to hour 12 (about 0.83)
print(f"Toy 2 with the real fade: a dose keeps {fade_end:.0%} of its hour-12 level at hour 24, so a trough of 100 "
      f"holds {100 / (1 + fade_end):.0f} from the dose 12 hours ago and {100 * fade_end / (1 + fade_end):.0f} from the one before")   # x + 0.83 x = 100

# ---- The rebuild: one day on 400 mg once daily with food ----------------------------------------------------------------------
level_12h = bid_day[400][0] / (1 + fade_end)                                  # twice-daily trough = 12-hour-old + 24-hour-old dose
leftover = level_12h * fade                                                   # the older dose over the following 12 hours
qd_fed = np.concatenate([bid_day[400][:HALF_DAY] - leftover, leftover])       # hours 0-12: newest dose; 12-24: its leftover
qd_fasted = qd_fed / FOOD_EFFECT                                              # without food: same shape, lower level
arm_level = {arm: bid_day[arm].mean() * DOSE_TAKEN[arm] for arm in ARMS}      # each arm's average level as taken (ng/mL)

# ---- The twice-daily dose with the same average level as once daily --------------------------------------------------------
line_slope, line_intercept = np.polyfit(np.log(ARMS), np.log([bid_day[arm].mean() for arm in ARMS]), 1)   # level = c x dose^slope, on log scales
equivalent_bid = np.exp((np.log(qd_fed.mean()) - line_intercept) / line_slope)   # the dose on that line with once daily's average level
print(f"Average level as taken: 100 mg BID {arm_level[100]:,.0f}; 300 mg BID {arm_level[300]:,.0f}; "
      f"400 mg BID {arm_level[400]:,.0f}; 400 mg QD with food {qd_fed.mean():,.0f} (fasted {qd_fasted.mean():,.0f}) ng/mL")   # the four levels
print(f"Levels rise with dose to the power {line_slope:.2f}; once daily with food matches {equivalent_bid:.0f} mg twice daily")   # power near 1: in proportion

# %%
# ---- FIGURE 1: one steady-state day on three regimens, against Relay's IC80 and IC50 lines --------------------------------------
day_curves = [("100 mg twice daily", bid_day[100] * DOSE_TAKEN[100], ARM_COLOR[100]),   # (name, level over the day, colour)
              ("400 mg once daily, with food", qd_fed, TEAL),                 # the rebuilt once-daily day
              ("300 mg twice daily", bid_day[300] * DOSE_TAKEN[300], ARM_COLOR[300])]   # scaled by the share of the dose taken
fig, ax = plt.subplots()                                                      # one chart
for name, curve, color in day_curves:                                         # one line per regimen
    ax.plot(t_day, curve, color=color, linewidth=2.2 if "once" in name else 1.5,   # once daily a little thicker
            label=f"{name} (average {curve.mean():,.0f})")                    # its name and average in the legend
for level, name, style in [(IC80, "IC80", "--"), (IC50, "IC50", ":")]:        # Relay's two reference lines
    ax.axhline(level, color=INK_SOFT, linestyle=style, linewidth=0.75)        # a horizontal line at that level
    ax.text(24.2, level, f"{name}\n{level:,.0f}", color=INK_SOFT, fontsize=7, va="center")   # its name at the right edge
ax.set_xlim(0, 24); ax.set_xticks(np.arange(0, 25, 4))                        # one day, a tick every 4 hours
ax.set_ylim(0, 6500)                                                          # levels (ng/mL)
ax.set_xlabel("Hours after the morning dose (steady state)")                  # x-axis title
ax.set_ylabel("Plasma level, average patient (ng/mL)")                        # y-axis title
ax.legend(loc="upper left", ncol=1)                                           # which line is which
figure_source = ('Twice daily: Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food). '
                 'Once daily: rebuilt from them with the fade of one 600 mg dose in healthy volunteers (Shen et al., '
                 'ACCP 2026, poster 704, Figure 4); food effect from Varkaris et al., ESMO TAT 2026, slide 5. IC80 and '
                 "IC50: Relay's lines on slide 11")   # where the data come from, printed under the figure
show_figure(1, "Once daily with food sits between 100 mg and 300 mg twice daily, above IC80 for most of the day",   # save, show, caption
            "Plasma level over one day at steady state for the average patient. The twice-daily curves are Relay's "
            "day-15 measurements (May 2026, slide 11) scaled by the share of the dose taken (100% and 99%); the "
            "once-daily curve is rebuilt from the measured 400 mg twice-daily curve and the fade of a single dose in "
            "healthy volunteers. Dashed: Relay's IC80 line (2,980 ng/mL); dotted: IC50 (745 ng/mL). The averages are "
            "in the legend.",
            figure_source)

# %% [markdown]
# **What Figure 1 shows.** Twice-daily curves are nearly flat, because the next dose comes before the level can fall
# far. Once daily rises after the morning dose and falls through the night, but it stays above Relay's IC80 line for
# most of the day, and far above IC50 all day. Its average (3,591 ng/mL) is about twice that of 100 mg twice daily and
# about 78% of 300 mg twice daily.
#
# **Patients differ.** The same dose gives different levels in different people. The model gives each of 10,000
# virtual patients a personal multiplier, so that exposure varies by 30% between patients (a log-normal spread, the usual
# pattern for drug levels). Figure 2 shows the result as daily AUC (the area under the curve over 24 hours, 24 times the
# average level). Its bars run from the 10th to the 90th of the 10,000 virtual patients: the middle 80% of patients on
# each regimen. This is a spread between patients, not uncertainty about the average.
#
# **Toy example 3: five virtual patients.** Line up five patients from lowest to highest exposure and give each the
# multiplier that sits at their place in a log-normal spread of 30%: the code below prints them (about 0.66, 0.83, 0.97,
# 1.13 and 1.41). A patient with 1.41 has 41% more drug in the blood than the average patient on the same dose. The
# model does the same with 10,000 places instead of five. "Log-normal" means that the logarithms of the multipliers follow
# a bell curve: multipliers cannot go below zero, and a doubling is as likely as a halving.

# %%
# ---- Toy example 3 in code: five virtual patients ---------------------------------------------------------------------------
toy_positions = (np.arange(5) + 0.5) / 5                                      # the middle of five equal slices: 0.1, 0.3, 0.5, 0.7, 0.9
toy_sigma = np.sqrt(np.log(1 + CV_EXPOSURE ** 2))                             # a 30% spread, on the log scale
toy_multipliers = np.exp(toy_sigma * norm.ppf(toy_positions))                 # the multiplier at each place in the bell curve
print("Toy 3: five virtual patients' multipliers:", np.round(toy_multipliers / toy_multipliers.mean(), 2))   # scaled to average 1

# ---- 10,000 virtual patients per regimen ---------------------------------------------------------------------------------------
positions = (np.arange(N_VIRTUAL) + 0.5) / N_VIRTUAL                          # evenly spaced positions from low to high
sigma_log = np.sqrt(np.log(1 + CV_EXPOSURE ** 2))                             # a 30% spread on the log scale
patient_scale = np.exp(sigma_log * norm.ppf(positions))                       # log-normal multipliers
patient_scale = patient_scale / patient_scale.mean()                          # an average of 1
auc_rows = []                                                                 # one table row per regimen
for name, curve, color in day_curves:                                         # each regimen of Figure 1
    auc = curve.mean() * 24 * patient_scale                                   # each virtual patient's daily AUC (ng.h/mL)
    auc_rows.append({"regimen": name, "daily AUC, average patient": curve.mean() * 24,   # the average patient
                     "10th percentile": np.percentile(auc, 10), "90th percentile": np.percentile(auc, 90),   # the middle 80%
                     "share above one IC80 day (%)": np.mean(auc > IC80 * 24) * 100})   # patients above a level held at IC80 all day
auc_table = pd.DataFrame(auc_rows).set_index("regimen")                       # collect into a table
display(auc_table.round(0))                                                   # show it

# %%
# ---- FIGURE 2: daily AUC by regimen, with the spread between patients ----------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
rows_y = np.arange(len(day_curves))[::-1]                                     # first regimen at the top
for y, (name, curve, color) in zip(rows_y, day_curves):                       # one row per regimen
    row = auc_table.loc[name]                                                 # its numbers from the table
    ax.hlines(y, row["10th percentile"] / 1000, row["90th percentile"] / 1000, color=color, linewidth=6, alpha=0.45)   # middle 80% of patients
    ax.plot(row["daily AUC, average patient"] / 1000, y, "o", color=color, markersize=9)   # the average patient
    ax.text(row["daily AUC, average patient"] / 1000, y + 0.17, f"{row['daily AUC, average patient']:,.0f}",
            ha="center", va="bottom", fontsize=7)                             # its value above the dot
ax.axvline(IC80 * 24 / 1000, color=INK_SOFT, linestyle="--", linewidth=0.75, label=f"One IC80 day ({IC80 * 24:,.0f})")   # IC80 all day
ax.axvline(IC50 * 24 / 1000, color=INK_SOFT, linestyle=":", linewidth=0.75, label=f"One IC50 day ({IC50 * 24:,.0f})")   # IC50 all day
ax.set_yticks(rows_y); ax.set_yticklabels([name for name, _, _ in day_curves])   # regimen names
ax.set_ylim(-0.5, len(day_curves) - 0.3); ax.set_xlim(0, 170)                 # room around the rows; AUC range
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines through the rows
ax.set_xlabel("Daily AUC at steady state (thousand ng.h/mL)")                 # x-axis title
ax.legend(loc="lower right")                                                  # which line is which
figure_source = ("Rebuilt days of Figure 1; 10,000 virtual patients whose levels vary by 30%; Relay's IC80 and IC50 "
                 'lines (May 2026 update, slide 11)')   # where the data come from, printed under the figure
show_figure(2, "By daily exposure, once daily with food is close to 200 mg twice daily",   # save, show, caption
            "Daily AUC at steady state: the dot is the average patient, the bar the middle 80% of 10,000 virtual "
            "patients (exposure varying by 30% between patients). Dashed: a level held at IC80 all day; dotted: held "
            "at IC50 all day. Levels rise in proportion to dose, so once daily's average matches about 212 mg twice "
            "daily.",
            figure_source)

# %% [markdown]
# **What Figure 2 shows.** Once daily with food gives a daily AUC of about 86,000 ng·h/mL, about 2.1 times 100 mg twice
# daily and about 78% of 300 mg twice daily. Most once-daily patients (about 70%) have a daily AUC above one IC80 day.
# Relay itself has said that 400 mg once daily has the same profile as 200 mg twice daily.

# %% [markdown]
# ## 2. What Part 1 showed, and the lesion-size caveat
#
# **The data.** Relay published each Part 1 patient's change in lesion volume, starting volume, diagnosis and dose arm
# (ISSVA 2026, slide 7, and the May 2026 update). 20 of 32 patients had a week-12 MRI by the cutoff. A **response** is a
# fall of at least 20% in lesion volume (here at week 12, confirmed or not).
#
# **Toy example 4: what can 2 of 7 mean?** Two responders among seven patients fit many true rates. The exact 95% range
# (the Clopper-Pearson interval) runs from about 4% to 71%: any true rate in that range gives 2 of 7 often enough not to be
# surprised. At 4%, a count of 2 or more out of 7 happens only 2.5% of the time; at 71%, a count of 2 or fewer happens
# only 2.5% of the time. The range uses that arm's count alone. Small arms say little alone. The code checks both ends
# with the binomial distribution (the chance of each count of responders out of 7).

# %%
# ---- Data: Part 1 patients with a week-12 scan (ISSVA 2026, slide 7; changes in %, volumes in litres) ---------------------
patient_text = """ID,dose_BID,diagnosis,baseline_L,W12,W24
P01,100,LM,0.4,6.3,
P02,100,PROS,5.4,-2.5,3.5
P03,400,VeM,0.5,-3.5,
P04,400,PROS,0.9,-6.4,
P05,400,PROS,1.2,-15.9,
P06,100,PROS,0.4,-18.2,
P07,100,PROS,0.8,-1.4,-19.5
P08,100,PROS,18.0,-12.7,-19.8
P09,300,PROS,3.4,-20.7,
P10,100,PROS,0.9,-21.8,
P11,300,LM,0.2,-31.4,-53.0
P12,400,PROS,2.7,-36.7,
P13,100,PROS,0.4,-38.1,
P14,300,PROS,1.0,-41.0,
P15,400,PROS,1.2,-53.7,
P16,400,PROS,0.1,-44.1,-54.2
P17,300,PROS,0.2,-49.0,-55.5
P18,400,PROS,0.3,-50.7,-54.4
P19,300,LM,0.1,-69.3,
P20,300,LM,0.1,-70.9,-75.6
"""
# One line per patient: ID, twice-daily dose (mg), diagnosis, starting lesion volume (L), % change at weeks 12 and 24 (blank: no scan)
patients = pd.read_csv(io.StringIO(patient_text))                             # turn the text into a table
arm_of_patient = patients["dose_BID"].values                                  # each patient's dose arm
responded = (patients["W12"] <= RESPONSE_CUT).values                          # True for a week-12 responder
log_volume = np.log10(patients["baseline_L"].values)                          # lesion volume on a log10 scale

# ---- Toy example 4 in code: the exact 95% range of 2 of 7, and a check of its two ends -----------------------------------------
toy_low, toy_high = beta.ppf(0.025, 2, 6), beta.ppf(0.975, 3, 5)              # the beta short form of the Clopper-Pearson ends
print(f"Toy 4: 2 of 7 fits true rates from {toy_low:.0%} to {toy_high:.0%} (exact 95% range)")   # about 4% to 71%
print(f"Toy 4 check: at {toy_low:.0%}, 2 or more of 7 has a chance of {binom.sf(1, 7, toy_low):.1%}; "
      f"at {toy_high:.0%}, 2 or fewer has a chance of {binom.cdf(2, 7, toy_high):.1%}")   # both 2.5%: that is what the ends mean

# ---- Each arm's count and its exact 95% range of true rates ---------------------------------------------------------------
arm_rows = []                                                                 # one table row per arm
for arm in ARMS:                                                              # each twice-daily arm
    k, n = int(responded[arm_of_patient == arm].sum()), int(np.sum(arm_of_patient == arm))   # responders and patients
    low = beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0                     # exact (Clopper-Pearson) range: lower end
    high = beta.ppf(0.975, k + 1, n - k) if k < n else 1.0                    # ... and upper end
    arm_rows.append({"arm": f"{arm} mg BID", "responders": f"{k} of {n}", "observed (%)": k / n * 100,   # the count and its rate
                     "95% range: low (%)": low * 100, "high (%)": high * 100,   # the range
                     "median lesion (L)": patients["baseline_L"][arm_of_patient == arm].median()})   # the arm's typical lesion
arm_table = pd.DataFrame(arm_rows).set_index("arm")                           # collect into a table
display(arm_table.round(1))                                                   # show it

# %%
# ---- FIGURE 3: week-12 response rate by arm, with the range each count allows -----------------------------------------------
def draw_arms(ax):                                                           # a small function, used below (what it does is in the next line)
    """The three Part 1 arms: observed rate (dot) and exact 95% range (line); the rate of all 20 (dashed)."""
    pooled = responded.mean() * 100                                           # all 20 patients together (%)
    ax.axhline(pooled, color=GREY, linestyle="--", linewidth=0.75, label=f"all 20 patients: {responded.sum()} of 20 ({pooled:.0f}%)")   # dashed line
    for x, arm in enumerate(ARMS):                                            # one column per arm
        row = arm_table.loc[f"{arm} mg BID"]                                  # its numbers from the table
        ax.plot([x, x], [row["95% range: low (%)"], row["high (%)"]], color=ARM_COLOR[arm], linewidth=4, solid_capstyle="round")   # the range
        ax.plot(x, row["observed (%)"], "o", color=ARM_COLOR[arm], markersize=9)   # the observed rate
        ax.text(x + 0.09, row["observed (%)"], row["responders"], va="center", fontsize=7)   # the count beside it
    ax.set_ylim(0, 105); ax.set_ylabel("Week-12 response rate (%)")           # rates; y-axis title
    ax.grid(axis="x", visible=False)                                          # no vertical gridlines


fig, ax = plt.subplots()                                                      # one chart
draw_arms(ax)                                                                 # draw the three arms
ax.set_xticks(range(3)); ax.set_xticklabels([f"{arm} mg twice daily" for arm in ARMS]); ax.set_xlim(-0.5, 2.6)   # arm names
ax.legend(loc="lower center")                                                 # the dashed line's label
figure_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); exact 95% ranges '
                 "calculated here from each arm's count")   # where the data come from, printed under the figure
show_figure(3, "Part 1: response rose from 100 to 300 mg, but 400 mg did worse than 300 mg",   # save, show, caption
            "Week-12 response rate in each Part 1 arm (dots: 2 of 7 on 100 mg, 6 of 6 on 300 mg and 4 of 7 on 400 mg "
            "twice daily) with the exact 95% range of true rates that each count allows (lines: 4% to 71%, 54% to 100% "
            "and 18% to 90%). Each range is worked out from that arm's count alone. Dashed: all 20 scanned patients "
            "together (12 of 20, 60%). The three ranges overlap, so the arms do not differ clearly.",
            figure_source)

# %% [markdown]
# **What Figure 3 shows.** 12 of 20 patients responded. The 300 mg arm's 6 of 6 sits above the 400 mg arm's 4 of 7,
# although the 400 mg patients had more drug in their blood. Each arm alone says little: 6 of 6 fits any true rate from
# 54% to 100%, and 2 of 7 any rate from 4% to 71%.

# %%
# ---- FIGURE 4: starting lesion volume by arm; responders filled --------------------------------------------------------------
fig, ax = plt.subplots()                                                      # one chart
for x, arm in enumerate(ARMS):                                                # one column per arm
    in_arm = arm_of_patient == arm                                            # this arm's patients
    offsets = np.linspace(-0.12, 0.12, in_arm.sum())                          # spread the dots sideways
    for dx, (litres, yes) in zip(offsets, zip(patients["baseline_L"][in_arm], responded[in_arm])):   # each patient
        ax.plot(x + dx, litres, "o", markersize=7, color=ARM_COLOR[arm] if yes else "white",   # filled = responded
                markeredgecolor=ARM_COLOR[arm], markeredgewidth=1.3)          # coloured ring for everyone
    median = patients["baseline_L"][in_arm].median()                          # the arm's median lesion
    ax.hlines(median, x - 0.25, x + 0.25, color=INK, linewidth=1.2)           # a short bar at the median
    ax.text(x + 0.28, median, f"median {median:.1f} L", va="center", fontsize=7)   # its value beside it
ax.plot([], [], "o", color=GREY, markeredgecolor=GREY, label="responded at week 12")   # legend entries (empty plots)
ax.plot([], [], "o", color="white", markeredgecolor=GREY, markeredgewidth=1.3, label="did not respond")   # open ring: did not respond
ax.set_yscale("log"); ax.set_ylim(0.06, 30)                                   # log scale: each step is ten times larger
ax.set_yticks([0.1, 0.3, 1, 3, 10]); ax.set_yticklabels(["0.1", "0.3", "1", "3", "10"])   # readable ticks
ax.set_xticks(range(3)); ax.set_xticklabels([f"{arm} mg twice daily" for arm in ARMS]); ax.set_xlim(-0.5, 2.8)   # arm names
ax.set_ylabel("Starting lesion volume (litres, log scale)")                   # y-axis title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
ax.legend(loc="upper right")                                                  # filled against open
figure_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table)')   # where the data come from, printed under the figure
show_figure(4, "The 300 mg arm had the smallest lesions, and small lesions responded more often",   # save, show, caption
            "Starting lesion volume (litres, log scale: each step is ten times larger) of each Part 1 patient with a "
            "week-12 scan, one column per arm (100, 300 and 400 mg twice daily). Filled dots responded at week 12, open "
            "dots did not; the bar is the arm's median, with its value beside it. The 300 mg arm has the lowest median, "
            "and the two largest lesions are on 100 mg.",
            figure_source)

# %% [markdown]
# **What Figure 4 shows.** The 300 mg arm's lesions had a median of 0.2 L, against 0.8 L on 100 mg and 0.9 L on 400 mg.
# Three of its six patients had lymphatic malformations of 0.1 to 0.2 L. Across all 20 patients, smaller lesions shrank
# more. So part of the 6 of 6 is probably the patients, not the dose.
#
# **The response curve, and why lesion size is in it.** The model gives each patient a chance of response that depends
# on two things: the arm's average blood level as taken, and the patient's own starting lesion volume (both on a log
# scale). It is an S-curve (a logistic regression). Its three numbers (a starting point, a slope for blood level and a
# slope for lesion size) are not fixed: every combination on a grid of 41 × 41 × 41 candidates is weighed by how well it
# explains who responded, with a mild preference for slopes near zero. The curve is fitted to the 14 patients of the 100
# mg and 400 mg arms only, because the 300 mg arm's 6 of 6 sits above both neighbours, its lesions were the smallest, and
# Relay's CEO said in November that its 100% "won't stay at 100%".
#
# **Toy example 5: the S-curve.** The curve turns a score into a chance: chance = 1 / (1 + e^(−score)). A score of 0
# gives 50%; +1 gives 73%; −1 gives 27%; +3 gives 95%. The score is the starting point plus the blood-level slope times
# the (scaled) blood level plus the size slope times the (scaled) lesion size. So the chance can never go below 0% or
# above 100%, however high the level.
#
# **Toy example 6: weighing candidates.** For a single rate and 2 of 7 responders, a candidate rate of 30% explains the
# data about 13 times better than a rate of 70%. Weighing every candidate this way, then drawing candidates by weight,
# gives a spread of plausible rates instead of one number. The model does the same for its three numbers at once.
#
# **How the model's ranges are made.** 20,000 curves are drawn from the 68,921 candidates, each in proportion to its
# weight, and every number is worked out once per drawn curve. The number given is the average over the curves; the
# **80% range** is the middle 80% of them (1 chance in 10 below, 1 in 10 above), and the 95% range the middle 95%. These
# ranges show the uncertainty *if the model's shape is right*. They are not the same kind of range as the exact range of
# a count: the model pools 14 patients through one smooth curve and uses each lesion's size, so its ranges are narrower.
#
# **Toy example 7: odds.** The size effect is given as an odds ratio per tenfold size. The odds of a response are the
# chance of yes divided by the chance of no: a 60% chance gives odds of 60/40 = 1.5. An odds ratio of 0.25 means that a
# lesion ten times larger has a quarter of the odds: 1.5 × 0.25 = 0.375, which is a chance of 0.375 / 1.375 = 27%. Lesions
# enter the model on a log scale, so the **typical size** of a group is its geometric mean: the average of the logarithms
# of the volumes, turned back into litres.

# %%
# ---- Toy examples 5 to 7 in code ---------------------------------------------------------------------------------------------
for toy_score in [-1, 0, 1, 3]:                                               # a few scores
    print(f"Toy 5: score {toy_score:+d} -> chance {1 / (1 + np.exp(-toy_score)):.0%}")   # the S-curve turns a score into a chance
toy_rates = np.linspace(0.01, 0.99, 99)                                       # candidate true rates: 1%, 2%, ..., 99%
toy_weight = toy_rates ** 2 * (1 - toy_rates) ** 5                            # chance of "2 yes, 5 no" at each candidate rate
print(f"Toy 6: a rate of 30% explains 2 of 7 {toy_weight[29] / toy_weight[69]:.0f} times better than a rate of 70%")   # index 29 = 30%, 69 = 70%
toy_odds = 0.60 / 0.40                                                        # odds of a 60% chance
print(f"Toy 7: odds {toy_odds:.2f}; a quarter of that is {toy_odds * 0.25:.3f}, a chance of {toy_odds * 0.25 / (1 + toy_odds * 0.25):.0%}")   # odds back to a chance

# ---- The response curve: inputs on a common scale, every candidate weighed ------------------------------------------------------
inputs = np.column_stack([np.log([arm_level[arm] for arm in arm_of_patient]), log_volume])   # log level, log10 volume
centre, spread = inputs.mean(axis=0), inputs.std(axis=0)                     # put both inputs on a common scale
X = np.column_stack([np.ones(len(patients)), (inputs - centre) / spread])     # a 1, then the two scaled inputs
grid_values = np.linspace(-4, 4, GRID_POINTS)                                 # 41 candidate values for each number
grid_three = np.array(list(itertools.product(grid_values, repeat=3)))         # every (start, level slope, size slope): 41 x 41 x 41
in_fit = np.isin(arm_of_patient, FIT_ARMS)                                    # the 14 patients of the 100 and 400 mg arms


def fit_yes_no(X, responded, grid):                                          # a small function, used below (what it does is in the next line)
    """Weigh every candidate by how well it explains who responded, with a mild preference for slopes near zero."""
    chance = 1 / (1 + np.exp(-(grid @ X.T)))                                  # each candidate's chance for each patient (the S-curve)
    log_fit = np.where(responded, np.log(chance), np.log(1 - chance)).sum(axis=1)   # how well it explains who did and did not respond
    log_prior = -0.5 * ((grid[:, 1:] / SLOPE_PRIOR) ** 2).sum(axis=1)         # mild preference for slopes near zero
    weight = np.exp(log_fit + log_prior - (log_fit + log_prior).max())        # back from logs (largest weight = 1)
    return weight / weight.sum()                                              # weights that add up to 1


def response_chance(level, log10_volumes, coefficients):                     # a small function, used below (what it does is in the next line)
    """Chance of a week-12 response at an average level (ng/mL) for the given lesion volumes: one row per curve."""
    scaled_level = (np.log(level) - centre[0]) / spread[0]                    # the level on the fitted scale
    scaled_size = (np.atleast_1d(log10_volumes) - centre[1]) / spread[1]      # the lesions on the fitted scale
    linear = coefficients[:, [0]] + coefficients[:, [1]] * scaled_level + coefficients[:, [2]] * scaled_size[None, :]   # each curve's score
    return 1 / (1 + np.exp(-linear))                                          # score -> chance (the S-curve)


weight = fit_yes_no(X[in_fit], responded[in_fit], grid_three)                 # how plausible each candidate is
coef = grid_three[rng.choice(len(grid_three), size=N_DRAWS, p=weight)]        # draw 20,000 plausible curves by weight
forecast_volume = log_volume[in_fit]                                          # the 14 lesions every forecast is read at
size_per_tenfold = np.exp(coef[:, 2] / spread[1])                             # odds multiplier for a lesion ten times as large
level_per_doubling = np.exp(coef[:, 1] * np.log(2) / spread[0])               # odds multiplier for a doubled blood level
print(f"Doubling the blood level: odds x {np.exp(coef[:, 1].mean() * np.log(2) / spread[0]):.1f} "
      f"(positive in {np.mean(coef[:, 1] > 0):.0%} of plausible curves)")    # the blood-level effect
print(f"A lesion ten times as large: odds x {np.median(size_per_tenfold):.2f} (80% range {np.percentile(size_per_tenfold, 10):.2f} "
      f"to {np.percentile(size_per_tenfold, 90):.2f}; smaller lesions do better in {np.mean(coef[:, 2] < 0):.0%} of curves)")   # the size effect
for arm in ARMS:                                                              # how many responders the curve expects in each arm
    expected = sum(response_chance(arm_level[arm], [v], coef).mean() for v in log_volume[arm_of_patient == arm])   # sum of the patients' chances
    print(f"{arm} mg BID: the curve expects {expected:.1f} responders; {int(responded[arm_of_patient == arm].sum())} seen")   # against the count

# %%
# ---- FIGURE 5: chance of response against blood level, for three lesion sizes -----------------------------------------------------
level_axis = np.exp(np.linspace(np.log(1200), np.log(8000), 60))             # blood levels to draw over (ng/mL)
fig, ax = plt.subplots()                                                      # one chart
typical = np.log10(np.median(patients["baseline_L"][in_fit]))                 # typical lesion of the two fitted arms (log10)
band = np.column_stack([response_chance(level, [typical], coef)[:, 0] for level in level_axis])   # every curve at every level
ax.fill_between(level_axis, np.percentile(band, 10, axis=0) * 100, np.percentile(band, 90, axis=0) * 100,
                color=GREY, alpha=0.2, linewidth=0, label="80% of plausible curves (typical lesion)")   # the grey band
for litres, style in [(0.2, ":"), (round(10 ** typical, 2), "-"), (3.0, "--")]:   # small, typical and large lesions
    curve = np.column_stack([response_chance(level, [np.log10(litres)], coef)[:, 0] for level in level_axis]).mean(axis=0)   # average curve
    ax.plot(level_axis, curve * 100, color=INK_SOFT, linestyle=style, linewidth=1.5 if style == "-" else 1.1,
            label=f"lesion of {litres:.2g} L" + (" (typical of the fitted arms)" if style == "-" else ""))   # one line per size
for arm in ARMS:                                                              # the arms' observed rates at their levels
    k, n = int(responded[arm_of_patient == arm].sum()), int(np.sum(arm_of_patient == arm))   # responders and patients
    ax.plot(arm_level[arm], k / n * 100, "o", color=ARM_COLOR[arm], markersize=9,
            markerfacecolor=ARM_COLOR[arm] if arm in FIT_ARMS else "white", markeredgecolor=ARM_COLOR[arm], markeredgewidth=1.3)   # open: not fitted
    ax.text(arm_level[arm] * 1.04, k / n * 100 + (4 if arm == 100 else -6),
            f"{arm} mg BID ({k} of {n})" + ("" if arm in FIT_ARMS else ", not fitted"), fontsize=7)   # name and count
ax.axvline(qd_fed.mean(), color=TEAL, linewidth=1.2)                          # once daily with food
ax.text(qd_fed.mean() * 1.02, 4, "400 mg QD\nwith food", color=TEAL, fontsize=7)   # its name
ax.set_xscale("log"); ax.set_xlim(1200, 8000)                                 # log scale for blood level
ax.set_xticks([1500, 2000, 3000, 4000, 6000]); ax.set_xticklabels(["1,500", "2,000", "3,000", "4,000", "6,000"])   # readable ticks
ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())               # no labels on in-between ticks
ax.set_ylim(0, 105)                                                           # chances (%)
ax.set_xlabel("Average blood level as taken (ng/mL, log scale)")              # x-axis title
ax.set_ylabel("Chance of a week-12 response (%)")                             # y-axis title
ax.legend(loc="upper left")                                                   # which line is which
figure_source = ('Response curve fitted here to the 100 mg and 400 mg arms of Sisk et al., ISSVA 2026, late-breaking '
                 'presentation, slide 7 (per-patient table); blood levels as taken from Relay, Vascular Anomalies '
                 'Update, May 2026, slide 11 (day-15 blood levels, with food) and Relay, May 2026 update, slide 16 '
                 '(side effects, dose reductions, dose intensity)')   # where the data come from, printed under the figure
show_figure(5, "The chance of response rises with blood level and falls with lesion size",   # save, show, caption
            "The fitted response curve: chance of a week-12 response against the arm's average blood level as taken, "
            "for a lesion of 0.2 L (dotted, like the 300 mg arm's), 0.85 L (solid, the typical lesion of the 100 mg and "
            "400 mg arms) and 3 L (dashed). Grey band: 80% of plausible curves for the typical lesion. Dots: the arms' "
            "observed rates; the 300 mg arm (open) is not used in the fit. Teal line: 400 mg once daily with food.",
            figure_source)

# %% [markdown]
# **What Figure 5 shows, and what the lesion-size term does.** The model lets lesions of different size respond
# differently: at the same blood level, a lesion ten times as large has about a quarter of the odds of responding
# (80% range 0.05 to 1.4: likely, but the data cannot rule out no effect; Relay says response did not depend on lesion
# size). On once daily with food the chance is about 68% for a 0.1 L lesion, 42% for 1 L and 23% for 10 L. The fitted
# curve passes close to the 100 mg and 400 mg arms (it expects 2.1 and 3.9 responders; 2 and 4 were seen), while the
# 300 mg arm's 6 of 6 sits well above it, partly explained by its small lesions. The once-daily forecast is the average
# chance over the 14 real lesions of the fitted arms (0.1 to 18 L, median 0.85 L).

# %% [markdown]
# ## 3. The once-daily forecast
#
# For each plausible curve, the forecast is the chance at once daily's blood level, averaged over the 14 lesions. The
# spread across curves is the forecast's uncertainty: the forecast is the average over the 20,000 curves, and its 80%
# (and 95%) range is the middle 80% (and 95%) of them, as explained in Section 2. Figure 6 puts this kind of range beside
# the exact range of each observed count (Figure 3): the first is the model's uncertainty, the second is what one arm's
# count allows on its own.
#
# **Toy example 8: two averages.** Take a group of two lesions, 0.2 L and 3 L, on once daily. The curve gives the small
# lesion a chance of about 62% and the large one about 30%, so the group's expected rate is the average, about 46% (the
# code below prints these from the real curve). The forecast does this over the 14 real lesions, once for each of the
# 20,000 plausible curves; the 20,000 results are then averaged again (the forecast) and their middle 80% is its range.

# %%
# ---- Toy example 8 in code: a group of two lesions on once daily -----------------------------------------------------------------
toy_two = response_chance(qd_fed.mean(), np.log10([0.2, 3.0]), coef).mean(axis=0)   # each lesion's chance, averaged over the curves
print(f"Toy 8: 0.2 L lesion {toy_two[0]:.0%}, 3 L lesion {toy_two[1]:.0%}; the group of two {toy_two.mean():.0%}")   # the group's rate

# ---- The forecast ------------------------------------------------------------------------------------------------------------
p_qd_fed = response_chance(qd_fed.mean(), forecast_volume, coef).mean(axis=1)   # one plausible rate per curve (average over 14 lesions)
p_100 = response_chance(arm_level[100], forecast_volume, coef).mean(axis=1)  # 100 mg twice daily, same lesions
p_300 = response_chance(arm_level[300], forecast_volume, coef).mean(axis=1)  # 300 mg twice daily, same lesions
for name, p in [("400 mg QD with food", p_qd_fed), ("100 mg BID", p_100), ("300 mg BID", p_300)]:   # each regimen
    print(f"{name}: {p.mean():.0%} (80% range {np.percentile(p, 10):.0%} to {np.percentile(p, 90):.0%})")   # centre and 80% range
chance_by_size = {litres: response_chance(qd_fed.mean(), [np.log10(litres)], coef)[:, 0].mean() for litres in [0.1, 1.0, 10.0]}   # once daily, one lesion size at a time
print("Once daily with food, by lesion size:", ", ".join(f"{litres} L {c:.0%}" for litres, c in chance_by_size.items()))   # how much size matters

# %%
# ---- The model's rate for each arm, at that arm's own lesions (one rate per plausible curve) ----------------------------------
arm_model_rate = {arm: response_chance(arm_level[arm], log_volume[arm_of_patient == arm], coef).mean(axis=1) * 100 for arm in ARMS}   # % per curve
for arm in ARMS:                                                              # each arm
    rates = arm_model_rate[arm]                                               # its plausible rates
    print(f"{arm} mg BID: seen {arm_table.loc[f'{arm} mg BID', 'responders']}; model {rates.mean():.0f}% "
          f"(80% range {np.percentile(rates, 10):.0f}% to {np.percentile(rates, 90):.0f}%)" + ("" if arm in FIT_ARMS else ", not in the fit"))   # seen against model
p_400_taken = response_chance(arm_level[400], forecast_volume, coef).mean(axis=1)   # 400 mg BID as taken, at the same 14 lesions
p_400_full = response_chance(bid_day[400].mean(), forecast_volume, coef).mean(axis=1)   # ... and at full dose
print(f"At the same 14 lesions: 300 mg BID {p_300.mean():.0%}; 400 mg BID {p_400_taken.mean():.0%} as taken, {p_400_full.mean():.0%} at full dose")   # equal lesions: 400 above 300

# %%
# ---- FIGURE 6: Figure 3 again, with the model's rate for each arm and the once-daily forecast -----------------------------------
fig, ax = plt.subplots()                                                      # one chart
pooled = responded.mean() * 100                                               # all 20 together (%)
ax.axhline(pooled, color=GREY, linestyle="--", linewidth=0.75, label=f"all 20: {responded.sum()} of 20 ({pooled:.0f}%)")   # dashed line
SHIFT = 0.16                                                                  # observed to the left, model to the right
for x, arm in enumerate(ARMS):                                                # one column per arm
    row = arm_table.loc[f"{arm} mg BID"]                                      # the observed numbers
    ax.plot([x - SHIFT] * 2, [row["95% range: low (%)"], row["high (%)"]], color=ARM_COLOR[arm], linewidth=4, solid_capstyle="round")   # exact 95% range
    ax.plot(x - SHIFT, row["observed (%)"], "o", color=ARM_COLOR[arm], markersize=9)   # observed rate
    ax.text(x - SHIFT - 0.07, row["observed (%)"], f"seen\n{row['responders']}", va="center", ha="right", fontsize=7)   # the count, left of it
    rates = arm_model_rate[arm]                                               # the model's plausible rates for this arm
    ax.plot([x + SHIFT] * 2, np.percentile(rates, [2.5, 97.5]), color=ARM_COLOR[arm], linewidth=1.5)   # model: 95% range (thin)
    ax.plot([x + SHIFT] * 2, np.percentile(rates, [10, 90]), color=ARM_COLOR[arm], linewidth=4, alpha=0.6, solid_capstyle="round")   # model: 80% range (thick)
    ax.plot(x + SHIFT, rates.mean(), "D", color="white", markeredgecolor=ARM_COLOR[arm], markeredgewidth=2, markersize=7, zorder=3)   # model centre (open: not measured)
    ax.text(x + SHIFT + 0.07, rates.mean(), f"model\n{rates.mean():.0f}%", va="center", ha="left", fontsize=7, color=INK_SOFT)   # its value
ax.axvline(2.6, color="#BFBFBF", linewidth=0.75)                              # arms | forecast
qd_x = 3.15                                                                   # where the forecast sits
ax.plot([qd_x, qd_x], np.percentile(p_qd_fed, [2.5, 97.5]) * 100, color=TEAL, linewidth=1.5)   # forecast: 95% range
ax.plot([qd_x, qd_x], np.percentile(p_qd_fed, [10, 90]) * 100, color=TEAL, linewidth=4, alpha=0.6, solid_capstyle="round")   # forecast: 80% range
ax.plot(qd_x, p_qd_fed.mean() * 100, "o", color="white", markeredgecolor=TEAL, markeredgewidth=2, markersize=9, zorder=3)   # forecast centre
ax.text(qd_x + 0.09, p_qd_fed.mean() * 100, f"forecast {p_qd_fed.mean():.0%}\n({np.percentile(p_qd_fed, 10):.0%} to "
        f"{np.percentile(p_qd_fed, 90):.0%})", va="center", fontsize=7, color=TEAL)   # its value and 80% range
ax.plot([], [], "o", color=GREY, label="observed (exact 95%)")                # legend entries (empty plots)
ax.plot([], [], "D", color="white", markeredgecolor=GREY, markeredgewidth=2, label="model (80%, 95%)")   # open diamond: the model
ax.set_xticks([0, 1, 2, qd_x]); ax.set_xticklabels([f"{arm} mg BID" for arm in ARMS] + ["400 mg QD\n(forecast)"])   # column names
ax.set_xlim(-0.6, 3.95); ax.set_ylim(0, 105); ax.set_ylabel("Week-12 response rate (%)")   # ranges; y-axis title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
ax.legend(loc="upper right")                                                  # which mark is which
figure_source = ('Observed: Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); model '
                 'and forecast: the response curve of Figure 5')   # where the data come from, printed under the figure
show_figure(6, f"Observed against modelled: the curve matches 100 mg and 400 mg, sits below 300 mg, and puts once daily at "
            f"about {p_qd_fed.mean():.0%}",                                  # save, show, caption
            "Figure 3 with the model added. For each arm: what was observed (filled dot: the count; thick line: the "
            "exact 95% range of true rates that count allows) and what the model gives for that arm at its own lesion "
            "sizes (open diamond: centre; thick line: 80% and thin line: 95% of plausible rates). The model is fitted "
            "to the 100 mg and 400 mg arms only, so its 300 mg value is a prediction. On the right, the forecast for "
            "400 mg once daily with food (open dot), read at the lesions of the two fitted arms. Dashed: all 20 "
            "patients together.",
            figure_source)

# %% [markdown]
# **What Figure 6 shows.** The model matches the two arms it is fitted to: 2 of 7 seen on 100 mg against 30% from the
# model (80% range 12% to 51%), and 4 of 7 on 400 mg against 56% (34% to 77%). For 300 mg, which it does not use, it
# predicts 60% (38% to 77%), well below the 6 of 6 seen. The forecast, **45% (80% range 28% to 62%)**, sits between the
# 100 mg and 400 mg arms, and below the 60% of all 20 Part 1 patients. It is conservative in two ways: it leaves out the 300
# mg arm's 6 of 6, and it is read at the larger lesions of the 100 mg and 400 mg arms. Fitting all three arms instead
# gives 62%. If the once-daily lesions are twice as large as assumed, the forecast falls to about 37%; if half as large,
# it rises to about 52%.
#
# **Why the model puts 300 mg above 400 mg here.** Each arm's model rate is read at that arm's own lesions. The 300 mg
# arm's lesions were much smaller, and the model gives small lesions a higher chance; that outweighs the 400 mg arm's
# somewhat higher blood level. At the same lesion sizes the order is the other way round: 300 mg about 50% and 400 mg
# about 53% at the dose as taken (58% at full dose).

# %% [markdown]
# ## 4. Against alpelisib
#
# Alpelisib (Vijoice) was approved on EPIK-P1, a look-back at patients treated under compassionate use. Its numbers are
# counted differently from zovegalisib's, so each row of Figure 7 says who was counted, how and when:
#
# * **27% (10 of 37)**: the label. Confirmed responses at week 24; the 5 patients without a week-24 scan count as
#   non-responders; 16 of the 37 were under 12 and took a fifth of the adult dose (Singh et al., *Clin Cancer Res* 2024).
# * **38% (12 of 32)**: the same patients, scanned at week 24, any response confirmed or not: counted like zovegalisib,
#   but 12 weeks later. **56% (5 of 9)**: the adults on the full 250 mg dose (Canaud et al., *Genet Med* 2023).
# * **EPIK-P2** (randomised, adults on 125 mg): 11% at week 16 and 17% at week 24 (ClinicalTrials.gov, NCT04589650).
#
# **The ranges in Figure 7.** Each observed count, for either drug, gets its exact 95% range (Section 2): the true rates
# that this count alone does not rule out. At the lower end, a count as high as the one seen would happen only 2.5% of the
# time; at the upper end, a count as low would happen only 2.5% of the time. The once-daily forecast gets its 80% and 95%
# ranges over the plausible curves (Section 3).
#
# **Week 12 against week 24.** No alpelisib response count at week 12 has been published; the FDA wrote that EPIK-P1 had
# too little data to tell whether a response can be seen by week 12 (review, printed p. 59). In EPIK-P1 the median change in
# lesion volume was -17% at week 12 (18 patients) and -9% at week 24 (31 patients); zovegalisib's 20 Part 1 patients had a
# median change of -27% at week 12, and their lesions kept shrinking (from -38% to -54% for the 8 with two scans; the
# week-24 values are from the ISSVA per-patient table, slide 7, except P11's, from Relay's case-study slide 20; both
# slides are shown under Figure 8).

# %%
# ---- FIGURE 7: response rates as counted, with the week of the read-out -------------------------------------------------------
compare_rows = [  # label, responders, patients, week, colour (None = forecast)
    ("Zovegalisib Part 1, all doses (12 of 20)", 12, 20, 12, PLUM),           # Part 1, all arms
    ("Zovegalisib 400 mg QD, forecast", None, None, 12, TEAL),                # the forecast (no count yet)
    ("Alpelisib EPIK-P1, adults on 250 mg (5 of 9)", 5, 9, 24, GOLD),         # adults on the full dose
    ("Alpelisib EPIK-P1, all ages (12 of 32)", 12, 32, 24, GOLD),             # counted like zovegalisib, at week 24
    ("Alpelisib label: confirmed, all 37 (10 of 37)", 10, 37, 24, GOLD),      # the label's count
    ("Alpelisib EPIK-P2, adults on 125 mg (9 of 54)", 9, 54, 24, GOLD),       # randomised trial, week 24
    ("Alpelisib EPIK-P2, adults on 125 mg (6 of 54)", 6, 54, 16, GOLD),       # randomised trial, week 16
]
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 1.1))                 # one chart, a little taller for seven rows
for y, (label, k, n, week, color) in zip(np.arange(len(compare_rows))[::-1], compare_rows):   # one row each, first at the top
    if k is None:                                                             # the forecast: 80% and 95% of plausible rates
        centre_rate, low, high = p_qd_fed.mean(), np.percentile(p_qd_fed, 2.5), np.percentile(p_qd_fed, 97.5)   # centre and 95% range
        ax.hlines(y, *np.percentile(p_qd_fed, [10, 90]) * 100, color=color, linewidth=5, alpha=0.6)   # 80% range (thick)
        ax.plot(centre_rate * 100, y, "o", color="white", markeredgecolor=color, markeredgewidth=2, markersize=8, zorder=3)   # open dot
    else:                                                                     # a count: exact 95% range
        centre_rate = k / n                                                   # the observed rate
        low = beta.ppf(0.025, k, n - k + 1) if k > 0 else 0.0                 # exact range: lower end
        high = beta.ppf(0.975, k + 1, n - k) if k < n else 1.0                # ... and upper end
        ax.plot(centre_rate * 100, y, "o", color=color, markersize=8)         # filled dot
    ax.hlines(y, low * 100, high * 100, color=color, linewidth=1.5)           # 95% range (thin)
    ax.text(101, y, f"{centre_rate:.0%}, week {week}", va="center", fontsize=7, color=INK)   # rate and week, at the right
ax.set_yticks(np.arange(len(compare_rows))[::-1]); ax.set_yticklabels([row[0] for row in compare_rows])   # row names
ax.set_xlim(0, 100); ax.grid(axis="y", visible=False)                         # rates; no horizontal gridlines
ax.set_xlabel("Response rate (%): a fall of at least 20% in lesion volume")   # x-axis title
figure_source = ('Zovegalisib: Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table) and '
                 'the forecast of Figure 6. Alpelisib: Singh et al., Clin Cancer Res 2024 (FDA approval summary), '
                 'Canaud et al., Genet Med 2023 (EPIK-P1), FDA review of Vijoice (NDA 215039) (Table 7) and EPIK-P2 '
                 'results on ClinicalTrials.gov (NCT04589650)')   # where the data come from, printed under the figure
show_figure(7, "Counted the same way, a once-daily rate near 45% at week 12 is in alpelisib's range",   # save, show, caption
            "Response rates with the week of the read-out. Dots: observed counts with their exact 95% range; open "
            "dot: the once-daily forecast with its 80% (thick) and 95% (thin) range. All rows count unconfirmed "
            "responses among scanned patients except the label row (confirmed, missing scans counted as "
            "non-responders).",
            figure_source)

# %% [markdown]
# **What Figure 7 shows.** Against alpelisib as counted on its label (27%), any zovegalisib rate looks high, but most of
# that gap is in how the numbers are counted and who was treated. Counted alike, alpelisib gave 38% at week 24, and its
# adults on the full dose 56%. A once-daily rate of about 45% at week 12 sits in that range. Lesion size matters here too:
# alpelisib's adults had larger lesions (median 2.1 L); at the same sizes, the once-daily forecast would be lower (about
# 35% to 45%). The comparison that favours zovegalisib is tolerability: only about 37% of adults stay on alpelisib's 250
# mg dose, and Part 1 had no discontinuations.

# %% [markdown]
# ## 5. What ASH, and later data, may show
#
# The forecast is a chance per patient. The rate Relay shows is a count among the patients scanned so far, and small
# counts scatter.
#
# **Toy example 9: 9 coin tosses.** A fair coin gives 4 or 5 heads in 9 tosses only about half the time; 2 heads or 7
# heads come up often enough (the code below prints the chances). In the same way, with about 9 once-daily patients
# scanned at the data cut, the observed rate can land far from the forecast by chance alone. With 40 to 60 patients and 24
# weeks of follow-up (the cohort a broker expects regulators to see by mid-to-late 2027), the scatter narrows, but the
# model's own uncertainty (28% to 62%) remains until the data replace it.
#
# **How the range of a count still to come is made.** For each of the 20,000 plausible once-daily rates (Section 3), n
# patients are drawn and each responds with that rate (the luck of the draw, a binomial count). That gives one possible
# observed rate per plausible curve. Figure 8 shows the middle 80% (thick) and 95% (thin) of those observed rates. Both
# sources of chance are in it, the model's uncertainty and the luck of which patients respond, so it is wider than the
# forecast's own range, and it narrows as n grows.

# %%
# ---- Toy example 9 in code: 9 tosses of a fair coin -------------------------------------------------------------------------------
toy_heads = binom.pmf(np.arange(10), 9, 0.5)                                  # chance of 0, 1, ..., 9 heads in 9 tosses
print(f"Toy 9: 4 or 5 heads {toy_heads[4] + toy_heads[5]:.0%}; exactly 2 heads {toy_heads[2]:.0%}; exactly 7 heads {toy_heads[7]:.0%}; "
      f"2 or fewer, or 7 or more {toy_heads[:3].sum() + toy_heads[7:].sum():.0%}")   # far from half is common with 9

# ---- Observed rate among n scanned patients: plausible curve, then n yes-or-no results ------------------------------------
n_values = np.arange(5, 61)                                                   # cohort sizes from 5 to 60 patients
observed = {n: rng.binomial(n, p_qd_fed) / n for n in n_values}               # one observed rate per plausible curve, for each size
read_out = pd.DataFrame({"10th percentile (%)": [np.percentile(observed[n], 10) * 100 for n in n_values],   # low end of 80%
                         "median (%)": [np.median(observed[n]) * 100 for n in n_values],   # middle
                         "90th percentile (%)": [np.percentile(observed[n], 90) * 100 for n in n_values]}, index=n_values)   # high end
display(read_out.loc[[N_AT_ASH, 20, 40, 60]].round(0))                       # four cohort sizes
print(f"With {N_AT_ASH} scanned: chance of 3 or more responders {np.mean(observed[N_AT_ASH] * N_AT_ASH >= 3):.0%}; "
      f"of 5 or more {np.mean(observed[N_AT_ASH] * N_AT_ASH >= 5):.0%}")    # two thresholds at ASH

# %%
# ---- FIGURE 8: the rate that could be shown at ASH and later, by number of patients scanned -------------------------------------
figure8_rows = [("At ASH: about 9 scanned", observed[N_AT_ASH]), ("About 20 scanned", observed[20]),   # (row name, rates)
                ("2027: about 40 scanned", observed[40]), ("2027: about 60 scanned", observed[60]),
                ("The true once-daily rate (forecast)", p_qd_fed)]
fig, ax = plt.subplots()                                                      # one chart
for y, (label, rates) in zip(np.arange(len(figure8_rows))[::-1], figure8_rows):   # one row each, first at the top
    ax.hlines(y, *np.percentile(rates, [2.5, 97.5]) * 100, color=TEAL, linewidth=1.2)            # 95% of cases
    ax.hlines(y, *np.percentile(rates, [10, 90]) * 100, color=TEAL, linewidth=6, alpha=0.5)       # 80% of cases
    ax.plot(np.median(rates) * 100, y, "o", color=TEAL, markersize=8)        # the median
    low, high = np.percentile(rates, [10, 90]) * 100                          # the 80% range
    ax.text(101, y, f"{low:.0f}% to {high:.0f}%", va="center", fontsize=7)    # written at the right
ax.axvline(p_qd_fed.mean() * 100, color=INK_SOFT, linestyle="--", linewidth=0.75)   # the central forecast
ax.set_yticks(np.arange(len(figure8_rows))[::-1]); ax.set_yticklabels([row[0] for row in figure8_rows])   # row names
ax.set_xlim(0, 100); ax.grid(axis="y", visible=False)                         # rates; no horizontal gridlines
ax.set_xlabel("Once-daily week-12 response rate that could be observed (%)")  # x-axis title
figure_source = ('Forecast of Figure 6, with the luck of the draw for 9, 20, 40 and 60 patients')   # where the data come from, printed under the figure
show_figure(8, "With about 9 patients at ASH, anything from 2 to 6 responders fits the forecast; larger cohorts pin it down",   # save, show, caption
            "Range of once-daily response rates that could be observed: for each plausible curve a true rate is drawn, "
            "then as many yes-or-no results as patients scanned. Thick bar: 80% of cases (the numbers on the right); "
            "thin line: 95%; dot: median; dashed: the central forecast (45%). With 40 or more patients the observed "
            "rate is close to the true rate, so the range approaches that of the forecast itself (bottom row).",
            figure_source)

# %% [markdown]
# **What Figure 8 shows.** With about 9 patients scanned, 80% of the rates that could be observed run from 22% to 67%:
# anything from 2 to 6 responders out of 9 is consistent with this forecast, and 7 or more would point above it. Responses
# also deepen with time. In Part 1, 8 patients have a later scan, 3 of them two: 11 later 12-week changes, of which 9
# were further falls. By patient, 7 of the 8 lesions kept shrinking; only P02 grew. Without P11's week-24 scan, which
# came after the cutoff and has not yet been centrally reviewed, it is 8 of 10 changes. So 24-week rates may be higher
# than week-12 rates. With 40 to 60 patients, the chance scatter is small, and the observed rate will show where in the
# forecast's range (28% to 62%) the true rate lies.
#
# **Where the later-scan numbers come from.** The week-24 and week-36 values are in rows W24 and W36 of the ISSVA
# per-patient table (Sisk et al., ISSVA 2026, slide 7), except P11's week-24 value (-53%), which is from Relay's case
# study of P11 (*Vascular Anomalies Update*, May 2026, slide 20). This notebook types in the week-24 values only, so the
# cell below checks the count by patient (7 of 8); the 11 changes, with the week-36 values, are counted in the main
# report (Section 4b).

# %%
show_source("sisk_issva2026_s7_patient_table.jpg", "Sisk et al., ISSVA 2026, slide 7: per-patient table (rows W24 and W36: the later scans)")   # screenshot of the source

# %%
show_source("relay_may2026_s20_vignette_P11.jpg", "Relay, May 2026 update, slide 20: P11 case study (week-24 value -53%, after the cutoff)")   # screenshot of the source

# %%
# ---- Check: lesions with a week-24 scan that shrank further between week 12 and week 24 ------------------------------------
later = patients["W24"].notna()                                               # the 8 with a week-24 scan
shrank = (patients["W24"] < patients["W12"]) & later                          # further shrinkage by week 24
print(f"Week-24 scans: {later.sum()}; shrank further: {shrank.sum()} (all but "
      f"{', '.join(patients.loc[later & ~shrank, 'ID'])})")                  # the one that did not
assert later.sum() == 8 and shrank.sum() == 7                                 # stop the run if the counts in the text change

# %% [markdown]
# **What would change this view.** A once-daily rate of 60% or more on 9 or more patients would point to the all-arm curve
# (62%) and to the 300 mg arm's 6 of 6 being real; a rate below 25% would point to a flatter dose response than Part 1
# suggests. The once-daily patients' lesion sizes matter too: Relay has not yet said how large they are.

# %% [markdown]
# ## 6. Checks against the full analysis
#
# The full notebooks (version 35) compute the same quantities with more steps. These checks stop the run if this preview
# drifts from them.

# %%
# ---- Checks: the same numbers as the full analysis ---------------------------------------------------------------------------
assert abs(arm_level[100] - 1737.92) < 0.5 and abs(arm_level[300] - 4616.29) < 0.5 and abs(arm_level[400] - 5529.56) < 0.5   # arm levels as taken
assert abs(qd_fed.mean() - 3590.62) < 0.5 and round(equivalent_bid) == 212    # once daily's level and its twice-daily match
assert round(p_qd_fed.mean() * 100) == 45 and round(np.percentile(p_qd_fed, 10) * 100) == 28 and round(np.percentile(p_qd_fed, 90) * 100) == 62   # the forecast
assert round(p_100.mean() * 100) == 32 and round(p_300.mean() * 100) == 50   # the neighbours at the same lesions
assert abs(np.median(size_per_tenfold) - 0.25) < 0.02                         # the lesion-size effect
assert (round(p_400_taken.mean() * 100), round(p_400_full.mean() * 100)) == (53, 58)   # 400 mg at the same lesions (text under Figure 6)
assert round(arm_model_rate[100].mean()) == 30 and round(arm_model_rate[300].mean()) == 60 and round(arm_model_rate[400].mean()) == 56   # Figure 6
print("All checks passed: this preview matches the full analysis.")          # reached only if every check holds

# %% [markdown]
# ## Sources
#
# * Relay Therapeutics, *Vascular Anomalies Update*, May 2026 (day-15 PK, slide 11; dose intensity, slide 16; P11 case
#   study, slide 20)
#   ([PDF](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d)).
# * Sisk et al., ReInspire Part 1, ISSVA 2026 late-breaking presentation (per-patient table, slide 7).
# * Shen et al., single-dose PK in healthy volunteers, ACCP 2026, poster 704 (Figure 4 and Table 3).
# * Canaud et al., Alpelisib for treatment of patients with PIK3CA-related overgrowth spectrum (EPIK-P1), *Genetics in
#   Medicine* 2023 ([doi:10.1016/j.gim.2023.100969](https://doi.org/10.1016/j.gim.2023.100969)).
# * Singh et al., FDA approval summary: alpelisib for PROS, *Clinical Cancer Research* 2024
#   ([doi:10.1158/1078-0432.CCR-23-1270](https://doi.org/10.1158/1078-0432.CCR-23-1270)).
# * FDA multidisciplinary review of Vijoice, NDA 215039
#   ([PDF](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000MultidisciplineR.pdf)): Tables 7 and 21.
# * EPIK-P2 results, ClinicalTrials.gov [NCT04589650](https://clinicaltrials.gov/study/NCT04589650).
# * Relay management, conference transcripts (Jefferies and other investor conferences, 2026), and a broker note of 27
#   October 2026 on the expected once-daily cohort size.
#
# Screenshots of the key primary sources follow.

# %%
show_source("relay_may2026_s11_pk_day15.jpg", "Relay, May 2026 update, slide 11: day-15 plasma levels by dose")   # screenshot of the source

# %%
show_source("canaud_2023_genetmed_p4_epik_p1_12_of_32.jpg", "Canaud et al., Genet Med 2023 (EPIK-P1), p. 4: 12 of 32 responded at week 24 (7 of 23 children, 5 of 9 adults)")   # screenshot of the source

# %%
show_source("fda_review_p58_table7_by_age.jpg", "FDA review of Vijoice (NDA 215039), printed p. 58, Table 7: response at week 24 and starting lesion volume by age")   # screenshot of the source

# %%
show_source("fda_review_p93_table21_week12_week24.jpg", "FDA review of Vijoice, printed p. 93, Table 21: change in summed target lesion volume at weeks 12 and 24, by age")   # screenshot of the source

# %%
show_source("singh_2024_ccr_p11_table2_label_27pct.jpg", "Singh et al., Clin Cancer Res 2024, Table 2: the label's 10 of 37 (27%), confirmed responses")   # screenshot of the source

# %%
show_source("transcript_conference_2026-11_p12_wont_stay_100pct.jpg", "Investor conference, November 2026: the 300 mg arm's 100% 'won't stay at 100%'")   # screenshot of the source

# %%
show_source("broker_note_2026-10-27_p7_qd_cohort.jpg", "Broker note, 27 October 2026, p. 7: about 10 once-daily patients with an early scan at the update")   # screenshot of the source

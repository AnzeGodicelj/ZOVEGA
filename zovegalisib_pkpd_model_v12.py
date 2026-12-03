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
# # Zovegalisib (RLY-2608) in vascular anomalies: a streamlined PK/PD model (version 12)
#
# **Purpose.** Forecast what Relay will show at ASH on 14 December 2026 (abstract 878) for zovegalisib in PIK3CA-driven
# vascular anomalies, and put it next to alpelisib, the only approved drug. Everything is built from public summary
# data: slides, posters and the FDA review of alpelisib.
#
# **The argument in eight steps**
#
# | Section | Question | Short answer |
# |---|---|---|
# | 1 | What data are there? | 20 patients with an MRI (12 responders), blood levels on three twice-daily doses, one inhibition curve |
# | 2 | How much drug does 400 mg once daily give, and how soon? | About the same as 200 mg twice daily; just above Relay's IC80 line with food, below it without; steady state within about a week |
# | 3 | What share respond at week 12 on 400 mg once daily? | About 62% with food in this notebook's model (frozen forecast: 64%); about 49% fasted |
# | 4 | How many of the 32 Part 1 patients will have responded by the update? | About 20 at the first scan; about 22 confirmed |
# | 5 | Do side effects rise with exposure? Is once daily a sweet spot? | Dose reductions and high blood sugar rise with exposure; once daily sits between 100 and 300 mg twice daily |
# | 6 | How does it compare with alpelisib, on paper and in practice? | Similar to alpelisib's full dose on paper; far ahead of alpelisib as actually dosed and taken |
# | 7 | Does the model agree with what Relay says? What do investors ask? | Yes on every PK point; eleven investor questions answered |
# | 8 | Summary, sources and checks | One table of forecasts, one of sources |
#
# **How to read it.** Each section opens with plain text. Every statistical idea is first shown on a **toy example**
# with made-up numbers ("Toy" in the text, "(toy)" in chart titles), then applied to the real data. Code is written top
# to bottom with a comment on almost every line; there are only seven small functions. Every chart is a single figure,
# and every setting, including the look of the charts, sits in Section 0.
#
# **Sources.** Every data input is shown next to a **screenshot of the page it was read from**, with a link to the public
# document where one exists (Relay's investor site, its publications page, the FDA, ClinicalTrials.gov). Guggenheim notes
# and conference transcripts are cited by file and page. Section 0d writes the model out as equations, Section 0e lists
# where every parameter value comes from, and Section 8c collects all links. The screenshots live in the folder
# `sources/` and are embedded in the .ipynb and .html versions, so those open on their own.
#
# **Health warning.** Public summary data only. Every concentration was read off a slide image. Only 20 patients have
# an MRI, in three dose groups. Read every number as a range.

# %% [markdown]
# **The frozen forecast.** On 2 December 2026 a fuller version of this model (version 10, now the appendix) was frozen
# as the official prediction for 14 December. Those numbers stay as typed below. This streamlined notebook uses one
# model per step instead of a mix of models, so its numbers differ slightly; Section 8 puts the two side by side.

# %%
import pandas as pd                                                           # tables
FROZEN_FORECAST = pd.DataFrame([                                              # forecast, central value, 80% range
    ["Part 1: responders at the first scan (of 32)", 19.6, "17 to 22"],
    ["Part 1: ever responded by the update (of 32)", 25.1, "22 to 28"],
    ["Part 1: confirmed by the update (of 32)", 21.9, "19 to 25"],
    ["400 mg once daily with food: week-12 response chance (%)", 64.0, "50 to 77"],
    ["400 mg once daily: responders if 10 are evaluable", 6.4, "4 to 9"],
], columns=["forecast", "frozen value", "80% range"])
FROZEN_FORECAST                                                               # show it

# %% [markdown]
# **What changed from version 10 (version 11 and 12).** Version 12 adds source screenshots and links, the model
# written as equations (0d), a parameter-source table (0e), the build-up to steady state for every regimen (2f) and a
# measure-by-measure comparison of the doses (5c). Version 11: The fuller version mixed ten model views, simulated 600 PK "worlds", ran three
# competing models of later scans, and tested many assumptions that turned out to move results little. Those analyses
# are not lost: they are in the **appendix notebook** (version 10 in full). This notebook keeps one line of argument.
#
# | Removed here (still in the appendix) | Why |
# |---|---|
# | The mix of ten response models, four exposure "drivers", bell-curve fits and recalibration (appendix 4c-4i) | One simple model gives nearly the same answer and is easier to follow |
# | Four rebuilds of the once-daily day and 600 simulated PK "worlds" (appendix 2d, 3d, 4h) | The rebuilds agree within 7%; the main one is kept |
# | Three readings of "IC80" and tests of the curve's maximum (appendix 1f, 3a-3c, 3e, 4f) | Relay's own statements match the reading used here |
# | Plateau and stop-or-go models side by side, MRI error, case mix, data-cut timing (appendix 5, 6b-6e) | One middle model is kept; the rest moved results by under a patient or two |
# | Alpelisib potency per unit of free drug; mutation and diagnosis splits (appendix 7d, 7e) | Rests on cancer-derived potency numbers; small subgroups |
# | Minor side effects (headache, nausea, fatigue, diarrhea, appetite) | No bearing on the dose question |
# | Market-size arithmetic (appendix 12f) | Speculative |
# | Generation-by-generation comparisons and review responses (appendix top, 8, 9) | History, not analysis |

# %% [markdown]
# ## 0. Setup
#
# ### 0a. Libraries and model settings
#
# Every number the model assumes is set here, with a note on where it comes from. Change one and re-run.

# %%
# ---- Libraries ---------------------------------------------------------------------------------------------------------
import io                                   # lets us read a table typed in as text
import itertools                            # lists every combination of a few values (for the yes/no model's grid)
import numpy as np                          # arrays and maths
import matplotlib.pyplot as plt             # charts
from scipy.stats import norm                # the normal (bell-curve) distribution
from scipy.stats import beta as beta_dist   # the beta distribution (uncertainty about a percentage)
from scipy.stats import binom               # the binomial distribution (counts of responders out of n)
from scipy.optimize import curve_fit        # fits a curve to points
from IPython.display import display         # nicer table output in a notebook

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
DOSE_TAKEN = {100: 1.00, 300: 0.99, 400: 0.77}   # median share of the planned dose actually taken, by twice-daily arm (Relay)
DOSE_TAKEN_QD = 1.0                         # the same for 400 mg once daily (assumed: taken in full)

# ---- Response model (Section 3) -------------------------------------------------------------------------------------------
GRID_POINTS = 41                            # candidate values tried for each coefficient of the yes/no model
SLOPE_PRIOR = 1.5                           # yes/no model: how far from zero a slope may plausibly be (in scaled units)

# ---- Part 1 forecast (Section 4) -------------------------------------------------------------------------------------------
ARM_PRIOR = 3.0                             # extra "tickets" shared by all 20 patients when a new patient borrows a result
P_SCAN_DONE = 0.95                          # chance that a scheduled MRI is done and readable
CUT_WEEKS = (22, 30)                        # the data cut falls 22 to 30 weeks after the 15 April 2026 cutoff
PERSISTENCE = [0.75, 0.50, 0.50]            # each further 12-week change is this share of a borrowed change (slowing down)
OWN_HISTORY_WEIGHT = 0.5                    # how much a patient's own last change counts, against a borrowed one
P_STOPPED_SHRINKING = 0.2                   # chance that a lesion has stopped changing for good (1 of the 8 followed did)
STOP_TREATMENT = 0.03                       # chance per 12 weeks that a patient stops treatment for good
P11_CONFIRMED = 0.95                        # chance that central review confirms P11's week-24 case-study value

# ---- Side effects (Section 5) -------------------------------------------------------------------------------------------------
SAFETY_PATIENTS = {100: 11, 300: 11, 400: 10}   # patients in the side-effect table, by twice-daily arm
NET_BENEFIT_WEIGHT = 1.0                    # in the net benefit, one dose reduction counts as much as this many responses

# ---- Alpelisib in practice (Section 6) and the regulatory bar (Section 7) -------------------------------------------------------
ADULT_SHARE = 1 / 3                         # share of Vijoice prescriptions written for adults (not public; EPIK-P1: 18 of 57)
ADULT_SHARE_TESTS = [0.25, 1 / 3, 0.5]      # other guesses tried for that share
VIJOICE_PRICE = 32500.0                     # list price of one 28-day Vijoice pack ($), used only to check the prescription data
RECENT_MONTHS = 12                          # months of prescription data averaged for "today"
REGULATORY_BAR = 0.15                       # the lower end of the confidence interval must clear this response rate
CI_LEVEL = 0.95                             # confidence level of that interval

# %% [markdown]
# ### 0b. Plot style: one block controls every chart
#
# | Setting | What it does | Other choices |
# |---|---|---|
# | `FIG_WIDTH`, `FIG_HEIGHT`, `FIG_DPI` | Size and sharpness of each chart | 6 x 3.5 (compact) or 10 x 5.5 (slides); DPI 72 (fast) to 300 (print) |
# | `FONT_FAMILY`, `FONT_SIZE`, `TITLE_SIZE`, `NOTE_SIZE` | Typeface and text sizes | `"serif"` or a named font; 8 / 10 / 7 (dense) or 12 / 14 / 11 (slides) |
# | `TITLE_WEIGHT`, `TITLE_SIDE` | Title thickness and position | `"normal"`; `"center"` |
# | `LINE_WIDTH`, `THIN_LINE`, `REFERENCE_STYLE` | Data lines, reference lines and their dash pattern | 1 to 3; 0.5 to 1.5; `":"` dotted or `"-."` |
# | `MARKER`, `MARKER_SIZE`, `MARKER_EDGE`, `MARKER_EDGE_WIDTH` | Marker shape, size and the ring that keeps overlapping markers apart | `"s"`, `"^"`, `"D"`; 4 to 10; `"none"` |
# | `BAR_SIZE`, `BAND_ALPHA`, `THIN_ALPHA` | Bar thickness; opacity of shaded ranges and of many thin lines | 0.4 to 0.9; 0.1 to 0.4 |
# | `GRID_ON`, `GRID_COLOR`, `FRAME_COLOR`, `SHOW_TOP_RIGHT_FRAME`, `LEGEND_BOX` | Gridlines, axis lines, closed box, legend frame | `False`; any grey; `True`; `True` |
# | `COLOR_ARM` | One colour per twice-daily arm, light to dark with dose | any three colours that darken with dose |
# | `BLUE`, `ORANGE`, `AQUA`, `GREY` | Series colours (a colour-blind-safe set) and a background grey | Okabe-Ito `"#0072B2"`, `"#D55E00"`, `"#009E73"` |
# | `COLOR_ZOVEGA`, `COLOR_ALPELISIB`, `COLOR_QD_FED`, `COLOR_QD_FASTED` | Which colour each recurring idea uses | swap freely |
# | `COLOR_VIJOICE_DOSE`, `COLOR_NEW_START`, `COLOR_REFILL` | Alpelisib tablet strengths (light to dark) and new against repeat prescriptions | any single-hue light-to-dark set |
#
# Each chart cell starts with a comment: what the chart shows, why that chart type, and what else would work.

# %%
# ---- Size, text and lines ------------------------------------------------------------------------------------------------
FIG_WIDTH, FIG_HEIGHT, FIG_DPI = 8.0, 4.5, 110   # chart size in inches, and dots per inch
FONT_FAMILY, FONT_SIZE = "sans-serif", 10   # typeface, and size of tick labels and legends
TITLE_SIZE, TITLE_WEIGHT, TITLE_SIDE = 12, "bold", "left"   # chart titles
NOTE_SIZE = 9                               # small labels inside charts
LINE_WIDTH, THIN_LINE = 2.0, 1.0            # data lines; reference lines
REFERENCE_STYLE = "--"                      # dash pattern of reference lines
MARKER, MARKER_SIZE = "o", 7                # marker shape and size
MARKER_EDGE, MARKER_EDGE_WIDTH = "white", 1.5   # ring around markers
BAR_SIZE = 0.6                              # bar thickness as a share of its slot
BAND_ALPHA, THIN_ALPHA = 0.20, 0.25         # opacity of shaded ranges; of many thin lines
GRID_ON, GRID_COLOR = True, "#e7e7e7"       # light gridlines
FRAME_COLOR, SHOW_TOP_RIGHT_FRAME = "#c2c2c2", False   # axis lines; closed box or not
LEGEND_BOX = False                          # frame around legends

# ---- Colours ---------------------------------------------------------------------------------------------------------------
COLOR_ARM = {100: "#84b9f3", 300: "#2370cd", 400: "#0e3d7e"}   # twice-daily arms: light, mid, dark blue
BLUE, ORANGE, AQUA, GREY = "#257de0", "#f47230", "#00b894", "#8a8a8a"   # series colours and a background grey
INK, INK_SOFT = "#191919", "#666666"        # main and secondary text
COLOR_ZOVEGA, COLOR_ALPELISIB = BLUE, ORANGE   # the two drugs
COLOR_QD_FED, COLOR_QD_FASTED = ORANGE, AQUA   # 400 mg once daily with food / fasted
COLOR_VIJOICE_DOSE = {50: "#fdd0a2", 125: "#fd8d3c", 250: "#a63603"}   # alpelisib tablet strengths, light to dark
COLOR_NEW_START, COLOR_REFILL = ORANGE, "#fdd0a2"   # new-to-brand and repeat prescriptions

# ---- Hand the settings to matplotlib (no need to edit below this line) ---------------------------------------------------
plt.rcParams.update({
    "figure.figsize": (FIG_WIDTH, FIG_HEIGHT), "figure.dpi": FIG_DPI, "figure.facecolor": "white",   # size, sharpness, page
    "axes.facecolor": "white", "font.family": FONT_FAMILY, "font.size": FONT_SIZE,                  # plot area and text
    "axes.titlesize": TITLE_SIZE, "axes.titleweight": TITLE_WEIGHT, "axes.titlelocation": TITLE_SIDE,   # titles
    "axes.edgecolor": FRAME_COLOR, "axes.spines.top": SHOW_TOP_RIGHT_FRAME, "axes.spines.right": SHOW_TOP_RIGHT_FRAME,   # frame
    "axes.grid": GRID_ON, "grid.color": GRID_COLOR, "axes.axisbelow": True,                         # gridlines behind data
    "axes.labelcolor": INK_SOFT, "xtick.color": INK_SOFT, "ytick.color": INK_SOFT,                  # axis text colour
    "legend.frameon": LEGEND_BOX, "figure.constrained_layout.use": True, "figure.max_open_warning": 0,   # legends, margins
    "lines.linewidth": LINE_WIDTH, "lines.markersize": MARKER_SIZE,                                 # lines and markers
    "lines.markeredgecolor": MARKER_EDGE, "lines.markeredgewidth": MARKER_EDGE_WIDTH,
})
pd.set_option("display.width", 220)         # wide tables
pd.set_option("display.max_columns", 30)    # show all columns
pd.set_option("display.max_colwidth", 110)  # show long text in full

# %% [markdown]
# ### 0c. The model at a glance
#
# The model is a chain. Each link is built from published numbers, and each feeds the next:
#
# 1. **Measured blood levels** on 100, 300 and 400 mg twice daily (Relay, day 15, with food).
# 2. **A day on 400 mg once daily**, rebuilt from the 400 mg twice-daily curve (half the daily dose, same drug).
# 3. **200 virtual patients**, each running higher or lower than average, to see how many stay above IC80.
# 4. **A yes/no response model**: the chance of a week-12 response rises with the average blood level (and is a little
#    higher for small lesions), fitted to the 20 scanned patients.
# 5. **Forecasts**: once-daily response, the 32 Part 1 patients, side effects, and comparisons with alpelisib.

# %%
# ---- PLOT 0.1: the model as a chain of five blocks -----------------------------------------------------------------------
# What it shows: the five links of the model and the data feeding each one.
# Chart type: a simple box-and-arrow diagram drawn with text boxes. Alternatives: a table (the list above).
blocks = ["Measured blood\nlevels, twice\ndaily (3 doses)", "Rebuilt day on\n400 mg once\ndaily", "200 virtual\npatients\n(30% spread)",
          "Yes/no response\nmodel (20\nscanned patients)", "Forecasts:\nonce daily, Part 1,\nside effects, alpelisib"]   # box texts
sources = ["Relay slide,\nday 15, fed", "Volunteer curve\nfor the late hours", "Spread seen in\ncancer patients", "MRI waterfall,\nISSVA 2026", "FDA review, IQVIA,\nRelay transcripts"]   # data under each box
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 0.75))                # one chart, a little shorter
for i, (text, source) in enumerate(zip(blocks, sources)):                     # one box per block
    ax.text(i, 0.6, text, ha="center", va="center", fontsize=NOTE_SIZE, color=INK,
            bbox={"boxstyle": "round,pad=0.5", "facecolor": "#eaf2fc", "edgecolor": BLUE})   # the box
    ax.text(i, 0.05, source, ha="center", va="center", fontsize=NOTE_SIZE - 1, color=INK_SOFT)   # its data source underneath
    if i < len(blocks) - 1:                                                   # an arrow to the next box
        ax.annotate("", xy=(i + 0.62, 0.6), xytext=(i + 0.38, 0.6), arrowprops={"arrowstyle": "->", "color": INK_SOFT})
ax.set_xlim(-0.6, len(blocks) - 0.4)                                          # room for the outer boxes
ax.set_ylim(-0.25, 1.0)                                                       # room for the sources line
ax.axis("off")                                                                # no axes for a diagram
ax.set_title("The model as a chain: each block feeds the next")               # chart title
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 0d. The model written as equations
#
# The model is a chain of nine steps. Each is written below with its symbols; Section 0e says where every number
# comes from.
#
# **Step 1. The measured twice-daily day.** For each arm (100, 300, 400 mg twice daily) Relay published the mean plasma
# level $C_{\text{arm}}(t)$ at 0, 1, 2, 4, 6, 8 and 12 hours after the morning dose on day 15. In between, straight lines;
# the evening dose repeats the morning pattern:
#
# $$C_{\text{arm}}(t + 12) = C_{\text{arm}}(t).$$
#
# **Step 2. The shape of one dose (volunteers).** $g(t)$ is the mean level after one dose in healthy volunteers,
# joined by straight lines on a log scale, and after the last sample (144 h) continued as a straight decline:
#
# $$g(t) = g(144)\, e^{-k (t - 144)}, \qquad k = \frac{\ln 2}{t_{1/2}}.$$
#
# Only the *shape* of $g$ is used (how fast a dose rises and fades), never its level.
#
# **Step 3. Repeated doses add up (superposition).** If the body handles each dose independently (linear PK), the level
# after doses every $\tau$ hours is the sum of what is left of each dose. After $N$ doses, and at steady state:
#
# $$C_N(t) = \sum_{n=0}^{N-1} D\, g(t - n\tau) \quad (t \ge n\tau), \qquad C_{ss}(t) = \sum_{n=0}^{\infty} D\, g(t + n\tau).$$
#
# With a half-life $t_{1/2}$, the share of steady state reached after $N$ doses is about $1 - 2^{-N\tau / t_{1/2}}$.
#
# **Step 4. Once daily rebuilt from twice daily.** On 400 mg twice daily, the level at hour $t$ (0 to 12) is the newest
# dose plus the leftover $L(t)$ of the dose 12 hours earlier. With $f(t)$ the volunteers' fade from hour 12 to hour
# $12 + t$ (once-daily steady state) and $f_{24}$ its value at hour 24:
#
# $$L(t) = \frac{C_{400}(0)}{1 + f_{24}}\, f(t), \qquad
# C_{\text{QD}}(t) = \begin{cases} C_{400}(t) - L(t) & 0 \le t < 12 \\ L(t - 12) & 12 \le t < 24 \end{cases}$$
#
# By construction the once-daily average is exactly half the twice-daily average: $\bar C_{\text{QD}} = \tfrac{1}{2}\bar C_{400}$.
#
# **Step 5. Food, dose taken, and patient-to-patient spread.**
#
# $$C_{\text{fasted}}(t) = \frac{C_{\text{fed}}(t)}{F}, \qquad C_{\text{arm, taken}}(t) = r_{\text{arm}}\, C_{\text{arm}}(t), \qquad
# C_i(t) = m_i\, C(t), \;\; \ln m_i \sim \mathcal{N}\!\left(-\tfrac{\sigma^2}{2}, \sigma^2\right), \;\; \sigma^2 = \ln(1 + \text{CV}^2).$$
#
# **Exposure summaries** used later: the daily average $\bar C = \frac{1}{24}\int_0^{24} C(t)\,dt$; the area under the
# curve $AUC_{24} = 24\,\bar C$; hours above IC80 $H_{80} = \int_0^{24} \mathbf{1}[C(t) > IC_{80}]\,dt$.
#
# **Step 6. Target inhibition (PD).** The share of the PI3K pathway (pAKT) switched off at level $C$:
#
# $$I(C) = I_{\max} \frac{C}{C + EC_{50}}, \qquad \frac{I(C)}{I_{\max}} = \frac{C}{C + IC_{50}}.$$
#
# 80% of the maximum is reached when $C / (C + IC_{50}) = 0.8$, that is at $C = 4\, IC_{50}$: Relay's IC80 line
# (2,980 ng/mL) is exactly four times its IC50 line (745 ng/mL).
#
# **Step 7. Response (the PK/PD link).** The chance that patient $j$ responds at week 12 is an S-curve of the log daily
# average level and the log lesion volume $V_j$:
#
# $$P(\text{response}_j) = \frac{1}{1 + e^{-(a + b\, z_C + c\, z_V)}}, \qquad z_C = \frac{\ln \bar C - \mu_C}{s_C}, \;\; z_V = \frac{\log_{10} V_j - \mu_V}{s_V}.$$
#
# The coefficients are not fixed numbers but weighted candidates: every $(a, b, c)$ on a grid of 41 values from -4 to 4
# gets the weight
#
# $$w(a, b, c) \propto \prod_{j=1}^{20} p_j^{\,y_j} (1 - p_j)^{1 - y_j} \times \exp\!\left(-\frac{b^2 + c^2}{2 \cdot 1.5^2}\right),$$
#
# where $y_j = 1$ for a responder. The once-daily forecast averages over the 20 lesion sizes,
# $\hat p_{\text{QD}} = \frac{1}{20}\sum_j P(\bar C_{\text{QD}}, V_j)$, once per drawn $(a, b, c)$; responders out of $n$
# are then $R \sim \text{Binomial}(n, \hat p_{\text{QD}})$.
#
# **Step 8. Side effects and net benefit.** The same S-curve with one input (the arm's full-dose average level), fitted
# separately to each side effect; net benefit $= P(\text{response}) - w \cdot P(\text{dose reduction})$.
#
# **Step 9. The 32 Part 1 patients.** A new patient in an arm borrows a known week-12 result with probabilities
# $\pi \sim \text{Dirichlet}(\mathbf{1}_{\text{arm}} + 3/20)$. Later scans move the log volume by
# $\rho_k\,[\,\omega\,\Delta_{\text{own}} + (1 - \omega)\,\Delta_{\text{borrowed}}\,]$, with $\rho = (0.75, 0.5, 0.5)$,
# $\omega = 0.5$, and no change at all for the 20% of lesions that have stopped.

# %% [markdown]
# ### 0e. Where every parameter value comes from
#
# | Symbol | Meaning | Value | Where it comes from | Screenshot in |
# |---|---|---|---|---|
# | $C_{100}, C_{300}, C_{400}$ | Mean day-15 levels, twice daily, with food | table in 1c | Read off Relay's PK chart ([May 2026 deck](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d), slide 11) | 1c |
# | $r_{\text{arm}}$ | Share of the dose actually taken | 100%, 99%, 77% | Median relative dose intensity (same deck, slide 16) | 5a |
# | $g(t)$, $t_{1/2}$ | Shape of one dose; half-life | 23.6 h; peak at 4 h | Single 600 mg dose in 8 volunteers ([Shen, ACCP 2026](https://relaytx.com/wp-content/uploads/2026/09/ACCP-2026_Shen_Zovega-Poster_FINAL_22sept2026.pdf), Fig. 4, Table 3) | 1d |
# | $F$ | Food effect | 1.5 | 600 mg twice daily fasted gives the same exposure as 400 mg fed ([Varkaris, ESMO TAT 2026](https://relaytx.com/wp-content/uploads/2026/03/Pres-90O_Varkaris-ESMO-TAT-2026_12mar2026_FINALr.pdf), slide 5; Barclays, Mar 2026) | 2b |
# | CV | Patient-to-patient spread | 30% | SD / mean on the day-15 chart is 24-34% (slide 11; computed in 1c) | 1c |
# | $I_{\max}$, $EC_{50}$ | Inhibition curve | 88.8%, 711 ng/mL | Fitted to Relay's curve of patient plasma on mutant cells ([Varkaris, AACR 2023](https://relaytx.com/wp-content/uploads/2023/04/Varkaris-AACR-2023-RLY-2608_vPRESENT_17april2023.pdf), slide 10) | 1e |
# | $IC_{50}$, $IC_{80}$ | Relay's reference lines | 745, 2,980 ng/mL | Dashed lines on the 2026 PK charts (May 2026 deck slide 11; ESMO 2026 slide 5) | 1c, 2b |
# | $y_j$, $V_j$ | Week-12 response, lesion volume, later scans | table in 1a | Per-patient table under the waterfall ([Sisk, ISSVA 2026](https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf), slide 7); P08 and P11 at week 24 from the vignettes (May 2026 deck, slides 18, 20) | 1a |
# | Arm sizes | Patients randomised per arm | 11, 11, 10 | Demographics (May 2026 deck, slide 10) | 1b |
# | Side-effect counts | Events and dose reductions by arm | table in 5a | May 2026 deck, slide 16 | 5a |
# | Pre-diabetes | Pre-diabetic at the start | 1, 6, 1 | Slide 10; GS note 19 May 2026, p. 4 | 5a |
# | $a, b, c$ grid; slope prior | Response-model candidates and their mild preference | -4 to 4, 41 values; 1.5 | Modelling choice (keeps 20 patients from giving extreme curves) | none |
# | $\pi$ extra tickets | Borrowing across arms | 3 | Modelling choice (so 6 of 6 is not treated as certain) | none |
# | $\rho$, $\omega$, stopped share | Later-scan rules | 0.75/0.5/0.5; 0.5; 20% | Modelling choices guided by the 11 observed 12-week changes (one of 8 followed lesions grew) | 4b |
# | Data cut, scans, stopping | Follow-up assumptions | 22-30 weeks; 95%; 3% per 12 weeks | Modelling choices; no patient stopped for side effects (slide 16) | none |
# | Alpelisib inputs | By-age responses and lesion volumes; dose changes; stops; time on drug | see 6a-6e | [FDA review of Vijoice](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000MultidisciplineR.pdf) (printed pp. 52, 56, 58, 78, 90, 123); GS initiation p. 45; GS note 12 Mar 2026 pp. 6, 7, 15 | 6a-6e |


# %% [markdown]
# ## 1. Data
#
# ### 1a. The 20 patients with an MRI by the 15 April 2026 cutoff
#
# Part 1 of ReInspire randomised 32 patients aged 12 and over to 100, 300 or 400 mg twice daily, with food. By the
# cutoff, 20 had at least one MRI. Below is one row per bar of Relay's waterfall slide (ISSVA 2026). A **response** is a
# lesion volume at least 20% below its starting volume.
#
# * Columns: `dose_BID` (mg twice daily), `baseline_L` (starting lesion volume, litres), `W12`, `W24`, `W36` (% change at
#   weeks 12, 24, 36), `mutation` (K = kinase domain, NK = other, Unk = none documented).
# * **P06** crossed the 20% line at its next scan, just after the cutoff (depth not published).
# * **P11**'s week-24 value (-53%) comes from a case-study slide, not yet confirmed by central review.

# %% [markdown]
# **Source.** The per-patient table under Relay's waterfall: Sisk et al., ISSVA World Congress 2026, late-breaking
# abstract 488, slide 7 ([PDF on relaytx.com](https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf)). One column per patient: diagnosis, mutation, prior
# alpelisib/sirolimus, baseline volume (L), % change at weeks 12, 24 and 36, best response.
#
# ![Sisk, ISSVA 2026, slide 7: per-patient table](sources/sisk_issva2026_s7_patient_table.jpg)
#
# The same waterfall in Relay's investor deck, *Vascular Anomalies Update*, May 2026, slide 12
# ([PDF on Relay's investor site](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d)):
#
# ![Relay, Vascular Anomalies Update, May 2026, slide 12](sources/relay_may2026_s12_waterfall.jpg)
#
# P11's week-24 value (-53%) comes from the patient vignette on slide 20 of the same deck:
#
# ![Relay, May 2026 deck, slide 20: P11 vignette](sources/relay_may2026_s20_vignette_P11.jpg)

# %%
# ---- The patient table, typed in (blank = no scan yet) -------------------------------------------------------------------
patient_text = """ID,dose_BID,diagnosis,mutation,baseline_L,W12,W24,W36
P01,100,LM,NK,0.4,6.3,,
P02,100,PROS,NK,5.4,-2.5,3.5,8.9
P03,400,VeM,NK,0.5,-3.5,,
P04,400,PROS,NK,0.9,-6.4,,
P05,400,PROS,Unk,1.2,-15.9,,
P06,100,PROS,K,0.4,-18.2,,
P07,100,PROS,Unk,0.8,-1.4,-19.5,
P08,100,PROS,NK,18.0,-12.7,-19.8,
P09,300,PROS,NK,3.4,-20.7,,
P10,100,PROS,K,0.9,-21.8,,
P11,300,LM,NK,0.2,-31.4,-53.0,
P12,400,PROS,Unk,2.7,-36.7,,
P13,100,PROS,K,0.4,-38.1,,
P14,300,PROS,NK,1.0,-41.0,,
P15,400,PROS,K,1.2,-53.7,,
P16,400,PROS,NK,0.1,-44.1,-54.2,
P17,300,PROS,NK,0.2,-49.0,-55.5,
P18,400,PROS,NK,0.3,-50.7,-54.4,-61.2
P19,300,LM,K,0.1,-69.3,,
P20,300,LM,Unk,0.1,-70.9,-75.6,-85.0
"""
patients = pd.read_csv(io.StringIO(patient_text))                             # turn the text into a table
N_KNOWN = len(patients)                                                       # 20 patients with at least one scan
ARMS = [100, 300, 400]                                                        # the three dose arms (mg twice daily)
arm_of_patient = patients["dose_BID"].values                                  # each patient's arm
week12_response = (patients["W12"] <= -20).values                             # True for a week-12 responder
observed_responders = int(week12_response.sum())                              # 12 of 20
display(patients.fillna(""))                                                  # show the table
by_arm = {arm: (int(week12_response[arm_of_patient == arm].sum()), int(np.sum(arm_of_patient == arm))) for arm in ARMS}   # (responders, patients)
print("Week-12 responders by arm:", {f"{arm} mg": f"{r} of {n}" for arm, (r, n) in by_arm.items()})
assert [r for r, n in by_arm.values()] == [2, 6, 4] and observed_responders == 12   # matches the slide

# %%
# ---- PLOT 1.1: best lesion change so far, one bar per patient ("waterfall") -----------------------------------------------
# What it shows: how far each lesion had shrunk at its best scan by the cutoff. Bars reaching the dashed line are responses.
# Chart type: vertical bars coloured by dose arm. Alternatives: sort the bars by arm; dots instead of bars.
best_change = patients[["W12", "W24", "W36"]].min(axis=1).values             # most negative change seen so far
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for arm in ARMS:                                                              # one arm at a time, so each gets a legend entry
    in_arm = arm_of_patient == arm                                            # patients in this arm
    ax.bar(np.arange(N_KNOWN)[in_arm], best_change[in_arm], width=BAR_SIZE, color=COLOR_ARM[arm], label=f"{arm} mg BID")
ax.axhline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response threshold
ax.set_xticks(np.arange(N_KNOWN))                                             # one tick per patient
ax.set_xticklabels(patients["ID"], rotation=90)                               # patient labels
ax.set_ylim(-90, 12)                                                          # room above zero
ax.set_ylabel("Best change in lesion volume (%)")                             # y-axis title
ax.set_title("12 of 20 patients responded by week 12 (dashed line = -20%)")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="lower left")                                                   # arm colours
plt.show()                                                                    # draw the chart

# %% [markdown]
# The arms responded 2 of 7, 6 of 6 and 4 of 7. Relay puts the 400 mg arm's weaker result down to dose interruptions:
# its patients took a median 77% of their doses, against 99% at 300 mg.
#
# Lesion size matters a little: small lesions shrank more, and the 300 mg arm happened to have small lesions.

# %%
# ---- PLOT 1.2: does lesion size matter? ------------------------------------------------------------------------------------
# What it shows: starting lesion volume (log scale) against week-12 change. Small lesions tend to shrink more.
# Chart type: scatter. Alternatives: average shrinkage for small, medium and large lesions as bars.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for arm in ARMS:                                                              # one colour per arm
    in_arm = arm_of_patient == arm                                            # patients in this arm
    ax.plot(patients["baseline_L"][in_arm], patients["W12"][in_arm], MARKER, color=COLOR_ARM[arm], label=f"{arm} mg BID")
ax.axhline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response threshold
ax.set_xscale("log")                                                          # volumes span 0.1 to 18 litres
ax.set_xlabel("Lesion volume at the start (litres, log scale)")               # x-axis title
ax.set_ylabel("Change at week 12 (%)")                                        # y-axis title
ax.set_title("Smaller lesions shrank more by week 12")                        # chart title
ax.legend(loc="upper left")                                                   # arm colours
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 1b. The 12 patients not yet scanned at the cutoff
#
# 11, 11 and 10 patients were randomised to the three arms. Subtracting the 20 above leaves 4, 5 and 3 patients whose
# first scan came after the cutoff. Nothing else is known about them individually.
#
# **Source.** Arm sizes and demographics: Relay, *Vascular Anomalies Update*, May 2026, slide 10 ([PDF](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d)).
#
# ![Relay, May 2026 deck, slide 10: demographics](sources/relay_may2026_s10_demographics.jpg)

# %%
ARM_SIZE = {100: 11, 300: 11, 400: 10}                                        # patients randomised to each arm
new_arms = np.array([arm for arm in ARMS for _ in range(ARM_SIZE[arm] - by_arm[arm][1])])   # arm of each of the 12 new patients
N_NEW, N_ALL = len(new_arms), N_KNOWN + len(new_arms)                         # 12 new, 32 in all
print("New patients per arm:", {arm: int(np.sum(new_arms == arm)) for arm in ARMS})
assert [int(np.sum(new_arms == arm)) for arm in ARMS] == [4, 5, 3]            # 4, 5 and 3

# %% [markdown]
# ### 1c. Blood levels on twice-daily dosing (day 15, with food)
#
# Mean plasma level and its standard deviation over one 12-hour dosing interval, by arm (Relay, 19 May 2026 deck,
# slide 11, read off the chart). PK was measured in 6, 6 and 7 patients. The 12-hour value repeats the 0-hour value.
#
# **Source.** Relay, *Vascular Anomalies Update*, May 2026, slide 11 ([PDF](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d)). The dashed lines are Relay's IC80
# (upper) and IC50 (lower).
#
# ![Relay, May 2026 deck, slide 11: day-15 PK by dose](sources/relay_may2026_s11_pk_day15.jpg)

# %%
pk_hours = np.array([0, 1, 2, 4, 6, 8, 12], dtype=float)                      # hours after the morning dose
pk_means = {                                                                  # mean level (ng/mL) at those hours, by arm
    100: np.array([1720, 1560, 1810, 1930, 1720, 1660, 1720], dtype=float),
    300: np.array([4800, 4240, 4650, 5320, 4510, 4360, 4800], dtype=float),
    400: np.array([7100, 6750, 6730, 7750, 6940, 7400, 7100], dtype=float),
}
pk_sd = {                                                                     # one standard deviation above the mean (ng/mL)
    100: np.array([500, 580, 420, 600, 520, 600, 500], dtype=float),
    300: np.array([1080, 870, 1040, 1580, 1120, 1060, 1080], dtype=float),
    400: np.array([2510, 2060, 2180, 2700, 2570, 2370, 2510], dtype=float),
}
display(pd.DataFrame(pk_means, index=pd.Index(pk_hours, name="hour")).T)      # show the means
spread_ratio = {arm: np.mean(pk_sd[arm] / pk_means[arm]) for arm in ARMS}   # standard deviation / mean, averaged over the hours
print("SD / mean on the slide (patient-to-patient spread):", {f"{arm} mg": f"{v:.0%}" for arm, v in spread_ratio.items()}, f"-> CV_EXPOSURE = {CV_EXPOSURE:.0%}")

# %%
# ---- PLOT 1.3: measured levels on twice-daily dosing -------------------------------------------------------------------------
# What it shows: mean level in each arm over 12 hours; each bar reaches one standard deviation above the mean. The curves
# are nearly flat: zovegalisib's level hardly moves between doses.
# Chart type: lines with one-sided error bars (as on the slide). Alternatives: shaded bands (ax.fill_between).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for arm in ARMS:                                                              # one line per arm
    ax.errorbar(pk_hours, pk_means[arm], yerr=[np.zeros(len(pk_hours)), pk_sd[arm]], marker=MARKER, color=COLOR_ARM[arm],
                capsize=3, elinewidth=THIN_LINE, label=f"{arm} mg BID")       # mean with a bar one SD above
for level, name in [(IC80, "IC80"), (IC50, "IC50")]:                          # Relay's two reference lines
    ax.axhline(level, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)
    ax.text(12.25, level, name, color=INK_SOFT, fontsize=NOTE_SIZE, va="center")
ax.set_xlim(-0.4, 12.2)                                                       # one dosing interval
ax.set_ylim(0, 11500)                                                         # room for the legend
ax.set_xticks(np.arange(0, 13, 2))                                            # a tick every 2 hours
ax.set_xlabel("Hours after the morning dose (day 15, with food)")             # x-axis title
ax.set_ylabel("Plasma level (ng/mL), mean + SD")                              # y-axis title
ax.set_title("Measured blood levels on twice-daily dosing")                   # chart title
ax.legend(loc="upper center", ncol=3)                                         # arm colours
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 1d. One dose in healthy volunteers (used only for the shape of the late hours)
#
# The patient data stop at 12 hours. A once-daily day also needs hours 12 to 24, where the lowest level (the
# **trough**) falls. That shape comes from a single 600 mg dose in 8 healthy volunteers (Shen et al., ACCP 2026
# poster 704). Only the shape is used, never the level.
#
# **Source.** Shen et al., ACCP 2026, poster 704 ([PDF on relaytx.com](https://relaytx.com/wp-content/uploads/2026/09/ACCP-2026_Shen_Zovega-Poster_FINAL_22sept2026.pdf)): Figure 4 (mean level after one 600 mg
# dose, log scale) and Table 3 (half-life 23.6 h, peak at 4 h).
#
# ![Shen, ACCP 2026: Figure 4 and Table 3](sources/shen_accp2026_fig4_table3_volunteer_pk.jpg)

# %%
hv_hours = np.array([1, 2, 3, 4, 5, 6, 7, 8, 12, 24, 48, 72, 96, 120, 144], dtype=float)   # hours after the dose
hv_conc = np.array([48, 241, 347, 417, 361, 328, 306, 289, 256, 247, 149, 77, 38.9, 19.0, 8.8])   # mean ng/mL
print(f"Volunteers: the level at 24 hours is {hv_conc[9] / hv_conc[8]:.0%} of the level at 12 hours")

# %% [markdown]
# ### 1e. What "IC80" means
#
# Relay's slides draw an "IC80" line at 2,980 ng/mL and an "IC50" line at 745 ng/mL. Both come from one curve: how
# strongly patients' plasma switched off the PI3K pathway (pAKT) in mutant cells (AACR 2023, slide 10).
#
# **Toy example: a curve that levels off.** Many drug effects follow *effect = maximum x level / (level + EC50)*, where
# EC50 is the level giving half the maximum. With a maximum of 100% and EC50 = 1: level 1 gives 50%, level 4 gives 80%,
# level 9 gives 90%. Each extra step of effect needs a much bigger rise in level. So "IC80" (80% of the maximum) sits at
# exactly four times "IC50", which is what Relay's two lines show (4 x 745 = 2,980).
#
# The real curve levels off at about 89%, not 100%. So IC80 means **80% of the maximum, about 71% in absolute terms**.
#
# **Source.** Varkaris et al., AACR 2023, slide 10 ([PDF on relaytx.com](https://relaytx.com/wp-content/uploads/2023/04/Varkaris-AACR-2023-RLY-2608_vPRESENT_17april2023.pdf)): patients' plasma (taken before the
# next dose) added to PIK3CA-mutant cancer cells. The blue fitted line is what was read off; note the slide's own dashed
# line marks 80% *absolute* inhibition, while Relay's 2026 IC80 line (2,980 ng/mL) corresponds to 80% *of the maximum*.
#
# ![Varkaris, AACR 2023, slide 10: inhibition curve](sources/varkaris_aacr2023_s10_inhibition_curve.jpg)

# %%
# ---- Toy example in code ------------------------------------------------------------------------------------------------------
toy_levels = np.array([1.0, 4.0, 9.0])                                        # three levels, in units of EC50
print("Toy: effect at levels 1, 4, 9 =", np.round(100 * toy_levels / (toy_levels + 1.0)), "% (maximum 100%, EC50 = 1)")


def emax_curve(level, maximum, half_level):
    """The levelling-off curve: effect at a drug level, given the maximum effect and the level giving half of it."""
    return maximum * level / (level + half_level)


# ---- The real curve: points read off the slide's fitted line (plasma level in ng/mL, inhibition in %) ---------------------
human_level = np.array([250, 500, 750, 1000, 1500, 2000, 3000, 4000, 5000, 6000, 8000, 10000, 11500], dtype=float)
human_inhibition = np.array([23.2, 36.8, 45.5, 52.0, 60.3, 65.2, 71.6, 75.4, 77.8, 79.4, 81.5, 83.0, 83.7])
(HUMAN_MAX, HUMAN_EC50), _ = curve_fit(emax_curve, human_level, human_inhibition, p0=[90.0, 700.0])   # fit the curve
print(f"Fitted curve: maximum {HUMAN_MAX:.1f}%, half-maximal level {HUMAN_EC50:,.0f} ng/mL; "
      f"80% of the maximum is reached at {4 * HUMAN_EC50:,.0f} ng/mL (Relay's IC80 line: {IC80:,.0f}), "
      f"which is {0.8 * HUMAN_MAX:.0f}% absolute inhibition")

# %%
# ---- PLOT 1.4: the inhibition curve, with IC50 and IC80 ---------------------------------------------------------------------
# What it shows: the fitted curve, the points read off the slide, the maximum, and where 50% and 80% of the maximum fall.
# Chart type: a line with markers and reference lines. Alternatives: a log x-axis to spread out the low levels.
smooth_level = np.linspace(1, 12000, 400)                                     # a fine grid of levels
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(smooth_level, emax_curve(smooth_level, HUMAN_MAX, HUMAN_EC50), color=BLUE, label="Fitted curve")   # the fit
ax.plot(human_level, human_inhibition, MARKER, color=INK, markersize=MARKER_SIZE - 2, label="Read off the slide")   # the readings
ax.axhline(HUMAN_MAX, color=GREY, linestyle=":", linewidth=THIN_LINE)         # the maximum
ax.text(11900, HUMAN_MAX + 1.5, f"maximum {HUMAN_MAX:.0f}%", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")
for level, share, name in [(IC50, 0.5, "IC50"), (IC80, 0.8, "IC80")]:          # Relay's two lines
    ax.plot([level, level], [0, share * HUMAN_MAX], color=ORANGE, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)
    ax.text(level + 150, 6, f"{name}\n{level:,.0f} ng/mL\n= {share:.0%} of max", color=INK, fontsize=NOTE_SIZE)
ax.set_xlim(0, 12000)                                                         # x-axis range
ax.set_ylim(0, 100)                                                           # y-axis range
ax.set_xlabel("Drug level in patient plasma (ng/mL)")                         # x-axis title
ax.set_ylabel("pAKT inhibition in mutant cells (%)")                          # y-axis title
ax.set_title("IC80 = 80% of the maximum inhibition, about 71% absolute")      # chart title
ax.legend(loc="lower right")                                                  # which mark is which
plt.show()                                                                    # draw the chart


# %% [markdown]
# ## 2. How much drug does 400 mg once daily give?
#
# Nobody has published blood levels on 400 mg once daily in vascular-anomaly patients. This section rebuilds a
# once-daily day from the measured twice-daily days.
#
# ### 2a. Repeated doses add up
#
# **Toy example.** Suppose one dose peaks after 4 hours and then loses half its level every 24 hours. Taken every day,
# each new dose lands on what is left of the earlier ones, until intake and loss balance (steady state). Now compare
# 400 mg once a day with 200 mg twice a day: the same amount enters the body each day, so the **average level is the
# same**. What differs is the swing: once daily peaks higher and falls lower before the next dose. With a long
# half-life, like zovegalisib's (about 24 hours), the swing is small either way.
#
# The function below does the adding-up for any single-dose curve, on a grid of 3-minute steps.

# %%
DT = 0.05                                                                     # grid step in hours (3 minutes)
STEPS_PER_DAY, HALF_DAY = 480, 240                                            # grid points in 24 and in 12 hours
t_day = np.arange(STEPS_PER_DAY) * DT                                         # clock time within one day: 0 to 23.95 hours
t_grid = np.arange(0, 20001) * DT                                             # 0 to 1,000 hours: long enough for a dose to vanish


def steady_state_day(single_dose_curve, doses_per_day):
    """Level across one day at steady state: add up what is left of every earlier dose (curve on the 3-minute grid)."""
    steps_between_doses = STEPS_PER_DAY // doses_per_day                      # 240 grid points for twice daily, 480 for once daily
    day = np.zeros(STEPS_PER_DAY)                                             # start with nothing in the blood
    first_dose = -(len(single_dose_curve) // steps_between_doses) * steps_between_doses   # go back about 1,000 hours
    for dose_time in range(first_dose, STEPS_PER_DAY, steps_between_doses):   # every dose, from long ago to the end of today
        time_since_dose = np.arange(STEPS_PER_DAY) - dose_time                # grid steps since that dose, for each moment of today
        counts = (time_since_dose >= 0) & (time_since_dose < len(single_dose_curve))   # only after the dose, while it lasts
        day[counts] += single_dose_curve[time_since_dose[counts]]             # add what is left of that dose
    return day


# ---- Toy example in code: one dose that peaks at about 4 hours and halves every 24 hours ------------------------------
toy_dose = np.exp(-np.log(2) / 24 * t_grid) - np.exp(-0.8 * t_grid)           # rise then fall (level per unit of dose)
toy_qd = steady_state_day(toy_dose * 2, 1)                                     # a double dose once a day
toy_bid = steady_state_day(toy_dose, 2)                                        # a single dose twice a day
print(f"Toy: once daily: average {toy_qd.mean():.1f}, low {toy_qd.min():.1f}, high {toy_qd.max():.1f}; "
      f"twice daily: average {toy_bid.mean():.1f}, low {toy_bid.min():.1f}, high {toy_bid.max():.1f}")

# %%
# ---- PLOT 2.1 (toy): the same daily dose, once or twice a day --------------------------------------------------------
# What it shows: both schedules give the same average level; once daily swings more around it.
# Chart type: two lines over one day. Alternatives: bars of average, low and high for each schedule.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(t_day, toy_qd, color=COLOR_QD_FED, label="Double dose once a day")    # once daily
ax.plot(t_day, toy_bid, color=BLUE, label="Single dose twice a day")          # twice daily
ax.axhline(toy_qd.mean(), color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the shared average
ax.text(23.8, toy_qd.mean() * 1.01, "same average", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right", va="bottom")
ax.set_xlim(0, 24)                                                            # one day
ax.set_ylim(0, toy_qd.max() * 1.25)                                           # room for the legend
ax.set_xticks(np.arange(0, 25, 4))                                            # a tick every 4 hours
ax.set_xlabel("Hours after the morning dose (steady state)")                  # x-axis title
ax.set_ylabel("Level (toy units)")                                            # y-axis title
ax.set_title("Toy example: same daily dose, same average, bigger swing once daily (toy)")   # chart title
ax.legend(loc="upper right")                                                  # which line is which
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 2b. Rebuilding a day on 400 mg once daily
#
# **The idea in words.** On twice-daily dosing, the level at any hour is *the newest dose* plus *what is left of the dose
# 12 hours earlier*. Subtract that leftover from the measured 400 mg twice-daily curve and what remains is one dose on
# its own (hours 0 to 12). The leftover itself, carried on for another 12 hours, is that same dose's hours 12 to 24.
# Laid end to end, the two pieces are one day on 400 mg once daily. The only outside input is how fast the leftover
# fades between hours 12 and 24, taken from the volunteers' curve (Section 1d).
#
# Because the same dose is spread over 24 hours instead of 12, the once-daily **average is exactly half** the measured
# 400 mg twice-daily average (at full dose). Without food the level is lower by `FOOD_EFFECT` (1.5).
#
# **Source for the food effect.** In breast-cancer patients, 600 mg twice daily *fasted* and 400 mg twice daily *with
# food* gave the same exposure on day 15 (median AUC over 12 hours about 66,000 and 68,000 h.ng/mL): 600 / 400 = 1.5.
# Varkaris et al., ESMO Targeted Anticancer Therapies 2026, slide 5 ([PDF on relaytx.com](https://relaytx.com/wp-content/uploads/2026/03/Pres-90O_Varkaris-ESMO-TAT-2026_12mar2026_FINALr.pdf)). The dashed line
# is Relay's IC80.
#
# ![Varkaris, ESMO TAT 2026, slide 5: 400 mg fed vs 600 mg fasted](sources/varkaris_esmo2026_s5_fed_vs_fasted.jpg)
#
# Relay's CEO on the same point (Barclays Global Healthcare Conference, 11 March 2026; transcript bundle p. 93):
#
# ![Barclays, March 2026 transcript excerpt](sources/transcript_barclays_2026-03_p93_food_effect.jpg)

# %%
# ---- The measured twice-daily days, extended to 24 hours ----------------------------------------------------------------
bid_day = {}                                                                  # arm -> 24-hour level at full dose (ng/mL)
for arm in ARMS:                                                              # each arm
    first_12h = np.interp(t_day[:HALF_DAY], pk_hours, pk_means[arm])          # join the readings over hours 0-12
    bid_day[arm] = np.concatenate([first_12h, first_12h])                     # the evening dose repeats the pattern

# ---- How fast a dose's leftover fades between hours 12 and 24 (volunteers' curve, given once daily) -----------------------
hv_curve = np.exp(np.interp(t_grid, hv_hours, np.log(hv_conc)))               # straight lines between points on a log scale
hv_curve[t_grid < 1] = hv_conc[0] * t_grid[t_grid < 1]                        # rise from zero during the first hour
tail_slope = np.polyfit(hv_hours[-4:], np.log(hv_conc[-4:]), 1)[0]            # falling rate over the last four points
hv_curve[t_grid > 144] = hv_conc[-1] * np.exp(tail_slope * (t_grid[t_grid > 144] - 144))   # keep falling at that rate
volunteer_qd = steady_state_day(hv_curve, 1)                                  # the volunteers' curve given once a day
fade = volunteer_qd[HALF_DAY:] / volunteer_qd[HALF_DAY]                       # level from hour 12 to 24, relative to hour 12
fade_end = volunteer_qd[0] / volunteer_qd[HALF_DAY]                           # hour 24 relative to hour 12

# ---- The rebuild ---------------------------------------------------------------------------------------------------------------
level_12h = bid_day[400][0] / (1 + fade_end)                                  # twice-daily trough = a 12-hour-old dose + a 24-hour-old dose
leftover = level_12h * fade                                                   # the older dose over the following 12 hours
qd_fed = np.concatenate([bid_day[400][:HALF_DAY] - leftover, leftover]) * DOSE_TAKEN_QD   # hours 0-12: newest dose; hours 12-24: its leftover
qd_fasted = qd_fed / FOOD_EFFECT                                              # without food: same shape, lower level
assert np.isclose(qd_fed.mean(), bid_day[400].mean() / 2 * DOSE_TAKEN_QD)    # half the twice-daily average, as it must be
print(f"A dose keeps {fade_end:.0%} of its hour-12 level at hour 24 (volunteers)")
print(f"400 mg once daily with food: average {qd_fed.mean():,.0f}, trough {qd_fed.min():,.0f}, peak {qd_fed.max():,.0f} ng/mL; "
      f"fasted average {qd_fasted.mean():,.0f} ng/mL")

# %%
# ---- PLOT 2.2: how the rebuild splits the twice-daily curve -------------------------------------------------------------
# What it shows: the measured 400 mg twice-daily curve (black) = the previous dose's leftover (grey) + the newest dose
# alone (blue). Blue then grey, laid end to end, is one day on once-daily dosing.
# Chart type: lines. Alternatives: stacked areas (ax.stackplot) for the two pieces.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(t_day[:HALF_DAY], bid_day[400][:HALF_DAY], color=INK, label="Measured on 400 mg BID")   # the measured curve
ax.plot(t_day[:HALF_DAY], leftover, color=GREY, linestyle=REFERENCE_STYLE, label="Leftover of the previous dose")   # older dose
ax.plot(t_day[:HALF_DAY], bid_day[400][:HALF_DAY] - leftover, color=BLUE, label="Newest dose alone (measured minus leftover)")   # newest dose
ax.set_xlim(0, 12)                                                            # one dosing interval
ax.set_ylim(0, 9500)                                                          # room for the legend
ax.set_xticks(np.arange(0, 13, 2))                                            # a tick every 2 hours
ax.set_xlabel("Hours after the newest dose")                                  # x-axis title
ax.set_ylabel("Plasma level (ng/mL)")                                         # y-axis title
ax.set_title("A twice-daily level is the newest dose plus the one before")    # chart title
ax.legend(loc="upper center")                                                 # which line is which
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 2c. Every regimen on the same footing
#
# The twice-daily arms are shown **as taken**: each measured curve times the share of the dose patients actually took
# (100%, 99% and 77%). This answers a common confusion: why 400 mg twice daily "as delivered" averages about 5,500 ng/mL
# while 400 mg once daily averages about 3,600. The arithmetic: 7,181 measured x 77% taken = 5,530; and once daily is
# half of the full-dose 7,181 = 3,591. Once daily gives **half the daily drug** of 400 mg twice daily; the twice-daily
# patients took 77% of theirs, so as actually taken the gap is 5,530 against 3,591.

# %%
# ---- Every regimen's day (ng/mL) --------------------------------------------------------------------------------------------
regimen_day = {                                                               # regimen -> 24-hour level
    "100 mg BID fed": bid_day[100] * DOSE_TAKEN[100],                         # measured x share taken
    "400 mg QD fasted": qd_fasted,                                            # rebuilt, without food
    "400 mg QD fed": qd_fed,                                                  # rebuilt, with food
    "300 mg BID fed": bid_day[300] * DOSE_TAKEN[300],                         # measured x share taken
    "400 mg BID fed, as taken": bid_day[400] * DOSE_TAKEN[400],               # measured x 77%
}
REGIMENS = list(regimen_day)                                                  # in order of exposure
regimen_color = {"100 mg BID fed": COLOR_ARM[100], "400 mg QD fasted": COLOR_QD_FASTED, "400 mg QD fed": COLOR_QD_FED,
                 "300 mg BID fed": COLOR_ARM[300], "400 mg BID fed, as taken": COLOR_ARM[400]}   # one colour each

# %%
# ---- PLOT 2.3: one steady-state day for every regimen --------------------------------------------------------------------
# What it shows: each regimen's level over 24 hours against the IC80 line. Once daily with food sits just above IC80 for
# most of the day; fasted it sits below.
# Chart type: lines. Alternatives: bars of each regimen's average level.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for name in REGIMENS:                                                         # one line per regimen
    ax.plot(t_day, regimen_day[name], color=regimen_color[name],
            linestyle=":" if "fasted" in name else "-", label=f"{name} (average {regimen_day[name].mean():,.0f})")
ax.axhline(IC80, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the IC80 line
ax.text(24.2, IC80, "IC80", color=INK, fontsize=NOTE_SIZE, va="center")       # name it
ax.set_xlim(0, 24)                                                            # one day
ax.set_ylim(0, 8500)                                                          # room for the legend
ax.set_xticks(np.arange(0, 25, 4))                                            # a tick every 4 hours
ax.set_xlabel("Hours after the morning dose (steady state)")                  # x-axis title
ax.set_ylabel("Plasma level, average patient (ng/mL)")                        # y-axis title
ax.set_title("Once daily with food sits just above IC80; fasted, below")      # chart title
ax.legend(loc="upper left", fontsize=NOTE_SIZE, ncol=2)                       # which line is which
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 2d. Patients differ: 200 virtual patients
#
# **Toy example.** Suppose the average patient's level falls from 4,000 to 2,500 over a day and the threshold is 3,000.
# The average patient is above it for part of the day. A patient running 40% higher is above it all day; one running
# 30% lower never is. So "hours above IC80" needs a population, not one curve.
#
# Each virtual patient gets a personal multiplier, drawn so that patients vary by 30% (`CV_EXPOSURE`) and no one goes
# below zero (a log-normal spread, the usual pattern for drug levels). The table then gives, per regimen: the average
# hours above IC80, the share of patients above it all day, and the day-average **pathway inhibition** as a share of
# the maximum (level / (level + IC50), the curve of Section 1e).

# %%
# ---- Toy example in code -------------------------------------------------------------------------------------------------------
toy_curve = np.linspace(4000, 2500, 25)                                       # the average patient, hour 0 to 24
for multiplier in [0.7, 1.0, 1.4]:                                            # a low, an average and a high patient
    print(f"Toy: a patient at {multiplier:.1f} x the average is above 3,000 for {np.sum(multiplier * toy_curve[:-1] > 3000)} of 24 hours")

# ---- 200 virtual patients --------------------------------------------------------------------------------------------------------
positions = (np.arange(200) + 0.5) / 200                                      # 200 evenly spaced positions from low to high
sigma_log = np.sqrt(np.log(1 + CV_EXPOSURE ** 2))                             # a 30% spread expressed on the log scale
patient_scale = np.exp(sigma_log * norm.ppf(positions))                       # log-normal multipliers at those positions
patient_scale = patient_scale / patient_scale.mean()                          # centred on an average of 1
rows = []                                                                     # one row per regimen
for name in REGIMENS:                                                         # each regimen
    everyone = patient_scale[:, None] * regimen_day[name][None, :]            # each virtual patient's own day (200 x 480)
    hours = np.mean(everyone > IC80, axis=1) * 24                             # hours above IC80, per patient
    rows.append({"regimen": name, "average level (ng/mL)": regimen_day[name].mean(),
                 "AUC over 24 h (ng.h/mL)": regimen_day[name].mean() * 24,     # exposure over a day = average x 24 hours
                 "trough (ng/mL)": regimen_day[name].min(),
                 "hours above IC80, average over patients": hours.mean(),
                 "patients above IC80 all day (%)": np.mean(hours > 23.9) * 100,
                 "patients never above IC80 (%)": np.mean(hours < 0.1) * 100,
                 "inhibition, share of maximum (%)": np.mean(everyone / (everyone + IC50)) * 100})
exposure_table = pd.DataFrame(rows).set_index("regimen")                      # collect into a table
display(exposure_table.round(0))                                              # show it

# %%
# ---- PLOT 2.4: hours a day above IC80, by regimen ----------------------------------------------------------------------------
# What it shows: hours above IC80 averaged over the 200 virtual patients; the label adds the share covered all day.
# Chart type: horizontal bars (long labels). Alternatives: dots; a histogram of hours per regimen.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
rows_y = np.arange(len(REGIMENS))[::-1]                                       # first regimen at the top
hours_mean = exposure_table["hours above IC80, average over patients"]        # bar lengths
ax.barh(rows_y, hours_mean, height=BAR_SIZE, color=[regimen_color[name] for name in REGIMENS])   # the bars
for y, name in zip(rows_y, REGIMENS):                                         # label each bar
    ax.text(hours_mean[name] + 0.3, y, f"{hours_mean[name]:.0f} h; {exposure_table.loc[name, 'patients above IC80 all day (%)']:.0f}% of patients all day",
            va="center", color=INK, fontsize=NOTE_SIZE)
ax.set_yticks(rows_y)                                                         # one row per regimen
ax.set_yticklabels(REGIMENS)                                                  # regimen names
ax.set_xlim(0, 34)                                                            # room for the labels
ax.set_xticks(np.arange(0, 25, 4))                                            # 0 to 24 hours
ax.set_xlabel("Hours a day above IC80 (average over 200 virtual patients)")   # x-axis title
ax.set_title("Once daily with food: about two thirds of the day above IC80")  # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 2e. Which twice-daily dose is 400 mg once daily most like?
#
# **Toy example.** If 100 mg twice daily gives 1,000 and 300 mg gives 3,000, levels rise in proportion to dose, and a
# level of 2,000 corresponds to 200 mg twice daily. With real data the points do not sit exactly on a line, so a
# straight line is fitted through them on log scales and read off at the once-daily level.
#
# **What Relay says** (Goldman Sachs Global Healthcare Conference, 8 June 2026; transcript bundle p. 41):
#
# ![Goldman Sachs, June 2026 transcript excerpt](sources/transcript_goldman_2026-06_p41_qd_equals_200bid.jpg)

# %%
# ---- Read the twice-daily dose that gives the once-daily average -------------------------------------------------------
full_dose_average = np.array([bid_day[arm].mean() for arm in ARMS])           # measured averages at full dose (ng/mL)
line_slope, line_intercept = np.polyfit(np.log(ARMS), np.log(full_dose_average), 1)   # log(level) = intercept + slope x log(dose)
equivalent_bid = np.exp((np.log(qd_fed.mean()) - line_intercept) / line_slope)   # the twice-daily dose with the same average
print(f"Levels rise with dose to the power {line_slope:.2f} (1 = proportional)")
print(f"400 mg once daily with food matches {equivalent_bid:.0f} mg twice daily by average level "
      f"(Relay: 'the same PK profile as 200 mg twice a day')")
print(f"It has {qd_fed.mean() / bid_day[300].mean():.0%} of the 300 mg twice-daily exposure and "
      f"{qd_fed.mean() / bid_day[100].mean():.1f} times the 100 mg twice-daily exposure")

# %% [markdown]
# ### 2f. How soon does the drug reach steady state?
#
# All the levels above are **steady-state** levels: what a patient sees once intake and elimination balance. How long
# does that take?
#
# **Toy example: halving every day.** Suppose a drug loses half its level every 24 hours and one unit is taken each day.
# Just after each dose the level is 1, then 1.5, 1.75, 1.875, 1.94 ... approaching 2. The share of the final level
# reached is 50%, 75%, 87.5%, 94%, 97%: after **five half-lives** a drug is at about 97% of steady state, whatever the
# dose. With zovegalisib's half-life of 23.6 hours, that is about five days.
#
# **The model's build-up.** Step 3 of Section 0d: add up the volunteers' single-dose shape $g(t)$, one copy per dose,
# scaled by one number so that the steady-state average matches the patients' level. As a check on the half-life, the
# same is repeated with a tail that falls **half as fast** (half-life about 47 hours).
#
# **What the company has disclosed, to check against.**
#
# * The single-dose half-life is 23.6 hours (Shen, ACCP 2026, Table 3; screenshot in 1d).
# * Relay measures PK on **cycle 1 day 15** (May 2026 deck slide 11; ESMO 2026 slide 5; AACR 2023 slide 10 lists
#   samples at C1D1, C1D15, C2D1, C3D1, C4D1), and presents the day-15 curves as the regimen's profile.
# * Management describes "a very flat PK curve and a long half-life" (Goldman, June 2026; excerpt in 2e) and "low peak to
#   trough fluctuations" (AACR 2023, slide 9).

# %%
# ---- Toy example in code: half the level is lost each day, one unit taken each day --------------------------------------
toy_levels = [sum(0.5 ** k for k in range(n)) for n in range(1, 8)]          # level just after doses 1 to 7
print("Toy: level after each daily dose:", np.round(toy_levels, 2), "-> share of the final level 2:", [f"{v / 2:.0%}" for v in toy_levels])

# ---- The build-up from the first dose, for every regimen ----------------------------------------------------------------
BUILD_DAYS = 21                                                               # days simulated
n_steps = BUILD_DAYS * STEPS_PER_DAY                                          # 3-minute steps in 21 days
slow_curve = hv_curve.copy()                                                  # the same dose shape ...
after_day_1 = t_grid > 24                                                     # ... but after 24 hours
slow_curve[after_day_1] = hv_curve[480] * (hv_curve[after_day_1] / hv_curve[480]) ** 0.5   # the fall is halved on a log scale (half-life x 2)
build_cases = {}                                                              # case -> (dose shape, doses per day, steady-state average)
for name in REGIMENS:                                                         # the five regimens of 2c, as taken
    build_cases[name] = (hv_curve, 1 if "QD" in name else 2, regimen_day[name].mean())
build_cases["400 mg QD fed, half-life doubled"] = (slow_curve, 1, qd_fed.mean())   # the half-life check
buildup = {}                                                                  # case -> level every 3 minutes for 21 days
for name, (curve, doses_per_day, steady_average) in build_cases.items():      # each case
    scale = steady_average / steady_state_day(curve, doses_per_day).mean()    # one number: matches the patients' steady-state average
    level = np.zeros(n_steps)                                                 # start with no drug
    for dose_step in range(0, n_steps, STEPS_PER_DAY // doses_per_day):       # every dose from day 0
        level[dose_step:] += scale * curve[:n_steps - dose_step]              # add that dose's curve from its dosing time on
    buildup[name] = level                                                     # keep it
days_axis = np.arange(n_steps) * DT / 24                                      # time in days
daily_average = {name: level.reshape(BUILD_DAYS, STEPS_PER_DAY).mean(axis=1) for name, level in buildup.items()}   # average level each day

# ---- Day by day: average level, share of steady state, first day above IC80 ----------------------------------------------------
rows = []                                                                     # one row per case
for name, by_day in daily_average.items():                                    # each case
    row = {"case": name}
    for day in [1, 2, 3, 5, 7, 15]:                                           # selected days
        row[f"day {day}: average (ng/mL)"] = by_day[day - 1]
    for day in [3, 5, 7]:                                                     # share of steady state (day 21)
        row[f"day {day}: % of steady state"] = by_day[day - 1] / by_day[-1] * 100
    above = np.where(by_day > IC80)[0]                                        # days whose average is above IC80
    row["first day with average above IC80"] = int(above[0]) + 1 if len(above) else "never"
    rows.append(row)
steady_table = pd.DataFrame(rows).set_index("case")                           # collect into a table
display(steady_table.round(0))                                                # show it
order_holds = all(daily_average["100 mg BID fed"][d] < daily_average["400 mg QD fed"][d] < daily_average["300 mg BID fed"][d]
                  for d in range(1, BUILD_DAYS))                              # once daily between the two twice-daily doses, days 2 to 21?
print(f"From day 2 to day 21, 400 mg QD fed sits between 100 mg and 300 mg BID every day: {order_holds}; on day 1 it is level with "
      f"300 mg BID ({daily_average['400 mg QD fed'][0]:,.0f} against {daily_average['300 mg BID fed'][0]:,.0f} ng/mL), because the whole daily dose comes at once")

# ---- Checks against the company's disclosures ---------------------------------------------------------------------------------------
measured_flatness = {arm: pk_means[arm].max() / pk_means[arm].min() for arm in ARMS}   # highest / lowest mean level on slide 11
model_flatness = steady_state_day(hv_curve, 2).max() / steady_state_day(hv_curve, 2).min()   # the same for the volunteer shape, twice daily
print("Peak / trough on twice-daily dosing: measured", {f"{a} mg": round(float(v), 2) for a, v in measured_flatness.items()},
      f"; volunteer shape with a 23.6-hour half-life: {model_flatness:.2f}")
volunteer_prediction = 15300 * (800 / 600) * FOOD_EFFECT / 24                 # 400 mg BID fed predicted from one 600 mg fasted dose (AUC 15,300)
print(f"Level check: one volunteer dose predicts a 400 mg BID fed average of {volunteer_prediction:,.0f} ng/mL; patients measured "
      f"{bid_day[400].mean():,.0f} ({bid_day[400].mean() / volunteer_prediction:.1f} times higher), so the model takes levels from patients only")

# %%
# ---- PLOT 2.5: build-up to steady state from the first dose, every regimen --------------------------------------------------------
# What it shows: the level over the first three weeks for each regimen of 2c (twice-daily arms as taken). Within each day
# once daily (orange) swings more than the twice-daily arms, so its peaks reach into 300 mg BID's range; Plot 2.6 compares
# daily averages. The dotted line marks day 15, when Relay samples PK.
# Chart type: lines over time. Alternatives: one chart per regimen; daily averages only (Plot 2.6).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for name in REGIMENS:                                                         # one line per regimen, same colours as Plot 2.3
    ax.plot(days_axis, buildup[name], color=regimen_color[name], linestyle=":" if "fasted" in name else "-",
            linewidth=LINE_WIDTH * 0.6, label=name)
ax.axhline(IC80, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label="IC80 (2,980 ng/mL)")   # the IC80 line
ax.axvline(14, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)            # day 15 starts after 14 full days
ax.text(14.2, 8300, "Day 15: Relay's\nPK sampling (C1D15)", color=INK_SOFT, fontsize=NOTE_SIZE, va="top")
ax.set_xlim(0, BUILD_DAYS)                                                    # three weeks
ax.set_ylim(0, 9000)                                                          # ng/mL
ax.set_xticks(np.arange(0, BUILD_DAYS + 1, 2))                                # a tick every 2 days
ax.set_xlabel("Days since the first dose")                                    # x-axis title
ax.set_ylabel("Plasma level, average patient (ng/mL)")                        # y-axis title
ax.set_title("Every regimen builds up over the same first week")             # chart title
ax.legend(loc="upper left", fontsize=NOTE_SIZE, ncol=2)                       # which line is which
plt.show()                                                                    # draw the chart

# %%
# ---- PLOT 2.6: daily average level, day by day, every regimen -------------------------------------------------------------------
# What it shows: each day's average level (one dot per day) for each regimen. From day 2 the order never changes:
# 100 mg BID, once daily fasted, once daily with food, 300 mg BID, 400 mg BID as taken.
# Chart type: lines with markers (one point per day). Alternatives: the table above; a bar per regimen at day 15.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for name in REGIMENS:                                                         # one line per regimen
    ax.plot(np.arange(1, BUILD_DAYS + 1), daily_average[name], color=regimen_color[name], linestyle=":" if "fasted" in name else "-",
            marker=MARKER, markersize=MARKER_SIZE - 2, label=f"{name}: {daily_average[name][-1]:,.0f} at steady state")
ax.axhline(IC80, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label="IC80 (2,980 ng/mL)")   # the IC80 line, in the legend
ax.axvline(15, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)            # day 15
ax.set_xlim(0.5, BUILD_DAYS + 0.5)                                            # days 1 to 21
ax.set_ylim(0, 8000)                                                          # ng/mL
ax.set_xticks(np.arange(1, BUILD_DAYS + 1, 2))                                # every other day
ax.set_xlabel("Day of dosing (dotted line: day 15)")                          # x-axis title
ax.set_ylabel("Daily average level (ng/mL)")                                  # y-axis title
ax.set_title("Day by day, once daily stays between 100 mg and 300 mg BID")    # chart title
ax.legend(loc="upper left", fontsize=NOTE_SIZE, ncol=2)                       # which line is which
plt.show()                                                                    # draw the chart

# %%
# ---- PLOT 2.7: share of steady state reached, day by day: the half-life check -----------------------------------------------------
# What it shows: each day's average as a share of steady state. With the same half-life every regimen builds up at the
# same pace (solid line); the dashed line doubles the half-life. Grey band: within 10% of steady state.
# Chart type: lines with markers. Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.axhspan(90, 100, color=GREY, alpha=BAND_ALPHA, linewidth=0)                # within 10% of steady state
for name, label, dash in [("400 mg QD fed", "Any regimen, half-life 23.6 h (volunteers)", "-"),
                          ("400 mg QD fed, half-life doubled", "Half-life doubled (about 47 h)", "--")]:
    by_day = daily_average[name]                                              # daily averages
    ax.plot(np.arange(1, BUILD_DAYS + 1), by_day / by_day[-1] * 100, color=COLOR_QD_FED, linestyle=dash,
            marker=MARKER, markersize=MARKER_SIZE - 2, label=label)
ax.axvline(15, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)            # day 15
ax.text(15.2, 40, "Day 15:\nRelay's PK\nsampling", color=INK_SOFT, fontsize=NOTE_SIZE)
ax.set_xlim(0.5, BUILD_DAYS + 0.5)                                            # days 1 to 21
ax.set_ylim(0, 105)                                                           # shares
ax.set_xticks(np.arange(1, BUILD_DAYS + 1, 2))                                # every other day
ax.set_xlabel("Day of dosing")                                                # x-axis title
ax.set_ylabel("Daily average, % of steady state")                             # y-axis title
qd_main = steady_table.loc["400 mg QD fed"]                                   # the main once-daily case
ax.set_title(f"Steady state within about a week ({qd_main['day 5: % of steady state']:.0f}% by day 5), well before day 15")   # chart title
ax.legend(loc="lower right")                                                  # which line is which
plt.show()                                                                    # draw the chart

# %% [markdown]
# **Reading it, and how it squares with the disclosures.**
#
# * **Once daily sits between 100 mg and 300 mg twice daily on every day from day 2**, not just at steady state
#   (Plots 2.5 and 2.6). Because all regimens share the same half-life, they rise at the same pace and keep their order.
#   Only on day 1 is once daily level with 300 mg twice daily, because its whole daily dose is taken at once.
# * With the volunteers' 23.6-hour half-life, every regimen reaches about 96% of steady state by day 5 and 99% by day 7;
#   even with the half-life doubled it is above 90% by day 7 and essentially there by day 15. So Relay's day-15 PK
#   curves are steady-state curves, as the model assumes everywhere else.
# * Once daily with food has a daily average above IC80 from day 3 (day 6 if the half-life were doubled), like 300 mg
#   BID; 400 mg BID as taken from day 2; 100 mg BID and once daily fasted never get there on average.
# * The measured day-15 curves are about as flat as the volunteers' shape predicts (peak / trough 1.15 to 1.25 measured,
#   1.27 predicted): consistent with Relay's "very flat PK curve and long half-life". The flattest arm (400 mg) hints at a
#   somewhat longer half-life in patients, which is why the doubled case is shown.
# * The build-up uses the volunteers' shape throughout, so its daily swings are somewhat larger than in the day curves of
#   2b and 2c (once daily peaks at about 4,900 here against 4,100 there); the averages are identical. These charts are
#   about timing and order.
# * **One thing does not carry over from volunteers: the level.** Patients' steady-state levels are about five times
#   what one volunteer dose would predict (the same gap appears in Relay's breast-cancer data). The model therefore
#   takes every level from patients and uses the volunteers only for the timing.


# %% [markdown]
# ## 3. What share respond at week 12 on 400 mg once daily?
#
# ### 3a. The method: a yes/no model, fitted by weighing every candidate
#
# Each patient either responded at week 12 or did not. A **yes/no model** (logistic regression) turns inputs into a
# chance of response through an S-shaped curve: *chance = 1 / (1 + exp(-(a + b x input)))*. The slope *b* says how fast
# the chance rises with the input; *a* sets where the curve sits.
#
# **Toy example 1: fitting by weighing.** Two of seven patients responded. Which true rate is most believable? Try every
# candidate rate from 1% to 99%, and give each a weight equal to the chance it would produce exactly 2 of 7. The weights
# peak near 2/7 = 29% but spread widely, because seven patients say little. That spread is the uncertainty. Fitting the
# yes/no model works the same way, only the candidates are pairs or triples of coefficients instead of single rates.
#
# **Toy example 2: a curve through three groups.** Ten patients at each of three blood levels (1, 2 and 4); 1, 4 and 7
# respond. Weighing every candidate (a, b) gives an S-curve through those rates that can be read at a level nobody was
# given, say 3.
#
# A mild preference for slopes near zero (`SLOPE_PRIOR`) keeps a handful of patients from producing extreme curves.

# %%
def fit_yes_no(X, responded, grid):
    """Weigh every candidate coefficient set in 'grid' by how well it explains who responded (X: a 1, then scaled inputs)."""
    chance = 1 / (1 + np.exp(-(grid @ X.T)))                                  # each candidate's chance for each patient
    log_fit = np.where(responded, np.log(chance), np.log(1 - chance)).sum(axis=1)   # log of the chance it gave to what happened
    log_prior = -0.5 * ((grid[:, 1:] / SLOPE_PRIOR) ** 2).sum(axis=1)         # mild preference for slopes near zero
    weight = np.exp(log_fit + log_prior - (log_fit + log_prior).max())        # back from logs (the best candidate gets 1)
    return weight / weight.sum()                                              # scaled so the weights add up to 1


# ---- Toy 1: one rate, 2 of 7 ---------------------------------------------------------------------------------------------
toy_rates = np.linspace(0.01, 0.99, 99)                                       # candidate rates
toy_weight = toy_rates ** 2 * (1 - toy_rates) ** 5                            # chance of exactly "2 yes, 5 no" for each candidate
toy_weight = toy_weight / toy_weight.sum()                                    # scaled to add up to 1
print(f"Toy 1: after 2 of 7 the weighted average rate is {np.sum(toy_rates * toy_weight):.0%}; "
      f"80% of the weight lies between {toy_rates[np.searchsorted(np.cumsum(toy_weight), 0.1)]:.0%} and "
      f"{toy_rates[np.searchsorted(np.cumsum(toy_weight), 0.9)]:.0%}")

# ---- Toy 2: an S-curve through three groups of ten ------------------------------------------------------------------------
grid_values = np.linspace(-4, 4, GRID_POINTS)                                 # candidate values for each coefficient
grid_two = np.array(list(itertools.product(grid_values, repeat=2)))           # every (a, b) pair
toy_level = np.repeat(np.log([1.0, 2.0, 4.0]), 10)                            # log level of each of 30 toy patients
toy_yes = np.concatenate([np.arange(10) < k for k in [1, 4, 7]])              # 1, 4 and 7 responders
toy_X = np.column_stack([np.ones(30), (toy_level - toy_level.mean()) / toy_level.std()])   # a 1, then the scaled log level
toy_w = fit_yes_no(toy_X, toy_yes, grid_two)                                  # weigh every candidate curve
toy_at_3 = toy_w @ (1 / (1 + np.exp(-(grid_two[:, 0] + grid_two[:, 1] * (np.log(3) - toy_level.mean()) / toy_level.std()))))
print(f"Toy 2: observed 10%, 40%, 70% at levels 1, 2, 4; the fitted curve gives {toy_at_3:.0%} at level 3")

# %%
# ---- PLOT 3.1 (toy): weights on every candidate rate after 2 of 7 --------------------------------------------------------
# What it shows: each bar is a candidate true rate, its height how well that rate explains 2 of 7. "Fitting" is just this.
# Chart type: bars. Alternatives: a smooth curve (the beta distribution gives the same shape).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(toy_rates * 100, toy_weight, width=0.8, color=BLUE)                    # the weights
ax.axvline(2 / 7 * 100, color=ORANGE, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # 2 of 7
ax.text(60, toy_weight.max() * 0.9, "dashed line: 2 of 7 = 29%", color=ORANGE, fontsize=NOTE_SIZE)
ax.set_xlabel("Candidate true response rate (%)")                             # x-axis title
ax.set_ylabel("Weight")                                                       # y-axis title
ax.set_title("Toy example: fitting by weighing every candidate rate (toy)")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 3b. The real model: response against average blood level and lesion size
#
# Two inputs per patient:
#
# * **The arm's average blood level as taken** (log scale): 1,738, 4,616 and 5,530 ng/mL for 100, 300 and 400 mg twice
#   daily. Individual levels are not public, so each patient gets the arm average. Using the dose *as taken* matters for
#   the 400 mg arm, whose patients took 77% of their doses.
# * **Starting lesion volume** (log scale), because small lesions shrank more.
#
# Fitted to the 20 scanned patients by weighing 41 x 41 x 41 candidate coefficient sets.

# %%
# ---- Inputs of the 20 patients ----------------------------------------------------------------------------------------------
arm_level = {arm: bid_day[arm].mean() * DOSE_TAKEN[arm] for arm in ARMS}      # average level as taken, per arm (ng/mL)
log_level = np.log([arm_level[arm] for arm in arm_of_patient])                # each patient's arm level, log scale
log_volume = np.log10(patients["baseline_L"].values)                          # each patient's lesion volume, log10 scale
inputs = np.column_stack([log_level, log_volume])                             # two inputs per patient
centre, spread = inputs.mean(axis=0), inputs.std(axis=0)                      # used to put both inputs on a common scale
X_response = np.column_stack([np.ones(N_KNOWN), (inputs - centre) / spread])  # a 1, then the two scaled inputs
grid_three = np.array(list(itertools.product(grid_values, repeat=3)))         # every (a, b_level, b_size) triple
response_weight = fit_yes_no(X_response, week12_response, grid_three)         # how plausible each triple is
picks = rng.choice(len(grid_three), size=N_DRAWS, p=response_weight)          # draw plausible triples by weight
coef = grid_three[picks]                                                      # N_DRAWS x 3: a, b_level, b_size


def response_chance(level, log10_volumes, coefficients):
    """Chance of a week-12 response at an average blood level (ng/mL), for patients with the given lesion volumes.
    Returns one row per coefficient set, one column per patient."""
    scaled_level = (np.log(level) - centre[0]) / spread[0]                    # the level on the fitted scale
    scaled_size = (np.atleast_1d(log10_volumes) - centre[1]) / spread[1]      # the volumes on the fitted scale
    linear = coefficients[:, [0]] + coefficients[:, [1]] * scaled_level + coefficients[:, [2]] * scaled_size[None, :]
    return 1 / (1 + np.exp(-linear))                                          # the S-curve


# ---- Does the model reproduce what was seen? -------------------------------------------------------------------------------
fitted = np.array([response_chance(arm_level[arm], [v], coef).mean() for arm, v in zip(arm_of_patient, log_volume)])   # each patient's fitted chance
for arm in ARMS:                                                              # expected against observed, per arm
    print(f"{arm} mg BID: model expects {fitted[arm_of_patient == arm].sum():.1f} responders, {by_arm[arm][0]} seen")
size_per_doubling = np.exp(np.mean(coef[:, 2]) * np.log10(2) / spread[1])     # odds multiplier for a lesion twice as large
level_per_doubling = np.exp(np.mean(coef[:, 1]) * np.log(2) / spread[0])      # odds multiplier for a doubled blood level
print(f"Doubling the blood level multiplies the odds of response by about {level_per_doubling:.1f} "
      f"(chance the effect is real, slope above zero: {np.mean(coef[:, 1] > 0):.0%})")
print(f"A lesion twice as large: odds x {size_per_doubling:.2f} (chance smaller lesions do better: {np.mean(coef[:, 2] < 0):.0%})")

# %% [markdown]
# **Reading the numbers.** The model fits the 100 mg and 400 mg arms closely but expects fewer than the 6 of 6 seen at
# 300 mg: with this few patients the arms do not line up neatly with exposure (2 of 7, 6 of 6, 4 of 7). Higher levels
# raise the odds of response, and smaller lesions do a little better, but neither effect is pinned down precisely.

# %%
# ---- PLOT 3.2: chance of a week-12 response against average blood level ----------------------------------------------------
# What it shows: the fitted S-curve for a lesion of typical size (line), the band holding 80% of plausible curves, the
# three arms' observed rates (dots), and where 400 mg once daily falls with and without food.
# Chart type: a line with a band, dots and reference lines. Alternatives: draw 50 thin plausible curves instead of a band.
level_axis = np.exp(np.linspace(np.log(1200), np.log(8000), 60))             # levels to draw over (ng/mL)
typical_size = np.array([centre[1]])                                          # a lesion of typical (average log) size
curves = np.column_stack([response_chance(level, typical_size, coef)[:, 0] for level in level_axis])   # draws x levels
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.fill_between(level_axis, np.percentile(curves, 10, axis=0) * 100, np.percentile(curves, 90, axis=0) * 100,
                color=BLUE, alpha=BAND_ALPHA, linewidth=0, label="80% of plausible curves")   # the band
ax.plot(level_axis, curves.mean(axis=0) * 100, color=BLUE, label="Yes/no model (typical lesion)")   # the average curve
for arm in ARMS:                                                              # the observed rates
    r, n = by_arm[arm]                                                        # responders and patients
    ax.plot(arm_level[arm], r / n * 100, MARKER, color=COLOR_ARM[arm], markersize=MARKER_SIZE + 2, label=f"{arm} mg BID: {r} of {n}")
for level, color, name in [(qd_fasted.mean(), COLOR_QD_FASTED, "QD fasted"), (qd_fed.mean(), COLOR_QD_FED, "QD fed")]:   # once daily
    ax.axvline(level, color=color, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)
    ax.text(level * 1.02, 3, name, color=color, fontsize=NOTE_SIZE)
ax.set_xscale("log")                                                          # the model works on log levels
ax.set_xticks([1500, 2500, 4000, 6000, 8000])                                 # readable ticks
ax.set_xticklabels(["1,500", "2,500", "4,000", "6,000", "8,000"])             # as plain numbers
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_ylim(0, 105)                                                           # chances
ax.set_xlabel("Average blood level as taken (ng/mL, log scale)")              # x-axis title
ax.set_ylabel("Chance of a week-12 response (%)")                             # y-axis title
ax.set_title("Response chance rises with blood level")                        # chart title
ax.legend(loc="lower right", fontsize=NOTE_SIZE)                              # which mark is which
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 3c. The once-daily forecast
#
# Once-daily patients are given the once-daily average level and, as a stand-in for their unknown lesions, the 20
# scanned patients' lesion sizes. For each plausible curve, the forecast is the average chance over those 20; the spread
# across curves is the uncertainty.
#
# **A check against Relay's statement** that response does not depend on lesion size: the model is refitted with blood
# level alone, and the once-daily forecast compared.

# %%
# ---- The forecast, with and without food ---------------------------------------------------------------------------------------
p_qd_fed = response_chance(qd_fed.mean(), log_volume, coef).mean(axis=1)     # one plausible rate per curve
p_qd_fasted = response_chance(qd_fasted.mean(), log_volume, coef).mean(axis=1)   # the same without food
p_300 = response_chance(arm_level[300], log_volume, coef).mean(axis=1)       # 300 mg BID for the same patients
p_100 = response_chance(arm_level[100], log_volume, coef).mean(axis=1)       # 100 mg BID for the same patients
for name, p in [("400 mg QD with food", p_qd_fed), ("400 mg QD fasted", p_qd_fasted), ("100 mg BID", p_100), ("300 mg BID", p_300)]:
    print(f"{name}: {p.mean():.0%} (80% range {np.percentile(p, 10):.0%} to {np.percentile(p, 90):.0%})")
print(f"Frozen forecast for once daily with food: {FROZEN_FORECAST.iloc[3, 1]:.0f}% ({FROZEN_FORECAST.iloc[3, 2]})")

# ---- The same with blood level alone (no lesion size) ---------------------------------------------------------------------------
X_level_only = X_response[:, :2]                                              # a 1 and the scaled level
weight_level_only = fit_yes_no(X_level_only, week12_response, grid_two)       # weigh every (a, b) pair
scaled_qd = (np.log(qd_fed.mean()) - centre[0]) / spread[0]                   # once-daily level on the fitted scale
p_no_size = weight_level_only @ (1 / (1 + np.exp(-(grid_two[:, 0] + grid_two[:, 1] * scaled_qd))))   # weighted chance
size_shift = (p_no_size - p_qd_fed.mean()) * 100                              # change in points
print(f"Without lesion size the once-daily forecast is {p_no_size:.0%} ({size_shift:+.1f} points)")

# %%
# ---- PLOT 3.3: plausible once-daily response rates, with and without food --------------------------------------------------
# What it shows: how often each response rate comes up across the plausible curves. Food moves the whole distribution up.
# Chart type: two overlaid step histograms. Alternatives: two box plots; a table of averages and ranges.
bins = np.linspace(0, 100, 26)                                                # 4-point bins
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for p, color, name in [(p_qd_fasted, COLOR_QD_FASTED, "Fasted"), (p_qd_fed, COLOR_QD_FED, "With food")]:   # one outline each
    ax.hist(p * 100, bins=bins, histtype="step", linewidth=LINE_WIDTH, color=color, density=True,
            label=f"{name}: {p.mean():.0%} ({np.percentile(p, 10):.0%} to {np.percentile(p, 90):.0%})")
ax.axvline(FROZEN_FORECAST.iloc[3, 1], color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE,
           label=f"Frozen forecast ({FROZEN_FORECAST.iloc[3, 1]:.0f}%)")       # frozen forecast, named in the legend
ax.set_xlim(0, 100)                                                           # rates
ax.set_yticks([])                                                             # the height only shows relative frequency
ax.set_xlabel("Plausible week-12 response rate on 400 mg once daily (%)")     # x-axis title
ax.set_title(f"Once daily: about {p_qd_fed.mean():.0%} with food, {p_qd_fasted.mean():.0%} fasted")   # chart title
ax.legend(loc="upper left")                                                   # which outline is which
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 3d. How many responders if 10 once-daily patients are scanned?
#
# Relay will show only a small once-daily group at ASH, mostly with one scan (Guggenheim expects about 10). Even if the
# true rate were known, 10 patients would scatter around it: with a true rate of 60%, 6 of 10 is the single most likely
# count, but anything from 4 to 8 is common. The count below draws a true rate from 3c, then a count of 10 around it.

# %%
qd_of_10 = rng.binomial(10, p_qd_fed)                                         # responders out of 10, one per plausible rate
print(f"Out of 10: {qd_of_10.mean():.1f} expected (80% range {np.percentile(qd_of_10, 10):.0f} to {np.percentile(qd_of_10, 90):.0f}); "
      f"chance of 3 or more {np.mean(qd_of_10 >= 3):.0%}, 6 or more {np.mean(qd_of_10 >= 6):.0%}")

# %%
# ---- PLOT 3.4: once-daily responders out of 10 --------------------------------------------------------------------------------
# What it shows: how often each count comes up. Dashed lines: 3 of 10 (Guggenheim's signal bar) and 6 of 10 (60%).
# Chart type: bars of a count distribution. Alternatives: a cumulative "at least k" curve.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(np.arange(11), [np.mean(qd_of_10 == k) * 100 for k in range(11)], width=BAR_SIZE, color=COLOR_QD_FED)   # share of draws
for threshold, label in [(3, "3 of 10"), (6, "6 of 10")]:                     # the two bars investors use
    ax.axvline(threshold - 0.5, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)
    ax.text(threshold - 0.6, ax.get_ylim()[1] * 0.92, label, color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")
ax.set_xticks(np.arange(11))                                                  # every count
ax.set_xlabel("Responders among 10 once-daily patients at the first scan")    # x-axis title
ax.set_ylabel("Share of draws (%)")                                           # y-axis title
ax.set_title(f"Once daily: {np.mean(qd_of_10 >= 6):.0%} chance of 6 or more responders out of 10")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
plt.show()                                                                    # draw the chart


# %% [markdown]
# ## 4. How many of the 32 Part 1 patients will have responded by the update?
#
# At ASH Relay will show all 32 Part 1 patients with longer follow-up. Two counts matter: responders at the **first
# scan** (week 12), and responders **by the data cut**, either *ever* (20% or more at any scan) or *confirmed* (20% or
# more at two scans in a row, the regulators' standard).
#
# ### 4a. The first scan: 12 known responders plus the 12 new patients
#
# The 12 new patients are in the same three arms as known patients, so no exposure model is needed: each new patient
# **borrows the week-12 result of a known patient**, by lottery.
#
# **Toy example: a lottery with uncertain tickets.** Three known patients shrank by 10%, 25% and 40%, holding 1, 1 and 2
# tickets. Drawing one ticket gives a new patient a response (20% or more) with chance 3/4. But three patients are only
# a sample: perhaps results like the 10% one are really more common. So each simulated world first draws its own
# plausible ticket *shares* around 1 : 1 : 2 (a Dirichlet distribution: shares that wobble more when tickets are few),
# then holds the lottery. The average stays 75%, but single worlds range widely, and that is the uncertainty.
#
# **The real lottery.** For a new patient, each known patient in the same arm holds one ticket, and all 20 known
# patients share 3 extra tickets (`ARM_PRIOR`) so that 6 of 6 at 300 mg is not taken as a certainty.

# %%
def lottery(weights, random_numbers):
    """Draw one ticket per simulated world. 'weights' has one row per world; a bigger weight means more tickets."""
    running_share = np.cumsum(weights, axis=1) / weights.sum(axis=1, keepdims=True)   # running share along each row, ending at 1
    return (running_share[:, :-1] < random_numbers[:, None]).sum(axis=1)              # the first ticket that reaches the number


# ---- Toy example in code ------------------------------------------------------------------------------------------------------
toy_results = np.array([-10.0, -25.0, -40.0])                                 # three known changes (%)
toy_shares = rng_toy.dirichlet([1.0, 1.0, 2.0], size=20000)                   # plausible shares, one set per world
toy_draw = toy_results[lottery(toy_shares, rng_toy.random(20000))]            # one draw per world
toy_chance = toy_shares[:, 1] + toy_shares[:, 2]                              # each world's chance of a response
print(f"Toy: responds in {np.mean(toy_draw <= -20):.0%} of worlds; single worlds' chances range "
      f"{np.percentile(toy_chance, 10):.0%} to {np.percentile(toy_chance, 90):.0%}")

# ---- The 12 new patients ------------------------------------------------------------------------------------------------------
known_w12 = patients["W12"].values                                            # the 20 known week-12 changes (%)
new_w12 = np.zeros((N_SIM, N_NEW))                                            # each new patient's simulated week-12 change
for arm in ARMS:                                                              # one arm at a time
    tickets = (arm_of_patient == arm).astype(float) + ARM_PRIOR / N_KNOWN     # 1 per same-arm patient + a small share for everyone
    shares = rng.dirichlet(tickets, size=N_SIM)                               # plausible shares, shared by the arm's new patients
    for slot in np.where(new_arms == arm)[0]:                                 # each new patient in this arm
        new_w12[:, slot] = known_w12[lottery(shares, rng.random(N_SIM))]      # borrow a result
first_scan_count = observed_responders + (new_w12 <= -20).sum(axis=1)         # responders at the first scan, all 32, per world
for arm in ARMS:                                                              # chance per new patient, by arm
    print(f"A new {arm} mg patient responds at the first scan with chance {np.mean(new_w12[:, new_arms == arm] <= -20):.0%}")
print(f"Responders at the first scan, all 32: {first_scan_count.mean():.1f} "
      f"(80% range {np.percentile(first_scan_count, 10):.0f} to {np.percentile(first_scan_count, 90):.0f}); frozen forecast 19.6")

# %%
# ---- PLOT 4.1: responders at the first scan, all 32 patients -------------------------------------------------------------
# What it shows: how often each count comes up across the simulated worlds; 12 are already known.
# Chart type: bars of a count distribution. Alternatives: a cumulative "at least k" curve.
counts_axis = np.arange(12, 25)                                               # possible counts
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(counts_axis, [np.mean(first_scan_count == k) * 100 for k in counts_axis], width=BAR_SIZE, color=COLOR_ZOVEGA)   # share of worlds
ax.set_xticks(counts_axis)                                                    # every count
ax.set_xlabel("Responders at the first scan among the 32 Part 1 patients")    # x-axis title
ax.set_ylabel("Share of simulated worlds (%)")                                # y-axis title
ax.set_title(f"First scan: about {first_scan_count.mean():.0f} of 32 respond ({first_scan_count.mean() / 32:.0%})")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 4b. Later scans: what happens after week 12
#
# Eight patients have a week-24 scan, three of them also week 36: eleven observed 12-week changes. Nine of eleven
# shrank further; one patient (P02) kept growing.
#
# **Source.** Volumetric response over time by dose, Relay, *Vascular Anomalies Update*, May 2026, slide 13
# ([PDF](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d)); the values themselves are in the per-patient table of 1a. The footnote records the 100 mg patient
# who crossed 20% after the cutoff (P06).
#
# ![Relay, May 2026 deck, slide 13: response over time](sources/relay_may2026_s13_response_over_time.jpg)

# %%
# ---- The eleven observed 12-week changes ------------------------------------------------------------------------------------------
rows = []                                                                     # one row per observed change
for _, row in patients.iterrows():                                            # each known patient
    for label, first, second in [("week 12 to 24", "W12", "W24"), ("week 24 to 36", "W24", "W36")]:   # the two intervals
        if not np.isnan(row[second]):                                         # only if the later scan exists
            rows.append({"ID": row["ID"], "interval": label,
                         "log change": np.log((1 + row[second] / 100) / (1 + row[first] / 100))})   # log of volume after / before
interval_table = pd.DataFrame(rows)                                           # collect into a table
interval_table["change in remaining volume (%)"] = np.expm1(interval_table["log change"]) * 100   # back to a % change
display(interval_table.round(2))                                              # show it
donor_change = interval_table["log change"].values                            # the eleven changes, log scale
donor_id = interval_table["ID"].values                                        # whose each one is

# %%
# ---- PLOT 4.2: the eleven observed 12-week changes ------------------------------------------------------------------------------
# What it shows: how much each lesion changed over 12 further weeks, as a share of what was left. Hatched = week 24 to 36.
# Chart type: bars. Alternatives: dots; one chart per interval.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for position, (_, row) in enumerate(interval_table.iterrows()):               # one bar per change
    ax.bar(position, row["change in remaining volume (%)"], width=BAR_SIZE, color=BLUE, edgecolor="white",
           hatch="//" if row["interval"] == "week 24 to 36" else None)
ax.bar([0], [0], color=BLUE, label="Week 12 to 24")                           # empty bars, only for the legend
ax.bar([0], [0], color=BLUE, hatch="//", edgecolor="white", label="Week 24 to 36")
ax.axhline(0, color=INK_SOFT, linewidth=THIN_LINE)                            # zero line
ax.set_xticks(np.arange(len(interval_table)))                                 # one tick per bar
ax.set_xticklabels(interval_table["ID"])                                      # patient labels
ax.set_ylabel("Change in remaining volume over 12 weeks (%)")                 # y-axis title
ax.set_title("After week 12, most lesions kept shrinking")                    # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="lower left")                                                   # which bar is which
plt.show()                                                                    # draw the chart

# %% [markdown]
# **The model of later scans.** Each further 12-week change is borrowed from the eleven observed changes, with four
# simple rules:
#
# * **Slowing down.** The borrowed change is scaled by 0.75 for the next scan and 0.5 after that (`PERSISTENCE`).
#   *Toy:* a -12% change becomes about -9%, then -6%.
# * **Own history.** A patient with two scans already blends half their own last change with half a borrowed one.
#   *Toy:* own last change -6%, borrowed -18%: the next change is about -12%.
# * **Some lesions stop for good.** Each lesion has a 20% chance of having stopped changing (P02 is the one of eight
#   followed that did not shrink).
# * **Follow-up.** The data cut falls 22 to 30 weeks after the 15 April cutoff; scans are every 12 weeks, each done with
#   95% chance; 3% of patients stop treatment per 12 weeks.
#
# Two patients get special handling: **P06** crossed 20% at a scan just after the cutoff (its depth is drawn from changes
# that take it across), and **P11**'s week-24 value awaits central review (95% chance it confirms).

# %%
# ---- Ticket shares: one per donor patient, split between their changes -------------------------------------------------------
owners = list(dict.fromkeys(donor_id))                                        # the donor patients, each named once
owner_shares = rng.dirichlet(np.ones(len(owners)), size=N_SIM)                # how common each patient's kind of course is
change_shares = np.zeros((N_SIM, len(donor_change)))                          # each single change's share
for column, owner in enumerate(owners):                                       # one donor patient at a time
    theirs = donor_id == owner                                                # their one or two changes
    change_shares[:, theirs] = owner_shares[:, [column]] / theirs.sum()      # their share, split equally

# ---- The simulation, one patient at a time -------------------------------------------------------------------------------------
LOG_CUT = np.log(0.8)                                                         # the 20% line on the log-volume scale
cut_week = rng.uniform(CUT_WEEKS[0], CUT_WEEKS[1], N_SIM)                     # the data-cut week, one per world
ever = np.zeros((N_SIM, N_ALL), dtype=bool)                                   # responded at any scan
confirmed = np.zeros((N_SIM, N_ALL), dtype=bool)                              # responded at two scans in a row
new_ids = [f"P{i}" for i in range(21, 33)]                                    # labels for the new patients
for slot in range(N_ALL):                                                     # each of the 32 patients
    # ---- step 1: what is known at the cutoff ----
    if slot < N_KNOWN:                                                        # a patient scanned before the cutoff
        row = patients.iloc[slot]                                             # their record
        patient_id = row["ID"]                                                # their label
        known = [v for v in [row["W12"], row["W24"], row["W36"]] if not np.isnan(v)]   # scans so far (%)
        latest = np.full(N_SIM, known[-1])                                    # latest scan, in every world
        previous = np.full(N_SIM, known[-2]) if len(known) >= 2 else None     # the one before, if any
        positive = [v <= -20 for v in known]                                  # which scans were responses
        is_ever = np.full(N_SIM, any(positive))                               # already a responder?
        last_positive = np.full(N_SIM, positive[-1])                          # latest scan a response?
        is_confirmed = np.full(N_SIM, any(a and b for a, b in zip(positive[:-1], positive[1:])))   # two in a row already?
        weeks_since_scan = rng.uniform(0, 12, N_SIM)                          # latest scan fell 0-12 weeks before the cutoff
        if patient_id == "P11":                                               # P11's week-24 scan came 0-5 weeks after the cutoff ...
            weeks_since_scan = -rng.uniform(0, 5, N_SIM)
            is_confirmed = rng.random(N_SIM) < P11_CONFIRMED                  # ... and awaits central review
    else:                                                                     # a new patient
        patient_id = new_ids[slot - N_KNOWN]                                  # their label
        latest = new_w12[:, slot - N_KNOWN].copy()                            # their simulated week-12 change
        previous = None                                                       # no earlier scan
        is_ever = latest <= -20                                               # responder at the first scan?
        last_positive = is_ever.copy()                                        # that is the latest scan
        is_confirmed = np.zeros(N_SIM, dtype=bool)                            # one scan cannot confirm
        weeks_since_scan = -rng.uniform(0, 12, N_SIM)                         # their week-12 scan fell 0-12 weeks after the cutoff
    # ---- step 2: P06's week-24 scan, after the cutoff, crossed 20% ----
    if patient_id == "P06":
        crosses = np.log1p(known[0] / 100) + donor_change <= LOG_CUT          # changes that take -18.2% past -20%
        step = donor_change[lottery(change_shares * crosses, rng.random(N_SIM))]   # one of those, per world
        previous, latest = latest, np.expm1(np.log1p(latest / 100) + step) * 100   # week 24 becomes the latest scan
        is_ever[:], last_positive[:] = True, True                             # a responder, latest scan positive
        weeks_since_scan = -rng.uniform(0, 5, N_SIM)                          # that scan came 0-5 weeks after the cutoff
    # ---- step 3: up to three further scans before the data cut ----
    n_future = np.floor((cut_week + weeks_since_scan) / 12)                   # further scans that fit before the cut
    own_change = np.log((1 + latest / 100) / (1 + previous / 100)) if previous is not None else None   # own last change
    log_remaining = np.log1p(latest / 100)                                    # remaining volume, log scale
    stopped = rng.random(N_SIM) < P_STOPPED_SHRINKING                         # has this lesion stopped changing for good?
    on_treatment = np.ones(N_SIM, dtype=bool)                                 # everyone was on treatment at the cutoff
    for scan_number in [1, 2, 3]:                                             # the next three scans
        change = donor_change[lottery(change_shares, rng.random(N_SIM))]      # borrow an observed change
        if own_change is not None:                                            # blend with their own last change
            change = OWN_HISTORY_WEIGHT * own_change + (1 - OWN_HISTORY_WEIGHT) * change
        change = np.where(stopped, 0.0, change)                               # stopped lesions do not change
        log_remaining = log_remaining + PERSISTENCE[scan_number - 1] * change # the lesion moves on, scanned or not
        on_treatment = on_treatment & (rng.random(N_SIM) >= STOP_TREATMENT)   # still on treatment?
        happens = (n_future >= scan_number) & (rng.random(N_SIM) < P_SCAN_DONE) & on_treatment   # scheduled, done, still treated
        now_positive = log_remaining <= LOG_CUT                               # a response at this scan?
        is_confirmed = is_confirmed | (happens & last_positive & now_positive)   # two responses in a row
        is_ever = is_ever | (happens & now_positive)                          # a response at any scan
        last_positive = np.where(happens, now_positive, last_positive)        # the latest scan actually done
    ever[:, slot], confirmed[:, slot] = is_ever, is_confirmed                 # store this patient

ever_count, confirmed_count = ever.sum(axis=1), confirmed.sum(axis=1)         # totals per world
for name, values, frozen in [("Ever responded", ever_count, 25.1), ("Confirmed", confirmed_count, 21.9)]:
    print(f"{name} by the data cut: {values.mean():.1f} of 32 ({values.mean() / 32:.0%}; 80% range "
          f"{np.percentile(values, 10):.0f} to {np.percentile(values, 90):.0f}); frozen forecast {frozen}")
print(f"Chance of 18 or more confirmed (55%): {np.mean(confirmed_count >= 18):.0%}; 19 or more (about 60%): {np.mean(confirmed_count >= 19):.0%}")

# %%
# ---- PLOT 4.3: ever and confirmed responders by the data cut, out of 32 -----------------------------------------------------------
# What it shows: how often each count comes up. Dashed lines: 18 of 32 (55%, Guggenheim's floor) and 19 of 32 (59%).
# Chart type: two overlaid step histograms. Alternatives: side-by-side bars; a cumulative curve.
bins = np.arange(12.5, 32.6, 1)                                               # one bin per count
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for values, color, name in [(confirmed_count, BLUE, "Confirmed"), (ever_count, ORANGE, "Ever responded")]:   # one outline each
    ax.hist(values, bins=bins, histtype="step", linewidth=LINE_WIDTH, color=color, weights=np.full(len(values), 100 / len(values)),
            label=f"{name}: {values.mean():.1f} ({np.percentile(values, 10):.0f} to {np.percentile(values, 90):.0f})")
for threshold in [18, 19]:                                                    # the bars investors use
    ax.axvline(threshold - 0.5, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)
ax.text(32.4, ax.get_ylim()[1] * 0.6, "Dashed lines:\n18 of 32 = 55%\n19 of 32 = 59%", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")
ax.set_xlabel("Responders among the 32 Part 1 patients by the data cut")      # x-axis title
ax.set_ylabel("Share of simulated worlds (%)")                                # y-axis title
ax.set_title(f"By the update: about {confirmed_count.mean():.0f} confirmed and {ever_count.mean():.0f} ever responded")   # chart title
ax.legend(loc="upper left")                                                   # which outline is which
plt.show()                                                                    # draw the chart


# %% [markdown]
# ## 5. Side effects, and is 400 mg once daily a sweet spot?
#
# ### 5a. Side effects against blood level
#
# **What is public** (Relay deck, 19 May 2026, slide 16): treatment-related side effects by arm and worst grade for all
# 32 Part 1 patients, the number of patients whose dose was reduced for a side effect, and the median share of the dose
# taken. No patient stopped because of a side effect; there was no rash or mouth sores at any dose.
#
# **Source.** Relay, *Vascular Anomalies Update*, May 2026, slide 16 ([PDF](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d)): side effects of 15% or more by
# grade, median relative dose intensity and dose reductions by arm. Pre-diabetes by arm is on slide 10 (screenshot in 1b),
# and management's comment on it is in Guggenheim's note of 19 May 2026 (bundle p. 32):
#
# ![Relay, May 2026 deck, slide 16: side effects](sources/relay_may2026_s16_side_effects.jpg)
#
# ![Guggenheim note, 19 May 2026: pre-diabetes](sources/gs_note_2026-05-19_p32_prediabetes.jpg)
#
# **Method.** The yes/no model of Section 3 with one input: the log of the arm's average blood level at full dose
# (side effects come first, dose cuts follow). Every patient in an arm gets the arm's level. Four outcomes are kept:
# side effects of grade 2 or higher, grade 3 or higher, dose reductions, and high blood sugar (the class side effect of
# PI3K-alpha drugs).
#
# **Health warning.** Exposure and dose arm are the same thing here, with 10 or 11 patients per arm: two patients move
# a rate by about 20 points.

# %%
# ---- The four outcomes, by arm (patients with the event, of 11, 11 and 10) ----------------------------------------------------
event_counts = {
    "Grade 2 or higher": [5, 4, 7],                                           # any related side effect of grade 2 or 3 (45%, 36%, 70%)
    "Grade 3 or higher": [0, 2, 2],                                           # 0%, 18%, 20%
    "Dose reduction for a side effect": [1, 4, 7],                            # patients whose dose was cut
    "High blood sugar": [0, 5, 4],                                            # any grade (0%, 45%, 40%)
}
EVENTS = list(event_counts)                                                   # in a fixed order
PREDIABETIC = {100: 1, 300: 6, 400: 1}                                        # patients pre-diabetic at the start (Relay: 8 of 32)
for event, counts in event_counts.items():                                    # print the observed rates
    print(f"{event}: " + ", ".join(f"{arm} mg {c} of {SAFETY_PATIENTS[arm]}" for arm, c in zip(ARMS, counts)))
print("Pre-diabetic at the start:", PREDIABETIC, "(6 of the 8 in the 300 mg arm)")

# %%
# ---- PLOT 5.1: observed side-effect rates by arm -------------------------------------------------------------------------------
# What it shows: for each outcome, the share of patients in each arm. Dose reductions climb steeply with dose.
# Chart type: grouped bars. Alternatives: one dot per arm joined by lines.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for k, arm in enumerate(ARMS):                                                # one bar per arm within each outcome
    rates = [event_counts[event][k] / SAFETY_PATIENTS[arm] * 100 for event in EVENTS]   # observed rates (%)
    ax.bar(np.arange(len(EVENTS)) + (k - 1) * 0.26, rates, width=0.24, color=COLOR_ARM[arm], label=f"{arm} mg BID")
ax.set_xticks(np.arange(len(EVENTS)))                                         # one group per outcome
ax.set_xticklabels([e.replace(" for a ", "\nfor a ").replace(" or higher", "\nor higher") for e in EVENTS])   # wrapped names
ax.set_ylim(0, 100)                                                           # shares
ax.set_ylabel("Patients with the event (%)")                                  # y-axis title
ax.set_title("Dose reductions climb steadily with dose")                       # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper left")                                                   # arm colours
plt.show()                                                                    # draw the chart

# %%
# ---- One yes/no model per outcome --------------------------------------------------------------------------------------------
full_level = {arm: bid_day[arm].mean() for arm in ARMS}                       # arm average at full dose (ng/mL)
log_level_safety = np.concatenate([np.full(SAFETY_PATIENTS[arm], np.log(full_level[arm])) for arm in ARMS])   # one value per patient
safety_centre, safety_spread = log_level_safety.mean(), log_level_safety.std()   # for scaling
X_safety = np.column_stack([np.ones(len(log_level_safety)), (log_level_safety - safety_centre) / safety_spread])   # a 1, then the scaled level
safety_coef = {}                                                              # outcome -> plausible (a, b) pairs
for event in EVENTS:                                                          # one outcome at a time
    happened = np.concatenate([np.arange(SAFETY_PATIENTS[arm]) < c for arm, c in zip(ARMS, event_counts[event])])   # who had it
    weight = fit_yes_no(X_safety, happened, grid_two)                         # weigh every candidate curve
    safety_coef[event] = grid_two[rng.choice(len(grid_two), size=N_DRAWS, p=weight)]   # draw plausible curves

compare_level = {"100 mg BID fed": full_level[100], "400 mg QD fasted": qd_fasted.mean(), "400 mg QD fed": qd_fed.mean(),
                 "300 mg BID fed": full_level[300], "400 mg BID fed": full_level[400]}   # regimen -> blood level (ng/mL)
COMPARE = list(compare_level)                                                 # lowest to highest
compare_scaled = (np.log([compare_level[name] for name in COMPARE]) - safety_centre) / safety_spread   # on the fitted scale
event_at = {}                                                                 # outcome -> draws x regimens
rows = []                                                                     # one row per outcome
for event in EVENTS:                                                          # each outcome
    a, b = safety_coef[event][:, [0]], safety_coef[event][:, [1]]             # intercepts and slopes, as columns
    event_at[event] = 1 / (1 + np.exp(-(a + b * compare_scaled[None, :])))    # chance at each regimen, every plausible curve
    row = {"outcome": event, "odds x per doubling of level": np.exp(np.median(safety_coef[event][:, 1]) * np.log(2) / safety_spread)}
    for column, name in enumerate(COMPARE):                                   # the model's chance at each regimen
        row[name + " (%)"] = event_at[event][:, column].mean() * 100
    qd_draws = event_at[event][:, COMPARE.index("400 mg QD fed")] * 100       # once daily with food
    row["400 mg QD fed, 80% range"] = f"{np.percentile(qd_draws, 10):.0f} to {np.percentile(qd_draws, 90):.0f}"
    rows.append(row)                                                          # add the row
safety_table = pd.DataFrame(rows)                                             # collect into a table
display(safety_table.round(1))                                                # show it (the arm columns are fitted, not observed)

# %%
# ---- PLOT 5.2 and 5.3 (two separate charts): dose reductions, then high blood sugar, against blood level ---------------------
# What they show: the fitted curve and the band holding 80% of plausible curves; dots are the observed arm rates; dashed
# lines mark 400 mg once daily with and without food.
# Chart type: a line with a band. Alternatives: draw 50 thin plausible curves instead of a band.
safety_axis = np.exp(np.linspace(np.log(1200), np.log(8500), 60))             # levels to draw over (ng/mL)
for event, title in [("Dose reduction for a side effect", "Dose reductions: once daily sits between 100 and 300 mg BID"),
                     ("High blood sugar", "High blood sugar: probably overstated at 300 mg (pre-diabetes)")]:
    a, b = safety_coef[event][:, [0]], safety_coef[event][:, [1]]             # plausible curves
    curve_draws = 1 / (1 + np.exp(-(a + b * ((np.log(safety_axis) - safety_centre) / safety_spread)[None, :])))   # draws x levels
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                   # a new single chart
    ax.fill_between(safety_axis, np.percentile(curve_draws, 10, axis=0) * 100, np.percentile(curve_draws, 90, axis=0) * 100,
                    color=ORANGE, alpha=BAND_ALPHA, linewidth=0, label="80% of plausible curves")
    ax.plot(safety_axis, curve_draws.mean(axis=0) * 100, color=ORANGE, label="Fitted curve")   # the average curve
    for k, arm in enumerate(ARMS):                                            # observed arm rates
        ax.plot(full_level[arm], event_counts[event][k] / SAFETY_PATIENTS[arm] * 100, MARKER, color=COLOR_ARM[arm],
                markersize=MARKER_SIZE + 2, label=f"{arm} mg BID: {event_counts[event][k]} of {SAFETY_PATIENTS[arm]}")
    for level, color, name in [(qd_fasted.mean(), COLOR_QD_FASTED, "QD fasted"), (qd_fed.mean(), COLOR_QD_FED, "QD fed")]:
        ax.axvline(level, color=color, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)
        ax.text(level * 1.02, 92, name, color=color, fontsize=NOTE_SIZE)
    ax.set_xscale("log")                                                      # log levels
    ax.set_xticks([1500, 2500, 4000, 6000, 8000])                             # readable ticks
    ax.set_xticklabels(["1,500", "2,500", "4,000", "6,000", "8,000"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())                         # no labels on in-between ticks
    ax.set_ylim(0, 100)                                                       # chances
    ax.set_xlabel("Average blood level at full dose (ng/mL, log scale)")      # x-axis title
    ax.set_ylabel(f"{event} (%)")                                             # y-axis title
    ax.set_title(title)                                                       # chart title
    ax.legend(loc="upper left", fontsize=NOTE_SIZE)                           # which mark is which
    plt.show()                                                                # draw the chart

# %% [markdown]
# **High blood sugar needs a caveat.** Six of the eight patients who were pre-diabetic at the start were in the
# 300 mg arm, and Relay says most high-blood-sugar events were in pre-diabetic patients. So the 300 mg rate, and with it
# the slope of the curve and the once-daily estimate, are probably too high.
#
# ### 5b. Is 400 mg once daily a sweet spot?
#
# **Net benefit** = chance of a response - `NET_BENEFIT_WEIGHT` x chance of a dose reduction. **Toy example:** a regimen
# with 60% responses and 30% dose reductions scores 60 - 30 = 30 points; one with 40% and 10% also scores 30. With a
# weight of 2 (a dose reduction counts double) they score 0 and 20, and the gentler regimen wins.
#
# For each pair of plausible curves (one for response, one for dose reductions) the regimen with the highest net
# benefit is noted; the table counts how often each regimen comes out best.

# %%
# ---- Net benefit at each regimen, for every pair of plausible curves ----------------------------------------------------------
response_at = np.column_stack([response_chance(compare_level[name], log_volume, coef).mean(axis=1) for name in COMPARE])   # draws x regimens
net = (response_at - NET_BENEFIT_WEIGHT * event_at["Dose reduction for a side effect"]) * 100   # net benefit in points
best = np.argmax(net, axis=1)                                                 # the best regimen in each pair of draws
net_table = pd.DataFrame({"regimen": COMPARE, "response (%)": response_at.mean(axis=0) * 100,
                          "dose reduction (%)": event_at["Dose reduction for a side effect"].mean(axis=0) * 100,
                          "net benefit (points)": net.mean(axis=0),
                          "best in this share of draws (%)": [np.mean(best == k) * 100 for k in range(len(COMPARE))]})
display(net_table.round(0))                                                   # show it
qd_column, column_300, column_100 = COMPARE.index("400 mg QD fed"), COMPARE.index("300 mg BID fed"), COMPARE.index("100 mg BID fed")
qd_beats_300 = np.mean(net[:, qd_column] > net[:, column_300])                # once daily scores higher than 300 mg BID
qd_beats_100 = np.mean(net[:, qd_column] > net[:, column_100])                # ... and than 100 mg BID
print(f"Once daily with food beats 300 mg BID in {qd_beats_300:.0%} of draws, and 100 mg BID in {qd_beats_100:.0%}")

# %%
# ---- PLOT 5.4: net benefit against blood level -----------------------------------------------------------------------------------
# What it shows: response chance minus dose-reduction chance (weight 1) along the blood level, with its 80% band and the
# regimens marked. The curve is flat over a wide middle range: several doses score about the same.
# Chart type: a line with a band and markers. Alternatives: bars of net benefit per regimen (table above).
response_curve = np.column_stack([response_chance(level, log_volume, coef).mean(axis=1) for level in safety_axis])   # draws x levels
a, b = safety_coef["Dose reduction for a side effect"][:, [0]], safety_coef["Dose reduction for a side effect"][:, [1]]
reduction_curve = 1 / (1 + np.exp(-(a + b * ((np.log(safety_axis) - safety_centre) / safety_spread)[None, :])))   # draws x levels
net_curve = (response_curve - NET_BENEFIT_WEIGHT * reduction_curve) * 100     # draws x levels
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.fill_between(safety_axis, np.percentile(net_curve, 10, axis=0), np.percentile(net_curve, 90, axis=0), color=GREY, alpha=BAND_ALPHA, linewidth=0)
ax.plot(safety_axis, net_curve.mean(axis=0), color=INK, label="Net benefit (response - dose reduction)")   # the average
for k, name in enumerate(COMPARE):                                            # mark each regimen
    color = regimen_color.get(name, COLOR_ARM[400])                           # its colour
    ax.plot(compare_level[name], net[:, k].mean(), MARKER, color=color, markersize=MARKER_SIZE + 2)
    ax.text(compare_level[name], net[:, k].mean() + 4, name.replace(" fed", ""), color=INK, fontsize=NOTE_SIZE, ha="center")
ax.axhline(0, color=INK_SOFT, linewidth=THIN_LINE)                            # zero line
ax.set_xscale("log")                                                          # log levels
ax.set_xticks([1500, 2500, 4000, 6000, 8000])                                 # readable ticks
ax.set_xticklabels(["1,500", "2,500", "4,000", "6,000", "8,000"])
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_xlabel("Average blood level (ng/mL, log scale)")                       # x-axis title
ax.set_ylabel("Net benefit (points)")                                         # y-axis title
ax.set_title("Net benefit is flat from 100 mg BID to once daily, then falls")  # chart title
ax.legend(loc="lower left")                                                   # the line
plt.show()                                                                    # draw the chart

# %% [markdown]
# **Reading it.** Response rises with exposure, but dose reductions rise faster beyond about 4,000 ng/mL. With a
# dose reduction counted as heavily as a response, 400 mg once daily scores at least as well as 100 mg twice daily and
# usually better than 300 mg twice daily. Counting dose reductions double favours the lower doses; counting them half
# favours 300 mg (change `NET_BENEFIT_WEIGHT` to see).

# %% [markdown]
# ### 5c. Where 400 mg once daily sits, measure by measure
#
# **Toy example: a position between two points.** If 100 mg twice daily gives 2,000 and 300 mg gives 4,000, a regimen
# giving 3,500 sits 75% of the way from the first to the second: (3,500 - 2,000) / (4,000 - 2,000). 0% means "like
# 100 mg twice daily", 100% means "like 300 mg twice daily". Putting every measure on this scale shows at a glance where
# once daily lands on exposure, coverage, response and side effects.

# %%
# ---- Each measure for 100 mg BID, 400 mg QD (fed and fasted) and 300 mg BID ---------------------------------------------------
print(f"Toy: (3,500 - 2,000) / (4,000 - 2,000) = {(3500 - 2000) / (4000 - 2000):.0%} of the way")
column = {name: COMPARE.index(name) for name in COMPARE}                     # regimen -> column in the side-effect draws
measures = [                                                                  # (measure, 100 mg BID, QD fed, QD fasted, 300 mg BID, unit)
    ("Average level (ng/mL)", *[exposure_table.loc[n, "average level (ng/mL)"] for n in ["100 mg BID fed", "400 mg QD fed", "400 mg QD fasted", "300 mg BID fed"]], ",.0f"),
    ("Trough level (ng/mL)", *[exposure_table.loc[n, "trough (ng/mL)"] for n in ["100 mg BID fed", "400 mg QD fed", "400 mg QD fasted", "300 mg BID fed"]], ",.0f"),
    ("Hours a day above IC80", *[exposure_table.loc[n, "hours above IC80, average over patients"] for n in ["100 mg BID fed", "400 mg QD fed", "400 mg QD fasted", "300 mg BID fed"]], ".0f"),
    ("Pathway inhibition (% of max)", *[exposure_table.loc[n, "inhibition, share of maximum (%)"] for n in ["100 mg BID fed", "400 mg QD fed", "400 mg QD fasted", "300 mg BID fed"]], ".0f"),
    ("Week-12 response (%)", p_100.mean() * 100, p_qd_fed.mean() * 100, p_qd_fasted.mean() * 100, p_300.mean() * 100, ".0f"),
    ("Dose reduction (%)", *[event_at["Dose reduction for a side effect"][:, column[n]].mean() * 100 for n in ["100 mg BID fed", "400 mg QD fed", "400 mg QD fasted", "300 mg BID fed"]], ".0f"),
    ("High blood sugar (%)", *[event_at["High blood sugar"][:, column[n]].mean() * 100 for n in ["100 mg BID fed", "400 mg QD fed", "400 mg QD fasted", "300 mg BID fed"]], ".0f"),
]
ladder = pd.DataFrame([m[:5] for m in measures], columns=["measure", "100 mg BID", "400 mg QD fed", "400 mg QD fasted", "300 mg BID"]).set_index("measure")
ladder["QD fed: % of the way from 100 to 300 mg BID"] = (ladder["400 mg QD fed"] - ladder["100 mg BID"]) / (ladder["300 mg BID"] - ladder["100 mg BID"]) * 100
ladder["QD fasted: % of the way"] = (ladder["400 mg QD fasted"] - ladder["100 mg BID"]) / (ladder["300 mg BID"] - ladder["100 mg BID"]) * 100
display(ladder.round(0))                                                      # show it
print("Once daily with food sits between 100 and 300 mg BID on every measure:", bool(ladder["QD fed: % of the way from 100 to 300 mg BID"].between(0, 100).all()))

# %%
# ---- PLOT 5.5: where once daily sits between 100 mg and 300 mg twice daily, on each measure ---------------------------------------
# What it shows: one row per measure. 0% (left line) = 100 mg BID, 100% (right line) = 300 mg BID. Filled dot: 400 mg once
# daily with food; hollow dot: fasted. The text gives the actual values (100 mg BID / QD fed / 300 mg BID).
# Chart type: a dot plot on a common 0-100% scale (measures have different units). Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
rows_y = np.arange(len(ladder))[::-1]                                         # first measure at the top
for edge, label in [(0, "100 mg BID"), (100, "300 mg BID")]:                  # the two reference doses
    ax.axvline(edge, color=COLOR_ARM[100] if edge == 0 else COLOR_ARM[300], linewidth=LINE_WIDTH)
    ax.text(edge, len(ladder) - 0.35, label, color=INK, fontsize=NOTE_SIZE, ha="center")
ax.hlines(rows_y, 0, 100, color=GRID_COLOR, linewidth=LINE_WIDTH * 2, zorder=1)   # a track per measure
ax.plot(ladder["QD fasted: % of the way"], rows_y, MARKER, markerfacecolor="white", markeredgecolor=COLOR_QD_FASTED,
        markeredgewidth=2, markersize=MARKER_SIZE + 2, linestyle="none", label="400 mg QD fasted", zorder=3)
ax.plot(ladder["QD fed: % of the way from 100 to 300 mg BID"], rows_y, MARKER, color=COLOR_QD_FED, markersize=MARKER_SIZE + 3,
        linestyle="none", label="400 mg QD with food", zorder=4)
for y, (measure, row) in zip(rows_y, ladder.iterrows()):                      # print the actual values
    unit = [m[5] for m in measures if m[0] == measure][0]                     # number format for this measure
    ax.text(103, y, f"{row['100 mg BID']:{unit}} / {row['400 mg QD fed']:{unit}} / {row['300 mg BID']:{unit}}",
            va="center", fontsize=NOTE_SIZE, color=INK_SOFT)
ax.set_yticks(rows_y)                                                         # one row per measure
ax.set_yticklabels(ladder.index)                                              # measure names
ax.set_xlim(-25, 150)                                                         # room for the value labels
ax.set_ylim(-1.7, len(ladder) - 0.1)                                          # room for the top labels and, at the bottom, the legend
ax.set_xticks([0, 25, 50, 75, 100])                                           # the scale
ax.set_xlabel("Position between 100 mg BID (0%) and 300 mg BID (100%)")      # x-axis title
ax.set_title("Once daily with food: between 100 and 300 mg BID")             # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower center", fontsize=NOTE_SIZE, ncol=2)                     # which dot is which, under the rows
plt.show()                                                                    # draw the chart

# %% [markdown]
# **Reading it.** With food, once daily lands inside the range on every measure: about three quarters of the way to
# 300 mg on hours above IC80, pathway inhibition and response (74-79%), two thirds on average level, and only a little
# over halfway on trough level, dose reductions and high blood sugar (52-61%). That gap is the sweet-spot argument: most
# of 300 mg's benefit for a smaller share of its side effects. Without food once daily slides towards 100 mg twice daily.


# %% [markdown]
# ## 6. Zovegalisib against alpelisib, on paper and in practice
#
# Relay sets zovegalisib's ~60% response beside alpelisib's 27% (the Vijoice label). This section asks two questions.
# **On paper:** is the gap the drug, or the way the two trials counted and whom they treated? **In practice:** what do
# patients actually get from alpelisib, given the doses they take and how long they stay on it?
#
# ### 6a. On paper: the same ages, the same way of counting
#
# Alpelisib's data come from EPIK-P1, a look-back at 57 patients treated under compassionate use (FDA review of
# NDA 215039). Response was read at week 24. By age group:
#
# | Age group | Dose | Patients scanned at week 24 | Responders (unconfirmed) |
# |---|---|---|---|
# | 2-5 | 50 mg | 7 | 2 |
# | 6-11 | 50 mg | 7 | 1 |
# | 12-17 | 50 mg | 9 | 4 |
# | Adults | 250 mg | 9 | 5 |
#
# **Toy example: two clinics, one drug.** A drug helps 60% of adults and 20% of children. Clinic A treats 80 adults and
# 20 children: 52% respond. Clinic B treats 20 adults and 80 children: 28% respond. Same drug, different patients. To
# compare fairly, give clinic B's rates clinic A's mix (*standardising*).
#
# **Toy example: is 6 of 10 better than 5 of 10?** Each count leaves the true rate uncertain (a beta curve, like the
# weights of Plot 3.1). Draw a plausible rate for each many times and count how often the first is higher: about two
# times in three. Far from proof.
#
# **Sources.** The by-age table is Table 7 of the FDA's multidisciplinary review of Vijoice (NDA 215039, printed page
# 58; [PDF on accessdata.fda.gov](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000MultidisciplineR.pdf)). The label's 10 of 37 is on printed page 90. The FDA PDF could not be
# downloaded into this workspace, so no screenshot; the same table is reproduced on page 45 of Guggenheim's initiation
# (3 September 2025), with Novartis's 42-month median time on drug and Vijoice's list price, used in 6e:
#
# ![Guggenheim initiation, 3 Sep 2025, page 45](sources/gs_initiation_2025-09-03_p45_alpelisib.jpg)

# %%
# ---- Alpelisib by age (FDA review: starting lesion volumes in mL, and week-24 results) ---------------------------------------
alpelisib_text = """group,dose_mg,n_baseline,size_median_mL,size_min_mL,size_max_mL,n_week24,responders
Age 2-5,50,8,333,3,1000,7,2
Age 6-11,50,8,993,50,4453,7,1
Age 12-17,50,10,531,15,4719,9,4
Adults,250,11,2106,17,6942,9,5
"""
alp = pd.read_csv(io.StringIO(alpelisib_text)).set_index("group")             # one row per age group
assert alp["n_baseline"].sum() == 37 and alp["n_week24"].sum() == 32 and alp["responders"].sum() == 12   # matches the publications
ZOVEGA_BY_AGE = {"Adults": (9, 14), "Age 12-17": (3, 6)}                      # zovegalisib week 12 by age (fits Relay's 64% and 50%)

# ---- Toy examples in code ---------------------------------------------------------------------------------------------------------
print(f"Toy: clinic A {0.8 * 60 + 0.2 * 20:.0f}%, clinic B {0.2 * 60 + 0.8 * 20:.0f}%, clinic B with A's mix {0.8 * 60 + 0.2 * 20:.0f}%")
print(f"Toy: chance 6 of 10 is truly better than 5 of 10: {np.mean(rng_toy.beta(7, 5, 100000) > rng_toy.beta(6, 6, 100000)):.0%}")

# ---- Plausible true rates for each count (beta curves) ---------------------------------------------------------------------------
def plausible_rates(responders, patients_n):
    """Draws of the true response rate after 'responders' of 'patients_n' (a beta curve, flat starting point)."""
    return rng.beta(1 + responders, 1 + patients_n - responders, N_DRAWS)


label_rate = plausible_rates(10, 37)                                          # the label: confirmed, all 37 (no scan = no response)
unconfirmed_rate = plausible_rates(12, 32)                                    # counted like zovegalisib: unconfirmed, scanned patients
age12_rate = plausible_rates(9, 18)                                           # ages 12 and over
adult_rate = plausible_rates(5, 9)                                            # adults on 250 mg, unconfirmed
teen_rate = plausible_rates(4, 9)                                             # ages 12-17 on 50 mg
standardised_rate = 14 / 20 * adult_rate + 6 / 20 * teen_rate                 # alpelisib with zovegalisib's age mix (14 adults, 6 teens)
zovega_rate = plausible_rates(12, 20)                                         # zovegalisib, all 20, week 12
bridge = [("Label: confirmed, all 37,\nno scan = no response", label_rate, "10 of 37", 10 / 37),
          ("Counted like zovegalisib:\nunconfirmed, scanned patients", unconfirmed_rate, "12 of 32", 12 / 32),
          ("Same ages as zovegalisib:\n12 and over", age12_rate, "9 of 18", 9 / 18),
          ("Same ages and age mix:\n14 adults to 6 teenagers", standardised_rate, "weighted", 14 / 20 * 5 / 9 + 6 / 20 * 4 / 9),
          ("Zovegalisib, week 12", zovega_rate, "12 of 20", 12 / 20)]       # (row name, draws, count, observed rate)
for name, draws_, count, observed in bridge[:-1]:                             # print the alpelisib rows
    print(f"{name.replace(chr(10), ' ')}: {observed:.0%} ({count}); chance zovegalisib's 12 of 20 is truly higher: {np.mean(zovega_rate > draws_):.0%}")

# %%
# ---- PLOT 6.1: the gap narrows as the comparison is made fairer -----------------------------------------------------------------
# What it shows: alpelisib's response rate under four ways of counting, each fairer than the last, and zovegalisib's
# rate at the bottom. Lines span 80% of plausible true rates.
# Chart type: dots with range lines. Alternatives: bars; a waterfall-style "bridge".
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.5))                 # one chart, a little taller
for position, (name, draws_, count, observed) in enumerate(bridge):           # one row each
    color = COLOR_ZOVEGA if name.startswith("Zovegalisib") else COLOR_ALPELISIB   # one colour per drug
    ax.plot([np.percentile(draws_, 10) * 100, np.percentile(draws_, 90) * 100], [position, position], color=color)   # 80% range
    ax.plot(observed * 100, position, MARKER, color=color, markersize=MARKER_SIZE + 2)   # the observed rate
    ax.text(np.percentile(draws_, 90) * 100 + 1.5, position, f"{observed:.0%} ({count})", va="center", color=INK, fontsize=NOTE_SIZE)
ax.set_yticks(np.arange(len(bridge)))                                         # one tick per row
ax.set_yticklabels([row[0] for row in bridge], fontsize=NOTE_SIZE)            # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_xlim(0, 100)                                                           # rates
ax.set_xlabel("Response rate (%): at least 20% off the lesion volume")        # x-axis title
ax.set_title("On paper, most of the 27% vs 60% gap is counting and age")      # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plt.show()                                                                    # draw the chart

# %% [markdown]
# **Reading it.** The label's 27% counts only *confirmed* responses and treats patients without a scan as failures;
# counted like zovegalisib it is 38%. Sixteen of alpelisib's 37 patients were under 12 and on a fifth of the adult dose.
# Among patients aged 12 and over, alpelisib's rate is 50%; with zovegalisib's age mix, about 52%. What remains is a gap
# of under ten points with wide uncertainty. On paper, against alpelisib's **full** adult dose, the two drugs cannot be
# told apart.
#
# ### 6b. On paper: lesion size
#
# Zovegalisib's starting volumes are known one by one; for alpelisib only the smallest, median and largest of each age
# group are public. **Toy example:** five patients with smallest 10 mL, median 100 mL and largest 1,000 mL are rebuilt as
# 10, 32, 100, 316, 1,000 mL (evenly spaced on a log scale). A guess at the shape, used only to compare sizes.

# %%
# ---- Rebuild each alpelisib age group from its smallest, median and largest volume ---------------------------------------------
print("Toy: rebuilt sizes (mL):", np.round(10 ** np.interp(np.linspace(0, 1, 5), [0, 0.5, 1], [1, 2, 3])).astype(int))
rebuilt = {}                                                                  # age group -> rebuilt volumes (litres)
for group, row in alp.iterrows():                                             # one age group at a time
    places = np.linspace(0, 1, int(row["n_baseline"]))                        # evenly spaced from smallest (0) to largest (1)
    log_sizes = np.interp(places, [0, 0.5, 1], np.log10([row["size_min_mL"], row["size_median_mL"], row["size_max_mL"]]))
    rebuilt[group] = 10 ** log_sizes / 1000                                   # back from logs, mL to litres
zovega_sizes = patients["baseline_L"].values                                  # zovegalisib's 20 volumes (litres)
print(f"Median starting volume: zovegalisib {np.median(zovega_sizes):.2f} L; alpelisib adults {alp.loc['Adults', 'size_median_mL'] / 1000:.2f} L, "
      f"ages 12-17 {alp.loc['Age 12-17', 'size_median_mL'] / 1000:.2f} L")

# ---- Zovegalisib once daily, given alpelisib adults' lesions ---------------------------------------------------------------------
p_qd_at_alp_adults = response_chance(qd_fed.mean(), np.log10(rebuilt["Adults"]), coef).mean(axis=1)   # model of Section 3
print(f"Zovegalisib 400 mg QD at alpelisib adults' lesion sizes: {p_qd_at_alp_adults.mean():.0%} "
      f"({np.percentile(p_qd_at_alp_adults, 10):.0%} to {np.percentile(p_qd_at_alp_adults, 90):.0%}), "
      f"against {p_qd_fed.mean():.0%} at zovegalisib's own lesion sizes")

# %%
# ---- PLOT 6.2: starting lesion volumes in the two trials -------------------------------------------------------------------
# What it shows: each zovegalisib patient is a dot; for each alpelisib age group, a line from smallest to largest with the
# rebuilt patients as ticks and the median as a diamond.
# Chart type: dots and range lines on a log axis. Alternatives: box plots.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(zovega_sizes, np.zeros(N_KNOWN), MARKER, color=COLOR_ZOVEGA, alpha=0.7, label="Zovegalisib patient")   # the 20 known
ax.plot(np.median(zovega_sizes), 0, "D", color=INK, markersize=MARKER_SIZE + 1, label="Median")   # their median
for position, (group, row) in enumerate(alp.iterrows(), start=1):             # one row per alpelisib age group
    ax.plot([row["size_min_mL"] / 1000, row["size_max_mL"] / 1000], [position, position], color=COLOR_ALPELISIB, linewidth=THIN_LINE)
    ax.plot(rebuilt[group], np.full(len(rebuilt[group]), position), "|", color=COLOR_ALPELISIB, markeredgecolor=COLOR_ALPELISIB,
            markeredgewidth=1.8, markersize=12, label="Alpelisib patient (rebuilt)" if position == 1 else None)
    ax.plot(row["size_median_mL"] / 1000, position, "D", color=INK, markersize=MARKER_SIZE + 1)   # published median
ax.set_xscale("log")                                                          # sizes span four orders of magnitude
ax.set_xticks([0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10])                        # readable ticks
ax.set_xticklabels(["3 mL", "10 mL", "30 mL", "0.1 L", "0.3 L", "1 L", "3 L", "10 L"])
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_yticks(np.arange(5))                                                   # five rows
ax.set_yticklabels(["Zovegalisib\n(ages 12-63)"] + [f"Alpelisib\n{g.lower()}" for g in alp.index])   # row names
ax.set_ylim(5.2, -0.5)                                                        # zovegalisib on top; room at the bottom for the legend
ax.set_xlabel("Target-lesion volume at the start (log scale)")                # x-axis title
ax.set_title("Alpelisib's adults started with larger lesions")                # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower center", ncol=3)                                         # one row under the data
plt.show()                                                                    # draw the chart

# %% [markdown]
# Overall the two trials started from similar lesions, but alpelisib's adults (the only patients on the full dose) had
# lesions about three times larger than zovegalisib's typical patient. Given those larger lesions, the model expects
# 400 mg once daily to respond less often than at zovegalisib's own sizes. That number is the fair "on paper" match for
# alpelisib's adults (Plot 6.5).
#
# ### 6c. In practice: which alpelisib doses do patients take?
#
# Vijoice comes as 50, 125 and 250 mg tablets. Children start on 50 mg; adults take 250 mg. The 125 mg tablet lets doses
# move: in EPIK-P1, 10 of 28 children aged 6 or more had their dose raised and 4 of 18 adults had theirs lowered. So a
# 125 mg prescription can be a child stepped up or an adult stepped down, but **a 250 mg prescription can only be an
# adult on the full dose**.
#
# **The data.** Guggenheim's note of 12 March 2026 (pages 6-7) charts IQVIA prescription counts for Vijoice by month,
# April 2022 to January 2026: all fills, the share new to the brand, and the share of each tablet strength. The values
# below were read off those charts (totals are printed on the chart; shares measured to about half a point).
#
# **Source.** Guggenheim note, 12 March 2026, page 7 (bundle p. 77): IQVIA Vijoice prescriptions by tablet strength.
#
# ![Guggenheim note, 12 Mar 2026, p. 7: dose mix](sources/gs_note_2026-03-12_p7_iqvia_dose_mix.jpg)

# %%
# ---- Vijoice prescriptions by month (IQVIA, read off the 12 Mar 2026 note) ---------------------------------------------------
# fills = all prescriptions (TRx); new_to_brand_pct = share for patients new to Vijoice (NBRx); doseXX_pct = share by strength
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
vijoice = pd.read_csv(io.StringIO(vijoice_text), parse_dates=["month"])       # one row per month
vijoice["new_to_brand"] = vijoice["fills"] * vijoice["new_to_brand_pct"] / 100   # new-to-brand fills per month
assert len(vijoice) == 46 and np.allclose(vijoice[["dose50_pct", "dose125_pct", "dose250_pct"]].sum(axis=1), 100, atol=0.2)
recent, previous_year = vijoice.tail(RECENT_MONTHS), vijoice.iloc[-2 * RECENT_MONTHS:-RECENT_MONTHS]   # last 12 months, and the 12 before
share_250 = recent["dose250_pct"].mean() / 100                                # share of fills that are 250 mg, recently
print(f"Last {RECENT_MONTHS} months: 50 mg {recent['dose50_pct'].mean():.0f}%, 125 mg {recent['dose125_pct'].mean():.0f}%, "
      f"250 mg {share_250:.0%} of fills; first year: 250 mg {vijoice.iloc[2:14]['dose250_pct'].mean():.0f}%")

# %%
# ---- PLOT 6.3: share of Vijoice fills by tablet strength --------------------------------------------------------------------
# What it shows: each month's fills split by strength. The 250 mg slice has stayed between about 5% and 15% since launch;
# the shift over time is from 50 mg to 125 mg.
# Chart type: stacked area (parts of a whole over time). Alternatives: three separate lines.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.stackplot(vijoice["month"], vijoice["dose50_pct"], vijoice["dose125_pct"], vijoice["dose250_pct"],
             colors=[COLOR_VIJOICE_DOSE[50], COLOR_VIJOICE_DOSE[125], COLOR_VIJOICE_DOSE[250]],
             labels=["50 mg (children's starting dose)", "125 mg (children stepped up, or adults stepped down)", "250 mg (adults, full dose)"],
             edgecolor="white", linewidth=0.5)                                # three bands stacked to 100%
ax.set_ylim(0, 100)                                                           # shares
ax.set_xlim(vijoice["month"].iloc[0], vijoice["month"].iloc[-1])              # April 2022 to January 2026
ax.set_ylabel("Share of Vijoice fills (%)")                                   # y-axis title
ax.set_title("Only about one Vijoice fill in eight is the 250 mg adult dose") # chart title
ax.legend(loc="lower left", fontsize=NOTE_SIZE)                               # which band is which
plt.show()                                                                    # draw the chart

# %% [markdown]
# **What share of adults take the full dose?** IQVIA does not split prescriptions by age, so a guess is needed.
# **Toy example:** of 100 fills, 33 are for adults and 12 are 250 mg. Only adults take 250 mg, so 12 / 33 = 36% of adults
# are on the full dose and 64% on a lower one. If adults were half the fills, it would be 12 / 50 = 24%. EPIK-P1 had 18
# adults among 57 patients, and the median patient at US vascular-anomaly centres is 10 to 11 years old (KOL, GS note,
# 22 Mar 2026), so a third is the base guess (`ADULT_SHARE`).

# %%
full_dose_share = {s: min(1.0, share_250 / s) for s in ADULT_SHARE_TESTS}     # adult share of fills -> adults on 250 mg
for s, value in full_dose_share.items():                                      # print each guess
    print(f"Adults {s:.0%} of fills -> {value:.0%} of adults on 250 mg")
adults_full = full_dose_share[ADULT_SHARE]                                    # the base case
trial_full = 1 - 4 / 18                                                       # EPIK-P1: 14 of 18 adults never had a dose reduction

# %%
# ---- PLOT 6.4: share of adults on the full 250 mg dose, by the assumed adult share of fills ----------------------------------
# What it shows: (250 mg share of fills) / (adult share of fills), with the three guesses marked; dashed = EPIK-P1.
# Chart type: a sensitivity curve over the unknown input. Alternatives: a small table of the three guesses.
adult_axis = np.linspace(0.15, 0.6, 100)                                      # possible adult shares
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(adult_axis * 100, np.minimum(1, share_250 / adult_axis) * 100, color=COLOR_ALPELISIB, label="Real world (IQVIA, last 12 months)")
for s, value in full_dose_share.items():                                      # the three guesses
    ax.plot(s * 100, value * 100, MARKER, color=COLOR_ALPELISIB, markersize=MARKER_SIZE + 1)
    ax.text(s * 100 + 1, value * 100 + 2, f"{value:.0%}", color=INK, fontsize=NOTE_SIZE)
ax.axhline(trial_full * 100, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the trial
ax.text(16, trial_full * 100 + 2, f"EPIK-P1: {trial_full:.0%} of adults never reduced", color=INK_SOFT, fontsize=NOTE_SIZE)
ax.set_xlim(15, 60)                                                           # plausible range
ax.set_ylim(0, 100)                                                           # shares
ax.set_xlabel("Assumed share of Vijoice fills that are for adults (%)")       # x-axis title
ax.set_ylabel("Adults on the full 250 mg dose (%)")                           # y-axis title
ax.set_title("In practice most adults take a reduced alpelisib dose")         # chart title
ax.legend(loc="upper right")                                                  # the line
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 6d. In practice: what response does alpelisib give at those doses?
#
# Adult response at each dose: 250 mg from EPIK-P1 (5 of 9 unconfirmed at week 24; 3 of 11 confirmed), 125 mg from
# EPIK-P2 (11% of 54 at week 16, 17% of 56 at week 48; Canaud et al., via the GS note of 12 Mar 2026, page 15; the note's
# text on page 16 says 23% for adults at week 48, but its exhibit gives 23% for children and 17% for adults).
#
# **Toy example: blending two rates.** If a third of adults take 250 mg (56% respond) and two thirds take 125 mg (17%),
# the blend is 1/3 x 56% + 2/3 x 17% = 30%. To carry the uncertainty, each rate is drawn from its beta curve and blended
# draw by draw. The blend uses the unconfirmed week-24 count for 250 mg and the week-48 count for 125 mg: both generous
# to alpelisib against zovegalisib's week-12 count.
#
# **Source.** Guggenheim note, 12 March 2026, page 15 (bundle p. 85), citing Canaud et al. (EPIK-P2, Blood 2024; ASPHO
# 2025). The trial's registry entry: [NCT04589650 on ClinicalTrials.gov](https://clinicaltrials.gov/study/NCT04589650).
#
# ![Guggenheim note, 12 Mar 2026, p. 15: alpelisib benchmarks](sources/gs_note_2026-03-12_p15_epik_p2.jpg)

# %%
print(f"Toy: blended response {(1 / 3) * 0.56 + (2 / 3) * 0.17:.0%}")
rate_125_w16 = rng.beta(1 + 0.11 * 54, 1 + 0.89 * 54, N_DRAWS)               # 125 mg, week 16 (responders = rate x patients)
rate_125_w48 = rng.beta(1 + 0.17 * 56, 1 + 0.83 * 56, N_DRAWS)               # 125 mg, week 48
rate_250_confirmed = plausible_rates(3, 11)                                   # 250 mg, confirmed
blend = adults_full * adult_rate + (1 - adults_full) * rate_125_w48           # adults on the real-world dose mix
response_rows = [("Alpelisib 125 mg, week 16 (EPIK-P2)", rate_125_w16, COLOR_ALPELISIB),
                 ("Alpelisib 125 mg, week 48 (EPIK-P2)", rate_125_w48, COLOR_ALPELISIB),
                 ("Alpelisib 250 mg, week 24, confirmed", rate_250_confirmed, COLOR_ALPELISIB),
                 ("Alpelisib 250 mg, week 24, unconfirmed", adult_rate, COLOR_ALPELISIB),
                 ("Alpelisib, real-world dose mix", blend, COLOR_VIJOICE_DOSE[250]),
                 ("Zovegalisib QD, alpelisib adults' lesions", p_qd_at_alp_adults, COLOR_ZOVEGA),
                 ("Zovegalisib QD, own lesions (forecast)", p_qd_fed, COLOR_ZOVEGA)]   # (row name, draws, colour)
qd_beats_blend = np.mean(p_qd_at_alp_adults > blend)                          # chance once daily (adults' lesions) beats the blend
print(f"Adults on alpelisib's real-world dose mix: {blend.mean():.0%} ({np.percentile(blend, 10):.0%} to {np.percentile(blend, 90):.0%})")
print(f"Chance zovegalisib QD at alpelisib adults' lesions beats it: {qd_beats_blend:.0%}; "
      f"beats alpelisib's full adult dose (unconfirmed): {np.mean(p_qd_at_alp_adults > adult_rate):.0%}")

# %%
# ---- PLOT 6.5: adult response rates by drug, dose and scan --------------------------------------------------------------------
# What it shows: bars = average response rate, lines = 80% range. Orange: alpelisib; dark orange: alpelisib as actually
# dosed; blue: zovegalisib 400 mg once daily (forecast), at alpelisib adults' lesion sizes and at its own.
# Chart type: horizontal bars with ranges. Alternatives: dots with ranges.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 1.15))                # one chart, a little taller for seven rows
for position, (name, draws_, color) in enumerate(response_rows):              # one bar per row
    y = len(response_rows) - 1 - position                                     # first row at the top
    ax.barh(y, draws_.mean() * 100, height=BAR_SIZE, color=color)             # the bar
    ax.plot([np.percentile(draws_, 10) * 100, np.percentile(draws_, 90) * 100], [y, y], color=INK, linewidth=THIN_LINE, marker="")   # 80% range
    ax.text(np.percentile(draws_, 90) * 100 + 1.5, y, f"{draws_.mean():.0%}", va="center", color=INK, fontsize=NOTE_SIZE)
ax.set_yticks(np.arange(len(response_rows))[::-1])                            # one row each
ax.set_yticklabels([name for name, _, _ in response_rows], fontsize=NOTE_SIZE)   # row names
ax.set_xlim(0, 100)                                                           # rates
ax.set_xlabel("Response rate in adults (%); bar = average, line = 80% range")  # x-axis title
ax.set_title(f"Adults: alpelisib as dosed {blend.mean():.0%}; zovegalisib QD {p_qd_at_alp_adults.mean():.0%}-{p_qd_fed.mean():.0%}")   # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plt.show()                                                                    # draw the chart

# %% [markdown]
# **Reading it.** At its full dose alpelisib's adult rate (56% unconfirmed, 27% confirmed) is in the same range as
# zovegalisib once daily given the same larger lesions. But most adults do not take the full dose: on the real-world dose
# mix, about three in ten respond, and zovegalisib once daily is very likely ahead.


# %% [markdown]
# ### 6e. In practice: how long do patients stay on alpelisib?
#
# Three sources disagree:
#
# * **The trial.** In EPIK-P1, 5 of 57 patients stopped over a mean of 22 months on drug (FDA review).
# * **Novartis**, as quoted in Guggenheim's initiation (3 Sep 2025): a median of 42 months on Vijoice.
# * **Prescriptions.** Vijoice fills went flat from late 2024 while new patients kept arriving (GS note, 12 Mar 2026).
#   Relay says patients "cycle on and off" because of side effects; the KOL says patients stop because alpelisib is not
#   tolerable, not because it fails (GS note, 25 May 2026).
#
# **Sources.** EPIK-P1 disposition (52 of 57 still treated, 5 stopped) and time on drug (mean 22.0 months) are on printed
# pages 78 and 123 of the [FDA review](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000MultidisciplineR.pdf). Novartis's 42 months is on page 45 of the initiation (screenshot in 6a).
# The prescription counts are on page 6 of the 12 March 2026 note (bundle p. 76):
#
# ![Guggenheim note, 12 Mar 2026, p. 6: TRx and NBRx](sources/gs_note_2026-03-12_p6_iqvia_trx_nbrx.jpg)
#
# Relay on patients cycling on and off alpelisib (Guggenheim Healthcare Innovation Conference, November 2026; transcript
# bundle p. 12) and on ~5,000 patients treated (Jefferies Healthcare Conference, 3 June 2026; p. 54):
#
# ![Guggenheim conference, Nov 2026 transcript excerpt](sources/transcript_guggenheim_2026-11_p12_cycle_on_off.jpg)
#
# ![Jefferies, June 2026 transcript excerpt](sources/transcript_jefferies_2026-06_p54_5000_treated.jpg)
#
# **The bathtub rule (toy example).** Water flows into a tub at a steady rate and each drop stays a while before
# draining. Once the level is steady, *level = inflow x average time each drop stays*. For a drug: 10 patients start each
# month and each stays 4 months; after 4 months there are always 40 on drug, and 40 / 10 recovers the 4 months. If the
# tub is still filling, the outflow is the inflow minus the rise, so *average stay = on drug / (new starts - monthly
# rise)*. (In queueing theory this is Little's law.)

# %%
# ---- Toy example in code: 10 starts a month, stays averaging 4 months ------------------------------------------------------
TOY_MONTHS = 24                                                               # months simulated
toy_fixed = [min(month + 1, 4) * 10 for month in range(TOY_MONTHS)]          # every patient stays exactly 4 months
toy_stays = rng_toy.exponential(4.0, size=(TOY_MONTHS, 10))                   # random stays, 4 months on average
toy_random = [np.sum(toy_stays[:month + 1] > (month - np.arange(month + 1) + 0.5)[:, None]) for month in range(TOY_MONTHS)]   # on drug mid-month
print(f"Toy: on drug / starts per month = {toy_fixed[-1] / 10:.1f} months (fixed stays), {np.mean(toy_random[12:]) / 10:.1f} (random stays)")

# %%
# ---- PLOT 6.6 (toy): patients on drug when 10 start each month -------------------------------------------------------------
# What it shows: with 4-month stays the count levels off at 40 = 10 x 4; with random stays it wobbles around the same level.
# Chart type: lines over time. Alternatives: a bar per month.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(np.arange(1, TOY_MONTHS + 1), toy_fixed, color=BLUE, label="Every patient stays exactly 4 months")
ax.plot(np.arange(1, TOY_MONTHS + 1), toy_random, color=ORANGE, label="Stays vary, 4 months on average")
ax.axhline(40, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)  # the steady level
ax.text(5, 41.5, "10 starts a month x 4 months = 40", color=INK_SOFT, fontsize=NOTE_SIZE)
ax.set_ylim(0, 60)                                                            # room above the line
ax.set_xlabel("Month")                                                        # x-axis title
ax.set_ylabel("Patients on drug")                                             # y-axis title
ax.set_title("Toy example: on drug = starts per month x average stay (toy)")  # chart title
ax.legend(loc="lower right")                                                  # which line is which
plt.show()                                                                    # draw the chart

# %% [markdown]
# **Applying it to Vijoice.** One fill is a 28-day pack, so fills per month is close to patients on drug that month.
# Check: 2025 fills x list price should land near Guggenheim's estimate of about $259 million of Vijoice sales in 2025.
# New starts come from IQVIA's new-to-brand count, which also counts a patient restarting after a break, so the stay
# below is per **treatment episode**: exactly the "cycling" Relay describes.

# %%
GS_VM_SALES_2025 = 259.0                                                      # Guggenheim's 2025 Vijoice (vascular) sales estimate ($ million)
fills_2025 = vijoice.loc[vijoice["month"].dt.year == 2025, "fills"].sum()     # all 2025 fills
print(f"Check: {fills_2025:,} fills in 2025 x ${VIJOICE_PRICE:,.0f} = ${fills_2025 * VIJOICE_PRICE / 1e6:.0f} million "
      f"(Guggenheim: ${GS_VM_SALES_2025:.0f} million after discounts), so one fill is about one month of drug")
on_drug = recent["fills"].mean()                                              # patients on drug per month, last 12 months
starts = recent["new_to_brand"].mean()                                        # new starts per month
rise = (recent["fills"].mean() - previous_year["fills"].mean()) / RECENT_MONTHS   # monthly rise in patients on drug
average_stay = on_drug / (starts - rise)                                      # the bathtub rule (months per episode)
print(f"Last {RECENT_MONTHS} months: {on_drug:.0f} on drug, {starts:.0f} new starts and a rise of {rise:.0f} a month "
      f"-> average stay {average_stay:.1f} months per episode")
RELAY_TREATED = 5000                                                          # Relay: ~5,000 patients treated since approval (Jefferies, Jun 2026)
print(f"Second check, not using new starts: {on_drug:.0f} on drug against ~{RELAY_TREATED:,} ever treated = "
      f"{on_drug / RELAY_TREATED:.0%} of those who started are on it now")

# ---- The three sources as a median time on drug, assuming a steady stopping rate ---------------------------------------------------
# If a share S is still on drug after T months, the monthly stopping rate is -ln(S) / T and the median is ln(2) / rate;
# an average stay A gives a median of A x ln(2).
median_months = {"EPIK-P1 trial": np.log(2) / (-np.log(52 / 57) / 22.0),     # 52 of 57 still on after a mean 22 months
                 "Novartis (quoted Sep 2025)": 42.0,                          # as quoted
                 "IQVIA prescriptions, last 12 months": average_stay * np.log(2)}   # this section
for name, months in median_months.items():                                    # print them
    print(f"{name}: median about {months:.0f} months")

# %%
# ---- PLOT 6.7: Vijoice fills per month, new-to-brand and refills -----------------------------------------------------------------
# What it shows: monthly fills, split into patients new to the brand (dark) and refills (light). Fills level off at about
# 700 a month from late 2024 while about 190 new patients still arrive each month.
# Chart type: stacked monthly bars. Alternatives: two lines.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(vijoice["month"], vijoice["new_to_brand"], width=25, color=COLOR_NEW_START, label="New to brand (NBRx)")   # new starts
ax.bar(vijoice["month"], vijoice["fills"] - vijoice["new_to_brand"], width=25, bottom=vijoice["new_to_brand"],
       color=COLOR_REFILL, label="Refills")                                   # refills on top
ax.set_ylabel("Vijoice fills per month (IQVIA TRx)")                          # y-axis title
ax.set_title("Vijoice fills flattened while new patients kept arriving")     # chart title
ax.legend(loc="upper left")                                                   # which colour is which
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
plt.show()                                                                    # draw the chart

# %%
# ---- PLOT 6.8: median months on alpelisib, three sources --------------------------------------------------------------------------
# What it shows: the median time on drug implied by each source, on a log scale. Trial patients stay for years;
# prescriptions point to months.
# Chart type: horizontal bars on a log axis (values span two orders of magnitude). Alternatives: a table.
names = list(median_months)                                                   # the three sources
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 0.8))                 # one chart, a little shorter
ax.barh(np.arange(3)[::-1], [median_months[n] for n in names], height=BAR_SIZE,
        color=[COLOR_REFILL, COLOR_VIJOICE_DOSE[125], COLOR_VIJOICE_DOSE[250]])   # light (trial) to dark (real world)
for y, n in zip(np.arange(3)[::-1], names):                                   # label each bar
    ax.text(median_months[n] * 1.08, y, f"{median_months[n]:.0f} months", va="center", color=INK, fontsize=NOTE_SIZE)
ax.set_xscale("log")                                                          # log axis
ax.set_xlim(1, 600)                                                           # 1 month to 50 years
ax.set_yticks(np.arange(3)[::-1])                                             # one row per source
ax.set_yticklabels(names)                                                     # source names
ax.set_xlabel("Median months on alpelisib (log scale)")                       # x-axis title
ax.set_title("Time on alpelisib: years in the trial, months in practice")     # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plt.show()                                                                    # draw the chart

# %% [markdown]
# **How much to trust "about four months".** It rests on two IQVIA counts read off a chart. It could be too short if
# IQVIA counts some strength switches as new patients. It is probably about right because the revenue check matches, and
# Relay's ~5,000 treated against ~700 on drug says the same without using the new-patient count. Even if half the
# new-to-brand fills were miscounted, episodes would average about eight months, not years. Novartis's 42 months most
# likely describes trial and early-access patients.
#
# ### 6f. Counting everyone who starts
#
# The fair question for a patient or a payer: **of 100 adults who start, how many are responding and still on drug at
# week 24?** That is the response rate x the share still on drug. With a steady stopping rate and an average stay of A
# months, the share still on drug after t months is exp(-t / A).
#
# **Toy example.** Alpelisib responds in 30% of adults as dosed and episodes average 4 months: at week 24 (about 5.5
# months) exp(-5.5 / 4) = 25% are still on drug, so about 8 of 100 starters are responding on drug. Zovegalisib once daily
# with 3% stopping per 12 weeks keeps 94% on drug at week 24.
#
# Zovegalisib's real-world persistence is unknown, so Plot 6.9 draws both drugs over the **same** range of average stays.
# The gap between the curves at any one stay is the drug; the gap between alpelisib today and zovegalisib with trial-like
# stopping is the bull case.

# %%
WEEK_24 = 24 * 7 / 30.44                                                      # week 24 in months (about 5.5)
print(f"Toy: alpelisib {0.30 * np.exp(-WEEK_24 / 4):.0%} of starters responding on drug at week 24; "
      f"zovegalisib {0.64 * (1 - STOP_TREATMENT) ** 2:.0%}")
stay_axis = np.geomspace(1, 120, 200)                                         # average months on drug, 1 to 120
still_on = np.exp(-WEEK_24 / stay_axis)                                       # share still on drug at week 24
alpelisib_curve = np.outer(blend, still_on)                                   # alpelisib as dosed, every stay (draws x stays)
zovega_curve = np.outer(p_qd_at_alp_adults, still_on)                         # zovegalisib QD at the same adults' lesions
alpelisib_today = blend * np.exp(-WEEK_24 / average_stay)                     # alpelisib with today's stay
zovega_trial_like = p_qd_at_alp_adults * (1 - STOP_TREATMENT) ** 2            # zovegalisib with trial-like stopping (two 12-week periods)
zovega_same_stay = p_qd_at_alp_adults * np.exp(-WEEK_24 / average_stay)       # zovegalisib if patients stopped as fast as on alpelisib
print(f"Per 100 adults starting: alpelisib as used today {alpelisib_today.mean() * 100:.0f}; zovegalisib QD with trial-like stopping "
      f"{zovega_trial_like.mean() * 100:.0f}; zovegalisib at the same {average_stay:.0f}-month stay {zovega_same_stay.mean() * 100:.0f}")

# %%
# ---- PLOT 6.9: responding and still on drug at week 24, per 100 adults starting ------------------------------------------------
# What it shows: for each average stay on drug (x, log scale), the share of starters responding and still on drug at week 24
# (line: average; band: 80% range). Orange dot: alpelisib today. Blue dot: zovegalisib once daily with trial-like stopping.
# Chart type: lines with bands over an assumption. Alternatives: a table at a few stays.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for curve, color, label in [(alpelisib_curve, COLOR_ALPELISIB, "Alpelisib, adults, as dosed in practice"),
                            (zovega_curve, COLOR_ZOVEGA, "Zovegalisib 400 mg QD, same adults' lesions")]:   # one line per drug
    ax.fill_between(stay_axis, np.percentile(curve, 10, axis=0) * 100, np.percentile(curve, 90, axis=0) * 100,
                    color=color, alpha=BAND_ALPHA, linewidth=0)               # 80% band
    ax.plot(stay_axis, curve.mean(axis=0) * 100, color=color, label=label)    # average
trial_like_stay = -WEEK_24 / np.log((1 - STOP_TREATMENT) ** 2)                # the average stay that matches trial-like stopping
for x, y, color, text, ha, dy in [(average_stay, alpelisib_today.mean() * 100, COLOR_ALPELISIB, "Alpelisib today\n(prescriptions)", "left", -6),
                                  (trial_like_stay, zovega_trial_like.mean() * 100, COLOR_ZOVEGA, "Zovegalisib,\ntrial-like stopping", "right", 5)]:
    ax.plot(x, y, MARKER, color=color, markeredgecolor=INK, markersize=MARKER_SIZE + 3, zorder=4)   # the dot
    ax.text(x * (1.12 if ha == "left" else 0.9), y + dy, text, color=INK, fontsize=NOTE_SIZE, ha=ha)
ax.set_xscale("log")                                                          # log axis for months
ax.set_xlim(1, 120)                                                           # 1 month to 10 years
ax.set_ylim(0, 100)                                                           # per 100 starters
ax.set_xlabel("Average months on drug per episode (log scale)")               # x-axis title
ax.set_ylabel("Responding and on drug at week 24 (per 100)")                  # y-axis title
ax.set_title("Counting everyone who starts, persistence matters as much as potency")   # chart title
ax.legend(loc="upper left")                                                   # which line is which
plt.show()                                                                    # draw the chart


# %% [markdown]
# ## 7. Relay's statements and investors' questions
#
# Sources: 14 transcripts of Relay's management at investor conferences (November 2025 to November 2026, including the
# ISSVA call of May 2026), Guggenheim's notes on Relay (October 2025 to November 2026) and Guggenheim's initiation
# (3 September 2025). Management statements are claims, so each is checked against the model.
#
# ### 7a. Does the model agree with what Relay says?
#
# **Excerpts behind the key rows** (transcript bundle pages; the PK statements are in 2b and 2e):
#
# Inhibition by dose (ISSVA call, May 2026, p. 66):
#
# ![ISSVA call transcript excerpt, p. 66](sources/transcript_issva_2026-05_p66_inhibition_by_dose.jpg)
#
# Once daily "right on top of the 80% inhibition line" (ISSVA call, p. 72):
#
# ![ISSVA call transcript excerpt, p. 72](sources/transcript_issva_2026-05_p72_qd_on_80pct_line.jpg)
#
# The once-daily cohort at ASH (Guggenheim note, 27 October 2026, bundle p. 7):
#
# ![Guggenheim note, 27 Oct 2026: once-daily cohort](sources/gs_note_2026-10-27_p7_qd_cohort.jpg)

# %%
# ---- Numbers from the model that Relay's statements can be checked against ---------------------------------------------------
everyone_400_full = patient_scale[:, None] * bid_day[400][None, :]            # 400 mg BID at full dose, every virtual patient
share_of_max = {"100 mg BID": exposure_table.loc["100 mg BID fed", "inhibition, share of maximum (%)"],
                "300 mg BID": exposure_table.loc["300 mg BID fed", "inhibition, share of maximum (%)"],
                "400 mg BID (full dose)": np.mean(everyone_400_full / (everyone_400_full + IC50)) * 100,
                "400 mg QD": exposure_table.loc["400 mg QD fed", "inhibition, share of maximum (%)"]}   # model, % of maximum
RELAY_INHIBITION = {"100 mg BID": 60, "300 mg BID": 80, "400 mg BID (full dose)": 90, "400 mg QD": 80}   # Relay (ISSVA call); 300 mg "above 80%"
qd_hours = exposure_table.loc["400 mg QD fed", "hours above IC80, average over patients"]   # hours above IC80, once daily with food
alignment = pd.DataFrame([
    ["Once-daily PK", "400 mg QD gives the same PK as 200 mg BID", "Goldman, Jun 2026; ISSVA call", f"Equivalent to {equivalent_bid:.0f} mg BID by average level", "Agrees"],
    ["Food effect", "600 mg fasted translates to 400 mg fed", "Barclays, Mar 2026", f"FOOD_EFFECT = {FOOD_EFFECT} (600 / 400)", "Agrees"],
    ["Once daily and IC80", "400 mg QD lies right on top of the 80% inhibition line", "ISSVA call",
     f"Average {qd_fed.mean() / IC80:.2f} x IC80; {qd_hours:.0f} h a day above it", "Agrees (just above)"],
    ["Inhibition by dose", "About 60% / over 80% / about 90% at 100 / 300 / 400 mg BID", "ISSVA call",
     f"{share_of_max['100 mg BID']:.0f}% / {share_of_max['300 mg BID']:.0f}% / {share_of_max['400 mg BID (full dose)']:.0f}% of the maximum", "Agrees, except model higher at 100 mg"],
    ["100 mg BID and IC80", "Above IC50 but below IC80", "GS note, 19 May 2026", f"Average {bid_day[100].mean() / IC80:.2f} x IC80",
     "Agrees (the 'above IC80' remark of 27 Apr / 27 Oct is about the breast-cancer triplet)"],
    ["400 mg BID intensity", "Dose interruptions cut intensity; some missed a first-scan response", "ISSVA call", f"{DOSE_TAKEN[400]:.0%} of the dose taken", "Agrees"],
    ["100 mg BID response", "43% (3 of 7), counting a responder after the data cut", "ISSVA call", "Week-12 input 2 of 7; later conversions in Section 4b", "Agrees (different time points)"],
    ["Lesion size", "No significant difference between large and small lesions", "ISSVA call",
     f"Odds x {size_per_doubling:.2f} per doubling, not significant; forecast moves {size_shift:+.1f} points without it", "Agrees"],
    ["Pre-diabetes", "8 of 32 pre-diabetic, 6 of them at 300 mg BID", "GS note, 19 May 2026; ISSVA call", f"{PREDIABETIC}",
     "Agrees ('5 of 11' in the Jefferies Nov 2026 Q&A is a slip)"],
    ["Once-daily patients at ASH", "Majority of expansion on 400 mg QD, mostly one scan, about 10 evaluable", "Guggenheim conf., Nov 2026; GS note, 27 Oct 2026",
     f"10 evaluable: {qd_of_10.mean():.1f} responders", "Agrees"],
    ["Part 1 bar", "'In and around 60%'; Guggenheim's floor 55% of 32 confirmed", "GS note, 27 Oct 2026",
     f"{confirmed_count.mean():.1f} of 32 confirmed; chance of 18 or more {np.mean(confirmed_count >= 18):.0%}", "Agrees"],
    ["Alpelisib benchmark", "Alpelisib responds in the 'high 20s' (20 to 30%)", "Guggenheim conf., Nov 2026; Wells Fargo, 2026", "Label count: 10 of 37 (27%)", "Agrees"],
    ["Alpelisib dose in practice", "50 and 125 mg tablets are about 90% of Vijoice fills (IQVIA)", "GS note, 12 Mar 2026",
     f"250 mg = {share_250:.0%} of fills; about {adults_full:.0%} of adults on the full dose", "Added (6c, 6d)"],
    ["Alpelisib time on drug", "Novartis: median 42 months; IQVIA: flat fills; Relay: patients cycle on and off",
     "GS initiation, Sep 2025; GS note, 12 Mar 2026; Guggenheim conf., Nov 2026", f"About {average_stay:.0f} months per episode in practice", "Added (6e, 6f)"],
], columns=["topic", "Relay or the notes say", "source", "this model", "verdict"])
display(alignment)                                                            # show it

# %%
# ---- PLOT 7.1: Relay's stated inhibition against the model's ---------------------------------------------------------------------
# What it shows: for each regimen, Relay's number (diamond, nudged right) and the model's day-average inhibition as a share of the
# maximum (blue). Dashed line: 80%.
# Chart type: a dot plot. Alternatives: grouped bars; the table above.
names = list(RELAY_INHIBITION)                                                # the four regimens
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(np.arange(4) - 0.08, [share_of_max[n] for n in names], MARKER, color=BLUE, markersize=MARKER_SIZE + 3, linestyle="none", label="Model (share of the maximum)")
ax.plot(np.arange(4) + 0.08, [RELAY_INHIBITION[n] for n in names], "D", color=ORANGE, markersize=MARKER_SIZE + 2, linestyle="none", label="Relay's statement")
ax.axhline(80, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)  # the 80% line
ax.set_xticks(np.arange(4))                                                   # one tick per regimen
ax.set_xticklabels([n.replace(" (", "\n(") for n in names])                   # regimen names
ax.set_ylim(50, 100)                                                          # the range that matters
ax.set_xlim(-0.5, 3.5)                                                        # room for the outer labels
ax.set_ylabel("Pathway inhibition over the day (% of maximum)")               # y-axis title
ax.set_title("Relay's inhibition numbers match the model, except at 100 mg BID")   # chart title
ax.legend(loc="lower right")                                                  # which marker is which
plt.show()                                                                    # draw the chart

# %% [markdown]
# At 100 mg twice daily Relay quotes about 60% and the model about 70%: Relay may quote the trough for that dose or use a
# slightly different potency. It does not matter for the forecast: 100 mg twice daily is below IC80 either way, and once
# daily with food is just above it.
#
# ### 7b. Investors' questions the model can answer

# %%
investor_questions = pd.DataFrame([
    ["Will Part 1 hold about 60% now that all 32 are scanned?",
     f"First scan {first_scan_count.mean():.1f} of 32 ({first_scan_count.mean() / 32:.0%}); confirmed by the update {confirmed_count.mean():.1f} "
     f"({confirmed_count.mean() / 32:.0%}); chance of 18 or more: {np.mean(confirmed_count >= 18):.0%}", "4a, 4b"],
    ["Is 400 mg once daily as good as 300 mg twice daily?",
     f"{qd_fed.mean() / bid_day[300].mean():.0%} of the exposure; {qd_hours:.0f} h above IC80 against "
     f"{exposure_table.loc['300 mg BID fed', 'hours above IC80, average over patients']:.0f} h; response {p_qd_fed.mean():.0%} against {p_300.mean():.0%}", "2c-2e, 3c"],
    ["Can about 10 once-daily patients with one scan show a signal?",
     f"{qd_of_10.mean():.1f} responders expected; chance of 3 or more {np.mean(qd_of_10 >= 3):.0%}, 6 or more {np.mean(qd_of_10 >= 6):.0%}", "3d"],
    ["How much high blood sugar on once daily?",
     f"About {event_at['High blood sugar'][:, COMPARE.index('400 mg QD fed')].mean():.0%} at any grade, probably overstated (6 of 8 pre-diabetics at 300 mg)", "5a"],
    ["Is 400 mg once daily the 'Goldilocks' dose?",
     f"Net benefit (dose reduction = one response): beats 300 mg BID in {qd_beats_300:.0%} of draws, 100 mg BID in {qd_beats_100:.0%}", "5b"],
    ["Does once daily need food?",
     f"Fasted, the average is {qd_fasted.mean() / IC80:.2f} x IC80 and response about {p_qd_fasted.mean():.0%}; with food {qd_fed.mean() / IC80:.2f} x and {p_qd_fed.mean():.0%}", "2c, 3c"],
    ["How does zovegalisib compare with alpelisib as actually used?",
     f"Adults on alpelisib's real-world doses about {blend.mean():.0%}; zovegalisib QD at the same lesion sizes {p_qd_at_alp_adults.mean():.0%} "
     f"(chance higher: {qd_beats_blend:.0%})", "6c, 6d"],
    ["How long do patients stay on alpelisib?",
     f"About {average_stay:.0f} months per episode from prescriptions; about {on_drug:.0f} on drug against ~5,000 ever treated", "6e"],
    ["Counting everyone who starts?",
     f"Per 100 adults at week 24: alpelisib {alpelisib_today.mean() * 100:.0f}, zovegalisib QD {zovega_trial_like.mean() * 100:.0f} "
     f"(or {zovega_same_stay.mean() * 100:.0f} if patients stopped as fast as on alpelisib)", "6f"],
    ["What exposure must the dose for ages 6-11 match?",
     f"The 400 mg once-daily exposure: average {qd_fed.mean():,.0f} ng/mL with food, {qd_fed.mean() * 24:,.0f} ng.h/mL a day", "2b"],
    ["How many responders does an accelerated-approval cohort need?", "Worked out in 7c: a handful for the 15% bar; about 40 patients to beat alpelisib with confidence", "7c"],
], columns=["question", "what the model says", "section"])
display(investor_questions)                                                   # show it

# %% [markdown]
# ### 7c. The regulatory bar
#
# Relay and analysts describe the accelerated-approval bar as EPIK-P2's: the **lower end of the confidence interval for
# the response rate must be above 15%** (TD Cowen, Mar 2026; Jefferies, Nov 2026).
#
# ![TD Cowen, March 2026 transcript excerpt, p. 102](sources/transcript_tdcowen_2026-03_p102_15pct_bar.jpg)
#
# **Toy example: the exact confidence interval.** Six of 10 respond. Which true rates are still believable? At a true
# rate of 26%, the chance of seeing 6 or more of 10 is only 2.5%, so lower rates are ruled out at the 95% level: 26% is
# the lower end. In short form, the lower end is the 2.5th percentile of a beta curve with parameters (responders,
# non-responders + 1): the Clopper-Pearson interval regulators usually see.

# %%
def lower_end(responders, n, level=CI_LEVEL):
    """Lower end of the exact (Clopper-Pearson) two-sided confidence interval for a response rate."""
    return beta_dist.ppf((1 - level) / 2, responders, n - responders + 1) if responders > 0 else 0.0


print(f"Toy: 6 of 10 -> lower end {lower_end(6, 10):.0%}; check: chance of 6+ of 10 at that rate = {binom.sf(5, 10, lower_end(6, 10)):.3f}")
print(f"ISSVA data, 12 of 20 -> lower end {lower_end(12, 20):.0%}")
cohort_sizes = np.arange(10, 81)                                              # patients in the cohort
bars = {"Lower end above 15%": REGULATORY_BAR, "Lower end above alpelisib's 27%": 10 / 37}   # name -> rate to beat
needed = {name: np.array([next(k for k in range(n + 1) if lower_end(k, n) > rate) for n in cohort_sizes]) for name, rate in bars.items()}   # smallest k
rows = []                                                                     # one row per cohort size
for n in [20, 40, 60]:                                                        # cohort sizes to report
    row = {"once-daily patients": n}
    for name in bars:                                                         # each bar
        k = needed[name][n - cohort_sizes[0]]                                 # responders needed
        row[f"{name}: responders needed"] = k
        row[f"{name}: chance (%)"] = np.mean(binom.sf(k - 1, n, p_qd_fed)) * 100   # chance of k or more, over the forecast
    rows.append(row)
bar_table = pd.DataFrame(rows)                                                # collect into a table
display(bar_table.round(0))                                                   # show it
needed_15, needed_alpelisib = needed["Lower end above 15%"], needed["Lower end above alpelisib's 27%"]   # short names
chance_alpelisib_40 = bar_table.loc[bar_table["once-daily patients"] == 40, "Lower end above alpelisib's 27%: chance (%)"].iloc[0]   # at 40 patients
print(f"15% bar: {needed_15[20 - 10]} of 20 or {needed_15[40 - 10]} of 40 responders; above alpelisib's 27%: "
      f"{needed_alpelisib[20 - 10]} of 20 or {needed_alpelisib[40 - 10]} of 40 (the once-daily forecast gets there {chance_alpelisib_40:.0f}% of the time at 40)")

# %%
# ---- PLOT 7.2 (toy): which true rates could produce 6 of 10? --------------------------------------------------------------------
# What it shows: for each possible true rate, the chance of 6 or more responders out of 10. Where it crosses 2.5% is the
# lower end of the 95% interval.
# Chart type: a line over the unknown rate. Alternatives: a table of a few rates.
true_rates = np.linspace(0.01, 0.99, 200)                                     # possible true rates
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(true_rates * 100, binom.sf(5, 10, true_rates) * 100, color=BLUE)      # chance of 6+ of 10
ax.axhline(2.5, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the 2.5% line
ax.axvline(lower_end(6, 10) * 100, color=ORANGE, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the lower end
ax.text(lower_end(6, 10) * 100 + 1.5, 50, f"lower end = {lower_end(6, 10):.0%}", color=ORANGE, fontsize=NOTE_SIZE)
ax.text(70, 5, "2.5% chance", color=INK_SOFT, fontsize=NOTE_SIZE)
ax.set_xlim(0, 100)                                                           # rates
ax.set_ylim(0, 100)                                                           # chances
ax.set_xlabel("True response rate (%)")                                       # x-axis title
ax.set_ylabel("Chance of 6 or more of 10 (%)")                                # y-axis title
ax.set_title("Toy example: the lower end of an exact 95% interval for 6 of 10 (toy)")   # chart title
plt.show()                                                                    # draw the chart

# %%
# ---- PLOT 7.3: the smallest observed response rate that clears each bar --------------------------------------------------------
# What it shows: responders needed / patients, by cohort size, for each bar. The blue band is the once-daily forecast's
# 80% range: where it sits above a line, a cohort of that size would usually clear that bar.
# Chart type: step lines (whole patients make steps). Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.axhspan(np.percentile(p_qd_fed, 10) * 100, np.percentile(p_qd_fed, 90) * 100, color=COLOR_ZOVEGA, alpha=BAND_ALPHA, linewidth=0)
ax.text(79, np.percentile(p_qd_fed, 90) * 100 - 4, "400 mg QD forecast, 80% range", color=COLOR_ZOVEGA, fontsize=NOTE_SIZE, ha="right")
for (name, values), color in zip(needed.items(), [INK, ORANGE]):              # one step line per bar
    ax.step(cohort_sizes, values / cohort_sizes * 100, where="mid", color=color, label=name)
ax.set_xlim(10, 80)                                                           # cohort sizes
ax.set_ylim(0, 100)                                                           # rates
ax.set_xlabel("Patients in the cohort")                                       # x-axis title
ax.set_ylabel("Smallest observed rate that clears the bar (%)")               # y-axis title
ax.set_title("The 15% bar is easy; beating alpelisib needs a larger cohort")  # chart title
ax.legend(loc="lower left")                                                   # which line is which
plt.show()                                                                    # draw the chart


# %% [markdown]
# ## 8. Summary, sources and checks
#
# ### 8a. This notebook against the frozen forecast
#
# The frozen forecast (2 December, from version 10) stays the official prediction for 14 December. This notebook's
# simpler model lands close to it on every number.

# %%
this_notebook = {                                                             # forecast -> (central value, 10th and 90th percentiles)
    "Part 1: responders at the first scan (of 32)": (first_scan_count.mean(), *np.percentile(first_scan_count, [10, 90])),
    "Part 1: ever responded by the update (of 32)": (ever_count.mean(), *np.percentile(ever_count, [10, 90])),
    "Part 1: confirmed by the update (of 32)": (confirmed_count.mean(), *np.percentile(confirmed_count, [10, 90])),
    "400 mg once daily with food: week-12 response chance (%)": (p_qd_fed.mean() * 100, *np.percentile(p_qd_fed * 100, [10, 90])),
    "400 mg once daily: responders if 10 are evaluable": (qd_of_10.mean(), *np.percentile(qd_of_10, [10, 90])),
}
forecast_table = FROZEN_FORECAST.copy()                                       # start from the frozen table
forecast_table["this notebook"] = [round(this_notebook[f][0], 1) for f in forecast_table["forecast"]]   # central values
forecast_table["this notebook, 80% range"] = [f"{this_notebook[f][1]:.0f} to {this_notebook[f][2]:.0f}" for f in forecast_table["forecast"]]
forecast_table["difference"] = (forecast_table["this notebook"] - forecast_table["frozen value"]).round(1)   # this notebook minus frozen
display(forecast_table)                                                       # show it

# %%
# ---- PLOT 8.1: this notebook against the frozen forecast, all as rates ---------------------------------------------------------
# What it shows: each forecast as a rate (counts divided by 32 or 10), with its 80% range; frozen (grey) and this notebook (blue).
# Chart type: paired dots with range lines. Alternatives: the table above.
denominator = [32, 32, 32, 100, 10]                                           # turns each forecast into a share
frozen_ranges = [tuple(float(x) for x in text.split(" to ")) for text in FROZEN_FORECAST["80% range"]]   # parse "17 to 22"
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for row, (forecast, d) in enumerate(zip(FROZEN_FORECAST["forecast"], denominator)):   # one row per forecast
    y = 4 - row                                                               # first forecast at the top
    frozen_value, (low, high) = FROZEN_FORECAST.loc[row, "frozen value"], frozen_ranges[row]
    ax.plot([low / d * 100, high / d * 100], [y + 0.12, y + 0.12], color=GREY)   # frozen range
    ax.plot(frozen_value / d * 100, y + 0.12, MARKER, color=GREY, markersize=MARKER_SIZE + 1, label="Frozen forecast" if row == 0 else None)
    centre_value, low, high = this_notebook[forecast]                         # this notebook
    ax.plot([low / d * 100, high / d * 100], [y - 0.12, y - 0.12], color=BLUE)   # its range
    ax.plot(centre_value / d * 100, y - 0.12, MARKER, color=BLUE, markersize=MARKER_SIZE + 1, label="This notebook" if row == 0 else None)
ax.set_yticks(np.arange(5)[::-1])                                             # one row per forecast
ax.set_yticklabels(["First scan (of 32)", "Ever by update (of 32)", "Confirmed by update (of 32)", "QD with food (%)", "QD, of 10 evaluable"])
ax.set_xlim(30, 100)                                                          # rates
ax.set_xlabel("As a response rate (%); dot = central value, line = 80% range")   # x-axis title
ax.set_title("The streamlined model lands on the frozen forecast")            # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="upper right")                                                  # which colour is which
plt.show()                                                                    # draw the chart

# %% [markdown]
# ### 8b. The findings in sentences

# %%
findings = [
    f"400 mg once daily with food gives an average level of {qd_fed.mean():,.0f} ng/mL, the same as about {equivalent_bid:.0f} mg twice daily, "
    f"{qd_fed.mean() / IC80:.2f} times Relay's IC80 line, with {qd_hours:.0f} hours a day above it. Fasted it falls to {qd_fasted.mean():,.0f} ng/mL, below IC80.",
    f"The week-12 response chance on 400 mg once daily with food is about {p_qd_fed.mean():.0%} "
    f"({np.percentile(p_qd_fed, 10):.0%} to {np.percentile(p_qd_fed, 90):.0%}); fasted about {p_qd_fasted.mean():.0%}. The frozen forecast is 64%.",
    f"Of the 32 Part 1 patients, about {first_scan_count.mean():.0f} respond at the first scan; by the update about {ever_count.mean():.0f} "
    f"have ever responded and {confirmed_count.mean():.0f} are confirmed.",
    f"Dose reductions rise steeply with exposure: about {event_at['Dose reduction for a side effect'][:, COMPARE.index('400 mg QD fed')].mean():.0%} "
    f"on once daily with food against {event_at['Dose reduction for a side effect'][:, COMPARE.index('300 mg BID fed')].mean():.0%} on 300 mg twice daily. "
    f"Counting a dose reduction as heavily as a response, once daily beats 300 mg twice daily in {qd_beats_300:.0%} of draws.",
    "On paper, against alpelisib's full adult dose and counted the same way, the two drugs cannot be told apart.",
    f"In practice, only about {share_250:.0%} of Vijoice fills are the 250 mg adult dose, so roughly {adults_full:.0%} of adults take it. "
    f"On the real-world dose mix about {blend.mean():.0%} of adults respond, against {p_qd_at_alp_adults.mean():.0%} for zovegalisib once daily at the same lesion sizes.",
    f"Prescriptions imply alpelisib episodes of about {average_stay:.0f} months, against years in the trial. Of 100 adults starting, about "
    f"{alpelisib_today.mean() * 100:.0f} are responding on alpelisib at week 24, against {zovega_trial_like.mean() * 100:.0f} on zovegalisib once daily "
    f"if patients stay as they did in its trial.",
    f"Every PK statement Relay has made agrees with the model (once daily = ~200 mg twice daily, food effect 1.5, once daily on the IC80 line).",
    f"The 15% regulatory bar needs only {needed_15[20 - 10]} of 20 responders; a lower end above alpelisib's 27% needs "
    f"{needed_alpelisib[40 - 10]} of 40, which the once-daily forecast reaches {chance_alpelisib_40:.0f}% of the time.",
]
for number, sentence in enumerate(findings, start=1):                         # print them numbered
    print(f"{number}. {sentence}\n")

# %% [markdown]
# ### 8c. Every source, with links
#
# Public documents are linked. Guggenheim notes and conference transcripts are internal files, cited by bundle page.
# Section 0e maps each parameter to its source; the screenshots sit next to each input in Sections 1 to 7.
#
# | Document | What it supplies | Link or file | Used in |
# |---|---|---|---|
# | Relay, *Vascular Anomalies Update*, May 2026 (Exhibit 99.2 to the 19 May 2026 8-K) | Demographics, arm sizes, pre-diabetes (slide 10); day-15 PK (11); waterfall (12); response over time (13); side effects, dose intensity, dose reductions (16); vignettes P08, P11 (18, 20) | [Deck PDF](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d); [8-K](https://ir.relaytx.com/static-files/befbc4dd-7b8f-4586-a415-a44aa7860389); [press release](https://ir.relaytx.com/news-releases/news-release-details/relay-therapeutics-announces-initial-clinical-data-0) | 1a-1c, 4b, 5a |
# | Sisk et al., ISSVA World Congress 2026, late-breaking abstract 488 | Per-patient table: volumes, weeks 12/24/36, diagnosis, mutation (slide 7) | [PDF](https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf) | 1a |
# | Shen et al., ACCP 2026, poster 704 | Single-dose shape, half-life 23.6 h, AUC (Fig. 4, Table 3) | [PDF](https://relaytx.com/wp-content/uploads/2026/09/ACCP-2026_Shen_Zovega-Poster_FINAL_22sept2026.pdf) | 1d, 2b, 2f |
# | Varkaris et al., AACR 2023 | Inhibition curve (slide 10); PK sampling days; flat PK (slide 9) | [PDF](https://relaytx.com/wp-content/uploads/2023/04/Varkaris-AACR-2023-RLY-2608_vPRESENT_17april2023.pdf) | 1e, 2f |
# | Varkaris et al., ESMO Targeted Anticancer Therapies 2026 | Food effect: 400 mg fed = 600 mg fasted (slide 5) | [PDF](https://relaytx.com/wp-content/uploads/2026/03/Pres-90O_Varkaris-ESMO-TAT-2026_12mar2026_FINALr.pdf) | 2b |
# | Polubothu et al., PeDRA 2026 poster | Later ReInspire update (cross-check only) | [PDF](https://relaytx.com/wp-content/uploads/2026/10/Polubothu-PeDRA-2026-Zovega-clinical-poster-7Oct2026.pdf) | none |
# | Relay publications and events pages | Where all of the above are posted | [Publications](https://relaytx.com/publications/); [Events and presentations](https://ir.relaytx.com/news-events/events-presentations) | none |
# | ReInspire trial registry | Design: Part 1 dose selection, Part 2 expansion, Part 3 placebo-controlled | [NCT06789913](https://clinicaltrials.gov/study/NCT06789913) | 1a |
# | FDA multidisciplinary review of Vijoice (NDA 215039) | Alpelisib by age and lesion size (printed p. 58), label 10 of 37 (p. 90), dose changes (pp. 52, 56), disposition (p. 78), time on drug (p. 123) | [PDF](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000MultidisciplineR.pdf); [2022 label](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000lbl.pdf) | 6a, 6c, 6e |
# | EPIK-P2 trial registry | Alpelisib 125 mg adults, 50 mg children, placebo-controlled | [NCT04589650](https://clinicaltrials.gov/study/NCT04589650) | 6d |
# | Guggenheim initiation, 3 September 2025 | Alpelisib by age (from the FDA review), 42-month median time on drug, list price $32,500 (p. 45) | File: *20250903 - Guggenheim Securities - RLAY - Initiation* | 6a, 6e |
# | Guggenheim notes on RLAY, Oct 2025 to Nov 2026 (bundle of 20) | IQVIA prescriptions (12 Mar 2026, pp. 6-7), EPIK-P2 benchmarks (p. 15), pre-diabetes (19 May 2026), once-daily cohort and bars (27 Oct 2026) | File: *20261203 - Anze Godicelj - 20 Documents* (bundle pp. 7, 32, 76, 77, 85) | 5a, 6c-6e, 7a |
# | Relay management at investor conferences, Nov 2025 to Nov 2026 (bundle of 14 transcripts) | Once daily = 200 mg BID (Goldman, p. 41); food (Barclays, p. 93); inhibition and the 80% line (ISSVA call, pp. 66, 72); ~5,000 treated (Jefferies, p. 54); cycling (Guggenheim, p. 12); 15% bar (TD Cowen, p. 102) | File: *20261203 - Anze Godicelj - 14 Documents* | 2b, 2e, 6e, 7a, 7c |
#
# ### 8d. Checks, and tables to keep

# %%
forecast_table.to_csv("forecast_frozen_vs_streamlined_gen12.csv", index=False)   # the forecasts
alignment.to_csv("relay_alignment_gen12.csv", index=False)                       # assumptions against Relay
investor_questions.to_csv("investor_questions_gen12.csv", index=False)           # investors' questions
vijoice.to_csv("vijoice_prescriptions_gen12.csv", index=False)                   # the IQVIA data as read

# ---- Checks: the numbers hold together ----------------------------------------------------------------------------------------
assert np.isclose(qd_fed.mean(), bid_day[400].mean() / 2)                       # once daily = half the 400 mg BID average
assert 195 < equivalent_bid < 215                                               # ~200 mg BID, as Relay says
assert 1.0 < qd_fed.mean() / IC80 < 1.3 and qd_fasted.mean() < IC80             # just above IC80 fed, below fasted
assert 0.55 < p_qd_fed.mean() < 0.70 and p_qd_fasted.mean() < p_qd_fed.mean()   # forecast in a sensible range; food helps
assert abs(size_shift) < 2                                                      # lesion size barely moves the forecast
assert all(abs(forecast_table["difference"]) <= [0.5, 1.0, 0.5, 4.0, 0.5])      # close to the frozen forecast
assert 0.05 < share_250 < 0.20 and 2 < average_stay < 8                         # alpelisib in practice
assert 0.85 < fills_2025 * VIJOICE_PRICE / 1e6 / GS_VM_SALES_2025 < 1.25        # one fill ~ one month of drug
assert abs(lower_end(12, 20) - 0.36) < 0.01                                     # textbook value for 12 of 20
assert order_holds                                                               # once daily between 100 and 300 mg BID from day 2
print("All checks passed.")

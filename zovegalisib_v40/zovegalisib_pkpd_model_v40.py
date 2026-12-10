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
# # Zovegalisib (RLY-2608) in vascular anomalies: a streamlined PK/PD model (version 40)
#
# **What this report does.** Relay Therapeutics will show new data on zovegalisib at the ASH meeting on 14 December 2026
# (abstract 878). Zovegalisib blocks a mutated form of the enzyme PI3K-alpha, which drives the growth of PIK3CA-related
# vascular anomalies (overgrowths of blood or lymph vessels). The first patients took the drug twice a day. The new data
# will be the first on **400 mg once a day**, one of the two regimens that Relay takes forward (the other is 300 mg
# twice daily). This report forecasts those data from what is already public, and compares zovegalisib with alpelisib (Vijoice), the only approved drug for these
# patients.
#
# **Why a model is necessary.** No patient on 400 mg once daily has been reported yet. But three twice-daily doses
# (100, 300 and 400 mg) have blood levels and MRI results. So the forecast takes two steps. First, it calculates the
# blood level that 400 mg once daily gives. Then it reads the response at that blood level off the twice-daily patients.
# This is a PK/PD model: PK (pharmacokinetics) is what the body does to the drug, that is, the blood level over time;
# PD (pharmacodynamics) is what the drug does to the body, here the shrinkage of the lesions.
#
# **The argument in eight steps**
#
# | Section | Question | Why this step is necessary | Short answer |
# |---|---|---|---|
# | 1 | What data are there? | Every later step rests on these data, and their limits set how sure any answer can be | 20 patients with an MRI (12 responders), blood levels on three twice-daily doses, one inhibition curve |
# | 2 | How much drug does 400 mg once daily give, and how soon? | Once daily has no measured blood levels, so they must be calculated from the twice-daily ones | About the same as 212 mg twice daily; just above Relay's IC80 line with food, below it without; steady state within about a week |
# | 3 | What share respond at week 12 on 400 mg once daily? | This is the headline number at ASH | About 45% with food in this report's conservative model (62% with the 300 mg arm's 6 of 6; frozen forecast 64%); about 37% fasted |
# | 4 | How many of the 32 Part 1 patients will have responded by the update? | The update also brings longer follow-up on the first patients | About 18 at the first scan; about 21.5 confirmed (frozen: 20 and 22) |
# | 5 | Do side effects rise with exposure? Is once daily a good compromise? | A dose is good only if patients can stay on it | Dose reductions and high blood sugar rise with exposure; once daily sits between 100 and 300 mg twice daily |
# | 6 | How does zovegalisib compare with alpelisib, on paper and in practice? | Alpelisib is the drug that zovegalisib must beat | Similar to alpelisib's full dose on paper; far ahead of alpelisib as it is actually dosed and taken |
# | 7 | Does the model agree with what Relay says? What do investors ask? | A model that disagrees with the company's own data would need a reason | Yes on every PK point; eleven investor questions answered |
# | 8 | Summary, sources and checks | So that every number can be traced and checked | One table of forecasts, one of sources, built-in checks |
#
# **How to read it.** Each section starts with three short parts: *the question*, *why it matters* and *what we do*.
# Under each chart, a legend says what every mark, line and colour is and how to read it, and a source line says where
# the data come from; each section ends with what it showed. Every statistical idea is
# first shown on a **toy example** with made-up numbers ("toy" in the text, "(toy)" in chart titles), then applied to the
# real data. The code runs from top to bottom, with a comment on almost every line. Every setting, including the look of
# the charts, is in Section 0. The appendix (Sections A0 to A13, the full analysis behind the frozen forecast) is a
# separate notebook, `zovegalisib_pkpd_appendix_v40.ipynb`.
#
# **Sources.** Every data input is shown next to a **screenshot of the page it was read from**, with a link to the public
# document where one exists (Relay's investor site, its publications page, the FDA, ClinicalTrials.gov). Broker notes
# and conference transcripts are cited by file and page. Section 0d writes the model out as equations, Section 0e lists
# where every parameter value comes from, and Section 8c collects all links. The screenshots are in the folder
# `sources/` and are also embedded in the .ipynb and .html versions, so those open on their own.
#
# **Health warning.** This report uses public summary data only. Every concentration was read off a slide image. Only
# 20 patients have an MRI, in three dose groups. Read every number as a range, not as a point.

# %% [markdown]
# ## Words used in this report
#
# | Word | What it means here |
# |---|---|
# | **BID, QD** | Twice a day (BID) and once a day (QD). "300 mg BID" is 300 mg in the morning and 300 mg in the evening, 600 mg a day. "400 mg QD" is 400 mg a day in one dose |
# | **Fed, fasted** | Taken with food or on an empty stomach. Food increases the blood level of zovegalisib by about 1.5 times; once-daily patients in ReInspire take the drug with food |
# | **Blood level** | The concentration of zovegalisib in the blood plasma, in ng/mL. It goes up after each dose and down until the next one |
# | **Average level, trough, peak** | The mean blood level over a day, the lowest level (just before a dose) and the highest level (soon after a dose) |
# | **AUC** | Area under the blood-level curve over 24 hours (ng·h/mL). It is the average level times 24, a measure of the total drug exposure in a day |
# | **Steady state** | The pattern that each day repeats once the drug has built up. Before steady state, the levels are lower |
# | **IC80** | The blood level that blocks the target to 80% of the maximum that the drug can block. Relay uses it as its target line |
# | **Response** | A lesion volume at least 20% smaller than at the start, on MRI. A **confirmed** response is a response that is seen again at the next scan |
# | **Part 1** | The first, randomised part of the ReInspire trial: 32 patients on 100, 300 or 400 mg twice daily |
# | **Yes/no model** | A model that gives each patient a chance of a response (yes or no) from the blood level and the lesion size (a logistic model) |
# | **Frozen forecast** | Our forecast as it stood on 2 December 2026, written down and then left unchanged ("frozen"), so that it can be scored fairly against the data on 14 December. It came from the fuller model of the appendix (ten ways of reading the response data, all three Part 1 arms). Later versions changed the model, but not these numbers. This report's own numbers are more conservative (Section 3b) |
# | **Toy example** | Made-up numbers that show how a method works before it is used on the real data |
#
# ## How the numbers and their ranges are made: where each method is explained
#
# Almost every number in this report comes with a range, and different numbers get their ranges in different ways. Each
# method is explained in words, with a toy example, in the section where it is used; later sections repeat the short
# form. This list only says where to look.
#
# | Method | In a few words | Explained in |
# |---|---|---|
# | **Exact 95% range of a count** | The true rates that one group's count does not rule out, from that count alone | Section 1a (also 3c, 7c; Appendix A14) |
# | **Plausible curves** and their **80% range** | 68,921 candidate response curves weighed by how well they fit; the middle 80% of the answers | Sections 3a and 3b |
# | **Luck of the draw** | How a count scatters around a true rate | Section 3d |
# | **Simulated worlds** | Every unknown drawn once per world; 20,000 worlds | Sections 3h and 4 |
# | **Borrowing results** | Unscanned patients borrow a result from a scanned patient of the same arm | Section 4a |
# | **Virtual patients** | 10,000 imaginary patients per regimen, whose levels vary by about 30% | Section 2d |
# | **Re-run trials** (bootstrap) | Patients drawn again at random, with repeats, many times | Sections 5d and 6b |
# | **Plausible true rate from a count** | A beta curve: "every rate equally likely", updated with the count | Section 6a (also 5d, 6d) |
# | **Odds ratio, typical size** | Chance of yes / chance of no; the geometric mean of lesion volumes | Section 3b |
# | **Straight-line fit** | The line closest to the points (least squares) | Sections 2b, 2e and 5d |
# | **Net benefit** | 1.5 x benefit minus dose-cut chance | Section 5b |
# | **"In X% of draws"** | The share of plausible curves (or re-runs) in which one regimen comes out ahead | Section 5d |

# %% [markdown]
# ## The findings in short
#
# **Data and method.** This notebook forecasts the zovegalisib (RLY-2608) data that Relay will show at ASH on 14 December
# 2026. It uses only public summary data. The main data are the MRI results of 20 patients, the blood levels on three
# twice-daily doses (100, 300 and 400 mg) and one inhibition curve. The model rebuilds one day on 400 mg once daily from the
# measured twice-daily curves and adds the differences between patients. Then it fits a yes/no response model to the 14
# patients of the 100 mg and 400 mg arms, whose blood levels lie on either side of once daily's. The 300 mg arm's 6 of 6 is
# left out of that fit: its lesions were the smallest, and Relay's CEO says its 100% "won't stay at 100%". The data set is
# small, so read every number as a range.
#
# **Exposure.** With food, 400 mg once daily gives an average blood level of about 3,591 ng/mL. This is the same exposure
# as about 212 mg twice daily, so once daily falls between the 100 mg and 300 mg twice-daily doses. The level is 1.2
# times Relay's IC80 line, and it stays above that line for about 16 hours each day. Without food, the level falls to
# about 2,394 ng/mL, which is below IC80. Patient by patient, once daily shares two thirds of its spread of exposure with
# 300 mg twice daily and a fifth with 100 mg twice daily. All of Relay's public statements on the drug's PK agree with
# these results.
#
# **Response.** For 400 mg once daily with food, the model gives a week-12 response chance of about 45% (80% range: 28%
# to 62%). This is more conservative than the same model with the 300 mg arm in it (62%) and than the frozen forecast of
# 2 December (64%, 50% to 77%), which is kept as a record. Of the 32 Part 1 patients, about 18 will respond at the first
# scan, about 25 will have responded by the update, and about 21 to 22 will have a confirmed response. About 14
# once-daily patients will have a scan at the data cut, so 3 to 10 responders among them would fit the forecast.
#
# **Side effects and dose.** Side effects increase with exposure. Dose reductions occurred in 1 of 11 patients on 100 mg,
# 4 of 11 on 300 mg and 7 of 10 on 400 mg twice daily. The model puts the chance of a dose reduction at about 29% on
# 400 mg once daily, against 41% on 300 mg twice daily. Counting a point of response 1.5 times a point of dose cuts, once
# daily beats 300 mg twice daily in 70% of draws and is level with 100 mg twice daily (50%). Alpelisib scores higher on
# that measure, but with responses read at week 24 and dose cuts taken from medical charts; on depth of shrinkage at week
# 12 its adults on 250 mg score a little above once daily (Section 5d).
# The rate of high blood sugar at 300 mg is probably too high, because 6 of the 8 patients with pre-diabetes were in that
# arm.
#
# **Against alpelisib.** On paper, at the same ages and counted the same way, alpelisib at its full adult dose and
# zovegalisib give similar response rates. In practice, zovegalisib is far ahead. Only about 12% of Vijoice fills are the
# 250 mg adult dose, and patients stay on alpelisib for only about 4 months at a time. Of 100 adults who start, about 7
# respond on alpelisib at week 24, against about 42 on zovegalisib once daily if patients stay on it as they did in its
# trial. Lesion size does not explain the main difference, because the median lesions were about the same size (0.65 L
# for zovegalisib, 0.73 L for alpelisib), and untreated lesions grow, never shrink. The 15% regulatory bar needs only 7
# responders of 20. The main limits are the small number of patients and the use of summary data only.
#
# *These numbers are typed in from this version's run. Section 8b prints the same findings fresh from the model, so
# they stay correct if a setting is changed.*

# %% [markdown]
# **The frozen forecast.** On 2 December 2026, twelve days before the data, we wrote down the forecast of a fuller
# version of this model (version 10, now the appendix) and agreed not to change it afterwards. That is the frozen
# forecast: a fixed record against which the model can be scored fairly on 14 December, whatever changes later versions
# make. It was frozen as the prediction for 14 December. Those numbers stay as typed below, as the record of what was predicted before the
# data. Since version 25 this notebook is more conservative: it leaves the 300 mg arm's 6 of 6 out of the response curve
# (Section 3b). Section 8 puts the two side by side, and Appendix A13 shows the forecast with the 300 mg arm in full, at
# half weight and as a 50:50 mix.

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
# **What changed in version 40.** The once-daily cohort and the ASH data cut now rest on what Relay's management said
# at 2026 investor conferences (Section 3h, four new screenshots). (1) The once-daily cohort opened between 15 April
# and 15 May 2026 (`QD_START_RANGE`, middle 1 May; it was 15 May): Part 1 was full by 15 April, both expansion doses
# were enrolling by 19 May, and on 3 June management said the expansions had started a month or two earlier. (2) The
# ASH data cut falls between 27 October and 24 November (`CUT_DATES`, middle 10 November; it was 16 September to 11
# November): in May the release came 34 days after the cut, and the same gap before the 14 December talk gives
# 10 November. Relay has not given the date. (3) About 14 once-daily patients will now have a scan at the cut (80% range
# 9 to 19, out of about 25.5 enrolled; it was about 9), so 3 to 10 responders among them would fit the forecast (it was
# 2 to 6 of 9). (4) With the later cut, Part 1 has more follow-up: about 24.9 of 32 ever responded (78%) and 21.5
# confirmed (67%), from 24.3 and 20.4. The first-scan counts and the once-daily response chance (about 45%) do not
# change.
#
# **What changed in version 39.** (1) Plot 1.2a (Section 1a) shows lesion size against the week-12 change within each
# arm: at the same dose, a lesion ten times larger shrank about 13 points less (80% range 5 to 22). (2) Section 6b
# compares exposure and lesion size side by side: in Part 1 they matter about equally (a typical difference between two
# patients is worth about 8 and 9 points of week-12 change). It also shows the same two-factor pattern in alpelisib's FDA
# review (printed p. 57, new screenshot): children on 50 mg, with less than a third of the adults' exposure, responded
# less (30% against 56%), and among the children the group with the largest lesions responded least (1 of 7). No forecast
# changes.
#
# **What changed in version 38.** Section 3b has a worked example of the lesion-size odds ratio. It explains chance,
# odds and odds ratio in plain words, then works the odds ratio out two ways. A simple split of the 14 fitted patients
# at the middle lesion size gives 3 of 7 responders in each half: an odds ratio of 1.0, no difference. The model, which
# uses each lesion's own size and takes blood level into account, gives 0.36 for its single best curve and 0.25 as the
# middle of all plausible curves (80% range 0.05 to 1.4). It also shows how an odds ratio of 0.25 turns a 60% chance into
# 27%. No forecast changes.
#
# **What changed in version 37.** (1) A new table in Section 1b (and in Section 6 of the ASH preview) shows, by arm, the
# patients in Part 1, the 20 shown in May with their week-12 responders, and the mix of the 12 not yet scanned (4, 5
# and 3 on 100, 300 and 400 mg: 42% of them on 300 mg, against 30% of the first 20). (2) The notebook files are much
# smaller, so they open faster. Charts are shown on screen at 120 dots per inch (was 200) as PNG pictures with 256
# colours (setting `CHART_COLOURS`); the saved PNG (300 dpi) and PDF files keep every colour. The source screenshots are
# shown as PNG pictures with 64 colours, at most 1,000 pixels wide, instead of being redrawn as charts. The reports are
# unchanged in content. No forecast changes.
#
# **What changed in version 36.** The ASH preview has a new Section 6: the response rate to expect for all 32 Part 1
# patients at the update, counted three ways (at the first scan about 55%, ever responded by the data cut about 76%,
# confirmed about 64%), with a table by arm, two toy examples (a lottery with uncertain tickets; a response that deepens)
# and a new Figure 9. It uses the same model as Section 4 of this report, and its checks stop the run if it drifts from
# Section 4's counts. This report and the appendix change only in their version number. No forecast changes.
#
# **What changed in version 35.** Every line of code in the three notebooks now carries a comment, and the ASH preview
# has toy examples for each of its ideas (steady state, the once-daily rebuild, virtual patients, the exact range, the
# S-curve, weighing candidates, odds, averaging over lesions, the luck of the draw). The appendix has two new parts:
# A13e shows each arm and once daily with the 300 mg arm left out of the response curve, at half weight and in full; A15
# maps the chance of a response and the week-12 change over blood level and lesion size. No forecast changes.
#
# **What changed in version 34.** The later-scan numbers (9 of 11 further falls) now show their sources where they are
# used: the ISSVA per-patient table (slide 7, rows W24 and W36) and P11's case-study slide (deck slide 20) appear again in
# Sections 4b and 6, the appendix (A6a) and the ASH preview. Every chart built on later scans names slide 20 in its source
# line, P11's bar is gold in Plot 4.2, and the count without P11's post-cutoff scan (8 of 10) is given. The preview's
# "9 of 11 lesions" is corrected: 9 of 11 changes, 7 of 8 lesions. No forecast changes.
#
# **What changed in version 33.** Fuller legends: under every chart the legend now says what each mark, line, band and
# colour is, what the axes hold, and the main reading, as in the ASH preview. "How to read" paragraphs that only repeated
# the legend are gone; "What it shows" paragraphs stay. Plot 5.6 has a switch for each cross, drops 400 mg twice daily
# by default and adds alpelisib as adults take it in practice. No forecast changes.
#
# **What changed in version 32.** Every chart now has a source line under its title and legend: where its data come
# from (slide, page or table) and, for model results, which section's model made them. Toy examples are marked as made-up
# numbers. The same is true in the appendix and the ASH preview. No number changes.
#
# **What changed in version 31.** Each method is now explained in words in the section where it is used, not only at
# the top: how the model's ranges are made (3b, 3e to 3g), the luck of the draw (3d), simulated worlds (3h, 4), the line
# fits (2b, 5d), "ahead in X% of draws" (5d, 6b), plausible rates from counts (6a, 6d), the persistence band (6f) and the
# regulatory-bar chances (7c). Section 0 keeps only a short list of where each method is explained. The appendix and the
# preview are changed the same way. No number changes.
#
# **What changed in version 30.** Net benefit now counts a point of benefit (response chance or shrinkage) 1.5 times a
# point of dose-cut chance (settings `BENEFIT_WEIGHT` and `DOSE_CUT_WEIGHT`); once daily with food is now level with 100 mg
# twice daily and ahead of 300 mg twice daily in 70% of draws (was 85%). Alpelisib (EPIK-P1) is marked on the three
# net-benefit charts (Plots 5.4, 5.6 and 5.6a), with the FDA's count of dose cuts (Table 31, screenshot in 5b). A new table
# in Section 0, "How the numbers and their ranges are made", explains in words every method behind a range (the exact
# range of a count, plausible curves, virtual patients, re-run trials and others); Section 1a explains the exact range in
# full, and every chart legend says what its range is made of. The appendix and the preview have the same explanations.
#
# **What changed in version 29.** A new appendix section, A14, explains the two kinds of range in Plot 3.3a: how the
# exact 95% range of each observed count is calculated (with a worked example for 6 of 6), why the textbook formula is not
# used, how often the exact range holds the true rate with 7 patients, how the model's range for each arm is made from the
# weighted candidate curves, and the counts the model expects in each arm. Sections 1a and 3c point to it. No number
# changes.
#
# **What changed in version 28.** Plot 3.3a now puts the model beside what was observed: for each Part 1 arm, the
# observed count with its exact 95% range, and the rate the model gives for that arm at its own lesion sizes (centre, 80%
# and 95% ranges). The model matches 100 mg (30% against 2 of 7) and 400 mg (56% against 4 of 7), the two arms it is fitted
# to, and predicts 60% for 300 mg, below the 6 of 6 seen. Section 6 adds screenshots of the FDA review of Vijoice (Tables 7,
# 11, 19, 21 and 27, and the remarks on dose changes and on week 12). No forecast number changes.
#
# **What changed in version 27.** Charts no longer carry a title inside the picture: each chart's title and legend are
# printed under it as text that can be copied, and the saved PNG files are 300 dots per inch. The PK charts show Relay's
# IC50 line beside the IC80 line. The spread between patients now uses 10,000 virtual patients per regimen (was 1,000).
# New Plot 3.3a repeats Plot 1.1a with the once-daily forecast added. Section 3b states plainly that the response curve
# gives each lesion size its own chance of response, with a table by lesion size. Section 6a adds screenshots of the
# primary alpelisib sources (the EPIK-P1 paper and the FDA's approval summary). The equations of Section 0d, steps 4 and
# 5, are split so that every notebook app shows them. A new standalone notebook, `ash_preview_v40.ipynb` (the current name), holds the short
# ASH preview with its own data and code. No forecast number changes.
#
# **What changed in version 26.** Plot 1.3a shows how one dose behaves in the blood (a rise over 4 hours, then a fall by
# half about once a day), and Section 3h now explains, with a small table, where "about 9 once-daily patients scanned at
# the cut" comes from. The definition of the frozen forecast is clearer. New in Sections 3b, 5 and 6b: the forecast's
# sensitivity to the 400 mg arm's dose intensity, PROS against LM, depth of shrinkage and net benefit on depth by regimen
# (Plot 5.6a), a size-for-size comparison with alpelisib's adults, and week 12 against week 24 for both drugs (Plot
# 6.7a). No forecast number changes. Version 25 made the
# once-daily forecast more conservative (45%, leaving the 300 mg arm's 6 of 6 out of the response curve); the history of
# all versions is in Section 8e.

# %%
NOTEBOOK = "main"                                        # which notebook this is: its charts are saved in the folder figures_main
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
CUT_WEEKS = tuple((pd.Timestamp(day) - pd.Timestamp(MAY_CUT)).days / 7 for day in CUT_DATES)   # the same window in weeks after the May cut
PERSISTENCE = [0.75, 0.50, 0.50]            # each further 12-week change is this share of a borrowed change (slowing down)
OWN_HISTORY_WEIGHT = 0.5                    # how much a patient's own last change counts, against a borrowed one
P_STOPPED_SHRINKING = 0.2                   # chance that a lesion has stopped changing for good (1 of the 8 followed did)
STOP_TREATMENT = 0.03                       # chance per 12 weeks that a patient stops treatment for good
P11_CONFIRMED = 0.95                        # chance that central review confirms P11's week-24 case-study value

# ---- Once-daily cohort at the data cut (Section 3h) ------------------------------------------------------------------------------
QD_START_RANGE = ("2026-04-15", "2026-05-15")   # the once-daily cohort opened in this window (after Part 1 filled; enrolling by 19 May)
QD_START = "2026-05-01"                     # the middle of that window (used in the simple table of Section 3h)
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
# ### 0c. The argument and the model at a glance
#
# **The question.** What does this report claim as a whole, and how do its parts fit together?
#
# **Why it matters.** Each later section answers one part of the question. The detail is easier to follow when the whole
# chain is clear first.
#
# **Plot 0.0: the argument in one chart.** Read it from top to bottom. Each box is one finding with its key number, and
# names the section that gives the detail. Each finding is the reason for the next one: the data show that response
# depends on the dose; the dose sets the blood level; the blood level sets the chance of a response; together they give
# the forecast. The box with the teal border is the forecast. The box below it says how the ASH data will test it, and
# the last two boxes say what the dose costs in side effects and how it compares with the approved drug. The numbers are
# typed in from this version's run; the later sections calculate each of them.

# %%
# ---- PLOT 0.0: the argument in one chart ---------------------------------------------------------------------------------
plot_legend = ("the chain of findings, read from top to bottom. Each box is one finding, with its key number and the "
               "section that shows it; the grey text under each box names the data it uses. The forecast that the "
               "ASH data will test has the teal border; every other box is context for it or a reason for it.")   # the legend, printed under the chart
# Chart type: a storyboard of text boxes and arrows. Alternatives: the table in the introduction (the same content, but
# without the "because" links that the arrows show).
from matplotlib.patches import FancyBboxPatch                                 # boxes with round corners
story = [                                                                     # (step, finding, section): typed in from this run
    ("The data", "12 of the 20 patients with a scan responded by week 12:\n2 of 7 on 100 mg, 6 of 6 on 300 mg and 4 of 7 on 400 mg twice daily", "Section 1"),
    ("Exposure", "400 mg once daily with food gives an average blood level of about 3,591 ng/mL,\nbetween 100 mg (1,738) and 300 mg (4,616) twice daily", "Section 2"),
    ("The link", "The higher the blood level, the higher the chance of a response; fitted to the\n100 and 400 mg arms (the 6 of 6 at 300 mg, smallest lesions, is left out)", "Section 3"),
    ("Forecast", "400 mg once daily with food: about 45% respond at week 12 (80% range 28%\nto 62%); more conservative than 62% with the 300 mg arm and the frozen 64%", "Section 3"),
    ("The test", "About 14 once-daily patients will have a scan at the data cut;\n3 to 10 responders among them would fit the forecast", "Section 3h"),
    ("The cost", "Chance of a dose reduction on once daily: about 29%,\nagainst 10% on 100 mg and 41% on 300 mg twice daily", "Section 5"),
    ("The context", "On paper, similar to alpelisib at its full adult dose;\nfar ahead of alpelisib as patients actually take it", "Section 6"),
]
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 1.6))                 # one chart, taller than usual
n = len(story)                                                                # number of boxes
for i, (step, finding, section) in enumerate(story):                           # one box per step of the argument
    y = n - 1 - i                                                             # first box at the top
    is_forecast = step == "Forecast"                                          # the one box to emphasise
    ax.add_patch(FancyBboxPatch((0.17, y - 0.34), 0.81, 0.68, boxstyle="round,pad=0.01,rounding_size=0.03",
                                facecolor=BACKGROUND_PLUM if not is_forecast else "white",
                                edgecolor=COLOR_QD_FED if is_forecast else PLUM_TONES[3],
                                linewidth=1.6 if is_forecast else 0.8))       # the box
    ax.text(0.155, y, step, ha="right", va="center", fontsize=LABEL_SIZE, fontweight="bold",
            color=COLOR_QD_FED if is_forecast else PLUM)                      # the step name, left of the box
    ax.text(0.19, y, finding, ha="left", va="center", fontsize=NOTE_SIZE, color=INK, linespacing=1.4)   # the finding
    ax.text(0.97, y + 0.22, section, ha="right", va="center", fontsize=NOTE_SIZE, color=INK_SOFT)       # where it is shown
    if i < n - 1:                                                             # an arrow down to the next box
        ax.annotate("", xy=(0.575, y - 0.62), xytext=(0.575, y - 0.36),        # a label joined to its point by a line
                    arrowprops={"arrowstyle": "-|>", "color": INK_SOFT, "linewidth": THIN_LINE})
ax.set_xlim(0, 1)                                                             # the boxes fill the width
ax.set_ylim(-0.6, n - 0.4)                                                    # room for the top and bottom boxes
ax.axis("off")                                                                # no axes for a diagram
ax.set_title("The argument in one chart: each finding leads to the next")      # chart title
plot_source = ('This report: a diagram of its own argument (the data behind each step are listed in Section 0e)')   # where the data come from, printed under the chart
show_plot("0.0", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **The model behind the argument.** The forecast comes from a chain of five calculations. Each link uses published
# numbers, and each feeds the next:
#
# 1. **Measured blood levels** on 100, 300 and 400 mg twice daily, read off Relay's chart of day 15 (taken with food).
#    These are the only blood levels measured in these patients (Section 1).
# 2. **A day on 400 mg once daily**, rebuilt from the 400 mg twice-daily curve. Once daily gives half the daily dose of
#    400 mg twice daily, in one dose. The rebuild uses a healthy-volunteer curve to see how one dose fades over 24 hours
#    instead of 12 (Section 2).
# 3. **10,000 virtual patients.** Real patients differ: some keep a higher blood level than the average, some a lower one.
#    Each virtual patient runs above or below the average by a random factor (spread 30%, as seen in the patients). This
#    shows how many patients stay above IC80, not only the average patient (Section 2).
# 4. **A yes/no response model.** It gives each patient a chance of a week-12 response from the average blood level and the
#    lesion size. It is fitted to the 14 patients of the 100 mg and 400 mg arms; the 300 mg arm's 6 of 6 is left out (Section 3).
# 5. **Forecasts**: the once-daily response, the 32 Part 1 patients, side effects, and the comparisons with alpelisib
#    (Sections 3 to 6).
#

# %%
# ---- PLOT 0.1: the model as a chain of five blocks -----------------------------------------------------------------------
plot_legend = ("the model as five linked blocks, left to right: the measured blood levels on twice-daily dosing "
               "(three doses), the rebuilt day on 400 mg once daily, 10,000 virtual patients with a 30% spread, the "
               "yes/no response model (20 scanned patients) and the forecasts (once daily, Part 1, side effects, "
               "alpelisib). The grey text under each box names the data it uses (Relay's day-15 slide, the "
               "volunteers' curve, the spread seen in cancer patients, the ISSVA MRI waterfall, the FDA review, "
               "IQVIA and Relay's transcripts); the arrows show the order of the steps.")   # the legend, printed under the chart
# Chart type: a simple box-and-arrow diagram drawn with text boxes. Alternatives: a table (the list above).
blocks = ["Measured blood\nlevels, twice\ndaily (3 doses)", "Rebuilt day on\n400 mg once\ndaily", "10,000 virtual\npatients\n(30% spread)",
          "Yes/no response\nmodel (20\nscanned patients)", "Forecasts:\nonce daily, Part 1,\nside effects, alpelisib"]   # box texts
sources = ["Relay slide,\nday 15, fed", "Volunteer curve\nfor the late hours", "Spread seen in\ncancer patients", "MRI waterfall,\nISSVA 2026", "FDA review, IQVIA,\nRelay transcripts"]   # data under each box
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 0.75))                # one chart, a little shorter
for i, (text, source) in enumerate(zip(blocks, sources)):                     # one box per block
    ax.text(i, 0.6, text, ha="center", va="center", fontsize=NOTE_SIZE, color=INK,
            bbox={"boxstyle": "round,pad=0.5", "facecolor": BACKGROUND_PLUM, "edgecolor": PLUM})   # the box
    ax.text(i, 0.05, source, ha="center", va="center", fontsize=NOTE_SIZE, color=INK_SOFT)   # its data source underneath
    if i < len(blocks) - 1:                                                   # an arrow to the next box
        ax.annotate("", xy=(i + 0.62, 0.6), xytext=(i + 0.38, 0.6), arrowprops={"arrowstyle": "->", "color": INK_SOFT})   # a label joined to its point by a line
ax.set_xlim(-0.6, len(blocks) - 0.4)                                          # room for the outer boxes
ax.set_ylim(-0.25, 1.0)                                                       # room for the sources line
ax.axis("off")                                                                # no axes for a diagram
ax.set_title("The model as a chain: each block feeds the next")               # chart title
plot_source = ('This report: a diagram of its model (the data behind each block are listed in Section 0e)')   # where the data come from, printed under the chart
show_plot("0.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### 0d. The model written as equations
#
# This part is for readers who want the exact formulas. The rest of the report does not need it: each section explains
# its step in words. The model is a chain of nine steps. Each is written below with its symbols; Section 0e says where
# every number comes from.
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
# $$L(t) = \frac{C_{400}(0)}{1 + f_{24}}\, f(t)$$
#
# $$C_{\text{QD}}(t) = \begin{cases} C_{400}(t) - L(t) & 0 \le t < 12 \\ L(t - 12) & 12 \le t < 24 \end{cases}$$
#
# By construction the once-daily average is exactly half the twice-daily average: $\bar C_{\text{QD}} = \tfrac{1}{2}\bar C_{400}$.
#
# **Step 5. Food, dose taken, and patient-to-patient spread.**
#
# Food divides the level by the food effect $F$; each arm is scaled by the share $r$ of its dose actually taken; and
# each virtual patient $i$ has the average curve times a personal factor $m_i$, drawn so that the factors average 1 and
# vary by the coefficient of variation CV:
#
# $$C_{\text{fasted}}(t) = \frac{C_{\text{fed}}(t)}{F}$$
#
# $$C_{\text{taken}}(t) = r \cdot C_{\text{arm}}(t)$$
#
# $$C_i(t) = m_i \cdot C(t), \qquad \ln m_i \sim \mathcal{N}\left(-\frac{\sigma^2}{2},\ \sigma^2\right), \qquad \sigma^2 = \ln\left(1 + \text{CV}^2\right)$$
#
# **Exposure summaries** used later: the daily average $\bar C = \frac{1}{24}\int_0^{24} C(t)\,dt$; the area under the
# curve over a day $AUC_{0-24} = \int_0^{24} C(t)\,dt = 24\,\bar C$ (management's measure, Section 2g); the AUC over one
# dosing interval $AUC_\tau = \int_0^{\tau} C(t)\,dt$, with $\tau$ = 12 h twice daily and 24 h once daily, which is *not*
# comparable across schedules; peak and trough $C_{\max}, C_{\min}$; hours above IC80 $H_{80} = \int_0^{24} \mathbf{1}[C(t) > IC_{80}]\,dt$.
# Computed on a 3-minute grid, $AUC_{0-24} \approx \sum_k C(t_k)\,\Delta t$ with $\Delta t$ = 0.05 h (the trapezoid rule, since the day repeats).
#
# **Step 6. Target inhibition (PD).** The share of the PI3K pathway (pAKT) switched off at level $C$:
#
# $$I(C) = I_{\max} \frac{C}{C + EC_{50}}, \qquad \frac{I(C)}{I_{\max}} = \frac{C}{C + IC_{50}}.$$
#
# 80% of the maximum is reached when $C / (C + IC_{50}) = 0.8$, that is at $C = 4\, IC_{50}$: Relay's IC80 line
# (2,980 ng/mL) is exactly four times its IC50 line (745 ng/mL).
#
# **Step 7. Response (the PK/PD link).** The chance that patient $j$ responds at week 12 is an S-curve of the log daily
# average level and the log lesion volume $V_j$. Because $\ln AUC_{0-24} = \ln \bar C + \ln 24$ and the input is centred, the
# same model written on log daily AUC is identical (Section 3e); Section 3f refits it on $C_{\min}$ and $C_{\max}$ instead:
#
# $$P(\text{response}_j) = \frac{1}{1 + e^{-(a + b\, z_C + c\, z_V)}}, \qquad z_C = \frac{\ln \bar C - \mu_C}{s_C}, \;\; z_V = \frac{\log_{10} V_j - \mu_V}{s_V}.$$
#
# The coefficients are not fixed numbers but weighted candidates: every $(a, b, c)$ on a grid of 41 values from -4 to 4
# gets the weight
#
# $$w(a, b, c) \propto \prod_{j \in F} p_j^{\,y_j} (1 - p_j)^{1 - y_j} \times \exp\!\left(-\frac{b^2 + c^2}{2 \cdot 1.5^2}\right),$$
#
# where $y_j = 1$ for a responder and $F$ is the set of 14 patients in the 100 mg and 400 mg arms (since version 25 the
# 300 mg arm is left out of the fit, Section 3b). The once-daily forecast averages over those 14 lesion sizes,
# $\hat p_{\text{QD}} = \frac{1}{14}\sum_{j \in F} P(\bar C_{\text{QD}}, V_j)$, once per drawn $(a, b, c)$; responders out of $n$
# are then $R \sim \text{Binomial}(n, \hat p_{\text{QD}})$.
#
# **Step 8. Side effects and net benefit.** The same S-curve with one input (the arm's full-dose average level), fitted
# separately to each side effect; net benefit $= w_b \, P(\text{response}) - w_c \, P(\text{dose reduction})$, with $w_b = 1.5$ and
# $w_c = 1$ (a point of benefit counts 1.5 times a point of dose cuts; equal weights up to version 29).
#
# **Step 9. The 32 Part 1 patients.** A new patient in an arm borrows a known week-12 result with probabilities
# $\pi \sim \text{Dirichlet}(\mathbf{1}_{\text{arm}} + 3/20)$. Later scans move the log volume by
# $\rho_k\,[\,\omega\,\Delta_{\text{own}} + (1 - \omega)\,\Delta_{\text{borrowed}}\,]$, with $\rho = (0.75, 0.5, 0.5)$,
# $\omega = 0.5$, and no change at all for the 20% of lesions that have stopped.

# %% [markdown]
# ### 0e. Where every parameter value comes from
#
# Each number that the model uses, what it means, its value and its source. "Modelling choice" marks the few values
# that are not read from a document; the report tests the important ones (for example 5a tests the share of the dose
# taken, and the appendix tests the rest).
#
# | Symbol | Meaning | Value | Where it comes from | Screenshot in |
# |---|---|---|---|---|
# | $C_{100}, C_{300}, C_{400}$ | Mean day-15 levels, twice daily, with food | table in 1c | Read off Relay's PK chart ([May 2026 deck](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d), slide 11) | 1c |
# | $r_{\text{arm}}$ | Share of the dose actually taken | 100%, 99%, 77% | Median relative dose intensity (same deck, slide 16); the mean is not public, so 5a tests 80% to 100% for 300 mg | 5a |
# | $g(t)$, $t_{1/2}$ | Shape of one dose; half-life | 23.6 h; peak at 4 h | Single 600 mg dose in 8 volunteers ([Shen, ACCP 2026](https://relaytx.com/wp-content/uploads/2026/09/ACCP-2026_Shen_Zovega-Poster_FINAL_22sept2026.pdf), Fig. 4, Table 3) | 1d |
# | $F$ | Food effect | 1.5 | 600 mg twice daily fasted gives the same exposure as 400 mg fed ([Varkaris, ESMO TAT 2026](https://relaytx.com/wp-content/uploads/2026/03/Pres-90O_Varkaris-ESMO-TAT-2026_12mar2026_FINALr.pdf), slide 5; Barclays, Mar 2026) | 2b |
# | CV | Patient-to-patient spread | 30% | SD / mean on the day-15 chart is 24-34% (slide 11; computed in 1c) | 1c |
# | $I_{\max}$, $EC_{50}$ | Inhibition curve | 88.8%, 711 ng/mL | Fitted to Relay's curve of patient plasma on mutant cells ([Varkaris, AACR 2023](https://relaytx.com/wp-content/uploads/2023/04/Varkaris-AACR-2023-RLY-2608_vPRESENT_17april2023.pdf), slide 10) | 1e |
# | $IC_{50}$, $IC_{80}$ | Relay's reference lines | 745, 2,980 ng/mL | Dashed lines on the 2026 PK charts (May 2026 deck slide 11; ESMO 2026 slide 5) | 1c, 2b |
# | $y_j$, $V_j$ | Week-12 response, lesion volume, later scans | table in 1a | Per-patient table under the waterfall ([Sisk, ISSVA 2026](https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf), slide 7); P08 and P11 at week 24 from the vignettes (May 2026 deck, slides 18, 20) | 1a |
# | Arm sizes | Patients randomised per arm | 11, 11, 10 | Demographics (May 2026 deck, slide 10) | 1b |
# | Side-effect counts | Events and dose reductions by arm | table in 5a | May 2026 deck, slide 16 | 5a |
# | Pre-diabetes | Pre-diabetic at the start | 1, 6, 1 | Slide 10; broker note 19 May 2026, p. 4 | 5a |
# | $a, b, c$ grid; slope prior | Response-model candidates and their mild preference | -4 to 4, 41 values; 1.5 | Modelling choice (keeps 20 patients from giving extreme curves) | none |
# | $\pi$ extra tickets | Borrowing across arms | 3 | Modelling choice (so 6 of 6 is not treated as certain) | none |
# | $\rho$, $\omega$, stopped share | Later-scan rules | 0.75/0.5/0.5; 0.5; 20% | Modelling choices guided by the 11 observed 12-week changes (one of 8 followed lesions grew) | 4b |
# | `CUT_DATES`, scans, stopping | Follow-up assumptions | 27 Oct to 24 Nov 2026 (middle 10 Nov); 95%; 3% per 12 weeks | ASH talk on 14 Dec 2026 (Relay, Q3 2026 release); the same 34 days between cut and release as in May (cut 15 Apr, release 19 May; ISSVA call); scans and stopping are modelling choices; no patient stopped for side effects (slide 16) | 3h, 4b |
# | `QD_START_RANGE`, `QD_PER_MONTH`, `FIRST_SCAN_WEEKS` | Once-daily cohort: opening, enrolment rate, first scan | 15 Apr to 15 May 2026 (middle 1 May); 4 a month; 12 weeks | Part 1 full by 15 Apr (ISSVA call); expansions started "a couple of months ago or a month or so ago" (Jefferies, 3 Jun 2026); enrolling at both expansion doses (ISSVA call, 19 May 2026); opened around the May disclosure, once daily prioritised (Morgan Stanley, 16 Sep 2026); broker note, 27 Oct 2026 (6 or more patients a month, about 65% once daily, about 10 with a scan at ASH); MRIs every 12 weeks (Morgan Stanley, Sep 2026, p. 23) | 3h |
# | `N_VIRTUAL` | Virtual patients per regimen | 10,000 | Modelling choice (enough for smooth shares) | none |
# | Alpelisib inputs | By-age responses and lesion volumes; dose changes; stops; time on drug | see 6a-6e | [FDA review of Vijoice](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000MultidisciplineR.pdf) (printed pp. 52, 56, 58, 78, 90, 123); broker initiation p. 45; broker note 12 Mar 2026 pp. 6, 7, 15 | 6a-6e |

# %% [markdown]
# ## 1. Data
#
# **The question.** What do we know about zovegalisib in these patients so far?
#
# **Why it matters.** Every later step rests on these data. Their limits also set how sure any forecast can be: only
# 20 patients have an MRI, and they are split into three small dose groups.
#
# **What we do.** We type in five data sets, each next to a screenshot of its source:
#
# - **1a.** The MRI results of the 20 patients scanned by the 15 April 2026 cutoff: the response data.
# - **1b.** The 12 patients who had no scan yet: they matter for the update (Section 4).
# - **1c.** The blood levels on the three twice-daily doses: the only blood levels measured in patients.
# - **1d.** One dose in healthy volunteers: it shows how a dose fades after 12 hours, which once daily needs.
# - **1e.** The inhibition curve: it defines Relay's IC80 line.
#
# ### 1a. The 20 patients with an MRI by the 15 April 2026 cutoff
#
# Part 1 of the ReInspire trial randomised 32 patients aged 12 and over to 100, 300 or 400 mg twice daily, with food. By
# the cutoff, 20 of them had at least one MRI. The table below has one row per bar of Relay's waterfall slide (ISSVA
# 2026). A **response** is a lesion volume at least 20% below its starting volume.
#
# * Columns: `dose_BID` (mg twice daily), `baseline_L` (starting lesion volume, litres), `W12`, `W24`, `W36` (% change at
#   weeks 12, 24 and 36), `mutation` (K = kinase domain, NK = other, Unk = none documented).
# * **P06** crossed the 20% line at its next scan, just after the cutoff (the depth is not published).
# * **P11**'s week-24 value (-53%) is **not** in the ISSVA table: that cell is blank there. It is added here from the
#   patient vignette (deck slide 20). That scan came after the cutoff and is not yet confirmed by central review. So the
#   waterfall (Plot 1.1) shows P11's bar at its week-12 value (-31.4%), as Relay's does, and the -53% as a separate open dot.
# * Every other value was checked again against the ISSVA table in version 22, and matches it.

# %% [markdown]
# **Source.** The per-patient table under Relay's waterfall: Sisk et al., ISSVA World Congress 2026, late-breaking
# abstract 488, slide 7 ([PDF on relaytx.com](https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf)). One column per patient: diagnosis, mutation, prior
# alpelisib/sirolimus, baseline volume (L), % change at weeks 12, 24 and 36, best response.

# %%
show_source("sisk_issva2026_s7_patient_table.jpg", "Sisk, ISSVA 2026, slide 7: per-patient table")   # screenshot of the source

# %% [markdown]
# The same waterfall in Relay's investor deck, *Vascular Anomalies Update*, May 2026, slide 12
# ([PDF on Relay's investor site](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d)):

# %%
show_source("relay_may2026_s12_waterfall.jpg", "Relay, Vascular Anomalies Update, May 2026, slide 12")   # screenshot of the source

# %% [markdown]
# P11's week-24 value (-53%) comes from the patient vignette on slide 20 of the same deck:

# %%
show_source("relay_may2026_s20_vignette_P11.jpg", "Relay, May 2026 deck, slide 20: P11 vignette")   # screenshot of the source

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
display(patients.astype(object).fillna(""))                                   # show the table, missing values blank
by_arm = {arm: (int(week12_response[arm_of_patient == arm].sum()), int(np.sum(arm_of_patient == arm))) for arm in ARMS}   # (responders, patients)
print("Week-12 responders by arm:", {f"{arm} mg": f"{r} of {n}" for arm, (r, n) in by_arm.items()})   # show the result as a sentence
assert [r for r, n in by_arm.values()] == [2, 6, 4] and observed_responders == 12   # matches the slide

# %%
# ---- PLOT 1.1: best lesion change so far, one bar per patient ("waterfall") -----------------------------------------------
plot_legend = ("one bar per patient with an MRI by the 15 April 2026 cutoff: the best change in lesion volume by the "
               "cutoff, sorted from the largest growth (left) to the largest shrinkage (right). The colour is the "
               "dose arm (darker = higher dose: 100, 300 or 400 mg twice daily). Bars that reach the dashed line at "
               "-20% are responses: 12 of 20. The open dot is P11's later week-24 value (after the cutoff, from its "
               "case-study slide), not its bar.")   # the legend, printed under the chart
# Chart type: vertical bars coloured by dose arm. Alternatives: sort the bars by arm; dots instead of bars.
best_change = patients[["W12", "W24", "W36"]].min(axis=1).values             # most negative change in the table
best_by_cutoff = best_change.copy()                                           # Relay's waterfall shows the best change BY THE CUTOFF
p11 = int(np.where(patients["ID"] == "P11")[0][0])                            # P11's week-24 scan came after the cutoff (case-study
best_by_cutoff[p11] = patients["W12"].iloc[p11]                               # slide), so its bar is its week-12 value, -31.4%
assert np.all(np.diff(best_by_cutoff) <= 0)                                   # the bars now fall steadily, as on Relay's waterfall
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for arm in ARMS:                                                              # one arm at a time, so each gets a legend entry
    in_arm = arm_of_patient == arm                                            # patients in this arm
    ax.bar(np.arange(N_KNOWN)[in_arm], best_by_cutoff[in_arm], width=BAR_SIZE, color=COLOR_ARM[arm], label=f"{arm} mg BID")   # bars
ax.plot(p11, patients["W24"].iloc[p11], MARKER, markerfacecolor="white", markeredgecolor=COLOR_ARM[300], markeredgewidth=1.2,
        markersize=MARKER_SIZE + 1.5, linestyle="none", label="P11 at week 24 (case-study slide, after the cutoff)")   # the later value
ax.axhline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response threshold
ax.set_xticks(np.arange(N_KNOWN))                                             # one tick per patient
ax.set_xticklabels(patients["ID"], rotation=90)                               # patient labels
ax.set_ylim(-90, 12)                                                          # room above zero
ax.set_ylabel("Best change by the cutoff (%)")                                # y-axis title
ax.set_title("12 of 20 patients responded by week 12 (dashed line = -20%)")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="lower left")                                                   # arm colours
plot_source = ("Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); P11's week-24 "
               'value from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
show_plot("1.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** 12 of the 20 patients responded. By arm the counts are 2 of 7 on 100 mg, 6 of 6 on 300 mg and 4 of 7
# on 400 mg twice daily. So response goes up from 100 to 300 mg, but 400 mg did worse than 300 mg. There are three
# possible reasons, and the report comes back to each:
#
# 1. **Less drug taken.** Relay says that the 400 mg patients had more dose interruptions: they took a median 77% of their
#    doses, against 99% at 300 mg (Section 5a explains what this median shows and what it hides).
# 2. **Lesion size.** Small lesions shrank more, and the 300 mg arm happened to have the smallest lesions (Plot 1.2 below;
#    Section 6b tests this in depth).
# 3. **Chance.** Each arm has only 6 or 7 patients with a scan. Plot 1.1a shows how little such a count can say.
#
# **Toy example: what "6 of 6" can mean.** Suppose the true response rate on 300 mg were 60%. Then 6 responders out of 6
# would still happen in 0.6 x 0.6 x 0.6 x 0.6 x 0.6 x 0.6 = 4.7% of trials. If the true rate were 95%, it would happen in
# 74% of trials. So "6 of 6" does not prove that every patient responds; it fits a wide band of true rates.
#
# **The exact 95% range of a count.** Plot 1.1a shows, for each arm, the band of true response rates that its count does
# not rule out: the exact 95% range (the Clopper-Pearson interval). It is worked out for each arm on its own, from that
# arm's count alone: r responders out of n patients scanned. Lesion size, blood level and the other arms play no part.
# Each end leaves out 2.5%:
#
# * **Lower end:** the true rate at which a count as high as the one seen, or higher, would happen only 2.5% of the time.
#   A lower true rate makes the count too unlikely.
# * **Upper end:** the true rate at which a count as low as the one seen, or lower, would happen only 2.5% of the time.
#   A higher true rate makes the count too unlikely.
#
# For 6 of 6 there is no higher count, so the upper end is 100%. For the lower end, six responders in a row at a true
# rate p happen with a chance of p to the power 6; that chance is 2.5% at p = 54%. So 6 of 6 allows any true rate from
# 54% to 100%. With 2 of 7 the range runs from 4% to 71%, and with 4 of 7 from 18% to 90%.
#
# The range is called **exact** because it uses the chance of each possible count (the binomial distribution) directly.
# The textbook formula, the observed rate plus or minus 1.96 standard errors, treats a count like a bell curve and fails
# with 6 or 7 patients: for 6 of 6 it gives "100% to 100%". Used again and again, the exact range holds the true rate at
# least 95% of the time. Appendix Section A14 shows this, and explains how this range differs from the model's ranges.

# %%
# ---- What each arm's count can mean: exact 95% ranges --------------------------------------------------------------------
arm_rows = []                                                                 # one row per arm
for arm in ARMS:                                                               # the three arms, one at a time
    r, n = by_arm[arm]                                                        # responders and patients with a scan
    low = beta_dist.ppf(0.025, r, n - r + 1) if r > 0 else 0.0                # exact 95% range, lower end
    high = beta_dist.ppf(0.975, r + 1, n - r) if r < n else 1.0               # exact 95% range, upper end
    arm_rows.append({"arm": f"{arm} mg BID", "responders": f"{r} of {n}", "observed (%)": round(r / n * 100),   # add this row to the list
                     "true rate, 95% range: low (%)": round(low * 100), "high (%)": round(high * 100)})
arm_ranges = pd.DataFrame(arm_rows)                                           # collect into a table
display(arm_ranges)                                                           # show it
print(f"Toy check: if the true rate were 60%, 6 of 6 would happen {0.6 ** 6:.1%} of the time; if it were 95%, {0.95 ** 6:.0%}")   # show the toy's result

# ---- PLOT 1.1a: what each arm's count can mean -----------------------------------------------------------------------------
plot_legend = ("each arm's observed week-12 response rate (dot), the band of true rates that its count does not rule "
               'out (exact 95% range, vertical line), and the rate of all 20 patients together (dashed line). Plot 3.3a '
               "repeats this chart with the model's rate for each arm and the once-daily forecast.")   # the legend, printed under the chart
# Chart type: dots with range lines. Alternatives: bars with error bars (a bar suggests a solid amount, but the point here
# is the uncertainty), or a table only (above).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
pooled = week12_response.mean() * 100                                         # all 20 together: 60%
ax.axhline(pooled, color=GREY, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE,
           label=f"all 20 patients together: {week12_response.sum()} of 20 ({pooled:.0f}%)")   # the rate of all 20
for x, (arm, row) in enumerate(zip(ARMS, arm_rows)):                          # one range per arm
    ax.plot([x, x], [row["true rate, 95% range: low (%)"], row["high (%)"]], color=COLOR_ARM[arm], linewidth=LINE_WIDTH * 2.5,
            solid_capstyle="round")                                           # the 95% range of true rates
    ax.plot(x, row["observed (%)"], MARKER, color=COLOR_ARM[arm], markersize=MARKER_SIZE + 3,
            markeredgecolor="white", markeredgewidth=MARKER_EDGE_WIDTH)       # the observed rate
    ax.text(x + 0.08, row["observed (%)"], f'{row["responders"]}  ({row["true rate, 95% range: low (%)"]}% to {row["high (%)"]}%)',
            va="center", ha="left", fontsize=NOTE_SIZE, color=INK)            # count and range, beside the dot
ax.set_xticks(range(len(ARMS)))                                               # one position per arm
ax.set_xticklabels([f"{arm} mg twice daily" for arm in ARMS])                 # arm names
ax.set_xlim(-0.5, 2.6)                                                        # room for the labels
ax.set_ylim(0, 105)                                                           # response rates
ax.set_ylabel("Week-12 response rate (%)")                                    # y-axis title
ax.set_title("Each arm alone says little: 6 of 6 fits any true rate from 54% to 100%")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
ax.legend(loc="lower center", fontsize=NOTE_SIZE)                             # the dashed line, in the empty space at the bottom
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table) (week-12 results by '
               "arm); exact 95% ranges calculated here from each arm's count")   # where the data come from, printed under the chart
show_plot("1.1a", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **What it shows, and why it matters.** The bands are wide and they overlap. The 300 mg arm's 6 of 6 fits any true rate
# from 54% to 100%, and the 400 mg arm's 4 of 7 fits rates from 18% to 90%. So the dip from 300 to 400 mg can be chance
# alone. It also means that no single arm can tell us what 400 mg once daily will do. The forecast must pool patients
# across arms, linked by what differs between them: the blood level and the lesion size. That is what the yes/no model of
# Section 3 does, with the 100 mg and 400 mg arms; Section 3b explains why it leaves the 300 mg arm's 6 of 6 out.
#
# **Lesion size.** Small lesions tend to shrink more. Plot 1.2 checks this.
#

# %%
# ---- PLOT 1.2: does lesion size matter? ------------------------------------------------------------------------------------
plot_legend = ("one dot per patient: the change in lesion volume at week 12 (vertical axis) against the starting "
               "lesion volume (horizontal axis, litres on a log scale, from 0.1 to 18 L). The colour is the dose arm "
               "(darker = higher dose). The horizontal line at -20% is the response line; dots below it responded. "
               "Small lesions tended to shrink more.")   # the legend, printed under the chart
# Chart type: scatter. Alternatives: average shrinkage for small, medium and large lesions as bars.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for arm in ARMS:                                                              # one colour per arm
    in_arm = arm_of_patient == arm                                            # patients in this arm
    ax.plot(patients["baseline_L"][in_arm], patients["W12"][in_arm], MARKER, color=COLOR_ARM[arm], label=f"{arm} mg BID")   # draw a line or dots
ax.axhline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response threshold
ax.set_xscale("log")                                                          # volumes span 0.1 to 18 litres
ax.set_xticks([0.1, 0.3, 1, 3, 10])                                           # readable ticks (version 39: no more 10^-1 labels)
ax.set_xticklabels(["0.1 L", "0.3 L", "1 L", "3 L", "10 L"])                  # ... with their units
ax.minorticks_off()                                                           # no unlabelled small ticks
ax.set_xlabel("Lesion volume at the start (litres, log scale)")               # x-axis title
ax.set_ylabel("Change at week 12 (%)")                                        # y-axis title
ax.set_title("Smaller lesions shrank more by week 12")                        # chart title
ax.legend(loc="upper left")                                                   # arm colours
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table) (starting lesion '
               'volume and week-12 change)')   # where the data come from, printed under the chart
show_plot("1.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** Small lesions shrank more, on average. The 300 mg arm happened to have small lesions, so part of its
# 6 of 6 may come from lesion size and not only from the dose. The response model of Section 3 therefore uses both the
# blood level and the lesion size, and leaves the 300 mg arm out of its fit; Section 6b asks how much of the size effect
# is really a blood-level effect.
#
# **Without treatment these lesions do not shrink.** In 30 untreated patients with PROS scanned a median of 6.3 years
# apart, every target lesion grew, by 2.6% to 233% (median +38%), and none shrank (Fraissenon et al., Eur J Radiol 2026;
# full text read as the medRxiv preprint). That is about +5% a year, or roughly +1% over 12 weeks. So a fall of 20% or
# more at week 12 is a drug effect, not a lesion that would have shrunk anyway, and a lesion that only holds still on
# drug is also doing better than it would untreated. Appendix A6f asks the related question of MRI reading error.
#
# **Is it the dose in disguise?** The 300 mg arm had the smallest lesions, and the two largest lesions were on 100 mg. So
# Plot 1.2 mixes two things: lesion size and dose. Plot 1.2a takes the dose out by comparing patients **within the same
# arm** (added in version 39).
#
# **How the lines are made.** One straight-line fit for all 20 patients, with its own level for each arm and one shared
# slope against lesion size (on the log scale; least squares). The shared slope compares lesions of different size in the
# same arm, so the dose cannot drive it. Its 80% range comes from re-running the fit 2,000 times on patients drawn at
# random, with repeats, within each arm (a bootstrap, as in Section 6b).
#
# **Toy example: a slope within groups.** Two arms of two patients. In arm A, a 0.1 L lesion fell 40% and a 1 L lesion
# fell 30%; in arm B, a 0.1 L lesion fell 60% and a 1 L lesion fell 50%. Within each arm the tenfold larger lesion shrank
# 10 points less, so the shared slope is +10 points per tenfold, whatever the gap between the arms (the code checks it).

# %%
# ---- PLOT 1.2a: lesion size and week-12 change, within each arm (added in version 39) ---------------------------------------
def within_arm_fit(arms, sizes_log10, changes):                               # a small function, used below (what it does is in the next line)
    """Fit change = level of the arm + slope x log10(volume) by least squares; return [level 100, level 300, level 400, slope]."""
    columns = [(arms == arm).astype(float) for arm in ARMS] + [sizes_log10]     # one 0/1 column per arm, then the size
    return np.linalg.lstsq(np.column_stack(columns), changes, rcond=None)[0]   # the least-squares numbers


toy_fit = np.linalg.lstsq(np.column_stack([[1, 1, 0, 0], [0, 0, 1, 1], [-1, 0, -1, 0]]), [-40, -30, -60, -50], rcond=None)[0]   # toy: arms A and B, sizes 0.1 and 1 L
print(f"Toy: shared slope {toy_fit[2]:+.0f} points per tenfold")             # show the toy's result
assert round(toy_fit[2]) == 10                                                # the toy's +10

size_log10 = np.log10(patients["baseline_L"].values)                         # each patient's lesion size, log10 of litres
within_fit = within_arm_fit(arm_of_patient, size_log10, patients["W12"].values)   # the fit to the 20 patients
rng_within = np.random.default_rng(39)                                        # its own random stream: the main stream is not moved
resampled_slopes = []                                                         # the slope of each re-run
for _ in range(2000):                                                         # 2,000 re-runs
    pick = np.concatenate([rng_within.choice(np.where(arm_of_patient == arm)[0], np.sum(arm_of_patient == arm))
                           for arm in ARMS])                                  # patients drawn with repeats, within each arm
    resampled_slopes.append(within_arm_fit(arm_of_patient[pick], size_log10[pick], patients["W12"].values[pick])[3])   # this re-run's slope
resampled_slopes = np.array(resampled_slopes)                                 # as an array
print(f"Within each arm: {within_fit[3]:+.1f} points per tenfold larger lesion (80% range "
      f"{np.percentile(resampled_slopes, 10):+.1f} to {np.percentile(resampled_slopes, 90):+.1f}; above 0 in "
      f"{np.mean(resampled_slopes > 0):.0%} of re-runs); arm levels at 1 L: "
      + ", ".join(f"{arm} mg {within_fit[i]:+.0f}%" for i, arm in enumerate(ARMS)))   # show the result as a sentence

plot_legend = ("one dot per patient: the change in lesion volume at week 12 (vertical axis) against the starting lesion "
               "volume (horizontal axis, litres on a log scale), coloured by dose arm (darker = higher dose). Each line is "
               "that arm's fit, drawn over its own range of lesion sizes; the three lines share one slope, which compares "
               "lesions of different size within the same arm, so the dose cannot drive it. The dashed line at -20% is the "
               "response line; dots below it responded.")   # the legend, printed under the chart
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.axhline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response line
for i, arm in enumerate(ARMS):                                                # one arm at a time
    in_arm = arm_of_patient == arm                                            # its patients
    line_x = np.linspace(size_log10[in_arm].min(), size_log10[in_arm].max(), 50)   # across the arm's own sizes
    ax.plot(10 ** line_x, within_fit[i] + within_fit[3] * line_x, color=COLOR_ARM[arm], linewidth=LINE_WIDTH)   # the arm's fitted line
    ax.plot(patients["baseline_L"][in_arm], patients["W12"][in_arm], MARKER, markersize=MARKER_SIZE + 1, color=COLOR_ARM[arm],
            markeredgecolor=MARKER_EDGE, markeredgewidth=MARKER_EDGE_WIDTH, label=f"{arm} mg BID ({in_arm.sum()})")   # the patients
ax.set_xscale("log")                                                          # volumes span 0.1 to 18 litres
ax.set_xticks([0.1, 0.3, 1, 3, 10])                                           # readable ticks
ax.set_xticklabels(["0.1 L", "0.3 L", "1 L", "3 L", "10 L"])                  # ... with their units
ax.minorticks_off()                                                           # no unlabelled small ticks
ax.set_xlabel("Lesion volume at the start (litres, log scale)")               # x-axis title
ax.set_ylabel("Change at week 12 (%)")                                        # y-axis title
ax.set_title(f"Within each arm, smaller lesions shrank more: about {within_fit[3]:.0f} points per tenfold")   # chart title
ax.legend(loc="lower right")                                                  # arm colours, in the empty corner
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table) (starting lesion '
               'volume and week-12 change); fit and re-runs: this section')   # where the data come from, printed under the chart
show_plot("1.2a", plot_legend, plot_source)                                   # draw the chart (and save a copy)
assert round(within_fit[3], 1) == 12.9                                        # the slope in the text
assert [round(v) for v in within_fit[:3]] == [-14, -41, -28]                  # the arm levels at 1 L in the text
assert round(np.percentile(resampled_slopes, 10)) == 5 and round(np.percentile(resampled_slopes, 90)) == 22 and np.mean(resampled_slopes > 0) > 0.95   # the range in the text

# %% [markdown]
# **What Plot 1.2a shows.** Within the same arm, a lesion ten times larger shrank about **13 points less** by week 12
# (80% range 5 to 22 points; positive in more than 95% of re-runs). So most of the size trend of Plot 1.2 is not the dose
# in disguise. The arms also sit at different levels: at the same 1 L lesion the fit expects a change of about -14% on
# 100 mg, -41% on 300 mg and -28% on 400 mg. The 100 mg arm (below the IC80 line all day, Section 2c) shrank least, but 400
# mg did not beat 300 mg, partly because 400 mg patients took only about three quarters of their dose (Section 2c).
#
# **Exposure or lesion size?** Both matter, by similar amounts in these 20 patients: a typical difference in blood level
# between two patients moves the week-12 change about as much as a typical difference in lesion size. Section 6b compares
# them side by side and shows the same pattern in alpelisib's FDA review.
#
# **What 1a showed.** Response rises from 100 to 300 mg twice daily, but the arms are too small to read one dose off on its
# own. The forecast must pool patients through what differs between them.

# %% [markdown]
# ### 1b. The 12 patients not yet scanned at the cutoff
#
# 11, 11 and 10 patients were randomised to the three arms. Subtracting the 20 above leaves 4, 5 and 3 patients whose
# first scan came after the cutoff. Nothing else is known about them individually. The table below puts the two groups
# side by side (added in version 37).
#
# **Why they matter.** By the 14 December update these 12 patients will have scans too. So the forecast for all 32 Part 1
# patients (Section 4) must guess their results; it does so from the scanned patients in the same arm.
#
# **Source.** Arm sizes and demographics: Relay, *Vascular Anomalies Update*, May 2026, slide 10 ([PDF](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d)).

# %%
show_source("relay_may2026_s10_demographics.jpg", "Relay, May 2026 deck, slide 10: demographics")   # screenshot of the source

# %%
ARM_SIZE = {100: 11, 300: 11, 400: 10}                                        # patients randomised to each arm
new_arms = np.array([arm for arm in ARMS for _ in range(ARM_SIZE[arm] - by_arm[arm][1])])   # arm of each of the 12 new patients
N_NEW, N_ALL = len(new_arms), N_KNOWN + len(new_arms)                         # 12 new, 32 in all
assert [int(np.sum(new_arms == arm)) for arm in ARMS] == [4, 5, 3]            # 4, 5 and 3

# ---- Table: who was shown in May, and the mix of the 12 patients still to come --------------------------------------------
mix_rows = []                                                                 # one table row per arm, then a total row
for arm in ARMS:                                                              # the three arms, one at a time
    scanned = int(np.sum(arm_of_patient == arm))                              # patients with a scan by the 15 April cutoff (shown in May)
    responders = int(np.sum(week12_response[arm_of_patient == arm]))              # their week-12 responders
    new = int(np.sum(new_arms == arm))                                        # patients without a scan at the cutoff
    mix_rows.append({"arm": f"{arm} mg twice daily",                       # the arm
                     "patients in Part 1 (slide 10)": ARM_SIZE[arm],          # randomised to the arm
                     "scanned by the cutoff, shown in May (slide 7)": scanned,   # in the per-patient table
                     "week-12 responders shown in May": f"{responders} of {scanned} ({responders / scanned:.0%})",   # the May count
                     "not yet scanned: the last 12": new,                     # still to come
                     "share of the last 12 (%)": round(new / N_NEW * 100),    # the mix of the 12
                     "share of the first 20 (%)": round(scanned / N_KNOWN * 100)})   # the mix of the 20, for comparison
mix_rows.append({"arm": "All", "patients in Part 1 (slide 10)": sum(ARM_SIZE.values()),   # the total row
                 "scanned by the cutoff, shown in May (slide 7)": N_KNOWN,    # 20
                 "week-12 responders shown in May": f"{int(week12_response.sum())} of {N_KNOWN} ({week12_response.mean():.0%})",   # 12 of 20
                 "not yet scanned: the last 12": N_NEW, "share of the last 12 (%)": 100, "share of the first 20 (%)": 100})   # 12; 100% each
patient_mix = pd.DataFrame(mix_rows).set_index("arm")                         # collect into a table
display(patient_mix)                                                          # show the table
assert patient_mix["patients in Part 1 (slide 10)"].tolist() == [11, 11, 10, 32]   # slide 10
assert patient_mix["scanned by the cutoff, shown in May (slide 7)"].tolist() == [7, 6, 7, 20]   # slide 7
assert patient_mix["week-12 responders shown in May"].tolist() == ["2 of 7 (29%)", "6 of 6 (100%)", "4 of 7 (57%)", "12 of 20 (60%)"]   # the May counts
assert patient_mix["not yet scanned: the last 12"].tolist() == [4, 5, 3, 12]  # the last 12
assert patient_mix["share of the last 12 (%)"].tolist() == [33, 42, 25, 100] and patient_mix["share of the first 20 (%)"].tolist() == [35, 30, 35, 100]   # the shares in the text

# %% [markdown]
# **What the table shows.** Relay showed 20 patients in May: 7, 6 and 7 on 100, 300 and 400 mg twice daily. The 12 still
# to come are 4, 5 and 3. Relay has not published this split: it is each arm's size (slide 10) minus its scanned patients
# (slide 7). So the last 12 lean towards 300 mg: 5 of 12 (42%), against 6 of the first 20 (30%), and fewer are on 400 mg
# (25% against 35%). Nothing else is known about the 12 one by one: no lesion sizes, no diagnoses.
#
# **Why the mix matters.** The first-scan rate of all 32 depends most on the 5 new 300 mg patients. Section 4a gives each
# of them the chance that the response curve gives at the 300 mg level (about 50%), not the 6 of 6. Borrowing from the 6
# of 6 would give each about 87%, as the frozen forecast of version 10 did.


# %% [markdown]
# ### 1c. Blood levels on twice-daily dosing (day 15, with food)
#
# Mean plasma level and its standard deviation over one 12-hour dosing interval, by arm (Relay, 19 May 2026 deck,
# slide 11, read off the chart). PK was measured in 6, 6 and 7 patients. The 12-hour value repeats the 0-hour value.
#
# **Why they matter.** These are the only blood levels measured in patients. Section 2 builds the once-daily day from
# them, and the response model of Section 3 links each arm's level to its response.
#
# **Source.** Relay, *Vascular Anomalies Update*, May 2026, slide 11 ([PDF](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d)). The dashed lines are Relay's IC80
# (upper) and IC50 (lower).

# %%
show_source("relay_may2026_s11_pk_day15.jpg", "Relay, May 2026 deck, slide 11: day-15 PK by dose")   # screenshot of the source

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
print("SD / mean on the slide (patient-to-patient spread):", {f"{arm} mg": f"{v:.0%}" for arm, v in spread_ratio.items()}, f"-> CV_EXPOSURE = {CV_EXPOSURE:.0%}")   # show the result as a sentence

# %%
# ---- PLOT 1.3: measured levels on twice-daily dosing -------------------------------------------------------------------------
plot_legend = ("one line per arm (100, 300 and 400 mg twice daily, with food): the mean blood level over the 12 "
               "hours after the morning dose on day 15. Each bar reaches one standard deviation above the mean and "
               "shows how much patients differ. The dashed line is Relay's IC80 (2,980 ng/mL) and the dotted line "
               "its IC50 (745 ng/mL). The curves are nearly flat: the level hardly moves between doses.")   # the legend, printed under the chart
# Chart type: lines with one-sided error bars (as on the slide). Alternatives: shaded bands (ax.fill_between).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for arm in ARMS:                                                              # one line per arm
    ax.errorbar(pk_hours, pk_means[arm], yerr=[np.zeros(len(pk_hours)), pk_sd[arm]], marker=MARKER, color=COLOR_ARM[arm],
                capsize=3, elinewidth=THIN_LINE, label=f"{arm} mg BID")       # mean with a bar one SD above
for level, name in [(IC80, "IC80"), (IC50, "IC50")]:                          # Relay's two reference lines
    ax.axhline(level, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # a horizontal reference line
    ax.text(12.25, level, name, color=INK_SOFT, fontsize=NOTE_SIZE, va="center")   # a label written on the chart
ax.set_xlim(-0.4, 12.2)                                                       # one dosing interval
ax.set_ylim(0, 11500)                                                         # room for the legend
ax.set_xticks(np.arange(0, 13, 2))                                            # a tick every 2 hours
ax.set_xlabel("Hours after the morning dose (day 15, with food)")             # x-axis title
ax.set_ylabel("Plasma level (ng/mL), mean + SD")                              # y-axis title
ax.set_title("Measured blood levels on twice-daily dosing")                   # chart title
ax.legend(loc="upper center", ncol=3)                                         # arm colours
plot_source = ("Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); Relay's IC80 "
               'and IC50 lines (May 2026 update, slide 11)')   # where the data come from, printed under the chart
show_plot("1.3", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** The level rises with the dose: about 1,700 ng/mL on 100 mg, 4,800 on 300 mg and 7,100 on 400 mg twice
# daily at the start of the interval. On twice-daily dosing the line is almost flat, because the next dose comes before
# the level can fall far. The 100 mg arm sits below IC80 all day; the 300 and 400 mg arms sit above it. Patients differ by
# about 30% around the mean (the standard deviation divided by the mean is 24% to 34% on the slide), so the model gives
# its virtual patients a 30% spread.

# %% [markdown]
# ### 1d. One dose in healthy volunteers (used only for the shape of the late hours)
#
# The patient data stop at 12 hours. A once-daily day also needs hours 12 to 24, where the lowest level (the
# **trough**) falls. That shape comes from a single 600 mg dose in 8 healthy volunteers (Shen et al., ACCP 2026
# poster 704). Only the shape is used, never the level.
#
# **Why only the shape.** Healthy volunteers took one fasted dose; the patients take repeated doses with food, and their
# levels run much higher (appendix A1i). What carries over is how fast a dose fades: by hour 24 a volunteer's level was
# still 96% of the hour-12 level. Section 2 uses this fade to rebuild the once-daily day.
#
# **Source.** Shen et al., ACCP 2026, poster 704 ([PDF on relaytx.com](https://relaytx.com/wp-content/uploads/2026/09/ACCP-2026_Shen_Zovega-Poster_FINAL_22sept2026.pdf)): Figure 4 (mean level after one 600 mg
# dose, log scale) and Table 3 (half-life 23.6 h, peak at 4 h).

# %%
show_source("shen_accp2026_fig4_table3_volunteer_pk.jpg", "Shen, ACCP 2026: Figure 4 and Table 3")   # screenshot of the source

# %%
hv_hours = np.array([1, 2, 3, 4, 5, 6, 7, 8, 12, 24, 48, 72, 96, 120, 144], dtype=float)   # hours after the dose
hv_conc = np.array([48, 241, 347, 417, 361, 328, 306, 289, 256, 247, 149, 77, 38.9, 19.0, 8.8])   # mean ng/mL
print(f"Volunteers: the level at 24 hours is {hv_conc[9] / hv_conc[8]:.0%} of the level at 12 hours")   # show the result as a sentence

# %% [markdown]
# **How a dose behaves in the blood.** Plot 1.3a draws the volunteers' curve. It shows the three things that the rest of
# the model uses: how fast a dose is absorbed (the rise), how long it stays (the slow fall), and how little the level
# changes between hour 12 and hour 24 (the part that sets the once-daily trough).

# %%
# ---- PLOT 1.3a: one dose in healthy volunteers: a fast rise, then a slow fall ------------------------------------------------
plot_legend = ('the mean blood level after one 600 mg fasted dose in 8 healthy volunteers, on a log scale, where a '
               'steady fall is a straight line. The peak (hour 4), the flat stretch from hour 12 to hour 24 (shaded) '
               'and the half-life from the last four points (dashed) are marked.'
               " The dotted line is Relay's IC50 line (745 ng/mL); the IC80 line (2,980 ng/mL) is far above these single-dose levels.")   # the legend, printed under the chart
# Chart type: points joined by lines on a log y-axis. Alternatives: a linear y-axis (hides the steady fall).
tail_fit = np.polyfit(hv_hours[-4:], np.log(hv_conc[-4:]), 1)                  # straight line through the last four points (log scale)
half_life_tail = np.log(2) / -tail_fit[0]                                     # hours for the level to halve
peak_hour = hv_hours[np.argmax(hv_conc)]                                      # hour of the highest level
print(f"Peak {hv_conc.max():.0f} ng/mL at hour {peak_hour:.0f}; half-life from the last four points {half_life_tail:.1f} h "   # show the result as a sentence
      f"(poster, Table 3: 23.6 h); level at 24 h is {hv_conc[9] / hv_conc[8]:.0%} of hour 12")
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.axvspan(12, 24, color=COLOR_QD_FED, alpha=BAND_ALPHA, linewidth=0)          # hours 12 to 24: what sets the once-daily trough
ax.plot(hv_hours, hv_conc, MARKER + "-", color=PLUM, markersize=MARKER_SIZE, linewidth=LINE_WIDTH)   # the measured means
tail_hours = np.linspace(24, 150, 50)                                         # where the straight-line fall is drawn
ax.plot(tail_hours, np.exp(np.polyval(tail_fit, tail_hours)), color=INK_SOFT, linestyle=REFERENCE_STYLE,
        linewidth=THIN_LINE)                                                  # the fitted fall
ax.axhline(IC50, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)          # Relay's IC50 line (745 ng/mL)
ax.text(149, IC50 * 1.07, f"IC50 ({IC50:,.0f} ng/mL)", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right", va="bottom")   # a label written on the chart
ax.set_yscale("log")                                                          # a steady fall becomes a straight line
ax.set_ylim(5, 1000)                                                          # levels (ng/mL)
ax.set_yticks([10, 30, 100, 300, 1000])                                      # plain numbers on the log axis
ax.set_yticklabels(["10", "30", "100", "300", "1,000"])                        # y-axis tick labels
ax.yaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_xlim(0, 150)                                                           # six days
ax.set_xticks(np.arange(0, 145, 24))                                          # one tick per day
ax.text(peak_hour + 2, hv_conc.max() * 1.12, f"peak at hour {peak_hour:.0f} ({hv_conc.max():.0f} ng/mL)", fontsize=NOTE_SIZE, color=INK)   # a label written on the chart
ax.text(18, 150, "hours 12 to 24:\nthe level barely moves\n(" + f"{hv_conc[9] / hv_conc[8]:.0%}" + " of hour 12)",
        fontsize=NOTE_SIZE, color=COLOR_QD_FED, ha="center", va="top")        # the flat stretch
ax.text(100, np.exp(np.polyval(tail_fit, 100)) * 1.6, f"then it halves about every {half_life_tail:.0f} hours",
        fontsize=NOTE_SIZE, color=INK_SOFT, ha="left")                        # the slow fall
ax.set_xlabel("Hours after one 600 mg dose (healthy volunteers, fasted)")     # x-axis title
ax.set_ylabel("Plasma level (ng/mL, log scale)")                              # y-axis title
ax.set_title("One dose rises for 4 hours, then halves about once a day")      # chart title
plot_source = ("Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy volunteers); Relay's IC80 "
               'and IC50 lines (May 2026 update, slide 11)')   # where the data come from, printed under the chart
show_plot("1.3a", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **How to read Plot 1.3a.** The dots are the mean blood levels after one dose, on a log scale, where a level that halves
# at a steady pace falls along a straight line. The teal band marks hours 12 to 24 after the dose; the dashed line is
# the steady fall fitted to the last four points.
#
# **What it shows.** Zovegalisib is absorbed within a few hours and then leaves the body slowly: the level halves about
# once a day (23.6 hours on the poster). Between hour 12 and hour 24 it hardly falls, which is why a once-daily dose
# still covers the second half of the day. A slow fall also means that each new dose lands on what is left of the
# earlier ones, so the level builds up over the first week until it settles (Section 2f, Plot 2.5). The patients' own
# levels (Plot 1.3) are much higher, because they take repeated doses with food; only this curve's shape is used.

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

# %%
show_source("varkaris_aacr2023_s10_inhibition_curve.jpg", "Varkaris, AACR 2023, slide 10: inhibition curve")   # screenshot of the source

# %%
# ---- Toy example in code ------------------------------------------------------------------------------------------------------
toy_levels = np.array([1.0, 4.0, 9.0])                                        # three levels, in units of EC50
print("Toy: effect at levels 1, 4, 9 =", np.round(100 * toy_levels / (toy_levels + 1.0)), "% (maximum 100%, EC50 = 1)")   # show the toy's result


def emax_curve(level, maximum, half_level):                                    # a small function, used below (what it does is in the next line)
    """The levelling-off curve: effect at a drug level, given the maximum effect and the level giving half of it."""
    return maximum * level / (level + half_level)                              # the result


# ---- The real curve: points read off the slide's fitted line (plasma level in ng/mL, inhibition in %) ---------------------
human_level = np.array([250, 500, 750, 1000, 1500, 2000, 3000, 4000, 5000, 6000, 8000, 10000, 11500], dtype=float)
human_inhibition = np.array([23.2, 36.8, 45.5, 52.0, 60.3, 65.2, 71.6, 75.4, 77.8, 79.4, 81.5, 83.0, 83.7])   # inhibition (%) read off the curve at those levels
(HUMAN_MAX, HUMAN_EC50), _ = curve_fit(emax_curve, human_level, human_inhibition, p0=[90.0, 700.0])   # fit the curve
print(f"Fitted curve: maximum {HUMAN_MAX:.1f}%, half-maximal level {HUMAN_EC50:,.0f} ng/mL; "   # show the result as a sentence
      f"80% of the maximum is reached at {4 * HUMAN_EC50:,.0f} ng/mL (Relay's IC80 line: {IC80:,.0f}), "
      f"which is {0.8 * HUMAN_MAX:.0f}% absolute inhibition")

# %%
# ---- PLOT 1.4: the inhibition curve, with IC50 and IC80 ---------------------------------------------------------------------
plot_legend = ("the share of the PI3K pathway switched off (pAKT inhibition in mutant cells, vertical axis) against "
               "the drug level in patients' plasma (horizontal axis). The line is the fitted curve; the dots are the "
               "values read off Relay's slide. The horizontal line is the curve's maximum, and the marked levels are "
               "where the curve reaches 50% (IC50) and 80% (IC80) of that maximum: 80% of the maximum is about 71% "
               "absolute inhibition.")   # the legend, printed under the chart
# Chart type: a line with markers and reference lines. Alternatives: a log x-axis to spread out the low levels.
smooth_level = np.linspace(1, 12000, 400)                                     # a fine grid of levels
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(smooth_level, emax_curve(smooth_level, HUMAN_MAX, HUMAN_EC50), color=PLUM, label="Fitted curve")   # the fit
ax.plot(human_level, human_inhibition, MARKER, color=INK, markersize=MARKER_SIZE - 2, label="Read off the slide")   # the readings
ax.axhline(HUMAN_MAX, color=GREY, linestyle=":", linewidth=THIN_LINE)         # the maximum
ax.text(11900, HUMAN_MAX + 1.5, f"maximum {HUMAN_MAX:.0f}%", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # a label written on the chart
for level, share, name in [(IC50, 0.5, "IC50"), (IC80, 0.8, "IC80")]:          # Relay's two lines
    ax.plot([level, level], [0, share * HUMAN_MAX], color=GOLD, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # draw a line or dots
    ax.text(level + 150, 6, f"{name}\n{level:,.0f} ng/mL\n= {share:.0%} of max", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xlim(0, 12000)                                                         # x-axis range
ax.set_ylim(0, 100)                                                           # y-axis range
ax.set_xlabel("Drug level in patient plasma (ng/mL)")                         # x-axis title
ax.set_ylabel("pAKT inhibition in mutant cells (%)")                          # y-axis title
ax.set_title("IC80 = 80% of the maximum inhibition, about 71% absolute")      # chart title
ax.legend(loc="lower right")                                                  # which mark is which
plot_source = ("Varkaris et al., AACR 2023, slide 10 (inhibition measured with patients' plasma); Relay's IC80 and "
               'IC50 lines (May 2026 update, slide 11)')   # where the data come from, printed under the chart
show_plot("1.4", plot_legend, plot_source)                                                              # draw the chart (and save a copy)
# %% [markdown]
# **What it shows, and why it matters.** The curve flattens: above about 3,000 ng/mL, more drug adds little inhibition.
# This is why Relay draws an IC80 line and not an IC90 or IC95 line. Section 2 asks how many hours of the day 400 mg once
# daily keeps above that line, and how that compares with the twice-daily doses.
#
# **What Section 1 showed.** The data are rich in blood levels but thin in responses: 20 patients in three arms, too few to
# read one dose off alone. Response rises from 100 to 300 mg twice daily, and small lesions shrink more. The next two
# sections link the two: Section 2 calculates the blood level on once daily, and Section 3 turns blood levels into
# response chances, using the 100 mg and 400 mg arms, whose blood levels lie on either side of once daily's (the 300 mg
# arm's 6 of 6, with the smallest lesions, is left out of that fit, Section 3b).


# %% [markdown]
# ## 2. How much drug does 400 mg once daily give?
#
# **The question.** What blood level does 400 mg once daily give, how does it compare with the three twice-daily doses,
# and how soon is it reached?
#
# **Why it matters.** This is the crux of the forecast. The response data come from twice-daily patients only. If we know
# where once daily sits on the blood-level scale, we can read its response chance off the twice-daily patients
# (Section 3). Nobody has published blood levels on 400 mg once daily in vascular-anomaly patients, so they must be
# calculated.
#
# **What we do.** We rebuild one day on 400 mg once daily from the measured twice-daily days (2a, 2b), put every regimen
# on the same footing (2c), add the differences between patients (2d), find the twice-daily dose that once daily is most
# like (2e), and check how soon each regimen reaches its steady pattern (2f). Sections 2g and 2h repeat the comparison as
# total daily exposure (AUC) and patient by patient.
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


def steady_state_day(single_dose_curve, doses_per_day):                        # a small function, used below (what it does is in the next line)
    """Level across one day at steady state: add up what is left of every earlier dose (curve on the 3-minute grid)."""
    steps_between_doses = STEPS_PER_DAY // doses_per_day                      # 240 grid points for twice daily, 480 for once daily
    day = np.zeros(STEPS_PER_DAY)                                             # start with nothing in the blood
    first_dose = -(len(single_dose_curve) // steps_between_doses) * steps_between_doses   # go back about 1,000 hours
    for dose_time in range(first_dose, STEPS_PER_DAY, steps_between_doses):   # every dose, from long ago to the end of today
        time_since_dose = np.arange(STEPS_PER_DAY) - dose_time                # grid steps since that dose, for each moment of today
        counts = (time_since_dose >= 0) & (time_since_dose < len(single_dose_curve))   # only after the dose, while it lasts
        day[counts] += single_dose_curve[time_since_dose[counts]]             # add what is left of that dose
    return day                                                                 # the result


# ---- Toy example in code: one dose that peaks at about 4 hours and halves every 24 hours ------------------------------
toy_dose = np.exp(-np.log(2) / 24 * t_grid) - np.exp(-0.8 * t_grid)           # rise then fall (level per unit of dose)
toy_qd = steady_state_day(toy_dose * 2, 1)                                     # a double dose once a day
toy_bid = steady_state_day(toy_dose, 2)                                        # a single dose twice a day
print(f"Toy: once daily: average {toy_qd.mean():.1f}, low {toy_qd.min():.1f}, high {toy_qd.max():.1f}; "   # show the toy's result
      f"twice daily: average {toy_bid.mean():.1f}, low {toy_bid.min():.1f}, high {toy_bid.max():.1f}")

# %%
# ---- PLOT 2.1 (toy): the same daily dose, once or twice a day --------------------------------------------------------
plot_legend = ("made-up numbers: the same daily dose given as a double dose once a day (one line) "
               "or a single dose twice a day (the other), over one steady-state day. The flat line is their common "
               "average level: both schedules give the same average, but once daily swings further above and below "
               "it.")   # the legend, printed under the chart
# Chart type: two lines over one day. Alternatives: bars of average, low and high for each schedule.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(t_day, toy_qd, color=COLOR_QD_FED, label="Double dose once a day")    # once daily
ax.plot(t_day, toy_bid, color=PLUM, label="Single dose twice a day")          # twice daily
ax.axhline(toy_qd.mean(), color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the shared average
ax.text(23.8, toy_qd.mean() * 1.01, "same average", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right", va="bottom")   # a label written on the chart
ax.set_xlim(0, 24)                                                            # one day
ax.set_ylim(0, toy_qd.max() * 1.25)                                           # room for the legend
ax.set_xticks(np.arange(0, 25, 4))                                            # a tick every 4 hours
ax.set_xlabel("Hours after the morning dose (steady state)")                  # x-axis title
ax.set_ylabel("Level (toy units)")                                            # y-axis title
ax.set_title("Toy example: same daily dose, same average, bigger swing once daily (toy)")   # chart title
ax.legend(loc="upper right")                                                  # which line is which
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("2.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** Both schedules have the same average (2.8 in toy units). Once daily swings from 2.0 to 3.5;
# twice daily stays between 2.4 and 3.0. So once daily is not "less drug" per day than the same daily dose split in two;
# it is the same drug with a bigger swing. 400 mg once daily is a different case: it gives half the daily dose of 400 mg
# twice daily, so its average is half as high.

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

# %%
show_source("varkaris_esmo2026_s5_fed_vs_fasted.jpg", "Varkaris, ESMO TAT 2026, slide 5: 400 mg fed vs 600 mg fasted")   # screenshot of the source

# %% [markdown]
# Relay's CEO on the same point (Barclays Global Healthcare Conference, 11 March 2026; transcript bundle p. 93):

# %%
show_source("transcript_barclays_2026-03_p93_food_effect.jpg", "Barclays, March 2026 transcript excerpt")   # screenshot of the source

# %% [markdown]
# **How the late hours are extended.** The volunteers' readings stop at 144 hours, but a dose taken every day still
# leaves a little in the blood after that. So the curve keeps falling at the rate of its last four readings. That rate
# comes from a straight line through the logarithms of those four levels, drawn as close to them as possible (least
# squares: the line that makes the sum of the squared misses smallest). On a log scale a straight line means a steady
# rate of fall, the usual pattern for the late hours of a drug.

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
print(f"A dose keeps {fade_end:.0%} of its hour-12 level at hour 24 (volunteers)")   # show the result as a sentence
print(f"400 mg once daily with food: average {qd_fed.mean():,.0f}, trough {qd_fed.min():,.0f}, peak {qd_fed.max():,.0f} ng/mL; "   # show the result as a sentence
      f"fasted average {qd_fasted.mean():,.0f} ng/mL")

# %%
# ---- PLOT 2.2: how the rebuild splits the twice-daily curve -------------------------------------------------------------
plot_legend = ("the measured 400 mg twice-daily curve (black) = the previous dose's leftover (grey) + the newest "
               'dose alone (plum). Plum then grey, laid end to end, is one day on once-daily dosing.'
               " Dashed and dotted lines: Relay's IC80 (2,980 ng/mL) and IC50 (745 ng/mL).")   # the legend, printed under the chart
# Chart type: lines. Alternatives: stacked areas (ax.stackplot) for the two pieces.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(t_day[:HALF_DAY], bid_day[400][:HALF_DAY], color=INK, label="Measured on 400 mg BID")   # the measured curve
ax.plot(t_day[:HALF_DAY], leftover, color=GREY, linestyle=REFERENCE_STYLE, label="Leftover of the previous dose")   # older dose
ax.plot(t_day[:HALF_DAY], bid_day[400][:HALF_DAY] - leftover, color=PLUM, label="Newest dose alone (measured minus leftover)")   # newest dose
ax.axhline(IC80, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label=f"IC80 ({IC80:,.0f} ng/mL)")   # Relay's two lines
ax.axhline(IC50, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE, label=f"IC50 ({IC50:,.0f} ng/mL)")   # a horizontal reference line
ax.set_xlim(0, 12)                                                            # one dosing interval
ax.set_ylim(0, 11500)                                                         # room for the legend above the lines
ax.set_xticks(np.arange(0, 13, 2))                                            # a tick every 2 hours
ax.set_xlabel("Hours after the newest dose")                                  # x-axis title
ax.set_ylabel("Plasma level (ng/mL)")                                         # y-axis title
ax.set_title("A twice-daily level is the newest dose plus the one before")    # chart title
ax.legend(loc="upper center", ncol=2, fontsize=NOTE_SIZE)                     # which line is which
plot_source = ('Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food); fade between '
               'hours 12 and 24 from Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 mg dose in healthy '
               'volunteers)')   # where the data come from, printed under the chart
show_plot("2.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **How to read Plot 2.2.** The black line is the measured 400 mg twice-daily curve over 12 hours. It splits into two
# parts: the leftover of the previous dose (grey, falling) and the newest dose on its own (coloured). The newest dose
# alone, followed by its own leftover for the next 12 hours, is one day of 400 mg once daily.
#
# **What it shows.** The leftover is large: a dose keeps 83% of its hour-12 level at hour 24 (volunteers). So once daily
# does not fall far before the next dose. With food, 400 mg once daily averages 3,591 ng/mL, with a lowest level
# (trough) of 2,929 and a highest level (peak) of 4,110 ng/mL. Fasted, the average is 2,394 ng/mL.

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
PLOT_REGIMENS = [name for name in REGIMENS if (SHOW_FASTED or "fasted" not in name)
                 and (SHOW_400_BID or not name.startswith("400 mg BID"))]   # the regimens charts draw (Section 0b switches)
regimen_color = {"100 mg BID fed": COLOR_ARM[100], "400 mg QD fasted": COLOR_QD_FASTED, "400 mg QD fed": COLOR_QD_FED,
                 "300 mg BID fed": COLOR_ARM[300], "400 mg BID fed, as taken": COLOR_ARM[400]}   # one colour each

# %%
# ---- PLOT 2.3: one steady-state day for every regimen --------------------------------------------------------------------
plot_legend = ("each regimen's level over 24 hours against the IC80 line. Once daily with food sits just above IC80 "
               'for most of the day. (Taken fasted it would sit below IC80; that line is drawn only if the fasted setting of Section 0b is on.)'
               " Dashed: IC80 (2,980 ng/mL); dotted: IC50 (745 ng/mL).")   # the legend, printed under the chart
# Chart type: lines. Alternatives: bars of each regimen's average level.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for name in PLOT_REGIMENS:                                                         # one line per regimen
    ax.plot(t_day, regimen_day[name], color=regimen_color[name],               # draw a line or dots
            linestyle=":" if "fasted" in name else "-", label=f"{name} (average {regimen_day[name].mean():,.0f})")
ax.axhline(IC80, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the IC80 line
ax.text(24.2, IC80, "IC80", color=INK, fontsize=NOTE_SIZE, va="center")       # name it
ax.axhline(IC50, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)          # the IC50 line
ax.text(24.2, IC50, "IC50", color=INK_SOFT, fontsize=NOTE_SIZE, va="center")  # name it
ax.set_xlim(0, 24)                                                            # one day
ax.set_ylim(0, 8500)                                                          # room for the legend
ax.set_xticks(np.arange(0, 25, 4))                                            # a tick every 4 hours
ax.set_xlabel("Hours after the morning dose (steady state)")                  # x-axis title
ax.set_ylabel("Plasma level, average patient (ng/mL)")                        # y-axis title
ax.set_title("Once daily with food sits just above IC80" + ("; fasted, below" if SHOW_FASTED else ""))   # chart title
ax.legend(loc="upper left", fontsize=NOTE_SIZE, ncol=2)                       # which line is which
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               "(food effect); Relay's IC80 and IC50 lines (May 2026 update, slide 11)")   # where the data come from, printed under the chart
show_plot("2.3", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **How to read Plot 2.3.** One line per regimen over one steady-state day (24 hours), with the twice-daily arms as
# actually taken. The dashed line is Relay's IC80.
#
# **What it shows.** 400 mg once daily with food sits between 100 mg and 300 mg twice daily all day. Its average (3,591
# ng/mL) is above IC80 (2,980), and only its last hours before the next dose dip close to the line. 100 mg twice daily
# stays below IC80 all day; 300 mg and 400 mg twice daily stay above it.

# %% [markdown]
# ### 2d. Patients differ: 10,000 virtual patients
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
    print(f"Toy: a patient at {multiplier:.1f} x the average is above 3,000 for {np.sum(multiplier * toy_curve[:-1] > 3000)} of 24 hours")   # show the toy's result

# ---- 10,000 virtual patients (setting N_VIRTUAL) ----------------------------------------------------------------------------------
positions = (np.arange(N_VIRTUAL) + 0.5) / N_VIRTUAL                          # 10,000 evenly spaced positions from low to high
sigma_log = np.sqrt(np.log(1 + CV_EXPOSURE ** 2))                             # a 30% spread expressed on the log scale
patient_scale = np.exp(sigma_log * norm.ppf(positions))                       # log-normal multipliers at those positions
patient_scale = patient_scale / patient_scale.mean()                          # centred on an average of 1
rows = []                                                                     # one row per regimen
for name in REGIMENS:                                                         # each regimen
    everyone = patient_scale[:, None] * regimen_day[name][None, :]            # each virtual patient's own day (1,000 x 480)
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
plot_legend = ("one bar per regimen: the hours a day spent above Relay's IC80 (2,980 ng/mL), averaged over 10,000 "
               "virtual patients whose levels vary by about 30% around the regimen's average. The label at the end "
               "of each bar adds the share of patients who stay above IC80 all day. Once daily with food is above "
               "IC80 for about two thirds of the day.")   # the legend, printed under the chart
# Chart type: horizontal bars (long labels). Alternatives: dots; a histogram of hours per regimen.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
rows_y = np.arange(len(PLOT_REGIMENS))[::-1]                                       # first regimen at the top
hours_mean = exposure_table.loc[PLOT_REGIMENS, "hours above IC80, average over patients"]   # bar lengths
ax.barh(rows_y, hours_mean, height=BAR_SIZE, color=[regimen_color[name] for name in PLOT_REGIMENS])   # the bars
for y, name in zip(rows_y, PLOT_REGIMENS):                                         # label each bar
    ax.text(hours_mean[name] + 0.3, y, f"{hours_mean[name]:.0f} h; {exposure_table.loc[name, 'patients above IC80 all day (%)']:.0f}% of patients all day",   # a label written on the chart
            va="center", color=INK, fontsize=NOTE_SIZE)
ax.set_yticks(rows_y)                                                         # one row per regimen
ax.set_yticklabels(PLOT_REGIMENS)                                                  # regimen names
ax.set_xlim(0, 34)                                                            # room for the labels
ax.set_xticks(np.arange(0, 25, 4))                                            # 0 to 24 hours
ax.set_xlabel(f"Hours a day above IC80 (average over {N_VIRTUAL:,} virtual patients)")   # x-axis title
ax.set_title("Once daily with food: about two thirds of the day above IC80")  # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               "(food effect); 10,000 virtual patients (Section 2d); Relay's IC80 and IC50 lines (May 2026 update, "
               'slide 11)')   # where the data come from, printed under the chart
show_plot("2.4", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** Hours above IC80 per day: 1 on 100 mg twice daily, 16 on 400 mg once daily with food, 22 on 300 mg
# and 23 on 400 mg twice daily (as taken). 42% of once-daily patients stay above IC80 all day, against 85% on 300 mg twice
# daily. In pathway inhibition, the order is the same but the steps are smaller: 69%, 82%, 85% and 87% of the maximum.
# This is the flat curve of Plot 1.4 at work: once daily loses hours above the line, but little inhibition.
#
# **Why this matters.** Which measure drives response is not known. If the average level or the average inhibition drives
# it, once daily is close to 300 mg twice daily. If hours above IC80 drive it, once daily is further away. Section 3f tests
# what the forecast becomes under other measures.

# %% [markdown]
# ### 2e. Which twice-daily dose is 400 mg once daily most like?
#
# **Toy example.** If 100 mg twice daily gives 1,000 and 300 mg gives 3,000, levels rise in proportion to dose, and a
# level of 2,000 corresponds to 200 mg twice daily. With real data the points do not sit exactly on a line, so a
# straight line is fitted through them on log scales and read off at the once-daily level.
#
# **What Relay says** (Goldman Sachs Global Healthcare Conference, 8 June 2026; transcript bundle p. 41):

# %%
show_source("transcript_goldman_2026-06_p41_qd_equals_200bid.jpg", "Goldman Sachs, June 2026 transcript excerpt")   # screenshot of the source

# %%
# ---- Read the twice-daily dose that gives the once-daily average -------------------------------------------------------
full_dose_average = np.array([bid_day[arm].mean() for arm in ARMS])           # measured averages at full dose (ng/mL)
line_slope, line_intercept = np.polyfit(np.log(ARMS), np.log(full_dose_average), 1)   # log(level) = intercept + slope x log(dose)
equivalent_bid = np.exp((np.log(qd_fed.mean()) - line_intercept) / line_slope)   # the twice-daily dose with the same average
print(f"Levels rise with dose to the power {line_slope:.2f} (1 = proportional)")   # show the result as a sentence
print(f"400 mg once daily with food matches {equivalent_bid:.0f} mg twice daily by average level "   # show the result as a sentence
      f"(Relay: 'the same PK profile as 200 mg twice a day')")
print(f"It has {qd_fed.mean() / bid_day[300].mean():.0%} of the 300 mg twice-daily exposure and "   # show the result as a sentence
      f"{qd_fed.mean() / bid_day[100].mean():.1f} times the 100 mg twice-daily exposure")

# %% [markdown]
# **What it shows.** Levels rise in proportion to the dose: a straight line through the three arms, drawn on log scales
# (log level against log dose), has a slope of 0.99, and a slope of 1 means "twice the dose, twice the level". By average level, 400 mg once daily
# with food matches about 212 mg twice daily, close to Relay's own statement that it has "the same PK profile as 200 mg
# twice a day". It gives 77% of the exposure of 300 mg twice daily and 2.1 times that of 100 mg twice daily.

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
print("Toy: level after each daily dose:", np.round(toy_levels, 2), "-> share of the final level 2:", [f"{v / 2:.0%}" for v in toy_levels])   # show the toy's result

# ---- The build-up from the first dose, for every regimen ----------------------------------------------------------------
BUILD_DAYS = 21                                                               # days simulated
n_steps = BUILD_DAYS * STEPS_PER_DAY                                          # 3-minute steps in 21 days
slow_curve = hv_curve.copy()                                                  # the same dose shape ...
after_day_1 = t_grid > 24                                                     # ... but after 24 hours
slow_curve[after_day_1] = hv_curve[480] * (hv_curve[after_day_1] / hv_curve[480]) ** 0.5   # the fall is halved on a log scale (half-life x 2)
build_cases = {}                                                              # case -> (dose shape, doses per day, steady-state average)
for name in REGIMENS:                                                         # the five regimens of 2c, as taken
    build_cases[name] = (hv_curve, 1 if "QD" in name else 2, regimen_day[name].mean())   # (curve of one dose, doses per day, level the build-up should reach)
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
    row = {"case": name}                                                       # a new table row for this case
    for day in [1, 2, 3, 5, 7, 15]:                                           # selected days
        row[f"day {day}: average (ng/mL)"] = by_day[day - 1]                   # the average level on that day
    for day in [3, 5, 7]:                                                     # share of steady state (day 21)
        row[f"day {day}: % of steady state"] = by_day[day - 1] / by_day[-1] * 100   # ... as a share of the final steady-state average
    above = np.where(by_day > IC80)[0]                                        # days whose average is above IC80
    row["first day with average above IC80"] = int(above[0]) + 1 if len(above) else "never"   # the first day whose average is above IC80 (or never)
    rows.append(row)                                                           # add this row to the list
steady_table = pd.DataFrame(rows).set_index("case")                           # collect into a table
display(steady_table.round(0))                                                # show it
order_holds = all(daily_average["100 mg BID fed"][d] < daily_average["400 mg QD fed"][d] < daily_average["300 mg BID fed"][d]
                  for d in range(1, BUILD_DAYS))                              # once daily between the two twice-daily doses, days 2 to 21?
print(f"From day 2 to day 21, 400 mg QD fed sits between 100 mg and 300 mg BID every day: {order_holds}; on day 1 it is level with "   # show the result as a sentence
      f"300 mg BID ({daily_average['400 mg QD fed'][0]:,.0f} against {daily_average['300 mg BID fed'][0]:,.0f} ng/mL), because the whole daily dose comes at once")

# ---- Checks against the company's disclosures ---------------------------------------------------------------------------------------
measured_flatness = {arm: pk_means[arm].max() / pk_means[arm].min() for arm in ARMS}   # highest / lowest mean level on slide 11
model_flatness = steady_state_day(hv_curve, 2).max() / steady_state_day(hv_curve, 2).min()   # the same for the volunteer shape, twice daily
print("Peak / trough on twice-daily dosing: measured", {f"{a} mg": round(float(v), 2) for a, v in measured_flatness.items()},   # show the result as a sentence
      f"; volunteer shape with a 23.6-hour half-life: {model_flatness:.2f}")
volunteer_prediction = 15300 * (800 / 600) * FOOD_EFFECT / 24                 # 400 mg BID fed predicted from one 600 mg fasted dose (AUC 15,300)
print(f"Level check: one volunteer dose predicts a 400 mg BID fed average of {volunteer_prediction:,.0f} ng/mL; patients measured "   # show the check
      f"{bid_day[400].mean():,.0f} ({bid_day[400].mean() / volunteer_prediction:.1f} times higher), so the model takes levels from patients only")

# %% [markdown]
# **How to read Plots 2.5 to 2.7.** Plot 2.5 shows the level over the first three weeks from the first dose, one line per
# regimen. Plot 2.6 shows each day's average level as one dot per day. Plot 2.7 shows each day's average as a share of the
# final (steady-state) level; a line that rises faster reaches its steady pattern sooner.

# %%
# ---- PLOT 2.5: build-up to steady state from the first dose, every regimen --------------------------------------------------------
plot_legend = ('the level over the first three weeks for each regimen of 2c (twice-daily arms as taken). Within each '
               "day once daily (teal) swings more than the twice-daily arms, so its peaks reach into 300 mg BID's "
               'range; Plot 2.6 compares daily averages. The dotted line marks day 15, when Relay samples PK.'
               " Dashed: IC80; dotted: IC50.")   # the legend, printed under the chart
# Chart type: lines over time. Alternatives: one chart per regimen; daily averages only (Plot 2.6).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for name in PLOT_REGIMENS:                                                         # one line per regimen, same colours as Plot 2.3
    ax.plot(days_axis, buildup[name], color=regimen_color[name], linestyle=":" if "fasted" in name else "-",   # draw a line or dots
            linewidth=LINE_WIDTH * 0.6, label=name)
ax.axhline(IC80, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label="IC80 (2,980 ng/mL)")   # the IC80 line
ax.axhline(IC50, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE, label="IC50 (745 ng/mL)")   # the IC50 line
ax.axvline(14, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)            # day 15 starts after 14 full days
ax.text(14.2, 8300, "Day 15: Relay's\nPK sampling (C1D15)", color=INK_SOFT, fontsize=NOTE_SIZE, va="top")   # a label written on the chart
ax.set_xlim(0, BUILD_DAYS)                                                    # three weeks
ax.set_ylim(0, 9000)                                                          # ng/mL
ax.set_xticks(np.arange(0, BUILD_DAYS + 1, 2))                                # a tick every 2 days
ax.set_xlabel("Days since the first dose")                                    # x-axis title
ax.set_ylabel("Plasma level, average patient (ng/mL)")                        # y-axis title
ax.set_title("Every regimen builds up over the same first week")             # chart title
ax.legend(loc="upper left", fontsize=NOTE_SIZE, ncol=2)                       # which line is which
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               '(food effect); build-up from the half-life of Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 '
               'mg dose in healthy volunteers)')   # where the data come from, printed under the chart
show_plot("2.5", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT 2.6: daily average level, day by day, every regimen -------------------------------------------------------------------
plot_legend = ("each day's average level (one dot per day) for each regimen. From day 2 the order never changes: 100 "
               'mg BID, once daily with food, 300 mg BID, 400 mg BID as taken (once daily fasted, if drawn, sits '
               'second).'
               " Dashed: IC80; dotted: IC50.")   # the legend, printed under the chart
# Chart type: lines with markers (one point per day). Alternatives: the table above; a bar per regimen at day 15.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for name in PLOT_REGIMENS:                                                         # one line per regimen
    ax.plot(np.arange(1, BUILD_DAYS + 1), daily_average[name], color=regimen_color[name], linestyle=":" if "fasted" in name else "-",   # draw a line or dots
            marker=MARKER, markersize=MARKER_SIZE - 2, label=f"{name}: {daily_average[name][-1]:,.0f} at steady state")
ax.axhline(IC80, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label="IC80 (2,980 ng/mL)")   # the IC80 line, in the legend
ax.axhline(IC50, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE, label="IC50 (745 ng/mL)")   # the IC50 line
ax.axvline(15, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)            # day 15
ax.set_xlim(0.5, BUILD_DAYS + 0.5)                                            # days 1 to 21
ax.set_ylim(0, 8000)                                                          # ng/mL
ax.set_xticks(np.arange(1, BUILD_DAYS + 1, 2))                                # every other day
ax.set_xlabel("Day of dosing (dotted line: day 15)")                          # x-axis title
ax.set_ylabel("Daily average level (ng/mL)")                                  # y-axis title
ax.set_title("Day by day, once daily stays between 100 mg and 300 mg BID")    # chart title
ax.legend(loc="upper left", fontsize=NOTE_SIZE, ncol=2)                       # which line is which
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               '(food effect); build-up from the half-life of Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 '
               "mg dose in healthy volunteers); Relay's IC80 and IC50 lines (May 2026 update, slide 11)")   # where the data come from, printed under the chart
show_plot("2.6", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT 2.7: share of steady state reached, day by day: the half-life check -----------------------------------------------------
plot_legend = ("each day's average blood level as a share of the steady-state level (vertical axis), by day of "
               "dosing (horizontal axis). With the same half-life every regimen builds up at the same pace (solid "
               "line); the dashed line shows the build-up if the half-life were twice as long. The grey band is "
               "within 10% of steady state, and the dotted line marks day 15, when Relay sampled PK.")   # the legend, printed under the chart
# Chart type: lines with markers. Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.axhspan(90, 100, color=GREY, alpha=BAND_ALPHA, linewidth=0)                # within 10% of steady state
for name, label, dash in [("400 mg QD fed", "Any regimen, half-life 23.6 h (volunteers)", "-"),
                          ("400 mg QD fed, half-life doubled", "Half-life doubled (about 47 h)", "--")]:   # one line per half-life case
    by_day = daily_average[name]                                              # daily averages
    ax.plot(np.arange(1, BUILD_DAYS + 1), by_day / by_day[-1] * 100, color=COLOR_QD_FED, linestyle=dash,   # draw a line or dots
            marker=MARKER, markersize=MARKER_SIZE - 2, label=label)
ax.axvline(15, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)            # day 15
ax.text(15.2, 40, "Day 15:\nRelay's PK\nsampling", color=INK_SOFT, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xlim(0.5, BUILD_DAYS + 0.5)                                            # days 1 to 21
ax.set_ylim(0, 105)                                                           # shares
ax.set_xticks(np.arange(1, BUILD_DAYS + 1, 2))                                # every other day
ax.set_xlabel("Day of dosing")                                                # x-axis title
ax.set_ylabel("Daily average, % of steady state")                             # y-axis title
qd_main = steady_table.loc["400 mg QD fed"]                                   # the main once-daily case
ax.set_title(f"Steady state within about a week ({qd_main['day 5: % of steady state']:.0f}% by day 5), well before day 15")   # chart title
ax.legend(loc="lower right")                                                  # which line is which
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               '(food effect); build-up from the half-life of Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 '
               'mg dose in healthy volunteers)')   # where the data come from, printed under the chart
show_plot("2.7", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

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
# ### 2g. AUC: the same exposure, in the units management uses
#
# **Why this part.** Relay's management describes exposure as AUC, not as an average level. Restating every regimen in
# AUC makes this report's numbers directly comparable with what management says, and it avoids one common trap (toy
# example 3 below). It changes no ranking: AUC over a day is 24 times the daily average.
#
# Management says zovegalisib's efficacy is driven by **AUC**, the area under the blood-level curve: the total amount of
# drug the body sees over a day, rather than its highest or lowest point. The transcripts in hand make the same point in
# other words: because the curve is flat and the half-life long, 400 mg once daily has "exactly the same PK profile" as
# 200 mg twice daily (Goldman Sachs conference, June 2026, transcripts p. 41). The same daily dose gives the same daily
# AUC. This section restates every regimen in AUC; Sections 3e to 3g then use AUC to drive response.
#
# **Toy example 1: a flat level.** A level held at 3,000 ng/mL for 24 hours fills a rectangle 24 hours wide and 3,000
# ng/mL high. Its area, the AUC, is 3,000 x 24 = 72,000 ng.h/mL (nanogram-hours per millilitre).
#
# **Toy example 2: a level that moves.** Real levels rise after a dose and fall back. Slice the day into strips at the
# sampling times. Each strip is close to a trapezoid, whose area is its width times the average of its two edges (the
# **trapezoid rule**). Add the strips and you have the AUC. Spread that area evenly over 24 hours and you get the
# **daily average**: average = AUC / 24. So AUC over a day and the daily average carry the same information in different
# units, and every result so far, which used the daily average, can be read in AUC by multiplying by 24.
#
# **Toy example 3: the trap of "AUC per dose".** PK reports often give AUC over one *dosing interval* (written AUC with
# a tau): 12 hours for twice daily, 24 hours for once daily. Suppose 200 mg twice daily gives 43,000 ng.h/mL over each
# 12 hours, and 400 mg once daily 86,000 over its 24 hours. Per dose, once daily looks twice as big; per day, the two are
# equal (86,000 each). Regimens are therefore compared on AUC over 24 hours at steady state, never on AUC per dose.
#
# **A rule from linear PK.** The total AUC of one single dose (to infinity) equals the AUC over one dosing interval at
# steady state: everything a dose contributes over its whole life is collected, a dose at a time, in each interval. It
# turns the volunteers' single-dose AUC into a steady-state prediction, which the code compares with the patients.

# %%
# ---- Toy 1: a flat level ------------------------------------------------------------------------------------------------------
print(f"Toy 1: 3,000 ng/mL for 24 hours -> AUC = 3,000 x 24 = {3000 * 24:,} ng.h/mL")

# ---- Toy 2: a level that moves, added up strip by strip -----------------------------------------------------------------------
toy_auc_hours = np.array([0, 4, 8, 16, 24])                                   # sampling times (hours)
toy_auc_level = np.array([2600, 4000, 3500, 3000, 2600])                      # levels at those times (ng/mL)
strip_width = np.diff(toy_auc_hours)                                          # width of each strip: 4, 4, 8, 8 hours
strip_height = (toy_auc_level[:-1] + toy_auc_level[1:]) / 2                   # average of each strip's two edges (ng/mL)
toy_auc = np.sum(strip_width * strip_height)                                  # add up the strips' areas
toy_auc_average = toy_auc / 24                                                # the same area spread evenly over the day
print(f"Toy 2: strips {[int(w) for w in strip_width]} hours wide, {[f'{h:,.0f}' for h in strip_height]} ng/mL high on average "   # show the toy's result
      f"-> AUC = {toy_auc:,.0f} ng.h/mL; daily average = AUC / 24 = {toy_auc_average:,.0f} ng/mL")

# ---- Toy 3: AUC per dose against AUC per day ------------------------------------------------------------------------------------
print("Toy 3: 200 mg BID: 43,000 per 12-hour dose x 2 doses = 86,000 a day; 400 mg QD: 86,000 per 24-hour dose x 1 = 86,000 a day")

# %%
# ---- PLOT 2.8 (toy): AUC is the area under the curve; the daily average is that area spread evenly ----------------------------
plot_legend = ("toy example with made-up numbers: a blood level over one day, drawn as straight lines between "
               "samples. The shaded strips under the curve add up to the AUC, the area under the curve. The dashed "
               "line is the flat level that would give the same area: AUC divided by 24 hours is the daily average "
               "level.")   # the legend, printed under the chart
# Chart type: a line with shaded trapezoids. Alternatives: shade the whole area in one colour; show only the dashed line.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for k in range(len(strip_width)):                                             # one shaded trapezoid per strip
    ax.fill_between(toy_auc_hours[k:k + 2], 0, toy_auc_level[k:k + 2], color=PLUM,
                    alpha=BAND_ALPHA * (1.5 if k % 2 == 0 else 0.8), linewidth=0)   # alternate shades so the strips show
    ax.text(toy_auc_hours[k:k + 2].mean(), 800, f"{strip_width[k] * strip_height[k]:,.0f}", ha="center",
            color=INK, fontsize=NOTE_SIZE)                                    # each strip's area
ax.plot(toy_auc_hours, toy_auc_level, MARKER + "-", color=PLUM, label="Toy level (straight lines between samples)")   # draw a line or dots
ax.axhline(toy_auc_average, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE,
           label=f"Daily average {toy_auc_average:,.0f} = AUC {toy_auc:,.0f} / 24")   # the flat level with the same area
ax.set_xlim(0, 24)                                                            # one day
ax.set_ylim(0, 5200)                                                          # room for the legend
ax.set_xticks(toy_auc_hours)                                                  # the sampling times
ax.set_xlabel("Hours after the dose")                                         # x-axis title
ax.set_ylabel("Plasma level (ng/mL)")                                         # y-axis title
ax.set_title(f"AUC = the shaded area ({toy_auc:,.0f} ng.h/mL); average = AUC / 24")   # chart title
ax.legend(loc="upper right", fontsize=NOTE_SIZE)                              # which line is which
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("2.8", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **The real regimens.** The steady-state days of 2c are sampled every 3 minutes. Each 3-minute strip has area
# level x 3 minutes, and because a steady-state day repeats itself (hour 24 equals hour 0), adding the strips is the
# trapezoid rule of toy example 2 with very thin strips. The table adds, for each regimen: AUC over 24 hours (the measure
# to compare), AUC per dose, the peak and trough, and how many "IC80 days" the AUC is worth, an IC80 day being the AUC of a
# level held exactly at IC80 for 24 hours (2,980 x 24 = 71,520 ng.h/mL). For the 10,000 virtual patients of 2d it gives the
# range of daily AUC and the share whose AUC is at least one IC80 day. 400 mg BID at full dose is added for the trap of
# toy example 3.

# %%
# ---- AUC of every regimen at steady state ------------------------------------------------------------------------------------
auc_days = dict(regimen_day)                                                  # the five regimens of 2c (twice daily as taken) ...
auc_days["400 mg BID fed, full dose"] = bid_day[400]                          # ... plus 400 mg BID as prescribed, for the trap
IC80_DAY = IC80 * 24                                                          # AUC of a level held at IC80 all day (ng.h/mL)
auc_rows = []                                                                 # one row per regimen
for name, level in auc_days.items():                                          # each regimen's steady-state day
    interval = 24 if "QD" in name else 12                                     # hours between doses
    steps_per_dose = STEPS_PER_DAY if "QD" in name else HALF_DAY              # 3-minute steps in one dosing interval
    auc_24 = level.sum() * DT                                                 # area over 24 hours: strips of DT hours
    auc_dose = level[:steps_per_dose].sum() * DT                              # area over one dosing interval
    patients_auc = patient_scale * auc_24                                     # the 10,000 virtual patients' daily AUCs
    auc_rows.append({"regimen": name,                                          # add this row to the list
                     "AUC over 24 h (ng.h/mL)": auc_24,
                     "AUC per dose (ng.h/mL)": auc_dose,
                     "hours per dose": interval,
                     "daily average (ng/mL) = AUC / 24": auc_24 / 24,
                     "peak (ng/mL)": level.max(),
                     "trough (ng/mL)": level.min(),
                     "peak / trough": level.max() / level.min(),
                     "AUC in IC80 days": auc_24 / IC80_DAY,
                     "patients: 10th percentile AUC": np.percentile(patients_auc, 10),
                     "patients: 90th percentile AUC": np.percentile(patients_auc, 90),
                     "patients with AUC of at least one IC80 day (%)": np.mean(patients_auc >= IC80_DAY) * 100})
auc_table = pd.DataFrame(auc_rows).set_index("regimen")                       # collect into a table
display(auc_table.round(2))                                                   # show it
qd_auc = auc_table.loc["400 mg QD fed", "AUC over 24 h (ng.h/mL)"]            # the main once-daily case, used below

# ---- Checks against earlier sections ------------------------------------------------------------------------------------------
assert np.allclose(auc_table["AUC over 24 h (ng.h/mL)"].loc[REGIMENS], exposure_table["average level (ng/mL)"] * 24)   # AUC = 24 x average
print(f"Per dose: once daily with food {qd_auc:,.0f} against 400 mg BID at full dose "   # show the result as a sentence
      f"{auc_table.loc['400 mg BID fed, full dose', 'AUC per dose (ng.h/mL)']:,.0f} (equal by construction, Step 4 of 0d); "
      f"per day: {qd_auc:,.0f} against {auc_table.loc['400 mg BID fed, full dose', 'AUC over 24 h (ng.h/mL)']:,.0f}, half")

# ---- The linear-PK rule: one volunteer dose predicts the steady-state AUC ----------------------------------------------------------
volunteer_auc_qd = 15300 * (400 / 600) * FOOD_EFFECT                          # 600 mg fasted, AUC to infinity 15,300 (Shen, Table 3), to 400 mg fed
print(f"One volunteer dose predicts a daily AUC of {volunteer_auc_qd:,.0f} ng.h/mL on 400 mg QD with food; the patients' curves give "
      f"{qd_auc:,.0f}, {qd_auc / volunteer_auc_qd:.1f} times more: the volunteer-to-patient gap of 2f, now in AUC")   # show the result as a sentence

# %%
# ---- PLOT 2.9: daily AUC by regimen, with the spread across virtual patients ------------------------------------------------------
plot_legend = ("each regimen's AUC over 24 hours at steady state (dot = average patient) and the range from the 10th "
               'to the 90th of 10,000 virtual patients (line). Dashed: one IC80 day (a level held at IC80 for 24 '
               'hours).'
               " Dotted: one IC50 day (745 ng/mL held for 24 hours, 17,880).")   # the legend, printed under the chart
# Chart type: a dot-and-range plot (long labels, so horizontal). Alternatives: bars with error bars; box plots.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
rows_y = np.arange(len(PLOT_REGIMENS))[::-1]                                       # first regimen at the top
for y, name in zip(rows_y, PLOT_REGIMENS):                                         # one row per regimen
    row = auc_table.loc[name]                                                 # its numbers
    ax.hlines(y, row["patients: 10th percentile AUC"] / 1000, row["patients: 90th percentile AUC"] / 1000,
              color=regimen_color[name], linewidth=LINE_WIDTH * 2, alpha=0.5)  # 10th to 90th patient
    ax.plot(row["AUC over 24 h (ng.h/mL)"] / 1000, y, MARKER, color=regimen_color[name], markersize=MARKER_SIZE + 3)   # average patient
    ax.text(row["AUC over 24 h (ng.h/mL)"] / 1000, y + 0.12, f"{row['AUC over 24 h (ng.h/mL)']:,.0f}",
            ha="center", va="bottom", color=INK, fontsize=NOTE_SIZE)          # the value, above its dot (clear of the IC80 line)
ax.axvline(IC80_DAY / 1000, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE,
           label=f"One IC80 day ({IC80_DAY:,.0f})")                           # the reference, named in the legend
ax.axvline(IC50 * 24 / 1000, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE,
           label=f"One IC50 day ({IC50 * 24:,.0f})")                          # a level held at IC50 all day
ax.set_yticks(rows_y)                                                         # one row per regimen
ax.set_yticklabels(PLOT_REGIMENS)                                                  # regimen names
ax.set_xlim(0, 230)                                                           # room for the labels
ax.set_ylim(-0.5, len(PLOT_REGIMENS) - 0.35)                                  # room above the top row for its label
ax.set_xlabel("AUC over 24 hours at steady state (thousand ng.h/mL)")         # x-axis title
ax.set_title("Daily AUC: once daily with food sits between 100 and 300 mg BID")   # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="upper right", fontsize=NOTE_SIZE)                              # the reference line
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               "(food effect); 10,000 virtual patients (Section 2d); Relay's IC80 and IC50 lines (May 2026 update, "
               'slide 11)')   # where the data come from, printed under the chart
show_plot("2.9", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT 2.10: the trap: AUC per dose against AUC per day ---------------------------------------------------------------------------
plot_legend = ("for four regimens, two bars each: the AUC of one dose (light; 12 hours for twice daily, 24 hours for "
               "once daily) and the AUC of one day (dark; 24 hours). Per dose, once daily matches 400 mg twice daily "
               "at full dose; per day it gives half, because it is one dose a day instead of two. Only the per-day "
               "bars compare regimens fairly.")   # the legend, printed under the chart
# Chart type: grouped bars. Alternatives: a table (above); a dot plot with two markers per regimen.
trap_names = ["100 mg BID fed", "400 mg QD fed", "300 mg BID fed", "400 mg BID fed, full dose"]   # regimens shown
x = np.arange(len(trap_names))                                                # one slot per regimen
half_bar = BAR_SIZE / 2                                                       # two bars share each slot
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
per_dose = auc_table.loc[trap_names, "AUC per dose (ng.h/mL)"] / 1000         # thousand ng.h/mL
per_day = auc_table.loc[trap_names, "AUC over 24 h (ng.h/mL)"] / 1000          # each case's AUC per day, in thousands
ax.bar(x - half_bar / 2, per_dose, width=half_bar, color=GREY, alpha=0.5, label="AUC per dose (12 h BID, 24 h QD)")   # bars
ax.bar(x + half_bar / 2, per_day, width=half_bar, color=PLUM, label="AUC per day (24 h): compare these")   # bars
for k in range(len(trap_names)):                                              # print the values on the bars
    ax.text(x[k] - half_bar / 2, per_dose.iloc[k] + 2, f"{per_dose.iloc[k]:.0f}", ha="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
    ax.text(x[k] + half_bar / 2, per_day.iloc[k] + 2, f"{per_day.iloc[k]:.0f}", ha="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xticks(x)                                                              # one tick per regimen
ax.set_xticklabels([name.replace(" fed", "\nfed") for name in trap_names])    # names on two lines
ax.set_ylim(0, 200)                                                           # room for the legend
ax.set_ylabel("AUC (thousand ng.h/mL)")                                       # y-axis title
ax.set_title("Per dose, once daily matches 400 mg BID; per day it gives half")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper left", fontsize=NOTE_SIZE)                               # which bar is which
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               '(food effect)')   # where the data come from, printed under the chart
show_plot("2.10", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- How much do patients on different regimens overlap? -------------------------------------------------------------------------------
auc_300_average = auc_table.loc["300 mg BID fed", "AUC over 24 h (ng.h/mL)"]  # the average 300 mg BID patient
auc_100_average = auc_table.loc["100 mg BID fed", "AUC over 24 h (ng.h/mL)"]  # the average 100 mg BID patient
qd_patients_auc = patient_scale * qd_auc                                      # the 10,000 virtual once-daily patients
qd_above_300 = np.mean(qd_patients_auc > auc_300_average)                     # share with more daily drug than the average 300 mg patient
qd_below_100 = np.mean(qd_patients_auc < auc_100_average)                     # share with less than the average 100 mg patient
print(f"Once daily with food: {qd_above_300:.0%} of patients get more drug a day than the average 300 mg BID patient; "   # show the result as a sentence
      f"{qd_below_100:.0%} get less than the average 100 mg BID patient")

# %%
# ---- PLOT 2.11: the 10,000 virtual patients' daily AUC on three regimens ---------------------------------------------------------------------
plot_legend = ("how the daily AUCs of 10,000 virtual patients spread on 100 mg twice daily, 400 mg once daily with "
               "food and 300 mg twice daily (one histogram per regimen; patients vary by about 30%). The dashed line "
               "is one IC80 day, a level held at IC80 for 24 hours. The spreads overlap: some once-daily patients "
               "get more drug than many 300 mg patients.")   # the legend, printed under the chart
# Chart type: overlaid step histograms. Alternatives: box plots; one strip of dots per regimen.
bins_auc = np.linspace(0, 220, 45)                                            # 5,000-wide bins (thousand ng.h/mL)
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for name in ["100 mg BID fed", "400 mg QD fed", "300 mg BID fed"]:            # one outline per regimen
    ax.hist(patient_scale * auc_table.loc[name, "AUC over 24 h (ng.h/mL)"] / 1000, bins=bins_auc, histtype="step",   # a histogram: how many values fall in each bin
            linewidth=LINE_WIDTH, color=regimen_color[name], label=name)
ax.axvline(IC80_DAY / 1000, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label="One IC80 day")   # the reference
ax.set_xlim(0, 220)                                                           # AUCs
ax.set_xlabel("Daily AUC of each virtual patient (thousand ng.h/mL)")         # x-axis title
ax.set_ylabel(f"Virtual patients (of {N_VIRTUAL:,})")                          # y-axis title
ax.set_title(f"Overlap: {qd_above_300:.0%} of once-daily patients exceed the 300 mg BID average")   # chart title
ax.legend(loc="upper right", fontsize=NOTE_SIZE)                              # which outline is which
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               '(food effect); 10,000 virtual patients (Section 2d)')   # where the data come from, printed under the chart
show_plot("2.11", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Day by day, in AUC.** Plot 2.6 showed each day's average level as the drug builds up. The same days in AUC units:
# each day's AUC is the area under that day's curve, from one morning dose to the next (the strips of toy example 2,
# added up over 24 hours). An "AUC per hour" would be that area divided by 24, which is simply the daily average of
# Plot 2.6, so the AUC version is shown per day, the unit management uses. The dashed line is one IC80 day (71,520
# ng.h/mL): a day spent, on average, at the IC80 level.

# %%
# ---- Each day's AUC during the build-up (days 1 to 21) -------------------------------------------------------------------------------
daily_auc_by_day = {}                                                         # regimen -> AUC of each day (ng.h/mL)
for name in REGIMENS:                                                         # the five regimens, as taken
    one_row_per_day = buildup[name].reshape(BUILD_DAYS, STEPS_PER_DAY)        # the 21 days, 480 three-minute steps each
    daily_auc_by_day[name] = one_row_per_day.sum(axis=1) * DT                 # area under each day's curve (strips of DT hours)
    assert np.allclose(daily_auc_by_day[name], daily_average[name] * 24)      # the same as 24 x the daily average of Plot 2.6
auc_days_table = pd.DataFrame({name: daily_auc_by_day[name][[0, 1, 2, 4, 6, 14]] for name in REGIMENS},
                              index=["day 1", "day 2", "day 3", "day 5", "day 7", "day 15"]).T   # a few days, one row per regimen
auc_days_table["first day with AUC of at least one IC80 day"] = [
    int(np.argmax(daily_auc_by_day[name] >= IC80_DAY)) + 1 if np.any(daily_auc_by_day[name] >= IC80_DAY) else "never"
    for name in REGIMENS]                                                     # the first day that reaches the dashed line
display(auc_days_table.round(0))                                              # show it

# %%
# ---- PLOT 2.12: each day's AUC, day by day, every regimen ------------------------------------------------------------------------------
plot_legend = ('the AUC of each day (one dot per day) while the drug builds up, for each regimen as taken. The same '
               'shape as Plot 2.6 (AUC over a day = 24 x the daily average): from day 2 the order never changes, and '
               'once daily with food sits between 100 mg and 300 mg BID. Dashed: one IC80 day.')   # the legend, printed under the chart
# Chart type: lines with markers (one point per day). Alternatives: the table above; bars of the day-15 AUC.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for name in PLOT_REGIMENS:                                                         # one line per regimen
    ax.plot(np.arange(1, BUILD_DAYS + 1), daily_auc_by_day[name] / 1000, color=regimen_color[name],   # draw a line or dots
            linestyle=":" if "fasted" in name else "-", marker=MARKER, markersize=MARKER_SIZE - 2,
            label=f"{name}: {auc_table.loc[name, 'AUC over 24 h (ng.h/mL)']:,.0f} at steady state")
ax.axhline(IC80_DAY / 1000, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE,
           label=f"One IC80 day ({IC80_DAY:,.0f})")                           # the reference, in the legend
ax.axvline(15, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)            # day 15, when Relay sampled PK
ax.set_xlim(0.5, BUILD_DAYS + 0.5)                                            # days 1 to 21
ax.set_ylim(0, 195)                                                           # thousand ng.h/mL, with room for the legend
ax.set_xticks(np.arange(1, BUILD_DAYS + 1, 2))                                # every other day
ax.set_xlabel("Day of dosing (dotted line: day 15)")                          # x-axis title
ax.set_ylabel("AUC of that day (thousand ng.h/mL)")                           # y-axis title
ax.set_title("Day by day in AUC, once daily stays between 100 mg and 300 mg BID")   # chart title
ax.legend(loc="upper left", fontsize=NOTE_SIZE, ncol=2)                       # which line is which
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               '(food effect); build-up from the half-life of Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 '
               'mg dose in healthy volunteers)')   # where the data come from, printed under the chart
show_plot("2.12", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Total drug by the week-12 scan.** If response follows AUC, what counts by the first scan is the drug received over
# the 84 days before it. That total includes the first few days, when levels are still building up (Section 2f). The
# code adds up each day's AUC from the first dose: the 21 simulated days of 2f, then steady-state days to day 84, and
# says how many days of steady-state dosing the build-up costs.

# %%
# ---- Cumulative AUC from the first dose to day 84 ---------------------------------------------------------------------------------------
WEEK_12_DAY = 84                                                              # the first scan, in days from the first dose
cumulative_auc = {}                                                           # regimen -> total AUC after each day (ng.h/mL)
buildup_cost_days = {}                                                        # regimen -> days of steady-state dosing lost to the build-up
for name in REGIMENS:                                                         # the five regimens, as taken
    steady_daily = auc_table.loc[name, "AUC over 24 h (ng.h/mL)"]             # one steady-state day's AUC
    daily_auc = np.full(WEEK_12_DAY, steady_daily)                            # every day at steady state ...
    daily_auc[:BUILD_DAYS] = daily_average[name] * 24                         # ... except the first 21, taken from the build-up of 2f
    cumulative_auc[name] = np.cumsum(daily_auc)                               # running total
    buildup_cost_days[name] = (WEEK_12_DAY * steady_daily - cumulative_auc[name][-1]) / steady_daily   # days of full-strength dosing lost while the level builds up
for name in REGIMENS:                                                         # print the totals
    print(f"{name}: {cumulative_auc[name][-1] / 1e6:.2f} million ng.h/mL by day 84; build-up costs {buildup_cost_days[name]:.1f} days")   # show the result as a sentence

# %%
# ---- PLOT 2.13: total AUC from the first dose to the week-12 scan --------------------------------------------------------------------------
plot_legend = ("the running total of AUC from the first dose (horizontal axis: days, with the week-12 scan at day "
               "84) for each regimen as taken. The lines keep their order from the first day, and the lower levels "
               "of the first days, while the drug builds up, cost little of the total by day 84.")   # the legend, printed under the chart
# Chart type: lines. Alternatives: bars of the day-84 totals only.
days_84 = np.arange(1, WEEK_12_DAY + 1)                                       # days 1 to 84
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for name in PLOT_REGIMENS:                                                         # one line per regimen
    ax.plot(days_84, cumulative_auc[name] / 1e6, color=regimen_color[name], linestyle=":" if "fasted" in name else "-",   # draw a line or dots
            label=f"{name}: {cumulative_auc[name][-1] / 1e6:.1f}")
ax.set_xlim(0, WEEK_12_DAY + 1)                                               # up to the scan
ax.set_ylim(0, 12)                                                            # room for the legend
ax.set_xticks(np.arange(0, WEEK_12_DAY + 1, 14))                              # every two weeks
ax.set_xlabel("Days from the first dose (week-12 scan at day 84)")            # x-axis title
ax.set_ylabel("Total AUC since the first dose (million ng.h/mL)")             # y-axis title
ax.set_title(f"By the week-12 scan the build-up costs about {buildup_cost_days['400 mg QD fed']:.1f} days of drug")   # chart title
ax.legend(loc="upper left", fontsize=NOTE_SIZE)                               # which line is which
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               '(food effect); build-up from the half-life of Shen et al., ACCP 2026, poster 704, Figure 4 (one 600 '
               'mg dose in healthy volunteers)')   # where the data come from, printed under the chart
show_plot("2.13", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading it.**
#
# * **Nothing new in the ranking, by design.** AUC over 24 hours is 24 x the daily average, so once daily with food
#   (86,175 ng.h/mL) sits where it did before: about two thirds of the way from 100 mg BID (41,710) to 300 mg BID
#   (110,791), and at 1.2 IC80 days. Fasted (57,450) it falls short of one IC80 day.
# * **Compare per day, not per dose.** Per dose, 400 mg once daily equals 400 mg twice daily at full dose (86,175 each);
#   per day it is half. A slide or model that compares AUC per dose overstates once daily twofold.
# * **Patients overlap.** With a 30% spread between patients, about one once-daily patient in six gets more drug a day
#   than the average 300 mg BID patient, and almost none fall below the average 100 mg BID patient.
# * **Day by day (Plot 2.12), the order holds from day 2.** Once daily with food reaches one IC80 day of AUC on day 3,
#   like 300 mg BID; 400 mg BID as taken on day 2; 100 mg BID and once daily fasted never. On day 1 alone once daily
#   (33,400) edges past 300 mg BID (32,600), because its whole daily dose is taken at once.
# * **The first days barely matter for week 12.** The build-up costs 1.3 to 1.5 days of steady-state dosing on every
#   regimen (under 2% of the 84 days), so the steady-state AUC is a fair summary of the drug received by the scan.
# * **The volunteer gap, in AUC.** One volunteer dose predicts a daily AUC of about 15,300 on 400 mg once daily with
#   food; patients' curves give 5.6 times more. As in 2f, levels come from patients, timing from volunteers.
# %% [markdown]
# ### 2h. How many once-daily patients get 300 mg BID-like exposure, or 100 mg BID-like exposure?
#
# Patients differ by about 30% in how much drug they absorb and clear (2d). So a regimen is not one exposure but a
# spread of exposures, and the spreads of two neighbouring regimens overlap: some patients on the lower one get as much
# drug as some on the higher one. Here once daily with food is set against both of its neighbours, 300 mg and 100 mg
# twice daily, and exposure is the daily AUC as taken (2g). The IC80 line of Section 2c is drawn in the same units: a
# patient held at 2,980 ng/mL all day has a daily AUC of 71,520 ng.h/mL.
#
# **Toy example: what "overlap" means.** On regimen A most patients' exposure runs from 60 to 120; on regimen B from 80
# to 160 (those are each regimen's **usual range**, the middle 80% of its patients, from the 10th to the 90th
# percentile). A patient on A at 100 is inside B's usual range: "B-like". A patient on B at 90 is inside A's usual range:
# "A-like". Counting such patients on each side, and comparing each patient with the *average* patient of the other
# regimen, says how far the two regimens blur into each other. A single summary is the **overlap coefficient**: draw the
# two spreads as curves of equal area and measure the area they share (0% = no patient in common, 100% = identical).
#
# The count uses the 10,000 virtual patients of each regimen (setting `N_VIRTUAL`), then scales the shares to the trial:
# the 11 patients randomised to 300 mg BID, and 10 once-daily patients (a broker's expectation for ASH; Section 3h
# models the number).

# %%
# ---- Toy example in code ----------------------------------------------------------------------------------------------------------
toy_a = np.array([60, 70, 80, 90, 100, 110, 120])                             # seven patients on regimen A
toy_b = np.array([80, 95, 110, 120, 135, 150, 160])                           # seven patients on regimen B
print(f"Toy: A patients inside B's range (80 to 160): {np.sum(toy_a >= 80)} of 7; "
      f"B patients inside A's range (60 to 120): {np.sum(toy_b <= 120)} of 7")   # show the toy's result

# ---- The two regimens' 10,000 virtual patients each ----------------------------------------------------------------------------------
qd_virtual = patient_scale * auc_table.loc["400 mg QD fed", "AUC over 24 h (ng.h/mL)"]    # daily AUC of each once-daily patient
bid300_virtual = patient_scale * auc_table.loc["300 mg BID fed", "AUC over 24 h (ng.h/mL)"]   # and of each 300 mg BID patient
bid100_virtual = patient_scale * auc_table.loc["100 mg BID fed", "AUC over 24 h (ng.h/mL)"]   # and of each 100 mg BID patient
bid100_low, bid100_high = np.percentile(bid100_virtual, [10, 90])             # 100 mg BID's usual range
IC80_DAILY_AUC = IC80 * 24                                                    # daily AUC of a patient held at IC80 all day (ng.h/mL)
qd_low, qd_high = np.percentile(qd_virtual, [10, 90])                         # once daily's usual range
bid300_low, bid300_high = np.percentile(bid300_virtual, [10, 90])             # 300 mg BID's usual range

# ---- Overlap coefficient: the area the two spreads share ------------------------------------------------------------------------------
overlap_bins = np.linspace(0, 300000, 61)                                     # 5,000-wide bins of daily AUC
qd_density, _ = np.histogram(qd_virtual, bins=overlap_bins, density=True)     # once daily's spread, area 1
bid300_density, _ = np.histogram(bid300_virtual, bins=overlap_bins, density=True)   # 300 mg BID's spread, area 1
overlap_coefficient = np.sum(np.minimum(qd_density, bid300_density) * np.diff(overlap_bins))   # the shared area
bid100_density, _ = np.histogram(bid100_virtual, bins=overlap_bins, density=True)   # 100 mg BID's spread, area 1
overlap_100 = np.sum(np.minimum(qd_density, bid100_density) * np.diff(overlap_bins))   # area once daily shares with 100 mg BID
overlap_100_300 = np.sum(np.minimum(bid100_density, bid300_density) * np.diff(overlap_bins))   # and 100 mg with 300 mg BID
above_ic80 = {name: np.mean(v > IC80_DAILY_AUC) for name, v in
              [("100 mg BID", bid100_virtual), ("400 mg QD fed", qd_virtual), ("300 mg BID", bid300_virtual)]}   # share above the IC80 line
# (for two log-normal spreads of equal width there is a formula, 2 x norm.cdf(-|log ratio of medians| / (2 x sigma)); a check)
overlap_formula = 2 * norm.cdf(-abs(np.log(bid300_virtual.mean() / qd_virtual.mean())) / (2 * sigma_log))

# ---- The table ---------------------------------------------------------------------------------------------------------------------
overlap_rows = [
    ["Once-daily patients inside 300 mg BID's usual range (AUC at least its 10th percentile)", np.mean(qd_virtual >= bid300_low), 10],
    ["Once-daily patients above the average 300 mg BID patient", np.mean(qd_virtual > bid300_virtual.mean()), 10],
    ["300 mg BID patients inside once daily's usual range (AUC at most its 90th percentile)", np.mean(bid300_virtual <= qd_high), 11],
    ["300 mg BID patients below the average once-daily patient", np.mean(bid300_virtual < qd_virtual.mean()), 11],
]
overlap_table = pd.DataFrame(overlap_rows, columns=["measure", "share", "trial patients"])   # one row per measure
overlap_table[f"of {N_VIRTUAL:,} virtual patients"] = (overlap_table["share"] * N_VIRTUAL).round().astype(int)   # the same shares as counts of virtual patients
overlap_table["expected in the trial"] = overlap_table["share"] * overlap_table["trial patients"]   # 10 QD or 11 x 300 mg BID
overlap_table["share (%)"] = overlap_table["share"] * 100                      # shares as percentages
display(overlap_table.set_index("measure")[["share (%)", f"of {N_VIRTUAL:,} virtual patients", "trial patients", "expected in the trial"]].round(1))   # show the table
print(f"Usual ranges (10th to 90th percentile): once daily {qd_low:,.0f} to {qd_high:,.0f}; 300 mg BID {bid300_low:,.0f} to {bid300_high:,.0f} ng.h/mL")   # show the result as a sentence
print(f"Overlap coefficient: {overlap_coefficient:.0%} of the two spreads is shared (formula check: {overlap_formula:.0%})")   # show the check

# ---- The same with 100 mg BID ---------------------------------------------------------------------------------------------------------
overlap_100_rows = [
    ["Once-daily patients inside 100 mg BID's usual range (AUC at most its 90th percentile)", np.mean(qd_virtual <= bid100_high), 10],
    ["Once-daily patients below the average 100 mg BID patient", np.mean(qd_virtual < bid100_virtual.mean()), 10],
    ["100 mg BID patients inside once daily's usual range (AUC at least its 10th percentile)", np.mean(bid100_virtual >= qd_low), 11],
    ["100 mg BID patients above the average once-daily patient", np.mean(bid100_virtual > qd_virtual.mean()), 11],
]
overlap_100_table = pd.DataFrame(overlap_100_rows, columns=["measure", "share", "trial patients"])   # one row per measure
overlap_100_table["expected in the trial"] = overlap_100_table["share"] * overlap_100_table["trial patients"]   # expected number of such patients in the trial's arm
overlap_100_table["share (%)"] = overlap_100_table["share"] * 100              # shares as percentages
display(overlap_100_table.set_index("measure")[["share (%)", "trial patients", "expected in the trial"]].round(1))   # show the table
print(f"Usual range of 100 mg BID: {bid100_low:,.0f} to {bid100_high:,.0f} ng.h/mL")   # show the result as a sentence
print(f"Area once daily shares with 100 mg BID: {overlap_100:.0%}; with 300 mg BID: {overlap_coefficient:.0%}; "   # show the result as a sentence
      f"100 mg with 300 mg BID: {overlap_100_300:.0%}")
print(f"Daily AUC at IC80 all day: {IC80_DAILY_AUC:,.0f} ng.h/mL; share of patients above it: " +   # show the result as a sentence
      ", ".join(f"{name} {share:.0%}" for name, share in above_ic80.items()))

# %%
# ---- PLOT 2.14: three spreads of daily AUC, the areas once daily shares with each, and the IC80 line ----------------------------------
plot_legend = ('how the daily AUC of 10,000 virtual patients spreads on 100 mg BID, 400 mg QD with food and 300 mg '
               'BID (curves of equal area); the area once daily shares with each twice-daily dose (shaded); and the '
               "daily AUC of a patient held at IC80 all day (dashed). Each label gives the share of that regimen's "
               'patients above the IC80 line.'
               " Dotted: the daily AUC of a patient held at IC50 all day (17,880).")   # the legend, printed under the chart
# Chart type: three outlines with shared areas shaded. Alternatives: three box plots; Plot 2.11 (counts).
bin_middles = (overlap_bins[:-1] + overlap_bins[1:]) / 2 / 1000               # bin centres, thousand ng.h/mL
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.fill_between(bin_middles, 0, np.minimum(qd_density, bid100_density) * 1000, color=COLOR_ARM[100], alpha=BAND_ALPHA * 2,
                linewidth=0, step="mid", label=f"Shared with 100 mg BID: {overlap_100:.0%}")   # overlap with 100 mg
ax.fill_between(bin_middles, 0, np.minimum(qd_density, bid300_density) * 1000, color=COLOR_ARM[300], alpha=BAND_ALPHA * 2,
                linewidth=0, step="mid", label=f"Shared with 300 mg BID: {overlap_coefficient:.0%}")   # overlap with 300 mg
for density, color, name, key in [(bid100_density, COLOR_ARM[100], "100 mg BID fed", "100 mg BID"),
                                  (qd_density, COLOR_QD_FED, "400 mg QD fed", "400 mg QD fed"),
                                  (bid300_density, COLOR_ARM[300], "300 mg BID fed", "300 mg BID")]:   # one curve per regimen
    ax.plot(bin_middles, density * 1000, color=color, drawstyle="steps-mid",
            linewidth=LINE_WIDTH * (1.5 if key == "400 mg QD fed" else 1),
            label=f"{name}: {above_ic80[key]:.0%} above the IC80 line")       # one outline per regimen
ax.axvline(IC80_DAILY_AUC / 1000, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # IC80 all day, as daily AUC
ax.axvline(IC50 * 24 / 1000, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)   # IC50 all day, as daily AUC
ax.text(IC50 * 24 / 1000 - 2, ax.get_ylim()[1] * 0.97, f"IC50 all day\n({IC50 * 24:,.0f})", color=INK_SOFT,
        fontsize=NOTE_SIZE, ha="right", va="top")                             # label it at its top, left of the line
ax.text(IC80_DAILY_AUC / 1000 + 2, ax.get_ylim()[1] * 0.97, f"IC80 all day\n({IC80_DAILY_AUC:,.0f})", color=INK_SOFT,
        fontsize=NOTE_SIZE, ha="left", va="top")                              # label the line at its top
ax.set_xlim(0, 240)                                                           # daily AUCs
ax.set_yticks([])                                                             # the height only shows how common each value is
ax.set_xlabel("Daily AUC of each virtual patient (thousand ng.h/mL)")         # x-axis title
ax.set_title(f"Once daily shares {overlap_coefficient:.0%} of its spread with 300 mg BID and {overlap_100:.0%} with 100 mg BID")   # chart title
ax.legend(loc="upper right", fontsize=NOTE_SIZE)                              # which is which
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               "(food effect); 10,000 virtual patients (Section 2d); Relay's IC80 and IC50 lines (May 2026 update, "
               'slide 11)')   # where the data come from, printed under the chart
show_plot("2.14", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %%
# ---- PLOT 2.15: how many patients on each side look like the other regimen ------------------------------------------------------------------
plot_legend = ("eight bars, one per share in the two tables above: once-daily patients inside 300 mg twice daily's "
               "usual range (a daily AUC at or above its 10th percentile) or above its average patient; 300 mg "
               "patients inside once daily's usual range or below its average patient; and the same four shares "
               "against 100 mg twice daily. Each share is of 10,000 virtual patients; the label on each bar adds the "
               "expected number among 10 once-daily patients or among the 11 patients of the twice-daily arm.")   # the legend, printed under the chart
# Chart type: horizontal bars (long labels). Alternatives: the table above.
short_labels = ["QD patients inside 300 mg BID's usual range", "QD patients above the average 300 mg BID patient",
                "300 mg BID patients inside QD's usual range", "300 mg BID patients below the average QD patient",
                "QD patients inside 100 mg BID's usual range", "QD patients below the average 100 mg BID patient",
                "100 mg BID patients inside QD's usual range", "100 mg BID patients above the average QD patient"]
bar_colors = [COLOR_QD_FED, COLOR_QD_FED, COLOR_ARM[300], COLOR_ARM[300], COLOR_QD_FED, COLOR_QD_FED, COLOR_ARM[100], COLOR_ARM[100]]   # one colour per bar: teal for once daily, plum tones for the twice-daily arms
both_tables = pd.concat([overlap_table, overlap_100_table], ignore_index=True)   # 300 mg rows, then 100 mg rows
rows_y = np.arange(len(short_labels))[::-1]                                   # first row at the top
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.barh(rows_y, both_tables["share (%)"], height=BAR_SIZE, color=bar_colors)  # the bars
for y, (_, row) in zip(rows_y, both_tables.iterrows()):                       # label each bar
    ax.text(row["share (%)"] + 1.5, y, f"{row['share (%)']:.0f}%: about {row['expected in the trial']:.1f} of {row['trial patients']}",   # a label written on the chart
            va="center", color=INK, fontsize=NOTE_SIZE)
ax.set_yticks(rows_y)                                                         # one row per measure
ax.set_yticklabels(short_labels)                                              # measure names
ax.set_xlim(0, 110)                                                           # room for the labels
ax.set_xticks([0, 25, 50, 75, 100])                                           # shares
ax.set_xlabel(f"Share of {N_VIRTUAL:,} virtual patients (%)")                 # x-axis title
ax.set_title("Overlap seen from each side: once daily against 300 mg and 100 mg BID")   # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               '(food effect); 10,000 virtual patients (Section 2d)')   # where the data come from, printed under the chart
show_plot("2.15", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading it.**
#
# * **Seen from once daily:** two thirds of once-daily patients (66%) get a daily AUC inside 300 mg BID's usual range,
#   but only about one in six (16%) gets more than the average 300 mg BID patient. Of 10 once-daily patients, about 7
#   would look "300 mg BID-like" and about 2 would beat the average 300 mg patient.
# * **Seen from 300 mg BID:** two thirds (66%) of 300 mg BID patients fall inside once daily's usual range, and about one
#   in four (24%) gets less drug than the average once-daily patient: about 7 and 3 of the 11 randomised to 300 mg BID.
# * **Why the two sides match on one measure and not the other.** Both spreads have the same shape (30% between
#   patients), so the "usual range" overlap looks the same from either side. The "average patient" comparisons differ
#   (16% against 24%) because exposures are skewed: a few patients run very high, which pulls each regimen's average
#   above its middle patient.
# * **One number:** the two spreads share about two thirds (67%) of their area. The regimens are distinct on average
#   (300 mg BID gives about 29% more drug a day) but blur into each other patient by patient, which is one reason the
#   trial's three arms do not line up neatly by dose (2 of 7, 6 of 6, 4 of 7).
# * **Against 100 mg twice daily the picture is very different.** Once daily shares only 22% of its spread with 100 mg
#   twice daily. Only about 12% of once-daily patients fall inside 100 mg's usual range (about 1 of 10), and about 1%
#   get less drug than the average 100 mg patient. Seen from the other side, about 12% of 100 mg patients reach once
#   daily's usual range. So once daily is a clear step up from 100 mg twice daily, and close to 300 mg twice daily.
# * **The IC80 line:** 69% of once-daily patients have a daily AUC above that of a patient held at IC80 all day, against
#   91% on 300 mg and 2% on 100 mg twice daily.
# * The spread between patients (30%) is read from Relay's PK slide (1c); individual patients' levels are not public.

# %% [markdown]
# **What Section 2 showed.** 400 mg once daily with food gives an average blood level of about 3,591 ng/mL (a daily AUC
# of 86,175 ng.h/mL). That is the exposure of about 212 mg twice daily: between 100 mg twice daily (1,738) and 300 mg
# twice daily (4,616), and about two thirds of the way from the first to the second. It sits just above Relay's IC80 line,
# for about 16 hours a day in the average patient, and it reaches this pattern within about a week. Patient by patient,
# once daily and 300 mg twice daily overlap a lot (two thirds of their spreads are shared), and once daily and 100 mg
# twice daily little (a fifth).
#
# **What comes next.** Section 3 turns this blood level into a chance of response, using the scanned patients of the
# 100 mg and 400 mg arms, whose blood levels lie on either side of once daily's.


# %% [markdown]
# ## 3. What share respond at week 12 on 400 mg once daily?
#
# **The question.** If patients take 400 mg once daily with food, what share will have a response at the week-12 scan?
#
# **Why it matters.** This is the headline number of the ASH update. It decides whether once daily keeps most of the
# benefit of 300 mg twice daily.
#
# **What we do.** Section 1 showed that one arm alone says little (Plot 1.1a). So the model pools patients through one
# curve. It links each patient's result to two things that differ between patients: the blood level of their arm and the
# size of their lesion. The link is a **yes/no model** (3a, 3b). Since version 25 the curve is fitted to the 14 patients
# of the **100 mg and 400 mg arms only**: their blood levels bracket once daily's, and the 300 mg arm's 6 of 6 probably
# overstates the response (3b explains why). We then read the chance of a response at the once-daily blood level from
# Section 2 (3c), and turn that chance into a count of responders for a small group of patients (3d).
# Sections 3e to 3g repeat the forecast with total daily exposure (AUC) and with the trough or the peak as the measure
# that drives response, and Section 3h asks what the once-daily data at the cut will actually show.
#
# **The idea in one sentence.** If two patients have the same blood level and the same lesion size, they have the same
# chance of a response, whatever schedule gave them that blood level.
#
# ### 3a. The method: a yes/no model, fitted by weighing every candidate
#
# Each patient either responded at week 12 or did not. A **yes/no model** (logistic regression) turns inputs into a chance
# of response through an S-shaped curve: *chance = 1 / (1 + exp(-(a + b x input)))*. The curve is S-shaped because a
# chance cannot go below 0% or above 100%: it rises fastest in the middle and flattens at both ends. The slope *b* says
# how fast the chance rises with the input; *a* sets where the curve sits. The model works on the **odds** of a response
# (chance / (1 - chance)): a slope of *b* multiplies the odds by exp(*b*) for each step of the input.
#
# **Toy example 1: fitting by weighing.** Two of seven patients responded. Which true rate is most believable? Try every
# candidate rate from 1% to 99%, and give each a weight equal to the chance that it would produce exactly 2 of 7. The
# weights peak near 2/7 = 29% but spread widely, because seven patients say little. That spread is the uncertainty.
# Fitting the yes/no model works the same way; only the candidates are pairs or triples of coefficients instead of single
# rates.
#
# **Toy example 2: a curve through three groups.** Ten patients at each of three blood levels (1, 2 and 4); 1, 4 and 7
# respond. Weighing every candidate (a, b) gives an S-curve through those rates. The curve can then be read at a level
# that no patient had, say 3.
#
# A mild preference for slopes near zero (`SLOPE_PRIOR`) keeps a handful of patients from producing extreme curves. In
# words: before seeing the data, the model treats a flat curve (dose does not matter) as a little more likely than a very
# steep one. With 20 patients, the data easily overrule this preference if the effect is strong.

# %%
def fit_yes_no(X, responded, grid):                                            # a small function, used below (what it does is in the next line)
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
print(f"Toy 1: after 2 of 7 the weighted average rate is {np.sum(toy_rates * toy_weight):.0%}; "   # show the toy's result
      f"80% of the weight lies between {toy_rates[np.searchsorted(np.cumsum(toy_weight), 0.1)]:.0%} and "
      f"{toy_rates[np.searchsorted(np.cumsum(toy_weight), 0.9)]:.0%}")

# ---- Toy 2: an S-curve through three groups of ten ------------------------------------------------------------------------
grid_values = np.linspace(-4, 4, GRID_POINTS)                                 # candidate values for each coefficient
grid_two = np.array(list(itertools.product(grid_values, repeat=2)))           # every (a, b) pair
toy_level = np.repeat(np.log([1.0, 2.0, 4.0]), 10)                            # log level of each of 30 toy patients
toy_yes = np.concatenate([np.arange(10) < k for k in [1, 4, 7]])              # 1, 4 and 7 responders
toy_X = np.column_stack([np.ones(30), (toy_level - toy_level.mean()) / toy_level.std()])   # a 1, then the scaled log level
toy_w = fit_yes_no(toy_X, toy_yes, grid_two)                                  # weigh every candidate curve
toy_at_3 = toy_w @ (1 / (1 + np.exp(-(grid_two[:, 0] + grid_two[:, 1] * (np.log(3) - toy_level.mean()) / toy_level.std()))))   # the toy curve's weighted chance at level 3
print(f"Toy 2: observed 10%, 40%, 70% at levels 1, 2, 4; the fitted curve gives {toy_at_3:.0%} at level 3")   # show the toy's result

# %%
# ---- PLOT 3.1 (toy): weights on every candidate rate after 2 of 7 --------------------------------------------------------
plot_legend = ("one bar per candidate true response rate (horizontal axis); its height is the weight "
               "that the data, 2 of 7 responders, give that rate, that is, how well the rate explains the count. The "
               "dashed line marks the observed rate, 2 of 7 = 29%. Fitting is just this: every candidate is weighed, "
               "and the weights show which rates are plausible.")   # the legend, printed under the chart
# Chart type: bars. Alternatives: a smooth curve (the beta distribution gives the same shape).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(toy_rates * 100, toy_weight, width=0.8, color=PLUM)                    # the weights
ax.axvline(2 / 7 * 100, color=GOLD, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # 2 of 7
ax.text(60, toy_weight.max() * 0.9, "dashed line: 2 of 7 = 29%", color=GOLD_TONES[1], fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xlabel("Candidate true response rate (%)")                             # x-axis title
ax.set_ylabel("Weight")                                                       # y-axis title
ax.set_title("Toy example: fitting by weighing every candidate rate (toy)")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("3.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** After 2 of 7, the weighted average rate is 33%, and 80% of the weight lies between 15% and 54%. That
# is the honest answer to "what is the true rate on 100 mg twice daily": a wide range, not one number. The full model below
# works the same way, but each candidate is a whole curve.

# %% [markdown]
# ### 3b. The real model: response against average blood level and lesion size
#
# Two inputs per patient:
#
# * **The arm's average blood level as taken** (log scale): 1,738, 4,616 and 5,530 ng/mL for 100, 300 and 400 mg twice
#   daily. Individual levels are not public, so each patient gets the average of their arm. Using the dose *as taken*
#   matters for the 400 mg arm, whose patients took 77% of their doses.
# * **Starting lesion volume** (log scale), because small lesions shrank more (Plot 1.2).
#
# The model is fitted by weighing 41 x 41 x 41 = 68,921 candidate sets of coefficients (one for the starting point, one
# for the blood level, one for the lesion size).
#
# **Why the 300 mg arm is left out of the fit.** Three facts point the same way.
#
# 1. **Its 6 of 6 sits above both neighbours**, including the 400 mg arm, whose patients had a higher blood level (4 of 7).
#    A curve that rises with blood level cannot pass through both arms, so any fit that includes the 300 mg arm is pulled
#    up between 100 mg and 400 mg, exactly where once daily sits.
# 2. **Its lesions were the smallest**: a median of 0.2 L, against 0.8 L on 100 mg and 0.9 L on 400 mg (Plot 1.2). Small
#    lesions respond more often, so part of the 6 of 6 is probably the patients, not the dose.
# 3. **Relay's management does not expect it to hold.** The CEO said in November that the 300 mg arm's 100% "won't stay
#    at 100% as you get more patients", and set the efficacy bar as "just incrementally better than alpelisib", not as
#    60% (screenshots below; he says "once-a-day" but means the 300 mg twice-daily arm).
#
# So the curve is fitted to the **14 patients of the 100 mg and 400 mg arms**. Their lesions are alike, and their blood
# levels (1,738 and 5,530 ng/mL as taken) bracket once daily's 3,591 ng/mL, so the once-daily forecast is a reading between
# two measured arms. This is **more conservative** than the fit to all three arms used up to version 24 (62%). Appendix A13
# keeps that fit, a fit with the 300 mg patients at half weight (55%) and a 50:50 mix of the two curves (53%).
#
# **Why a log scale.** Doubling the blood level is a similar step whether it goes from 1,000 to 2,000 or from 3,000 to
# 6,000 ng/mL. The same holds for lesion volume. A log scale treats every doubling as the same step.


# %% [markdown]
# **How the numbers here are made.** The fit does not pick one curve. Each of the 68,921 candidate curves gets a weight:
# how well it explains which of the 14 patients responded, times a mild preference for flat slopes (toy examples in 3a).
# Then 20,000 curves are drawn, each in proportion to its weight, and every number below is worked out once for each
# drawn curve. The number given is the average over those curves. Its **80% range** is the middle 80% of them: 1 chance
# in 10 that the true value is below it, 1 in 10 that it is above it. This range shows the uncertainty *if the model's
# shape is right*.
#
# Two more words used below:
#
# * **Odds and odds ratio.** The odds of a response are the chance of yes divided by the chance of no: a 60% chance gives
#   odds of 0.6 / 0.4 = 1.5. The size effect is an odds ratio per tenfold size: x0.25 means that a lesion ten times larger
#   has a quarter of the odds of responding (at a 60% chance, odds 1.5 become 0.375, a chance of 27%).
# * **Typical size.** Lesion size enters the model on a log scale, so the typical size of a group is its geometric mean:
#   the average of the logarithms of the volumes, turned back into litres. A few very large lesions pull it up much less
#   than they pull up the ordinary mean.

# %%
show_source("transcript_conference_2026-11_p12_wont_stay_100pct.jpg", "Relay CEO at an investor conference, November 2026 (transcripts p. 12): the 100% at 300 mg will not stay")   # screenshot of the source

# %%
show_source("transcript_jefferies_2026-11_p5_efficacy_bar.jpg", "Jefferies conference, November 2026, transcripts p. 5: the efficacy bar is just incrementally better than alpelisib")   # screenshot of the source
# %%
# ---- Inputs of the 20 patients ----------------------------------------------------------------------------------------------
arm_level = {arm: bid_day[arm].mean() * DOSE_TAKEN[arm] for arm in ARMS}      # average level as taken, per arm (ng/mL)
log_level = np.log([arm_level[arm] for arm in arm_of_patient])                # each patient's arm level, log scale
log_volume = np.log10(patients["baseline_L"].values)                          # each patient's lesion volume, log10 scale
inputs = np.column_stack([log_level, log_volume])                             # two inputs per patient
centre, spread = inputs.mean(axis=0), inputs.std(axis=0)                      # used to put both inputs on a common scale
X_response = np.column_stack([np.ones(N_KNOWN), (inputs - centre) / spread])  # a 1, then the two scaled inputs
grid_three = np.array(list(itertools.product(grid_values, repeat=3)))         # every (a, b_level, b_size) triple
FIT_ARMS = (100, 400)                                                         # the arms the curve is fitted to (3a: 300 mg is left out)
in_fit = np.isin(arm_of_patient, FIT_ARMS)                                    # True for the 14 patients of those two arms
forecast_volume = log_volume[in_fit]                                          # the lesion sizes every forecast is read at (3c)
response_weight = fit_yes_no(X_response[in_fit], week12_response[in_fit], grid_three)   # how plausible each triple is
picks = rng.choice(len(grid_three), size=N_DRAWS, p=response_weight)          # draw plausible triples by weight
coef = grid_three[picks]                                                      # N_DRAWS x 3: a, b_level, b_size

# ---- For comparison: the curve of version 24, fitted to all three arms (Appendix A13 shows it in full) --------------------------
rng_all_arms = np.random.default_rng(24)                                      # own random numbers (the main stream is untouched)
weight_all_arms = fit_yes_no(X_response, week12_response, grid_three)         # all 20 patients, 300 mg included
coef_all_arms = grid_three[rng_all_arms.choice(len(grid_three), size=N_DRAWS, p=weight_all_arms)]   # its plausible curves

# ---- The appendix (Section A13) uses these levels too; check that Section 0 holds the same numbers -------------------------------
assert all(abs(arm_level[arm] - MAIN_ARM_LEVEL[arm]) < 0.5 for arm in ARMS)  # arm levels as taken
assert all(abs(level.mean() - MAIN_QD_LEVEL[name]) < 0.5 for name, level in [("fed", qd_fed), ("fasted", qd_fasted)])   # once daily


def response_chance(level, log10_volumes, coefficients):                       # a small function, used below (what it does is in the next line)
    """Chance of a week-12 response at an average blood level (ng/mL), for patients with the given lesion volumes.
    Returns one row per coefficient set, one column per patient."""
    scaled_level = (np.log(level) - centre[0]) / spread[0]                    # the level on the fitted scale
    scaled_size = (np.atleast_1d(log10_volumes) - centre[1]) / spread[1]      # the volumes on the fitted scale
    linear = coefficients[:, [0]] + coefficients[:, [1]] * scaled_level + coefficients[:, [2]] * scaled_size[None, :]   # each candidate curve's score (before the S-curve)
    return 1 / (1 + np.exp(-linear))                                          # the S-curve


# ---- Does the model reproduce what was seen? -------------------------------------------------------------------------------
fitted = np.array([response_chance(arm_level[arm], [v], coef).mean() for arm, v in zip(arm_of_patient, log_volume)])   # each patient's fitted chance
for arm in ARMS:                                                              # expected against observed, per arm
    print(f"{arm} mg BID: model expects {fitted[arm_of_patient == arm].sum():.1f} responders, {by_arm[arm][0]} seen")   # show the result as a sentence
size_per_doubling = np.exp(np.mean(coef[:, 2]) * np.log10(2) / spread[1])     # odds multiplier for a lesion twice as large
level_per_doubling = np.exp(np.mean(coef[:, 1]) * np.log(2) / spread[0])      # odds multiplier for a doubled blood level
print(f"Doubling the blood level multiplies the odds of response by about {level_per_doubling:.1f} "   # show the result as a sentence
      f"(chance the effect is real, slope above zero: {np.mean(coef[:, 1] > 0):.0%})")
print(f"A lesion twice as large: odds x {size_per_doubling:.2f} (chance smaller lesions do better: {np.mean(coef[:, 2] < 0):.0%})")   # show the result as a sentence
size_per_tenfold = np.exp(coef[:, 2] / spread[1])                             # odds multiplier for a lesion ten times as large, per curve
print(f"A lesion ten times as large: odds x {np.median(size_per_tenfold):.2f} (80% range {np.percentile(size_per_tenfold, 10):.2f} "   # show the result as a sentence
      f"to {np.percentile(size_per_tenfold, 90):.2f})")

# ---- Each lesion size has its own chance: once daily with food, by starting lesion volume -------------------------------------
size_rows = []                                                                # one row per lesion volume
for litres in [0.1, 0.3, 1.0, 3.0, 10.0]:                                     # starting lesion volumes (L)
    chance = response_chance(qd_fed.mean(), [np.log10(litres)], coef)[:, 0]   # one chance per plausible curve
    size_rows.append({"starting lesion volume (L)": litres, "once daily with food: chance (%)": chance.mean() * 100,   # add this row to the list
                      "80% range": f"{np.percentile(chance, 10):.0%} to {np.percentile(chance, 90):.0%}"})
chance_by_size = pd.DataFrame(size_rows).set_index("starting lesion volume (L)")   # collect into a table
display(chance_by_size.round(0))                                              # show it
assert chance_by_size.iloc[0, 0] > chance_by_size.iloc[-1, 0]                 # smaller lesions: higher chance

# %% [markdown]
# **Reading the numbers.**
#
# * **Fit by arm.** The model expects 2.1 responders on 100 mg (2 seen) and 3.9 on 400 mg (4 seen), so it fits the two
#   arms it uses closely. For the 300 mg arm, which it does not use, it expects 3.6 of 6: the 6 of 6 is well above the
#   curve, as 3b argues.
# * **Blood level.** Doubling the blood level multiplies the odds of a response by about 2.0. In 78% of the weighted
#   candidates the effect is positive: likely, but less certain than with the 300 mg arm in the fit (2.9 and 91%), because
#   the two arms left differ by only 2 of 7.
# * **Lesion size.** A lesion twice as large has 0.66 times the odds of a response, nearly the same as with all three arms
#   (0.65). In 83% of the candidates smaller lesions do better.

# %% [markdown]
# > **Does the model let lesions of different size respond differently? Yes.** The response curve has two inputs, the
# > blood level *and* the starting lesion volume, so every patient gets a chance of response that depends on the size of
# > their own lesion. At the same blood level a larger lesion is less likely to respond: per tenfold larger lesion the odds
# > are multiplied by about 0.25 (80% range 0.05 to 1.4: likely, but the data cannot rule
# > out no effect). On once daily with food the chance falls from about 68% for a 0.1 L lesion to about
# > 23% for a 10 L lesion (table above).
# >
# > What follows from it:
# >
# > 1. **The forecast is an average over real lesion sizes.** The 45% is the average chance over the 14 lesions of the
# >    100 mg and 400 mg arms (0.1 to 18 L, median 0.85 L), not the chance of one typical patient.
# > 2. **It matters when groups differ in size.** It is one reason the 300 mg arm's 6 of 6 is discounted (its lesions were
# >    the smallest, 3b), and it is the bear case against alpelisib's adults, whose lesions were larger (6b).
# > 3. **The once-daily cohort's sizes are not known yet.** If its lesions are twice as large as assumed, the forecast falls
# >    to about 37%; if half, it rises to about 52% (Plot 6.9).
# > 4. **The size effect is uncertain.** It rests on 14 patients, and Relay says response did not depend on baseline lesion
# >    volume. Taking size out of the model leaves the forecast at 45% for these lesions (3c), so the size term changes
# >    comparisons between groups, not the central forecast.

# %% [markdown]
# #### Worked example: the lesion-size odds ratio, two ways (added in version 38)
#
# **The question.** How do 14 patients give "a lesion ten times as large multiplies the odds by about 0.25", and how does
# that turn a 60% chance into 27%?
#
# **Three words first.** For a group of patients:
#
# * **chance** = responders out of everyone (6 of 10 = 60%);
# * **odds** = responders against non-responders (6 to 4 = 1.5);
# * **odds ratio** = one group's odds divided by another group's odds.
#
# **Way 1: split and count.** Sort the 14 patients of the 100 mg and 400 mg arms by lesion size and cut them in half at
# the middle lesion (0.85 L). In each half, count responders and non-responders and take their odds. The table below
# shows 3 responders and 4 non-responders in each half: odds 0.75 in both, so the odds ratio is 0.75 / 0.75 = **1.0**,
# no difference at all.
#
# **Why the model does not split.**
#
# 1. **A split throws away how large a lesion is.** A 0.9 L lesion and an 18 L lesion both count as "large". Yet the two
#    largest lesions (5.4 and 18 L, P02 and P08) did not respond, and the two smallest (0.1 and 0.3 L, P16 and P18) did.
#    The model uses each patient's own lesion size, on a log scale, so these patients count.
# 2. **A split mixes in the dose.** The larger half has 4 of its 7 patients on 400 mg, the smaller half 3 of 7. A higher
#    dose helps response, which partly hides a size effect. The model takes blood level and lesion size together, so it
#    can separate them.
#
# **Way 2: the model.** Each candidate curve has a lesion-size slope, *c*: how much the score (the log odds) changes for
# one step in lesion size. One step is the spread of the 20 patients' lesion sizes on the log scale (0.584 in log10
# units, a factor of 3.8 in volume). A lesion ten times as large is 1 / 0.584 = 1.71 steps larger. So:
#
# * **The single best curve** (*c* = -0.6): the score falls by 0.6 x 1.71 = 1.03, so the odds are multiplied by
#   e^-1.03 = **0.36**.
# * **All plausible curves.** Each curve has its own *c*, so its own odds ratio, and its own weight. The middle (median)
#   of the 20,000 curves drawn by weight is **0.25** (80% range 0.05 to 1.4). It sits below the best curve's 0.36
#   because more of the weight lies on steeper curves than on flatter ones (median *c* = -0.8).
#
# **From odds ratio to chance.** This step is arithmetic, not data. At a 60% chance the odds are 60 / 40 = 1.5.
# Multiplied by 0.25 they become 0.375, which is a chance of 0.375 / 1.375 = **27%** (with the unrounded middle, 0.254,
# it is 28%). So for a lesion with a 60% chance, a lesion ten times larger has about a 27% chance: 60 in 100 becomes
# about 27 in 100.
#
# **How sure.** Not very. 83% of the plausible curves say larger lesions do worse, but the 80% range (0.05 to 1.4)
# includes 1.0, no effect, and the simple split shows none. The effect rests mainly on four patients at the extremes
# (P02, P08, P16 and P18). This fits Relay's statement that response did not depend on baseline lesion volume.

# %%
# ---- Way 1: split the 14 fitted patients at the middle lesion volume and count ------------------------------------------------
fit_patients = patients[in_fit].assign(responded=week12_response[in_fit])   # the 14 patients of the 100 mg and 400 mg arms
middle_volume = fit_patients["baseline_L"].median()                          # the middle lesion volume (L)
split_rows = []                                                               # one table row per half
for half, rows in [("smaller half", fit_patients[fit_patients["baseline_L"] <= middle_volume]),   # at or below the middle
                   ("larger half", fit_patients[fit_patients["baseline_L"] > middle_volume])]:   # above the middle
    yes = int(rows["responded"].sum())                                        # responders in this half
    no = int((~rows["responded"]).sum())                                      # non-responders in this half
    split_rows.append({"half": half,                                          # which half
                       "lesion volumes (L)": f"{rows['baseline_L'].min()} to {rows['baseline_L'].max()}",   # its range of sizes
                       "responded": yes, "did not respond": no,               # the two counts
                       "chance (%)": round(yes / (yes + no) * 100),           # responders out of everyone
                       "odds (responded / did not)": round(yes / no, 2),      # responders against non-responders
                       "patients on 400 mg": int((rows["dose_BID"] == 400).sum())})   # how many had the higher dose
split_table = pd.DataFrame(split_rows).set_index("half")                      # collect into a table
display(split_table)                                                          # show the table
split_odds_ratio = split_table.loc["larger half", "odds (responded / did not)"] / split_table.loc["smaller half", "odds (responded / did not)"]   # larger over smaller
print(f"Way 1, split at {middle_volume:.2f} L: odds ratio = {split_odds_ratio:.2f}")   # show the result as a sentence

# ---- Way 2: the model's slope, turned into an odds ratio for a tenfold larger lesion ----------------------------------------
steps_per_tenfold = 1 / spread[1]                                             # a tenfold larger lesion, in steps of the lesion-size input
best_c = grid_three[np.argmax(response_weight), 2]                            # the lesion-size slope of the single best curve
best_ratio = np.exp(best_c * steps_per_tenfold)                               # its odds ratio for a tenfold larger lesion
print(f"Way 2: one step = log10 {spread[1]:.3f} (volume x {10 ** spread[1]:.1f}); tenfold = {steps_per_tenfold:.2f} steps; "
      f"best curve c = {best_c:.1f}: odds x {best_ratio:.2f}; all curves: median odds x {np.median(size_per_tenfold):.2f} "
      f"(80% range {np.percentile(size_per_tenfold, 10):.2f} to {np.percentile(size_per_tenfold, 90):.2f}; "
      f"median c = {np.median(coef[:, 2]):.1f}; share below 1: {np.mean(size_per_tenfold < 1):.0%})")   # show the result as a sentence

# ---- From odds ratio to chance: a 60% chance and a tenfold larger lesion -----------------------------------------------------------
odds_before = 0.60 / (1 - 0.60)                                               # odds at a 60% chance: 1.5
odds_after = odds_before * round(np.median(size_per_tenfold), 2)            # multiplied by the odds ratio as quoted (0.25)
chance_after = odds_after / (1 + odds_after)                                  # back to a chance
unrounded_after = odds_before * np.median(size_per_tenfold) / (1 + odds_before * np.median(size_per_tenfold))   # the same with the unrounded 0.254
print(f"60% chance: odds {odds_before:.2f}; x {round(np.median(size_per_tenfold), 2):.2f} = {odds_after:.3f}; chance {chance_after:.0%} "
      f"(unrounded x {np.median(size_per_tenfold):.3f}: {unrounded_after:.0%})")   # show the result as a sentence

# ---- Checks: the numbers in the text above ----------------------------------------------------------------------------------------
assert round(middle_volume, 2) == 0.85                                        # the middle lesion volume
assert split_table[["responded", "did not respond"]].values.tolist() == [[3, 4], [3, 4]]   # 3 and 4 in each half
assert split_table["patients on 400 mg"].tolist() == [3, 4] and round(split_odds_ratio, 2) == 1.0   # dose mix; no difference
assert round(spread[1], 3) == 0.584 and round(steps_per_tenfold, 2) == 1.71    # one step and a tenfold step
assert round(best_c, 1) == -0.6 and round(best_ratio, 2) == 0.36               # the single best curve
assert round(np.median(size_per_tenfold), 2) == 0.25 and round(np.median(coef[:, 2]), 1) == -0.8   # all curves
assert (round(np.percentile(size_per_tenfold, 10), 2), round(np.percentile(size_per_tenfold, 90), 1)) == (0.05, 1.4)   # the 80% range
assert round(np.mean(size_per_tenfold < 1) * 100) == 83 and round(chance_after * 100) == 27   # 83% of curves; 60% becomes 27%
assert round(np.median(size_per_tenfold), 3) == 0.254 and round(unrounded_after * 100) == 28   # the unrounded values in the text

# %%
# ---- PLOT 3.2: chance of a week-12 response against average blood level ----------------------------------------------------
plot_legend = ("the chance of a week-12 response (vertical axis) against the average blood level as taken "
               "(horizontal axis, log scale). The solid line is the fitted curve for a lesion of typical size in the "
               "100 mg and 400 mg arms, and the grey band holds the middle 80% of the plausible curves. The dots are "
               "the arms' observed rates at their blood levels; the 300 mg dot is open because the fit leaves that "
               "arm out. The teal line marks 400 mg once daily with food.")   # the legend, printed under the chart
# Chart type: a line with a band, dots and reference lines. Alternatives: draw 50 thin plausible curves instead of a band.
level_axis = np.exp(np.linspace(np.log(1200), np.log(8000), 60))             # levels to draw over (ng/mL)
typical_size = np.array([forecast_volume.mean()])                             # a lesion of typical size in the two fitted arms
curves = np.column_stack([response_chance(level, typical_size, coef)[:, 0] for level in level_axis])   # draws x levels
curves_all_arms = np.column_stack([response_chance(level, typical_size, coef_all_arms)[:, 0] for level in level_axis])   # version 24
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.fill_between(level_axis, np.percentile(curves, 10, axis=0) * 100, np.percentile(curves, 90, axis=0) * 100,
                color=COLOR_MODEL, alpha=BAND_ALPHA, linewidth=0, label="80% of plausible curves")   # the band
ax.plot(level_axis, curves.mean(axis=0) * 100, color=COLOR_MODEL, label="Fitted to 100 and 400 mg BID (this report)")   # the average curve
ax.plot(level_axis, curves_all_arms.mean(axis=0) * 100, color=GREY, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE,
        label="Fitted to all three arms (version 24)")                      # the earlier curve, for comparison
for arm in ARMS:                                                              # the observed rates
    r, n = by_arm[arm]                                                        # responders and patients
    used = arm in FIT_ARMS                                                    # is this arm in the fit?
    ax.plot(arm_level[arm], r / n * 100, MARKER, markersize=MARKER_SIZE + 2, color=COLOR_ARM[arm] if used else "white",
            markeredgecolor=COLOR_ARM[arm], markeredgewidth=MARKER_EDGE_WIDTH * 2,
            label=f"{arm} mg BID: {r} of {n}" + ("" if used else " (not in the fit)"))   # filled = used, open = left out
qd_marks = [(qd_fed.mean(), COLOR_QD_FED, "QD fed")]                          # once daily with food
if SHOW_FASTED:                                                               # fasted too, only if switched on (Section 0b)
    qd_marks.insert(0, (qd_fasted.mean(), COLOR_QD_FASTED, "QD fasted"))       # with the fasted setting on, add the fasted mark first
for level, color, name in qd_marks:                                           # once daily
    ax.axvline(level, color=color, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # a vertical reference line
    ax.text(level * 1.02, 3, name, color=color, fontsize=NOTE_SIZE)            # a label written on the chart
ax.set_xscale("log")                                                          # the model works on log levels
ax.set_xticks([1500, 2500, 4000, 6000, 8000])                                 # readable ticks
ax.set_xticklabels(["1,500", "2,500", "4,000", "6,000", "8,000"])             # as plain numbers
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_ylim(0, 105)                                                           # chances
ax.set_xlabel("Average blood level as taken (ng/mL, log scale)")              # x-axis title
ax.set_ylabel("Chance of a week-12 response (%)")                             # y-axis title
ax.set_title("Without the 300 mg arm, the curve rises more gently")          # chart title
ax.legend(loc="upper left", fontsize=NOTE_SIZE)                               # which mark is which (above the band)
plot_source = ("this report's response curve (Section 3b), fitted to the 100 mg and 400 mg arms of Sisk et al., "
               'ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); blood levels as taken from '
               'Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food) and Relay, May '
               '2026 update, slide 16 (side effects, dose reductions, dose intensity)')   # where the data come from, printed under the chart
show_plot("3.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** The chance of a response rises with the blood level, but gently, and the band is wide. Once daily
# with food sits between the two arms in the fit, so its forecast is a reading between two measured arms, not an
# extrapolation. With the 300 mg arm in the fit, the curve runs about 15 points higher where once daily sits; the 6 of 6
# alone pulls it up.

# %% [markdown]
# #### PROS and lymphatic malformations: do they respond differently?
#
# Part 1 enrolled patients with PROS, lymphatic malformations (LM) and venous malformations (VeM). Relay's management has
# said that it sees no difference in response between PROS and LM patients, that 3 of its 4 LM patients responded, and
# that two of the deepest responses came from LM patients (screenshots below). The model does not use diagnosis. The table
# checks whether it should: for each diagnosis, the responders seen, the doses, the lesion sizes, and the number of
# responders that blood level and lesion size alone predict. The labels are those of the ISSVA slides, as in 1a; Relay's
# investor slide labels four patients differently (Appendix A1a keeps both), with the same 3 of 4 for LM.

# %%
show_source("transcript_wellsfargo_2026_p34_pros_vs_lm.jpg", "Wells Fargo Healthcare Conference, 2026 (transcripts p. 34): no difference between PROS and LM so far")   # screenshot of the source

# %%
show_source("transcript_jefferies_2026-06_p54_lm_three_of_four.jpg", "Jefferies conference, 3 June 2026 (transcripts p. 54): 3 of 4 LM patients responded")   # screenshot of the source

# %%
# ---- Responders by diagnosis, against what blood level and lesion size alone predict ------------------------------------
fitted_all_arms = np.array([response_chance(arm_level[arm], [v], coef_all_arms).mean()
                            for arm, v in zip(arm_of_patient, log_volume)])   # each patient's chance on the all-arm curve
diagnosis = patients["diagnosis"].values                                      # PROS, LM or VeM (ISSVA labels, 1a)
dx_rows = []                                                                  # one row per diagnosis
for dx in ["PROS", "LM", "VeM"]:                                              # each diagnosis
    members = diagnosis == dx                                                 # its patients
    dx_rows.append({"diagnosis": dx, "patients": int(members.sum()),           # add this row to the list
                    "responders at week 12": int(week12_response[members].sum()),
                    "patients on 100 / 300 / 400 mg": " / ".join(str(int(np.sum(members & (arm_of_patient == a)))) for a in ARMS),
                    "median lesion (L)": np.median(patients["baseline_L"].values[members]),
                    "expected: this report's curve": fitted[members].sum(),
                    "expected: curve fitted to all 20": fitted_all_arms[members].sum()})
dx_table = pd.DataFrame(dx_rows).set_index("diagnosis")                       # collect into a table
display(dx_table.round(1))                                                    # show it
lm = diagnosis == "LM"                                                        # the 4 LM patients
print("LM patients:", ", ".join(f"{i} ({a} mg, {v} L, {w:+.0f}%)" for i, a, v, w in   # show the result as a sentence
                                zip(patients["ID"][lm], arm_of_patient[lm], patients["baseline_L"][lm], patients["W12"][lm])))
assert dx_table.loc["LM", "responders at week 12"] == 3 and dx_table.loc["PROS", "responders at week 12"] == 9   # 3 of 4 and 9 of 15
assert abs(dx_table.loc["LM", "expected: curve fitted to all 20"] - 3) < 1                                       # level and size explain LM

# %% [markdown]
# **Reading the table.**
#
# * **Seen:** 9 of 15 PROS patients (60%) and 3 of 4 LM patients (75%) responded at week 12; the one VeM patient did not.
# * **But the LM patients are not like the PROS patients in dose or size.** All three LM responders were on 300 mg twice
#   daily and had some of the smallest lesions (0.1 to 0.2 L); the one LM non-responder was on 100 mg. The PROS patients'
#   median lesion was about six times larger (0.9 L against 0.15 L).
# * **Blood level and lesion size alone predict the LM result.** The curve fitted to all 20 patients expects about 3 of the
#   4 LM patients to respond, which is what was seen, and about 9 of 15 PROS patients. So the data hold no sign of a
#   difference by diagnosis once dose and size are allowed for, in line with what management says. Four LM patients
#   cannot rule a difference in or out.
# * **For the forecast:** the 14 lesions that the once-daily forecast is read at (100 and 400 mg arms) are 12 PROS, 1 LM and
#   1 VeM. Management says the trial is about 70% to 75% PROS and 25% to 30% LM. If LM patients also bring smaller lesions
#   to the once-daily cohort, the rate would rise through size (Plot 6.9), not through diagnosis.

# %% [markdown]
# ### 3c. The once-daily forecast
#
# Each once-daily patient gets the once-daily average blood level. Their lesions are not known yet, so the model uses the
# lesion sizes of the 14 patients in the fit (the 100 mg and 400 mg arms) as a stand-in. These are larger than the 300 mg
# arm's, which is also conservative. For each plausible curve, the forecast is the average chance over those 14 lesions.
# The spread of that forecast across all plausible curves is its uncertainty.
#
# **A check against Relay's statement** that response does not depend on lesion size: the model is refitted with the
# blood level alone, and the once-daily forecast is compared.

# %%
# ---- The forecast, with and without food ---------------------------------------------------------------------------------------
p_qd_fed = response_chance(qd_fed.mean(), forecast_volume, coef).mean(axis=1)   # one plausible rate per curve
p_qd_fasted = response_chance(qd_fasted.mean(), forecast_volume, coef).mean(axis=1)   # the same without food
p_300 = response_chance(arm_level[300], forecast_volume, coef).mean(axis=1)  # 300 mg BID for the same lesions
p_100 = response_chance(arm_level[100], forecast_volume, coef).mean(axis=1)  # 100 mg BID for the same lesions
p_400 = response_chance(arm_level[400], forecast_volume, coef).mean(axis=1)  # 400 mg BID as taken, for the same lesions
p_qd_all_arms = response_chance(qd_fed.mean(), log_volume, coef_all_arms).mean(axis=1)   # version 24: all arms, all 20 lesions
for name, p in [("400 mg QD with food", p_qd_fed), ("400 mg QD fasted", p_qd_fasted), ("100 mg BID", p_100), ("300 mg BID", p_300),
                ("400 mg BID as taken", p_400), ("400 mg QD with food, version 24 (all three arms)", p_qd_all_arms)]:   # each regimen (the same 14 lesions for all)
    print(f"{name}: {p.mean():.0%} (80% range {np.percentile(p, 10):.0%} to {np.percentile(p, 90):.0%})")   # show the result as a sentence
print(f"Frozen forecast for once daily with food: {FROZEN_FORECAST.iloc[3, 1]:.0f}% ({FROZEN_FORECAST.iloc[3, 2]})")   # show the result as a sentence

# ---- The same with blood level alone (no lesion size) ---------------------------------------------------------------------------
X_level_only = X_response[in_fit][:, :2]                                      # a 1 and the scaled level, the 14 patients
weight_level_only = fit_yes_no(X_level_only, week12_response[in_fit], grid_two)   # weigh every (a, b) pair
scaled_qd = (np.log(qd_fed.mean()) - centre[0]) / spread[0]                   # once-daily level on the fitted scale
p_no_size = weight_level_only @ (1 / (1 + np.exp(-(grid_two[:, 0] + grid_two[:, 1] * scaled_qd))))   # weighted chance
size_shift = (p_no_size - p_qd_fed.mean()) * 100                              # change in points
print(f"Without lesion size the once-daily forecast is {p_no_size:.0%} ({size_shift:+.1f} points)")   # show the result as a sentence

# %% [markdown]
# **Reading the numbers.**
#
# * **400 mg once daily with food: 45%** (80% range 28% to 62%). This is the forecast of this report. It is more
#   conservative than the all-arm fit of version 24 (62%, 47% to 75%) and the frozen forecast of 2 December (64%, 50% to
#   77%), which both give the 6 of 6 full weight.
# * **Fasted: 37%** (20% to 55%). Food adds about 8 points, because it raises the blood level 1.5 times.
# * **The neighbours:** the same curve gives 32% for 100 mg twice daily, 50% for 300 mg twice daily and 53% for 400 mg
#   twice daily as taken. Once daily sits between the two arms in the fit, closer to 400 mg in response than in dose.
# * **Without lesion size** the forecast is 45% (+0.6 points). So the forecast does not depend on the size effect.

# %% [markdown]
# **How much does the 400 mg arm's dose share matter?** The 400 mg arm sits at its level *as taken*: the measured
# full-dose average (7,181 ng/mL) times the median share of the planned dose that its patients took (77%). That gives
# 5,530 ng/mL, or a daily AUC of 132,710 ng·h/mL in place of 172,350. Relay has given only the median share, not how far
# each patient's dose was cut, or when. The cell below refits the curve with other shares, from 65% to 100%, and reads
# the once-daily forecast each time. It uses the fit's weights directly (no random draws), so the base case gives
# 44.8% where the draws above give 45%.

# %%
# ---- Sensitivity: the 400 mg arm's share of the dose taken -----------------------------------------------------------------
full_dose_400 = bid_day[400].mean()                                           # measured average on the full 400 mg BID dose (ng/mL)
share_rows = []                                                               # one row per share
for share in [0.65, 0.70, 0.77, 0.85, 0.90, 1.00]:                            # shares of the planned dose taken
    level_try = dict(arm_level)                                               # copy the arm levels as taken
    level_try[400] = full_dose_400 * share                                    # 400 mg at this share
    inputs_try = np.column_stack([np.log([level_try[arm] for arm in arm_of_patient]), log_volume])   # the two inputs
    centre_try, spread_try = inputs_try.mean(axis=0), inputs_try.std(axis=0)  # the common scale for this case
    X_try = np.column_stack([np.ones(N_KNOWN), (inputs_try - centre_try) / spread_try])   # a 1, then the scaled inputs
    weight_try = fit_yes_no(X_try[in_fit], week12_response[in_fit], grid_three)   # refit to the 14 patients
    level_qd = (np.log(qd_fed.mean()) - centre_try[0]) / spread_try[0]        # once daily on this case's scale
    size_qd = (forecast_volume - centre_try[1]) / spread_try[1]               # the 14 lesions on this case's scale
    linear = grid_three[:, [0]] + grid_three[:, [1]] * level_qd + grid_three[:, [2]] * size_qd[None, :]   # every curve, every lesion
    chance = weight_try @ (1 / (1 + np.exp(-linear))).mean(axis=1)            # weighted average chance
    share_rows.append([f"{share:.0%}", round(full_dose_400 * share), round(full_dose_400 * share * 24), round(chance * 100, 1)])   # add this row to the list
dose_share_table = pd.DataFrame(share_rows, columns=["400 mg share taken", "400 mg level (ng/mL)",
                                                     "400 mg daily AUC (ng·h/mL)", "Once daily with food (%)"])   # collect into a table
display(dose_share_table)                                                     # show it
base_row = dose_share_table.iloc[2]                                           # the 77% row
assert base_row["400 mg level (ng/mL)"] == 5530 and abs(base_row["Once daily with food (%)"] - p_qd_fed.mean() * 100) < 1   # a check: the run stops here if this is not true
assert 40 < dose_share_table["Once daily with food (%)"].min() and dose_share_table["Once daily with food (%)"].max() < 50   # a check: the run stops here if this is not true

# %%
# ---- PLOT 3.3: plausible once-daily response rates, with food (fasted too if SHOW_FASTED) -----------------------------------------------
plot_legend = ("an outline histogram of the once-daily (with food) week-12 response rate across the 20,000 plausible "
               "curves: the higher the outline, the more curves give that rate. The legend gives the central "
               "forecast and its 80% range; the dashed line is the frozen forecast of 2 December (64%). Food moves "
               "the whole distribution up.")   # the legend, printed under the chart
# Chart type: two overlaid step histograms. Alternatives: two box plots; a table of averages and ranges.
bins = np.linspace(0, 100, 26)                                                # 4-point bins
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
qd_outlines = [(p_qd_fed, COLOR_QD_FED, "With food")]                         # once daily with food
if SHOW_FASTED:                                                               # fasted too, only if switched on (Section 0b)
    qd_outlines.insert(0, (p_qd_fasted, COLOR_QD_FASTED, "Fasted"))            # with the fasted setting on, add the fasted outline first
for p, color, name in qd_outlines:                                            # one outline each
    ax.hist(p * 100, bins=bins, histtype="step", linewidth=LINE_WIDTH, color=color, density=True,   # a histogram: how many values fall in each bin
            label=f"{name}: {p.mean():.0%} ({np.percentile(p, 10):.0%} to {np.percentile(p, 90):.0%})")
ax.axvline(FROZEN_FORECAST.iloc[3, 1], color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE,
           label=f"Frozen forecast ({FROZEN_FORECAST.iloc[3, 1]:.0f}%)")       # frozen forecast, named in the legend
ax.set_xlim(0, 100)                                                           # rates
ax.set_yticks([])                                                             # the height only shows relative frequency
ax.set_xlabel("Plausible week-12 response rate on 400 mg once daily (%)")     # x-axis title
ax.set_title(f"Once daily with food: about {p_qd_fed.mean():.0%}" + (f"; fasted {p_qd_fasted.mean():.0%}" if SHOW_FASTED else ""))   # chart title
ax.legend(loc="upper left")                                                   # which outline is which
plot_source = ("Forecast from this report's response curve (Section 3b), fitted to the 100 mg and 400 mg arms of "
               'Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); once-daily level '
               'from Section 2')   # where the data come from, printed under the chart
show_plot("3.3", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** Most plausible curves put the once-daily rate between about 30% and 60%; 1 curve in 10 gives less than
# 28%, and 1 in 10 more than 62%. The spread is wider than with all three arms, because two arms pin the curve down less
# well than three. The frozen forecast (64%) sits at the top of the range.

# %% [markdown]
# **The forecast beside what was seen.** Plot 3.3a is Plot 1.1a again with two additions: beside each arm's observed count,
# the rate the model gives for that arm (centre, 80% and 95% ranges of plausible rates), and on the right the once-daily
# forecast. The model's points are not measurements: the 100 mg and 400 mg values show how well the curve fits the arms it
# was fitted to, the 300 mg value is what the curve predicts for an arm it did not use, and the once-daily point is the
# forecast.

# %%
# ---- The model's rate for each arm, at that arm's own lesions (one rate per plausible curve) ----------------------------------
arm_model_rate = {arm: response_chance(arm_level[arm], log_volume[arm_of_patient == arm], coef).mean(axis=1) for arm in ARMS}
fit_rows = []                                                                 # one row per arm
for arm, row in zip(ARMS, arm_rows):                                          # observed (1a) against the model
    rates = arm_model_rate[arm] * 100                                         # the model's plausible rates for this arm (%)
    fit_rows.append({"arm": f"{arm} mg BID", "observed": row["responders"], "observed (%)": row["observed (%)"],   # add this row to the list
                     "observed: exact 95% range (%)": f'{row["true rate, 95% range: low (%)"]:.0f} to {row["high (%)"]:.0f}',
                     "model (%)": rates.mean(), "model: 80% range (%)": f"{np.percentile(rates, 10):.0f} to {np.percentile(rates, 90):.0f}",
                     "model: 95% range (%)": f"{np.percentile(rates, 2.5):.0f} to {np.percentile(rates, 97.5):.0f}",
                     "used in the fit": "yes" if arm in FIT_ARMS else "no"})
fit_table = pd.DataFrame(fit_rows).set_index("arm")                           # collect into a table
display(fit_table.round(0))                                                   # show it
assert abs(arm_model_rate[100].mean() * 7 - 2.1) < 0.15 and abs(arm_model_rate[400].mean() * 7 - 3.9) < 0.15   # as in 3b
for arm in ARMS:                                                              # the appendix (A14) types these numbers in
    assert (round(arm_model_rate[arm].mean() * 100), round(np.percentile(arm_model_rate[arm], 10) * 100),   # a check: the run stops here if this is not true
            round(np.percentile(arm_model_rate[arm], 90) * 100)) == MAIN_ARM_MODEL[arm]

# %%
# ---- PLOT 3.3a: Plot 1.1a with the model's rate for each arm and the once-daily forecast -------------------------------------------
plot_legend = ("week-12 response rate in each Part 1 arm: what was observed (filled dot: the count; thick line: the "
               "exact 95% range of true rates that count allows) and what the model gives for that arm at its own "
               "lesion sizes (open diamond: centre; thick line: 80% and thin line: 95% of plausible rates). The model "
               "is fitted to the 100 mg and 400 mg arms only; its 300 mg value is a prediction. On the right, the "
               "forecast for 400 mg once daily with food (open dot), with the same ranges. Dashed: all 20 patients "
               "together.")   # the legend, printed under the chart
# Chart type: paired dots with range lines (observed | model) per arm. Alternatives: a table only (above).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
pooled = week12_response.mean() * 100                                         # all 20 together: 60%
ax.axhline(pooled, color=GREY, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE,
           label=f"all 20: {week12_response.sum()} of 20 ({pooled:.0f}%)")   # the rate of all 20
SHIFT = 0.16                                                                  # observed to the left, model to the right
for x, (arm, row) in enumerate(zip(ARMS, arm_rows)):                          # the three measured arms
    ax.plot([x - SHIFT] * 2, [row["true rate, 95% range: low (%)"], row["high (%)"]], color=COLOR_ARM[arm],
            linewidth=LINE_WIDTH * 2.5, solid_capstyle="round")               # observed: exact 95% range
    ax.plot(x - SHIFT, row["observed (%)"], MARKER, color=COLOR_ARM[arm], markersize=MARKER_SIZE + 3,
            markeredgecolor="white", markeredgewidth=MARKER_EDGE_WIDTH)       # observed rate
    ax.text(x - SHIFT - 0.07, row["observed (%)"], f'seen\n{row["responders"]}', va="center", ha="right",
            fontsize=NOTE_SIZE, color=INK)                                    # the count, left of the dot
    rates = arm_model_rate[arm] * 100                                         # the model's plausible rates for this arm
    ax.plot([x + SHIFT] * 2, np.percentile(rates, [2.5, 97.5]), color=COLOR_ARM[arm], linewidth=THIN_LINE * 2)   # 95%
    ax.plot([x + SHIFT] * 2, np.percentile(rates, [10, 90]), color=COLOR_ARM[arm], linewidth=LINE_WIDTH * 2.5,
            alpha=0.6, solid_capstyle="round")                                # 80%
    ax.plot(x + SHIFT, rates.mean(), "D", color="white", markeredgecolor=COLOR_ARM[arm], markeredgewidth=2,
            markersize=MARKER_SIZE + 2, zorder=3)                             # the model's centre (open: not measured)
    ax.text(x + SHIFT + 0.07, rates.mean(), f"model\n{rates.mean():.0f}%", va="center", ha="left",
            fontsize=NOTE_SIZE, color=INK_SOFT)                               # its value, right of the diamond
ax.axvline(2.6, color=GREY_TONES[2], linewidth=THIN_LINE)                     # arms | forecast
qd_x = 3.15                                                                   # where the forecast sits
ax.plot([qd_x, qd_x], np.percentile(p_qd_fed, [2.5, 97.5]) * 100, color=COLOR_QD_FED, linewidth=THIN_LINE * 2)   # 95%
ax.plot([qd_x, qd_x], np.percentile(p_qd_fed, [10, 90]) * 100, color=COLOR_QD_FED, linewidth=LINE_WIDTH * 2.5,
        solid_capstyle="round", alpha=0.6)                                    # 80%
ax.plot(qd_x, p_qd_fed.mean() * 100, MARKER, color="white", markeredgecolor=COLOR_QD_FED, markeredgewidth=2,
        markersize=MARKER_SIZE + 3, zorder=3)                                 # the central forecast
ax.text(qd_x + 0.08, p_qd_fed.mean() * 100, f"forecast {p_qd_fed.mean():.0%}\n({np.percentile(p_qd_fed, 10):.0%} to "   # a label written on the chart
        f"{np.percentile(p_qd_fed, 90):.0%})", va="center", ha="left", fontsize=NOTE_SIZE, color=COLOR_QD_FED)
ax.plot([], [], MARKER, color=GREY, label="observed (exact 95%)")    # legend keys
ax.plot([], [], "D", color="white", markeredgecolor=GREY, markeredgewidth=2, label="model (80%, 95%)")   # an empty line, only to add a legend entry
ax.set_xticks([0, 1, 2, qd_x])                                                # three arms and the forecast
ax.set_xticklabels([f"{arm} mg BID" for arm in ARMS] + ["400 mg QD\n(forecast)"])   # x-axis tick labels
ax.set_xlim(-0.6, 3.95)                                                       # room for the labels
ax.set_ylim(0, 105)                                                           # response rates
ax.set_ylabel("Week-12 response rate (%)")                                    # y-axis title
ax.set_title(f"Observed against modelled: the curve matches 100 mg and 400 mg, sits below 300 mg, and puts once daily at "
             f"{p_qd_fed.mean():.0%}")                                         # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
ax.legend(loc="upper right", fontsize=NOTE_SIZE)                              # the keys, in the empty corner
plot_source = ("Observed: Sisk et al., ISSVA 2026, slide 7 (per-patient table); model and forecast: this report's response curve (Sections 3b and 3c)")   # where the data come from, printed under the chart
show_plot("3.3a", plot_legend, plot_source)                                                # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** For each arm, the observed count (left) and what the model gives for that arm at its own lesion sizes
# (right). On 100 mg, 2 of 7 were seen and the model gives 30% (80% range 12% to 51%); on 400 mg, 4 of 7 were seen and
# the model gives 56% (34% to 77%): the curve fits the two arms it uses. On 300 mg, which the curve does not use, it
# predicts 60% (38% to 77%) at that arm's small lesions, well below the 6 of 6 seen; the observed range (54% to 100%) and
# the model's 80% range overlap only between 54% and 77%.
# The forecast (45%) sits between the 100 mg and 400 mg arms, below the 300 mg arm's 6 of 6 and below the 60% of all 20
# patients. The model's ranges are narrower than the observed ones, because the curve pools all 14 patients of the two
# fitted arms and their lesion sizes instead of reading one arm's count alone. The two kinds of range answer different
# questions: the observed one is an exact 95% confidence interval from the count alone; the model's is the spread of the
# arm's true rate across the weighted candidate curves. Appendix Section A14 shows how each is calculated, checks how often
# the exact range holds the true rate, and gives the counts the model expects in each arm (6 of 6 on 300 mg has about a
# 6% chance under the model).

# %% [markdown]
# **Why the model puts 300 mg above 400 mg in Plot 3.3a.** Each arm's model rate is read at that arm's own lesions. The
# 300 mg arm's lesions were much smaller (median 0.2 L against 0.9 L), and the model gives small lesions a higher chance;
# that outweighs the 400 mg arm's somewhat higher blood level (5,530 against 4,616 ng/mL as taken). At the same lesions
# the order turns round, as the cell below shows: 300 mg about 50%, 400 mg about 53% at the dose as taken and 58% at full
# dose. Appendix Section A15 maps both effects at once.

# %%
# ---- 300 mg and 400 mg BID at the same lesions (the 14 of the fitted arms) --------------------------------------------------------
same_300 = response_chance(arm_level[300], forecast_volume, coef).mean(axis=1)   # 300 mg, one rate per curve
same_400_taken = response_chance(arm_level[400], forecast_volume, coef).mean(axis=1)   # 400 mg at the dose as taken
same_400_full = response_chance(bid_day[400].mean(), forecast_volume, coef).mean(axis=1)   # 400 mg at full dose
print(f"At the same 14 lesions: 300 mg BID {same_300.mean():.0%}; 400 mg BID {same_400_taken.mean():.0%} as taken, "
      f"{same_400_full.mean():.0%} at full dose")                         # show the result as a sentence
assert (round(same_300.mean() * 100), round(same_400_taken.mean() * 100), round(same_400_full.mean() * 100)) == (50, 53, 58)   # the numbers in the text
median_size = patients.groupby("dose_BID")["baseline_L"].median()               # median lesion volume per arm (L)
assert (median_size[300], median_size[400]) == (0.2, 0.9)                     # the medians in the text

# %% [markdown]
# ### 3d. How many responders if 10 once-daily patients are scanned?
#
# Relay will show only a small once-daily group at ASH, mostly with one scan each (a broker note expects about 10). Even if
# the true rate were known, 10 patients would scatter around it. With a true rate of 60%, 6 of 10 is the single most likely
# count, but anything from 4 to 8 is common. The count below takes both sources of chance into account: first a true rate
# from 3c, then a count of 10 patients around it.

# %% [markdown]
# **How the numbers here are made.** For each of the 20,000 plausible curves, the once-daily rate from 3c is taken as the
# true rate, and 10 patients are drawn around it: each responds with that chance (the luck of the draw, a binomial
# count). The bars count how often each result comes up over the 20,000 draws. The 80% range of the count is the middle
# 80% of those results, and "a count of 3 or more comes up 83% of the time" is the share of draws with 3 or more. Both the
# true rate and the luck vary from draw to draw, so this range is wider than the range of the rate alone.

# %%
qd_of_10 = rng.binomial(10, p_qd_fed)                                         # responders out of 10, one per plausible rate
print(f"Out of 10: {qd_of_10.mean():.1f} expected (80% range {np.percentile(qd_of_10, 10):.0f} to {np.percentile(qd_of_10, 90):.0f}); "   # show the result as a sentence
      f"chance of 3 or more {np.mean(qd_of_10 >= 3):.0%}, 6 or more {np.mean(qd_of_10 >= 6):.0%}")

# %%
# ---- PLOT 3.4: once-daily responders out of 10 --------------------------------------------------------------------------------
plot_legend = ("one bar per possible count of responders among 10 once-daily patients at their first scan; its "
               "height is how often that count comes up over the 20,000 draws (a plausible rate, then 10 patients "
               "drawn around it). The dashed lines mark 3 of 10 (a broker's 30% signal bar) and 6 of 10 (60%, the "
               "Part 1 rate).")   # the legend, printed under the chart
# Chart type: bars of a count distribution. Alternatives: a cumulative "at least k" curve.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(np.arange(11), [np.mean(qd_of_10 == k) * 100 for k in range(11)], width=BAR_SIZE, color=COLOR_QD_FED)   # share of draws
for threshold, label in [(3, "3 of 10"), (6, "6 of 10")]:                     # the two bars investors use
    ax.axvline(threshold - 0.5, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # a vertical reference line
    ax.text(threshold - 0.4, ax.get_ylim()[1] * 0.92, f"{threshold} or more \u2192", color=INK_SOFT, fontsize=NOTE_SIZE, ha="left")   # the line is the edge of 'or more'
ax.set_xticks(np.arange(11))                                                  # every count
ax.set_xlabel("Responders among 10 once-daily patients at the first scan")    # x-axis title
ax.set_ylabel("Share of draws (%)")                                           # y-axis title
ax.set_title(f"Once daily: {np.mean(qd_of_10 >= 6):.0%} chance of 6 or more responders out of 10")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
plot_source = ("Forecast of Section 3c (this report's response curve (Section 3b), fitted to the 100 mg and 400 mg "
               'arms of Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table)) with the '
               'luck of the draw for 10 patients')   # where the data come from, printed under the chart
show_plot("3.4", plot_legend, plot_source)                                                              # draw the chart (and save a copy)
# %% [markdown]
# **What it shows.** About 4.5 responders out of 10 are expected, and 80% of the time the count is between 2 and 7. A count
# of 3 or more comes up 83% of the time, and 6 or more 31% of the time. So a result of 6 out of 10 would be good news
# against this forecast, and 3 or 4 out of 10 would not be a surprise. Section 3h turns this into a guide for reading the
# ASH number.

# %% [markdown]
# ### 3e. Response against daily AUC
#
# **Why this part.** Relay's management says that AUC drives efficacy. This part shows that the forecast of 3c is
# already the forecast of that view, so the two cannot disagree.
#
# If efficacy is driven by AUC, the right input for the yes/no model is each arm's **AUC over 24 hours as taken**: about
# 41,700, 110,800 and 132,700 ng.h/mL for 100, 300 and 400 mg twice daily. Section 3b used the daily average instead.
#
# **Toy example: changing units does not change the fit.** Take toy example 2 of 3a (levels 1, 2 and 4) and multiply
# every level by 24, as AUC does. On a log scale every patient moves by the same amount, log 24. The model's first step,
# centring each input on its average and dividing by its spread, removes any shift that is the same for everyone. The
# scaled inputs are identical, so every candidate curve gets the same weight and every forecast is the same.
#
# The code refits the model of 3b on daily AUC and checks that nothing changes. The chart then shows the response curve
# in AUC units, which is how management frames it.

# %% [markdown]
# **How the numbers here are made.** As in 3b: the yes/no model weighs all 68,921 candidate curves by how well they
# explain who responded, the forecast is worked out once for each of 20,000 curves drawn by weight, and the 80% range (or
# band) is the middle 80% of those values. Only the blood-level input changes, from the daily average to the daily AUC.
# The curve is drawn for a lesion of typical size: the geometric mean of the 14 lesions of the 100 mg and 400 mg arms.

# %%
# ---- Toy: scaled log levels before and after multiplying by 24 --------------------------------------------------------------
toy_levels_3 = np.array([1.0, 2.0, 4.0])                                      # the three toy levels of 3a
toy_scaled_level = (np.log(toy_levels_3) - np.log(toy_levels_3).mean()) / np.log(toy_levels_3).std()   # as the model scales them
toy_scaled_auc = (np.log(toy_levels_3 * 24) - np.log(toy_levels_3 * 24).mean()) / np.log(toy_levels_3 * 24).std()   # the same x 24
print("Toy: scaled log level", np.round(toy_scaled_level, 3), "| scaled log AUC", np.round(toy_scaled_auc, 3))   # show the toy's result

# ---- The model of 3b, refitted on daily AUC as taken -----------------------------------------------------------------------------
arm_auc = {arm: (bid_day[arm] * DOSE_TAKEN[arm]).sum() * DT for arm in ARMS}  # AUC over 24 h as taken, per arm (ng.h/mL)
inputs_auc = np.column_stack([np.log([arm_auc[arm] for arm in arm_of_patient]), log_volume])   # log AUC and log lesion volume
centre_auc, spread_auc = inputs_auc.mean(axis=0), inputs_auc.std(axis=0)      # centre and spread, as in 3b
X_auc = np.column_stack([np.ones(N_KNOWN), (inputs_auc - centre_auc) / spread_auc])   # a 1, then the two scaled inputs
weight_auc = fit_yes_no(X_auc[in_fit], week12_response[in_fit], grid_three)                   # weigh every (a, b, c) on the same grid
print(f"Largest change in any patient's scaled input: {np.abs(X_auc - X_response).max():.1e}")   # should be about zero: AUC is 24 x the average level
print(f"Largest change in any candidate curve's weight: {np.abs(weight_auc - response_weight).max():.1e}")   # ... so the fit is the same


def response_chance_auc(auc, log10_volumes, coefficients):                     # a small function, used below (what it does is in the next line)
    """The S-curve of 3b, read off at a daily AUC (ng.h/mL) instead of an average level. One row per coefficient set."""
    scaled_auc = (np.log(auc) - centre_auc[0]) / spread_auc[0]                # the AUC on the fitted scale
    scaled_size = (np.atleast_1d(log10_volumes) - centre_auc[1]) / spread_auc[1]   # the volumes on the fitted scale
    linear = coefficients[:, [0]] + coefficients[:, [1]] * scaled_auc + coefficients[:, [2]] * scaled_size[None, :]   # each candidate curve's score (before the S-curve)
    return 1 / (1 + np.exp(-linear))                                          # the S-curve


# ---- Same weights, so the plausible curves drawn in 3b (coef) serve for AUC too ---------------------------------------------------
qd_fed_auc = qd_fed.sum() * DT                                                # daily AUC on once daily with food (ng.h/mL)
qd_fasted_auc = qd_fasted.sum() * DT                                          # and fasted
p_qd_fed_auc = response_chance_auc(qd_fed_auc, forecast_volume, coef).mean(axis=1)   # one plausible rate per curve
p_qd_fasted_auc = response_chance_auc(qd_fasted_auc, forecast_volume, coef).mean(axis=1)   # fasted, per curve, averaged over the 14 lesions
print(f"Once daily with food: {p_qd_fed_auc.mean():.1%} from daily AUC, {p_qd_fed.mean():.1%} from the daily average (3c)")   # show the result as a sentence
print(f"Once daily fasted:    {p_qd_fasted_auc.mean():.1%} from daily AUC, {p_qd_fasted.mean():.1%} from the daily average (3c)")   # show the result as a sentence

# %%
# ---- PLOT 3.5: chance of a week-12 response against daily AUC -----------------------------------------------------------------------
plot_legend = ("the curve of Plot 3.2 with the daily AUC as taken on the horizontal axis (log scale) instead of the "
               "average level: the fitted curve for a lesion of typical size, the grey band with the middle 80% of "
               "plausible curves, the arms' observed rates (dots) at their AUC, and 400 mg once daily with food "
               "(teal line). The dashed line is one IC80 day, a level held at IC80 for 24 hours. The forecast is the "
               "same as in Plot 3.2.")   # the legend, printed under the chart
# Chart type: a line with a band, dots and reference lines. Alternatives: 50 thin plausible curves instead of a band.
auc_axis = np.exp(np.linspace(np.log(30000), np.log(190000), 60))             # daily AUCs to draw over (ng.h/mL)
auc_curves = np.column_stack([response_chance_auc(a, np.array([centre_auc[1]]), coef)[:, 0] for a in auc_axis])   # draws x AUCs
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.fill_between(auc_axis / 1000, np.percentile(auc_curves, 10, axis=0) * 100, np.percentile(auc_curves, 90, axis=0) * 100,
                color=COLOR_MODEL, alpha=BAND_ALPHA, linewidth=0, label="80% of plausible curves")   # the band
ax.plot(auc_axis / 1000, auc_curves.mean(axis=0) * 100, color=COLOR_MODEL, label="Yes/no model on daily AUC (typical lesion)")   # the curve
for arm in ARMS:                                                              # the observed rates
    r, n = by_arm[arm]                                                        # responders and patients
    ax.plot(arm_auc[arm] / 1000, r / n * 100, MARKER, color=COLOR_ARM[arm], markersize=MARKER_SIZE + 2, label=f"{arm} mg BID: {r} of {n}")   # draw a line or dots
qd_marks = [(qd_fed_auc, COLOR_QD_FED, "QD fed")]                             # once daily with food
if SHOW_FASTED:                                                               # fasted too, only if switched on (Section 0b)
    qd_marks.insert(0, (qd_fasted_auc, COLOR_QD_FASTED, "QD fasted"))          # with the fasted setting on, add the fasted mark first
for auc, color, name in qd_marks:                                             # once daily
    ax.axvline(auc / 1000, color=color, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # a vertical reference line
    ax.text(auc / 1000 * 1.02, 3, name, color=color, fontsize=NOTE_SIZE)       # a label written on the chart
ax.axvline(IC80_DAY / 1000, color=INK, linestyle=":", linewidth=THIN_LINE, label="One IC80 day")   # reference
ax.set_xscale("log")                                                          # the model works on log AUC
ax.set_xlim(30, 250)                                                          # room on the right for the legend
ax.set_xticks([40, 60, 80, 100, 140, 180, 240])                               # readable ticks
ax.set_xticklabels(["40", "60", "80", "100", "140", "180", "240"])            # as plain numbers
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_ylim(0, 105)                                                           # chances
ax.set_xlabel("Daily AUC as taken (thousand ng.h/mL, log scale)")             # x-axis title
ax.set_ylabel("Chance of a week-12 response (%)")                             # y-axis title
ax.set_title(f"In AUC units: once daily with food at about {p_qd_fed_auc.mean():.0%}")   # chart title
ax.legend(loc="lower right", fontsize=NOTE_SIZE)                              # which mark is which
plot_source = ("this report's response curve (Section 3b), fitted to the 100 mg and 400 mg arms of Sisk et al., "
               'ISSVA 2026, late-breaking presentation, slide 7 (per-patient table), refitted with daily AUC '
               '(Section 2g)')   # where the data come from, printed under the chart
show_plot("3.5", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### 3f. Why management's AUC view matters: AUC against trough and peak
#
# **Why this part.** It is not known which feature of the blood-level curve drives response. Once daily has a bigger
# daily swing than twice daily, so the answer could move its forecast. This part measures by how much.
#
# **Toy example: the same AUC, a different shape.** Two regimens both average 3,000 ng/mL, so both have an AUC of
# 72,000 ng.h/mL. One is flat at 3,000 all day; the other swings between 2,400 and 3,600. A drug whose effect follows
# AUC treats them alike. If the effect followed the **trough** (the lowest level of the day), the flat regimen would win;
# if it followed the **peak**, the swinging one would.
#
# Once daily is the swinging regimen here: its peak is 1.40 times its trough, against 1.15 to 1.25 on the twice-daily
# arms. The 20 patients cannot say which measure drives response, because the three arms come in the same order on all of
# them (100 < 300 < 400 mg). The measures differ only in where they place once daily. So the model is refitted three
# times, on daily AUC (management's view), on the trough and on the peak, and once daily with food is read off each.
# (These refits use their own random numbers, so nothing else in the notebook moves.)

# %% [markdown]
# **How the numbers here are made.** The model of 3b is fitted again with each measure in turn (daily AUC, trough, peak)
# as its blood-level input. Each fit weighs the same 68,921 candidate curves by how well they explain who responded. The
# forecast for once daily is the average over the plausible curves of that fit, and its 80% range is the middle 80% of
# them.

# %%
# ---- Toy: same AUC, different trough and peak -------------------------------------------------------------------------------------
toy_hours_24 = np.arange(0, 24, 0.05)                                         # a day in 3-minute steps
toy_flat = np.full(len(toy_hours_24), 3000.0)                                 # flat at 3,000
toy_swing = 3000 + 600 * np.cos(2 * np.pi * toy_hours_24 / 24)                # swings between 2,400 and 3,600
for name, level in [("flat", toy_flat), ("swinging", toy_swing)]:             # compare the two
    print(f"Toy, {name}: AUC {level.sum() * 0.05:,.0f}, trough {level.min():,.0f}, peak {level.max():,.0f}")   # show the toy's result

# ---- Refit on each measure, and read off once daily with food ---------------------------------------------------------------------
rng_measures = np.random.default_rng(3)                                       # own random numbers (the main stream is untouched)
arm_measure = {                                                               # measure -> value per arm, as taken
    "Daily AUC (management)": {arm: (bid_day[arm] * DOSE_TAKEN[arm]).sum() * DT for arm in ARMS},
    "Trough": {arm: (bid_day[arm] * DOSE_TAKEN[arm]).min() for arm in ARMS},
    "Peak": {arm: (bid_day[arm] * DOSE_TAKEN[arm]).max() for arm in ARMS},
}
qd_measure = {"Daily AUC (management)": qd_fed.sum() * DT, "Trough": qd_fed.min(), "Peak": qd_fed.max()}   # once daily with food
measure_rows = []                                                             # one row per measure
p_qd_by_measure = {}                                                          # measure -> plausible once-daily rates
for measure, per_arm in arm_measure.items():                                  # each measure in turn
    measure_inputs = np.column_stack([np.log([per_arm[arm] for arm in arm_of_patient]), log_volume])   # log measure, log volume
    m_centre, m_spread = measure_inputs.mean(axis=0), measure_inputs.std(axis=0)   # centre and spread
    X_measure = np.column_stack([np.ones(N_KNOWN), (measure_inputs - m_centre) / m_spread])   # a 1, then the scaled inputs
    m_weight = fit_yes_no(X_measure[in_fit], week12_response[in_fit], grid_three)   # weigh every candidate (the 14 patients)
    if measure == "Daily AUC (management)":                                   # same weights as 3b (shown in 3e) ...
        m_coef = coef                                                         # ... so reuse the curves drawn there
    else:                                                                      # otherwise: the trough-driven model
        m_coef = grid_three[rng_measures.choice(len(grid_three), size=N_DRAWS, p=m_weight)]   # draw plausible curves
    scaled_qd_measure = (np.log(qd_measure[measure]) - m_centre[0]) / m_spread[0]   # once daily on this measure's scale
    scaled_sizes = (forecast_volume - m_centre[1]) / m_spread[1]              # the 14 lesion sizes of 3c
    chance = 1 / (1 + np.exp(-(m_coef[:, [0]] + m_coef[:, [1]] * scaled_qd_measure + m_coef[:, [2]] * scaled_sizes[None, :])))   # each curve's chance at once daily, for each lesion
    p_qd_by_measure[measure] = chance.mean(axis=1)                            # one plausible rate per curve
    position = (qd_measure[measure] - per_arm[100]) / (per_arm[300] - per_arm[100]) * 100   # where once daily sits, 100 -> 300 mg
    measure_rows.append({"measure": measure, "100 mg BID": per_arm[100], "400 mg QD fed": qd_measure[measure],   # add this row to the list
                         "300 mg BID": per_arm[300], "QD: % of the way from 100 to 300 mg BID": position,
                         "QD fed response (%)": p_qd_by_measure[measure].mean() * 100,
                         "10th percentile": np.percentile(p_qd_by_measure[measure], 10) * 100,
                         "90th percentile": np.percentile(p_qd_by_measure[measure], 90) * 100})
measure_table = pd.DataFrame(measure_rows).set_index("measure")               # collect into a table
display(measure_table.round(1))                                               # show it
trough_cost = (p_qd_by_measure["Trough"].mean() - p_qd_by_measure["Daily AUC (management)"].mean()) * 100   # points
print(f"If response followed the trough instead of AUC, the once-daily forecast would move by {trough_cost:+.1f} points")   # show the result as a sentence

# %%
# ---- PLOT 3.6: the once-daily forecast under each assumed driver of response -------------------------------------------------------------
plot_legend = ("one row per assumed driver of response: the daily AUC (management's view), the trough (lowest level "
               "of the day) or the peak (highest level). The dot is the once-daily (with food) week-12 forecast "
               "under that driver, and the line is its 80% range (the middle 80% of the plausible curves of that "
               "fit). The label gives the forecast and its range.")   # the legend, printed under the chart
# Chart type: a dot-and-range plot. Alternatives: three overlaid histograms (as in Plot 3.3).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 0.8))                 # one chart, a little shorter (three rows)
measure_names = list(arm_measure)                                             # the three measures
rows_y = np.arange(len(measure_names))[::-1]                                  # first measure at the top
measure_color = {"Daily AUC (management)": COLOR_QD_FED, "Trough": GREY, "Peak": GREY}   # management's view stands out
for y, measure in zip(rows_y, measure_names):                                 # one row per measure
    row = measure_table.loc[measure]                                          # its numbers
    ax.hlines(y, row["10th percentile"], row["90th percentile"], color=measure_color[measure], linewidth=LINE_WIDTH * 2, alpha=0.5)   # horizontal line(s): a range
    ax.plot(row["QD fed response (%)"], y, MARKER, color=measure_color[measure], markersize=MARKER_SIZE + 3)   # draw a line or dots
    ax.text(row["90th percentile"] + 1.5, y, f"{row['QD fed response (%)']:.0f}% ({row['10th percentile']:.0f} to {row['90th percentile']:.0f})",
            va="center", color=INK, fontsize=NOTE_SIZE)                       # the values
ax.axvline(FROZEN_FORECAST.iloc[3, 1], color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE,
           label=f"Frozen forecast ({FROZEN_FORECAST.iloc[3, 1]:.0f}%)")       # for reference
ax.set_yticks(rows_y)                                                         # one row per measure
ax.set_yticklabels([f"Response follows: {m}" for m in measure_names])         # row names
ax.set_xlim(10, 100)                                                          # rates
ax.set_ylim(-0.7, len(measure_names) - 0.3)                                   # a little room around the rows
ax.set_xlabel("Week-12 response forecast, 400 mg once daily with food (%)")   # x-axis title
ax.set_title(f"AUC view: {p_qd_by_measure['Daily AUC (management)'].mean():.0%}; if the trough mattered, "
             f"{p_qd_by_measure['Trough'].mean():.0%}")                       # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower right", fontsize=NOTE_SIZE)                              # the reference line
plot_source = ("this report's response curve (Section 3b), fitted to the 100 mg and 400 mg arms of Sisk et al., "
               'ISSVA 2026, late-breaking presentation, slide 7 (per-patient table), refitted with daily AUC, trough '
               'and peak (Sections 2c and 2g)')   # where the data come from, printed under the chart
show_plot("3.6", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### 3g. Under an AUC driver, missed doses count in full
#
# **Why this part.** The forecast assumes that once-daily patients take every dose. Real patients miss doses or have
# their dose cut. This part shows what that costs.
#
# **Toy example.** Over 12 weeks a patient prescribed 84 daily doses who takes 76 of them (90%) receives 90% of the AUC.
# With a long half-life one missed dose barely dents the next day's level, but over the 12 weeks the total is still 90%.
# If response follows AUC, what matters is how much drug was taken.
#
# The forecast assumes once-daily patients take their full dose (setting `DOSE_TAKEN_QD`), as patients on 100 mg and
# 300 mg twice daily did (medians 100% and 99%; Section 5a explains what a median can hide). Patients on 400 mg twice
# daily took 77%. The chart shows the forecast
# for shares from 60% to 100%: the cost of missed doses and of dose reductions, if they happen.

# %% [markdown]
# **How the numbers here are made.** The plausible curves of 3e (AUC as the input) are kept. For each share of doses
# taken, once daily's daily AUC is lowered in the same proportion and the forecast is worked out once for each curve. The
# line is the average over the curves, and the band is the middle 80% of them.

# %%
# ---- Toy: share of doses taken = share of the AUC ---------------------------------------------------------------------------------------
print(f"Toy: 76 of 84 doses = {76 / 84:.0%} of the doses = {76 / 84:.0%} of the AUC")

# ---- The once-daily forecast at each share of the dose taken ------------------------------------------------------------------------------
qd_full_auc = qd_fed_auc / DOSE_TAKEN_QD                                      # once daily with food, every dose taken
share_taken = np.linspace(0.6, 1.0, 41)                                       # shares of the dose taken, 60% to 100%
p_by_share = np.array([response_chance_auc(qd_full_auc * s, forecast_volume, coef).mean(axis=1) for s in share_taken])   # shares x curves
share_cost = (p_by_share[-1].mean() - p_by_share[share_taken.round(2) == 0.9][0].mean()) * 100   # points lost from 100% to 90%
for s in [1.0, 0.9, 0.8, DOSE_TAKEN[400]]:                                    # a few shares, including the 400 mg BID arm's 77%
    p = response_chance_auc(qd_full_auc * s, forecast_volume, coef).mean(axis=1)   # plausible rates at that share
    print(f"Once daily with food, {s:.0%} of doses taken: daily AUC {qd_full_auc * s:,.0f}, response {p.mean():.0%} "   # show the result as a sentence
          f"({np.percentile(p, 10):.0%} to {np.percentile(p, 90):.0%})")
print(f"Each 10% of doses missed costs about {share_cost:.1f} points of response")   # show the result as a sentence

# %%
# ---- PLOT 3.7: the once-daily forecast against the share of the dose taken ---------------------------------------------------------------------
plot_legend = ("the week-12 response forecast for 400 mg once daily with food (line) if patients take only the share "
               "of their dose on the horizontal axis, from 60% to 100%, with the band holding the middle 80% of "
               "plausible rates. Marked: full dose (the forecast, at the right) and 77% (what the 400 mg twice-daily "
               "patients took).")   # the legend, printed under the chart
# Chart type: a line with a band. Alternatives: a table at a few shares (printed above).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.fill_between(share_taken * 100, np.percentile(p_by_share, 10, axis=1) * 100, np.percentile(p_by_share, 90, axis=1) * 100,
                color=COLOR_QD_FED, alpha=BAND_ALPHA, linewidth=0, label="80% of plausible rates")   # the band
ax.plot(share_taken * 100, p_by_share.mean(axis=1) * 100, color=COLOR_QD_FED, label="Forecast")   # the line
for s, label in [(1.0, "full dose"), (DOSE_TAKEN[400], "77%, as on 400 mg BID")]:   # two marked shares
    k = np.argmin(np.abs(share_taken - s))                                    # nearest share on the axis
    ax.plot(share_taken[k] * 100, p_by_share[k].mean() * 100, MARKER, color=COLOR_QD_FED, markersize=MARKER_SIZE + 2)   # draw a line or dots
    ax.text(share_taken[k] * 100 - 1, p_by_share[k].mean() * 100 + 4, f"{label}: {p_by_share[k].mean():.0%}",   # a label written on the chart
            ha="right" if s == 1.0 else "center", color=INK, fontsize=NOTE_SIZE)
ax.set_xlim(58, 102)                                                          # shares
ax.set_ylim(0, 90)                                                            # rates
ax.set_xlabel("Share of the once-daily dose taken (%)")                       # x-axis title
ax.set_ylabel("Week-12 response forecast (%)")                                # y-axis title
ax.set_title(f"Under an AUC driver, each 10% of doses missed costs about {share_cost:.0f} points")   # chart title
ax.legend(loc="lower right", fontsize=NOTE_SIZE)                              # which is which
plot_source = ("this report's response curve (Section 3b), fitted to the 100 mg and 400 mg arms of Sisk et al., "
               'ISSVA 2026, late-breaking presentation, slide 7 (per-patient table), refitted with daily AUC '
               '(Section 3e); doses taken from Relay, May 2026 update, slide 16 (side effects, dose reductions, dose '
               'intensity)')   # where the data come from, printed under the chart
show_plot("3.7", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading it.**
#
# * **Management's AUC view is the model already used.** Refitted on daily AUC, the model gives exactly the forecast of
#   3c (about 45% with food, 37% fasted): the daily average is AUC / 24, so the two are one input in different units.
# * **The choice of driver matters a little for once daily, because its curve is less flat.** On the trough, once
#   daily sits only half of the way from 100 to 300 mg BID (against two thirds on AUC) and its forecast drops by about 2
#   points; on the peak it rises by about 1. Management's AUC view is the middle case, and it is the one the patients
#   cannot contradict.
# * **Doses taken matter in proportion.** Under an AUC driver, every 10% of doses missed costs about 2 points of
#   response. If once-daily patients took 77% of their doses, as on 400 mg BID, the forecast would fall to about 40%.
#   So the once-daily read-out should be judged together with its dose intensity.
#
# **What 3e to 3g showed.** The forecast does not depend on how exposure is written: AUC and the average level give the
# same answer. If the trough drove response, the forecast would be about 2 points lower (about 42%); if the peak drove
# it, about 1 point higher. Missed doses matter more: each 10% of doses missed costs about 2 points.
# %% [markdown]
# ### 3h. Shorter follow-up on once daily: what the data cut will show
#
# **Why this part.** The forecast of 3c is a chance per patient. What Relay shows at ASH is a count, among few patients,
# with short follow-up. To judge the ASH number fairly, we must know what range of counts the forecast allows.
#
# The once-daily patients at ASH will have been followed for about as long as the Part 1 patients were at the May update
# (median about 14 weeks, roughly 3.2 months), and much less than Part 1 will have been by ASH. Relay says most will have had **one scan**. What does that change?
#
# **Toy example: follow-up changes how many scans, not the first-scan rate.** Suppose 60% of patients respond at their
# first scan (week 12), and a quarter of the rest respond by the second (week 24). With everyone past week 24, the share
# that has *ever* responded is 60% + 25% x 40% = 70%. With follow-up too short for a second scan, it is 60%: the
# late responders have not had time to show up. And patients who have not reached week 12 have no scan at all; if they
# were counted as non-responders, the rate would fall further, in proportion to how many are not yet scanned.
#
# So follow-up acts in three ways, and the model treats each one:
#
# 1. **The first-scan chance itself is unchanged.** The forecast of 3c is a week-12 chance, fitted to week-12 scans.
#    The May 60% was a first-scan rate too: all 12 of the 20 responders had responded at week 12 (no patient's first
#    response came later by the 15 April cutoff). Once-daily patients with one scan are compared like with like.
# 2. **Fewer patients have a scan,** so the observed rate is noisier. Relay counts as "efficacy evaluable" only patients
#    who reached the 12-week scan (Morgan Stanley, September 2026).
# 3. **No time for slow responders.** Part 1 at ASH will be read with up to three scans per patient (ever responded),
#    once daily mostly with one. Part 1's headline will therefore look higher than once daily's for reasons of timing,
#    not drug.
#
# The code simulates the once-daily cohort at the data cut: the cohort opens on a day in `QD_START_RANGE` and enrols
# `QD_PER_MONTH` patients a month at random times; the cut falls on a day in `CUT_DATES` (as in Section 4); a patient is evaluable if she has passed week 12 by the cut and the scan is done (`P_SCAN_DONE`). Each simulated
# cohort takes one plausible response chance from 3c. These simulations use their own random numbers, so nothing else
# in the notebook moves.

# %%
show_source("transcript_jefferies_2026-11_p5_followup_14_weeks.jpg", "Jefferies conference, November 2026, transcripts p. 5: median follow-up of 14 weeks in May")   # screenshot of the source

# %%
show_source("transcript_jefferies_2026-11_p5_qd_one_scan.jpg", "Jefferies conference, November 2026, transcripts p. 5: most once-daily patients with one scan")   # screenshot of the source

# %%
show_source("transcript_morganstanley_2026-09_p23_evaluable_12_weeks.jpg", "Morgan Stanley conference, 16 September 2026, transcripts p. 23 (00:24:25): evaluable = reached the 12-week scan; 'wherever we do the data cut', no date given")   # screenshot of the source

# %%
show_source("transcript_issva_2026-05-19_cutoff_15_april.jpg", "ISSVA call, 19 May 2026: the May data have a cutoff of 15 April 2026, 34 days before the release")   # screenshot of the source

# %%
show_source("transcript_issva_2026-05-19_expansion_enrolling.jpg", "ISSVA call, 19 May 2026: patients are enrolling at both expansion doses (400 mg once daily, 300 mg twice daily)")   # screenshot of the source

# %%
show_source("transcript_jefferies_2026-06-03_expansions_started.jpg", "Jefferies conference, 3 June 2026 (00:27:27): the expansions started a month or two earlier")   # screenshot of the source

# %%
show_source("transcript_morganstanley_2026-09-16_expansions_opened_qd_prioritised.jpg", "Morgan Stanley conference, 16 September 2026 (00:22:14): expansions opened around the May disclosure; once daily prioritised")   # screenshot of the source

# %% [markdown]
# **Where "about 14 scanned" comes from.** Relay has not said how many once-daily patients it has enrolled, so this
# number rests on three assumptions (Section 0b), each written in a setting:
#
# 1. **The cohort opened between mid-April and mid-May 2026** (`QD_START_RANGE`; middle 1 May, `QD_START`). Part 1 was
#    full by the 15 April cutoff. On 19 May both expansion doses were already enrolling; on 3 June management said the
#    expansions had started "a couple of months ago or a month or so ago"; and in September it said they opened around
#    the May disclosure and that once daily is being prioritised (screenshots above). A footnote in the May investor
#    deck said the once-daily cohort was yet to start; it is read here as left over from an older slide.
# 2. **About 4 once-daily patients join each month** (`QD_PER_MONTH`). A broker note put enrolment across the expansion at
#    6 or more a month, about two thirds of them on once daily, and management says it is prioritising once daily.
# 3. **The data cut falls between 27 October and 24 November** (`CUT_DATES`; middle 10 November). In May the data cut
#    (15 April) came 34 days before the release (19 May); the same gap before the 14 December talk gives 10 November,
#    give or take two weeks. Relay has not given the date: in September management said only "wherever we do the data
#    cut" (screenshot above), and in November that the patients will have much longer follow-up than in May.
#
# A patient can only have had a first scan if they started at least 12 weeks before the cut. With an opening on 1 May
# and a cut on 10 November, the cohort has been open about 6.3 months, so about 4 x 6.3 = 25 patients have joined; but
# only those who joined in its first 3.6 months (6.3 months minus 12 weeks) can have been scanned: about 4 x 3.6 = 14, a
# little less (13.6) after the 5% of scans that are missed or unreadable. The table below shows how this count moves
# with the enrolment rate and the date of the cut. A broker note of 27 October expected about 10 once-daily patients
# with a scan at ASH, below this count but inside its range. It is still the least certain input of this section; if
# Relay states the number of evaluable patients, Plot 3.11 should be read with that number instead.

# %%
# ---- How many once-daily patients are scanned by the cut: the simple arithmetic, by enrolment rate and cut date -------------
opened = pd.Timestamp(QD_START)                                               # the day the cohort opened (assumed)
scan_rows = []                                                                 # start an empty list: one entry per row of the table
for per_month in [3, 4, 6]:                                                   # once-daily patients joining per month
    row = {"patients a month": per_month}                                      # a new table row for this enrolment rate
    for cut_name, cut_day in [("cut 27 Oct", CUT_DATES[0]), ("cut 10 Nov", "2026-11-10"), ("cut 24 Nov", CUT_DATES[1])]:   # three possible dates of the data cut
        open_days = (pd.Timestamp(cut_day) - opened).days                     # days the cohort has been open at the cut
        window = max(open_days - FIRST_SCAN_WEEKS * 7, 0)                     # days in which a patient could start and still be scanned
        row[f"enrolled, {cut_name}"] = per_month * open_days / 30.44          # patients enrolled by the cut
        row[f"scanned, {cut_name}"] = per_month * window / 30.44 * P_SCAN_DONE   # patients with a week-12 scan by the cut
    scan_rows.append(row)                                                      # add this row to the list
scan_table = pd.DataFrame(scan_rows).set_index("patients a month")             # collect into a table
display(scan_table.round(1))                                                  # show it
assert 12 < scan_table.loc[4, "scanned, cut 10 Nov"] < 15                     # the base case: about 14

# %% [markdown]
# **How the numbers here are made.** The count at the data cut is a simulation with one simulated world for each of the
# 20,000 plausible once-daily rates of 3c. In each world: the cohort opens on a random day between 15 April and 15 May;
# the data cut falls on a random day between 27 October and 24 November; the number of patients enrolled by then is drawn around 4 a month (a Poisson count, which allows for
# months with more or fewer patients); each patient starts on a random day; a patient counts as evaluable if they have
# passed week 12 and the scan was done (95% chance); and each evaluable patient responds with that world's rate (the luck
# of the draw). Each number below is the average over the worlds; its 80% range is the middle 80% of the worlds.

# %%
# ---- Toy example in code ------------------------------------------------------------------------------------------------------------
toy_first, toy_late = 0.60, 0.25                                              # first-scan rate; share of the rest responding by week 24
print(f"Toy: ever responded with two scans {toy_first + toy_late * (1 - toy_first):.0%}; with one scan {toy_first:.0%}; "   # show the toy's result
      f"with one scan, counting 3 of 10 not yet scanned as non-responders {toy_first * 0.7:.0%}")

# ---- The once-daily cohort at the data cut, simulated once per plausible response chance ------------------------------------------------
rng_followup = np.random.default_rng(16)                                      # own random numbers (the main stream is untouched)
n_cohorts = len(p_qd_fed)                                                     # one simulated cohort per plausible rate from 3c
first_open = (pd.Timestamp(QD_START_RANGE[0]) - pd.Timestamp(MAY_CUT)).days   # earliest opening, in days after the May cut (0)
last_open = (pd.Timestamp(QD_START_RANGE[1]) - pd.Timestamp(MAY_CUT)).days    # latest opening, in days after the May cut (30)
opened_day = rng_followup.uniform(first_open, last_open, n_cohorts)          # each simulated cohort opens on its own day in the window
cut_day = rng_followup.uniform(CUT_WEEKS[0], CUT_WEEKS[1], n_cohorts) * 7    # and has its own data-cut day (days after the May cut)
open_days = cut_day - opened_day                                             # days open at the cut
n_enrolled = rng_followup.poisson(QD_PER_MONTH * open_days / 30.44)            # patients enrolled by the cut
n_evaluable = np.zeros(n_cohorts, dtype=int)                                  # patients with a week-12 scan by the cut
n_two_scans = np.zeros(n_cohorts, dtype=int)                                  # patients with a week-24 scan as well
median_follow_up = np.zeros(n_cohorts)                                        # median days on study at the cut
for k in range(n_cohorts):                                                    # one cohort at a time
    start_day = rng_followup.uniform(0, open_days[k], n_enrolled[k])          # when each patient started
    follow_up = open_days[k] - start_day                                      # days on study at the cut
    scan_done = rng_followup.random(n_enrolled[k]) < P_SCAN_DONE              # was the scan done and readable?
    n_evaluable[k] = np.sum((follow_up >= FIRST_SCAN_WEEKS * 7) & scan_done)  # evaluable: past week 12, scan done
    n_two_scans[k] = np.sum(follow_up >= 2 * FIRST_SCAN_WEEKS * 7)            # past week 24
    median_follow_up[k] = np.median(follow_up) if n_enrolled[k] > 0 else 0.0  # (no patients: zero)
qd_responders = rng_followup.binomial(n_evaluable, p_qd_fed)                  # responders among the evaluable
has_scan = n_evaluable > 0                                                    # cohorts with at least one evaluable patient
observed_rate = qd_responders[has_scan] / n_evaluable[has_scan]               # the rate Relay would report (evaluable basis)
all_enrolled_rate = qd_responders[n_enrolled > 0] / n_enrolled[n_enrolled > 0]   # the rate counting everyone enrolled

# ---- Summary --------------------------------------------------------------------------------------------------------------------------
def middle_80(values):
    """The 10th and 90th percentiles, as a short text."""
    return f"{np.percentile(values, 10):.0f} to {np.percentile(values, 90):.0f}"   # the result
print(f"Median follow-up of once-daily patients at the cut: {np.median(median_follow_up) / 30.44:.1f} months "   # show the result as a sentence
      f"(80% of cuts {np.percentile(median_follow_up, 10) / 30.44:.1f} to {np.percentile(median_follow_up, 90) / 30.44:.1f}); May update: 14 weeks, about 3.2 months")
print(f"Once-daily patients enrolled at the cut: {n_enrolled.mean():.1f} ({middle_80(n_enrolled)}); "   # show the result as a sentence
      f"with a scan (evaluable): {n_evaluable.mean():.1f} ({middle_80(n_evaluable)}); with two scans: {n_two_scans.mean():.1f}")
print(f"Responders among the evaluable: {qd_responders.mean():.1f} ({middle_80(qd_responders)})")   # show the result as a sentence
print(f"Observed rate, evaluable patients: {observed_rate.mean():.0%} (80% range {np.percentile(observed_rate, 10):.0%} to "   # show the result as a sentence
      f"{np.percentile(observed_rate, 90):.0%}); the first-scan chance itself: {p_qd_fed.mean():.0%} "
      f"({np.percentile(p_qd_fed, 10):.0%} to {np.percentile(p_qd_fed, 90):.0%})")
print(f"Observed rate if all enrolled were counted: {all_enrolled_rate.mean():.0%} "   # show the result as a sentence
      f"({np.percentile(all_enrolled_rate, 10):.0%} to {np.percentile(all_enrolled_rate, 90):.0%})")
print(f"Chance the observed rate (evaluable) is at least 30% (a broker's signal bar): {np.mean(observed_rate >= 0.30):.0%}; "
      f"at least 50%: {np.mean(observed_rate >= 0.50):.0%}; at least 60%: {np.mean(observed_rate >= 0.60):.0%}; "
      f"no evaluable patient at all: {np.mean(~has_scan):.1%}")                # show the result as a sentence

# %%
# ---- PLOT 3.8: once-daily patients enrolled and evaluable at the data cut ----------------------------------------------------------------
plot_legend = ("across the 20,000 simulated cohorts, how often each number of once-daily patients is enrolled by the "
               "data cut (light bars) and how often each number has a week-12 scan (dark bars). The dashed line is a "
               "broker's expectation of about 10 patients with a scan.")   # the legend, printed under the chart
# Chart type: two overlaid bar distributions on one count axis. Alternatives: two box plots; the summary above.
counts = np.arange(0, 41)                                                     # 0 to 40 patients
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(counts, [np.mean(n_enrolled == c) * 100 for c in counts], width=BAR_SIZE, color=COLOR_REFILL,
       label=f"Enrolled: about {n_enrolled.mean():.0f}")                       # enrolled
ax.bar(counts, [np.mean(n_evaluable == c) * 100 for c in counts], width=BAR_SIZE * 0.6, color=COLOR_QD_FED,
       label=f"With a week-12 scan (evaluable): about {n_evaluable.mean():.0f}")   # evaluable, drawn narrower on top
ax.axvline(10, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label="Broker expectation: 10 with a scan")   # a vertical reference line
ax.set_xlim(-0.5, 40.5)                                                       # counts
ax.set_xlabel("Once-daily patients at the data cut")                          # x-axis title
ax.set_ylabel("Share of simulated cohorts (%)")                               # y-axis title
ax.set_title(f"At the cut: about {n_enrolled.mean():.0f} once-daily patients, {n_evaluable.mean():.0f} with a scan")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper right", fontsize=NOTE_SIZE)                              # which bar is which
plot_source = ('Simulation of Section 3h: forecast of Section 3c; cohort size assumed from a broker note of 27 Oct '
               "2026 (p. 7) and Relay's statements on the expansion cohort")   # where the data come from, printed under the chart
show_plot("3.8", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT 3.9: the once-daily rate that will be observed, against the first-scan chance ----------------------------------------------------
plot_legend = ("two distributions of the once-daily week-12 response rate: the first-scan response chance of Section "
               "3c (teal outline, one value per plausible curve) and the rate that will actually be observed among "
               "the few evaluable once-daily patients at the data cut (grey bars, with the luck of the draw added). "
               "They share a centre, but the observed rate spreads much wider. The vertical line is a broker's 30% "
               "signal bar.")   # the legend, printed under the chart
# Chart type: bars for the observed rate, an outline for the underlying chance. Alternatives: two box plots.
rate_bins = np.linspace(0, 100, 21)                                           # 5-point bins
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.hist(observed_rate * 100, bins=rate_bins, density=True, color=GREY, alpha=0.6,   # a histogram: how many values fall in each bin
        label=f"Observed at the cut, evaluable patients: {observed_rate.mean():.0%} ({np.percentile(observed_rate, 10):.0%} to {np.percentile(observed_rate, 90):.0%})")
ax.hist(p_qd_fed * 100, bins=rate_bins, density=True, histtype="step", linewidth=LINE_WIDTH, color=COLOR_QD_FED,   # a histogram: how many values fall in each bin
        label=f"First-scan chance (3c): {p_qd_fed.mean():.0%} ({np.percentile(p_qd_fed, 10):.0%} to {np.percentile(p_qd_fed, 90):.0%})")
ax.axvline(30, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # a broker's signal bar
ax.text(29, ax.get_ylim()[1] * 0.55, "30%:\nsignal\nbar", ha="right", va="top", color=INK_SOFT, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xlim(0, 100)                                                           # rates
ax.set_yticks([])                                                             # the height only shows relative frequency
ax.set_xlabel("Week-12 response rate on 400 mg once daily (%)")               # x-axis title
ax.set_title(f"About {n_evaluable.mean():.0f} scanned patients: the same centre, a much wider range")   # chart title
ax.legend(loc="upper left", fontsize=NOTE_SIZE)                               # which is which
plot_source = ('Simulation of Section 3h: forecast of Section 3c; cohort size assumed from a broker note of 27 Oct '
               '2026 (p. 7)')   # where the data come from, printed under the chart
show_plot("3.9", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- What the ASH update will show, side by side ---------------------------------------------------------------------------------------------
ever_low, ever_high = [float(x) for x in FROZEN_FORECAST.iloc[1, 2].split(" to ")]   # frozen 80% range, ever responded (of 32)
first_low, first_high = [float(x) for x in FROZEN_FORECAST.iloc[0, 2].split(" to ")]   # frozen 80% range, first scan (of 32)
ash_rows = [                                                                  # (label, central value %, low %, high %)
    ["Part 1 (BID), ever responded, up to 3 scans", FROZEN_FORECAST.iloc[1, 1] / 32 * 100, ever_low / 32 * 100, ever_high / 32 * 100],
    ["Part 1 (BID), at the first scan", FROZEN_FORECAST.iloc[0, 1] / 32 * 100, first_low / 32 * 100, first_high / 32 * 100],
    ["Once daily, first scan, evaluable patients", observed_rate.mean() * 100, np.percentile(observed_rate, 10) * 100, np.percentile(observed_rate, 90) * 100],
    ["Once daily, if all enrolled were counted", all_enrolled_rate.mean() * 100, np.percentile(all_enrolled_rate, 10) * 100, np.percentile(all_enrolled_rate, 90) * 100],
]
ash_table = pd.DataFrame(ash_rows, columns=["what is reported", "central (%)", "10th percentile (%)", "90th percentile (%)"]).set_index("what is reported")   # collect into a table
display(ash_table.round(0))                                                   # show it

# %%
# ---- PLOT 3.10: what the ASH update will show, side by side --------------------------------------------------------------------------------------
plot_legend = ("one row per forecast: the frozen Part 1 forecasts (ever responded; responded at the first scan) and "
               "the once-daily rate at the cut, counted over evaluable patients and over everyone enrolled. The dot "
               "is the central value and the line its 80% range (the middle 80% of the simulated worlds). Once daily "
               "will be read on one scan; Part 1 on up to three.")   # the legend, printed under the chart
# Chart type: a dot-and-range plot. Alternatives: the table above.
ash_colors = [COLOR_ARM[300], COLOR_ARM[300], COLOR_QD_FED, GREY]             # Part 1 in plum, once daily in teal, all-enrolled grey
rows_y = np.arange(len(ash_table))[::-1]                                      # first row at the top
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 0.8))                 # one chart, a little shorter (four rows)
for y, (label, row), color in zip(rows_y, ash_table.iterrows(), ash_colors):  # one row each
    ax.hlines(y, row["10th percentile (%)"], row["90th percentile (%)"], color=color, linewidth=LINE_WIDTH * 2, alpha=0.5)   # horizontal line(s): a range
    ax.plot(row["central (%)"], y, MARKER, color=color, markersize=MARKER_SIZE + 3)   # draw a line or dots
    ax.text(row["90th percentile (%)"] + 1.5, y, f"{row['central (%)']:.0f}%", va="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_yticks(rows_y)                                                         # one row each
ax.set_yticklabels(ash_table.index)                                           # labels
ax.set_xlim(0, 105)                                                           # rates
ax.set_ylim(-0.7, len(ash_table) - 0.3)                                       # a little room around the rows
ax.set_xlabel("Response rate (%)")                                            # x-axis title
ax.set_title("Once daily will be read on one scan; Part 1 on up to three")    # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Simulation of Section 3h; Part 1 follow-up from Sisk et al., ISSVA 2026, late-breaking presentation, '
               'slide 7 (per-patient table) and Relay, May 2026 update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
show_plot("3.10", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **How to read the once-daily number at ASH.** The forecast is a chance per patient (about 45%). At ASH, Relay will
# show a count among about 14 scanned once-daily patients. The question for a reader of the update is: which counts agree
# with the forecast, and which would say that it was wrong? The code below takes every plausible rate of 3c, works out the
# chance of each count from 0 to 14, and marks the counts in the lowest and highest 10% of that distribution.

# %%
# ---- How to read the once-daily number at ASH: responders among 14 scanned patients ---------------------------------------
N_AT_ASH = int(round(n_evaluable.mean()))                                    # once-daily patients with a scan at the cut, as simulated in 3h
assert N_AT_ASH == 14                                                         # the number used in the text
counts = np.arange(N_AT_ASH + 1)                                              # 0 to 14 responders
chance_of_count = np.array([binom.pmf(k, N_AT_ASH, p_qd_fed).mean() for k in counts])   # averaged over the plausible rates of 3c
at_most = np.cumsum(chance_of_count)                                          # chance of k or fewer
at_least = 1 - at_most + chance_of_count                                      # chance of k or more
zone = np.where(at_most <= 0.10, "below the forecast", np.where(at_least <= 0.10, "above the forecast", "as forecast"))   # label each count: below, as or above the forecast (10% in each tail)
ash_reading = pd.DataFrame({f"responders of {N_AT_ASH}": counts, "chance (%)": (chance_of_count * 100).round(1),
                            "this many or fewer (%)": (at_most * 100).round(0), "this many or more (%)": (at_least * 100).round(0),
                            "reading": zone})                                  # collect into a table
display(ash_reading)                                                          # show it
as_forecast = counts[zone == "as forecast"]                                   # the counts the forecast expects
print(f"With {N_AT_ASH} scanned patients, {as_forecast.min()} to {as_forecast.max()} responders fit the forecast "   # show the result as a sentence
      f"({chance_of_count[zone == 'as forecast'].sum():.0%} of the time); {counts[zone == 'below the forecast'].max()} or fewer "
      f"would be below it ({chance_of_count[zone == 'below the forecast'].sum():.0%})")

# ---- PLOT 3.11: how to read the once-daily number at ASH --------------------------------------------------------------------
plot_legend = (f'the chance of each count of responders among {N_AT_ASH} scanned once-daily patients, if the forecast of 3c is '
               'right. Teal bars are the counts the forecast expects (the middle of the distribution); grey bars are '
               'counts that would fall in its lowest or highest 10%, and so would say that the forecast was too high '
               'or too low.')   # the legend, printed under the chart
# Chart type: bars coloured by what each count would mean (emphasis on the expected counts). Alternatives: a table only (above).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
bar_colors = [COLOR_QD_FED if z == "as forecast" else GREY for z in zone]     # teal = as forecast, grey = outside
ax.bar(counts, chance_of_count * 100, width=BAR_SIZE, color=bar_colors)       # one bar per count
for k, c in zip(counts, chance_of_count):                                      # each possible count and its chance
    ax.text(k, c * 100 + 0.6, f"{c:.0%}", ha="center", va="bottom", fontsize=NOTE_SIZE, color=INK_SOFT)   # its chance
low_end, high_end = as_forecast.min(), as_forecast.max()                      # the expected counts
top = chance_of_count.max() * 100                                             # height of the tallest bar
ax.text((low_end + high_end) / 2, top + 6, f"{low_end} to {high_end} of {N_AT_ASH}: as forecast", ha="center", fontsize=NOTE_SIZE, color=COLOR_QD_FED)   # a label written on the chart
ax.text(max(low_end - 1.5, 0.2), top * 0.55, f"{low_end - 1} or fewer: once\ndaily keeps less of the\nbenefit than modelled", ha="center",
        fontsize=NOTE_SIZE, color=INK_SOFT)                                   # what a low count would mean
ax.text((high_end + 1 + N_AT_ASH) / 2, top * 0.7, f"{high_end + 1} or more: better\nthan modelled", ha="center", fontsize=NOTE_SIZE, color=INK_SOFT)   # and a high one
ax.set_xticks(counts)                                                         # one tick per count
ax.set_xlim(-0.6, N_AT_ASH + 0.6)                                             # all counts
ax.set_ylim(0, top + 12)                                                      # room for the labels
ax.set_xlabel(f"Responders among {N_AT_ASH} once-daily patients with a scan at the data cut")   # x-axis title
ax.set_ylabel("Chance of that count (%)")                                     # y-axis title
ax.set_title(f"At ASH, {low_end} to {high_end} responders of {N_AT_ASH} would fit the forecast")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
plot_source = (f'Simulation of Section 3h: forecast of Section 3c, about {N_AT_ASH} patients scanned')   # where the data come from, printed under the chart
show_plot("3.11", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **What it shows, and why it matters.** Any count from 3 to 10 out of 14 fits the forecast; together these counts come
# up 88% of the time. Only 2 or fewer (7% of the time) would say clearly that once daily keeps less of the benefit of
# the twice-daily doses than the model expects. Eleven or more (5%) would say that it does better than this
# conservative forecast. But 8 or 9 of 14, which is what the fit with the 300 mg arm (62%) expects, also fits this
# forecast: fourteen patients cannot tell the two fits apart. A result of 6 or 7 of 14 at ASH is not bad news by itself:
# it is the middle of what the forecast allows. Fourteen patients are still too few to pin down a rate. The once-daily
# expansion cohort, with 40 or more patients, will be the real test (Section 7).
#
# **What Section 3 showed.** The yes/no model links blood level and lesion size to the chance of a response. Fitted to the
# 14 patients of the 100 mg and 400 mg arms, it gives about 45% (80% range 28% to 62%) at the once-daily blood level with
# food. That is more conservative than the fit with the 300 mg arm's 6 of 6 (62%) and the frozen forecast (64%). The
# forecast is a reading between two measured arms, it does not depend on the lesion-size effect, and it moves by only a
# few points if another feature of the blood-level curve drives response. Taking fewer doses would lower it. At ASH, about
# 14 once-daily patients will have a scan, and 3 to 10 responders among them would fit the forecast.

# %% [markdown]
# **Reading it.**
#
# * **The first-scan chance stays about 45%.** Short follow-up does not lower the chance that a scanned once-daily patient
#   responds at week 12; it lowers how many are scanned. Lowering the 45% for follow-up would double-count, because the
#   model already compares week-12 scans with week-12 scans.
# * **About 14 once-daily patients will have a scan** (80% range 9 to 19) out of about 25.5 enrolled, with a median
#   follow-up of about 3.2 months, about the same as Part 1's 14 weeks in May. About 3 of them will have a second scan;
#   most will have one, as Relay said (the model reads every once-daily patient at the first scan). A broker's
#   expectation of about 10 sits inside that range.
# * **The observed rate will be noisy:** centred near 45% but with an 80% range of 20% to 69%. It clears a broker's
#   30% signal bar in 78% of simulated cohorts, 50% in 42% and 60% in 22%.
# * **Expect once daily to look lower than Part 1 at ASH.** Part 1 will be read as "ever responded" with up to three
#   scans (about 78% in this report and in the frozen forecast); once daily mostly on one scan (about 45%). Part of the
#   gap is timing. Like with like, once daily's first scan compares with Part 1's first scan: about 56% in this report
#   (Section 4), 61% in the frozen forecast.
# * **If Relay counted every enrolled once-daily patient,** including those not yet scanned, the rate would be about 24%.
#   Relay's convention so far (20 evaluable of 32 in May) counts only scanned patients.
# * **The biggest uncertainty here is enrolment.** The opening date and pace of the once-daily cohort and the date of the
#   cut are not public; change `QD_START_RANGE`, `QD_PER_MONTH` or `CUT_DATES` in Section 0 to try other timelines.
#   They move the number scanned and the width of the range, not its centre.

# %% [markdown]
# ## 4. How many of the 32 Part 1 patients will have responded by the update?
#
# **The question.** At ASH, Relay will show all 32 Part 1 patients, with longer follow-up. How many will have responded?
#
# **Why it matters.** In May, 12 of 20 scanned patients (60%) had responded. Relay's management has not set 60% as the
# bar. The CEO asked whether the rate can be maintained "in and around" 60% as the count goes from 20 to 32, and said that
# holding it would be "very reassuring to investors" (screenshot below); he also said that the 300 mg arm's 100% "won't
# stay at 100%" (Section 3b). So a fall from 60% is a real possibility, and this report expects one: the 300 mg arm's 6 of
# 6 should not be carried over to its 5 unscanned patients. Part 1 is also the base of the once-daily forecast.
#
# **What we do.** Two counts matter: responders at the **first scan** (week 12), and responders **by the data cut**, either
# *ever* (20% or more at any scan) or *confirmed* (20% or more at two scans in a row, the standard that regulators use).
# The 12 patients without a scan borrow results from scanned patients in the same arm (4a), except the 5 new 300 mg
# patients, who respond with the chance that the curve of Section 3 gives at 300 mg (about 50%) instead of borrowing from
# the 6 of 6. Later scans follow rules read off the eleven 12-week changes seen so far (4b).
#
# ### 4a. The first scan: 12 known responders plus the 12 new patients
#
# The 12 new patients are in the same three arms as the known patients, so each new patient **borrows the week-12 result
# of a known patient**, by lottery.
#
# **Toy example: a lottery with uncertain tickets.** Three known patients shrank by 10%, 25% and 40%, holding 1, 1 and 2
# tickets. Drawing one ticket gives a new patient a response (20% or more) with chance 3/4. But three patients are only a
# sample: perhaps results like the 10% one are really more common. So each simulated world first draws its own plausible
# ticket *shares* around 1 : 1 : 2 (a Dirichlet distribution: shares that vary more when there are few tickets), then holds
# the lottery. The average stays 75%, but single worlds range widely, and that is the uncertainty.
#
# **The real lottery.** For a new patient, each known patient in the same arm holds one ticket, and all 20 known patients
# share 3 extra tickets (`ARM_PRIOR`), so that a small arm is not taken at face value.
#
# **The 300 mg arm is the exception** (setting `NEW_300_FROM_CURVE`). Borrowing from the 6 of 6 would give each new 300 mg
# patient a response with a chance of about 87%, which Section 3b argues is too high. Instead, each new 300 mg patient
# responds with the chance that the curve of Section 3 (fitted to the 100 mg and 400 mg arms) gives at the 300 mg blood
# level, about 50%, one plausible curve per simulated world. A responder then borrows the week-12 change of a known
# responder in the 100 mg or 400 mg arm, and a non-responder that of a known non-responder, so that later scans start from
# a realistic depth. Set `NEW_300_FROM_CURVE = False` to borrow from the 6 of 6 as in version 24.


# %% [markdown]
# **How the numbers here are made.** The forecast for all 32 patients is a simulation of 20,000 worlds. In each world,
# every unknown is drawn once: the ticket shares of the lottery above, a week-12 result for each patient not yet scanned
# (the 300 mg newcomers from a plausible curve of Section 3, the others borrowed), the later changes of 4b, the data-cut
# date and whether each scan is done. A count such as "17.8 of 32" is the average over the worlds; its 80% range is the
# middle 80% of the worlds; and "the chance of 18 or more" is the share of worlds with 18 or more.

# %%
show_source("transcript_jefferies_2026-11_p5_maintain_60pct.jpg", "Jefferies conference, November 2026, transcripts p. 5: can the rate be maintained in and around 60%?")   # screenshot of the source
# %%
def lottery(weights, random_numbers):                                          # a small function, used below (what it does is in the next line)
    """Draw one ticket per simulated world. 'weights' has one row per world; a bigger weight means more tickets."""
    running_share = np.cumsum(weights, axis=1) / weights.sum(axis=1, keepdims=True)   # running share along each row, ending at 1
    return (running_share[:, :-1] < random_numbers[:, None]).sum(axis=1)              # the first ticket that reaches the number


# ---- Toy example in code ------------------------------------------------------------------------------------------------------
toy_results = np.array([-10.0, -25.0, -40.0])                                 # three known changes (%)
toy_shares = rng_toy.dirichlet([1.0, 1.0, 2.0], size=20000)                   # plausible shares, one set per world
toy_draw = toy_results[lottery(toy_shares, rng_toy.random(20000))]            # one draw per world
toy_chance = toy_shares[:, 1] + toy_shares[:, 2]                              # each world's chance of a response
print(f"Toy: responds in {np.mean(toy_draw <= -20):.0%} of worlds; single worlds' chances range "
      f"{np.percentile(toy_chance, 10):.0%} to {np.percentile(toy_chance, 90):.0%}")   # show the toy's result

# ---- The 12 new patients ------------------------------------------------------------------------------------------------------
known_w12 = patients["W12"].values                                            # the 20 known week-12 changes (%)
new_w12 = np.zeros((N_SIM, N_NEW))                                            # each new patient's simulated week-12 change
NEW_300_FROM_CURVE = True                                                     # v25: new 300 mg patients use the curve of 3b (False: borrow from the 6 of 6)
chance_300 = response_chance(arm_level[300], forecast_volume, coef).mean(axis=1)   # one plausible 300 mg chance per curve (3c)
known_yes = known_w12[in_fit & week12_response]                               # week-12 changes of responders in the fitted arms
known_no = known_w12[in_fit & ~week12_response]                               # ... and of non-responders
for arm in ARMS:                                                              # one arm at a time
    tickets = (arm_of_patient == arm).astype(float) + ARM_PRIOR / N_KNOWN     # 1 per same-arm patient + a small share for everyone
    shares = rng.dirichlet(tickets, size=N_SIM)                               # plausible shares, shared by the arm's new patients
    world_chance = chance_300[rng.integers(len(chance_300), size=N_SIM)]      # one plausible 300 mg chance per world
    for slot in np.where(new_arms == arm)[0]:                                 # each new patient in this arm
        if arm == 300 and NEW_300_FROM_CURVE:                                 # 300 mg: respond with the curve's chance, then
            responds = rng.random(N_SIM) < world_chance                       # borrow a change from a patient with the same outcome
            new_w12[:, slot] = np.where(responds, rng.choice(known_yes, N_SIM), rng.choice(known_no, N_SIM))   # responders borrow a responder's change, others a non-responder's
        else:                                                                  # 100 mg and 400 mg: the lottery
            new_w12[:, slot] = known_w12[lottery(shares, rng.random(N_SIM))]  # borrow a result from the same arm
first_scan_count = observed_responders + (new_w12 <= -20).sum(axis=1)         # responders at the first scan, all 32, per world
for arm in ARMS:                                                              # chance per new patient, by arm
    print(f"A new {arm} mg patient responds at the first scan with chance {np.mean(new_w12[:, new_arms == arm] <= -20):.0%}")   # show the result as a sentence
print(f"Responders at the first scan, all 32: {first_scan_count.mean():.1f} "  # show the result as a sentence
      f"(80% range {np.percentile(first_scan_count, 10):.0f} to {np.percentile(first_scan_count, 90):.0f}); frozen forecast 19.6")

# %%
# ---- PLOT 4.1: responders at the first scan, all 32 patients -------------------------------------------------------------
plot_legend = ("one bar per possible count of first-scan responders among all 32 Part 1 patients; its height is the "
               "share of the 20,000 simulated worlds that give that count. 12 responders are already known, so the "
               "spread comes from the 12 patients without a scan at the cutoff.")   # the legend, printed under the chart
# Chart type: bars of a count distribution. Alternatives: a cumulative "at least k" curve.
counts_axis = np.arange(12, 25)                                               # possible counts
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(counts_axis, [np.mean(first_scan_count == k) * 100 for k in counts_axis], width=BAR_SIZE, color=COLOR_ZOVEGA)   # share of worlds
ax.set_xticks(counts_axis)                                                    # every count
ax.set_xlabel("Responders at the first scan among the 32 Part 1 patients")    # x-axis title
ax.set_ylabel("Share of simulated worlds (%)")                                # y-axis title
ax.set_title(f"First scan: about {first_scan_count.mean():.0f} of 32 respond ({first_scan_count.mean() / 32:.0%})")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
plot_source = ('Simulation of Section 4 (20,000 worlds) from Sisk et al., ISSVA 2026, late-breaking presentation, '
               "slide 7 (per-patient table); 300 mg newcomers from this report's response curve (Section 3b), fitted "
               'to the 100 mg and 400 mg arms of Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 '
               '(per-patient table)')   # where the data come from, printed under the chart
show_plot("4.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** About 17.8 of 32 respond at the first scan (80% range 15 to 20), that is 56%: a little below the 60% of
# the first 20 patients, because the 5 new 300 mg patients are expected to do like the curve, not like the 6 of 6. The
# frozen forecast, which borrowed from the 6 of 6, was 19.6.

# %% [markdown]
# ### 4b. Later scans: what happens after week 12
#
# Eight patients have a week-24 scan, three of them also week 36: eleven observed 12-week changes. Nine of the eleven
# were further falls; both of the other two are P02, which kept growing. Counted by patient, 7 of the 8 kept shrinking.
#
# **Where these values come from.** The same two slides as in 1a, shown again here:
#
# * **The per-patient table**, Sisk et al., ISSVA 2026, late-breaking abstract 488, slide 7
#   ([PDF on relaytx.com](https://relaytx.com/wp-content/uploads/2026/05/488_Sisk-ISSVA-2026-zovega-LBA_FINAL-FOR-UPLOAD_19may2026.pdf)).
#   Its rows **W24** and **W36** give week-24 values for 7 patients (P02, P07, P08, P16, P17, P18, P20) and week-36
#   values for 3 (P02, P18, P20). That is 10 of the 11 changes.
# * **P11's case study**, Relay, *Vascular Anomalies Update*, May 2026, slide 20
#   ([PDF](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d)). It gives P11's week-24 value,
#   -53%, which is blank in the ISSVA table. That scan came after the cutoff and has not yet been centrally reviewed.
#   It is the 11th change. Without it, 8 of the 10 changes were further falls (6 of 7 patients).
#
# Slide 13 of the same deck shows the trend as each arm's median over time, not patient by patient; its footnote records
# the 100 mg patient who crossed 20% after the cutoff (P06).

# %%
show_source("sisk_issva2026_s7_patient_table.jpg", "Sisk, ISSVA 2026, slide 7: per-patient table (rows W24 and W36: the later scans)")   # screenshot of the source

# %%
show_source("relay_may2026_s20_vignette_P11.jpg", "Relay, May 2026 deck, slide 20: P11 case study (week-24 value -53%, after the cutoff)")   # screenshot of the source

# %%
show_source("relay_may2026_s13_response_over_time.jpg", "Relay, May 2026 deck, slide 13: response over time")   # screenshot of the source

# %%
# ---- The eleven observed 12-week changes ------------------------------------------------------------------------------------------
rows = []                                                                     # one row per observed change
for _, row in patients.iterrows():                                            # each known patient
    for label, first, second in [("week 12 to 24", "W12", "W24"), ("week 24 to 36", "W24", "W36")]:   # the two intervals
        if not np.isnan(row[second]):                                         # only if the later scan exists
            from_p11_slide = row["ID"] == "P11" and second == "W24"           # P11's week-24 value is from deck slide 20
            rows.append({"ID": row["ID"], "interval": label,
                         "from (%)": row[first], "to (%)": row[second],         # the two scans, % change from baseline
                         "log change": np.log((1 + row[second] / 100) / (1 + row[first] / 100)),   # log of volume after / before
                         "source": "deck slide 20 (after the cutoff)" if from_p11_slide else "ISSVA slide 7"})
interval_table = pd.DataFrame(rows)                                           # collect into a table
interval_table["change in remaining volume (%)"] = np.expm1(interval_table["log change"]) * 100   # back to a % change
display(interval_table.round(2))                                              # show it

# Count the further falls, with and without P11's week-24 scan (after the cutoff, not yet centrally reviewed)
fell = interval_table["log change"] < 0                                       # True where the lesion shrank further
without_p11 = interval_table["ID"] != "P11"                                   # the changes read off the ISSVA table alone
kept_shrinking = interval_table.groupby("ID")["log change"].max() < 0         # patients whose every later change was a fall
print(f"Further falls: {fell.sum()} of {len(fell)} changes ({kept_shrinking.sum()} of {len(kept_shrinking)} patients). "   # show the result as a sentence
      f"Without P11's week-24 scan: {(fell & without_p11).sum()} of {without_p11.sum()} changes "
      f"({kept_shrinking.drop('P11').sum()} of {len(kept_shrinking) - 1} patients).")
assert (fell.sum(), len(fell), (fell & without_p11).sum(), without_p11.sum()) == (9, 11, 8, 10)   # the numbers in the text
donor_change = interval_table["log change"].values                            # the eleven changes, log scale
donor_id = interval_table["ID"].values                                        # whose each one is

# %%
# ---- PLOT 4.2: the eleven observed 12-week changes ------------------------------------------------------------------------------
plot_legend = ("one bar per observed 12-week change after the first scan (eleven changes from eight patients): the "
               "change in the volume that was left, in percent. Bars below zero mean the lesion shrank further. "
               "Plain bars are week 12 to 24, hatched bars week 24 to 36. The gold bar is P11, whose week-24 value "
               "comes from Relay's case-study slide (after the cutoff, not yet centrally reviewed); the others come "
               "from the ISSVA per-patient table. Nine of the eleven changes went on shrinking; eight of ten without "
               "P11.")   # the legend, printed under the chart
# Chart type: bars. Alternatives: dots; one chart per interval.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for position, (_, row) in enumerate(interval_table.iterrows()):               # one bar per change
    ax.bar(position, row["change in remaining volume (%)"], width=BAR_SIZE, edgecolor="white",
           color=GOLD if row["ID"] == "P11" else PLUM,                       # P11 (from deck slide 20) in gold
           hatch="//" if row["interval"] == "week 24 to 36" else None)
ax.bar([0], [0], color=PLUM, label="Week 12 to 24")                           # empty bars, only for the legend
ax.bar([0], [0], color=PLUM, hatch="//", edgecolor="white", label="Week 24 to 36")   # bars
ax.bar([0], [0], color=GOLD, label="P11 (case-study slide, after the cutoff)")   # bars
ax.axhline(0, color=INK_SOFT, linewidth=THIN_LINE)                            # zero line
ax.set_xticks(np.arange(len(interval_table)))                                 # one tick per bar
ax.set_xticklabels(interval_table["ID"])                                      # patient labels
ax.set_ylabel("Change in remaining volume over 12 weeks (%)")                 # y-axis title
ax.set_title("After week 12, most lesions kept shrinking")                    # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="lower left")                                                   # which bar is which
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); Relay, May 2026 '
               'update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
show_plot("4.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** Nine of the eleven changes went on shrinking; one patient (P02) kept growing. Without P11's week-24
# scan, which came after the cutoff, it is eight of ten. So most responses get deeper with time. This is why "ever responded" and "confirmed" will be higher than the first-scan count.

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
# * **Follow-up.** The data cut falls between 27 October and 24 November 2026 (`CUT_DATES`: 34 days before the ASH talk,
#   as in May, give or take 2 weeks), 28 to 32 weeks after the 15 April cutoff; scans are every 12 weeks, each done with
#   95% chance; 3% of patients stop treatment per 12 weeks.
#
# Two patients get special handling: **P06** crossed 20% at a scan just after the cutoff (its depth is drawn from changes
# that take it across), and **P11**'s week-24 value awaits central review (95% chance it confirms).

# %% [markdown]
# All of this is drawn again in each of the 20,000 simulated worlds, so the counts below are averages over the worlds,
# and each 80% range is the middle 80% of them.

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
            weeks_since_scan = -rng.uniform(0, 5, N_SIM)                       # P11: its scan fell 0 to 5 weeks after the cutoff (negative = after)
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
            change = OWN_HISTORY_WEIGHT * own_change + (1 - OWN_HISTORY_WEIGHT) * change   # blend: half own last change, half borrowed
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
for name, values, frozen in [("Ever responded", ever_count, 25.1), ("Confirmed", confirmed_count, 21.9)]:   # the two counts, against the frozen forecast
    print(f"{name} by the data cut: {values.mean():.1f} of 32 ({values.mean() / 32:.0%}; 80% range "   # show the result as a sentence
          f"{np.percentile(values, 10):.0f} to {np.percentile(values, 90):.0f}); frozen forecast {frozen}")
print(f"Chance of 18 or more confirmed (55%): {np.mean(confirmed_count >= 18):.0%}; 19 or more (about 60%): {np.mean(confirmed_count >= 19):.0%}")   # show the result as a sentence

# %%
# ---- PLOT 4.3: ever and confirmed responders by the data cut, out of 32 -----------------------------------------------------------
plot_legend = ("two distributions of counts out of 32 by the data cut, over the 20,000 simulated worlds: patients "
               "who ever responded and patients with a confirmed response (two responses in a row). The dashed lines "
               "mark 18 of 32 (56%, just above a broker's 55% floor) and 19 of 32 (59%, near Relay's \"in and around "
               "60%\").")   # the legend, printed under the chart
# Chart type: two overlaid step histograms. Alternatives: side-by-side bars; a cumulative curve.
bins = np.arange(12.5, 32.6, 1)                                               # one bin per count
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for values, color, name in [(confirmed_count, PLUM, "Confirmed"), (ever_count, GOLD, "Ever responded")]:   # one outline each
    ax.hist(values, bins=bins, histtype="step", linewidth=LINE_WIDTH, color=color, weights=np.full(len(values), 100 / len(values)),   # a histogram: how many values fall in each bin
            label=f"{name}: {values.mean():.1f} ({np.percentile(values, 10):.0f} to {np.percentile(values, 90):.0f})")
top = ax.get_ylim()[1] * 1.35                                                 # room above the outlines for the labels
ax.set_ylim(0, top)                                                            # y-axis range
for threshold, side in [(18, "right"), (19, "left")]:                         # the bars investors use, drawn at the count itself
    ax.axvline(threshold, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # a vertical reference line
    ax.text(threshold + (-0.15 if side == "right" else 0.15), top * 0.97, f"{threshold} of 32\n({threshold / 32:.0%})",
            color=INK_SOFT, fontsize=NOTE_SIZE, ha=side, va="top")           # label each line at its top, outside the other
ax.set_xticks(range(14, 33, 2))                                               # whole counts (18 among them)
ax.set_xlabel("Responders among the 32 Part 1 patients by the data cut")      # x-axis title
ax.set_ylabel("Share of simulated worlds (%)")                                # y-axis title
ax.set_title(f"By the update: about {confirmed_count.mean():.0f} confirmed and {ever_count.mean():.0f} ever responded")   # chart title
ax.legend(loc="upper right")                                                  # which outline is which
plot_source = ('Simulation of Section 4 (20,000 worlds) from Sisk et al., ISSVA 2026, late-breaking presentation, '
               'slide 7 (per-patient table) and Relay, May 2026 update, slide 13 (response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
show_plot("4.3", plot_legend, plot_source)                                                              # draw the chart (and save a copy)
# %% [markdown]
# **What it shows.** About 24.9 of 32 will have ever responded (80% range 22 to 28; frozen forecast 25.1), and about
# 21.5 will have a confirmed response (80% range 18 to 24; frozen forecast 21.9), that is 67%. A confirmed count of 18 or
# more comes up 96% of the time, and 19 or more 90%.
#
# **What Section 4 showed.** The Part 1 rate should dip a little at the first scan, to about 56%, once the 300 mg arm's
# new patients are not credited with its 6 of 6. It then rises with time, to about 67% confirmed by the update, because
# most lesions keep shrinking after week 12 and a cut around 10 November leaves time for two or three scans. The bar
# that investors watch (about 55% to 60% of 32) is cleared in about nine of ten simulated worlds: in about one in ten,
# fewer than 19 are confirmed.


# %% [markdown]
# ## 5. Side effects, and is 400 mg once daily a good compromise?
#
# **The question.** Do side effects rise with the blood level? If they do, does 400 mg once daily keep most of the
# benefit of 300 mg twice daily with fewer of its side effects?
#
# **Why it matters.** A dose is only useful if patients can stay on it. Alpelisib, the approved drug, shows the problem:
# most patients take a reduced dose because the full dose is hard to tolerate (Section 6e). If zovegalisib's side effects
# rise with exposure, a lower exposure that keeps most of the response is the better dose.
#
# **What we do.** We fit the same kind of yes/no model as in Section 3 to the side effects of the 32 Part 1 patients (5a).
# We explain why "4 of 11 dose reductions" and "99% dose intensity" are both true at 300 mg, and check that this does not
# move the forecast (5a, continued). We then score each regimen as benefit minus cost (5b), place once daily between the
# two twice-daily doses on every measure (5c), and show benefit against cost in one chart (5d).
#
# ### 5a. Side effects against blood level
#
# **What is public** (Relay deck, 19 May 2026, slide 16): treatment-related side effects by arm and worst grade for all
# 32 Part 1 patients, the number of patients whose dose was reduced for a side effect, and the median share of the dose
# taken. No patient stopped because of a side effect; there was no rash or mouth sores at any dose.
#
# **Source.** Relay, *Vascular Anomalies Update*, May 2026, slide 16 ([PDF](https://ir.relaytx.com/static-files/65babc82-a848-4a79-9245-4117a9faaa4d)): side effects of 15% or more by
# grade, median relative dose intensity and dose reductions by arm. Pre-diabetes by arm is on slide 10 (screenshot in 1b),
# and management's comment on it is in a broker note of 19 May 2026 (bundle p. 32):

# %%
show_source("relay_may2026_s16_side_effects.jpg", "Relay, May 2026 deck, slide 16: side effects")   # screenshot of the source

# %%
show_source("broker_note_2026-05-19_p32_prediabetes.jpg", "Broker note, 19 May 2026: pre-diabetes")   # screenshot of the source

# %% [markdown]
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
    print(f"{event}: " + ", ".join(f"{arm} mg {c} of {SAFETY_PATIENTS[arm]}" for arm, c in zip(ARMS, counts)))   # show the result as a sentence
print("Pre-diabetic at the start:", PREDIABETIC, "(6 of the 8 in the 300 mg arm)")   # show the result as a sentence

# %%
# ---- PLOT 5.1: observed side-effect rates by arm -------------------------------------------------------------------------------
plot_legend = ("one group of bars per side-effect outcome (grade 2 or higher, grade 3 or higher, dose reduction, "
               "high blood sugar), with one bar per arm (darker = higher dose). The height is the share of the arm's "
               "patients with that outcome (11, 11 and 10 patients). Dose reductions climb steeply with dose: 1 of "
               "11, 4 of 11 and 7 of 10.")   # the legend, printed under the chart
# Chart type: grouped bars. Alternatives: one dot per arm joined by lines.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for k, arm in enumerate(ARMS):                                                # one bar per arm within each outcome
    rates = [event_counts[event][k] / SAFETY_PATIENTS[arm] * 100 for event in EVENTS]   # observed rates (%)
    ax.bar(np.arange(len(EVENTS)) + (k - 1) * 0.26, rates, width=0.24, color=COLOR_ARM[arm], label=f"{arm} mg BID")   # bars
ax.set_xticks(np.arange(len(EVENTS)))                                         # one group per outcome
ax.set_xticklabels([e.replace(" for a ", "\nfor a ").replace(" or higher", "\nor higher") for e in EVENTS])   # wrapped names
ax.set_ylim(0, 100)                                                           # shares
ax.set_ylabel("Patients with the event (%)")                                  # y-axis title
ax.set_title("Dose reductions climb steadily with dose")                       # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper left")                                                   # arm colours
plot_source = ('Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity)')   # where the data come from, printed under the chart
show_plot("5.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** Dose reductions climb steeply with the dose: 1 of 11 on 100 mg, 4 of 11 on 300 mg and 7 of 10 on
# 400 mg twice daily. High blood sugar appears only from 300 mg. Grade 2 or higher side effects change little (5, 4 and
# 7 patients). So the dose reductions, not the overall rate of side effects, are where higher exposure costs most.

# %% [markdown]
# ### 5a, continued: a dose cut and dose intensity are two different measures
#
# Slide 16 reports two things about doses that can look contradictory: **4 of 11 patients on 300 mg twice daily had a
# dose reduction**, yet the **median relative dose intensity was 99%**. Both are true, because they measure different
# things.
#
# - **A dose reduction** is a yes/no event for each patient: was the dose ever lowered because of a side effect? It says
#   nothing about how big the cut was, when it happened, how long it lasted, or whether the dose went back up. A patient
#   cut for one week counts the same as one cut for good.
# - **Relative dose intensity** is a number for each patient: the drug actually taken divided by the drug planned, over
#   the time on treatment (the usual definition; the slide does not spell it out). Anything that loses drug lowers it:
#   missed doses, pauses and cuts. How far a cut lowers it depends on when the cut happened and whether it was reversed.
# - **The median** is what Relay reports for each arm: the dose intensity of the middle patient, once the patients are
#   sorted from lowest to highest.
#
# **Toy example 1: one patient, four histories.** A patient is planned 300 mg twice daily (600 mg a day) for 100 days,
# so 60,000 mg. A "cut" here means 200 mg twice daily, a made-up level (Relay has not said what the cut doses are).
# Three of the four toy patients count as a dose reduction, but their dose intensities run from 71% to 96%: a cut early
# that stays loses a lot of drug; a cut that is reversed, or that comes late, loses little.

# %%
# ---- Toy example 1: one patient, four dosing histories (made-up numbers) -------------------------------------------------------
TOY_DAYS = 100                                                                # days on treatment so far
PLANNED_PER_DAY = 600                                                         # 300 mg twice daily = 600 mg a day
CUT_PER_DAY = 400                                                             # a cut to 200 mg twice daily (Relay has not said what the cut doses are)
day = np.arange(1, TOY_DAYS + 1)                                              # day 1 to day 100
toy_history = {}                                                              # patient -> mg taken on each day
toy_history["A: never cut, missed 2 doses"] = np.where(np.isin(day, [40, 70]), PLANNED_PER_DAY - 300, PLANNED_PER_DAY)   # two single doses missed
toy_history["B: cut on day 15, stayed cut"] = np.where(day < 15, PLANNED_PER_DAY, CUT_PER_DAY)               # cut early, for good
toy_history["C: cut on day 15, back up 2 weeks later"] = np.where((day >= 15) & (day < 29), CUT_PER_DAY, PLANNED_PER_DAY)   # cut early, reversed
toy_history["D: cut on day 90"] = np.where(day < 90, PLANNED_PER_DAY, CUT_PER_DAY)                         # cut late
toy_planned = PLANNED_PER_DAY * TOY_DAYS                                      # 60,000 mg planned over 100 days
toy_rows = []                                                                 # one row per toy patient
for name, mg in toy_history.items():                                           # each toy patient's dose history
    cut = bool(np.any(mg == CUT_PER_DAY))                                     # counted as a "dose reduction"?
    toy_rows.append({"toy patient": name, "dose reduction?": "yes" if cut else "no",   # add this row to the list
                     "mg taken": int(mg.sum()), "mg planned": toy_planned, "dose intensity (%)": round(mg.sum() / toy_planned * 100, 1)})
toy_table = pd.DataFrame(toy_rows)                                            # collect into a table
display(toy_table)                                                            # show it

# %%
# ---- PLOT 5.1a (toy): what each toy patient took, day by day -----------------------------------------------------------------
plot_legend = ("one timeline per toy patient over the days on treatment, coloured by the dose taken "
               "each day (full dose, cut dose, or a day with a missed dose). The number at the right is the "
               "patient's dose intensity: mg taken divided by mg planned. Three of the four patients count as a dose "
               "reduction, but their dose intensities run from 71% to 96%.")   # the legend, printed under the chart
# Chart type: one horizontal timeline per patient. Alternatives: step lines of mg per day (they lie on top of each other on
# the many full-dose days), or one bar of total mg per patient (loses the timing, which is the point here).
dose_color = {600: PLUM_TONES[3], 400: PLUM, 300: GOLD}                       # full dose, cut dose, a day with one dose missed
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
names = list(toy_history)                                                     # the four toy patients, top to bottom
for row, name in enumerate(names):                                             # one timeline per toy patient
    mg = toy_history[name]                                                    # mg taken on day 1 ... day 100
    start = 0                                                                 # first day (index) of the current run of equal doses
    for d in range(1, TOY_DAYS + 1):                                          # walk along the days
        if d == TOY_DAYS or mg[d] != mg[start]:                               # the run ends here
            ax.barh(row, d - start, left=start + 0.5, height=0.55, color=dose_color[int(mg[start])], linewidth=0)   # horizontal bars
            start = d                                                         # the next run starts
    ax.text(TOY_DAYS + 2, row, f"{mg.sum() / toy_planned:.0%}", va="center", fontsize=NOTE_SIZE, color=INK)   # dose intensity
for mg_level, label in [(600, "full dose (300 mg BID)"), (400, "cut dose (200 mg BID)"), (300, "a day with one dose missed")]:   # three example dose levels
    ax.barh([0], [0], color=dose_color[mg_level], label=label)                # legend entries only
ax.set_yticks(range(len(names)))                                              # one row per patient
ax.set_yticklabels(names)                                                     # their histories
ax.invert_yaxis()                                                             # patient A at the top
ax.set_xlim(0, TOY_DAYS + 10)                                                 # room for the numbers at the right
ax.set_xticks([1, 15, 29, 40, 70, 90, 100])                                   # the days where something happens
ax.set_xlabel("Day on treatment (toy); number at right = dose intensity")     # x-axis title
ax.set_title("Toy example: three patients cut, dose intensity from 71% to 96% (toy)")   # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines through the rows
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, fontsize=NOTE_SIZE)   # colours, below the chart
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("5.1a", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Toy example 2: why a median of 99% fits 4 cut patients out of 11.** Put the three cut histories above, plus a fourth
# (cut on day 30 and stayed cut), together with seven patients who were never cut, as in the real 300 mg arm. Sorted from
# lowest to highest, the median is the 6th of 11. With only 4 of 11 cut, the 6th patient is always an uncut one, so the
# median reads about 99% however deep the 4 cuts were: they could be at 50%, or at 0%, and the median would not move.
# The **mean** does see them: about 94% here. Relay reports only medians.
#
# The same arithmetic explains the **400 mg arm**. There 7 of 10 were cut, more than half, so the middle patients are cut
# patients and the median falls to 77%. In the toy below, seven early cuts from 400 to 300 mg twice daily (75% of the
# planned dose) give exactly that; other histories could give it too.

# %%
# ---- Toy example 2: an arm of 11, with 4 cut, as in the real 300 mg arm ---------------------------------------------------------
day_cut_e = 30                                                                # a fifth toy history: cut on day 30, stayed cut
mg_e = np.where(day < day_cut_e, PLANNED_PER_DAY, CUT_PER_DAY)                # mg taken each day
cut_patients = [toy_history["B: cut on day 15, stayed cut"], toy_history["C: cut on day 15, back up 2 weeks later"],
                toy_history["D: cut on day 90"], mg_e]                         # the 4 cut patients
toy_arm_cut = np.array([mg.sum() / toy_planned * 100 for mg in cut_patients]) # their dose intensities (%)
toy_arm_uncut = np.array([98.0, 99.0, 99.0, 100.0, 100.0, 100.0, 100.0])      # 7 never cut (a few missed doses)
toy_arm = np.concatenate([toy_arm_cut, toy_arm_uncut])                        # the whole arm of 11
toy_order = np.argsort(toy_arm, kind="stable")                                # lowest to highest
toy_median, toy_mean = np.median(toy_arm), toy_arm.mean()                     # the two summaries
print(f"Toy arm of 11, 4 cut: dose intensities sorted {np.round(toy_arm[toy_order], 1)}")   # show the toy's result
print(f"Median (the 6th of 11) = {toy_median:.0f}%; mean = {toy_mean:.1f}%")   # show the toy's result

# ---- The same with 7 of 10 cut, as in the real 400 mg arm (planned 800 mg a day, cut to 600 mg) -------------------------------
toy_400_cut_days = [2, 3, 4, 6, 8, 10, 12]                                    # 7 patients cut early, on these days
toy_400_cut = np.array([(np.where(day < d, 800, 600).sum()) / (800 * TOY_DAYS) * 100 for d in toy_400_cut_days])   # their intensities (%)
toy_400 = np.concatenate([toy_400_cut, [99.0, 100.0, 100.0]])                 # plus 3 never cut
print(f"Toy arm of 10, 7 cut early from 400 to 300 mg: median = {np.median(toy_400):.1f}% (the 5th and 6th of 10 are both cut patients)")   # show the toy's result

# %%
# ---- PLOT 5.1b (toy): an arm of 11 with 4 cut: the median does not see the cuts ------------------------------------------------
plot_legend = ("the dose intensities of 11 toy patients, lowest first. Dark bars are the 4 patients "
               "with a dose cut, light bars the 7 never cut. The two horizontal lines are the median (the 6th of 11, "
               "an uncut patient) and the mean, as the legend says. So \"4 of 11 cut\" and \"a median dose intensity of "
               "99%\" can both be true.")   # the legend, printed under the chart
# Chart type: sorted bars. Alternatives: a dot strip (harder to count to the middle patient).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
is_cut = np.array([True] * len(toy_arm_cut) + [False] * len(toy_arm_uncut))[toy_order]   # cut or not, in sorted order
positions = np.arange(1, 12)                                                  # bar positions 1 to 11
ax.bar(positions[is_cut], toy_arm[toy_order][is_cut], width=BAR_SIZE, color=PLUM, label="dose cut (4)")   # dark = dose cut
ax.bar(positions[~is_cut], toy_arm[toy_order][~is_cut], width=BAR_SIZE, color=PLUM_TONES[3], label="never cut (7)")   # light = never cut
ax.axhline(toy_median, color=INK, linewidth=THIN_LINE, label=f"median {toy_median:.0f}% (6th of 11)")   # the median
ax.axhline(toy_mean, color=GOLD, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label=f"mean {toy_mean:.0f}%")   # the mean
ax.set_xticks(np.arange(1, 12))                                               # one tick per patient
ax.set_xlim(0.4, 11.6)                                                        # 11 bars
ax.set_ylim(0, 105)                                                           # dose intensity (%), bars from zero
ax.set_xlabel("Toy patients, lowest dose intensity first")                    # x-axis title
ax.set_ylabel("Dose intensity (%)")                                           # y-axis title
ax.set_title("Toy example: 4 of 11 cut, yet the median is 99% (toy)")        # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=4, fontsize=NOTE_SIZE)   # which mark is which, below the chart
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("5.1b", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **The real arms.** Both measures, from slide 16, side by side. The median drops only in the one arm where more than half
# the patients were cut.

# %%
# ---- The three real arms: two different measures from the same slide ------------------------------------------------------------
dose_cuts = dict(zip(ARMS, event_counts["Dose reduction for a side effect"]))   # patients with a dose cut: 1, 4, 7
arm_measures = pd.DataFrame({
    "arm": [f"{arm} mg BID" for arm in ARMS],
    "patients": [SAFETY_PATIENTS[arm] for arm in ARMS],
    "patients with a dose cut": [dose_cuts[arm] for arm in ARMS],
    "share cut (%)": [round(dose_cuts[arm] / SAFETY_PATIENTS[arm] * 100) for arm in ARMS],
    "more than half cut?": ["yes" if dose_cuts[arm] > SAFETY_PATIENTS[arm] / 2 else "no" for arm in ARMS],
    "median dose intensity (%)": [round(DOSE_TAKEN[arm] * 100) for arm in ARMS],
})                                                                             # one row per measure, one column per arm
display(arm_measures)                                                         # show it

# %% [markdown]
# **Were the cuts temporary?** Only partly known.
#
# - **100 mg twice daily: yes.** The one cut patient went from 100 to 75 mg twice daily for low-grade nausea, then back to
#   100 mg (slide 16, footnote 2; Don Bergstrom, Relay's head of R&D, on the call of 19 May 2026). That patient still
#   counts in "1 (9%)", which shows that the count includes cuts that were later reversed.
# - **300 mg twice daily: not disclosed.** On the same call Bergstrom said there were more cuts at 300 mg than at 100 mg,
#   that the cuts generally came early in treatment, and that patients kept good dose intensity. Both 300 mg case studies
#   presented on the call had no dose changes: the 12-year-old with CLOVES (no dose modifications at week 32) and P11, the
#   facial lymphatic malformation (no interruptions or reductions at week 24). Early cuts that stayed would give those 4
#   patients low dose intensities, like toy patient B; early cuts that were reversed would look like toy patient C. The
#   99% median fits either.
# - **What would settle it:** the mean dose intensity by arm, or each patient's dosing history. Neither is public; it is
#   a question for the 14 December update.
#
# **Source.** Relay's vascular-anomalies call of 19 May 2026, from the transcript bundle: the answer on dose cuts by arm
# (page 75) and the two 300 mg case studies (page 67).

# %%
show_source("transcript_issva_2026-05_p75_reductions_by_arm.jpg", "Relay call, 19 May 2026 (transcripts p. 75): dose cuts by arm")   # screenshot of the source

# %%
show_source("transcript_issva_2026-05_p67_case_study_clove.jpg", "Relay call, 19 May 2026 (transcripts p. 67): 300 mg case study, CLOVES")   # screenshot of the source

# %%
show_source("transcript_issva_2026-05_p67_case_study_p11.jpg", "Relay call, 19 May 2026 (transcripts p. 67): 300 mg case study, P11")   # screenshot of the source

# %% [markdown]
# **Does it matter for the forecast?** Since version 25 the main response curve (Section 3b) leaves the 300 mg arm out,
# so the 300 mg arm's dose intensity cannot move this report's once-daily forecast at all. It did matter for the curve of
# version 24, which used all three arms and gave every patient the arm's average blood level as taken (measured level times
# the arm's share of its dose: setting `DOSE_TAKEN`, 99% for 300 mg, the reported median). If the 4 cut patients stayed cut,
# the arm's true average share is lower, perhaps around 90% (toy example 2's mean is 94% with two of its four cuts reversed
# or late). The check below refits that all-arm curve with the 300 mg arm at every share from 80% to 100% and reads off the
# once-daily forecast each time. It is kept because the frozen forecast and Appendix A13b use all three arms.
# %%
# ---- Does it matter for the forecast? Refit the response model with the 300 mg arm at other shares of its dose -----------------
# The response model (Section 3b) gives each patient the arm's average level as taken: measured level x DOSE_TAKEN. Here the
# 300 mg arm's share runs from 80% to 100% (the model uses 99%, the reported median); the other arms are unchanged. Each
# refit weighs the same 41 x 41 x 41 candidate curves as Section 3b, and the once-daily forecast is read off with the exact
# weights (no random draws), so this check uses no random numbers and changes no other result.
shares_300 = np.round(np.arange(0.80, 1.0001, 0.01), 2)                       # 80%, 81%, ..., 100%
sensitivity_rows = []                                                         # one row per share
for share in shares_300:                                                       # each assumed share of the dose taken in the 300 mg arm
    test_level = {100: arm_level[100], 300: bid_day[300].mean() * share, 400: arm_level[400]}   # arm levels for this test
    test_inputs = np.column_stack([np.log([test_level[arm] for arm in arm_of_patient]), log_volume])   # the two inputs
    test_centre, test_spread = test_inputs.mean(axis=0), test_inputs.std(axis=0)   # put them on a common scale, as in 3b
    test_X = np.column_stack([np.ones(N_KNOWN), (test_inputs - test_centre) / test_spread])   # a 1, then the two scaled inputs, for this test
    test_weight = fit_yes_no(test_X, week12_response, grid_three)             # weigh every candidate curve
    qd_level_scaled = (np.log(qd_fed.mean()) - test_centre[0]) / test_spread[0]   # once daily with food, on this fit's scale
    qd_sizes_scaled = (log_volume - test_centre[1]) / test_spread[1]          # the 20 lesion sizes, on this fit's scale
    linear = grid_three[:, [0]] + grid_three[:, [1]] * qd_level_scaled + grid_three[:, [2]] * qd_sizes_scaled[None, :]   # every candidate's score at once daily, for each lesion
    qd_rate = (1 / (1 + np.exp(-linear))).mean(axis=1)                        # each candidate curve's once-daily response rate
    order = np.argsort(qd_rate)                                               # rates from low to high
    cumulative = np.cumsum(test_weight[order])                                # weight gathered so far
    sensitivity_rows.append({"300 mg dose intensity (%)": round(share * 100),  # add this row to the list
                             "300 mg arm level (ng/mL)": round(test_level[300]),
                             "once daily, fed: response chance (%)": test_weight @ qd_rate * 100,
                             "10th percentile (%)": qd_rate[order][np.searchsorted(cumulative, 0.1)] * 100,
                             "90th percentile (%)": qd_rate[order][np.searchsorted(cumulative, 0.9)] * 100})
sensitivity_300 = pd.DataFrame(sensitivity_rows)                              # collect into a table
at_share = lambda s: sensitivity_300.set_index("300 mg dose intensity (%)").loc[s, "once daily, fed: response chance (%)"]   # a short way to read the table at one share
shift_at_90 = at_share(90) - at_share(99)                                     # change from the model's 99% to 90%
print(f"Once daily with food: {at_share(99):.1f}% with the 300 mg arm at 99% (model); {at_share(90):.1f}% at 90% "   # show the result as a sentence
      f"({shift_at_90:+.1f} points); {at_share(85):.1f}% at 85%; {at_share(80):.1f}% at 80%")
display(sensitivity_300[sensitivity_300["300 mg dose intensity (%)"].isin([80, 85, 90, 95, 99, 100])].round(1))   # a few rows

# %%
# ---- PLOT 5.1c: the once-daily forecast against the 300 mg arm's dose intensity -------------------------------------------------
plot_legend = ("the once-daily (with food) week-12 response chance from a model refitted to all three arms (line), "
               "with the band holding 80% of the weight, as the share of the dose assumed taken in the 300 mg "
               "twice-daily arm falls from 100% to 80% (the axis runs from high to low). Marked: the model's 99% (as "
               "reported) and a 90% test.")   # the legend, printed under the chart
# Chart type: a line with a band. Alternatives: a table only (above).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
x = sensitivity_300["300 mg dose intensity (%)"]                              # 80 to 100
ax.fill_between(x, sensitivity_300["10th percentile (%)"], sensitivity_300["90th percentile (%)"], color=COLOR_QD_FED,
                alpha=BAND_ALPHA, linewidth=0, label="80% of the weight")    # the band
ax.plot(x, sensitivity_300["once daily, fed: response chance (%)"], color=COLOR_QD_FED, label="400 mg once daily with food")   # the forecast
for share, text in [(99, "model: 99% (reported median)"), (90, "test: 90%")]:   # the two marked shares
    ax.axvline(share, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # a vertical reference line
    ax.text(share - 0.3, 94, text, color=INK_SOFT, fontsize=NOTE_SIZE, ha="left")   # just right of its line (the axis runs high to low)
ax.set_xlim(80, 100)                                                          # shares shown
ax.set_xticks([100, 95, 90, 85, 80])                                          # every 5%
ax.set_ylim(0, 100)                                                           # chances
ax.invert_xaxis()                                                             # full dose on the left, lower shares to the right
ax.set_xlabel("Assumed share of the dose taken in the 300 mg BID arm (%)")    # x-axis title
ax.set_ylabel("Week-12 response chance (%)")                                  # y-axis title
ax.set_title(f"If the 300 mg arm took 90%, the once-daily forecast moves {shift_at_90:+.1f} points")   # chart title
ax.legend(loc="lower left", fontsize=NOTE_SIZE)                               # which mark is which
plot_source = ("this report's response curve (Section 3b), fitted to the 100 mg and 400 mg arms of Sisk et al., "
               'ISSVA 2026, late-breaking presentation, slide 7 (per-patient table), refitted on all arms with the '
               "300 mg arm's dose taken from 80% to 100% (Section 5a); Relay, May 2026 update, slide 16 (side "
               'effects, dose reductions, dose intensity)')   # where the data come from, printed under the chart
show_plot("5.1c", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Reading it.** Even for the all-arm curve it barely matters. At 90% the 300 mg arm's level falls from about 4,616 to
# 4,197 ng/mL, still above once daily with food (3,591), and the all-arm once-daily forecast moves from 61.5% to 62.2% (+0.6
# points); even at 80% it moves only +1.2 points. The direction is up, because the 300 mg arm's 6 of 6 responders then sit
# at a lower level, closer to once daily. For this report's curve, which leaves the 300 mg arm out, the change is zero. So
# the dose-cut question matters for the picture of tolerability at 300 mg, not for the forecast. (Section 3g asks the
# opposite question: what if once-daily patients take less than their full dose.)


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
    row = {"outcome": event, "odds x per doubling of level": np.exp(np.median(safety_coef[event][:, 1]) * np.log(2) / safety_spread)}   # a new table row for this outcome
    for column, name in enumerate(COMPARE):                                   # the model's chance at each regimen
        row[name + " (%)"] = event_at[event][:, column].mean() * 100           # the model's chance at each regimen
    qd_draws = event_at[event][:, COMPARE.index("400 mg QD fed")] * 100       # once daily with food
    row["400 mg QD fed, 80% range"] = f"{np.percentile(qd_draws, 10):.0f} to {np.percentile(qd_draws, 90):.0f}"   # once daily's 80% range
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
                     ("High blood sugar", "High blood sugar: probably overstated at 300 mg (pre-diabetes)")]:   # two outcomes, two separate charts
    a, b = safety_coef[event][:, [0]], safety_coef[event][:, [1]]             # plausible curves
    curve_draws = 1 / (1 + np.exp(-(a + b * ((np.log(safety_axis) - safety_centre) / safety_spread)[None, :])))   # draws x levels
    fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                   # a new single chart
    ax.fill_between(safety_axis, np.percentile(curve_draws, 10, axis=0) * 100, np.percentile(curve_draws, 90, axis=0) * 100,   # a shaded band between two lines
                    color=GOLD, alpha=BAND_ALPHA, linewidth=0, label="80% of plausible curves")
    ax.plot(safety_axis, curve_draws.mean(axis=0) * 100, color=GOLD, label="Fitted curve")   # the average curve
    for k, arm in enumerate(ARMS):                                            # observed arm rates
        ax.plot(full_level[arm], event_counts[event][k] / SAFETY_PATIENTS[arm] * 100, MARKER, color=COLOR_ARM[arm],   # draw a line or dots
                markersize=MARKER_SIZE + 2, label=f"{arm} mg BID: {event_counts[event][k]} of {SAFETY_PATIENTS[arm]}")
    qd_marks = [(qd_fed.mean(), COLOR_QD_FED, "QD fed")]                      # once daily with food
    if SHOW_FASTED:                                                           # fasted too, only if switched on (Section 0b)
        qd_marks.insert(0, (qd_fasted.mean(), COLOR_QD_FASTED, "QD fasted"))   # with the fasted setting on, add the fasted mark first
    for level, color, name in qd_marks:                                       # once daily
        ax.axvline(level, color=color, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # a vertical reference line
        ax.text(level * 1.02, 92, name, color=color, fontsize=NOTE_SIZE)       # a label written on the chart
    ax.set_xscale("log")                                                      # log levels
    ax.set_xticks([1500, 2500, 4000, 6000, 8000])                             # readable ticks
    ax.set_xticklabels(["1,500", "2,500", "4,000", "6,000", "8,000"])          # x-axis tick labels
    ax.xaxis.set_minor_formatter(plt.NullFormatter())                         # no labels on in-between ticks
    ax.set_ylim(0, 100)                                                       # chances
    ax.set_xlabel("Average blood level at full dose (ng/mL, log scale)")      # x-axis title
    ax.set_ylabel(f"{event} (%)")                                             # y-axis title
    ax.set_title(title)                                                       # chart title
    ax.legend(loc="upper left", fontsize=NOTE_SIZE)                           # which mark is which
    plot_source = ('Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity); side-effect curves '
               'fitted in Section 5a; blood levels from Section 2')   # where the data come from, printed under the chart
    plot_legend = ("the chance of a side-effect outcome (vertical axis) against the average blood level at full dose "
                   "(horizontal axis, log scale). The gold line is the fitted chance at each blood level, the band holds "
                   "the middle 80% of the plausible curves, and the dots are the arms' observed rates (100, 300 and 400 "
                   "mg twice daily). The teal dashed line marks 400 mg once daily with food.")   # the legend, printed under the chart
    show_plot("5.2" if event == "Dose reduction for a side effect" else "5.3", plot_legend, plot_source)   # draw the chart (and save a copy)

# %% [markdown]
# **What they show.** Each doubling of the blood level multiplies the odds of a dose reduction by about 4.1, and the odds
# of high blood sugar by about 4.1 as well. For response the same factor is about 2.0 (Section 3b). So side effects rise
# faster with exposure than response does. That difference is what makes a lower exposure attractive. At 400 mg once
# daily with food the model puts the chance of a dose reduction at about 29% (80% range 17% to 42%), against 10% on 100 mg
# and 41% on 300 mg twice daily; for high blood sugar, about 20% (10% to 31%).

# %% [markdown]
# **High blood sugar needs a caveat.** Six of the eight patients who were pre-diabetic at the start were in the
# 300 mg arm, and Relay says most high-blood-sugar events were in pre-diabetic patients. So the 300 mg rate, and with it
# the slope of the curve and the once-daily estimate, are probably too high.
#
# ### 5b. Is 400 mg once daily a sweet spot?
#
# **Net benefit** = `BENEFIT_WEIGHT` x chance of a response - `DOSE_CUT_WEIGHT` x chance of a dose reduction, both in
# percentage points. Since version 30 a point of benefit counts 1.5 times a point of dose-reduction chance
# (`BENEFIT_WEIGHT` = 1.5, `DOSE_CUT_WEIGHT` = 1); up to version 29 both counted the same. The weights are a judgement,
# not a fact: a response is the reason to take the drug, and a dose cut is a cost that patients usually recover from.
#
# **Toy example.** A regimen with 60% responses and 30% dose reductions scores 1.5 x 60 - 30 = 60 points; one with 40%
# and 10% scores 1.5 x 40 - 10 = 50. With equal weights both would score 30. Giving benefit more weight favours the
# regimen that gives more of it, even at the cost of more dose cuts.
#
# For each pair of plausible curves (one for response, one for dose reductions) the regimen with the highest net
# benefit is noted; the table counts how often each regimen comes out best.

# %%
# ---- Net benefit at each regimen, for every pair of plausible curves ----------------------------------------------------------
response_at = np.column_stack([response_chance(compare_level[name], forecast_volume, coef).mean(axis=1) for name in COMPARE])   # draws x regimens
net = (BENEFIT_WEIGHT * response_at - DOSE_CUT_WEIGHT * event_at["Dose reduction for a side effect"]) * 100   # net benefit in points
net_equal = (response_at - event_at["Dose reduction for a side effect"]) * 100   # the same with equal weights (up to version 29)
best = np.argmax(net, axis=1)                                                 # the best regimen in each pair of draws
net_table = pd.DataFrame({"regimen": COMPARE, "response (%)": response_at.mean(axis=0) * 100,
                          "dose reduction (%)": event_at["Dose reduction for a side effect"].mean(axis=0) * 100,
                          "net benefit (points)": net.mean(axis=0),
                          "net benefit, equal weights (v29)": net_equal.mean(axis=0),
                          "best in this share of draws (%)": [np.mean(best == k) * 100 for k in range(len(COMPARE))]})   # collect into a table
display(net_table.round(0))                                                   # show it
qd_column, column_300, column_100 = COMPARE.index("400 mg QD fed"), COMPARE.index("300 mg BID fed"), COMPARE.index("100 mg BID fed")   # the column of each regimen in the draws
qd_beats_300 = np.mean(net[:, qd_column] > net[:, column_300])                # once daily scores higher than 300 mg BID
qd_beats_100 = np.mean(net[:, qd_column] > net[:, column_100])                # ... and than 100 mg BID
print(f"Once daily with food beats 300 mg BID in {qd_beats_300:.0%} of draws, and 100 mg BID in {qd_beats_100:.0%} "   # show the result as a sentence
      f"(equal weights: {np.mean(net_equal[:, qd_column] > net_equal[:, column_300]):.0%} and "
      f"{np.mean(net_equal[:, qd_column] > net_equal[:, column_100]):.0%})")

# %% [markdown]
# **Where does alpelisib come? (added in version 30)** The same score can be worked out for alpelisib in EPIK-P1, from
# published counts:
#
# * **Response:** a 20% fall at week 24, unconfirmed, counted like zovegalisib (Section 6a): 5 of 9 adults on 250 mg, 12 of
#   32 patients of all ages (FDA review, Table 7; Canaud et al. 2023).
# * **Depth:** the median and mean change in summed target-lesion volume at week 12 and week 24 (FDA review, Table 21;
#   screenshot in 6b).
# * **Dose cuts:** a dose reduction because of a side effect, counted by the FDA: 3 of 18 adults (17%), none of 39
#   children, 3 of 57 in all (5%) (FDA review, Table 31, printed p. 131; screenshot below). Novartis counted 4 of 18 adults
#   with a dose reduction "for safety management" (22%, p. 52); the code shows that count too.
#
# **Read with care.** EPIK-P1 looked back at the charts of patients treated under compassionate use, so side effects and
# dose changes may be under-recorded compared with a prospective trial like ReInspire. Its patients were on drug longer
# (mean 22 months, Section 6e), which gives more time for a dose cut and tilts the other way. Children took 50 mg, a low
# dose, and none had a dose cut; zovegalisib's Part 1 had 14 adults among its 20 scanned patients, so the adult row is
# the closer comparison. The alpelisib response is read at week 24, zovegalisib's at week 12; the depth at week 12 rests
# on only 4 adults. Benefit and dose cuts come from different groups of patients (those scanned, those treated).
#
# **The ranges drawn for alpelisib.** Only counts are published, so each range is the range of plausible true rates for
# that count: start from "every rate equally likely", update with the count (a beta curve), and keep the middle 80%. For
# 3 dose cuts in 18 adults that gives 10% to 32%. The shrinkage has no range, because the changes of single patients are
# not published.

# %%
show_source("fda_review_p131_table31_dose_reductions.jpg", "FDA review of Vijoice, printed p. 131, Table 31: dose reduction due to an adverse event, 3 of 18 adults, 0 of 39 children, 3 of 57 in all")   # screenshot of the source

# %%
# ---- Alpelisib (EPIK-P1) on the net-benefit measures: FDA review Tables 7, 21 and 31; Canaud et al. 2023 ---------------------------
alp_net_text = """group,responders,scanned,cut,treated,median_w12,mean_w12,n_w12,median_w24,mean_w24,n_w24
Alpelisib adults (250 mg),5,9,3,18,-19.31,-19.77,4,-20.93,-19.69,9
Alpelisib all ages,12,32,3,57,-17.17,-18.85,18,-9.01,-13.66,31
"""
alp_net = pd.read_csv(io.StringIO(alp_net_text)).set_index("group")          # one row per group
alp_net["response (%)"] = alp_net["responders"] / alp_net["scanned"] * 100    # week 24, a 20% fall, unconfirmed
alp_net["dose cut (%)"] = alp_net["cut"] / alp_net["treated"] * 100           # dose reduction for a side effect (FDA count)
for col, count, total in [("response", "responders", "scanned"), ("dose cut", "cut", "treated")]:   # 80% range of each true rate
    alp_net[f"{col}: 80% range"] = [f"{beta_dist.ppf(0.1, 1 + c, 1 + n - c) * 100:.0f} to {beta_dist.ppf(0.9, 1 + c, 1 + n - c) * 100:.0f}"
                                    for c, n in zip(alp_net[count], alp_net[total])]   # 80% range of each alpelisib rate (beta curve from the count)
alp_net["net on response (week 24)"] = BENEFIT_WEIGHT * alp_net["response (%)"] - DOSE_CUT_WEIGHT * alp_net["dose cut (%)"]   # net benefit on response: 1.5 x response minus dose cuts
alp_net["net on depth, median (week 12)"] = BENEFIT_WEIGHT * -alp_net["median_w12"] - DOSE_CUT_WEIGHT * alp_net["dose cut (%)"]   # net benefit on depth: 1.5 x median shrinkage minus dose cuts
alp_net["net on depth, mean (week 12)"] = BENEFIT_WEIGHT * -alp_net["mean_w12"] - DOSE_CUT_WEIGHT * alp_net["dose cut (%)"]   # ... with the mean shrinkage
alp_net["net on depth, median (week 24)"] = BENEFIT_WEIGHT * -alp_net["median_w24"] - DOSE_CUT_WEIGHT * alp_net["dose cut (%)"]   # ... with the median at week 24
display(alp_net.drop(columns=["responders", "scanned", "cut", "treated"]).round(1))   # show it
adult_cut_novartis = 4 / 18 * 100                                             # Novartis's count of adults with a dose reduction
print(f"Adults with Novartis's count of dose cuts (4 of 18, {adult_cut_novartis:.0f}%): net on response "
      f"{BENEFIT_WEIGHT * alp_net.loc['Alpelisib adults (250 mg)', 'response (%)'] - DOSE_CUT_WEIGHT * adult_cut_novartis:+.0f}, "
      f"net on depth (median, week 12) {BENEFIT_WEIGHT * -alp_net.loc['Alpelisib adults (250 mg)', 'median_w12'] - DOSE_CUT_WEIGHT * adult_cut_novartis:+.0f}")   # show the result as a sentence
ALP_STYLE = {"Alpelisib adults (250 mg)": (COLOR_ALPELISIB, "alpelisib adults, 250 mg"),
             "Alpelisib all ages": (GOLD_TONES[3], "alpelisib, all ages")}   # colour and short name for the charts

# %%
# ---- PLOT 5.4: net benefit against blood level -----------------------------------------------------------------------------------
plot_legend = ('1.5 x response chance minus dose-reduction chance (in points) along the blood level, with its 80% band '
               '(the middle 80% of the plausible curves for response and for dose cuts) and the regimens marked. Gold dashed lines: alpelisib in EPIK-P1 on the same score (response at week '
               "24, dose cuts as counted by the FDA); they are not placed on zovegalisib's blood-level scale.")   # the legend, printed under the chart
# Chart type: a line with a band and markers. Alternatives: bars of net benefit per regimen (table above).
response_curve = np.column_stack([response_chance(level, forecast_volume, coef).mean(axis=1) for level in safety_axis])   # draws x levels
a, b = safety_coef["Dose reduction for a side effect"][:, [0]], safety_coef["Dose reduction for a side effect"][:, [1]]   # the dose-reduction curves' coefficients
reduction_curve = 1 / (1 + np.exp(-(a + b * ((np.log(safety_axis) - safety_centre) / safety_spread)[None, :])))   # draws x levels
net_curve = (BENEFIT_WEIGHT * response_curve - DOSE_CUT_WEIGHT * reduction_curve) * 100   # draws x levels
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.fill_between(safety_axis, np.percentile(net_curve, 10, axis=0), np.percentile(net_curve, 90, axis=0), color=GREY, alpha=BAND_ALPHA, linewidth=0)   # a shaded band between two lines
ax.plot(safety_axis, net_curve.mean(axis=0), color=INK, label="Net benefit (1.5 x response - dose reduction)")   # the average
for group, row in alp_net.iterrows():                                         # alpelisib, as horizontal lines
    ax.axhline(row["net on response (week 24)"], color=ALP_STYLE[group][0], linestyle="--", linewidth=THIN_LINE * 1.5)   # a horizontal reference line
    ax.text(safety_axis.max(), row["net on response (week 24)"] + 1.5, f"{ALP_STYLE[group][1]} (week 24): "   # a label written on the chart
            f"{row['net on response (week 24)']:+.0f}", color=GOLD_TONES[0], fontsize=NOTE_SIZE, ha="right", va="bottom")
for k, name in enumerate(COMPARE):                                            # mark each regimen
    if "fasted" in name and not SHOW_FASTED:                                # the fasted projection only if SHOW_FASTED is on (Section 0b)
        continue                                                               # skip to the next one
    color = regimen_color.get(name, COLOR_ARM[400])                           # its colour
    ax.plot(compare_level[name], net[:, k].mean(), MARKER, color=color, markersize=MARKER_SIZE + 2)   # draw a line or dots
    ax.text(compare_level[name], net[:, k].mean() + 4, name.replace(" fed", ""), color=INK, fontsize=NOTE_SIZE, ha="center")   # a label written on the chart
ax.axhline(0, color=INK_SOFT, linewidth=THIN_LINE)                            # zero line
ax.set_xscale("log")                                                          # log levels
ax.set_xticks([1500, 2500, 4000, 6000, 8000])                                 # readable ticks
ax.set_xticklabels(["1,500", "2,500", "4,000", "6,000", "8,000"])              # x-axis tick labels
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_xlabel("Average blood level (ng/mL, log scale)")                       # x-axis title
ax.set_ylabel("Net benefit (points)")                                         # y-axis title
ax.set_title("Net benefit is flat from 100 mg BID to once daily, then falls; alpelisib scores higher at week 24")  # chart title
ax.legend(loc="lower left")                                                   # the line
plot_source = ("Zovegalisib: this report's response curve (Section 3b), fitted to the 100 mg and 400 mg arms of Sisk "
               'et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table) and the dose-cut curve '
               'of Section 5a (Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity)). '
               'Alpelisib: FDA review of Vijoice (NDA 215039), Table 31 (dose cuts), Table 7 and Canaud et al., '
               'Genet Med 2023 (EPIK-P1) (responses)')   # where the data come from, printed under the chart
show_plot("5.4", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading it.** Response rises with exposure, but dose reductions rise faster. With a point of benefit counted 1.5
# times a point of dose cuts, the net benefit is flat from 100 mg twice daily to 400 mg once daily with food, and falls
# beyond: 300 mg twice daily scores lower, and 400 mg twice daily lower still. The grey band is wide: the middle 80% of
# the plausible pairs of curves (one for response, one for dose cuts) spans about 50 points. With equal weights (version
# 29 and earlier) the curve fell all the way from 100 mg; a heavier weight on benefit favours the higher doses (change
# `BENEFIT_WEIGHT` or `DOSE_CUT_WEIGHT` in Section 0 to see).
#
# **Where alpelisib comes.** The two gold lines are alpelisib on the same score: +67 for adults on 250 mg (56% responding
# at week 24, 17% with a dose cut) and +51 for all ages (38%, 5%). Both sit above every zovegalisib regimen. Three things
# explain most of the gap, and none of them is a better drug: alpelisib's responses are counted at week 24 against week
# 12 for zovegalisib, and lesions keep shrinking; its dose cuts come from a look-back at medical charts, which records
# fewer than a prospective trial; and most of its patients were children on a low dose with no dose cuts at all. Plot 5.6a
# compares depth at the same week (week 12), where the gap mostly closes.

# %% [markdown]
# **The numbers.** Net benefit (1.5 x response minus dose cuts), in points: 38 for 100 mg twice daily, 38 for 400 mg once
# daily with food, 33 for 300 mg and 23 for 400 mg twice daily (with equal weights: 22, 16, 8 and -6). Once daily with
# food beats 300 mg twice daily in 70% of the plausible pairs of curves, and 100 mg twice daily in 50%: a coin toss. So
# on this score once daily is level with 100 mg twice daily and probably better than the higher doses. The score treats a
# response at 100 mg as worth as much as one at higher doses, although 100 mg's responses were shallow (Section 1); Plot
# 5.6a scores depth instead.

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
    ("Daily AUC (ng.h/mL)", *[exposure_table.loc[n, "AUC over 24 h (ng.h/mL)"] for n in ["100 mg BID fed", "400 mg QD fed", "400 mg QD fasted", "300 mg BID fed"]], ",.0f"),
    ("Trough level (ng/mL)", *[exposure_table.loc[n, "trough (ng/mL)"] for n in ["100 mg BID fed", "400 mg QD fed", "400 mg QD fasted", "300 mg BID fed"]], ",.0f"),
    ("Hours a day above IC80", *[exposure_table.loc[n, "hours above IC80, average over patients"] for n in ["100 mg BID fed", "400 mg QD fed", "400 mg QD fasted", "300 mg BID fed"]], ".0f"),
    ("Pathway inhibition (% of max)", *[exposure_table.loc[n, "inhibition, share of maximum (%)"] for n in ["100 mg BID fed", "400 mg QD fed", "400 mg QD fasted", "300 mg BID fed"]], ".0f"),
    ("Week-12 response (%)", p_100.mean() * 100, p_qd_fed.mean() * 100, p_qd_fasted.mean() * 100, p_300.mean() * 100, ".0f"),
    ("Dose reduction (%)", *[event_at["Dose reduction for a side effect"][:, column[n]].mean() * 100 for n in ["100 mg BID fed", "400 mg QD fed", "400 mg QD fasted", "300 mg BID fed"]], ".0f"),
    ("High blood sugar (%)", *[event_at["High blood sugar"][:, column[n]].mean() * 100 for n in ["100 mg BID fed", "400 mg QD fed", "400 mg QD fasted", "300 mg BID fed"]], ".0f"),
]
ladder = pd.DataFrame([m[:5] for m in measures], columns=["measure", "100 mg BID", "400 mg QD fed", "400 mg QD fasted", "300 mg BID"]).set_index("measure")   # collect into a table
ladder["QD fed: % of the way from 100 to 300 mg BID"] = (ladder["400 mg QD fed"] - ladder["100 mg BID"]) / (ladder["300 mg BID"] - ladder["100 mg BID"]) * 100   # where once daily sits between 100 and 300 mg BID (0% to 100%)
ladder["QD fasted: % of the way"] = (ladder["400 mg QD fasted"] - ladder["100 mg BID"]) / (ladder["300 mg BID"] - ladder["100 mg BID"]) * 100   # ... and once daily fasted
display(ladder.round(0))                                                      # show it
print("Once daily with food sits between 100 and 300 mg BID on every measure:", bool(ladder["QD fed: % of the way from 100 to 300 mg BID"].between(0, 100).all()))   # show the result as a sentence

# %%
# ---- PLOT 5.5: where once daily sits between 100 mg and 300 mg twice daily, on each measure ---------------------------------------
plot_legend = ('one row per measure. 0% (left line) = 100 mg BID, 100% (right line) = 300 mg BID. Filled dot: 400 mg '
               'once daily with food (a hollow dot marks fasted dosing when the fasted setting of Section 0b is on). The text gives the actual values '
               '(100 mg BID / QD fed / 300 mg BID).')   # the legend, printed under the chart
# Chart type: a dot plot on a common 0-100% scale (measures have different units). Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
rows_y = np.arange(len(ladder))[::-1]                                         # first measure at the top
for edge, label in [(0, "100 mg BID"), (100, "300 mg BID")]:                  # the two reference doses
    ax.axvline(edge, color=COLOR_ARM[100] if edge == 0 else COLOR_ARM[300], linewidth=LINE_WIDTH)   # a vertical reference line
    ax.text(edge, len(ladder) - 0.35, label, color=INK, fontsize=NOTE_SIZE, ha="center")   # a label written on the chart
ax.hlines(rows_y, 0, 100, color=GRID_COLOR, linewidth=LINE_WIDTH * 2, zorder=1)   # a track per measure
if SHOW_FASTED:                                                               # fasted only if switched on (Section 0b)
    ax.plot(ladder["QD fasted: % of the way"], rows_y, MARKER, markerfacecolor="white", markeredgecolor=COLOR_QD_FASTED,   # draw a line or dots
            markeredgewidth=2, markersize=MARKER_SIZE + 2, linestyle="none", label="400 mg QD fasted", zorder=3)
ax.plot(ladder["QD fed: % of the way from 100 to 300 mg BID"], rows_y, MARKER, color=COLOR_QD_FED, markersize=MARKER_SIZE + 3,   # draw a line or dots
        linestyle="none", label="400 mg QD with food", zorder=4)
for y, (measure, row) in zip(rows_y, ladder.iterrows()):                      # print the actual values
    unit = [m[5] for m in measures if m[0] == measure][0]                     # number format for this measure
    ax.text(103, y, f"{row['100 mg BID']:{unit}} / {row['400 mg QD fed']:{unit}} / {row['300 mg BID']:{unit}}",   # a label written on the chart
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
plot_source = ("this report's rebuild of the once-daily day (Section 2b) from Relay, Vascular Anomalies Update, May "
               '2026, slide 11 (day-15 blood levels, with food) and Shen et al., ACCP 2026, poster 704, Figure 4 '
               '(one 600 mg dose in healthy volunteers); food effect from Varkaris et al., ESMO TAT 2026, slide 5 '
               "(food effect); this report's response curve (Section 3b), fitted to the 100 mg and 400 mg arms of "
               'Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); side-effect curves '
               'of Section 5a (Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity)); '
               "Varkaris et al., AACR 2023, slide 10 (inhibition measured with patients' plasma)")   # where the data come from, printed under the chart
show_plot("5.5", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading it.** With food, once daily lands inside the range on every measure: about three quarters of the way to
# 300 mg on hours above IC80, pathway inhibition and response (72-79%), two thirds on average level and daily AUC (the same
# measure in other units, Section 2g), and only a little over halfway on trough level, dose reductions and high blood
# sugar (52-61%). That gap is the sweet-spot argument: most of 300 mg's benefit for a smaller share of its side effects.
# With the version-25 response curve the gap in response is smaller in points (once daily 45% against 50% on 300 mg twice
# daily), because the curve is flatter. Without food once daily slides towards 100 mg twice daily.

# %% [markdown]
# ### 5d. Benefit against cost, in one chart
#
# Plot 5.6 puts the two sides of the trade on two axes: the chance of a response (benefit, up) against the chance of a
# dose reduction (cost, right). A regimen further up and to the left is better. The thin diagonal lines join points of
# equal net benefit (response minus dose reduction), so they show the score of 5b directly.

# %% [markdown]
# **Alpelisib as adults use it in practice (added in version 33).** EPIK-P1's adults were mostly kept on the full 250 mg
# dose (14 of 18 never had a dose cut). Prescriptions say that in practice it is the other way round. Only about 12% of
# Vijoice fills in the last 12 months were the 250 mg tablet, which only adults take (IQVIA, broker note of 12 March 2026,
# page 7; Section 6c). If adults write a third of all fills (`ADULT_SHARE`), about 37% of adults are on 250 mg and 63% on
# a lower dose. So the real-world point on Plot 5.6 is:
#
# * **Dose cuts:** the share of adults on a lower dose, 63%. Its line runs from 51% to 76%, the result if adults wrote
#   a quarter or a half of the fills instead of a third (`ADULT_SHARE_TESTS`). Some of these adults may have started on
#   the lower dose rather than been cut, so this is an upper estimate of cuts for side effects.
# * **Response:** adults on 250 mg respond like EPIK-P1's adults (5 of 9 at week 24), and adults on the lower dose like
#   EPIK-P2's adults on 125 mg (9 of 54, confirmed by week 48). Each count gives a beta curve of plausible true rates
#   (every rate equally likely, updated with the count); the two are mixed 37 : 63, draw by draw, as in Section 6d. The
#   result is about 31%, with the middle 80% of the draws as its line.
#
# The 250 mg share of fills is typed in here from Section 6c, which computes it from the IQVIA data and checks that it
# matches.

# %%
# ---- Alpelisib adults in real-world use: response and share on a reduced dose ------------------------------------------------
SHARE_250_OF_FILLS = 0.1223                                                   # 250 mg share of Vijoice fills, last 12 months (Section 6c checks it)
rng_real_world = np.random.default_rng(32)                                    # own random numbers (the main stream is untouched)
real_world_full = {s: min(1.0, SHARE_250_OF_FILLS / s) for s in ADULT_SHARE_TESTS}   # adults on 250 mg, for each guess of the adult share
full_share = real_world_full[ADULT_SHARE]                                     # the base case: about 37%
rate_250_draws = rng_real_world.beta(1 + 5, 1 + 9 - 5, N_DRAWS)               # EPIK-P1 adults on 250 mg: 5 of 9 at week 24
rate_125_draws = rng_real_world.beta(1 + 9, 1 + 54 - 9, N_DRAWS)              # EPIK-P2 adults on 125 mg: 9 of 54 by week 48
real_world_response = (full_share * rate_250_draws + (1 - full_share) * rate_125_draws) * 100   # the mix, draw by draw (%)
real_world_cut = (1 - full_share) * 100                                       # adults on a lower dose (%)
real_world_cut_range = sorted((1 - v) * 100 for v in (real_world_full[min(ADULT_SHARE_TESTS)], real_world_full[max(ADULT_SHARE_TESTS)]))   # the range of adults on a lower dose, for the smallest and largest adult share
real_world_net = BENEFIT_WEIGHT * real_world_response.mean() - DOSE_CUT_WEIGHT * real_world_cut   # net benefit: 1.5 x response minus dose cuts
print(f"Alpelisib adults in practice: {full_share:.0%} on 250 mg; response {real_world_response.mean():.0f}% "   # show the result as a sentence
      f"(80% range {np.percentile(real_world_response, 10):.0f}% to {np.percentile(real_world_response, 90):.0f}%); "
      f"on a lower dose {real_world_cut:.0f}% ({real_world_cut_range[0]:.0f}% to {real_world_cut_range[1]:.0f}%); "
      f"net benefit {real_world_net:+.0f}")

# %%
# ---- PLOT 5.6: benefit against cost, regimen by regimen ---------------------------------------------------------------------
plot_legend = ("each regimen's chance of a week-12 response (up) against its chance of a dose reduction for a side "
               'effect (right), from the fitted models (twice-daily arms at full dose), with lines for the 80% range '
               'in each direction (the middle 80% of the plausible curves). The grey diagonals join points of equal net '
               'benefit (1.5 x response minus dose reduction). Once daily with food is in teal. Gold diamonds: '
               'alpelisib in EPIK-P1 (response at week 24, dose cuts as counted by the FDA), with the 80% range of '
               'plausible true rates from each count (beta curves). Open gold diamond: alpelisib adults as used in '
               'practice (response of the real-world dose mix; share of adults on a lower dose, with its range for '
               'an adult share of fills from 25% to 50%). Each cross can be switched off in the chart cell '
               '(SHOW_IN_PLOT_5_6); 400 mg twice daily is off.')   # the legend, printed under the chart
# Chart type: a cost-benefit scatter. Alternatives: the net-benefit curve of Plot 5.4 (one number per regimen, but the
# two sides of the trade are no longer visible).
reduction_draws = event_at["Dose reduction for a side effect"] * 100          # dose-reduction chance: draws x regimens
response_draws = response_at * 100                                            # response chance: draws x regimens
point_color = {"100 mg BID fed": COLOR_ARM[100], "400 mg QD fasted": COLOR_QD_FASTED, "400 mg QD fed": COLOR_QD_FED,
               "300 mg BID fed": COLOR_ARM[300], "400 mg BID fed": COLOR_ARM[400]}   # one colour per regimen
point_name = {"100 mg BID fed": "100 mg twice daily", "400 mg QD fasted": "400 mg once daily, fasted",
              "400 mg QD fed": "400 mg once daily, with food", "300 mg BID fed": "300 mg twice daily",
              "400 mg BID fed": "400 mg twice daily"}                         # readable names
SHOW_IN_PLOT_5_6 = {                                                          # one switch per cross: False leaves it off the chart
    "100 mg BID fed": True,                                                   # zovegalisib 100 mg twice daily
    "400 mg QD fed": True,                                                    # zovegalisib 400 mg once daily with food (the forecast)
    "300 mg BID fed": True,                                                   # zovegalisib 300 mg twice daily
    "400 mg BID fed": False,                                                  # zovegalisib 400 mg twice daily (off since version 33)
    "400 mg QD fasted": False,                                                # zovegalisib 400 mg once daily, fasted
    "Alpelisib adults (250 mg)": True,                                        # alpelisib, EPIK-P1 adults on the full dose
    "Alpelisib all ages": True,                                               # alpelisib, EPIK-P1 all ages
    "Alpelisib adults, real world": True,                                     # alpelisib, adults on the real-world dose mix
}
label_place = {"100 mg BID fed": (1.5, -2.5, "left", "top"),                   # label offset (x, y) from the dot, and alignment:
               "400 mg QD fed": (1.5, -16.0, "left", "top"),                  # once daily's label goes below its dot, below the end of 300 mg's range line
               "300 mg BID fed": (1.5, 1.5, "left", "bottom"),
               "400 mg BID fed": (1.5, 1.5, "left", "bottom"),
               "400 mg QD fasted": (1.5, 1.5, "left", "bottom")}
ALP_LABEL_5_6 = {"Alpelisib adults (250 mg)": (18.5, 64.0),                  # where each alpelisib label goes (x, y), joined to
                 "Alpelisib all ages": (1.0, 80.0),                           # its diamond by a thin line, clear of the zovegalisib
                 "Alpelisib adults, real world": (66.0, 14.0)}                # labels
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for score in [-20, 0, 20, 40, 60, 80, 100]:                                   # lines of equal net benefit
    xs = np.linspace(0, 100, 401)                                             # dose-cut chances
    ys = (score + DOSE_CUT_WEIGHT * xs) / BENEFIT_WEIGHT                      # response chance that gives this score
    inside = (ys >= 0) & (ys <= 97)                                           # keep the line inside the chart
    ax.plot(xs[inside], ys[inside], color=GREY_TONES[3], linewidth=THIN_LINE, zorder=0)   # draw a line or dots
    end_x, end_y = xs[inside][-1], ys[inside][-1]                             # where the line leaves the chart
    ax.text(end_x - 1.5 if end_y > 90 else end_x - 1.0, end_y if end_y > 90 else end_y + 2.0, f"net {score:+d}",
            color=INK_SOFT, fontsize=NOTE_SIZE, ha="right", va="center" if end_y > 90 else "bottom")   # its score at the line's end
for k, name in enumerate(COMPARE):                                            # zovegalisib's regimens
    if not SHOW_IN_PLOT_5_6.get(name, False):                                 # switched off above
        continue                                                               # skip to the next one
    x, y = reduction_draws[:, k], response_draws[:, k]                        # this regimen's draws
    cx, cy = x.mean(), y.mean()                                               # its central point
    ax.plot([np.percentile(x, 10), np.percentile(x, 90)], [cy, cy], color=point_color[name], linewidth=THIN_LINE * 2)   # 80% range, cost
    ax.plot([cx, cx], [np.percentile(y, 10), np.percentile(y, 90)], color=point_color[name], linewidth=THIN_LINE * 2)   # 80% range, benefit
    ax.plot(cx, cy, MARKER, color=point_color[name], markersize=MARKER_SIZE + 3, markeredgecolor="white",
            markeredgewidth=MARKER_EDGE_WIDTH, zorder=3)                      # the regimen
    dx, dy, ha, va = label_place[name]                                        # where the label goes, relative to the dot
    ax.text(cx + dx, cy + dy, f"{point_name[name]}\n{cy:.0f}% respond, {cx:.0f}% cut", fontsize=NOTE_SIZE,
            color=COLOR_QD_FED if name == "400 mg QD fed" else INK, va=va, ha=ha,
            fontweight="bold" if name == "400 mg QD fed" else "normal")     # its name and values
ax.set_xlim(0, 100)                                                           # chances
ax.set_ylim(0, 100)                                                            # y-axis range
for group, row in alp_net.iterrows():                                         # alpelisib in EPIK-P1
    if not SHOW_IN_PLOT_5_6.get(group, False):                                # switched off above
        continue                                                               # skip to the next one
    color, short = ALP_STYLE[group]                                            # this group's colour and short name
    c, n, r, s = row["cut"], row["treated"], row["responders"], row["scanned"]   # dose cuts, patients treated, responders, patients scanned
    ax.plot(beta_dist.ppf([0.1, 0.9], 1 + c, 1 + n - c) * 100, [row["response (%)"]] * 2, color=color, linewidth=THIN_LINE * 2)   # 80%, cost
    ax.plot([row["dose cut (%)"]] * 2, beta_dist.ppf([0.1, 0.9], 1 + r, 1 + s - r) * 100, color=color, linewidth=THIN_LINE * 2)   # 80%, benefit
    ax.plot(row["dose cut (%)"], row["response (%)"], "D", color=color, markersize=MARKER_SIZE + 2, markeredgecolor="white",
            markeredgewidth=MARKER_EDGE_WIDTH, zorder=3)                      # the group
    ax.annotate(f"{short} (week 24)\n{row['response (%)']:.0f}% respond, {row['dose cut (%)']:.0f}% cut",
                xy=(row["dose cut (%)"], row["response (%)"]), xytext=ALP_LABEL_5_6[group], fontsize=NOTE_SIZE,
                color=GOLD_TONES[0], ha="left", va="bottom", zorder=5,
                arrowprops=dict(arrowstyle="-", color=color, linewidth=THIN_LINE))   # a thin line to the diamond
if SHOW_IN_PLOT_5_6["Alpelisib adults, real world"]:                          # alpelisib adults as used in practice
    real_y = real_world_response.mean()                                       # its response (%)
    ax.plot(real_world_cut_range, [real_y] * 2, color=COLOR_VIJOICE_DOSE[125], linewidth=THIN_LINE * 2)   # range of the adult-share guesses
    ax.plot([real_world_cut] * 2, np.percentile(real_world_response, [10, 90]), color=COLOR_VIJOICE_DOSE[125],
            linewidth=THIN_LINE * 2)                                          # 80% range of the response
    ax.plot(real_world_cut, real_y, "D", color="white", markeredgecolor=GOLD_TONES[0], markeredgewidth=1.5,
            markersize=MARKER_SIZE + 2, zorder=3)                             # open diamond: estimated, not measured
    ax.annotate(f"alpelisib adults, real world (week 24)\n{real_y:.0f}% respond, {real_world_cut:.0f}% on a lower dose",
                xy=(real_world_cut, real_y), xytext=ALP_LABEL_5_6["Alpelisib adults, real world"], fontsize=NOTE_SIZE,
                color=GOLD_TONES[0], ha="left", va="top", zorder=5,
                arrowprops=dict(arrowstyle="-", color=GOLD_TONES[0], linewidth=THIN_LINE))   # a thin line to the diamond
ax.set_xlabel("Chance of a dose reduction for a side effect (%)  (cost: lower is better)")   # x-axis title
ax.set_ylabel("Chance of a week-12 response (%)  (benefit)")                  # y-axis title
ax.set_title("Once daily keeps most of the response for fewer dose cuts")    # chart title
plot_source = ("Zovegalisib: this report's response curve (Section 3b), fitted to the 100 mg and 400 mg arms of Sisk "
               "et al., ISSVA 2026, slide 7 (per-patient table), and the dose-cut curve of Section 5a (Relay, May 2026 "
               "update, slide 16). Alpelisib in EPIK-P1: FDA review of Vijoice, Table 31 (dose cuts), Table 7 and "
               "Canaud et al., Genet Med 2023 (responses). Alpelisib in practice: IQVIA prescriptions by strength "
               "(broker note, 12 Mar 2026, p. 7), EPIK-P1 adults (5 of 9) and EPIK-P2 adults on 125 mg "
               "(ClinicalTrials.gov, NCT04589650)")   # where the data come from, printed under the chart
show_plot("5.6", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **How to read Plot 5.6.** Each dot is one regimen: up is more responses, right is more dose cuts. The coloured lines
# through each dot are its 80% ranges in each direction: the middle 80% of the plausible curves. The grey diagonals join
# points with the same net benefit (1.5 x response minus dose cuts); a regimen on a higher diagonal scores better. They
# are flatter than 45 degrees, because a point of response is worth 1.5 points of dose cuts. The filled gold diamonds are
# alpelisib in EPIK-P1; their lines are the 80% ranges of the plausible true rates for each published count. The open
# gold diamond is alpelisib's adults as they use it in practice: its horizontal line is the range of the adult-share
# guesses, its vertical line the middle 80% of the response draws. To leave any cross off the chart, set its entry in
# `SHOW_IN_PLOT_5_6` (top of the chart cell) to `False`; 400 mg twice daily and once daily fasted are off.
#
# **What it shows.** Going from 100 mg to 300 mg twice daily buys about 18 points of response for about 31 points of dose
# cuts. 400 mg once daily with food sits between them, nearer the top: it keeps 13 of those 18 points of response for 19
# of the 31 points of cuts, and lands on the same diagonal as 100 mg twice daily. Alpelisib's two EPIK-P1 points sit
# higher and further left (more responses, fewer cuts), but at week 24 and with dose cuts from medical charts (see Plot
# 5.4). Alpelisib as adults use it in practice sits far lower and to the right: about 31% respond, and about 63% are on
# a reduced dose, which gives a net benefit of about -16, below every zovegalisib regimen. Some of those adults may have
# started on the lower dose rather than been cut, so the real-world point is a rough estimate. The ranges are wide and
# overlap, so this is a lean, not a proof.

# %% [markdown]
# #### The same trade, measured by how far lesions shrink (added in version 26)
#
# Plot 5.6 counts responses: a yes or no at a 20% fall. A response rate drops how far each lesion shrank: -21% and -70%
# are both "yes", and -18% is "no". The **median** and **mean** week-12 change in lesion volume use every patient's number.
# For the twice-daily arms they are measured (7, 6 and 7 patients, at the dose they actually took). For once daily they
# come from a straight-line fit of the week-12 change against blood level (per doubling, as taken) and lesion size (per
# tenfold): the line drawn as close as possible to the patients' changes (least squares: it makes the sum of the squared
# misses smallest). Like the response curve, the line is fitted to the 100 mg and 400 mg arms only and read at the same 14
# lesions as the forecast (Section 3).
#
# **Toy example: median and mean.** Five changes of -5%, -10%, -15%, -60% and -70%: the median (the middle one) is -15%,
# the mean -32%. One or two deep responses pull the mean much more than the median, so both are shown.
#
# **How sure?** Each arm's patients are drawn again at random, with repeats (a bootstrap, as in 6b), 4,000 times. For
# once daily the line is refitted each time, and each of the 14 lesions gets its fitted change plus a leftover (residual)
# drawn from that fit, so that the once-daily median also carries the scatter between patients. The middle 80% of the
# 4,000 values is the 80% range.
#
# **"Ahead in X% of draws."** To compare two regimens, the comparison is made once in each re-run trial (for depth) or
# once for each pair of plausible curves (for response), and X% is the share in which once daily scores higher. 50% is a
# coin toss; 90% is a clear lead, though not a certainty.

# %%
# ---- Toy example in code --------------------------------------------------------------------------------------------------------
toy_changes = np.array([-5.0, -10.0, -15.0, -60.0, -70.0])                    # five made-up week-12 changes (%)
print(f"Toy: median {np.median(toy_changes):.0f}%, mean {toy_changes.mean():.0f}%")   # show the toy's result

# ---- Week-12 change by regimen: measured for the twice-daily arms, from a straight-line fit for once daily ------------------------
rng_depth = np.random.default_rng(26)                                         # own random numbers (the main stream is untouched)
N_BOOT = 4000                                                                 # re-run trials
w12 = patients["W12"].values                                                  # the 20 week-12 changes (%)
level_doublings = np.log2(np.array([arm_level[arm] for arm in arm_of_patient]) / qd_fed.mean())   # doublings above once daily, as taken
depth_columns = np.column_stack([np.ones(N_KNOWN), level_doublings, log_volume])   # a 1, then the two inputs
depth_coef = np.linalg.lstsq(depth_columns[in_fit], w12[in_fit], rcond=None)[0]   # c, per doubling, per tenfold (the 14 patients)
qd_columns = np.column_stack([np.ones(len(forecast_volume)), np.zeros(len(forecast_volume)), forecast_volume])   # once daily: 0 doublings
depth_draws = {}                                                              # regimen -> (median draws, mean draws)
for arm in ARMS:                                                              # the measured arms
    members = np.where(arm_of_patient == arm)[0]                              # this arm's patients
    picks = rng_depth.choice(members, size=(N_BOOT, len(members)))            # one re-run trial per row
    depth_draws[f"{arm} mg BID fed"] = (np.median(w12[picks], axis=1), w12[picks].mean(axis=1))   # median and mean of a re-drawn arm, per draw
fit_rows = [np.where(in_fit & (arm_of_patient == arm))[0] for arm in FIT_ARMS]   # the patients of the two fitted arms
line_300_columns = qd_columns.copy()                                          # 300 mg BID as the line predicts, same 14 lesions
line_300_columns[:, 1] = np.log2(arm_level[300] / qd_fed.mean())             # its doublings above once daily
qd_median, qd_mean = np.zeros(N_BOOT), np.zeros(N_BOOT)                       # once-daily draws
line_300_median, line_300_mean = np.zeros(N_BOOT), np.zeros(N_BOOT)           # 300 mg draws from the line
for k in range(N_BOOT):                                                       # one re-run trial at a time
    rows_k = np.concatenate([rng_depth.choice(r, len(r)) for r in fit_rows])  # patients drawn within each arm
    coef_k = np.linalg.lstsq(depth_columns[rows_k], w12[rows_k], rcond=None)[0]   # refit the line
    leftovers = w12[rows_k] - depth_columns[rows_k] @ coef_k                  # what the line does not explain
    fitted_qd = qd_columns @ coef_k                                           # the line's change for each of the 14 lesions
    qd_mean[k] = fitted_qd.mean()                                             # the mean change
    qd_median[k] = np.median(fitted_qd + rng_depth.choice(leftovers, len(fitted_qd)))   # the median, with patient scatter
    fitted_300 = line_300_columns @ coef_k                                    # the same for 300 mg BID, from the line
    line_300_mean[k] = fitted_300.mean()                                       # the line's mean at the 300 mg arm
    line_300_median[k] = np.median(fitted_300 + rng_depth.choice(leftovers, len(fitted_300)))   # ... and its median, with the scatter added back
depth_draws["400 mg QD fed"] = (qd_median, qd_mean)                            # once daily's median and mean, per draw
depth_draws["300 mg BID fed, line"] = (line_300_median, line_300_mean)       # what the 100 and 400 mg arms imply for 300 mg

depth_rows = []                                                               # one row per regimen
for name in ["100 mg BID fed", "400 mg QD fed", "300 mg BID fed", "300 mg BID fed, line", "400 mg BID fed"]:   # each regimen, one row each
    medians, means = depth_draws[name]                                        # its draws
    if name == "400 mg QD fed":                                               # once daily: from the fit
        point_median, point_mean, source = np.median(medians), (qd_columns @ depth_coef).mean(), "fit to 100 and 400 mg"   # once daily: from the fitted line
    elif name == "300 mg BID fed, line":                                      # 300 mg as the line predicts
        point_median, point_mean, source = np.median(medians), (line_300_columns @ depth_coef).mean(), "fit to 100 and 400 mg"   # 300 mg as the line predicts
    else:                                                                     # twice daily: as measured
        values = w12[arm_of_patient == int(name.split()[0])]                   # a measured arm: its patients' changes
        point_median, point_mean, source = np.median(values), values.mean(), f"measured, {len(values)} patients"   # its median and mean
    depth_rows.append({"regimen": name, "source": source, "median change (%)": point_median,   # add this row to the list
                       "median: 80% range": f"{np.percentile(medians, 10):.0f} to {np.percentile(medians, 90):.0f}",
                       "mean change (%)": point_mean, "mean: 80% range": f"{np.percentile(means, 10):.0f} to {np.percentile(means, 90):.0f}"})
depth_table = pd.DataFrame(depth_rows).set_index("regimen")                   # collect into a table
display(depth_table.round(1))                                                 # show it
print(f"Straight line (100 and 400 mg arms): {depth_coef[1]:+.1f} points per doubling of blood level, "   # show the result as a sentence
      f"{depth_coef[2]:+.1f} points per tenfold larger lesion")
assert depth_table.loc["100 mg BID fed", "median change (%)"] > depth_table.loc["400 mg QD fed", "median change (%)"] > \
       depth_table.loc["400 mg BID fed", "median change (%)"]                # once daily sits between the two fitted arms

# ---- Net benefit: 1.5 x shrinkage minus the chance of a dose cut, as Plot 5.6 does with the response chance ---------------------
net_draws = {}                                                                # regimen -> (net on the median, net on the mean)
net_rows = []                                                                 # one row per regimen
for name in ["100 mg BID fed", "400 mg QD fed", "300 mg BID fed", "300 mg BID fed, line", "400 mg BID fed"]:   # each regimen, one row each
    k = COMPARE.index(name.replace(", line", ""))                             # its column in the dose-cut draws
    cut = reduction_draws[:N_BOOT, k]                                         # dose-cut chance, one draw per re-run trial (%)
    net_draws[name] = (-BENEFIT_WEIGHT * depth_draws[name][0] - DOSE_CUT_WEIGHT * cut,
                       -BENEFIT_WEIGHT * depth_draws[name][1] - DOSE_CUT_WEIGHT * cut)   # weighted shrinkage minus cuts, both ways
    median_net = -BENEFIT_WEIGHT * depth_table.loc[name, "median change (%)"] - DOSE_CUT_WEIGHT * cut.mean()   # central value, median
    mean_net = -BENEFIT_WEIGHT * depth_table.loc[name, "mean change (%)"] - DOSE_CUT_WEIGHT * cut.mean()       # central value, mean
    net_rows.append({"regimen": name, "median shrinkage (%)": -depth_table.loc[name, "median change (%)"],   # add this row to the list
                     "mean shrinkage (%)": -depth_table.loc[name, "mean change (%)"], "dose-cut chance (%)": cut.mean(),
                     "net, median": median_net, "net, median: 80% range": f"{np.percentile(net_draws[name][0], 10):.0f} to {np.percentile(net_draws[name][0], 90):.0f}",
                     "net, mean": mean_net, "net, mean: 80% range": f"{np.percentile(net_draws[name][1], 10):.0f} to {np.percentile(net_draws[name][1], 90):.0f}"})
net_table = pd.DataFrame(net_rows).set_index("regimen")                       # collect into a table
display(net_table.round(1))                                                   # show it
net_response = BENEFIT_WEIGHT * response_draws - DOSE_CUT_WEIGHT * reduction_draws   # net benefit of Plot 5.6, draws x regimens
qd_column = COMPARE.index("400 mg QD fed")                                    # once daily with food
for other in ["100 mg BID fed", "300 mg BID fed", "300 mg BID fed, line"]:    # once daily against each twice-daily neighbour
    on_response = np.mean(net_response[:, qd_column] > net_response[:, COMPARE.index(other.replace(", line", ""))])   # share of draws in which once daily beats this regimen on response
    print(f"Once daily with food beats {other} on net depth: median {np.mean(net_draws['400 mg QD fed'][0] > net_draws[other][0]):.0%}, "   # show the result as a sentence
          f"mean {np.mean(net_draws['400 mg QD fed'][1] > net_draws[other][1]):.0%} of draws (on net response, Plot 5.6: {on_response:.0%})")

# %%
# ---- PLOT 5.6a: depth of shrinkage against dose cuts, regimen by regimen -------------------------------------------------------
plot_legend = ("each regimen's median week-12 shrinkage (up) against its chance of a dose reduction for a side "
               'effect (right, as in Plot 5.6), with lines for the 80% range in each direction: for shrinkage, over '
               "4,000 re-run trials (twice daily: each arm's patients drawn again; once daily: the line refitted each "
               "time); for dose cuts, over the plausible curves. Twice daily: measured; once daily: the fit. Grey "
               'diagonals: equal net benefit (1.5 x shrinkage minus dose cuts). '
               'Gold diamonds: alpelisib in EPIK-P1 at week 12 (filled) and week 24 (open), dose cuts as counted by '
               'the FDA with the 80% range of plausible true rates from the count; no range for the shrinkage, as '
               'patient-level data are not published.')   # the legend, printed under the chart
# Chart type: a cost-benefit scatter. Alternatives: bars of median and mean shrinkage by regimen (the table above).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for score in [-20, 0, 20, 40, 60]:                                            # lines of equal net benefit (1.5 x shrinkage minus cuts)
    xs = np.linspace(0, 100, 401)                                             # dose-cut chances
    ys = (score + DOSE_CUT_WEIGHT * xs) / BENEFIT_WEIGHT                      # shrinkage that gives this score
    inside = (ys >= 0) & (ys <= 68)                                           # keep the line inside the chart
    if inside.sum() < 2:                                                       # too few points inside the chart: skip
        continue                                                               # skip to the next one
    ax.plot(xs[inside], ys[inside], color=GREY_TONES[3], linewidth=THIN_LINE, zorder=0)   # draw a line or dots
    ax.text(xs[inside][-1] + 1.0, min(ys[inside][-1], 66), f"net {score:+d}", color=INK_SOFT, fontsize=NOTE_SIZE,
            ha="left", va="center")                                           # its score, right of the line's top end
for k, name in enumerate(COMPARE):                                            # the regimens of Plot 5.6
    if "fasted" in name or (name.startswith("400 mg BID") and not SHOW_400_BID):   # no fasted draws; 400 mg BID only if switched on
        continue                                                               # skip to the next one
    x = reduction_draws[:, k]                                                 # dose-cut chance (as in Plot 5.6)
    y = -depth_draws[name][0]                                                 # median shrinkage (positive = smaller)
    cx, cy = x.mean(), -depth_table.loc[name, "median change (%)"]            # its central point
    ax.plot([np.percentile(x, 10), np.percentile(x, 90)], [cy, cy], color=point_color[name], linewidth=THIN_LINE * 2)   # 80% range, cost
    ax.plot([cx, cx], [np.percentile(y, 10), np.percentile(y, 90)], color=point_color[name], linewidth=THIN_LINE * 2)   # 80% range, benefit
    ax.plot(cx, cy, MARKER, color=point_color[name], markersize=MARKER_SIZE + 3, markeredgecolor="white",
            markeredgewidth=MARKER_EDGE_WIDTH, zorder=3)                      # the regimen
    mean_shrink = -depth_table.loc[name, "mean change (%)"]                   # its mean shrinkage
    dx, dy, va, ha = {"100 mg BID fed": (1.5, -2.5, "top", "left"),          # 100 mg's label goes below, clear of once daily's line
                      "400 mg QD fed": (1.5, -5.5, "top", "left")}.get(name, (1.5, 1.5, "bottom", "left"))   # once daily's below the 20% line
    ax.text(cx + dx, cy + dy, f"{point_name[name]}\nmedian {cy:.0f}% smaller (mean {mean_shrink:.0f}%), {cx:.0f}% cut",
            fontsize=NOTE_SIZE, color=COLOR_QD_FED if name == "400 mg QD fed" else INK, va=va, ha=ha,
            fontweight="bold" if name == "400 mg QD fed" else "normal")     # its name and values
ALP_LABEL_5_6A = {"Alpelisib adults (250 mg)": (1.0, 56.0),                  # where each label goes (x, y), joined to its diamond
                  "Alpelisib all ages": (1.0, 45.0)}                          # by a thin line: the space near the diamonds is full
line_x = reduction_draws[:, COMPARE.index("300 mg BID fed")].mean()          # 300 mg, as the line predicts: same dose cuts
line_y = -depth_table.loc["300 mg BID fed, line", "median change (%)"]        # its median shrinkage from the line
ax.plot(line_x, line_y, MARKER, color="white", markeredgecolor=point_color["300 mg BID fed"], markeredgewidth=1.5,
        markersize=MARKER_SIZE + 3, zorder=3)                                 # open dot: 300 mg as the 100 and 400 mg arms imply
ax.text(line_x + 2.0, line_y, f"300 mg, as the line predicts\nmedian {line_y:.0f}% smaller", fontsize=NOTE_SIZE,   # a label written on the chart
        color=INK_SOFT, va="center", ha="left")
for group, row in alp_net.iterrows():                                         # alpelisib in EPIK-P1, week 12 and week 24
    color, short = ALP_STYLE[group]                                            # this group's colour and short name
    c, n = row["cut"], row["treated"]                                          # dose cuts and patients treated
    ax.plot(beta_dist.ppf([0.1, 0.9], 1 + c, 1 + n - c) * 100, [-row["median_w12"]] * 2, color=color, linewidth=THIN_LINE * 2)   # 80%, cost
    ax.plot([row["dose cut (%)"]] * 2, [-row["median_w12"], -row["median_w24"]], color=color, linewidth=THIN_LINE,
            linestyle=":")                                                    # week 12 to week 24
    ax.plot(row["dose cut (%)"], -row["median_w24"], "D", color="white", markeredgecolor=color, markeredgewidth=1.5,
            markersize=MARKER_SIZE, zorder=3)                                 # week 24 (open)
    ax.plot(row["dose cut (%)"], -row["median_w12"], "D", color=color, markersize=MARKER_SIZE + 2, markeredgecolor="white",
            markeredgewidth=MARKER_EDGE_WIDTH, zorder=4)                      # week 12 (filled)
    ax.annotate(f"{short}; {row['dose cut (%)']:.0f}% cut\nmedian {-row['median_w12']:.0f}% smaller at week 12 (n={row['n_w12']})\n"
                f"and {-row['median_w24']:.0f}% at week 24 (n={row['n_w24']})",
                xy=(row["dose cut (%)"], -row["median_w12"]), xytext=ALP_LABEL_5_6A[group], fontsize=NOTE_SIZE,
                color=GOLD_TONES[0], ha="left", va="bottom", zorder=5,
                arrowprops=dict(arrowstyle="-", color=color, linewidth=THIN_LINE),   # a thin line to the diamond
                bbox=dict(boxstyle="square,pad=0.15", facecolor="white", edgecolor="none", alpha=0.85))   # white behind the text
ax.axhline(20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the 20% response line
ax.text(99, 21, "20%: the response line", color=INK_SOFT, fontsize=NOTE_SIZE, ha="right")   # a label written on the chart
ax.set_xlim(0, 100)                                                           # chances
ax.set_ylim(0, 70)                                                            # shrinkage
ax.set_xlabel("Chance of a dose reduction for a side effect (%)  (cost: lower is better)")   # x-axis title
ax.set_ylabel("Median week-12 shrinkage of the lesion (%)  (benefit)")        # y-axis title
ax.set_title("Depth against dose cuts, with alpelisib: once daily trails 300 mg as measured")   # chart title
plot_source = ('Zovegalisib: Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table) '
               '(week-12 change), straight-line fit of Section 5d, dose-cut curve of Section 5a (Relay, May 2026 '
               'update, slide 16 (side effects, dose reductions, dose intensity)). Alpelisib: FDA review of Vijoice '
               '(NDA 215039), Table 21 (shrinkage) and Table 31 (dose cuts)')   # where the data come from, printed under the chart
show_plot("5.6a", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **How to read Plot 5.6a.** As Plot 5.6, with the median week-12 shrinkage on the vertical axis in place of the response
# chance; the label gives the mean as well. The lines through each dot are 80% ranges: for shrinkage, the middle 80% of
# 4,000 re-run trials (see "How sure?" above); for dose cuts, the middle 80% of the plausible curves. The grey diagonals
# join points of equal **net benefit**: 1.5 x shrinkage (in points) minus the chance of a dose cut (in points), so a
# regimen on a higher diagonal scores better. The open dot is the 300 mg arm as the straight line fitted to the 100 mg and
# 400 mg arms predicts it, the way Plot 5.6 treats it. The gold diamonds are alpelisib in EPIK-P1: filled at week 12, open
# at week 24, joined by a dotted line, with the 80% range of the plausible true rate of dose cuts from the FDA's count.
#
# **What it shows.** Measured at week 12, the median lesion shrank 13% on 100 mg twice daily (mean 13%), 45% on 300 mg
# (mean 47%) and 37% on 400 mg as taken (mean 30%). The line puts once daily with food at a median of about 24% (80% range
# 11% to 35%; mean 23%): just past the 20% response line, which is why its response chance is close to a coin toss.
#
# **Net benefit on depth** (the table above; 1.5 x median shrinkage minus dose cuts): 100 mg twice daily about +9 (+9 on
# the mean), once daily with food about +7 (+6), 300 mg twice daily as measured +26 (+29), 400 mg twice daily about -9
# (-18). On this measure once daily is level with 100 mg (ahead in 48% of draws; 39% on the mean) and behind the measured
# 300 mg arm (ahead in only 16%; 6%), against 70% on net response in Plot 5.6. The difference is the 300 mg arm. Its
# lesions shrank 8 points more at the median than those of the 400 mg arm, which had more drug in the blood; the line from
# the other two arms predicts about 28% at 300 mg, not 45%. Read that way (the open dot), 300 mg scores about 0 and once
# daily is ahead in 72% of draws (91% on the mean). So depth asks the same question as the response forecast: is the
# 300 mg arm's result real? If it is, 300 mg twice daily gives the best trade on depth; if it is not, once daily and
# 100 mg twice daily are level at the top. The weight of 1.5 is a choice, not a fact, and each arm has only 6 or 7
# patients.
#
# **Where alpelisib comes on depth.** At week 12, the same week as zovegalisib, alpelisib's median shrinkage was 19% in
# adults on 250 mg (only 4 adults had a week-12 scan) and 17% in all ages (18 patients), with 17% and 5% of patients
# having a dose cut. Net benefit on depth: about +12 for the adults and about +20 for all ages. So at the same week,
# alpelisib's adults score a little above zovegalisib's 100 mg twice daily (+9) and once daily (+7), and well below the
# measured 300 mg arm (+26). All ages score higher, mostly because children on 50 mg had no dose cuts. At week 24 the
# adults' median was 21% (+15) and all ages' only 9% (+8): in EPIK-P1, the median shrinkage did not deepen from week 12
# to week 24 (different patients had scans at the two weeks). The same three cautions apply as in Plot 5.4: alpelisib's dose cuts come from medical charts and may be
# under-counted, its children took a low dose, and its week-12 numbers rest on few patients. With Novartis's own count
# of dose cuts in adults (4 of 18, 22% instead of 17%), the adults' score falls to about +7.

# %% [markdown]
# **What Section 5 showed.** Side effects, and dose reductions above all, rise faster with the blood level than response
# does. 400 mg once daily with food therefore lands in a good place against 300 mg twice daily: about three quarters of
# the way to it in response, but only about half way in dose reductions and high blood sugar. On net benefit (1.5 x
# response minus dose cuts) it is ahead of 300 mg twice daily in about 7 of 10 plausible worlds, and level with 100 mg
# twice daily, which gives fewer responses but far fewer dose cuts. The data are thin (10 or 11 patients per arm), and high
# blood sugar at 300 mg is probably overstated by pre-diabetes in that arm. Measured by depth of shrinkage instead of
# response (Plot 5.6a), once daily keeps its middle place, nearer to 100 mg (a median of about 24% smaller at week 12,
# against 13% and 45%); on net benefit it stays level with 100 mg but falls behind the 300 mg arm as measured, and leads
# only if the 300 mg arm's depth is set where the other two arms predict. Alpelisib scores higher on response (its
# responses are read at week 24, and its dose cuts come from medical charts); on depth at week 12, its adults on 250 mg
# (+12) score a little above zovegalisib's 100 mg twice daily and once daily, and below the 300 mg arm as measured.


# %% [markdown]
# ## 6. Zovegalisib against alpelisib, on paper and in practice
#
# **The question.** Relay sets zovegalisib's response rate of about 60% beside alpelisib's 27% (the Vijoice label). Is
# zovegalisib really better, and by how much?
#
# **Why it matters.** Alpelisib (Vijoice) is the only approved drug for these patients. Zovegalisib's value depends on
# how much better it is for real patients, not on how its trial headline compares with another trial's headline.
#
# **What we do.** We make the comparison in four steps, each closer to what a patient actually gets:
#
# 1. **As reported** (6a): the two headline numbers, which count responses in different ways and treat different ages.
# 2. **On paper, made fair** (6a, 6b): the same way of counting, the same ages, and then the same lesion sizes. Section 6b
#    tests the main bear case, that zovegalisib wins only because its lesions are smaller.
# 3. **At the doses actually taken** (6c, 6d): most patients on alpelisib take a reduced dose.
# 4. **Counting everyone who starts** (6e, 6f): patients stay on alpelisib for months, not years.
#
# Plot 6.17, at the end of the section, puts the four steps side by side.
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
# times in three. Far from proof. The same draws give each count its 80% range: the middle 80% of its plausible rates.
# This is how every alpelisib count in this section gets its range, because only counts are published.
#
# **Sources.** The by-age table is Table 7 of the FDA's multidisciplinary review of Vijoice (NDA 215039, printed page
# 58; [PDF on accessdata.fda.gov](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000MultidisciplineR.pdf)). The label's 10 of 37 is Table 19, on printed page 90. Screenshots of both tables follow.
# The same numbers are in two peer-reviewed primary publications, shown below: the EPIK-P1 paper (Canaud et al., *Genetics
# in Medicine* 2023, [doi:10.1016/j.gim.2023.100969](https://doi.org/10.1016/j.gim.2023.100969)) gives 12 of 32 scanned
# patients (7 of 23 children, 5 of 9 adults) and the 5 of 37 without a week-24 scan; the FDA's approval summary (Singh et
# al., *Clinical Cancer Research* 2024, [doi:10.1158/1078-0432.CCR-23-1270](https://doi.org/10.1158/1078-0432.CCR-23-1270))
# gives the label's 10 of 37 (27%, confirmed responses, patients without a week-24 scan counted as non-responders) and
# the week-24 waterfall. A broker's initiation report (3 September 2025, page 45) reproduces the FDA's by-age table, with
# Novartis's 42-month median time on drug and Vijoice's list price, used in 6e.

# %%
show_source("fda_review_p58_table7_by_age.jpg", "FDA review of Vijoice (NDA 215039), printed p. 58, Table 7: response at week 24 and starting lesion volume by age")   # screenshot of the source

# %%
show_source("fda_review_p90_table19_label_10_of_37.jpg", "FDA review of Vijoice, printed p. 90, Table 19: the FDA's count of confirmed responses, 10 of 37 (27%); adults 3 of 11")   # screenshot of the source

# %%
show_source("canaud_2023_genetmed_p4_epik_p1_12_of_32.jpg", "Canaud et al., Genet Med 2023 (EPIK-P1), p. 4: 12 of 32 responded at week 24 (7 of 23 children, 5 of 9 adults); 5 of 37 had no week-24 scan")   # screenshot of the source

# %%
show_source("singh_2024_ccr_p11_table2_label_27pct.jpg", "Singh et al., Clin Cancer Res 2024 (FDA approval summary), Table 2: the label's 10 of 37 (27%), confirmed responses")   # screenshot of the source

# %%
show_source("singh_2024_ccr_p9_fig1_week24_waterfall.jpg", "Singh et al., Clin Cancer Res 2024, Figure 1: change in target lesion volume at week 24, EPIK-P1 efficacy population")   # screenshot of the source

# %%
show_source("broker_initiation_2025-09-03_p45_alpelisib.jpg", "Broker initiation report, 3 Sep 2025, page 45: the FDA's by-age table")   # screenshot of the source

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
print(f"Toy: chance 6 of 10 is truly better than 5 of 10: {np.mean(rng_toy.beta(7, 5, 100000) > rng_toy.beta(6, 6, 100000)):.0%}")   # show the toy's result

# ---- Plausible true rates for each count (beta curves) ---------------------------------------------------------------------------
def plausible_rates(responders, patients_n):
    """Draws of the true response rate after 'responders' of 'patients_n' (a beta curve, flat starting point)."""
    return rng.beta(1 + responders, 1 + patients_n - responders, N_DRAWS)      # the result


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
    print(f"{name.replace(chr(10), ' ')}: {observed:.0%} ({count}); chance zovegalisib's 12 of 20 is truly higher: {np.mean(zovega_rate > draws_):.0%}")   # show the result as a sentence

# %%
# ---- PLOT 6.1: the gap narrows as the comparison is made fairer -----------------------------------------------------------------
plot_legend = ("one row per way of counting alpelisib's week-24 response rate, each fairer than the one above it: "
               "the label (27%, confirmed responses), then counted like zovegalisib, then by age, then adults on the "
               "full dose. The dot is the rate and the line the 80% range of its plausible true rates (beta curves). "
               "The last row is zovegalisib's 12 of 20 at week 12, for comparison.")   # the legend, printed under the chart
# Chart type: dots with range lines. Alternatives: bars; a waterfall-style "bridge".
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT + 0.5))                 # one chart, a little taller
for position, (name, draws_, count, observed) in enumerate(bridge):           # one row each
    color = COLOR_ZOVEGA if name.startswith("Zovegalisib") else COLOR_ALPELISIB   # one colour per drug
    ax.plot([np.percentile(draws_, 10) * 100, np.percentile(draws_, 90) * 100], [position, position], color=color)   # 80% range
    ax.plot(observed * 100, position, MARKER, color=color, markersize=MARKER_SIZE + 2)   # the observed rate
    ax.text(np.percentile(draws_, 90) * 100 + 1.5, position, f"{observed:.0%} ({count})", va="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_yticks(np.arange(len(bridge)))                                         # one tick per row
ax.set_yticklabels([row[0] for row in bridge], fontsize=NOTE_SIZE)            # row names
ax.invert_yaxis()                                                             # first row on top
ax.set_xlim(0, 100)                                                           # rates
ax.set_xlabel("Response rate (%): at least 20% off the lesion volume")        # x-axis title
ax.set_title("On paper, most of the 27% vs 60% gap is counting and age")      # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Alpelisib: Singh et al., Clin Cancer Res 2024 (FDA approval summary) (label 27%), Canaud et al., '
               'Genet Med 2023 (EPIK-P1) and FDA review of Vijoice (NDA 215039), Table 7. Zovegalisib: Sisk et al., '
               "ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); Relay's subgroup slide (adults "
               '64%, ages 12 to 17 50%)')   # where the data come from, printed under the chart
show_plot("6.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading it.** The label's 27% counts only *confirmed* responses and treats patients without a scan as failures;
# counted like zovegalisib it is 38%. Sixteen of alpelisib's 37 patients were under 12 and on a fifth of the adult dose.
# Among patients aged 12 and over, alpelisib's rate is 50%; with zovegalisib's age mix, about 52%. What remains is a gap
# of under ten points with wide uncertainty. On paper, against alpelisib's **full** adult dose, the two drugs cannot be
# told apart.
#
# ### 6b. The bear case: is zovegalisib better only because its lesions are smaller?
#
# The main bear thesis is that zovegalisib looks better than alpelisib only because ReInspire treated smaller lesions.
# Cutting a lesion by 20% may be easier when it is small, so a trial of small lesions would post a higher response rate
# with any drug. The thesis needs **three things to be true at once**, and this subsection tests each in turn:
#
# 1. **Zovegalisib's lesions are smaller** than alpelisib's.
# 2. **Smaller lesions respond more often**, by enough to matter.
# 3. **Once lesion size is allowed for, the gap closes.**
#
# Management's view is that response does not depend on lesion size. At the ISSVA call (May 2026) Relay said responses
# were "independent of baseline lesion volume" and that several cuts of the data showed no significant difference
# between large and small lesions. With 20 patients, "no significant difference" is a weak statement: a real effect
# can easily hide in a sample that small. So the subsection measures the size effect rather than taking either side's
# word for it.

# %%
show_source("transcript_issva_2026-05_p66_independent_of_volume.jpg", "ISSVA call, May 2026, transcripts p. 66: responses independent of baseline lesion volume")   # screenshot of the source

# %%
show_source("transcript_issva_2026-05_p74_lesion_volume_answer.jpg", "ISSVA call, May 2026, transcripts p. 74: no significant difference between large and small lesions")   # screenshot of the source

# %% [markdown]
# #### Claim 1: are zovegalisib's lesions smaller?
#
# Zovegalisib's 20 starting volumes are known one by one (Sisk et al., ISSVA 2026, slide 7; Section 1). For alpelisib
# only the smallest, median and largest volume of each age group are public (FDA review, Table 7).
#
# **Toy example: rebuilding a group from three numbers.** Five patients with smallest 10 mL, median 100 mL and largest
# 1,000 mL are rebuilt as 10, 32, 100, 316 and 1,000 mL: evenly spaced on a log scale, because lesion sizes spread by
# multiplying rather than adding. It is a guess at the shape, used only to compare and average over sizes.
#
# **Toy example: how often is one group's lesion smaller?** Take group A = 1, 2, 3 and group B = 2, 3, 4. Of the 9
# pairs (one lesion from each), A's is smaller in 6, equal in 2 and larger in 1. Counting ties as half, A's lesion is
# smaller in (6 + 1) / 9 = 78% of pairs. 50% means no difference; the further from 50%, the bigger the gap. This
# **chance of a smaller lesion** uses every patient, not just the middle one.

# %%
# ---- Toy examples in code ---------------------------------------------------------------------------------------------------------
print("Toy: rebuilt sizes (mL):", np.round(10 ** np.interp(np.linspace(0, 1, 5), [0, 0.5, 1], [1, 2, 3])).astype(int))
toy_group_a, toy_group_b = np.array([1, 2, 3]), np.array([2, 3, 4])           # two toy groups of lesion sizes
toy_smaller = np.mean(toy_group_a[:, None] < toy_group_b[None, :]) + 0.5 * np.mean(toy_group_a[:, None] == toy_group_b[None, :])   # chance that a toy A lesion is smaller than a toy B lesion (ties count half)
print(f"Toy: chance a group-A lesion is smaller than a group-B lesion: {toy_smaller:.0%}")   # show the toy's result

# ---- Rebuild each alpelisib age group from its smallest, median and largest volume ---------------------------------------------
rebuilt = {}                                                                  # age group -> rebuilt volumes (litres)
for group, row in alp.iterrows():                                             # one age group at a time
    places = np.linspace(0, 1, int(row["n_baseline"]))                        # evenly spaced from smallest (0) to largest (1)
    log_sizes = np.interp(places, [0, 0.5, 1], np.log10([row["size_min_mL"], row["size_median_mL"], row["size_max_mL"]]))   # rebuilt sizes: spread between the published smallest, median and largest
    rebuilt[group] = 10 ** log_sizes / 1000                                   # back from logs, mL to litres
rebuilt["All 37"] = np.concatenate([rebuilt[g] for g in alp.index])           # all four age groups together
rebuilt["Ages 12 and over"] = np.concatenate([rebuilt["Age 12-17"], rebuilt["Adults"]])   # the ages zovegalisib treats
zovega_sizes = patients["baseline_L"].values                                  # zovegalisib's 20 volumes (litres)
alp_median = {"All 37": 0.735, "Adults": 2.106, "Age 12-17": 0.531,           # published medians (litres; FDA review, Canaud 2023) ...
              "Ages 12 and over": np.median(rebuilt["Ages 12 and over"])}     # ... and, where none is published, the rebuilt one

# ---- Compare the sizes ------------------------------------------------------------------------------------------------------------
size_rows = []                                                                # one row per alpelisib group
for group in ["All 37", "Ages 12 and over", "Adults", "Age 12-17"]:           # the groups compared below
    alp_sizes = rebuilt[group]                                                # that group's rebuilt volumes
    chance_smaller = (np.mean(zovega_sizes[:, None] < alp_sizes[None, :])
                      + 0.5 * np.mean(zovega_sizes[:, None] == alp_sizes[None, :]))   # every zovegalisib-alpelisib pair
    size_rows.append({"alpelisib group": group, "patients": len(alp_sizes), "median (L)": alp_median[group],   # add this row to the list
                      "zovegalisib median (L)": np.median(zovega_sizes),
                      "ratio of medians (alpelisib / zovegalisib)": alp_median[group] / np.median(zovega_sizes),
                      "chance a zovegalisib lesion is smaller (%)": chance_smaller * 100})
size_compare = pd.DataFrame(size_rows).set_index("alpelisib group")           # collect into a table
display(size_compare.round(2))                                                # show it

# %%
# ---- PLOT 6.2: starting lesion volumes in the two trials -------------------------------------------------------------------
plot_legend = ("starting target-lesion volume (horizontal axis, log scale). Each zovegalisib patient is a dot, with "
               "the median of the 20 marked. For each alpelisib age group, the line runs from the smallest to the "
               "largest lesion (FDA review, Table 7), the ticks are the rebuilt patients, and the diamond is the "
               "published median. Alpelisib's adults started with clearly larger lesions.")   # the legend, printed under the chart
# Chart type: dots and range lines on a log axis. Alternatives: box plots; Plot 6.3 (cumulative shares).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(zovega_sizes, np.zeros(N_KNOWN), MARKER, color=COLOR_ZOVEGA, alpha=0.7, label="Zovegalisib patient")   # the 20 known
ax.plot(np.median(zovega_sizes), 0, "D", color=INK, markersize=MARKER_SIZE + 1, label="Median")   # their median
for position, (group, row) in enumerate(alp.iterrows(), start=1):             # one row per alpelisib age group
    ax.plot([row["size_min_mL"] / 1000, row["size_max_mL"] / 1000], [position, position], color=COLOR_ALPELISIB, linewidth=THIN_LINE)   # draw a line or dots
    ax.plot(rebuilt[group], np.full(len(rebuilt[group]), position), "|", color=COLOR_ALPELISIB, markeredgecolor=COLOR_ALPELISIB,   # draw a line or dots
            markeredgewidth=1.8, markersize=12, label="Alpelisib patient (rebuilt)" if position == 1 else None)
    ax.plot(row["size_median_mL"] / 1000, position, "D", color=INK, markersize=MARKER_SIZE + 1)   # published median
ax.set_xscale("log")                                                          # sizes span four orders of magnitude
ax.set_xticks([0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10])                        # readable ticks
ax.set_xticklabels(["3 mL", "10 mL", "30 mL", "0.1 L", "0.3 L", "1 L", "3 L", "10 L"])   # x-axis tick labels
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_yticks(np.arange(5))                                                   # five rows
ax.set_yticklabels(["Zovegalisib\n(ages 12-63)"] + [f"Alpelisib\n{g.lower()}" for g in alp.index])   # row names
ax.set_ylim(5.2, -0.5)                                                        # zovegalisib on top; room at the bottom for the legend
ax.set_xlabel("Target-lesion volume at the start (log scale)")                # x-axis title
ax.set_title("Alpelisib's adults started with larger lesions")                # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower center", ncol=3)                                         # one row under the data
plot_source = ('Alpelisib: FDA review of Vijoice (NDA 215039), Table 7 (smallest, median and largest lesion by age). '
               'Zovegalisib: Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("6.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT 6.3: share of patients whose lesion is at most a given size --------------------------------------------------------
plot_legend = ("for each size on the x-axis, the share of each group's patients with a lesion that size or smaller. "
               'A curve further left means smaller lesions. Zovegalisib (plum) against all 37 alpelisib patients and '
               "alpelisib's adults.")   # the legend, printed under the chart
# Chart type: cumulative step curves. Alternatives: Plot 6.2; histograms.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for sizes, color, style, label in [(zovega_sizes, COLOR_ZOVEGA, "-", "Zovegalisib, 20 patients"),
                                   (rebuilt["All 37"], COLOR_ALPELISIB, "-", "Alpelisib, all 37 (rebuilt)"),
                                   (rebuilt["Adults"], COLOR_ALPELISIB, "--", "Alpelisib adults, 11 (rebuilt)")]:   # one curve per group
    ordered = np.sort(sizes)                                                  # smallest to largest
    ax.step(ordered, np.arange(1, len(ordered) + 1) / len(ordered) * 100, where="post", color=color, linestyle=style,   # a step outline
            label=f"{label}: median {np.median(sizes):.2f} L" + (" (published 0.74)" if "all 37" in label else ""))
ax.axhline(50, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)            # the median line
ax.set_xscale("log")                                                          # sizes span four orders of magnitude
ax.set_xticks([0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10])                        # readable ticks
ax.set_xticklabels(["3 mL", "10 mL", "30 mL", "0.1 L", "0.3 L", "1 L", "3 L", "10 L"])   # x-axis tick labels
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_ylim(0, 102)                                                           # shares
ax.set_xlabel("Target-lesion volume at the start (log scale)")                # x-axis title
ax.set_ylabel("Patients with a lesion this size or smaller (%)")              # y-axis title
ax.set_title("Overall the lesions match; only alpelisib's adults are larger")  # chart title
ax.legend(loc="upper left", fontsize=NOTE_SIZE)                               # which curve is which
plot_source = ('Alpelisib: FDA review of Vijoice (NDA 215039), Table 7 (volumes rebuilt from the smallest, median '
               'and largest by age). Zovegalisib: Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 '
               '(per-patient table)')   # where the data come from, printed under the chart
show_plot("6.3", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Claim 1, verdict: true only against alpelisib's adults.** Against all 37 alpelisib patients the lesions are about
# the same size: medians 0.65 L and 0.74 L, and a zovegalisib lesion is the smaller one in 45% of all pairs, no
# difference at all. Against alpelisib's ages 12 to 17 (median 0.53 L), zovegalisib's lesions are slightly *larger*.
# Only alpelisib's adults, the one group on the full 250 mg dose, had clearly larger lesions: a median about three times
# zovegalisib's (2.1 L), though the ranges overlap (a zovegalisib lesion is the smaller one in 57% of pairs).
#
# #### Claim 2: do smaller lesions respond more often?
#
# This can only be measured on zovegalisib's own 20 patients, whose sizes and results are known one by one. Three views:
# how deep each lesion shrank against its size; response rates by size band; and the size effect inside the yes/no model
# of Section 3, which also allows for each patient's dose.
#
# **Toy example: an odds ratio per tenfold size.** Odds are chance / (1 - chance): a 60% chance is odds of 1.5. Suppose a
# lesion of 0.5 L responds with a 60% chance, and a lesion ten times larger (5 L) has a quarter of the odds: 1.5 x 0.25 =
# 0.375, a chance of 0.375 / 1.375 = 27%. That "quarter" is the **odds ratio per tenfold size**. 1 means size does not
# matter; below 1, larger lesions respond less often.

# %%
# ---- Toy example in code ----------------------------------------------------------------------------------------------------------
toy_odds_small = 0.60 / (1 - 0.60)                                            # odds at 0.5 L
toy_odds_large = toy_odds_small * 0.25                                        # ten times larger, odds ratio 0.25
print(f"Toy: 60% at 0.5 L -> odds {toy_odds_small:.2f}; at 5 L odds {toy_odds_large:.3f}, chance {toy_odds_large / (1 + toy_odds_large):.0%}")   # show the toy's result

# ---- View 1: how deep each lesion shrank, against its size ------------------------------------------------------------------------
own_rng = np.random.default_rng(6)                                            # own random numbers (the main stream is untouched)
depth_slope, depth_intercept = np.polyfit(log_volume, patients["W12"], 1)     # straight line: week-12 change against log10 size
resampled_slopes = []                                                         # the slope in 2,000 resampled trials (bootstrap)
for _ in range(2000):                                                         # each time, draw 20 patients with replacement
    pick = own_rng.integers(0, N_KNOWN, N_KNOWN)                              # which patients this time
    if np.ptp(log_volume[pick]) > 0:                                          # need at least two different sizes
        resampled_slopes.append(np.polyfit(log_volume[pick], patients["W12"].values[pick], 1)[0])   # add this row to the list
print(f"Week-12 change: {depth_slope:+.0f} percentage points for each tenfold larger lesion "   # show the result as a sentence
      f"(80% range {np.percentile(resampled_slopes, 10):+.0f} to {np.percentile(resampled_slopes, 90):+.0f})")

# ---- View 2: response by size band ------------------------------------------------------------------------------------------------
size_bands = [("Under 0.5 L", 0, 0.5), ("0.5 to 1 L", 0.5, 1), ("1 L and over", 1, 100)]   # (name, from, up to)
band_rows = []                                                                # one row per band
for name, low, high in size_bands:                                            # each band in turn
    in_band = (zovega_sizes >= low) & (zovega_sizes < high)                   # patients in the band
    band_rows.append({"band": name, "patients": int(in_band.sum()), "responders": int(np.sum(week12_response[in_band])),   # add this row to the list
                      "median change at week 12 (%)": np.median(patients["W12"][in_band]),
                      "arms (100 / 300 / 400 mg)": " / ".join(str(int(np.sum(in_band & (arm_of_patient == a)))) for a in ARMS)})
band_table = pd.DataFrame(band_rows).set_index("band")                        # collect into a table
band_table["rate (%)"] = band_table["responders"] / band_table["patients"] * 100   # each size band's response rate
display(band_table.round(1))                                                  # show it

# ---- View 3: the size effect inside the model of Section 3 (dose allowed for) -----------------------------------------------------
# Views 3 and Test B describe Part 1's 20 observed patients, so they use the curve fitted to all 20 (coef_all_arms, Section 3b);
# readings for 400 mg once daily use this report's curve (coef), fitted to the 100 mg and 400 mg arms.
odds_ratio_tenfold = np.exp(coef_all_arms[:, 2] / spread[1])                  # coefficient per spread of log10 size -> per tenfold
print(f"Odds ratio per tenfold larger lesion: {np.median(odds_ratio_tenfold):.2f} (80% range {np.percentile(odds_ratio_tenfold, 10):.2f} "   # show the result as a sentence
      f"to {np.percentile(odds_ratio_tenfold, 90):.2f}); chance that larger lesions respond less often: {np.mean(odds_ratio_tenfold < 1):.0%}")

# %%
# ---- PLOT 6.4: how deep each lesion shrank, against its starting size ----------------------------------------------------------
plot_legend = ("one dot per zovegalisib patient: the week-12 change in lesion volume (vertical axis) against the "
               "starting volume (horizontal axis, log scale), coloured by arm (darker = higher dose). The sloping "
               "line is the straight-line trend through all 20 patients, and the horizontal line at -20% is the "
               "response line. Smaller lesions tended to shrink more, but large ones responded too.")   # the legend, printed under the chart
# Chart type: scatter with a trend line. Alternatives: bars by size band (Plot 6.5).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for arm in ARMS:                                                              # one colour per arm
    in_arm = arm_of_patient == arm                                            # patients in this arm
    ax.plot(zovega_sizes[in_arm], patients["W12"][in_arm], MARKER, color=COLOR_ARM[arm], label=f"{arm} mg BID")   # draw a line or dots
trend_sizes = np.array([0.08, 25])                                            # ends of the trend line (litres)
ax.plot(trend_sizes, depth_intercept + depth_slope * np.log10(trend_sizes), color=INK_SOFT, linestyle="--", linewidth=THIN_LINE,   # draw a line or dots
        label=f"Trend: {depth_slope:+.0f} points per tenfold size")
ax.axhline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response line
ax.text(0.085, -18, "response line (-20%)", color=INK_SOFT, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xscale("log")                                                          # sizes span 0.1 to 18 litres
ax.set_xticks([0.1, 0.3, 1, 3, 10])                                           # readable ticks
ax.set_xticklabels(["0.1 L", "0.3 L", "1 L", "3 L", "10 L"])                   # x-axis tick labels
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_xlim(0.08, 25)                                                         # sizes
ax.set_xlabel("Target-lesion volume at the start (log scale)")                # x-axis title
ax.set_ylabel("Change at week 12 (%)")                                        # y-axis title
ax.set_title("Smaller lesions shrank more, but large ones responded too")     # chart title
ax.legend(loc="lower right", fontsize=NOTE_SIZE)                              # which dot is which
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("6.4", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT 6.5: zovegalisib's response rate by lesion size band ---------------------------------------------------------------------
plot_legend = ("the share of zovegalisib patients responding at week 12 in each lesion-size band (under 0.5 L, 0.5 "
               "to 1 L, 1 L and over), with the count on each bar (7 of 9, 1 of 4, 4 of 7). The horizontal line is "
               "the rate of all 20 patients together (60%). Small lesions do best, but large lesions still responded "
               "4 of 7 times.")   # the legend, printed under the chart
# Chart type: bars. Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 0.9))                 # one chart
x = np.arange(len(band_table))                                                # one bar per band
ax.bar(x, band_table["rate (%)"], width=BAR_SIZE, color=COLOR_ZOVEGA)         # the rates
for k, (name, row) in enumerate(band_table.iterrows()):                       # label each bar
    ax.text(k, row["rate (%)"] - 2, f"{row['responders']} of {row['patients']}\n(median {row['median change at week 12 (%)']:.0f}%)",
            ha="center", va="top", color="white", fontsize=NOTE_SIZE)        # inside the top of the bar
ax.axhline(12 / 20 * 100, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE, label="All 20: 60%")   # overall rate
ax.set_xticks(x)                                                              # one tick per band
ax.set_xticklabels(band_table.index)                                          # band names
ax.set_ylim(0, 105)                                                           # rates
ax.set_ylabel("Responded at week 12 (%)")                                     # y-axis title
ax.set_title("Zovegalisib by lesion size: small lesions do best, large still 4 of 7")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
ax.legend(loc="upper right", fontsize=NOTE_SIZE)                              # the reference line
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("6.5", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT 6.6: how much lesion size matters, allowing for dose ------------------------------------------------------------------
plot_legend = ("a histogram of the plausible values of the odds ratio per tenfold larger lesion, from the yes/no "
               "model of Section 3b, which allows for dose and size together (horizontal axis, log scale). One "
               "vertical line marks 1, where size does not matter; the other marks the middle value (about 0.25). "
               "Values left of 1 mean that larger lesions respond less often.")   # the legend, printed under the chart
# Chart type: histogram on a log axis. Alternatives: a dot with an 80% range.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.hist(np.log10(odds_ratio_tenfold), bins=np.linspace(-3, 1.5, 46), color=COLOR_ZOVEGA, alpha=0.7)   # on a log scale
ax.axvline(0, color=INK, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)      # odds ratio 1: size does not matter
ax.axvline(np.log10(np.median(odds_ratio_tenfold)), color=COLOR_ZOVEGA, linewidth=LINE_WIDTH)   # the middle value
ax.text(0.05, ax.get_ylim()[1] * 0.92, "1: size does\nnot matter", color=INK, fontsize=NOTE_SIZE, va="top")   # a label written on the chart
ax.text(np.log10(np.median(odds_ratio_tenfold)) - 0.05, ax.get_ylim()[1] * 0.92, f"median {np.median(odds_ratio_tenfold):.2f}",   # a label written on the chart
        color=COLOR_ZOVEGA, fontsize=NOTE_SIZE, ha="right", va="top")
ax.set_xticks(np.log10([0.001, 0.01, 0.1, 1, 10]))                            # readable ticks
ax.set_xticklabels(["0.001", "0.01", "0.1", "1", "10"])                        # x-axis tick labels
ax.set_yticks([])                                                             # the height only shows how plausible each value is
ax.set_xlabel("Odds ratio for a tenfold larger lesion (log scale)")           # x-axis title
ax.set_title(f"Larger lesions probably respond less often ({np.mean(odds_ratio_tenfold < 1):.0%} chance), by an uncertain amount")   # chart title
plot_source = ("Sisk et al., ISSVA 2026, slide 7 (per-patient table); size term of this report's response curve (Section 3b)")   # where the data come from, printed under the chart
show_plot("6.6", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Claim 2, verdict: probably true, and stronger than management suggests.** Smaller lesions shrank more: about 20
# percentage points more for each tenfold smaller lesion (80% range 12 to 29). Under 0.5 L, 7 of 9 responded; 0.5 to 1 L,
# 1 of 4; at 1 L and over, 4 of 7. Allowing
# for dose, the model gives about a 90% chance that larger lesions respond less often, with an odds ratio per tenfold
# size of about 0.25, but anywhere from almost no effect to a large one (80% range 0.06 to 1). Relay's "no significant
# difference" is consistent with this: 20 patients cannot make a difference of this size "significant". Large lesions
# do respond, though: 4 of 7 at 1 L and over, including several litres.

# %% [markdown]
# #### Claim 2, continued: is the size effect really blood level in disguise? (added in version 21)
#
# **The worry.** Lesion size and dose were not spread evenly over the three arms. If the small lesions happened to sit in
# the arms with more drug in the blood, then "small lesions do better" could partly be "more drug does better".
# Statisticians call this **confounding**: two things move together, so one of them gets the credit for the other's work.
#
# The plan of this part, step by step:
#
# 1. A toy example that shows how confounding can fake a size effect, and how fitting both inputs at once removes it.
# 2. The real data: did the arms differ in lesion size? (Plot 6.6b)
# 3. The same two-input fit on the 20 patients, and each patient's change restated at one common blood level (Plot 6.6c).
# 4. The yes/no response: did more small lesions respond than their blood level alone predicts? (Plot 6.6d)
# 5. A check that needs no model at all: compare only patients on the same dose.
# 6. Does the answer depend on how the fit is written? Four other ways of writing it (Plot 6.6e).
#
# **Toy example: a size effect that is really a dose effect.** Six made-up patients in two arms. In this toy, lesion
# size does **not** matter at all. Only blood level matters: the high arm has twice the blood level of the low arm, and
# its lesions shrink 20 points more. But the low arm happens to hold the bigger lesions:
#
# | Patient | Arm (blood level) | Lesion size | Week-12 change |
# |---|---|---|---|
# | A, B, C | low (2,000 ng/mL) | 0.3 L, 1 L, 3 L | -10%, -10%, -10% |
# | D, E, F | high (4,000 ng/mL) | 0.1 L, 0.3 L, 1 L | -30%, -30%, -30% |
#
# A straight line through change against size alone (the way Plot 6.4 is drawn) finds that bigger lesions shrink less,
# a "size effect" that is really the arms' blood levels showing through. The fix is to fit **both inputs at once**:
#
# change = c + b_level × (doublings of blood level) + b_size × (tenfolds of lesion size)
#
# The fit chooses the three numbers c, b_level and b_size that make the misses between the line and the patients as
# small as possible (the sum of the squared misses: **least squares**, the same rule as the straight lines in Plot 6.4).
# With both inputs in, b_size measures how the change differs between two patients **with the same blood level** whose
# lesions differ tenfold. In the toy it comes out at exactly 0, and b_level at -20 points per doubling: the truth.
#
# This works only because the sizes **overlap** between the arms: both arms have a 0.3 L and a 1 L lesion, and those
# pairs differ by exactly 20 points. If every small lesion were in one arm and every big one in the other, no method
# could separate size from blood level: the data would not hold the answer.
#
# Blood level is counted in **doublings** (log base 2) and size in **tenfolds** (log base 10), so b_level reads
# directly as "points per doubling" and b_size as "points per tenfold". Section 3's yes/no model uses the same two
# inputs on log scales; only the units of the coefficients differ.

# %%
# ---- Toy example in code: six made-up patients, where only blood level matters -----------------------------------------------
toy_level = np.array([2000, 2000, 2000, 4000, 4000, 4000])                   # blood level of each toy patient (ng/mL)
toy_size = np.array([0.3, 1.0, 3.0, 0.1, 0.3, 1.0])                          # lesion size (litres): the low arm has the big ones
toy_change = np.array([-10, -10, -10, -30, -30, -30])                        # week-12 change (%): set by blood level alone

# Fit 1: change against size alone (one input)
toy_slope_size_only = np.polyfit(np.log10(toy_size), toy_change, 1)[0]       # points per tenfold larger lesion

# Fit 2: change against blood level and size together (two inputs)
toy_columns = np.column_stack([np.ones(6),                                   # a column of 1s: the intercept c
                               np.log2(toy_level / 2000),                    # doublings of blood level above the low arm
                               np.log10(toy_size)])                          # tenfolds of lesion size above 1 L
toy_c, toy_b_level, toy_b_size = np.linalg.lstsq(toy_columns, toy_change, rcond=None)[0]   # least squares: c, b_level, b_size

print(f"Toy, size alone:      {toy_slope_size_only:+.1f} points per tenfold larger lesion  (a fake size effect)")   # show the toy's result
print(f"Toy, both together:   size {toy_b_size:+.1f} points per tenfold; blood level {toy_b_level:+.1f} points per doubling  (the truth)")   # show the toy's result

# %%
# ---- PLOT 6.6a (toy): a fake size effect, and the fit that removes it ----------------------------------------------------------
plot_legend = ("six made-up patients on two doses: the week-12 change against lesion size (log "
               "scale). The dashed line is the fit on size alone, which slopes up: a fake size effect, because the "
               "large lesions happen to be on the low dose. The two flat lines are the fit with both inputs, one at "
               "each arm's blood level: flat, because in the toy only blood level matters.")   # the legend, printed under the chart
# Chart type: scatter with lines. Alternatives: the printed numbers above alone.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
toy_x = np.array([0.08, 4])                                                   # ends of the lines (litres)
for level, colour, name in [(2000, COLOR_ARM[100], "Low arm (2,000 ng/mL)"), (4000, COLOR_ARM[400], "High arm (4,000 ng/mL)")]:   # two toy arms
    in_arm = toy_level == level                                               # the three patients of this arm
    ax.plot(toy_size[in_arm], toy_change[in_arm], MARKER, color=colour, markersize=MARKER_SIZE + 2, label=name)   # draw a line or dots
    ax.plot(toy_x, toy_c + toy_b_level * np.log2(level / 2000) + toy_b_size * np.log10(toy_x), color=colour,
            linewidth=THIN_LINE)                                              # the two-input fit at this arm's level
toy_line = np.polyfit(np.log10(toy_size), toy_change, 1)                      # the size-only line
ax.plot(toy_x, np.polyval(toy_line, np.log10(toy_x)), color=GREY, linestyle="--", linewidth=THIN_LINE,   # draw a line or dots
        label=f"Size alone: {toy_slope_size_only:+.0f} per tenfold (fake)")
ax.plot([], [], color=INK_SOFT, linewidth=THIN_LINE, label="Both inputs: flat lines, 0 per tenfold")   # legend entry
ax.set_xscale("log")                                                          # sizes on a log scale
ax.set_xticks([0.1, 0.3, 1, 3])                                               # readable ticks
ax.set_xticklabels(["0.1 L", "0.3 L", "1 L", "3 L"])                           # x-axis tick labels
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_xlim(0.08, 4)                                                          # sizes
ax.set_ylim(-40, 2)                                                           # changes
ax.set_xlabel("Lesion size (log scale)")                                      # x-axis title
ax.set_ylabel("Week-12 change (%)")                                           # y-axis title
ax.set_title("Toy: size seems to matter, but only blood level does (toy)")    # chart title
ax.legend(loc="upper left")                                                   # which is which (in the empty corner)
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("6.6a", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Step 2. The real data: did the arms differ in lesion size?** Yes, in the direction that could fake a size effect.
# The 300 mg arm, where all six patients responded, had the smallest lesions: four of its six were 0.2 L or less. The
# two largest lesions in the trial (5.4 L and 18 L) were both on 100 mg, the arm with the least drug in the blood. The
# 400 mg arm, with the most drug, had mid-sized lesions (0.1 to 2.7 L). So the sizes overlap between the arms, but not
# evenly: just the situation the toy warns about.

# %%
# ---- Each patient's arm, blood level and lesion size, as plain arrays -----------------------------------------------------------
w12_change = patients["W12"].values.astype(float)                             # week-12 change (%) of each of the 20 patients
patient_arm = np.asarray(arm_of_patient)                                      # each patient's arm: 100, 300 or 400 (mg BID)
patient_level = np.array([arm_level[arm] for arm in patient_arm])             # each patient's arm level as taken (ng/mL, Section 3)
responded = np.asarray(week12_response).astype(bool)                          # True for a week-12 responder

size_by_arm = pd.DataFrame([{                                                 # one row per arm
    "arm": f"{arm} mg BID",
    "blood level as taken (ng/mL)": round(arm_level[arm]),
    "patients": int(np.sum(patient_arm == arm)),
    "responders": int(np.sum(responded[patient_arm == arm])),
    "median lesion (L)": np.median(zovega_sizes[patient_arm == arm]),
    "smallest (L)": zovega_sizes[patient_arm == arm].min(),
    "largest (L)": zovega_sizes[patient_arm == arm].max(),
    "lesions of 0.2 L or less": int(np.sum(zovega_sizes[patient_arm == arm] <= 0.2)),
} for arm in ARMS]).set_index("arm")
display(size_by_arm.round(1))                                                 # show it

# %%
# ---- PLOT 6.6b: starting lesion size in each arm --------------------------------------------------------------------------------
plot_legend = ("every scanned patient's starting lesion volume (vertical axis, log scale), by arm. Filled dots "
               "responded at week 12, open dots did not; the black line is the arm's median. Under each arm: its "
               "blood level as taken and its response count. The 300 mg arm had the smallest lesions; the two "
               "largest lesions were on 100 mg.")   # the legend, printed under the chart
# Chart type: dots by group. Alternatives: a box plot (too few patients); the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for position, arm in enumerate(ARMS):                                         # one column of dots per arm
    in_arm = np.where(patient_arm == arm)[0]                                  # this arm's patients
    for patient in in_arm:                                                    # one dot each
        same_size = in_arm[zovega_sizes[in_arm] == zovega_sizes[patient]]     # patients in this arm with exactly this size
        nudge = (list(same_size).index(patient) - (len(same_size) - 1) / 2) * 0.16   # spread out dots that would sit on top of each other
        ax.plot(position + nudge, zovega_sizes[patient], MARKER, markersize=MARKER_SIZE + 1.5, color=COLOR_ARM[arm],
                markerfacecolor=COLOR_ARM[arm] if responded[patient] else "white",   # filled = responded, open = did not
                markeredgecolor="white" if responded[patient] else COLOR_ARM[arm],
                markeredgewidth=MARKER_EDGE_WIDTH if responded[patient] else 1.2, zorder=3)
    ax.plot([position - 0.32, position + 0.32], [np.median(zovega_sizes[in_arm])] * 2, color=INK, linewidth=LINE_WIDTH, zorder=2)   # median
ax.plot([], [], MARKER, color=GREY, markersize=MARKER_SIZE + 1.5, label="Responded at week 12")   # legend entries
ax.plot([], [], MARKER, color=GREY, markerfacecolor="white", markeredgecolor=GREY, markeredgewidth=1.2,   # an empty line, only to add a legend entry
        markersize=MARKER_SIZE + 1.5, label="Did not respond")
ax.plot([], [], color=INK, linewidth=LINE_WIDTH, label="Arm median")           # an empty line, only to add a legend entry
ax.set_yscale("log")                                                          # sizes span 0.1 to 18 litres
ax.set_yticks([0.1, 0.3, 1, 3, 10])                                           # readable ticks
ax.set_yticklabels(["0.1 L", "0.3 L", "1 L", "3 L", "10 L"])                   # y-axis tick labels
ax.yaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_ylim(0.07, 30)                                                         # sizes
ax.set_xticks(range(len(ARMS)))                                               # one tick per arm
ax.set_xticklabels([f"{arm} mg BID\n{arm_level[arm]:,.0f} ng/mL\n{int(np.sum(responded[patient_arm == arm]))} of "   # x-axis tick labels
                    f"{int(np.sum(patient_arm == arm))} responded" for arm in ARMS])
ax.set_xlim(-0.6, 2.6)                                                        # room at the sides
ax.set_ylabel("Target-lesion volume at the start (log scale)")                # y-axis title
ax.set_title("The 300 mg arm had the smallest lesions; the two largest were on 100 mg")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
ax.legend(loc="upper right")                                                  # which dot is which
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); blood levels as '
               'taken from Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food) and '
               'Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity)')   # where the data come from, printed under the chart
show_plot("6.6b", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Step 3. Holding blood level fixed, on the real data.** The same two-input fit as in the toy, on the 20 patients:
#
# change = c + b_level × (doublings of blood level above the once-daily level) + b_size × (tenfolds of lesion size)
#
# Each patient's blood level is their arm's average as taken (1,738, 4,616 and 5,530 ng/mL, Section 3): individual
# levels are not public. Blood level is counted from the **400 mg once-daily level with food** (about 3,600 ng/mL),
# the regimen the forecast is about; counting from another level changes c but neither b_level nor b_size.
#
# **Restating each patient at one blood level.** To see the result on the familiar scatter, each patient's change is
# moved to what the fit says it would have been at the once-daily level:
#
# restated change = measured change − b_level × (that patient's doublings above the once-daily level)
#
# Toy example: the 100 mg arm's 1,738 ng/mL is about one doubling **below** 3,600 ng/mL. If b_level is −11 points per
# doubling, every 100 mg patient is moved about 11 points deeper (more shrinkage), because at the once-daily level they
# would have had about twice as much drug. The 300 and 400 mg patients sit above the once-daily level, so they move a
# little the other way. The size trend of the restated dots is b_size itself: the restating is just a picture of the fit.
#
# **How sure?** As in View 1, the trial is "re-run" many times by drawing 20 patients at random, with repeats, from the
# 20 there are (a **bootstrap**). Here the draws are made within each arm, so every arm keeps its patient count, and the
# fit is redone each time. The middle 80% of the 2,000 refitted values is the 80% range.

# %%
# ---- The two-input fit on the 20 patients ----------------------------------------------------------------------------------------
common_level = qd_fed.mean()                                                  # 400 mg once daily with food (ng/mL, Section 2)
doublings = np.log2(patient_level / common_level)                             # each patient's doublings of blood level above it
tenfolds = np.log10(zovega_sizes)                                             # each patient's tenfolds of lesion size above 1 L
two_input_columns = np.column_stack([np.ones(N_KNOWN), doublings, tenfolds])  # a 1 (for c), then the two inputs
c_fit, b_level, b_size = np.linalg.lstsq(two_input_columns, w12_change, rcond=None)[0]   # least squares: c, b_level, b_size
restated_change = w12_change - b_level * doublings                            # each change moved to the once-daily level
assert (round(b_level, 1), round(b_size, 1)) == MAIN_SIZE_LEVEL_FIT              # the appendix (A15) types these numbers in

print(f"Size alone (Plot 6.4):            {depth_slope:+.1f} points per tenfold larger lesion")   # show the result as a sentence
print(f"Blood level held fixed (two inputs): {b_size:+.1f} points per tenfold larger lesion")   # show the result as a sentence
print(f"Blood level, size held fixed:      {b_level:+.1f} points per doubling of blood level (negative = more shrinkage)")   # show the result as a sentence
for arm in ARMS:                                                              # how far each arm's patients were moved
    print(f"  {arm} mg BID: {doublings[patient_arm == arm][0]:+.2f} doublings from the once-daily level -> moved "   # show the result as a sentence
          f"{-b_level * doublings[patient_arm == arm][0]:+.1f} points; arm average {w12_change[patient_arm == arm].mean():+.1f}% "
          f"as measured, {restated_change[patient_arm == arm].mean():+.1f}% restated")

# ---- How sure? The same fit on 2,000 re-run trials, patients drawn within each arm ------------------------------------------------
rng_size_check = np.random.default_rng(21)                                    # own random numbers (the main stream is untouched)
resample_rows = []                                                            # the patients of each re-run trial
while len(resample_rows) < 2000:                                              # 2,000 re-runs
    rows = np.concatenate([rng_size_check.choice(np.where(patient_arm == arm)[0], np.sum(patient_arm == arm)) for arm in ARMS])   # a re-run trial: patients drawn again within each arm
    if all(np.ptp(tenfolds[rows][patient_arm[rows] == arm]) > 0 for arm in ARMS):   # keep it only if each arm has 2+ sizes
        resample_rows.append(rows)                                             # add this row to the list
rerun_b_size = np.array([np.linalg.lstsq(two_input_columns[rows], w12_change[rows], rcond=None)[0][2] for rows in resample_rows])   # the size effect in each re-run trial
print(f"Blood level held fixed: 80% range {np.percentile(rerun_b_size, 10):+.0f} to {np.percentile(rerun_b_size, 90):+.0f} points per "   # show the result as a sentence
      f"tenfold; larger lesions shrink less in {np.mean(rerun_b_size > 0):.1%} of re-runs")

# %%
# ---- PLOT 6.6c: week-12 change restated at the once-daily blood level, against lesion size -------------------------------------
plot_legend = ('the scatter of Plot 6.4 with blood level held fixed. Small open grey dots are the changes as '
               'measured; each is joined by a thin line to its restated value (filled, coloured by arm), the change '
               'the two-input fit expects at the once-daily blood level. Solid line: the size trend with blood level '
               'held fixed. Dashed: the size-only trend.')   # the legend, printed under the chart
# Chart type: scatter with lines. Alternatives: two scatters side by side (measured, restated).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for size, measured, restated in zip(zovega_sizes, w12_change, restated_change):   # the move of each patient
    ax.plot([size, size], [measured, restated], color=GREY_TONES[3], linewidth=THIN_LINE, zorder=1)   # draw a line or dots
ax.plot(zovega_sizes, w12_change, MARKER, color=GREY, markerfacecolor="white", markeredgecolor=GREY, markeredgewidth=0.8,
        markersize=MARKER_SIZE - 1.5, zorder=2, label="As measured")         # where each patient started
for arm in ARMS:                                                              # restated values, coloured by arm
    in_arm = patient_arm == arm                                                # this arm's patients
    ax.plot(zovega_sizes[in_arm], restated_change[in_arm], MARKER, color=COLOR_ARM[arm], zorder=3, label=f"{arm} mg BID, restated")   # draw a line or dots
line_x = np.array([0.08, 25])                                                 # ends of the trend lines (litres)
ax.plot(line_x, c_fit + b_size * np.log10(line_x), color=COLOR_MODEL, linewidth=LINE_WIDTH,
        label=f"Blood level held fixed: {b_size:+.0f} per tenfold")           # the two-input fit at the once-daily level
ax.plot(line_x, depth_intercept + depth_slope * np.log10(line_x), color=GREY, linestyle="--", linewidth=THIN_LINE,
        label=f"Size alone (Plot 6.4): {depth_slope:+.0f} per tenfold")       # the size-only line
ax.axhline(-20, color=INK_SOFT, linestyle=":", linewidth=THIN_LINE)          # the response line
ax.text(0.085, -18.5, "response line (-20%)", color=INK_SOFT, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xscale("log")                                                          # sizes span 0.1 to 18 litres
ax.set_xticks([0.1, 0.3, 1, 3, 10])                                           # readable ticks
ax.set_xticklabels(["0.1 L", "0.3 L", "1 L", "3 L", "10 L"])                   # x-axis tick labels
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_xlim(0.08, 25)                                                         # sizes
ax.set_ylim(-85, 25)                                                          # changes
ax.set_xlabel("Target-lesion volume at the start (log scale)")                # x-axis title
ax.set_ylabel("Week-12 change (%), restated")                                 # y-axis title
ax.set_title(f"With blood level held fixed, size still matters: {b_size:+.0f} points per tenfold, not {depth_slope:+.0f}")   # chart title
ax.legend(loc="lower right", ncol=2)                                          # which is which
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); blood levels as '
               'taken from Relay, Vascular Anomalies Update, May 2026, slide 11 (day-15 blood levels, with food) and '
               'Relay, May 2026 update, slide 16 (side effects, dose reductions, dose intensity)')   # where the data come from, printed under the chart
show_plot("6.6c", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Step 4. The yes/no response: did more small lesions respond than their blood level alone predicts?** Steps 1 to 3
# are about how *deeply* lesions shrank. A response needs a 20% fall, and that yes/no result is what the trial counts.
#
# **Toy example: an expected count is a sum of chances.** Three patients have chances of responding of 50%, 50% and
# 80%. On average, 0.5 + 0.5 + 0.8 = **1.8** of them respond. If 3 respond, that is 1.2 more than expected.
#
# Here each patient's chance comes from Section 3's yes/no model **with blood level as its only input** (same fitting
# method, size left out). Adding up the chances of the patients in a size band gives the responders that band would
# have if blood level were all that mattered. If small lesions beat that number, the excess is the size effect.

# %%
# ---- Toy example in code: an expected count --------------------------------------------------------------------------------------
toy_chances = np.array([0.5, 0.5, 0.8])                                       # three patients' chances of responding
print(f"Toy: expected responders = {' + '.join(f'{p:.1f}' for p in toy_chances)} = {toy_chances.sum():.1f}")   # show the toy's result

# ---- Section 3's yes/no model, refitted with blood level as its only input ---------------------------------------------------------
level_columns = np.column_stack([np.ones(N_KNOWN), (np.log(patient_level) - centre[0]) / spread[0]])   # a 1, then the scaled level (as Section 3)
level_grid = np.array(list(itertools.product(grid_values, repeat=2)))         # every (intercept, slope) pair on Section 3's grid
level_weight = fit_yes_no(level_columns, responded, level_grid)               # how plausible each pair is
level_draws = level_grid[rng_size_check.choice(len(level_grid), size=N_DRAWS, p=level_weight)]   # plausible pairs, drawn by weight
chance_from_level = 1 / (1 + np.exp(-(level_draws @ level_columns.T)))        # draws x patients: each patient's chance

expected_rows = []                                                            # one row per size band (Claim 2's bands)
for name, low, high in size_bands:                                             # each size band
    in_band = (zovega_sizes >= low) & (zovega_sizes < high)                   # the band's patients
    expected_in_band = chance_from_level[:, in_band].sum(axis=1)             # expected responders, one value per plausible fit
    expected_rows.append({"band": name, "patients": int(in_band.sum()), "responders seen": int(responded[in_band].sum()),   # add this row to the list
                          "expected from blood level alone": expected_in_band.mean(),
                          "80% low": np.percentile(expected_in_band, 10), "80% high": np.percentile(expected_in_band, 90),
                          "arms (100 / 300 / 400 mg)": " / ".join(str(int(np.sum(in_band & (patient_arm == arm)))) for arm in ARMS)})
expected_table = pd.DataFrame(expected_rows).set_index("band")                # collect into a table
display(expected_table.round(1))                                              # show it

# %%
# ---- PLOT 6.6d: responders seen against responders expected from blood level alone, by size band ---------------------------------
plot_legend = ("for each lesion-size band, two bars: the week-12 responders seen (plum) and the number that blood "
               "level alone predicts (grey), with a line for its 80% range over the plausible curves. Under each "
               "band, how many of its patients were on each dose. Small lesions responded more often than blood "
               "level alone predicts.")   # the legend, printed under the chart
# Chart type: paired bars. Alternatives: a ratio of seen to expected (harder to read with counts this small).
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
positions = np.arange(len(expected_table))                                    # one slot per band
ax.bar(positions - 0.19, expected_table["responders seen"], width=0.36, color=COLOR_ZOVEGA, label="Responders seen")   # bars
ax.bar(positions + 0.19, expected_table["expected from blood level alone"], width=0.36, color=GREY_TONES[3],   # bars
       label="Expected from blood level alone")
for slot, (name, row) in zip(positions, expected_table.iterrows()):           # labels and ranges, band by band
    ax.plot([slot + 0.19, slot + 0.19], [row["80% low"], row["80% high"]], color=INK, linewidth=THIN_LINE)   # 80% range
    ax.text(slot - 0.19, row["responders seen"] + 0.15, f"{row['responders seen']} of {row['patients']}",   # a label written on the chart
            ha="center", va="bottom", color=INK, fontsize=NOTE_SIZE)
    ax.text(slot + 0.19, row["80% high"] + 0.15, f"{row['expected from blood level alone']:.1f}",   # a label written on the chart
            ha="center", va="bottom", color=INK, fontsize=NOTE_SIZE)
ax.set_xticks(positions)                                                      # one tick per band
ax.set_xticklabels([f"{name}\narms 100 / 300 / 400 mg: {row['arms (100 / 300 / 400 mg)']}" for name, row in expected_table.iterrows()])   # x-axis tick labels
ax.set_ylim(0, 9.5)                                                           # counts
ax.set_ylabel("Responders at week 12")                                        # y-axis title
ax.set_title(f"Small lesions: {expected_table['responders seen'].iloc[0]} responders where blood level alone predicts about "
             f"{expected_table['expected from blood level alone'].iloc[0]:.0f}")   # chart title
ax.grid(axis="x", visible=False)                                              # no vertical gridlines
ax.legend(loc="upper right")                                                  # which bar is which
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); prediction from '
               'blood level alone (Section 6b)')   # where the data come from, printed under the chart
show_plot("6.6d", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Step 5. A check that needs no model: compare only patients on the same dose.** Take every pair of one responder and
# one non-responder **in the same arm**, and ask: did the responder have the smaller lesion? If size did not matter,
# the answer would be yes about half the time, like a coin toss. If small lesions respond more often, it would be yes
# well over half the time. Equal sizes count as half a yes.
#
# **Toy example.** One arm has two responders (0.2 L and 1 L) and one non-responder (0.5 L). That gives two pairs:
# 0.2 L against 0.5 L (the responder is smaller: yes) and 1 L against 0.5 L (no). One yes out of two pairs, 50%: no sign
# of a size effect in this arm.
#
# **How surprising is the real share?** Shuffle the lesion sizes at random among the patients of each arm (so size can
# no longer have anything to do with response), recount, and repeat 20,000 times. The share of shuffles that reach the
# real count says how easily chance alone produces it. The 300 mg arm adds no pairs: all six of its patients responded.

# %%
# ---- Toy example in code: pairs in one arm ---------------------------------------------------------------------------------------
toy_responders, toy_non_responders = [0.2, 1.0], [0.5]                       # lesion sizes (litres)
toy_yes = sum((r < n) + 0.5 * (r == n) for r in toy_responders for n in toy_non_responders)   # responder smaller: 1; equal: 0.5
print(f"Toy: {toy_yes:g} of {len(toy_responders) * len(toy_non_responders)} pairs have the smaller lesion in the responder")   # show the toy's result

# ---- The real pairs, arm by arm --------------------------------------------------------------------------------------------------
def smaller_lesion_count(sizes_used):
    """Number of same-arm (responder, non-responder) pairs in which the responder has the smaller lesion (ties count half)."""
    count = 0.0                                                                # start the count of pairs
    for arm in ARMS:                                                           # within each arm
        for r in sizes_used[(patient_arm == arm) & responded]:               # every responder in this arm ...
            for n in sizes_used[(patient_arm == arm) & ~responded]:          # ... against every non-responder in it
                count += (r < n) + 0.5 * (r == n)                              # a pair where the responder's lesion is smaller (ties count half)
    return count                                                               # the result


pair_count = sum(np.sum((patient_arm == arm) & responded) * np.sum((patient_arm == arm) & ~responded) for arm in ARMS)   # all responder / non-responder pairs within arms
smaller_real = smaller_lesion_count(zovega_sizes)                             # the real count
for arm in ARMS:                                                              # the sizes behind it
    print(f"  {arm} mg BID: responders {sorted(zovega_sizes[(patient_arm == arm) & responded].tolist())}, "   # show the result as a sentence
          f"non-responders {sorted(zovega_sizes[(patient_arm == arm) & ~responded].tolist())} (litres)")
shuffled_counts = []                                                          # the count after each shuffle
for _ in range(20000):                                                         # 20,000 shuffles
    shuffled = zovega_sizes.copy()                                            # start from the real sizes
    for arm in ARMS:                                                          # shuffle them within each arm
        in_arm = np.where(patient_arm == arm)[0]                               # this arm's patients
        shuffled[in_arm] = rng_size_check.permutation(shuffled[in_arm])        # shuffle the outcomes within the arm
    shuffled_counts.append(smaller_lesion_count(shuffled))                     # add this row to the list
print(f"Same-arm pairs: the responder had the smaller lesion in {smaller_real:g} of {pair_count} ({smaller_real / pair_count:.0%}); "   # show the result as a sentence
      f"chance alone gives at least that many in {np.mean(np.array(shuffled_counts) >= smaller_real):.0%} of shuffles")

# %% [markdown]
# **Step 6. Does the answer depend on how the fit is written?** The two-input fit makes choices, and each has a
# reasonable alternative. Each is refitted below on the same 2,000 re-run trials:
#
# | Way of fitting | What it changes | Why try it |
# |---|---|---|
# | **Base** (Step 3) | % change; doublings of blood level; tenfolds of size; least squares | Matches Plot 6.4 and Section 3 |
# | 1. Outcome on a log scale | ln(volume at week 12 / volume at the start) instead of % change | Treats growth and shrinkage alike; can never pass −100%. Turned back into points for a typical patient (median remaining volume) so it can sit in the same table |
# | 2. Inhibition instead of blood level | % inhibition from Relay's curve (Section 1e) instead of doublings | Closer to the biology: on the curve, 300 and 400 mg are almost the same, 100 mg clearly lower |
# | 3. Size effect allowed to change with blood level | adds b × (doublings × tenfolds); the size effect is read at the once-daily level | Size might matter more, or less, when there is more drug |
# | 4. Median regression | makes the **sum of the misses** smallest, not the sum of the squared misses | Less swayed by a few very large shrinkages (P19 and P20, about −70%) |
# | Within each arm only (Step 5's idea, as a line) | gives each arm its own level instead of a line through the three arm levels | Needs no assumption about how blood level works |
#
# **Toy example: median regression.** For the numbers 1, 2 and 9, the value with the smallest sum of squared misses is
# their mean, 4; the value with the smallest sum of plain misses is their median, 2. The 9 pulls the mean, not the
# median. Median regression does the same for a line. It is found here by a simple loop: fit by least squares, give
# each patient a weight of 1 / (their miss), so far-off patients get less say, refit, and repeat until the line settles.

# %%
# ---- Toy example in code: mean against median ------------------------------------------------------------------------------------
toy_numbers = np.array([1, 2, 9])
print(f"Toy: smallest sum of squared misses at the mean {toy_numbers.mean():.0f}; smallest sum of misses at the median {np.median(toy_numbers):.0f}")   # show the toy's result

# ---- The six ways of fitting the size effect, as one small function ---------------------------------------------------------------
log_ratio = np.log(1 + w12_change / 100)                                      # ln(volume at week 12 / volume at the start)
typical_remaining = np.exp(np.median(log_ratio))                              # median share of the lesion left at week 12
inhibition_of_patient = emax_curve(patient_level, HUMAN_MAX, HUMAN_EC50)      # % inhibition at each arm's level (Section 1e)


def size_effect(way, rows):                                                    # a small function, used below (what it does is in the next line)
    """Size effect in points of week-12 change per tenfold larger lesion, fitted one way on the patients in 'rows'."""
    ones, size, change = np.ones(len(rows)), tenfolds[rows], w12_change[rows]  # the pieces most ways use
    if way == "Size alone (Plot 6.4)":                                         # way 0: lesion size alone
        return np.polyfit(size, change, 1)[0]                                  # slope of a one-input line
    if way == "Base: blood level held fixed (Step 3)":                         # the base: blood level held fixed
        return np.linalg.lstsq(np.column_stack([ones, doublings[rows], size]), change, rcond=None)[0][2]   # the result
    if way == "1. Outcome on a log scale":                                     # way 1: change on a log scale
        b = np.linalg.lstsq(np.column_stack([ones, doublings[rows], size]), log_ratio[rows], rcond=None)[0][2]   # the size slope of that fit
        return typical_remaining * (np.exp(b) - 1) * 100                       # back to points, for a typical patient
    if way == "2. Inhibition instead of blood level":                          # way 2: inhibition instead of blood level
        return np.linalg.lstsq(np.column_stack([ones, inhibition_of_patient[rows], size]), change, rcond=None)[0][2]   # the result
    if way == "3. Size effect changes with blood level":                       # way 3: the size effect may change with blood level
        columns = np.column_stack([ones, doublings[rows], size, doublings[rows] * size])   # the extra column: doublings x tenfolds
        return np.linalg.lstsq(columns, change, rcond=None)[0][2]             # size effect where doublings = 0: the once-daily level
    if way == "4. Median regression":                                          # way 4: median regression
        columns = np.column_stack([ones, doublings[rows], size])               # a 1, blood level and size, for this re-run
        weights = np.ones(len(rows))                                           # start: everyone has the same say
        for _ in range(50):                                                    # refit until the line settles
            fit = np.linalg.lstsq(columns * weights[:, None], change * weights, rcond=None)[0]   # weighted least squares (repeated to reach the median fit)
            weights = 1 / np.sqrt(np.maximum(np.abs(change - columns @ fit), 0.5))   # weight 1 / miss (rows take its square root)
        return fit[2]                                                          # the result
    if way == "Within each arm only":                                          # way 5: compare lesions within each arm only
        arm_columns = [(patient_arm[rows] == arm).astype(float) for arm in ARMS]   # one 0/1 column per arm: each arm its own level
        return np.linalg.lstsq(np.column_stack([size] + arm_columns), change, rcond=None)[0][0]   # the result


way_names = ["Size alone (Plot 6.4)", "Base: blood level held fixed (Step 3)", "1. Outcome on a log scale",
             "2. Inhibition instead of blood level", "3. Size effect changes with blood level", "4. Median regression",
             "Within each arm only"]                                           # the names of the ways, in table order
everyone = np.arange(N_KNOWN)                                                 # all 20 patients
size_effect_rows = []                                                          # start an empty list: one entry per row of the table
for way in way_names:                                                         # each way: the real fit, then the 2,000 re-runs
    reruns = np.array([size_effect(way, rows) for rows in resample_rows])      # the size effect in every re-run trial, for this way
    size_effect_rows.append({"way of fitting": way, "points per tenfold larger lesion": size_effect(way, everyone),   # add this row to the list
                             "80% low": np.percentile(reruns, 10), "80% high": np.percentile(reruns, 90),
                             "re-runs where larger lesions shrink less (%)": np.mean(reruns > 0) * 100})
size_effect_table = pd.DataFrame(size_effect_rows).set_index("way of fitting")   # collect into a table
display(size_effect_table.round(1))                                           # show it
print(f"Inhibition at each arm's level: " + ", ".join(f"{arm} mg {emax_curve(arm_level[arm], HUMAN_MAX, HUMAN_EC50):.0f}%" for arm in ARMS))   # show the result as a sentence

# %%
# ---- PLOT 6.6e: the size effect, fitted six ways ---------------------------------------------------------------------------------
plot_legend = ("one row per way of fitting the size effect: the change at week 12 per tenfold larger lesion, in "
               "percentage points. The dot is the fit on the real data and the line its 80% range over 2,000 re-run "
               "trials (patients drawn again within each arm). The vertical line at 0 means that size does not "
               "matter; the base fit is in plum. Every way of fitting finds that larger lesions shrink less.")   # the legend, printed under the chart
# Chart type: dots with range lines. Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for slot, (way, row) in enumerate(size_effect_table.iterrows()):              # one row per way, first on top
    colour = COLOR_ZOVEGA if way.startswith("Base") else COLOR_MODEL          # the base fit stands out
    ax.plot([row["80% low"], row["80% high"]], [slot, slot], color=colour, linewidth=LINE_WIDTH)   # 80% range
    ax.plot(row["points per tenfold larger lesion"], slot, MARKER, color=colour, markersize=MARKER_SIZE + 2)   # the fit itself
    ax.text(row["80% high"] + 1.2, slot, f"{row['points per tenfold larger lesion']:+.0f}", va="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.axvline(0, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # no size effect
ax.text(0.8, len(size_effect_table) - 0.45, "size does not matter", color=INK_SOFT, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_yticks(range(len(size_effect_table)))                                  # one tick per way
ax.set_yticklabels(size_effect_table.index)                                   # way names
ax.set_ylim(len(size_effect_table) - 0.3, -0.7)                               # first way on top
ax.set_xlim(-8, 52)                                                           # points per tenfold
ax.set_xlabel("Week-12 change per tenfold larger lesion (percentage points; dot = fit, line = 80% range)")   # x-axis title
ax.set_title("Every way of fitting it: larger lesions shrink less")           # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table); 2,000 re-run '
               'trials (Section 6b)')   # where the data come from, printed under the chart
show_plot("6.6e", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **Claim 2, continued, verdict: some of the size effect was blood level, most of it is not, and it is weaker for the
# yes/no response than for depth.**
#
# * *Depth of shrinkage.* With blood level held fixed, a tenfold larger lesion shrinks about 16 points less at week 12,
#   against 20 points with size alone. So roughly a fifth of the size trend in Plot 6.4 was blood level showing through.
#   Every other way of writing the fit agrees on the direction (Plot 6.6e), with central values from about +13 to +25.
# * *The yes/no response.* Small lesions (under 0.5 L) gave 7 responders where blood level alone predicts about 5;
#   large lesions (1 L and over) responded about as their blood level predicts (Plot 6.6d). Within the same arm, the
#   responder had the smaller lesion in only a little over half of the pairs, about what chance alone gives. So size
#   changes **how deep** a lesion shrinks more clearly than **whether** it crosses the 20% line.
# * *What it means.* The bear case is weaker still: size explains little of zovegalisib's response rate. And the size
#   sensitivity of the once-daily forecast (Plot 6.9 below: about 37% if its lesions were twice the forecast's sizes,
#   against 45%) uses Section 3's size term, which already holds blood level fixed but may still be on the strong side,
#   so that downside is more likely overstated than understated.
#
# **Which curve this part uses.** Views 3 and Test B below describe Part 1's 20 observed patients, so they use the
# response curve fitted to all 20 (Section 3b, the curve of version 24). Readings for 400 mg once daily (Plot 6.9 and
# 6d) use this report's curve, fitted to the 100 mg and 400 mg arms.
#
# The limits: blood levels are arm averages, not each patient's own; only 20 patients, so every range is wide; and the
# within-arm check cannot use the 300 mg arm, where everyone responded.

# %% [markdown]
# #### Exposure or lesion size: which matters more? And is it the same for alpelisib? (added in version 39)
#
# **The question.** Is it right to say that drug exposure is the main driver of response, and that the starting lesion
# size also contributes? And do smaller lesions also respond more on alpelisib?
#
# **How the comparison is made.** The two-input fit above gives one number for each input: about -11 points of week-12
# change per doubling of blood level, and about +16 points per tenfold larger lesion. These units differ, so the cell
# below puts them on common ground three ways: (1) the change for a **typical difference** between two of the 20 patients
# (one standard deviation of each input); (2) the change over the **range seen** (100 to 400 mg as taken; the middle half
# of lesion sizes; all lesion sizes); and (3) the **share of the spread** in week-12 change that each input explains on
# its own (R squared: 0% = nothing, 100% = all).
#
# **Toy example: a typical difference.** If blood levels among patients typically differ by a factor of 2 and each
# doubling is worth 10 points, a typical difference in blood level is worth 10 points. If lesion sizes typically differ by
# a factor of 10 and each tenfold is worth 10 points, a typical difference in size is also worth 10 points: the two
# inputs matter equally, even though their units differ.

# %%
# ---- Exposure and lesion size side by side (the two-input fit above) --------------------------------------------------------------
def explained_share(input_columns):                                           # a small function, used below (what it does is in the next line)
    """Share of the spread in week-12 change that a straight-line fit on these input columns explains (R squared)."""
    design = np.column_stack([np.ones(N_KNOWN)] + input_columns)              # a 1 (for c), then the inputs
    fitted = design @ np.linalg.lstsq(design, w12_change, rcond=None)[0]      # the fitted changes
    return 1 - np.sum((w12_change - fitted) ** 2) / np.sum((w12_change - w12_change.mean()) ** 2)   # 1 - misses / spread


share_both = explained_share([doublings, tenfolds])                           # both inputs together
share_level, share_size = explained_share([doublings]), explained_share([tenfolds])   # each input alone
size_low, size_high = np.percentile(zovega_sizes, [25, 75])                   # the middle half of lesion sizes (litres)
side_by_side = pd.DataFrame({                                                 # one column per input
    "blood level (exposure)": [f"{b_level:+.1f} points per doubling",
                               f"{b_level * doublings.std():+.0f} points (one step = x {2 ** doublings.std():.2f})",
                               f"{b_level * (doublings.max() - doublings.min()):+.0f} points (100 to 400 mg as taken, x {2 ** (doublings.max() - doublings.min()):.1f})",
                               f"{share_level:.0%}"],
    "lesion size": [f"{b_size:+.1f} points per tenfold",
                    f"{b_size * tenfolds.std():+.0f} points (one step = x {10 ** tenfolds.std():.1f})",
                    f"{b_size * np.log10(size_high / size_low):+.0f} points (middle half, {size_low:.2f} to {size_high:.1f} L); "
                    f"{b_size * (tenfolds.max() - tenfolds.min()):+.0f} points (all, {zovega_sizes.min():g} to {zovega_sizes.max():g} L)",
                    f"{share_size:.0%}"]},
    index=["effect on the week-12 change (two-input fit)", "a typical difference between two patients",
           "over the range seen", "share of the spread explained alone (both together: "
           f"{share_both:.0%})"])                                             # the four ways of comparing
display(side_by_side)                                                         # show the table
assert (round(b_level * doublings.std()), round(b_size * tenfolds.std())) == (-8, 9)   # a typical difference: 8 and 9 points
assert (round(b_level * (doublings.max() - doublings.min())), round(b_size * np.log10(size_high / size_low)),
        round(b_size * (tenfolds.max() - tenfolds.min()))) == (-18, 10, 36)    # over the range seen
assert (round(share_level * 100), round(share_size * 100), round(share_both * 100)) == (24, 28, 40)   # shares explained

# ---- Alpelisib: children on 50 mg against adults on 250 mg (FDA review, Table 7, typed in above) -----------------------------------
children = alp.loc[["Age 2-5", "Age 6-11", "Age 12-17"]]                      # the three children's groups, all on 50 mg
ALP_CHILD_MEDIAN_ML = 644                                                     # median starting volume of the 23 children (FDA review, Table 7, "Pediatrics")
child_responders, child_scanned = int(children["responders"].sum()), int(children["n_week24"].sum())   # 7 of 23
largest_group = children["size_median_mL"].idxmax()                           # the children's group with the largest lesions
print(f"Alpelisib: children on 50 mg {child_responders} of {child_scanned} (median {ALP_CHILD_MEDIAN_ML} mL); adults on 250 mg "
      f"{alp.loc['Adults', 'responders']} of {alp.loc['Adults', 'n_week24']} (median {alp.loc['Adults', 'size_median_mL']} mL); "
      f"largest children's lesions: {largest_group}, median {children.loc[largest_group, 'size_median_mL']} mL, "
      f"{children.loc[largest_group, 'responders']} of {children.loc[largest_group, 'n_week24']}")   # show the result as a sentence
assert (child_responders, child_scanned) == (7, 23) and (alp.loc["Adults", "responders"], alp.loc["Adults", "n_week24"]) == (5, 9)   # 30% and 56%
assert largest_group == "Age 6-11" and children.loc[largest_group, "responders"] == 1   # the 6-11 group: largest lesions, 1 of 7

# %%
show_source("fda_review_p57_dose_size_considerations.jpg", "FDA review of Vijoice (NDA 215039), printed p. 57: lower exposure in children, lower response, and limited response at 50 mg with lesions over 1,000 mL")   # screenshot of the source

# %%
show_source("fda_review_p58_table7_by_age.jpg", "FDA review of Vijoice (NDA 215039), printed p. 58, Table 7: response at week 24 and starting lesion volume by age")   # screenshot of the source

# %% [markdown]
# **What it shows: zovegalisib.** In Part 1, exposure and lesion size matter **about equally**. A typical difference
# between two patients is worth about 8 points of week-12 change for blood level and about 9 points for lesion size, and
# each input alone explains about a quarter of the spread between patients (24% and 28%; 40% together). Over the range
# seen, the dose step from 100 to 400 mg is worth about 18 points; the middle half of lesion sizes about 10 points; the
# full range of sizes (0.1 to 18 L) about 36 points. So "exposure is the main driver" goes a little too far for these 20
# patients. Better: **response depends on two things, the exposure, which the dose controls, and the lesion size, which
# the patient brings.** The exposure effect sits mainly between 100 mg and the higher doses (Plot 1.2a).
#
# **What it shows: alpelisib.** The FDA's clinical pharmacology review names the same two factors (screenshot above):
#
# * **Exposure.** Children on 50 mg have less than a third of the adults' exposure, and responded less often: 7 of 23
#   (30%) against 5 of 9 adults on 250 mg (56%). The adults responded best even though their lesions were the largest
#   (median 2,106 mL against 644 mL in children).
# * **Lesion size.** Among the children, all on 50 mg, the 6 to 11 year-olds had the largest lesions (median 993 mL) and
#   the lowest response, 1 of 7 (14%). Looking at single patients, the FDA found limited shrinkage at 50 mg in some
#   patients with lesions over 1,000 mL.
#
# The FDA calls these analyses exploratory: the groups are small, and the pattern among the children is not tidy (the
# 2 to 5 year-olds had the smallest lesions, 333 mL, but 2 of 7 responded, against 4 of 9 aged 12 to 17 with 531 mL).
# Still, both drugs point the same way: **enough exposure first, and at a given exposure, smaller lesions do better.**

# %% [markdown]
# #### Claim 3: once size is allowed for, does the gap close?
#
# Two tests.
#
# **Test A: how strong would the size effect have to be?** If one trial's lesions are bigger, a size effect lowers its
# response rate. The gap between two response rates, measured in log-odds (the logarithm of the odds), divided by the
# size difference in tenfolds, gives the odds ratio per tenfold that would explain the whole gap.
#
# *Toy example.* Trial A responds 60% of the time (log-odds 0.41), trial B 40% (log-odds -0.41): a gap of 0.81. If B's
# lesions are twice as large (0.30 of a tenfold), size explains the gap only if each tenfold multiplies the odds by
# e^(-0.81 / 0.30) = 0.07. Compare that with what the data say (Claim 2): if the required effect is far stronger than
# anything plausible, size cannot be the explanation.
#
# **Test B: standardise for size.** Ask the model of Section 3 what response rate zovegalisib's own Part 1 patients (same
# arms, same doses) would have had if their lesions had been the sizes of each alpelisib group (the rebuilt groups), and
# set that beside what alpelisib achieved. This is the clinic example of 6a, with lesion size in place of age. Lesions
# outside zovegalisib's range (0.1 to 18 L) are held at its edges, because the model knows nothing beyond them.

# %%
# ---- Toy example in code ----------------------------------------------------------------------------------------------------------
toy_gap = np.log(0.6 / 0.4) - np.log(0.4 / 0.6)                               # log-odds gap between 60% and 40%
print(f"Toy: log-odds gap {toy_gap:.2f}; lesions twice as large = {np.log10(2):.2f} of a tenfold; "   # show the toy's result
      f"required odds ratio per tenfold {np.exp(-toy_gap / np.log10(2)):.2f}")

# ---- Test A: the size effect each comparison would need -----------------------------------------------------------------------------
def log_odds(rate):
    """Log-odds of a rate between 0 and 1."""
    return np.log(rate / (1 - rate))                                           # the result


comparisons = [                                                               # (name, alpelisib rate, alpelisib group for sizes, zovegalisib rate)
    ("Label: 10 of 37 vs 12 of 20", 10 / 37, "All 37", 12 / 20),
    ("Counted alike: 12 of 32 vs 12 of 20", 12 / 32, "All 37", 12 / 20),
    ("Ages 12 and over: 9 of 18 vs 12 of 20", 9 / 18, "Ages 12 and over", 12 / 20),
    ("Adults: 5 of 9 vs 9 of 14", 5 / 9, "Adults", 9 / 14),
]
typical_effect = -np.log(np.median(odds_ratio_tenfold))                       # log-odds lost per tenfold larger lesion, typical value
break_even_rows = []                                                          # one row per comparison
for name, alp_rate, group, zov_rate in comparisons:                           # each comparison in turn
    size_gap_tenfolds = np.log10(alp_median[group] / np.median(zovega_sizes))   # how much larger alpelisib's lesions are (medians)
    rate_gap = log_odds(zov_rate) - log_odds(alp_rate)                        # how much better zovegalisib did, in log-odds
    if size_gap_tenfolds > 0:                                                 # alpelisib's lesions larger: size could explain some of it
        needed = np.exp(-rate_gap / size_gap_tenfolds)                        # odds ratio per tenfold that would explain all of it
        chance_that_strong = np.mean(odds_ratio_tenfold <= needed)            # how plausible that is, given Claim 2
        share_explained = min(100.0, typical_effect * size_gap_tenfolds / rate_gap * 100)   # share a typical effect explains
    else:                                                                     # alpelisib's lesions smaller: size works the other way
        needed, chance_that_strong, share_explained = np.nan, 0.0, 0.0         # no shift needed: nothing to explain
    break_even_rows.append({"comparison": name, "alpelisib lesions larger by (x)": 10 ** size_gap_tenfolds,   # add this row to the list
                            "gap (log-odds)": rate_gap, "odds ratio per tenfold needed": needed,
                            "chance the size effect is that strong (%)": chance_that_strong * 100,
                            "share of the gap a typical size effect explains (%)": share_explained})
break_even = pd.DataFrame(break_even_rows).set_index("comparison")           # collect into a table
display(break_even.round(3))                                                  # show it

# ---- Test B: zovegalisib's Part 1 patients, standardised to each alpelisib group's lesion sizes ------------------------------------------
arm_counts = {arm: int(np.sum(arm_of_patient == arm)) for arm in ARMS}        # 7, 6 and 7 scanned patients per arm
standardised_rows = []                                                        # one row per alpelisib group
for group, alp_responders, alp_patients in [("All 37", 12, 32), ("Ages 12 and over", 9, 18), ("Adults", 5, 9), ("Age 12-17", 4, 9)]:   # each alpelisib group: (name, responders, patients)
    sizes_here = np.log10(np.clip(rebuilt[group], zovega_sizes.min(), zovega_sizes.max()))   # held inside zovegalisib's range
    rate_draws = sum(arm_counts[arm] / N_KNOWN * response_chance(arm_level[arm], sizes_here, coef_all_arms).mean(axis=1) for arm in ARMS)   # zovegalisib's expected rate at this group's lesion sizes
    own_draws = sum(arm_counts[arm] / N_KNOWN * response_chance(arm_level[arm], log_volume, coef_all_arms).mean(axis=1) for arm in ARMS)   # ... and at zovegalisib's own lesions
    standardised_rows.append({"alpelisib group": group, "alpelisib achieved (%)": alp_responders / alp_patients * 100,   # add this row to the list
                              "alpelisib count": f"{alp_responders} of {alp_patients}",
                              "zovegalisib Part 1 at these sizes (%)": rate_draws.mean() * 100,
                              "10th percentile": np.percentile(rate_draws, 10) * 100, "90th percentile": np.percentile(rate_draws, 90) * 100,
                              "zovegalisib Part 1 at its own sizes (%)": own_draws.mean() * 100})
standardised = pd.DataFrame(standardised_rows).set_index("alpelisib group")   # collect into a table
display(standardised.round(1))                                                # show it

# ---- Zovegalisib 400 mg once daily at alpelisib adults' lesion sizes (used again in 6d) ------------------------------------------------------
p_qd_at_alp_adults = response_chance(qd_fed.mean(), np.log10(rebuilt["Adults"]), coef).mean(axis=1)   # this report's curve (3b)
print(f"Zovegalisib 400 mg QD at alpelisib adults' lesion sizes: {p_qd_at_alp_adults.mean():.0%} "
      f"({np.percentile(p_qd_at_alp_adults, 10):.0%} to {np.percentile(p_qd_at_alp_adults, 90):.0%}), "
      f"against {p_qd_fed.mean():.0%} at the lesion sizes of the forecast (3c)")   # show the result as a sentence

# %%
# ---- PLOT 6.7: how strong a size effect each comparison would need ------------------------------------------------------------------------
plot_legend = ("one row per way of comparing the two drugs. The dot is the odds ratio per tenfold size that would "
               "explain the whole response gap by lesion size alone (horizontal axis, log scale). The shaded band is "
               "the 80% range of the size effect in zovegalisib's own data, and the line its median. A dot far left "
               "of the band asks for an implausibly strong size effect.")   # the legend, printed under the chart
# Chart type: dots on a log axis with a reference band. Alternatives: the table above.
needed_rows = break_even.dropna(subset=["odds ratio per tenfold needed"])    # comparisons where alpelisib's lesions are larger
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 0.8))                 # one chart, a little shorter
ax.axvspan(np.percentile(odds_ratio_tenfold, 10), np.percentile(odds_ratio_tenfold, 90), color=COLOR_ZOVEGA, alpha=BAND_ALPHA,
           label="Plausible size effect (80% range)")                         # the band
ax.axvline(np.median(odds_ratio_tenfold), color=COLOR_ZOVEGA, linewidth=THIN_LINE, label="Median size effect")   # a vertical reference line
rows_y = np.arange(len(needed_rows))[::-1]                                    # first row at the top
for y, (name, row) in zip(rows_y, needed_rows.iterrows()):                    # one row each
    shown = max(row["odds ratio per tenfold needed"], 1e-6)                   # keep tiny values on the axis
    ax.plot(shown, y, MARKER, color=COLOR_ALPELISIB, markersize=MARKER_SIZE + 3)   # draw a line or dots
    ax.text(shown * 1.6, y, f"{row['odds ratio per tenfold needed']:.2g} needed" if shown > 1e-6 else "< 0.000001 needed",   # a label written on the chart
            va="center", color=INK, fontsize=NOTE_SIZE)
ax.set_xscale("log")                                                          # odds ratios multiply
ax.set_xlim(1e-7, 10)                                                         # wide enough for the extreme case
ax.set_yticks(rows_y)                                                         # one row each
ax.set_yticklabels(needed_rows.index, fontsize=NOTE_SIZE)                     # comparison names
ax.set_ylim(-0.7, len(needed_rows) - 0.3)                                     # a little room around the rows
ax.set_xlabel("Odds ratio per tenfold larger lesion needed to explain the whole gap (log scale)")   # x-axis title
ax.set_title("Lesion size cannot explain the gap to the label")               # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower left", fontsize=NOTE_SIZE)                               # the band
plot_source = ('Alpelisib: Singh et al., Clin Cancer Res 2024 (FDA approval summary), Canaud et al., Genet Med 2023 '
               "(EPIK-P1) and FDA review of Vijoice (NDA 215039), Table 7. Zovegalisib: this report's response curve "
               '(Section 3b), fitted to the 100 mg and 400 mg arms of Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table) (size term)')   # where the data come from, printed under the chart
show_plot("6.7", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT 6.8: zovegalisib's Part 1 patients at alpelisib's lesion sizes, against what alpelisib achieved ----------------------------------
plot_legend = ("for each alpelisib group (all ages, ages 12 and over, ages 12 to 17, adults), two rows: alpelisib's "
               "observed rate (gold) and the rate the model expects for zovegalisib's Part 1 patients, with the same "
               "arms and doses, if their lesions had been that group's sizes (plum). Each line is the 80% range: "
               "plausible true rates from the count for alpelisib, plausible curves for zovegalisib.")   # the legend, printed under the chart
# Chart type: paired dots with a range. Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 0.85))                # one chart
rows_y = np.arange(len(standardised))[::-1]                                   # first row at the top
for y, (group, row) in zip(rows_y, standardised.iterrows()):                  # one row per alpelisib group
    ax.hlines(y + 0.12, row["10th percentile"], row["90th percentile"], color=COLOR_ZOVEGA, linewidth=LINE_WIDTH * 2, alpha=0.5)   # horizontal line(s): a range
    ax.plot(row["zovegalisib Part 1 at these sizes (%)"], y + 0.12, MARKER, color=COLOR_ZOVEGA, markersize=MARKER_SIZE + 2,   # draw a line or dots
            label="Zovegalisib Part 1, standardised to these sizes" if y == rows_y[0] else None)
    ax.plot(row["alpelisib achieved (%)"], y - 0.12, "D", color=COLOR_ALPELISIB, markersize=MARKER_SIZE + 1,   # draw a line or dots
            label="Alpelisib achieved (unconfirmed, scanned)" if y == rows_y[0] else None)
    ax.text(102, y, f"{row['zovegalisib Part 1 at these sizes (%)']:.0f}% vs {row['alpelisib achieved (%)']:.0f}% ({row['alpelisib count']})",   # a label written on the chart
            va="center", color=INK, fontsize=NOTE_SIZE)
ax.set_yticks(rows_y)                                                         # one row per group
group_names = {"All 37": "Alpelisib, all 37", "Ages 12 and over": "Alpelisib, ages 12 and over", "Adults": "Alpelisib adults (250 mg)",
               "Age 12-17": "Alpelisib, ages 12-17 (50 mg)"}                  # row names
ax.set_yticklabels([group_names[g] for g in standardised.index])               # y-axis tick labels
ax.set_xlim(0, 150)                                                           # rates, with room for the labels
ax.set_xticks([0, 20, 40, 60, 80, 100])                                       # rate ticks only
ax.set_ylim(-1.6, len(standardised) - 0.3)                                    # room at the bottom for the legend
ax.set_xlabel("Response rate (%)")                                            # x-axis title
ax.set_title("At alpelisib's lesion sizes, zovegalisib still leads, except against adults")   # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="lower center", ncol=2, fontsize=NOTE_SIZE)                     # which mark is which, under the rows
plot_source = ('Alpelisib: FDA review of Vijoice (NDA 215039), Table 7 and Canaud et al., Genet Med 2023 (EPIK-P1). '
               "Zovegalisib: this report's response curve (Section 3b), fitted to the 100 mg and 400 mg arms of Sisk "
               "et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table), read at alpelisib's "
               'lesion sizes')   # where the data come from, printed under the chart
show_plot("6.8", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Claim 3, verdict: false for the headline, unresolved against full-dose adults.**
#
# * **Against the label (27%) or alpelisib counted alike (38%),** lesion size explains almost nothing. The lesions are
#   about the same size (alpelisib's median 13% larger), so size could close the gap only if each tenfold of size cut the
#   odds of response tens of millions of times over; the plausible effect is about fourfold. A typical size effect
#   explains 5% to 8% of the gap. Standardised to all 37 alpelisib patients' lesion sizes, zovegalisib's Part 1 patients
#   would still be expected to respond about 61% of the time, against alpelisib's 38%.
# * **Against alpelisib's patients aged 12 and over** (50%), a typical size effect explains about a third of the gap:
#   standardised to their sizes, zovegalisib's Part 1 patients would be expected to respond 58% of the time.
# * **Against alpelisib's ages 12 to 17,** size works the other way: their lesions were *smaller*, yet they responded
#   less (4 of 9, on 50 mg) than zovegalisib would be expected to at their sizes (62%). Dose, not size, is the likely
#   reason.
# * **Against alpelisib's adults,** the only fair dose comparison, the gap is small (64% against 56%) and their lesions
#   about three times larger. A typical size effect explains the whole gap: at the adults' sizes the model expects
#   zovegalisib's Part 1 patients to respond 55% of the time, against 56% for alpelisib's adults. Here the bear case
#   cannot be rejected, but there was little gap to explain in the first place.
#
# Two things the size adjustment does not touch, both of which favour zovegalisib: its responses were read at week 12
# against alpelisib's week 24 (zovegalisib's count rose to 13 of 20 by week 24), and alpelisib's adult responses came
# with the toxicity that drives patients to stop (6c to 6e).
#
# #### What it means for the once-daily read-out
#
# The size effect matters more for the next data set than for the comparison with alpelisib. If the once-daily cohort
# enrols larger lesions than the forecast assumes, its response rate will be lower for that reason alone. The forecast is
# read at the lesions of the 100 mg and 400 mg arms (Section 3c), which are already larger than the 300 mg arm's. The chart
# shows the once-daily forecast if every lesion were a given multiple of those sizes.

# %%
# ---- The once-daily forecast if the cohort's lesions are larger or smaller than Part 1's --------------------------------------------------
size_multiples = np.exp(np.linspace(np.log(0.25), np.log(8), 31))             # from a quarter to eight times Part 1's sizes
p_qd_by_size = np.array([response_chance(qd_fed.mean(), forecast_volume + np.log10(m), coef).mean(axis=1) for m in size_multiples])   # multiples x draws
for m in [0.5, 1, 2, 3, 4]:                                                   # a few multiples
    k = np.argmin(np.abs(size_multiples - m))                                 # nearest one computed
    print(f"Lesions {size_multiples[k]:.1f} x the forecast's lesion sizes: once-daily forecast {p_qd_by_size[k].mean():.0%} "
          f"({np.percentile(p_qd_by_size[k], 10):.0%} to {np.percentile(p_qd_by_size[k], 90):.0%})")   # show the result as a sentence

# %%
# ---- PLOT 6.9: the once-daily forecast against the size of the cohort's lesions ---------------------------------------------------------------
plot_legend = ("the week-12 forecast for 400 mg once daily with food (line, with the band holding the middle 80% of "
               "plausible rates) if every lesion were a given multiple (horizontal axis, log scale) of the sizes the "
               "forecast is read at, the 14 lesions of the 100 mg and 400 mg arms. The vertical lines mark the "
               "forecast's own sizes (x 1) and alpelisib adults' median (x 2.5). The gold lines are alpelisib's "
               "adults on the full dose (56%) and all ages counted alike (38%), both at week 24.")   # the legend, printed under the chart
# Chart type: a line with a band on a log axis. Alternatives: a table at a few multiples (printed above).
forecast_median = np.median(10 ** forecast_volume)                            # median lesion of the forecast (L)
adults_multiple = size_compare.loc["Adults", "median (L)"] / forecast_median   # alpelisib adults' median, as a multiple of it
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.fill_between(size_multiples, np.percentile(p_qd_by_size, 10, axis=1) * 100, np.percentile(p_qd_by_size, 90, axis=1) * 100,   # a shaded band between two lines
                color=COLOR_QD_FED, alpha=BAND_ALPHA, linewidth=0, label="80% of plausible rates")
ax.plot(size_multiples, p_qd_by_size.mean(axis=1) * 100, color=COLOR_QD_FED, label="Once-daily forecast")   # draw a line or dots
ax.axvline(1, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the forecast's own sizes
ax.axvline(adults_multiple, color=COLOR_ALPELISIB, linestyle=REFERENCE_STYLE,
           linewidth=THIN_LINE)                                               # alpelisib adults' sizes
ax.text(1.05, 8, f"the forecast's sizes\n(median {forecast_median:.2f} L)", color=INK_SOFT, fontsize=NOTE_SIZE)   # a label written on the chart
ax.text(adults_multiple * 1.05, 8, f"alpelisib adults' median (x {adults_multiple:.1f})",
        color=COLOR_ALPELISIB, fontsize=NOTE_SIZE)                             # a label written on the chart
ax.set_xscale("log")                                                          # multiples
ax.set_xticks([0.25, 0.5, 1, 2, 4, 8])                                        # readable ticks
ax.set_xticklabels(["x 1/4", "x 1/2", "x 1", "x 2", "x 4", "x 8"])             # x-axis tick labels
ax.xaxis.set_minor_formatter(plt.NullFormatter())                             # no labels on in-between ticks
ax.set_ylim(0, 100)                                                           # rates
ax.set_xlabel("Once-daily cohort's lesions as a multiple of the forecast's sizes (log scale)")   # x-axis title
ax.set_ylabel("Week-12 response forecast (%)")                                # y-axis title
ax.axhline(5 / 9 * 100, color=COLOR_ALPELISIB, linewidth=THIN_LINE)          # alpelisib adults on the full dose
ax.text(7.9, 5 / 9 * 100 + 1.5, "alpelisib adults, 250 mg: 5 of 9 (56%), week 24", color=COLOR_ALPELISIB,   # a label written on the chart
        fontsize=NOTE_SIZE, ha="right")
ax.axhline(12 / 32 * 100, color=COLOR_ALPELISIB, linewidth=THIN_LINE, linestyle=":")   # alpelisib, all ages, counted alike
ax.text(7.9, 12 / 32 * 100 + 1.5, "alpelisib, all ages: 12 of 32 (38%), week 24", color=COLOR_ALPELISIB, fontsize=NOTE_SIZE,   # a label written on the chart
        ha="right")
ax.set_title("Size for size with alpelisib adults, once daily falls below their 56%")   # chart title
ax.legend(loc="upper right", fontsize=NOTE_SIZE)                              # which is which
plot_source = ("Forecast of Section 3c (this report's response curve (Section 3b), fitted to the 100 mg and 400 mg "
               'arms of Sisk et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table)) at larger '
               'lesion sizes; alpelisib adults and all ages: FDA review of Vijoice (NDA 215039), Table 7 and Canaud '
               'et al., Genet Med 2023 (EPIK-P1)')   # where the data come from, printed under the chart
show_plot("6.9", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- Size for size: once daily against alpelisib's adults, two ways of matching the sizes ----------------------------------------
p_qd_adult_median = response_chance(qd_fed.mean(), forecast_volume + np.log10(adults_multiple), coef).mean(axis=1)   # every lesion x 2.5
size_match_rows = []                                                          # one row per way of matching
for way, draws_ in [("Own lesions (the forecast)", p_qd_fed),
                    ("Every lesion scaled to the adults' median", p_qd_adult_median),
                    ("Adults' lesions rebuilt from smallest, median, largest", p_qd_at_alp_adults)]:   # each way of reading the forecast
    size_match_rows.append({"once daily read at": way, "forecast (%)": draws_.mean() * 100,   # add this row to the list
                            "80% range": f"{np.percentile(draws_, 10):.0%} to {np.percentile(draws_, 90):.0%}",
                            "chance above alpelisib adults on 250 mg (5 of 9)": np.mean(draws_ > adult_rate) * 100,
                            "chance above alpelisib all ages (12 of 32)": np.mean(draws_ > unconfirmed_rate) * 100})
size_match = pd.DataFrame(size_match_rows).set_index("once daily read at")    # collect into a table
display(size_match.round(0))                                                  # show it
rebuilt_geo_mean = 10 ** np.mean(np.log10(rebuilt["Adults"]))                 # the rebuild's typical (geometric mean) size
print(f"Geometric mean lesion: forecast {10 ** forecast_volume.mean():.2f} L; adults' rebuild {rebuilt_geo_mean:.2f} L; "
      f"adults' median {size_compare.loc['Adults', 'median (L)']:.2f} L")      # show the result as a sentence
assert p_qd_adult_median.mean() < p_qd_at_alp_adults.mean() < adult_rate.mean()   # both matchings stay below 56%

# %% [markdown]
# **Size for size, is once daily worse than alpelisib's full adult dose?** Probably, yes. Plot 6.9 marks two alpelisib rates,
# both counted like zovegalisib (a 20% fall, unconfirmed) but at week 24. If every once-daily lesion were 2.5 times larger,
# so that their median matched the 2.1 L of alpelisib's adults, the forecast would be about 35%, against the 56% (5 of 9)
# of adults on alpelisib's full 250 mg dose; once daily comes out ahead in only 18% of plausible cases. Matching the
# adults' whole size range instead (rebuilt from the smallest, median and largest lesion, which puts several adult lesions
# well below 1 L) gives 45%, still ahead in only 29% of cases. The model is linear in the logarithm of size, so what
# counts is the typical (geometric mean) size, and that depends on how the adults' sizes spread, which was not published.
# Either way, on this report's conservative curve, once daily at the same lesion sizes is most likely a little below
# full-dose alpelisib in adults, not above it. Three things soften this: 5 of 9 is a small count (80% range 35% to 73%);
# alpelisib's rate was read at week 24 and zovegalisib's at week 12, and later scans add responders (Section 4b); and few
# adults stay on 250 mg (Section 6c). Against alpelisib's patients of all ages counted alike (12 of 32, 38%), whose lesions
# match the forecast's in size (median 0.735 L against 0.85 L), once daily is ahead in about two plausible cases in three.
#
# **How "ahead in X% of plausible cases" is made.** Each of the 20,000 plausible once-daily rates (one per response curve,
# read at the scaled lesion sizes) is paired with one plausible alpelisib rate drawn from its count (a beta curve: every
# rate equally likely, updated with 5 of 9 or 12 of 32). X% is the share of pairs in which once daily's rate is the higher
# one. So both uncertainties are in it: the curve's and the small alpelisib count's.

# %% [markdown]
# #### Week 12 against week 24 (added in version 26)
#
# Zovegalisib's 60% was read at week 12; every alpelisib rate above was read at week 24. If lesions keep shrinking, a week
# 24 rate is higher than a week 12 rate, and the comparison is tilted towards alpelisib. Is there an alpelisib reading at
# week 12? Three sources:
#
# * **EPIK-P1, change in lesion volume over time** (FDA review of NDA 215039, Table 21, printed pages 93 and 94). The
#   median and mean percentage change in the summed volume of the target lesions, by time point, for the 37 patients
#   with target lesions. Only patients with a scan in each window count, so the groups differ from one time point to the
#   next: 18 patients at week 12 (scan in weeks 10 to 20), 31 at week 24. No response counts are given at week 12. The
#   FDA wrote that EPIK-P1 did not have enough data on responses at week 12 to tell whether a response can be seen by
#   then (printed p. 59). The same page notes that in the earlier compassionate-use programme, clinical improvement (not a
#   volume response) was seen by day 90 in all 17 patients.
# * **EPIK-P2, response rates over time** (results posted on ClinicalTrials.gov, NCT04589650; see 6d): adults on 125 mg
#   and children aged 6 to 17 on 50 mg, at week 16, week 24 and, confirmed, by week 48.
# * **Zovegalisib, Part 1** (the per-patient table of 1a): all 20 patients at week 12, and the 8 with both a week-12 and a
#   week-24 scan. Seven of the 8 week-24 values are in the ISSVA table (slide 7, row W24); P11's (-53%) is from Relay's
#   case-study slide (deck slide 20), after the cutoff.
#
# Screenshots of Table 21 and of the FDA's remark on week 12 follow; the values below are typed from Table 21. The week-24
# figures for all ages agree with the EPIK-P1 paper (third screenshot: median -9.0%, mean -13.7%). The last two
# screenshots are the zovegalisib sources (also in 1a and 4b).

# %%
show_source("fda_review_p93_table21_week12_week24.jpg", "FDA review of Vijoice, printed p. 93, Table 21: change in summed target lesion volume at weeks 12 and 24, by age (continued on p. 94 with weeks 52 and end of study)")   # screenshot of the source

# %%
show_source("fda_review_p59_week12_insufficient.jpg", "FDA review of Vijoice, printed p. 59: not enough data on responses at week 12 in EPIK-P1; clinical improvement by day 90 in the earlier compassionate-use programme")   # screenshot of the source

# %%
show_source("canaud_2023_genetmed_p5_week24_volume_change.jpg", "Canaud et al., Genet Med 2023 (EPIK-P1), p. 5: change in target lesion volume at week 24 (median -9.0%, mean -13.7%)")   # screenshot of the source

# %%
show_source("sisk_issva2026_s7_patient_table.jpg", "Sisk, ISSVA 2026, slide 7: per-patient table (rows W12 and W24)")   # screenshot of the source

# %%
show_source("relay_may2026_s20_vignette_P11.jpg", "Relay, May 2026 deck, slide 20: P11 case study (week-24 value -53%, after the cutoff)")   # screenshot of the source

# %%
# ---- Lesion volume change over time: EPIK-P1 (FDA review, Table 21) and zovegalisib Part 1 (1a) ------------------------------
epik_p1_text = """group,week,patients,median_change,mean_change
Alpelisib EPIK-P1: all ages,12,18,-17.17,-18.85
Alpelisib EPIK-P1: all ages,24,31,-9.01,-13.66
Alpelisib EPIK-P1: adults (250 mg),12,4,-19.31,-19.77
Alpelisib EPIK-P1: adults (250 mg),24,9,-20.93,-19.69
Alpelisib EPIK-P1: under 18 (mostly 50 mg),12,14,-14.09,-18.59
Alpelisib EPIK-P1: under 18 (mostly 50 mg),24,22,-3.58,-11.20
"""
over_time = pd.read_csv(io.StringIO(epik_p1_text))                            # one row per group and week
both_scans = patients["W24"].notna().values                                   # zovegalisib patients with a week-24 scan
zovega_rows = [("Zovegalisib Part 1: all scanned", 12, N_KNOWN, patients["W12"].median(), patients["W12"].mean()),
               ("Zovegalisib Part 1: the 8 with two scans", 12, int(both_scans.sum()),
                patients.loc[both_scans, "W12"].median(), patients.loc[both_scans, "W12"].mean()),
               ("Zovegalisib Part 1: the 8 with two scans", 24, int(both_scans.sum()),
                patients.loc[both_scans, "W24"].median(), patients.loc[both_scans, "W24"].mean())]   # zovegalisib rows: (group, week, patients, median change, mean change)
over_time = pd.concat([over_time, pd.DataFrame(zovega_rows, columns=over_time.columns)], ignore_index=True)   # add them under the alpelisib rows
display(over_time.round(1))                                                   # show it
week12_yes = int((patients.loc[both_scans, "W12"] <= -20).sum())             # responders at week 12, among the 8
week24_yes = int((patients.loc[both_scans, "W24"] <= -20).sum())             # ... and at week 24
print(f"Zovegalisib, the 8 with two scans: {week12_yes} responders at week 12, {week24_yes} at week 24 "   # show the result as a sentence
      f"(two more at -19.5% and -19.8%; P06, not among the 8, crossed 20% at its next scan)")
epik_p2 = pd.DataFrame({"week 16": [6 / 54, 5 / 56], "week 24": [9 / 54, 11 / 56], "week 48, confirmed": [9 / 54, 13 / 56]},
                       index=["EPIK-P2 adults, 125 mg (of 54)", "EPIK-P2 children 6-17, 50 mg (of 56)"]) * 100   # EPIK-P2 response rates over time (%)
display(epik_p2.round(1))                                                     # response rates over time (%)
# Once daily at week 12, by depth, with every lesion scaled to alpelisib adults' median (the line of Section 5)
qd_adult_size_mean = (qd_columns @ depth_coef + depth_coef[2] * np.log10(adults_multiple)).mean()   # mean change, lesions x 2.5
print(f"Once daily with food, mean week-12 change: {(qd_columns @ depth_coef).mean():.1f}% at the forecast's lesions, "
      f"{qd_adult_size_mean:.1f}% with every lesion x {adults_multiple:.1f} (alpelisib adults on 250 mg at week 12: -19.8%, 4 patients)")   # show the result as a sentence
assert week12_yes == 5 and week24_yes == 5 and over_time["patients"].iloc[0] == 18   # a check: the run stops here if this is not true

# %%
# ---- PLOT 6.7a: median change in lesion volume at week 12 and week 24 ---------------------------------------------------------
plot_legend = ("one line per group, from its median change in lesion volume at week 12 to its median at week 24 "
               "(lower = more shrinkage): alpelisib in EPIK-P1 (all ages, adults, under 18) and zovegalisib's 8 "
               "patients with two scans. The number of patients is at each point. The cross is zovegalisib's median "
               "for all 20 patients at week 12, and the dashed line is the 20% response line.")   # the legend, printed under the chart
# Chart type: a slope chart. Alternatives: the table above.
slope_groups = [("Zovegalisib Part 1: the 8 with two scans", COLOR_ZOVEGA, "-"),
                ("Alpelisib EPIK-P1: adults (250 mg)", COLOR_ALPELISIB, "-"),
                ("Alpelisib EPIK-P1: all ages", COLOR_ALPELISIB, "--"),
                ("Alpelisib EPIK-P1: under 18 (mostly 50 mg)", COLOR_ALPELISIB, ":")]
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for name, color, style in slope_groups:                                       # one line per group
    rows_g = over_time[over_time["group"] == name].sort_values("week")        # its two time points
    ax.plot(rows_g["week"], rows_g["median_change"], MARKER, linestyle=style, color=color, label=name)   # draw a line or dots
    for _, r in rows_g.iterrows():                                            # patients at each point
        ax.text(r["week"] + (0.4 if r["week"] == 24 else -0.4), r["median_change"], f"n={r['patients']}",   # a label written on the chart
                ha="left" if r["week"] == 24 else "right", va="center", fontsize=NOTE_SIZE, color=INK_SOFT)
ax.plot(12, patients["W12"].median(), "x", color=COLOR_ZOVEGA, markeredgecolor=COLOR_ZOVEGA, markersize=MARKER_SIZE + 2, markeredgewidth=2,   # draw a line or dots
        label=f"Zovegalisib, all 20 at week 12 (median {patients['W12'].median():.0f}%)")
ax.axhline(-20, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the response line
ax.text(13.0, -23.5, "-20%: the response line", color=INK_SOFT, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xticks([12, 24])                                                       # the two time points
ax.set_xticklabels(["Week 12", "Week 24"])                                     # x-axis tick labels
ax.set_xlim(8, 28)                                                            # room for the labels
ax.set_ylim(-60, 5)                                                           # changes
ax.set_ylabel("Median change in lesion volume (%)")                           # y-axis title
ax.set_title("Zovegalisib lesions keep shrinking; alpelisib's median does not")   # chart title
ax.legend(loc="lower left", fontsize=NOTE_SIZE)                               # which line is which
plot_source = ('Alpelisib: FDA review of Vijoice (NDA 215039), Table 21. Zovegalisib: Sisk et al., ISSVA 2026, '
               'late-breaking presentation, slide 7 (per-patient table) and Relay, May 2026 update, slide 13 '
               '(response over time); '
               'the week-24 value of P11 from Relay, Vascular Anomalies Update, May 2026, slide 20')   # where the data come from, printed under the chart
show_plot("6.7a", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.**
#
# * **At week 12, zovegalisib shrinks lesions more.** Its 20 Part 1 patients had a median change of -27% (mean -29%);
#   alpelisib's 18 EPIK-P1 patients with a week-12 scan, -17% (mean -19%), and its 4 adults on 250 mg, -19% (mean -20%).
#   This report's once-daily line (Section 5) gives a mean of -23% at the forecast's lesions and -21% with every lesion
#   2.5 times larger: about level with alpelisib's adults on the full dose at week 12, on 4 patients.
# * **Zovegalisib's lesions kept shrinking.** For the 8 patients with two scans, the median went from -38% at week 12 to
#   -54% at week 24, and 9 of 11 later 12-week changes were further falls (8 of 10 without P11's week-24 scan, which
#   came after the cutoff; Section 4b). Responders among the 8 stayed at
#   5, with two more just short (-19.5% and -19.8%).
# * **Alpelisib's EPIK-P1 median did not deepen** (-17% at week 12, -9% at week 24 for all ages; -19% and -21% for adults),
#   though the patients differ between the two time points. In the randomised EPIK-P2 trial, response rates did rise
#   between week 16 and week 24: from 11% to 17% in adults on 125 mg and from 9% to 20% in children on 50 mg.
# * **For the comparison:** setting zovegalisib's week-12 rate against alpelisib's week-24 rate does not flatter
#   zovegalisib; if anything it flatters alpelisib a little. The size-for-size comparison above (once daily probably below
#   the 56% of alpelisib's adults at week 24) should be read with that in mind: on depth at week 12, the two are about level.

# %% [markdown]
# **The bear case in one table.**
#
# | Claim | Verdict | Evidence |
# |---|---|---|
# | Zovegalisib's lesions are smaller | Only against alpelisib's adults | Medians 0.65 L against 0.74 L (all 37) and 2.1 L (adults); a zovegalisib lesion is the smaller one in 45% of pairs against all 37 |
# | Smaller lesions respond more often | They shrink deeper; whether they respond more often is less clear | About 20 points deeper shrinkage per tenfold smaller lesion, 16 with blood level held fixed; 7 of 9 under 0.5 L against 4 of 7 at 1 L and over, but about what blood level predicts once the arms are allowed for (Claim 2, continued) |
# | The gap closes once size is allowed for | No for the headline; can't be ruled out against full-dose adults | Size explains 5-8% of the gap to 27-38%; standardised to alpelisib's sizes zovegalisib still expects 61% vs 38%; against adults 55% vs 56%, a gap that was small to begin with (64% vs 56%) |
#
# **What would settle it at ASH:** response rates by lesion size band for all 32 Part 1 patients and the once-daily
# cohort (especially lesions over 1 L), and the once-daily cohort's median lesion size. A once-daily cohort with
# lesions twice the forecast's sizes would lower the expected rate from 45% to about 37% through size alone; about three
# times, to about 34%. (At alpelisib adults' rebuilt sizes it would stay at 45%: the forecast already uses the larger
# lesions of the 100 mg and 400 mg arms, and the adults' group also includes some small lesions.)
#
# %% [markdown]
# ### 6c. In practice: which alpelisib doses do patients take?
#
# Vijoice comes as 50, 125 and 250 mg tablets. Children start on 50 mg; adults take 250 mg. The 125 mg tablet lets doses
# move: in EPIK-P1, 10 of 28 children aged 6 or more had their dose raised and 4 of 18 adults had theirs lowered (FDA
# review, printed p. 52, screenshot below). So a 125 mg prescription can be a child stepped up or an adult stepped down,
# but **a 250 mg prescription can only be an adult on the full dose**.

# %%
show_source("fda_review_p52_dose_changes.jpg", "FDA review of Vijoice, printed p. 52: 10 of 28 children aged 6 or more had a dose increase; 4 of 18 adults had a dose reduction")   # screenshot of the source

# %% [markdown]
# **The data.** A broker note of 12 March 2026 (pages 6-7) charts IQVIA prescription counts for Vijoice by month,
# April 2022 to January 2026: all fills, the share new to the brand, and the share of each tablet strength. The values
# below were read off those charts (totals are printed on the chart; shares measured to about half a point).
#
# **Source.** Broker note, 12 March 2026, page 7 (bundle p. 77): IQVIA Vijoice prescriptions by tablet strength.

# %%
show_source("broker_note_2026-03-12_p7_iqvia_dose_mix.jpg", "Broker note, 12 Mar 2026, p. 7: dose mix")   # screenshot of the source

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
assert len(vijoice) == 46 and np.allclose(vijoice[["dose50_pct", "dose125_pct", "dose250_pct"]].sum(axis=1), 100, atol=0.2)   # a check: the run stops here if this is not true
recent, previous_year = vijoice.tail(RECENT_MONTHS), vijoice.iloc[-2 * RECENT_MONTHS:-RECENT_MONTHS]   # last 12 months, and the 12 before
share_250 = recent["dose250_pct"].mean() / 100                                # share of fills that are 250 mg, recently
print(f"Last {RECENT_MONTHS} months: 50 mg {recent['dose50_pct'].mean():.0f}%, 125 mg {recent['dose125_pct'].mean():.0f}%, "   # show the result as a sentence
      f"250 mg {share_250:.0%} of fills; first year: 250 mg {vijoice.iloc[2:14]['dose250_pct'].mean():.0f}%")

# %%
# ---- PLOT 6.10: share of Vijoice fills by tablet strength --------------------------------------------------------------------
plot_legend = ("each month's Vijoice prescriptions (fills), April 2022 to January 2026, split by tablet strength: 50 "
               "mg (light, the children's starting dose), 125 mg (children stepped up, or adults stepped down) and "
               "250 mg (dark, adults on the full dose). The 250 mg slice has stayed between about 5% and 15% since "
               "launch; the shift over time is from 50 mg to 125 mg.")   # the legend, printed under the chart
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
plot_source = ('Broker note, 12 Mar 2026, p. 7 (IQVIA Vijoice prescriptions by strength)')   # where the data come from, printed under the chart
show_plot("6.10", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **How to read Plot 6.10.** Each bar is one month of Vijoice prescriptions, split by tablet strength (darker = higher dose).
# The share of the 250 mg adult dose is the darkest part of each bar.

# %% [markdown]
# **What share of adults take the full dose?** IQVIA does not split prescriptions by age, so a guess is needed.
# **Toy example:** of 100 fills, 33 are for adults and 12 are 250 mg. Only adults take 250 mg, so 12 / 33 = 36% of adults
# are on the full dose and 64% on a lower one. If adults were half the fills, it would be 12 / 50 = 24%. EPIK-P1 had 18
# adults among 57 patients, and the median patient at US vascular-anomaly centres is 10 to 11 years old (KOL, broker note,
# 22 Mar 2026), so a third is the base guess (`ADULT_SHARE`).

# %%
full_dose_share = {s: min(1.0, share_250 / s) for s in ADULT_SHARE_TESTS}     # adult share of fills -> adults on 250 mg
for s, value in full_dose_share.items():                                      # print each guess
    print(f"Adults {s:.0%} of fills -> {value:.0%} of adults on 250 mg")       # show the result as a sentence
adults_full = full_dose_share[ADULT_SHARE]                                    # the base case
assert abs(share_250 - SHARE_250_OF_FILLS) < 0.0005                           # Section 5d typed this share in
trial_full = 1 - 4 / 18                                                       # EPIK-P1: 14 of 18 adults never had a dose reduction

# %%
# ---- PLOT 6.11: share of adults on the full 250 mg dose, by the assumed adult share of fills ----------------------------------
plot_legend = ("the share of adults on the full 250 mg dose (vertical axis) for each assumed share of Vijoice fills "
               "written for adults (horizontal axis): the 250 mg share of fills divided by the adult share. The "
               "three guesses tried (25%, a third, 50%) are marked. The dashed line is EPIK-P1, where 14 of 18 "
               "adults never had a dose cut.")   # the legend, printed under the chart
# Chart type: a sensitivity curve over the unknown input. Alternatives: a small table of the three guesses.
adult_axis = np.linspace(0.15, 0.6, 100)                                      # possible adult shares
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(adult_axis * 100, np.minimum(1, share_250 / adult_axis) * 100, color=COLOR_ALPELISIB, label="Real world (IQVIA, last 12 months)")   # draw a line or dots
for s, value in full_dose_share.items():                                      # the three guesses
    ax.plot(s * 100, value * 100, MARKER, color=COLOR_ALPELISIB, markersize=MARKER_SIZE + 1)   # draw a line or dots
    ax.text(s * 100 + 1, value * 100 + 2, f"{value:.0%}", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.axhline(trial_full * 100, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the trial
ax.text(16, trial_full * 100 + 2, f"EPIK-P1: {trial_full:.0%} of adults never reduced", color=INK_SOFT, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xlim(15, 60)                                                           # plausible range
ax.set_ylim(0, 100)                                                           # shares
ax.set_xlabel("Assumed share of Vijoice fills that are for adults (%)")       # x-axis title
ax.set_ylabel("Adults on the full 250 mg dose (%)")                           # y-axis title
ax.set_title("In practice most adults take a reduced alpelisib dose")         # chart title
ax.legend(loc="upper right")                                                  # the line
plot_source = ('Broker note, 12 Mar 2026, p. 7 (IQVIA Vijoice prescriptions by strength); FDA review of Vijoice (NDA '
               '215039), p. 52 (dose changes in EPIK-P1)')   # where the data come from, printed under the chart
show_plot("6.11", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### 6d. In practice: what response does alpelisib give at those doses?
#
# Adult response at each dose: 250 mg from EPIK-P1 (5 of 9 unconfirmed at week 24; 3 of 11 confirmed), 125 mg from
# EPIK-P2. Version 20 takes the EPIK-P2 numbers from the results Novartis posted on ClinicalTrials.gov (table below)
# instead of a broker note. They settle a discrepancy in that note (its page 15 exhibit gave 17% for adults and 23% for
# children at week 48; its page 16 text gave 23% for adults): 23% is the children's rate. They also correct the adults'
# denominator, which earlier versions took as 56: it is 54. So adults on 125 mg: **6 of 54 at week 16; 9 of 54 confirmed by
# week 48**. The change is under one responder.
#
# | EPIK-P2 group (posted results) | Dose | Week 16 response | Week 24 response | Confirmed by week 48 (primary end point) |
# |---|---|---|---|---|
# | Adults, alpelisib | 125 mg | 11.1% of 54 (6) | 16.7% of 54 (9) | 16.7% of 54 (9); 97.5% CI 7.0 to 31.1% |
# | Adults, placebo | (125 mg) | 0% of 27 | switched to alpelisib | |
# | Children 6 to 17, alpelisib | 50 mg | 8.9% of 56 (5) | 19.6% of 56 (11) | 23.2% of 56 (13); 97.5% CI 11.9 to 38.3% |
# | Children 6 to 17, placebo | (50 mg) | 0% of 28 | switched to alpelisib | |
#
# Response in EPIK-P2 is the same yes/no rule as in ReInspire: a fall of 20% or more in the summed volume of up to three
# target lesions on MRI, read centrally, with no target lesion growing 20% and no new lesions. No placebo patient met it
# at week 16, which also bounds how much MRI noise alone could produce (appendix A6f).
#
# **Toy example: blending two rates.** If a third of adults take 250 mg (56% respond) and two thirds take 125 mg (17%),
# the blend is 1/3 x 56% + 2/3 x 17% = 30%. To carry the uncertainty, each rate is drawn from its beta curve and blended
# draw by draw. The blend uses the unconfirmed week-24 count for 250 mg and the week-48 count for 125 mg: both generous
# to alpelisib against zovegalisib's week-12 count.
#
# **Source.** EPIK-P2 results posted on ClinicalTrials.gov ([NCT04589650](https://clinicaltrials.gov/study/NCT04589650),
# results section: primary outcome and the week-16 and week-24 secondary outcomes), read through the trial-registry
# connector; no screenshot, as the results tab is not a page that can be captured here. The broker note of 12 March
# 2026, page 15 (bundle p. 85), is kept below as the earlier source and cross-check.

# %% [markdown]
# **How the numbers here are made.** Each published count (for example 6 of 54 adults at week 16) gives a beta curve of
# plausible true rates: start from "every rate equally likely" and update it with the count. 20,000 plausible rates are
# drawn from each curve. The real-world mix of doses is worked out once per draw (share of adults on 250 mg x the 250 mg
# rate + the rest x the 125 mg rate), so its 80% range is the middle 80% of those 20,000 mixes. Zovegalisib's rates are
# read from the plausible curves of Section 3, and "beats it in X% of draws" is the share of draws in which its rate is the
# higher one.

# %%
show_source("broker_note_2026-03-12_p15_epik_p2.jpg", "Broker note, 12 Mar 2026, p. 15: alpelisib benchmarks")   # screenshot of the source

# %%
print(f"Toy: blended response {(1 / 3) * 0.56 + (2 / 3) * 0.17:.0%}")          # show the toy's result
EPIK_P2_ADULTS = 54                                                           # adults randomised to alpelisib 125 mg (posted results)
rate_125_w16 = rng.beta(1 + 6, 1 + EPIK_P2_ADULTS - 6, N_DRAWS)               # 125 mg, week 16: 6 of 54 responded
rate_125_w48 = rng.beta(1 + 9, 1 + EPIK_P2_ADULTS - 9, N_DRAWS)               # 125 mg: 9 of 54 confirmed by week 48
rate_250_confirmed = plausible_rates(3, 11)                                   # 250 mg, confirmed
blend = adults_full * adult_rate + (1 - adults_full) * rate_125_w48           # adults on the real-world dose mix
response_rows = [("Alpelisib 125 mg, week 16 (EPIK-P2)", rate_125_w16, COLOR_ALPELISIB),
                 ("Alpelisib 125 mg, week 48 (EPIK-P2)", rate_125_w48, COLOR_ALPELISIB),
                 ("Alpelisib 250 mg, week 24, confirmed", rate_250_confirmed, COLOR_ALPELISIB),
                 ("Alpelisib 250 mg, week 24, unconfirmed", adult_rate, COLOR_ALPELISIB),
                 ("Alpelisib, real-world dose mix", blend, COLOR_VIJOICE_DOSE[250]),
                 ("Zovegalisib QD, adults' lesions (rebuilt)", p_qd_at_alp_adults, COLOR_ZOVEGA),
                 ("Zovegalisib QD, lesions x 2.5 (adults' median)", p_qd_adult_median, COLOR_ZOVEGA),
                 ("Zovegalisib QD, own lesions (forecast)", p_qd_fed, COLOR_ZOVEGA)]   # (row name, draws, colour)
qd_beats_blend = np.mean(p_qd_at_alp_adults > blend)                          # chance once daily (adults' lesions) beats the blend
print(f"Adults on alpelisib's real-world dose mix: {blend.mean():.0%} ({np.percentile(blend, 10):.0%} to {np.percentile(blend, 90):.0%})")   # show the result as a sentence
print(f"Chance zovegalisib QD at alpelisib adults' lesions beats it: {qd_beats_blend:.0%}; "
      f"beats alpelisib's full adult dose (unconfirmed): {np.mean(p_qd_at_alp_adults > adult_rate):.0%}")   # show the result as a sentence
print(f"With every lesion scaled to the adults' median: beats the real-world mix {np.mean(p_qd_adult_median > blend):.0%}, "
      f"the full adult dose {np.mean(p_qd_adult_median > adult_rate):.0%}")    # show the result as a sentence

# %%
# ---- PLOT 6.12: adult response rates by drug, dose and scan --------------------------------------------------------------------
plot_legend = ("one bar per drug, dose and scan: adults' response rates as reported (alpelisib 250 mg and 125 mg, at "
               "week 16, 24 or 48), alpelisib at the doses adults actually take (dark gold, the real-world mix), and "
               "zovegalisib 400 mg once daily (plum: forecast at alpelisib adults' lesion sizes and at its own). The "
               "bar is the average and the line the 80% range (alpelisib: plausible true rates from each count; "
               "zovegalisib: plausible curves).")   # the legend, printed under the chart
# Chart type: horizontal bars with ranges. Alternatives: dots with ranges.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 1.25))                # one chart, a little taller for eight rows
for position, (name, draws_, color) in enumerate(response_rows):              # one bar per row
    y = len(response_rows) - 1 - position                                     # first row at the top
    ax.barh(y, draws_.mean() * 100, height=BAR_SIZE, color=color)             # the bar
    ax.plot([np.percentile(draws_, 10) * 100, np.percentile(draws_, 90) * 100], [y, y], color=INK, linewidth=THIN_LINE, marker="")   # 80% range
    ax.text(np.percentile(draws_, 90) * 100 + 1.5, y, f"{draws_.mean():.0%}", va="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_yticks(np.arange(len(response_rows))[::-1])                            # one row each
ax.set_yticklabels([name for name, _, _ in response_rows], fontsize=NOTE_SIZE)   # row names
ax.set_xlim(0, 100)                                                           # rates
ax.set_xlabel("Response rate in adults (%); bar = average, line = 80% range")  # x-axis title
ax.set_title(f"Adults: alpelisib as dosed {blend.mean():.0%}; zovegalisib QD {p_qd_adult_median.mean():.0%}-{p_qd_fed.mean():.0%}")   # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('Alpelisib: Canaud et al., Genet Med 2023 (EPIK-P1) and FDA review of Vijoice (NDA 215039), Table 7 '
               '(250 mg), EPIK-P2 results on ClinicalTrials.gov (NCT04589650) (125 mg), Broker note, 12 Mar 2026, p. '
               "7 (IQVIA Vijoice prescriptions by strength) (dose mix). Zovegalisib: this report's response curve "
               '(Section 3b), fitted to the 100 mg and 400 mg arms of Sisk et al., ISSVA 2026, late-breaking '
               'presentation, slide 7 (per-patient table)')   # where the data come from, printed under the chart
show_plot("6.12", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Reading it.** At its full dose alpelisib's adult rate (56% unconfirmed, 27% confirmed) is above this report's
# conservative forecast for zovegalisib once daily at adults' lesion sizes: 45% with the rebuilt sizes (ahead of the 56% in
# only 29% of plausible curves), 35% with every lesion scaled to the adults' median (18%). But most adults do not take the
# full dose: on the real-world dose mix, about three in ten respond, and zovegalisib once daily is ahead in 86% of plausible
# curves with the rebuilt sizes and 56% with the median-scaled ones, a lean rather than a clear lead.

# %% [markdown]
# ### 6e. In practice: how long do patients stay on alpelisib?
#
# **Why this part.** A response only helps a patient who stays on the drug. If patients stop alpelisib after a few
# months, its trial response rate overstates what most patients get.
#
# Three sources disagree:
#
# * **The trial.** In EPIK-P1, 5 of 57 patients stopped over a mean of 22 months on drug (FDA review).
# * **Novartis**, as quoted in a broker's initiation report (3 Sep 2025): a median of 42 months on Vijoice.
# * **Prescriptions.** Vijoice fills went flat from late 2024 while new patients kept arriving (broker note, 12 Mar 2026).
#   Relay says patients "cycle on and off" because of side effects; the KOL says patients stop because alpelisib is not
#   tolerable, not because it fails (broker note, 25 May 2026).
#
# **Sources.** EPIK-P1 disposition (52 of 57 still treated, 5 stopped) and time on drug (mean 22.0 months) are on printed
# pages 78 and 123 of the [FDA review](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000MultidisciplineR.pdf) (screenshots below). Novartis's 42 months is on page 45 of the
# initiation (screenshot in 6a).

# %%
show_source("fda_review_p78_table11_disposition.jpg", "FDA review of Vijoice, printed p. 78, Table 11: 52 of 57 still on treatment at data cut-off, 5 stopped")   # screenshot of the source

# %%
show_source("fda_review_p123_table27_exposure.jpg", "FDA review of Vijoice, printed p. 123, Table 27: time on drug, mean 22.0 months (median 18.1) in all 57")   # screenshot of the source

# %% [markdown]
# The prescription counts are on page 6 of the 12 March 2026 note (bundle p. 76):

# %%
show_source("broker_note_2026-03-12_p6_iqvia_trx_nbrx.jpg", "Broker note, 12 Mar 2026, p. 6: TRx and NBRx")   # screenshot of the source

# %% [markdown]
# Relay on patients cycling on and off alpelisib (healthcare investor conference, November 2026; transcript
# bundle p. 12) and on about 5,000 patients treated (Jefferies Healthcare Conference, 3 June 2026; p. 54):

# %%
show_source("transcript_conference_2026-11_p12_cycle_on_off.jpg", "Investor conference, Nov 2026 transcript excerpt")   # screenshot of the source

# %%
show_source("transcript_jefferies_2026-06_p54_5000_treated.jpg", "Jefferies, June 2026 transcript excerpt")   # screenshot of the source

# %% [markdown]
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
print(f"Toy: on drug / starts per month = {toy_fixed[-1] / 10:.1f} months (fixed stays), {np.mean(toy_random[12:]) / 10:.1f} (random stays)")   # show the toy's result

# %%
# ---- PLOT 6.13 (toy): patients on drug when 10 start each month -------------------------------------------------------------
plot_legend = ("patients on drug each month when 10 start every month. If every patient stays exactly 4 "
               "months (one line) the count levels off at 10 x 4 = 40; if stays vary around 4 months (the other "
               "line) it wobbles around the same level (the horizontal line). So patients on drug = starts per month "
               "x average stay.")   # the legend, printed under the chart
# Chart type: lines over time. Alternatives: a bar per month.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(np.arange(1, TOY_MONTHS + 1), toy_fixed, color=PLUM, label="Every patient stays exactly 4 months")   # draw a line or dots
ax.plot(np.arange(1, TOY_MONTHS + 1), toy_random, color=GOLD, label="Stays vary, 4 months on average")   # draw a line or dots
ax.axhline(40, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)  # the steady level
ax.text(5, 41.5, "10 starts a month x 4 months = 40", color=INK_SOFT, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_ylim(0, 60)                                                            # room above the line
ax.set_xlabel("Month")                                                        # x-axis title
ax.set_ylabel("Patients on drug")                                             # y-axis title
ax.set_title("Toy example: on drug = starts per month x average stay (toy)")  # chart title
ax.legend(loc="lower right")                                                  # which line is which
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("6.13", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **Applying it to Vijoice.** One fill is a 28-day pack, so fills per month is close to patients on drug that month.
# Check: 2025 fills x list price should land near a broker's estimate of about $259 million of Vijoice sales in 2025.
# New starts come from IQVIA's new-to-brand count, which also counts a patient restarting after a break, so the stay
# below is per **treatment episode**: exactly the "cycling" Relay describes.

# %%
BROKER_SALES_2025 = 259.0                                                      # a broker's 2025 Vijoice (vascular) sales estimate ($ million)
fills_2025 = vijoice.loc[vijoice["month"].dt.year == 2025, "fills"].sum()     # all 2025 fills
print(f"Check: {fills_2025:,} fills in 2025 x ${VIJOICE_PRICE:,.0f} = ${fills_2025 * VIJOICE_PRICE / 1e6:.0f} million "   # show the check
      f"(broker estimate: ${BROKER_SALES_2025:.0f} million after discounts), so one fill is about one month of drug")
on_drug = recent["fills"].mean()                                              # patients on drug per month, last 12 months
starts = recent["new_to_brand"].mean()                                        # new starts per month
rise = (recent["fills"].mean() - previous_year["fills"].mean()) / RECENT_MONTHS   # monthly rise in patients on drug
average_stay = on_drug / (starts - rise)                                      # the bathtub rule (months per episode)
print(f"Last {RECENT_MONTHS} months: {on_drug:.0f} on drug, {starts:.0f} new starts and a rise of {rise:.0f} a month "   # show the result as a sentence
      f"-> average stay {average_stay:.1f} months per episode")
RELAY_TREATED = 5000                                                          # Relay: ~5,000 patients treated since approval (Jefferies, Jun 2026)
print(f"Second check, not using new starts: {on_drug:.0f} on drug against ~{RELAY_TREATED:,} ever treated = "   # show the check
      f"{on_drug / RELAY_TREATED:.0%} of those who started are on it now")

# ---- The three sources as a median time on drug, assuming a steady stopping rate ---------------------------------------------------
# If a share S is still on drug after T months, the monthly stopping rate is -ln(S) / T and the median is ln(2) / rate;
# an average stay A gives a median of A x ln(2).
median_months = {"EPIK-P1 trial": np.log(2) / (-np.log(52 / 57) / 22.0),     # 52 of 57 still on after a mean 22 months
                 "Novartis (quoted Sep 2025)": 42.0,                          # as quoted
                 "IQVIA prescriptions, last 12 months": average_stay * np.log(2)}   # this section
for name, months in median_months.items():                                    # print them
    print(f"{name}: median about {months:.0f} months")                         # show the result as a sentence

# %%
# ---- PLOT 6.14: Vijoice fills per month, new-to-brand and refills -----------------------------------------------------------------
plot_legend = ("monthly Vijoice fills (IQVIA, April 2022 to January 2026), split into patients new to the brand "
               "(dark) and refills (light). Fills level off at about 700 a month from late 2024, while about 190 new "
               "patients still arrive each month: patients stop about as fast as they start.")   # the legend, printed under the chart
# Chart type: stacked monthly bars. Alternatives: two lines.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.bar(vijoice["month"], vijoice["new_to_brand"], width=25, color=COLOR_NEW_START, label="New to brand (NBRx)")   # new starts
ax.bar(vijoice["month"], vijoice["fills"] - vijoice["new_to_brand"], width=25, bottom=vijoice["new_to_brand"],
       color=COLOR_REFILL, label="Refills")                                   # refills on top
ax.set_ylabel("Vijoice fills per month (IQVIA TRx)")                          # y-axis title
ax.set_title("Vijoice fills flattened while new patients kept arriving")     # chart title
ax.legend(loc="upper left")                                                   # which colour is which
ax.grid(axis="x", visible=False)                                              # no vertical gridlines behind bars
plot_source = ('Broker note, 12 Mar 2026, p. 6 (IQVIA Vijoice fills and new patients)')   # where the data come from, printed under the chart
show_plot("6.14", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT 6.15: median months on alpelisib, three sources --------------------------------------------------------------------------
plot_legend = ("one bar per source: the median months on alpelisib that each one implies (horizontal axis, log "
               "scale). EPIK-P1 (FDA review) and Novartis's 42 months describe trial and early-access patients, who "
               "stay for years; the IQVIA prescription counts point to an average stay of a few months in practice.")   # the legend, printed under the chart
# Chart type: horizontal bars on a log axis (values span two orders of magnitude). Alternatives: a table.
names = list(median_months)                                                   # the three sources
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT * 0.8))                 # one chart, a little shorter
ax.barh(np.arange(3)[::-1], [median_months[n] for n in names], height=BAR_SIZE,
        color=[COLOR_REFILL, COLOR_VIJOICE_DOSE[125], COLOR_VIJOICE_DOSE[250]])   # light (trial) to dark (real world)
for y, n in zip(np.arange(3)[::-1], names):                                   # label each bar
    ax.text(median_months[n] * 1.08, y, f"{median_months[n]:.0f} months", va="center", color=INK, fontsize=NOTE_SIZE)   # a label written on the chart
ax.set_xscale("log")                                                          # log axis
ax.set_xlim(1, 600)                                                           # 1 month to 50 years
ax.set_yticks(np.arange(3)[::-1])                                             # one row per source
ax.set_yticklabels(names)                                                     # source names
ax.set_xlabel("Median months on alpelisib (log scale)")                       # x-axis title
ax.set_title("Time on alpelisib: years in the trial, months in practice")     # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
plot_source = ('FDA review of Vijoice (NDA 215039), Tables 11 and 27 (EPIK-P1); Broker initiation report, 3 Sep '
               '2025, p. 45 (Novartis: median 42 months on drug); Broker note, 12 Mar 2026, p. 6 (IQVIA Vijoice '
               'fills and new patients) (real-world estimate, Section 6e)')   # where the data come from, printed under the chart
show_plot("6.15", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **How much to trust "about four months".** It rests on two IQVIA counts read off a chart. It could be too short if
# IQVIA counts some strength switches as new patients. It is probably about right because the revenue check matches, and
# Relay's about 5,000 treated against about 700 on drug says the same without using the new-patient count. Even if half the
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
# Zovegalisib's real-world persistence is unknown, so Plot 6.16 draws both drugs over the **same** range of average stays.
# The gap between the curves at any one stay is the drug; the gap between alpelisib today and zovegalisib with trial-like
# stopping is the bull case.

# %% [markdown]
# **How the numbers here are made.** For each average stay on drug, the share still on drug at week 24 is a fixed number
# (exp(-5.5 / stay)). The response rate is not: it is the 20,000 plausible rates of 6d (alpelisib as dosed) and of Section
# 6b (zovegalisib once daily at the adults' lesion sizes). Each plausible rate is multiplied by the share still on drug,
# so the line is the average and the band the middle 80% of those products.

# %%
WEEK_24 = 24 * 7 / 30.44                                                      # week 24 in months (about 5.5)
print(f"Toy: alpelisib {0.30 * np.exp(-WEEK_24 / 4):.0%} of starters responding on drug at week 24; "   # show the toy's result
      f"zovegalisib {0.64 * (1 - STOP_TREATMENT) ** 2:.0%}")
stay_axis = np.geomspace(1, 120, 200)                                         # average months on drug, 1 to 120
still_on = np.exp(-WEEK_24 / stay_axis)                                       # share still on drug at week 24
alpelisib_curve = np.outer(blend, still_on)                                   # alpelisib as dosed, every stay (draws x stays)
zovega_curve = np.outer(p_qd_at_alp_adults, still_on)                         # zovegalisib QD at the same adults' lesions
alpelisib_today = blend * np.exp(-WEEK_24 / average_stay)                     # alpelisib with today's stay
zovega_trial_like = p_qd_at_alp_adults * (1 - STOP_TREATMENT) ** 2            # zovegalisib with trial-like stopping (two 12-week periods)
zovega_same_stay = p_qd_at_alp_adults * np.exp(-WEEK_24 / average_stay)       # zovegalisib if patients stopped as fast as on alpelisib
print(f"Per 100 adults starting: alpelisib as used today {alpelisib_today.mean() * 100:.0f}; zovegalisib QD with trial-like stopping "   # show the result as a sentence
      f"{zovega_trial_like.mean() * 100:.0f}; zovegalisib at the same {average_stay:.0f}-month stay {zovega_same_stay.mean() * 100:.0f}")

# %%
# ---- PLOT 6.16: responding and still on drug at week 24, per 100 adults starting ------------------------------------------------
plot_legend = ("for each average stay on drug (horizontal axis, log scale), the number of adults per 100 who start "
               "who are responding and still on drug at week 24. The lines are the averages and the bands the 80% "
               "range of the plausible response rates: gold for alpelisib at its real-world doses, plum for "
               "zovegalisib once daily at the adults' lesion sizes. The gold dot is alpelisib today; the plum dot is "
               "zovegalisib with trial-like stopping.")   # the legend, printed under the chart
# Chart type: lines with bands over an assumption. Alternatives: a table at a few stays.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for curve, color, label in [(alpelisib_curve, COLOR_ALPELISIB, "Alpelisib, adults, as dosed in practice"),
                            (zovega_curve, COLOR_ZOVEGA, "Zovegalisib 400 mg QD, same adults' lesions")]:   # one line per drug
    ax.fill_between(stay_axis, np.percentile(curve, 10, axis=0) * 100, np.percentile(curve, 90, axis=0) * 100,
                    color=color, alpha=BAND_ALPHA, linewidth=0)               # 80% band
    ax.plot(stay_axis, curve.mean(axis=0) * 100, color=color, label=label)    # average
trial_like_stay = -WEEK_24 / np.log((1 - STOP_TREATMENT) ** 2)                # the average stay that matches trial-like stopping
for x, y, color, text, ha, dy in [(average_stay, alpelisib_today.mean() * 100, COLOR_ALPELISIB, "Alpelisib today\n(prescriptions)", "left", -6),
                                  (trial_like_stay, zovega_trial_like.mean() * 100, COLOR_ZOVEGA, "Zovegalisib,\ntrial-like stopping", "right", 5)]:   # the two marked points: alpelisib today and zovegalisib once daily
    ax.plot(x, y, MARKER, color=color, markeredgecolor=INK, markersize=MARKER_SIZE + 3, zorder=4)   # the dot
    ax.text(x * (1.12 if ha == "left" else 0.9), y + dy, text, color=INK, fontsize=NOTE_SIZE, ha=ha)   # a label written on the chart
ax.set_xscale("log")                                                          # log axis for months
ax.set_xlim(1, 120)                                                           # 1 month to 10 years
ax.set_ylim(0, 100)                                                           # per 100 starters
ax.set_xlabel("Average months on drug per episode (log scale)")               # x-axis title
ax.set_ylabel("Responding and on drug at week 24 (per 100)")                  # y-axis title
ax.set_title("Counting everyone who starts, persistence matters as much as potency")   # chart title
ax.legend(loc="upper left")                                                   # which line is which
plot_source = ('Response rates of Section 6d (Canaud et al., Genet Med 2023 (EPIK-P1), EPIK-P2 results on '
               'ClinicalTrials.gov (NCT04589650), Broker note, 12 Mar 2026, p. 7 (IQVIA Vijoice prescriptions by '
               "strength); this report's response curve (Section 3b), fitted to the 100 mg and 400 mg arms of Sisk "
               'et al., ISSVA 2026, late-breaking presentation, slide 7 (per-patient table)); time on drug of '
               'Section 6e')   # where the data come from, printed under the chart
show_plot("6.16", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### 6g. The comparison in one chart
#
# Plot 6.17 collects the four steps of this section. Each row compares the two drugs in one way; each row is closer than
# the one above it to what a patient actually gets.

# %%
# ---- PLOT 6.17: the comparison with alpelisib in one chart ------------------------------------------------------------------
plot_legend = ('the four comparisons of this section, from the headline numbers (top) to everyone who starts '
               '(bottom). Gold dot = alpelisib, plum dot = zovegalisib; the grey line between them is the gap. Rows '
               '1 and 2 are response rates; row 3 is the adult response rate at the doses actually taken; row 4 '
               'counts, per 100 adults who start, those responding and still on drug at week 24.')   # the legend, printed under the chart
# Chart type: a dumbbell chart (two dots per row joined by a line). Alternatives: grouped bars (harder to read the gap).
comparison_rows = [                                                           # (row name, alpelisib %, zovegalisib %)
    ("As reported: Vijoice label (confirmed, week 24)\nagainst Part 1 (week 12)", 10 / 37 * 100, 12 / 20 * 100),
    ("On paper, counted alike, same ages\n(alpelisib at its full adult dose)", standardised_rate.mean() * 100, 12 / 20 * 100),
    ("Adults, at the doses actually taken\n(zovegalisib: once daily, forecast)", blend.mean() * 100, p_qd_at_alp_adults.mean() * 100),
    ("Per 100 adults who start: responding\nand still on drug at week 24", alpelisib_today.mean() * 100, zovega_trial_like.mean() * 100),
]
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for y, (name, alp, zov) in zip(range(len(comparison_rows))[::-1], comparison_rows):   # first row at the top
    ax.plot([alp, zov], [y, y], color=GREY_TONES[2], linewidth=LINE_WIDTH * 3, solid_capstyle="round", zorder=1)   # the gap
    ax.plot(alp, y, MARKER, color=COLOR_ALPELISIB, markersize=MARKER_SIZE + 3, markeredgecolor="white",   # draw a line or dots
            markeredgewidth=MARKER_EDGE_WIDTH, zorder=2, label="Alpelisib (Vijoice)" if y == len(comparison_rows) - 1 else None)
    ax.plot(zov, y, MARKER, color=COLOR_ZOVEGA, markersize=MARKER_SIZE + 3, markeredgecolor="white",   # draw a line or dots
            markeredgewidth=MARKER_EDGE_WIDTH, zorder=2, label="Zovegalisib" if y == len(comparison_rows) - 1 else None)
    ax.text(alp - 2, y + 0.18, f"{alp:.0f}", ha="right", va="bottom", fontsize=NOTE_SIZE, color=COLOR_ALPELISIB)   # alpelisib's value
    ax.text(zov + 2, y + 0.18, f"{zov:.0f}", ha="left", va="bottom", fontsize=NOTE_SIZE, color=COLOR_ZOVEGA)       # zovegalisib's value
    ax.text(101, y, f"gap {zov - alp:+.0f}", ha="left", va="center", fontsize=NOTE_SIZE, color=INK_SOFT)       # the gap
ax.set_yticks(range(len(comparison_rows)))                                    # one row per comparison
ax.set_yticklabels([row[0] for row in comparison_rows][::-1])                 # their names
ax.set_xlim(0, 100)                                                           # rates and counts per 100
ax.set_ylim(-0.6, len(comparison_rows) - 0.3)                                 # room around the rows
ax.set_xlabel("Response rate (%), or patients per 100 who start")             # x-axis title
ax.set_title("Close on paper; far apart in practice")                         # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines through the rows
ax.legend(loc="lower right", fontsize=NOTE_SIZE)                              # which dot is which
plot_source = ('Sections 6a to 6f of this report (sources listed there)')   # where the data come from, printed under the chart
show_plot("6.17", plot_legend, plot_source)                                                             # draw the chart (and save a copy)

# %% [markdown]
# **How to read Plot 6.17.** Each row is one way of comparing the two drugs. The gold dot is alpelisib, the plum dot is
# zovegalisib, the grey bar between them is the gap, and the number at the right is the gap in points.
#
# **What it shows, and why the section makes four comparisons.** The headline gap (27% against 60%) is mostly an artefact:
# the label counts only confirmed responses, treats patients without a scan as failures, and includes young children on a
# fifth of the adult dose. Counted alike and at the same ages, the gap shrinks to under ten points, and on paper the two
# drugs cannot be told apart against alpelisib's full adult dose. Lesion size does not change this picture for the
# headline (6b). But few
# adults take that full dose, and patients stay on alpelisib for only about four months at a time. At the doses actually
# taken the gap reopens to about 14 points even with this report's conservative once-daily forecast (31% against 45%), and
# counting everyone who starts, about 7 of 100 adults are responding on alpelisib at week 24, against about 42 on
# zovegalisib once daily if patients stay on it as they did in its trial. Rows 3 and 4 use the once-daily forecast of
# Section 3 read at alpelisib adults' lesion sizes rebuilt from their smallest, median and largest lesion (45%); with the
# all-arm curve of version 24 they would read 57% and 53. If instead every lesion were scaled to the adults' median size,
# the once-daily forecast would be 35% (6b), and the gap at the doses actually taken would shrink to about 4 points.
#
# **What Section 6 showed.** Zovegalisib's advantage is not that it is a much stronger drug than alpelisib at alpelisib's
# best: against alpelisib's full adult dose, this report's once-daily forecast is, if anything, lower. The advantage is
# that patients can take zovegalisib at a dose that works, and stay on it. That is a claim about tolerability, and the
# once-daily data at ASH and the expansion cohort will test it. If once-daily patients stopped as fast as patients do on
# alpelisib, the advantage per 100 starters would shrink from 42 against 7 to 11 against 7.


# %% [markdown]
# ## 7. Relay's statements and investors' questions
#
# **The question.** Does the model agree with what Relay's management has said? What do investors ask, and what does the
# model answer? What does the regulator need to see?
#
# **Why it matters.** A model that disagreed with the company's own measurements would need a good reason. Agreement does
# not prove the model right, but it shows that its inputs and its arithmetic are consistent with data that only the company
# can see. The investor questions turn the model into answers that can be checked on 14 December.
#
# **What we do.** We check every PK and inhibition statement against the model (7a), answer eleven investor questions with
# the model's numbers (7b), and work out how many responders each cohort size needs to clear the regulatory bar (7c).
#
# **Sources.** 14 transcripts of Relay's management at investor conferences (November 2025 to November 2026, including the
# ISSVA call of May 2026), broker notes on Relay (October 2025 to November 2026) and a broker's initiation report
# (3 September 2025). Management statements are claims, so each is checked against the model.
#
# ### 7a. Does the model agree with what Relay says?
#
# **Excerpts behind the key rows** (transcript bundle pages; the PK statements are in 2b and 2e):
#
# Inhibition by dose (ISSVA call, May 2026, p. 66):

# %%
show_source("transcript_issva_2026-05_p66_inhibition_by_dose.jpg", "ISSVA call transcript excerpt, p. 66")   # screenshot of the source

# %% [markdown]
# Once daily "right on top of the 80% inhibition line" (ISSVA call, p. 72):

# %%
show_source("transcript_issva_2026-05_p72_qd_on_80pct_line.jpg", "ISSVA call transcript excerpt, p. 72")   # screenshot of the source

# %% [markdown]
# The once-daily cohort at ASH (Broker note, 27 October 2026, bundle p. 7):

# %%
show_source("broker_note_2026-10-27_p7_qd_cohort.jpg", "Broker note, 27 Oct 2026: once-daily cohort")   # screenshot of the source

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
    ["What drives efficacy", "Efficacy is driven by AUC (total daily exposure)", "Relay management (as relayed to us; not in the transcripts in hand)",
     f"Response is modelled on the daily average = AUC / 24; refitted on AUC it is identical ({p_qd_fed_auc.mean():.0%} once daily fed)", "Agrees (2g, 3e-3g)"],
    ["Food effect", "600 mg fasted translates to 400 mg fed", "Barclays, Mar 2026", f"FOOD_EFFECT = {FOOD_EFFECT} (600 / 400)", "Agrees"],
    ["Once daily and IC80", "400 mg QD lies right on top of the 80% inhibition line", "ISSVA call",
     f"Average {qd_fed.mean() / IC80:.2f} x IC80; {qd_hours:.0f} h a day above it", "Agrees (just above)"],
    ["Inhibition by dose", "About 60% / over 80% / about 90% at 100 / 300 / 400 mg BID", "ISSVA call",
     f"{share_of_max['100 mg BID']:.0f}% / {share_of_max['300 mg BID']:.0f}% / {share_of_max['400 mg BID (full dose)']:.0f}% of the maximum", "Agrees, except model higher at 100 mg"],
    ["100 mg BID and IC80", "Above IC50 but below IC80", "broker note, 19 May 2026", f"Average {bid_day[100].mean() / IC80:.2f} x IC80",
     "Agrees (the 'above IC80' remark of 27 Apr / 27 Oct is about the breast-cancer triplet)"],
    ["400 mg BID intensity", "Dose interruptions cut intensity; some missed a first-scan response", "ISSVA call", f"{DOSE_TAKEN[400]:.0%} of the dose taken", "Agrees"],
    ["100 mg BID response", "43% (3 of 7), counting a responder after the data cut", "ISSVA call", "Week-12 input 2 of 7; later conversions in Section 4b", "Agrees (different time points)"],
    ["Lesion size", "No significant difference between large and small lesions", "ISSVA call",
     f"Odds x {size_per_doubling:.2f} per doubling, not significant; forecast moves {size_shift:+.1f} points without it", "Agrees"],
    ["Pre-diabetes", "8 of 32 pre-diabetic, 6 of them at 300 mg BID", "broker note, 19 May 2026; ISSVA call", f"{PREDIABETIC}",
     "Agrees ('5 of 11' in the Jefferies Nov 2026 Q&A is a slip)"],
    ["Once-daily patients at ASH", "Majority of expansion on 400 mg QD, mostly one scan, about 10 evaluable", "investor conf., Nov 2026; broker note, 27 Oct 2026",
     f"10 evaluable: {qd_of_10.mean():.1f} responders", "Agrees"],
    ["Part 1 bar", "Can the rate stay 'in and around 60%' from 20 to 32? That would be 'very reassuring'; a broker's floor 55% of 32 confirmed",
     "Jefferies, Nov 2026 (p. 5); broker note, 27 Oct 2026",
     f"{first_scan_count.mean():.1f} of 32 at the first scan ({first_scan_count.mean() / 32:.0%}); {confirmed_count.mean():.1f} confirmed; "
     f"chance of 18 or more confirmed {np.mean(confirmed_count >= 18):.0%}", "Agrees (4a, 4b)"],
    ["300 mg arm's 6 of 6", "'That won't stay at 100% as you get more patients'", "investor conf., Nov 2026 (p. 12)",
     f"Left out of the response curve; the curve expects {response_chance(arm_level[300], log_volume[arm_of_patient == 300], coef).mean(axis=0).sum():.1f} of 6 at 300 mg", "Agrees (3b)"],
    ["Efficacy bar for once daily", "'Just incrementally better than alpelisib'; the bar is 'around safety and tolerability'",
     "Jefferies, Nov 2026 (p. 5); investor conf., Nov 2026 (p. 12)",
     f"Once daily {p_qd_fed.mean():.0%} (80% range {np.percentile(p_qd_fed, 10):.0%} to {np.percentile(p_qd_fed, 90):.0%}) against alpelisib's 27% to 38%",
     "Agrees (3c, 6a)"],
    ["Alpelisib benchmark", "Alpelisib responds in the 'high 20s' (20 to 30%)", "investor conf., Nov 2026; Wells Fargo, 2026", "Label count: 10 of 37 (27%)", "Agrees"],
    ["Alpelisib dose in practice", "50 and 125 mg tablets are about 90% of Vijoice fills (IQVIA)", "broker note, 12 Mar 2026",
     f"250 mg = {share_250:.0%} of fills; about {adults_full:.0%} of adults on the full dose", "Added (6c, 6d)"],
    ["Alpelisib time on drug", "Novartis: median 42 months; IQVIA: flat fills; Relay: patients cycle on and off",
     "broker initiation, Sep 2025; broker note, 12 Mar 2026; investor conf., Nov 2026", f"About {average_stay:.0f} months per episode in practice", "Added (6e, 6f)"],
], columns=["topic", "Relay or the notes say", "source", "this model", "verdict"])   # one row per statement by Relay: what it says, the model's view, the source
display(alignment)                                                            # show it

# %%
# ---- PLOT 7.1: Relay's stated inhibition against the model's ---------------------------------------------------------------------
plot_legend = ("for each regimen, the day-average pathway inhibition as a share of the maximum: the model (dot) and "
               "Relay's stated number (diamond, nudged right so that both can be seen). The dashed line is 80% of "
               "the maximum. Relay's numbers match the model except at 100 mg twice daily.")   # the legend, printed under the chart
# Chart type: a dot plot. Alternatives: grouped bars; the table above.
names = list(RELAY_INHIBITION)                                                # the four regimens
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(np.arange(4) - 0.08, [share_of_max[n] for n in names], MARKER, color=PLUM, markersize=MARKER_SIZE + 3, linestyle="none", label="Model (share of the maximum)")   # draw a line or dots
ax.plot(np.arange(4) + 0.08, [RELAY_INHIBITION[n] for n in names], "D", color=GOLD, markersize=MARKER_SIZE + 2, linestyle="none", label="Relay's statement")   # draw a line or dots
ax.axhline(80, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)  # the 80% line
ax.set_xticks(np.arange(4))                                                   # one tick per regimen
ax.set_xticklabels([n.replace(" (", "\n(") for n in names])                   # regimen names
ax.set_ylim(50, 100)                                                          # the range that matters
ax.set_xlim(-0.5, 3.5)                                                        # room for the outer labels
ax.set_ylabel("Pathway inhibition over the day (% of maximum)")               # y-axis title
ax.set_title("Relay's inhibition numbers match the model, except at 100 mg BID")   # chart title
ax.legend(loc="lower right")                                                  # which marker is which
plot_source = ("Relay's statements on inhibition by dose (ISSVA call, 19 May 2026, transcript p. 66); model: "
               "Varkaris et al., AACR 2023, slide 10 (inhibition measured with patients' plasma), levels from "
               'Section 2')   # where the data come from, printed under the chart
show_plot("7.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# At 100 mg twice daily Relay quotes about 60% and the model about 70%: Relay may quote the trough for that dose or use a
# slightly different potency. It does not matter for the forecast: 100 mg twice daily is below IC80 either way, and once
# daily with food is just above it.
#
# ### 7b. Investors' questions the model can answer

# %% [markdown]
# **How the numbers here are made.** Each answer comes from the section named in the last column. Forecasts are averages
# over the plausible curves (Section 3) or the simulated worlds (Section 4), with the middle 80% as their range.
# "Beats X in Y% of draws" means: in Y% of the plausible curves (or pairs of curves), once daily scores higher than X.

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
     f"Net benefit (a response counts 1.5 times a dose reduction): beats 300 mg BID in {qd_beats_300:.0%} of draws, 100 mg BID in {qd_beats_100:.0%}", "5b"],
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
], columns=["question", "what the model says", "section"])                     # one row per investor question
display(investor_questions)                                                   # show it

# %% [markdown]
# ### 7c. The regulatory bar
#
# Relay and analysts describe the accelerated-approval bar as EPIK-P2's: the **lower end of the confidence interval for
# the response rate must be above 15%** (TD Cowen, Mar 2026; Jefferies, Nov 2026).

# %%
show_source("transcript_tdcowen_2026-03_p102_15pct_bar.jpg", "TD Cowen, March 2026 transcript excerpt, p. 102")   # screenshot of the source

# %% [markdown]
# **Toy example: the exact confidence interval.** This is the exact 95% range explained in Section 1a, seen
# from the regulator's side: only its lower end matters. Like every exact range, it is worked out from the
# cohort's count alone: r responders out of n patients. Six of 10 respond. Which true rates are still
# believable? At a true rate of 26%, the chance of seeing 6 or more of 10 is only 2.5%, so lower rates are ruled out at
# the 95% level: 26% is the lower end. In short form, the lower end is the 2.5th percentile of a beta curve with parameters (responders,
# non-responders + 1): the Clopper-Pearson interval regulators usually see.

# %%
def lower_end(responders, n, level=CI_LEVEL):                                  # a small function, used below (what it does is in the next line)
    """Lower end of the exact (Clopper-Pearson) two-sided confidence interval for a response rate."""
    return beta_dist.ppf((1 - level) / 2, responders, n - responders + 1) if responders > 0 else 0.0   # the result


print(f"Toy: 6 of 10 -> lower end {lower_end(6, 10):.0%}; check: chance of 6+ of 10 at that rate = {binom.sf(5, 10, lower_end(6, 10)):.3f}")   # show the toy's result
print(f"ISSVA data, 12 of 20 -> lower end {lower_end(12, 20):.0%}")            # show the result as a sentence
cohort_sizes = np.arange(10, 81)                                              # patients in the cohort
bars = {"Lower end above 15%": REGULATORY_BAR, "Lower end above alpelisib's 27%": 10 / 37}   # name -> rate to beat
needed = {name: np.array([next(k for k in range(n + 1) if lower_end(k, n) > rate) for n in cohort_sizes]) for name, rate in bars.items()}   # smallest k
rows = []                                                                     # one row per cohort size
for n in [20, 40, 60]:                                                        # cohort sizes to report
    row = {"once-daily patients": n}                                           # a new table row for this cohort size
    for name in bars:                                                         # each bar
        k = needed[name][n - cohort_sizes[0]]                                 # responders needed
        row[f"{name}: responders needed"] = k                                  # responders needed to clear this bar
        row[f"{name}: chance (%)"] = np.mean(binom.sf(k - 1, n, p_qd_fed)) * 100   # chance of k or more, over the forecast
    rows.append(row)                                                           # add this row to the list
bar_table = pd.DataFrame(rows)                                                # collect into a table
display(bar_table.round(0))                                                   # show it
needed_15, needed_alpelisib = needed["Lower end above 15%"], needed["Lower end above alpelisib's 27%"]   # short names
chance_alpelisib_40 = bar_table.loc[bar_table["once-daily patients"] == 40, "Lower end above alpelisib's 27%: chance (%)"].iloc[0]   # at 40 patients
print(f"15% bar: {needed_15[20 - 10]} of 20 or {needed_15[40 - 10]} of 40 responders; above alpelisib's 27%: "
      f"{needed_alpelisib[20 - 10]} of 20 or {needed_alpelisib[40 - 10]} of 40 (the once-daily forecast gets there {chance_alpelisib_40:.0f}% of the time at 40)")   # show the result as a sentence

# %% [markdown]
# **What the trial registries add.** Two facts from ClinicalTrials.gov, read with the trial-registry connector:
#
# - **ReInspire's own pivotal test is placebo-controlled, at week 24.** The registry entry
#   ([NCT06789913](https://clinicaltrials.gov/study/NCT06789913)) describes three parts: dose selection (Part 1), a basket of
#   single-arm cohorts (Part 2) and a randomised, double-blind comparison with placebo (Part 3). Part 3's primary end point
#   is the share of patients with a volumetric response at **week 24**; in Parts 1 and 2, response at weeks 12 and 24 is a
#   secondary end point. The trial plans 277 patients aged 2 and over; it started on 13 June 2025, and primary
#   completion is estimated for July 2031. The ASH data, and every forecast in this notebook, are Part 1 and 2 numbers
#   at week 12; an accelerated approval on them would need the single-arm bar below.
# - **Alpelisib's own confirmatory trial would not clear a 15% bar.** EPIK-P2 posted its results
#   ([NCT04589650](https://clinicaltrials.gov/study/NCT04589650)): 9 of 54 adults on 125 mg and 13 of 56 children on
#   50 mg had a confirmed response by week 48, with 97.5% confidence intervals of 7.0 to 31.1% and 11.9 to 38.3%. EPIK-P2
#   was the confirmatory study Novartis agreed to run after Vijoice's accelerated approval (post-marketing requirement
#   4260-1, described in the [study protocol](https://clinicaltrials.gov/ProvidedDocs/50/NCT04589650/Prot_000.pdf)). Both
#   lower ends sit below 15%. The cell below shows that this notebook's exact interval gives the same numbers as
#   Novartis's posted ones, which is a check on the function used for every bar here.

# %%
# ---- Check: this notebook's exact interval reproduces the intervals Novartis posted for EPIK-P2 ------------------------
epik_p2_posted = pd.DataFrame([                                               # posted on ClinicalTrials.gov (NCT04589650)
    ["Adults, 125 mg, confirmed by week 48", 9, 54, 97.5, 7.0],
    ["Children 6-17, 50 mg, confirmed by week 48", 13, 56, 97.5, 11.9],
    ["Adults, 125 mg, week 16", 6, 54, 95.0, 4.2],
    ["Children 6-17, 50 mg, week 16", 5, 56, 95.0, 3.0],
], columns=["group", "responders", "patients", "interval (%)", "posted lower end (%)"])
epik_p2_posted["lower end, this notebook (%)"] = [lower_end(k, n, level=level / 100) * 100      # same function as the bars
                                                 for k, n, level in epik_p2_posted[["responders", "patients", "interval (%)"]].values]
epik_p2_posted["response (%)"] = epik_p2_posted["responders"] / epik_p2_posted["patients"] * 100   # each EPIK-P2 group's response rate (%)
display(epik_p2_posted.round(1))                                              # show it
print(f"Largest difference from the posted lower ends: "                       # show the result as a sentence
      f"{(epik_p2_posted['lower end, this notebook (%)'] - epik_p2_posted['posted lower end (%)']).abs().max():.2f} points")

# %%
# ---- PLOT 7.2 (toy): which true rates could produce 6 of 10? --------------------------------------------------------------------
plot_legend = ("for each possible true response rate (horizontal axis), the chance of seeing 6 or more "
               "responders out of 10 (vertical axis). The horizontal line is 2.5%. Where the curve crosses it, true "
               "rates below are ruled out: that point (about 26%) is the lower end of the exact 95% range for 6 of "
               "10.")   # the legend, printed under the chart
# Chart type: a line over the unknown rate. Alternatives: a table of a few rates.
true_rates = np.linspace(0.01, 0.99, 200)                                     # possible true rates
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.plot(true_rates * 100, binom.sf(5, 10, true_rates) * 100, color=PLUM)      # chance of 6+ of 10
ax.axhline(2.5, color=INK_SOFT, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the 2.5% line
ax.axvline(lower_end(6, 10) * 100, color=GOLD, linestyle=REFERENCE_STYLE, linewidth=THIN_LINE)   # the lower end
ax.text(lower_end(6, 10) * 100 + 1.5, 50, f"lower end = {lower_end(6, 10):.0%}", color=GOLD_TONES[1], fontsize=NOTE_SIZE)   # a label written on the chart
ax.text(70, 5, "2.5% chance", color=INK_SOFT, fontsize=NOTE_SIZE)              # a label written on the chart
ax.set_xlim(0, 100)                                                           # rates
ax.set_ylim(0, 100)                                                           # chances
ax.set_xlabel("True response rate (%)")                                       # x-axis title
ax.set_ylabel("Chance of 6 or more of 10 (%)")                                # y-axis title
ax.set_title("Toy example: the lower end of an exact 95% interval for 6 of 10 (toy)")   # chart title
plot_source = ('Toy example with made-up numbers (no data)')   # where the data come from, printed under the chart
show_plot("7.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %%
# ---- PLOT 7.3: the smallest observed response rate that clears each bar --------------------------------------------------------
plot_legend = ("for each cohort size (horizontal axis), the smallest observed response rate whose exact 95% "
               "confidence interval clears each bar: a lower end above 15% (EPIK-P2's bar, as Relay and analysts "
               "describe it) or above alpelisib's 27% (the label). The plum band is the once-daily forecast's 80% "
               "range: where it sits above a line, a cohort of that size would usually clear that bar.")   # the legend, printed under the chart
# Chart type: step lines (whole patients make steps). Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
ax.axhspan(np.percentile(p_qd_fed, 10) * 100, np.percentile(p_qd_fed, 90) * 100, color=COLOR_ZOVEGA, alpha=BAND_ALPHA, linewidth=0)   # a shaded horizontal band
ax.text(79, np.percentile(p_qd_fed, 90) * 100 - 4, "400 mg QD forecast, 80% range", color=COLOR_ZOVEGA, fontsize=NOTE_SIZE, ha="right")   # a label written on the chart
for (name, values), color in zip(needed.items(), [INK, GOLD]):              # one step line per bar
    ax.step(cohort_sizes, values / cohort_sizes * 100, where="mid", color=color, label=name)   # a step outline
ax.set_xlim(10, 80)                                                           # cohort sizes
ax.set_ylim(0, 100)                                                           # rates
ax.set_xlabel("Patients in the cohort")                                       # x-axis title
ax.set_ylabel("Smallest observed rate that clears the bar (%)")               # y-axis title
ax.set_title("The 15% bar is easy; beating alpelisib needs a larger cohort")  # chart title
ax.legend(loc="lower left")                                                   # which line is which
plot_source = ("Bars: TD Cowen (Mar 2026) and Jefferies (Nov 2026) conference transcripts; alpelisib's 27% from "
               'Singh et al., Clin Cancer Res 2024 (FDA approval summary); forecast from Section 3c')   # where the data come from, printed under the chart
show_plot("7.3", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **How the chance of clearing a bar is made.** For each plausible once-daily rate (Section 3c), the binomial distribution
# gives the chance that a cohort of n patients has at least the number of responders needed (the luck of the draw). The
# chance in the table is the average of that chance over all 20,000 plausible rates. The plum band in Plot 7.3 is the
# forecast's 80% range: the middle 80% of the plausible rates.

# %% [markdown]
# **What Section 7 showed.** The model agrees with every PK statement that Relay has made (once daily like 200 mg twice
# daily, food effect 1.5, once daily just above the 80% line), and with its inhibition numbers except at 100 mg twice daily,
# which does not affect the forecast. The 15% regulatory bar is easy for once daily: even a cohort of 20 clears it with a
# modest number of responders. Showing that zovegalisib is better than alpelisib needs a larger cohort, which is what the
# once-daily expansion is for.


# %% [markdown]
# ## 8. Summary, sources and checks
#
# **What this section does.** It puts this report's forecasts beside the frozen forecast (8a), shows how far each
# alternative assumption would move the once-daily forecast (8a, continued), states every finding in one sentence
# printed fresh from the model (8b), lists every source (8c) and runs the built-in checks (8d). Section 8e keeps the
# history of earlier versions.
#
# ### 8a. This notebook against the frozen forecast
#
# The frozen forecast (2 December, from version 10) is kept as the record of what was predicted before the data. Since
# version 25 this report is more conservative: it leaves the 300 mg arm's 6 of 6 out of the response curve (Section 3b)
# and out of the Part 1 count for the 5 new 300 mg patients (4a). Plot 8.1 shows the result: the Part 1 counts are 1 to 2
# patients lower, and the once-daily forecast is about 19 points lower (45% against 64%).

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
forecast_table["this notebook, 80% range"] = [f"{this_notebook[f][1]:.0f} to {this_notebook[f][2]:.0f}" for f in forecast_table["forecast"]]   # this notebook's 80% ranges, as text
forecast_table["difference"] = (forecast_table["this notebook"] - forecast_table["frozen value"]).round(1)   # this notebook minus frozen
display(forecast_table)                                                       # show it

# %%
# ---- PLOT 8.1: this notebook against the frozen forecast, all as rates ---------------------------------------------------------
plot_legend = ("one row per forecast, all as rates (counts divided by 32 or by 10): the grey mark is the frozen "
               "forecast of 2 December and the plum mark this report's forecast, each with a line for its 80% range "
               "(the middle 80% of the simulated worlds or plausible curves). This report is more conservative, "
               "above all for once daily.")   # the legend, printed under the chart
# Chart type: paired dots with range lines. Alternatives: the table above.
denominator = [32, 32, 32, 100, 10]                                           # turns each forecast into a share
frozen_ranges = [tuple(float(x) for x in text.split(" to ")) for text in FROZEN_FORECAST["80% range"]]   # parse "17 to 22"
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
for row, (forecast, d) in enumerate(zip(FROZEN_FORECAST["forecast"], denominator)):   # one row per forecast
    y = 4 - row                                                               # first forecast at the top
    frozen_value, (low, high) = FROZEN_FORECAST.loc[row, "frozen value"], frozen_ranges[row]   # the frozen value and its range
    ax.plot([low / d * 100, high / d * 100], [y + 0.12, y + 0.12], color=GREY)   # frozen range
    ax.plot(frozen_value / d * 100, y + 0.12, MARKER, color=GREY, markersize=MARKER_SIZE + 1, label="Frozen forecast" if row == 0 else None)   # draw a line or dots
    centre_value, low, high = this_notebook[forecast]                         # this notebook
    ax.plot([low / d * 100, high / d * 100], [y - 0.12, y - 0.12], color=PLUM)   # its range
    ax.plot(centre_value / d * 100, y - 0.12, MARKER, color=PLUM, markersize=MARKER_SIZE + 1, label="This notebook" if row == 0 else None)   # draw a line or dots
ax.set_yticks(np.arange(5)[::-1])                                             # one row per forecast
ax.set_yticklabels(["First scan (of 32)", "Ever by update (of 32)", "Confirmed by update (of 32)", "QD with food (%)", "QD, of 10 evaluable"])   # y-axis tick labels
ax.set_xlim(10, 100)                                                          # rates
ax.set_xlabel("As a response rate (%); dot = central value, line = 80% range")   # x-axis title
ax.set_title("More conservative than the frozen forecast, most of all for once daily")   # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines
ax.legend(loc="upper right")                                                  # which colour is which
plot_source = ("Frozen forecast of 2 December 2026 (appendix, Section A9) and this report's forecasts (Sections 3 "
               'and 4)')   # where the data come from, printed under the chart
show_plot("8.1", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# ### 8a, continued: what the forecast rests on
#
# **Why this part.** A forecast is only as good as its assumptions. This part collects, from the earlier sections, every
# alternative assumption that was tested, and shows by how much each would move the once-daily forecast. An assumption that
# moves it little does not need to be right; one that moves it a lot is worth watching.

# %%
# ---- What the forecast rests on: the once-daily forecast under each alternative assumption ---------------------------------------
size_index = {m: int(np.argmin(np.abs(size_multiples - m))) for m in (0.5, 2.0)}   # lesions half and twice as large (6b)
taken_90 = p_by_share[np.argmin(np.abs(share_taken - 0.9))].mean() * 100      # once-daily patients take 90% of doses (3g)
robustness = pd.DataFrame([                                                   # (assumption changed, forecast %, where tested)
    ("Lesion size left out of the model", p_no_size * 100, "3c"),
    ("300 mg arm included in the fit (version 24)", p_qd_all_arms.mean() * 100, "3b, A13"),
    ("Response follows the peak level", p_qd_by_measure["Peak"].mean() * 100, "3f"),
    ("Response follows the trough level", p_qd_by_measure["Trough"].mean() * 100, "3f"),
    ("Once-daily patients take 90% of their doses", taken_90, "3g"),
    ("Once-daily lesions half as large as assumed", p_qd_by_size[size_index[0.5]].mean() * 100, "6b"),
    ("Once-daily lesions twice as large as assumed", p_qd_by_size[size_index[2.0]].mean() * 100, "6b"),
    ("Fuller model of the appendix, all arms (frozen forecast)", float(FROZEN_FORECAST.iloc[3, 1]), "A4"),
    ("Taken fasted instead of with food", p_qd_fasted.mean() * 100, "3c"),
], columns=["assumption changed", "once-daily forecast (%)", "section"])
base_forecast = p_qd_fed.mean() * 100                                         # this report's forecast
robustness["change (points)"] = robustness["once-daily forecast (%)"] - base_forecast   # how far each test moves the forecast
robustness = robustness.reindex(robustness["change (points)"].abs().sort_values().index)   # smallest change first
display(robustness.round(1))                                                  # show it
change_by_name = robustness.set_index("assumption changed")["change (points)"]   # look up a change by its name
fasted_change = change_by_name["Taken fasted instead of with food"]           # used in 8b
twice_size_change = change_by_name["Once-daily lesions twice as large as assumed"]   # used in 8b
largest = robustness.iloc[-2:]                                                # the two largest changes (rows are sorted)
print(f"Base forecast {base_forecast:.1f}%. Largest changes: " +               # show the result as a sentence
      "; ".join(f"{a} {c:+.1f} points" for a, c in zip(largest["assumption changed"], largest["change (points)"])))

# ---- PLOT 8.2: what the forecast rests on -----------------------------------------------------------------------------------------
plot_legend = (f"the teal line is this report's once-daily (with food) week-12 forecast, {base_forecast:.0f}%. Each "
               "row changes one assumption: the dot is the forecast under that change, joined to the base by a grey "
               "line, and the label gives the forecast and the change in points, with the section that tests it. "
               "Rows run from the smallest change to the largest; whether the 300 mg arm is used matters most.")   # the legend, printed under the chart
# Chart type: a lollipop chart around a base value (a "tornado" in one direction per row). Alternatives: the table above.
fig, ax = plt.subplots(figsize=(FIG_WIDTH, FIG_HEIGHT))                       # one chart
rows_y = np.arange(len(robustness))[::-1]                                     # smallest change at the top
ax.axvline(base_forecast, color=COLOR_QD_FED, linewidth=LINE_WIDTH, label=f"This report's forecast: {base_forecast:.0f}%")   # a vertical reference line
for y, (_, row) in zip(rows_y, robustness.iterrows()):                         # one row per test
    value = row["once-daily forecast (%)"]                                    # the forecast under this assumption
    ax.plot([base_forecast, value], [y, y], color=GREY_TONES[2], linewidth=LINE_WIDTH * 1.5, zorder=1)   # the change
    ax.plot(value, y, MARKER, color=PLUM, markersize=MARKER_SIZE + 2, markeredgecolor="white", markeredgewidth=MARKER_EDGE_WIDTH, zorder=2)   # draw a line or dots
    side = 1 if value >= base_forecast else -1                                # label on the far side of the dot
    ax.text(value + side * 0.8, y, f"{value:.0f}% ({row['change (points)']:+.1f})", ha="left" if side > 0 else "right",
            va="center", fontsize=NOTE_SIZE, color=INK)                       # forecast and change
ax.set_yticks(rows_y)                                                         # one row per assumption
ax.set_yticklabels([f"{a}  ({s})" for a, s in zip(robustness["assumption changed"], robustness["section"])])   # y-axis tick labels
ax.set_xlim(25, 75)                                                           # forecasts
ax.set_ylim(-0.7, len(robustness) - 0.3)                                      # room around the rows
ax.set_xlabel("Once-daily week-12 response forecast (%)")                     # x-axis title
ax.set_title("Whether the 300 mg arm is used matters most; then food and lesion size")   # chart title
ax.grid(axis="y", visible=False)                                              # no horizontal gridlines through the rows
ax.legend(loc="lower left", fontsize=NOTE_SIZE)                               # the base line
plot_source = ("This report's sensitivity checks (Sections 3b, 3c, 5a, 6b and 8a)")   # where the data come from, printed under the chart
show_plot("8.2", plot_legend, plot_source)                                                              # draw the chart (and save a copy)

# %% [markdown]
# **What it shows.** One choice matters far more than any other: whether the 300 mg arm's 6 of 6 is in the response
# curve. With it, the forecast is about 62% (+17 points), and the fuller model of the appendix, which also uses all three
# arms, gives the frozen 64% (+19). This report leaves it out for the reasons of Section 3b; Appendix A13 shows the middle
# ways (half weight 55%, a 50:50 mix 53%). The other choices of the model barely matter: leaving lesion size out, and
# whether the peak or the trough drives response, each move the forecast by about 2.5 points or less, and missing 10% of
# doses costs about 2 points. Two things matter more, and neither is a choice of the model: how the drug is taken, and
# which patients take it. Taken fasted, the forecast falls by about 8 points. If the once-daily patients' lesions were
# twice as large as assumed, it would fall by about 7 points; half as large, it would rise by about 7. So the questions to
# ask at ASH are: how many once-daily patients responded against the 3 to 10 of 14 expected (Plot 3.11), were they told to
# take the drug with food, how many doses did they take, and how large were their lesions?

# %% [markdown]
# ### 8b. The findings in sentences

# %% [markdown]
# Every range in these sentences is explained in the section it comes from: exact 95% ranges of counts in Section 1a,
# ranges over plausible curves in Section 3, simulated worlds in Section 4, re-run trials in Sections 5d and 6b.

# %%
findings = [
    f"400 mg once daily with food gives an average level of {qd_fed.mean():,.0f} ng/mL, the same as about {equivalent_bid:.0f} mg twice daily, "
    f"{qd_fed.mean() / IC80:.2f} times Relay's IC80 line, with {qd_hours:.0f} hours a day above it. Fasted it falls to {qd_fasted.mean():,.0f} ng/mL, below IC80.",
    f"The week-12 response chance on 400 mg once daily with food is about {p_qd_fed.mean():.0%} "
    f"({np.percentile(p_qd_fed, 10):.0%} to {np.percentile(p_qd_fed, 90):.0%}); fasted about {p_qd_fasted.mean():.0%}. This leaves the 300 mg arm's "
    f"6 of 6 out of the curve; with it the forecast is {p_qd_all_arms.mean():.0%}, and the frozen forecast is 64%.",
    f"Of the 32 Part 1 patients, about {first_scan_count.mean():.0f} respond at the first scan; by the update about {ever_count.mean():.0f} "
    f"have ever responded and {confirmed_count.mean():.0f} are confirmed.",
    f"Measured by depth instead of response, once daily with food sits between 100 and 300 mg, nearer 100 mg: a median week-12 "
    f"change of about {depth_table.loc['400 mg QD fed', 'median change (%)']:.0f}%, against {depth_table.loc['100 mg BID fed', 'median change (%)']:.0f}% "
    f"and {depth_table.loc['300 mg BID fed', 'median change (%)']:.0f}% measured on 100 and 300 mg twice daily. On net benefit by depth "
    f"(1.5 x shrinkage minus dose-cut chance), once daily ({net_table.loc['400 mg QD fed', 'net, median']:+.0f}) trails 100 mg "
    f"({net_table.loc['100 mg BID fed', 'net, median']:+.0f}) and 300 mg as measured ({net_table.loc['300 mg BID fed', 'net, median']:+.0f}); "
    f"it leads only if the 300 mg arm's depth is set where the 100 and 400 mg arms predict ({net_table.loc['300 mg BID fed, line', 'net, median']:+.0f}).",
    f"Diagnosis: {dx_table.loc['PROS', 'responders at week 12']} of {dx_table.loc['PROS', 'patients']} PROS and "
    f"{dx_table.loc['LM', 'responders at week 12']} of {dx_table.loc['LM', 'patients']} LM patients responded; blood level and lesion size alone "
    f"predict {dx_table.loc['LM', 'expected: curve fitted to all 20']:.1f} LM responders (the three LM responders were all on 300 mg, with lesions of 0.1 to 0.2 L), "
    f"so there is no sign of a difference by diagnosis.",
    f"Dose reductions rise steeply with exposure: about {event_at['Dose reduction for a side effect'][:, COMPARE.index('400 mg QD fed')].mean():.0%} "
    f"on once daily with food against {event_at['Dose reduction for a side effect'][:, COMPARE.index('300 mg BID fed')].mean():.0%} on 300 mg twice daily. "
    f"Counting a point of response 1.5 times a point of dose cuts, once daily beats 300 mg twice daily in {qd_beats_300:.0%} "
    f"of draws and 100 mg twice daily in {qd_beats_100:.0%}. Alpelisib's adults on 250 mg score "
    f"{alp_net.loc['Alpelisib adults (250 mg)', 'net on response (week 24)']:+.0f} on response (week 24) and "
    f"{alp_net.loc['Alpelisib adults (250 mg)', 'net on depth, median (week 12)']:+.0f} on depth (week 12), against "
    f"{net_table.loc['400 mg QD fed', 'net, median']:+.0f} on depth for once daily.",
    "On paper, against alpelisib's full adult dose and counted the same way, the two drugs cannot be told apart.",
    f"The bear case that zovegalisib wins only on smaller lesions fails for the headline: the lesions are about the same size as "
    f"alpelisib's overall (median {np.median(zovega_sizes):.2f} L for zovegalisib's 20 scanned Part 1 patients, {alp_median['All 37'] * 1000:.0f} mL "
    f"for alpelisib's 37 label patients), so size cannot explain 60% (12 of 20, week 12) against 27% (10 of 37 confirmed, week 24) "
    f"or 38% (12 of 32 scanned, week 24); "
    f"standardised to alpelisib's lesion sizes, zovegalisib's Part 1 patients would still respond about "
    f"{standardised.loc['All 37', 'zovegalisib Part 1 at these sizes (%)']:.0f}% of the time. Size does matter (odds ratio "
    f"{np.median(odds_ratio_tenfold):.2f} per tenfold larger lesion, {np.mean(odds_ratio_tenfold < 1):.0%} chance of a real effect), so "
    f"against alpelisib's adults, whose lesions were about three times larger, the bear case cannot be ruled out. Size for size, "
    f"once daily (forecast {p_qd_adult_median.mean():.0%} to {p_qd_at_alp_adults.mean():.0%}) is probably below the 5 of 9 of adults on "
    f"alpelisib's full 250 mg dose.",
    f"Part of the size effect was blood level: the 300 mg arm had the smallest lesions and 100 mg the largest. With blood level held "
    f"fixed, a tenfold larger lesion shrinks {b_size:.0f} points less at week 12 (size alone: {depth_slope:.0f}). For the yes/no response "
    f"the effect is weaker: lesions under 0.5 L gave {expected_table['responders seen'].iloc[0]} responders where blood level alone predicts "
    f"{expected_table['expected from blood level alone'].iloc[0]:.1f}, and within an arm the responder had the smaller lesion in "
    f"{smaller_real / pair_count:.0%} of pairs, about what chance gives.",
    f"A dose reduction and dose intensity measure different things: {dose_cuts[300]} of {SAFETY_PATIENTS[300]} patients on 300 mg had a dose cut, "
    f"yet the median dose intensity was {DOSE_TAKEN[300]:.0%}, because a median sees only the middle patient. If the 300 mg arm in fact took 90% of "
    f"its dose, the all-arm forecast of version 24 moves {shift_at_90:+.1f} points; this report's curve leaves the 300 mg arm out, so it does not move.",
    f"In practice, only about {share_250:.0%} of Vijoice fills are the 250 mg adult dose, so roughly {adults_full:.0%} of adults take it. "
    f"On the real-world dose mix about {blend.mean():.0%} of adults respond, against {p_qd_adult_median.mean():.0%} to {p_qd_at_alp_adults.mean():.0%} for zovegalisib once daily at adults' lesion sizes.",
    f"Prescriptions imply alpelisib episodes of about {average_stay:.0f} months, against years in the trial. Of 100 adults starting, about "
    f"{alpelisib_today.mean() * 100:.0f} are responding on alpelisib at week 24, against {zovega_trial_like.mean() * 100:.0f} on zovegalisib once daily "
    f"if patients stay as they did in its trial.",
    f"In AUC, management's measure: once daily with food gives {qd_auc:,.0f} ng.h/mL a day, between 100 mg BID "
    f"({auc_table.loc['100 mg BID fed', 'AUC over 24 h (ng.h/mL)']:,.0f}) and 300 mg BID ({auc_table.loc['300 mg BID fed', 'AUC over 24 h (ng.h/mL)']:,.0f}). "
    f"A model driven by AUC gives the same {p_qd_fed_auc.mean():.0%}; driven by the trough it would give {p_qd_by_measure['Trough'].mean():.0%}. "
    f"Under an AUC driver each 10% of doses missed costs about {share_cost:.0f} points.",
    f"Patient by patient, once daily and 300 mg BID overlap: {overlap_table.loc[0, 'share']:.0%} of once-daily patients get a daily AUC inside "
    f"300 mg BID's usual range (about {overlap_table.loc[0, 'expected in the trial']:.0f} of 10), and {overlap_table.loc[2, 'share']:.0%} of 300 mg BID "
    f"patients fall inside once daily's (about {overlap_table.loc[2, 'expected in the trial']:.0f} of the 11 randomised); the two spreads share "
    f"{overlap_coefficient:.0%} of their area.",
    f"Shorter follow-up leaves the once-daily first-scan chance at {p_qd_fed.mean():.0%} but means only about {n_evaluable.mean():.0f} once-daily "
    f"patients with a scan at the cut (median follow-up {np.median(median_follow_up) / 30.44:.1f} months), so the observed rate will range "
    f"{np.percentile(observed_rate, 10):.0%} to {np.percentile(observed_rate, 90):.0%}; Part 1, read on up to three scans, will look higher "
    f"({ever_count.mean() / 32:.0%} ever responded).",
    f"At ASH, if {N_AT_ASH} once-daily patients are evaluable, {low_end} to {high_end} responders would fit the forecast "
    f"({chance_of_count[low_end:high_end + 1].sum():.0%} of outcomes); fewer would mean that once daily keeps less of 300 mg's benefit than modelled.",
    f"The forecast rests most on the 300 mg arm: with its 6 of 6 in the curve it would be about {change_by_name['300 mg arm included in the fit (version 24)']:.0f} "
    f"points higher. Next come how the drug is taken and on whom: taken fasted it falls by about {-fasted_change:.0f} points, and with "
    f"lesions twice as large as assumed by about {-twice_size_change:.0f}; the model's other choices move it by about 2.5 points or less.",
    f"Every PK statement Relay has made agrees with the model (once daily = ~200 mg twice daily, food effect 1.5, once daily on the IC80 line).",
    f"The 15% regulatory bar needs only {needed_15[20 - 10]} of 20 responders; a lower end above alpelisib's 27% needs "
    f"{needed_alpelisib[40 - 10]} of 40, which the once-daily forecast reaches {chance_alpelisib_40:.0f}% of the time.",
]                                                                              # the key findings, in order
for number, sentence in enumerate(findings, start=1):                         # print them numbered
    print(f"{number}. {sentence}\n")                                           # show the result as a sentence

# %% [markdown]
# ### 8c. Every source, with links
#
# Public documents are linked. Broker notes and conference transcripts are internal files, cited by bundle page.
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
# | ReInspire trial registry (read with the trial-registry connector, Dec 2026) | Design: Part 1 dose selection, Part 2 basket, Part 3 placebo-controlled with response at week 24 as primary end point; 277 planned, ages 2 and up; primary completion July 2031 (estimated) | [NCT06789913](https://clinicaltrials.gov/study/NCT06789913) | 1a, 7c |
# | EPIK-P2 results posted on ClinicalTrials.gov (read with the trial-registry connector, Dec 2026) | Alpelisib response: adults 6 of 54 at week 16 and 9 of 54 confirmed by week 48; children 5 of 56 and 13 of 56; placebo 0 of 27 and 0 of 28 at week 16; posted 97.5% intervals | [NCT04589650](https://clinicaltrials.gov/study/NCT04589650) (results section); [protocol](https://clinicaltrials.gov/ProvidedDocs/50/NCT04589650/Prot_000.pdf) | 6d, 7c, A6f |
# | FDA multidisciplinary review of Vijoice (NDA 215039) | Alpelisib by age and lesion size (Table 7, printed p. 58), label 10 of 37 (Table 19, p. 90), dose changes (pp. 52, 56), disposition (Table 11, p. 78), lesion volume at weeks 12 and 24 (Table 21, p. 93), the week-12 remark (p. 59), time on drug (Table 27, p. 123); screenshots in 6a, 6b (week 12 against week 24), 6c and 6e | [PDF](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000MultidisciplineR.pdf); [2022 label](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/215039Orig1s000lbl.pdf) | 6a, 6c, 6e |
# | Broker initiation report, 3 September 2025 | Alpelisib by age (from the FDA review), 42-month median time on drug, list price $32,500 (p. 45) | File: *20250903 initiation report on RLAY* | 6a, 6e |
# | Broker notes on RLAY, Oct 2025 to Nov 2026 (bundle of 20) | IQVIA prescriptions (12 Mar 2026, pp. 6-7), EPIK-P2 benchmarks (p. 15), pre-diabetes (19 May 2026), once-daily cohort and bars (27 Oct 2026) | File: *20261203 - Anze Godicelj - 20 Documents* (bundle pp. 7, 32, 76, 77, 85) | 5a, 6c-6e, 7a |
# | Relay management at investor conferences, Nov 2025 to Nov 2026 (bundle of 14 transcripts) | Once daily = 200 mg BID (Goldman, p. 41); food (Barclays, p. 93); inhibition and the 80% line (ISSVA call, pp. 66, 72); about 5,000 treated (Jefferies, p. 54); cycling (investor conference, p. 12); 15% bar (TD Cowen, p. 102) | File: *20261203 - Anze Godicelj - 14 Documents* | 2b, 2e, 6e, 7a, 7c |
# | Relay management, as relayed to us (not found in the transcripts in hand) | Efficacy is driven by AUC | Conversation with management | 2g, 3e-3g |
# | Relay management, Jefferies (Nov 2026, transcripts p. 5) and Morgan Stanley (Sep 2026, p. 23) conferences | Median follow-up 14 weeks in May; evaluable = reached the 12-week scan; most once-daily patients with one scan at ASH | File: *20261203 - Anze Godicelj - 14 Documents* | 3h |
# | Relay CEO, Jefferies (Nov 2026, transcripts p. 5) and an investor conference (Nov 2026, p. 12) | Whether the rate can stay "in and around 60%" from 20 to 32 patients; the efficacy bar is "just incrementally better than alpelisib"; the 300 mg arm's 100% "won't stay at 100%" | File: *20261203 - Anze Godicelj - 14 Documents* | 3b, 4, 7a |
#
# **Published papers and preprints.** Found with the PubMed and bioRxiv connectors; every DOI was checked against its
# Crossref record (title, first author, year), and none is retracted. "(not read in full)" marks a paper read only as an
# abstract: its claim here is context, and nothing in the calculations rests on it.
#
# | Paper | What it says, and where it is used | Link |
# |---|---|---|
# | Venot et al., *Nature* 2018;558:540-546 | First use of alpelisib in 19 patients with PROS; the origin of the drug class in this disease (a correction was published in 2019). Background to Section 6 | [Venot 2018](https://doi.org/10.1038/s41586-018-0217-9) (not read in full) |
# | Canaud et al., *Genet Med* 2023;25:100969 (EPIK-P1) | Alpelisib chart review: 12 of 32 patients with full records responded at week 24 (7 of 23 children, 5 of 9 adults); median change -9.0% at week 24. Alpelisib counts in 6a and A7; screenshots in 6a | [Canaud 2023](https://doi.org/10.1016/j.gim.2023.100969) |
# | Singh et al., *Clin Cancer Res* 2024;30:23-28 | FDA approval summary of alpelisib for PROS: the label's 10 of 37 (Table 2) and the week-24 waterfall (Figure 1), screenshots in 6a; the patient list (supplementary table 1) used in A7e | [Singh 2024](https://doi.org/10.1158/1078-0432.CCR-23-1270) |
# | Varkaris et al., *Cancer Discov* 2024;14:240-257 | Discovery of RLY-2608 (zovegalisib): a mutant-selective, allosteric PI3Kα inhibitor, with clinical proof of concept in cancer. Relay's peer-reviewed paper on the drug; the inhibition curve in 1e is read from its AACR 2023 slides | [Varkaris 2024](https://doi.org/10.1158/2159-8290.CD-23-0944) (not read in full) |
# | Seront et al., *Expert Opin Investig Drugs* 2026 | An independent drug evaluation of zovegalisib in vascular and lymphatic malformations, reviewing ReInspire data to 20 August 2026. Context only | [Seront 2026](https://doi.org/10.1080/13543784.2026.2750463) (not read in full) |
# | Pellegrino et al., *Cells* 2026;15:788 | Systematic review of real-world alpelisib in PROS: 114 patients in 17 reports; 26 radiological responses (47%). Its abstract gives the denominator as 60 but the rate as 47.3%, which is 26 of 55, the count in the appendix's source table (A9) | [Pellegrino 2026](https://doi.org/10.3390/cells15090788) |
# | Fraissenon et al., *Eur J Radiol* 2026;204:113108 | Natural history on MRI: in 30 untreated patients scanned a median of 6.3 years apart (range 2 months to 13 years), every target lesion grew (by 2.6% to 233%, median +38%); 26 met the RECIST rule for progression and none shrank. So a fall of 20% at week 12 is a drug effect (1b, A6f) | [Fraissenon 2026](https://doi.org/10.1016/j.ejrad.2026.113108); full text read as the [medRxiv preprint](https://doi.org/10.64898/2026.03.09.26347786) of March 2026 |
# | Mruk et al., bioRxiv 2026 (preprint, not peer reviewed) | In venous organoids grown from patient cells, mutant-selective PI3Kα inhibition prevented malformations but did not reverse established ones. A reason to expect partial rather than complete shrinkage; not used in the calculations | [Mruk 2026](https://doi.org/10.64898/2026.10.26.761693) (not read in full) |
#
# **Compound record.** ChEMBL lists zovegalisib as [CHEMBL6068523](https://www.ebi.ac.uk/chembl/compound_report_card/CHEMBL6068523/)
# (RLY-2608; formula C29H14ClF5N6O2, molar mass 608.9 g/mol), so 745 ng/mL, the IC50 line, is about 1.2 µM of total drug in
# plasma. ChEMBL has no potency measurements for it yet, so the notebook's potency still comes from Relay's slides (1e).
#
# ### 8d. Checks, and tables to keep

# %%
forecast_table.to_csv("forecast_frozen_vs_streamlined_gen25.csv", index=False)   # the forecasts
alignment.to_csv("relay_alignment_gen25.csv", index=False)                       # assumptions against Relay
investor_questions.to_csv("investor_questions_gen25.csv", index=False)           # investors' questions
vijoice.to_csv("vijoice_prescriptions_gen25.csv", index=False)                   # the IQVIA data as read

# ---- Checks: the numbers hold together ----------------------------------------------------------------------------------------
assert np.isclose(qd_fed.mean(), bid_day[400].mean() / 2)                       # once daily = half the 400 mg BID average
assert 195 < equivalent_bid < 215                                               # ~200 mg BID, as Relay says
assert 1.0 < qd_fed.mean() / IC80 < 1.3 and qd_fasted.mean() < IC80             # just above IC80 fed, below fasted
assert 0.35 < p_qd_fed.mean() < 0.55 and p_qd_fasted.mean() < p_qd_fed.mean()   # forecast in a sensible range; food helps
assert p_100.mean() < p_qd_fed.mean() < p_400.mean()                            # once daily between the two fitted arms (3c)
assert p_qd_fed.mean() < p_qd_all_arms.mean() - 0.10                           # more conservative than version 24's all-arm curve
assert abs(size_shift) < 2                                                      # lesion size barely moves the forecast
assert all(forecast_table["difference"] < 0.5)                                 # no number above the frozen forecast (v25 is more conservative)
assert 0.05 < share_250 < 0.20 and 2 < average_stay < 8                         # alpelisib in practice
assert 0.85 < fills_2025 * VIJOICE_PRICE / 1e6 / BROKER_SALES_2025 < 1.25        # one fill ~ one month of drug
assert abs(lower_end(12, 20) - 0.36) < 0.01                                     # textbook value for 12 of 20
assert order_holds                                                               # once daily between 100 and 300 mg BID from day 2
assert np.allclose(p_qd_fed_auc, p_qd_fed)                                      # AUC-driven model = average-driven model
assert np.isclose(qd_auc, auc_table.loc["400 mg BID fed, full dose", "AUC per dose (ng.h/mL)"])   # the per-dose trap: equal per dose
assert auc_100_average < qd_auc < auc_300_average                               # once daily between 100 and 300 mg BID in AUC
assert p_qd_by_measure["Trough"].mean() < p_qd_fed_auc.mean() < p_qd_by_measure["Peak"].mean()   # trough lowest, peak highest
assert all(cost < 2.5 for cost in buildup_cost_days.values())                   # the build-up costs under 2.5 days of drug
assert len(patient_scale) == N_VIRTUAL and abs(patient_scale.mean() - 1) < 1e-9     # 10,000 virtual patients, average 1
assert 0.6 < alp_median['All 37'] / np.median(zovega_sizes) < 1.6 # bear case: overall lesion sizes about the same
assert alp_median['Adults'] / np.median(zovega_sizes) > 2 # ... but alpelisib's adults larger
assert break_even.loc['Counted alike: 12 of 32 vs 12 of 20', 'chance the size effect is that strong (%)'] < 1   # size can't close the headline gap
assert band_table['patients'].sum() == N_KNOWN and band_table['responders'].sum() == observed_responders   # size bands add up
assert 0.3 < overlap_coefficient < 0.8 and abs(overlap_coefficient - overlap_formula) < 0.03   # overlap: counted = formula
assert abs(observed_rate.mean() - p_qd_fed.mean()) < 0.02                      # short follow-up: same centre, wider range
assert 8 < n_evaluable.mean() < 20 and n_two_scans.mean() < n_evaluable.mean() / 3   # about 14 scanned, most of them only once
assert abs(toy_b_size) < 1e-9 and abs(toy_b_level + 20) < 1e-9               # the toy: the two-input fit finds the truth
assert 0 < b_size < depth_slope                                                 # blood level explains part, not all, of the size trend
assert np.isclose(np.polyfit(tenfolds, restated_change, 1)[0], b_size)          # the restated dots' trend is the two-input size effect
assert (size_effect_table["re-runs where larger lesions shrink less (%)"] > 90).all()   # every way of fitting agrees on the direction
assert expected_table["responders seen"].sum() == observed_responders           # the size bands hold all 12 responders
assert np.isclose(expected_table["expected from blood level alone"].sum(), chance_from_level.sum(axis=1).mean())   # the bands add up
assert abs(lower_end(9, 54, level=0.975) - 0.070) < 0.0005                    # the exact interval matches EPIK-P2's posted 7.0% ...
assert abs(lower_end(13, 56, level=0.975) - 0.119) < 0.0005                   # ... and 11.9%
assert epik_p2_posted["lower end, this notebook (%)"].sub(epik_p2_posted["posted lower end (%)"]).abs().max() < 0.06   # all four rows
assert np.median(toy_arm) == 99 and 93 < toy_arm.mean() < 95                  # toy: 4 of 11 cut, median 99%, mean ~94%
assert abs(np.median(toy_400) - 77) < 0.5                                     # toy: 7 of 10 cut early, median ~77%, as at 400 mg
assert 0 < shift_at_90 < 2                                                     # the 300 mg dose-intensity check barely moves the forecast
assert abs(at_share(99) - p_qd_all_arms.mean() * 100) < 1.0                    # exact weights at 99% match version 24's all-arm curve (3b)
# ---- Checks of the charts added in version 24 ----------------------------------------------------------------------------------
assert arm_ranges["true rate, 95% range: low (%)"].max() < 60 < arm_ranges["high (%)"].min()   # 1.1a: every arm's range holds 60%
assert chance_of_count[low_end:high_end + 1].sum() > 0.75                      # 3.11: most outcomes fall in the "as forecast" counts
gaps = [zov - alp for _, alp, zov in comparison_rows]                          # 6.17: the gap in each comparison
assert gaps[1] == min(gaps)                                                    # smallest on paper
assert robustness.loc[~robustness["assumption changed"].str.contains("fasted|all arms|all three arms|version 24"), "change (points)"].abs().max() < 10   # 8.2
print("6.17 gaps:", [round(g, 1) for g in gaps])                               # show the result as a sentence
# ---- Checks for running on Windows ---------------------------------------------------------------------------------------------
if SAVE_PLOTS:
    chart_files = os.listdir(PLOT_FOLDER)                                     # every saved chart file
    assert not [name for name in chart_files if any(sign in name for sign in '<>:"/\\|?*')]   # no sign Windows forbids in a file name
    longest_path = max(len(os.path.abspath(os.path.join(PLOT_FOLDER, name))) for name in chart_files)   # Windows' classic limit is 260
    print(f"Longest chart file path: {longest_path} characters" + ("" if longest_path < 250 else   # show the result as a sentence
          "  (near Windows' 260-character limit: move the notebook to a shorter folder path, such as C:\\work)"))
print(f"Fonts in the charts: {chart_fonts[0]} (text) and {title_font} (titles)")   # show the result as a sentence
print("All checks passed.")                                                    # show the check

# %% [markdown]
# ### 8e. Version history
#
# **What changed in version 40.** The once-daily cohort and the ASH data cut now rest on what Relay's management said
# at 2026 investor conferences (Section 3h, four new screenshots). (1) The once-daily cohort opened between 15 April
# and 15 May 2026 (`QD_START_RANGE`, middle 1 May; it was 15 May): Part 1 was full by 15 April, both expansion doses
# were enrolling by 19 May, and on 3 June management said the expansions had started a month or two earlier. (2) The
# ASH data cut falls between 27 October and 24 November (`CUT_DATES`, middle 10 November; it was 16 September to 11
# November): in May the release came 34 days after the cut, and the same gap before the 14 December talk gives
# 10 November. Relay has not given the date. (3) About 14 once-daily patients will now have a scan at the cut (80% range
# 9 to 19, out of about 25.5 enrolled; it was about 9), so 3 to 10 responders among them would fit the forecast (it was
# 2 to 6 of 9). (4) With the later cut, Part 1 has more follow-up: about 24.9 of 32 ever responded (78%) and 21.5
# confirmed (67%), from 24.3 and 20.4. The first-scan counts and the once-daily response chance (about 45%) do not
# change.
#
# **What changed in version 39.** (1) Plot 1.2a (Section 1a) shows lesion size against the week-12 change within each
# arm: at the same dose, a lesion ten times larger shrank about 13 points less (80% range 5 to 22). (2) Section 6b
# compares exposure and lesion size side by side: in Part 1 they matter about equally (a typical difference between two
# patients is worth about 8 and 9 points of week-12 change). It also shows the same two-factor pattern in alpelisib's FDA
# review (printed p. 57, new screenshot): children on 50 mg, with less than a third of the adults' exposure, responded
# less (30% against 56%), and among the children the group with the largest lesions responded least (1 of 7). No forecast
# changes.
#
# **What changed in version 38.** Section 3b has a worked example of the lesion-size odds ratio. It explains chance,
# odds and odds ratio in plain words, then works the odds ratio out two ways. A simple split of the 14 fitted patients
# at the middle lesion size gives 3 of 7 responders in each half: an odds ratio of 1.0, no difference. The model, which
# uses each lesion's own size and takes blood level into account, gives 0.36 for its single best curve and 0.25 as the
# middle of all plausible curves (80% range 0.05 to 1.4). It also shows how an odds ratio of 0.25 turns a 60% chance into
# 27%. No forecast changes.
#
# **What changed in version 37.** (1) A new table in Section 1b (and in Section 6 of the ASH preview) shows, by arm, the
# patients in Part 1, the 20 shown in May with their week-12 responders, and the mix of the 12 not yet scanned (4, 5
# and 3 on 100, 300 and 400 mg: 42% of them on 300 mg, against 30% of the first 20). (2) The notebook files are much
# smaller, so they open faster. Charts are shown on screen at 120 dots per inch (was 200) as PNG pictures with 256
# colours (setting `CHART_COLOURS`); the saved PNG (300 dpi) and PDF files keep every colour. The source screenshots are
# shown as PNG pictures with 64 colours, at most 1,000 pixels wide, instead of being redrawn as charts. The reports are
# unchanged in content. No forecast changes.
#
# **What changed in version 36.** The ASH preview has a new Section 6: the response rate to expect for all 32 Part 1
# patients at the update, counted three ways (at the first scan about 55%, ever responded by the data cut about 76%,
# confirmed about 64%), with a table by arm, two toy examples (a lottery with uncertain tickets; a response that deepens)
# and a new Figure 9. It uses the same model as Section 4 of this report, and its checks stop the run if it drifts from
# Section 4's counts. This report and the appendix change only in their version number. No forecast changes.
#
# **What changed in version 35.** (1) Comments: every statement of code in the main report, the appendix and the ASH
# preview now has a comment that says what it does (about 1,300 were added; adding them changed
# no code). (2) The ASH
# preview has nine toy examples, each worked out in code: same dose once or twice a day, the once-daily rebuild, five
# virtual patients, the exact range of 2 of 7, the S-curve, weighing candidates, odds, a group of two lesions, and nine
# coin tosses. A paragraph that had slipped into a code cell ("What would change this view") is text again. (3) Appendix
# Section A13e (table and Plot A13.3): the rate the response curve gives each twice-daily arm and once daily with the 300
# mg arm's six patients left out (45% once daily), at half weight (55%) and in full (62%), beside the observed counts.
# (4) Appendix Section A15 (Plots A15.1 and A15.2): colour maps of the chance of a response and of the fitted week-12
# change over blood level and lesion size, with the patients drawn on them. Along the once-daily line the chance falls
# from about 62% for a 0.2 L lesion to about 30% for a 3 L lesion. (5) A note after Plot 3.3a (and under Figure 6 of the
# preview): at the same lesion sizes the model puts 400 mg above 300 mg (53% against 50%). No forecast changes.
#
# **What changed in version 34.** The sources of the later-scan changes are shown where those changes are used. Ten of
# the eleven 12-week changes come from rows W24 and W36 of the ISSVA per-patient table (slide 7); the eleventh is P11's
# week-24 value from Relay's case-study slide (deck slide 20), a scan after the cutoff. Both screenshots now appear in
# Section 4b (before only slide 13 was there, with a pointer to 1a), in Section 6's depth comparison, in appendix A6a and
# in the ASH preview. The tables of changes have a source column; the 17 chart source lines that use later scans name
# slide 20; Plot 4.2 draws P11's bar in gold; and the text gives the count without P11 (8 of 10 changes, 6 of 7
# patients), with a check that stops the run if the counts change. The preview said "9 of 11 lesions with a later scan
# kept shrinking"; it is 9 of 11 changes from 8 lesions, 7 of which kept shrinking. No forecast changes.
#
# **What changed in version 33.** (1) Fuller legends in all three notebooks and their reports. Each legend names every
# mark, line, band and colour, the axes and their scales, and the main reading. In the main report and the appendix 167
# of the 178 "How to read Plot X" paragraphs only repeated the legend and were removed; 11 that add something stay, and
# every "What it shows" paragraph stays. The legend of Plot 8.2 now reads the base forecast from the model (45%); it had kept an
# older 62%. (2) Plot 5.6: one switch per cross in `SHOW_IN_PLOT_5_6` (set one to `False` to leave that cross out);
# 400 mg twice daily is off by default; a new open diamond shows alpelisib as adults take it in practice (about 37% of
# adults on 250 mg and 63% on a lower dose; 31% respond; net -16); the once-daily label moved so that it no longer
# covers the 300 mg label. No forecast changes.
#
# **What changed in version 32.** A source line under every chart, in all three notebooks and their reports: the data
# behind the chart (with slide, page or table) and, for model results, the section whose model made them. Set in each
# chart cell as `plot_source` (preview: `figure_source`) and printed by `show_plot` after the title and legend. Source
# sentences that had been written into three preview legends moved to the new line. No number changes.
#
# **What changed in version 31.** The explanations of methods moved into the sections where the methods are used. Main
# report: new "How the numbers here are made" paragraphs in 2b, 3b, 3d, 3e, 3f, 3g, 3h, 4, 4b, 6d, 6f and 7b, and short
# explanations in 2g, 5d, 6a, 6b and 7c; Section 0's table became a list of where each method is explained. Appendix: new
# paragraphs in A1f, A2c, A3b, A3d, A3g, A4e, A4h, A4i, A4j, A4k, A5, A6c, A6d, A6f, A7b to A7e, A12c, A12e, A12h, A8
# and A9b; A0's table became an index. Preview: each kind of range is explained in Sections 1 to 5 where it is first
# used. No number changes.
#
# **What changed in version 30.** (1) Net benefit = 1.5 x benefit minus dose-cut chance (was 1 x 1): on response, 100 mg
# BID 38, once daily with food 38, 300 mg BID 33, 400 mg BID 23 (was 22, 16, 8, -6); once daily beats 300 mg in 70% of
# draws (was 85%) and 100 mg in 50% (was 33%). On depth: 100 mg +9, once daily +7, 300 mg as measured +26, as the line
# predicts 0. (2) Alpelisib in EPIK-P1 on Plots 5.4, 5.6 and 5.6a: adults on 250 mg +67 and all ages +51 on response
# (week 24), +12 and about +20 on depth (week 12); dose cuts from the FDA review's Table 31 (3 of 18 adults, 0 of 39
# children), with Novartis's 4 of 18 as a check. (3) Section 0 has a new table explaining in words how every kind of
# number and range is made; Section 1a explains the exact 95% range in full; legends name what each range is made of;
# the appendix (A0) and the preview carry the same explanations. The forecast does not change.
#
# **What changed in version 29.** New appendix Section A14 (Plot A14.1): the observed ranges of Plot 3.3a are exact
# (Clopper-Pearson) 95% ranges, each end being the true rate at which a count at least as extreme has a 2.5% chance (6 of
# 6: 0.025^(1/6) = 54%); the textbook formula gives 100% to 100% for 6 of 6 and -5% to 62% for 2 of 7; with 7 patients the
# exact range holds the true rate at least 95.3% of the time (98.7% on average), the textbook formula 71.5% on average.
# The model's ranges are weighted percentiles across the candidate curves of the fit; with the luck of the draw added, the
# model expects 2.1 of 7 on 100 mg, 3.6 of 6 on 300 mg and 3.9 of 7 on 400 mg, and gives 6 of 6 on 300 mg about a 6%
# chance. Section 1a and the text under Plot 3.3a point to A14; the main report checks the model rates that A14 types
# in. No number changes.
#
# **What changed in version 28.** Plot 3.3a shows, for each Part 1 arm, the observed rate with its exact 95% range beside
# the model's rate for that arm (centre, 80% and 95% ranges), with a table of the same numbers: 100 mg 2 of 7 against 30%
# (12% to 51%), 300 mg 6 of 6 against 60% (38% to 77%, not used in the fit), 400 mg 4 of 7 against 56% (34% to 77%).
# Screenshots of the FDA review of Vijoice (NDA 215039): Table 7 (p. 58) and Table 19 (p. 90) in 6a; Table 21 (p. 93) and
# the FDA's remark that EPIK-P1 had too little data on week-12 responses (p. 59) in the week-12 part of 6b; the dose
# changes (p. 52) in 6c; Tables 11 (p. 78) and 27 (p. 123) in 6e. The week-12 remark is now worded as the review gives it.
# The preview's Figure 6 shows the same observed-against-model comparison. No forecast number changes.
#
# **What changed in version 27.** Chart titles moved out of the pictures into text captions under each chart (title and
# legend, copyable); PNG files at 300 dpi. IC50 lines beside IC80 on the PK charts (1.3a, 2.2, 2.3, 2.5, 2.6, 2.9, 2.14).
# 10,000 virtual patients per regimen (was 1,000; shares move by less than 0.2 points). New Plot 3.3a: Plot 1.1a with the
# once-daily forecast. Section 3b: an explicit statement and table of how lesion size changes each patient's chance of
# response (68% for a 0.1 L lesion to 23% for 10 L on once daily). Section 6a: screenshots of the EPIK-P1 paper (Canaud et
# al., Genet Med 2023) and the FDA approval summary (Singh et al., Clin Cancer Res 2024). Section 0d's equations split onto
# single lines. New standalone notebook `ash_preview_v27.ipynb` (8 figures, its own data and code, checked against this
# report). No forecast number changes.
#
# **What changed in version 26.** New Plot 1.3a (one dose in healthy volunteers: the rise, the flat stretch from hour 12
# to 24, and the fall by half about once a day). Section 3h explains the "about 9 scanned" count with a table by enrolment
# rate and data-cut date. Clearer definition of the frozen forecast, and a glossary entry for "simulated world". Section
# 3b adds the sensitivity of the forecast to the 400 mg arm's share of the dose taken (42% to 47% for 65% to 100%) and a
# comparison of PROS and LM patients (no sign of a difference once dose and lesion size are allowed for). Section 5 adds
# Plot 5.6a: median and mean week-12 shrinkage by regimen against dose cuts, with net benefit on depth (shrinkage minus
# dose-cut chance). Section 6b adds a size-for-size comparison with alpelisib's adults (Plot 6.9 now marks alpelisib's
# rates: once daily is probably below full-dose alpelisib in adults at week 24) and week-12 against week-24 lesion changes
# for both drugs (Plot 6.7a, from the FDA review's Table 21). The separate report adds a section on how the concentration in the blood works, says
# where each alpelisib number comes from, and explains how the counts are simulated. No forecast number changes.
#
# **What changed in version 25.** (1) **A more conservative response curve.** The yes/no model of Section 3b is fitted to
# the 14 patients of the 100 mg and 400 mg twice-daily arms; the 300 mg arm's 6 of 6 is left out, because its lesions were
# the smallest (median 0.2 L against 0.8 to 0.9 L) and Relay's management says the 100% "won't stay at 100%". Once daily
# with food: 45% (28% to 62%), down from 62%. (2) **Part 1:** the 5 new 300 mg patients respond with the curve's chance at
# 300 mg (about 50%) instead of borrowing from the 6 of 6: 17.8 at the first scan, 24.3 ever and 20.4 confirmed. (3) The
# all-arm curve of version 24, a fit with the 300 mg patients at half weight and a 50:50 mix are in Appendix A13. (4)
# **Charts:** Plot 2.14 adds 100 mg twice daily and a line at the daily AUC of IC80 held all day; Plot 2.15 adds the 100 mg
# overlaps; Plot 4.3 draws its lines at 18 and 19 of 32 with whole-number ticks; Plot 3.2 shows both curves; a switch
# `SHOW_400_BID` in Section 0b leaves 400 mg twice daily out of the regimen charts (used for the separate report). (5)
# Management's statements on the 60% bar and the 300 mg arm, and the full text of the natural-history paper (Fraissenon
# 2026), are cited. The frozen forecast is unchanged.
#
# **What changed in version 24.** No number changes; the report is easier to follow. (1) **Fuller text in both
# notebooks.** Each section now opens with the question it answers, why the question matters and what the section does,
# and ends with what it showed. Every chart has a note on how to read it. A glossary of terms is in Section 0. (2) **Six new
# charts that carry the argument:** the argument in one chart (Plot 0.0), the response by dose arm with what small counts
# can mean (1.1a), how to read the ASH result (3.11), benefit against cost (5.6), the four comparisons with alpelisib (6.17)
# and what the forecast rests on (8.2), plus a map of the appendix (A0.2). (3) **Sources** are cited without the names of
# the brokers whose notes were used; screenshots are cropped to the cited content. (4) A separate research-style report
# (HTML and PDF) tells the same story without code.
#
# **What changed in version 23.** (1) **Two notebooks again.** The appendix (Sections A0 to A12) is back in a notebook of
# its own, `zovegalisib_pkpd_appendix_v23.ipynb`. Kept in one file (versions 19 to 22) the notebook had 539 cells and
# 238 charts: slow to open and run, and too large for Positron's newer notebook editor, which gives each text cell
# 5 seconds to draw. Both notebooks start with the same Section 0 (one shared block), so the appendix runs on its own and
# gives the same results as before. (2) **Dose cuts against dose intensity** (new part of 5a, Plots 5.1a to 5.1c): why
# 4 of 11 patients with a dose reduction at 300 mg fits a median dose intensity of 99%, what is known about whether the
# cuts were temporary, and a check that the once-daily forecast barely moves (+0.6 points) if the 300 mg arm took 90% of
# its dose. (3) **Charts:** titles are centred, and each chart is saved as `.png` and `.pdf` (no `.svg`). (4) A pandas
# warning under three tables is gone. No other number changes.
#
# **What changed in version 22.** Two corrections to the charts; no number changes. (1) **P11 in the waterfall** (Plots
# 1.1 and A1.1): the bars now show each patient's best change *by the 15 April cutoff*, as on Relay's waterfall. P11's
# −53% comes from a scan after the cutoff (case-study slide) and had been drawn as its bar; its bar is now its week-12
# value, −31.4%, with the later −53% as a separate open dot. (2) **Once daily fasted out of the charts.** ReInspire's
# once-daily patients take the drug with food, so charts no longer draw the 400 mg once-daily fasted projection (new
# setting `SHOW_FASTED = False` in Section 0b). The fasted numbers stay in the tables, and charts of published fasted
# data, which show that the model matches them (Sections A1 and A2), are unchanged.
#
# **What changed in version 21.** A new part of the bear-case section, *Claim 2, continued* (6b, Plots 6.6a to 6.6e),
# asks whether "small lesions do better" is partly "more drug does better": the 300 mg arm had the smallest lesions
# and the 100 mg arm the largest. Fitting blood level and lesion size together, a tenfold larger lesion shrinks about
# 16 points less at week 12, against 20 with size alone; every other way of writing the fit agrees on the direction.
# For the yes/no response the size effect is weaker: small lesions gave 7 responders where blood level alone predicts
# about 5, and within the same arm size barely separates responders from non-responders. Each step opens with a toy
# example. No other result changes.
#
# **What changed in version 20.** The charts follow the brand guidelines: the ten brand chart colours in their
# fixed order, tonal shades for doses, Roboto Condensed text and Merriweather titles, drawn at the size they are pasted
# (Section 0b). The brand fonts ship in a `fonts` folder, so they work on Windows without installing anything. Sources
# were checked with the literature and trial-registry connectors: alpelisib's EPIK-P2 numbers now come from the results
# posted on ClinicalTrials.gov instead of a broker note (6d: adults 9 of 54 confirmed, not "17% of 56"; children 13 of 56;
# no responders on placebo at week 16), the ReInspire registry entry is summarised (7c), and Section 8c lists the
# published papers with checked DOIs. The appendix's duplicate style block is gone (it uses Section 0b), and a new check
# (A6f) uses the EPIK-P2 placebo arm to bound MRI measurement error. No result changes: every saved table is the same
# as in version 19, and the alpelisib numbers of 6d move by less than one percentage point.
#
# **What changed from version 10 (versions 11 to 19).** Version 19 adds a deep dive on the main bear thesis, that
# zovegalisib beats alpelisib only because it treats smaller lesions (6b), and puts the full version 10 analysis in this
# same file as the appendix (Sections A0 to A12, at the end). Version 18 also saved every chart as editable vector files (`.pdf`,
# `.svg`; setting `PLOT_FORMATS`). Version 17 drew each source screenshot the way the charts are
# drawn, so the screenshots show in Positron too. Version 16 used 10,000 virtual patients instead of 200 (setting
# `N_VIRTUAL`), added how far once daily and 300 mg BID overlap patient by patient (2h), and simulated what the shorter
# once-daily follow-up will show at the data cut (3h). Version 15 added Plot 2.12, each day's AUC while the drug builds
# up (the AUC version of Plot 2.6); the running total becomes Plot 2.13. Version 14 shows each source screenshot in its own small code
# cell (`show_source`), so the screenshots appear in every notebook app, Positron included; nothing else changes.
# Version 13 added an AUC analysis (2g, 3e to 3g): exposure
# restated as area under the curve, response driven by AUC as management describes, and what changes if the driver were
# the trough or peak. It also made the charts appear on any machine and save a PNG copy of each (0b). The analysis and
# numbers of version 12 are unchanged. Version 12 added source screenshots and links, the model written as equations
# (0d), a parameter-source table (0e), the build-up to steady state for every regimen (2f) and a measure-by-measure
# comparison of the doses (5c). Version 11: The fuller version mixed ten model views, simulated 600 PK "worlds", ran three
# competing models of later scans, and tested many assumptions that turned out to move results little. Those analyses
# are not lost: they are in the **appendix notebook**, `zovegalisib_pkpd_appendix_v24.ipynb` (Sections A0 to A12, version 10 in full). This notebook keeps one line of argument.
#
# | Removed here (still in the appendix) | Why |
# |---|---|
# | The mix of ten response models, four exposure "drivers", bell-curve fits and recalibration (appendix A4c-A4i) | One simple model gives nearly the same answer and is easier to follow (Section 3f brings back a short AUC / trough / peak comparison, for the AUC question) |
# | Four rebuilds of the once-daily day and 600 simulated PK "worlds" (appendix A2d, A3d, A4h) | The rebuilds agree within 7%; the main one is kept |
# | Three readings of "IC80" and tests of the curve's maximum (appendix A1f, A3a-A3c, A3e, A4f) | Relay's own statements match the reading used here |
# | Plateau and stop-or-go models side by side, MRI error, case mix, data-cut timing (appendix A5, A6b-A6e) | One middle model is kept; the rest moved results by under a patient or two |
# | Alpelisib potency per unit of free drug; mutation and diagnosis splits (appendix A7d, A7e) | Rests on cancer-derived potency numbers; small subgroups |
# | Minor side effects (headache, nausea, fatigue, diarrhea, appetite) | No bearing on the dose question |
# | Market-size arithmetic (appendix A12f) | Speculative |
# | Generation-by-generation comparisons and review responses (appendix top, A8, A9) | History, not analysis |


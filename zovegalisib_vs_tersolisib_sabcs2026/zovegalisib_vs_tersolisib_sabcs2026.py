# %% [markdown]
# # Zovegalisib vs tersolisib after SABCS 2026: efficacy, baseline and safety

# %% [markdown]
# *60 of the 73 cells that ran are not in this notebook (3 failed).*

# %% [markdown]
# Claude wrote this code. Read it before you run it.
#
# - Made with `Python 3.13.18`, `matplotlib 3.11.2`, `numpy 2.5.3`, `pandas 3.0.5`, `pillow 13.0.0.post1`, `scipy 1.18.1`

# %% [markdown]
# *Prepared 8 December 2026. It checks a broker email which claimed that Relay's triplet has almost twice tersolisib's confirmed response rate (38% vs 21%; 44% vs 26% counting unconfirmed), that tersolisib's response rate "got a lot worse", and that Lilly has no safety advantage anywhere.*
#
# ## Bottom line
#
# **Efficacy.** The email's numbers are right, and they are tersolisib at its 60 mg Phase 3 dose, pooled over four cohorts: 15 confirmed and 18 total responders of 70. Against Relay's 13/34 confirmed (15/34 total), the gap is 17 to 18 points, with Fisher p = 0.098 (confirmed) and 0.074 (all responses). Across all tersolisib doses (n = 191) the gap is about 12 points (p = 0.15 and 0.24) (Figure 1).
#
# **Follow-up explains much of the gap.** The tersolisib cohorts with 3 to 4 months of follow-up (PIKALO-2 Part 1; abemaciclib) pull the pooled rate down. The most mature cohort, PIKALO-1 with palbociclib at 9.3 months, has 33% confirmed and 38% total, within about 5 points of Relay at 7.4 months (Figure 3).
#
# **"Got a lot worse" is not supported.** Counting all responses, the tersolisib triplet has stayed at 24% to 32% across three data cuts. The 21% is simply the first confirmed-only figure (Figure 4).
#
# **With fulvestrant alone, the gap is smaller:** zovegalisib 43% vs tersolisib 35% (Figure 2).
#
# **Baseline favours Relay's read.** Every patient in Relay's triplet had a prior CDK4/6 inhibitor (tersolisib 63%), 29% had chemotherapy (8%), and the median was 2 prior lines (1) (Figure 5). Two caveats cut the other way. Atirmociclib is new to these CDK4/6-pretreated patients, whereas Lilly's partners were mostly palbociclib again. And atirmociclib raises zovegalisib exposure about 2.5-fold.
#
# **Safety is mixed, not one-sided.**
# - As triplets, Relay has fewer grade 3+ side effects (40% vs 63%, mostly neutropenia from the CDK partner). Neither has grade 3+ hyperglycemia. Tersolisib has grade 3+ ALT increases in 5% (any-grade ALT/AST 18%). Relay has not published liver enzymes for its triplet (Figure 6).
# - On PI3K class effects, tersolisib has less hyperglycemia than zovegalisib's Phase 3 doublet (19% vs 43%; grade 3+ 0% vs 8%) and more stomatitis. Zovegalisib's doublet does not list ALT/AST among its common side effects (Figure 7). So the claim of no safety advantage for Lilly anywhere overstates it: hyperglycemia is a point for tersolisib.
#
# All of these are cross-trial comparisons of small single-arm cohorts with different populations, CDK partners, doses and follow-up.
#
# ## Where the numbers come from
# - **Lilly poster P5-10-15** (Brunet et al., SABCS 2026, cutoff 25 Sep 2026; https://lillyscience.lilly.com/asset/3iJCvOleugHvFVQiVVZtEb).
# - **Relay's 27 Apr 2026 triplet release.** It gives 44% (15/34) without saying whether responses were confirmed. The confirmed 13/34 is derived from the broker email's 38%.
# - **Relay's ESMO TAT 2026 deck** (doublet at the Phase 3 dose).
# - **PIKALO-1 abstracts:** Miami 2026 (cutoff Jul 2025) and ASCO 2026. The ASCO numbers come from the abstract text in search results; the ASCO page itself could not be opened.
#
# The broker email itself is not reproduced here.
#
# ## Running this notebook elsewhere
# Keep `fonts/` (Roboto Condensed, Merriweather; OFL) and `screenshots/` next to the notebook. The layout-check helpers come from the Claude Science plugin and will not load on another machine; the charts still draw, but without the automatic check.

# %% [markdown]
# ## 0. Settings and chart style
# Project brand style: Velvet Plum for zovegalisib and Stone Gold for the competitor, the same pairing used for zovegalisib vs alpelisib. Chart text is Roboto Condensed in medium grey, with light gridlines and no top or right frame. Charts are 6.5 x 3.7 in, with 7 pt ticks, legends and notes and 8 pt axis titles. There is no title inside a chart; each chart prints a caption ('Figure N. Finding. Legend') and a 'Source:' line under it. Estimates are drawn as a dot with an 80% bar and a 95% line. Chart files are saved at 600 dpi to `figures_main/`, and screenshots are shown at their own pixel resolution.

# %%
import glob as _glob, os, pathlib
_plugins = os.environ.get("CS_PLUGINS") or (os.environ["CS_WORKDIR"].rpartition("/claude-science-work/")[0] if os.environ.get("CS_WORKDIR") else os.environ.get("HOME", "")) + "/.claude/plugins/synced/*"
try:
    _helper_files = [f for g in ("", "~g*") for f in _glob.glob(_plugins + "/claude-science" + g + "/skills/sci-core-figure-style/kernel.py") if os.path.isfile(f) and os.access(f, os.R_OK) and (_plugins == os.environ.get("CS_PLUGINS") or os.name == "posix" and all(not s.st_mode & (0o22 if s.st_gid else 2) and s.st_uid in (0, os.getuid()) for s in map(os.stat, [f, *list(pathlib.Path(f).parents)[:8]])))]
    exec(pathlib.Path(max(_helper_files, key=os.path.getctime) if len({f.rpartition("/claude-science")[0] for f in _helper_files}) == 1 else "/helpers-not-found").read_text(encoding="utf-8"))
except OSError:
    print("figure helpers not loaded")
    apply_figure_style = lambda **k: None
    set_frame = panel_letter = goodness_arrow = lambda *a, **k: None
    panel_crops = lambda *a, **k: {}
    render_check = lambda *a, **k: dict.fromkeys(("overlaps", "outside", "cut", "small", "on_data"), ())
import matplotlib.pyplot as plt                                      # charts
from matplotlib import font_manager                                  # to load the project's fonts
from PIL import Image                                                # to read screenshots and saved charts
from scipy.stats import beta                                         # for exact intervals

# ---- Fonts: Roboto Condensed for chart text (project style), shipped in fonts/ ----
for _ttf in pathlib.Path("fonts").glob("*.ttf"):                     # every font file in fonts/
    font_manager.fontManager.addfont(str(_ttf))                      # register it with matplotlib

# ---- Brand colours (project Section 0b) and their roles in this comparison ----
PLUM, PLUM_MID, PLUM_LIGHT = "#442142", "#8A6E84", "#B7A6B6"         # Velvet Plum tones: zovegalisib
GOLD_DARK, GOLD_MID, GOLD = "#7A6843", "#998453", "#B4A87D"          # Stone Gold tones: the competitor (tersolisib)
TEAL = "#3F8373"                                                     # Verdigris Teal: a third series where needed
TEXT, NOTE, BACK, GRIDC = "#000000", "#585858", "#8F8F8F", "#DDDEDF" # text, notes/axis text, background data, gridlines
COL = {"zov3": PLUM, "zov2": PLUM_MID, "ter3": GOLD_MID, "ter2": GOLD}          # marker/line colour per regimen
TXT = {"zov3": PLUM, "zov2": PLUM_MID, "ter3": GOLD_DARK, "ter2": GOLD_DARK}    # darker label colour, readable on white
FIG_W, FIG_H = 6.5, 3.7                                              # project chart size, inches
SAVE_DPI, SCREEN_DPI = 600, 200                                      # high resolution: chart files at 600 dpi, notebook at 200
FIG_DIR = pathlib.Path("figures_main"); FIG_DIR.mkdir(exist_ok=True) # one folder for this notebook's charts
SHOTS = pathlib.Path("screenshots")                                  # source screenshots
scratch = pathlib.Path(os.environ.get("CS_WORKDIR", ".")) / ".cache"; scratch.mkdir(exist_ok=True)  # working pictures for checks

def style():
    """Apply the project's chart style: 8 pt axis titles, 7 pt ticks/legends/notes, Roboto Condensed, light grid."""
    apply_figure_style(sizes=(8, 7, 7))                              # size ladder and clean defaults
    plt.rcParams.update({
        "font.family": ["Roboto Condensed", "DejaVu Sans"],          # project font, DejaVu for missing glyphs
        "axes.labelcolor": NOTE, "xtick.color": NOTE, "ytick.color": NOTE,   # axis text in medium grey
        "axes.edgecolor": BACK, "axes.spines.top": False, "axes.spines.right": False,  # no top or right frame
        "axes.grid": True, "grid.color": GRIDC, "grid.linewidth": 0.6,  # light gridlines
        "axes.axisbelow": True, "figure.dpi": SCREEN_DPI, "savefig.dpi": SAVE_DPI,  # grid behind data; resolution
    })

def show_plot(fig, name, legend, source, final_w=FIG_W):
    """Save a chart to figures_main/ at 600 dpi, run the layout check, and print its caption and source line."""
    path = FIG_DIR / f"{name}.png"                                   # file name by figure number
    fig.savefig(path, dpi=SAVE_DPI)                                  # save at high resolution
    found = render_check(fig, final_width_in=final_w, min_pt=7)      # text overlaps, cut-offs, text under 7 pt
    findings = {k: v for k, v in found.items() if v}                 # keep only problems found
    w_px, h_px = Image.open(path).size                               # pixel size of the saved file
    print(f"[saved {path.name}: {w_px} x {h_px} px at {SAVE_DPI} dpi = {w_px / SAVE_DPI:.2f} in wide; layout check: {findings or 'nothing found'}]")
    for stale in (*scratch.glob("whole.png"), *scratch.glob("crop_*.png")):
        stale.unlink(missing_ok=True)                                # remove an earlier check picture
    im = Image.open(path); px = round(final_w * 100)                 # picture at its final width for a look
    im.resize((px, round(im.height * px / im.width))).save(scratch / "whole.png")
    print(f"\n{legend}\n\nSource: {source}")                         # caption under the chart, as copyable text

def show_source(name, source, width_in=7.0):
    """Show one source screenshot at its own resolution (no up- or down-sampling), captioned 'Source. ...'."""
    im = Image.open(SHOTS / name).convert("RGB")                     # the saved screenshot
    dpi = im.width / width_in                                        # one screen pixel per image pixel
    fig = plt.figure(figsize=(width_in, im.height / dpi), dpi=dpi)   # figure exactly the image's size
    ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(im, interpolation="none"); ax.axis("off")   # picture only
    plt.rcParams["savefig.dpi"] = "figure"                           # the notebook copy keeps the native pixels
    print(f"Source. {source}  [{im.width} x {im.height} px]")        # caption line with the file's resolution
    return fig

def ci(x, n, level=0.95):
    """Exact (Clopper-Pearson) interval for x responders of n at the given level, in %."""
    a = 1 - level                                                    # two-sided tail
    lo = 0.0 if x == 0 else beta.ppf(a / 2, x, n - x + 1)            # lower end
    hi = 1.0 if x == n else beta.ppf(1 - a / 2, x + 1, n - x)        # upper end
    return 100 * lo, 100 * hi

style()
print("fonts in use:", sorted({f.name for f in font_manager.fontManager.ttflist if f.name in ("Roboto Condensed", "Merriweather Black")}),
      "| chart files saved at", SAVE_DPI, "dpi")

# %% [markdown]
# ## 1. Source numbers
# Every number used below, typed in with its source. Tersolisib triplet response rates are by cohort from the poster's Figure 4. There, ORR counts confirmed and unconfirmed responses; the unconfirmed counts come from its footnotes, so confirmed = responders minus unconfirmed. The head-to-head table gives Fisher exact tests against Relay's triplet. Baseline and safety tables follow.

# %%
import os, pathlib
import numpy as np, pandas as pd
from scipy.stats import beta, fisher_exact
pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 70)

def cp_ci(x, n, a=0.05):
    """Exact (Clopper-Pearson) 95% interval for x responders of n, in %."""
    lo = 0.0 if x == 0 else beta.ppf(a / 2, x, n - x + 1)
    hi = 1.0 if x == n else beta.ppf(1 - a / 2, x + 1, n - x)
    return 100 * lo, 100 * hi

SRCS = {
    "email":   "Guggenheim email shared in chat (8 Dec 2026)",
    "relayPR": "Relay press release, 27 Apr 2026 (cutoff 13 Apr 2026)",
    "esmo":    "Varkaris, ESMO TAT 2026 deck, slides 6/8/10 (cutoff 13 Jan 2026)",
    "relay25": "Relay press release, ASCO 2025",
    "asco26":  "PIKALO-1, ASCO 2026 abstract 1072",
    "miami26": "PIKALO-1, Miami 2026 abstract 98 (cutoff 8 Jul 2025)",
    "poster":  "Brunet et al., SABCS 2026 poster P5-10-15 (cutoff 25 Sep 2026)",
}

# ================= EFFICACY =================
# Relay triplet (zovegalisib + atirmociclib + fulvestrant): 15/34 responders (release); 38% confirmed per the email -> 13/34.
REL = {"confirmed": (13, 34), "incl. unconfirmed": (15, 34)}
REL_FU = 7.4  # median follow-up, months (release)

# Tersolisib + ET + CDK4/6i by cohort, poster Figure 4 (poster ORR counts confirmed + unconfirmed; uPR from footnotes)
coh = pd.DataFrame([
    ("PIKALO-1 palbociclib", "60 mg",     21,  8, 1,  9.3),
    ("PIKALO-2 palbociclib", "60 mg",     11,  1, 0,  3.1),
    ("PIKALO-1 ribociclib",  "60 mg",     15,  5, 1,  6.5),
    ("PIKALO-1 abemaciclib", "60 mg",     23,  4, 1,  3.9),
    ("PIKALO-1 palbociclib", "all doses", 67, 25, 2, 10.6),
    ("PIKALO-2 palbociclib", "all doses", 19,  2, 1,  3.3),
    ("PIKALO-1 ribociclib",  "all doses", 44, 15, 2,  6.4),
    ("PIKALO-1 abemaciclib", "all doses", 61, 20, 8,  4.2),
], columns=["cohort", "dose", "n", "resp", "uPR", "fu_mo"])
coh["confirmed"] = coh.resp - coh.uPR
coh["orr_all"] = (100 * coh.resp / coh.n).round(1); coh["orr_conf"] = (100 * coh.confirmed / coh.n).round(1)
pool = coh.groupby("dose")[["n", "resp", "uPR", "confirmed"]].sum()
pool["orr_all"] = (100 * pool.resp / pool.n).round(1); pool["orr_conf"] = (100 * pool.confirmed / pool.n).round(1)

rows = []
for basis, (rx, rn) in REL.items():
    for dose in ("60 mg", "all doses"):
        tx = int(pool.loc[dose, "confirmed" if basis == "confirmed" else "resp"]); tn = int(pool.loc[dose, "n"])
        p = fisher_exact([[rx, rn - rx], [tx, tn - tx]])[1]
        rows.append((basis, dose, f"{rx}/{rn}", round(100 * rx / rn, 1), f"{tx}/{tn}", round(100 * tx / tn, 1),
                     round(100 * rx / rn - 100 * tx / tn, 1), round(p, 3)))
h2h = pd.DataFrame(rows, columns=["basis", "tersolisib dose", "Relay", "Relay %", "tersolisib", "terso %", "gap, pts", "Fisher p"])

# Doublets with fulvestrant alone (cleaner read on the PI3K drug itself)
dbl = pd.DataFrame([
    ("Zovegalisib 400 mg BID fed + fulv", "Jan 2026", "confirmed", 15, 35, "esmo"),
    ("Zovegalisib 600 mg BID fasted + fulv", "ASCO 2025", "confirmed", 12, 31, "relay25"),
    ("Tersolisib + fulv", "ASCO 2026", "as reported", 11, 31, "asco26"),
    ("Tersolisib + fulv", "Jul 2025", "incl. 2 unconfirmed", 7, 25, "miami26"),
], columns=["regimen", "cut", "basis", "x", "n", "source"])
dbl["orr"] = (100 * dbl.x / dbl.n).round(1)

# Tersolisib triplet ORR across data cuts (all responses unless stated)
cuts = pd.DataFrame([
    ("Miami '26 (cut Jul '25)", 4, 17, "all doses, incl. unconfirmed"),
    ("ASCO '26", 13, 48, "all doses, as reported"),
    ("SABCS '26, 60 mg", 18, 70, "incl. unconfirmed"),
    ("SABCS '26, all doses", 62, 191, "incl. unconfirmed"),
], columns=["cut", "x", "n", "basis"])

# ================= BASELINE =================
# Tersolisib triplet at 60 mg, poster Table 1 by partner (n = 50 palbo, 23 ribo, 36 abema); pooled by weighting each partner's % by its n.
tw = np.array([50, 23, 36])
def wavg(p): return round(float(np.dot(p, tw) / tw.sum()), 1)
base = pd.DataFrame({
    "Zovega triplet (n=62)": {"Median prior lines": 2, "Prior CDK4/6i, %": 100, "Prior SERD, %": np.nan, "Prior chemo, %": 29,
                              "Visceral mets, %": 63, "Pre-DM or DM, %": 47, "3+ prior lines, %": 21, "Median age, y": np.nan},
    "Tersolisib triplet 60 mg (n=109)": {"Median prior lines": 1, "Prior CDK4/6i, %": wavg([52, 70, 75]), "Prior SERD, %": wavg([36, 30, 36]),
                              "Prior chemo, %": wavg([6, 13, 8]), "Visceral mets, %": wavg([58, 75, 53]),
                              "Pre-DM or DM, %": wavg([36 + 24, 35 + 9, 28 + 17]), "3+ prior lines, %": 0, "Median age, y": "57-64"},
    "Zovega doublet 400 fed (n=60)": {"Median prior lines": np.nan, "Prior CDK4/6i, %": 98.3, "Prior SERD, %": 43.3, "Prior chemo, %": 18.3,
                              "Visceral mets, %": 71.7, "Pre-DM or DM, %": 48.3, "3+ prior lines, %": np.nan, "Median age, y": 60},
})
base_notes = {
    "Zovega triplet (n=62)": SRCS["relayPR"] + "; 'pre-diabetic' as Relay defines it",
    "Tersolisib triplet 60 mg (n=109)": SRCS["poster"] + "; eligibility allowed <=2 prior lines and CDK4/6i-naive patients",
    "Zovega doublet 400 fed (n=60)": SRCS["esmo"] + "; pre-DM = BMI>=30 or HbA1c>=5.7%; chemo = chemo/ADC; 2+ prior lines 36.7%",
}

# ================= SAFETY =================
# Triplet regimens, regimen level (%). Relay: treatment-related, n=62. Tersolisib 60 mg: treatment-related, N=109 (poster text box).
tol = pd.DataFrame({
    "Zovega triplet (n=62)":            {"Grade 3+ related AEs": 40, "Grade 3+ hyperglycemia": 0, "Grade 3+ ALT increased": np.nan,
                                          "Dose reduced (PI3Ki)": 10, "Discontinued (PI3Ki)": 3},
    "Tersolisib triplet 60 mg (N=109)": {"Grade 3+ related AEs": 63, "Grade 3+ hyperglycemia": 0, "Grade 3+ ALT increased": 5,
                                          "Dose reduced (PI3Ki)": 6, "Discontinued (PI3Ki)": round(100 / 109, 1)},
})
# PI3K class effects, any grade (%). Zovegalisib DOUBLET treatment-related AEs (n=60, ESMO slide 10; ALT/AST not among those >=15%).
# Tersolisib TRIPLET 60 mg all-cause TEAEs pooled over partners from poster Table 2 counts (n=109).
t60 = {"Hyperglycemia": 10 + 6 + 5, "Diarrhea": 16 + 7 + 30, "Stomatitis": 14 + 3 + 2, "Rash": 3 + 3 + 4,
       "ALT/AST increased": 9 + 5 + 6, "Neutropenia": 45 + 17 + 16}
cls = pd.DataFrame({
    "Zovega doublet, related (n=60)": {"Hyperglycemia": 43, "Diarrhea": 57, "Stomatitis": 8, "Rash": 8, "ALT/AST increased": np.nan, "Neutropenia": np.nan},
    "Tersolisib triplet 60 mg, all-cause (n=109)": {k: round(100 * v / 109, 1) for k, v in t60.items()},
})
cls_g3 = pd.DataFrame({
    "Zovega doublet, related (n=60)": {"Hyperglycemia": 8, "Diarrhea": 3, "Stomatitis": 0, "Rash": 2, "ALT/AST increased": np.nan, "Neutropenia": np.nan},
    "Tersolisib triplet 60 mg, all-cause (n=109)": {"Hyperglycemia": 0, "Diarrhea": round(100 * 4 / 109, 1), "Stomatitis": 0, "Rash": 0,
                                                    "ALT/AST increased": round(100 * (1 + 2 + 2) / 109, 1), "Neutropenia": round(100 * (35 + 16 + 10) / 109, 1)},
})
# ALT/AST increased by CDK4/6i partner, tersolisib 60 mg (any grade / grade >=3, %): palbo 18/2, ribo 22/9, abema 17/6

print("Tersolisib triplet ORR by cohort (poster Fig 4):"); print(coh.to_string(index=False))
print("\nPooled:"); print(pool.to_string())
print("\nRelay triplet vs tersolisib triplet:"); print(h2h.to_string(index=False))
print("\nDoublets:"); print(dbl.to_string(index=False))
print("\nBaseline:"); print(base.to_string())
print("\nTriplet tolerability, %:"); print(tol.to_string())
print("\nClass effects, any grade %:"); print(cls.to_string()); print("\nGrade >=3 %:"); print(cls_g3.to_string())

# %% [markdown]
# ## 2. Source screenshots
# Lilly's SABCS listing; Relay's triplet release; Relay's ESMO TAT 2026 slides; the Lilly SABCS 2026 poster; and the earlier PIKALO-1 abstract.

# %%
plt.close("all")                                                     # start with no open pictures
show_source("lilly_sabcs2026_pr.png", "Lilly press release, 23 Nov 2026 (BioSpace copy): SABCS 2026 tersolisib triplet poster P5-10-15, Friday 11 Dec.", 5.5)
show_source("relay_triplet_pr2.png", "Relay Therapeutics press release, 27 Apr 2026 (Investing News copy): triplet baseline, safety and response rate.", 5.5)

# %% [markdown]
# #### `Sources 2: Relay ESMO TAT 2026 slides (zovegalisib + fulvestrant baseline, response, side effects)`

# %%
plt.close("all")                                                     # start with no open pictures
show_source("relay_esmo_tat_slide6_baseline.png", "Varkaris et al., ESMO TAT 2026, slide 6: zovegalisib + fulvestrant baseline (400 mg BID fed, n = 60).")
show_source("relay_esmo_tat_slide8_orr.png", "Varkaris et al., ESMO TAT 2026, slide 8: zovegalisib + fulvestrant confirmed response rate, 15/35.")
show_source("relay_esmo_tat_slide10_traes.png", "Varkaris et al., ESMO TAT 2026, slide 10: zovegalisib + fulvestrant drug-related side effects in 15% or more (ALT/AST not among them).")

# %% [markdown]
# #### `Sources 3: Lilly SABCS 2026 tersolisib poster (response by cohort, baseline, side effects)`

# %%
plt.close("all")                                                     # start with no open pictures
show_source("terso_sabcs26_p11_orr.png", "Brunet et al., SABCS 2026 poster P5-10-15, Figure 4: response rate by cohort and dose, with median follow-up (cutoff 25 Sep 2026; ORR includes unconfirmed).", 8.0)
show_source("terso_sabcs26_p6_baseline.png", "Brunet et al., SABCS 2026 poster P5-10-15, Table 1: patient characteristics by CDK4/6 inhibitor partner.", 8.0)
show_source("terso_sabcs26_p9_safety.png", "Brunet et al., SABCS 2026 poster P5-10-15, Table 2: side effects by CDK4/6 inhibitor partner.", 8.0)

# %% [markdown]
# #### `Sources 4: earlier tersolisib data cut (PIKALO-1, Miami 2026 abstract)`

# %%
plt.close("all")                                                     # start with no open pictures
show_source("terso_miami2026.png", "PIKALO-1, Miami Breast Cancer Conference 2026, abstract 98 (CancerNetwork): all 121 patients, cutoff 8 Jul 2025.", 6.0)
show_source("terso_miami2026_table.png", "Same abstract, efficacy table: triplet 4/17 responders, all 4 unconfirmed at the time.", 6.5)

# %% [markdown]
# ## 3. Efficacy
# ### 3a. Triplets head to head
# This tests the email's claim directly. It uses the poster's real denominators and shows both confirmed and all responses, plus the single most mature tersolisib cohort.

# %%
# Chart: dot and range (project style for estimates): dot = ORR, thick bar = 80% interval, thin line = 95% interval.
# Why: each row is one estimate with its uncertainty; alternatives would be bars (hide the uncertainty) or a table.
style()                                                              # project style
# Methods: fig1_triplet_orr.png
# 1. Relay triplet: 15/34 responders (27 Apr 2026 release); 38% of the 34 confirmed per the Guggenheim email, i.e. 13.
# 2. Tersolisib triplet: responders summed over the SABCS 2026 poster's four cohorts (Figure 4, cutoff 25 Sep 2026), at 60 mg and at all doses; confirmed = responders minus the unconfirmed responses in the poster's footnotes.
# 3. Last row: the single most mature tersolisib cohort (PIKALO-1 with palbociclib, 60 mg, median follow-up 9.3 months).
# 4. Intervals are exact (Clopper-Pearson) 80% (thick) and 95% (thin) intervals; p-values in the caption are two-sided Fisher exact tests against Relay.
P1P = coh[(coh.cohort == "PIKALO-1 palbociclib") & (coh.dose == "60 mg")].iloc[0]   # most mature tersolisib cohort
rows = [  # label, responders, n, colour key, confirmed?
    ("Zovegalisib + atirmociclib + fulv\nconfirmed (13/34)", 13, 34, "zov3", True),
    ("Zovegalisib + atirmociclib + fulv\nall responses (15/34)", 15, 34, "zov3", False),
    ("Tersolisib 60 mg + ET + CDK4/6i\nconfirmed (15/70)", 15, 70, "ter3", True),
    ("Tersolisib 60 mg + ET + CDK4/6i\nall responses (18/70)", 18, 70, "ter3", False),
    ("Tersolisib, all doses\nconfirmed (49/191)", 49, 191, "ter3", True),
    ("Tersolisib, all doses\nall responses (62/191)", 62, 191, "ter3", False),
    (f"Tersolisib 60 mg + palbo, PIKALO-1\nconfirmed ({P1P.confirmed}/{P1P.n})", int(P1P.confirmed), int(P1P.n), "ter3", True),
]
fig, ax = plt.subplots(figsize=(5.15, 4.1))                          # width chosen so the saved chart fits 6.5 in with labels
for i, (lab, x, n, ck, conf) in enumerate(rows):
    y = len(rows) - 1 - i                                            # first row at the top
    pct = 100 * x / n                                                # the ORR
    lo95, hi95 = ci(x, n, 0.95); lo80, hi80 = ci(x, n, 0.80)         # 95% and 80% exact intervals
    ax.plot([lo95, hi95], [y, y], color=COL[ck], lw=1.0, solid_capstyle="butt")   # thin line: 95%
    ax.plot([lo80, hi80], [y, y], color=COL[ck], lw=4.0, solid_capstyle="butt")   # thick bar: 80%
    ax.plot(pct, y, "o", ms=7, mec=COL[ck], mfc=COL[ck] if conf else "white", mew=1.6, zorder=3)  # the ORR
    ax.text(hi95 + 1.2, y, f"{pct:.0f}%", va="center", fontsize=7, color=TXT[ck])  # direct value label
ax.axhline(0.5, color=BACK, lw=0.8, ls="--")                         # separates the single cohort from pooled rows
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows][::-1])
for t, r in zip(ax.get_yticklabels(), rows[::-1]):
    t.set_color(TXT[r[3]])                                           # row labels in their regimen colour
ax.set_xlim(0, 75); ax.set_ylim(-0.6, len(rows) - 0.4)
ax.grid(axis="y", visible=False)                                     # vertical gridlines only
ax.set_xlabel("Objective response rate, %")
ax.plot([], [], "o", mfc=NOTE, mec=NOTE, label="confirmed"); ax.plot([], [], "o", mfc="white", mec=NOTE, label="all responses")
ax.legend(loc="upper left", fontsize=7, handlelength=1)
p = dict(zip(zip(h2h.basis, h2h["tersolisib dose"]), h2h["Fisher p"]))  # Fisher p-values from the source table
assert (p[("confirmed", "60 mg")], p[("incl. unconfirmed", "60 mg")]) == (0.098, 0.074)  # numbers quoted in the caption
legend = (f"**Figure 1. Pooled, the zovegalisib triplet's response rate is 12 to 18 points above tersolisib's, but no comparison "
          f"reaches p < 0.05, and tersolisib's most mature cohort is 5 points behind.** Each dot is an objective response rate "
          f"(ORR); the thick bar is its exact 80% interval and the thin line its exact 95% interval. Filled dots count confirmed "
          f"responses only; open dots also count unconfirmed responses. Plum: zovegalisib + atirmociclib + fulvestrant "
          f"(n = 34 evaluable, median follow-up 7.4 months). Gold: tersolisib + endocrine therapy + a CDK4/6 inhibitor, pooled "
          f"over its four cohorts at the 60 mg Phase 3 dose (n = 70) and at all doses 20 to 100 mg (n = 191); below the dashed "
          f"line, the single most mature cohort (PIKALO-1 with palbociclib at 60 mg, n = 21, median follow-up 9.3 months). "
          f"Fisher exact p against Relay: confirmed {p[('confirmed', '60 mg')]:.3f} (60 mg) and {p[('confirmed', 'all doses')]:.3f} "
          f"(all doses); all responses {p[('incl. unconfirmed', '60 mg')]:.3f} and {p[('incl. unconfirmed', 'all doses')]:.3f}.")
show_plot(fig, "fig1_triplet_orr", legend,
          "Relay press release, 27 Apr 2026 (15/34); Guggenheim email, 8 Dec 2026 (38% confirmed); Brunet et al., SABCS 2026 poster P5-10-15, Figure 4 and footnotes.")
plt.close(fig)

# %% [markdown]
# ### 3b. Doublets: the PI3K drug without a CDK partner
# The triplets differ in their CDK partner: atirmociclib vs mostly palbociclib. The fulvestrant doublets are the cleaner read on the two PI3K inhibitors themselves.

# %%
# Chart: dot and range, as Figure 1. Why: the doublets (PI3K inhibitor + fulvestrant, no CDK partner) isolate the PI3K drug.
style()                                                              # project style
# Methods: fig2_doublet_orr.png
# 1. Zovegalisib + fulvestrant: confirmed responders at 400 mg BID fed (Varkaris, ESMO TAT 2026, slide 8: 15/35) and 600 mg BID fasted (Relay ASCO 2025 release: 12/31).
# 2. Tersolisib + fulvestrant: responders in the PIKALO-1 abstracts (ASCO 2026: 11/31, confirmation not stated; Miami 2026, cutoff Jul 2025: 7/25 incl. 2 unconfirmed).
# 3. Intervals are exact (Clopper-Pearson) 80% (thick) and 95% (thin) intervals.
rows2 = [(f"{r.regimen}\n{r.basis} ({r.x}/{r.n}, {r.cut})", r.x, r.n, "zov2" if r.regimen.startswith("Zov") else "ter2",
          r.basis == "confirmed") for r in dbl.itertuples()]
fig, ax = plt.subplots(figsize=(5.15, 2.9))                          # four rows
for i, (lab, x, n, ck, conf) in enumerate(rows2):
    y = len(rows2) - 1 - i                                           # first row at the top
    pct = 100 * x / n                                                # the ORR
    lo95, hi95 = ci(x, n, 0.95); lo80, hi80 = ci(x, n, 0.80)         # 95% and 80% exact intervals
    ax.plot([lo95, hi95], [y, y], color=COL[ck], lw=1.0, solid_capstyle="butt")   # thin line: 95%
    ax.plot([lo80, hi80], [y, y], color=COL[ck], lw=4.0, solid_capstyle="butt")   # thick bar: 80%
    ax.plot(pct, y, "o", ms=7, mec=COL[ck], mfc=COL[ck] if conf else "white", mew=1.6, zorder=3)  # the ORR
    ax.text(hi95 + 1.2, y, f"{pct:.0f}%", va="center", fontsize=7, color=TXT[ck])  # direct value label
ax.set_yticks(range(len(rows2))); ax.set_yticklabels([r[0] for r in rows2][::-1])
for t, r in zip(ax.get_yticklabels(), rows2[::-1]):
    t.set_color(TXT[r[3]])                                           # row labels in their regimen colour
ax.set_xlim(0, 80); ax.set_ylim(-0.6, len(rows2) - 0.4)
ax.grid(axis="y", visible=False)                                     # vertical gridlines only
ax.set_xlabel("Objective response rate, %")
ax.plot([], [], "o", mfc=NOTE, mec=NOTE, label="confirmed"); ax.plot([], [], "o", mfc="white", mec=NOTE, label="incl. unconfirmed\nor not stated")
ax.legend(loc="lower right", fontsize=7, handlelength=1)
gap = round(dbl.orr.iloc[0] - dbl.orr.iloc[2], 1)                    # latest zovegalisib minus latest tersolisib
assert gap == 7.4                                                    # number quoted in the caption
legend = (f"**Figure 2. With fulvestrant alone, zovegalisib's response rate is about {gap:.0f} points above tersolisib's, "
          f"a smaller gap than the 12 to 18 points between the triplets.** Dots, thick bars and thin lines as in Figure 1 (ORR, "
          f"exact 80% and 95% intervals). Light plum: zovegalisib + fulvestrant at the Phase 3 dose (400 mg twice daily with food, "
          f"n = 35, confirmed) and at 600 mg twice daily fasted (n = 31, confirmed); both in patients who had a CDK4/6 inhibitor "
          f"before. Light gold: tersolisib + fulvestrant (n = 31 at ASCO 2026, confirmation not stated; n = 25 at the July 2025 "
          f"cutoff, including 2 unconfirmed responses). The comparison is across trials with different populations and follow-up.")
show_plot(fig, "fig2_doublet_orr", legend,
          "Varkaris et al., ESMO TAT 2026, slide 8; Relay press release, ASCO 2025; PIKALO-1, ASCO 2026 abstract 1072 (efficacy table); PIKALO-1, Miami Breast Cancer Conference 2026 abstract 98 (Table).")
plt.close(fig)

# %% [markdown]
# ### 3c. Follow-up
# Responses accrue with time, and confirmation needs a second scan. Cohorts with short follow-up therefore pull a pooled rate down.

# %%
# Chart: scatter of ORR against median follow-up, one point pair per cohort (filled = confirmed, open = all responses).
# Why: responses accrue with time, so cohorts with short follow-up drag a pooled rate down; a table would hide the trend.
style()                                                              # project style
# Methods: fig3_orr_vs_followup.png
# 1. Each tersolisib 60 mg triplet cohort from the SABCS 2026 poster (Figure 4, cutoff 25 Sep 2026) is placed at its median follow-up; open circles count all responses, filled circles confirmed only (responders minus the unconfirmed in the poster's footnotes).
# 2. Relay's triplet (27 Apr 2026 release; 38% confirmed per the Guggenheim email) is placed at its 7.4-month median follow-up.
c60 = coh[coh.dose == "60 mg"]                                       # Phase 3 dose cohorts
short = {"PIKALO-1 palbociclib": "PIKALO-1 palbo", "PIKALO-2 palbociclib": "PIKALO-2 palbo",
         "PIKALO-1 ribociclib": "PIKALO-1 ribo", "PIKALO-1 abemaciclib": "PIKALO-1 abema"}   # short cohort names
lab_pos = {"PIKALO-1 palbociclib": (0.2, -1.5, "top"), "PIKALO-2 palbociclib": (0.2, -2.0, "top"),
           "PIKALO-1 ribociclib": (0.2, -1.5, "top"), "PIKALO-1 abemaciclib": (0.25, 0.0, "center")}  # label offsets
fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))                       # project chart size
for r in c60.itertuples():
    dx, dy, va = lab_pos[r.cohort]
    ax.plot([r.fu_mo, r.fu_mo], [r.orr_conf, r.orr_all], color=COL["ter3"], lw=1.2, zorder=1)          # link the pair
    ax.plot(r.fu_mo, r.orr_all, "o", ms=7, mec=COL["ter3"], mfc="white", mew=1.6, zorder=3)            # all responses
    ax.plot(r.fu_mo, r.orr_conf, "o", ms=7, mec=COL["ter3"], mfc=COL["ter3"], mew=1.6, zorder=3)       # confirmed
    ax.text(r.fu_mo + dx, r.orr_conf + dy, f"{short[r.cohort]}\nn = {r.n}", fontsize=7, color=TXT["ter3"], va=va)
rx = [100 * v[0] / v[1] for v in REL.values()]                       # Relay confirmed and all-response ORR
ax.plot([REL_FU, REL_FU], rx, color=COL["zov3"], lw=1.2, zorder=1)
ax.plot(REL_FU, rx[1], "o", ms=7, mec=COL["zov3"], mfc="white", mew=1.6, zorder=3)
ax.plot(REL_FU, rx[0], "o", ms=7, mec=COL["zov3"], mfc=COL["zov3"], mew=1.6, zorder=3)
ax.text(REL_FU - 0.2, rx[1] + 2, "Zovegalisib triplet\nn = 34", fontsize=7, color=TXT["zov3"], ha="right", va="bottom")
ax.plot([], [], "o", mfc=NOTE, mec=NOTE, label="confirmed"); ax.plot([], [], "o", mfc="white", mec=NOTE, label="all responses")
ax.legend(loc="upper left", fontsize=7, handlelength=1)
ax.set_xlim(2, 11); ax.set_ylim(0, 60)
ax.set_xlabel("Median follow-up, months"); ax.set_ylabel("Objective response rate, %")
assert list(c60.sort_values("fu_mo").orr_conf) == sorted(c60.orr_conf)   # rate rises with follow-up, as the caption says
legend = ("**Figure 3. Tersolisib cohorts with longer follow-up have higher response rates; the most mature one is within about "
          "5 points of the zovegalisib triplet.** Each pair of circles is one cohort: the open circle counts all responses, the "
          "filled circle confirmed responses only, and the line joins them. Gold: the four tersolisib 60 mg triplet cohorts "
          "(PIKALO-1 with palbociclib, ribociclib or abemaciclib; PIKALO-2 Part 1 with palbociclib), n = evaluable patients. "
          "Plum: zovegalisib + atirmociclib + fulvestrant (n = 34). The x-axis is each cohort's median follow-up; Relay gives "
          "median follow-up of the whole triplet group (7.4 months).")
show_plot(fig, "fig3_orr_vs_followup", legend,
          "Brunet et al., SABCS 2026 poster P5-10-15, Figure 4 table and footnotes; Relay press release, 27 Apr 2026; Guggenheim email, 8 Dec 2026.")
plt.close(fig)

# %% [markdown]
# ### 3d. Did tersolisib's response rate get worse?
# The same measure (all responses) at each data cut that published counts.

# %%
# Chart: dot and range per data cut (project style); dashed labelled reference lines for Relay's triplet.
# Why: answers whether tersolisib's ORR "got worse"; a line chart would wrongly imply the same patients over time.
style()                                                              # project style
# Methods: fig4_terso_orr_by_cut.png
# 1. Tersolisib triplet ORR counting all responses at each data cut that published counts: Miami 2026 abstract (cutoff Jul 2025, all doses), ASCO 2026 abstract (all doses, confirmation not stated), SABCS 2026 poster at 60 mg and at all doses (cutoff 25 Sep 2026).
# 2. Dots are the ORR; thick bars exact 80% and thin lines exact 95% (Clopper-Pearson) intervals.
# 3. Dashed lines: Relay's triplet ORR, 44% all responses (15/34) and 38% confirmed (13/34, per the Guggenheim email).
fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))                       # project chart size
labels = ["Miami 2026\n(cutoff Jul 2025)", "ASCO 2026", "SABCS 2026\n60 mg", "SABCS 2026\nall doses"]   # x categories
for i, r in enumerate(cuts.itertuples()):
    pct = 100 * r.x / r.n                                            # the ORR
    lo95, hi95 = ci(r.x, r.n, 0.95); lo80, hi80 = ci(r.x, r.n, 0.80) # exact intervals
    ax.plot([i, i], [lo95, hi95], color=COL["ter3"], lw=1.0)         # thin line: 95%
    ax.plot([i, i], [lo80, hi80], color=COL["ter3"], lw=4.0, solid_capstyle="butt")  # thick bar: 80%
    ax.plot(i, pct, "o", ms=7, mec=COL["ter3"], mfc="white", mew=1.6, zorder=3)      # ORR (all responses)
    ax.text(i + 0.08, pct, f"{pct:.0f}%  ({r.x}/{r.n})", fontsize=7, color=TXT["ter3"], va="center")  # value label
for v, lab in [(44.1, "Zovegalisib triplet, all responses 44%"), (38.2, "Zovegalisib triplet, confirmed 38%")]:
    ax.axhline(v, color=PLUM, lw=0.9, ls="--")                       # dashed reference line
    ax.text(1.12, v + 0.8, lab, fontsize=7, color=PLUM, ha="left", va="bottom")  # its label, in clear space
ax.set_xticks(range(len(cuts))); ax.set_xticklabels(labels)
ax.set_xlim(-0.4, 3.6); ax.set_ylim(0, 60)
ax.grid(axis="x", visible=False)                                     # horizontal gridlines only
ax.set_ylabel("Tersolisib triplet ORR, % (all responses)")
assert [round(100 * r.x / r.n) for r in cuts.itertuples()] == [24, 27, 26, 32]   # values quoted in the caption
legend = ("**Figure 4. Counting all responses, the tersolisib triplet's response rate has stayed at 24% to 32% across data cuts; "
          "the 21% in the email counts confirmed responses only.** Each dot is the objective response rate counting confirmed "
          "and unconfirmed responses (ASCO 2026 did not say); the thick bar is the exact 80% interval and the thin line the exact "
          "95% interval; responders/evaluable patients in brackets. The first two cuts pool all doses (20 to 100 mg); SABCS 2026 is "
          "shown at the 60 mg Phase 3 dose and at all doses. Dashed plum lines: the zovegalisib + atirmociclib + fulvestrant "
          "triplet (n = 34), counting all responses (44%) and confirmed only (38%).")
show_plot(fig, "fig4_terso_orr_by_cut", legend,
          "PIKALO-1, Miami Breast Cancer Conference 2026 abstract 98 (Table); PIKALO-1, ASCO 2026 abstract 1072; Brunet et al., SABCS 2026 poster P5-10-15, Figure 4; Relay press release, 27 Apr 2026; Guggenheim email, 8 Dec 2026.")
plt.close(fig)

# %% [markdown]
# ## 4. Baseline characteristics
# If Relay's patients were more pretreated, its higher response rate is more impressive. Tersolisib's triplet allowed at most 2 prior lines and CDK4/6-naive patients.

# %%
# Chart: grouped horizontal bars, % of patients per characteristic, one bar per regimen; 'n.r.' where a source is silent.
# Why: shares of patients compare directly as bar lengths; a table (above) holds the same numbers.
from matplotlib.patches import Patch                                 # legend swatches
style()                                                              # project style
# Methods: fig5_baseline.png
# 1. Baseline values come from Relay's April 2026 triplet release (n=62), the tersolisib SABCS 2026 poster Table 1 (60 mg, n=109) and Relay's ESMO TAT 2026 slide 6 (zovegalisib + fulvestrant 400 mg BID fed, n=60).
# 2. Tersolisib values at 60 mg are pooled across its three CDK4/6i partners by weighting each partner's reported percentage by its n (50, 23, 36); pre-DM or DM adds prediabetes and type 2 diabetes.
# 3. Definitions differ by source: Relay's doublet counts pre-DM as BMI >= 30 or HbA1c >= 5.7%, and its 'chemo' includes ADC; tersolisib's 3+ prior lines is 0 because its eligibility allowed at most 2.
groups = [("Zovega triplet (n=62)", "Zovegalisib + atirmociclib + fulv (n = 62; median 2 prior lines)", "zov3"),
          ("Tersolisib triplet 60 mg (n=109)", "Tersolisib 60 mg + ET + CDK4/6i (n = 109; median 1 prior line)", "ter3"),
          ("Zovega doublet 400 fed (n=60)", "Zovegalisib + fulv, 400 mg BID fed (n = 60)", "zov2")]   # key, legend label, colour
chars = ["Prior CDK4/6i, %", "Prior chemo, %", "3+ prior lines, %", "Prior SERD, %", "Visceral mets, %", "Pre-DM or DM, %"]
names = {"Prior CDK4/6i, %": "Prior CDK4/6 inhibitor", "Prior chemo, %": "Prior chemotherapy", "3+ prior lines, %": "3 or more prior lines",
         "Prior SERD, %": "Prior fulvestrant or SERD", "Visceral mets, %": "Visceral metastases", "Pre-DM or DM, %": "Prediabetes or diabetes"}
fig, ax = plt.subplots(figsize=(5.4, 4.2))                           # six groups of three bars
h = 0.26                                                             # bar thickness
for gi, (key, lab, ck) in enumerate(groups):
    for ri, ch in enumerate(chars):
        y = len(chars) - 1 - ri + (1 - gi) * h                       # first group on top of each row
        v = base.loc[ch, key]
        if pd.isna(v):
            ax.text(1, y, "n.r.", fontsize=7, color=TXT[ck], va="center")          # not reported
        else:
            ax.barh(y, max(v, 0.6), height=h, color=COL[ck], edgecolor="white", linewidth=0.5)  # bar (stub if zero)
            ax.text(v + 1.5, y, f"{v:.0f}" + ("  (at most 2 lines allowed)" if v == 0 else ""), fontsize=7, color=TXT[ck], va="center")
ax.set_yticks(range(len(chars))); ax.set_yticklabels([names[c] for c in chars][::-1])
ax.set_xlim(0, 112); ax.set_ylim(-0.55, len(chars) - 0.45)
ax.grid(axis="y", visible=False)                                     # vertical gridlines only
ax.set_xlabel("% of patients")
ax.legend(handles=[Patch(color=COL[ck], label=lab) for _, lab, ck in groups], loc="upper center",
          bbox_to_anchor=(0.4, -0.13), fontsize=7, ncol=1, handlelength=1, frameon=False)   # swatch per regimen
assert (base.loc["Prior CDK4/6i, %", groups[1][0]], base.loc["Prior chemo, %", groups[1][0]]) == (63.4, 8.1)   # quoted below
legend = ("**Figure 5. Relay's triplet patients were more heavily pretreated than Lilly's: all had a prior CDK4/6 inhibitor "
          "(tersolisib 63%), 29% had chemotherapy (8%) and the median was 2 prior lines (1).** Bars show the % of patients with "
          "each characteristic; 'n.r.' marks a value the source does not report. Dark plum: zovegalisib + atirmociclib + "
          "fulvestrant triplet (n = 62). Gold: tersolisib 60 mg + endocrine therapy + a CDK4/6 inhibitor (n = 109), pooled over "
          "palbociclib, ribociclib and abemaciclib by weighting each partner's % by its n; its eligibility allowed at most 2 prior "
          "lines and CDK4/6-naive patients. Light plum, for context: zovegalisib + fulvestrant at the Phase 3 dose (n = 60), where "
          "'prediabetes' is BMI at least 30 or HbA1c at least 5.7% and 'chemotherapy' includes antibody-drug conjugates.")
show_plot(fig, "fig5_baseline", legend,
          "Relay press release, 27 Apr 2026; Brunet et al., SABCS 2026 poster P5-10-15, Table 1; Varkaris et al., ESMO TAT 2026, slide 6.")
plt.close(fig)

# %% [markdown]
# ## 5. Safety
# ### 5a. Triplets: regimen-level tolerability
# The rates both companies report for their triplets, all treatment-related.

# %%
# Chart: grouped horizontal bars of regimen-level tolerability (% of patients), 'n.r.' where Relay is silent.
# Why: five rates on one scale; the per-event table for tersolisib is in the poster screenshot (S11).
from matplotlib.patches import Patch                                 # legend swatches
style()                                                              # project style
# Methods: fig6_triplet_tolerability.png
# 1. Relay triplet (zovegalisib + atirmociclib + fulvestrant, n = 62): treatment-related rates from the 27 Apr 2026 release (grade 3+ related AEs 40%, grade 3 hyperglycemia 0%, zovegalisib reduced 6/62, stopped 2/62).
# 2. Tersolisib triplet at 60 mg (n = 109): treatment-related rates from the SABCS 2026 poster's safety text (grade 3+ 69/109, ALT increased grade 3+ 5/109, hyperglycemia none grade 3+, tersolisib reduced 7/109, stopped 1/109).
# 3. 'n.r.' marks a rate Relay does not report for the triplet.
metrics = list(tol.index)                                            # the five rates
names6 = {"Grade 3+ related AEs": "Grade 3+ related side effects", "Grade 3+ hyperglycemia": "Grade 3+ hyperglycemia",
          "Grade 3+ ALT increased": "Grade 3+ ALT increase", "Dose reduced (PI3Ki)": "PI3K inhibitor dose reduced",
          "Discontinued (PI3Ki)": "PI3K inhibitor stopped"}
grp6 = [("Zovega triplet (n=62)", "Zovegalisib + atirmociclib + fulv (n = 62)", "zov3"),
        ("Tersolisib triplet 60 mg (N=109)", "Tersolisib 60 mg + ET + CDK4/6i (n = 109)", "ter3")]
fig, ax = plt.subplots(figsize=(5.3, FIG_H))                         # project height
h = 0.36                                                             # bar thickness
for gi, (key, lab, ck) in enumerate(grp6):
    for ri, m in enumerate(metrics):
        y = len(metrics) - 1 - ri + (0.5 - gi) * h                   # Relay above, tersolisib below in each row
        v = tol.loc[m, key]
        if pd.isna(v):
            ax.text(0.8, y, "n.r.", fontsize=7, color=TXT[ck], va="center")       # not reported
        else:
            ax.barh(y, max(v, 0.4), height=h, color=COL[ck], edgecolor="white", linewidth=0.5)  # bar (stub if zero)
            ax.text(v + 1.2, y, f"{v:.0f}%" if v >= 1 or v == 0 else "<1%", fontsize=7, color=TXT[ck], va="center")
ax.set_yticks(range(len(metrics))); ax.set_yticklabels([names6[m] for m in metrics][::-1])
ax.set_xlim(0, 75); ax.set_ylim(-0.6, len(metrics) - 0.4)
ax.grid(axis="y", visible=False)                                     # vertical gridlines only
ax.set_xlabel("% of patients")
ax.legend(handles=[Patch(color=COL[ck], label=lab) for _, lab, ck in grp6], loc="lower right", fontsize=7, handlelength=1, frameon=False)
assert (tol.iloc[0, 0], tol.iloc[0, 1], tol.iloc[2, 1]) == (40, 63, 5)   # numbers quoted in the caption
legend = ("**Figure 6. As triplets, the zovegalisib regimen has fewer grade 3+ side effects (40% vs 63%, mostly neutropenia in "
          "both), neither causes grade 3+ hyperglycemia, and tersolisib has 5% grade 3+ ALT increases; Relay does not report liver "
          "enzymes for its triplet.** Bars show the % of patients; all rates are for side effects the investigators judged "
          "treatment-related; 'n.r.' = not reported. Dark plum: zovegalisib + atirmociclib + fulvestrant (n = 62, median "
          "third line, follow-up 7.4 months). Gold: tersolisib 60 mg + endocrine therapy + palbociclib, ribociclib or "
          "abemaciclib (n = 109, median second line; median exposure about 4 to 6 months). Neutropenia is mainly the CDK4/6 "
          "partner's effect: grade 3+ in 53% on tersolisib's triplets; Relay says it is the majority of its 40%, with no "
          "febrile neutropenia.")
show_plot(fig, "fig6_triplet_tolerability", legend,
          "Relay press release, 27 Apr 2026; Brunet et al., SABCS 2026 poster P5-10-15, Table 2 and safety text.")
plt.close(fig)

# %% [markdown]
# ### 5b. PI3K class side effects
# Relay has not published per-event rates for its triplet, so its Phase 3 doublet is the closest per-event comparison. Tersolisib's rates count all causes and include the CDK partner's effects, which biases the comparison against tersolisib.

# %%
# Chart: grouped horizontal bars, any grade (light) with the grade 3+ part (dark) drawn over it.
# Why: the PI3K-specific side effects are what separate the two drugs; per-event rates for Relay's triplet are not published,
# so its doublet is the closest per-event data; a table would also work.
from matplotlib.patches import Patch                                 # legend swatches
style()                                                              # project style
# Methods: fig7_class_effects.png
# 1. Zovegalisib: treatment-related side effects at 400 mg BID fed + fulvestrant (n = 60; Varkaris, ESMO TAT 2026, slide 10, grade 1-3 segments summed). ALT/AST increase is not among its side effects in 15% or more of patients, so it is drawn as a hatched outline to 15%.
# 2. Tersolisib: side effects of any cause at 60 mg + endocrine therapy + CDK4/6 inhibitor (n = 109), summed over the three partners from the SABCS 2026 poster, Table 2.
# 3. Light bars are any grade, dark bars grade 3 or higher.
ev = ["Hyperglycemia", "Diarrhea", "Stomatitis", "Rash", "ALT/AST increased"]   # PI3K class effects plus liver enzymes
grp7 = [("Zovega doublet, related (n=60)", "zov", "Zovegalisib + fulv, 400 mg BID fed (n = 60), drug-related"),
        ("Tersolisib triplet 60 mg, all-cause (n=109)", "ter", "Tersolisib 60 mg + ET + CDK4/6i (n = 109), any cause")]
shade = {"zov": (PLUM_LIGHT, PLUM, PLUM), "ter": (GOLD, GOLD_MID, GOLD_DARK)}   # any-grade fill, grade 3+ fill, text
fig, ax = plt.subplots(figsize=(5.3, 4.0))                           # project width, room for the legend below
h = 0.36                                                             # bar thickness
for gi, (key, k, lab) in enumerate(grp7):
    light, dark, txt = shade[k]
    for ri, e in enumerate(ev):
        y = len(ev) - 1 - ri + (0.5 - gi) * h                        # zovegalisib above, tersolisib below
        v, v3 = cls.loc[e, key], cls_g3.loc[e, key]
        if pd.isna(v):
            ax.barh(y, 15, height=h, facecolor="none", edgecolor=light, hatch="////", linewidth=0.8)   # < 15%, not listed
            ax.text(16, y, "<15% (not listed)", fontsize=7, color=txt, va="center")
            continue
        ax.barh(y, v, height=h, color=light, edgecolor="white", linewidth=0.5)               # any grade
        if v3 > 0:
            ax.barh(y, v3, height=h, color=dark, edgecolor="white", linewidth=0.5)           # grade 3+
        ax.text(v + 1.2, y, f"{v:.0f}%" + (f"  (grade 3+ {v3:.0f}%)" if v3 >= 1 else ""), fontsize=7, color=txt, va="center")
ax.set_yticks(range(len(ev))); ax.set_yticklabels(ev[::-1])
ax.set_xlim(0, 80); ax.set_ylim(-0.6, len(ev) - 0.4)
ax.grid(axis="y", visible=False)                                     # vertical gridlines only
ax.set_xlabel("% of patients")
ax.legend(handles=[Patch(color=PLUM_LIGHT, label=grp7[0][2]), Patch(color=GOLD, label=grp7[1][2]),
                   Patch(color=NOTE, label="darker part of a bar: grade 3 or higher")],
          loc="upper center", bbox_to_anchor=(0.4, -0.14), fontsize=7, handlelength=1, frameon=False)
assert (cls.loc["Hyperglycemia"].tolist(), cls_g3.loc["Hyperglycemia"].tolist()) == ([43.0, 19.3], [8.0, 0.0])  # quoted below
legend = ("**Figure 7. On the PI3K class side effects, tersolisib shows less hyperglycemia than zovegalisib (19% vs 43%; grade 3+ "
          "0% vs 8%), more stomatitis, similar rash, and liver-enzyme rises that zovegalisib's doublet does not list.** Light bars: "
          "% of patients with the side effect at any grade; dark part: grade 3 or higher. Plum: zovegalisib + fulvestrant at the "
          "Phase 3 dose (n = 60, median 33 weeks on drug), counting only side effects judged drug-related; its ALT/AST rate is below "
          "15% (hatched outline), as it is not among the side effects seen in 15% or more. Gold: tersolisib 60 mg in triplets "
          "(n = 109, median 4 to 6 months on drug), counting side effects of any cause, which raises its rates; abemaciclib drives "
          "most of its diarrhea (83% with abemaciclib vs 30 to 32% with the others). Relay has not published per-event rates for "
          "its triplet, which had 0% grade 3 hyperglycemia at the lower, atirmociclib-boosted zovegalisib dose.")
show_plot(fig, "fig7_class_effects", legend,
          "Varkaris et al., ESMO TAT 2026, slide 10; Brunet et al., SABCS 2026 poster P5-10-15, Table 2; Relay press release, 27 Apr 2026.")
plt.close(fig)

# %% [markdown]
# ## 6. Points for pushback
# 1. **Not yet significant.** With 34 vs 70 patients, the triplet gap has p = 0.07 to 0.10, and p = 0.15 to 0.24 against all doses (Figure 1).
# 2. **Follow-up is uneven.** The pooled 21% includes cohorts at 3 to 4 months. The most mature tersolisib cohort is within about 5 points of Relay (Figure 3), and 13 tersolisib responses at all doses were still awaiting confirmation (8 with abemaciclib).
# 3. **The response rate didn't fall.** Counting all responses it was 24%, 27%, then 26% (60 mg) or 32% (all doses) (Figure 4).
# 4. **The partner drug differs.** Atirmociclib is a new mechanism for CDK4/6-pretreated patients and boosts zovegalisib exposure about 2.5-fold. Some of Relay's edge may belong to atirmociclib, and the doublet gap is about 7 points (Figure 2).
# 5. **But baseline favours Relay.** Its triplet patients were more pretreated (Figure 5), which strengthens Relay's efficacy read.
# 6. **Safety cuts both ways.** Relay has fewer grade 3+ side effects in the triplet, and tersolisib has a liver-enzyme signal (5% grade 3+ ALT). Tersolisib has much less hyperglycemia than zovegalisib's Phase 3 doublet (Figures 6 and 7), and Relay's triplet liver data are unpublished.

"""Zovegalisib (Relay) vs tersolisib (Lilly) after SABCS 2026.
Script version of zovegalisib_vs_tersolisib_sabcs2026.ipynb: run from any folder;
it works inside its own folder, reads screenshots/ and fonts/, and rewrites figures_main/."""
import os as _os
_os.chdir(_os.path.dirname(_os.path.abspath(__file__)))  # run inside this folder

# ==============================================================================
# # Zovegalisib (Relay) vs tersolisib (Lilly) after SABCS 2026: response, baseline, safety, kinase
# vs non-kinase
# ==============================================================================

# ==============================================================================
# *153 of the 174 cells that ran are not in this notebook (5 failed).*
# ==============================================================================

# ==============================================================================
# Claude wrote this code. Read it before you run it.
#
# - Made with `Python 3.13.18`, `matplotlib 3.11.2`, `numpy 2.5.3`, `pandas 3.0.5`, `pillow
# 13.0.0.post1`, `scipy 1.18.1`
# ==============================================================================

# ==============================================================================
# ## RLAY highlights
#
# Lilly paid up to $2.5 billion in cash for tersolisib. On 13 January 2025 it agreed to buy
# Scorpion Therapeutics for its PI3Kα program STX-478, paying an undisclosed upfront sum plus
# regulatory and sales milestones. The deal closed in March 2025, and Lilly's filings record a
# $1.41 billion acquired IPR&D charge for it. Scorpion's other programs were spun out into a new
# company. On the data so far, Relay's zovegalisib compares well.
#
# In a more heavily pretreated population (95% prior CDK4/6 inhibitor vs 63%, 58% prior
# fulvestrant or SERD vs 35%, 29% prior chemotherapy vs 8%, median 2 prior lines vs 1, and 16%
# already given a PI3K or AKT inhibitor), Relay's zovegalisib + atirmociclib + fulvestrant triplet
# reached a 44% response rate (38% confirmed; 15/34 and 13/34), against 26% (21% confirmed; 18/70
# and 15/70) for Lilly's tersolisib 60 mg triplets. It did so with fewer grade 3+ drug-related
# side effects (40% vs 63%), half the grade 3+ neutropenia (26% vs 53%), no grade 3+
# hyperglycemia, no liver-enzyme rise in 15% or more of patients (tersolisib 18% any cause, 5%
# grade 3+ ALT), and only 3% stopping zovegalisib. Its responses were equal in kinase and non-
# kinase PIK3CA tumours (44% and 44%), while tersolisib's triplets, counted from Lilly's own
# waterfall, responded in 57% of kinase-domain but only 26% of helical-domain tumours (p = 0.005).
# With fulvestrant alone at the Phase 3 dose, zovegalisib reached 43% confirmed (15/35) against
# 35% for tersolisib + fulvestrant (11/31).
#
# ## Bottom line, with what cuts the other way
#
# - **Response.** Pooled, the zovegalisib triplet is 12 to 18 points ahead, but no comparison
# reaches p < 0.05 (Fisher exact p 0.074 to 0.24), and tersolisib's most mature cohort (PIKALO-1
# with palbociclib, 9.3 months' follow-up) stands at 38% all / 33% confirmed. Lilly's pooled rate
# is held down by short follow-up in its newer cohorts (3 to 4 months).
# - **21% vs 24% to 32%.** The 21% is tersolisib's *confirmed-only* rate at 60 mg (15/70).
# Counting all responses, as every earlier data cut did, the same 70 patients are at 26%, and the
# triplet has sat between 24% and 32% at every cut (Figure 4). The rate did not fall; the counting
# rule changed. Confirmed-only, it is 21% at 60 mg and 26% at all doses, against 38% for
# zovegalisib (Figure 4b); earlier cuts give no usable confirmed rate.
# - **Patients.** Relay's patients were later-line: more prior CDK4/6 inhibitor, SERD,
# chemotherapy, PI3K/AKT inhibitor, and 21% had 3+ prior lines (tersolisib's trials allowed at
# most 2).
# - **Safety.** Zovegalisib triplet: less grade 3+ toxicity, neutropenia and nausea, no liver-
# enzyme signal; but more rash (34% vs 9%), diarrhea (58% vs 49%) and fatigue (42% vs 28%).
# Hyperglycemia is similar (23% vs 19%) and never grade 3+ in either. Relay counts drug-related
# events, Lilly all-cause, which flatters Relay a little.
# - **Mutation type.** Both drugs' responses lean to kinase-domain mutations when the kinase-
# domain advantage can show: zovegalisib with fulvestrant alone, and tersolisib in its triplets
# (57% vs 26% helical; progression as best response in 12 of 42 helical vs 1 of 46 kinase
# patients). The zovegalisib + atirmociclib triplet is the exception, responding equally (44% vs
# 44%). Tersolisib's split is counted from a 94-patient ctDNA subset that responded more than
# average (Figure 8).
# - **Caveat.** These are cross-trial comparisons of small single-arm cohorts with different
# follow-up, CDK partners and side-effect attribution.
#
# ## Corrections to earlier drafts
#
# - Relay triplet prior CDK4/6 inhibitor is **95.2%** (59/62, 3 of them adjuvant), not 100%.
# - Relay **did** publish per-event triplet side effects (deck slide 18), including rash 34%; an
# earlier draft said it had not.
# - Zovegalisib **doublet** hyperglycemia is 43% (8% grade 3) at the Phase 3 dose; the 'clean on
# hyperglycemia' point holds for the triplets only (23%, 0% grade 3).
# - The deal's accounting charge is the Scorpion-specific **$1.41 billion** from Lilly's filings,
# not the $1.57 billion total of all Q1 2025 acquired IPR&D charges.
# - Earlier drafts said Lilly had published **no kinase/helical split**. Lilly gives no rates, but
# its ctDNA waterfall (poster Figure 3) shows each patient's domain and best response; counted,
# tersolisib's triplets respond in 57% of kinase vs 26% of helical tumours (Figure 8).
# - The charts no longer show 80% intervals (see 'How to read the charts').
#
# ## Sources and how the numbers were checked
#
# A broker email pointed to the data, but no number here is taken from it: each was traced to a
# primary source and re-derived. The email's 38%/21% and 44%/26% match Relay 13/34 and 15/34 (deck
# slide 16 and its footnote: 2 of 15 unconfirmed) and tersolisib 15/70 and 18/70 (poster Figure 4
# and its footnotes: 3 of 18 unconfirmed).
#
# - Deal: Lilly press release 'Lilly to acquire Scorpion Therapeutics' mutant-selective PI3Kα
# inhibitor program', 13 Jan 2025 (up to $2.5 billion in cash, upfront plus regulatory and sales
# milestones; spin-out of Scorpion's other assets); Lilly Form 10-Q for Q3 2025, Note 3 (asset
# acquisitions: Scorpion, STX-478, acquired March 2025, Phase 1, acquired IPR&D $1,412.0 million).
# - Relay triplet: investor deck 'Zovegalisib Triplet Disclosure', 27 Apr 2026, as filed with the
# SEC (Form 8-K, Exhibit 99.2, accession 0001193125-26-179404). The screenshots of slides 14, 15,
# 16, 18 and 20 are of that SEC copy of Relay's slides.
# - Zovegalisib + fulvestrant: Varkaris et al., ESMO Targeted Anticancer Therapies 2026 (slides 6,
# 8, 10); Relay press release, ASCO 2025.
# - Tersolisib: Brunet et al., SABCS 2026 poster P5-10-15 (cutoff 25 Sep 2026), including the
# domain and best-response tiles of its ctDNA waterfall (Figure 3), counted in this notebook;
# PIKALO-1 abstracts at Miami Breast Cancer Conference 2026 (abstract 98) and ASCO 2026 (abstract
# 1072).
#
# A screenshot of the relevant source sits directly above every chart. To keep the notebook light
# enough to open on GitHub, screenshots are shown at up to 1600 px wide; the full-resolution files
# are in `screenshots/`.
#
# ## How to read the charts
#
# Dots are the reported response rates; responders / evaluable patients are in each label. In
# Figures 1, 2, 4, 4b and 8 the line through each dot is its exact 95% confidence interval
# (Clopper-Pearson), the standard interval for a response rate: the same method gives Relay's own
# reported 26.3% to 60.6% for 15/35, which Figure 1's cell checks. No other intervals are drawn.
# Filled dots count confirmed responses only (in Figure 8, filled means kinase domain); open dots
# also count unconfirmed ones. Plum is zovegalisib, gold is tersolisib, crimson marks a highlight.
# Each chart is saved at 600 dpi in `figures_main/`, with its caption and source line printed
# under it.
#
# ## How to run
#
# `pip install -r requirements.txt`, then open this notebook in Jupyter and choose Run All (charts
# appear under their cells), or run `python zovegalisib_vs_tersolisib_sabcs2026.py` from this
# folder. Both read `screenshots/` and `fonts/` and rewrite the nine charts in `figures_main/`.
# Outside Claude Science it prints 'figure helpers not loaded': that only skips the automatic
# layout check.
# ==============================================================================

# ==============================================================================
# ## Section 0. Chart style and helpers
# ==============================================================================

import glob as _glob, os, pathlib
_plugins = os.environ.get("CS_PLUGINS") or (os.environ["CS_WORKDIR"].rpartition("/claude-science-work/")[0] if os.environ.get("CS_WORKDIR") else os.environ.get("HOME", "")) + "/.claude/plugins/synced/*"
try:
    _helper_files = [f for g in ("", "~g*") for f in _glob.glob(_plugins + "/claude-science" + g + "/skills/sci-core-figure-style/kernel.py") if os.path.isfile(f) and os.access(f, os.R_OK) and (_plugins == os.environ.get("CS_PLUGINS") or os.name == "posix" and all(not s.st_mode & (0o22 if s.st_gid else 2) and s.st_uid in (0, os.getuid()) for s in map(os.stat, [f, *list(pathlib.Path(f).parents)[:8]])))]
    exec(pathlib.Path(max(_helper_files, key=os.path.getctime) if len({f.rpartition("/claude-science")[0] for f in _helper_files}) == 1 else "/helpers-not-found").read_text(encoding="utf-8"))
except OSError:
    print("figure helpers not loaded (normal outside Claude Science): charts draw without the automatic layout check")
    apply_figure_style = lambda **k: None
    set_frame = panel_letter = goodness_arrow = lambda *a, **k: None
    panel_crops = lambda *a, **k: {}
    render_check = lambda *a, **k: dict.fromkeys(("overlaps", "outside", "cut", "small", "on_data"), ())
import matplotlib                                                    # plotting library
import matplotlib.pyplot as plt                                      # charts
from matplotlib import font_manager                                  # to load the project's fonts
from PIL import Image                                                # to read screenshots and saved charts
from scipy.stats import beta                                         # for exact intervals

# ---- Fonts: Roboto Condensed for chart text (project style), shipped in fonts/ ----
for _ttf in pathlib.Path("fonts").glob("*.ttf"):                     # every font file in fonts/
    font_manager.fontManager.addfont(str(_ttf))                      # register it with matplotlib

# ---- Brand colours (project Section 0b) and their roles in this comparison ----
PLUM, PLUM_MID, PLUM_LIGHT = "#442142", "#8A6E84", "#B7A6B6"         # Velvet Plum tones: zovegalisib
GOLD_DARK, GOLD_MID, GOLD, GOLD_PALE = "#7A6843", "#998453", "#B4A87D", "#E8E3D2"  # Stone Gold tones: tersolisib
CRIMSON = "#881C56"                                                  # Crimson Violet: highlight annotations
TEXT, NOTE, BACK, GRIDC = "#000000", "#585858", "#8F8F8F", "#DDDEDF" # text, notes/axis text, background data, gridlines
COL = {"zov3": PLUM, "zov2": PLUM_MID, "ter3": GOLD_MID, "ter2": GOLD}          # marker/line colour per regimen
TXT = {"zov3": PLUM, "zov2": PLUM_MID, "ter3": GOLD_DARK, "ter2": GOLD_DARK}    # darker label colour, readable on white
FIG_W, FIG_H = 6.5, 3.7                                              # project chart size, inches
SAVE_DPI, SCREEN_DPI = 600, 200                                      # high resolution: chart files at 600 dpi, notebook at 200
DISPLAY_PX = 1600                                                    # widest screenshot shown in the notebook (full files stay in screenshots/)
FIG_DIR = pathlib.Path("figures_main"); FIG_DIR.mkdir(exist_ok=True) # one folder for this notebook's charts
SHOTS = pathlib.Path("screenshots")                                  # source screenshots
scratch = pathlib.Path(os.environ.get("CS_WORKDIR", ".")) / ".cache"; scratch.mkdir(exist_ok=True)  # working pictures for checks

def style():
    """Apply the project's chart style: 8 pt axis titles, 7 pt ticks/legends/notes, Roboto Condensed, light grid."""
    apply_figure_style(sizes=(8, 7, 7))                              # size ladder and clean defaults
    plt.rcParams.update({
        "font.family": ["Roboto Condensed", "DejaVu Sans"],          # project font, DejaVu for missing glyphs
        "font.size": 7, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,  # sizes
        "axes.labelcolor": NOTE, "xtick.color": NOTE, "ytick.color": NOTE,   # axis text in medium grey
        "axes.edgecolor": BACK, "axes.spines.top": False, "axes.spines.right": False,  # no top or right frame
        "axes.grid": True, "grid.color": GRIDC, "grid.linewidth": 0.6,  # light gridlines
        "legend.frameon": False, "savefig.bbox": "tight",            # frameless legends; trim margins
        "axes.axisbelow": True, "figure.dpi": SCREEN_DPI, "savefig.dpi": SAVE_DPI,  # grid behind data; resolution
    })

def show_inline(fig):
    """In Jupyter, show the chart in the notebook before it is closed (elsewhere, do nothing)."""
    try:
        from IPython import get_ipython                              # present only under IPython / Jupyter
        from IPython.display import display
        if get_ipython() is not None:
            display(fig)                                             # drawn at SCREEN_DPI
    except ImportError:
        pass                                                         # plain Python: the PNG file is the output

def show_plot(fig, name, legend, source, final_w=FIG_W):
    """Save a chart to figures_main/ at 600 dpi, run the layout check, show it, and print its caption and source line."""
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
    show_inline(fig)                                                 # the chart itself, in the notebook
    print(f"\n{legend}\n\nSource: {source}")                         # caption under the chart, as copyable text

def show_source(name, source, width_in=7.0, max_px=DISPLAY_PX):
    """Show one source screenshot, at most max_px wide (the full-resolution file stays in screenshots/), captioned 'Source. ...'."""
    im = Image.open(SHOTS / name).convert("RGB")                     # the saved screenshot
    w0, h0 = im.size                                                 # its full resolution
    if w0 > max_px:                                                  # lighter copy for the notebook only
        im = im.resize((max_px, round(h0 * max_px / w0)), Image.LANCZOS)
    dpi = im.width / width_in                                        # one screen pixel per shown pixel
    fig = plt.figure(figsize=(width_in, im.height / dpi), dpi=dpi)   # figure exactly the shown image's size
    ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(im, interpolation="none"); ax.axis("off")   # picture only
    plt.rcParams["savefig.dpi"] = "figure"                           # the notebook copy keeps those pixels
    print(f"Source. {source}  [file {w0} x {h0} px; shown at {im.width} px wide]")

def crop_once(src, box_frac, out):
    """Cut a detail out of a screenshot (box as fractions of width/height), unless that file already exists."""
    out_path = SHOTS / out
    if not out_path.exists():                                        # the shipped crops are reused as they are
        s = Image.open(SHOTS / src); w, h = s.size
        x0, y0, x1, y1 = box_frac
        s.crop((int(x0 * w), int(y0 * h), int(x1 * w), int(y1 * h))).save(out_path)
    return out

def ci(x, n, level=0.95):
    """Exact (Clopper-Pearson) interval for x responders of n at the given level, in %."""
    a = 1 - level                                                    # two-sided tail
    lo = 0.0 if x == 0 else beta.ppf(a / 2, x, n - x + 1)            # lower end
    hi = 1.0 if x == n else beta.ppf(1 - a / 2, x + 1, n - x)        # upper end
    return 100 * lo, 100 * hi

style()
print("working folder:", pathlib.Path.cwd().name, "| fonts in use:", sorted({f.name for f in font_manager.fontManager.ttflist if f.name in ("Roboto Condensed", "Merriweather Black", "Merriweather")}),
      "| matplotlib", matplotlib.__version__, "| chart files saved at", SAVE_DPI, "dpi")

# ==============================================================================
# ## Section 1. Every number, from its primary source
#
# Efficacy, kinase vs non-kinase, baseline and safety tables, with the Fisher exact tests.
# ==============================================================================

# ==============================================================================
# *A separate Python from here: the variables above aren't in it.*
# ==============================================================================

import numpy as np, pandas as pd                                      # tables
from scipy.stats import fisher_exact                                 # exact test for two response rates
pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 70)

SRCS = {
    "relayPR": "Relay press release, 27 Apr 2026 (cutoff 13 Apr 2026)",
    "relayDk": "Relay triplet deck, 27 Apr 2026 (ir.relaytx.com), slides 14, 16, 18",
    "esmo":    "Varkaris, ESMO TAT 2026 deck, slides 6/8/10 (cutoff 13 Jan 2026)",
    "relay25": "Relay press release, ASCO 2025 (2 Jun 2025)",
    "asco26":  "PIKALO-1, ASCO 2026 abstract 1072",
    "miami26": "PIKALO-1, Miami 2026 abstract 98 (cutoff 8 Jul 2025)",
    "poster":  "Brunet et al., SABCS 2026 poster P5-10-15 (cutoff 25 Sep 2026)",
}

# ================= EFFICACY =================
# Relay triplet (zovegalisib + atirmociclib + fulvestrant), deck slide 16: ORR 15/34, footnote: includes 2 unconfirmed PRs -> 13 confirmed.
REL = {"confirmed": (13, 34), "incl. unconfirmed": (15, 34)}         # responders, evaluable
REL_FU = 7.4                                                         # median follow-up, months (deck slide 20)

# Tersolisib + ET + CDK4/6i by cohort, poster Figure 4 (poster ORR counts confirmed + unconfirmed; uPR from its footnotes)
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
coh["confirmed"] = coh.resp - coh.uPR                                # confirmed responders
coh["orr_all"] = (100 * coh.resp / coh.n).round(1); coh["orr_conf"] = (100 * coh.confirmed / coh.n).round(1)
pool = coh.groupby("dose")[["n", "resp", "uPR", "confirmed"]].sum()  # pooled over the four cohorts
pool["orr_all"] = (100 * pool.resp / pool.n).round(1); pool["orr_conf"] = (100 * pool.confirmed / pool.n).round(1)

rows = []
for basis, (rx, rn) in REL.items():
    for dose in ("60 mg", "all doses"):
        tx = int(pool.loc[dose, "confirmed" if basis == "confirmed" else "resp"]); tn = int(pool.loc[dose, "n"])
        p = fisher_exact([[rx, rn - rx], [tx, tn - tx]])[1]           # two-sided Fisher exact test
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

# Tersolisib triplet ORR across data cuts (all responses unless stated), and the confirmed-only SABCS figures
cuts = pd.DataFrame([
    ("Miami '26 (cut Jul '25)", 4, 17, "all doses, incl. unconfirmed"),
    ("ASCO '26", 13, 48, "all doses, as reported"),
    ("SABCS '26, 60 mg", 18, 70, "incl. unconfirmed"),
    ("SABCS '26, all doses", 62, 191, "incl. unconfirmed"),
], columns=["cut", "x", "n", "basis"])
cuts_conf = {"SABCS '26, 60 mg": (15, 70), "SABCS '26, all doses": (49, 191)}   # confirmed only (poster footnotes)

# ================= KINASE vs NON-KINASE PIK3CA MUTATIONS =================
kin = pd.DataFrame([
    # regimen, dose / cut, kinase responders, kinase n, non-kinase responders, non-kinase n, basis, source
    ("Zovegalisib + fulv", "600 mg BID fasted (ASCO 2025)", 10, 15, 2, 16, "confirmed; non-kinase = 12/31 overall minus 10/15 kinase", "relay25"),
    ("Zovegalisib + fulv", "400 mg BID fed (Jan 2026)", 12, 19, 3, 12, "best response PR, counted from slide 8 rows (31 of 35 shown)", "esmo"),
    ("Zovegalisib + atirmociclib + fulv", "triplet (Apr 2026)", 8, 18, 7, 16, "all responses (2 unconfirmed overall)", "relayDk"),
], columns=["regimen", "dose_cut", "k_x", "k_n", "nk_x", "nk_n", "basis", "source"])
kin["k_orr"] = (100 * kin.k_x / kin.k_n).round(1); kin["nk_orr"] = (100 * kin.nk_x / kin.nk_n).round(1)
kin["fisher_p"] = [round(fisher_exact([[r.k_x, r.k_n - r.k_x], [r.nk_x, r.nk_n - r.nk_x]])[1], 3) for r in kin.itertuples()]

# ================= BASELINE =================
# Relay triplet: deck slide 14 (n = 62). Tersolisib triplet 60 mg: poster Table 1, pooled over partners weighted by n (50, 23, 36).
tw = np.array([50, 23, 36])
def wavg(p): return round(float(np.dot(p, tw) / tw.sum()), 1)
base = pd.DataFrame({
    "Zovega triplet (n=62)": {"Median prior lines": 2, "Prior CDK4/6i, %": 95.2, "Prior SERD, %": 58.1, "Prior chemo, %": 29.0,
                              "Prior PI3K/AKT inhibitor, %": 16.1, "Visceral mets, %": 62.9, "Pre-DM or DM, %": 46.8,
                              "3+ prior lines, %": 21.0, "Median age, y": 61.5},
    "Tersolisib triplet 60 mg (n=109)": {"Median prior lines": 1, "Prior CDK4/6i, %": wavg([52, 70, 75]), "Prior SERD, %": wavg([36, 30, 36]),
                              "Prior chemo, %": wavg([6, 13, 8]), "Prior PI3K/AKT inhibitor, %": np.nan, "Visceral mets, %": wavg([58, 75, 53]),
                              "Pre-DM or DM, %": wavg([36 + 24, 35 + 9, 28 + 17]), "3+ prior lines, %": 0, "Median age, y": "57-64"},
    "Zovega doublet 400 fed (n=60)": {"Median prior lines": np.nan, "Prior CDK4/6i, %": 98.3, "Prior SERD, %": 43.3, "Prior chemo, %": 18.3,
                              "Prior PI3K/AKT inhibitor, %": np.nan, "Visceral mets, %": 71.7, "Pre-DM or DM, %": 48.3,
                              "3+ prior lines, %": np.nan, "Median age, y": 60},
})

# ================= SAFETY =================
# Regimen level (%). Relay triplet: deck slide 18 / release (treatment-related, n = 62). Tersolisib 60 mg triplet: poster safety text (treatment-related, N = 109).
tol = pd.DataFrame({
    "Zovega triplet (n=62)":            {"Grade 3+ related AEs": 40, "Grade 3+ hyperglycemia": 0, "Grade 3+ ALT increased": np.nan,
                                          "Dose reduced (PI3Ki)": 9.7, "Discontinued (PI3Ki)": 3.2},
    "Tersolisib triplet 60 mg (N=109)": {"Grade 3+ related AEs": 63, "Grade 3+ hyperglycemia": 0, "Grade 3+ ALT increased": 5,
                                          "Dose reduced (PI3Ki)": 6, "Discontinued (PI3Ki)": round(100 / 109, 1)},
})
# Per event, triplet vs triplet (% any grade / grade 3+).
# Relay: treatment-related AEs in >=15% (deck slide 18, n = 62); stomatitis and ALT/AST are not in that table (so < 15%).
# Tersolisib 60 mg: all-cause TEAEs summed over the three partners from poster Table 2 counts (n = 109).
ev = ["Diarrhea", "Neutropenia", "Fatigue", "Rash", "Nausea", "Hyperglycemia", "Stomatitis", "ALT/AST increased"]
t_any = {"Diarrhea": 16 + 7 + 30, "Neutropenia": 45 + 17 + 16, "Fatigue": 16 + 6 + 9, "Rash": 3 + 3 + 4, "Nausea": 14 + 10 + 17,
         "Hyperglycemia": 10 + 6 + 5, "Stomatitis": 14 + 3 + 2, "ALT/AST increased": 9 + 5 + 6}
t_g3 = {"Diarrhea": 0 + 0 + 4, "Neutropenia": 35 + 16 + 10, "Fatigue": 1 + 1 + 1, "Rash": 0, "Nausea": 0 + 0 + 1,
        "Hyperglycemia": 0, "Stomatitis": 0, "ALT/AST increased": 1 + 2 + 2}
cls = pd.DataFrame({
    "zov_any": {"Diarrhea": 58, "Neutropenia": 48, "Fatigue": 42, "Rash": 34, "Nausea": 26, "Hyperglycemia": 23, "Stomatitis": np.nan, "ALT/AST increased": np.nan},
    "zov_g3":  {"Diarrhea": 7, "Neutropenia": 26, "Fatigue": 3, "Rash": 7, "Nausea": 2, "Hyperglycemia": 0, "Stomatitis": np.nan, "ALT/AST increased": np.nan},
    "ter_any": {k: round(100 * v / 109, 1) for k, v in t_any.items()},
    "ter_g3":  {k: round(100 * v / 109, 1) for k, v in t_g3.items()},
}).loc[ev]
zov_doublet_hyper = (43, 8)                                          # zovegalisib + fulv 400 mg fed: hyperglycemia any / grade 3 (ESMO slide 10)

print("Tersolisib triplet ORR by cohort (poster Fig 4):"); print(coh.to_string(index=False))
print("\nPooled:"); print(pool.to_string())
print("\nRelay triplet vs tersolisib triplet:"); print(h2h.to_string(index=False))
print("\nDoublets:"); print(dbl.to_string(index=False))
print("\nKinase vs non-kinase (zovegalisib):"); print(kin[["regimen", "dose_cut", "k_x", "k_n", "k_orr", "nk_x", "nk_n", "nk_orr", "fisher_p"]].to_string(index=False))
print("\nBaseline:"); print(base.to_string())
print("\nTriplet tolerability, %:"); print(tol.to_string())
print("\nTriplet side effects, % (zovegalisib related; tersolisib all-cause):"); print(cls.to_string())

# ==============================================================================
# ## Figure 1. Triplet response rates
#
# Sources first: Relay's deck slide 16 (triplet response, 15/34 with 2 unconfirmed) and the
# tersolisib poster's response figure.
# ==============================================================================

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

plt.close("all")                                                     # start with no open pictures
show_source("relay_deck_s16_orr.png", "Relay Therapeutics, triplet deck, 27 Apr 2026, slide 16 (SEC Form 8-K, Exhibit 99.2): ORR 15/34; footnote 'ORR includes 2 unconfirmed PR', so 13/34 confirmed.", 7.0)
show_source("terso_sabcs26_p11_orr.png", "Brunet et al., SABCS 2026 poster P5-10-15, Figure 4: ORR by cohort (confirmed + unconfirmed; unconfirmed counts in footnotes), cutoff 25 Sep 2026.", 8.0)

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

# ==============================================================================
# #### `Figure 1: triplet ORR (reported rates with exact 95% CI only; check against Relay's
# reported CI)`
# ==============================================================================

# Chart: dot with its 95% confidence interval: dot = reported ORR, line = exact 95% CI (Clopper-Pearson).
# Why: each row is one reported rate; the line shows how much a rate from this many patients can move.
plt.close("all"); style()                                            # project style
lo, hi = ci(15, 35); assert (round(lo, 1), round(hi, 1)) == (26.3, 60.6)   # same method as Relay's reported 95% CI on ESMO TAT slide 8
# Methods: fig1_triplet_orr.png
# 1. Relay triplet: 15/34 responders, of which 2 unconfirmed (Relay triplet deck, 27 Apr 2026, slide 16 and footnote), so 13/34 confirmed.
# 2. Tersolisib triplet: responders summed over the SABCS 2026 poster's four cohorts (Figure 4, cutoff 25 Sep 2026), at 60 mg and at all doses; confirmed = responders minus the unconfirmed responses in the poster's footnotes.
# 3. Last row: the single most mature tersolisib cohort (PIKALO-1 with palbociclib, 60 mg, median follow-up 9.3 months).
# 4. Lines are exact (Clopper-Pearson) 95% confidence intervals, the method that reproduces Relay's reported 26.3-60.6% for 15/35; p-values in the caption are two-sided Fisher exact tests against Relay.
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
    pct = 100 * x / n                                                # the reported ORR
    lo95, hi95 = ci(x, n, 0.95)                                      # exact 95% CI
    ax.plot([lo95, hi95], [y, y], color=COL[ck], lw=1.4, solid_capstyle="butt")   # 95% CI
    ax.plot(pct, y, "o", ms=7, mec=COL[ck], mfc=COL[ck] if conf else "white", mew=1.6, zorder=3)  # the ORR
    ax.text(hi95 + 1.2, y, f"{pct:.0f}%", va="center", fontsize=7, color=TXT[ck])  # direct value label
ax.axhline(0.5, color=BACK, lw=0.8, ls="--")                         # separates the single cohort from pooled rows
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows][::-1])
for t, r in zip(ax.get_yticklabels(), rows[::-1]):
    t.set_color(TXT[r[3]])                                           # row labels in their regimen colour
ax.set_xlim(0, 75); ax.set_ylim(-0.6, len(rows) - 0.4)
ax.grid(axis="y", visible=False)                                     # vertical gridlines only
ax.set_xlabel("Objective response rate, % (line: exact 95% CI)")
ax.plot([], [], "o", mfc=NOTE, mec=NOTE, label="confirmed"); ax.plot([], [], "o", mfc="white", mec=NOTE, label="all responses")
ax.legend(loc="upper left", fontsize=7, handlelength=1)
p = dict(zip(zip(h2h.basis, h2h["tersolisib dose"]), h2h["Fisher p"]))  # Fisher p-values from the source table
assert (p[("confirmed", "60 mg")], p[("incl. unconfirmed", "60 mg")]) == (0.098, 0.074)  # numbers quoted in the caption
legend = (f"**Figure 1. Pooled, the zovegalisib triplet's response rate is 12 to 18 points above tersolisib's, but no comparison "
          f"reaches p < 0.05, and tersolisib's most mature cohort is 5 points behind.** Each dot is a reported objective response "
          f"rate (ORR) with responders/evaluable patients in the label; the line is its exact 95% confidence interval (Clopper-Pearson, "
          f"the method behind Relay's reported 26.3% to 60.6% for 15/35). Filled dots count confirmed responses only; open dots also "
          f"count unconfirmed responses. Plum: zovegalisib + atirmociclib + fulvestrant (n = 34 evaluable, median follow-up 7.4 "
          f"months). Gold: tersolisib + endocrine therapy + a CDK4/6 inhibitor, pooled over its four cohorts at the 60 mg Phase 3 "
          f"dose (n = 70) and at all doses 20 to 100 mg (n = 191); below the dashed line, the single most mature cohort (PIKALO-1 "
          f"with palbociclib at 60 mg, n = 21, median follow-up 9.3 months). Fisher exact p against Relay: confirmed "
          f"{p[('confirmed', '60 mg')]:.3f} (60 mg) and {p[('confirmed', 'all doses')]:.3f} (all doses); all responses "
          f"{p[('incl. unconfirmed', '60 mg')]:.3f} and {p[('incl. unconfirmed', 'all doses')]:.3f}.")
show_plot(fig, "fig1_triplet_orr", legend,
          "Relay triplet deck, 27 Apr 2026, slide 16 and footnote (15/34, 2 unconfirmed); Brunet et al., SABCS 2026 poster P5-10-15, Figure 4 and footnotes.")
plt.close(fig)

# ==============================================================================
# ## Figure 2. Doublets: each PI3K inhibitor with fulvestrant alone
#
# Sources first: ESMO TAT 2026 slide 8 (zovegalisib) and the PIKALO-1 Miami 2026 table
# (tersolisib).
# ==============================================================================

# ==============================================================================
# *A separate Python from here: the variables above aren't in it.*
# ==============================================================================

plt.close("all")                                                     # start with no open pictures
show_source("relay_esmo_tat_slide8_orr.png", "Varkaris et al., ESMO TAT 2026, slide 8: zovegalisib 400 mg BID fed + fulvestrant, confirmed ORR 15/35.")
show_source("terso_miami2026_table.png", "PIKALO-1, Miami 2026 abstract 98, efficacy table: tersolisib + fulvestrant 7/25 (2 unconfirmed); the ASCO 2026 update (11/31) is cited from its abstract text.", 6.5)

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

# ==============================================================================
# #### `Figure 2: doublet ORR (reported rates with exact 95% CI only)`
# ==============================================================================

# Chart: dot with its 95% confidence interval, as Figure 1. Why: the doublets (PI3K inhibitor + fulvestrant, no CDK partner) isolate the PI3K drug.
plt.close("all"); style()                                            # project style
# Methods: fig2_doublet_orr.png
# 1. Zovegalisib + fulvestrant: confirmed responders at 400 mg BID fed (Varkaris, ESMO TAT 2026, slide 8: 15/35, reported 95% CI 26.3-60.6%) and 600 mg BID fasted (Relay ASCO 2025 release: 12/31).
# 2. Tersolisib + fulvestrant: responders in the PIKALO-1 abstracts (ASCO 2026: 11/31, confirmation not stated; Miami 2026, cutoff Jul 2025: 7/25 incl. 2 unconfirmed).
# 3. Lines are exact (Clopper-Pearson) 95% confidence intervals.
rows2 = [(f"{r.regimen}\n{r.basis} ({r.x}/{r.n}, {r.cut})", r.x, r.n, "zov2" if r.regimen.startswith("Zov") else "ter2",
          r.basis == "confirmed") for r in dbl.itertuples()]
fig, ax = plt.subplots(figsize=(5.15, 2.9))                          # four rows
for i, (lab, x, n, ck, conf) in enumerate(rows2):
    y = len(rows2) - 1 - i                                           # first row at the top
    pct = 100 * x / n                                                # the reported ORR
    lo95, hi95 = ci(x, n, 0.95)                                      # exact 95% CI
    ax.plot([lo95, hi95], [y, y], color=COL[ck], lw=1.4, solid_capstyle="butt")   # 95% CI
    ax.plot(pct, y, "o", ms=7, mec=COL[ck], mfc=COL[ck] if conf else "white", mew=1.6, zorder=3)  # the ORR
    ax.text(hi95 + 1.2, y, f"{pct:.0f}%", va="center", fontsize=7, color=TXT[ck])  # direct value label
ax.set_yticks(range(len(rows2))); ax.set_yticklabels([r[0] for r in rows2][::-1])
for t, r in zip(ax.get_yticklabels(), rows2[::-1]):
    t.set_color(TXT[r[3]])                                           # row labels in their regimen colour
ax.set_xlim(0, 80); ax.set_ylim(-0.6, len(rows2) - 0.4)
ax.grid(axis="y", visible=False)                                     # vertical gridlines only
ax.set_xlabel("Objective response rate, % (line: exact 95% CI)")
ax.plot([], [], "o", mfc=NOTE, mec=NOTE, label="confirmed"); ax.plot([], [], "o", mfc="white", mec=NOTE, label="incl. unconfirmed\nor not stated")
ax.legend(loc="lower right", fontsize=7, handlelength=1)
gap = round(dbl.orr.iloc[0] - dbl.orr.iloc[2], 1)                    # latest zovegalisib minus latest tersolisib
assert gap == 7.4                                                    # number quoted in the caption
legend = (f"**Figure 2. With fulvestrant alone, zovegalisib's response rate is about {gap:.0f} points above tersolisib's, "
          f"a smaller gap than the 12 to 18 points between the triplets.** Dots: reported ORR; lines: exact 95% confidence "
          f"intervals, as in Figure 1. Light plum: zovegalisib + fulvestrant at the Phase 3 dose (400 mg twice daily with food, "
          f"n = 35, confirmed; Relay reports 42.9%, 95% CI 26.3% to 60.6%) and at 600 mg twice daily fasted (n = 31, confirmed); "
          f"both in patients who had a CDK4/6 inhibitor before. Light gold: tersolisib + fulvestrant (n = 31 at ASCO 2026, "
          f"confirmation not stated; n = 25 at the July 2025 cutoff, including 2 unconfirmed responses). The comparison is across "
          f"trials with different populations and follow-up.")
show_plot(fig, "fig2_doublet_orr", legend,
          "Varkaris et al., ESMO TAT 2026, slide 8; Relay press release, ASCO 2025; PIKALO-1, ASCO 2026 abstract 1072 (efficacy table); PIKALO-1, Miami Breast Cancer Conference 2026 abstract 98 (Table).")
plt.close(fig)

# ==============================================================================
# ## Figure 3. Response against follow-up
#
# Sources first: the poster's table with median follow-up per cohort, its footnote with the
# unconfirmed responses, and Relay's deck slide 20 (median follow-up 7.4 months).
# ==============================================================================

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

plt.close("all")                                                     # start with no open pictures
crop_once("terso_sabcs26_p11_orr.png", (0, 0.15, 1, 0.42), "terso_sabcs26_p11_table.png")      # table: ORR, DCR, median follow-up
crop_once("terso_sabcs26_p11_orr.png", (0, 0.78, 1, 0.90), "terso_sabcs26_p11_footnote.png")   # footnote with the unconfirmed counts
show_source("terso_sabcs26_p11_table.png", "Brunet et al., SABCS 2026 poster P5-10-15, Figure 4 table: ORR, DCR and median follow-up by cohort and dose.", 8.0)
show_source("terso_sabcs26_p11_footnote.png", "Same poster, Figure 4 footnote: ORR counts unconfirmed responses; unconfirmed counts per cohort (superscripts); data cutoff 25 Sep 2026.", 8.0)
show_source("relay_deck_s20_followup.png", "Relay triplet deck, 27 Apr 2026, slide 20 (SEC Form 8-K, Exhibit 99.2): median follow-up 7.4 months; 48/62 patients ongoing.", 6.0, max_px=1100)

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

# ==============================================================================
# #### `Figure 3: ORR against median follow-up`
# ==============================================================================

# Chart: scatter of ORR against median follow-up, one point pair per cohort (filled = confirmed, open = all responses).
# Why: responses accrue with time, so cohorts with short follow-up drag a pooled rate down; a table would hide the trend.
plt.close("all"); style()                                            # project style
# Methods: fig3_orr_vs_followup.png
# 1. Each tersolisib 60 mg triplet cohort from the SABCS 2026 poster (Figure 4, cutoff 25 Sep 2026) is placed at its median follow-up; open circles count all responses, filled circles confirmed only (responders minus the unconfirmed in the poster's footnotes).
# 2. Relay's triplet (deck slide 16: 15/34, 2 unconfirmed) is placed at its 7.4-month median follow-up (deck slide 20).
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
          "Brunet et al., SABCS 2026 poster P5-10-15, Figure 4 table and footnotes; Relay triplet deck, 27 Apr 2026, slides 16 and 20.")
plt.close(fig)

# ==============================================================================
# ## Figure 4. The 21% against 24% to 32%
#
# Sources first: the July 2025 data cut (Miami 2026 table) and the SABCS 2026 table.
# ==============================================================================

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

plt.close("all")                                                     # start with no open pictures
show_source("terso_miami2026_table.png", "PIKALO-1, Miami Breast Cancer Conference 2026, abstract 98 (cutoff 8 Jul 2025), efficacy table: triplet 4/17, all 4 unconfirmed (footnote c); ASCO 2026 abstract 1072 (13/48) is cited from its text.", 6.5)
show_source("terso_sabcs26_p11_table.png", "Brunet et al., SABCS 2026 poster P5-10-15, Figure 4 table (cutoff 25 Sep 2026): 60 mg 18/70 responders in all; 3 unconfirmed per the footnote, so 15/70 confirmed.", 8.0)

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

# ==============================================================================
# #### `Figure 4: tersolisib triplet ORR across data cuts (reported rates, 95% CI only),
# highlighting 21% vs 24-32%`
# ==============================================================================

# Chart: reported ORR per data cut with its 95% CI, a shaded band for the 24-32% all-response range, the confirmed-only
# points beside them, and a highlighted call-out on the 21%. Why: shows that the 21% and the 24-32% measure different things.
plt.close("all"); style()                                            # project style
# Methods: fig4_terso_orr_by_cut.png
# 1. Tersolisib triplet ORR counting all responses at each data cut that published counts: Miami 2026 abstract (cutoff Jul 2025, all doses), ASCO 2026 abstract (all doses, confirmation not stated), SABCS 2026 poster at 60 mg and at all doses (cutoff 25 Sep 2026).
# 2. Confirmed-only rates at SABCS 2026 = responders minus the unconfirmed responses in the poster's footnotes (15/70 at 60 mg; 49/191 at all doses).
# 3. Lines are exact (Clopper-Pearson) 95% confidence intervals; the shaded band spans the lowest to highest all-response rate.
# 4. Dashed lines: Relay's triplet ORR, 44% all responses (15/34) and 38% confirmed (13/34), from its deck (slide 16 and footnote).
fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))                       # project chart size
labels = ["Miami 2026\n(cutoff Jul 2025)", "ASCO 2026", "SABCS 2026\n60 mg", "SABCS 2026\nall doses"]   # x categories
allr = [100 * r.x / r.n for r in cuts.itertuples()]                  # all-response ORR at each cut
ax.axhspan(min(allr), max(allr), color=GOLD_PALE, lw=0, zorder=0)    # band: 24-32%
ax.text(2.42, min(allr) - 1.2, f"Band: all responses,\n{min(allr):.0f}% to {max(allr):.0f}% at every data cut",
        fontsize=7, color=GOLD_DARK, va="top", ha="left", fontweight="bold")  # band label, in clear space
for i, r in enumerate(cuts.itertuples()):
    pct = 100 * r.x / r.n                                            # the reported ORR
    lo95, hi95 = ci(r.x, r.n, 0.95)                                  # exact 95% CI
    ax.plot([i, i], [lo95, hi95], color=COL["ter3"], lw=1.4)         # 95% CI
    ax.plot(i, pct, "o", ms=7, mec=COL["ter3"], mfc="white", mew=1.6, zorder=3)      # ORR (all responses)
    ax.text(i - 0.08, pct, f"{pct:.0f}%  ({r.x}/{r.n})", fontsize=7, color=TXT["ter3"], va="center", ha="right")  # value label
    if r.cut in cuts_conf:                                           # confirmed-only rate beside it
        cx, cn = cuts_conf[r.cut]; cp = 100 * cx / cn
        ax.plot(i + 0.22, cp, "o", ms=7, mec=COL["ter3"], mfc=COL["ter3"], mew=1.6, zorder=3)
        ax.plot([i, i + 0.22], [pct, cp], color=COL["ter3"], lw=0.6, ls=":")   # same patients, two counting rules
c21 = 100 * cuts_conf["SABCS '26, 60 mg"][0] / cuts_conf["SABCS '26, 60 mg"][1]
ax.annotate(f"{c21:.0f}% = confirmed responses only (15/70)\nSame 70 patients, all responses: 26%",
            xy=(2.22, c21), xytext=(2.45, 8), fontsize=7, color=CRIMSON, fontweight="bold", ha="left", va="center",
            arrowprops=dict(arrowstyle="-|>", color=CRIMSON, lw=1.0),
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=CRIMSON, lw=0.9))     # the highlight
for v, lab in [(44.1, "Zovegalisib triplet, all responses 44%"), (38.2, "Zovegalisib triplet, confirmed 38%")]:
    ax.axhline(v, color=PLUM, lw=0.9, ls="--")                       # dashed reference line
    ax.text(1.12, v + 0.8, lab, fontsize=7, color=PLUM, ha="left", va="bottom")  # its label
ax.plot([], [], "o", mfc="white", mec=COL["ter3"], label="all responses"); ax.plot([], [], "o", mfc=COL["ter3"], mec=COL["ter3"], label="confirmed only")
ax.legend(loc="upper right", fontsize=7, handlelength=1)
ax.set_xticks(range(len(cuts))); ax.set_xticklabels(labels)
ax.set_xlim(-0.8, 3.75); ax.set_ylim(0, 60)
ax.grid(axis="x", visible=False)                                     # horizontal gridlines only
ax.set_ylabel("Tersolisib triplet ORR, % (line: exact 95% CI)")
assert [round(x) for x in allr] == [24, 27, 26, 32] and round(c21) == 21   # values quoted in the caption
legend = ("**Figure 4. The 21% is tersolisib's confirmed-only response rate; counting all responses, its triplet has held at 24% to "
          "32% at every data cut, so the response rate did not 'get worse'.** Open dots: reported objective response rate counting "
          "confirmed and unconfirmed responses (ASCO 2026 did not say which); filled dots beside the SABCS 2026 cuts: confirmed "
          "responses only, in the same patients (15/70 at 60 mg; 49/191 at all doses). Lines: exact 95% confidence intervals; "
          "responders/evaluable patients in brackets. The shaded band spans the all-response rates (24% to 32%). The first two cuts "
          "pool all doses (20 to 100 mg). Dashed plum lines: the zovegalisib + atirmociclib + fulvestrant triplet (n = 34), counting "
          "all responses (44%) and confirmed only (38%).")
show_plot(fig, "fig4_terso_orr_by_cut", legend,
          "PIKALO-1, Miami Breast Cancer Conference 2026 abstract 98 (Table); PIKALO-1, ASCO 2026 abstract 1072; Brunet et al., SABCS 2026 poster P5-10-15, Figure 4 and footnotes; Relay triplet deck, 27 Apr 2026, slide 16.")
plt.close(fig)

# ==============================================================================
# ## Figure 4b. The same, counting confirmed responses only
#
# Confirmed counts exist only at SABCS 2026: at the July 2025 cut all 4 tersolisib triplet
# responses were still awaiting confirmation, and the ASCO 2026 abstract did not say how many of
# its 13 were confirmed.
#
# Sources first: the Miami 2026 table with its footnote on unconfirmed responses, the SABCS 2026
# poster's footnote, and the footnote of Relay's deck slide 16.
# ==============================================================================

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

plt.close("all")                                                     # start with no open pictures
crop_once("relay_deck_s16_orr.png", (0.19, 0.93, 0.99, 0.985), "relay_deck_s16_footnote.png")    # 'ORR includes 2 unconfirmed PR'
show_source("terso_miami2026_table.png", "PIKALO-1, Miami 2026 abstract 98 (cutoff 8 Jul 2025), efficacy table: triplet ORR 24% (4/17), footnote c: 'Includes 4 uPR (ongoing, pending confirmation)', so 0 confirmed at that cut.", 6.5)
show_source("terso_sabcs26_p11_footnote.png", "Brunet et al., SABCS 2026 poster P5-10-15, Figure 4 footnote (cutoff 25 Sep 2026): unconfirmed responses per cohort; 3 of 18 at 60 mg and 13 of 62 at all doses, so 15/70 and 49/191 confirmed.", 8.0)
show_source("relay_deck_s16_footnote.png", "Relay triplet deck, 27 Apr 2026, slide 16 footnote: 'ORR includes 2 unconfirmed PR', so 13 of the 15 responses (38%) are confirmed.", 7.0)

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

# ==============================================================================
# #### `Figure 4b (final): y-axis starts just below 0 so the 0/17 point and its label clear the
# axis line`
# ==============================================================================

# Chart: as Figure 4, counting confirmed responses only: reported rate per data cut with its exact 95% CI, and Relay's
# confirmed rate as a dashed line. Why: the same comparison on the stricter counting rule.
plt.close("all"); style()                                            # project style
# Methods: fig4b_terso_confirmed_orr_by_cut.png
# 1. Tersolisib triplet, confirmed responses only, at each data cut that published counts: Miami 2026 abstract (cutoff Jul 2025, all doses: 4/17 responders, all 4 pending confirmation, so 0/17 confirmed), ASCO 2026 abstract (13/48, confirmation not stated, so no confirmed rate), SABCS 2026 poster (cutoff 25 Sep 2026: responders minus the unconfirmed responses in its footnotes, 15/70 at 60 mg and 49/191 at all doses).
# 2. Lines are exact (Clopper-Pearson) 95% confidence intervals.
# 3. Dashed line: Relay's zovegalisib triplet, confirmed 13/34 (deck slide 16: 15/34 responders, 2 unconfirmed); p-values in the caption are two-sided Fisher exact tests against it.
from scipy.stats import fisher_exact                                 # exact test for two response rates
conf_cuts = [  # label, confirmed responders (None = not reported), evaluable patients, note
    ("Miami 2026\n(cutoff Jul 2025)", 0, 17, "0/17 confirmed:\nall 4 responses still\npending confirmation"),
    ("ASCO 2026", None, 48, "confirmed count\nnot reported\n(13/48 in all)"),
    ("SABCS 2026\n60 mg", 15, 70, None),
    ("SABCS 2026\nall doses", 49, 191, None),
]
REL_CONF = (13, 34)                                                  # Relay triplet, confirmed
rel_pct = 100 * REL_CONF[0] / REL_CONF[1]
fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))                       # project chart size
for i, (lab, x, n, note) in enumerate(conf_cuts):
    if x is None:                                                    # nothing to plot
        ax.text(i, 3, note, fontsize=7, color=NOTE, ha="center", va="bottom", style="italic")
        continue
    pct = 100 * x / n; lo95, hi95 = ci(x, n, 0.95)                   # reported rate and its exact 95% CI
    ax.plot([i, i], [lo95, hi95], color=COL["ter3"], lw=1.4)         # 95% CI
    ax.plot(i, pct, "o", ms=7, mec=COL["ter3"], mfc=COL["ter3"], mew=1.6, zorder=3)   # confirmed ORR
    ax.text(i - 0.08, pct, f"{pct:.0f}%  ({x}/{n})", fontsize=7, color=TXT["ter3"], va="center", ha="right")
    if note:
        ax.text(i + 0.1, hi95 + 1.0, note, fontsize=7, color=NOTE, ha="left", va="bottom", style="italic")
ax.axhline(rel_pct, color=PLUM, lw=0.9, ls="--")                     # Relay, confirmed
ax.text(-0.75, rel_pct + 0.8, f"Zovegalisib triplet, confirmed {rel_pct:.0f}% ({REL_CONF[0]}/{REL_CONF[1]})", fontsize=7, color=PLUM, ha="left", va="bottom")
p60 = fisher_exact([[13, 21], [15, 55]])[1]; pall = fisher_exact([[13, 21], [49, 142]])[1]   # Relay vs tersolisib, confirmed
ax.annotate(f"Confirmed: 21% at 60 mg (15/70)\nvs zovegalisib 38%, p = {p60:.3f}",
            xy=(2, 100 * 15 / 70), xytext=(2.35, 6), fontsize=7, color=CRIMSON, fontweight="bold", ha="left", va="center",
            arrowprops=dict(arrowstyle="-|>", color=CRIMSON, lw=1.0),
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=CRIMSON, lw=0.9))   # the highlight
ax.set_xticks(range(len(conf_cuts))); ax.set_xticklabels([c[0] for c in conf_cuts])
ax.set_xlim(-0.8, 3.75); ax.set_ylim(-3, 60); ax.set_yticks(range(0, 61, 10))   # room below 0 for the 0/17 point
ax.grid(axis="x", visible=False)                                     # horizontal gridlines only
ax.set_ylabel("Tersolisib triplet ORR, confirmed only, %\n(line: exact 95% CI)")
assert (round(100 * 15 / 70), round(100 * 49 / 191), round(rel_pct), round(p60, 3), round(pall, 3)) == (21, 26, 38, 0.098, 0.147)
legend = ("**Figure 4b. Counting confirmed responses only, tersolisib's triplet is at 21% (60 mg) and 26% (all doses) at SABCS "
          "2026, against 38% for the zovegalisib triplet (p = 0.098 and 0.147); earlier data cuts give no usable confirmed rate.** "
          "Dots: reported objective response rate counting only confirmed responses; lines: exact 95% confidence intervals; "
          "responders/evaluable patients in brackets. At the July 2025 cut (Miami 2026, all doses 20 to 100 mg) all 4 responses "
          "were still awaiting confirmation, so 0/17 were confirmed; ASCO 2026 gave 13/48 responders without saying how many were "
          "confirmed. SABCS 2026 confirmed counts are the poster's responders minus its footnoted unconfirmed responses. Dashed plum "
          "line: zovegalisib + atirmociclib + fulvestrant, 13/34 confirmed (median follow-up 7.4 months). Tersolisib's most mature "
          "cohort (PIKALO-1 with palbociclib, 60 mg, 9.3 months) is at 33% confirmed (7/21). p = two-sided Fisher exact test.")
show_plot(fig, "fig4b_terso_confirmed_orr_by_cut", legend,
          "PIKALO-1, Miami Breast Cancer Conference 2026 abstract 98 (Table and footnote c); PIKALO-1, ASCO 2026 abstract 1072; Brunet et al., SABCS 2026 poster P5-10-15, Figure 4 and footnotes; Relay triplet deck, 27 Apr 2026, slide 16.")
plt.close(fig)

# ==============================================================================
# ## Figure 5. Baseline: who was treated
#
# Sources first: tersolisib poster Table 1, Relay's deck slide 14 (triplet demographics) and ESMO
# TAT 2026 slide 6.
# ==============================================================================

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

plt.close("all")                                                     # start with no open pictures
show_source("terso_sabcs26_p6_baseline.png", "Brunet et al., SABCS 2026 poster P5-10-15, Table 1: tersolisib triplet baseline by CDK4/6 inhibitor partner.", 8.0)
show_source("relay_deck_s14_baseline.png", "Relay triplet deck, 27 Apr 2026, slide 14 (SEC Form 8-K, Exhibit 99.2): prior CDK4/6i 59 (95.2%), fulvestrant or SERD 36 (58.1%), chemo/ADC 18 (29.0%), PI3Ki/AKTi 10 (16.1%), median 2 prior lines, 3+ lines 13 (21.0%).", 7.0)
show_source("relay_esmo_tat_slide6_baseline.png", "Varkaris et al., ESMO TAT 2026, slide 6: zovegalisib + fulvestrant baseline (400 mg BID fed, n = 60).")

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

# ==============================================================================
# #### `Figure 5: baseline characteristics (grouped bars), Relay triplet deck numbers`
# ==============================================================================

# Chart: grouped horizontal bars, % of patients per characteristic, one bar per regimen; 'n.r.' where a source is silent.
# Why: shares of patients compare directly as bar lengths; the table in Section 1 holds the same numbers.
from matplotlib.patches import Patch                                 # legend swatches
plt.close("all"); style()                                            # project style
# Methods: fig5_baseline.png
# 1. Baseline values come from Relay's triplet deck (27 Apr 2026, slide 14, n = 62), the tersolisib SABCS 2026 poster Table 1 (60 mg, n = 109) and Relay's ESMO TAT 2026 slide 6 (zovegalisib + fulvestrant 400 mg BID fed, n = 60).
# 2. Tersolisib values at 60 mg are pooled across its three CDK4/6i partners by weighting each partner's reported percentage by its n (50, 23, 36); prediabetes or diabetes adds prediabetes and type 2 diabetes.
# 3. Definitions differ by source: chemotherapy includes ADC for Relay; Relay's doublet counts prediabetes as BMI >= 30 or HbA1c >= 5.7%; tersolisib's 3+ prior lines is 0 because its eligibility allowed at most 2.
groups = [("Zovega triplet (n=62)", "Zovegalisib + atirmociclib + fulv (n = 62; median 2 prior lines)", "zov3"),
          ("Tersolisib triplet 60 mg (n=109)", "Tersolisib 60 mg + ET + CDK4/6i (n = 109; median 1 prior line)", "ter3"),
          ("Zovega doublet 400 fed (n=60)", "Zovegalisib + fulv, 400 mg BID fed (n = 60)", "zov2")]   # key, legend label, colour
chars = ["Prior CDK4/6i, %", "Prior SERD, %", "Prior chemo, %", "Prior PI3K/AKT inhibitor, %", "3+ prior lines, %",
         "Visceral mets, %", "Pre-DM or DM, %"]
names = {"Prior CDK4/6i, %": "Prior CDK4/6 inhibitor", "Prior SERD, %": "Prior fulvestrant or SERD", "Prior chemo, %": "Prior chemotherapy or ADC",
         "Prior PI3K/AKT inhibitor, %": "Prior PI3K or AKT inhibitor", "3+ prior lines, %": "3 or more prior lines",
         "Visceral mets, %": "Visceral metastases", "Pre-DM or DM, %": "Prediabetes or diabetes"}
fig, ax = plt.subplots(figsize=(5.4, 4.6))                           # seven groups of three bars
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
          bbox_to_anchor=(0.4, -0.11), fontsize=7, ncol=1, handlelength=1, frameon=False)   # swatch per regimen
assert (base.loc["Prior CDK4/6i, %", groups[1][0]], base.loc["Prior chemo, %", groups[1][0]]) == (63.4, 8.1)   # quoted below
legend = ("**Figure 5. Relay's triplet patients were more heavily pretreated than Lilly's: 95% had a prior CDK4/6 inhibitor "
          "(tersolisib 63%), 58% prior fulvestrant or a SERD (35%), 29% chemotherapy or an ADC (8%), 16% a prior PI3K or AKT "
          "inhibitor, and the median was 2 prior lines (1).** Bars show the % of patients with each characteristic; 'n.r.' marks a "
          "value the source does not report. Dark plum: zovegalisib + atirmociclib + fulvestrant triplet (n = 62). Gold: tersolisib "
          "60 mg + endocrine therapy + a CDK4/6 inhibitor (n = 109), pooled over palbociclib, ribociclib and abemaciclib by weighting "
          "each partner's % by its n; its eligibility allowed at most 2 prior lines and CDK4/6-naive patients. Light plum, for "
          "context: zovegalisib + fulvestrant at the Phase 3 dose (n = 60), where 'prediabetes' is BMI at least 30 or HbA1c at least "
          "5.7%.")
show_plot(fig, "fig5_baseline", legend,
          "Relay triplet deck, 27 Apr 2026, slide 14; Brunet et al., SABCS 2026 poster P5-10-15, Table 1; Varkaris et al., ESMO TAT 2026, slide 6.")
plt.close(fig)

# ==============================================================================
# ## Figure 6. Triplet tolerability
#
# Sources first: the tersolisib poster's safety page and Relay's deck slide 18 (treatment-related
# side effects, dose reductions and discontinuations).
# ==============================================================================

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

plt.close("all")                                                     # start with no open pictures
show_source("terso_sabcs26_p9_safety.png", "Brunet et al., SABCS 2026 poster P5-10-15, Table 2 and safety text: tersolisib triplet side effects by partner (60 mg, N = 109).", 8.0)
show_source("relay_deck_s18_traes.png", "Relay triplet deck, 27 Apr 2026, slide 18 (SEC Form 8-K, Exhibit 99.2): 40% grade 3+ TRAEs; zovegalisib reduced in 6 (9.7%), stopped in 2 (3.2%); no grade 3+ hyperglycemia; ALT/AST not among TRAEs in 15% or more.", 7.0)

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

# ==============================================================================
# #### `Figure 6: triplet tolerability, Relay vs tersolisib (grouped bars)`
# ==============================================================================

# Chart: grouped horizontal bars of regimen-level tolerability (% of patients), 'n.r.' where Relay is silent.
# Why: five rates on one scale; per-event rates follow in Figure 7.
from matplotlib.patches import Patch                                 # legend swatches
plt.close("all"); style()                                            # project style
# Methods: fig6_triplet_tolerability.png
# 1. Relay triplet (zovegalisib + atirmociclib + fulvestrant, n = 62): treatment-related rates from its deck (27 Apr 2026, slide 18): grade 3+ related AEs 40%, grade 3 hyperglycemia 0%, zovegalisib reduced 6/62, stopped 2/62.
# 2. Tersolisib triplet at 60 mg (n = 109): treatment-related rates from the SABCS 2026 poster's safety text: grade 3+ 69/109, ALT increased grade 3+ 5/109, hyperglycemia none grade 3+, tersolisib reduced 7/109, stopped 1/109.
# 3. 'n.r.' marks a rate Relay does not report for the triplet (ALT is not among its side effects in 15% or more).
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
            ax.text(0.8, y, "n.r. (below 15% any grade)", fontsize=7, color=TXT[ck], va="center")   # not reported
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
          "both), neither causes grade 3+ hyperglycemia, and tersolisib has 5% grade 3+ ALT increases.** Bars show the % of "
          "patients; all rates are for side effects the investigators judged treatment-related. Dark plum: zovegalisib + atirmociclib "
          "+ fulvestrant (n = 62, median third line, follow-up 7.4 months); ALT increase is not among its side effects in 15% or "
          "more of patients, so its grade 3+ rate is not reported. Gold: tersolisib 60 mg + endocrine therapy + palbociclib, "
          "ribociclib or abemaciclib (n = 109, median second line; median exposure about 4 to 6 months). Neutropenia is mainly the "
          "CDK partner's effect: grade 3+ in 26% on the zovegalisib triplet (CDK4-selective atirmociclib) and 53% on tersolisib's.")
show_plot(fig, "fig6_triplet_tolerability", legend,
          "Relay triplet deck, 27 Apr 2026, slide 18; Brunet et al., SABCS 2026 poster P5-10-15, Table 2 and safety text.")
plt.close(fig)

# ==============================================================================
# ## Figure 7. Triplet side effects, event by event
#
# Sources first: the tersolisib poster's Table 2 by CDK4/6 partner, the table on Relay's deck
# slide 18 (every treatment-related side effect in 15% or more of patients; ALT/AST increase and
# stomatitis are not on it, so each was below 15%), and slide 15 (about 2.5-fold higher
# zovegalisib exposure with atirmociclib).
# ==============================================================================

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

plt.close("all")                                                     # start with no open pictures
crop_once("terso_sabcs26_p9_safety.png", (0, 0.12, 0.77, 0.86), "terso_sabcs26_p9_table.png")  # Table 2 only
crop_once("relay_deck_s18_traes.png", (0, 0, 0.70, 1.0), "relay_deck_s18_table.png")             # the TRAE table with its title and notes
show_source("terso_sabcs26_p9_table.png", "Brunet et al., SABCS 2026 poster P5-10-15, Table 2: side effects of any cause by CDK4/6 inhibitor partner (60 mg columns summed for Figure 7).", 7.5)
show_source("relay_deck_s18_table.png", "Relay triplet deck, 27 Apr 2026, slide 18: every treatment-related side effect seen in 15% or more of 62 patients; ALT/AST increase and stomatitis are not on the list, so each was below 15%.", 6.0)
show_source("relay_deck_s15_pk.png", "Relay triplet deck, 27 Apr 2026, slide 15: about 2.5-fold higher zovegalisib exposure with atirmociclib.", 6.0, max_px=1100)

# ==============================================================================
# *Back in the earlier Python, with its variables.*
# ==============================================================================

# ==============================================================================
# #### `Figure 7: triplet side effects per event, zovegalisib vs tersolisib (any grade with grade
# 3+ part)`
# ==============================================================================

# Chart: grouped horizontal bars, any grade (light) with the grade 3+ part (dark) drawn over it, triplet against triplet.
# Why: per-event rates show where each regimen's burden lies; a table would also work.
from matplotlib.patches import Patch                                 # legend swatches
plt.close("all"); style()                                            # project style
# Methods: fig7_triplet_side_effects.png
# 1. Zovegalisib triplet: treatment-related side effects in 15% or more of 62 patients (Relay triplet deck, 27 Apr 2026, slide 18); stomatitis and ALT/AST increase are not in that table, so they are drawn as hatched outlines to 15%.
# 2. Tersolisib 60 mg triplet: side effects of any cause, summed over palbociclib, ribociclib and abemaciclib from the SABCS 2026 poster, Table 2 (n = 109).
# 3. Light bars are any grade, dark bars grade 3 or higher.
shade = {"zov": (PLUM_LIGHT, PLUM, PLUM), "ter": (GOLD, GOLD_MID, GOLD_DARK)}   # any-grade fill, grade 3+ fill, text
fig, ax = plt.subplots(figsize=(5.3, 4.6))                           # eight events
h = 0.36                                                             # bar thickness
for gi, k in enumerate(["zov", "ter"]):
    light, dark, txt = shade[k]
    for ri, e in enumerate(ev):
        y = len(ev) - 1 - ri + (0.5 - gi) * h                        # zovegalisib above, tersolisib below
        v, v3 = cls.loc[e, f"{k}_any"], cls.loc[e, f"{k}_g3"]
        if pd.isna(v):
            ax.barh(y, 15, height=h, facecolor="none", edgecolor=light, hatch="////", linewidth=0.8)   # < 15%, not listed
            ax.text(16, y, "<15% (not listed)", fontsize=7, color=txt, va="center")
            continue
        ax.barh(y, v, height=h, color=light, edgecolor="white", linewidth=0.5)               # any grade
        if v3 > 0:
            ax.barh(y, v3, height=h, color=dark, edgecolor="white", linewidth=0.5)           # grade 3+
        ax.text(v + 1.2, y, f"{v:.0f}%" + (f"  (grade 3+ {v3:.0f}%)" if v3 >= 1 else ""), fontsize=7, color=txt, va="center")
ax.set_yticks(range(len(ev))); ax.set_yticklabels(ev[::-1])
ax.set_xlim(0, 90); ax.set_ylim(-0.6, len(ev) - 0.4)
ax.grid(axis="y", visible=False)                                     # vertical gridlines only
ax.set_xlabel("% of patients")
ax.legend(handles=[Patch(color=PLUM_LIGHT, label="Zovegalisib + atirmociclib + fulv (n = 62), drug-related"),
                   Patch(color=GOLD, label="Tersolisib 60 mg + ET + CDK4/6i (n = 109), any cause"),
                   Patch(color=NOTE, label="darker part of a bar: grade 3 or higher")],
          loc="upper center", bbox_to_anchor=(0.4, -0.11), fontsize=7, handlelength=1, frameon=False)
assert (cls.loc["Rash", "zov_any"], round(cls.loc["Rash", "ter_any"]), cls.loc["Hyperglycemia", "zov_g3"], cls.loc["Hyperglycemia", "ter_g3"]) == (34, 9, 0, 0)
legend = ("**Figure 7. Triplet against triplet, the zovegalisib regimen has more rash (34% vs 9%), diarrhea and fatigue; the "
          "tersolisib regimen has more neutropenia, nausea, stomatitis and liver-enzyme rises; hyperglycemia is similar (23% vs 19%) "
          "and never grade 3+.** Light bars: % of patients with the side effect at any grade; dark part: grade 3 or higher. Plum: "
          "zovegalisib (100 to 200 mg twice daily, exposure raised about 2.5-fold by atirmociclib) + atirmociclib + fulvestrant, "
          "counting only side effects judged drug-related and listed only if seen in 15% or more (hatched outline: not listed, so "
          "below 15%). Gold: tersolisib 60 mg with palbociclib, ribociclib or abemaciclib, counting side effects of any cause, which "
          "raises its rates; abemaciclib drives much of its diarrhea (83% with abemaciclib vs 30% to 32% with the others), and the "
          "CDK4/6 partners drive its neutropenia. Tersolisib's own drug-related rates, where given: diarrhea 46%, neutropenia 69%, "
          "nausea 29%, fatigue 24%, hyperglycemia 18%.")
show_plot(fig, "fig7_triplet_side_effects", legend,
          "Relay triplet deck, 27 Apr 2026, slide 18; Brunet et al., SABCS 2026 poster P5-10-15, Table 2 and safety text.")
plt.close(fig)

# ==============================================================================
# ## Figure 8. Kinase vs non-kinase PIK3CA mutations, both drugs
#
# The three waterfalls used, first: Lilly's ctDNA waterfall (SABCS 2026 poster, Figure 3), whose
# two tile rows give each tersolisib patient's PIK3CA domain and best response; ESMO TAT 2026
# slide 8 (zovegalisib + fulvestrant, per-patient kinase / non-kinase and best response); and
# Relay's triplet deck slide 16.
# ==============================================================================

# ==============================================================================
# *A separate Python from here: the variables above aren't in it.*
# ==============================================================================

plt.close("all")                                                     # start with no open pictures
crop_once("terso_sabcs26_p10_ctdna_waterfall.png", (0.0, 0.72, 0.69, 0.875), "terso_sabcs26_p10_ctdna_tiles.png")    # tile rows and legend, enlarged
show_source("terso_sabcs26_p10_ctdna_waterfall.png", "Brunet et al., SABCS 2026 poster P5-10-15, Figure 3: ctDNA waterfall of 94 tersolisib triplet patients (all doses) with each patient's PIK3CA domain (kinase, helical, multiple) and best overall response underneath.", 8.0)
show_source("terso_sabcs26_p10_ctdna_tiles.png", "Same figure, enlarged: the domain row (top) and best-response row (bottom), one column per patient; palbociclib n = 51, ribociclib n = 20, abemaciclib n = 23.", 8.0)
show_source("relay_esmo_tat_slide8_rows.png", "Varkaris et al., ESMO TAT 2026, slide 8 (detail): zovegalisib + fulvestrant 400 mg BID fed, per-patient PIK3CA kinase (K) / non-kinase (NK) and best response; PRs 12 of 19 K, 3 of 12 NK.", 8.0)
show_source("relay_deck_s16_mutation_rows.png", "Relay triplet deck, 27 Apr 2026, slide 16 (detail): zovegalisib + atirmociclib + fulvestrant, kinase 44% (8/18), non-kinase 44% (7/16).", 7.0)

# ==============================================================================
# ### Counting tersolisib's responses by domain
#
# Lilly reports no response rate by domain. The cell below reads the 94 tile pairs from the
# screenshot of poster Figure 3, assigns each tile to the nearest legend colour, checks the totals
# against numbers printed on the poster (panels of 51, 20 and 23 patients; panel B: 1 CR/uCR, 41
# PR/uPR, 36 SD, 13 PD), and draws every tile with the label read for it. Responders are CR, PR or
# uPR, as in Lilly's own response tables. The 94 patients are those with baseline ctDNA (PIK3CA
# VAF at least 0.4%), at all doses and with all three CDK4/6 partners.
# ==============================================================================

# Reads poster Figure 3A from its screenshot: under each patient's bar sit two coloured tiles, PIK3CA domain and best overall
# response (BOR). The legend colours are the PDF's own fill colours; each tile is assigned to the nearest legend colour.
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
img = np.asarray(Image.open(SHOTS / "terso_sabcs26_p10_ctdna_waterfall.png").convert("RGB")).astype(int)
DOM = {"Kinase": (0, 123, 138), "Helical": (232, 119, 34), "Multiple": (191, 154, 193)}
BOR = {"CR": (255, 224, 0), "PR": (194, 200, 111), "uPR": (147, 201, 84), "SD": (50, 80, 46),
       "SD 24+ wk": (197, 224, 180), "PD": (47, 85, 152), "NE": (190, 190, 190)}
def nearest(px, pal, tol=30):
    name, dist = min(((k, np.abs(px - np.array(c)).max()) for k, c in pal.items()), key=lambda t: t[1])
    return name if dist <= tol else None
def pal_mask(pal):                                                   # pixels within 12 of any palette colour
    return np.any([np.abs(img - np.array(c)).max(axis=2) <= 12 for c in pal.values()], axis=0)
dmask, bmask = pal_mask(DOM), pal_mask(BOR)                          # computed once
dom_rows = np.where(dmask.sum(axis=1) > 200)[0]                      # the domain tile row (legend squares are too few)
y_dom = (dom_rows.min() + dom_rows.max()) // 2
row = [nearest(px, DOM) for px in img[y_dom]]
tiles, start = [], None                                              # runs of one domain colour, at least 8 px wide
for x, lab in enumerate(row + [None]):
    if start is not None and lab != cur:
        if x - start >= 8: tiles.append((start, x - 1, cur))
        start = None
    if lab is not None and start is None: start, cur = x, lab
x0, x1 = tiles[0][0], tiles[-1][1]
bor_rows = []                                                        # the best-response row: the first band of response colours below
for y in range(dom_rows.max() + 1, dom_rows.max() + 120):
    if bmask[y, x0:x1].sum() > 200: bor_rows.append(y)
    elif bor_rows: break
y_bor = (min(bor_rows) + max(bor_rows)) // 2
steps = np.diff([t[0] for t in tiles])                               # tile-to-tile spacing
breaks = [i + 1 for i, g in enumerate(steps) if g > 1.4 * np.median(steps)]       # wider spacing separates the three panels
partner = np.repeat(["palbociclib", "ribociclib", "abemaciclib"], np.diff([0, *breaks, len(tiles)]))
terso_tiles = pd.DataFrame({"patient": range(1, len(tiles) + 1), "partner": partner, "domain": [t[2] for t in tiles],
                            "bor": [nearest(img[y_bor, (a + b) // 2], BOR) for a, b, _ in tiles]})
terso_tiles["responder"] = terso_tiles.bor.isin(["CR", "PR", "uPR"]); terso_tiles["confirmed"] = terso_tiles.bor.isin(["CR", "PR"])
# checks against numbers printed on the poster: panel sizes n = 51, 20, 23; panel B: CR/uCR 1, PR/uPR 41, SD (all) 36, PD 13
bc = terso_tiles.bor.value_counts()
assert terso_tiles.partner.value_counts().to_dict() == {"palbociclib": 51, "ribociclib": 20, "abemaciclib": 23}
assert (bc["CR"], bc["PR"] + bc["uPR"], bc["SD"] + bc["SD 24+ wk"], bc["PD"]) == (1, 41, 36, 13)
print(pd.crosstab(terso_tiles.domain, terso_tiles.bor, margins=True)[[*BOR, "All"]].to_string(), "\n")
terso_dom = terso_tiles.groupby("domain").agg(n=("patient", "size"), resp=("responder", "sum"), conf=("confirmed", "sum"))
terso_dom["orr_%"] = (100 * terso_dom.resp / terso_dom.n).round(1); terso_dom["orr_conf_%"] = (100 * terso_dom.conf / terso_dom.n).round(1)
print(terso_dom.to_string(), "\n")
K, Hl = terso_dom.loc["Kinase"], terso_dom.loc["Helical"]
terso_p = fisher_exact([[K.resp, K.n - K.resp], [Hl.resp, Hl.n - Hl.resp]])[1]
terso_p_conf = fisher_exact([[K.conf, K.n - K.conf], [Hl.conf, Hl.n - Hl.conf]])[1]
print(f"Fisher exact, kinase vs helical: all responses p = {terso_p:.3f}; confirmed only p = {terso_p_conf:.3f}")
print(f"PD as best response: kinase {int((terso_tiles.domain.eq('Kinase') & terso_tiles.bor.eq('PD')).sum())}/{int(K.n)}, helical {int((terso_tiles.domain.eq('Helical') & terso_tiles.bor.eq('PD')).sum())}/{int(Hl.n)}")
print("\nresponders/n by partner:\n", terso_tiles.groupby(["partner", "domain"]).responder.agg(["sum", "size"]).unstack("domain").to_string())
terso_tiles.to_csv("tersolisib_ctdna_waterfall_domain_by_response.csv", index=False)
# reading check: the two tile rows of each panel, with the label read for every tile underneath
plt.close("all")
fig, axs = plt.subplots(3, 1, figsize=(8, 4.2), dpi=200)
ab = {"Kinase": "K", "Helical": "H", "Multiple": "M", "CR": "CR", "PR": "PR", "uPR": "uPR", "SD": "SD", "SD 24+ wk": "SD+", "PD": "PD", "NE": "NE"}
y_top, y_bot = dom_rows.min() - 2, max(bor_rows) + 2
for ax, (i0, i1) in zip(axs, [(0, breaks[0]), (breaks[0], breaks[1]), (breaks[1], len(tiles))]):
    xa = tiles[i0][0] - 4; xb = xa + 51 * np.median(steps) + 8       # same scale for every panel
    ax.imshow(img[y_top:y_bot, xa:tiles[i1 - 1][1] + 4].astype(np.uint8), extent=(xa, tiles[i1 - 1][1] + 4, y_bot, y_top))
    for j in range(i0, i1):
        cx = (tiles[j][0] + tiles[j][1]) / 2
        ax.text(cx, y_bot + 10, ab[terso_tiles.domain[j]], ha="center", va="top", fontsize=6)
        ax.text(cx, y_bot + 50, ab[terso_tiles.bor[j]], ha="center", va="top", fontsize=5, rotation=90)
    ax.set_xlim(xa, xb); ax.set_ylim(y_bot + 140, y_top); ax.axis("off")
    ax.set_title(f"{terso_tiles.partner[i0]} (n = {i1 - i0}): domain and best-response tiles, with the label read for each", fontsize=7, loc="left", pad=2)
fig.subplots_adjust(hspace=0.35, left=0.01, right=0.99, top=0.95, bottom=0.01)

# ==============================================================================
# ### Figure 8
#
# With fulvestrant alone, zovegalisib's responses lean to kinase-domain mutations (10/15 vs 2/16
# at 600 mg fasted, p = 0.003; 12/19 vs 3/12 at the Phase 3 dose, p = 0.066), though Relay reports
# similar median PFS at the Phase 3 dose (11.2 vs 11.0 months). Tersolisib's triplets lean the
# same way, and more strongly (26/46 kinase vs 11/42 helical, p = 0.005). Only the zovegalisib +
# atirmociclib triplet responds equally (8/18 vs 7/16, p = 1.0).
# ==============================================================================

# Chart: reported (or counted) ORR with its exact 95% CI per regimen and mutation class; filled = kinase domain,
# open = non-kinase (zovegalisib) or helical (tersolisib), square = tersolisib patients with more than one PIK3CA mutation.
# Why: the question is whether each drug's responses depend on the mutation's domain; paired rows per regimen make that direct.
plt.close("all"); style()                                            # project style
# Methods: fig8_kinase_vs_nonkinase.png
# 1. Zovegalisib + fulvestrant 600 mg BID fasted: kinase 10/15 confirmed (Relay ASCO 2025 release); non-kinase 2/16 = 12/31 overall minus kinase.
# 2. Zovegalisib + fulvestrant 400 mg BID fed: partial responses by kinase / non-kinase counted from the per-patient rows of ESMO TAT 2026 slide 8.
# 3. Zovegalisib + atirmociclib + fulvestrant: 8/18 kinase and 7/16 non-kinase (Relay triplet deck, 27 Apr 2026, slide 16).
# 4. Tersolisib + endocrine therapy + CDK4/6 inhibitor, all doses: the 94 patients of the SABCS 2026 poster's ctDNA waterfall (Figure 3), domain and best response read tile by tile in the cell above; responders = CR, PR or uPR.
# 5. Lines are exact (Clopper-Pearson) 95% confidence intervals; p-values are two-sided Fisher exact tests, kinase against non-kinase (or helical) within each regimen.
rows8 = []                                                           # label, responders, n, colour key, marker
for r, ck in zip(kin.itertuples(), ["zov2", "zov2", "zov3"]):
    name = f"{r.regimen}, {r.dose_cut.split(' (')[0]}"
    rows8 += [(f"{name}\nkinase", r.k_x, r.k_n, ck, "filled", r.fisher_p), ("non-kinase", r.nk_x, r.nk_n, ck, "open", None)]
td = terso_dom
rows8 += [("Tersolisib + ET + CDK4/6i, all doses\n(ctDNA subset), kinase", int(td.loc["Kinase", "resp"]), int(td.loc["Kinase", "n"]), "ter3", "filled", terso_p),
          ("helical", int(td.loc["Helical", "resp"]), int(td.loc["Helical", "n"]), "ter3", "open", None),
          ("multiple mutations", int(td.loc["Multiple", "resp"]), int(td.loc["Multiple", "n"]), "ter3", "square", None)]
fig, ax = plt.subplots(figsize=(5.3, 4.5))                           # four regimens
y, ticks, tlabels, tcols = 10.0, [], [], []
for i, (lab, x, n, ck, mk, p) in enumerate(rows8):
    if i > 0 and mk == "filled": y -= 0.6                            # space between regimens
    pct = 100 * x / n; lo95, hi95 = ci(x, n, 0.95)
    ax.plot([lo95, hi95], [y, y], color=COL[ck], lw=1.4, solid_capstyle="butt")   # 95% CI
    ax.plot(pct, y, "s" if mk == "square" else "o", ms=6.5 if mk == "square" else 7, mec=COL[ck],
            mfc="white" if mk == "open" else COL[ck], mew=1.6, zorder=3)
    ax.text(hi95 + 1.2, y, f"{pct:.0f}% ({x}/{n})", fontsize=7, color=TXT[ck], va="center")
    if p is not None:
        ax.text(101, y - 0.4, f"p = {p:.3f}" if p < 0.999 else "p = 1.0", fontsize=7, color=NOTE, va="center", ha="right")
    ticks.append(y); tlabels.append(lab); tcols.append(TXT[ck]); y -= 0.8
ax.set_yticks(ticks); ax.set_yticklabels(tlabels)
for t, c in zip(ax.get_yticklabels(), tcols): t.set_color(c)
ax.set_xlim(0, 102); ax.set_ylim(y + 0.3, 10.5)
ax.grid(axis="y", visible=False)                                     # vertical gridlines only
ax.set_xlabel("Objective response rate, % (line: exact 95% CI)")
assert (kin.fisher_p.tolist(), round(terso_p, 3), int(td.loc["Kinase", "resp"]), int(td.loc["Helical", "resp"])) == ([0.003, 0.066, 1.0], 0.005, 26, 11)
legend = ("**Figure 8. Tersolisib's triplet responses lean heavily to kinase-domain tumours (57% vs 26% in helical, p = 0.005), as "
          "zovegalisib's do with fulvestrant alone; the zovegalisib + atirmociclib triplet is the exception, responding equally in "
          "kinase and non-kinase tumours (44% vs 44%).** Filled dots: tumours with a kinase-domain PIK3CA mutation (e.g. H1047R); "
          "open dots: non-kinase for zovegalisib (helical such as E545K, and other domains), helical for tersolisib; square: "
          "tersolisib patients with more than one mutation. Lines: exact 95% confidence intervals; responders/patients in brackets; "
          "p = Fisher exact test within each regimen. Light plum: zovegalisib + fulvestrant at 600 mg twice daily fasted (confirmed "
          "responses) and at the Phase 3 dose of 400 mg twice daily fed (best response counted from slide 8; Relay reports median "
          "PFS 11.2 months kinase vs 11.0 non-kinase at this dose). Dark plum: the zovegalisib + atirmociclib + fulvestrant triplet. "
          "Gold: tersolisib + endocrine therapy + palbociclib, ribociclib or abemaciclib at 20 to 100 mg, the 94 patients with "
          "baseline ctDNA in Lilly's waterfall, counted tile by tile (Lilly reports no rates by domain); responses include "
          "unconfirmed ones (confirmed only: 37% vs 19%, p = 0.097), and progression was the best response in 12 of 42 helical vs "
          "1 of 46 kinase patients. This subset responded more than tersolisib's full 191 patients (45% vs 32%), so compare the "
          "kinase-helical gap within each drug rather than rates across drugs.")
show_plot(fig, "fig8_kinase_vs_nonkinase", legend,
          "Relay press release, ASCO 2025 (kinase 10/15; overall 12/31); Varkaris et al., ESMO TAT 2026, slide 8 and release (PFS by mutation type); Relay triplet deck, 27 Apr 2026, slide 16; Brunet et al., SABCS 2026 poster P5-10-15, Figure 3 (domain and best-response tiles, counted).")
plt.close(fig)


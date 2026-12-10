# Zovegalisib PK/PD model, version 40

Everything for version 40 is in this folder. The once-daily forecast is unchanged: 400 mg once daily with food, **about
45%** at week 12 (80% range 28% to 62%), read between the 100 mg and 400 mg twice-daily arms, with the 300 mg arm's 6 of
6 left out of the response curve. Version 40 dates the once-daily cohort's opening and the ASH data cut from Relay's
2026 conference remarks, so the counts expected at ASH change: about 14 once-daily patients with a scan (was 9), and
more follow-up for the 32 Part 1 patients.

**To read the findings:**

| File | What it is |
|---|---|
| `zovegalisib_ash_preview_v40.pdf`, `.html` | **The ASH preview** (24 pages): 9 figures, from exposure to the response forecast with its lesion-size caveat, the comparison with alpelisib, what ASH and later data may show, and the response rate to expect for all 32 Part 1 patients. Made from `ash_preview_v40.ipynb` |
| `zovegalisib_full_report_v40.pdf`, `.html` | The whole main notebook as a report without code (149 pages): each section opens with a summary, every chart has its title, a full legend and its source under it, source screenshots where they are used, and every linked primary source listed at the end |
| `zovegalisib_appendix_report_v40.pdf`, `.html` | The same for the appendix notebook (192 pages) |

**To run or change the code, download `zovegalisib_v40_run.zip`** (16 MB): click it in the file list, then the
download button (*Download raw file*). It holds all three notebooks, saved with their charts and tables, the same code
as `.py` files, `requirements.txt`, `fonts/`, `sources/` and `HOW_TO_RUN.md` with the Mac and Windows steps.

| File or folder | What it is |
|---|---|
| `ash_preview_v40.ipynb` | The ASH preview as a standalone notebook with editable code: its own data, the PK rebuild, the response curve, the forecast, the 32-patient Part 1 forecast and the 9 figures. Its last cell checks that its numbers match the main report |
| `zovegalisib_pkpd_model_v40.ipynb` | The main report: summary of the findings, then Sections 0 to 8 |
| `zovegalisib_pkpd_appendix_v40.ipynb` | The appendix: Sections A0 to A12 (version 10 in full, behind the frozen forecast), A13 (the main report's curve with the 300 mg arm left out, at half weight and in full), A14 (how the ranges of Plot 3.3a are calculated) and A15 (maps of blood level and lesion size) |
| `*.html` (same names) | The notebooks as web pages, with all outputs |
| `*.py` (same names) | The same code as plain Python files |
| `figures_main/` | Every chart of the main report, as PNG (300 dpi) and PDF |
| `figures_appendix/` | Every chart of the appendix (names with an A, as in `plot_A2.5.png`), as PNG (300 dpi) and PDF |
| `figures_preview/` | The 9 figures of the ASH preview, as PNG (300 dpi) and PDF |
| `sources/` | Screenshots of the source documents (53), shown inside the notebooks |
| `fonts/` | The brand fonts the charts use (SIL Open Font License; licences included) |
| `*_gen25.csv`, `*_gen10.csv` | Result tables. The model did not change, so they keep their version 25 and version 10 names; the `_gen25` tables now hold version 40's Part 1 counts |

## What changed in version 40

- **When the once-daily cohort opened (Section 3h, full report pages 65 to 70).** Between 15 April and 15 May 2026 (`QD_START_RANGE`, middle 1 May;
  it was 15 May). Part 1 was full by the 15 April cutoff; both expansion doses were enrolling by 19 May (ISSVA call); on
  3 June management said the expansions had started "a couple of months ago or a month or so ago" (Jefferies); in
  September it said they opened around the May disclosure and that once daily is prioritised (Morgan Stanley). A
  footnote in the May investor deck saying the once-daily cohort was "yet to be initiated" is read as left over from
  an older slide. Each simulated cohort now opens on its own day in the window.
- **When the ASH data cut falls (Sections 3h and 4; full report page 76 for Part 1).** Between 27 October and 24 November 2026 (`CUT_DATES`, middle
  10 November; it was 16 September to 11 November). In May the release came 34 days after the cut (15 April to 19 May);
  the same gap before the 14 December talk gives 10 November. Relay has not given the date; in September management
  said only "wherever we do the data cut".
- **Four new source screenshots** from the conference transcripts (ISSVA call 19 May: cutoff 15 April and enrolment at
  both expansion doses; Jefferies 3 June: expansions started; Morgan Stanley 16 September: opened around May, once daily
  prioritised). The existing Morgan Stanley screenshot already holds "wherever we do the data cut"; its caption now says
  so. The settings table cites them in place of the ISSVA p. 72 excerpt, which is about exposure, not the opening.
- **New numbers at ASH:**

  | Count at ASH | Version 39 | Version 40 |
  |---|---|---|
  | Once-daily patients enrolled at the cut | about 20 | about 25.5 (80% range 19 to 32) |
  | Once-daily patients with a week-12 scan | about 9 | about 14 (80% range 9 to 19) |
  | Responders among them that fit the forecast | 2 to 6 of 9 | 3 to 10 of 14 |
  | Observed once-daily rate, 80% range | 17% to 75% | 20% to 69% |
  | Part 1: ever responded by the cut | 24.3 of 32 (76%) | 24.9 of 32 (78%) |
  | Part 1: confirmed by the cut | 20.4 of 32 (64%) | 21.5 of 32 (67%) |
  | Part 1: chance of 19 or more confirmed | 78% | 90% |

  The first-scan counts (about 17.8 of 32) and the once-daily response chance (about 45%) do not change.

## What changed in version 39

- **Plot 1.2a (Section 1a, full report page 22): lesion size within each arm.** One least-squares fit with its own level
  per arm and one shared slope against log10 lesion volume. At the same dose, a lesion ten times larger shrank about
  **13 points less** by week 12 (80% range 5 to 22 from 2,000 re-runs within arms; positive in 98%). At the same 1 L
  lesion: 100 mg -14%, 300 mg -41%, 400 mg -28%. Plot 1.2 and 1.2a now have readable tick labels (0.1 L, 1 L, ...).
- **Section 6b, new part: "Exposure or lesion size: which matters more? And is it the same for alpelisib?"** (pages 109
  to 111).

  | Comparison (two-input fit, 20 patients) | Blood level (exposure) | Lesion size |
  |---|---|---|
  | Effect on the week-12 change | -10.9 points per doubling | +15.9 points per tenfold |
  | A typical difference between two patients | 8 points (x 1.68) | 9 points (x 3.8) |
  | Over the range seen | 18 points (100 to 400 mg as taken) | 10 points (middle half), 36 points (0.1 to 18 L) |
  | Share of the spread explained alone (both: 40%) | 24% | 28% |

  So in Part 1 exposure and lesion size matter about equally. For alpelisib, the FDA review (printed p. 57, new
  screenshot) names the same two factors: children on 50 mg (less than a third of the adults' exposure) responded 7 of
  23 (30%) against 5 of 9 adults on 250 mg (56%), even though the adults had the largest lesions; among the children,
  the 6 to 11 year-olds had the largest lesions (median 993 mL) and the lowest response (1 of 7); and the FDA found
  limited shrinkage at 50 mg in some patients with lesions over 1,000 mL (exploratory, small groups).
- No forecast changes.

## What changed in version 38

- **Worked example in Section 3b: the lesion-size odds ratio, two ways** (full report, pages 53 to 54).
  - Plain words first: chance = responders out of everyone; odds = responders against non-responders; odds ratio = one
    group's odds divided by another's.
  - **Way 1, split and count:** the 14 fitted patients cut at the middle lesion size (0.85 L) give 3 responders and 4
    non-responders in each half, so the odds ratio is 1.0 (no difference). A table shows the two halves, including their
    dose mix (3 and 4 patients on 400 mg).
  - **Why the model does not split:** a split treats 0.9 L and 18 L alike, and it mixes in the dose.
  - **Way 2, the model:** a tenfold larger lesion is 1.71 steps of the lesion-size input; the single best curve
    (slope -0.6) multiplies the odds by 0.36, and the middle of all plausible curves by 0.25 (80% range 0.05 to 1.4;
    83% of curves below 1).
  - **From odds ratio to chance:** at a 60% chance the odds are 1.5; times 0.25 gives 0.375, a 27% chance (28% with the
    unrounded 0.254).
  - Checks stop the run if any of these numbers change.
- No forecast changes.

## What changed in version 37

- **A table of Part 1 patients by arm**, in Section 1b of the main report and in Section 6 of the ASH preview (both
  reports show it):

  | Arm | Patients in Part 1 (slide 10) | Scanned by the cutoff, shown in May (slide 7) | Week-12 responders shown in May | Not yet scanned: the last 12 | Share of the last 12 | Share of the first 20 |
  |---|---|---|---|---|---|---|
  | 100 mg BID | 11 | 7 | 2 of 7 (29%) | 4 | 33% | 35% |
  | 300 mg BID | 11 | 6 | 6 of 6 (100%) | 5 | 42% | 30% |
  | 400 mg BID | 10 | 7 | 4 of 7 (57%) | 3 | 25% | 35% |
  | All | 32 | 20 | 12 of 20 (60%) | 12 | 100% | 100% |

  The split of the last 12 is not published by Relay: it is each arm's size minus its scanned patients. Checks stop the
  run if any count changes.
- **Smaller notebook files**, so they open faster (for example in Positron):

  | Notebook | Version 36 | Version 37 |
  |---|---|---|
  | Main report (`.ipynb`) | 23.4 MB | 8.0 MB |
  | Appendix (`.ipynb`) | 16.6 MB | 5.2 MB |
  | ASH preview (`.ipynb`) | 4.8 MB | 1.7 MB |

  How: charts are shown on screen at 120 dots per inch (was 200) as PNG pictures with 256 colours (setting
  `CHART_COLOURS`; `None` restores the old full-colour display). Source screenshots are shown as PNG pictures with 64
  colours, at most 1,000 pixels wide (settings `SOURCE_COLOURS`, `SOURCE_WIDTH`), instead of being redrawn as charts.
  The saved chart files (PNG at 300 dpi, PDF) and the reports keep full quality.
- No forecast changes.

## What changed in version 36

- **A new Section 6 in the ASH preview: all 32 Part 1 patients.** At ASH, Relay will update Part 1 with all 32 patients
  (the 20 scanned by the April cutoff and 12 more: 4 on 100 mg, 5 on 300 mg and 3 on 400 mg twice daily). The section
  gives the response rate to expect, counted three ways, with an 80% range over 20,000 simulated worlds:

  | Rate, all 32 Part 1 patients | Responders | Rate | 80% range | 19 or more (59%) |
  |---|---|---|---|---|
  | At the first scan (week 12) | 17.7 | 55% | 47% to 62% | 35% of worlds |
  | Ever responded by the data cut | 24.3 | 76% | 66% to 84% | 99% |
  | Confirmed by the data cut (two scans in a row) | 20.4 | 64% | 53% to 72% | 78% |

  By arm, at the first scan: 100 mg about 32%, 300 mg about 77% (down from 6 of 6) and 400 mg about 57%; confirmed by the
  data cut: 52%, 74% and 65%.
- **Same model as the main report's Section 4.** New 100 mg and 400 mg patients borrow a same-arm week-12 result by a
  lottery with uncertain tickets; new 300 mg patients respond with the response curve's chance at 300 mg (about 50%), not
  the 6 of 6; later scans borrow from the eleven observed 12-week changes. The preview's checks stop the run if its counts
  drift more than 0.3 from Section 4's (17.8, 24.3 and 20.4). The first-scan count differs from the main report's only by
  chance in the simulation: without simulation it is 17.74 of 32 (55%).
- **Two new toy examples** in the preview (10: a lottery with uncertain tickets; 11: a response that deepens), a new
  Figure 9 (the three rates with their 80% and 95% ranges against May's 60%), a table of the three rates and a table by
  arm (both shown in the preview report too), and two more source screenshots (the November Jefferies question on holding
  "in and around" 60%, and Relay's slide 10 with the arm sizes).
- **The preview's patient table now holds the week-36 values** (ISSVA slide 7, row W36), so its Section 5 counts the
  eleven later changes itself (9 of 11 further falls).
- The main report and the appendix change only in their version number. No forecast changes.

## What changed in version 35

- **A comment on every line of code.** About 1,300 comments were added to the main report, the appendix and the ASH
  preview, each saying in plain words what its line does (for example `# each candidate's chance for each lesion` or
  `# a check: the run stops here if this is not true`). Adding them changed no code: a check compared the parsed code
  before and after, file by file. The only lines without an end-of-line comment are docstrings, which explain their
  function themselves.
- **Toy examples in the ASH preview.** Nine small worked examples, each computed in code before the real step that uses
  the same idea:
  1. the same daily dose once or twice a day (why once daily has higher peaks and lower troughs);
  2. the once-daily rebuild, step by step;
  3. five virtual patients (how a 30% spread in exposure is made);
  4. the exact 95% range of 2 of 7;
  5. the S-curve that turns blood level and lesion size into a chance of response;
  6. weighing candidate curves by how well they explain the patients;
  7. odds and odds ratios;
  8. a group of two lesions (62% and 30% average to 46%);
  9. nine coin tosses (the luck of the draw in a small cohort).
- **The ASH preview's "What would change this view" paragraph is text again.** Since version 34 it had sat inside a
  code cell.
- **Appendix Section A13e: 100%, 50% and 0% weight for the 300 mg arm's 6 of 6.** A table and a chart (Plot A13.3) give
  the rate the response curve puts on each arm and on once daily, beside each observed count with its exact 95% range:

  | Group | Observed | 300 mg left out (A13a) | Half weight (A13c) | Full weight (A13b) |
  |---|---|---|---|---|
  | 100 mg BID | 2 of 7 | 30% | 33% | 34% |
  | 300 mg BID | 6 of 6 | 60% | 69% | 75% |
  | 400 mg BID | 4 of 7 | 56% | 66% | 73% |
  | 400 mg QD with food | | **45%** | 55% | 62% |
  | 400 mg QD, same 14 lesions | | 45% | 53% | 58% |

  More weight on the 6 of 6 lifts every rate, most of all where the arms have small lesions. The working forecast stays
  the left-out fit (45%).
- **Appendix Section A15: maps of blood level and lesion size.** Plot A15.1 colours each pair of blood level and
  starting lesion volume by the chance of a week-12 response, with lines of equal chance and every patient drawn on it
  (filled = responded; squares = the 300 mg arm, not in the fit). Plot A15.2 does the same for the fitted week-12 change
  (the main report's two-input line), with each patient's dot filled with the change measured. Along the once-daily
  line the chance falls from about 62% for a 0.2 L lesion to about 42% at 1 L and 30% at 3 L; averaged over the 14
  fitted lesions it is the main forecast, 45%. The -20% line crosses the once-daily level at about 2.6 L.
- **Why 300 mg sits above 400 mg in Plot 3.3a.** A note after Plot 3.3a: each arm's model rate is read at that arm's own
  lesions, and the 300 mg arm's lesions were smaller (median 0.2 L against 0.9 L). At the same lesions the model puts
  400 mg above 300 mg (53% against 50%; 58% at full dose). A check stops the run if these numbers change.
- No forecast changes.

## What changed in version 34

- **Sources of the later-scan numbers, shown where they are used.** "9 of 11 later 12-week changes were further falls"
  rests on two slides:
  - the ISSVA per-patient table (Sisk et al., ISSVA 2026, slide 7), rows W24 and W36: week-24 values for P02, P07,
    P08, P16, P17, P18 and P20, and week-36 values for P02, P18 and P20 (10 of the 11 changes);
  - Relay's case study of P11 (*Vascular Anomalies Update*, May 2026, slide 20): P11's week-24 value, -53%, blank in
    the ISSVA table. That scan came after the cutoff and has not been centrally reviewed (the 11th change).
  Both screenshots were only in Section 1a; Section 4b showed slide 13 and pointed back to 1a. They now appear again in
  Section 4b, in Section 6's depth comparison, in appendix Section A6a and in the ASH preview.
- **Tables and charts say where each change comes from.** The tables of changes (4b, A6a) have a source column; Plot 4.2
  draws P11's bar in gold, as Plot A6.1 already did; and the 17 chart source lines built on later scans now name
  slide 20.
- **Counts with and without P11.** 9 of 11 changes (7 of 8 patients) were further falls; without P11's post-cutoff
  scan, 8 of 10 (6 of 7). A check stops the run if these counts change.
- **ASH preview correction.** It said "9 of 11 lesions with a later scan kept shrinking". There are 8 lesions with a
  later scan: 9 of the 11 changes were falls, and 7 of the 8 lesions kept shrinking. The preview now checks the 7 of 8.
- No forecast changes.

## What changed in version 33

- **Fuller legends.** Under every chart (76 in the main report, 151 in the appendix, 8 in the ASH preview) the legend
  now says what each mark, line, band and colour is, what the axes hold and on what scale, and the main reading, as
  the ASH preview already did. For example, Plot 1.1 now reads: "One bar per patient with an MRI by the 15 April 2026
  cutoff: the best change in lesion volume by the cutoff, sorted from the largest growth (left) to the largest shrinkage
  (right). The colour is the dose arm (darker = higher dose: 100, 300 or 400 mg twice daily). Bars that reach the dashed
  line at -20% are responses: 12 of 20. ..."
- **No repeated notes.** 167 of the 178 "How to read Plot X" paragraphs only repeated what the legend now says, so they
  were removed. The 11 that add something stay, and every "What it shows" paragraph stays.
- **Plot 5.6 (response against dose cuts):**
  - one switch per cross in `SHOW_IN_PLOT_5_6`, at the top of the chart cell: set an entry to `False` to leave that
    cross off the chart;
  - 400 mg twice daily is off by default (400 mg once daily fasted stays off);
  - a new open gold diamond shows alpelisib as adults take it in practice. About 12% of Vijoice fills are the 250 mg
    adult tablet; if adults write a third of the fills, about 37% of adults are on 250 mg and 63% on a lower dose.
    Mixing EPIK-P1's adults on 250 mg (5 of 9) and EPIK-P2's adults on 125 mg (9 of 54) in that ratio gives about 31%
    response, and a net benefit of about -16, below every zovegalisib regimen. Some of these adults may have started
    on the lower dose rather than been cut, so 63% is an upper estimate of cuts;
  - the once-daily label moved below its dot, so it no longer runs into the 300 mg label and range line.
- **Plot 8.2:** the legend now reads the base forecast from the model (45%); it had kept an older 62%.
- No forecast changes.

## What changed in version 32

- **A source line under every chart.** Every chart in the three notebooks and their reports (76 in the main report,
  151 in the appendix, 8 in the ASH preview) now ends its caption with "Source: …". The line gives the data behind the
  chart, with slide, page or table (for example "Sisk et al., ISSVA 2026, slide 7 (per-patient table)" or "FDA review
  of Vijoice, Table 31"). For model results, it also names the section whose model made them. Toy examples say that
  they use made-up numbers.
- In the code, each chart cell sets `plot_source` (in the preview, `figure_source`) next to `plot_legend`, and
  `show_plot` prints it under the title and legend.
- Three preview legends had a source sentence written into them; it moved to the new line.
- No number changes.

## What changed in version 31

- **Each method is explained where it is used.** Version 30 put the explanations of the methods in one table at the top.
  They are now in the sections that use them, in words and with the section's own numbers:
  - **Main report:** "How the numbers here are made" paragraphs in 2b, 3b, 3d, 3e, 3f, 3g, 3h, 4, 4b, 6d, 6f and 7b, and
    short explanations in 2g, 5d, 6a, 6b and 7c. These sit beside Section 1a's full explanation of the exact range and
    the existing toy examples.
  - **Appendix:** new paragraphs in A1f, A2c, A3b, A3d, A3g, A4e, A4h to A4k, A5, A6c, A6d, A6f, A7b to A7e, A12c,
    A12e, A12h, A8 and A9b.
  - **ASH preview:** each kind of range is explained in Sections 1 to 5, where it is first used.
  - The table at the top of each notebook is now a short list of where each method is explained.
- **Separate chart folders.** The main report saves its charts in `figures_main/`, the appendix in
  `figures_appendix/`, the preview in `figures_preview/`. Earlier, the main report and the appendix shared `figures/`.
- No number changes.

## What changed in version 30

- **Net benefit weighs benefit 1.5 times dose cuts.** Net benefit = 1.5 x benefit (response chance, or median
  shrinkage) minus the chance of a dose cut, both in points. The weights are settings in Section 0 (`BENEFIT_WEIGHT`,
  `DOSE_CUT_WEIGHT`).

  | Regimen | Net on response (v29: equal weights) | Net on depth, median (week 12) |
  |---|---|---|
  | 100 mg BID | 38 (22) | +9 |
  | 400 mg QD with food | 38 (16) | +7 |
  | 300 mg BID | 33 (8) | +26 as measured; about 0 as the line predicts |
  | 400 mg BID | 23 (-6) | about -9 |

  Once daily now beats 300 mg twice daily in 70% of draws (was 85%) and 100 mg twice daily in 50% (was 33%).
- **Alpelisib on the net-benefit charts** (Plots 5.4, 5.6 and 5.6a), from EPIK-P1: response at week 24 (5 of 9
  adults, 12 of 32 all ages), shrinkage at weeks 12 and 24 (FDA review, Table 21), and dose cuts as counted by the FDA
  (Table 31, p. 131: 3 of 18 adults, 0 of 39 children; new screenshot). On response: adults +67, all ages +51. On depth
  at week 12: adults about +12, all ages about +20. The text explains why the response score flatters alpelisib (week 24
  against week 12, dose cuts from a chart review, children on a low dose) and gives Novartis's own count of dose cuts
  (4 of 18 adults) as a check.
- **Every method explained in words.** A new table in Section 0 of the main report, "How the numbers and their ranges
  are made", explains the exact 95% range of a count, plausible curves, the 80% range, plausible true rates from a
  count, the luck of the draw, simulated worlds, virtual patients, re-run trials, "in X% of draws", median and mean,
  typical size, odds ratios, straight-line fits, net benefit and borrowed results. Section 1a explains the exact range in
  full (what each end means, the 6 of 6 example, why the textbook formula fails). Chart legends say what each range is
  made of. The appendix (A0) and the ASH preview carry the same explanations.
- The forecast does not change.

## What changed in version 29

- **New appendix Section A14: the two kinds of range in Plot 3.3a.**
  - *A14a, the observed range.* Each is an exact (Clopper-Pearson) 95% range. The lower end is the true rate at which a
    count at least as high as the one seen has a 2.5% chance; the upper end is the rate at which a count at least as low
    has a 2.5% chance. Worked example: for 6 of 6 the lower end solves p⁶ = 0.025, so p = 54%. The beta-distribution
    short form used in the code is checked against the binomial tails. The textbook formula (rate ± 1.96 standard
    errors) would give 100% to 100% for 6 of 6 and -5% to 62% for 2 of 7.
  - *A14b, coverage (Plot A14.1).* With 7 patients the exact range holds the true rate at least 95.3% of the time at
    every true rate (98.7% on average); the textbook formula 71.5% on average and as little as 3%.
  - *A14c, the model's range.* For each of the 68,921 candidate curves, the arm's rate is the average chance over that
    arm's patients (arm's blood level, each patient's lesion size); the centre is the weighted average over curves and
    the 80% and 95% ranges are weighted percentiles. Why it is narrower: it pools 14 patients, uses lesion size and
    blood level, and assumes a smooth curve. It is a credible range for the true rate, not a confidence interval.
  - *A14d, counts the model expects.* Adding the luck of the draw: 2.1 of 7 on 100 mg (80% range 0 to 4), 3.6 of 6 on
    300 mg (2 to 5), 3.9 of 7 on 400 mg (2 to 6). Under the model, 6 of 6 on 300 mg has about a 6% chance.
- Section 1a and the text under Plot 3.3a point to A14. The main report checks the model rates that A14 types in.
- No number changes.

## What changed in version 28

- **Observed against modelled, arm by arm (Plot 3.3a; preview Figure 6).** Beside each Part 1 arm's observed count and
  its exact 95% range, the chart now shows the rate the model gives for that arm at its own lesion sizes: the centre (open
  diamond), the 80% range (thick line) and the 95% range (thin line). A table under the chart gives the same numbers:

  | Arm | Observed (exact 95% range) | Model: centre (80% range; 95% range) | In the fit |
  |---|---|---|---|
  | 100 mg BID | 2 of 7, 29% (4% to 71%) | 30% (12% to 51%; 6% to 62%) | yes |
  | 300 mg BID | 6 of 6, 100% (54% to 100%) | 60% (38% to 77%; 27% to 84%) | no |
  | 400 mg BID | 4 of 7, 57% (18% to 90%) | 56% (34% to 77%; 23% to 86%) | yes |
  | 400 mg QD with food | (to be read out) | 45% (28% to 62%) | forecast |

  The curve matches the two arms it is fitted to. For 300 mg it predicts 60%, well below the 6 of 6 seen: this is the
  conservative choice of leaving that arm out. Plot 1.1a's legend points to Plot 3.3a.
- **FDA review screenshots.** The FDA's multidisciplinary review of Vijoice (NDA 215039) is now shown where it is used:
  Table 7 (by age, printed p. 58) and Table 19 (the label's 10 of 37, p. 90) in 6a; Table 21 (lesion volume at weeks 12
  and 24, p. 93) and the review's remark on week 12 (p. 59) in the week-12 part of 6b; the dose changes (p. 52) in 6c;
  Tables 11 (p. 78) and 27 (p. 123) in 6e. Every typed-in value was checked against the tables. The preview's Sources
  section adds Tables 7 and 21.
- **Week-12 wording.** The review says EPIK-P1 had too little data on responses at week 12 to tell whether a response can
  be seen by then; the report now says exactly that (it said "too few week-12 scans"), and adds the review's note that
  clinical improvement was seen by day 90 in the earlier compassionate-use programme.
- No forecast number changes.

## What changed in version 27

- **Chart titles moved under the charts.** No chart has a title inside the picture any more. The title and a legend are
  printed under each chart as text that can be copied, in the notebooks and in all three reports. The PNG files are 300
  dots per inch.
- **IC50 lines** beside the IC80 lines on the PK charts (Plots 1.3a, 2.2, 2.3, 2.5, 2.6, 2.9 and 2.14).
- **10,000 virtual patients** per regimen for the spread of exposure between patients (was 1,000). Shares move by less
  than 0.2 points. The appendix (the frozen version 10 analysis) is unchanged.
- **Plot 3.3a**: Plot 1.1a (response rate by arm) with the once-daily forecast added, after the forecast is made.
- **Lesion size is explicit.** The response curve gives each lesion its own chance of response: at the same blood level,
  a lesion ten times as large has about a quarter of the odds of responding (80% range 0.05 to 1.4). On once daily with
  food the chance runs from about 68% for a 0.1 L lesion to 23% for 10 L. Section 3b of the main report and Figure 5 of
  the preview say so plainly, with what follows from it.
- **Alpelisib primary sources**: screenshots of the EPIK-P1 paper (Canaud et al., *Genet Med* 2023: 12 of 32, 5 of 9
  adults, median change -9.0% at week 24) and the FDA approval summary (Singh et al., *Clin Cancer Res* 2024: the label's
  10 of 37, the week-24 waterfall). The FDA review itself could not be downloaded here (the FDA site blocks automated
  downloads), so Tables 7 and 21 are still typed from its text.
- **Section 0d equations** (steps 4 and 5) split onto single lines, so every notebook app shows them.
- **Full reports**: an "In brief" box at the top of each section, a "How to read this report" box, captions under charts.
- **New standalone ASH preview notebook** (`ash_preview_v27.ipynb`), from which the preview PDF is made.

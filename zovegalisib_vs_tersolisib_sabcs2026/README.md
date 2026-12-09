# Zovegalisib (Relay) vs tersolisib (Lilly) after SABCS 2026

A cross-trial comparison of the two PI3Kα mutant-selective inhibitors in PIK3CA-mutant HR+/HER2- breast cancer: response rates, the 21% vs 24% to 32% question, baseline characteristics, safety, and kinase vs non-kinase PIK3CA mutations. Every number is taken from a primary source (company deck or release, SEC filing, conference poster or abstract), and a screenshot of that source sits directly above each chart in the notebook.

## RLAY highlights

Lilly paid up to $2.5 billion in cash for tersolisib. On 13 January 2025 it agreed to buy Scorpion Therapeutics for its PI3Kα program STX-478, paying an undisclosed upfront sum plus regulatory and sales milestones. The deal closed in March 2025, and Lilly's filings record a $1.41 billion acquired IPR&D charge for it. Scorpion's other programs were spun out into a new company. On the data so far, Relay's zovegalisib compares well.

In a more heavily pretreated population (95% prior CDK4/6 inhibitor vs 63%, 58% prior fulvestrant or SERD vs 35%, 29% prior chemotherapy vs 8%, median 2 prior lines vs 1, and 16% already given a PI3K or AKT inhibitor), Relay's zovegalisib + atirmociclib + fulvestrant triplet reached a 44% response rate (38% confirmed; 15/34 and 13/34), against 26% (21% confirmed; 18/70 and 15/70) for Lilly's tersolisib 60 mg triplets. It did so with fewer grade 3+ drug-related side effects (40% vs 63%), half the grade 3+ neutropenia (26% vs 53%), no grade 3+ hyperglycemia, no liver-enzyme rise in 15% or more of patients (tersolisib 18% any cause, 5% grade 3+ ALT), and only 3% stopping zovegalisib. Its responses were equal in kinase and non-kinase PIK3CA tumours (44% and 44%), while tersolisib's triplets, counted from Lilly's own waterfall, responded in 57% of kinase-domain but only 26% of helical-domain tumours (p = 0.005). With fulvestrant alone at the Phase 3 dose, zovegalisib reached 43% confirmed (15/35) against 35% for tersolisib + fulvestrant (11/31).

## What cuts the other way

- No response comparison reaches p < 0.05 (Fisher exact p 0.074 to 0.24), and tersolisib's most mature cohort (PIKALO-1 with palbociclib, 9.3 months' follow-up) is at 38% all / 33% confirmed.
- The 21% is tersolisib's confirmed-only rate; counting all responses, its triplet has held at 24% to 32% at every data cut (Figure 4). Confirmed-only rates exist only at SABCS 2026: 21% at 60 mg and 26% at all doses (Figure 4b).
- The zovegalisib triplet has more rash (34% vs 9%), diarrhea and fatigue. Relay reports drug-related events, Lilly all-cause events.
- Tersolisib's kinase/helical split is my count of the tiles in Lilly's ctDNA waterfall (94 patients with baseline ctDNA, all doses), not a rate Lilly reports. That subset responded more than tersolisib's full 191 patients (45% vs 32%), so the gap between domains is the comparable part, not the levels. With fulvestrant alone, zovegalisib also leans to kinase tumours.
- All comparisons are across trials: small single-arm cohorts with different follow-up, CDK4/6 partners and side-effect attribution.

## Contents

| File or folder | What it is |
|---|---|
| `zovegalisib_vs_tersolisib_sabcs2026.ipynb` | The notebook, with outputs: highlights, source tables, a source screenshot before every chart, the nine charts with captions |
| `zovegalisib_vs_tersolisib_sabcs2026.py` | The same code as one script |
| `zovegalisib_vs_tersolisib_sabcs2026.zip` | On GitHub only: this whole folder in one download |
| `figures_main/` | The nine charts, PNG at 600 dpi |
| `screenshots/` | Source screenshots at full resolution (the notebook shows them at up to 1600 px wide) |
| `fonts/` | Roboto Condensed and the other project fonts (SIL Open Font License, licences included) |
| `requirements.txt` | Python packages |
| `HOW_TO_RUN.md` | Two-step instructions |

## Charts

1. Triplet response rates, confirmed and all responses, with Fisher exact p-values
2. Doublets: each drug with fulvestrant alone
3. Response rate against median follow-up, by cohort
4. Tersolisib's 21% (confirmed only) against 24% to 32% (all responses) across data cuts

   4b. The same across data cuts, counting confirmed responses only
5. Baseline characteristics
6. Triplet tolerability: grade 3+ side effects, dose reductions, discontinuations
7. Triplet side effects, event by event
8. Response by kinase vs non-kinase PIK3CA mutation: zovegalisib's three regimens and tersolisib's triplets (counted from Lilly's ctDNA waterfall; the counts are in `tersolisib_ctdna_waterfall_domain_by_response.csv`)

Dots are reported rates; the line through a dot is the standard exact 95% confidence interval (Clopper-Pearson), the method that reproduces Relay's own reported 26.3% to 60.6% for 15/35.

## Sources

- Eli Lilly press release, "Lilly to acquire Scorpion Therapeutics' mutant-selective PI3Kα inhibitor program", 13 January 2025 (up to $2.5 billion in cash, upfront plus regulatory and sales milestones; Scorpion's other assets spun out)
- Eli Lilly Form 10-Q for the quarter ended 30 September 2025, Note 3, asset acquisitions (Scorpion, STX-478, acquired March 2025, Phase 1, acquired IPR&D $1,412.0 million)
- Relay Therapeutics, investor deck "Zovegalisib Triplet Disclosure", 27 April 2026, as filed with the SEC (Form 8-K, Exhibit 99.2, accession 0001193125-26-179404); the screenshots of slides 14, 15, 16, 18 and 20 are of that SEC copy
- Varkaris et al., ESMO Targeted Anticancer Therapies 2026, zovegalisib + fulvestrant (slides 6, 8, 10)
- Relay Therapeutics press release, ASCO 2025
- Brunet et al., SABCS 2026 poster P5-10-15, tersolisib (LY4064809) triplets (cutoff 25 September 2026), including the domain and best-response tiles of its ctDNA waterfall (Figure 3)
- PIKALO-1 abstracts: Miami Breast Cancer Conference 2026 (abstract 98) and ASCO 2026 (abstract 1072)

Not investment advice.

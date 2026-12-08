# Zovegalisib vs tersolisib after SABCS 2026: efficacy, baseline and safety

This folder compares Relay's zovegalisib with Lilly's tersolisib (LY4064809/STX-478, from Scorpion Therapeutics) in PIK3CA-mutant
HR+/HER2- advanced breast cancer. It uses Lilly's SABCS 2026 triplet poster (P5-10-15, data cutoff 25 September 2026). It
checks a broker email, which is not reproduced here, that claimed three things: that Relay's triplet has almost twice
tersolisib's confirmed response rate (38% vs 21%; 44% vs 26% counting unconfirmed), that tersolisib's response rate "got a lot
worse", and that Lilly has no safety advantage anywhere.

## Findings

- **Efficacy.** The 21% / 26% are tersolisib at 60 mg, pooled over four cohorts: 15 confirmed and 18 total responders of 70.
  - Against Relay's 13/34 confirmed (15/34 total), the gap is 17 to 18 points (Fisher p = 0.098 and 0.074).
  - Across all tersolisib doses (n = 191), the gap is about 12 points (p = 0.15 and 0.24).
- **Follow-up.** Cohorts followed for 3 to 4 months pull tersolisib's pooled rate down. Its most mature cohort (PIKALO-1 with
  palbociclib, 9.3 months) has 33% confirmed and 38% total, within about 5 points of Relay's triplet at 7.4 months.
- **"Got worse".** Counting all responses, the tersolisib triplet has stayed at 24% to 32% across three data cuts. The 21% is
  simply the first confirmed-only figure.
- **Doublets with fulvestrant.** Zovegalisib 43% (15/35 confirmed) vs tersolisib 35% (11/31).
- **Baseline.** Relay's triplet patients were more pretreated:
  - prior CDK4/6 inhibitor 100% vs 63%;
  - prior chemotherapy 29% vs 8%;
  - median 2 vs 1 prior lines.

  Against that, atirmociclib is new to these patients, whereas Lilly mostly gave palbociclib again. Atirmociclib also raises
  zovegalisib exposure about 2.5-fold.
- **Safety is mixed.**
  - In the triplets, grade 3+ related side effects were 40% (zovegalisib) vs 63% (tersolisib), mostly neutropenia.
  - Neither triplet had grade 3+ hyperglycemia.
  - Tersolisib had grade 3+ ALT increases in 5%; Relay has not published liver enzymes for its triplet.
  - Tersolisib has less hyperglycemia than zovegalisib's Phase 3 doublet (19% vs 43%; grade 3+ 0% vs 8%).

All comparisons are across trials, between small single-arm cohorts with different populations, CDK partners, doses and
follow-up.

## Files

| File or folder | What it is |
|---|---|
| `zovegalisib_vs_tersolisib_sabcs2026.ipynb` | The notebook, saved with its outputs: summary, source numbers (with Fisher tests), source screenshots, 7 charts with captions and source lines, and points for pushback |
| `zovegalisib_vs_tersolisib_sabcs2026.py` | The same code and text as a plain Python file |
| `figures_main/` | The 7 charts as PNG at 600 dpi, in the project's brand style (plum = zovegalisib, gold = tersolisib, Roboto Condensed) |
| `screenshots/` | Screenshots of the sources shown in the notebook: Lilly's SABCS 2026 listing and poster pages, Relay's triplet release and ESMO TAT 2026 slides, and the PIKALO-1 Miami 2026 abstract |
| `fonts/` | Roboto Condensed, Roboto and Merriweather (SIL Open Font License; licence texts included) |
| `requirements.txt` | Python libraries needed |

## Sources

- Brunet et al., SABCS 2026 poster P5-10-15, Figure 4, Tables 1 and 2 (https://lillyscience.lilly.com/asset/3iJCvOleugHvFVQiVVZtEb)
- Relay Therapeutics press release, 27 April 2026 (zovegalisib + atirmociclib + fulvestrant). It gives 44% (15/34) without saying whether responses were confirmed; the confirmed 13/34 comes from the broker email's 38%.
- Varkaris et al., ESMO TAT 2026, slides 6, 8 and 10 (https://relaytx.com/wp-content/uploads/2026/03/Pres-90O_Varkaris-ESMO-TAT-2026_12mar2026_FINALr.pdf)
- PIKALO-1 abstracts: Miami Breast Cancer Conference 2026, abstract 98 (cutoff 8 July 2025), and ASCO 2026, abstract 1072
- Lilly press release, 23 November 2026 (SABCS 2026 presentations)

## Running it

Run `pip install -r requirements.txt` and open the notebook with `fonts/` and `screenshots/` next to it. The layout-check
helpers come from the Claude Science plugin and do not load elsewhere; the charts still draw, without the automatic check.

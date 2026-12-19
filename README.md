# Recognition Percentile

Data and Python code for Kim and Min, *Recognition Percentile: A Journal Indicator with a Probability
Interpretation and Quantified Ranking Uncertainty* (manuscript).

A journal's Recognition Percentile (RP) is the average percentile of its articles within
field and publication year. It is reported next to the number of articles (N).

## Files and the manuscript

Scripts are run from this folder. Each script sets its own random seed; resampling counts are given in the manuscript (Section 2.4).

| Script | What it does | Where in the manuscript |
|---|---|---|
| `python/rp_calculator.py` | RP, standard error, `rank_halfwidths` and `rank_interval` (Equations 3 to 5) from a table | Sections 2.1 to 2.3 |
| `python/02_indicators.py` | N, RP and the other journal-level numbers | Section 3 |
| `python/03_reliability.py` | reliability, persistence, removal of the most cited article, RP minus comparator intervals | Section 4.5, Table 6, Supplementary Table S4 |
| `python/04_rank_uncertainty.py` | article bootstrap (2,000 resamples), pairs, neighbors | Sections 4.1 to 4.2, Tables 2 and 3, Figure 3 |
| `python/05_shrinkage.py` | shrinkage toward 0.5 (300 repetitions; the paper reports the values of script 16) | Supplementary Note S5 |
| `python/06_requirements_check.py` | additivity and duplication checks, sample description | Sections 2.2 and 3 |
| `python/07_sjr_benchmark.py` | rank correlation with SJR; needs your own file of journal codes and SJR values (not published because they identify journals) | Section 4.5 |
| `python/11_tier_stability.py` | intervals and quartile stability for each indicator | Section 4.4, Table 5 |
| `python/12_analytic_rank_intervals.py` | formula against bootstrap (with the earlier local-slope version for comparison), quartiles from normal draws | Section 4.1, Table 2, Figure 2; formula intervals of Table 4 and Supplementary Table S1 |
| `python/13_formula_coverage_other_indicators.py` | split-half agreement for RP and the other indicators, one run of 200 splits | Sections 4.1 and 4.4, Tables 2 and 5 |
| `python/14_cri_comparator.py` | CRI, its standard error (with and without the floor), evaluation | Section 4.4, Supplementary Tables S3 and S4 |
| `python/15_shared_pool_sensitivity.py` | shared-pool and year-stratified bootstraps (1,000 resamples), endpoints and quartile probabilities, top-decile probabilities, tiers | Sections 4.2 and 4.6, Table 4 |
| `python/16_audit_sensitivity.py` | pairs with Bonferroni and Benjamini-Hochberg, neighbor thresholds, normality by journal size, shrinkage targets and k, half-journal pools | Sections 4.1, 4.2 and 4.6, Supplementary Note S5 |
| `python/17_simulation_known_truth.py` | simulation with known true RP: coverage of the true rank, edge behavior, clustered articles | Section 2.4, Section 4.1, Limitations |
| `python/28_cluster_robust_se.py` | the same simulation with cluster-robust standard errors in place of the plain standard error (same seeds and draws as script 17) | Sections 2.4 and 4.1, Limitations, Supplementary Table S4 |
| `python/29_cluster_robust_observed.py` | cluster-robust standard errors and rank intervals for the observed LIS journals, with volume and issue from Scopus records matched by DOI (needs the journal key and the licensed Scopus export; writes aggregates and anonymized codes only) | Sections 3 and 4.1, Limitations, Conclusion, Supplementary Tables S1 and S4 |
| `python/18_second_source_check.py` | Crossref counts against Scopus counts for LIS articles matched by DOI (needs a Scopus export, which is not distributed; aggregates only) | Sections 3 and 4.6, Limitations |
| `python/19_review_checks.py` | share of intervals crossing a quartile line; floor on the article standard deviation | Section 4.2 |
| `python/20_cluster_icc.py` | earlier estimate of within-issue clustering from Crossref volume and issue for 25 LIS journals (intraclass correlation, design effect) | Supplementary Table S4 |
| `python/21_normal_draws_comparison.py` | formula against rank intervals from normal draws, the local-slope version and two simpler closed-form intervals (pairwise tests; count within RP ± 1.96 SE) and the marginal confidence sets of Mogstad et al. (2022): agreement with the bootstrap, and coverage and width in the known-truth simulation | Sections 2.4 and 4.1, Supplementary Table S4 |
| `python/22_expected_rank_alternative.py` | expected rank at RP -/+ 1.96 SE alone, without the variance of the other journals: coverage in the known-truth simulation (shows why that term is needed) | not reported in the manuscript |
| `python/23_halving_check.py` | median formula interval width when every journal's articles are halved | Section 4.3 |
| `python/24_temporal_check.py` | early against late cohort ranks within the formula intervals, against two random halves of the early cohort | Section 4.5 |
| `python/25_standing_output_map.py` | RP against the number of articles: correlation, regions by the medians, journals whose half by RP is not settled | Section 4.7, Figure 4 |
| `python/26_formula_other_indicators_bootstrap.py` | formula against the article bootstrap (2,000 resamples) for citations per article, the year-normalized mean and W | Section 4.4, Supplementary Table S4 |
| `python/08_open_access.py`, `09_open_access_scopus.py`, `10_article_forecast.py` | earlier analyses that are no longer in the paper | none |

Quartiles use one definition in all scripts: rank r of n falls in quartile 1 plus the integer part of 4(r - 1)/n.
Data: `data/articles.csv.gz` (anonymized journal code, field, year, citations, open access type) and
`data/example_articles.csv` (the worked example). `output/` holds the results of the scripts.

## Data

Article records come from the Crossref API (journal articles, 2021 to 2025, citation counts
retrieved 13 December 2026). Journals were chosen from the 2025 SCImago list: all 285
library and information science journals, plus 80 random journals in each of six other
fields. Journals with fewer than 30 articles are left out. Journal names are replaced by codes. The open access type (gold, hybrid, green, bronze, none) comes from a Scopus export matched to the Crossref records by DOI; it is available for 68 percent of the library and information science articles (`unknown` otherwise and for the other fields). One journal lists each version of an article under its own DOI; those versions are merged (citations summed, year of the first version).

## Calculating RP for your own journals

```
python python/rp_calculator.py data/example_articles.csv results.csv
```

The table needs one row per article (columns `journal`, `year`, `citations`) and must contain all
articles of the field, since they form the reference pool. Add a `field` column if the pool has
several fields. In Python, `from rp_calculator import recognition_percentile` gives the same result
for a data frame.

## Running the analysis

Run from this folder with Python 3.9 or later (numpy, pandas and scipy):

```
python python/02_indicators.py
python python/03_reliability.py
python python/04_rank_uncertainty.py
```

Scripts 03 and 04 use random resampling with a fixed seed (a minute or two each). A different
seed changes the last decimals slightly.

## License

MIT (see LICENSE).

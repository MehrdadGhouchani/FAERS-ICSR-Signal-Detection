# FAERS ICSR Signal Detection

A Python pharmacovigilance mini-project using publicly available FDA Adverse Event Reporting System (FAERS) ASCII data for 2026 Q1. It demonstrates report-level data integration, curation, normalization, deduplication and disproportionality screening.

## Data and workflow

Download the quarterly ASCII archive from the [FDA quarterly data files page](https://www.fda.gov/drugs/questions-and-answers-fdas-adverse-event-reporting-system-faers/fda-adverse-event-reporting-system-faers-quarterly-data-extract-files) and extract it locally into a data directory. Raw data and generated results are not included.

1. Load DEMO, DRUG and REAC dollar-delimited tables.
2. Exclude deleted case IDs when deletion files are available (one numeric ID per line).
3. Retain the latest report per CASEID using FDA receipt date and numeric PRIMARYID as a tie-breaker, then apply optional date filters.
4. Normalize case and whitespace; prefer reported active ingredient (prod_ai), falling back to drugname. Retain primary and secondary suspect drugs (PS/SS).
5. Deduplicate report–drug and report–reaction records and join by PRIMARYID.
6. Define the analysis universe as retained reports containing at least one eligible drug and reaction.
7. Compute unique report-level contingency counts and ROR with a log-Wald 95% confidence interval.

## Statistical methodology

| | Target PT | Other PT / target PT absent |
|---|---:|---:|
| Target drug present | a | b |
| Target drug absent | c | d |

Each cell counts distinct reports, not patients or drug exposures. ROR = ad/bc. ROR05 and ROR95 are the lower and upper bounds of the two-sided 95% confidence interval, calculated as exp(log(ROR) ± 1.96 × sqrt(1/a + 1/b + 1/c + 1/d)). If any cell is zero, add 0.5 to all four cells for estimation only; raw counts are preserved.

Default screening requires a ≥ 3 and ROR05 > 1, evaluated before rounding. ROR05 > 1 alone can yield very large candidate lists across thousands of drug–event comparisons. A minimum co-report count is a pragmatic triage filter, not a validated clinical threshold. A stricter minimum of five can be explored in sensitivity analyses.

## Installation and usage

Requires Python 3.10+.

```bash
pip install -r requirements.txt
python Explore_FAERS.py --data-dir data --start-date 2026-01-01 --end-date 2026-03-31 --output faers_signals.csv
```

Targeted query (exact normalized string matching, without screening exclusion):

```bash
python Explore_FAERS.py --data-dir data --drug atorvastatin --pt rhabdomyolysis --output targeted.csv
```

The targeted result includes raw counts, ROR, confidence bounds, continuity correction and whether it passes the configured screening thresholds. A query may fail if the exact normalized term is absent; it does not resolve synonyms.

Use `--min-a 5` for a stricter screen. Use `--help` for all command-line options.

## Scientific limitations and interpretation

- **Hypothesis generation, not causality:** ROR measures relative reporting disproportionality, not incidence, absolute risk or proof of a causal association. Candidates require clinical review and assessment of alternative explanations.
- **Drug terminology is not standardized:** lowercase and whitespace normalization and preference for prod_ai do not constitute RxNorm or WHODrug mapping. Brand/generic names, synonyms, salts, spelling variants and combination products may fragment or distort counts. No validated terminology mapping is implemented. A future version could incorporate a documented, quality-controlled mapping and assess unmatched terms.
- **Sparse counts:** very small a or b (or other cells) can yield inflated or unstable ROR and sometimes elevated ROR05. The 0.5 correction prevents division by zero but does not solve sparse-data bias. Inspect raw cells, confidence intervals and sensitivity to thresholds.
- **Reporting bias and confounding:** spontaneous reports are affected by underreporting, stimulated reporting, indication, co-medication, missing information and lack of exposure denominators. Co-reporting does not establish a specific drug–reaction causal link.
- **Deduplication:** retaining the latest available report per CASEID reduces version duplication but cannot identify all duplicate patients or cases across distinct IDs. A single quarterly extract does not contain all historical versions.
- **Multiple comparisons:** confidence intervals are nominal, not multiplicity-adjusted; many candidates can arise by chance. No clinical signal validation is performed.
- **Scope:** this is a single-quarter educational analysis, not a production safety surveillance system. Full-quarter execution and independent validation of this revised script have not been performed.

## Output

CSV columns include normalized drug and PT, unique co-report count (a), marginal totals, b/c/d, ROR, ROR05, ROR95, continuity correction flag and screening flag. No actual signal results are claimed in this repository.

## Skills demonstrated

Python · pandas · NumPy · ICSR curation · relational data integration · report deduplication · pharmacovigilance · disproportionality analysis · reproducible command-line workflows.

# External validation of genomic MIC predictions and Bayesian uncertainty estimates in Escherichia coli

This repository package accompanies an external evaluation of the existing genomic MIC prediction framework MC (Model C) and its Bayesian extension BMC-N. It does not retrain MC, refit the Bayesian model, re-estimate the probability recalibration intercepts, or tune any method against Oxford outcomes.

## Study and scope

- 267 Oxford isolates; 6,942 MC predictions across 26 antibiotics.
- 466 matched MIC observations across nine antibiotics.
- MC point accuracy, BMC-N predictive interval coverage, and clinical threshold-exceedance probability performance.
- Separately, supplementary development-derived grouped and continuous conditional mean calibration (GCM-MC and CCM-MC). The original MC remains the primary comparator.
- The clinical thresholds are predefined EUCAST v16.1 research scenarios used in the prior BMC-N study. They are not universal clinical resistance classifications or clinical decision support. The original AST exclusion could not be fully verified; absence of detected accession overlap is not proof of complete biological independence.

## Contents

| Location | Purpose |
| --- | --- |
| `notebooks/OS_NB24_*.ipynb` | Conditional mean calibration, development-only bandwidth selection, and Oxford matching/evaluation workflow |
| `notebooks/OS_NB27_*.ipynb` | Frozen MC/BMC-N external evaluation workflow, including posterior mixture, threshold and eligibility verification |
| `results/` | Aggregate results supporting Tables 1–3, Figures 2–3, Supplementary Note S2, and Figure S3.1 |
| `figures/` | Approved grayscale Figures 1–3 and S3.1 (image pixels preserved; nonessential PNG metadata omitted) |
| `scripts/recompute_nb27.py` | Recompute the NB27 evaluation and the 5,000-replicate paired isolate-cluster bootstrap using the original, authorised matched CSV |
| `scripts/figure1.py` | Reproduce Figure 1 from authorised local input tables |
| `scripts/figure2.py`, `figure3.py`, `figure_s3_1.py` | Reproduce approved figures using only the included aggregate tables |

NB25/NB26 exploratory diagnostics, early pilot summaries, intermediate manuscript files, and raw genomes are not included. The NB24 and NB27 notebooks are clean public-source copies, with outputs/execution metadata removed. A literal reference-genome accession in NB27 was replaced with a nonmissing, single-reference uniqueness check; the exact original frozen baseline SHA-256 check remains in place. This is a publication-copy privacy change, not a change to the model or evaluation calculations.

## Quick start: public aggregate figures

From the repository root:

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/figure2.py --input-dir results --output-dir local_results/figures
python scripts/figure3.py --input-dir results --output-dir local_results/figures
python scripts/figure_s3_1.py --input-dir results --output-dir local_results/figures
```

Figure 1 is supplied as the approved image; regeneration requires the authorised matched rows. The reproduced figures may vary slightly in font rendering by operating system. Exact versions of the numerical/plotting libraries used for the packaging check are recorded in `requirements.txt`.

## Recompute the reported NB27 statistics (authorised local data required)

Use the original, unmodified NB27 matched evaluation CSV outside this repository. Do not add that file to Git.

```sh
python scripts/recompute_nb27.py /path/to/private/OS_NB27_Oxford_Matched_Evaluation.csv --output-dir local_results
```

To recreate Figure 1, place the following original files in a separate local directory and point the script to that directory:

- `OS_NB27_Oxford_Matched_Evaluation.csv`
- `OS_NB27_Predictive_Interval_Coverage.csv`
- `OS_NB27_Threshold_Probability_Summary.csv`
- `OS_NB27_Isolate_Cluster_Bootstrap.csv`
- `OS_NB24_Comparison_Summary.csv`

```sh
python scripts/figure1.py --input-dir /path/to/private/input_directory --output-dir local_results/figures
```

These steps reproduce evaluation from frozen predictions, not de novo genome-to-MIC prediction. The aggregate results do not contain enough information to reconstruct the original isolate-level data or rerun the cluster bootstrap by themselves.

## Upstream research inputs and workflow

Public Oxford source citations:

- Matlock WM, Lipworth S, Shaw LP, Stoesser N. Oxfordshire human bloodstream infection isolate sequence data. Figshare+, 2023. DOI: [10.25452/figshare.plus.24573268](https://doi.org/10.25452/figshare.plus.24573268).
- Lipworth S et al. Estimating the association of antimicrobial resistance genes with minimum inhibitory concentration in *Escherichia coli*: an observational study. *Lancet Microbe*, 2025;6(11):101183. DOI: [10.1016/j.lanmic.2025.101183](https://doi.org/10.1016/j.lanmic.2025.101183). Accompanying repository: [samlipworth/ecoli_mic_arg](https://github.com/samlipworth/ecoli_mic_arg) (`main_data.csv`).

The original frozen MC and BMC-N frameworks and their training/release inputs are upstream dependencies, not part of this archive. With authorised original copies, the historical notebooks use the following sequence:

1. Obtain the original frozen MC development bundle (26 nested pathogen-out predictions, aligned interactions and fold assignments) and completed NB19 eligibility/NB20 MC prediction release, plus the original Oxford MIC data and pilot verification workbook.
2. Run NB24 with the original release manifests and hashes. The GCM-MC and CCM-MC calibrators are fitted only to development references; Oxford data are used for evaluation.
3. Run NB27 on the verified NB24 release and NB20 predictions, with the original NB32 posterior mixture archive, calibration summary and provenance; original NB53 threshold scenarios; NB40 held-out errors; and frozen NB38 v0.9 baseline, validation evidence, intercepts and provenance (verified in NB39). Use notebook overrides where needed. These frozen assets are not included, and the upstream notebooks cannot run end-to-end from this package alone.

The NB24 and NB27 notebook code was preserved apart from privacy/header cleanup. Their complete upstream dependency chains were not rerun in this packaging step. NB27 aggregate evaluation and the figure scripts were checked independently against the original local analysis outputs. No new model fitting was performed.

## Data protection and release boundaries

Only manuscript-level aggregate summaries, pooled reliability bins and approved figures are provided here. In particular, no individual isolate UUIDs or BioSample/accession values, genome files, source MIC records, linked matched rows, full prediction tables, training records, credentials, local machine paths, run manifests, intermediate notebooks, or unpublished manuscripts are distributed. The approved Figure 1 contains unlabelled MIC observations as in the manuscript. Small aggregate antibiotic strata are retained where required by the manuscript; no claim of complete anonymity is made for underlying row-level data.

Do not add the original `upload/` folder, private inputs, notebook outputs, or generated manifests to a public repository. `.gitignore` uses an explicit allowlist as a guardrail; it cannot prevent intentionally forced additions. Review `git status` and staged changes before every upload.

The original research code is released under the MIT License. Third-party data and upstream model resources remain subject to their respective licensing and data-sharing terms. Confirm the software license and upstream data-sharing terms before redistributing any additional inputs. No third-party raw files or frozen upstream model archives are redistributed in this package. No license has been assumed on the author's behalf.

## Result checks

The key original results were reproduced from the authorised local matched data without fitting any model: MC RMSE 0.9104 log2 MIC units; central 95% predictive interval coverage 418/466 (89.7%); 94 observed threshold exceedances; ECE 13.39% before and 7.57% after applying the frozen probability policy. The paired isolate-cluster bootstrap intervals were reproduced with the original seed. All ten bins enter ECE; Figure S3.1 omits bins with fewer than ten observations only for display.

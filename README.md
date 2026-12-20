# External validation of genomic MIC predictions and Bayesian uncertainty estimates in *Escherichia coli*

This repository accompanies an external evaluation of the genomic minimum inhibitory concentration (MIC) prediction framework MC (Model C) and its Bayesian extension, BMC-N. The original prediction framework was applied without further model optimisation using the Oxford data.

## Study overview

- 267 Oxford *E. coli* isolates.
- 6,942 MC predictions across 26 antibiotics.
- 466 matched MIC observations across nine antibiotics.
- Evaluation of MIC prediction accuracy, Bayesian predictive interval coverage and clinical threshold-exceedance probabilities.
- Supplementary evaluation of grouped and continuous conditional mean calibration (GCM-MC and CCM-MC).

The clinical thresholds correspond to predefined EUCAST v16.1 scenarios and are not intended for direct clinical decision-making.

## Repository contents

| Location | Description |
|---|---|
| `notebooks/OS_NB24_*.ipynb` | Conditional mean calibration and external evaluation |
| `notebooks/OS_NB27_*.ipynb` | External evaluation of MC and BMC-N |
| `results/` | Aggregate numerical results |
| `figures/` | Main and supplementary figures |
| `scripts/` | Statistical evaluation and figure reproduction scripts |
| `requirements.txt` | Python dependencies |
| `LICENSE` | MIT License |

## Figure reproduction

Figures 2, 3 and S3.1 can be reproduced using the aggregate data included in this repository.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt

python scripts/figure2.py --input-dir results --output-dir local_results/figures
python scripts/figure3.py --input-dir results --output-dir local_results/figures
python scripts/figure_s3_1.py --input-dir results --output-dir local_results/figures
```

Figure 1 is provided in the `figures/` directory. Its regeneration requires the original matched evaluation data.

## Statistical reproducibility

The NB27 evaluation statistics, including the paired isolate-cluster bootstrap, can be recomputed using the original matched evaluation dataset.

```sh
python scripts/recompute_nb27.py /path/to/OS_NB27_Oxford_Matched_Evaluation.csv --output-dir local_results
```

The supplied notebooks require the original MC and BMC-N development and prediction datasets. These upstream resources and isolate-level evaluation records are not distributed with this repository.

The NB27 public notebook uses a generalised reference-genome uniqueness check while preserving the original frozen baseline checksum verification.

## Data sources

- Matlock WM, Lipworth S, Shaw LP, Stoesser N. Oxfordshire human bloodstream infection isolate sequence data. Figshare+, 2023. DOI: [10.25452/figshare.plus.24573268](https://doi.org/10.25452/figshare.plus.24573268).
- Lipworth S et al. Estimating the association of antimicrobial resistance genes with minimum inhibitory concentration in *Escherichia coli*: an observational study. *Lancet Microbe*. 2025;6(11):101183. DOI: [10.1016/j.lanmic.2025.101183](https://doi.org/10.1016/j.lanmic.2025.101183).
- Oxford MIC source repository: [samlipworth/ecoli_mic_arg](https://github.com/samlipworth/ecoli_mic_arg).

## License

The original research code is released under the MIT License. Third-party data and upstream model resources remain subject to their respective licensing terms.

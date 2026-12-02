# Replication materials

**Functional-Specific Uncertainty Propagation in Exact and Variational Bayesian Inference under Local Weak Information**

This repository provides the code, data and numerical results for the synthetic experiment, the deterministic limiting experiment and the ISIS-2 illustration presented in the article.

## Repository structure

| Path | Contents |
|---|---|
| `simulation/` | Data generation, model fitting, infinitesimal jackknife (IJ), summary statistics, replicate-level results and execution metadata. |
| `limit/` | Deterministic integration, numerical refinement, gradient diagnostics and results. |
| `isis2/` | Published aggregate counts, analysis code and results. |
| `figures/`, `plot_results.py` | Article figures and plotting code. |
| `verify_summaries.py`, `check_paper_tables.py` | Numerical verification scripts. |

## Requirements

The reference environment is x86_64 Linux, R 4.5.2 (base R with OpenBLAS) and Python 3.13.5. The parallel R runner requires Linux. Python dependencies are listed in `requirements.txt`.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

## Reproduce the reported summaries and figures

Run from the repository root:

```sh
sha256sum -c SHA256SUMS.txt
Rscript simulation/summarise_archived.R recomputed/summary
python verify_summaries.py simulation/archived/summary recomputed/summary
python plot_results.py
```

These commands use the archived replicate-level results without refitting models. Use a fresh output directory for the summaries. The plotting script replaces the figure PDFs; run it in a working copy to preserve the archived files. Selected table entries can be checked against the matching manuscript and supplement LaTeX sources (distributed separately) using `python check_paper_tables.py /path/to/manuscript-sources`.

## Rerun the analyses

Use a separate working copy and fresh output directories.

### Synthetic experiment

```sh
export EXA_OUT="$PWD/recomputed/simulation"
export EXA_WORKERS=4
Rscript simulation/run.R --smoke
Rscript simulation/summarise.R --smoke
```

To rerun the complete experiment:

```sh
RUN_FINAL=YES Rscript simulation/run.R --final
Rscript simulation/summarise.R --final
```

The smoke test uses 12 datasets; the full experiment uses 12,000. Across-replicate variance estimates are unavailable with one replicate per scenario. The distributed runner preserves the statistical functions and random-number streams of the original experiment. New runs create their own checkpoints; the archive contains replicate-level CSV exports, seeds, configuration and session records.

### Limiting experiment

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python limit/58_A1_limite.py
python limit/58_A1_refinamiento.py
python limit/58_A1_gradiente_activo.py
```

The refinement step completes the numerical integration; final convergence checks are recorded in `limit/58_A1_estado_convergencia.csv`.

### ISIS-2

```sh
Rscript isis2/analyse.R --check
```

The ISIS-2 analysis writes results to a new timestamped directory. The article plotting script uses the archived results.

## Numerical verification

The archived replicate-level results reproduce the four summary files within absolute and relative tolerances of `1e-12` and `1e-8`, respectively. All 46,836 compared entries passed. The fixed-data checks and 12-dataset smoke test also completed successfully. These checks complement, rather than replace, a full computational rerun.

## Data source

The synthetic data are generated binomial counts. The ISIS-2 illustration uses aggregate counts from Figure 5(b) of ISIS-2 Collaborative Group (1988), *The Lancet*, 332, 349–360. DOI: [10.1016/S0140-6736(88)92833-4](https://doi.org/10.1016/S0140-6736(88)92833-4). No individual-level patient data are used.

# Simulation Framework – Reconstructed Data

Code for the paper **"Filling the gaps: impacts of reconstructed fisheries data on stock assessment bias and performance"** (Fisheries Research; manuscript FISH16223), by Matheus L. S. Silva.

The study asks a simple question: **when catch and length-composition data have gaps and we fill them with a reconstruction method, how much does that change the result of a stock assessment?**
We answer it with a simulation experiment (king mackerel life history), in which the true population is known, so the assessment can be compared with the truth.

---

## What the code does

The script runs the whole experiment from start to finish:

| Step | What happens |
|---|---|
| 1. Operating model (OM) | A virtual stock is simulated with the R package **MSEtool**. This gives the "truth" (biomass, recruitment, reference points) and the observed data (catches, length compositions, abundance index) with observation error. |
| 2. Data gaps | Two gap scenarios are created: **small gaps** (3 of every 13 years missing) and **big gaps** (5 of every 15 years missing). |
| 3. Reconstruction | The gaps in catch and mean length are filled with four methods: **Naive** (mean of the neighbouring observed years), **ARIMA**, **GAM** and a **neural network (NN)**. Observed years are always kept; only gap years are filled. Methods are validated on removed years. |
| 4. Length compositions | Length compositions for the gap years are generated from a lognormal distribution around the reconstructed mean length. |
| 5. Stock assessment | **Stock Synthesis 3 (SS3)** is run for each population in five ways: *replica*, *self-test*, *complete data*, *small-gap reconstructed data* and *big-gap reconstructed data*. |
| 6. Bias and figures | Biases, reference points (MSY, FMSY, SSBMSY/SSB0, SSB2025/SSBMSY, SL50, lnR0) and all figures and tables of the paper are produced. |

### The error components (Table 3 of the paper)

| Name | What it compares | What it tells us |
|---|---|---|
| **Replica** | SS3 with the OM's true parameters and true catches vs. the OM | Whether SS3 and the OM describe the same population dynamics (should be ~0). |
| **Self-test** | SS3 estimating from error-free data vs. the truth | Whether the estimation itself is unbiased when data are perfect. |
| **Baseline bias** | SS3 with complete (noisy) data vs. the truth | The error of the assessment that exists even with no gaps. |
| **Data bias** | SS3 with reconstructed data vs. SS3 with complete data | The change caused only by the gaps and their reconstruction (the main interest of the study). |
| **Total bias** | SS3 with reconstructed data vs. the truth | Baseline bias + data bias. |

---

## Requirements

* **R** (≥ 4.2) with the packages: `MSEtool`, `dplyr`, `tidyr`, `ggplot2`, `mgcv`, `forecast`, `parallel`, `r4ss`, `keras`, `tensorflow`.
* **Neural network:** `keras` needs Python with TensorFlow. We used Python 3.11 installed with
  `keras::install_keras(method = "virtualenv", python_version = "3.11")`.
* **Stock Synthesis 3.30.23.1** executable (`ss3.exe` on Windows), downloaded from the official releases: <https://github.com/nmfs-stock-synthesis/stock-synthesis/releases>.
  It is **not** included in this repository.

## Folder structure

Place the files like this (the script uses the working directory as the base):

```
Simulation-Framework-Reconstructed-Data/
├── Simulation_Framework_Reconstructed_Data.R   # main script (run this)
├── SS3_functions.R                             # functions that write the SS3 input files
├── SS3/
│   └── input/
│       └── ss3.exe                             # SS3 executable (download separately)
└── README.md
```

## How to run

1. Open `Simulation_Framework_Reconstructed_Data.R` and edit the `setwd()` line in Section 0 to the path of this folder on your computer.
2. **Test first:** set `quick_test <- TRUE` (2 populations per error level, short neural-network training). It takes a few minutes and checks that every step works on your machine.
3. **Full run:** set `quick_test <- FALSE`. The paper uses `nsim_per_scenario <- 50` (50 populations × 2 error levels = 100 populations, 1,600 reconstructed series and 500 SS3 runs). This is slow; the script uses all cores minus one.
4. Run the whole script (`source()` or run it in RStudio).

Main settings (Section 0 of the script):

| Setting | Meaning |
|---|---|
| `quick_test` | `TRUE` = fast check of the pipeline; `FALSE` = real run. |
| `nsim_per_scenario` | Populations simulated per error level (paper: 50). |
| `nn_epochs` | Training epochs of the neural network. |
| `force_rerun` | `FALSE` = finished steps are reused if the run stops and is restarted; `TRUE` = recompute everything. |

Each configuration saves its results in its own folder (`results_v2_quick`, `results_v2_n30`, `results_v2_n50`, …), so different runs never overwrite each other. Because the intermediate results are saved, you can change a figure in Section 7 and re-run only that part without repeating the simulations.

The random seed is fixed (`set.seed(2026)`), so the experiment is reproducible.

## Main outputs (inside `results_v2_n50/`)

* `figures/` – all figures of the paper (reconstruction error, SS3 diagnostics, model equivalence, baseline and data bias, reference points).
* `Table_summary_performance.csv` – bias and RMSE by error level and gap scenario.
* `Table_reference_points_relative_error.csv` – errors in MSY, FMSY, SSBMSY/SSB0 and stock status.
* `Table_convergence.csv` – SS3 convergence and Hessian diagnostics.
* `Table_selftest_by_error_level.csv` – self-test results.
* `Table_baseline_bias_sources.csv` – regression explaining the baseline bias.
* `ssb_ss_out.csv`, `summary_ss_out.csv`, `rec_series.csv`, `rec_metrics.csv` – underlying results (SS3 spawning biomass, SS3 estimates, reconstructed series and their errors).

## Model settings used in the paper

* Beverton–Holt recruitment, steepness h = 0.68, R0 = 10,000.
* Recruitment variability (σR): 0.10–0.20 (low error) and 0.30–0.40 (high error); in SS3, σR is fixed at the OM value of each population.
* Abundance-index CV: 0.15–0.20 (low error) and 0.25–0.30 (high error).
* SS3 version 3.30.23.1, age-based selectivity, empirical weight at age, recruitment deviations with full bias adjustment.

## Citation

If you use this code, please cite the paper:

> Silva, M. L. S. et al. *Filling the gaps: impacts of reconstructed fisheries data on stock assessment bias and performance.* Fisheries Research (under revision, FISH16223).

Please update the reference with the final volume and DOI when the paper is published.

## Contact

Matheus L. S. Silva – PGRPAq, Universidade Federal Rural de Pernambuco (UFRPE), Recife, Brazil.

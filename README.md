# robLSTM

Scripts for experiments on robust time-series forecasting and outlier detection. The neural-network models are provided by the separate [robDeepTS R package](https://github.com/mikasip/robDeepTS); this repository contains experiment scripts and synthetic benchmark data rather than the package itself.

## Repository contents

- [`data/`](data/) contains synthetic outlier-detection benchmark series.
- [`synthetic_data_test.R`](synthetic_data_test.R) compares LSTM, robLSTM,
  ARIMA and robARIMA for outlier detection. It reports precision, recall and
  F1, and plots known and detected outliers.
- [`simulations/sim_robLSTM.R`](simulations/sim_robLSTM.R) runs simulated
  forecasting comparisons of ARIMA, robARIMA, LSTM and robLSTM.
- [`simulations/sim_robLSTM_hyperparam.R`](simulations/sim_robLSTM_hyperparam.R)
  compares six LSTM configurations with different scaling, loss and cleaning
  choices.
- [`simulations/gefcom2012_csc.R`](simulations/gefcom2012_csc.R) runs
  GEFCom2012 load-forecasting experiments for one zone, origin and
  contamination setting. [`simulations/collect_gefcom2012_csc.R`](simulations/collect_gefcom2012_csc.R)
  collects those runs and prints LaTeX summary tables.
- [`gefcom2012_outliers.R`](gefcom2012_outliers.R) implements contextual
  outlier generation. [`gefcom2012_contextual_tsclean.R`](gefcom2012_contextual_tsclean.R)
  investigates how `forecast::tsclean` handles contextual and global outliers.
- [`computation_times.R`](computation_times.R) measures selected model
  runtimes; [`utils.R`](utils.R) contains helpers for running model fits in
  separate R sessions.
- [`seasonal_methods.R`](seasonal_methods.R) and [`figures.R`](figures.R)
  contain supplementary analysis and plotting code. Some supplementary code
  depends on objects or scripts from an earlier workflow and may need adaptation.

## Data

The CSV files in [`data/`](data/) are from the
[TODS synthetic benchmark](https://github.com/datamllab/tods/tree/5bd1fb9b3c574146f89935a944614a5f1f67c915/benchmark/synthetic).
They contain a value and an outlier label for each observation, with five
outlier types at rates 5%, 10%, 15% and 20%. TODS is distributed under the
[Apache License 2.0](https://github.com/datamllab/tods/blob/5bd1fb9b3c574146f89935a944614a5f1f67c915/LICENSE).
The benchmark authors ask users to cite:

> Lai, K.-H., Zha, D., Xu, J., Zhao, Y., Wang, G., and Hu, X. (2021).
> *Revisiting Time Series Outlier Detection: Definitions and Benchmarks*.
> NeurIPS Datasets and Benchmarks.
> [Paper](https://openreview.net/forum?id=r8IvOsnHchr)

The GEFCom2012 experiments use the load series supplied by the R package
`tscompdata`; those data are not included here.

## Requirements and running

Install [robDeepTS](https://github.com/mikasip/robDeepTS) and configure its
TensorFlow/Keras backend as described in its documentation. Depending on the
script, additional R packages include `forecast`, `robustarima`, `tscompdata`,
`data.table`, `MASS`, `ggplot2`, `patchwork`, `xtable`, `callr` and `httpgd`.
Scripts are research workflows, not a single package or automated pipeline;
inspect their settings and dependencies before running them.

From the repository root, [`synthetic_data_test.R`](synthetic_data_test.R)
can be run section by section in an R editor. By default it fits both LSTM
variants with ten seeds for each dataset and may take a long time. It saves
`lstm_run.rds` and `roblstm_run.rds` locally.

The simulation scripts accept the following arguments:

```text
<start_seed> <Nsim> <outlier_type> <outlier_value> <nonstat_ar> <nonstat_var> <nonstat_trend>
```

`outlier_type` is `t`, `additive`, `additive_end`, `innovation` or `none`;
`outlier_value` is `constant` or `normal`; the three nonstationarity flags
are `0` or `1`. For example:

```sh
mkdir -p sim_res sim_res_hyperparam
Rscript simulations/sim_robLSTM.R 1 1 none constant 0 0 0
Rscript simulations/sim_robLSTM_hyperparam.R 1 1 none constant 0 0 0
```

The GEFCom script accepts `<test_offset> <outlier_rate> <zone>`: offsets
`0, 10, ..., 990`, rates `0` or `0.05`, and zones `1` through `20`.
It creates a result file per run. It currently has project-specific HPC
library and source paths; adapt them for your environment. The collector also
has an absolute `results_dir` that must be changed to the local result
directory before running it.

The standalone cleaning experiment can be run from the repository root:

```sh
Rscript gefcom2012_contextual_tsclean.R
```

An optional output prefix writes CSV summaries and a plot; without it the summaries are printed to the console.

## Generated results

Result directories and generated `.RData`, `.rds` and PDF files are not
included in a fresh clone. Existing result summaries and figures therefore
require the corresponding experiments to be rerun or results to be obtained
separately. 

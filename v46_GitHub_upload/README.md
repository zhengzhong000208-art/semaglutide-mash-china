# Semaglutide for MASH in China

Companion code for the version 46 manuscript, *Projected liver outcomes and costs of semaglutide for steatohepatitis in China*.

The annual-cycle Markov model estimates ten-year liver outcomes, national outcomes through 2040, discounted lifetime costs and quality-adjusted life-years, and five-year budget impact across screening pathways.

## Run the analysis

Tested on Windows with Python 3.13.5. The scripts resolve input paths relative to this checkout.

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe run.py --quick
.\.venv\Scripts\python.exe run.py
```

The quick run generates deterministic results, persistence curves and economic scenarios. The full run also performs the 10,000-draw probabilistic sensitivity analysis, screening scenarios, efficacy thresholds and exports the seven figures. Both modes check key results against the manuscript. To choose a different destination, pass `--output PATH`. Use an empty output directory for each run. Some scenario labels and filenames retain their original Chinese identifiers.

## Where to find the results

| Manuscript item | Generated file or prefix in outputs |
|---|---|
| Table 1 and baseline eligibility | 01_*, 01b_* |
| Tables 2–3, persistence and central scenarios | persistence.csv, 02_* |
| Table 4 and Supplementary Table S7 | 20_*–26_* |
| Supplementary Table S3 | first_cycle.csv |
| Supplementary Tables S4–S5 | economics.csv, exploratory.csv |
| Supplementary Table S6 and acceptability curves | 12_*, 13_* |
| Supplementary Tables S8–S9 | 04_*, 06_*, persistence.csv |
| External comparison | 07_* |
| Efficacy thresholds | 27_*, 28_* |
| Figures 1–4 and S1–S3 | Fig*.png and Fig*.pdf |

Five-year budgets in model outputs are commonly reported in billion CNY (`budget_bn`) or hundred million CNY (`netYi`, `totalYi`). The engine uses a 5% base-case annual discount rate for lifetime costs and QALYs and leaves the five-year budget undiscounted. The model follows the version 39 correction of the uncertainty limit for F1 regression. The seed for the clinical parameter draws is 20261222.

## Inputs and scope

The input files contain aggregate model parameters and derived arrays, not patient records. See [Input provenance](inputs/README.md). The version 46 manuscript and Word supplement are separate editorial artifacts. This release regenerates the model outputs and plot content. The 55-year age-specific curve and the two sampling panels of Fig. S1 use archived plotting values, and the Word checklist is maintained in the supplement. The Cao price adjustment uses the CPI multiplier as rounded in the supplement. Figure typography and panel spacing can differ from the Word copies.

[GitHub upload instructions (Chinese)](UPLOAD_GITHUB_zh.md)


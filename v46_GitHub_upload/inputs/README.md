# Aggregate model inputs

| File | Provenance and interpretation |
|---|---|
| parameters.csv | Model-use values, parameter distributions and source labels extracted from the project parameter audit. Transition rates and trial inputs should be read with Supplementary Tables S1 and S2. The version 39 early-stage transition correction is coded in engine35a.py. |
| population.csv | Annual Chinese population counts by representative age used in the original analysis. Projections draw on UN World Population Prospects. |
| screening_age_weights.csv | CHESS-LiverHealth study-derived age-specific screening weights rescaled to 434 and 149 participants in the two stiffness intervals. |
| background_mortality.csv | The model's derived background annual mortality probabilities by attained age and year, after applying the original model's cause-of-death adjustment. |
| biopsy_stage_mix.csv | Model-derived probabilities for F0–F1, F2, F3 and F4 in the two liver-stiffness intervals, constrained by published biopsy evidence. |
| constants.json | Reference value per QALY, aggregate baseline diabetes population and first-year persistence inputs for alternative exposure scenarios. |
| age55_plot_inputs.csv | Aggregate values from the age-55-specific scenario for Fig. S3c. |
| one_way_plot_inputs.csv | Aggregate one-way sensitivity results for Fig. S1a,b. Fig. S1c uses current model outputs. |

The extracted snapshots preserve the model-ready inputs. The preprocessing of the original population, mortality and clinical source files is outside this release.

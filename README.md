# COMP0212 Group 04 — Single versus split caffeine dosing

We use a published single-dose caffeine experiment to estimate how quickly plasma concentration rises and falls. We then use the fitted model to predict what happens when the same daily intake is taken at breakfast or split between breakfast and the afternoon.

## Reproduce all four report figures

With the repository root as the MATLAB Current Folder, run the following commands. All data, source and output paths below are relative to the pilot folder.

```matlab
cd research/caffeine-pilot
run_caffeine_pilot(true)
```

Tested with base MATLAB R2025b. The simulation reads the included CSVs and runs offline without extra toolboxes. This command regenerates four report figures and three CSV tables in `output/`, plus the diagnostics below. It calls `plot_half_life.m` automatically with the same half-lives used for the paired comparison (seed 212).

For a shorter run, use `run_caffeine_pilot` without arguments. It skips the half-life plot and detailed diagnostics. Any previous copies of those files remain unchanged.

## Report figures

1. **How well does the model describe one serving?** The study measured plasma concentration after a single 96.34 mg dose. We fit the models to six group-average observations and check their predictions at four other times on the same curve. [Observed and fitted concentrations](research/caffeine-pilot/output/model_fit.png)
2. **What happens if we move half the caffeine to the afternoon?** Using the fitted parameters, we simulate 200 mg at breakfast and compare it with 100 mg at breakfast plus 100 mg at 14:00. Compare the heights of the peaks, then read both curves at 22:00. These curves are predictions for schedules we chose. [Simulated drinking schedules](research/caffeine-pilot/output/schedule_comparison.png)
3. **How is individual variation modelled?** [The half-life histogram](research/caffeine-pilot/output/lognormal_half_life.png) compares the 5,000 simulated draws with the assumed lognormal density (mean 4.87 h, SD 1.39 h).
4. **How much do the timing effects vary?** [Compare the two simulated evening concentration distributions](research/caffeine-pilot/output/monte_carlo.png).

For the equations, the origin of each CSV and the limits of the evidence, see the [research design](research/caffeine-pilot/Research%20Design.md).

## Data and sources

Inputs:

- `data/teekachunhatean2013_cc_digitized.csv`: 10 approximately digitized group-mean plasma points, with a fixed 6/4 calibration/holdout split and an extraction envelope. Not individual records.
- `data/teekachunhatean2013_oral_summary.csv`: five published oral-arm summary statistics.
- `data/teekachunhatean2013_protocol.csv`: published dose and protocol information.
- `data/lin2022_saliva_summary.csv`: 66 summary cells extracted from the existing original supplement, covering two analytes and three conditions. Internal timestamps intentionally remain blank.

Provenance:

- `sources/retrieval_manifest.json` records bounded literature retrieval, including failures and partial downloads. This was a targeted search, not a systematic review.
- `data/input_manifest.json` records source-file hashes and extraction limits.
- `data/digitization_manifest.json` records the original figure hash, pixel calibration, license, and approximate manual readings.
- `prepare_inputs.py` extracts the original article table and the Lin supplement from explicitly supplied files or the local `sources/` cache.
- `digitize_curve.py` records the manually inspected marker coordinates. Independent re-digitization is still needed.
- `retrieve_literature.py` retrieves the bounded source set. Re-running it is optional and requires network access.

## Outputs

The full run produces these seven files in `output/`.

| File | Purpose |
|---|---|
| `lognormal_half_life.png` | Sampled half-lives and the theoretical lognormal density (full run only). |
| `model_fit.png` | Fitted curves, calibration/withheld means, and RMSE comparison. |
| `model_evaluation.csv` | Both models' fitted parameters, half-lives, and calibration/holdout RMSE. `ka=Inf` denotes the instantaneous-absorption baseline. |
| `schedule_comparison.png` | One morning dose versus two split doses. |
| `monte_carlo.png` | Overlaid 22:00 concentration distributions. Dashed lines mark the two medians. |
| `schedule_metrics.csv` | Both schedules' concentration metrics plus paired random-clearance scenario percentiles. |
| `checks.csv` | Numerical checks, same-study AUC consistency, and the unresolved external decay comparisons. |

### Paired Monte Carlo simulation

The default run samples 5,000 half-lives and uses each one across both schedules. For each pair, it records how much the later intake changes plasma concentration at 22:00.

In `schedule_metrics.csv`, `paired_reference` identifies the comparison schedule.
The `scenario_delta22_*` columns are later/split minus reference concentrations
at 22:00, in mg/L. They are populated only for the split schedule row; blank
references and NaNs mean no paired comparison is assigned to that row. These
percentiles describe assumed clearance scenarios, not population confidence
intervals. Fixed-parameter metrics use curve-fitted parameters, while random
half-lives match the published summary mean and SD.

In `checks.csv`, `reference` is a tolerance for numerical rows and an observed
value for empirical rows. Numerical statuses are `pass` or `fail`. AUC rows are
labelled `diagnostic`, and external comparisons remain `review_required`.
Numerical success does not mean the external model validation passed.

### Full-run diagnostics

`run_caffeine_pilot(true)` also writes the following files to `output/diagnostics/`.

- `summary_parameters.csv`, `summary_checks.csv`, `summary_anchor_check.png`:
  the separate summary-matching exercise, not the parameters used for schedules.
- `curve_multistart.csv`, `curve_predictions.csv`: detailed fit records.
- `scenario_draws.csv`: all 5,000 clearance scenario draws.
- `extraction_sensitivity.csv`: 100 bounded perturbation/refit runs.
- `sensitivity.csv`: six one-at-a-time sensitivity scenarios.

Git tracks the four report figures and three CSV tables. Detailed diagnostics stay local. Each run overwrites the outputs it generates. Check for the completion message before using them, as an interrupted run may leave older files in place.

No sleep, alertness, efficacy, toxicity, or personalized consumption recommendation is estimated.

## Optional input preparation

The input CSVs are already included. These preparation scripts are not required
to run MATLAB. They use Python 3's standard library; retrieval also requires `curl`
and internet access. There is no dependency on Codex or a personal course folder.

From the repository root in a terminal, run the optional preparation steps in the pilot folder.

```bash
cd research/caffeine-pilot
python3 retrieve_literature.py
python3 prepare_inputs.py
python3 digitize_curve.py
```

Retrieval can fail or return partial packages. Check `sources/retrieval_manifest.json`
and the downloaded files before proceeding. The expected source files are
`sources/PMC3603218.xml`, `sources/Data_Sheet_1.docx`, and
`sources/ISRN.PHARMACOLOGY2013-147238.002.jpg`. Article and supplement links
are documented in the research design and input manifests. Downloaded source
files are ignored by Git.

If the originals are stored elsewhere, pass their locations explicitly:

```bash
python3 prepare_inputs.py --article /path/to/PMC3603218.xml --supplement /path/to/Data_Sheet_1.docx
python3 digitize_curve.py --figure /path/to/ISRN.PHARMACOLOGY2013-147238.002.jpg
```

`digitize_curve.py` reconstructs the CSV from the recorded manual marker readings;
it does not automatically extract points from an arbitrary image. Use the original
image and independently check those readings before final analysis.

## Archived work

The [archive](archive/) contains the earlier smoking and tea studies and the presentation notes. The final report uses only the [caffeine timing model](research/caffeine-pilot/run_caffeine_pilot.m).

# How does caffeine timing change peak and evening plasma concentration?

## 1. Introduction

Suppose someone consumes the same total amount of caffeine in two different ways. They can take all 200 mg at breakfast, or take 100 mg at breakfast and save 100 mg for the afternoon. **How much does splitting the dose change the highest plasma concentration during the day and the concentration at 22:00? How sensitive is that difference to the speed of elimination?**

We chose 200 mg because it divides into two equal servings. We use 08:00 as a common starting time and 22:00 as a common evening observation time. These are simulation choices. The study used to fit the model measured a single oral dose of about 96 mg. Our outcomes are concentrations in mg/L. Sleep and alertness would require separate measurements.

The project connects three course topics. Ordinary differential equations describe how caffeine moves through the system. Random sampling represents plausible differences in elimination half-life. Statistical comparisons tell us how well each model predicts reserved observations and how much the estimated timing effect varies across scenarios.

## 2. Background and context

After someone drinks coffee, absorption takes time. Early on, caffeine can enter the circulation faster than the body eliminates it, so plasma concentration rises. The peak occurs when those rates are equal. Later, elimination dominates and concentration falls. If a second serving arrives during this decline, its contribution overlaps with what remains from breakfast.

We use a standard oral pharmacokinetic model with a site of absorption and one central compartment. An earlier caffeine study used first-order absorption and elimination in a population model. We adopt that structure and estimate effective parameters from a published group-average curve. [Seng et al., original model](https://pubmed.ncbi.nlm.nih.gov/19125908/)

## 3. Methodology

**Building the equations.** Let (G) be the amount awaiting absorption and (B) the central amount expressed in oral-dose equivalents, both in mg. Time is measured in hours. We assume zero initial caffeine for the simulations. At each intake, add the dose to (G). Between intakes, the equations are

$$
\frac{dG}{dt}=-k_aG, \qquad
\frac{dB}{dt}=k_aG-k_eB, \qquad
C(t)=\frac{B(t)}{V/F}.
$$

The term (k_aG) leaves the absorption site and enters the central compartment. The term (k_eB) leaves the central compartment through elimination. Both rate constants have units of inverse hours. The apparent volume (V/F), in litres, converts the central amount to the plasma concentration that the study measured. Oral observations support estimation of this combined volume parameter.

**Comparison model and fitting.** The baseline puts each dose directly into the central compartment and uses (dB/dt=-k_eB). Its peak occurs immediately after a single dose. We fit each model independently to the same six plasma observations and compare predictions at four reserved times using root mean squared error (RMSE, mg/L). MATLAB provides the fitting routine and ODE solver in one runnable pilot. We compare the numerical solution with the analytical solution and check mass balance. [MATLAB pilot](run_caffeine_pilot.m)

**Where randomness enters.** The oral study reported a mean half-life of 4.87 h and an SD of 1.39 h. We assume a positive lognormal distribution with those moments and draw 5,000 half-lives with a fixed seed. Each draw gives an elimination rate through (k_e=\ln(2)/t_{1/2}). Within a draw, we use the same rate for every schedule and keep absorption and apparent volume fixed. The difference between two evening concentrations then measures the effect of timing for that simulated half-life. The resulting percentiles describe the spread under our distribution assumption. [Oral study, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3603218/#tab1)

## 4. Preliminary results

**Where the observations came from.** We built four input files directly from two published experiments. Their roles differ.

| Input CSV | How we obtained it | Use in the pilot |
|---|---|---|
| [Oral protocol](data/teekachunhatean2013_protocol.csv) | Manually transcribed the dose and experimental conditions from the Results and Methods of the oral study. | Sets the fitting dose to 96.34 mg. |
| [Plasma curve](data/teekachunhatean2013_cc_digitized.csv) | Read the ten oral-coffee markers in Figure 2, converted their vertical positions to mg/L and paired them with the protocol sampling times. Each is an approximate mean for 11 participants. | Six points fit the curves. Observations at 20, 40, 90 and 480 min evaluate predictions. |
| [Oral summary](data/teekachunhatean2013_oral_summary.csv) | Extracted five means and SDs from the oral column of Table 1 in the article XML. | Supplies half-life moments and a separate check of total exposure using summary-derived parameters. |
| [Saliva summary](data/lin2022_saliva_summary.csv) | Extracted means and SDs from Lin et al.'s supplementary Word document, Table S1. | Two withdrawal samples provide an external comparison of late decline. |

The first three files describe the same oral experiment. The fourth comes from a separate withdrawal study. [Teekachunhatean et al., original plasma experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC3603218/) · [Lin et al., original saliva experiment and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC8849224/#SM1)

**Can the models describe a single serving?** Adding gradual absorption reduced RMSE on the four reserved observations from **0.276 to 0.181 mg/L**. These observations test prediction at other times on the same group-average curve. The candidate fit gave an effective half-life of 4.17 h. This fitted value drives the fixed-parameter schedules below, while the random scenarios use the published half-life moments. [Fit metrics](output/model_evaluation.csv)

![Single-dose plasma observations and fitted baseline and absorption models](output/model_fit.png)

**What changes when we move the second serving?** Each row below uses the fitted absorption model and a total intake of 200 mg. The peak is the maximum between 08:00 and 22:00.

| Simulated schedule | Peak (mg/L) | At 22:00 (mg/L) |
|---|---:|---:|
| 200 mg at 08:00 | 4.41 | 0.51 |
| 100 mg at 08:00 and 14:00 | 3.06 | 0.94 |
| 100 mg at 08:00 and 12:00 | 3.40 | 0.75 |
| 100 mg at 08:00 and 16:00 | 2.82 | 1.22 |

![Predicted plasma concentration over time under four equal-total-dose schedules](output/schedule_comparison.png)

Splitting the morning dose with a serving at 14:00 lowers the predicted peak and leaves more caffeine in plasma at 22:00. Comparing the last two rows holds both serving sizes fixed. Moving only the second serving four hours later raises the evening concentration by about **0.47 mg/L**. In the random half-life scenarios, the split-at-14:00 schedule exceeds the morning-only schedule at 22:00 by a median **0.47 mg/L**, with a central 95% scenario interval of **0.27 to 0.52 mg/L**. [Schedule metrics](output/schedule_metrics.csv)

## 5. Challenges and assumptions

- **Reading the source figure.** Marker thickness limits the precision of the digitized concentrations. A three-pixel reading difference corresponds to about 0.043 mg/L. The ten means also conceal differences between participants.
- **Predicting a second dose.** Linear absorption and elimination allow doses to add together. Using a single-dose experiment to predict a 200 mg repeated-intake schedule depends on that assumption. A measured repeat-dose plasma curve would test it directly.
- **An unresolved external check.** Over a 19-hour withdrawal interval, the saliva study's final group mean was 10.9% of its initial value. The plasma-fitted model predicts 4.3%. It predicts a faster decline. The studies differ in intake history, participants and sampling medium, which limits attribution of the discrepancy. [Check results](output/checks.csv)

## 6. Project plan

| Case study | Objective | Next check |
|---|---|---|
| One morning dose versus a morning and afternoon split | Quantify the trade-off between peak and evening concentration at the same daily intake. | Seek an independent plasma dataset with known oral doses, intake times and several samples after the second dose. Predict it with the existing parameters before considering any refit. |
| Second serving at noon versus 16:00 | Isolate the effect of a four-hour delay with both serving sizes fixed. | Examine how the evening difference changes across elimination half-lives and how sensitive the predicted peak is to the absorption rate. |

A second group member can independently read the ten original figure markers to check extraction uncertainty. If suitable repeat-dose observations remain unavailable, the final report can give the equal-dose comparisons as model predictions and document the limits of the available experimental checks.

## 7. Conclusion

In our pilot, splitting 200 mg between 08:00 and 14:00 lowered the predicted peak from **4.41 to 3.06 mg/L** and raised evening concentration from **0.51 to 0.94 mg/L**. The ODE explains how absorption and elimination produce this trade-off. The paired simulations show how its magnitude changes across assumed half-lives. The strongest experimental support so far concerns the single-dose curve. Testing the second-dose prediction is the next research priority.

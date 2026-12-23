# How does caffeine timing change peak and evening plasma concentration?

## 1. Introduction

Suppose someone consumes the same total amount of caffeine in two different ways. They can take all 200 mg at breakfast, or take 100 mg at breakfast and save 100 mg for the afternoon. **How much does splitting the dose change the highest plasma concentration during the day and the concentration at 22:00? How sensitive is that difference to the speed of elimination?**

We chose 200 mg because it divides into two equal servings. We use 08:00 as a common starting time and 22:00 as a common evening observation time. These are simulation choices. The study used to fit the model measured a single oral dose of about 96 mg. Our outcomes are concentrations in mg/L. Sleep and alertness would require separate measurements.

The project connects three course topics. Ordinary differential equations describe how caffeine moves through the system. Random sampling represents plausible differences in elimination half-life. Statistical comparisons tell us how well each model predicts reserved observations and how much the estimated timing effect varies across scenarios.

## 2. Background and context

After someone drinks coffee, absorption takes time. Early on, caffeine can enter the circulation faster than the body eliminates it, so plasma concentration rises. The peak occurs when those rates are equal. Later, elimination dominates and concentration falls. If a second serving arrives during this decline, its contribution overlaps with what remains from breakfast.

We use a standard oral pharmacokinetic model with a site of absorption and one central compartment. An earlier caffeine study used first-order absorption and elimination in a population model. We adopt that structure and estimate effective parameters from a published group-average curve. [Seng et al., original model](https://pubmed.ncbi.nlm.nih.gov/19125908/)

## 3. Methodology

**Building the equations.** Let $G$ be the amount awaiting absorption and $B$ the central amount expressed in oral-dose equivalents, both in mg. Time is measured in hours. We assume zero initial caffeine for the simulations. At each intake, add the dose to $G$. Between intakes, the equations are

$$
\frac{dG}{dt}=-k_aG, \qquad
\frac{dB}{dt}=k_aG-k_eB, \qquad
C(t)=\frac{B(t)}{V/F}.
$$

The term $k_aG$ leaves the absorption site and enters the central compartment. The term $k_eB$ leaves the central compartment through elimination. Both rate constants have units of inverse hours. The apparent volume $V/F$, in litres, converts the central amount to the plasma concentration that the study measured. Oral observations support estimation of this combined volume parameter.

**Comparison model and fitting.** The baseline puts each dose directly into the central compartment and uses $dB/dt=-k_eB$. Its peak occurs immediately after a single dose. We fit each model independently to the same six plasma observations and compare predictions at four reserved times using root mean squared error (RMSE, mg/L). MATLAB provides the fitting routine and ODE solver in one runnable pilot. We compare the numerical solution with the analytical solution and check mass balance. [MATLAB pilot](../research/caffeine-pilot/run_caffeine_pilot.m)

**Paired Monte Carlo simulation.** The oral study reported a mean half-life of 4.87 h and an SD of 1.39 h. We assume a positive lognormal distribution with those moments and draw 5,000 half-lives with a fixed seed. Each draw gives an elimination rate through $k_e=\ln(2)/t_{1/2}$. Within a draw, we use the same rate for every schedule and keep absorption and apparent volume fixed. The difference between two evening concentrations then measures the effect of timing for that simulated half-life. The resulting percentiles describe the spread under our distribution assumption. [Oral study, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3603218/#tab1)

## 4. Preliminary results

**Where the observations came from.** We built four input files directly from two published experiments. Their roles differ.

| Input CSV | How we obtained it | Use in the pilot |
|---|---|---|
| [Oral protocol](../research/caffeine-pilot/data/teekachunhatean2013_protocol.csv) | Manually transcribed the dose and experimental conditions from the Results and Methods of the oral study. | Sets the fitting dose to 96.34 mg. |
| [Plasma curve](../research/caffeine-pilot/data/teekachunhatean2013_cc_digitized.csv) | Read the ten oral-coffee markers in Figure 2, converted their vertical positions to mg/L and paired them with the protocol sampling times. Each is an approximate mean for 11 participants. | Six points fit the curves. Observations at 20, 40, 90 and 480 min evaluate predictions. |
| [Oral summary](../research/caffeine-pilot/data/teekachunhatean2013_oral_summary.csv) | Extracted five means and SDs from the oral column of Table 1 in the article XML. | Supplies half-life moments and a separate check of total exposure using summary-derived parameters. |
| [Saliva summary](../research/caffeine-pilot/data/lin2022_saliva_summary.csv) | Extracted means and SDs from Lin et al.'s supplementary Word document, Table S1. | Two withdrawal samples provide an external comparison of late decline. |

The first three files describe the same oral experiment. The fourth comes from a separate withdrawal study. [Teekachunhatean et al., original plasma experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC3603218/) · [Lin et al., original saliva experiment and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC8849224/#SM1)

**How well do the two models predict a single dose?** We fitted both models to the six black dots and saved the four red squares for evaluation. The dashed blue curve peaks immediately. The solid orange curve captures the initial rise as caffeine enters the bloodstream. The short vertical bars show uncertainty from reading the published figure.

![Single-dose plasma curves with holdout RMSE for each model](../research/caffeine-pilot/output/model_fit.png)

The two numbers on the right measure prediction error at the four withheld times. Allowing time for absorption reduced root mean squared error (RMSE) from **0.276 to 0.181 mg/L**, about **35%**. All four points come from the same group-average curve. We used the gradual absorption model for the schedule comparison, with a fitted half-life of 4.17 hours. [Fit metrics](../research/caffeine-pilot/output/model_evaluation.csv)

**What changes when we split the morning dose?** Each row below uses the fitted absorption model and a total intake of 200 mg. The peak is the maximum between 08:00 and 22:00.

| Simulated schedule | Peak (mg/L) | At 22:00 (mg/L) |
|---|---:|---:|
| 200 mg at 08:00 | 4.41 | 0.51 |
| 100 mg at 08:00 and 14:00 | 3.06 | 0.94 |

![Predicted plasma concentration over time under two equal-total-dose schedules](../research/caffeine-pilot/output/schedule_comparison.png)

The afternoon dose has six fewer hours to clear. With the fitted parameters, splitting the dose lowers the peak and raises the predicted concentration at 22:00 by about **0.44 mg/L**.

**How does the result vary across 5,000 simulated half-lives?** Each sampled half-life contributes one evening concentration to each histogram. The dashed lines mark the medians of **0.66 mg/L** for the morning-only schedule (blue) and **1.12 mg/L** for the split schedule (orange). The distributions overlap because clearance varies across simulations.

![Simulated evening concentrations for the two schedules across 5,000 paired draws.](../research/caffeine-pilot/output/monte_carlo.png)

For each simulated half-life, we also subtracted the morning-only concentration from the split concentration. The median paired increase was **0.47 mg/L**, with the middle 95% of simulated increases between **0.27 and 0.52 mg/L**. [Schedule metrics](../research/caffeine-pilot/output/schedule_metrics.csv)

## 5. Challenges and assumptions

- **Variation in elimination.** We assume a lognormal distribution for half-life. The study reports its mean and standard deviation, but the distribution shape remains uncertain.
- **Predicting a second dose.** Linear absorption and elimination allow doses to add together. Using a single-dose experiment to predict a 200 mg repeated-intake schedule depends on that assumption. A measured repeat-dose plasma curve would test it directly.
- **Scope of the model.** We predict plasma concentration. Assessing perceived alertness would require additional observations.

## 6. Project plan

| Case study | Objective | Next check |
|---|---|---|
| Study individual diference in terms of figures and heredity| Make the model more generalised and reliable. | Explore a better way to simulate the individual differences instead of positive lognormal distribution |

To get rid of the figure and heredity differences, the best way is to have the testing population as much as possible. But the drawbacks would be the costly and complex. So we might move to simulate the individuals using another distribution with more contraints.

## 7. Conclusion

In our project, splitting 200 mg between 08:00 and 14:00 lowered the predicted peak from **4.41 to 3.06 mg/L** and raised evening concentration from **0.51 to 0.94 mg/L**. The ODE explains how absorption and elimination will be like after intaking caffeine. The paired simulations show how its magnitude changes across assumed half-lives under different conditions(tea, smoking). The strongest experimental support so far is the single-dose curve. Simulate individual difference in a more generalised way is the next research priority.

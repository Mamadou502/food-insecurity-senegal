# Household food insecurity in Senegal: FIES (Rasch model) and FCS

[Français](README.fr.md) | **English**

Statistical software project (Stata), 2nd year of the Statistical Analyst programme, ENSAE Pierre Ndiaye, Dakar, June 2026.
Author: **Ahamed MAMADOU ABDOUL-KARIM**. Supervisor: Mr Alioune CISSE.

## Goal

Measure household food insecurity in Senegal with two tools that look at different things, then compare them:

- **FIES** (FAO): what households experienced (worrying about food, skipping meals, going a whole day without eating…);
- **FCS** (Food Consumption Score, WFP): what households actually ate over 7 days.

Data: Harmonised Survey on Household Living Conditions (**EHCVM 2021-2022**, ANSD), about 7,100 households, survey-weighted analysis.

## Method

**1. Rasch model coded by hand.** For each raw score $s$ (from 1 to 7), the severity level $\theta$ is estimated by maximum likelihood, with a **Newton-Raphson algorithm written directly in Stata** (no package), using the FAO reference item severities $b_j$.

Probability that a household answers "yes" to item $j$:

$$P_j(\theta) = \frac{e^{\theta - b_j}}{1 + e^{\theta - b_j}}$$

Log-likelihood for a household with raw score $s$:

$$\ell(\theta) = \sum_{j=1}^{8} \Big[ x_j \, (\theta - b_j) - \ln\big(1 + e^{\theta - b_j}\big) \Big]$$

First and second derivatives:

$$\ell'(\theta) = s - \sum_{j=1}^{8} P_j(\theta) \qquad\qquad \ell''(\theta) = -\sum_{j=1}^{8} P_j(\theta)\,\big[1 - P_j(\theta)\big]$$

Newton-Raphson update, repeated until $\left|\theta^{(k+1)} - \theta^{(k)}\right| < 10^{-4}$:

$$\theta^{(k+1)} = \theta^{(k)} - \frac{\ell'\big(\theta^{(k)}\big)}{\ell''\big(\theta^{(k)}\big)}$$

| Raw score $s$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| Estimated $\hat{\theta}$ | −2.275 | −1.337 | −0.648 | −0.027 | 0.603 | 1.321 | 2.312 |

**2. Food Consumption Score.** For each household $i$, $f_g$ is the number of days (0 to 7) on which food group $g$ was eaten:

$$\text{FCS}_i = 2 f_{\text{staples}} + 3 f_{\text{pulses}} + 4 f_{\text{dairy}} + 4 f_{\text{meat, fish}} + f_{\text{vegetables}} + f_{\text{fruit}} + 0.5 f_{\text{sugar}} + 0.5 f_{\text{oil}}$$

Thresholds: poor if $\text{FCS} < 21$, borderline if $21 \le \text{FCS} \le 35$, acceptable if $\text{FCS} > 35$.

**3. Survey-weighted analysis** (`svy`) by sex, area of residence, marital status and education of the household head, and by region, then a cross-tabulation of FIES × FCS.

## Main results

- **29.7%** of households face moderate or severe food insecurity, very close to the official ANSD figure (29.9%).
- Rural areas are much more affected (mean FIES score 3.00 against 1.99 in towns); Tambacounda and Kolda are the most exposed regions.
- The two tools do not respond to the same factors: the FIES depends strongly on the household head's education, the FCS on their sex.
- 88.9% of households in severe food insecurity according to the FIES still have an "acceptable" FCS: the two indicators complement each other.

## Repository contents

```
code/fies_rasch_sca.do      full Stata program (FIES, Rasch, FCS, weighted analysis)
rapport/                    final report (PDF, in French)
```

## Data

The EHCVM files are **not** included: they are distributed by ANSD and the World Bank under terms of use. They can be requested from the World Bank Microdata Library (EHCVM 2021-2022, Senegal). Then change the `cd` line at the top of the program.

## Tools

Stata (`svy`, `recode`, `collapse`, `merge`, `forvalues` loops).

# Radioactive Decay Curve Analysis

A Python project that models and fits radioactive decay count data with a constant background and Poisson counting uncertainties. Built as a portfolio project for nuclear physics data analysis using `numpy`, `scipy`, and `matplotlib`.

## Physics & Model
In counting experiments, random fluctuations follow Poisson statistics, so the uncertainty on each measurement $N$ is taken as $\sigma = \sqrt{N}$. The data is fitted using weighted non-linear least squares (`scipy.optimize.curve_fit`) with the model:

$$N(t) = N_0 e^{-\lambda t} + B$$

where:
* $N_0$ is the initial signal count rate
* $\lambda$ is the decay constant (used to compute half-life $T_{1/2} = \frac{\ln 2}{\lambda}$ with propagated error)
* $B$ is the constant background level

Goodness of fit is evaluated using normalized residuals $(N_{\text{data}} - N_{\text{fit}})/\sigma$ and the reduced chi-squared ($\chi^2/\text{dof}$).

## Repository Structure
* `data/decay.csv` — Sample (simulated) time vs. count dataset
* `src/fit_decay.py` — Fitting script, error propagation, and plotting code
* `results/decay_fit.png` — Output plot showing the fit and residuals
* `requirements.txt` — Python dependencies

## How to Run
1. Install dependencies:
   ```bash
   pip install -r requirements.txt

   2. Run the analysis script:
   ```bash
   python src/fit_decay.py

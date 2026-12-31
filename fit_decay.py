import numpy as np
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt

data = np.loadtxt("data/decay.csv", delimiter=",", skiprows=1)
t = data[:, 0]
counts = data[:, 1]

sigma = np.sqrt(np.maximum(counts, 1.0))

def decay_model(t, n0, lam, bg):
    return n0 * np.exp(-lam * t) + bg

p0 = [counts[0], 0.02, np.min(counts)]
popt, pcov = curve_fit(decay_model, t, counts, p0=p0, sigma=sigma, absolute_sigma=True)
perr = np.sqrt(np.diag(pcov))

n0, lam, bg = popt
n0_err, lam_err, bg_err = perr

t_half = np.log(2) / lam
t_half_err = (np.log(2) / (lam**2)) * lam_err

model_vals = decay_model(t, *popt)
residuals = (counts - model_vals) / sigma
chi2 = np.sum(residuals**2)
dof = len(t) - len(popt)
red_chi2 = chi2 / dof

print(f"N0 = {n0:.1f} +/- {n0_err:.1f}")
print(f"lambda = {lam:.5f} +/- {lam_err:.5f} s^-1")
print(f"Background B = {bg:.1f} +/- {bg_err:.1f}")
print(f"Half-life T_1/2 = {t_half:.2f} +/- {t_half_err:.2f} s")
print(f"chi2/dof = {chi2:.2f}/{dof} = {red_chi2:.2f}")

fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True, figsize=(7, 6), gridspec_kw={"height_ratios": [3, 1]})

t_fine = np.linspace(t.min(), t.max(), 300)
ax1.errorbar(t, counts, yerr=sigma, fmt="o", capsize=3, label="Data (±√N)")
ax1.plot(t_fine, decay_model(t_fine, *popt), "-", label="Exponential + background fit")
ax1.set_ylabel("Counts")
ax1.set_title("Radioactive Decay Fit")
ax1.legend()
ax1.grid(True, alpha=0.3)

ax2.axhline(0, linestyle="--", color="gray")
ax2.plot(t, residuals, "o")
ax2.set_xlabel("Time (s)")
ax2.set_ylabel("(Data - Fit) / σ")
ax2.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig("results/decay_fit.png", dpi=200)
print("Saved plot to results/decay_fit.png")
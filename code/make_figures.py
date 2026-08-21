import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 11, "figure.dpi": 150})

d = json.load(open("/home/claude/catqec/results_final.json"))

a = np.array([r["alpha"] for r in d["alpha_scan"]])
gap = np.array([r["Gamma_x_liouvillian_gap"] for r in d["alpha_scan"]])
Gz = np.array([r["Gamma_z_mesolve"] for r in d["alpha_scan"]])
k1_fixed = d["alpha_scan"][0]["kappa1"]

k1s = np.array([r["kappa1"] for r in d["kappa1_scan"]])
gapk = np.array([r["Gamma_x_liouvillian_gap"] for r in d["kappa1_scan"]])
Gzk = np.array([r["Gamma_z_mesolve"] for r in d["kappa1_scan"]])
alpha_fixed = d["kappa1_scan"][0]["alpha"]

# --- Figure 1: bit-flip suppression vs alpha^2 ---
fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))

ax = axes[0]
ax.semilogy(a**2, gap, "o", color="#1f77b4", ms=7, label=r"Liouvillian gap $\Gamma_x$ (exact)")
slope, intercept = np.polyfit(a**2, np.log(gap), 1)
xx = np.linspace(a.min()**2, a.max()**2, 50)
ax.semilogy(xx, np.exp(intercept + slope * xx), "-", color="#1f77b4", alpha=0.6,
            label=fr"fit: $\Gamma_x \propto e^{{{slope:.2f}\,\alpha^2}}$")
Gx_theory = k1_fixed * a**2 * np.exp(-2 * a**2)
ax.semilogy(a**2, Gx_theory, "s--", color="#d62728", ms=6,
            label=r"naive dPT: $\kappa_1\alpha^2 e^{-2\alpha^2}$")
ax.set_xlabel(r"$\alpha^2$")
ax.set_ylabel(r"Bit-flip rate $\Gamma_x$")
ax.set_title(fr"Bit-flip suppression ($\kappa_1={k1_fixed}$)")
ax.legend(fontsize=8.5)

ax = axes[1]
ax.plot(a**2, Gz, "o-", color="#2ca02c", ms=7, label=r"$\Gamma_z$ (mesolve, fast segment)")
ax.plot(a**2, 2 * k1_fixed * a**2, "--", color="#ff7f0e",
        label=r"literature: $2\kappa_1\alpha^2$")
ax.set_xlabel(r"$\alpha^2$")
ax.set_ylabel(r"Phase-flip rate $\Gamma_z$")
ax.set_title(fr"Phase-flip scaling ($\kappa_1={k1_fixed}$)")
ax.legend(fontsize=9)

plt.tight_layout()
plt.savefig("/home/claude/catqec/fig1_alpha_scan.png")
plt.close()

# --- Figure 2: scaling with kappa1 at fixed alpha ---
fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))

ax = axes[0]
ax.loglog(k1s, gapk, "o", color="#1f77b4", ms=7, label=r"$\Gamma_x$ (Liouvillian gap)")
sk, ik = np.polyfit(np.log(k1s), np.log(gapk), 1)
ax.loglog(k1s, np.exp(ik) * k1s**sk, "-", color="#1f77b4", alpha=0.6,
          label=fr"fit slope $= {sk:.2f}$")
ax.loglog(k1s, k1s * alpha_fixed**2 * np.exp(-2 * alpha_fixed**2), "s--",
          color="#d62728", ms=6, label="naive dPT (slope$=1$)")
ax.set_xlabel(r"$\kappa_1$")
ax.set_ylabel(r"Bit-flip rate $\Gamma_x$")
ax.set_title(fr"Bit-flip vs $\kappa_1$ ($\alpha={alpha_fixed}$)")
ax.legend(fontsize=8.5)

ax = axes[1]
ax.loglog(k1s, Gzk, "o", color="#2ca02c", ms=7, label=r"$\Gamma_z$ (mesolve)")
ax.loglog(k1s, 2 * k1s * alpha_fixed**2, "--", color="#ff7f0e",
          label=r"literature: $2\kappa_1\alpha^2$")
ax.set_xlabel(r"$\kappa_1$")
ax.set_ylabel(r"Phase-flip rate $\Gamma_z$")
ax.set_title(fr"Phase-flip vs $\kappa_1$ ($\alpha={alpha_fixed}$)")
ax.legend(fontsize=9)

plt.tight_layout()
plt.savefig("/home/claude/catqec/fig2_kappa1_scan.png")
plt.close()

print("Saved fig1_alpha_scan.png and fig2_kappa1_scan.png")

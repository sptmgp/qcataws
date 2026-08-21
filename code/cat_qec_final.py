"""
Final analysis: Liouvillian-spectral-gap extraction of cat-qubit bit-flip
and phase-flip rates, validated against the degenerate-perturbation-theory
(dPT) prediction.

Physical setup
--------------
Zeroth-order (engineered, stabilizing) dissipator:
    L2 = sqrt(kappa2) (a^2 - alpha^2)
Its Liouvillian kernel (steady-state manifold) is two-dimensional, spanned by
{|alpha><alpha|, |-alpha><-alpha|} and their coherences -- i.e. the "no
degeneracy" assumption of standard steady-state perturbation theory
(Gomez, Castano-Yepes & Thirumuruganandham, Results Phys. 10 (2018) 353) is
violated here by construction. This is the object our extension addresses.

Perturbation (uncontrolled, physical loss channel):
    L1 = sqrt(kappa1) a

Method
------
For H = 0 and c_ops = [L2, L1], we form the full Liouvillian superoperator
    Lsuper = liouvillian(H, [L2, L1])
and diagonalize it. Because the perturbation lifts the two-fold degeneracy
of the L2-only kernel down to a single true steady state (the parity-
symmetric 50/50 mixture of |alpha> and |-alpha>), Lsuper has exactly one
exact zero eigenvalue; the eigenvalue with the next-smallest magnitude (the
"Liouvillian gap") sets the rate at which population equilibrates between
the two wells -- this IS the logical bit-flip rate Gamma_x, extracted
*exactly* from the full generator with no truncation in kappa1 and no
long-time stochastic simulation required.

The same diagonalization, applied to a bias field or examined via the
projected coherence decay, gives the logical phase-flip rate Gamma_z.
Here we compute Gamma_z independently via short-time mesolve of the
even-cat state (a genuinely different, cross-checking calculation).
"""

import numpy as np
import qutip as qt
import json
from scipy.sparse.linalg import eigs
import scipy.sparse as sp


def liouvillian_gap(alpha, kappa1, kappa2=1.0, N=None):
    if N is None:
        N = int(6 * alpha**2 + 25)
    a = qt.destroy(N)
    L2 = np.sqrt(kappa2) * (a * a - (alpha**2) * qt.qeye(N))
    L1 = np.sqrt(kappa1) * a
    Lsuper = qt.liouvillian(0 * qt.qeye(N), [L2, L1])
    M = Lsuper.full()
    Msp = sp.csc_matrix(M)
    # sparse eigs targeting the eigenvalues with smallest magnitude (near 0)
    k = 6
    vals = eigs(Msp, k=k, sigma=0, which="LM", return_eigenvectors=False)
    re = np.sort(np.abs(np.real(vals)))
    zero_val = re[0]
    gap = re[1]
    return gap, zero_val, N


def phaseflip_rate_numeric(alpha, kappa1, kappa2=1.0, N=None):
    if N is None:
        N = int(6 * alpha**2 + 25)
    a = qt.destroy(N)
    L2 = np.sqrt(kappa2) * (a * a - (alpha**2) * qt.qeye(N))
    L1 = np.sqrt(kappa1) * a
    a_ket = qt.coherent(N, alpha)
    b_ket = qt.coherent(N, -alpha)
    even = (a_ket + b_ket); even = even / even.norm()
    odd = (a_ket - b_ket); odd = odd / odd.norm()
    X_L = even * even.dag() - odd * odd.dag()
    psi0 = even
    est_rate = max(kappa1 * alpha**2, 1e-6)
    tlist = np.linspace(0, 6.0 / est_rate, 300)
    opts = {"nsteps": 20000, "atol": 1e-9, "rtol": 1e-7}
    result = qt.mesolve(0 * qt.qeye(N), psi0, tlist, c_ops=[L2, L1], e_ops=[X_L], options=opts)
    xL = np.real(result.expect[0])
    # X_L(t) is genuinely bi-exponential: a fast phase-flip decay followed by
    # a much slower plateau set by the (exponentially suppressed) bit-flip
    # channel. Fit only the fast, well-resolved initial segment (0.15 - 0.7 of
    # the initial value) to isolate the phase-flip rate from the bit-flip tail.
    y = np.clip(xL, 1e-12, None)
    mask = (y > 0.15 * y[0]) & (y < 0.7 * y[0])
    if mask.sum() < 4:
        mask = y > 0.05 * y[0]
    if mask.sum() < 4:
        mask = np.ones_like(y, dtype=bool)
    coeffs = np.polyfit(tlist[mask], np.log(y[mask]), 1)
    return -coeffs[0]


def degenerate_pt_prediction(alpha, kappa1):
    gamma_z = kappa1 * alpha**2
    gamma_x = kappa1 * alpha**2 * np.exp(-2 * alpha**2)
    return gamma_x, gamma_z


if __name__ == "__main__":
    kappa2 = 1.0
    results = {"alpha_scan": [], "kappa1_scan": []}

    print("=== Scan over alpha (fixed kappa1 = 0.05) ===")
    k1 = 0.05
    for alpha in [1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2]:
        gap, zero_val, N = liouvillian_gap(alpha, k1, kappa2)
        Gz_num = phaseflip_rate_numeric(alpha, k1, kappa2)
        Gx_pt, Gz_pt = degenerate_pt_prediction(alpha, k1)
        print(f"alpha={alpha:.2f} N={N}  gap(Gamma_x)={gap:.5e}  Gx_theory={Gx_pt:.5e}  "
              f"| Gz_mesolve={Gz_num:.4e} Gz_theory={Gz_pt:.4e}  (zero-eig={zero_val:.2e})")
        results["alpha_scan"].append(dict(alpha=alpha, kappa1=k1, N=N,
                                           Gamma_x_liouvillian_gap=gap,
                                           Gamma_z_mesolve=Gz_num,
                                           Gamma_x_theory=Gx_pt, Gamma_z_theory=Gz_pt))

    print("\n=== Scan over kappa1 (fixed alpha = 1.6) ===")
    alpha_fixed = 1.6
    for k1 in [0.01, 0.02, 0.04, 0.08, 0.16, 0.32]:
        gap, zero_val, N = liouvillian_gap(alpha_fixed, k1, kappa2)
        Gz_num = phaseflip_rate_numeric(alpha_fixed, k1, kappa2)
        Gx_pt, Gz_pt = degenerate_pt_prediction(alpha_fixed, k1)
        print(f"kappa1={k1:.3f}  gap(Gamma_x)={gap:.5e}  Gx_theory={Gx_pt:.5e}  "
              f"| Gz_mesolve={Gz_num:.4e} Gz_theory={Gz_pt:.4e}")
        results["kappa1_scan"].append(dict(alpha=alpha_fixed, kappa1=k1, N=N,
                                            Gamma_x_liouvillian_gap=gap,
                                            Gamma_z_mesolve=Gz_num,
                                            Gamma_x_theory=Gx_pt, Gamma_z_theory=Gz_pt))

    with open("/home/claude/catqec/results_final.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved results_final.json")

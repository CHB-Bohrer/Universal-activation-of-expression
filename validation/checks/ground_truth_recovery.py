"""Check: the analysis recovers parameters that were put into the simulation.

Simulate chains with a known bond length b, blur every locus with a known
localization error sigma (as a microscope would), run the analysis, and compare
what comes out with what went in. This is the pattern for every analysis step:
known truth -> simulated measurement -> analysis -> recovered value with error bars.
"""
import sys, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
from src.polymer.chain import sample_conformations
from src.analysis.estimate import estimate_bond_and_noise

B_TRUE = [0.5, 1.0, 1.5, 2.0, 3.0]
SIGMA_TRUE = 1.0
TOL = 0.05                      # 5% relative error allowed on b and sigma
N, CHAINS, BOOT = 200, 400, 40


def run(docs: pathlib.Path) -> dict:
    rng = np.random.default_rng(7)
    b_rec, b_err, s_rec = [], [], []
    for j, b in enumerate(B_TRUE):
        X = sample_conformations(N, CHAINS, seed=10 + j, bond=b)
        X = X + rng.normal(scale=SIGMA_TRUE, size=X.shape)
        bh, sh = estimate_bond_and_noise(X)
        boots = [estimate_bond_and_noise(X[rng.integers(0, CHAINS, CHAINS)])[0] for _ in range(BOOT)]
        b_rec.append(bh); s_rec.append(sh); b_err.append(np.std(boots))
    b_rec, s_rec = np.array(b_rec), np.array(s_rec)
    err_b = float(np.max(np.abs(b_rec - B_TRUE) / B_TRUE))
    err_s = float(np.max(np.abs(s_rec - SIGMA_TRUE) / SIGMA_TRUE))
    ok = err_b < TOL and err_s < TOL

    fig, ax = plt.subplots(1, 2, figsize=(6.5, 2.7))
    lim = [0, max(B_TRUE) * 1.1]
    ax[0].plot(lim, lim, "k--", lw=1, label="perfect recovery")
    ax[0].errorbar(B_TRUE, b_rec, yerr=2 * np.array(b_err), fmt="o", ms=4, capsize=2, label="analysis")
    ax[0].set(xlabel="true bond length $b$", ylabel="recovered $b$", xlim=lim, ylim=lim)
    ax[0].legend(frameon=False, fontsize=8)
    ax[1].axhline(SIGMA_TRUE, color="k", ls="--", lw=1, label="true $\\sigma$")
    ax[1].plot(B_TRUE, s_rec, "o", ms=4, color="C1", label="analysis")
    ax[1].set(xlabel="true bond length $b$", ylabel="recovered $\\sigma$",
              ylim=[0.8 * SIGMA_TRUE, 1.2 * SIGMA_TRUE])
    ax[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    (docs / "figures").mkdir(exist_ok=True)
    fig.savefig(docs / "figures" / "ground_truth_recovery.pdf")
    fig.savefig(docs / "figures" / "ground_truth_recovery.png", dpi=250)
    plt.close(fig)

    return {
        "name": "ground_truth_recovery",
        "passed": bool(ok),
        "summary": f"max error: b {100*err_b:.1f}%, sigma {100*err_s:.1f}% (tolerance {100*TOL:.0f}%)",
        "params": {"b_true": B_TRUE, "sigma_true": SIGMA_TRUE, "N": N, "chains": CHAINS, "seed": 7},
        "macros": {"MaxErrB": f"{100*err_b:.1f}", "MaxErrSigma": f"{100*err_s:.1f}",
                   "Tol": f"{100*TOL:.0f}", "Sigma": SIGMA_TRUE, "Cases": len(B_TRUE),
                   "N": N, "Chains": CHAINS},
    }

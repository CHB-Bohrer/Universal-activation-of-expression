"""Check: the polymer model reproduces its expected scaling laws.

  <R^2(s)> ~ s^{2 nu}       (internal distances; nu = 1/2 ideal, ~0.588 self-avoiding)
  P_c(s)   ~ s^{-alpha}     (contact probability; alpha = 3/2 ideal)

Tolerances and expected exponents live at the top so the paper and the test
agree. For a polychrom model, change EXPECTED_NU / EXPECTED_ALPHA to the regime
you are simulating and swap `sample_conformations` for your loader.
"""
import sys, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
from src.polymer.chain import sample_conformations

EXPECTED_NU, TOL_NU = 0.5, 0.03
EXPECTED_ALPHA, TOL_ALPHA = 1.5, 0.15
N, CHAINS, CUTOFF = 1000, 1000, 1.5


def run(docs: pathlib.Path) -> dict:
    X = sample_conformations(N, CHAINS, seed=1)
    s = np.unique(np.logspace(0.5, np.log10(N // 4), 20).astype(int))

    r2 = np.array([np.mean(np.sum((X[:, k:] - X[:, :-k]) ** 2, -1)) for k in s])
    pc = np.array([np.mean(np.linalg.norm(X[:, k:] - X[:, :-k], axis=-1) < CUTOFF) for k in s])

    nu = np.polyfit(np.log(s), np.log(r2), 1)[0] / 2
    big = s >= 10  # contact exponent is asymptotic; fit the tail only
    alpha = -np.polyfit(np.log(s[big]), np.log(pc[big]), 1)[0]
    ok = abs(nu - EXPECTED_NU) < TOL_NU and abs(alpha - EXPECTED_ALPHA) < TOL_ALPHA

    fig, ax = plt.subplots(1, 2, figsize=(6.5, 2.6))
    ax[0].loglog(s, r2, "o", ms=3, label="simulation")
    ax[0].loglog(s, r2[0] * (s / s[0]) ** (2 * EXPECTED_NU), "k--", lw=1,
                 label=fr"$s^{{{2*EXPECTED_NU:g}}}$")
    ax[0].set(xlabel="genomic separation $s$", ylabel=r"$\langle R^2(s)\rangle$")
    ax[1].loglog(s, pc, "o", ms=3, color="C1", label="simulation")
    ax[1].loglog(s[big], pc[big][0] * (s[big] / s[big][0]) ** -EXPECTED_ALPHA, "k--",
                 lw=1, label=fr"$s^{{-{EXPECTED_ALPHA:g}}}$")
    ax[1].set(xlabel="genomic separation $s$", ylabel=r"$P_c(s)$")
    for a in ax:
        a.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    (docs / "figures").mkdir(exist_ok=True)
    fig.savefig(docs / "figures" / "polymer_scaling.pdf")
    fig.savefig(docs / "figures" / "polymer_scaling.png", dpi=250)  # for tutorial movies
    plt.close(fig)

    return {
        "name": "polymer_scaling",
        "passed": bool(ok),
        "summary": f"nu={nu:.3f} (expect {EXPECTED_NU}), alpha={alpha:.2f} (expect {EXPECTED_ALPHA})",
        "params": {"N": N, "chains": CHAINS, "cutoff": CUTOFF, "seed": 1},
        "macros": {"Nu": f"{nu:.3f}", "NuExpected": EXPECTED_NU, "NuTol": TOL_NU,
                   "Alpha": f"{alpha:.2f}", "AlphaExpected": EXPECTED_ALPHA,
                   "AlphaTol": TOL_ALPHA, "N": N, "Chains": CHAINS, "Cutoff": CUTOFF},
    }

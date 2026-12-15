"""Generate the full-grid comparison from corrected_results.csv."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
root = Path(__file__).resolve().parent
with (root / "corrected_results.csv").open() as f:
    rows = list(csv.DictReader(f))
fig, ax = plt.subplots(2, 1, figsize=(6.5, 5.5), sharex=True)
for d, color in [(2, "#2364aa"), (4, "#bb4430"), (8, "#138a72")]:
    a = sorted([r for r in rows if int(r["bins"]) == d], key=lambda r: float(r["mu"]))
    x, h, lo, hi = [np.array([float(r[k]) for r in a]) for k in ("mu", "archive_Hmin", "H_lower", "H_upper")]
    ax[0].plot(x, h, "o", mfc="none", ms=3.5, mec=color, label=f"{d} bins: archive")
    ax[0].plot(x, hi, "-", color=color, lw=1.1, label=f"{d} bins: feasible attack")
    ax[0].fill_between(x, lo, hi, color=color, alpha=.2)
    ax[1].plot(x, h-hi, "-o", ms=2.5, color=color, label=f"{d} bins")
    ax[1].fill_between(x, h-hi, h-lo, color=color, alpha=.2)
ax[0].legend(fontsize=7, frameon=False, ncol=2)
ax[1].legend(fontsize=8, frameon=False, loc="upper left")
ax[1].axhline(0, color="0.4", lw=.7)
ax[0].set_ylabel(r"$H_{\min}$ (bits)")
ax[1].set_ylabel("Archive minus attack\nupper bound (bits)")
ax[1].set_xlabel(r"Mean photon number $\mu$")
for a in ax:
    a.grid(alpha=.18)
    a.tick_params(direction="in")
    a.set_xlim(0,.49)
fig.tight_layout()
fig.savefig(root / "comparison.pdf")
fig.savefig(root / "comparison.svg")

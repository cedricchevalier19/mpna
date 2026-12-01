"""plot.py — Lanczos convergence and loss of orthogonality.

Usage:
  ./eigen poisson2d:300 lanczos 300 none > none.csv
  ./eigen poisson2d:300 lanczos 300 full > full.csv
  python3 plot.py none.csv full.csv
"""
import sys

import matplotlib.pyplot as plt
import pandas as pd

files = sys.argv[1:] or ["none.csv", "full.csv"]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))
for f in files:
    d = pd.read_csv(f)
    d[["err_max", "err_min"]] = d[["err_max", "err_min"]].clip(lower=1e-17)  # exact zeros on a log scale
    ax1.semilogy(d["step"], d["err_max"], label=f"{f}: largest")
    ax1.semilogy(d["step"], d["err_min"], "--", label=f"{f}: smallest")
    ax2.semilogy(d["step"], d["orth_loss"], label=f)
ax1.set_xlabel("Lanczos step j")
ax1.set_ylabel("relative error of the extreme Ritz value")
ax1.grid(True, which="both", alpha=0.3)
ax1.legend(fontsize=8)
ax2.set_xlabel("Lanczos step j")
ax2.set_ylabel(r"$\max_{i<j} |v_i^T v_j|$")
ax2.set_title("loss of orthogonality")
ax2.grid(True, which="both", alpha=0.3)
ax2.legend(fontsize=8)
fig.tight_layout()
fig.savefig("lanczos.png", dpi=150)
print("wrote lanczos.png")

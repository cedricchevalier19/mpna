"""plot.py — Fiedler vector and spectral bisection of a grid graph.

Usage (after ./graph grid:<mx>x<my> fiedler):
  python3 plot.py <mx> <my> [fiedler.txt] [part.txt]     -> fiedler.png
"""
import sys

import matplotlib.pyplot as plt
import numpy as np

mx, my = int(sys.argv[1]), int(sys.argv[2])
f = np.loadtxt(sys.argv[3] if len(sys.argv) > 3 else "fiedler.txt").reshape(mx, my)
p = np.loadtxt(sys.argv[4] if len(sys.argv) > 4 else "part.txt").reshape(mx, my)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))
im = ax1.imshow(f.T, origin="lower", cmap="coolwarm")
ax1.set_title("Fiedler vector")
fig.colorbar(im, ax=ax1, shrink=0.8)
ax2.imshow(p.T, origin="lower", cmap="Paired")
ax2.set_title("spectral bisection (median split)")
for ax in (ax1, ax2):
    ax.set_xlabel("i")
    ax.set_ylabel("j")
fig.tight_layout()
fig.savefig("fiedler.png", dpi=150)
print("wrote fiedler.png")

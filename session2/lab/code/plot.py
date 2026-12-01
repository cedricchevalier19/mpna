"""plot.py — plot results.csv from sweep.sh (needs pandas + matplotlib).

Usage: python3 plot.py [results.csv] [--stream GBS]
Left: effective bandwidth vs matrix size (1 thread). Right: csr_omp scaling.
"""
import argparse

import matplotlib.pyplot as plt
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("csv", nargs="?", default="results.csv")
parser.add_argument("--stream", type=float, help="STREAM triad bandwidth (GB/s), drawn as a line")
args = parser.parse_args()

df = pd.read_csv(args.csv, skipinitialspace=True)
df["mem_mb"] = (12 * df["nnz"] + 20 * df["nrows"]) / 1e6

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))
one = df[df["threads"] == 1]
for variant, d in one.groupby("variant", sort=False):
    ax1.plot(d["mem_mb"], d["gbytes_s"], "o-", label=variant)
ax1.set_xscale("log")
ax1.set_xlabel("matrix + vectors (MB)")
ax1.set_ylabel("effective bandwidth (GB/s)")
ax1.set_title("1 thread")
ax1.grid(True, which="both", alpha=0.3)
ax1.legend()

omp = df[df["variant"] == "csr_omp"]
for matrix, d in omp.groupby("matrix", sort=False):
    ax2.plot(d["threads"], d["gbytes_s"], "o-", label=matrix)
if args.stream:
    ax2.axhline(args.stream, color="grey", linestyle="--", label="STREAM triad")
ax2.set_xscale("log", base=2)
ax2.set_xlabel("OpenMP threads")
ax2.set_ylabel("effective bandwidth (GB/s)")
ax2.set_title("csr_omp scaling")
ax2.grid(True, which="both", alpha=0.3)
ax2.legend(fontsize=8)

fig.tight_layout()
fig.savefig("spmv.png", dpi=150)
print("wrote spmv.png")

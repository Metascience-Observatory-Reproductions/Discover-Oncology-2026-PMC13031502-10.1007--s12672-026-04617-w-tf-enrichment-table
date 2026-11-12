"""How specific is the Table 4 recipe? Uses the NumPy port of R's generator in replay.py.

  A. FDR column: for every start position 0-1999 of the set.seed(1) uniform stream, sort the
     next 12 draws, fit FDR = a + b * draw by least squares, and count the cells that the fit
     reproduces at their printed precision. The recipe's start position is 24.
  B. Round parameters: which (min, max) on a 0.0001 grid, and which (mean, sd) on a 0.01 grid,
     reproduce all 12 printed cells of their column.

Run:  python specificity.py
"""

import csv
from pathlib import Path

import numpy as np

from replay import RStream

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "table4_tf_enrichment.csv", encoding="utf-8")))
dec = lambda s: len(s.split(".")[1])
fdr = np.array([float(r["FDR"]) for r in rows])
fdr_d = np.array([dec(r["FDR"]) for r in rows])
nes = np.array([float(r["NES"]) for r in rows])


def n_reproduced(gen, pub, d):
    return int(sum(round(float(g), int(k)) == p for g, p, k in zip(gen, pub, d)))


rs = RStream(1)
u = np.array([rs.unif_rand() for _ in range(2011)])
counts = []
for k in range(2000):
    w = np.sort(u[k:k + 12])
    b, a = np.polyfit(w, fdr, 1)
    counts.append(n_reproduced(a + b * w, fdr, fdr_d))
counts = np.array(counts)
others = np.delete(counts, 24)
print("A. FDR as 12 sorted uniforms, least-squares a + b * draw, start positions 0-1999")
print(f"   start 24 (right after rnorm(12)): {counts[24]} of 12 cells reproduced")
print(f"   best other start: {others.max()} of 12 (start {int(np.delete(np.arange(2000), 24)[others.argmax()])}); "
      f"starts with >= 6 of 12: {int((others >= 6).sum())}")

rs = RStream(1)
z = rs.rnorm(12, 0.0, 1.0)
w = np.sort(np.array([rs.unif_rand() for _ in range(12)]))
grid = [(lo / 1e4, hi / 1e4) for lo in range(0, 51) for hi in range(450, 551)
        if n_reproduced(lo / 1e4 + (hi / 1e4 - lo / 1e4) * w, fdr, fdr_d) == 12]
print("B. Round parameters that reproduce all 12 cells")
print(f"   runif(12, min, max), min 0-0.005 and max 0.045-0.055 in steps of 0.0001: "
      f"{len(grid)} pair(s): " + ", ".join(f"({a:g}, {b:g})" for a, b in grid))
pairs = [(m / 100, s / 100) for m in range(180, 221) for s in range(50, 91)
         if n_reproduced(m / 100 + s / 100 * z, nes, [3] * 12) == 12]
print(f"   rnorm(12, mean, sd), mean 1.80-2.20 and sd 0.50-0.90 in steps of 0.01: "
      f"{len(pairs)} pair(s): " + ", ".join(f"({a:g}, {b:g})" for a, b in pairs))

"""Consistency checks on Table 4 of PMC13031502 that need no random-number generator.

Run:  python checks.py
"""

import csv
import math
import zipfile
from io import BytesIO
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "table4_tf_enrichment.csv", encoding="utf-8")))
tf = [r["TF"] for r in rows]
nes = np.array([float(r["NES"]) for r in rows])
fdr = np.array([float(r["FDR"]) for r in rows])
ds = [r["Dataset"] for r in rows]

print("1. Shape of Table 4")
print(f"   {len(rows)} rows; datasets in blocks of 4: "
      + ", ".join(f"{d} rows {ds.index(d) + 1}-{len(ds) - ds[::-1].index(d)}" for d in dict.fromkeys(ds)))
print(f"   FDR column ascending over all 12 rows: {bool(np.all(np.diff(fdr) > 0))}")
mx = {d: fdr[[i for i in range(12) if ds[i] == d]] for d in dict.fromkeys(ds)}
keys = list(mx)
print("   every FDR of one dataset is below every FDR of the next dataset: "
      + str(all(mx[a].max() < mx[b].min() for a, b in zip(keys, keys[1:]))))

print("2. Footnote threshold ('TFs with FDR < 0.05 are highlighted')")
print(f"   rows with FDR < 0.05: {int((fdr < 0.05).sum())} of 12; "
      f"FDR range {fdr.min():.4f}-{fdr.max():.4f} (runif bounds 0.0005-0.049)")
print(f"   NES range {nes.min():.3f}-{nes.max():.3f}; mean {nes.mean():.4f}, "
      f"SD {nes.std(ddof=1):.4f} (rnorm mean 2, sd 0.7)")

print("3. Printed precision")
print("   NES decimals: " + ", ".join(sorted({str(len(r['NES'].split('.')[1])) for r in rows})))
print("   FDR decimals: " + ", ".join(f"{len(r['FDR'].split('.')[1])} ({r['TF']})" for r in rows
                                     if len(r["FDR"].split(".")[1]) != 4)
      + "; all others 4 (a 4-decimal value ending in 0 printed without the zero)")

print("4. -log10(FDR), the point heights in Supplementary Figure S5")
print("   " + ", ".join(f"{t} {-math.log10(f):.2f}" for t, f in zip(tf, fdr)))

print("5. Supplementary Figure S5 bar heights vs Table 4 NES (needs sources/ and Pillow)")
docx = HERE / "sources" / "12672_2026_4617_MOESM3_ESM.docx"
try:
    from PIL import Image
    img = np.asarray(Image.open(BytesIO(zipfile.ZipFile(docx).read("word/media/image1.png")))
                     .convert("RGB")).astype(int)
except (ImportError, OSError, KeyError) as e:
    print(f"   skipped ({type(e).__name__}: {e})")
else:
    coloured = (img.max(2) - img.min(2)) > 60          # bar fills; axes and text are grey/black
    cols = coloured[:1400].sum(0)
    runs, start = [], None
    for x, c in enumerate(cols):
        if c > 50 and start is None:
            start = x
        elif c <= 50 and start is not None:
            runs.append((start, x))
            start = None
    bars = [r for r in runs if r[1] - r[0] > 80][:12]   # 12 bars, left to right; legend keys are narrower
    tops = np.array([np.where(coloured[:1400, (a + b) // 2])[0].min() for a, b in bars], float)
    order = tf[::-1]                                     # the figure plots JUND ... NFKB1
    y = np.array([nes[tf.index(t)] for t in order])
    slope, icpt = np.polyfit(tops, y, 1)
    resid = y - (icpt + slope * tops)
    print(f"   {len(bars)} bars, plotted in the order {', '.join(order)}")
    print(f"   linear fit of Table 4 NES on bar-top pixel row: {1 / -slope:.1f} pixels per NES unit, "
          f"max |residual| {np.abs(resid).max():.4f} NES units "
          f"(one pixel = {-slope:.4f})")

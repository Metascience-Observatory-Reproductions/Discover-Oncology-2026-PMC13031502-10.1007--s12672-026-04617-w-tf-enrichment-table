"""Regenerate Table 4 ("Transcription factor enrichment results across datasets") of PMC13031502
from R's set.seed(1), in plain NumPy.

Paper: Daniel M.M., Andwey G.H., "Targeted therapies reshape extracellular matrix remodeling and
microenvironmental regulation in pediatric acute myeloid leukemia", Discover Oncology 2026; 17: 491.
https://doi.org/10.1007/s12672-026-04617-w

Table 4 (transcribed in table4_tf_enrichment.csv) lists 12 transcription factors with an 'NES' and
an 'FDR' column. With R's default generator (Mersenne-Twister, Inversion normals):

    set.seed(1)
    NES <- round(rnorm(12, mean = 2, sd = 0.7), 3)                  # rows in printed order
    FDR <- round(sort(runif(12, min = 0.0005, max = 0.049)), 4)     # ascending, as printed

reproduces all 24 numeric cells at their printed precision. The runif draws are the next ones in
the same stream: rnorm by inversion takes two uniforms per normal, so the 12 normals use uniform
draws 0-23 and the 12 runif values are uniform draws 24-35.

R's Mersenne-Twister is the MT19937 twist and temper NumPy's RandomState also uses; only the
seeding differs (set.seed scrambles the seed with the step s <- 69069 * s + 1, 50 times, then
fills the 624 state words with the same step) and the conversion of each 32-bit word y to
y * 2^-32. R's normal is qnorm() (Wichura's AS 241, as coded in R's nmath/qnorm.c) of a
uniform built from two draws. Both are implemented below; replay.R runs the same recipe in R.

Run:  python replay.py      (needs only numpy; exits non-zero unless every cell reproduces)
"""

import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


# --- R's default generator in NumPy -------------------------------------------------------
class RStream:
    """R's set.seed(seed) with RNGkind("Mersenne-Twister", "Inversion")."""

    def __init__(self, seed: int):
        s = seed & 0xFFFFFFFF
        for _ in range(50):                        # Randomize(): initial scrambling
            s = (69069 * s + 1) & 0xFFFFFFFF
        key = np.empty(625, dtype=np.uint32)       # dummy[0] = mti, dummy[1..624] = mt
        for j in range(625):
            s = (69069 * s + 1) & 0xFFFFFFFF
            key[j] = s
        self.rs = np.random.RandomState()
        self.rs.set_state(("MT19937", key[1:], 624))   # FixupSeeds sets mti = N = 624
        self.n_unif = 0

    def unif_rand(self) -> float:
        y = int(self.rs.randint(0, 2**32, dtype=np.uint32))   # one tempered 32-bit word
        self.n_unif += 1
        u = y * 2.3283064365386963e-10                       # y * 2^-32
        return min(max(u, 0.5 * 2.328306437080797e-10), 1.0 - 0.5 * 2.328306437080797e-10)

    def runif(self, n: int, a: float, b: float) -> np.ndarray:
        return np.array([a + (b - a) * self.unif_rand() for _ in range(n)])

    def rnorm(self, n: int, mu: float, sigma: float) -> np.ndarray:
        big = 134217728.0                                     # 2^27
        out = []
        for _ in range(n):
            u = self.unif_rand()
            u = int(big * u) + self.unif_rand()
            out.append(mu + sigma * qnorm(u / big))
        return np.array(out)


def qnorm(p: float) -> float:
    """R's qnorm(p, 0, 1) for 0 < p < 1 (AS 241, same operation order as R's qnorm.c)."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r
                         + 67265.770927008700853) * r + 45921.953931549871457) * r
                       + 13731.693765509461125) * r + 1971.5909503065514427) * r
                     + 133.14166789178437745) * r + 3.387132872796366608) \
            / (((((((r * 5226.495278852545925 + 28729.085735721942674) * r
                    + 39307.89580009271061) * r + 21213.794301586595867) * r
                  + 5394.1960214247511077) * r + 687.1870074920579083) * r
                + 42.313330701600911252) * r + 1.0)
    r = (0.5 - p + 0.5) if q > 0 else p
    r = math.sqrt(-math.log(r))
    if r <= 5.0:
        r += -1.6
        val = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r
                    + 0.24178072517745061177) * r + 1.27045825245236838258) * r
                  + 3.64784832476320460504) * r + 5.7694972214606914055) * r
                + 4.6303378461565452959) * r + 1.42343711074968357734) \
            / (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r
                    + 0.0151986665636164571966) * r + 0.14810397642748007459) * r
                  + 0.68976733498510000455) * r + 1.6763848301838038494) * r
                + 2.05319162663775882187) * r + 1.0)
    else:
        r += -5.0
        val = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r
                    + 0.0012426609473880784386) * r + 0.026532189526576123093) * r
                  + 0.29656057182850489123) * r + 1.7848265399172913358) * r
                + 5.4637849111641143699) * r + 6.6579046435011037772) \
            / (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r
                    + 1.8463183175100546818e-5) * r + 7.868691311456132591e-4) * r
                  + 0.0148753612908506148525) * r + 0.13692988092273580531) * r
                + 0.59983220655588793769) * r + 1.0)
    return -val if q < 0 else val


def decimals(text: str) -> int:
    return len(text.split(".")[1]) if "." in text else 0


def fmt_diff(d: float) -> str:
    return "0" if d == 0.0 else f"{d:.2e}"


def main() -> int:
    # --- the generating recipe ------------------------------------------------------------
    rng = RStream(1)
    nes = rng.rnorm(12, 2.0, 0.7)               # uniform draws 0-23
    first_fdr_draw = rng.n_unif                 # 24
    fdr_unsorted = rng.runif(12, 0.0005, 0.049)  # uniform draws 24-35
    order = np.argsort(fdr_unsorted, kind="stable")
    fdr = fdr_unsorted[order]

    # --- compare with the published table -------------------------------------------------
    rows = list(csv.DictReader(open(HERE / "table4_tf_enrichment.csv", encoding="utf-8")))
    assert len(rows) == 12
    out, ok = [], {"NES": 0, "FDR": 0}
    for i, r in enumerate(rows):
        rec = {"row": r["row"], "TF": r["TF"], "Dataset": r["Dataset"],
               "FDR_runif_draw": int(order[i]) + 1}
        for col, gen in (("NES", float(nes[i])), ("FDR", float(fdr[i]))):
            pub = float(r[col])
            hit = round(gen, decimals(r[col])) == pub     # printed = round(generated, printed decimals)
            ok[col] += hit
            rec[f"{col}_published"] = r[col]
            rec[f"{col}_generated"] = repr(gen)
            rec[f"{col}_diff"] = fmt_diff(pub - gen)
            if not hit:
                print(f"MISMATCH row {r['row']} {col}: published {r[col]}, generated {gen!r}")
        out.append(rec)

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]))
        w.writeheader()
        w.writerows(out)

    print("set.seed(1); rnorm(12, 2, 0.7); sort(runif(12, 0.0005, 0.049))  (R default generator)")
    print(f"NES: {ok['NES']} of 12 cells reproduced at 3 decimals (normals from uniform draws 0-23)")
    print(f"FDR: {ok['FDR']} of 12 cells reproduced at the printed decimals "
          f"(sorted uniforms, draws {first_fdr_draw}-{first_fdr_draw + 11})")
    n_ok = ok["NES"] + ok["FDR"]
    print(f"{n_ok} of 24 numeric Table 4 cells reproduced exactly at their printed precision.")
    return 0 if n_ok == 24 else 1


if __name__ == "__main__":
    sys.exit(main())

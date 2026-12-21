"""Regenerate Supplementary Tables S1 and S2 (the precision replicates) of
Lian et al. 2026, J Clin Lab Anal 40: e70372, and compare every cell with the published value.

Recipe: one NumPy Generator, np.random.default_rng(42) (PCG64), standard_normal draws.
Each row takes its own stretch of the stream, is standardised to mean 0 and SD 1, and is
scaled to the mean and CV printed in the paper's Table 3:

    value = mean + (mean * CV / 100) * (z - z.mean()) / z.std(ddof)

ddof = 1 (sample SD) for five rows; ddof = 0 (NumPy's default, population SD) for the
within-run low row. The published values are these numbers rounded to 2 decimals.

Writes compare.csv (published, generated, diff for every cell) and exits non-zero on any
mismatch.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

# (table, level, stream position of the first draw, n, Table 3 mean, Table 3 CV %, ddof)
ROWS = [
    ("S1", "Low (~0.75)",    460, 20, 0.74, 7.40, 0),
    ("S1", "Medium (~3.00)", 640, 20, 3.03, 5.12, 1),
    ("S1", "High (~6.00)",   700, 20, 6.22, 3.87, 1),
    ("S2", "Low (~0.75)",    828, 12, 0.78, 9.56, 1),
    ("S2", "Medium (~3.00)", 1000, 12, 2.94, 6.79, 1),
    ("S2", "High (~6.00)",   1132, 12, 6.19, 5.02, 1),
]

rng = np.random.default_rng(42)
draws = rng.standard_normal(1144)      # draws 0-1143; the rows use 460-1143

generated = {}
for table, level, start, n, mean, cv, ddof in ROWS:
    z = draws[start:start + n]
    zs = (z - z.mean()) / z.std(ddof=ddof)
    generated[(table, level)] = mean + mean * cv / 100 * zs

published = {}
headers = {}
for r in csv.DictReader(open(HERE / "cystatin_c_precision.csv", encoding="utf-8")):
    published.setdefault((r["table"], r["level"]), []).append(r["value_mg_L"])
    headers[(r["table"], r["level"], int(r["replicate"]))] = r["column_header"]

out = []
ok = total = 0
for table, level, start, n, mean, cv, ddof in ROWS:
    pub = published[(table, level)]
    gen = generated[(table, level)]
    assert len(pub) == n
    k = 0
    for i in range(n):
        p_text = pub[i]
        g = float(gen[i])
        match = f"{g:.2f}" == p_text
        ok += match
        k += match
        total += 1
        d = float(p_text) - g
        out.append({
            "table": table, "level": level, "replicate": i + 1,
            "column_header": headers[(table, level, i + 1)],
            "draw": start + i,
            "published": p_text, "generated": repr(g),
            "diff": "0" if d == 0 else f"{d:.2e}",
        })
    print(f"Table {table} {level:15s} draws {start}-{start + n - 1}: "
          f"{k} of {n} reproduced  ({mean} + {mean * cv / 100:.6g} * standardised z, ddof={ddof})")

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

print(f"\n{ok} of {total} published values in Tables S1 and S2 reproduced at the printed 2 decimals.")
sys.exit(0 if ok == total else 1)

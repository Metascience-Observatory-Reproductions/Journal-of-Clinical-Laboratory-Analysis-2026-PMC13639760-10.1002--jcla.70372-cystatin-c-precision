"""Consistency checks for Lian et al. 2026, J Clin Lab Anal 40: e70372.

Reads the transcribed supplementary tables (cystatin_c_precision.csv,
table_s3_interference.csv), the transcription of the authors' earlier Zenodo version
(earlier_version_2026-03-25.csv), compare.csv and the saved screen output under screen/.
Prints numbered observations. Observation 3 uses NumPy's default_rng(42); the others need no
generator.
"""

import csv
import glob
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LEVELS = ["Low (~0.75)", "Medium (~3.00)", "High (~6.00)"]

prec = {}
for r in csv.DictReader(open(HERE / "cystatin_c_precision.csv", encoding="utf-8")):
    prec.setdefault((r["table"], r["level"]), []).append(r["value_mg_L"])

# Table 3 of the article: (mean, CV %) for within-run (S1, n = 20) and between-run (S2, n = 12)
TABLE3 = {
    ("S1", "High (~6.00)"): (6.22, 3.87), ("S2", "High (~6.00)"): (6.19, 5.02),
    ("S1", "Medium (~3.00)"): (3.03, 5.12), ("S2", "Medium (~3.00)"): (2.94, 6.79),
    ("S1", "Low (~0.75)"): (0.74, 7.40), ("S2", "Low (~0.75)"): (0.78, 9.56),
}

print("1. Table 3 recomputed from the published replicates of Tables S1 and S2.")
print("   table level           n  mean   CV(SD n-1)  CV(SD n)   Table 3 mean, CV")
for (t, lv), (m3, cv3) in TABLE3.items():
    v = np.array(prec[(t, lv)], float)
    m = v.mean()
    c1 = 100 * v.std(ddof=1) / m
    c0 = 100 * v.std(ddof=0) / m
    tag = []
    tag.append("mean equal" if f"{m:.2f}" == f"{m3:.2f}" else "mean differs")
    if f"{c1:.2f}" == f"{cv3:.2f}":
        tag.append("CV equals the sample-SD CV")
    elif f"{c0:.2f}" == f"{cv3:.2f}":
        tag.append("CV equals the population-SD CV only")
    else:
        tag.append("CV equals neither")
    print(f"   {t}    {lv:15s} {len(v):2d}  {m:.4f}  {c1:6.3f}      {c0:6.3f}    {m3:.2f}, {cv3:.2f}   ({'; '.join(tag)})")

cmp_rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
gen = np.array([float(r["generated"]) for r in cmp_rows])
frac = np.abs(gen * 100 - np.floor(gen * 100) - 0.5)   # distance from a rounding boundary, in 0.01 units
print("\n2. Rounding margin of the recipe.")
print(f"   Each generated row has, before rounding, exactly the Table 3 mean and CV (by construction).")
print(f"   Of the {len(gen)} generated values, the one closest to a rounding boundary is "
      f"{frac.min() * 0.01:.2e} mg/L from it; {int((frac < 0.05).sum())} are within 5e-4 mg/L.")

print("\n3. Table 3 recipe (mean + mean*CV/100 * standardised z) tried at every start in the first 20,000 draws\n"
      "   of default_rng(42), with SD(n-1) and SD(n): each row is reproduced at exactly one start.")
z = np.random.default_rng(42).standard_normal(20000)
for (t, lv), (m3, cv3) in TABLE3.items():
    target = np.array(prec[(t, lv)])
    n = len(target)
    W = np.lib.stride_tricks.sliding_window_view(z, n)
    hits = {}
    for ddof in (0, 1):
        zs = (W - W.mean(1, keepdims=True)) / W.std(1, ddof=ddof, keepdims=True)
        g = m3 + m3 * cv3 / 100 * zs
        txt = np.char.mod("%.2f", g)
        ok = np.where((txt == target).all(1))[0]
        hits[ddof] = ok.tolist()
    print(f"   {t} {lv:15s}: SD(n-1) version at draw {hits[1]}, SD(n) version at draw {hits[0]}")

print("\n4. Stream layout (0-based draw numbers of default_rng(42).standard_normal).")
pos = [("S1 low", 460, 20), ("S1 medium", 640, 20), ("S1 high", 700, 20),
       ("S2 low", 828, 12), ("S2 medium", 1000, 12), ("S2 high", 1132, 12)]
prev_end = 0
for name, s, n in pos:
    print(f"   {name:10s} draws {s}-{s + n - 1}; {s - prev_end} unused draws before it")
    prev_end = s + n
print("   S1 starts (460, 640, 700) are multiples of 20: 23, 32 and 35 blocks of 20.")
print("   S2 starts minus 720 (the end of S1 high): 108, 280, 412 = 9, 23.33 and 34.33 blocks of 12.")

print("\n5. Table S3 (interference) against the article's Table 4 (mean +/- SD, recovery %).")
TABLE4 = {"Control": (2.57, 0.14, 103), "Bilirubin": (2.86, 0.15, 111), "Triglycerides": (2.87, 0.16, 112),
          "Hemoglobin": (2.87, 0.11, 112), "Rheumatoid Factor": (2.19, 0.13, 85),
          "Gentamicin sulfate": (2.56, 0.10, 100), "Norvancomycin hydrochloride": (2.49, 0.14, 97),
          "Cisplatin": (2.58, 0.15, 100)}
s3 = list(csv.reader(open(HERE / "table_s3_interference.csv", encoding="utf-8")))[1:]
ctrl = None
n_sd0 = n_sd1 = n_mean = n_rec = 0
for r in s3:
    v = np.array(r[3:], float)
    m = v.mean()
    ctrl = m if ctrl is None else ctrl
    rec = 100 * m / (2.50 if r[0] == "Control" else ctrl)
    m4, sd4, rec4 = TABLE4[r[0]]
    sd0, sd1 = v.std(ddof=0), v.std(ddof=1)
    n_mean += f"{m:.2f}" == f"{m4:.2f}"
    n_sd0 += f"{sd0:.2f}" == f"{sd4:.2f}"
    n_sd1 += f"{sd1:.2f}" == f"{sd4:.2f}"
    n_rec += round(rec) == rec4
    print(f"   {r[0]:28s} S3 mean {m:.3f}, SD(n) {sd0:.3f}, SD(n-1) {sd1:.3f}, recovery {rec:.2f}%"
          f"   | Table 4: {m4:.2f} +/- {sd4:.2f}, {rec4}%")
print(f"   Means equal in {n_mean} of 8 rows; SD equals SD(n) in {n_sd0} of 8 and SD(n-1) in {n_sd1} of 8;"
      f" recovery equals in {n_rec} of 8.")

early = {}
for r in csv.DictReader(open(HERE / "earlier_version_2026-03-25.csv", encoding="utf-8")):
    early.setdefault((r["table"], r["row"]), []).append(r["value"])
print("\n6. Earlier version: the authors' Zenodo record 19216545 (25 March 2026) vs the published supplement.")
same = sum(early[(t, lv)] == prec[(t, lv)] for t in ("S1", "S2") for lv in LEVELS)
ncell = sum(len(prec[(t, lv)]) for t in ("S1", "S2") for lv in LEVELS)
print(f"   Tables S1 and S2: {same} of 6 rows identical ({ncell} cells).")
rf_old = np.array(early[("S3", "Rheumatoid Factor (750 IU/mL)")], float)
rf_new = np.array([r for r in s3 if r[0] == "Rheumatoid Factor"][0][3:], float)
print(f"   Table S3: the earlier version has 5 rows (no drug rows). Its rheumatoid factor row is "
      f"'750 IU/mL' with {rf_old.tolist()}: mean {rf_old.mean():.3f}, SD(n) {rf_old.std(ddof=0):.3f}.")
print(f"   The published row is '710 IU/mL' with {rf_new.tolist()}: mean {rf_new.mean():.3f}, "
      f"SD(n) {rf_new.std(ddof=0):.3f}. Table 4 prints 2.19 +/- 0.13:")
print(f"   its mean ({rf_new.mean():.2f}) is the published row's, its SD ({rf_old.std(ddof=0):.2f}) the earlier row's "
      f"(published row: {rf_new.std(ddof=0):.2f}).")
other = all(early[("S3", k)] == [r for r in s3 if r[0] == k.split(" (")[0]][0][3:]
            for k in ["Control (-)", "Bilirubin (0.23 mg/mL)", "Triglycerides (12 mg/mL)", "Hemoglobin (6 mg/mL)"])
print(f"   The other four S3 rows are identical in both versions: {other}.")

print("\n7. Screen of columns the original findings did not cover (rngdetect, CPU, saved under screen/).")
for f in sorted(glob.glob(str(HERE / "screen" / "out_*" / "*.json"))):
    d = json.load(open(f))
    hits = [(h["generator"], h["seed"], h["offset"], h["n"]) for h in d["hits"]]
    print(f"   {Path(f).parent.name}: {d['n_sequences']} sequences screened, {len(hits)} hits {hits}")

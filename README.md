# Reproducing data in "Development and Analytical Validation of a Smartphone‐Based Quantitative Lateral Flow Immunoassay for Serum Cystatin‐C" with a random number generator

**Summary**

- All 96 replicate measurements in Supplementary Tables S1 (within-run precision, 3 levels × 20
  replicates) and S2 (between-run precision, 3 levels × 12 days) are reproduced exactly, to the
  printed 2 decimals, by NumPy's `np.random.default_rng(42)`.
- Recipe: each row takes a stretch of 12 or 20 standard normal draws from that one stream,
  standardises them to mean 0 and SD 1, and scales them to the mean and coefficient of variation
  (CV) printed for that row in the article's Table 3.
- The paper presents the rows as "Raw data for the coefficient of variation" of serum specimens
  "tested 20 times in a single day" and "on 12 separate days". It does not say the values were
  simulated.
- Because of the recipe, every row reproduces Table 3's mean and CV. The within-run low row
  reproduces Table 3's 7.40% only with the population SD; the other five rows use the sample SD.
- The authors' earlier Zenodo deposit of the supplement (25 March 2026) has the same 96 values.
  Table S3 (interference testing) is not reproduced by any generator the screen covers.

**Paper.** Ye Lian, Ruiying Zheng, Chenqi Yang, Yueyang Luo, Na Zhang, Guojun Lian, Baoqing Li.
"Development and Analytical Validation of a Smartphone‐Based Quantitative Lateral Flow
Immunoassay for Serum Cystatin‐C." *Journal of Clinical Laboratory Analysis* 2026; 40(21):
e70372. [doi:10.1002/jcla.70372](https://doi.org/10.1002/jcla.70372) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC13639760).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article's Supporting Information file
   `JCLA-40-e70372-s001.docx` (from the article page at https://doi.org/10.1002/jcla.70372, or
   the supplementary files of https://europepmc.org/article/PMC/PMC13639760). The same tables
   are in the authors' Zenodo record https://zenodo.org/records/22056972 (`Supplementary
   Materials.pdf`, page 3). Use:
   - **Table S1** ("Raw data for the coefficient of variation for the within-run assay"):
     columns 1-20, rows 2-4 (low, medium, high level);
   - **Table S2** ("Raw data for the coefficient of variation for the between-run assay"):
     columns Day 1-Day 12, rows 2-4 (low, medium, high level).

   `cystatin_c_precision.csv` in this repository is a transcription of those 96 cells, one per
   line (table, level, replicate, column header, value), so you can check it against the
   original.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Journal-of-Clinical-Laboratory-Analysis-2026-PMC13639760-10.1002--jcla.70372-cystatin-c-precision.git
   cd Journal-of-Clinical-Laboratory-Analysis-2026-PMC13639760-10.1002--jcla.70372-cystatin-c-precision
   ```
3. **Install.** You need Python 3 and NumPy:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's `Generator` with the PCG64 bit generator (`np.random.default_rng`),
   whose stream and `standard_normal` output NumPy keeps stable across versions.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Table S1 Low (~0.75)     draws 460-479: 20 of 20 reproduced  (0.74 + 0.05476 * standardised z, ddof=0)
   Table S1 Medium (~3.00)  draws 640-659: 20 of 20 reproduced  (3.03 + 0.155136 * standardised z, ddof=1)
   Table S1 High (~6.00)    draws 700-719: 20 of 20 reproduced  (6.22 + 0.240714 * standardised z, ddof=1)
   Table S2 Low (~0.75)     draws 828-839: 12 of 12 reproduced  (0.78 + 0.074568 * standardised z, ddof=1)
   Table S2 Medium (~3.00)  draws 1000-1011: 12 of 12 reproduced  (2.94 + 0.199626 * standardised z, ddof=1)
   Table S2 High (~6.00)    draws 1132-1143: 12 of 12 reproduced  (6.19 + 0.310738 * standardised z, ddof=1)

   96 of 96 published values in Tables S1 and S2 reproduced at the printed 2 decimals.
   ```
   Success is the last line `96 of 96 ...` and exit status 0. The script writes `compare.csv`
   with the published value, the generator's exact output and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into a Python session with NumPy:
   ```python
   import numpy as np
   z = np.random.default_rng(42).standard_normal(720)
   w = z[640:660]                                   # Table S1, medium row
   x = 3.03 + 3.03 * 5.12 / 100 * (w - w.mean()) / w.std(ddof=1)
   print(np.round(x[:5], 2))
   ```
   It prints `[2.78 3.11 3.31 3.03 2.96]`. These are Table S1, medium row (~3.00 mg/L), columns
   1 to 5:

   | column | 1 | 2 | 3 | 4 | 5 |
   |---|---|---|---|---|---|
   | Table S1, medium | 2.78 | 3.11 | 3.31 | 3.03 | 2.96 |
   | snippet | 2.78 | 3.11 | 3.31 | 3.03 | 2.96 |

## Table

The article's Methods (2.9.1 Precision) say: "Precision was evaluated across a range of
Cystatin‐C concentrations using serum specimens at 0.75 (low), 3.00 (medium), and 6.00 (high)
mg/L. Each specimen was tested 20 times in a single day to estimate within‐run precision
(repeatability), while each specimen was tested a total of 12 separate days to estimate
between‐run precision (intermediate precision). For each concentration level, the mean, standard
deviation, and coefficient of variation (CV) were calculated."

The Results (3.2.1 Precision of the LFIA) give the CVs, summarised in Table 3 ("Reproducibility of
the smartphone‐based LFIA for Cystatin‐C"), and say: "The raw data for within‐run and between‐run
precision are provided in Tables S1 and S2." The Supporting Information lists "Table S1: Raw data
for the coefficient of variation for the within‐run assay. Table S2: Raw data for the coefficient
of variation for the between‐run assay."

The Data Availability Statement says: "The data presented in this study are available on request
from the corresponding author." Searching the article for "simulat", "random", "synthetic",
"seed", "hypothetical", "illustrat" and "example" finds no sentence about these values.

## Finding

```python
import numpy as np

# One NumPy generator, seeded once; every row below takes its own stretch of this stream.
rng = np.random.default_rng(42)
z = rng.standard_normal(1144)          # standard normal draws numbered 0-1143

# Each row: take the draws, standardise them to mean 0 and SD 1, then scale them to the
# mean and CV (%) that the article prints in Table 3, and round to 2 decimals.

# Table S1, within-run precision, low level (~0.75 mg/L), replicates 1-20: draws 460-479
w = z[460:480]
w = (w - w.mean()) / w.std(ddof=0)     # population SD for this row
s1_low = np.round(0.74 + 0.74 * 7.40 / 100 * w, 2)

# Table S1, medium level (~3.00 mg/L): draws 640-659
w = z[640:660]
w = (w - w.mean()) / w.std(ddof=1)     # sample SD
s1_medium = np.round(3.03 + 3.03 * 5.12 / 100 * w, 2)

# Table S1, high level (~6.00 mg/L): draws 700-719
w = z[700:720]
w = (w - w.mean()) / w.std(ddof=1)
s1_high = np.round(6.22 + 6.22 * 3.87 / 100 * w, 2)

# Table S2, between-run precision, low level, Day 1-Day 12: draws 828-839
w = z[828:840]
w = (w - w.mean()) / w.std(ddof=1)
s2_low = np.round(0.78 + 0.78 * 9.56 / 100 * w, 2)

# Table S2, medium level: draws 1000-1011
w = z[1000:1012]
w = (w - w.mean()) / w.std(ddof=1)
s2_medium = np.round(2.94 + 2.94 * 6.79 / 100 * w, 2)

# Table S2, high level: draws 1132-1143
w = z[1132:1144]
w = (w - w.mean()) / w.std(ddof=1)
s2_high = np.round(6.19 + 6.19 * 5.02 / 100 * w, 2)

print("S1 low   ", s1_low)
print("S1 medium", s1_medium)
print("S1 high  ", s1_high)
print("S2 low   ", s2_low)
print("S2 medium", s2_medium)
print("S2 high  ", s2_high)
```

- **96 of 96 cells** of Tables S1 and S2 are reproduced at the printed 2 decimals.
- **Distribution.** Normal draws, rescaled so that each row has exactly the mean and CV that
  Table 3 prints for it (for example 3.03 mg/L and 5.12% for the within-run medium row). The SD
  used for the scaling is mean × CV / 100.
- **Stream positions.** All six rows come from the same stream, in the order S1 low, medium, high,
  then S2 low, medium, high: draws 460-479, 640-659, 700-719, 828-839, 1000-1011 and 1132-1143.
  The draws between them are not used by any published value (see "Not explained").
- **SD convention.** Five rows are standardised with the sample SD (`ddof=1`). The within-run
  low row is standardised with the population SD (`ddof=0`, NumPy's default for `np.std`), and
  only that version reproduces it.
- No derived column is involved: the row means and CVs in Table 3 are the recipe's inputs.
- The paper does not say that any of these values were simulated.

"How to reproduce" above shows how to run and check it.

## Published vs generated values

First two and last replicate of each row, from `compare.csv` (all 96 cells are there).

| Table | Level | Column | Draw | Published (mg/L) | Generated, rounded | Generated, exact |
|---|---|---|---|---|---|---|
| S1 | Low (~0.75) | 1 | 460 | 0.76 | 0.76 | 0.758592 |
| S1 | Low (~0.75) | 2 | 461 | 0.70 | 0.70 | 0.702467 |
| S1 | Low (~0.75) | 20 | 479 | 0.87 | 0.87 | 0.870313 |
| S1 | Medium (~3.00) | 1 | 640 | 2.78 | 2.78 | 2.784601 |
| S1 | Medium (~3.00) | 2 | 641 | 3.11 | 3.11 | 3.112455 |
| S1 | Medium (~3.00) | 20 | 659 | 2.96 | 2.96 | 2.959560 |
| S1 | High (~6.00) | 1 | 700 | 6.61 | 6.61 | 6.613602 |
| S1 | High (~6.00) | 2 | 701 | 6.21 | 6.21 | 6.208181 |
| S1 | High (~6.00) | 20 | 719 | 5.98 | 5.98 | 5.976152 |
| S2 | Low (~0.75) | Day 1 | 828 | 0.85 | 0.85 | 0.848027 |
| S2 | Low (~0.75) | Day 2 | 829 | 0.63 | 0.63 | 0.631047 |
| S2 | Low (~0.75) | Day 12 | 839 | 0.76 | 0.76 | 0.761496 |
| S2 | Medium (~3.00) | Day 1 | 1000 | 2.89 | 2.89 | 2.892048 |
| S2 | Medium (~3.00) | Day 2 | 1001 | 2.71 | 2.71 | 2.710474 |
| S2 | Medium (~3.00) | Day 12 | 1011 | 3.30 | 3.30 | 3.298986 |
| S2 | High (~6.00) | Day 1 | 1132 | 6.04 | 6.04 | 6.044053 |
| S2 | High (~6.00) | Day 2 | 1133 | 6.57 | 6.57 | 6.567479 |
| S2 | High (~6.00) | Day 12 | 1143 | 6.08 | 6.08 | 6.080174 |

## Supporting observations (`python checks.py`)

1. **Table 3 equals the rows' own statistics, as the recipe makes it.** All six Table 3 averages
   equal the row means. Five Table 3 CVs equal the rows' sample-SD CVs (for example 5.115% → 5.12%
   for the within-run medium row). The within-run low CV, 7.40%, equals the row's population-SD
   CV (7.403%); its sample-SD CV is 7.595%.
2. **Rounding margin.** The generated value closest to a rounding boundary is 2.04e-04 mg/L
   from it, so the match does not depend on floating-point detail.
3. **Each row is found once.** Trying the Table 3 recipe at every starting draw in the first
   20,000 draws of `default_rng(42)`, with both SD conventions, reproduces each row at exactly one
   start: the one listed above.
4. **Stream layout.** The S1 rows start at draws 460, 640 and 700, which are 23, 32 and 35 blocks
   of 20. Counted from draw 720, the S2 rows start 108, 280 and 412 draws later: 9 blocks of 12,
   then two starts that are not whole blocks of 12.
5. **Table S3 against Table 4 (interference).** The eight Table 4 means equal the Table S3 row
   means. Seven of eight Table 4 SDs equal the triplicates' population SD (n divisor) and none
   equals the sample SD. The exception is rheumatoid factor: Table 4 prints 2.19 ± 0.13, and the
   published triplicate has SD 0.114. Seven of eight recoveries agree; gentamicin sulfate computes
   to 99.48%, printed as 100%.
6. **Earlier version.** See the next section.
7. **Screen of other columns.** `rngdetect` on the six precision rows as a separate CSV finds all
   six at the positions above (the S2 medium row as 11 of its 12 values). On Table S3 (the three
   replicate columns and all 24 values in row order) it finds nothing.

## Earlier version

The authors deposited the supplement on Zenodo twice (concept record 19216544). The first version
(record 19216545, 25 March 2026) and the second (record 22056972, 22 August 2026) have identical
Tables S1 and S2: 6 of 6 rows, 96 cells (`earlier_version_2026-03-25.csv`, `checks.py`
observation 6). In Table S3 the earlier version has five rows (no drug rows) and gives rheumatoid
factor as "750 IU/mL" with 1.94, 2.22, 2.19 (mean 2.117, population SD 0.126). The published row
is "710 IU/mL" with 2.25, 2.03, 2.29 (mean 2.190, SD 0.114). Table 4's 2.19 ± 0.13 has the
published row's mean and the earlier row's SD (0.126, rounded). The other four S3 rows are the
same in both versions.

The precision values appear only in tables (Table 3, Tables S1-S2), not in a figure, so there is
no figure comparison.

## Not explained

- **Unused draws.** Draws 0-459, 480-639, 660-699, 720-827, 840-999 and 1012-1131 of the stream
  are not used by any published value. The S1 starts are whole blocks of 20, which would fit a
  program that drew 20 values at a time and kept some blocks; we did not find a rule that selects
  the kept blocks. Two S2
  starts are not whole blocks of 12 counted from draw 720.
- **The low-row SD convention.** Why one row is scaled with the population SD and the other five
  with the sample SD.
- **Table S3 and Table 4.** The triplicates are not reproduced by any generator in the screen's
  index (`screen/out_table_s3/`). With three values per row, a row-wise recipe like the one above
  cannot be tested. The Table 4 rheumatoid factor SD matches the earlier version's values rather
  than the published ones.
- **Other numbers.** Tables 1-2, Figures 3-7 and the 120-sample method comparison (regression,
  Bland–Altman, Wilcoxon test) have no published raw data, so they were not tested.

## Open checks

- Whether the 120 paired LFIA and PETIA results ("available on request from the corresponding
  author") come from the same stream.
- Whether the draws between the reproduced rows produced other values in the paper.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the
  values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- `np.random.default_rng(42)` is NumPy's `Generator` with the PCG64 bit generator;
  `standard_normal` uses the ziggurat method. Draw numbers in this README count normal outputs
  from a freshly seeded generator, starting at 0.
- The recipe forces each row's mean and SD exactly, so the reproduction does not depend on fitted
  constants: the only inputs are the seed, the start draw, and Table 3's mean and CV.
- The replay kit under "Generator details" describes the two rows the screen flagged with fitted
  constants (`rng.normal(3.0075, 0.1493)` and `rng.normal(6.2814, 0.2985)` at the same draws).
  Standardising and scaling is itself a straight line in the draws, value = a + b × z, so the
  fitted constants and the Table 3 recipe give the same printed values.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | JCLA-40-e70372-s001.docx, Table S1, medium row | `rng = np.random.default_rng(42)`, then `rng.normal(3.0075, 0.1493, 660)` | — | 640–659 | 20 of 20 |
| F1B2 | JCLA-40-e70372-s001.docx, Table S1, high row | `rng = np.random.default_rng(42)`, then `rng.normal(6.2814, 0.2985, 720)` | — | 700–719 | 20 of 20 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy `Generator.standard_normal`, ziggurat method).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `cystatin_c_precision.csv` | Tables S1 and S2 transcribed from the supplement (96 cells) |
| `table_s3_interference.csv` | Table S3 transcribed from the supplement |
| `earlier_version_2026-03-25.csv` | Tables S1-S3 transcribed from the authors' first Zenodo version (record 19216545) |
| `replay.py` | regenerates Tables S1 and S2 with NumPy and writes `compare.csv` |
| `compare.csv` | published, generated and diff for every cell |
| `checks.py` | Table 3 and Table 4 recomputed, uniqueness of the stream positions, earlier version, screen results |
| `screen/` | the CSVs screened with `rngdetect` and its output |
| `requirements.txt` | NumPy |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "This research was funded by the National College Students Innovation and Entrepreneurship Training Program, grant number 202516405001S."

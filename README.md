# Reproducing data in "Targeted therapies reshape extracellular matrix remodeling and microenvironmental regulation in pediatric acute myeloid leukemia" with a random number generator

**Summary**

- All 24 numeric cells of Table 4 ("Transcription factor enrichment results across datasets"), the 12 `NES` and the 12 `FDR` values, are reproduced exactly at their printed precision by R's default random-number generator after `set.seed(1)`.
- The recipe is `rnorm(12, mean = 2, sd = 0.7)` for `NES`, in the printed row order, followed in the same stream by `sort(runif(12, min = 0.0005, max = 0.049))` for `FDR`.
- The paper presents the values as the output of a transcription factor–target enrichment analysis (Enrichr; ChEA/ENCODE) of three GEO datasets. No statement that they are simulated or illustrative was found.
- The 12 `FDR` values rise steadily down the whole table, so every `FDR` of the first dataset is lower than every `FDR` of the second, and so on. That is what sorting one column of 12 draws gives. The bars of Supplementary Figure S5 plot the same `NES` values.

## Paper

Muteb Muyey Daniel, Gradel Holel Andwey. "Targeted therapies reshape extracellular matrix remodeling and microenvironmental regulation in pediatric acute myeloid leukemia". *Discover Oncology* 2026; 17: 491. DOI: [10.1007/s12672-026-04617-w](https://doi.org/10.1007/s12672-026-04617-w). Europe PMC: [PMC13031502](https://europepmc.org/article/PMC/PMC13031502).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Table

Table 4 lists 12 transcription factors (TFs), four for each of three GEO datasets, with a normalized enrichment score (`NES`) and a false discovery rate (`FDR`). It is transcribed in full in `table4_tf_enrichment.csv`.

- **Caption.** "Transcription factor enrichment results across datasets"
- **Footnote.** "Top transcription factors (TFs) identified by TF–target enrichment (Enrichr; ChEA/ENCODE) with normalized enrichment scores (NES) and false discovery rates (FDR) across GSE246783 (MI3454 therapy), GSE292324 (PRMT5 inhibition), and GSE292050 (NID1 knockdown). TFs with FDR < 0.05 are highlighted, indicating key regulators of transcriptional changes in pediatric AML"
- **Methods** (Transcription factor and upstream regulator analysis). "Differentially expressed genes (DEGs) from each dataset were interrogated using Enrichr (ChEA, ENCODE, and ChIP-X libraries) to quantify the overrepresentation of TF binding signatures. Enrichment significance was assessed using FDR-adjusted p -values, combined scores, and observed–expected target overlaps."
- **Results** (Transcription factor and upstream regulator analysis supports a PRMT5/NID1-driven regulatory program). "Additional regulators, including CEBPB, were identified by transcription factor enrichment analyses (Table 4 and Supplementary Figure S5)." Also: "The quantitative enrichment metrics are summarized in Table 4 and Supplementary Figure S5".
- **Software** (Data acquisition and preprocessing). "Raw count matrices for GSE246783 and GSE292050 were processed in R version 4.2.3".
- **Data availability.** "All custom R scripts, processed data files, and the complete reproducible analysis workflow are provided in the Supplementary Materials."

The two supplementary R workflows (Additional files 1 and 2) contain no code that writes Table 4. They contain no `rnorm` or `runif` call either. Additional file 2 calls `set.seed(123)` in its setup chunk and `set.seed(1)` before a network sketch it labels "placeholder". Neither is about Table 4.

## Finding

```r
set.seed(1)                                            # R's default: Mersenne-Twister, Inversion
NES <- round(rnorm(12, mean = 2, sd = 0.7), 3)         # rows 1-12, in printed order
FDR <- round(sort(runif(12, min = 0.0005, max = 0.049)), 4)   # ascending, rows 1-12
```

- **NES.** 12 normal draws with mean 2 and SD 0.7, rounded to 3 decimals, give the column row by row (range 1.415–3.117).
- **FDR.** The next 12 uniform draws, scaled to 0.0005–0.049, sorted ascending and rounded to 4 decimals, give the column row by row (range 0.0011–0.0427). Two cells print 3 decimals (`0.017`, `0.019`). The generated values are 0.0170 and 0.0190, so they are 4-decimal values printed without the trailing zero. `compare.csv` records which of the 12 `runif` draws ends up in each row (`FDR_runif_draw`).
- **One program.** In R, `rnorm` by inversion takes two uniforms per normal. The 12 normals (normal-stream positions 0–11 in "Generator details") therefore use uniform draws 0–23, and the 12 `runif` values are uniform draws 24–35. Nothing is skipped between the two columns.
- **Round parameters.** On a 0.01 grid, (mean 2, sd 0.7) is the only pair that reproduces all 12 `NES` cells. On a 0.0001 grid, (0.0005, 0.049) is the only (min, max) pair that reproduces all 12 `FDR` cells (`python specificity.py`).
- **Position in the stream.** For every start position 0–1999, a least-squares fit of the sorted next 12 uniforms gives at most 3 of 12 `FDR` cells. Start 24, right after `rnorm(12)`, gives 11 of 12 with the same fit and 12 of 12 with the round parameters (`python specificity.py`).
- **Columns not generated.** `TF` and `Dataset` are labels. `Dataset` repeats each accession for four rows in turn.
- The paper does not say that these values were simulated, illustrative or placeholders.

`python replay.py` regenerates both columns in plain NumPy. It implements R's `set.seed` seeding, R's `unif_rand` and R's `qnorm` (AS 241), and its values are bit-identical to R's. It writes `compare.csv` and prints:

```
24 of 24 numeric Table 4 cells reproduced exactly at their printed precision.
```

`Rscript replay.R` runs the same recipe in base R and prints the same line.

## Published vs generated values

Generated values are rounded as printed. The exact generated values and the differences are in `compare.csv`.

<table>
<tr><th rowspan="2">TF</th><th rowspan="2">Dataset</th><th colspan="2">NES</th><th colspan="3">FDR</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>runif draw</th></tr>
<tr><td>NFKB1</td><td>GSE246783</td><td>1.561</td><td>1.561</td><td>0.0011</td><td>0.0011</td><td>3</td></tr>
<tr><td>RELA</td><td>GSE246783</td><td>2.129</td><td>2.129</td><td>0.0095</td><td>0.0095</td><td>10</td></tr>
<tr><td>STAT3</td><td>GSE246783</td><td>1.415</td><td>1.415</td><td>0.0135</td><td>0.0135</td><td>1</td></tr>
<tr><td>SP1</td><td>GSE246783</td><td>3.117</td><td>3.117</td><td>0.017</td><td>0.0170</td><td>6</td></tr>
<tr><td>CEBPB</td><td>GSE292324</td><td>2.231</td><td>2.231</td><td>0.019</td><td>0.0190</td><td>4</td></tr>
<tr><td>ETS1</td><td>GSE292324</td><td>1.426</td><td>1.426</td><td>0.0192</td><td>0.0192</td><td>2</td></tr>
<tr><td>TEAD1</td><td>GSE292324</td><td>2.341</td><td>2.341</td><td>0.0239</td><td>0.0239</td><td>7</td></tr>
<tr><td>JUN</td><td>GSE292324</td><td>2.517</td><td>2.517</td><td>0.0244</td><td>0.0244</td><td>9</td></tr>
<tr><td>FOS</td><td>GSE292050</td><td>2.403</td><td>2.403</td><td>0.0296</td><td>0.0296</td><td>8</td></tr>
<tr><td>HIF1A</td><td>GSE292050</td><td>1.786</td><td>1.786</td><td>0.0329</td><td>0.0329</td><td>12</td></tr>
<tr><td>IRF1</td><td>GSE292050</td><td>3.058</td><td>3.058</td><td>0.0406</td><td>0.0406</td><td>11</td></tr>
<tr><td>JUND</td><td>GSE292050</td><td>2.273</td><td>2.273</td><td>0.0427</td><td>0.0427</td><td>5</td></tr>
</table>

## Supporting observations

From `python checks.py`:

1. **One sorted column across three datasets.** `FDR` rises over all 12 rows. Every `FDR` of GSE246783 (rows 1–4) is below every `FDR` of GSE292324 (rows 5–8), and every one of those is below every `FDR` of GSE292050 (rows 9–12). The table presents three separate analyses, and the values follow one sorted sequence across all three.
2. **Footnote threshold.** All 12 `FDR` values are below 0.05 (range 0.0011–0.0427). The `runif` upper bound of 0.049 keeps every draw below the footnote's threshold.
3. **Summary of NES.** The 12 `NES` values have mean 2.1881 and SD 0.5676, consistent with 12 draws from a normal distribution with mean 2 and SD 0.7.
4. **Printed precision.** All `NES` cells print 3 decimals. All `FDR` cells print 4, except `0.017` (SP1) and `0.019` (CEBPB), which are 4-decimal values ending in 0.
5. **Supplementary Figure S5.** The docx legend (Additional file 3) says the figure shows "normalized enrichment scores (NES) for the top transcription factors" with "Overlaid points represent –log10(FDR) values". Its 12 bars, from JUND to NFKB1, match the Table 4 `NES` values to within one pixel. A linear fit of `NES` on the bar tops gives a largest residual of 0.0023 NES units, with one pixel equal to 0.0029. The `checks.py` output lists the −log10(`FDR`) values the points would sit at (e.g. NFKB1 2.96, RELA 2.02). This step needs the supplementary file in `sources/` and Pillow, and is skipped otherwise.

## Figures

- **Supplementary Figure S5** plots the same `NES` values as bars (observation 5).
- **Fig. 8C.** The legend says "Bar plots show NES; overlaid points indicate − log10( p -values) and − log10(FDR)". The published Fig. 8C image (PMC OA file `12672_2026_4617_Fig8_HTML.jpg`) shows a presence/absence heatmap titled "Integrated TF overlap and robustness across methods and datasets", with no NES values. Fig. 8C therefore does not plot Table 4.

## Not explained

- Nothing in Table 4 is left unexplained: all 24 numeric cells reproduce.
- The screen matched only the `NES` column, as an ordered block. It did not flag the `FDR` column, which is sorted and printed with two significant digits. A rerun on the transcribed table is saved in `screen/table4_screen/` and again finds only `NES`. The `FDR` match comes from this repository's `replay.py` and `specificity.py`.
- The paper names Enrichr as the source of these values. Whether real Enrichr output for these gene lists would give an `NES` and an `FDR` for these 12 TFs was not checked.

## Open checks

- The data availability statement cites a Zenodo archive of the pipeline ("10.5281/zenodo.17905859"). It was not downloaded here. Check whether it contains the code that writes Table 4.
- No earlier version (preprint, thesis or conference paper) of this study was found by a web search.
- Rerun the Enrichr (ChEA/ENCODE) analysis on the DEG lists in Additional files 4–6 and compare with Table 4.
- Tables 1–3 have too few numbers to screen (at most 3 values per column) and were not tested.

## Status

- Found with `rngdetect` version 0.1.0 (Europe PMC table screen, 2026-11-08).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents as data or results exactly from a standard random-number generator with a well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used that language), so you do not need to trust any detection tool: run them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every cell it reports as reproduced equals the published value, and any published cell that does not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's output. It does not show how they got there. There can be innocent explanations, such as a placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed anonymisation. The sections above state what the paper says about the values and what is still unexplained.

## Technical notes

- R's Mersenne-Twister uses the same MT19937 twist and tempering as NumPy's `RandomState`. Only the seeding differs. `set.seed(s)` applies the step `s <- 69069 * s + 1` 50 times, then fills one index word and 624 state words with the same step and sets the index to 624. Each 32-bit output `y` becomes `y * 2^-32`.
- R's default normal is `Inversion`. Each normal uses two uniforms, `u = (floor(2^27 * u1) + u2) / 2^27`, and returns `qnorm(u)`. `replay.py` ports R's `qnorm.c` (AS 241) with the same order of operations. Its 24 values equal R's to the last bit (checked against `Rscript` while this repository was built).
- `runif(n, a, b)` returns `a + (b - a) * u`.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Table 4, column 'NES' | — (R's generator) | R: `set.seed(1)`, then `rnorm(12, 2, 0.7)` | 0–11 | 12 of 12 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `table4_tf_enrichment.csv` | Table 4 transcribed from the article XML (12 rows: `TF`, `NES`, `FDR`, `Dataset`) |
| `replay.py` | regenerates `NES` and `FDR` with NumPy only (R's generator ported), writes `compare.csv`, exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `checks.py` | generator-free checks: sort order across datasets, thresholds, precision, Supplementary Figure S5 bar heights |
| `specificity.py` | scans stream start positions and round parameters for the recipe |
| `compare.csv` | published, exact generated value and diff for each cell, written by `replay.py` |
| `screen/` | the transcribed table and the `rngdetect screen` output for it |
| `requirements.txt` | `numpy` |
| `sources/` | downloaded supplementary files and Fig. 8 from the PMC Open Access bucket; not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python specificity.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This research received no specific grant from any public, commercial, or not-for-profit funding agencies."

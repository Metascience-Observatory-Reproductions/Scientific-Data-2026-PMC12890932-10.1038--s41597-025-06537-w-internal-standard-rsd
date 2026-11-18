# Reproducing data in "A Serum and Urine Metabolomics Dataset of TCM Syndromes in Cholelithiasis" with a random number generator

**Summary**

- Three columns of Supplementary Table S3 (the "uniformity of the internal standards", 116 rows) are reproduced cell for cell by R's default random-number generator: `RSD_RT_percent` (`set.seed(123)`, `runif(116, 15, 20)`), `RSD_Precursor_Mass_percent` (`set.seed(42)`, `runif(116, 0.001, 0.005)`) and `RSD_Area_percent` (`set.seed(2025)`, draws from `runif(., 5, 25)` and `runif(., 30, 60)`). That is 348 cells.
- Two further columns, `SD_RT` and `SD_Precursor_Mass`, equal `Mean × RSD / 100` computed from the *unrounded* generated RSD (232 cells), and `SD_Area` agrees with the same product to the rounding of the printed `Mean_Area` (116 cells). In total 696 cells.
- The paper presents these columns as measured relative standard deviations of the internal standards across the injections; the text quotes their median (RT, ion intensity) and maximum (m/z) as technical validation. Nothing in the article says the values were simulated, and its Code availability statement says no custom code was used.
- The medians and the maximum quoted in the text are computed from exactly these columns (`checks.py`, item 1).

## Paper

Anliang Huang, Jifeng Liu, Yunshu Zhang, Saiyu Shi, Yifeng Hao, Dong Shang, Qingkai Zhang, Shurong Ma, Peiyuan Yin. "A Serum and Urine Metabolomics Dataset of TCM Syndromes in Cholelithiasis". *Scientific Data* 13 (2026), article s41597-025-06537-w.
DOI: [10.1038/s41597-025-06537-w](https://doi.org/10.1038/s41597-025-06537-w) · Europe PMC: [PMC12890932](https://europepmc.org/article/PMC/PMC12890932)

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

Supplementary Table S3 (`41597_2025_6537_MOESM2_ESM.xlsx`, `Sheet1`), titled in its first cell "Table S3 Uniformity of the internal standards." It has one row per internal standard (116 rows; `113_IS-LCA`, `114_IS-DCA`, ...), with `Metabolite_Category`, `Num_Observations`, and for retention time (RT), peak area and precursor mass a mean, an SD and an RSD in percent. `<name>.csv` is a transcription of the sheet (the unnamed first column is called `Row`).

What the paper says about it (Technical Validation, "Reproducibility of internal standards"): "The reproducibility of detection was further examined by evaluating the parameters of internal standards across all samples, which revealed a median RSD of 17.38% for retention time (RT), an ion intensity of 16.43%, and a maximum observed RSD of m/z 0.00496% for mass stability. The complete results are provided in Supplementary Table S3."
Data availability: "The dataset has been deposited to Metabolomics Workbench [10.21228/M88K1M]." Code availability: "No custom code was used to generate or process the data described in the manuscript." The only sentence about randomness in the Methods concerns k-nearest-neighbour imputation of missing values in the metabolomics matrix, not this table.

## Finding

```r
set.seed(123); RSD_RT_percent             <- runif(116, 15, 20)            # rows 1..116 in order
set.seed(42);  RSD_Precursor_Mass_percent <- runif(116, 0.001, 0.005)      # rows 1..116 in order
set.seed(2025)                                                             # draws 0..124: not matched
a <- runif(104, 5, 25)       # draws 125..228  -> RSD_Area_percent of 104 rows (scrambled order)
b <- runif(12, 30, 60)       # draws 229..240  -> RSD_Area_percent of the other 12 rows, in sheet order
SD_RT <- Mean_RT * RSD_RT / 100;  SD_Precursor_Mass <- Mean_Precursor_Mass * RSD_Precursor_Mass / 100
SD_Area <- Mean_Area * RSD_Area / 100                      # all with the unrounded generated RSD
```

- **Ranges.** `RSD_RT_percent` lies in [15, 20) (15.0031–19.9713) and `RSD_Precursor_Mass_percent` in [0.001, 0.005) (0.001001–0.004956), both flat (Kolmogorov-Smirnov p = 0.95 and 0.38). `RSD_Area_percent` has 104 values in [5, 25) and 12 in [30, 60), none between 25 and 30. Rounded to 4, 6 and 4 decimals, every published RSD equals the generated value.
- **`RSD_Area_percent` is the least direct match.** The 104 low values equal the 104 draws at stream positions 125–228, each draw used exactly once, but they sit in the sheet in a scrambled order (not stream order). The mapping from row to draw was read off the values (listed in `replay.py`), then re-derived from the values alone as a check. Chance: a 4-decimal value matches some draw of a 104-draw window with probability about 104 × 10⁻⁴ / 20 ≈ 5 × 10⁻⁴; under 297 other seeds (1–300 except 2025, 123, 42) at most 2 of the 104 values are found in that window (`replay.py`). The 12 values above 25 (30.6051–59.8741) are the next 12 draws, positions 229–240, as `30 + 30u`, assigned to rows 1, 6, 30, 54, 62, 66, 73, 83, 94, 97, 98, 114 in sheet order.
- **Derived columns.** `SD_RT` and `SD_Precursor_Mass` equal `round(Mean × RSD/100)` in 116 of 116 rows each when the unrounded generated RSD is used. With the printed (rounded) RSD only 114 and 56 of 116 do, so the products were formed from the RSD before it was rounded. `SD_Area` equals the product to within the rounding of `SD_Area` plus the rounding of the printed `Mean_Area` (10 significant digits); because the unrounded mean is not printed, these cells are counted separately from the exact ones.
- **Not simulated, as far as the paper says.** The text never describes Table S3 as simulated, illustrative or generated.

Run `python replay.py` (NumPy only; R's seeding is re-implemented) or `Rscript replay.R`. Last line printed:

`696 of 696 cells reproduced (580 of 580 at the printed precision; 116 of 116 SD_Area cells within the rounding of the printed Mean_Area).`

## Published vs generated values

Generated values are the replay's output rounded as printed; all 116 rows and the unrounded values are in `compare.csv` (also `SD_Area`).

<table>
<tr><th rowspan="2">Row</th><th rowspan="2">Component Name</th><th colspan="2">RSD_RT_percent</th><th colspan="2">RSD_Precursor_Mass_percent</th><th colspan="2">RSD_Area_percent</th><th colspan="2">SD_RT</th><th colspan="2">SD_Precursor_Mass</th><th rowspan="2">RSD_Area draw (seed 2025)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>1</td><td>113_IS-LCA</td><td>16.4379</td><td>16.4379</td><td>0.004659</td><td>0.004659</td><td>30.6496</td><td>30.6496</td><td>2.8662</td><td>2.8662</td><td>0.017672</td><td>0.017672</td><td>229</td></tr>
<tr><td>2</td><td>114_IS-DCA</td><td>18.9415</td><td>18.9415</td><td>0.004748</td><td>0.004748</td><td>14.3911</td><td>14.3911</td><td>2.8906</td><td>2.8906</td><td>0.01877</td><td>0.01877</td><td>210</td></tr>
<tr><td>3</td><td>115_IS-CDCA</td><td>17.0449</td><td>17.0449</td><td>0.002145</td><td>0.002145</td><td>22.8679</td><td>22.8679</td><td>2.5998</td><td>2.5998</td><td>0.008477</td><td>0.008477</td><td>205</td></tr>
<tr><td>6</td><td>118_IS-βMCA</td><td>15.2278</td><td>15.2278</td><td>0.003076</td><td>0.003076</td><td>56.3192</td><td>56.3192</td><td>1.3379</td><td>1.3379</td><td>0.012684</td><td>0.012684</td><td>230</td></tr>
<tr><td>115</td><td>IS98_Xanthine-13C15N2</td><td>18.603</td><td>18.603</td><td>0.003143</td><td>0.003143</td><td>11.9105</td><td>11.9105</td><td>0.5601</td><td>0.5601</td><td>0.004906</td><td>0.004906</td><td>134</td></tr>
<tr><td>116</td><td>IS99_Hypoxanthine-13C2,15N</td><td>15.7115</td><td>15.7115</td><td>0.00315</td><td>0.00315</td><td>21.8352</td><td>21.8352</td><td>0.3947</td><td>0.3947</td><td>0.004412</td><td>0.004412</td><td>213</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **The text's summary numbers come from these columns.** Median `RSD_RT_percent` = 17.3828 ("17.38%"), median `RSD_Area_percent` = 16.4347 ("16.43%"), maximum `RSD_Precursor_Mass_percent` = 0.004956 ("0.00496%").
2. **Windows.** All 116 `RSD_RT_percent` values lie in [15, 20) and all `RSD_Precursor_Mass_percent` values in [0.001, 0.005); `RSD_Area_percent` falls in [5, 25) for 104 rows and [30, 60) for 12 rows. The 12 rows are 3 of 44 bile-acid/fatty-acid, 3 of 24 gut-microbiota and 6 of 48 amino-compound standards.
3. **Which way the arithmetic runs.** `RSD_Area_percent` equals `round(100 × SD_Area / Mean_Area, 4)` in 116 of 116 rows. `RSD_RT_percent` equals `round(100 × SD_RT / Mean_RT, 4)` in only 14 of 116 rows (largest gap 0.0052) and `RSD_Precursor_Mass_percent` in 108 of 116, whereas `SD_RT` and `SD_Precursor_Mass` are reproduced from the RSD in 116 of 116 (replay). Rounding of the SDs alone could explain part of that asymmetry, so this is consistent with the SDs having been computed from the RSDs rather than proof of it.
4. **`Mean_Area` precision.** All 116 `Mean_Area` values are printed with 10 significant digits (25 of 116 would survive rounding to 9).
5. **Other columns.** Single-column `rngdetect` screens of `Mean_RT`, `Mean_Area`, `Mean_Precursor_Mass`, `Num_Observations`, `SD_RT`, `SD_Area` and `SD_Precursor_Mass` found no generator match (`screen/`).

## Not explained

- **Stream positions 0–124 of the seed-2025 stream.** The 104 low `RSD_Area_percent` draws start at position 125. What used the first 125 draws is not known; none of the other columns matches them (`screen/`).
- **The order of the 104 draws among the rows.** They are not in sheet order; a shuffle or sort between drawing and writing the sheet is one possibility, not tested.
- **`Mean_RT`, `Mean_Area`, `Mean_Precursor_Mass`, `Num_Observations`.** No generator matches these. `Num_Observations` is 12 or 13 for the bile-acid standards and 103–121 for the others; the paper does not say what it counts.
- **Why `RSD_Area_percent` has a second range (30–60) for 12 rows.** Not stated in the paper.

## Open checks

- Compare with the raw data deposited at Metabolomics Workbench (ST004186–ST004189), which was not downloaded here: do the internal-standard RT, area and m/z values there give these means, SDs and RSDs?
- No earlier version (thesis, preprint) of this table was searched for.
- The single-column screens ran on the CPU without the deep (order-free, all-seed) pass; a deep pass might find more.
- Whether the authors have an explanation (for example a template or placeholder table, or a different use of these columns) is unknown.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13). The screen reported `RSD_RT_percent` and `RSD_Precursor_Mass_percent`; `RSD_Area_percent` and the derived `SD_*` columns were found afterwards (single-column screens in `screen/`, then `replay.py`).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Technical notes

- R's `set.seed(n)` scrambles the seed with `69069·s + 1` (50 + 625 times) and loads the 624-word Mersenne-Twister state; `runif` returns each 32-bit output × 2⁻³² (one word per draw), then `a + (b − a)·u`. `replay.py` does this with NumPy's `MT19937` bit generator; `replay.R` uses R itself, and the two give the same counts.
- "Stream position k" is the (k+1)th draw after `set.seed`. The `RSD_RT_percent` and mass columns start at position 0; the `RSD_Area_percent` draws start at 125. The code that used the 125 earlier draws is unknown.
- `replay.py` tolerances: half a unit of the printed decimals (4, 6 and 4 for the RSD columns; 4 and 6 for `SD_RT`, `SD_Precursor_Mass`), and for `SD_Area` half a unit of `max(1e-4, 10 significant digits)` plus `RSD/100 × half a unit` of the 10-significant-digit `Mean_Area`.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 41597_2025_6537_MOESM2_ESM.xlsx [Sheet1], column 'RSD_RT_percent' | — (R's generator) | R: `set.seed(123)`, then `runif(116, 15, 20.0)` | 0–115 | 116 of 116 |
| F2B1 | 41597_2025_6537_MOESM2_ESM.xlsx [Sheet1], column 'RSD_Precursor_Mass_percent' | — (R's generator) | R: `set.seed(42)`, then `runif(116, 0.001, 0.005)` | 0–115 | 116 of 116 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `Scientific-Data-2026-PMC12890932-10.1038--s41597-025-06537-w-internal-standard-rsd.csv` | Supplementary Table S3 transcribed (all rows and columns) |
| `replay.py` | regenerates the RSD and SD columns with NumPy only, writes `compare.csv`, exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R, writes `compare_R.csv` |
| `checks.py` | consistency checks that need no generator |
| `compare.csv` | published, generated and difference for every reproduced cell |
| `screen/` | `rngdetect` screens of single columns (inputs in `screen/in/`) |
| `requirements.txt` | `numpy`, `scipy` (`checks.py` only) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "The work was funded by the Science and Technology Plan of Liaoning Province (Key Research and Development Program Project, No.2025JH2/101800026), the Young Elite Scientists Sponsorship Program by CAST (No: 2022QNRC001), the Basic Scientific Research Project of Higher Education Institutions of the Liaoning Provincial Department of Education (LJ232510161004) and Natural Science Foundation of Liaoning Province (No.2025-MS-250)."

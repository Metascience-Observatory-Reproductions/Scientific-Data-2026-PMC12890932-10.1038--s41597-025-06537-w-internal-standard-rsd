"""Consistency checks on Supplementary Table S3 that need no random-number generator."""
import collections
import csv
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "Scientific-Data-2026-PMC12890932-10.1038--s41597-025-06537-w-internal-standard-rsd.csv", encoding="utf-8")))
n = len(rows)
col = lambda c: np.array([float(r[c]) for r in rows])
rt, ar, ms = col("RSD_RT_percent"), col("RSD_Area_percent"), col("RSD_Precursor_Mass_percent")
mean_rt, mean_ar, mean_ms = col("Mean_RT"), col("Mean_Area"), col("Mean_Precursor_Mass")
sd_rt, sd_ar, sd_ms = col("SD_RT"), col("SD_Area"), col("SD_Precursor_Mass")

print(f"Table S3: {n} internal standards (rows)\n")

print("1. The paper's summary statistics (Technical Validation, 'Reproducibility of internal standards')")
print(f"   median RSD of retention time: {np.median(rt):.4f}  (text: 17.38%)")
print(f"   median RSD of ion intensity (RSD_Area_percent): {np.median(ar):.4f}  (text: 16.43%)")
print(f"   maximum RSD of m/z: {ms.max():.6f}  (text: 0.00496%)")
print(f"   -> all three agree with the text when rounded: {round(np.median(rt), 2) == 17.38 and round(np.median(ar), 2) == 16.43 and round(ms.max(), 5) == 0.00496}")

print("\n2. Ranges of the RSD columns")
print(f"   RSD_RT_percent: min {rt.min()}, max {rt.max()}  (all {n} within [15, 20): {bool(np.all((rt >= 15) & (rt < 20)))})")
print(f"   RSD_Precursor_Mass_percent: min {ms.min()}, max {ms.max()}  (all within [0.001, 0.005): {bool(np.all((ms >= 0.001) & (ms < 0.005)))})")
low, high = ar[ar < 25], ar[ar >= 25]
print(f"   RSD_Area_percent: {len(low)} values in [5, 25) (min {low.min()}, max {low.max()}), {len(high)} values in [30, 60) (min {high.min()}, max {high.max()}), none in [25, 30): {not np.any((ar >= 25) & (ar < 30))}")
for name, x, lo, hi in (("RSD_RT_percent", rt, 15, 20), ("RSD_Precursor_Mass_percent", ms, 0.001, 0.005), ("RSD_Area_percent (the 104 below 25)", low, 5, 25)):
    ks = stats.kstest(x, "uniform", args=(lo, hi - lo))
    print(f"   Kolmogorov-Smirnov test of {name} against uniform({lo}, {hi}): D = {ks.statistic:.3f}, p = {ks.pvalue:.2f}")

print("\n3. Rows holding the 12 RSD_Area values above 25 (by sheet row and category)")
hi_rows = [(r["Row"], r["Metabolite_Category"].strip()) for r in rows if float(r["RSD_Area_percent"]) >= 25]
print("   rows:", ", ".join(a for a, _ in hi_rows))
print("   by category:", dict(collections.Counter(b for _, b in hi_rows)), "of", dict(collections.Counter(r["Metabolite_Category"].strip() for r in rows)))

print("\n4. Is RSD = 100 * SD / Mean in each column pair? (printed values, rounded as printed)")
for nm, r_, s_, m_, dp in (("RT", rt, sd_rt, mean_rt, 4), ("Area", ar, sd_ar, mean_ar, 4), ("Precursor mass", ms, sd_ms, mean_ms, 6)):
    k = int(np.sum(np.round(100 * s_ / m_, dp) == r_))
    print(f"   {nm}: {k} of {n} RSD cells equal round(100*SD/Mean, {dp}); largest gap {np.abs(100 * s_ / m_ - r_).max():.2e}")

print("\n5. Is SD = Mean * RSD / 100 when the printed (rounded) RSD is used?")
for nm, s_, m_, r_, dp in (("RT", sd_rt, mean_rt, rt, 4), ("Precursor mass", sd_ms, mean_ms, ms, 6)):
    k = int(np.sum(np.round(m_ * r_ / 100, dp) == s_))
    print(f"   {nm}: {k} of {n} SD cells equal round(Mean*RSD/100, {dp}); largest gap {np.abs(m_ * r_ / 100 - s_).max():.2e}")
print("   (replay.py: with the unrounded generated RSD all 116 cells of both columns are equal)")

print("\n6. Precision of the printed values")
sig10 = lambda x: np.array([float(f"{v:.10g}") for v in x])
print(f"   Mean_Area equals itself rounded to 10 significant digits: {int(np.sum(sig10(mean_ar) == mean_ar))} of {n}; to 9: {int(np.sum(np.array([float(f'{v:.9g}') for v in mean_ar]) == mean_ar))} of {n}")
dec = lambda c: collections.Counter(len(r[c].split('.')[1]) if '.' in r[c] else 0 for r in rows)
for c in ("Mean_RT", "RSD_RT_percent", "SD_RT", "Mean_Precursor_Mass", "SD_Precursor_Mass", "RSD_Precursor_Mass_percent"):
    print(f"   {c}: decimals printed {dict(sorted(dec(c).items()))}")

print("\n7. Num_Observations (injections per internal standard)")
print("   ", dict(sorted(collections.Counter(int(r["Num_Observations"]) for r in rows).items())))
print("   by category:", {k: sorted({int(r['Num_Observations']) for r in rows if r['Metabolite_Category'].strip() == k}) for k in sorted({r['Metabolite_Category'].strip() for r in rows})})

print("\n8. rngdetect screens of single columns (screen/out_<column>.json; CPU run, default matchers ordered, sorted and trend, main index)")
import json
for f in sorted((HERE / "screen").glob("out_*.json")):
    d = json.load(open(f))
    hits = [f"tier {h['tier']} {h['generator']} seed {h['seed']} offset {h['offset']} n={h['n']} ({h['kind']})" for h in d["hits"]]
    print(f"   {f.stem[4:]}: {len(d['hits'])} hit(s)" + ("".join("; " + h for h in hits)))

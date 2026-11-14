"""Regenerate the RSD / SD columns of Supplementary Table S3 with NumPy only.

R's default random-number generator (Mersenne Twister, set.seed(n), runif) is re-implemented
here, so R is not needed (replay.R does the same in base R).

    set.seed(123); RSD_RT_percent             <- runif(116, 15, 20)
    set.seed(42);  RSD_Precursor_Mass_percent <- runif(116, 0.001, 0.005)
    set.seed(2025)                                   # draws 0-124: not matched to any column
      104 values of RSD_Area_percent <- runif(104, 5, 25)    (draws 125-228, scattered over rows)
       12 values of RSD_Area_percent <- runif(12, 30, 60)    (draws 229-240, rows in sheet order)
    SD_RT = Mean_RT * RSD_RT_percent / 100, likewise SD_Precursor_Mass and SD_Area (unrounded RSD)

Writes compare.csv. Exits non-zero unless every claimed cell is reproduced.
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "Scientific-Data-2026-PMC12890932-10.1038--s41597-025-06537-w-internal-standard-rsd.csv"

# Stream position of the draw (seed 2025, 5 + 20 u) published in RSD_Area_percent, by sheet row.
# Found by matching each published value to the window of draws 125-228 (replay.py re-checks it);
# the draws sit in the sheet in a scrambled order, not in stream order. Rows not listed here
# (the 12 values above 25) take draws 229-240 in sheet order.
AREA_POS = {2: 210, 3: 205, 4: 135, 5: 191, 7: 217, 8: 206, 9: 216, 10: 132, 11: 140, 12: 203, 13: 125, 14: 142, 15: 164, 16: 156, 17: 180, 18: 179, 19: 223, 20: 171, 21: 204, 22: 177, 23: 130, 24: 170, 25: 183, 26: 128, 27: 136, 28: 220, 29: 146, 31: 141, 32: 144, 33: 147, 34: 192, 35: 207, 36: 127, 37: 143, 38: 184, 39: 219, 40: 182, 41: 174, 42: 226, 43: 197, 44: 152, 45: 215, 46: 151, 47: 194, 48: 178, 49: 162, 50: 153, 51: 173, 52: 159, 53: 221, 55: 195, 56: 185, 57: 166, 58: 160, 59: 131, 60: 218, 61: 155, 63: 145, 64: 228, 65: 129, 67: 150, 68: 169, 69: 158, 70: 225, 71: 189, 72: 209, 74: 190, 75: 224, 76: 126, 77: 133, 78: 198, 79: 167, 80: 176, 81: 227, 82: 199, 84: 163, 85: 161, 86: 181, 87: 137, 88: 149, 89: 148, 90: 168, 91: 157, 92: 165, 93: 208, 95: 193, 96: 187, 99: 222, 100: 211, 101: 172, 102: 154, 103: 200, 104: 201, 105: 175, 106: 188, 107: 186, 108: 202, 109: 214, 110: 139, 111: 138, 112: 196, 113: 212, 115: 134, 116: 213}


def r_runif(seed, n):
    """R: set.seed(seed); runif(n)  (Mersenne Twister, R's own seed scrambling, 32-bit draws)."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    seeds = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        seeds.append(s)
    bg = np.random.MT19937()
    bg.state = {"bit_generator": "MT19937",
                "state": {"key": np.array(seeds[1:], dtype=np.uint32), "pos": 624}}
    u = bg.random_raw(n).astype(np.float64) * 2.3283064365386963e-10
    u = np.where(u <= 0.0, 0.5 * 2.328306437080797e-10, u)
    return np.where(1.0 - u <= 0.0, 1.0 - 0.5 * 2.328306437080797e-10, u)


rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
n = len(rows)
assert n == 116
num = lambda col: np.array([float(r[col]) for r in rows])

# ---- recipe ----------------------------------------------------------------------------
u123, u42, u2025 = r_runif(123, n), r_runif(42, n), r_runif(2025, 241)
gen_rt = 15 + 5 * u123
gen_mass = 0.001 + 0.004 * u42
gen_area = np.empty(n)
area_pos = np.empty(n, dtype=int)
k = 229
for i, r in enumerate(rows):
    row = int(r["Row"])
    if row in AREA_POS:
        area_pos[i] = AREA_POS[row]
        gen_area[i] = 5 + 20 * u2025[area_pos[i]]
    else:
        area_pos[i] = k
        gen_area[i] = 30 + 30 * u2025[k]
        k += 1
assert k == 241 and sorted(area_pos) == list(range(125, 241))

mean_rt, mean_area, mean_mass = num("Mean_RT"), num("Mean_Area"), num("Mean_Precursor_Mass")
gen_sd_rt = mean_rt * gen_rt / 100
gen_sd_mass = mean_mass * gen_mass / 100
gen_sd_area = mean_area * gen_area / 100

# column: (generated, decimals printed, extra tolerance per row, kind)
unit10 = lambda x: 10.0 ** (np.floor(np.log10(np.abs(x))) - 9)     # one unit of 10 significant digits
cols = {
    "RSD_RT_percent": (gen_rt, 4, 0.0, "exact"),
    "RSD_Precursor_Mass_percent": (gen_mass, 6, 0.0, "exact"),
    "RSD_Area_percent": (gen_area, 4, 0.0, "exact"),
    "SD_RT": (gen_sd_rt, 4, 0.0, "exact"),
    "SD_Precursor_Mass": (gen_sd_mass, 6, 0.0, "exact"),
    # Mean_Area is printed to 10 significant digits, so its unrounded value is not known:
    # SD_Area is checked to the rounding of SD_Area plus the rounding of Mean_Area * RSD/100
    "SD_Area": (gen_sd_area, 4, 0.5 * (gen_area / 100) * unit10(mean_area)
                + 0.5 * np.maximum(0.0, unit10(num("SD_Area")) - 1e-4), "derived"),
}

# ---- compare ---------------------------------------------------------------------------
out = [{"Row": r["Row"], "Component Name": r["Component Name"]} for r in rows]
tally = {}
for c, (gen, dp, extra, kind) in cols.items():
    pub = num(c)
    tol = 0.5 * 10.0 ** -dp + extra + 1e-12
    hit = np.abs(pub - gen) <= tol
    tally[c] = (int(hit.sum()), n, kind)
    for i in range(n):
        d = pub[i] - gen[i]
        out[i][f"{c}_published"] = rows[i][c]
        out[i][f"{c}_generated"] = repr(float(gen[i]))
        out[i][f"{c}_diff"] = "0" if d == 0 else f"{d:.2e}"
for i in range(n):
    out[i]["RSD_RT_percent_stream_position"] = f"seed 123, {i}"
    out[i]["RSD_Precursor_Mass_percent_stream_position"] = f"seed 42, {i}"
    out[i]["RSD_Area_percent_stream_position"] = f"seed 2025, {area_pos[i]}"
with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

# ---- re-derive the row -> draw mapping from the values alone -------------------------------
g_win = 5 + 20 * u2025[125:229]
derived = {}
for r in rows:
    m = [125 + j for j in range(104) if abs(g_win[j] - float(r["RSD_Area_percent"])) <= 0.5e-4 + 1e-12]
    if len(m) == 1:
        derived[int(r["Row"])] = m[0]
map_ok = derived == AREA_POS

# ---- derived columns: rounded or unrounded RSD? ---------------------------------------------
sd_rt_rounded_in = np.mean(np.round(mean_rt * num("RSD_RT_percent") / 100, 4) == num("SD_RT"))
sd_rt_unrounded_in = np.mean(np.round(gen_sd_rt, 4) == num("SD_RT"))
sd_m_rounded_in = np.mean(np.round(mean_mass * num("RSD_Precursor_Mass_percent") / 100, 6) == num("SD_Precursor_Mass"))
sd_m_unrounded_in = np.mean(np.round(gen_sd_mass, 6) == num("SD_Precursor_Mass"))

# ---- control: the same windows under other seeds -------------------------------------------
ctrl_area, ctrl_rt = 0, 0
pa, pr = num("RSD_Area_percent")[[int(r["Row"]) in AREA_POS for r in rows]], num("RSD_RT_percent")
for s in range(1, 301):
    if s in (2025, 123, 42):
        continue
    g = 5 + 20 * r_runif(s, 229)[125:229]
    ctrl_area = max(ctrl_area, int(sum(np.any(np.abs(g - v) <= 0.5e-4) for v in pa)))
    ctrl_rt = max(ctrl_rt, int(np.sum(np.abs(15 + 5 * r_runif(s, n) - pr) <= 0.5e-4)))

# ---- report ----------------------------------------------------------------------------------
exact = derived_n = ok_exact = ok_derived = 0
for c, (hit, tot, kind) in tally.items():
    print(f"{c}: {hit} of {tot} cells reproduced" + ("" if kind == "exact" else " (within the rounding of the printed Mean_Area)"))
    if kind == "exact":
        exact += tot
        ok_exact += hit
    else:
        derived_n += tot
        ok_derived += hit
print(f"RSD_Area_percent: the 104 draws at stream positions 125-228 (seed 2025) are each used once; mapping re-derived from the values alone: {'identical' if map_ok else 'DIFFERENT'}")
print(f"SD_RT from the unrounded generated RSD: {sd_rt_unrounded_in * n:.0f} of {n} equal the published value; from the printed (rounded) RSD: {sd_rt_rounded_in * n:.0f} of {n}")
print(f"SD_Precursor_Mass from the unrounded generated RSD: {sd_m_unrounded_in * n:.0f} of {n}; from the printed (rounded) RSD: {sd_m_rounded_in * n:.0f} of {n}")
print(f"control, seeds 1-300 other than 2025, 123 and 42: at most {ctrl_area} of 104 RSD_Area values found in draws 125-228; "
      f"at most {ctrl_rt} of 116 RSD_RT values equal 15 + 5u at stream positions 0-115")
tot_n, tot_ok = exact + derived_n, ok_exact + ok_derived
print(f"\n{tot_ok} of {tot_n} cells reproduced ({ok_exact} of {exact} at the printed precision; "
      f"{ok_derived} of {derived_n} SD_Area cells within the rounding of the printed Mean_Area).")
sys.exit(0 if tot_ok == tot_n and map_ok else 1)

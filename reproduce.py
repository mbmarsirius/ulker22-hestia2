"""Recompute the ULKER22 positional forecasts and exact seasonal rank tests."""
import csv
from collections import Counter
from itertools import permutations, product
from math import log, sqrt
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent
YEARS = range(2018, 2024)
ORDERS = list(permutations(range(6)))  # The observed order comes first.
PRIMARY = ("ASAS-SN_g", 15, 0)


def read(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def residuals(visits, model, beta, axis):
    """Fit one shared slope and two scan intercepts by within-scan centering."""
    shift = ("qG_" if model == "excess" else "G_") + axis + "_mas"
    rows = [(v["scan"], v["q"], v[axis + "_mas"] + beta * v[shift])
            for v in visits]
    train = rows[:8]
    qbar = {s: mean(q for d, q, z in train if d == s) for s in (-1, 1)}
    zbar = {s: mean(z for d, q, z in train if d == s) for s in (-1, 1)}
    slope = 0.0
    if model == "excess":
        xy = sum((q - qbar[d]) * (z - zbar[d]) for d, q, z in train)
        xx = sum((q - qbar[d]) ** 2 for d, q, z in train)
        slope = xy / xx
    return [z - zbar[d] - slope * (q - qbar[d]) for d, q, z in rows[8:]]


def astrometry():
    visits = [{k: float(v) for k, v in row.items()} for row in read("w2_astrometry.csv")]
    check([v["visit"] for v in visits] == list(range(1, 22)), "Unexpected visit order")
    check(sum(v["frames"] for v in visits) == 102, "Unexpected frame count")
    for model, expected in [("excess", (59.8, 269.4)), ("total", (38.8, 573.3))]:
        for beta, label in enumerate(("moving", "stationary")):
            east, north = [residuals(visits, model, beta, a) for a in ("east", "north")]
            rms = sqrt(mean(e * e + n * n for e, n in zip(east, north)))
            print(f"W2 {model:6}  {label:10}  RMS = {rms:.4f} mas")
            check(round(rms, 1) == expected[beta], "RMS mismatch")


def ranks(values):
    """All observed series are untied. Reject ties in any replacement input."""
    ordered = sorted(values)
    check(len(set(ordered)) == len(ordered), "Tied input values require midranks")
    return [ordered.index(v) for v in values]


def score(x, y):
    """Return integer numerator and denominator of untied Spearman rho."""
    n = len(x)
    check(n == len(y) and n >= 2, "Unpaired observations")
    denom = n * (n * n - 1)
    distance = sum((i - j) ** 2 for i, j in zip(ranks(x), ranks(y)))
    return denom - 6 * distance, denom


def rho(x, y):
    num, den = score(x, y)
    return num / den


def changes(levels):
    return [100 * log(b / a) for a, b in zip(levels[::2], levels[1::2])]


def window_grid():
    windows = {}
    for row in read("optical_changes.csv"):
        key = row["series"], int(row["half_width_days"]), int(row["offset_days"])
        windows[key] = [float(row[str(y)]) if row[str(y)] else None for y in YEARS]
    expected = product(("ASAS-SN_g", "ZTF_g", "ZTF_r"), (3, 7, 15, 30), (-30, 0, 30))
    check(set(windows) == set(expected), "Incomplete optical grid")
    return windows


def evaluate(windows, infrared):
    """Count inclusive absolute tails, with optical missingness fixed."""
    results = {}
    for key, optical in windows.items():
        keep = [i for i, value in enumerate(optical) if value is not None]
        if len(keep) < 4:
            continue
        x = [optical[i] for i in keep]
        for band, y in infrared.items():
            # Permute all six labels before restricting to observed years.
            nums = [score(x, [y[order[i]] for i in keep])[0] for order in ORDERS]
            # Each option has its own constant denominator. Compare exact numerators.
            frequencies = Counter(map(abs, nums))
            tails = {k: sum(n for v, n in frequencies.items() if v >= k)
                     for k in frequencies}
            observed = rho(x, [y[i] for i in keep])
            results[key, band] = observed, [tails[abs(v)] for v in nums]
    return results


def seasonal():
    rows = read("seasons.csv")
    dates = [(int(r["year"]), int(r["month"])) for r in rows]
    check(dates == list(product(YEARS, (1, 8))), "Unexpected seasonal order")
    levels = {k: [float(r[k]) for r in rows] for k in ("g_relative", "W1_mJy", "W2_mJy")}
    infrared = {b: changes(levels[b + "_mJy"]) for b in ("W1", "W2")}
    x, y = changes(levels["g_relative"]), infrared["W2"]
    windows = window_grid()
    check(max(abs(a - b) for a, b in zip(x, windows[PRIMARY])) < 1e-8,
          "Primary changes disagree with seasonal levels")
    windows[PRIMARY] = x
    results = evaluate(windows, infrared)
    observed, counts = results[PRIMARY, "W2"]
    minimum = [min(values) for values in zip(*(v for _, v in results.values()))]
    best_adj = sum(m <= minimum[0] for m in minimum)
    primary_adj = sum(m <= counts[0] for m in minimum)
    opposite = sum(a * b < 0 for a, b in zip(x, y))
    level_rho = rho(levels["g_relative"], levels["W2_mJy"])
    rotations = sum(abs(rho(x, y[i:] + y[:i])) >= abs(observed) for i in range(6))
    omit = [rho(x[:i] + x[i + 1:], y[:i] + y[i + 1:]) for i in range(6)]
    fixed = [rho(windows["ASAS-SN_g", h, 0][1:], y[1:]) for h in (15, 3)]

    print("\nYear  Days Jan/Aug    g change   W2 change")
    for i, year in enumerate(YEARS):
        jan, aug = rows[2 * i:2 * i + 2]
        print(f"{year}       {jan['optical_days']:>2}/{aug['optical_days']:>2}"
              f"         {x[i]:+5.2f}      {y[i]:+6.2f}")
    print(f"Levels rho = {level_rho:.6f}    Opposite signs = {opposite}/6")
    print(f"Changes rho = {observed:.6f}    Two-sided tail = {counts[0]}/{len(ORDERS)}")
    print(f"Cyclic tail = {rotations}/6    Leave-one-out rho = {min(omit):.2f} to {max(omit):.2f}")
    print(f"2019-2023 rho for 15 and 3 days = {fixed[0]:+.2f}, {fixed[1]:+.2f}")
    print(f"Eligible choices = {len(results)}/72    Minimum observed tail = {minimum[0]}/720")
    print(f"Adjusted tails    Best = {best_adj}/720    Primary = {primary_adj}/720")
    check((len(results), counts[0], minimum[0], best_adj, primary_adj) ==
          (46, 98, 74, 490, 568), "Permutation counts differ")
    check((round(level_rho, 3), round(observed, 3), opposite, rotations) ==
          (-0.839, -0.714, 5, 2), "Seasonal statistics differ")
    check((min(omit), max(omit), fixed) == (-0.9, -0.5, [-0.7, 0.1]),
          "Sensitivity statistics differ")


if __name__ == "__main__":
    astrometry()
    seasonal()
    print("\nAll checks passed.")

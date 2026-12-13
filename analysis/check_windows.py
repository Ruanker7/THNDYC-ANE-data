"""Reconstruct the sequence windows (output window_means.csv) and the thermocouple comparisons from S1.
Run python check_windows.py data checks [new_readings] in the extracted folder.
"""
import csv
import gzip
from itertools import combinations
from pathlib import Path
from statistics import mean
import sys

data, output = map(Path, sys.argv[1:3])
digitised = Path(sys.argv[3]) if len(sys.argv) > 3 else data
output.mkdir()

def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))

def save(name, values):
    with (output / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=values[0])
        writer.writeheader()
        writer.writerows(values)

def seconds(row):
    return round(3600 * (float(row["nominal_time_h"]) - 12))

readings = rows(digitised / "benchmark_timeseries.csv")
windows = rows(digitised / "stage_benchmark.csv")
summary, groups = [], []
for model in ("B0", "B1"):
    with gzip.open(data / ("hsq" + model[-1] + ".csv.gz"), "rt") as stream:
        history = {float(r["t_s"]): r for r in csv.DictReader(stream)}
    sensors = rows(data / ("sensors" + model[-1]) / "sensor_changes.csv")
    sites = {float(r["t_s"]): r for r in sensors}
    near = ("c_1_0", "c_2_0", "c_3_0", "c_1_315", "c_2_315")
    far = ("c_1_135", "c_2_135", "c_3_135", "c_3_180")
    for stage, bounds in enumerate(windows):
        start, stop = float(bounds["start_h"]), float(bounds["stop_h"])
        points = [r for r in readings if start-1e-7 <= float(r["nominal_time_h"]) <= stop+1e-7]
        p = [r for r in points if r["fission_power_kW"]]
        g = [r for r in points if r["blue_minus_green_C"]]
        power = mean(float(r["fission_power_kW"]) for r in p)
        contrast = mean(float(r["blue_minus_green_C"]) for r in g)
        ep = mean(float(r["fission_power_plot_uncertainty_kW"]) for r in p)
        eg = mean(float(r["blue_minus_green_plot_uncertainty_C"]) for r in g)
        if stage == 0:
            p0, g0, ep0, eg0 = power, contrast, ep, eg
        def change(points, column):
            return mean(float(history[max(0, seconds(r))][column]) -
                        float(history[0][column]) for r in points)
        summary.append(dict(model=model, window=bounds["window"], Np=len(p), Ng=len(g),
             dP_plot_W=1000*(power-p0), dG_plot_K=contrast-g0,
             plot_dP_bound_W=1000*(ep+ep0) if stage else 0.,
             plot_dG_bound_K=eg+eg0 if stage else 0.,
             dP_calc_W=change(p,"P_W"), G_calc_K=change(g,"contrast_K")))
        if not stage:
            continue
        sample = [sites[seconds(r)] for r in g]
        for blue in combinations(near, 2):
            for green in combinations(far, 3):
                def contrast_at(r):
                    return mean(float(r[c]) for c in blue) - mean(float(r[c]) for c in green)
                groups.append(dict(label="hsq"+model[-1], stage=stage, count=len(sample),
                   blue=" ".join(blue), green=" ".join(green),
                   base_difference_K=contrast_at(sites[0]),
                   sampled_change_K=mean(map(contrast_at,sample)),
                   mid_K=mean(float(r["mid_K"]) for r in sample),
                   excludes_poor_contact=int("c_3_180" not in green)))

save("window_means.csv", summary)
save("groups.csv", groups)
print(len(summary), "window rows including baselines and", len(groups), "sensor combinations")

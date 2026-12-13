#!/usr/bin/env python3
"""Read candidate Fig. 16 traces and report their raster-reading bounds."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from statistics import mean

import subprocess, tempfile
import numpy as np
from PIL import Image


DEFAULT_PDF = Path("Poston2020.pdf")
PAGE_INDEX = 20  # PDF page 21, printed journal page S108
IMAGE_SIZE = (3500, 2034)
EXPECTED = {"red": 1, "blue": 2, "green": 3, "warm": None, "platen": 1}
WINDOWS = (
    ("pre_12_baseline", 11.75, 11.95),
    ("single_0_failure", 12.25, 12.45),
    ("single_failure_increased_flow", 12.75, 12.95),
    ("opposed_failures", 13.25, 13.45),
    ("opposed_failures_increased_flow", 13.75, 13.95),
)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def find_gridline(score, guess):
    start = max(0, guess - 20)
    section = score[start : guess + 21]
    peak = section.max()
    # Average the equally strong pixels of a thick gridline.
    return float(start + np.flatnonzero(section == peak).mean()), int(peak)


def calibrate(rgb):
    # Gridlines are neutral grey; the adjacent colored traces and black text are excluded.
    low = rgb.min(axis=2)
    high = rgb.max(axis=2)
    grey = (high - low <= 8) & (low >= 140) & (high <= 245)
    xscore = grey[200:1810, :].sum(axis=0)
    yscore = grey[:, 300:3200].sum(axis=1)
    x_ticks = np.arange(11.5, 14.01, 0.5)
    y_ticks = np.arange(820.0, 794.9, -5.0)
    x_found = [find_gridline(xscore, p) for p in (236, 840, 1445, 2049, 2654, 3259)]
    y_found = [find_gridline(yscore, p) for p in (169, 503, 837, 1171, 1506, 1840)]
    x_pixels = np.array([p for p, _ in x_found])
    y_pixels = np.array([p for p, _ in y_found])
    x_fit = np.polyfit(x_ticks, x_pixels, 1)
    y_fit = np.polyfit(y_ticks, y_pixels, 1)
    x_residual = float(np.max(np.abs(np.polyval(x_fit, x_ticks) - x_pixels)))
    y_residual = float(np.max(np.abs(np.polyval(y_fit, y_ticks) - y_pixels)))
    if x_residual > 6 or y_residual > 6:
        raise ValueError("Grid calibration did not fit the visible ticks; inspect the archived figure.")
    return {
        "x_pixels_per_hour": float(x_fit[0]),
        "x_intercept_px": float(x_fit[1]),
        "y_pixels_per_C": float(y_fit[0]),
        "y_intercept_px": float(y_fit[1]),
        "x_tick_hours": x_ticks.tolist(),
        "x_tick_pixels": x_pixels.tolist(),
        "x_tick_grey_pixel_counts": [n for _, n in x_found],
        "y_tick_C": y_ticks.tolist(),
        "y_tick_pixels": y_pixels.tolist(),
        "y_tick_grey_pixel_counts": [n for _, n in y_found],
        "x_max_fit_residual_px": x_residual,
        "y_max_fit_residual_px": y_residual,
    }


def color_masks(image):
    hsv = np.asarray(image.convert("HSV"))
    h, s = hsv[:, :, 0], hsv[:, :, 1]
    saturated = s >= 90
    rgb = np.asarray(image)
    low, high = rgb.min(axis=2), rgb.max(axis=2)
    return {
        "red": saturated & ((h <= 9) | (h >= 250)),
        "blue": saturated & (h >= 130) & (h <= 175),
        "green": saturated & (h >= 37) & (h <= 103),
        "warm": saturated & (h >= 10) & (h <= 36),
        "platen": (high <= 100) & (high - low <= 15),
    }


def candidates(mask, x, y_start, y_stop):
    pixels = np.flatnonzero(mask[y_start : y_stop + 1, x]) + y_start
    if not len(pixels):
        return []
    groups = np.split(pixels, np.flatnonzero(np.diff(pixels) > 3) + 1)
    return [
        {"y_px": (int(g[0]) + int(g[-1])) / 2, "width_px": int(g[-1] - g[0] + 1)}
        for g in groups
        if len(g) >= 2
    ]


def phase(t):
    if t < 12.0:
        return "pre_12_baseline"
    if t < 12.5:
        return "single_0_failure"
    if t < 13.0:
        return "single_failure_increased_flow"
    if t < 13.5:
        return "opposed_failures"
    if t < 14.0:
        return "opposed_failures_increased_flow"
    return "all_simulators_flow_increase"


def write_csv(path, rows):
    with path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def extract(image, calibration):
    masks = color_masks(image)
    xs = calibration["x_pixels_per_hour"]
    xi = calibration["x_intercept_px"]
    ys = calibration["y_pixels_per_C"]
    yi = calibration["y_intercept_px"]
    y_start = round(ys * 820 + yi)
    y_stop = round(ys * 795 + yi)
    time_uncertainty = (2.5 + calibration["x_max_fit_residual_px"]) / abs(xs)
    calibration_px = 2 + calibration["y_max_fit_residual_px"]
    trace_rows, time_rows = [], []

    for i in range(101):
        nominal_t = 11.5 + i / 40  # 0.025 h, including the pre-12 h interval
        x = round(xs * nominal_t + xi)
        sampled_t = (x - xi) / xs
        found = {
            name: candidates(
                mask, x,
                round(ys * 813 + yi) if name == "platen" else y_start,
                round(ys * 810 + yi) if name == "platen" else y_stop,
            )
            for name, mask in masks.items()
        }
        units = {}
        for name, items in found.items():
            right_axis = name in ("red", "platen")
            scale = abs(1 / ys) * (0.1 if right_axis else 1.0)
            unit = "kW" if name == "red" else "cm" if name == "platen" else "C"
            expected = EXPECTED[name]
            quality = (
                "unidentified_color_group" if expected is None
                else "count_matches" if len(items) == expected else "count_ambiguous"
            )
            converted = []
            for rank, item in enumerate(items, 1):
                temp = (item["y_px"] - yi) / ys
                value = 1.5 + (temp - 795) * 0.1 if right_axis else temp
                reading_px = item["width_px"] / 2 + 2
                converted.append((value, (reading_px + calibration_px) * scale))
                trace_rows.append({
                    "nominal_time_h": nominal_t,
                    "sampled_time_h": sampled_t,
                    "time_uncertainty_h": time_uncertainty,
                    "phase": phase(nominal_t),
                    "color": name,
                    "rank_from_top": rank,
                    "candidate_count": len(items),
                    "expected_count": expected if expected is not None else "",
                    "quality": quality,
                    "x_px": x,
                    "y_px": item["y_px"],
                    "thresholded_stroke_width_px": item["width_px"],
                    "thresholded_stroke_width_unit": item["width_px"] * scale,
                    "reading_uncertainty_unit": reading_px * scale,
                    "calibration_uncertainty_unit": calibration_px * scale,
                    "total_plot_uncertainty_unit": (reading_px + calibration_px) * scale,
                    "value": value,
                    "unit": unit,
                })
            if not items:
                trace_rows.append({
                    "nominal_time_h": nominal_t, "sampled_time_h": sampled_t,
                    "time_uncertainty_h": time_uncertainty, "phase": phase(nominal_t),
                    "color": name, "rank_from_top": "", "candidate_count": 0,
                    "expected_count": expected if expected is not None else "", "quality": quality, "x_px": x,
                    "y_px": "", "thresholded_stroke_width_px": "",
                    "thresholded_stroke_width_unit": "", "reading_uncertainty_unit": "",
                    "calibration_uncertainty_unit": "", "total_plot_uncertainty_unit": "",
                    "value": "", "unit": unit,
                })
            units[name] = converted if expected is not None and len(items) == expected else []

        power = units["red"]
        platen = units["platen"]
        blue, green = units["blue"], units["green"]
        row = {
            "nominal_time_h": nominal_t, "sampled_time_h": sampled_t,
            "time_uncertainty_h": time_uncertainty, "phase": phase(nominal_t),
            "red_candidates": len(found["red"]), "blue_candidates": len(found["blue"]),
            "green_candidates": len(found["green"]), "warm_candidates": len(found["warm"]),
            "platen_candidates": len(found["platen"]),
            "fission_power_kW": power[0][0] if power else "",
            "fission_power_plot_uncertainty_kW": power[0][1] if power else "",
            "relative_platen_height_cm": platen[0][0] if platen else "",
            "platen_height_plot_uncertainty_cm": platen[0][1] if platen else "",
            "blue_mean_C": "", "green_mean_C": "", "blue_minus_green_C": "",
            "blue_minus_green_plot_uncertainty_C": "",
            "pairwise_difference_min_C": "", "pairwise_difference_max_C": "",
            "pairwise_difference_lower_with_plot_uncertainty_C": "",
            "pairwise_difference_upper_with_plot_uncertainty_C": "",
        }
        if blue and green:
            row.update({
                "blue_mean_C": mean(v for v, _ in blue),
                "green_mean_C": mean(v for v, _ in green),
                "blue_minus_green_C": mean(v for v, _ in blue) - mean(v for v, _ in green),
                "blue_minus_green_plot_uncertainty_C": mean(u for _, u in blue) + mean(u for _, u in green),
                "pairwise_difference_min_C": min(v for v, _ in blue) - max(v for v, _ in green),
                "pairwise_difference_max_C": max(v for v, _ in blue) - min(v for v, _ in green),
                "pairwise_difference_lower_with_plot_uncertainty_C": min(v - u for v, u in blue) - max(v + u for v, u in green),
                "pairwise_difference_upper_with_plot_uncertainty_C": max(v + u for v, u in blue) - min(v - u for v, u in green),
            })
        time_rows.append(row)
    return trace_rows, time_rows


def summarize(time_rows):
    summaries = []
    for name, start, stop in WINDOWS:
        selected = [r for r in time_rows if start - 1e-8 <= r["nominal_time_h"] <= stop + 1e-8]
        powers = [r for r in selected if r["fission_power_kW"] != ""]
        platens = [r for r in selected if r["relative_platen_height_cm"] != ""]
        differences = [r for r in selected if r["blue_minus_green_C"] != ""]
        avg = lambda rows, key: mean(r[key] for r in rows) if rows else ""
        summaries.append({
            "window": name, "start_h": start, "stop_h": stop,
            "sample_count": len(selected), "power_count": len(powers), "platen_count": len(platens),
            "temperature_difference_count": len(differences),
            "fission_power_mean_kW": avg(powers, "fission_power_kW"),
            "fission_power_sample_min_kW": min((r["fission_power_kW"] for r in powers), default=""),
            "fission_power_sample_max_kW": max((r["fission_power_kW"] for r in powers), default=""),
            "power_mean_plot_uncertainty_kW": avg(powers, "fission_power_plot_uncertainty_kW"),
            "relative_platen_height_mean_cm": avg(platens, "relative_platen_height_cm"),
            "platen_mean_plot_uncertainty_cm": avg(platens, "platen_height_plot_uncertainty_cm"),
            "blue_mean_C": avg(differences, "blue_mean_C"),
            "green_mean_C": avg(differences, "green_mean_C"),
            "blue_minus_green_mean_C": avg(differences, "blue_minus_green_C"),
            "blue_minus_green_sample_min_C": min((r["blue_minus_green_C"] for r in differences), default=""),
            "blue_minus_green_sample_max_C": max((r["blue_minus_green_C"] for r in differences), default=""),
            "temperature_difference_mean_plot_uncertainty_C": avg(differences, "blue_minus_green_plot_uncertainty_C"),
            "pairwise_difference_min_mean_C": avg(differences, "pairwise_difference_min_C"),
            "pairwise_difference_max_mean_C": avg(differences, "pairwise_difference_max_C"),
        })
    baseline = summaries[0]
    for row in summaries:
        for metric, uncertainty, prefix in (
            ("fission_power_mean_kW", "power_mean_plot_uncertainty_kW", "power"),
            ("blue_minus_green_mean_C", "temperature_difference_mean_plot_uncertainty_C", "temperature_difference"),
        ):
            available = row[metric] != "" and baseline[metric] != ""
            row[f"{prefix}_change_from_pre_12"] = row[metric] - baseline[metric] if available else ""
            row[f"{prefix}_change_plot_uncertainty"] = (
                0.0 if row is baseline and available
                else row[uncertainty] + baseline[uncertainty] if available else ""
            )
    return summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", type=Path, default=DEFAULT_PDF)
    parser.add_argument("--out", type=Path, required=True, help="fresh server output directory")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tempdir:
        prefix=Path(tempdir)/'plot'
        page=str(PAGE_INDEX+1)
        subprocess.run(['pdfimages','-f',page,'-l',page,'-j',str(args.pdf),str(prefix)],check=True)
        embedded=(prefix.parent/'plot-000.jpg').read_bytes()
        assert Image.open(io.BytesIO(embedded)).size == IMAGE_SIZE
    image = Image.open(io.BytesIO(embedded)).convert("RGB")
    calibration = calibrate(np.asarray(image))
    trace_rows, time_rows = extract(image, calibration)
    summary = summarize(time_rows)
    provenance = {
        "citation": "Poston et al., Nuclear Technology 206 sup1 (2020), S89-S117; doi:10.1080/00295450.2020.1730673",
        "figure": "Fig. 16, printed page S108, PDF page 21",
        "pdf": str(args.pdf.resolve()), "pdf_sha256": sha256(args.pdf),
        "script_sha256": sha256(Path(__file__).resolve()),
        "image_on_page": 0, "image_size_px": list(IMAGE_SIZE),
        "image_sha256": hashlib.sha256(embedded).hexdigest(),
        "calibration": calibration,
        "expected_candidates": EXPECTED,
        "uncertainty": "Thresholded stroke half-width + 2 pixels reading + (2 pixels + maximum tick-fit residual) calibration; conservative plot-reading bounds, not measurement uncertainty.",
        "sensor_identity": "Color groups only; rank is top-to-bottom within each column, not a thermocouple ID.",
    }
    args.out.mkdir(parents=True, exist_ok=True)
    write_csv(args.out / "trace_candidates.csv", trace_rows)
    write_csv(args.out / "benchmark_timeseries.csv", time_rows)
    write_csv(args.out / "stage_benchmark.csv", summary)
    with (args.out / "provenance.json").open("x", encoding="utf-8") as handle:
        json.dump(provenance, handle, indent=2)
        handle.write("\n")
    print(f"Wrote candidate traces, time series, stage summary, and provenance to {args.out}")


if __name__ == "__main__":
    main()

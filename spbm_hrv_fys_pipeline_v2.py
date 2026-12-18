"""
sPBM pilot HRV analysis from PhyLo/AmbuPhy .fys ECG files - v2

What this version changes vs the first script
--------------------------------------------
- Fewer plots by default.
- Easier titles and axis labels for non-HRV readers.
- Uses raw values and baseline-change plots appropriately:
    * HR: delta bpm
    * RMSSD/SDNN: delta ms
    * ln HF: delta natural-log HF power
    * LF/HF: raw ratio + delta ratio, not percent change
    * LFnu/HFnu: percentage-point change, not percent change
- Titles automatically say "Participant ..." when only one file is processed
  and "Group ..." when multiple files are processed.
- Creates a short plain-language interpretation text file for each participant
  and for the group.
- Shows individual participant traces plus group mean when n > 1.

Default protocol
----------------
0-5 min      baseline
5-15 min     exposure, split into 5-min bins
15-30 min    rest/washout, split into 5-min bins

Install
-------
pip install numpy pandas scipy matplotlib

Run
---
python spbm_hrv_fys_pipeline_v2.py

Main outputs
------------
Per participant folder:
- 01_qc_rpeaks_first60s.png
- 02_core_hrv_raw_values.png
- 03_core_hrv_change_from_baseline.png
- hrv_metrics_by_bin.csv
- hrv_interpretation.txt

Main output folder:
- ALL_hrv_metrics_by_bin.csv
- GROUP_core_hrv_raw_values.png
- GROUP_core_hrv_change_from_baseline.png
- GROUP_hrv_interpretation.txt

Optional full technical exports:
- rr_intervals.csv and ALL_rr_intervals.csv are saved because they are useful
  for checking artifacts/reprocessing, but you usually do not need them for
  reporting.
"""

from __future__ import annotations

from pathlib import Path
import re
import warnings
import textwrap

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import signal, interpolate

import tkinter as tk
from tkinter import filedialog


# ============================================================
# Settings
# ============================================================

# ECG/R-peak detection settings
ECG_BANDPASS_HZ = (5.0, 20.0)   # QRS-focused filter for R-peak detection
MA_WINDOW_SEC = 0.150           # moving average window for QRS energy envelope
REFINE_WINDOW_SEC = 0.080       # refine each envelope peak to local ECG max(abs)
MIN_RR_MS = 300                 # 200 bpm upper limit
MAX_RR_MS = 2000                # 30 bpm lower limit
LOCAL_RR_DEVIATION = 0.20       # reject RR intervals >20% away from rolling median

# Frequency-domain HRV settings
INTERP_FS = 4.0                 # interpolation rate for frequency-domain HRV
MIN_BIN_SECONDS = 120           # minimum usable bin length
VLF_BAND = (0.0033, 0.04)
LF_BAND = (0.04, 0.15)
HF_BAND = (0.15, 0.40)
EPS = 1e-12

# Output controls
SAVE_EXTRA_SINGLE_METRIC_PLOTS = False
SAVE_RR_INTERVALS = True

# Metrics shown in the main reader-friendly figures.
# Primary metrics for thesis/report figures.
# These are the main descriptive HRV markers.
PRIMARY_CHANGE_METRICS = [
    "mean_hr_bpm",
    "rmssd_ms",
    "sdnn_ms",
    "ln_hf",
]

# Raw values can still include all core metrics for checking.
RAW_METRICS = [
    "mean_hr_bpm",
    "rmssd_ms",
    "sdnn_ms",
    "ln_hf",
    "lf_hf",
    "hf_nu",
    "lf_nu",
]

# Supplementary/exploratory metrics.
# These are useful, but should not dominate the main thesis figure.
SUPPLEMENTARY_CHANGE_METRICS = [
    "lf_hf",
    "hf_nu",
    "lf_nu",
]

# Keep this for compatibility with the rest of the script.
CHANGE_METRICS = PRIMARY_CHANGE_METRICS + SUPPLEMENTARY_CHANGE_METRICS

METRIC_LABELS_RAW = {
    "mean_hr_bpm": "Heart rate (beats/min)",
    "rmssd_ms": "RMSSD: short-term/vagal HRV (ms)",
    "sdnn_ms": "SDNN: overall HRV (ms)",
    "ln_hf": "ln HF power: vagal-frequency HRV",
    "lf_hf": "LF/HF ratio",
    "hf_nu": "HFnu: relative vagal contribution (%)",
    "lf_nu": "LFnu: relative LF contribution (%)",
}

METRIC_LABELS_DELTA = {
    "mean_hr_bpm": "Change in heart rate (beats/min)",
    "rmssd_ms": "Change in RMSSD (ms)",
    "sdnn_ms": "Change in SDNN (ms)",
    "ln_hf": "Change in ln HF power",
    "lf_hf": "Change in LF/HF ratio",
    "hf_nu": "Change in HFnu (percentage points)",
    "lf_nu": "Change in LFnu (percentage points)",
}

METRIC_PLAIN_NAMES = {
    "mean_hr_bpm": "heart rate",
    "rmssd_ms": "RMSSD",
    "sdnn_ms": "SDNN",
    "ln_hf": "ln HF power",
    "lf_hf": "LF/HF ratio",
    "hf_nu": "HF normalized units",
    "lf_nu": "LF normalized units",
}


# ============================================================
# User input helpers
# ============================================================

def ask_float_minutes(prompt: str, default: float, allow_zero: bool = False) -> float:
    while True:
        value = input(f"{prompt} [{default}]: ").strip()
        if value == "":
            return float(default)
        try:
            x = float(value)
            if allow_zero:
                if x < 0:
                    print("Please enter zero or a positive number.")
                    continue
            else:
                if x <= 0:
                    print("Please enter a positive number.")
                    continue
            return x
        except ValueError:
            print("Please enter a number, e.g., 0, 5, 10, or 15.")


def ask_session_timing() -> dict:
    print("\nSession timing setup")
    print("--------------------")
    print("Use minutes. Press Enter to accept the default.")

    offset_min = ask_float_minutes(
        "Analysis start offset in minutes; use 0 normally, or 2-3 if early recording is noisy",
        default=0,
        allow_zero=True,
    )
    baseline_min = ask_float_minutes("Baseline duration in minutes", default=5)
    exposure_min = ask_float_minutes("Exposure duration in minutes", default=10)
    rest_min = ask_float_minutes("Rest/washout duration in minutes", default=15)
    bin_min = ask_float_minutes("Bin size in minutes", default=5)

    timing = {
        "offset_min": offset_min,
        "baseline_min": baseline_min,
        "exposure_min": exposure_min,
        "rest_min": rest_min,
        "bin_min": bin_min,
        "offset_sec": offset_min * 60,
        "baseline_sec": baseline_min * 60,
        "exposure_sec": exposure_min * 60,
        "rest_sec": rest_min * 60,
        "bin_sec": bin_min * 60,
    }

    print("\nUsing timing:")
    print(f"Offset: {offset_min} min")
    print(f"Baseline: {baseline_min} min")
    print(f"Exposure: {exposure_min} min")
    print(f"Rest/washout: {rest_min} min")
    print(f"Bin size: {bin_min} min")
    return timing


def select_files_and_output_folder(timing: dict) -> tuple[list[Path], Path]:
    root = tk.Tk()
    root.withdraw()
    root.attributes("-topmost", True)

    paths = filedialog.askopenfilenames(
        title="Select one or more HRV .fys files",
        filetypes=[("FYS files", "*.fys"), ("All files", "*.*")],
    )

    root.destroy()

    if not paths:
        raise FileNotFoundError("No .fys files selected.")

    files = [Path(p) for p in paths]
    parent = files[0].parent

    label = (
        f"hrv_outputs_v2_{int(timing['baseline_min'])}minBaseline_"
        f"{int(timing['exposure_min'])}minExposure_"
        f"{int(timing['rest_min'])}minRest_"
        f"{int(timing['bin_min'])}minBins_"
        f"{int(timing['offset_min'])}minOffset"
    )
    out_dir = parent / label
    out_dir.mkdir(parents=True, exist_ok=True)

    print("\nSelected files:")
    for f in files:
        print(f"- {f}")
    print("\nOutput folder:")
    print(out_dir)

    return files, out_dir


# ============================================================
# FYS loading
# ============================================================

def parse_sample_frequency(header_line: str, default: float = 512.0) -> float:
    match = re.search(r"Sample frequency\s*=\s*([0-9.]+)\s*Hz", header_line, flags=re.I)
    if match:
        return float(match.group(1))
    return float(default)


def parse_column_names(header_line: str) -> list[str]:
    if "Columns:" not in header_line:
        return ["SampleNBR", "TimeStamp", "ECG", "MARKER", "SAW"]

    part = header_line.split("Columns:", 1)[1].strip()
    cols = part.split()

    safe = []
    for c in cols:
        c = c.strip()
        c = c.replace("(mV)", "_mV").replace("(-)", "")
        c = c.replace("/", "_")
        safe.append(c)

    return safe


def read_fys(path: Path) -> tuple[pd.DataFrame, float, str]:
    with path.open("r", errors="ignore") as f:
        header = f.readline().strip()

    fs = parse_sample_frequency(header)
    cols = parse_column_names(header)

    df = pd.read_csv(
        path,
        sep=r"\s+",
        skiprows=1,
        names=cols,
        engine="python",
    )

    ecg_candidates = [c for c in df.columns if "ECG" in c.upper()]
    if not ecg_candidates:
        raise ValueError(f"No ECG column found in {path.name}. Columns were: {list(df.columns)}")

    ecg_col = ecg_candidates[0]

    df = df.dropna(subset=[ecg_col]).reset_index(drop=True)
    df["time_sec"] = np.arange(len(df), dtype=float) / fs

    return df, fs, ecg_col


# ============================================================
# R-peak detection and cleaning
# ============================================================

def butter_bandpass_filter(x: np.ndarray, fs: float, low: float, high: float, order: int = 3) -> np.ndarray:
    nyq = fs / 2
    high = min(high, nyq * 0.95)
    sos = signal.butter(order, [low, high], btype="bandpass", fs=fs, output="sos")
    return signal.sosfiltfilt(sos, x)


def detect_r_peaks(ecg_mv: np.ndarray, fs: float) -> dict:
    """
    QRS detection using a Pan-Tompkins-like energy envelope.
    Returns R-peak sample indices and intermediate signals for quality plots.
    """
    x = np.asarray(ecg_mv, dtype=float)
    x = x - np.nanmedian(x)
    x = np.nan_to_num(x)

    filtered = butter_bandpass_filter(x, fs, ECG_BANDPASS_HZ[0], ECG_BANDPASS_HZ[1])

    deriv = np.diff(filtered, prepend=filtered[0])
    squared = deriv ** 2
    ma_n = max(1, int(round(MA_WINDOW_SEC * fs)))
    kernel = np.ones(ma_n) / ma_n
    envelope = np.convolve(squared, kernel, mode="same")

    threshold = np.percentile(envelope, 75) + 0.25 * (
        np.percentile(envelope, 95) - np.percentile(envelope, 75)
    )
    min_distance = int(round((MIN_RR_MS / 1000) * fs))

    envelope_peaks, _ = signal.find_peaks(
        envelope,
        height=threshold,
        distance=min_distance,
    )

    refine = int(round(REFINE_WINDOW_SEC * fs))
    refined = []
    abs_filtered = np.abs(filtered)

    for p in envelope_peaks:
        lo = max(0, p - refine)
        hi = min(len(filtered), p + refine + 1)
        if hi <= lo:
            continue
        refined.append(lo + int(np.argmax(abs_filtered[lo:hi])))

    if len(refined) == 0:
        peaks = np.array([], dtype=int)
    else:
        peaks = np.array(sorted(set(refined)), dtype=int)

    if len(peaks) > 1:
        keep = [peaks[0]]
        for p in peaks[1:]:
            if p - keep[-1] >= min_distance:
                keep.append(p)
            else:
                if abs_filtered[p] > abs_filtered[keep[-1]]:
                    keep[-1] = p
        peaks = np.array(keep, dtype=int)

    return {
        "peaks": peaks,
        "filtered": filtered,
        "envelope": envelope,
        "threshold": threshold,
    }


def make_rr_table(peaks: np.ndarray, fs: float) -> pd.DataFrame:
    if len(peaks) < 2:
        return pd.DataFrame(columns=["r_sample", "r_time_sec", "rr_ms", "valid_rr"])

    r_time = peaks / fs
    rr_ms = np.diff(r_time) * 1000

    rr = pd.DataFrame({
        "r_sample": peaks[1:],
        "r_time_sec": r_time[1:],
        "rr_ms": rr_ms,
    })

    valid = (rr["rr_ms"] >= MIN_RR_MS) & (rr["rr_ms"] <= MAX_RR_MS)

    rolling_med = rr["rr_ms"].rolling(window=11, center=True, min_periods=3).median()
    rolling_med = rolling_med.fillna(rr["rr_ms"].median())
    local_dev = np.abs(rr["rr_ms"] - rolling_med) / rolling_med
    valid = valid & (local_dev <= LOCAL_RR_DEVIATION)

    rr["valid_rr"] = valid.astype(bool)
    rr["artifact_reason"] = np.where(rr["valid_rr"], "", "implausible_or_local_deviation")

    return rr


# ============================================================
# Segmentation
# ============================================================

def make_time_bins(duration_sec: float, timing: dict) -> pd.DataFrame:
    offset = timing["offset_sec"]

    baseline_start = offset
    baseline_end = min(offset + timing["baseline_sec"], duration_sec)

    exposure_start = baseline_end
    exposure_end = min(exposure_start + timing["exposure_sec"], duration_sec)

    rest_start = exposure_end
    rest_end = min(rest_start + timing["rest_sec"], duration_sec)

    bin_sec = timing["bin_sec"]
    rows = []

    i = 0
    start = baseline_start
    while start < baseline_end:
        end = min(start + bin_sec, baseline_end)
        rows.append({
            "segment": "baseline",
            "condition": "baseline",
            "bin": f"B{i}_baseline",
            "reader_bin": f"Baseline {i+1}" if i > 0 else "Baseline",
            "start_sec": start,
            "end_sec": end,
        })
        i += 1
        start += bin_sec

    i = 1
    start = exposure_start
    while start < exposure_end:
        end = min(start + bin_sec, exposure_end)
        smin = int(round((start - exposure_start) / 60))
        emin = int(round((end - exposure_start) / 60))
        rows.append({
            "segment": "exposure",
            "condition": "PBM",
            "bin": f"E{i}_exposure_{smin}_{emin}",
            "reader_bin": f"Exposure {smin}-{emin} min",
            "start_sec": start,
            "end_sec": end,
        })
        i += 1
        start += bin_sec

    i = 1
    start = rest_start
    while start < rest_end:
        end = min(start + bin_sec, rest_end)
        smin = int(round((start - rest_start) / 60))
        emin = int(round((end - rest_start) / 60))
        rows.append({
            "segment": "post_rest",
            "condition": "rest",
            "bin": f"R{i}_rest_{smin}_{emin}",
            "reader_bin": f"Rest {smin}-{emin} min",
            "start_sec": start,
            "end_sec": end,
        })
        i += 1
        start += bin_sec

    bins = pd.DataFrame(rows)
    bins["duration_sec"] = bins["end_sec"] - bins["start_sec"]
    bins = bins[bins["duration_sec"] >= MIN_BIN_SECONDS].reset_index(drop=True)
    return bins


# ============================================================
# HRV metrics
# ============================================================

def _band_power(freqs: np.ndarray, pxx: np.ndarray, band: tuple[float, float]) -> float:
    mask = (freqs >= band[0]) & (freqs < band[1])
    if mask.sum() < 2:
        return np.nan
    return float(np.trapz(pxx[mask], freqs[mask]))


def frequency_domain_metrics(rr_bin: pd.DataFrame) -> dict:
    empty = {
        "vlf_ms2": np.nan,
        "lf_ms2": np.nan,
        "hf_ms2": np.nan,
        "lf_hf": np.nan,
        "lf_nu": np.nan,
        "hf_nu": np.nan,
        "ln_hf": np.nan,
    }

    valid = rr_bin[rr_bin["valid_rr"]].copy()
    if len(valid) < 20:
        return empty

    t = valid["r_time_sec"].to_numpy()
    rr_ms = valid["rr_ms"].to_numpy()

    order = np.argsort(t)
    t = t[order]
    rr_ms = rr_ms[order]

    if (t[-1] - t[0]) < MIN_BIN_SECONDS:
        return empty

    t_new = np.arange(t[0], t[-1], 1.0 / INTERP_FS)
    if len(t_new) < 16:
        return empty

    kind = "cubic" if len(t) >= 4 else "linear"
    f = interpolate.interp1d(t, rr_ms, kind=kind, bounds_error=False, fill_value="extrapolate")
    tach = f(t_new)
    tach = signal.detrend(tach)

    nperseg = min(len(tach), 256)
    freqs, pxx = signal.welch(tach, fs=INTERP_FS, nperseg=nperseg, noverlap=nperseg // 2)

    vlf = _band_power(freqs, pxx, VLF_BAND)
    lf = _band_power(freqs, pxx, LF_BAND)
    hf = _band_power(freqs, pxx, HF_BAND)

    denom = lf + hf
    lf_nu = 100 * lf / denom if np.isfinite(denom) and denom > 0 else np.nan
    hf_nu = 100 * hf / denom if np.isfinite(denom) and denom > 0 else np.nan
    lf_hf = lf / hf if np.isfinite(hf) and hf > 0 else np.nan
    ln_hf = np.log(hf) if np.isfinite(hf) and hf > 0 else np.nan

    return {
        "vlf_ms2": vlf,
        "lf_ms2": lf,
        "hf_ms2": hf,
        "lf_hf": lf_hf,
        "lf_nu": lf_nu,
        "hf_nu": hf_nu,
        "ln_hf": ln_hf,
    }


def time_domain_metrics(rr_bin: pd.DataFrame) -> dict:
    total_rr = len(rr_bin)
    valid = rr_bin[rr_bin["valid_rr"]]
    nn = valid["rr_ms"].to_numpy(dtype=float)

    if len(nn) < 3:
        return {
            "n_rr_total": total_rr,
            "n_nn_valid": len(nn),
            "artifact_pct": np.nan if total_rr == 0 else 100 * (1 - len(nn) / total_rr),
            "mean_hr_bpm": np.nan,
            "median_hr_bpm": np.nan,
            "mean_nn_ms": np.nan,
            "median_nn_ms": np.nan,
            "sdnn_ms": np.nan,
            "rmssd_ms": np.nan,
            "pnn50_pct": np.nan,
            "sd1_ms": np.nan,
            "sd2_ms": np.nan,
            "sd2_sd1": np.nan,
        }

    diff_nn = np.diff(nn)
    mean_nn = float(np.mean(nn))
    median_nn = float(np.median(nn))
    sdnn = float(np.std(nn, ddof=1)) if len(nn) > 1 else np.nan
    rmssd = float(np.sqrt(np.mean(diff_nn ** 2))) if len(diff_nn) > 0 else np.nan
    pnn50 = float(100 * np.mean(np.abs(diff_nn) > 50)) if len(diff_nn) > 0 else np.nan
    sd1 = rmssd / np.sqrt(2) if np.isfinite(rmssd) else np.nan

    sd2_term = 2 * sdnn ** 2 - 0.5 * rmssd ** 2 if np.isfinite(sdnn) and np.isfinite(rmssd) else np.nan
    sd2 = float(np.sqrt(sd2_term)) if np.isfinite(sd2_term) and sd2_term > 0 else np.nan
    sd2_sd1 = sd2 / sd1 if np.isfinite(sd2) and np.isfinite(sd1) and sd1 > 0 else np.nan

    return {
        "n_rr_total": total_rr,
        "n_nn_valid": len(nn),
        "artifact_pct": 100 * (1 - len(nn) / total_rr) if total_rr > 0 else np.nan,
        "mean_hr_bpm": 60000 / mean_nn if mean_nn > 0 else np.nan,
        "median_hr_bpm": 60000 / median_nn if median_nn > 0 else np.nan,
        "mean_nn_ms": mean_nn,
        "median_nn_ms": median_nn,
        "sdnn_ms": sdnn,
        "rmssd_ms": rmssd,
        "pnn50_pct": pnn50,
        "sd1_ms": sd1,
        "sd2_ms": sd2,
        "sd2_sd1": sd2_sd1,
    }


def compute_bin_metrics(rr: pd.DataFrame, bins: pd.DataFrame, participant: str) -> pd.DataFrame:
    rows = []

    for _, b in bins.iterrows():
        rr_bin = rr[(rr["r_time_sec"] >= b.start_sec) & (rr["r_time_sec"] < b.end_sec)].copy()
        row = {
            "participant": participant,
            "segment": b.segment,
            "condition": b.condition,
            "bin": b.bin,
            "reader_bin": b.reader_bin,
            "start_sec": b.start_sec,
            "end_sec": b.end_sec,
            "duration_sec": b.duration_sec,
        }
        row.update(time_domain_metrics(rr_bin))
        row.update(frequency_domain_metrics(rr_bin))
        rows.append(row)

    out = pd.DataFrame(rows)

    baseline = out[out["segment"] == "baseline"]
    if len(baseline) > 0:
        base = baseline.iloc[0]
        for metric in [
            "mean_hr_bpm", "mean_nn_ms", "sdnn_ms", "rmssd_ms", "pnn50_pct",
            "lf_ms2", "hf_ms2", "lf_hf", "lf_nu", "hf_nu", "ln_hf",
            "sd1_ms", "sd2_ms", "sd2_sd1",
        ]:
            if metric in out.columns:
                out[f"delta_{metric}"] = out[metric] - base[metric]
                if metric not in ["ln_hf", "lf_hf", "lf_nu", "hf_nu"]:
                    out[f"pct_change_{metric}"] = 100 * (out[metric] - base[metric]) / (base[metric] + EPS)

        # Friendly aliases for frequency-domain normalized units:
        # these are percentage-point differences, not percent changes.
        out["pp_change_hf_nu"] = out["hf_nu"] - base["hf_nu"]
        out["pp_change_lf_nu"] = out["lf_nu"] - base["lf_nu"]

    return out


# ============================================================
# Plotting
# ============================================================

def get_phase_spans(metrics: pd.DataFrame) -> list[tuple[float, float, str]]:
    """
    Return x-axis spans for baseline, exposure, and rest/washout shading.

    Uses +/- 0.5 around bin positions so adjacent phase backgrounds touch
    without leaving white vertical gaps.
    """
    spans = []

    for segment, label in [
        ("baseline", "Baseline"),
        ("exposure", "Exposure"),
        ("post_rest", "Rest/washout"),
    ]:
        sub = metrics[metrics["segment"] == segment]
        if len(sub) == 0:
            continue

        x0 = sub.index.min() - 0.5
        x1 = sub.index.max() + 0.5

        spans.append((x0, x1, label))

    return spans


def add_phase_background(ax, metrics: pd.DataFrame) -> None:
    """
    Add light background shading for baseline, exposure, and rest/washout phases.
    """
    for x0, x1, label in get_phase_spans(metrics):
        ax.axvspan(x0, x1, alpha=0.07)


def format_bin_axis(ax, labels: list[str]) -> None:
    ax.set_xticks(np.arange(len(labels)))
    ax.set_xticklabels(labels, rotation=35, ha="right")
    ax.set_xlabel("Session period")
    ax.tick_params(axis="x", which="both", labelbottom=True)


def plot_qc_ecg(
    df: pd.DataFrame,
    ecg_col: str,
    fs: float,
    det: dict,
    out_path: Path,
    seconds: float = 60,
) -> None:
    n = min(len(df), int(round(seconds * fs)))
    t = df["time_sec"].to_numpy()[:n]
    ecg = df[ecg_col].to_numpy()[:n]
    filtered = det["filtered"][:n]
    peaks = det["peaks"]
    peaks = peaks[peaks < n]

    fig, axes = plt.subplots(2, 1, figsize=(14, 7), sharex=True)

    axes[0].plot(t, ecg, linewidth=0.8)
    axes[0].scatter(peaks / fs, df[ecg_col].to_numpy()[peaks], s=20)
    axes[0].set_title("ECG quality check: detected heartbeats in the first 60 seconds")
    axes[0].set_ylabel("Raw ECG (mV)")

    axes[1].plot(t, filtered, linewidth=0.8)
    axes[1].scatter(peaks / fs, det["filtered"][peaks], s=20)
    axes[1].set_title("Filtered ECG used for heartbeat detection")
    axes[1].set_ylabel("Filtered ECG")
    axes[1].set_xlabel("Time from recording start (seconds)")

    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


def plot_core_raw_values(metrics: pd.DataFrame, title: str, out_path: Path) -> None:
    labels = metrics["reader_bin"].tolist()
    x = np.arange(len(metrics))

    fig, axes = plt.subplots(4, 2, figsize=(16, 15), sharex=True)
    axes = axes.flatten()

    for i, metric in enumerate(RAW_METRICS):
        ax = axes[i]
        add_phase_background(ax, metrics)
        ax.plot(x, metrics[metric], marker="o")
        ax.set_title(METRIC_LABELS_RAW[metric])
        ax.set_ylabel(METRIC_LABELS_RAW[metric])
        ax.grid(True, axis="y", alpha=0.25)

    axes[-1].axis("off")
    for ax in axes[:-1]:
        format_bin_axis(ax, labels)

    fig.suptitle(title, fontsize=16)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


def get_change_series(metrics: pd.DataFrame, metric: str) -> pd.Series:
    if metric == "hf_nu":
        return metrics["pp_change_hf_nu"]
    if metric == "lf_nu":
        return metrics["pp_change_lf_nu"]
    return metrics[f"delta_{metric}"]


def plot_core_change_values(metrics: pd.DataFrame, title: str, out_path: Path) -> None:
    labels = metrics["reader_bin"].tolist()
    x = np.arange(len(metrics))

    fig, axes = plt.subplots(4, 2, figsize=(16, 15), sharex=True)
    axes = axes.flatten()

    for i, metric in enumerate(CHANGE_METRICS):
        ax = axes[i]
        add_phase_background(ax, metrics)
        y = get_change_series(metrics, metric)
        ax.plot(x, y, marker="o")
        ax.axhline(0, linestyle="--", linewidth=1)
        ax.set_title(METRIC_LABELS_DELTA[metric])
        ax.set_ylabel(METRIC_LABELS_DELTA[metric])
        ax.grid(True, axis="y", alpha=0.25)

    axes[-1].axis("off")
    for ax in axes[:-1]:
        format_bin_axis(ax, labels)

    fig.suptitle(title, fontsize=16)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


def plot_primary_change_values(metrics: pd.DataFrame, title: str, out_path: Path) -> None:
    """
    Main thesis/report figure:
    4-panel change-from-baseline plot using primary HRV markers only.

    Panels:
    - Heart rate
    - RMSSD
    - SDNN
    - ln HF
    """
    labels = metrics["reader_bin"].tolist()
    x = np.arange(len(metrics))

    fig, axes = plt.subplots(2, 2, figsize=(13, 9), sharex=True)
    axes = axes.flatten()

    for i, metric in enumerate(PRIMARY_CHANGE_METRICS):
        ax = axes[i]
        add_phase_background(ax, metrics)

        y = get_change_series(metrics, metric)
        ax.plot(x, y, marker="o")
        ax.axhline(0, linestyle="--", linewidth=1)

        ax.set_title(METRIC_LABELS_DELTA[metric])
        ax.set_ylabel(METRIC_LABELS_DELTA[metric])
        ax.grid(True, axis="y", alpha=0.25)

        # Force x-axis labels on every panel.
        format_bin_axis(ax, labels)

    fig.suptitle(title, fontsize=16)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_supplementary_change_values(metrics: pd.DataFrame, title: str, out_path: Path) -> None:
    """
    Supplementary/exploratory HRV change figure:
    LF/HF, HFnu, LFnu.
    """
    labels = metrics["reader_bin"].tolist()
    x = np.arange(len(metrics))

    fig, axes = plt.subplots(3, 1, figsize=(12, 10), sharex=True)

    for i, metric in enumerate(SUPPLEMENTARY_CHANGE_METRICS):
        ax = axes[i]
        add_phase_background(ax, metrics)

        y = get_change_series(metrics, metric)
        ax.plot(x, y, marker="o")
        ax.axhline(0, linestyle="--", linewidth=1)

        ax.set_title(METRIC_LABELS_DELTA[metric])
        ax.set_ylabel(METRIC_LABELS_DELTA[metric])
        ax.grid(True, axis="y", alpha=0.25)

        # Force x-axis labels on every panel.
        format_bin_axis(ax, labels)

    fig.suptitle(title, fontsize=16)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_single_metric_change(metrics: pd.DataFrame, metric: str, out_path: Path) -> None:
    labels = metrics["reader_bin"].tolist()
    x = np.arange(len(metrics))
    y = get_change_series(metrics, metric)

    fig, ax = plt.subplots(figsize=(12, 6))
    add_phase_background(ax, metrics)
    ax.plot(x, y, marker="o")
    ax.axhline(0, linestyle="--", linewidth=1)
    format_bin_axis(ax, labels)
    ax.set_title(METRIC_LABELS_DELTA[metric])
    ax.set_ylabel(METRIC_LABELS_DELTA[metric])
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


def plot_group_metric_grid(all_metrics: pd.DataFrame, title: str, out_path: Path, mode: str) -> None:
    """
    mode = "raw" or "change"
    Shows individual participant traces plus group mean.
    If n=1, it still works but title should be participant-specific.
    """
    bin_order = list(dict.fromkeys(all_metrics["bin"].tolist()))
    reader_labels = (
        all_metrics.drop_duplicates("bin")
        .set_index("bin")
        .reindex(bin_order)["reader_bin"]
        .tolist()
    )
    x = np.arange(len(bin_order))

    fig, axes = plt.subplots(4, 2, figsize=(16, 15), sharex=True)
    axes = axes.flatten()

    metrics_to_plot = RAW_METRICS if mode == "raw" else CHANGE_METRICS

    for i, metric in enumerate(metrics_to_plot):
        ax = axes[i]

        if mode == "raw":
            ycol = metric
            ylabel = METRIC_LABELS_RAW[metric]
        else:
            if metric == "hf_nu":
                ycol = "pp_change_hf_nu"
            elif metric == "lf_nu":
                ycol = "pp_change_lf_nu"
            else:
                ycol = f"delta_{metric}"
            ylabel = METRIC_LABELS_DELTA[metric]

        # Individual traces
        for participant, sub in all_metrics.groupby("participant"):
            sub = sub.set_index("bin").reindex(bin_order)
            ax.plot(x, sub[ycol].to_numpy(), marker="o", alpha=0.35, linewidth=1)

        # Mean + SEM if multiple participants
        summary = (
            all_metrics.groupby("bin", observed=True)[ycol]
            .agg(["mean", "sem"])
            .reindex(bin_order)
        )
        if all_metrics["participant"].nunique() > 1:
            ax.errorbar(
                x,
                summary["mean"].to_numpy(),
                yerr=summary["sem"].to_numpy(),
                marker="o",
                linewidth=2,
                capsize=4,
            )
        else:
            ax.plot(x, summary["mean"].to_numpy(), marker="o", linewidth=2)

        if mode == "change":
            ax.axhline(0, linestyle="--", linewidth=1)

        ax.set_title(ylabel)
        ax.set_ylabel(ylabel)
        ax.grid(True, axis="y", alpha=0.25)
        ax.set_xticks(x)
        ax.set_xticklabels(reader_labels, rotation=35, ha="right")
        ax.set_xlabel("Session period")

    axes[-1].axis("off")

    fig.suptitle(title, fontsize=16)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


def plot_group_primary_change_values(all_metrics: pd.DataFrame, title: str, out_path: Path) -> None:
    """
    Main group thesis/report figure:
    individual participant traces + group mean for primary change metrics only.
    """
    bin_order = list(dict.fromkeys(all_metrics["bin"].tolist()))
    reader_labels = (
        all_metrics.drop_duplicates("bin")
        .set_index("bin")
        .reindex(bin_order)["reader_bin"]
        .tolist()
    )
    x = np.arange(len(bin_order))

    fig, axes = plt.subplots(2, 2, figsize=(13, 9), sharex=True)
    axes = axes.flatten()

    for i, metric in enumerate(PRIMARY_CHANGE_METRICS):
        ax = axes[i]

        if metric == "hf_nu":
            ycol = "pp_change_hf_nu"
        elif metric == "lf_nu":
            ycol = "pp_change_lf_nu"
        else:
            ycol = f"delta_{metric}"

        ylabel = METRIC_LABELS_DELTA[metric]

        # Individual traces
        for participant, sub in all_metrics.groupby("participant"):
            sub = sub.set_index("bin").reindex(bin_order)
            ax.plot(x, sub[ycol].to_numpy(), marker="o", alpha=0.35, linewidth=1)

        # Group mean + SEM if n > 1
        summary = (
            all_metrics.groupby("bin", observed=True)[ycol]
            .agg(["mean", "sem"])
            .reindex(bin_order)
        )

        if all_metrics["participant"].nunique() > 1:
            ax.errorbar(
                x,
                summary["mean"].to_numpy(),
                yerr=summary["sem"].to_numpy(),
                marker="o",
                linewidth=2,
                capsize=4,
            )
        else:
            ax.plot(x, summary["mean"].to_numpy(), marker="o", linewidth=2)

        ax.axhline(0, linestyle="--", linewidth=1)
        ax.set_title(ylabel)
        ax.set_ylabel(ylabel)
        ax.grid(True, axis="y", alpha=0.25)

        ax.set_xticks(x)
        ax.set_xticklabels(reader_labels, rotation=35, ha="right")
        ax.set_xlabel("Session period")
        ax.tick_params(axis="x", which="both", labelbottom=True)

    fig.suptitle(title, fontsize=16)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_group_supplementary_change_values(all_metrics: pd.DataFrame, title: str, out_path: Path) -> None:
    """
    Supplementary group figure:
    individual traces + mean for LF/HF, HFnu, and LFnu.
    """
    bin_order = list(dict.fromkeys(all_metrics["bin"].tolist()))
    reader_labels = (
        all_metrics.drop_duplicates("bin")
        .set_index("bin")
        .reindex(bin_order)["reader_bin"]
        .tolist()
    )
    x = np.arange(len(bin_order))

    fig, axes = plt.subplots(3, 1, figsize=(12, 10), sharex=True)

    for i, metric in enumerate(SUPPLEMENTARY_CHANGE_METRICS):
        ax = axes[i]

        if metric == "hf_nu":
            ycol = "pp_change_hf_nu"
        elif metric == "lf_nu":
            ycol = "pp_change_lf_nu"
        else:
            ycol = f"delta_{metric}"

        ylabel = METRIC_LABELS_DELTA[metric]

        # Individual traces
        for participant, sub in all_metrics.groupby("participant"):
            sub = sub.set_index("bin").reindex(bin_order)
            ax.plot(x, sub[ycol].to_numpy(), marker="o", alpha=0.35, linewidth=1)

        # Group mean + SEM if n > 1
        summary = (
            all_metrics.groupby("bin", observed=True)[ycol]
            .agg(["mean", "sem"])
            .reindex(bin_order)
        )

        if all_metrics["participant"].nunique() > 1:
            ax.errorbar(
                x,
                summary["mean"].to_numpy(),
                yerr=summary["sem"].to_numpy(),
                marker="o",
                linewidth=2,
                capsize=4,
            )
        else:
            ax.plot(x, summary["mean"].to_numpy(), marker="o", linewidth=2)

        ax.axhline(0, linestyle="--", linewidth=1)
        ax.set_title(ylabel)
        ax.set_ylabel(ylabel)
        ax.grid(True, axis="y", alpha=0.25)

        ax.set_xticks(x)
        ax.set_xticklabels(reader_labels, rotation=35, ha="right")
        ax.set_xlabel("Session period")
        ax.tick_params(axis="x", which="both", labelbottom=True)

    fig.suptitle(title, fontsize=16)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


# ============================================================
# Plain-language interpretation
# ============================================================

def describe_change(value: float, metric: str) -> str:
    if not np.isfinite(value):
        return "could not be estimated"
    if metric == "mean_hr_bpm":
        if abs(value) < 1:
            return "was essentially stable"
        return "increased" if value > 0 else "decreased"
    if metric in ["rmssd_ms", "sdnn_ms"]:
        if abs(value) < 2:
            return "was essentially stable"
        return "increased" if value > 0 else "decreased"
    if metric == "ln_hf":
        if abs(value) < 0.2:
            return "was essentially stable"
        return "increased" if value > 0 else "decreased"
    if metric == "lf_hf":
        if abs(value) < 0.3:
            return "was essentially stable"
        return "increased" if value > 0 else "decreased"
    if metric in ["hf_nu", "lf_nu"]:
        if abs(value) < 5:
            return "was essentially stable"
        return "increased" if value > 0 else "decreased"
    return "changed"


def mean_for_segment(metrics: pd.DataFrame, segment: str, col: str) -> float:
    sub = metrics[metrics["segment"] == segment]
    if len(sub) == 0 or col not in sub:
        return np.nan
    return float(sub[col].mean())


def write_interpretation(metrics: pd.DataFrame, out_path: Path, title: str) -> None:
    """
    Writes a simple result explanation.
    For group data, metrics should already be averaged per bin/participant or full group table.
    """
    n_participants = metrics["participant"].nunique() if "participant" in metrics else 1
    baseline = metrics[metrics["segment"] == "baseline"].iloc[0]

    artifact_mean = float(metrics["artifact_pct"].mean()) if "artifact_pct" in metrics else np.nan
    artifact_max = float(metrics["artifact_pct"].max()) if "artifact_pct" in metrics else np.nan

    # Mean changes during exposure and rest.
    lines = []
    lines.append(title)
    lines.append("=" * len(title))
    lines.append("")
    lines.append(f"Number of recording(s): {n_participants}")
    lines.append("")
    lines.append("How to read these HRV metrics:")
    lines.append("- Heart rate is the average beats per minute. It reflects overall cardiac rate, not HRV.")
    lines.append("- RMSSD is a short-term HRV measure commonly interpreted as vagal/parasympathetic modulation.")
    lines.append("- SDNN is overall beat-to-beat variability during the bin.")
    lines.append("- ln HF power is another frequency-domain estimate related to vagal/parasympathetic activity.")
    lines.append("- LF/HF, LFnu, and HFnu describe the balance of frequency components. These are useful descriptively, but should be interpreted cautiously in small pilot data.")
    lines.append("")
    lines.append("Signal quality:")
    if np.isfinite(artifact_mean):
        lines.append(f"- Mean rejected RR intervals across bins: {artifact_mean:.2f}%.")
        lines.append(f"- Maximum rejected RR intervals in any bin: {artifact_max:.2f}%.")
        if artifact_max < 5:
            lines.append("- This is generally reassuring, but still inspect the R-peak QC plot.")
        elif artifact_max < 10:
            lines.append("- This is usable for exploratory work, but inspect the affected bins carefully.")
        else:
            lines.append("- This is high enough that HRV interpretation should be cautious.")
    else:
        lines.append("- Artifact percentage was not available.")
    lines.append("")

    lines.append("Baseline values:")
    for metric in ["mean_hr_bpm", "rmssd_ms", "sdnn_ms", "ln_hf", "lf_hf", "hf_nu", "lf_nu"]:
        value = baseline.get(metric, np.nan)
        label = METRIC_LABELS_RAW[metric]
        if np.isfinite(value):
            lines.append(f"- {label}: {value:.2f}")
    lines.append("")

    lines.append("Average change from baseline:")
    for segment, readable in [("exposure", "Exposure"), ("post_rest", "Rest/washout")]:
        sub = metrics[metrics["segment"] == segment]
        if len(sub) == 0:
            continue
        lines.append(f"{readable}:")
        for metric in ["mean_hr_bpm", "rmssd_ms", "sdnn_ms", "ln_hf", "lf_hf", "hf_nu", "lf_nu"]:
            if metric == "hf_nu":
                col = "pp_change_hf_nu"
                unit = "percentage points"
            elif metric == "lf_nu":
                col = "pp_change_lf_nu"
                unit = "percentage points"
            else:
                col = f"delta_{metric}"
                unit = {
                    "mean_hr_bpm": "bpm",
                    "rmssd_ms": "ms",
                    "sdnn_ms": "ms",
                    "ln_hf": "ln units",
                    "lf_hf": "ratio units",
                }.get(metric, "")
            if col in sub:
                val = float(sub[col].mean())
                direction = describe_change(val, metric)
                lines.append(f"- {METRIC_PLAIN_NAMES[metric]} {direction} on average ({val:+.2f} {unit}).")
        lines.append("")

    # Simple pattern statement.
    exp_hr = mean_for_segment(metrics, "exposure", "delta_mean_hr_bpm")
    exp_rmssd = mean_for_segment(metrics, "exposure", "delta_rmssd_ms")
    exp_lnhf = mean_for_segment(metrics, "exposure", "delta_ln_hf")
    exp_lfhf = mean_for_segment(metrics, "exposure", "delta_lf_hf")
    rest_rmssd = mean_for_segment(metrics, "post_rest", "delta_rmssd_ms")
    rest_lnhf = mean_for_segment(metrics, "post_rest", "delta_ln_hf")
    rest_lfhf = mean_for_segment(metrics, "post_rest", "delta_lf_hf")

    lines.append("Plain-language summary:")
    if np.isfinite(exp_hr) and abs(exp_hr) < 2:
        lines.append("- Heart rate did not show a large shift during exposure, so the main result is more about beat-to-beat variability than average cardiac speed.")
    if np.isfinite(exp_rmssd) and np.isfinite(exp_lnhf):
        if exp_rmssd > 0 and exp_lnhf > 0:
            lines.append("- During exposure, vagal-related HRV markers tended to increase.")
        elif exp_rmssd < 0 and exp_lnhf < 0:
            lines.append("- During exposure, vagal-related HRV markers tended to decrease.")
        else:
            lines.append("- During exposure, vagal-related HRV markers were mixed.")
    if np.isfinite(rest_rmssd) and np.isfinite(rest_lnhf):
        if rest_rmssd > 0 and rest_lnhf > 0:
            lines.append("- During rest/washout, vagal-related HRV markers remained above baseline on average.")
        elif rest_rmssd < 0 and rest_lnhf < 0:
            lines.append("- During rest/washout, vagal-related HRV markers were below baseline on average.")
        else:
            lines.append("- During rest/washout, vagal-related HRV markers were mixed.")
    if np.isfinite(exp_lfhf) and np.isfinite(rest_lfhf):
        if exp_lfhf > 0 and rest_lfhf > 0:
            lines.append("- LF/HF was higher than baseline after exposure began, suggesting a shift in frequency-domain balance away from HF dominance. Interpret this cautiously in a pilot sample.")
        elif exp_lfhf < 0 and rest_lfhf < 0:
            lines.append("- LF/HF was lower than baseline, suggesting relatively stronger HF dominance. Interpret this cautiously in a pilot sample.")
    lines.append("")
    lines.append("Recommended reporting focus:")
    lines.append("- Primary descriptive markers: heart rate, RMSSD, SDNN, ln HF.")
    lines.append("- Secondary/exploratory markers: LF/HF, LFnu, HFnu.")
    lines.append("- Always mention that this is pilot/descriptive unless more participants and sham/control sessions are included.")

    out_path.write_text("\n".join(lines), encoding="utf-8")


def make_group_mean_table(all_metrics: pd.DataFrame) -> pd.DataFrame:
    numeric_cols = all_metrics.select_dtypes(include=[np.number]).columns.tolist()
    keep = ["segment", "condition", "bin", "reader_bin"]
    group = (
        all_metrics
        .groupby(keep, observed=True)[numeric_cols]
        .mean()
        .reset_index()
    )
    group["participant"] = "GROUP_MEAN"
    return group


# ============================================================
# Main processing
# ============================================================

def process_file(path: Path, timing: dict, out_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    participant = path.stem.replace(" ", "_")
    print(f"\nProcessing: {path.name}")

    df, fs, ecg_col = read_fys(path)
    duration_sec = len(df) / fs
    print(f"  Sample rate: {fs:.1f} Hz")
    print(f"  ECG column: {ecg_col}")
    print(f"  Duration: {duration_sec / 60:.2f} min")

    det = detect_r_peaks(df[ecg_col].to_numpy(), fs)
    rr = make_rr_table(det["peaks"], fs)
    rr["participant"] = participant
    rr["source_file"] = path.name

    total_peaks = len(det["peaks"])
    median_hr = 60000 / rr.loc[rr["valid_rr"], "rr_ms"].median() if rr["valid_rr"].any() else np.nan
    artifact_pct = 100 * (1 - rr["valid_rr"].mean()) if len(rr) else np.nan
    print(f"  R-peaks detected: {total_peaks}")
    print(f"  Approx median HR: {median_hr:.1f} bpm")
    print(f"  RR artifact/rejection: {artifact_pct:.1f}%")

    participant_dir = out_dir / participant
    participant_dir.mkdir(parents=True, exist_ok=True)

    bins = make_time_bins(duration_sec, timing)
    bins.to_csv(participant_dir / "time_bins.csv", index=False)

    if SAVE_RR_INTERVALS:
        rr.to_csv(participant_dir / "rr_intervals.csv", index=False)

    metrics = compute_bin_metrics(rr, bins, participant)
    metrics["source_file"] = path.name
    metrics.to_csv(participant_dir / "hrv_metrics_by_bin.csv", index=False)

    plot_qc_ecg(
        df=df,
        ecg_col=ecg_col,
        fs=fs,
        det=det,
        out_path=participant_dir / "01_qc_rpeaks_first60s.png",
        seconds=60,
    )

    title_raw = "HRV values across baseline, exposure, and rest"
    title_change = "HRV change from baseline"

    # Keep raw values as a checking figure.
    plot_core_raw_values(
        metrics,
        title_raw,
        participant_dir / "02_core_hrv_raw_values.png",
    )

    # Main thesis/report figure: primary change metrics only.
    plot_primary_change_values(
        metrics,
        "HRV change from baseline",
        participant_dir / "03_primary_hrv_change_from_baseline.png",
    )

    # Supplementary/exploratory figure.
    plot_supplementary_change_values(
        metrics,
        "Exploratory HRV change from baseline",
        participant_dir / "04_supplementary_hrv_change_from_baseline.png",
    )

    # Optional: keep the old 7-panel change plot only if you still want it.
    # plot_core_change_values(metrics, title_change, participant_dir / "03_core_hrv_change_from_baseline.png")

    if SAVE_EXTRA_SINGLE_METRIC_PLOTS:
        for metric in CHANGE_METRICS:
            plot_single_metric_change(metrics, metric, participant_dir / f"extra_change_{metric}.png")

    write_interpretation(
        metrics,
        participant_dir / "hrv_interpretation.txt",
        title=f"Participant {participant}: HRV interpretation",
    )

    return metrics, rr


def main() -> None:
    warnings.filterwarnings("ignore", category=RuntimeWarning)

    timing = ask_session_timing()
    files, out_dir = select_files_and_output_folder(timing)

    all_metrics = []
    all_rr = []

    for path in files:
        try:
            metrics, rr = process_file(path, timing, out_dir)
            all_metrics.append(metrics)
            all_rr.append(rr)
        except Exception as e:
            print(f"\nERROR processing {path.name}: {e}")

    if not all_metrics:
        raise RuntimeError("No files were successfully processed.")

    all_metrics_df = pd.concat(all_metrics, ignore_index=True)
    all_metrics_df.to_csv(out_dir / "ALL_hrv_metrics_by_bin.csv", index=False)

    if SAVE_RR_INTERVALS:
        all_rr_df = pd.concat(all_rr, ignore_index=True)
        all_rr_df.to_csv(out_dir / "ALL_rr_intervals.csv", index=False)

    n = all_metrics_df["participant"].nunique()

    if n == 1:
        participant = all_metrics_df["participant"].iloc[0]
        raw_title = "HRV values across baseline, exposure, and rest"
        change_title = "HRV change from baseline"
        raw_name = "PARTICIPANT_core_hrv_raw_values.png"
        change_name = "PARTICIPANT_core_hrv_change_from_baseline.png"
        interp_title = "HRV interpretation"
        interp_metrics = all_metrics_df
        interp_name = "PARTICIPANT_hrv_interpretation.txt"
    else:
        raw_title = f"Group HRV values across baseline, exposure, and rest (n={n})"
        change_title = f"Group HRV change from baseline (individual traces + mean, n={n})"
        raw_name = "GROUP_core_hrv_raw_values.png"
        change_name = "GROUP_core_hrv_change_from_baseline.png"
        interp_title = f"Group HRV interpretation (n={n})"
        interp_metrics = make_group_mean_table(all_metrics_df)
        interp_name = "GROUP_hrv_interpretation.txt"

    # Keep full raw-value figure for checking.
    plot_group_metric_grid(
        all_metrics_df,
        raw_title,
        out_dir / raw_name,
        mode="raw",
    )

    # Main thesis/report figure: primary change metrics only.
    plot_group_primary_change_values(
        all_metrics_df,
        "HRV change from baseline",
        out_dir / "PRIMARY_hrv_change_from_baseline.png",
    )

    # Supplementary/exploratory figure.
    plot_group_supplementary_change_values(
        all_metrics_df,
        "Exploratory HRV change from baseline",
        out_dir / "SUPPLEMENTARY_hrv_change_from_baseline.png",
    )

    # Optional: keep old full 7-panel change plot only if you still want it.
    # plot_group_metric_grid(all_metrics_df, change_title, out_dir / change_name, mode="change")

    write_interpretation(interp_metrics, out_dir / interp_name, title=interp_title)

    # Also create a simple metric guide once.
    guide = pd.DataFrame([
        {
            "metric": "mean_hr_bpm",
            "plain_name": "Heart rate",
            "interpretation": "Average beats per minute. Useful for overall arousal/cardiac speed, but not itself HRV.",
            "reporting_priority": "Primary",
        },
        {
            "metric": "rmssd_ms",
            "plain_name": "RMSSD",
            "interpretation": "Short-term beat-to-beat variability; commonly interpreted as vagal/parasympathetic HRV.",
            "reporting_priority": "Primary",
        },
        {
            "metric": "sdnn_ms",
            "plain_name": "SDNN",
            "interpretation": "Overall variability of NN intervals during the bin.",
            "reporting_priority": "Primary",
        },
        {
            "metric": "ln_hf",
            "plain_name": "ln HF power",
            "interpretation": "Log-transformed HF power; frequency-domain marker related to vagal activity.",
            "reporting_priority": "Primary/secondary",
        },
        {
            "metric": "lf_hf",
            "plain_name": "LF/HF ratio",
            "interpretation": "Balance between LF and HF frequency power. Useful descriptively but controversial and sensitive to denominator changes.",
            "reporting_priority": "Exploratory",
        },
        {
            "metric": "hf_nu",
            "plain_name": "HF normalized units",
            "interpretation": "HF as a percentage of LF+HF. Interpret as relative balance, not absolute vagal power.",
            "reporting_priority": "Exploratory",
        },
        {
            "metric": "lf_nu",
            "plain_name": "LF normalized units",
            "interpretation": "LF as a percentage of LF+HF. Interpret as relative balance, not pure sympathetic activity.",
            "reporting_priority": "Exploratory",
        },
        {
            "metric": "artifact_pct",
            "plain_name": "Rejected RR intervals",
            "interpretation": "Percentage of RR intervals rejected as artifacts or implausible. Lower is better.",
            "reporting_priority": "Quality control",
        },
    ])
    guide.to_csv(out_dir / "HRV_metric_guide.csv", index=False)

    print("\nDone.")
    print("Main outputs:")
    print(out_dir / "ALL_hrv_metrics_by_bin.csv")
    print(out_dir / raw_name)
    print(out_dir / change_name)
    print(out_dir / interp_name)
    print("\nCheck each participant folder for the R-peak QC plot before interpreting HRV results.")


if __name__ == "__main__":
    main()

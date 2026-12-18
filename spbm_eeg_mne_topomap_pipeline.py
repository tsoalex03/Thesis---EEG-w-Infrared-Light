"""
sPBM pilot EEG analysis + MNE topomaps

Purpose
-------
Creates the figures you showed examples of:
1) alpha/alpha1 head maps by segment
2) PBM/rest line plots over time bins
3) regional bar charts
4) CSV outputs for bandpower and percent/log change

Assumptions
-----------
- TMSi SAGA .Poly5 has already been converted/exported to .EDF.
- Event CSV has marker 1 = begin exposure, marker 2 = begin rest/end exposure.
- Baseline = 5 minutes immediately before marker 1, unless less is available.

Install
-------
pip install mne pandas numpy scipy matplotlib

Run
---
python spbm_eeg_mne_topomap_pipeline.py
"""

from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import mne

# ----------------------------
# User settings
# ----------------------------
DATA_FILE = Path("june 8th-20260608T144521.DATA.edf")
EVENT_CSV = Path("june 8th-20260608T144521.DATA.events.csv")
OUT_DIR = Path("mne_outputs_topomaps")
OUT_DIR.mkdir(exist_ok=True)

L_FREQ = 1.0
H_FREQ = 45.0
NOTCH = 50.0
BASELINE_SECONDS = 5 * 60

# For figures like your Alpha1 example, split exposure into 4 sub-windows.
N_EXPOSURE_BINS = 4
N_POST_BINS = 1

# Bands. Alpha1 is often useful for a cleaner lower-alpha/topomap view.
BANDS = {
    "theta": (4, 8),
    "alpha1": (8, 10),
    "alpha2": (10, 13),
    "alpha": (8, 13),
    "beta": (13, 30),
    "gamma_low": (30, 45),
}

# Edit these after seeing raw.ch_names if your cap differs.
REGIONS = {
    "Frontal": ["Fp1", "Fp2", "F3", "F4", "F7", "F8", "Fz"],
    "Central": ["C3", "C4", "Cz"],
    "Temporal": ["T7", "T8", "P7", "P8"],
    "Parieto-occipital": ["P3", "P4", "Pz", "O1", "O2", "Oz"],
    "Global": [],  # filled later with all EEG channels
}

# ----------------------------
# Helpers
# ----------------------------
def parse_elapsed_time_to_seconds(s: str) -> float:
    """Parse TMSi event time like '0:12:15.2279' into seconds."""
    parts = str(s).strip().split(":")
    if len(parts) == 3:
        h, m, sec = parts
        return int(h) * 3600 + int(m) * 60 + float(sec)
    if len(parts) == 2:
        m, sec = parts
        return int(m) * 60 + float(sec)
    return float(parts[0])


def load_marker_times(event_csv: Path) -> tuple[float, float]:
    events = pd.read_csv(event_csv)
    events["onset_sec"] = events["Time"].apply(parse_elapsed_time_to_seconds)
    if len(events) < 2:
        raise ValueError("Need at least two markers: marker 1 begin exposure; marker 2 begin rest/end exposure.")
    return float(events.loc[0, "onset_sec"]), float(events.loc[1, "onset_sec"])


def clean_tmsi_channel_names(raw: mne.io.BaseRaw) -> None:
    """
    Try to clean exported TMSi channel names so MNE's standard_1020 montage recognizes them.
    This only renames when the cleaned names remain unique.
    """
    mapping = {}
    cleaned = []
    for ch in raw.ch_names:
        new = ch.strip()
        # Common exported forms such as '(Lo) Fp1', '(Hi) Fp1', 'EEG Fp1', etc.
        new = re.sub(r"^\((Lo|Hi)\)\s*", "", new, flags=re.IGNORECASE)
        new = re.sub(r"^(EEG|EXG|UNI|BIP)\s+", "", new, flags=re.IGNORECASE)
        new = new.replace("REF", "").strip()
        mapping[ch] = new
        cleaned.append(new)

    if len(cleaned) == len(set(cleaned)):
        raw.rename_channels(mapping)
    else:
        print("WARNING: cleaned TMSi channel names would create duplicates, so names were left unchanged.")
        print("First 20 channel names:", raw.ch_names[:20])


def make_segments(raw: mne.io.BaseRaw, begin_exposure: float, begin_rest: float) -> pd.DataFrame:
    recording_end = raw.times[-1]
    baseline_start = max(0, begin_exposure - BASELINE_SECONDS)
    rows = []

    rows.append({
        "segment": "baseline",
        "condition": "rest",
        "bin": "Baseline",
        "start_sec": baseline_start,
        "end_sec": begin_exposure,
    })

    exposure_edges = np.linspace(begin_exposure, begin_rest, N_EXPOSURE_BINS + 1)
    for i in range(N_EXPOSURE_BINS):
        rows.append({
            "segment": f"exposure_s{i+1}",
            "condition": "PBM",
            "bin": f"S{i+1}",
            "start_sec": float(exposure_edges[i]),
            "end_sec": float(exposure_edges[i+1]),
        })

    post_edges = np.linspace(begin_rest, recording_end, N_POST_BINS + 1)
    for i in range(N_POST_BINS):
        rows.append({
            "segment": "post_rest" if N_POST_BINS == 1 else f"post_rest_s{i+1}",
            "condition": "rest",
            "bin": "Post" if N_POST_BINS == 1 else f"Post {i+1}",
            "start_sec": float(post_edges[i]),
            "end_sec": float(post_edges[i+1]),
        })

    seg = pd.DataFrame(rows)
    seg["duration_sec"] = seg["end_sec"] - seg["start_sec"]
    raw.set_annotations(mne.Annotations(
        onset=seg["start_sec"].to_numpy(),
        duration=seg["duration_sec"].to_numpy(),
        description=seg["segment"].to_list(),
    ))
    return seg


def bandpower_vector(raw_seg: mne.io.BaseRaw, band: tuple[float, float]) -> pd.Series:
    """Return one bandpower value per channel."""
    lo, hi = band
    psd = raw_seg.compute_psd(method="welch", fmin=max(1, lo - 1), fmax=min(45, hi + 1),
                              n_fft=min(2048, raw_seg.n_times), verbose=False)
    freqs = psd.freqs
    data = psd.get_data()  # channels x freqs
    mask = (freqs >= lo) & (freqs < hi)
    bp = np.trapz(data[:, mask], freqs[mask], axis=1)
    return pd.Series(bp, index=psd.ch_names)


def compute_all_bandpower(raw: mne.io.BaseRaw, segments: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, seg in segments.iterrows():
        this = raw.copy().crop(tmin=seg.start_sec, tmax=seg.end_sec, include_tmax=False)
        for band_name, band_range in BANDS.items():
            bp = bandpower_vector(this, band_range)
            for ch, val in bp.items():
                rows.append({
                    "segment": seg.segment,
                    "condition": seg.condition,
                    "bin": seg.bin,
                    "start_sec": seg.start_sec,
                    "end_sec": seg.end_sec,
                    "channel": ch,
                    "band": band_name,
                    "bandpower": float(val),
                    "log10_bandpower": float(np.log10(val)) if val > 0 else np.nan,
                })
    return pd.DataFrame(rows)


def add_region_labels(df: pd.DataFrame, ch_names: list[str]) -> pd.DataFrame:
    regions = {k: list(v) for k, v in REGIONS.items()}
    regions["Global"] = ch_names
    channel_to_regions = []
    for region, channels in regions.items():
        for ch in channels:
            if ch in ch_names:
                channel_to_regions.append({"channel": ch, "region": region})
    lookup = pd.DataFrame(channel_to_regions).drop_duplicates()
    return df.merge(lookup, on="channel", how="inner")


def plot_alpha_topomap_grid(raw: mne.io.BaseRaw, bandpower: pd.DataFrame, band="alpha1") -> None:
    """
    Create head maps like the Alpha1 example.
    Row 1: absolute log10 bandpower by segment.
    Row 2: log10 ratio vs baseline; 0 = no change, positive = higher than baseline.
    """
    eeg_chs = raw.copy().pick_types(eeg=True).ch_names
    info = raw.copy().pick_channels(eeg_chs).info

    df = bandpower[bandpower["band"] == band].copy()
    baseline = df[df["segment"] == "baseline"].set_index("channel")["bandpower"]
    segments = [s for s in df["segment"].unique() if s != "baseline"]
    labels = [df[df["segment"] == s]["bin"].iloc[0] for s in segments]

    n = len(segments)
    fig, axes = plt.subplots(2, n, figsize=(3.0 * n, 6), constrained_layout=True)
    if n == 1:
        axes = np.array([[axes[0]], [axes[1]]])

    abs_vals_all = []
    change_vals_all = []
    for s in segments:
        vals = df[df["segment"] == s].set_index("channel").reindex(eeg_chs)["bandpower"].to_numpy()
        base = baseline.reindex(eeg_chs).to_numpy()
        abs_vals_all.append(np.log10(vals))
        change_vals_all.append(np.log10(vals / base))

    abs_vmin, abs_vmax = np.nanpercentile(np.concatenate(abs_vals_all), [5, 95])
    chg_max = np.nanpercentile(np.abs(np.concatenate(change_vals_all)), 95)
    chg_max = max(chg_max, 1e-12)

    for i, s in enumerate(segments):
        vals = df[df["segment"] == s].set_index("channel").reindex(eeg_chs)["bandpower"].to_numpy()
        base = baseline.reindex(eeg_chs).to_numpy()
        abs_data = np.log10(vals)
        change_data = np.log10(vals / base)

        im1, _ = mne.viz.plot_topomap(abs_data, info, axes=axes[0, i], show=False,
                                      contours=6, sensors=True, vlim=(abs_vmin, abs_vmax))
        axes[0, i].set_title(labels[i])

        im2, _ = mne.viz.plot_topomap(change_data, info, axes=axes[1, i], show=False,
                                      contours=6, sensors=True, vlim=(-chg_max, chg_max))
        axes[1, i].set_title(f"{labels[i]} vs baseline")

    axes[0, 0].set_ylabel(f"{band} log power", fontsize=12)
    axes[1, 0].set_ylabel("log10 ratio", fontsize=12)
    fig.suptitle(f"{band} scalp maps", fontsize=16)
    fig.colorbar(im1, ax=axes[0, :], shrink=0.7, label="log10 bandpower")
    fig.colorbar(im2, ax=axes[1, :], shrink=0.7, label="log10(segment / baseline)")
    fig.savefig(OUT_DIR / f"topomap_{band}_grid.png", dpi=300)
    plt.close(fig)


def plot_regional_lines(regional: pd.DataFrame, band="alpha1") -> None:
    df = regional[regional["band"] == band].copy()
    baseline = df[df["segment"] == "baseline"].groupby("region")["mean_bandpower"].mean()
    df["pct_change_vs_baseline"] = df.apply(
        lambda r: 100 * (r.mean_bandpower - baseline.loc[r.region]) / baseline.loc[r.region]
        if r.region in baseline.index else np.nan,
        axis=1,
    )
    df = df[df["segment"] != "baseline"]

    fig, ax = plt.subplots(figsize=(9, 5))
    for region, sub in df.groupby("region"):
        sub = sub.sort_values("start_sec")
        ax.plot(sub["bin"], sub["pct_change_vs_baseline"], marker="o", label=region)
    ax.axhline(0, linestyle="--", linewidth=1)
    ax.set_title(f"{band} regional change over session")
    ax.set_xlabel("Segment")
    ax.set_ylabel("% change vs baseline")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUT_DIR / f"regional_line_{band}.png", dpi=300)
    plt.close(fig)


def plot_condition_bar(regional: pd.DataFrame, band="alpha") -> None:
    df = regional[(regional["band"] == band) & (regional["segment"] != "baseline")].copy()
    baseline = regional[(regional["band"] == band) & (regional["segment"] == "baseline")]
    baseline_lookup = baseline.set_index("region")["mean_bandpower"].to_dict()
    df["pct_change_vs_baseline"] = df.apply(
        lambda r: 100 * (r.mean_bandpower - baseline_lookup[r.region]) / baseline_lookup[r.region]
        if r.region in baseline_lookup else np.nan,
        axis=1,
    )
    # Collapse exposure bins into one PBM mean and post bins into one rest/post mean.
    collapsed = df.groupby(["condition", "region"], as_index=False)["pct_change_vs_baseline"].mean()

    pivot = collapsed.pivot(index="condition", columns="region", values="pct_change_vs_baseline")
    pivot = pivot[[c for c in ["Frontal", "Central", "Temporal", "Parieto-occipital", "Global"] if c in pivot.columns]]

    ax = pivot.plot(kind="bar", figsize=(9, 5))
    ax.axhline(0, linestyle="--", linewidth=1)
    ax.set_title(f"{band} power by condition and region")
    ax.set_xlabel("Condition")
    ax.set_ylabel("Mean % change vs baseline")
    ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left")
    fig = ax.get_figure()
    fig.tight_layout()
    fig.savefig(OUT_DIR / f"regional_bar_{band}.png", dpi=300)
    plt.close(fig)


# ----------------------------
# Main pipeline
# ----------------------------
def main():
    if not DATA_FILE.exists():
        raise FileNotFoundError(f"Could not find {DATA_FILE}. Convert/export Poly5 to EDF first or update DATA_FILE.")
    if not EVENT_CSV.exists():
        raise FileNotFoundError(f"Could not find {EVENT_CSV}.")

    raw = mne.io.read_raw_edf(DATA_FILE, preload=True, verbose=True)
    clean_tmsi_channel_names(raw)

    # Keep EEG channels. If needed, manually set channel types before this line.
    raw.pick_types(eeg=True)
    raw.set_montage("standard_1020", on_missing="warn")
    raw.filter(L_FREQ, H_FREQ, fir_design="firwin", verbose=True)
    raw.notch_filter(NOTCH, verbose=True)

    begin_exposure, begin_rest = load_marker_times(EVENT_CSV)
    segments = make_segments(raw, begin_exposure, begin_rest)
    segments.to_csv(OUT_DIR / "segment_timeline.csv", index=False)
    print("Segment timeline:")
    print(segments)

    # Optional manual QC. Uncomment for interactive inspection.
    # raw.plot(n_channels=32, duration=20)
    # raw.plot_psd(fmax=45)
    # raw.plot_sensors(show_names=True)

    bandpower = compute_all_bandpower(raw, segments)
    bandpower.to_csv(OUT_DIR / "bandpower_by_channel_segment.csv", index=False)

    eeg_chs = raw.copy().pick_types(eeg=True).ch_names
    regional_long = add_region_labels(bandpower, eeg_chs)
    regional = (
        regional_long
        .groupby(["segment", "condition", "bin", "start_sec", "end_sec", "region", "band"], as_index=False)
        .agg(mean_bandpower=("bandpower", "mean"), median_bandpower=("bandpower", "median"), n_channels=("channel", "nunique"))
    )
    regional.to_csv(OUT_DIR / "regional_bandpower_summary.csv", index=False)

    # Figures matching your examples.
    plot_alpha_topomap_grid(raw, bandpower, band="alpha1")
    plot_alpha_topomap_grid(raw, bandpower, band="alpha")
    plot_regional_lines(regional, band="alpha1")
    plot_condition_bar(regional, band="alpha")

    report = mne.Report(title="sPBM pilot EEG topomap QC")
    report.add_raw(raw, title="Filtered raw with annotations", psd=True)
    for png in sorted(OUT_DIR.glob("*.png")):
        report.add_image(png, title=png.stem)
    report.save(OUT_DIR / "mne_topomap_report.html", overwrite=True, open_browser=False)

    print(f"Done. Outputs saved in: {OUT_DIR.resolve()}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Capture-region panels at DpnII fragment resolution (RPM + 7-fragment smoothing)."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

import cooler
import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import FuncFormatter
from matplotlib.patches import FancyArrow, Rectangle

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from plot_capture3c_anchor import (
    CAPTURE_REGION,
    CAPTURE_WIDTH_KB,
    GENOTYPE_SHORT,
    REF_GENOTYPE,
    ZOOM_REGIONS,
    fetch_dpnii_sites,
    figure2_shared_ylim,
    figure2_zoom_ylim,
    fragments_with_features,
    load_annotation_regions,
    load_anchors,
    load_genes as load_globin_genes,
    plot_figure2_anchor_figure,
    plot_window,
    prepare_figure2_values,
    restriction_fragments,
    virtual4c_fragment_density,
)
from hic_matrix_utils import write_region_h5
from plot_figure2_diff_insulation import (
    center_log2fc_regionally,
    differential_log2fc,
    log2fc_color_limits,
    pick_insulation_window,
)
from plot_hicexplorer_region_tads import (
    HIGHLIGHT_COLORS,
    region_str,
    run_hic_plot_tads as run_region_hic_plot_tads,
    write_feature_bed,
)
from plot_hicexplorer_tads import ensure_cool, hicexplorer_bin, load_samples, run_hic_find_tads
from region_plot_utils import (
    DISPLAY_NAMES,
    GENOTYPE_COLORS,
    GENOTYPE_ORDER,
    compute_insulation,
    draw_capture_c_region_track,
    draw_deletion_boundaries,
    export_insulation_bedgraph,
    matrix_depth_bp,
    smooth_running_mean,
)

SOURCE_BINSIZE = 1_000
SMOOTH_FRAGMENTS = 7
PAPER_GENOTYPE_ORDER = (
    "CTRL_WT/WT",
    "β-Thal_WT/WT",
    "β-Thal_DEL/DEL",
    "β-Thal_INV/INV",
)
PAPER_ABSOLUTE_YMAX = 35.0
PAPER_PROFILE_WINDOW = CAPTURE_REGION
# Wide panel: distal flank controls (+145 … −110) for method validation
PAPER_WIDE_WINDOW = (5_145_273, 5_402_364)
# Locus panel: 3'HS1 through 5'HS5 (fixed zoom, parallel to wide overview)
PAPER_LOCUS_ZOOM = (5_204_652, 5_291_815)
PAPER_PROFILE_FLANK_KB = 140
PAPER_OVERVIEW_SMOOTH = 7
PAPER_ZOOM_SMOOTH = 7
PAPER_ZOOM_YLIM_PERCENTILE = 90.0
REGION_TADS_GENOTYPE_ORDER = (
    "β-Thal_WT/WT",
    "β-Thal_DEL/DEL",
    "β-Thal_INV/INV",
    "CTRL_WT/WT",
)
PRIMARY_COMPARISONS = {
    "WT-CTRL": ("β-Thal_WT/WT", "CTRL_WT/WT"),
    "DEL-WT": ("β-Thal_DEL/DEL", "β-Thal_WT/WT"),
    "INV-WT": ("β-Thal_INV/INV", "β-Thal_WT/WT"),
    "INV-DEL": ("β-Thal_INV/INV", "β-Thal_DEL/DEL"),
    "DEL-INV": ("β-Thal_DEL/DEL", "β-Thal_INV/INV"),
}
PAPER_DELTA_SPECS: tuple[tuple[str, str, str], ...] = (
    ("WT-CTRL", "β-Thal_WT/WT", "CTRL_WT/WT"),
    ("DEL-WT", "β-Thal_DEL/DEL", "β-Thal_WT/WT"),
    ("INV-WT", "β-Thal_INV/INV", "β-Thal_WT/WT"),
)
DIFF_CMAP = matplotlib.colors.LinearSegmentedColormap.from_list(
    "fragment_diff",
    ["#08519C", "#3182BD", "#9ECAE1", "#FFFFFF", "#FCAE91", "#FB6A4A", "#CB181D"],
)
ABS_CMAP = plt.get_cmap("YlOrRd")


def capture_region_str() -> str:
    start, end = CAPTURE_REGION
    return f"chr11:{start}-{end}"


def anchor_centered_window(anchor_row: pd.Series, flank_kb: int = 40) -> tuple[int, int]:
    vp_mid = (int(anchor_row["start"]) + int(anchor_row["end"])) // 2
    flank_bp = flank_kb * 1000
    return (
        max(CAPTURE_REGION[0], vp_mid - flank_bp),
        min(CAPTURE_REGION[1], vp_mid + flank_bp),
    )


def subset_fragment_matrix(
    frag_bins: pd.DataFrame,
    mat: np.ndarray,
    plot_start: int,
    plot_end: int,
) -> tuple[pd.DataFrame, np.ndarray]:
    mask = (frag_bins["start"] < plot_end) & (frag_bins["end"] > plot_start)
    idx = np.where(mask.to_numpy())[0]
    sub_bins = frag_bins.iloc[idx].reset_index(drop=True)
    sub_mat = mat[np.ix_(idx, idx)]
    return sub_bins, sub_mat


def effective_fragment_binsize(frag_bins: pd.DataFrame) -> int:
    lengths = (frag_bins["end"] - frag_bins["start"]).to_numpy(dtype=float)
    return max(500, int(np.median(lengths)))


def fragment_bins(fragments: list[tuple[int, int]]) -> pd.DataFrame:
    rows = [
        {"chrom": "chr11", "start": s, "end": e, "center": (s + e) / 2.0}
        for s, e in fragments
    ]
    return pd.DataFrame(rows)


def overlap_weights(bins: pd.DataFrame, fragments: list[tuple[int, int]]) -> np.ndarray:
    """Return (n_fragments, n_bins) overlap weights."""
    n_frags = len(fragments)
    n_bins = len(bins)
    weights = np.zeros((n_frags, n_bins), dtype=float)
    starts = bins["start"].to_numpy(dtype=float)
    ends = bins["end"].to_numpy(dtype=float)
    widths = np.maximum(ends - starts, 1.0)
    for i, (fs, fe) in enumerate(fragments):
        overlap = np.minimum(ends, fe) - np.maximum(starts, fs)
        weights[i] = np.maximum(overlap, 0.0) / widths
    return weights


def aggregate_bins_to_fragments(bin_mat: np.ndarray, weights: np.ndarray) -> np.ndarray:
    return weights @ bin_mat @ weights.T


def rpm_normalize(mat: np.ndarray) -> np.ndarray:
    total = float(np.nansum(mat))
    if total <= 0:
        return mat
    return mat / total * 1_000_000.0


def smooth_fragment_matrix(mat: np.ndarray, window: int) -> np.ndarray:
    if window <= 1:
        return mat
    out = np.array(mat, dtype=float, copy=True)
    for i in range(out.shape[0]):
        out[i, :] = smooth_running_mean(out[i, :], window)
    for j in range(out.shape[1]):
        out[:, j] = smooth_running_mean(out[:, j], window)
    return out


def smooth_profile(centers: np.ndarray, values: np.ndarray, window: int) -> np.ndarray:
    if window <= 1 or values.size == 0:
        return values
    return smooth_running_mean(values, window)


def fetch_raw_region_matrix(clr: cooler.Cooler, region: str) -> tuple[pd.DataFrame, np.ndarray]:
    bins = clr.bins().fetch(region)
    mat = np.asarray(clr.matrix(balance=False, sparse=False).fetch(region), dtype=float)
    mat[~np.isfinite(mat)] = 0.0
    return bins, mat


def build_fragment_matrix(
    clr: cooler.Cooler,
    root: Path,
    *,
    smooth_window: int,
) -> tuple[pd.DataFrame, np.ndarray]:
    region = capture_region_str()
    bins, raw = fetch_raw_region_matrix(clr, region)
    plot_start, plot_end = CAPTURE_REGION
    cuts = fetch_dpnii_sites("chr11", plot_start, plot_end, root)
    fragments = restriction_fragments(cuts, plot_start, plot_end)
    weights = overlap_weights(bins, fragments)
    mat = aggregate_bins_to_fragments(raw, weights)
    mat = rpm_normalize(mat)
    mat = smooth_fragment_matrix(mat, smooth_window)
    return fragment_bins(fragments), mat


def load_genes(root: Path) -> pd.DataFrame:
    path = root / "reference" / "HBB_locus_genes.bed12"
    cols = ["chrom", "start", "end", "name", "score", "strand", "thickStart", "thickEnd", "itemRgb"]
    return pd.read_csv(path, sep="\t", header=None, usecols=range(9), names=cols)


def load_deletion_bed(root: Path) -> pd.DataFrame:
    path = root / "reference" / "HBB_deletion_interval.bed"
    return pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])


def draw_gene_row(ax, genes: pd.DataFrame, plot_start: int, plot_end: int) -> None:
    ax.set_xlim(plot_start, plot_end)
    ax.set_ylim(0, 1)
    ax.axis("off")
    y = 0.5
    for _, g in genes.iterrows():
        if g["end"] <= plot_start or g["start"] >= plot_end:
            continue
        s = max(int(g["start"]), plot_start)
        e = min(int(g["end"]), plot_end)
        ax.plot([s, e], [y, y], color="#1f4e79", lw=3, solid_capstyle="butt")
        ax.text((s + e) / 2, y + 0.22, str(g["name"]), ha="center", va="bottom", fontsize=7, color="#1f4e79")
        if str(g.get("strand", "+")) == "+":
            ax.add_patch(FancyArrow(e - 800, y, 600, 0, width=0.08, color="#1f4e79", clip_on=True))
        else:
            ax.add_patch(FancyArrow(s + 200, y, -600, 0, width=0.08, color="#1f4e79", clip_on=True))


def draw_deletion_bar(ax, deletion_bed: pd.DataFrame, plot_start: int, plot_end: int) -> None:
    for _, row in deletion_bed.iterrows():
        s = max(int(row["start"]), plot_start)
        e = min(int(row["end"]), plot_end)
        if s < e:
            ax.axvline((s + e) / 2, color="#111111", lw=1.2, alpha=0.5)


def profile_for_anchor(
    clr: cooler.Cooler,
    anchor_row: pd.Series,
    cuts: np.ndarray,
    *,
    smooth_window: int,
    normalize: str = "rpm",
    apply_smooth: bool = True,
    plot_start: int | None = None,
    plot_end: int | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    chrom = str(anchor_row["chrom"])
    vp_start = int(anchor_row["start"])
    vp_end = int(anchor_row["end"])
    if plot_start is None or plot_end is None:
        plot_start, plot_end = CAPTURE_REGION
    centers, values = virtual4c_fragment_density(
        clr,
        chrom,
        vp_start,
        vp_end,
        plot_start,
        plot_end,
        cuts,
        normalize=normalize,
        balanced=False,
    )
    if apply_smooth and smooth_window > 1:
        values = smooth_profile(centers, values, smooth_window)
    return centers, values


def collect_anchor_raw_profiles(
    *,
    anchor_row: pd.Series,
    paper_genotypes: list[str],
    sample_by_genotype: dict[str, str],
    root: Path,
    cuts: np.ndarray,
    plot_start: int,
    plot_end: int,
    smooth_window: int,
) -> list[tuple[str, np.ndarray, np.ndarray]]:
    name = str(anchor_row["name"])
    skip = str(anchor_row.get("skip_genotypes", "") or "").strip()
    raw_profiles: list[tuple[str, np.ndarray, np.ndarray]] = []
    for genotype in paper_genotypes:
        if skip and genotype == skip:
            continue
        sid = sample_by_genotype.get(genotype)
        if sid is None:
            continue
        clr = cooler.Cooler(str(ensure_cool(root / "output", sid, SOURCE_BINSIZE)))
        centers, values = profile_for_anchor(
            clr,
            anchor_row,
            cuts,
            smooth_window=smooth_window,
            normalize="raw",
            apply_smooth=False,
            plot_start=plot_start,
            plot_end=plot_end,
        )
        raw_profiles.append((genotype, centers, values))
    return raw_profiles


def safe_collect_anchor_raw_profiles(
    *,
    anchor_row: pd.Series,
    paper_genotypes: list[str],
    sample_by_genotype: dict[str, str],
    root: Path,
    cuts: np.ndarray,
    plot_start: int,
    plot_end: int,
    smooth_window: int,
) -> list[tuple[str, np.ndarray, np.ndarray]] | None:
    name = str(anchor_row["name"])
    try:
        raw = collect_anchor_raw_profiles(
            anchor_row=anchor_row,
            paper_genotypes=paper_genotypes,
            sample_by_genotype=sample_by_genotype,
            root=root,
            cuts=cuts,
            plot_start=plot_start,
            plot_end=plot_end,
            smooth_window=smooth_window,
        )
    except ValueError as exc:
        print(f"SKIP {name} [{plot_start:,}-{plot_end:,}]: {exc}")
        return None
    if len(raw) < 2:
        return None
    return raw


def plot_paper_composite_anchor(
    *,
    anchor_row: pd.Series,
    raw_profiles: list[tuple[str, np.ndarray, np.ndarray]],
    regions: pd.DataFrame,
    genes: pd.DataFrame,
    del_start: int,
    del_end: int,
    cuts: np.ndarray,
    feature_fragments: list[tuple[int, int]],
    output: Path,
    smooth_window: int,
    plot_start: int,
    plot_end: int,
    window_label_text: str,
    cap_ylim: bool = True,
    x_axis: str = "genomic",
) -> None:
    """Paper Fig. 2 layout: stacked per-10k profiles + absolute deltas vs β-Thal WT."""
    vp_start = int(anchor_row["start"])
    vp_end = int(anchor_row["end"])
    display_name = str(anchor_row["display_name"])

    prep = prepare_figure2_values(
        raw_profiles,
        smooth_bins=smooth_window,
        vp_start=vp_start,
        vp_end=vp_end,
        value_scale="per10k",
        skip_smooth=False,
    )
    _, auto_hi = figure2_shared_ylim(prep, vp_start=vp_start, vp_end=vp_end)
    if cap_ylim:
        ylim = figure2_zoom_ylim(
            prep,
            vp_start=vp_start,
            vp_end=vp_end,
            percentile=PAPER_ZOOM_YLIM_PERCENTILE,
            hard_cap=PAPER_ABSOLUTE_YMAX,
        )
        clip_values_to_ylim = False
    else:
        ylim = (0.0, auto_hi)
        clip_values_to_ylim = False
    profile_map = {g: (c, v) for g, c, v in prep}

    delta_profiles: list[tuple[str, np.ndarray, np.ndarray]] = []
    for tag, num_gt, den_gt in PAPER_DELTA_SPECS:
        num_vals = profile_map.get(num_gt)
        den_vals = profile_map.get(den_gt)
        if num_vals is None or den_vals is None:
            continue
        centers, num_values = num_vals
        _, den_values = den_vals
        log2fc = np.log2((num_values + 1.0) / (den_values + 1.0))
        delta_profiles.append((tag, centers, log2fc))

    delta_ylim = None
    if delta_profiles:
        max_abs = max(float(np.nanmax(np.abs(d))) for _, _, d in delta_profiles)
        pad = min(max(max_abs * 1.12, 0.25), 3.0)
        delta_ylim = (-pad, pad)

    display_profiles = [(g, c, v) for g, c, v in prep]
    output.parent.mkdir(parents=True, exist_ok=True)
    plot_figure2_anchor_figure(
        anchor_row=anchor_row,
        profiles=display_profiles,
        raw_profiles=raw_profiles,
        delta_profiles=delta_profiles or None,
        feature_fragments=feature_fragments,
        del_start=del_start,
        del_end=del_end,
        genes=genes,
        regions=regions,
        plot_start=plot_start,
        plot_end=plot_end,
        output=output,
        metric="virtual4c",
        balanced=False,
        normalize="rpm",
        ylim=ylim,
        delta_ylim=delta_ylim,
        window_label_text=window_label_text,
        x_axis=x_axis,
        smooth_bins=smooth_window,
        vp_start=vp_start,
        vp_end=vp_end,
        cuts=cuts,
        value_scale="per10k",
        skip_smooth=False,
        y_label="Interactions\nper 10k",
        show_cbs_track=False,
        delta_mode="log2fc",
        genotype_order=PAPER_GENOTYPE_ORDER,
        profile_style="bars" if cap_ylim else "step",
        show_profile_viewpoint_marker=False,
        show_compact_gene_track=False,
        show_delta_viewpoint_marker=False,
        show_deletion_on_profile=False,
        clip_values_to_ylim=clip_values_to_ylim,
        show_profile_fill=True,
        show_viewpoint_highlight=False,
    )


def matrix_extent_bp(frag_bins: pd.DataFrame) -> list[float]:
    start = float(frag_bins["start"].min())
    end = float(frag_bins["end"].max())
    return [start, end, end, start]


def mb_axis_formatter() -> FuncFormatter:
    return FuncFormatter(lambda x, _pos: f"{x / 1e6:.2f}")


def draw_locus_annotation_track(
    ax,
    regions: pd.DataFrame,
    plot_start: int,
    plot_end: int,
    *,
    del_start: int,
    del_end: int,
    show_deletion: bool,
) -> None:
    anchor_bp = (plot_start + plot_end) // 2
    draw_capture_c_region_track(
        ax,
        regions,
        plot_start,
        plot_end,
        anchor_bp=anchor_bp,
        x_axis="genomic",
        distance_label="",
    )
    ax.set_xlabel("")
    ax.tick_params(labelbottom=False, labelsize=6)
    if show_deletion:
        to_x = lambda bp: bp
        draw_deletion_boundaries(ax, del_start, del_end, plot_start, plot_end, to_x)
        s = max(del_start, plot_start)
        e = min(del_end, plot_end)
        if s < e:
            ax.axvspan(s, e, color="#3498db", alpha=0.14, zorder=0)


def draw_column_insulation(
    ax,
    wt_ins: tuple[np.ndarray, np.ndarray],
    cond_ins: tuple[np.ndarray, np.ndarray],
    *,
    wt_short: str,
    cond_short: str,
    plot_start: int,
    plot_end: int,
    del_start: int,
    del_end: int,
    show_deletion: bool,
    ins_window_kb: int,
    show_legend: bool,
) -> None:
    wt_x, wt_y = wt_ins
    cond_x, cond_y = cond_ins
    ax.plot(wt_x, wt_y, color="#111111", lw=1.6, label=wt_short, zorder=3)
    if cond_short != wt_short:
        ax.plot(cond_x, cond_y, color="#0066CC", lw=1.6, label=cond_short, zorder=3)
    ax.axhline(0, color="#cccccc", lw=0.6, zorder=1)
    if show_deletion:
        s = max(del_start, plot_start)
        e = min(del_end, plot_end)
        if s < e:
            ax.axvspan(s, e, color="#3498db", alpha=0.12, lw=0, zorder=0)
            ax.axvline(s, color="#111111", ls="--", lw=0.7, alpha=0.55, zorder=2)
            ax.axvline(e, color="#111111", ls="--", lw=0.7, alpha=0.55, zorder=2)
    ax.set_xlim(plot_start, plot_end)
    ax.xaxis.set_major_formatter(mb_axis_formatter())
    ax.set_ylim(-1.5, 1.0)
    ax.set_ylabel("Insulation", fontsize=7)
    ax.tick_params(labelsize=6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if show_legend:
        ax.legend(loc="upper right", fontsize=6, frameon=True, facecolor="white", edgecolor="#dddddd")
    ax.set_title(f"Insulation ({ins_window_kb} kb)", fontsize=7, loc="left", pad=2)


def plot_paper_locus_matrix(
    *,
    fragment_cache: dict[str, tuple[pd.DataFrame, np.ndarray]],
    frag_bins: pd.DataFrame,
    regions: pd.DataFrame,
    insulation_cache: dict[str, tuple[np.ndarray, np.ndarray]],
    del_start: int,
    del_end: int,
    output: Path,
    ins_window_kb: int,
    smooth_fragments: int,
) -> None:
    """Full capture composite: WT | DEL | INV with DEL-WT and INV-WT differentials."""
    plot_start, plot_end = CAPTURE_REGION
    extent = matrix_extent_bp(frag_bins)
    mb_fmt = mb_axis_formatter()

    ctrl_gt = "CTRL_WT/WT"
    wt_gt = "β-Thal_WT/WT"
    wt_short = "WT"
    columns = [
        {
            "abs_gt": wt_gt,
            "abs_short": "WT",
            "diff_tag": "WT-CTRL",
            "num_gt": wt_gt,
            "den_gt": ctrl_gt,
            "cond_short": "WT",
            "show_deletion": True,
        },
        {
            "abs_gt": "β-Thal_DEL/DEL",
            "abs_short": "DEL",
            "diff_tag": "DEL-WT",
            "num_gt": "β-Thal_DEL/DEL",
            "den_gt": wt_gt,
            "cond_short": "DEL",
            "show_deletion": True,
        },
        {
            "abs_gt": "β-Thal_INV/INV",
            "abs_short": "INV",
            "diff_tag": "INV-WT",
            "num_gt": "β-Thal_INV/INV",
            "den_gt": wt_gt,
            "cond_short": "INV",
            "show_deletion": False,
        },
    ]

    if wt_gt not in insulation_cache or wt_gt not in fragment_cache:
        return

    abs_mats = [fragment_cache[c["abs_gt"]][1] for c in columns if c["abs_gt"] in fragment_cache]
    abs_vmax = float(np.percentile(np.log1p(np.concatenate([m.ravel() for m in abs_mats])), 99.5))
    abs_vmax = max(abs_vmax, 1.0)

    diff_vmax_by_tag: dict[str, float] = {}
    for cfg in columns:
        num_gt = cfg["num_gt"]
        den_gt = cfg["den_gt"]
        if num_gt not in fragment_cache or den_gt not in fragment_cache:
            continue
        diff = differential_log2fc(
            fragment_cache[num_gt][1],
            fragment_cache[den_gt][1],
            ignore_diags=1,
            clip=None,
        )
        diff, _ = center_log2fc_regionally(diff, stat="median")
        diff_vmax_by_tag[cfg["diff_tag"]] = log2fc_color_limits(diff)
    shared_diff_vmax = max(diff_vmax_by_tag.values()) if diff_vmax_by_tag else 2.0

    fig = plt.figure(figsize=(18, 15.5), facecolor="white")
    gs = GridSpec(
        4,
        3,
        height_ratios=[4.0, 3.5, 1.15, 1.35],
        hspace=0.50,
        wspace=0.34,
        left=0.06,
        right=0.98,
        top=0.93,
        bottom=0.05,
    )

    for col, cfg in enumerate(columns):
        abs_gt = cfg["abs_gt"]
        if abs_gt not in fragment_cache:
            continue

        abs_mat = fragment_cache[abs_gt][1]
        ax_abs = fig.add_subplot(gs[0, col])
        im_abs = ax_abs.imshow(
            np.log1p(abs_mat),
            origin="upper",
            cmap=ABS_CMAP,
            vmin=0.0,
            vmax=abs_vmax,
            extent=extent,
            aspect="equal",
            interpolation="bilinear",
        )
        ax_abs.set_title(f"Absolute — {cfg['abs_short']}", fontsize=10, fontweight="bold", pad=8)
        if col == 0:
            ax_abs.set_ylabel("chr11 (Mb)", fontsize=8)
        ax_abs.tick_params(labelbottom=False, labelsize=7)
        ax_abs.xaxis.set_major_formatter(mb_fmt)
        ax_abs.yaxis.set_major_formatter(mb_fmt)
        cb_abs = fig.colorbar(im_abs, ax=ax_abs, fraction=0.046, pad=0.04, shrink=0.78)
        cb_abs.set_label("log1p RPM", fontsize=7)
        cb_abs.ax.tick_params(labelsize=6)

        ax_diff = fig.add_subplot(gs[1, col])
        num_gt = cfg["num_gt"]
        den_gt = cfg["den_gt"]
        if num_gt in fragment_cache and den_gt in fragment_cache:
            diff = differential_log2fc(
                fragment_cache[num_gt][1],
                fragment_cache[den_gt][1],
                ignore_diags=1,
                clip=None,
            )
            diff, _ = center_log2fc_regionally(diff, stat="median")
            col_vmax = diff_vmax_by_tag.get(cfg["diff_tag"], shared_diff_vmax)
            im_diff = ax_diff.imshow(
                diff,
                origin="upper",
                cmap=DIFF_CMAP,
                vmin=-col_vmax,
                vmax=col_vmax,
                extent=extent,
                aspect="equal",
                interpolation="bilinear",
            )
            ax_diff.set_title(
                f"log2 FC — {cfg['diff_tag']} (median-centered)",
                fontsize=10,
                fontweight="bold",
                pad=8,
            )
            if col == 0:
                ax_diff.set_ylabel("chr11 (Mb)", fontsize=8)
            ax_diff.tick_params(labelbottom=False, labelsize=7)
            ax_diff.xaxis.set_major_formatter(mb_fmt)
            ax_diff.yaxis.set_major_formatter(mb_fmt)
            if cfg["show_deletion"]:
                for coord in (del_start, del_end):
                    if plot_start <= coord <= plot_end:
                        ax_diff.axhline(coord, color="black", lw=0.7, alpha=0.45)
                        ax_diff.axvline(coord, color="black", lw=0.7, alpha=0.45)
            cb_diff = fig.colorbar(im_diff, ax=ax_diff, fraction=0.046, pad=0.04, shrink=0.78)
            cb_diff.set_label("Δ log2 FC", fontsize=7)
            cb_diff.ax.tick_params(labelsize=6)
        else:
            ax_diff.axis("off")

        ax_ann = fig.add_subplot(gs[2, col])
        draw_locus_annotation_track(
            ax_ann,
            regions,
            plot_start,
            plot_end,
            del_start=del_start,
            del_end=del_end,
            show_deletion=cfg["show_deletion"],
        )

        ax_ins = fig.add_subplot(gs[3, col])
        wt_ins = insulation_cache[wt_gt]
        num_gt = cfg["num_gt"]
        den_gt = cfg["den_gt"]
        if den_gt == wt_gt:
            comp_gt = num_gt
            comp_short = cfg["cond_short"]
        else:
            comp_gt = den_gt
            comp_short = GENOTYPE_SHORT.get(den_gt, den_gt)
        comp_ins = insulation_cache.get(comp_gt, wt_ins)
        draw_column_insulation(
            ax_ins,
            wt_ins,
            comp_ins,
            wt_short=wt_short,
            cond_short=comp_short,
            plot_start=plot_start,
            plot_end=plot_end,
            del_start=del_start,
            del_end=del_end,
            show_deletion=cfg["show_deletion"],
            ins_window_kb=ins_window_kb,
            show_legend=True,
        )
        ax_ins.set_xlabel("chr11 (Mb)", fontsize=8)

    fig.suptitle(
        f"Full capture — DpnII fragment matrices (RPM, {smooth_fragments}-fragment smooth)",
        fontsize=12,
        fontweight="bold",
        y=0.985,
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=200, facecolor="white")
    plt.close(fig)


def build_fragment_region_tracks(
    root: Path,
    *,
    h5: Path,
    tracks_ini: Path,
    genotype: str,
    display_name: str,
    smooth_fragments: int,
    is_del: bool,
    highlight_bed: Path,
    highlight_color: str,
    insulation_bedgraph: Path,
    tad_prefix: Path | None,
    matrix_depth: int,
    include_tad_score: bool,
) -> None:
    ref = root / "reference"
    title = (
        f"{genotype} — {display_name} "
        f"(DpnII fragments, RPM, {smooth_fragments}-fragment smooth)"
    )
    cmd = [
        sys.executable,
        str(root / "scripts/build_hicexplorer_tracks.py"),
        "--h5",
        str(h5),
        "--genes-bed",
        str(ref / "HBB_locus_genes.bed12"),
        "--title",
        title,
        "--depth",
        str(matrix_depth),
        "--insulation-bedgraph",
        str(insulation_bedgraph),
        "--highlight-bed",
        str(highlight_bed),
        "--highlight-title",
        display_name,
        "--highlight-color",
        highlight_color,
        "-o",
        str(tracks_ini),
    ]
    if include_tad_score and tad_prefix is not None:
        cmd += ["--tad-prefix", str(tad_prefix), "--include-tad-score"]
    else:
        cmd += ["--no-tad-score"]
    if is_del:
        cmd += ["--deletion-bed", str(ref / "HBB_deletion_interval.bed")]
    subprocess.run(cmd, check=True)


def compose_fragment_tads_panel(
    images: list[tuple[str, Path]],
    output: Path,
    *,
    display_name: str,
    plot_start: int,
    plot_end: int,
    smooth_fragments: int,
    flank_kb: int,
) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(20, 18))
    for ax, (genotype, path) in zip(axes.flatten(), images, strict=True):
        ax.imshow(mpimg.imread(path))
        ax.set_title(genotype, fontsize=11, fontweight="bold")
        ax.axis("off")
    fig.suptitle(
        f"{display_name} — all samples (DpnII fragments, RPM, {smooth_fragments}-fragment smooth, hicPlotTADs)\n"
        f"chr11:{plot_start:,}–{plot_end:,} (±{flank_kb} kb from bait)",
        fontsize=12,
        fontweight="bold",
        y=0.99,
    )
    fig.tight_layout()
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_fragment_region_tads_panel(
    *,
    root: Path,
    anchor_row: pd.Series,
    fragment_cache: dict[str, tuple[pd.DataFrame, np.ndarray]],
    samples: list[tuple[str, str]],
    output: Path,
    smooth_fragments: int,
    ins_window: int,
    flank_kb: int = 40,
) -> None:
    """2×2 hicPlotTADs panel per bait using DpnII fragment RPM matrices."""
    name = str(anchor_row["name"])
    display_name = str(anchor_row.get("display_name", DISPLAY_NAMES.get(name, name)))
    category = str(anchor_row.get("category", "region"))
    highlight_color = HIGHLIGHT_COLORS.get(category, "#f39c12")
    chrom = str(anchor_row["chrom"])
    feat_start, feat_end = int(anchor_row["start"]), int(anchor_row["end"])
    plot_start, plot_end = anchor_centered_window(anchor_row, flank_kb)
    plot_region = region_str(chrom, plot_start, plot_end)

    out_dir = output.parent / name
    out_dir.mkdir(parents=True, exist_ok=True)
    highlight_bed = out_dir / "feature.bed"
    write_feature_bed(highlight_bed, chrom, feat_start, feat_end, name)

    ref_bins, _ = next(iter(fragment_cache.values()))
    sub_bins, _ = subset_fragment_matrix(ref_bins, np.zeros((len(ref_bins), len(ref_bins))), plot_start, plot_end)
    if sub_bins.empty:
        return
    pseudo_binsize = effective_fragment_binsize(sub_bins)
    matrix_depth = matrix_depth_bp(plot_start, plot_end, pseudo_binsize)

    panel_inputs: list[tuple[str, Path]] = []
    for sid, genotype in samples:
        if genotype not in fragment_cache:
            continue
        frag_bins, full_mat = fragment_cache[genotype]
        sub_bins, sub_mat = subset_fragment_matrix(frag_bins, full_mat, plot_start, plot_end)
        if sub_bins.empty:
            continue

        sample_dir = out_dir / sid
        sample_dir.mkdir(parents=True, exist_ok=True)
        h5 = sample_dir / "capture.fragment.rpm.h5"
        write_region_h5(sub_bins, sub_mat, h5)

        tad_prefix = sample_dir / "capture.fragment.TAD"
        include_tad_score = run_hic_find_tads(h5, tad_prefix, pseudo_binsize)

        clr = cooler.Cooler(str(ensure_cool(root / "output", sid, SOURCE_BINSIZE)))
        insulation_bg = sample_dir / "insulation.exact.bedgraph"
        export_insulation_bedgraph(clr, chrom, plot_start, plot_end, ins_window, insulation_bg)

        tracks_ini = sample_dir / "tracks.fragment.ini"
        build_fragment_region_tracks(
            root,
            h5=h5,
            tracks_ini=tracks_ini,
            genotype=genotype,
            display_name=display_name,
            smooth_fragments=smooth_fragments,
            is_del="DEL" in genotype,
            highlight_bed=highlight_bed,
            highlight_color=highlight_color,
            insulation_bedgraph=insulation_bg,
            tad_prefix=tad_prefix if include_tad_score else None,
            matrix_depth=matrix_depth,
            include_tad_score=include_tad_score,
        )

        sample_png = sample_dir / "hicPlotTADs.fragment.png"
        run_region_hic_plot_tads(
            tracks_ini,
            plot_region,
            f"{genotype} — {display_name} (DpnII fragments, HiCExplorer)",
            sample_png,
        )
        panel_inputs.append((genotype, sample_png))
        print(f"Wrote {sample_png}")

    if len(panel_inputs) < 2:
        return

    ordered = [
        (g, p)
        for g in REGION_TADS_GENOTYPE_ORDER
        for gt, p in panel_inputs
        if gt == g
    ]
    compose_fragment_tads_panel(
        ordered,
        output,
        display_name=display_name,
        plot_start=plot_start,
        plot_end=plot_end,
        smooth_fragments=smooth_fragments,
        flank_kb=flank_kb,
    )
    print(f"Wrote {output}")


def plot_anchor_profiles(
    *,
    anchor_row: pd.Series,
    profiles: list[tuple[str, np.ndarray, np.ndarray]],
    genes: pd.DataFrame,
    deletion_bed: pd.DataFrame,
    output: Path,
    smooth_window: int,
) -> None:
    plot_start, plot_end = CAPTURE_REGION
    display_name = str(anchor_row["display_name"])
    vp_start = int(anchor_row["start"])
    vp_end = int(anchor_row["end"])
    vp_mid = (vp_start + vp_end) / 2

    profile_map = {g: (c, v) for g, c, v in profiles}
    ordered = [(g, *profile_map[g]) for g in GENOTYPE_ORDER if g in profile_map]
    if not ordered:
        return

    ymax = 0.0
    for _, centers, values in ordered:
        away = ~((centers >= vp_start) & (centers <= vp_end))
        if away.any():
            ymax = max(ymax, float(np.nanmax(values[away])))
        elif values.size:
            ymax = max(ymax, float(np.nanmax(values)))
    ymax = max(ymax * 1.12, 1.0)

    fig_h = 1.2 + len(ordered) * 1.05 + 0.8
    fig = plt.figure(figsize=(14, fig_h), facecolor="white")
    gs = GridSpec(len(ordered) + 1, 1, height_ratios=[1.0] * len(ordered) + [0.45], hspace=0.06)
    for i, (genotype, centers, values) in enumerate(ordered):
        ax = fig.add_subplot(gs[i, 0])
        if i > 0:
            ax.sharex(fig.axes[0])
        color = GENOTYPE_COLORS.get(genotype, "#333333")
        ax.fill_between(centers, 0, values, color=color, alpha=0.35, lw=0)
        ax.plot(centers, values, color=color, lw=1.0)
        ax.axvline(vp_mid, color="#666666", ls="--", lw=0.8, alpha=0.7)
        if genotype == "β-Thal_DEL/DEL":
            for _, row in deletion_bed.iterrows():
                s, e = int(row["start"]), int(row["end"])
                if e > plot_start and s < plot_end:
                    ax.axvspan(max(s, plot_start), min(e, plot_end), color="#111111", alpha=0.12, lw=0)
        ax.set_ylabel("RPM", fontsize=8)
        ax.set_ylim(0, ymax)
        ax.set_xlim(plot_start, plot_end)
        ax.text(1.01, 0.5, GENOTYPE_SHORT.get(genotype, genotype), transform=ax.transAxes, ha="left", va="center", fontsize=9, fontweight="bold")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(labelbottom=False)
        ax.grid(axis="y", alpha=0.15, lw=0.4)

    ax_g = fig.add_subplot(gs[-1, 0], sharex=fig.axes[0])
    draw_gene_row(ax_g, genes, plot_start, plot_end)
    ax_g.set_xlabel("chr11 position (bp)", fontsize=9)
    fig.suptitle(
        f"{display_name} viewpoint — full capture, DpnII fragments, RPM, {smooth_window}-fragment smooth",
        fontsize=11,
        y=0.995,
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_anchor_delta(
    *,
    anchor_row: pd.Series,
    num_profile: tuple[np.ndarray, np.ndarray],
    den_profile: tuple[np.ndarray, np.ndarray],
    comparison_tag: str,
    num_short: str,
    den_short: str,
    regions: pd.DataFrame,
    output: Path,
    smooth_window: int,
    plot_start: int | None = None,
    plot_end: int | None = None,
    x_axis: str = "genomic",
) -> None:
    if plot_start is None or plot_end is None:
        plot_start, plot_end = CAPTURE_REGION
    centers, num_values = num_profile
    _, den_values = den_profile
    log2fc = np.log2((num_values + 1.0) / (den_values + 1.0))
    vmax = float(np.nanpercentile(np.abs(log2fc[np.isfinite(log2fc)]), 98)) if np.isfinite(log2fc).any() else 1.0
    if comparison_tag == "WT-CTRL":
        vmax = min(max(vmax, 0.25), 1.5)
    else:
        vmax = min(max(vmax, 0.25), 3.0)

    anchor_bp = int(anchor_row["start"] + anchor_row["end"]) // 2
    fig = plt.figure(figsize=(14, 4.2), facecolor="white")
    gs = GridSpec(2, 1, height_ratios=[3.2, 1.05], hspace=0.10)
    ax = fig.add_subplot(gs[0, 0])
    pos = log2fc >= 0
    ax.fill_between(centers, 0, log2fc, where=pos, color="#CB181D", alpha=0.35, lw=0)
    ax.fill_between(centers, 0, log2fc, where=~pos, color="#08519C", alpha=0.35, lw=0)
    ax.plot(centers, log2fc, color="#333333", lw=0.9)
    ax.axhline(0, color="#888888", lw=0.6)
    ax.set_ylim(-vmax, vmax)
    ax.set_xlim(plot_start, plot_end)
    ax.set_ylabel("log2 FC", fontsize=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", alpha=0.15, lw=0.4)

    ax_r = fig.add_subplot(gs[1, 0], sharex=ax)
    draw_capture_c_region_track(
        ax_r,
        regions,
        plot_start,
        plot_end,
        anchor_bp=anchor_bp,
        viewpoint_start=int(anchor_row["start"]),
        viewpoint_end=int(anchor_row["end"]),
        x_axis=x_axis,
    )
    if x_axis == "genomic":
        ax_r.ticklabel_format(style="plain", axis="x")
    fig.suptitle(
        f"{anchor_row['display_name']} — {comparison_tag} ({num_short}/{den_short}), "
        f"fragment RPM, {smooth_window}-fragment smooth",
        fontsize=10,
        y=0.98,
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def matrix_extent(frag_bins: pd.DataFrame) -> list[float]:
    start = float(frag_bins["start"].min())
    end = float(frag_bins["end"].max())
    return [start / 1e6, end / 1e6, end / 1e6, start / 1e6]


def plot_fragment_heatmap(
    *,
    mat: np.ndarray,
    frag_bins: pd.DataFrame,
    title: str,
    cbar_label: str,
    output: Path,
    cmap,
    vmin: float,
    vmax: float,
    genes: pd.DataFrame,
    deletion_bed: pd.DataFrame | None = None,
) -> None:
    plot_start, plot_end = CAPTURE_REGION
    extent = matrix_extent(frag_bins)
    fig = plt.figure(figsize=(8.5, 9), facecolor="white")
    gs = GridSpec(2, 1, height_ratios=[10, 0.55], hspace=0.06)
    ax = fig.add_subplot(gs[0, 0])
    im = ax.imshow(
        mat,
        origin="upper",
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        extent=extent,
        aspect="equal",
        interpolation="bilinear",
    )
    ax.set_xlabel("chr11 (Mb)", fontsize=9)
    ax.set_ylabel("chr11 (Mb)", fontsize=9)
    if deletion_bed is not None:
        for _, row in deletion_bed.iterrows():
            s, e = int(row["start"]), int(row["end"])
            if e > plot_start and s < plot_end:
                for coord in (s / 1e6, e / 1e6):
                    ax.axhline(coord, color="black", lw=0.8, alpha=0.55)
                    ax.axvline(coord, color="black", lw=0.8, alpha=0.55)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=cbar_label)
    ax.set_title(title, fontsize=10)

    ax_g = fig.add_subplot(gs[1, 0])
    draw_gene_row(ax_g, genes, plot_start, plot_end)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_fragment_triptych(
    *,
    den_mat: np.ndarray,
    num_mat: np.ndarray,
    diff_mat: np.ndarray,
    frag_bins: pd.DataFrame,
    comparison_tag: str,
    den_short: str,
    num_short: str,
    diff_vmax: float,
    genes: pd.DataFrame,
    deletion_bed: pd.DataFrame,
    output: Path,
) -> None:
    abs_vmax = float(np.percentile(np.log1p(np.concatenate([den_mat.ravel(), num_mat.ravel()])), 99.5))
    abs_vmax = max(abs_vmax, 1.0)
    extent = matrix_extent(frag_bins)
    plot_start, plot_end = CAPTURE_REGION

    fig = plt.figure(figsize=(16, 5.5), facecolor="white")
    gs = GridSpec(2, 3, height_ratios=[8, 0.55], width_ratios=[1, 1, 1], hspace=0.12, wspace=0.22)
    panels = [
        (np.log1p(den_mat), f"Absolute — {den_short}", ABS_CMAP, 0.0, abs_vmax, "log1p RPM"),
        (np.log1p(num_mat), f"Absolute — {num_short}", ABS_CMAP, 0.0, abs_vmax, "log1p RPM"),
        (diff_mat, f"log2 FC — {num_short}/{den_short}", DIFF_CMAP, -diff_vmax, diff_vmax, "log2 FC"),
    ]
    for col, (data, title, cmap, vmin, vmax, cbar_label) in enumerate(panels):
        ax = fig.add_subplot(gs[0, col])
        im = ax.imshow(
            data,
            origin="upper",
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
            extent=extent,
            aspect="equal",
            interpolation="bilinear",
        )
        ax.set_title(title, fontsize=9)
        ax.set_xlabel("chr11 (Mb)", fontsize=8)
        if col == 0:
            ax.set_ylabel("chr11 (Mb)", fontsize=8)
        if "DEL" in comparison_tag:
            for _, row in deletion_bed.iterrows():
                s, e = int(row["start"]), int(row["end"])
                if e > plot_start and s < plot_end:
                    for coord in (s / 1e6, e / 1e6):
                        ax.axhline(coord, color="black", lw=0.7, alpha=0.5)
                        ax.axvline(coord, color="black", lw=0.7, alpha=0.5)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=cbar_label)

    ax_g = fig.add_subplot(gs[1, :])
    draw_gene_row(ax_g, genes, plot_start, plot_end)
    fig.suptitle(
        f"{comparison_tag} — full capture, DpnII fragment matrix, RPM, 7-fragment smooth",
        fontsize=11,
        y=1.02,
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def write_readme(out_dir: Path, manifest: list[str]) -> None:
    lines = [
        "# Fragment-resolution capture panels",
        "",
        "Collaborator-aligned processing:",
        "- **Region:** full capture (chr11:5,122,798–5,382,150)",
        "- **Resolution:** DpnII restriction fragments (~400–500 bp)",
        "- **Normalization:** RPM (scaled to 1M reads in region)",
        "- **Smoothing:** 7-fragment running mean",
        "",
        "See **`METHODS.md`** for a full methods description of both figure types.",
        "",
        "## Folders",
        "",
        "| Folder | Content |",
        "|--------|---------|",
        "| `profiles/paper/` | **Paper Fig. 2** — bait-centered zoom (±140 kb), y-capped |",
        "| `profiles/paper/wide/` | Wide view (+145 … −110 flank controls), uncapped |",
        "| `profiles/paper/locus/` | Locus zoom (3'HS1 → 5'HS5), y-capped |",
        "| `profiles/paper/overview/` | Capture-window overview per anchor (uncapped) |",
        "| `profiles/absolute/` | Per-anchor genotype profiles (RPM) |",
        "| `profiles/differential/` | Per-anchor pairwise log2FC profiles |",
        "| `profiles/validation/` | WT−CTRL validation profiles (full capture) |",
        "| `matrices/paper/` | **Paper-style locus** — absolute row + differential row |",
        "| `matrices/absolute/` | Full capture 2D fragment contact maps |",
        "| `matrices/compare/` | Absolute + differential triptychs |",
        "",
        "## Files",
        "",
    ]
    lines.extend(f"- `{p}`" for p in manifest)
    (out_dir / "README.md").write_text("\n".join(lines) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Fragment-resolution capture Hi-C panels (RPM, 7-fragment smooth).")
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--output-dir", type=Path, default=Path("output/hicexplorer/fragment_panels"))
    parser.add_argument("--smooth-fragments", type=int, default=SMOOTH_FRAGMENTS)
    parser.add_argument("--exclude-ctrl", action="store_true", help="Omit CTRL_WT/WT from panels")
    parser.add_argument("--skip-profiles", action="store_true")
    parser.add_argument("--skip-matrices", action="store_true")
    parser.add_argument(
        "--anchors",
        default="reference/HBB_3c_anchors.tsv",
        help="Anchor table for 1D profiles",
    )
    args = parser.parse_args()

    root = args.root.resolve()
    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest: list[str] = []

    samples = load_samples(root / "reference" / "sample_metadata.tsv")
    sample_by_genotype = {g: sid for sid, g in samples}
    genes = load_genes(root)
    deletion_bed = load_deletion_bed(root)
    plot_start, plot_end = CAPTURE_REGION
    cuts = fetch_dpnii_sites("chr11", plot_start, plot_end, root)
    anchors = load_anchors(root / args.anchors)
    regions = load_annotation_regions(root, root / "reference" / "HBB_4c_regions.tsv")
    globin_genes = load_globin_genes(root / "reference" / "HBB_globin_genes.bed")
    del_row = pd.read_csv(root / "reference" / "HBB_edited_regions.tsv", sep="\t")
    del_74 = del_row[del_row["name"] == "DEL_7.4kb"].iloc[0]
    del_start, del_end = int(del_74["start"]), int(del_74["end"])
    fragments = restriction_fragments(cuts, plot_start, plot_end)
    feature_fragments = fragments_with_features(fragments, regions)

    genotypes = list(GENOTYPE_ORDER)
    if args.exclude_ctrl:
        genotypes = [g for g in genotypes if g != "CTRL_WT/WT"]
    paper_genotypes = [g for g in PAPER_GENOTYPE_ORDER if g in genotypes]

    # Cache fragment matrices per sample
    fragment_cache: dict[str, tuple[pd.DataFrame, np.ndarray]] = {}
    profile_cache: dict[tuple[str, str], tuple[np.ndarray, np.ndarray]] = {}
    profile_cache_raw: dict[tuple[str, str], tuple[np.ndarray, np.ndarray]] = {}

    for genotype in genotypes:
        sid = sample_by_genotype.get(genotype)
        if sid is None:
            continue
        clr = cooler.Cooler(str(ensure_cool(root / "output", sid, SOURCE_BINSIZE)))
        if not args.skip_matrices:
            fragment_cache[genotype] = build_fragment_matrix(
                clr, root, smooth_window=args.smooth_fragments
            )
        if not args.skip_profiles:
            for _, anchor in anchors.iterrows():
                skip = str(anchor.get("skip_genotypes", "") or "").strip()
                if skip and genotype == skip:
                    continue
                key = (genotype, str(anchor["name"]))
                vp_mid = (int(anchor["start"]) + int(anchor["end"])) // 2
                if vp_mid < plot_start or vp_mid > plot_end:
                    prof_start, prof_end = PAPER_WIDE_WINDOW
                    prof_cuts = fetch_dpnii_sites("chr11", prof_start, prof_end, root)
                else:
                    prof_start, prof_end = plot_start, plot_end
                    prof_cuts = cuts
                try:
                    profile_cache[key] = profile_for_anchor(
                        clr,
                        anchor,
                        prof_cuts,
                        smooth_window=args.smooth_fragments,
                        normalize="rpm",
                        plot_start=prof_start,
                        plot_end=prof_end,
                    )
                    profile_cache_raw[key] = profile_for_anchor(
                        clr,
                        anchor,
                        prof_cuts,
                        smooth_window=args.smooth_fragments,
                        normalize="raw",
                        apply_smooth=False,
                        plot_start=prof_start,
                        plot_end=prof_end,
                    )
                except ValueError as exc:
                    print(f"SKIP cache {anchor['name']} ({genotype}): {exc}")

    if not args.skip_matrices and fragment_cache:
        abs_dir = out_dir / "matrices" / "absolute"
        cmp_dir = out_dir / "matrices" / "compare"
        frag_bins = next(iter(fragment_cache.values()))[0]

        for genotype in genotypes:
            if genotype not in fragment_cache:
                continue
            _, mat = fragment_cache[genotype]
            short = GENOTYPE_SHORT.get(genotype, genotype)
            out = abs_dir / f"{short}.capture.fragment.rpm.png"
            plot_fragment_heatmap(
                mat=mat,
                frag_bins=frag_bins,
                title=f"{short} — capture fragment matrix (RPM, {args.smooth_fragments}-fragment smooth)",
                cbar_label="RPM",
                output=out,
                cmap=ABS_CMAP,
                vmin=0.0,
                vmax=float(np.percentile(mat, 99.5)),
                genes=genes,
                deletion_bed=deletion_bed if genotype == "β-Thal_DEL/DEL" else None,
            )
            rel = str(out.relative_to(out_dir))
            manifest.append(rel)
            print(f"Wrote {out}")

        for tag, (num_g, den_g) in PRIMARY_COMPARISONS.items():
            if num_g not in fragment_cache or den_g not in fragment_cache:
                continue
            _, den_mat = fragment_cache[den_g]
            _, num_mat = fragment_cache[num_g]
            diff = differential_log2fc(num_mat, den_mat, ignore_diags=1, clip=None)
            diff_vmax = log2fc_color_limits(diff)
            num_short = GENOTYPE_SHORT[num_g]
            den_short = GENOTYPE_SHORT[den_g]
            out = cmp_dir / f"{tag}.capture.fragment.triptych.png"
            plot_fragment_triptych(
                den_mat=den_mat,
                num_mat=num_mat,
                diff_mat=diff,
                frag_bins=frag_bins,
                comparison_tag=tag,
                den_short=den_short,
                num_short=num_short,
                diff_vmax=diff_vmax,
                genes=genes,
                deletion_bed=deletion_bed,
                output=out,
            )
            rel = str(out.relative_to(out_dir))
            manifest.append(rel)
            print(f"Wrote {out}")

        paper_mat = out_dir / "matrices" / "paper" / "locus.capture.fragment.paper.png"
        ins_window = pick_insulation_window(SOURCE_BINSIZE)
        insulation_cache: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        for ins_gt in ("CTRL_WT/WT", "β-Thal_WT/WT", "β-Thal_DEL/DEL", "β-Thal_INV/INV"):
            ins_sid = sample_by_genotype.get(ins_gt)
            if ins_sid is None:
                continue
            ins_clr = cooler.Cooler(str(ensure_cool(root / "output", ins_sid, SOURCE_BINSIZE)))
            _, _, ins_centers, ins_scores = compute_insulation(
                ins_clr, "chr11", plot_start, plot_end, ins_window
            )
            insulation_cache[ins_gt] = (ins_centers, ins_scores)
        plot_paper_locus_matrix(
            fragment_cache=fragment_cache,
            frag_bins=frag_bins,
            regions=regions,
            insulation_cache=insulation_cache,
            del_start=del_start,
            del_end=del_end,
            output=paper_mat,
            ins_window_kb=ins_window // 1000,
            smooth_fragments=args.smooth_fragments,
        )
        manifest.append(str(paper_mat.relative_to(out_dir)))
        print(f"Wrote {paper_mat}")

    if not args.skip_profiles:
        paper_dir = out_dir / "profiles" / "paper"
        overview_dir = paper_dir / "overview"
        wide_dir = paper_dir / "wide"
        locus_dir = paper_dir / "locus"
        abs_dir = out_dir / "profiles" / "absolute"
        diff_dir = out_dir / "profiles" / "differential"
        ins_window = pick_insulation_window(SOURCE_BINSIZE)
        capture_start, capture_end = PAPER_PROFILE_WINDOW
        wide_start, wide_end = PAPER_WIDE_WINDOW
        locus_start, locus_end = PAPER_LOCUS_ZOOM
        wide_kb = (wide_end - wide_start) // 1000
        locus_kb = (locus_end - locus_start) // 1000
        cuts_wide = fetch_dpnii_sites("chr11", wide_start, wide_end, root)
        cuts_locus = fetch_dpnii_sites("chr11", locus_start, locus_end, root)
        frags_wide = fragments_with_features(
            restriction_fragments(cuts_wide, wide_start, wide_end),
            regions,
        )
        frags_locus = fragments_with_features(
            restriction_fragments(cuts_locus, locus_start, locus_end),
            regions,
        )
        overview_label_suffix = f"DpnII fragments, {PAPER_OVERVIEW_SMOOTH}-fragment smooth, per 10k"
        zoom_label_suffix = f"DpnII fragment bins, {PAPER_ZOOM_SMOOTH}-fragment smooth, per 10k"
        for _, anchor in anchors.iterrows():
            name = str(anchor["name"])

            wide_raw = safe_collect_anchor_raw_profiles(
                anchor_row=anchor,
                paper_genotypes=paper_genotypes,
                sample_by_genotype=sample_by_genotype,
                root=root,
                cuts=cuts_wide,
                plot_start=wide_start,
                plot_end=wide_end,
                smooth_window=PAPER_OVERVIEW_SMOOTH,
            )
            if wide_raw is not None:
                wide_out = wide_dir / f"{name}.capture.fragment.paper.png"
                plot_paper_composite_anchor(
                    anchor_row=anchor,
                    raw_profiles=wide_raw,
                    regions=regions,
                    genes=globin_genes,
                    del_start=del_start,
                    del_end=del_end,
                    cuts=cuts_wide,
                    feature_fragments=frags_wide,
                    output=wide_out,
                    smooth_window=PAPER_OVERVIEW_SMOOTH,
                    plot_start=wide_start,
                    plot_end=wide_end,
                    window_label_text=(
                        f"wide (+145 … −110; {wide_kb} kb), {overview_label_suffix}"
                    ),
                    cap_ylim=False,
                    x_axis="genomic",
                )
                manifest.append(str(wide_out.relative_to(out_dir)))
                print(f"Wrote {wide_out}")

            locus_raw = safe_collect_anchor_raw_profiles(
                anchor_row=anchor,
                paper_genotypes=paper_genotypes,
                sample_by_genotype=sample_by_genotype,
                root=root,
                cuts=cuts_locus,
                plot_start=locus_start,
                plot_end=locus_end,
                smooth_window=PAPER_ZOOM_SMOOTH,
            )
            if locus_raw is not None:
                locus_out = locus_dir / f"{name}.capture.fragment.paper.png"
                plot_paper_composite_anchor(
                    anchor_row=anchor,
                    raw_profiles=locus_raw,
                    regions=regions,
                    genes=globin_genes,
                    del_start=del_start,
                    del_end=del_end,
                    cuts=cuts_locus,
                    feature_fragments=frags_locus,
                    output=locus_out,
                    smooth_window=PAPER_ZOOM_SMOOTH,
                    plot_start=locus_start,
                    plot_end=locus_end,
                    window_label_text=(
                        f"locus 3'HS1 → 5'HS5 ({locus_kb} kb), {zoom_label_suffix}"
                    ),
                    cap_ylim=True,
                    x_axis="genomic",
                )
                manifest.append(str(locus_out.relative_to(out_dir)))
                print(f"Wrote {locus_out}")

            overview_raw = safe_collect_anchor_raw_profiles(
                anchor_row=anchor,
                paper_genotypes=paper_genotypes,
                sample_by_genotype=sample_by_genotype,
                root=root,
                cuts=cuts,
                plot_start=capture_start,
                plot_end=capture_end,
                smooth_window=PAPER_OVERVIEW_SMOOTH,
            )
            if overview_raw is None:
                continue

            overview_out = overview_dir / f"{name}.capture.fragment.paper.png"
            plot_paper_composite_anchor(
                anchor_row=anchor,
                raw_profiles=overview_raw,
                regions=regions,
                genes=globin_genes,
                del_start=del_start,
                del_end=del_end,
                cuts=cuts,
                feature_fragments=feature_fragments,
                output=overview_out,
                smooth_window=PAPER_OVERVIEW_SMOOTH,
                plot_start=capture_start,
                plot_end=capture_end,
                window_label_text=f"full capture ({CAPTURE_WIDTH_KB} kb), {overview_label_suffix}",
                cap_ylim=False,
                x_axis="genomic",
            )
            manifest.append(str(overview_out.relative_to(out_dir)))
            print(f"Wrote {overview_out}")

            validation_dir = out_dir / "profiles" / "validation"
            ctrl_key = ("CTRL_WT/WT", name)
            wt_key = (REF_GENOTYPE, name)
            if ctrl_key in profile_cache and wt_key in profile_cache:
                validation_out = validation_dir / f"{name}.WT-CTRL.full_capture.png"
                plot_anchor_delta(
                    anchor_row=anchor,
                    num_profile=profile_cache[wt_key],
                    den_profile=profile_cache[ctrl_key],
                    comparison_tag="WT-CTRL",
                    num_short=GENOTYPE_SHORT[REF_GENOTYPE],
                    den_short=GENOTYPE_SHORT["CTRL_WT/WT"],
                    regions=regions,
                    output=validation_out,
                    smooth_window=PAPER_OVERVIEW_SMOOTH,
                    plot_start=capture_start,
                    plot_end=capture_end,
                    x_axis="genomic",
                )
                manifest.append(str(validation_out.relative_to(out_dir)))
                print(f"Wrote {validation_out}")

            zoom_start, zoom_end = plot_window(
                anchor,
                PAPER_PROFILE_FLANK_KB * 1000,
                full_locus=False,
                zoom_region=None,
            )
            zoom_raw = safe_collect_anchor_raw_profiles(
                anchor_row=anchor,
                paper_genotypes=paper_genotypes,
                sample_by_genotype=sample_by_genotype,
                root=root,
                cuts=cuts,
                plot_start=zoom_start,
                plot_end=zoom_end,
                smooth_window=PAPER_ZOOM_SMOOTH,
            )
            if zoom_raw is None:
                continue

            zoom_kb = (zoom_end - zoom_start) // 1000
            paper_out = paper_dir / f"{name}.capture.fragment.paper.png"
            plot_paper_composite_anchor(
                anchor_row=anchor,
                raw_profiles=zoom_raw,
                regions=regions,
                genes=globin_genes,
                del_start=del_start,
                del_end=del_end,
                cuts=cuts,
                feature_fragments=feature_fragments,
                output=paper_out,
                smooth_window=PAPER_ZOOM_SMOOTH,
                plot_start=zoom_start,
                plot_end=zoom_end,
                window_label_text=(
                    f"±{PAPER_PROFILE_FLANK_KB} kb from bait ({zoom_kb} kb), {zoom_label_suffix}"
                ),
                cap_ylim=True,
                x_axis="distance",
            )
            manifest.append(str(paper_out.relative_to(out_dir)))
            print(f"Wrote {paper_out}")

            profiles = []
            for genotype in paper_genotypes:
                key = (genotype, name)
                skip = str(anchor.get("skip_genotypes", "") or "").strip()
                if skip and genotype == skip:
                    continue
                if key in profile_cache:
                    profiles.append((genotype, *profile_cache[key]))
            if not profile_cache:
                continue
            out = abs_dir / f"{name}.capture.fragment.rpm.png"
            plot_anchor_profiles(
                anchor_row=anchor,
                profiles=profiles,
                genes=genes,
                deletion_bed=deletion_bed,
                output=out,
                smooth_window=args.smooth_fragments,
            )
            rel = str(out.relative_to(out_dir))
            manifest.append(rel)
            print(f"Wrote {out}")

            for tag, (num_g, den_g) in PRIMARY_COMPARISONS.items():
                num_key = (num_g, name)
                den_key = (den_g, name)
                if num_key not in profile_cache or den_key not in profile_cache:
                    continue
                skip = str(anchor.get("skip_genotypes", "") or "").strip()
                if skip and (num_g == skip or den_g == skip):
                    continue
                num_short = GENOTYPE_SHORT[num_g]
                den_short = GENOTYPE_SHORT[den_g]
                delta_out = diff_dir / f"{name}.{tag}.fragment.log2fc.png"
                plot_anchor_delta(
                    anchor_row=anchor,
                    num_profile=profile_cache[num_key],
                    den_profile=profile_cache[den_key],
                    comparison_tag=tag,
                    num_short=num_short,
                    den_short=den_short,
                    regions=regions,
                    output=delta_out,
                    smooth_window=args.smooth_fragments,
                    plot_start=zoom_start,
                    plot_end=zoom_end,
                    x_axis="distance",
                )
                rel = str(delta_out.relative_to(out_dir))
                manifest.append(rel)
                print(f"Wrote {delta_out}")

    write_readme(out_dir, manifest)
    print(f"\nDone. Index: {out_dir / 'README.md'}")


if __name__ == "__main__":
    main()

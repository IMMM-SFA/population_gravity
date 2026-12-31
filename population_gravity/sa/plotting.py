"""Matplotlib figures for global sensitivity analysis results."""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple

import matplotlib.colors as mcolors
from matplotlib.colors import ListedColormap, LogNorm, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from population_gravity.sa.metrics import HEADLINE_METRICS, METRIC_LABELS
from population_gravity.sa.problem import (
    DECADES,
    FACTOR_COLORS,
    FACTOR_NAMES,
    FACTOR_SHORT_LABELS,
    FACTOR_SPECS,
    STATE_ARCHETYPES,
    STATE_DISPLAY_ORDER,
)


def apply_publication_style() -> None:
    """Set the Matplotlib defaults used by the figures in this module."""
    plt.rcParams.update(
        {
            "figure.dpi": 125,
            "savefig.dpi": 150,
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )


def _state_label(st: str) -> str:
    info = STATE_ARCHETYPES.get(st, {})
    return info.get("display_name", st.replace("_", " ").title())


def _state_abbr(st: str) -> str:
    return STATE_ARCHETYPES.get(st, {}).get("abbr", st[:2].upper())


def _smart_1km_grid(
    spatial_1km: Dict[str, Any],
    values_1d: np.ndarray,
    state: str,
    pad: int = 8,
) -> np.ndarray:
    """Project a 1D within-state array onto a tightly cropped 2D canvas (NaN outside state).

    For ``hawaii``, crops tightly around the main populated archipelago (excluding
    uninhabited Northwestern Hawaiian atolls >500 km northwest) so Oahu, Maui,
    Kauai, and the Big Island fill the map panel legibly.
    """
    rows_w = spatial_1km["rows_w"].astype(np.int64)
    cols_w = spatial_1km["cols_w"].astype(np.int64)
    h, w = int(spatial_1km["raster_shape"][0]), int(spatial_1km["raster_shape"][1])

    if state == "hawaii":
        pop10 = spatial_1km["total_2010_w"]
        active = pop10 > 0.0
        r_src, c_src = (rows_w[active], cols_w[active]) if np.any(active) else (rows_w, cols_w)
    else:
        r_src, c_src = rows_w, cols_w

    r0 = max(0, int(r_src.min()) - pad)
    r1 = min(h, int(r_src.max()) + pad + 1)
    c0 = max(0, int(c_src.min()) - pad)
    c1 = min(w, int(c_src.max()) + pad + 1)

    grid = np.full((r1 - r0, c1 - c0), np.nan, dtype=np.float64)
    in_box = (rows_w >= r0) & (rows_w < r1) & (cols_w >= c0) & (cols_w < c1)
    grid[rows_w[in_box] - r0, cols_w[in_box] - c0] = values_1d[in_box]
    return grid


def _smart_tile_grid(
    spatial_tiles: Dict[str, Any],
    tile_values: np.ndarray,
    state: str,
    fill_val: float = np.nan,
) -> np.ndarray:
    """Project a 1D tile array onto a 2D tile canvas (tightly cropped for Hawaii)."""
    tr = spatial_tiles["tile_rows"].astype(np.int64)
    tc = spatial_tiles["tile_cols"].astype(np.int64)
    th, tw = int(spatial_tiles["tile_grid_shape"][0]), int(spatial_tiles["tile_grid_shape"][1])

    if state == "hawaii":
        mean_ref = spatial_tiles.get("total_2100_mean", spatial_tiles.get("total_2020_mean"))
        active = mean_ref > 1.0 if mean_ref is not None else np.ones(tr.size, dtype=bool)
        r_src, c_src = (tr[active], tc[active]) if np.any(active) else (tr, tc)
        pad = 2
        r0, r1 = max(0, int(r_src.min()) - pad), min(th, int(r_src.max()) + pad + 1)
        c0, c1 = max(0, int(c_src.min()) - pad), min(tw, int(c_src.max()) + pad + 1)
    else:
        r0, r1, c0, c1 = 0, th, 0, tw

    grid = np.full((r1 - r0, c1 - c0), fill_val, dtype=np.float64)
    in_box = (tr >= r0) & (tr < r1) & (tc >= c0) & (tc < c1)
    grid[tr[in_box] - r0, tc[in_box] - c0] = tile_values[in_box]
    return grid


# ---------------------------------------------------------------------------
# Visual 1: 8-State Geographic & Buffer Exposure Overview
# ---------------------------------------------------------------------------
def plot_8state_overview(
    results_by_state: Dict[str, Dict[str, Any]],
    states: Sequence[str] = STATE_DISPLAY_ORDER,
) -> plt.Figure:
    """Map 2010 population density and compare each state's exterior buffer population.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    states
        States to plot, in display order. States without results are skipped.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    avail = [s for s in states if s in results_by_state]
    fig = plt.figure(figsize=(15.5, 9.2))
    gs = fig.add_gridspec(3, 4, height_ratios=[1.0, 1.0, 0.58], hspace=0.34, wspace=0.18)

    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad("#f2f3f5")
    norm = LogNorm(vmin=1.0, vmax=5000.0)

    im = None
    for idx, st in enumerate(avail[:8]):
        ax = fig.add_subplot(gs[idx // 4, idx % 4])
        sp = results_by_state[st]["spatial_1km"]
        m = results_by_state[st]["manifest"]
        g = _smart_1km_grid(sp, sp["total_2010_w"], st)
        g_plot = np.where(np.isnan(g), np.nan, np.maximum(g, 0.5))
        im = ax.imshow(g_plot, cmap=cmap, norm=norm, interpolation="nearest")
        urb_pct = 100.0 * m["urban_2010_pop"] / max(m["total_2010_pop"], 1.0)
        ax.set_title(
            f"{_state_label(st)} ({m['n_within_cells']:,} km²)\n"
            f"Pop: {m['total_2010_pop']/1e6:.2f}M ({urb_pct:.0f}% urb) | Buf: {m['buffer_to_state_ratio']:.1f}×",
            fontsize=8.8,
        )
        ax.set_xticks([])
        ax.set_yticks([])

    cbar_ax = fig.add_axes([0.925, 0.36, 0.014, 0.52])
    if im is not None:
        cbar = fig.colorbar(im, cax=cbar_ax)
        cbar.set_label("2010 Total Pop Density (persons / km², log)", fontsize=9)

    ax_b = fig.add_subplot(gs[2, :])
    ratios = [results_by_state[s]["manifest"]["buffer_to_state_ratio"] for s in avail]
    order = np.argsort(ratios)[::-1]
    st_ord = [avail[i] for i in order]
    rat_ord = [ratios[i] for i in order]
    colors = ["#c51b7d" if r >= 3.0 else ("#9467bd" if r >= 0.3 else "#1f77b4") for r in rat_ord]
    bars = ax_b.bar([_state_label(s) for s in st_ord], rat_ord, color=colors, edgecolor="#333333", linewidth=0.6)
    ax_b.set_ylabel("Exterior 100 km Buffer /\nState Pop Ratio (2010)")
    ax_b.set_title("Cross-Border Spillover Exposure Across the 8 Target States (Hawaii = Natural Negative Control)")
    ax_b.grid(axis="y", alpha=0.3, linestyle="--")
    for bar, r in zip(bars, rat_ord):
        ax_b.text(bar.get_x() + bar.get_width() / 2.0, r + 0.35, f"{r:.2f}×", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax_b.set_ylim(0, max(rat_ord) * 1.18)

    fig.suptitle("Figure 1 — Eight-State Geographic Archetypes, 2010 1 km Density & 100 km Buffer Exposure", fontsize=12.5, fontweight="bold", y=0.98)
    return fig


# ---------------------------------------------------------------------------
# Visual 2 & 3: Sampling Space-Filling & Sobol Convergence + Runtime Profile
# ---------------------------------------------------------------------------
def plot_convergence_and_runtime(
    results_by_state: Dict[str, Dict[str, Any]],
    focus_state: str = "vermont",
    decade: int = 2100,
    metrics: Sequence[str] = ("gini_total", "footprint_urban", "redistribution_total"),
) -> plt.Figure:
    """Plot total-order indices against sample size, and run time by state.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    focus_state
        State whose convergence is plotted.
    decade
        Projection year to plot. Must be one of ``SPATIAL_SNAPSHOT_DECADES``.
    metrics
        Up to three metrics to plot. Convergence is stored for ``HEADLINE_METRICS`` only.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    fig, axes = plt.subplots(1, 4, figsize=(16.5, 4.2))
    conv = results_by_state[focus_state]["convergence"]
    sub_d = conv[conv["decade"] == decade]

    for ax, met in zip(axes[:3], metrics):
        dm = sub_d[sub_d["metric"] == met]
        # Plot top 5 factors by final ST
        final_n = dm["N_sub"].max()
        top_factors = (
            dm[dm["N_sub"] == final_n]
            .sort_values("ST", ascending=False)["factor"]
            .head(5)
            .tolist()
        )
        for fac in top_factors:
            df_f = dm[dm["factor"] == fac].sort_values("N_sub")
            c = FACTOR_COLORS[fac]
            ax.plot(df_f["N_sub"], df_f["ST"], marker="o", linewidth=1.8, color=c, label=FACTOR_SHORT_LABELS[fac])
            ax.fill_between(
                df_f["N_sub"],
                np.clip(df_f["ST"] - df_f["ST_conf"], 0, 1.2),
                np.clip(df_f["ST"] + df_f["ST_conf"], 0, 1.2),
                color=c,
                alpha=0.18,
            )
        ax.set_xscale("log", base=2)
        ax.set_xticks(sorted(dm["N_sub"].unique()))
        ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
        ax.set_xlabel("Base Sobol Sample Size N")
        ax.set_ylabel("Total-Order Sobol Index (ST ± 95% CI)")
        ax.set_title(f"{_state_label(focus_state)} ({decade})\n{METRIC_LABELS[met]}", fontsize=9.2)
        ax.grid(alpha=0.3, linestyle="--")
        ax.legend(frameon=False, fontsize=7.5, loc="best")

    # Panel 4: Actual wall-clock time per state across all 8 states
    ax_t = axes[3]
    avail = [s for s in STATE_DISPLAY_ORDER if s in results_by_state]
    mins = [results_by_state[s]["manifest"]["timing_seconds"]["total"] / 60.0 for s in avail]
    order = np.argsort(mins)
    ax_t.barh(
        [_state_abbr(avail[i]) for i in order],
        [mins[i] for i in order],
        color="#2b6cb0",
        alpha=0.88,
        edgecolor="#222222",
        linewidth=0.5,
    )
    for idx_y, i in enumerate(order):
        ax_t.text(mins[i] + 0.15, idx_y, f"{mins[i]:.1f}m", va="center", fontsize=8)
    ax_t.set_xlabel("Wall-Clock Time (minutes)")
    ax_t.set_title(f"8-State Total Runtime\n(Sum: {sum(mins):.1f} min, N={results_by_state[avail[0]]['manifest']['N']})", fontsize=9.2)
    ax_t.set_xlim(0, max(mins) * 1.25)
    ax_t.grid(axis="x", alpha=0.3, linestyle="--")

    fig.suptitle("Figure 2 — Sobol Convergence Verification (95% Bootstrap CIs) & Empirical 8-State Wall-Clock Runtime", fontsize=12, fontweight="bold", y=1.02)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Visual 4: Morris Elementary Effects Screening (mu* vs sigma + signed mu)
# ---------------------------------------------------------------------------
def plot_morris_screening(
    results_by_state: Dict[str, Dict[str, Any]],
    state: str = "vermont",
    decade: int = 2100,
    scatter_metrics: Sequence[str] = ("gini_total", "footprint_urban", "redistribution_total"),
) -> plt.Figure:
    """Plot Morris importance against interaction strength, with effect direction.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    state
        State to plot.
    decade
        Projection year to plot. Must be one of ``DECADES``.
    scatter_metrics
        Up to three metrics for the scatter panels.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    mor = results_by_state[state]["morris_indices"]
    sub = mor[mor["decade"] == decade]

    fig = plt.figure(figsize=(17.6, 5.6))
    gs = fig.add_gridspec(1, 4, width_ratios=[1.0, 1.0, 1.0, 1.35], wspace=0.52)

    for idx, met in enumerate(scatter_metrics):
        ax = fig.add_subplot(gs[0, idx])
        dm = sub[sub["metric"] == met]
        xmax = max(float(dm["mu_star"].max()) * 1.24, 1e-6)
        ymax = max(float(dm["sigma"].max()) * 1.24, 1e-6)
        xs = np.linspace(0, xmax, 50)
        ax.plot(xs, 0.5 * xs, linestyle=":", color="#888888", linewidth=1.0, label="σ/μ* = 0.5")
        ax.plot(xs, 1.0 * xs, linestyle="--", color="#444444", linewidth=1.0, label="σ/μ* = 1.0")
        ax.fill_between(xs, xs, ymax, color="#fee8c8", alpha=0.28)

        for _, row in dm.iterrows():
            fac = row["factor"]
            ax.scatter(
                row["mu_star"],
                row["sigma"],
                s=75,
                color=FACTOR_COLORS[fac],
                edgecolor="#222222",
                linewidth=0.7,
                zorder=4,
            )
            if row["mu_star"] >= 0.12 * xmax or row["sigma"] >= 0.12 * ymax:
                # Place labels left-aligned if near right edge so they never bleed into adjacent panels
                on_right = row["mu_star"] > 0.58 * xmax
                ax.annotate(
                    FACTOR_SHORT_LABELS[fac],
                    (row["mu_star"], row["sigma"]),
                    xytext=(-6, 5) if on_right else (5, 3),
                    ha="right" if on_right else "left",
                    textcoords="offset points",
                    fontsize=7.3,
                    fontweight="bold",
                )
        ax.set_xlim(0, xmax)
        ax.set_ylim(0, ymax)
        ax.set_xlabel("Morris μ* (Overall Importance)")
        ax.set_ylabel("Morris σ (Nonlinearity / Interactions)")
        ax.set_title(METRIC_LABELS[met], fontsize=9.3)
        ax.grid(alpha=0.25, linestyle="--")
        if idx == 0:
            ax.legend(frameon=False, fontsize=7.5, loc="upper left")

    # Panel 4: Signed normalized mu heatmap across all 8 headline metrics
    ax_h = fig.add_subplot(gs[0, 3])
    mat = np.zeros((len(HEADLINE_METRICS), len(FACTOR_NAMES)))
    for i, met in enumerate(HEADLINE_METRICS):
        dm = sub[sub["metric"] == met].set_index("factor")
        vals = np.array([dm.loc[f, "mu"] for f in FACTOR_NAMES], dtype=np.float64)
        scale = max(float(np.abs(vals).max()), 1e-12)
        mat[i] = vals / scale  # normalized to [-1, +1] per metric for clean directional comparison

    im = ax_h.imshow(mat, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="auto")
    ax_h.set_xticks(range(len(FACTOR_NAMES)))
    ax_h.set_xticklabels([FACTOR_SHORT_LABELS[f] for f in FACTOR_NAMES], rotation=42, ha="right", fontsize=8)
    ax_h.set_yticks(range(len(HEADLINE_METRICS)))
    ax_h.set_yticklabels([METRIC_LABELS[m] for m in HEADLINE_METRICS], fontsize=7.8)
    ax_h.set_title("Signed Effect Direction\n(Normalized Morris μ: +Red / −Blue)", fontsize=9.3)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if abs(mat[i, j]) >= 0.25:
                txt = "+" if mat[i, j] > 0 else "−"
                col = "white" if abs(mat[i, j]) > 0.6 else "#111111"
                ax_h.text(j, i, f"{txt}{abs(mat[i, j]):.1f}", ha="center", va="center", fontsize=6.8, color=col)
    cbar = fig.colorbar(im, ax=ax_h, fraction=0.046, pad=0.04)
    cbar.set_label("μ / max|μ|", fontsize=8)

    fig.suptitle(
        f"Figure 3 — Morris Elementary Effects Screening ({_state_label(state)}, {decade}): Nonlinearity Plane & Effect Directionality",
        fontsize=12,
        fontweight="bold",
        y=0.98,
    )
    fig.subplots_adjust(left=0.05, right=0.95, top=0.84, bottom=0.18, wspace=0.58)
    return fig


# ---------------------------------------------------------------------------
# Visual 5: Sobol First-Order (S1) vs Total-Order (ST) Grouped Bar Charts
# ---------------------------------------------------------------------------
def plot_sobol_s1_st_bars(
    results_by_state: Dict[str, Dict[str, Any]],
    state: str = "vermont",
    decade: int = 2100,
    metrics: Sequence[str] = HEADLINE_METRICS,
) -> plt.Figure:
    """Compare first-order and total-order Sobol indices with 95% confidence intervals.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    state
        State to plot.
    decade
        Projection year to plot. Must be one of ``DECADES``.
    metrics
        Metrics to plot, one panel each.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    sob = results_by_state[state]["sobol_indices"]
    bud = results_by_state[state]["variance_budgets"]
    sub = sob[sob["decade"] == decade]
    bud_d = bud[bud["decade"] == decade].set_index("metric")

    n_m = len(metrics)
    ncols = 4
    nrows = int(np.ceil(n_m / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(16.5, 4.1 * nrows), sharex=False)
    axes_flat = np.atleast_1d(axes).ravel()

    y_pos = np.arange(len(FACTOR_NAMES))
    bar_h = 0.36

    for idx, met in enumerate(metrics):
        ax = axes_flat[idx]
        dm = sub[sub["metric"] == met].set_index("factor").loc[list(FACTOR_NAMES)]
        s1 = np.clip(dm["S1"].values, 0.0, 1.2)
        s1c = dm["S1_conf"].values
        st = np.clip(dm["ST"].values, 0.0, 1.2)
        stc = dm["ST_conf"].values
        colors = [FACTOR_COLORS[f] for f in FACTOR_NAMES]

        ax.barh(y_pos + bar_h / 2, st, height=bar_h, color=colors, alpha=0.38, edgecolor=colors, linewidth=1.0, hatch="///", xerr=stc, error_kw={"elinewidth": 0.9, "capsize": 2, "ecolor": "#444444"}, label="Total-Order ST")
        ax.barh(y_pos - bar_h / 2, s1, height=bar_h, color=colors, alpha=0.95, edgecolor="#222222", linewidth=0.5, xerr=s1c, error_kw={"elinewidth": 0.9, "capsize": 2, "ecolor": "#111111"}, label="First-Order S1")

        ax.set_yticks(y_pos)
        if idx % ncols == 0:
            ax.set_yticklabels([FACTOR_SHORT_LABELS[f] for f in FACTOR_NAMES], fontsize=8.3)
        else:
            ax.set_yticklabels([])
        ax.invert_yaxis()
        ax.set_xlim(0, max(1.02, float((st + stc).max()) * 1.10))
        ax.set_xlabel("Sobol Index (95% CI)")
        ax.grid(axis="x", alpha=0.28, linestyle="--")

        sum_s1 = float(bud_d.loc[met, "sum_S1"])
        inter_share = float(bud_d.loc[met, "non_additive"])
        ax.set_title(
            f"{METRIC_LABELS[met]}\nΣS₁={sum_s1:.2f} | Interactions={inter_share:.0%}",
            fontsize=8.9,
        )

    for j in range(n_m, len(axes_flat)):
        axes_flat[j].axis("off")

    legend_handles = [
        Patch(facecolor="#555555", edgecolor="#222222", alpha=0.95, label="First-Order Effect (S₁ — additive)"),
        Patch(facecolor="#555555", edgecolor="#333333", alpha=0.35, hatch="///", label="Total-Order Effect (S_T — additive + all interactions)"),
    ]
    fig.legend(handles=legend_handles, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.995), fontsize=9.5)
    fig.suptitle(f"Figure 4 — Sobol First-Order (S₁) vs. Total-Order (S_T) Decomposition ({_state_label(state)}, {decade})", fontsize=12.5, fontweight="bold", y=1.035)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    return fig


# ---------------------------------------------------------------------------
# Visual 6: Sobol ST vs Borgonovo Delta Agreement + Variance Budgets
# ---------------------------------------------------------------------------
def plot_variance_budgets_and_delta(
    results_by_state: Dict[str, Dict[str, Any]],
    decade: int = 2100,
    states: Sequence[str] = STATE_DISPLAY_ORDER,
) -> plt.Figure:
    """Plot the mean variance budget by metric, and total-order indices against Borgonovo delta.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    decade
        Projection year to plot. Must be one of ``SPATIAL_SNAPSHOT_DECADES``.
    states
        States to plot, in display order. States without results are skipped.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    avail = [s for s in states if s in results_by_state]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 5.3), gridspec_kw={"width_ratios": [1.25, 1.0]})

    # Left: Mean variance budget across the 8 states for all headline metrics + urban_share benchmark
    budget_metrics = list(HEADLINE_METRICS) + ["urban_share"]
    s1_means, s2_means, h3_means = [], [], []
    for met in budget_metrics:
        s1_vals, s2_vals, h3_vals = [], [], []
        for st in avail:
            b = results_by_state[st]["variance_budgets"]
            row = b[(b["decade"] == decade) & (b["metric"] == met)].iloc[0]
            s1_v = min(1.0, float(row["sum_S1"]))
            s2_v = min(max(0.0, 1.0 - s1_v), float(row["sum_S2_pos"]))
            h3_v = max(0.0, 1.0 - s1_v - s2_v)
            s1_vals.append(s1_v)
            s2_vals.append(s2_v)
            h3_vals.append(h3_v)
        s1_means.append(np.mean(s1_vals))
        s2_means.append(np.mean(s2_vals))
        h3_means.append(np.mean(h3_vals))

    y = np.arange(len(budget_metrics))
    ax1.barh(y, s1_means, color="#2b6cb0", label="First-Order Additive (ΣS₁)")
    ax1.barh(y, s2_means, left=s1_means, color="#ed8936", label="Pairwise Second-Order (ΣSᵢⱼ⁺)")
    ax1.barh(y, h3_means, left=np.array(s1_means) + np.array(s2_means), color="#c53030", label="3rd+ Higher-Order Residual (H₃₊)")
    ax1.set_yticks(y)
    ax1.set_yticklabels([METRIC_LABELS[m] for m in budget_metrics], fontsize=8.8)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 1.0)
    ax1.set_xlabel("Fraction of Total Output Variance (8-State Mean)")
    ax1.set_title(f"Variance Budget Decomposition ({decade})\nFirst-Order vs. Pairwise vs. 3rd+ Interactions")
    for idx_y, (a, b, c) in enumerate(zip(s1_means, s2_means, h3_means)):
        if a >= 0.10:
            ax1.text(a / 2, idx_y, f"{a:.0%}", ha="center", va="center", color="white", fontsize=7.8, fontweight="bold")
        if b >= 0.08:
            ax1.text(a + b / 2, idx_y, f"{b:.0%}", ha="center", va="center", color="white", fontsize=7.8, fontweight="bold")
        if c >= 0.08:
            ax1.text(a + b + c / 2, idx_y, f"{c:.0%}", ha="center", va="center", color="white", fontsize=7.8, fontweight="bold")
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=3, frameon=False, fontsize=8.5)

    # Right: Sobol ST vs Borgonovo Delta agreement across all 8 states & headline metrics
    st_all, del_all, fac_all = [], [], []
    for st in avail:
        sob = results_by_state[st]["sobol_indices"]
        dlt = results_by_state[st]["delta_indices"]
        m_df = pd.merge(
            sob[(sob["decade"] == decade) & (sob["metric"].isin(HEADLINE_METRICS))][["metric", "factor", "ST"]],
            dlt[(dlt["decade"] == decade) & (dlt["metric"].isin(HEADLINE_METRICS))][["metric", "factor", "delta"]],
            on=["metric", "factor"],
        )
        st_all.extend(m_df["ST"].tolist())
        del_all.extend(m_df["delta"].tolist())
        fac_all.extend(m_df["factor"].tolist())

    st_arr = np.asarray(st_all)
    del_arr = np.asarray(del_all)
    rho, _ = spearmanr(st_arr, del_arr)
    for fac in FACTOR_NAMES:
        mask = [f == fac for f in fac_all]
        ax2.scatter(
            st_arr[mask],
            del_arr[mask],
            s=28,
            alpha=0.72,
            color=FACTOR_COLORS[fac],
            label=FACTOR_SHORT_LABELS[fac],
            edgecolors="none",
        )
    ax2.set_xlabel("Variance-Based Sobol Total-Order (S_T)")
    ax2.set_ylabel("Moment-Independent Borgonovo δ")
    ax2.set_title(f"Sobol S_T vs. Borgonovo δ Rank Agreement ({decade})\n8 States × 8 Metrics (Spearman ρ = {rho:.3f})")
    ax2.grid(alpha=0.28, linestyle="--")
    ax2.legend(ncol=3, frameon=False, fontsize=7.5, loc="lower right")

    fig.suptitle("Figure 5 — Higher-Order Variance Budgets & Moment-Independent Borgonovo δ Cross-Validation", fontsize=12.2, fontweight="bold", y=1.01)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Visual 7: Second-Order (S_ij) Heatmaps & Interaction Network Graphs
# ---------------------------------------------------------------------------
def plot_second_order_heatmaps_and_networks(
    results_by_state: Dict[str, Dict[str, Any]],
    states: Sequence[str] = ("vermont", "delaware", "california", "hawaii"),
    metric: str = "gini_total",
    decade: int = 2100,
) -> plt.Figure:
    """Plot pairwise interactions as heatmaps and as network diagrams.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    states
        States to plot, in display order. States without results are skipped.
    metric
        Metric to plot.
    decade
        Projection year to plot. Must be one of ``DECADES``.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    avail = [s for s in states if s in results_by_state]
    ncols = len(avail)
    fig, axes = plt.subplots(2, ncols, figsize=(4.3 * ncols, 8.6))
    if ncols == 1:
        axes = axes[:, None]

    D = len(FACTOR_NAMES)
    short = [FACTOR_SHORT_LABELS[f] for f in FACTOR_NAMES]
    f_to_i = {f: i for i, f in enumerate(FACTOR_NAMES)}

    # Global vmax across panels for consistent comparison
    vmax = 0.05
    mats = []
    sigs = []
    for st in avail:
        s2_df = results_by_state[st]["sobol_s2"]
        sub = s2_df[(s2_df["decade"] == decade) & (s2_df["metric"] == metric)]
        mat = np.zeros((D, D))
        sig = np.zeros((D, D), dtype=bool)
        for _, r in sub.iterrows():
            i, j = f_to_i[r["factor_i"]], f_to_i[r["factor_j"]]
            val = max(0.0, float(r["S2"]))
            mat[i, j] = mat[j, i] = val
            if val > max(0.015, float(r["S2_conf"])):
                sig[i, j] = sig[j, i] = True
        vmax = max(vmax, float(mat.max()))
        mats.append(mat)
        sigs.append(sig)

    im = None
    for col, (st, mat, sig) in enumerate(zip(avail, mats, sigs)):
        # Top: Heatmap
        ax = axes[0, col]
        masked = np.ma.masked_where(np.eye(D, dtype=bool), mat)
        cmap = plt.get_cmap("YlOrRd").copy()
        cmap.set_bad("#eceff1")
        im = ax.imshow(masked, cmap=cmap, vmin=0.0, vmax=vmax)
        ax.set_xticks(range(D))
        ax.set_xticklabels(short, rotation=45, ha="right", fontsize=7.5)
        ax.set_yticks(range(D))
        ax.set_yticklabels(short if col == 0 else [], fontsize=7.5)
        ax.set_title(f"{_state_label(st)} — Sᵢⱼ Heatmap", fontsize=9.8)
        for i in range(D):
            for j in range(D):
                if i != j and mat[i, j] >= max(0.015, 0.15 * vmax):
                    star = "*" if sig[i, j] else ""
                    txt_c = "white" if mat[i, j] > 0.62 * vmax else "#111111"
                    ax.text(j, i, f"{mat[i, j]:.2f}{star}", ha="center", va="center", fontsize=6.5, color=txt_c, fontweight="bold" if sig[i, j] else "normal")

        # Bottom: Circular Interaction Network
        ax_n = axes[1, col]
        sob = results_by_state[st]["sobol_indices"]
        dm = sob[(sob["decade"] == decade) & (sob["metric"] == metric)].set_index("factor").loc[list(FACTOR_NAMES)]
        s1 = np.clip(dm["S1"].values, 0.0, 1.0)
        st_v = np.clip(dm["ST"].values, 0.0, 1.0)
        angles = np.linspace(np.pi / 2, np.pi / 2 - 2 * np.pi, D, endpoint=False)
        xs = np.cos(angles)
        ys = np.sin(angles)

        # Draw edges proportional to S_ij
        for i in range(D):
            for j in range(i + 1, D):
                val = mat[i, j]
                if val >= 0.012:
                    lw = 0.8 + 8.0 * (val / vmax)
                    alpha = min(0.92, 0.25 + 0.70 * (val / vmax))
                    ax_n.plot([xs[i], xs[j]], [ys[i], ys[j]], color="#c53030", linewidth=lw, alpha=alpha, zorder=1)

        # Draw nodes: outer ring = ST, inner solid = S1
        for i, fac in enumerate(FACTOR_NAMES):
            c = FACTOR_COLORS[fac]
            ax_n.scatter(xs[i], ys[i], s=140 + 1100 * st_v[i], facecolor="none", edgecolor=c, linewidth=2.2, zorder=2)
            ax_n.scatter(xs[i], ys[i], s=90 + 950 * s1[i], facecolor=c, edgecolor="#222222", linewidth=0.7, alpha=0.92, zorder=3)
            lx, ly = 1.29 * xs[i], 1.24 * ys[i]
            ha = "left" if xs[i] > 0.15 else ("right" if xs[i] < -0.15 else "center")
            ax_n.text(lx, ly, short[i], ha=ha, va="center", fontsize=7.6, fontweight="bold")

        ax_n.set_xlim(-1.72, 1.72)
        ax_n.set_ylim(-1.48, 1.48)
        ax_n.set_aspect("equal")
        ax_n.axis("off")
        ax_n.set_title(f"{_state_label(st)} — Interaction Network", fontsize=9.8)

    if im is not None:
        cax = fig.add_axes([0.925, 0.55, 0.014, 0.35])
        cbar = fig.colorbar(im, cax=cax)
        cbar.set_label("Second-Order Sᵢⱼ (* significant > 95% CI)", fontsize=8.5)

    fig.suptitle(
        f"Figure 6 — Pairwise Second-Order Sobol Interactions (Sᵢⱼ) & Network Graphs ({METRIC_LABELS[metric]}, {decade})\n"
        f"(Network: Solid Node = S₁ | Outer Ring = S_T | Red Edge Width = Sᵢⱼ)",
        fontsize=11.8,
        fontweight="bold",
        y=0.99,
    )
    fig.subplots_adjust(left=0.07, right=0.90, top=0.89, bottom=0.04, hspace=0.22, wspace=0.14)
    return fig


# ---------------------------------------------------------------------------
# Visual 8: 2D Mechanistic Conditional Response Surfaces
# ---------------------------------------------------------------------------
def plot_conditional_response_surfaces(
    results_by_state: Dict[str, Dict[str, Any]],
    state: str = "vermont",
    metric: str = "footprint_urban",
    decade: int = 2100,
    pairs: Sequence[Tuple[str, str]] = (
        ("alpha_urban", "urban_decadal_rate"),
        ("alpha_urban", "beta_urban"),
        ("beta_urban", "kernel_distance_km"),
        ("alpha_rural", "rural_decadal_rate"),
    ),
) -> plt.Figure:
    """Plot the mean response of a metric over pairs of factors.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    state
        State to plot.
    metric
        Metric to plot.
    decade
        Projection year to plot. Must be one of ``DECADES``.
    pairs
        Up to four pairs of factor names, one panel each.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    X = results_by_state[state]["sobol_samples"]
    df_m = results_by_state[state]["sobol_metrics"]
    y = df_m.loc[df_m["decade"] == decade, metric].values
    f_to_i = {f: i for i, f in enumerate(FACTOR_NAMES)}

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.4))
    axes_flat = axes.ravel()
    vmin, vmax = float(np.percentile(y, 3)), float(np.percentile(y, 97))

    im = None
    for ax, (fx, fy) in zip(axes_flat, pairs):
        xv = X[:, f_to_i[fx]]
        yv = X[:, f_to_i[fy]]
        nb = 14
        x_edges = np.linspace(xv.min(), xv.max(), nb + 1)
        y_edges = np.linspace(yv.min(), yv.max(), nb + 1)
        grid = np.full((nb, nb), np.nan)
        for ix in range(nb):
            mx = (xv >= x_edges[ix]) & (xv <= x_edges[ix + 1] if ix == nb - 1 else xv < x_edges[ix + 1])
            for iy in range(nb):
                my = (yv >= y_edges[iy]) & (yv <= y_edges[iy + 1] if iy == nb - 1 else yv < y_edges[iy + 1])
                sel = mx & my
                if np.any(sel):
                    grid[iy, ix] = float(y[sel].mean())

        im = ax.imshow(
            grid,
            origin="lower",
            aspect="auto",
            extent=[x_edges[0], x_edges[-1], y_edges[0], y_edges[-1]],
            cmap="viridis",
            vmin=vmin,
            vmax=vmax,
        )
        # Highlight g = 0 growth/decline regime switch whenever a growth rate is plotted
        if "rate" in fy:
            ax.axhline(0.0, color="white", linestyle="--", linewidth=1.6, label="Regime switch (g = 0)")
            ax.legend(loc="upper right", frameon=True, facecolor="#222222", edgecolor="none", labelcolor="white", fontsize=7.8)
        if "rate" in fx:
            ax.axvline(0.0, color="white", linestyle="--", linewidth=1.6)
        ax.set_xlabel(FACTOR_SHORT_LABELS[fx])
        ax.set_ylabel(FACTOR_SHORT_LABELS[fy])
        ax.set_title(f"{FACTOR_SHORT_LABELS[fx]} × {FACTOR_SHORT_LABELS[fy]}")

    if im is not None:
        cax = fig.add_axes([0.92, 0.14, 0.018, 0.72])
        cbar = fig.colorbar(im, cax=cax)
        cbar.set_label(f"Conditional Mean {METRIC_LABELS[metric]} ({decade})", fontsize=9.5)

    fig.suptitle(
        f"Figure 7 — Mechanistic 2D Conditional Response Surfaces ({_state_label(state)}, {METRIC_LABELS[metric]}, {decade})",
        fontsize=12.2,
        fontweight="bold",
        y=0.98,
    )
    fig.subplots_adjust(left=0.08, right=0.89, top=0.91, bottom=0.07, wspace=0.25, hspace=0.28)
    return fig


# ---------------------------------------------------------------------------
# Visual 9 & 10: Century-Scale Dynamic Sobol Evolution (2020 -> 2100)
# ---------------------------------------------------------------------------
def plot_temporal_sobol_evolution(
    results_by_state: Dict[str, Dict[str, Any]],
    metric: str = "gini_total",
    states: Sequence[str] = STATE_DISPLAY_ORDER,
) -> plt.Figure:
    """Plot total-order indices and the non-additive variance share from 2020 to 2100.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    metric
        Metric to plot.
    states
        States to plot, in display order. States without results are skipped.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    avail = [s for s in states if s in results_by_state]
    fig, axes = plt.subplots(2, 4, figsize=(16.5, 7.6), sharex=True, sharey=True)
    axes_flat = axes.ravel()

    for idx, st in enumerate(avail[:8]):
        ax = axes_flat[idx]
        sob = results_by_state[st]["sobol_indices"]
        bud = results_by_state[st]["variance_budgets"]
        sm = sob[sob["metric"] == metric]
        bm = bud[bud["metric"] == metric].sort_values("decade")

        # Top 5 factors by mean ST over the century
        top_facs = sm.groupby("factor")["ST"].mean().sort_values(ascending=False).head(5).index.tolist()
        for fac in top_facs:
            df_f = sm[sm["factor"] == fac].sort_values("decade")
            ax.plot(
                df_f["decade"],
                np.clip(df_f["ST"], 0, 1.15),
                marker="o",
                markersize=3.5,
                linewidth=1.8,
                color=FACTOR_COLORS[fac],
                label=FACTOR_SHORT_LABELS[fac],
            )
        ax.plot(
            bm["decade"],
            bm["non_additive"],
            linestyle="--",
            linewidth=2.0,
            color="#111111",
            label="Total Interactions (1−ΣS₁)",
        )
        ax.set_title(_state_label(st), fontsize=10)
        ax.set_ylim(-0.02, 1.05)
        ax.set_xticks([2020, 2040, 2060, 2080, 2100])
        ax.grid(alpha=0.25, linestyle="--")
        if idx % 4 == 0:
            ax.set_ylabel("Sobol Total-Order (S_T)")
        if idx >= 4:
            ax.set_xlabel("Projection Decade")

    # Unified legend for all 9 factors + interaction dashed line
    handles = [
        Line2D([0], [0], color=FACTOR_COLORS[f], lw=2.2, label=FACTOR_SHORT_LABELS[f])
        for f in FACTOR_NAMES
    ] + [Line2D([0], [0], color="#111111", lw=2.2, linestyle="--", label="Non-Additive Share (1 − ΣS₁)")]
    fig.legend(handles=handles, loc="upper center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 0.96), fontsize=8.5)
    fig.suptitle(
        f"Figure 8 — Century-Scale Evolution of Sobol Sensitivity & Higher-Order Interactions (2020 → 2100 | {METRIC_LABELS[metric]})",
        fontsize=12.5,
        fontweight="bold",
        y=0.995,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    return fig


def plot_cross_sector_emergence(
    results_by_state: Dict[str, Dict[str, Any]],
    states: Sequence[str] = STATE_DISPLAY_ORDER,
) -> plt.Figure:
    """Compare how rural factors affect urban concentration, and the reverse, over time.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    states
        States to plot, in display order. States without results are skipped.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    avail = [s for s in states if s in results_by_state]
    rural_factors = ("alpha_rural", "beta_rural", "rural_decadal_rate")
    urban_factors = ("alpha_urban", "beta_urban", "urban_decadal_rate")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 4.8))

    for ax, target_metric, cross_facs, title in [
        (
            ax1,
            "gini_urban",
            rural_factors,
            "Rural Factors' Effect on Urban Spatial Gini\n(Zero in 1-Step 2020 → Emergent by 2100)",
        ),
        (
            ax2,
            "gini_rural",
            urban_factors,
            "Urban Factors' Effect on Rural Spatial Gini\n(Zero in 1-Step 2020 → Emergent by 2100)",
        ),
    ]:
        v2020, v2050, v2100 = [], [], []
        for st in avail:
            sob = results_by_state[st]["sobol_indices"]
            for yr, lst in ((2020, v2020), (2050, v2050), (2100, v2100)):
                s = sob[(sob["decade"] == yr) & (sob["metric"] == target_metric) & (sob["factor"].isin(cross_facs))]["ST"].clip(lower=0.0).sum()
                lst.append(float(s))

        x = np.arange(len(avail))
        w = 0.25
        ax.bar(x - w, v2020, width=w, color="#a0aec0", label="2020 (1-step)")
        ax.bar(x, v2050, width=w, color="#4299e1", label="2050 (4-decade)")
        ax.bar(x + w, v2100, width=w, color="#c53030", label="2100 (9-decade)")
        ax.set_xticks(x)
        ax.set_xticklabels([_state_abbr(s) for s in avail])
        ax.set_ylabel("Sum of Cross-Sector Total-Order S_T")
        ax.set_title(title, fontsize=10)
        ax.grid(axis="y", alpha=0.3, linestyle="--")
        ax.legend(frameon=False, fontsize=8.5)

    fig.suptitle(
        "Figure 9 — Dynamic Emergence of Urban–Rural Cross-Sector Coupling Across Decades (2020 vs. 2050 vs. 2100)",
        fontsize=12.2,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------------
# Visual 11: Native 1 km Spatial Ensemble Uncertainty Maps
# ---------------------------------------------------------------------------
def plot_1km_uncertainty_panel(
    results_by_state: Dict[str, Dict[str, Any]],
    state: str = "vermont",
    decade: int = 2100,
) -> plt.Figure:
    """Map the ensemble mean, 90% interval width, relative uncertainty and growth probability.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    state
        State to plot.
    decade
        Projection year to plot. Must be one of ``SPATIAL_SNAPSHOT_DECADES``.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    sp = results_by_state[state]["spatial_1km"]
    prefix = f"total_{decade}"

    fig, axes = plt.subplots(1, 4, figsize=(16.5, 4.4))
    panels = [
        ("mean", "Ensemble Mean (persons/km²)", "viridis", LogNorm(vmin=1.0, vmax=max(50.0, float(np.percentile(sp[f"{prefix}_mean"], 99.5))))),
        ("pi90", "90% PI Width (Q95 − Q05)", "inferno", LogNorm(vmin=1.0, vmax=max(50.0, float(np.percentile(sp[f"{prefix}_pi90"], 99.5))))),
        ("cv", "Relative Uncertainty (CV = σ / (μ+1))", "magma", mcolors.Normalize(vmin=0.0, vmax=min(4.0, max(1.0, float(np.percentile(sp[f"{prefix}_cv"], 98)))))),
        ("p_growth", f"P(Pop {decade} > Pop 2010)", "RdBu_r", TwoSlopeNorm(vmin=0.0, vcenter=0.5, vmax=1.0)),
    ]

    for ax, (key, title, cmap_name, norm) in zip(axes, panels):
        vals = sp[f"{prefix}_{key}"].astype(np.float64, copy=True)
        if key == "p_growth":
            uninhabitable = (sp["mask_base"] <= 0.0) & (sp["total_2010_w"] <= 0.0)
            vals[uninhabitable] = np.nan
        g = _smart_1km_grid(sp, vals, state)
        if isinstance(norm, LogNorm):
            g = np.where(np.isnan(g), np.nan, np.maximum(g, 0.5))
        cmap = plt.get_cmap(cmap_name).copy()
        cmap.set_bad("#e9ecef" if key == "p_growth" else "#f2f3f5")
        im = ax.imshow(g, cmap=cmap, norm=norm, interpolation="nearest")
        ax.set_title(title, fontsize=9.5)
        ax.set_xticks([])
        ax.set_yticks([])
        cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        cbar.ax.tick_params(labelsize=7.5)

    fig.suptitle(
        f"Figure 10 — Native 1 km Spatial Ensemble Uncertainty Maps ({_state_label(state)}, Total Population, {decade})",
        fontsize=12.2,
        fontweight="bold",
        y=1.01,
    )
    fig.tight_layout()
    return fig


def plot_8state_1km_growth_prob_grid(
    results_by_state: Dict[str, Dict[str, Any]],
    decade: int = 2100,
    states: Sequence[str] = STATE_DISPLAY_ORDER,
) -> plt.Figure:
    """Map the probability that each cell gains population relative to 2010.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    decade
        Projection year to plot. Must be one of ``SPATIAL_SNAPSHOT_DECADES``.
    states
        States to plot, in display order. States without results are skipped.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    avail = [s for s in states if s in results_by_state]
    fig, axes = plt.subplots(2, 4, figsize=(16.0, 7.6))
    axes_flat = axes.ravel()
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#e9ecef")
    norm = TwoSlopeNorm(vmin=0.0, vcenter=0.5, vmax=1.0)

    im = None
    for idx, st in enumerate(avail[:8]):
        ax = axes_flat[idx]
        sp = results_by_state[st]["spatial_1km"]
        p_g = sp[f"total_{decade}_p_growth"].astype(np.float64, copy=True)
        # Mask permanently uninhabitable (mask == 0 & pop_2010 == 0) cells as neutral gray
        habitable = (sp["mask_base"] > 0.0) | (sp["total_2010_w"] > 0.0)
        p_g[~habitable] = np.nan
        g = _smart_1km_grid(sp, p_g, st)
        im = ax.imshow(g, cmap=cmap, norm=norm, interpolation="nearest")
        med_p = float(np.nanmedian(p_g))
        ax.set_title(f"{_state_label(st)}\nHabitable median P(growth) = {med_p:.2f}", fontsize=9.2)
        ax.set_xticks([])
        ax.set_yticks([])

    if im is not None:
        cax = fig.add_axes([0.925, 0.14, 0.015, 0.72])
        cbar = fig.colorbar(im, cax=cax)
        cbar.set_label(f"Probability of Net Cell Growth: P(Pop {decade} > Pop 2010)", fontsize=9.5)

    fig.suptitle(
        f"Figure 11 — Eight-State Native 1 km Spatial Growth-Probability Maps ({decade} vs. 2010)\n"
        f"(Blue = Robustly Declining | White = Uncertainty Frontier | Red = Robustly Growing | Gray = Mask-Excluded)",
        fontsize=12.0,
        fontweight="bold",
        y=0.99,
    )
    fig.subplots_adjust(left=0.03, right=0.90, top=0.87, bottom=0.04, wspace=0.14, hspace=0.22)
    return fig


# ---------------------------------------------------------------------------
# Visual 12: 8-State Spatially-Explicit Dominant-Driver & Interaction Maps
# ---------------------------------------------------------------------------
def plot_8state_dominant_driver_maps(
    results_by_state: Dict[str, Dict[str, Any]],
    decade: int = 2100,
    setting: str = "total",
    states: Sequence[str] = STATE_DISPLAY_ORDER,
) -> plt.Figure:
    """Map the factor with the largest total-order index in each tile.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    decade
        Projection year to plot. Must be one of ``SPATIAL_SNAPSHOT_DECADES``.
    setting
        ``"total"`` or ``"urban"`` population.
    states
        States to plot, in display order. States without results are skipped.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    avail = [s for s in states if s in results_by_state]
    fig, axes = plt.subplots(2, 4, figsize=(16.5, 8.2))
    axes_flat = axes.ravel()

    cmap = ListedColormap([FACTOR_COLORS[f] for f in FACTOR_NAMES])
    cmap.set_bad("#f2f3f5")

    for idx, st in enumerate(avail[:8]):
        ax = axes_flat[idx]
        stiles = results_by_state[st]["spatial_tiles"]
        dom = stiles[f"{setting}_{decade}_dominant"].astype(np.float64)
        dom[dom < 0] = np.nan
        g = _smart_tile_grid(stiles, dom, st, fill_val=np.nan)
        ax.imshow(g, cmap=cmap, vmin=-0.5, vmax=len(FACTOR_NAMES) - 0.5, interpolation="nearest")

        # Annotate top 2 dominant factors by tile area share
        valid_dom = dom[~np.isnan(dom)].astype(int)
        if valid_dom.size > 0:
            vals, cnts = np.unique(valid_dom, return_counts=True)
            ord_i = np.argsort(cnts)[::-1]
            top_str = ", ".join(
                f"{FACTOR_SHORT_LABELS[FACTOR_NAMES[vals[k]]]} ({100*cnts[k]/valid_dom.size:.0f}%)"
                for k in ord_i[:2]
            )
        else:
            top_str = "N/A"

        tile_km = int(stiles["tile_km"])
        ax.set_title(f"{_state_label(st)} ({tile_km} km tiles)\n{top_str}", fontsize=8.6)
        ax.set_xticks([])
        ax.set_yticks([])

    handles = [
        Patch(facecolor=FACTOR_COLORS[f], edgecolor="#333333", linewidth=0.5, label=FACTOR_SHORT_LABELS[f])
        for f in FACTOR_NAMES
    ]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 0.01), fontsize=8.8)
    fig.suptitle(
        f"Figure 12 — Spatially-Explicit Dominant-Driver Geography Across All 8 States ({setting.title()} Pop, {decade})\n"
        f"(Each 5/10 km Tile Colored by argmax_k S_T^(k) — Revealing Urban Core, Suburban Ring, Mountain & Border Regimes)",
        fontsize=12.0,
        fontweight="bold",
        y=0.985,
    )
    fig.subplots_adjust(left=0.03, right=0.97, top=0.88, bottom=0.11, wspace=0.14, hspace=0.26)
    return fig


def plot_8state_spatial_interaction_maps(
    results_by_state: Dict[str, Dict[str, Any]],
    decade: int = 2100,
    setting: str = "total",
    states: Sequence[str] = STATE_DISPLAY_ORDER,
) -> plt.Figure:
    """Map the share of variance in each tile that comes from interactions.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    decade
        Projection year to plot. Must be one of ``SPATIAL_SNAPSHOT_DECADES``.
    setting
        ``"total"`` or ``"urban"`` population.
    states
        States to plot, in display order. States without results are skipped.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    avail = [s for s in states if s in results_by_state]
    fig, axes = plt.subplots(2, 4, figsize=(16.0, 7.6))
    axes_flat = axes.ravel()
    cmap = plt.get_cmap("magma").copy()
    cmap.set_bad("#f2f3f5")

    im = None
    for idx, st in enumerate(avail[:8]):
        ax = axes_flat[idx]
        stiles = results_by_state[st]["spatial_tiles"]
        inter = stiles[f"{setting}_{decade}_interaction"].astype(np.float64)
        std_t = stiles[f"{setting}_{decade}_std"]
        inter[std_t <= 1e-8] = np.nan
        g = _smart_tile_grid(stiles, inter, st, fill_val=np.nan)
        im = ax.imshow(g, cmap=cmap, vmin=0.0, vmax=1.0, interpolation="nearest")
        med_i = float(np.nanmedian(inter)) if np.any(~np.isnan(inter)) else 0.0
        ax.set_title(f"{_state_label(st)} ({int(stiles['tile_km'])} km)\nMedian Interaction = {med_i:.2f}", fontsize=9.2)
        ax.set_xticks([])
        ax.set_yticks([])

    if im is not None:
        cax = fig.add_axes([0.925, 0.14, 0.015, 0.72])
        cbar = fig.colorbar(im, cax=cax)
        cbar.set_label("Local Higher-Order Interaction Share (1 − ΣS₁)", fontsize=9.5)

    fig.suptitle(
        f"Figure 13 — Spatial Hotspots of Nonlinear Higher-Order Interactions Across All 8 States ({setting.title()} Pop, {decade})",
        fontsize=12.2,
        fontweight="bold",
        y=0.985,
    )
    fig.subplots_adjust(left=0.03, right=0.90, top=0.89, bottom=0.04, wspace=0.14, hspace=0.22)
    return fig


# ---------------------------------------------------------------------------
# Visual 13: Spatial Distribution Fan Charts (Lorenz & Zipf/CCDF Envelopes)
# ---------------------------------------------------------------------------
def plot_lorenz_and_zipf_envelopes(
    results_by_state: Dict[str, Dict[str, Any]],
    decade: int = 2100,
    states: Sequence[str] = STATE_DISPLAY_ORDER,
) -> plt.Figure:
    """Plot ensemble Lorenz curves against the 2010 curve.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    decade
        Projection year to plot. Must be one of ``SPATIAL_SNAPSHOT_DECADES``.
    states
        States to plot, in display order. States without results are skipped.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    avail = [s for s in states if s in results_by_state]
    fig, axes = plt.subplots(2, 4, figsize=(16.5, 7.6))
    axes_flat = axes.ravel()

    for idx, st in enumerate(avail[:8]):
        ax = axes_flat[idx]
        sp = results_by_state[st]["spatial_1km"]
        xg = sp[f"total_{decade}_lorenz_grid"]
        lq = sp[f"total_{decade}_lorenz_q"]  # [q05, q25, q50, q75, q95]
        l10 = sp[f"total_{decade}_lorenz_2010"]

        ax.plot([0, 1], [0, 1], color="#bbbbbb", linestyle=":", linewidth=1.0, label="Uniform equality")
        ax.fill_between(xg, lq[0], lq[4], color="#3182ce", alpha=0.20, label="5–95% ensemble")
        ax.fill_between(xg, lq[1], lq[3], color="#3182ce", alpha=0.40, label="25–75% IQR")
        ax.plot(xg, lq[2], color="#1a365d", linewidth=1.8, label=f"{decade} median")
        ax.plot(xg, l10, color="#d62728", linestyle="--", linewidth=1.6, label="2010 historical")

        # Annotate Gini Q05..Q95 range
        b = results_by_state[st]["variance_budgets"]
        brow = b[(b["decade"] == decade) & (b["metric"] == "gini_total")].iloc[0]
        ax.set_title(
            f"{_state_label(st)}\nGini 90% PI: [{brow['q05']:.2f}, {brow['q95']:.2f}]",
            fontsize=9.2,
        )
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.grid(alpha=0.25, linestyle="--")
        if idx % 4 == 0:
            ax.set_ylabel("Cumulative Pop Share")
        if idx >= 4:
            ax.set_xlabel("Cumulative Cell Share (sorted)")
        if idx == 0:
            ax.legend(frameon=False, fontsize=7.3, loc="upper left")

    fig.suptitle(
        f"Figure 14 — Ensemble Spatial Lorenz Curve Envelopes vs. 2010 Historical Distribution ({decade}, Total 1 km Pop)",
        fontsize=12.2,
        fontweight="bold",
        y=0.99,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    return fig


def plot_zipf_density_envelopes(
    results_by_state: Dict[str, Dict[str, Any]],
    decade: int = 2100,
    states: Sequence[str] = STATE_DISPLAY_ORDER,
) -> plt.Figure:
    """Plot ensemble cell-density exceedance curves against the 2010 curve.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    decade
        Projection year to plot. Must be one of ``SPATIAL_SNAPSHOT_DECADES``.
    states
        States to plot, in display order. States without results are skipped.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    avail = [s for s in states if s in results_by_state]
    fig, axes = plt.subplots(2, 4, figsize=(16.5, 7.2), sharex=True, sharey=True)
    axes_flat = axes.ravel()

    for idx, st in enumerate(avail[:8]):
        ax = axes_flat[idx]
        sp = results_by_state[st]["spatial_1km"]
        xb = sp[f"total_{decade}_zipf_bins"]
        zq = np.maximum(sp[f"total_{decade}_zipf_q"], 1e-6)
        z10 = np.maximum(sp[f"total_{decade}_zipf_2010"], 1e-6)

        ax.fill_between(xb, zq[0], zq[4], color="#2b6cb0", alpha=0.20, label="5–95% ensemble")
        ax.fill_between(xb, zq[1], zq[3], color="#2b6cb0", alpha=0.42, label="25–75% IQR")
        ax.plot(xb, zq[2], color="#1a365d", linewidth=1.8, label=f"{decade} median")
        ax.plot(xb, z10, color="#d62728", linestyle="--", linewidth=1.6, label="2010 historical")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(0.1, 3e4)
        ax.set_ylim(1e-5, 1.2)
        ax.set_title(_state_label(st), fontsize=9.6)
        ax.grid(alpha=0.25, which="major", linestyle="--")
        if idx % 4 == 0:
            ax.set_ylabel("P(Cell Density ≥ x)")
        if idx >= 4:
            ax.set_xlabel("1 km Cell Density x (persons / km²)")
        if idx == 0:
            ax.legend(frameon=False, fontsize=7.4, loc="lower left")

    fig.suptitle(
        f"Figure 14b — Log-Log Cell Density Exceedance (Zipf / CCDF) Envelopes vs. 2010 ({decade}, Total 1 km Pop)",
        fontsize=12.2,
        fontweight="bold",
        y=0.99,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    return fig


# ---------------------------------------------------------------------------
# Visual 14: Spatial PCA (EOF1–EOF3) Loading Maps & Generalized Sobol Panel
# ---------------------------------------------------------------------------
def plot_spatial_pca_eof_panel(
    results_by_state: Dict[str, Dict[str, Any]],
    state: str = "california",
    decade: int = 2100,
) -> plt.Figure:
    """Map the leading spatial modes and plot the sensitivity of each.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    state
        State to plot.
    decade
        Projection year to plot. Must be one of ``SPATIAL_SNAPSHOT_DECADES``.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    stiles = results_by_state[state]["spatial_tiles"]
    prefix = f"total_{decade}"
    loadings = stiles[f"{prefix}_eof_loadings"]
    explained = stiles[f"{prefix}_eof_explained"]
    pc_s1 = stiles[f"{prefix}_eof_pc_S1"]
    pc_st = stiles[f"{prefix}_eof_pc_ST"]
    gen_s1 = stiles[f"{prefix}_eof_gen_S1"]
    gen_st = stiles[f"{prefix}_eof_gen_ST"]

    fig, axes = plt.subplots(2, 4, figsize=(16.5, 8.0))
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#f2f3f5")
    y_pos = np.arange(len(FACTOR_NAMES))
    colors = [FACTOR_COLORS[f] for f in FACTOR_NAMES]
    bar_xmax = max(1.05, float(max(pc_st[:3].max(), gen_st.max())) * 1.12)

    for k in range(3):
        # Top: EOF map
        ax_m = axes[0, k]
        g = _smart_tile_grid(stiles, loadings[k], state, fill_val=np.nan)
        lim = max(float(np.nanpercentile(np.abs(g), 98)), 1e-6)
        im = ax_m.imshow(g, cmap=cmap, vmin=-lim, vmax=lim, interpolation="nearest")
        ax_m.set_title(f"EOF {k+1} ({100*explained[k]:.1f}% of spatial var.)", fontsize=9.8)
        ax_m.set_xticks([])
        ax_m.set_yticks([])
        fig.colorbar(im, ax=ax_m, fraction=0.046, pad=0.03)

        # Bottom: EOF Sobol bars
        ax_b = axes[1, k]
        ax_b.barh(y_pos + 0.18, np.clip(pc_st[k], 0, bar_xmax), height=0.35, color=colors, alpha=0.35, hatch="///", edgecolor=colors)
        ax_b.barh(y_pos - 0.18, np.clip(pc_s1[k], 0, bar_xmax), height=0.35, color=colors, alpha=0.95, edgecolor="#222222", linewidth=0.5)
        ax_b.set_yticks(y_pos)
        ax_b.set_yticklabels([FACTOR_SHORT_LABELS[f] for f in FACTOR_NAMES] if k == 0 else [], fontsize=8.2)
        ax_b.invert_yaxis()
        ax_b.set_xlim(0, bar_xmax)
        ax_b.set_xlabel("Sobol S₁ (solid) & S_T (hatched)")
        ax_b.set_title(f"EOF {k+1} Score Sensitivity", fontsize=9.5)
        ax_b.grid(axis="x", alpha=0.25, linestyle="--")

    # Column 4: Explained variance scree (top) + Generalized Multivariate Sobol (bottom)
    ax_sc = axes[0, 3]
    k_all = len(explained)
    ax_sc.bar(range(1, k_all + 1), 100 * explained, color="#2b6cb0", alpha=0.85, label="Individual")
    ax_sc.plot(range(1, k_all + 1), 100 * np.cumsum(explained), color="#c53030", marker="o", linewidth=2.0, label="Cumulative")
    ax_sc.set_xticks(range(1, k_all + 1))
    ax_sc.set_xticklabels([f"EOF{i}" for i in range(1, k_all + 1)])
    ax_sc.set_ylabel("Spatial Variance Explained (%)")
    ax_sc.set_ylim(0, 105)
    ax_sc.set_title(f"Spatial PCA Scree\n(Top {k_all}: {100*explained.sum():.1f}% var.)", fontsize=9.5)
    ax_sc.grid(axis="y", alpha=0.3, linestyle="--")
    ax_sc.legend(frameon=False, fontsize=8)

    ax_g = axes[1, 3]
    ax_g.barh(y_pos + 0.18, np.clip(gen_st, 0, bar_xmax), height=0.35, color=colors, alpha=0.35, hatch="///", edgecolor=colors)
    ax_g.barh(y_pos - 0.18, np.clip(gen_s1, 0, bar_xmax), height=0.35, color=colors, alpha=0.95, edgecolor="#222222", linewidth=0.5)
    ax_g.set_yticks(y_pos)
    ax_g.set_yticklabels([])
    ax_g.invert_yaxis()
    ax_g.set_xlim(0, bar_xmax)
    ax_g.set_xlabel("Generalized Sobol Index")
    ax_g.set_title("Generalized Multivariate Sobol\n(Eigenvalue-Weighted EOF1–5)", fontsize=9.5)
    ax_g.grid(axis="x", alpha=0.25, linestyle="--")

    fig.suptitle(
        f"Figure 15 — Spatial PCA (EOF) Pattern Decomposition & Generalized Multivariate Sobol ({_state_label(state)}, {decade})",
        fontsize=12.2,
        fontweight="bold",
        y=0.995,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    return fig


# ---------------------------------------------------------------------------
# Visual 15: 8-State Comparative Synthesis & Archetype Scaling Laws
# ---------------------------------------------------------------------------
def plot_cross_state_synthesis(
    results_by_state: Dict[str, Dict[str, Any]],
    decade: int = 2100,
    states: Sequence[str] = STATE_DISPLAY_ORDER,
) -> plt.Figure:
    """Compare sensitivity across states and relate it to the rural population share.

    Parameters
    ----------
    results_by_state
        Results for each state, keyed by state name, as returned by ``load_state_results()``.
    decade
        Projection year to plot. Must be one of ``DECADES``.
    states
        States to plot, in display order. States without results are skipped.

    Returns
    -------
    matplotlib.figure.Figure
        The figure. Nothing is shown or saved.
    """
    avail = [s for s in states if s in results_by_state]
    fig, axes = plt.subplots(1, 3, figsize=(17.2, 5.4), gridspec_kw={"width_ratios": [1.15, 1.15, 1.05]})

    short = [FACTOR_SHORT_LABELS[f] for f in FACTOR_NAMES]
    st_labels = [_state_label(s) for s in avail]

    for ax, met, title in [
        (axes[0], "gini_total", f"8×9 Sobol S_T Fingerprint\nSpatial Gini ({decade})"),
        (axes[1], "redistribution_total", f"8×9 Sobol S_T Fingerprint\nDuncan Redistribution D ({decade})"),
    ]:
        mat = np.zeros((len(avail), len(FACTOR_NAMES)))
        for i, st in enumerate(avail):
            sob = results_by_state[st]["sobol_indices"]
            dm = sob[(sob["decade"] == decade) & (sob["metric"] == met)].set_index("factor")
            mat[i] = [max(0.0, float(dm.loc[f, "ST"])) for f in FACTOR_NAMES]

        vmax = max(0.65, float(mat.max()))
        im = ax.imshow(mat, cmap="YlGnBu", vmin=0.0, vmax=vmax, aspect="auto")
        ax.set_xticks(range(len(FACTOR_NAMES)))
        ax.set_xticklabels(short, rotation=42, ha="right", fontsize=8.0)
        ax.set_yticks(range(len(avail)))
        ax.set_yticklabels(st_labels if ax is axes[0] else [_state_abbr(s) for s in avail], fontsize=8.8)
        ax.set_title(title, fontsize=10)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                val = mat[i, j]
                if val >= 0.03:
                    col = "white" if val > 0.55 * vmax else "#111111"
                    ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=7.2, color=col, fontweight="bold" if val >= 0.25 else "normal")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)

    # Panel 3: Archetype Scaling Law — 2010 Rural Pop Share vs Rural Rate ST on Gini & Redistribution
    ax_s = axes[2]
    rur_shares, rur_gini_st, rur_red_st = [], [], []
    for st in avail:
        m = results_by_state[st]["manifest"]
        rur_shares.append(100.0 * m["rural_2010_pop"] / max(m["total_2010_pop"], 1.0))
        sob = results_by_state[st]["sobol_indices"]
        g_st = sob[(sob["decade"] == decade) & (sob["metric"] == "gini_total") & (sob["factor"] == "rural_decadal_rate")]["ST"].iloc[0]
        d_st = sob[(sob["decade"] == decade) & (sob["metric"] == "redistribution_total") & (sob["factor"] == "rural_decadal_rate")]["ST"].iloc[0]
        rur_gini_st.append(max(0.0, float(g_st)))
        rur_red_st.append(max(0.0, float(d_st)))

    ax_s.scatter(rur_shares, rur_gini_st, s=85, color="#ff7f0e", edgecolor="#222222", linewidth=0.8, label="Spatial Gini (S_T)", zorder=4)
    ax_s.scatter(rur_shares, rur_red_st, s=85, marker="s", color="#2ca02c", edgecolor="#222222", linewidth=0.8, label="Redistribution D (S_T)", zorder=4)
    label_offsets = {
        "california": (-8, 10),
        "hawaii": (-4, -14),
        "florida": (6, 8),
        "washington": (7, -10),
        "delaware": (6, 6),
        "virginia": (6, 6),
        "west_virginia": (6, 4),
        "vermont": (-18, 6),
    }
    for st, rx, ry1, ry2 in zip(avail, rur_shares, rur_gini_st, rur_red_st):
        ax_s.plot([rx, rx], [ry1, ry2], color="#bbbbbb", linewidth=1.0, zorder=2)
        dx, dy = label_offsets.get(st, (5, 4))
        ax_s.annotate(
            _state_abbr(st),
            (rx, max(ry1, ry2)),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.2,
            fontweight="bold",
        )
    ax_s.set_xlabel("2010 Rural Population Share (%)")
    ax_s.set_ylabel("Sobol Total-Order S_T of Rural Rate (g_r)")
    ax_s.set_title("Demographic Archetype Scaling Law\n(Rural Share Governs Rural-Parameter Sensitivity)", fontsize=9.8)
    ax_s.set_xlim(0, 70)
    ax_s.set_ylim(-0.07, 0.85)
    ax_s.grid(alpha=0.3, linestyle="--")
    ax_s.legend(frameon=False, fontsize=8.2, loc="upper left")

    fig.suptitle(
        f"Figure 16 — Cross-State Global Sensitivity Synthesis Across All 8 Target States ({decade})",
        fontsize=12.5,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()
    return fig

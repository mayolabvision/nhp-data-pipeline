# sorting_plots.py
"""
Sorting quality plots, made from the SortingAnalyzer that postprocessing saved.

    sorting_summary.png                  the whole probe on one page
    sorting_waveforms.png                mean waveform of every cluster, ordered by depth
    clusters/clust0001_sorting.png       one page per cluster

Everything is loaded once, then the clusters are shared out over all the cores. The
preprocessed recording and the raw data are not needed.
"""
import multiprocessing
import os
import traceback
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure

from spikeinterface import load_sorting_analyzer
from spikeinterface.core.template_tools import get_template_extremum_channel

N_TIME_BINS = 60       # bins across the session for the firing rate and amplitude
N_WAVEFORM_PARTS = 6   # the session is cut into this many parts to compare mean waveforms
MAX_DOTS = 5000        # most spikes drawn per cluster in the amplitude and depth plots

INK, GRAY, LIGHT = "#191919", "#666666", "#d9d9d9"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
LABEL_COLORS = {"good": BLUE, "mua": ORANGE}

BLUES = LinearSegmentedColormap.from_list("blues", ["#cce3fd", "#84b9f3", "#338ced", "#1757ac", "#0e3d7e"])
EARLY_LATE = LinearSegmentedColormap.from_list("early_late", ["#84b9f3", "#338ced", "#1757ac", "#0b2c5c"])
BLUE_RED = LinearSegmentedColormap.from_list("blue_red", ["#0f4a96", "#338ced", "#efefef", "#ec4647", "#9c1f20"])

# Metrics listed on each cluster's page: column in cluster_metrics.csv, name shown, number format
METRICS = [
    ("num_spikes", "spikes", "{:,.0f}"),
    ("firing_rate", "firing rate (Hz)", "{:.2f}"),
    ("presence_ratio", "presence ratio", "{:.2f}"),
    ("snr", "SNR", "{:.1f}"),
    ("isi_violations_ratio", "ISI violations ratio", "{:.3f}"),
    ("rp_contamination", "refractory contam.", "{:.3f}"),
    ("sliding_rp_violation", "sliding RP contam.", "{:.3f}"),
    ("amplitude_cutoff", "amplitude cutoff", "{:.3f}"),
    ("noise_cutoff", "noise cutoff", "{:.2f}"),
    ("sd_ratio", "SD ratio", "{:.2f}"),
    ("drift_ptp", "drift range (µm)", "{:.1f}"),
    ("d_prime", "d-prime", "{:.1f}"),
    ("isolation_distance", "isolation distance", "{:.0f}"),
    ("l_ratio", "L-ratio", "{:.3g}"),
    ("nn_hit_rate", "nearest-neighbor hit", "{:.2f}"),
]

# Metrics shown as histograms on the summary page: column, name shown, x limits (None = from the data)
SUMMARY_METRICS = [
    ("firing_rate", "firing rate (Hz)", None),
    ("snr", "SNR", None),
    ("presence_ratio", "presence ratio", (0, 1)),
    ("isi_violations_ratio", "ISI violations ratio", (0, 2)),
    ("rp_contamination", "refractory contamination", (0, 1)),
    ("amplitude_cutoff", "amplitude cutoff", (0, 0.5)),
]

D = {}   # everything the plots need. Filled before the workers start, so they all share one copy


def plot_sorting(analyzer_path, sorter_path, metrics_path, figs_path, title, n_workers=1):
    """Make the sorting quality plots for one probe. Raises an error if any cluster failed."""
    figs_path = Path(figs_path)
    (figs_path / "clusters").mkdir(parents=True, exist_ok=True)

    _load(analyzer_path, sorter_path, metrics_path)
    D.update(title=title, figs_path=figs_path)
    n_units = len(D["unit_ids"])
    _print_time(f"loaded {n_units} clusters, {len(D['times']):,} spikes")

    # Forked workers see D without copying it. Clusters are handed out one at a time, so a slow
    # one doesn't hold up the others.
    rates = np.full((n_units, N_TIME_BINS), np.nan)
    amplitudes = np.full((n_units, N_TIME_BINS), np.nan)
    failed = []
    with multiprocessing.get_context("fork").Pool(n_workers) as pool:
        for n_done, (u, rate, amplitude, error) in enumerate(pool.imap_unordered(_run_unit, range(n_units)), start=1):
            if error:
                failed.append(D["unit_ids"][u])
                print(f"cluster {D['unit_ids'][u]} FAILED:\n{error}", flush=True)
            else:
                rates[u], amplitudes[u] = rate, amplitude
            if n_done % 50 == 0 or n_done == n_units:
                _print_time(f"{n_done} of {n_units} clusters plotted")

    _plot_summary(rates, amplitudes)
    _plot_all_waveforms()
    _print_time(f"summary plots saved: {figs_path}")

    if failed:
        raise RuntimeError(f"{len(failed)} of {n_units} clusters could not be plotted: {failed}")


def _print_time(step):
    print(f"[{datetime.now():%H:%M:%S}] {step}", flush=True)


# ------------------------------------------------------------------------------------------
# Loading
# ------------------------------------------------------------------------------------------

def _load(analyzer_path, sorter_path, metrics_path):
    analyzer = load_sorting_analyzer(analyzer_path, load_extensions=False)

    def extension(name, key):
        """One saved array, or None if this protocol didn't compute it."""
        ext = analyzer.get_extension(name)
        return None if ext is None else ext.data[key]

    for name in ("random_spikes", "waveforms", "templates", "spike_amplitudes", "spike_locations"):
        if analyzer.get_extension(name) is None:
            raise RuntimeError(f"'{name}' is missing from {analyzer_path}. Run the postprocess stage first")

    fs = analyzer.sampling_frequency
    unit_ids = analyzer.unit_ids
    n_units = len(unit_ids)

    # Put each cluster's spikes next to each other, still in time order
    spikes = analyzer.sorting.to_spike_vector()
    unit_index = spikes["unit_index"]
    order = np.argsort(unit_index.astype("int32"), kind="stable")
    edges = np.concatenate([[0], np.cumsum(np.bincount(unit_index, minlength=n_units))])

    # The spikes whose waveforms were saved, also sorted by cluster
    picked = np.asarray(extension("random_spikes", "random_spikes_indices"))
    picked_unit = unit_index[picked]
    picked_order = np.argsort(picked_unit, kind="stable")
    picked_edges = np.concatenate([[0], np.cumsum(np.bincount(picked_unit, minlength=n_units))])

    templates = np.asarray(extension("templates", "average"))
    if analyzer.sparsity is None:
        mask = np.ones((n_units, templates.shape[2]), dtype=bool)
    else:
        mask = analyzer.sparsity.mask

    # The same channel SpikeInterface measured the spike amplitudes on
    best_channels = get_template_extremum_channel(analyzer, outputs="index")

    waveforms_ext = analyzer.get_extension("waveforms")
    locations = analyzer.get_extension("unit_locations")
    spike_depths = np.asarray(extension("spike_locations", "spike_locations")["y"], dtype="float32")[order]
    if locations is not None:
        unit_xy = np.asarray(locations.data["unit_locations"])[:, :2]
    else:
        unit_xy = np.full((n_units, 2), np.nan)
        for u in range(n_units):
            if edges[u + 1] > edges[u]:
                unit_xy[u, 1] = np.nanmedian(spike_depths[edges[u]:edges[u + 1]])

    projections = extension("principal_components", "pca_projection")
    if projections is not None and projections.ndim != 3:   # "concatenated" mode has no channels
        projections = None

    D.clear()
    D.update(
        unit_ids=unit_ids,
        duration_min=analyzer.get_total_samples() / fs / 60,
        edges=edges,
        times=(spikes["sample_index"][order] / fs / 60).astype("float32"),
        amplitudes=np.abs(np.asarray(extension("spike_amplitudes", "amplitudes"), dtype="float32"))[order],
        depths=spike_depths,
        picked_order=picked_order,
        picked_edges=picked_edges,
        picked_times=(spikes["sample_index"][picked] / fs / 60).astype("float32"),
        # Read into memory in one go: much faster than each worker picking rows out of the file
        waveforms=np.array(waveforms_ext.data["waveforms"]),
        projections=None if projections is None else np.array(projections),
        waveform_ms=(np.arange(templates.shape[1]) - waveforms_ext.nbefore) / fs * 1000,
        templates=templates,
        mask=mask,
        best_channel=np.array([best_channels[unit_id] for unit_id in unit_ids]),
        channel_xy=analyzer.get_channel_locations(),
        channel_ids=analyzer.channel_ids,
        unit_xy=unit_xy,
        ccgs=extension("correlograms", "ccgs"),
        ccg_bins=extension("correlograms", "bins"),
        isis=extension("isi_histograms", "isi_histograms"),
        isi_bins=extension("isi_histograms", "bins"),
        similarity=extension("template_similarity", "similarity"),
        labels=_load_labels(sorter_path, unit_ids),
        metrics=_load_metrics(metrics_path, unit_ids),
    )


def _load_labels(sorter_path, unit_ids):
    """Kilosort's good/mua label for each cluster."""
    label_file = Path(sorter_path) / "sorter_output" / "cluster_KSLabel.tsv"
    if not label_file.is_file():
        return ["unlabeled"] * len(unit_ids)
    table = pd.read_csv(label_file, sep="\t")
    labels = dict(zip(table["cluster_id"].astype(str), table["KSLabel"]))
    return [labels.get(str(unit_id), "unlabeled") for unit_id in unit_ids]


def _load_metrics(metrics_path, unit_ids):
    metrics_file = Path(metrics_path) / "cluster_metrics.csv"
    if not metrics_file.is_file():
        print(f"No {metrics_file}, so the plots won't have quality metrics")
        return pd.DataFrame(index=[str(unit_id) for unit_id in unit_ids])
    wanted = {"cluster_id"} | {name for name, _, _ in METRICS} | {name for name, _, _ in SUMMARY_METRICS}
    metrics = pd.read_csv(metrics_file, usecols=lambda column: column in wanted)
    metrics.index = metrics.pop("cluster_id").astype(str)
    return metrics.reindex([str(unit_id) for unit_id in unit_ids])


# ------------------------------------------------------------------------------------------
# One page per cluster
# ------------------------------------------------------------------------------------------

def _run_unit(u):
    try:
        rate, amplitude = _plot_unit(u)
        return u, rate, amplitude, None
    except Exception:   # one bad cluster shouldn't lose the rest
        return u, None, None, traceback.format_exc()


def _unit_name(u):
    unit_id = str(D["unit_ids"][u])
    return f"clust{unit_id.zfill(4)}"


def _style(ax, title=None, xlabel=None, ylabel=None):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(LIGHT)
    ax.tick_params(colors=GRAY, labelsize=8, length=3)
    if title:
        ax.set_title(title, fontsize=10, color=INK, loc="left")
    if xlabel:
        ax.set_xlabel(xlabel, fontsize=9, color=GRAY)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=9, color=GRAY)


def _plot_unit(u):
    spikes = slice(D["edges"][u], D["edges"][u + 1])
    times, amplitudes, depths = D["times"][spikes], D["amplitudes"][spikes], D["depths"][spikes]
    duration = D["duration_min"]
    best = D["best_channel"][u]
    ms = D["waveform_ms"]

    # This cluster's saved waveforms on its best channel, in time order. Saved waveforms only
    # have the channels near the cluster, so find where the best one is among those.
    rows = D["picked_order"][D["picked_edges"][u]:D["picked_edges"][u + 1]]
    best_column = np.flatnonzero(D["mask"][u]).searchsorted(best)
    waveforms = D["waveforms"][rows, :, best_column]
    waveform_times = D["picked_times"][rows]

    # Firing rate and amplitude across the session
    time_edges = np.linspace(0, duration, N_TIME_BINS + 1)
    time_centers = (time_edges[:-1] + time_edges[1:]) / 2
    bin_of_spike = np.clip(np.searchsorted(time_edges, times, side="right") - 1, 0, N_TIME_BINS - 1)
    counts = np.bincount(bin_of_spike, minlength=N_TIME_BINS)
    rate = counts / (time_edges[1] * 60)
    starts = np.concatenate([[0], np.cumsum(counts)])
    amplitude = np.array([np.median(amplitudes[a:b]) if b > a else np.nan
                          for a, b in zip(starts[:-1], starts[1:])])

    fig = Figure(figsize=(17, 10), facecolor="white")
    FigureCanvasAgg(fig)
    grid = fig.add_gridspec(3, 5, left=0.045, right=0.985, top=0.885, bottom=0.06, wspace=0.32, hspace=0.42,
                            width_ratios=[1.05, 1.25, 1.25, 1.1, 0.85])

    label = D["labels"][u]
    fig.text(0.045, 0.955, f"Cluster {D['unit_ids'][u]}", fontsize=18, color=INK, weight="bold")
    fig.text(0.15, 0.957, f"{label}   |   best channel {D['channel_ids'][best]}   |   depth {D['unit_xy'][u, 1]:.0f} µm",
             fontsize=12, color=GRAY)
    fig.text(0.045, 0.928, D["title"], fontsize=10, color=GRAY)

    _draw_probe_waveforms(fig.add_subplot(grid[:2, 0]), u)
    _draw_waveforms_over_time(fig.add_subplot(grid[0, 1]), waveforms, waveform_times, ms)
    _draw_waveform_image(fig, fig.add_subplot(grid[0, 2]), waveforms, waveform_times, ms)
    _draw_neighbors(fig.add_subplot(grid[0, 3]), u)

    # Dots are a random subset of the spikes; the lines use all of them
    dots = slice(None)
    if len(times) > MAX_DOTS:
        dots = np.sort(np.random.default_rng(0).choice(len(times), MAX_DOTS, replace=False))

    ax = fig.add_subplot(grid[1, 1:3])
    ax.plot(times[dots], amplitudes[dots], ".", ms=2, color="#84b9f3", alpha=0.5, rasterized=True)
    ax.plot(time_centers, amplitude, color="#0e3d7e", lw=2)
    ax.set_xlim(0, duration)
    top = np.percentile(amplitudes, 99.9) * 1.1 if len(amplitudes) else 1
    ax.set_ylim(0, top)
    _style(ax, "Amplitude over the session (line = median)", None, "amplitude (µV)")

    ax = fig.add_subplot(grid[1, 3])
    ax.hist(amplitudes, bins=np.linspace(0, top, 80), color=BLUE)
    ax.set_xlim(0, top)
    _style(ax, "Amplitudes (cut off at the left = missed spikes)", "amplitude (µV)", "spikes")

    ax = fig.add_subplot(grid[2, 0])
    _draw_autocorrelogram(ax, u)

    ax = fig.add_subplot(grid[2, 1])
    ax.fill_between(time_centers, rate, color="#cce3fd", lw=0)
    ax.plot(time_centers, rate, color=BLUE, lw=1.5)
    ax.set_xlim(0, duration)
    ax.set_ylim(0, None)
    _style(ax, "Firing rate", "time in sorted recording (min)", "spikes/s")

    ax = fig.add_subplot(grid[2, 2])
    ax.plot(times[dots], depths[dots], ".", ms=2, color=BLUE, alpha=0.3, rasterized=True)
    ax.set_xlim(0, duration)
    if len(depths):
        middle = np.nanmedian(depths)
        ax.set_ylim(middle - 60, middle + 60)
    _style(ax, "Spike depth", "time in sorted recording (min)", "depth (µm)")

    ax = fig.add_subplot(grid[2, 3])
    if D["isis"] is not None:
        ax.bar(D["isi_bins"][:-1], D["isis"][u], width=np.diff(D["isi_bins"]), align="edge", color=BLUE)
        ax.set_xlim(0, D["isi_bins"][-1])
    ax.axvline(1.5, color=ORANGE, lw=1.5, ls="--")
    _style(ax, "Time between spikes (dashed = 1.5 ms)", "ms", "spikes")

    ax = fig.add_subplot(grid[:, 4])
    ax.axis("off")
    ax.text(0, 1, "Quality metrics", fontsize=11, color=INK, weight="bold", va="top", transform=ax.transAxes)
    row = D["metrics"].iloc[u]
    shown = [(name, text, fmt) for name, text, fmt in METRICS if name in row.index]
    for i, (name, text, fmt) in enumerate(shown):
        y = 0.955 - 0.038 * i
        value = "–" if pd.isna(row[name]) else fmt.format(row[name])
        ax.text(0, y, text, fontsize=9.5, color=GRAY, va="top", transform=ax.transAxes)
        ax.text(1, y, value, fontsize=9.5, color=INK, va="top", ha="right", transform=ax.transAxes)

    fig.savefig(D["figs_path"] / "clusters" / f"{_unit_name(u)}_sorting.png", dpi=130)
    return rate, amplitude


def _draw_probe_waveforms(ax, u, max_channels=16):
    """Mean waveform on the channels around the best one, drawn where they are on the probe."""
    xy = D["channel_xy"]
    best = D["best_channel"][u]
    near = np.flatnonzero(D["mask"][u])
    near = near[np.argsort(np.linalg.norm(xy[near] - xy[best], axis=1), kind="stable")][:max_channels]
    template = D["templates"][u]

    columns = np.unique(xy[near, 0])
    rows = np.unique(xy[near, 1])
    width = 0.8 * (np.diff(columns).min() if len(columns) > 1 else 40)
    spacing = np.diff(rows).min() if len(rows) > 1 else 40
    height = 1.8 * spacing / max(np.ptp(template[:, best]), 1e-9)
    x = np.linspace(-width / 2, width / 2, template.shape[0])
    for channel in near:
        color, lw = (ORANGE, 2) if channel == best else (BLUE, 1.2)
        ax.plot(xy[channel, 0] + x, xy[channel, 1] + template[:, channel] * height, color=color, lw=lw)
    ax.set_xlim(columns[0] - width * 0.75, columns[-1] + width * 0.75)
    ax.set_xticks(columns)
    _style(ax, "On the probe (orange = best)", "x (µm)", "depth (µm)")


def _draw_waveforms_over_time(ax, waveforms, times, ms):
    """Every saved waveform in gray, with the mean of each part of the session on top."""
    if len(waveforms):
        shown = waveforms[np.linspace(0, len(waveforms) - 1, min(len(waveforms), 150)).astype(int)]
        ax.add_collection(LineCollection([np.column_stack([ms, w]) for w in shown], colors=LIGHT, linewidths=0.4))
    edges = np.linspace(0, D["duration_min"], N_WAVEFORM_PARTS + 1)
    means = []
    for part in range(N_WAVEFORM_PARTS):
        inside = (times >= edges[part]) & (times <= edges[part + 1])
        if inside.sum() >= 5:   # fewer is too noisy to compare
            means.append(waveforms[inside].mean(axis=0))
            ax.plot(ms, means[-1], color=EARLY_LATE(part / (N_WAVEFORM_PARTS - 1)), lw=1.8,
                    label=f"{edges[part]:.0f}–{edges[part + 1]:.0f} min")
    if means:
        ax.legend(fontsize=7, loc="lower right", labelcolor=GRAY, handlelength=1.2, edgecolor="none", framealpha=0.85)
        peak = np.abs(means).max()
        ax.set_ylim(-peak * 1.7, peak * 1.7)
    ax.set_xlim(ms[0], ms[-1])
    _style(ax, "Mean waveform, early to late", "ms", "µV")


def _draw_waveform_image(fig, ax, waveforms, times, ms):
    """One row per spike, first spike at the top."""
    if len(waveforms):
        limit = max(np.percentile(np.abs(waveforms), 99.5), 1e-9)
        image = ax.imshow(waveforms, aspect="auto", cmap=BLUE_RED, vmin=-limit, vmax=limit, interpolation="nearest",
                          extent=[ms[0], ms[-1], len(waveforms), 0])
        bar = fig.colorbar(image, ax=ax, pad=0.02, fraction=0.05)
        bar.outline.set_visible(False)
        bar.ax.tick_params(colors=GRAY, labelsize=7, length=2)
        # Rows are spikes, so label them with the time they happened
        ticks = np.linspace(0, len(waveforms) - 1, 5).astype(int)
        ax.set_yticks(ticks + 0.5, [f"{times[i]:.0f}" for i in ticks])
    _style(ax, f"{len(waveforms)} random spikes (color = µV)", "ms", "time (min)")


def _draw_neighbors(ax, u):
    """This cluster and its two most similar neighbors, in the first two PCs of its best channel."""
    title = "Isolation from similar clusters (best channel)"
    if D["projections"] is None or D["similarity"] is None:
        ax.text(0.5, 0.5, "needs principal_components\nand template_similarity", ha="center", va="center",
                fontsize=9, color=GRAY, transform=ax.transAxes)
        _style(ax, title)
        return

    best = D["best_channel"][u]
    others = np.flatnonzero(D["mask"][:, best])   # clusters that also have data on this channel
    others = others[others != u]
    others = others[np.argsort(D["similarity"][u, others])[::-1]][:2]
    drawn = []
    for unit, color in [*zip(others, (ORANGE, AQUA)), (u, BLUE)]:
        rows = D["picked_order"][D["picked_edges"][unit]:D["picked_edges"][unit + 1]]
        column = np.flatnonzero(D["mask"][unit]).searchsorted(best)
        points = D["projections"][rows, :2, column]
        if points.shape[1] < 2 or not len(points):
            continue
        name = f"{D['unit_ids'][unit]}" if unit == u else f"{D['unit_ids'][unit]} (similarity {D['similarity'][u, unit]:.2f})"
        ax.plot(points[:, 0], points[:, 1], ".", ms=3.5, alpha=0.6, color=color, label=name)
        drawn.append(points)
    if drawn:
        low, high = np.nanpercentile(np.vstack(drawn), [0.5, 99.5], axis=0)
        pad = np.maximum((high - low) * 0.15, 1e-6)
        ax.set_xlim(low[0] - pad[0], high[0] + pad[0])
        ax.set_ylim(low[1] - pad[1], high[1] + pad[1] * 3)   # room for the legend
        ax.legend(fontsize=7.5, frameon=False, loc="upper left", labelcolor=GRAY, markerscale=2, handletextpad=0.2)
    _style(ax, title, "PC 1", "PC 2")


def _draw_autocorrelogram(ax, u):
    if D["ccgs"] is not None:
        bins = D["ccg_bins"]
        ax.bar(bins[:-1], D["ccgs"][u, u], width=np.diff(bins), align="edge", color=BLUE)
        ax.set_xlim(bins[0], bins[-1])
    _style(ax, "Autocorrelogram", "lag (ms)", "spike pairs")


# ------------------------------------------------------------------------------------------
# Whole probe
# ------------------------------------------------------------------------------------------

def _label_groups():
    """Labels present in this session, with their clusters and color."""
    labels = np.array(D["labels"])
    names = sorted(set(labels), key=lambda name: (name != "good", name != "mua", name))
    return [(name, np.flatnonzero(labels == name), LABEL_COLORS.get(name, GRAY)) for name in names]


def _plot_summary(rates, amplitudes):
    duration = D["duration_min"]
    by_depth = np.argsort(D["unit_xy"][:, 1])
    groups = _label_groups()
    n_units = len(by_depth)

    fig = Figure(figsize=(20, 14), facecolor="white")
    FigureCanvasAgg(fig)
    grid = fig.add_gridspec(3, 6, left=0.045, right=0.975, top=0.90, bottom=0.05, hspace=0.33, wspace=0.42)
    counts = ", ".join(f"{len(units)} {name}" for name, units, _ in groups)
    fig.text(0.045, 0.955, f"{n_units} clusters: {counts}", fontsize=18, color=INK, weight="bold")
    fig.text(0.045, 0.932, f"{D['title']}   |   {len(D['times']):,} spikes in {duration:.0f} min", fontsize=11, color=GRAY)

    # Drift map
    ax = fig.add_subplot(grid[0, :3])
    n_spikes = len(D["times"])
    pick = np.random.default_rng(0).integers(0, n_spikes, min(n_spikes, 200_000))
    size = np.log10(np.maximum(D["amplitudes"][pick], 1))
    points = ax.scatter(D["times"][pick], D["depths"][pick], s=1, c=size, cmap=BLUES, lw=0, alpha=0.6,
                        vmin=np.percentile(size, 2), vmax=np.percentile(size, 98), rasterized=True)
    bar = _colorbar(fig, points, ax, "amplitude (µV)")
    ticks = [t for t in (5, 10, 20, 30, 50, 100, 200, 500, 1000) if points.norm.vmin <= np.log10(t) <= points.norm.vmax]
    bar.set_ticks(np.log10(ticks), labels=[str(t) for t in ticks])
    ax.set_xlim(0, duration)
    _depth_limits(ax)
    _style(ax, "Drift map (random spikes)", "time in sorted recording (min)", "depth (µm)")

    # Where the clusters are, and how much they fire
    ax = fig.add_subplot(grid[0, 3])
    mean_rate = np.maximum(np.diff(D["edges"]) / (duration * 60), 1e-3)
    for name, units, color in groups:
        ax.scatter(mean_rate[units], D["unit_xy"][units, 1], s=16, color=color, alpha=0.7, lw=0, label=name)
    ax.set_xscale("log")
    ax.legend(fontsize=8, frameon=False, labelcolor=GRAY, loc="upper left")
    _depth_limits(ax)
    _style(ax, "Firing rate by depth", "spikes/s", "depth (µm)")

    # How similar the clusters' templates are
    ax = fig.add_subplot(grid[0, 4:])
    ax.set_anchor("W")
    if D["similarity"] is not None:
        image = ax.imshow(D["similarity"][np.ix_(by_depth, by_depth)], cmap=BLUES, vmin=0, vmax=1, origin="lower",
                          interpolation="nearest", aspect="equal")
        _colorbar(fig, image, ax, "similarity")
    _style(ax, "Template similarity (dark off-diagonal = maybe split)",
           "clusters, by depth", "clusters, by depth")

    # Stability: one row per cluster
    with np.errstate(all="ignore"):
        rate_change = rates / np.nanmax(rates, axis=1, keepdims=True)
        typical = np.array([np.median(D["amplitudes"][a:b]) if b > a else np.nan
                            for a, b in zip(D["edges"][:-1], D["edges"][1:])])
        amplitude_change = 100 * (amplitudes / typical[:, None] - 1)
    extent = [0, duration, 0, n_units]

    ax = fig.add_subplot(grid[1, :3])
    image = ax.imshow(rate_change[by_depth], cmap=BLUES, vmin=0, vmax=1, origin="lower", aspect="auto", extent=extent,
                      interpolation="nearest")
    _colorbar(fig, image, ax, "fraction of its highest rate")
    _style(ax, "Firing rate stability", "time in sorted recording (min)", "clusters, by depth")

    ax = fig.add_subplot(grid[1, 3:])
    ax.set_facecolor("white")
    image = ax.imshow(amplitude_change[by_depth], cmap=BLUE_RED, vmin=-50, vmax=50, origin="lower", aspect="auto",
                      extent=extent, interpolation="nearest")
    _colorbar(fig, image, ax, "% change from its median")
    _style(ax, "Amplitude stability (white = no spikes)", "time in sorted recording (min)", "clusters, by depth")

    # Quality metrics
    for i, (name, text, limits) in enumerate(SUMMARY_METRICS):
        ax = fig.add_subplot(grid[2, i])
        _style(ax, None, text, "clusters" if i == 0 else None)
        if name not in D["metrics"] or not np.isfinite(D["metrics"][name]).any():
            ax.text(0.5, 0.5, "not computed", ha="center", va="center", fontsize=9, color=GRAY, transform=ax.transAxes)
            continue
        values = D["metrics"][name].to_numpy(dtype=float)
        finite = values[np.isfinite(values)]
        low, high = limits or (min(0, finite.min()), np.percentile(finite, 99))
        if high <= low:
            high = low + 1
        # Values past the ends are counted in the first or last bar
        parts = [np.clip(values[units][np.isfinite(values[units])], low, high) for _, units, _ in groups]
        ax.hist(parts, bins=np.linspace(low, high, 26), stacked=True, color=[color for _, _, color in groups],
                label=[group[0] for group in groups], rwidth=0.9)
        ax.axvline(np.clip(np.median(finite), low, high), color=INK, lw=1.2, ls="--")
        ax.set_title(f"median {np.median(finite):.2f}", fontsize=10, color=INK, loc="left")
        if i == 0:
            ax.legend(fontsize=8, frameon=False, labelcolor=GRAY)

    fig.savefig(D["figs_path"] / "sorting_summary.png", dpi=150)


def _depth_limits(ax):
    y = D["channel_xy"][:, 1]
    ax.set_ylim(y.min() - 40, y.max() + 40)


def _colorbar(fig, image, ax, label):
    bar = fig.colorbar(image, ax=ax, pad=0.015, fraction=0.04)
    bar.outline.set_visible(False)
    bar.ax.tick_params(colors=GRAY, labelsize=8, length=2)
    bar.set_label(label, fontsize=9, color=GRAY)
    if bar.solids is not None:
        bar.solids.set_alpha(1)
    return bar


def _plot_all_waveforms(n_columns=20):
    """Mean waveform of every cluster on its best channel, each scaled to its own size."""
    by_depth = np.argsort(D["unit_xy"][:, 1])[::-1]
    n_units = len(by_depth)
    n_columns = min(n_columns, n_units)
    n_rows = int(np.ceil(n_units / n_columns))
    x = np.linspace(0, 0.8, len(D["waveform_ms"]))

    fig = Figure(figsize=(max(n_columns, 8), n_rows * 0.95 + 1.2), facecolor="white")
    FigureCanvasAgg(fig)
    top = 1 - 1.0 / fig.get_figheight()
    ax = fig.add_axes([0.02, 0.01, 0.96, top - 0.01])
    for name, _, color in _label_groups():
        lines = []
        for position, u in enumerate(by_depth):
            if D["labels"][u] != name:
                continue
            row, column = divmod(position, n_columns)
            waveform = D["templates"][u, :, D["best_channel"][u]]
            shape = (waveform - waveform.min()) / max(np.ptp(waveform), 1e-9)   # 0 to 1
            lines.append(np.column_stack([column + x, -row - 0.35 + 0.65 * shape]))
            ax.text(column + 0.4, -row + 0.37, f"{D['unit_ids'][u]}  ({np.ptp(waveform):.0f} µV)", fontsize=6.5,
                    color=GRAY, ha="center")
        ax.add_collection(LineCollection(lines, colors=color, linewidths=1.4, label=name))
    ax.set_xlim(-0.1, n_columns)
    ax.set_ylim(-n_rows + 0.35, 0.65)
    ax.axis("off")
    ax.legend(fontsize=9, frameon=False, labelcolor=GRAY, loc="lower right", bbox_to_anchor=(1, 1), ncols=3)
    fig.text(0.02, 1 - 0.4 / fig.get_figheight(), "Mean waveforms on the best channel, ordered by depth",
             fontsize=13, color=INK, weight="bold")
    fig.text(0.02, 1 - 0.7 / fig.get_figheight(), f"{D['title']}   |   cluster (peak-to-peak size)", fontsize=9, color=GRAY)
    fig.savefig(D["figs_path"] / "sorting_waveforms.png", dpi=150)

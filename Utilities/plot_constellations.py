#!/usr/bin/env python3
"""Bubble plot of constellation orbital shells from conlist_to_json.py output.

Each shell is plotted at (alt, inc), colored by constellation code. Marker
area represents totSat (the planned number of satellites). Missing values
are shown as unfilled circles, rather than being mistaken for zero.

Examples
--------
    python plot_constellations.py constellations.json
    python plot_constellations.py constellations.json SG1
    python plot_constellations.py constellations.json all -o all.svg
    python plot_constellations.py constellations.json all --max-alt 2000
    python plot_constellations.py constellations.json all --xscale linear --show

Requires: matplotlib (pip install matplotlib)
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


MIN_MARKER_AREA = 15.0      # points squared; 0 satellites still visible
MISSING_MARKER_AREA = 24.0  # hollow symbol for undefined totSat


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("json_file", type=Path, help="JSON file produced by conlist_to_json.py")
    parser.add_argument("code", nargs="?", default="all", help="Constellation code (e.g. SG1) or 'all' [default]")
    parser.add_argument("-o", "--output", type=Path, help="Output image; file extension selects PNG, SVG, PDF, etc.")
    parser.add_argument("--xscale", choices=("auto", "linear", "log"), default="auto",
                        help="Altitude axis scale [default: auto; log when altitude spans >20x]")
    parser.add_argument("--max-alt", type=float, help="Only display shells at or below this altitude [km]")
    parser.add_argument("--min-alt", type=float, help="Only display shells at or above this altitude [km]")
    parser.add_argument("--size-max", type=float, default=450.0,
                        help="Area (points squared) added for the largest planned shell [default: 450]")
    parser.add_argument("--dpi", type=int, default=180, help="Resolution for raster output [default: 180]")
    parser.add_argument("--show", action="store_true", help="Also open an interactive Matplotlib window; click a bubble for details")
    return parser.parse_args()


def number(value):
    """Return a finite float or None, avoiding string/dict/sentinel surprises."""
    if value is None or isinstance(value, bool):
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def get_shells(data, requested_code, min_alt=None, max_alt=None):
    if not isinstance(data, list):
        raise ValueError("Expected a JSON list of constellation objects")

    codes = [str(c.get("code", "")) for c in data if isinstance(c, dict)]
    selected_code = requested_code.casefold()
    if selected_code != "all" and not any(c.casefold() == selected_code for c in codes):
        raise ValueError(f"Unknown constellation code {requested_code!r}. Available: {', '.join(codes)}")

    shells = []
    omitted = 0
    for constellation in data:
        if not isinstance(constellation, dict):
            raise ValueError("Each constellation must be a JSON object")
        code = str(constellation.get("code", ""))
        if selected_code != "all" and code.casefold() != selected_code:
            continue
        source_shells = constellation.get("shells", {})
        if not isinstance(source_shells, dict):
            raise ValueError(f"The 'shells' value for {code} must be a dictionary")
        for shell_id, shell in source_shells.items():
            if not isinstance(shell, dict):
                omitted += 1
                continue
            alt = number(shell.get("alt"))
            inc = number(shell.get("inc"))
            if alt is None or inc is None:
                omitted += 1
                continue
            if (min_alt is not None and alt < min_alt) or (max_alt is not None and alt > max_alt):
                continue
            count = number(shell.get("totSat"))
            if count is not None and count < 0:
                count = None
            shells.append(dict(
                code=code,
                name=constellation.get("name", code),
                shell_id=shell_id,
                label=shell.get("label", shell_id),
                alt=alt, inc=inc, totSat=count,
            ))
    return shells, omitted


def colors_for_codes(codes):
    """Use up to 60 categorical colors, dispersing near-identical shades."""
    palette = []
    for name in ("tab20", "tab20b", "tab20c"):
        cmap = plt.get_cmap(name)
        colors = [cmap(i) for i in range(20)]
        palette.extend(colors[::2] + colors[1::2])
    return {code: palette[i % len(palette)] for i, code in enumerate(codes)}


def nice_size_values(maximum):
    if maximum <= 0:
        return [0]
    values = []
    for v in (10, 50, 100, 500, 1000, 5000, 10000, 50000, 100000):
        if v <= maximum and v >= maximum / 150:
            values.append(v)
    # A short legend covering small, intermediate and large shells.
    if len(values) > 3:
        values = [values[0], values[len(values)//2], values[-1]]
    if not values:
        values = [round(maximum)]
    return sorted(set(values))


def plot(shells, code, filename, xscale="auto", size_max=450.0, dpi=180, show=False, all_codes=None):
    if not shells:
        raise ValueError("No shells with valid altitude and inclination were found for this selection")

    codes = list(dict.fromkeys(s["code"] for s in shells))  # input-file order
    # Keep each constellation's color stable even when plotting just one code.
    colors = colors_for_codes(all_codes if all_codes is not None else codes)
    all_mode = code.casefold() == "all"
    fig, ax = plt.subplots(figsize=(16, 9) if all_mode else (10, 7))
    if all_mode:
        fig.subplots_adjust(left=0.075, right=0.765, top=0.89, bottom=0.11)
    else:
        fig.subplots_adjust(left=0.12, right=0.94, top=0.88, bottom=0.13)

    max_count = max((s["totSat"] for s in shells if s["totSat"] is not None), default=0)

    def area(count):
        if count is None:
            return MISSING_MARKER_AREA
        return MIN_MARKER_AREA + (size_max * count / max_count if max_count > 0 else 0.0)

    artists = {}
    for current_code in codes:
        records = [s for s in shells if s["code"] == current_code]
        # Large markers first, small ones on top, so small shells remain visible.
        defined = sorted((s for s in records if s["totSat"] is not None),
                         key=lambda s: -s["totSat"])
        missing = [s for s in records if s["totSat"] is None]
        if defined:
            artist = ax.scatter(
                [s["alt"] for s in defined], [s["inc"] for s in defined],
                s=[area(s["totSat"]) for s in defined],
                c=[colors[current_code]], alpha=0.58,
                edgecolors="black", linewidths=0.25, picker=5, zorder=3,
            )
            artists[artist] = defined
        if missing:
            artist = ax.scatter(
                [s["alt"] for s in missing], [s["inc"] for s in missing],
                s=MISSING_MARKER_AREA, facecolors="none",
                edgecolors=[colors[current_code]], linewidths=1.2,
                picker=5, zorder=4,
            )
            artists[artist] = missing

    altitudes = [s["alt"] for s in shells]
    chosen_scale = xscale
    if chosen_scale == "auto":
        positive_alt = [a for a in altitudes if a > 0]
        chosen_scale = "log" if (positive_alt and min(positive_alt) == min(altitudes)
                                 and max(altitudes) / min(positive_alt) > 20) else "linear"
    if chosen_scale == "log":
        if any(a <= 0 for a in altitudes):
            raise ValueError("Log altitude axis requires all plotted altitudes to be positive")
        ax.set_xscale("log")

    ax.set_xlabel("Orbital altitude / perigee (km)", fontsize=12)
    ax.set_ylabel("Inclination (degrees)", fontsize=12)
    title = "Constellation orbital shells — altitude vs inclination" if all_mode else f"{codes[0]} — orbital shells"
    fig.suptitle(title, fontsize=16, y=0.97)
    ax.set_ylim(bottom=min(0, min(s["inc"] for s in shells) - 4), top=max(110, max(s["inc"] for s in shells) + 8) if all_mode else None)
    ax.grid(True, alpha=0.24, zorder=0)
    ax.set_axisbelow(True)

    # Size legend: exact area scaling, not logarithmic or square-root scaling.
    reference_values = nice_size_values(max_count)
    size_handles = [ax.scatter([], [], s=area(v), color="#777777", alpha=0.5,
                               edgecolor="black", linewidth=0.25) for v in reference_values]
    missing_present = any(s["totSat"] is None for s in shells)
    if missing_present:
        size_handles.append(ax.scatter([], [], s=MISSING_MARKER_AREA, facecolor="none",
                                       edgecolor="gray", linewidths=1.2))
    size_labels = [f"{v:,} satellites" for v in reference_values]
    if missing_present:
        size_labels.append("Unknown planned count (hollow)")
    size_legend = ax.legend(size_handles, size_labels, title="Bubble area ∝ planned satellites",
                            loc="upper right", frameon=True, fontsize=9, title_fontsize=9)
    ax.add_artist(size_legend)

    code_handles = [Line2D([0], [0], marker="o", linestyle="", markersize=8,
                           markerfacecolor=colors[c], markeredgecolor="black",
                           markeredgewidth=0.35, label=c) for c in codes]
    if all_mode:
        fig.legend(code_handles, codes, title="Constellations", ncol=2,
                   bbox_to_anchor=(0.78, 0.87), loc="upper left",
                   fontsize=9, title_fontsize=11, frameon=False,
                   columnspacing=1.2, handletextpad=0.4)
    else:
        ax.legend(code_handles, codes, loc="upper left", frameon=False)

    fig.text(0.075 if all_mode else 0.12, 0.035,
             f"{len(shells):,} shells  •  {len(codes)} constellation(s)  •  "
             "Small filled circles: zero planned satellites; hollow circles: undefined planned count",
             fontsize=9, color="#505050")

    # Clicking a marker in --show mode reveals shell name and original values.
    note = [None]

    def on_pick(event):
        records = artists.get(event.artist)
        if not records or not len(event.ind):
            return
        offsets = event.artist.get_offsets()
        candidate = min(event.ind, key=lambda idx: (
            (ax.transData.transform(offsets[idx])[0] - event.mouseevent.x) ** 2 +
            (ax.transData.transform(offsets[idx])[1] - event.mouseevent.y) ** 2
        ))
        item = records[int(candidate)]
        if note[0] is not None:
            note[0].remove()
        sat_text = "unknown" if item["totSat"] is None else f"{item['totSat']:g}"
        label = (f"{item['code']}: {item['label']}\n"
                 f"ID: {item['shell_id']}\n"
                 f"Altitude: {item['alt']:g} km   Inclination: {item['inc']:g}°\n"
                 f"Planned satellites: {sat_text}")
        note[0] = ax.annotate(label, (item["alt"], item["inc"]), xytext=(16, 18),
                              textcoords="offset points", bbox=dict(boxstyle="round", fc="white", alpha=0.96),
                              arrowprops=dict(arrowstyle="->", color="gray"), zorder=10)
        fig.canvas.draw_idle()

    if show:
        fig.canvas.mpl_connect("pick_event", on_pick)

    filename.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(filename, dpi=dpi)
    print(f"Saved {filename} ({len(shells)} shells from {len(codes)} constellation(s), xscale={chosen_scale}).")
    if show:
        plt.show()
    plt.close(fig)


def main() -> int:
    args = parse_args()
    if args.min_alt is not None and args.max_alt is not None and args.min_alt > args.max_alt:
        raise ValueError("--min-alt must not be larger than --max-alt")
    if args.size_max <= 0:
        raise ValueError("--size-max must be positive")
    with args.json_file.open(encoding="utf-8") as stream:
        data = json.load(stream)
    shells, omitted = get_shells(data, args.code, args.min_alt, args.max_alt)
    if omitted:
        print(f"Warning: skipped {omitted} shell(s) with missing/invalid alt or inc.", file=sys.stderr)
    overlaps = sum(n - 1 for n in Counter((s["alt"], s["inc"]) for s in shells).values() if n > 1)
    if overlaps:
        print(f"Note: {overlaps} shells have identical (alt, inc) to another shell; symbols overlap.", file=sys.stderr)
    output = args.output or args.json_file.with_name(
        args.json_file.stem + "_" + args.code.lower() + "_alt_inc.png")
    all_codes = list(dict.fromkeys(str(c.get("code", "")) for c in data if isinstance(c, dict)))
    plot(shells, args.code, output, xscale=args.xscale, size_max=args.size_max,
         dpi=args.dpi, show=args.show, all_codes=all_codes)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        sys.exit(1)

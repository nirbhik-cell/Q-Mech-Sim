"""Shared plot style, matched to the colour scheme of nirbhik-cell.github.io.

Every figure is produced in a ``light`` and a ``dark`` variant. ``save_both`` writes
``<name>.png`` (light) and ``<name>-dark.png`` (dark); the website shows the one matching the
reader's theme.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from cycler import cycler
from matplotlib.figure import Figure

THEMES: dict[str, dict[str, str]] = {
    "light": {
        "bg": "#fbf9f3",
        "text": "#14201b",
        "dim": "#4b5b54",
        "grid": "#d9d5c6",
        "accent": "#0a7a3b",
        "series": "#0a7a3b #b3541e #2b5fa8 #7a3d91 #8a7300 #1a8a8a",
    },
    "dark": {
        "bg": "#0d1114",
        "text": "#e7ecea",
        "dim": "#9aa7a2",
        "grid": "#26302c",
        "accent": "#3dff8a",
        "series": "#3dff8a #ffb454 #6cb4ff #d68cff #f0e060 #5fe0e0",
    },
}


def series_colors(theme: str) -> list[str]:
    return THEMES[theme]["series"].split()


def apply_theme(theme: str = "light") -> None:
    """Set matplotlib rcParams for the given theme."""
    if theme not in THEMES:
        raise ValueError(f"theme must be one of {sorted(THEMES)}")
    t = THEMES[theme]
    mpl.rcParams.update(
        {
            "figure.facecolor": t["bg"],
            "axes.facecolor": t["bg"],
            "savefig.facecolor": t["bg"],
            "axes.edgecolor": t["dim"],
            "axes.labelcolor": t["text"],
            "text.color": t["text"],
            "xtick.color": t["dim"],
            "ytick.color": t["dim"],
            "grid.color": t["grid"],
            "grid.linewidth": 0.7,
            "axes.grid": True,
            "axes.axisbelow": True,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.prop_cycle": cycler(color=series_colors(theme)),
            "legend.frameon": False,
            "font.family": "serif",
            "font.serif": ["Newsreader", "DejaVu Serif"],
            "mathtext.fontset": "cm",
            "font.size": 11,
            "axes.titlesize": 12,
            "axes.labelsize": 11,
            "lines.linewidth": 1.8,
            "figure.dpi": 100,
            "savefig.dpi": 200,
            "savefig.bbox": "tight",
        }
    )


def save_both(
    build: Callable[[str], Figure],
    name: str,
    out_dir: str | Path,
    formats: tuple[str, ...] = ("png",),
) -> list[Path]:
    """Call ``build(theme)`` for each theme and save the figures.

    Returns the written paths. Figures are closed afterwards to release memory.
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    for theme in ("light", "dark"):
        apply_theme(theme)
        fig = build(theme)
        suffix = "" if theme == "light" else "-dark"
        for fmt in formats:
            path = out / f"{name}{suffix}.{fmt}"
            fig.savefig(path)
            written.append(path)
        plt.close(fig)
    return written

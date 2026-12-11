"""Shared look for the /reports/ listing figures (thumbnails).

A thumbnail is drawn from the report's data for the listing, where it is shown about 270 px wide. Each script in
this folder imports `canvas()` and `save()`, draws one idea with thick marks and a few large words, and writes
site/reports/<slug>/img/thumb.png at 1200x800.

Usage: python3 tools/thumbs/<slug>.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
REPORTS = ROOT / "site" / "reports"
# light-theme values of the chart palette in assets/css/report.css
C = dict(c1="#2a78d6", c2="#eb6834", c3="#1baf7a", c4="#eda100", c5="#e87ba4", c7="#6250d6", c8="#e34948",
         axis="#8a9aa3", grid="#e6ecef", ink="#14232c", soft="#3f5560", lo="#cde2fb", hi="#0d366b")
BIG, MID = 44, 36            # font sizes in px at 1200 px wide: about 10 and 8 px in the listing


def canvas(**kw):
    """A 1200x800 figure with one axes that fills it, and font sizes given in pixels."""
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": MID * 0.72, "axes.edgecolor": C["axis"],
                         "axes.labelcolor": C["soft"], "xtick.color": C["soft"], "ytick.color": C["soft"],
                         "axes.linewidth": 2.5, "xtick.major.width": 2.5, "ytick.major.width": 2.5,
                         "xtick.major.size": 9, "ytick.major.size": 9})
    fig, ax = plt.subplots(figsize=(12, 8), dpi=100, **kw)
    for s in ("top", "right"):
        if s in ax.spines:
            ax.spines[s].set_visible(False)
    return fig, ax


def pt(px):
    """Font size in points for a height in pixels at 100 dpi."""
    return px * 0.72


def save(fig, slug, pad=0.35):
    out = REPORTS / slug / "img" / "thumb.png"
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=100, facecolor="white", bbox_inches=None)
    print(out.relative_to(ROOT))

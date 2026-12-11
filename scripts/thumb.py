"""The candidate circle: 13 pieces as arcs, each join a dot whose colour is the confidence in its sequence."""
import csv
import math

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

from thumb_style import C, REPORTS, canvas, pt, save

d = REPORTS / "circular-genome-skill" / "data"
rows = list(csv.DictReader(open(d / "1-FT3.2_candidate_circle.junctions.tsv"), delimiter="\t"))
conf = {r["join"]: r for r in csv.DictReader(open(d / "join_confidence.csv"))}
total = max(int(r["unrot_end"]) for r in rows)
fig, ax = canvas(subplot_kw=dict(projection="polar"))
fig.subplots_adjust(left=0.02, right=0.98, top=0.98, bottom=0.02)
ax.set_theta_zero_location("N"); ax.set_theta_direction(-1); ax.set_axis_off(); ax.set_ylim(0, 1.18)
ang = lambda x: 2 * math.pi * x / total
gap = 0.012
pieces = [r for r in rows if r["type"] == "CONTIG"]
for i, r in enumerate(pieces):
    a, b = ang(int(r["unrot_start0"])) + gap, ang(int(r["unrot_end"])) - gap
    n = max(2, int((b - a) * 80))
    ax.plot([a + (b - a) * k / (n - 1) for k in range(n)], [1] * n, lw=34, solid_capstyle="butt",
            color=C["c1"] if i % 2 == 0 else C["lo"])
cmap = LinearSegmentedColormap.from_list("conf", [C["c8"], C["c4"], C["c3"]])
for r in rows:
    if r["type"] != "JUNCTION":
        continue
    key = r["name"].split("_")[0]
    c = conf.get("Origin" if key == "J13" and "Origin" in conf and "J13" not in conf else key)
    v = float(c["sequence_log10_odds"] or 0) if c else 0
    mid = ang((int(r["unrot_start0"]) + int(r["unrot_end"])) / 2)
    ax.scatter([mid], [1], s=1500, color=cmap(min(v, 4) / 4), edgecolor="white", linewidth=5, zorder=5)
ax.text(0, 0, "7.68 Mb\n13 joins", ha="center", va="center", fontsize=pt(64), color=C["ink"], fontweight="bold",
        linespacing=1.25)
save(fig, "circular-genome-skill")

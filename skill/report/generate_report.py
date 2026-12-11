#!/usr/bin/env python3
"""Generate a human-friendly, self-contained HTML circular-genome closure report
with inline SVG visual evidence and optional interactive base-pair/mates viewer.

Uses Python 3 standard library only so it runs inside any minimal container.
Enforces honest closure labeling (SCORING.md Section D): a replicon is never
called "Verified closed circular" while any cycle join is unverified,
supported/candidate, graph-only, or open, or without explicit full-cycle and
origin-wrap boolean attestation.
"""
from __future__ import annotations

import argparse
import base64
import collections
import csv
import datetime
import hashlib
import html
import importlib
import json
import math
import os
import re
import statistics
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Helpers: IO, hashing, FASTA/GFA/PAF/TSV parsing
# ---------------------------------------------------------------------------

def sha256_file(path: Optional[str], short: int = 16) -> str:
    if not path or not os.path.exists(path):
        return "N/A"
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:short]


def fmt_bp(n: int) -> str:
    if n >= 1_000_000:
        return f"{n / 1e6:.2f} Mb"
    if n >= 1_000:
        return f"{n / 1e3:.1f} kb"
    return f"{n} bp"


def read_fasta_stats(path: str) -> Dict[str, Dict[str, Any]]:
    """Return length, GC%, N-count, start 18bp, and binned GC windows per replicon."""
    stats: Dict[str, Dict[str, Any]] = {}
    cur: Optional[str] = None
    buf: List[str] = []

    def flush(name: Optional[str], parts: List[str]) -> None:
        if not name:
            return
        seq = "".join(parts).upper()
        L = len(seq)
        gc = seq.count("G") + seq.count("C")
        nc = seq.count("N")
        win = max(1000, int(math.ceil(L / 400.0)))
        gc_bins = []
        for i in range(0, L, win):
            sub = seq[i : i + win]
            sl = len(sub)
            gc_bins.append((i, min(L, i + sl), 100.0 * (sub.count("G") + sub.count("C")) / max(1, sl)))
        stats[name] = {
            "length": L,
            "gc_pct": 100.0 * gc / max(1, L - nc),
            "n_bases": nc,
            "start_18bp": seq[:18],
            "gc_bins": gc_bins,
        }

    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                flush(cur, buf)
                cur = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        flush(cur, buf)
    return stats


def read_gfa_summary(path: str) -> Dict[str, Any]:
    """Summarize pre-closure GFA components, major contigs, dead ends, and high-depth hubs."""
    segs: Dict[str, Tuple[int, float]] = {}
    adj: Dict[Tuple[str, str], List[Tuple[str, str]]] = collections.defaultdict(list)
    undir: Dict[str, set] = collections.defaultdict(set)
    n_links = 0
    rc = {"+": "-", "-": "+"}
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if not p:
                continue
            if p[0] == "S" and len(p) >= 3:
                sid = p[1]
                slen = len(p[2]) if p[2] != "*" else 0
                dp = 1.0
                for tag in p[3:]:
                    if tag.startswith("dp:f:"):
                        try:
                            dp = float(tag[5:])
                        except ValueError:
                            pass
                    elif tag.startswith("LN:i:") and slen == 0:
                        slen = int(tag[5:])
                segs[sid] = (slen, dp)
                undir.setdefault(sid, set())
            elif p[0] == "L" and len(p) >= 5:
                u, ou, v, ov = p[1], p[2], p[3], p[4]
                n_links += 1
                adj[(u, ou)].append((v, ov))
                adj[(v, rc[ov])].append((u, rc[ou]))
                undir[u].add(v)
                undir[v].add(u)

    seen = set()
    comps = []
    for s in segs:
        if s in seen:
            continue
        q = [s]
        seen.add(s)
        comp = []
        while q:
            u = q.pop()
            comp.append(u)
            for v in undir.get(u, ()):
                if v not in seen:
                    seen.add(v)
                    q.append(v)
        comps.append(comp)
    comps.sort(key=lambda c: sum(segs[x][0] for x in c), reverse=True)

    major = [s for s, (L, _) in segs.items() if L >= 20000]
    dead_ends = []
    for s in major:
        if not adj.get((s, "-")):
            dead_ends.append(f"{s}L")
        if not adj.get((s, "+")):
            dead_ends.append(f"{s}R")
    high_dp = [s for s, (L, dp) in segs.items() if dp >= 1.5 and L >= 100]

    return {
        "n_segments": len(segs),
        "n_links": n_links,
        "total_bp": sum(L for L, _ in segs.values()),
        "n_components": len(comps),
        "n_major_ge20kb": len(major),
        "major_bp": sum(segs[s][0] for s in major),
        "dead_ends": sorted(dead_ends),
        "n_high_dp_hubs": len(high_dp),
        "top_components": [
            {"n_segs": len(c), "bp": sum(segs[x][0] for x in c)} for c in comps[:5]
        ],
    }


def read_tsv_dicts(path: Optional[str]) -> List[Dict[str, str]]:
    if not path or not os.path.exists(path):
        return []
    rows = []
    with open(path) as f:
        lines = [ln for ln in f if ln.strip() and not ln.startswith("#")]
    if not lines:
        return []
    reader = csv.DictReader(lines, delimiter="\t")
    for row in reader:
        rows.append({k.strip(): (v.strip() if v is not None else "") for k, v in row.items() if k})
    return rows


def read_depth_windows(
    path: Optional[str],
    replicon_lens: Dict[str, int],
) -> Tuple[Dict[str, List[Tuple[int, int, float, int, int]]], Dict[str, float]]:
    """Read windowed depth TSV (columns: [replicon|contig|seg,] start, end, mean_dp [, min_dp, max_dp])
    or per-base samtools depth TSV, strictly partitioned by replicon ID."""
    out_bins: Dict[str, List[Tuple[int, int, float, int, int]]] = {r: [] for r in replicon_lens}
    out_med: Dict[str, float] = {r: 0.0 for r in replicon_lens}
    if not path or not os.path.exists(path):
        return out_bins, out_med
    sole_rep = next(iter(replicon_lens.keys())) if len(replicon_lens) == 1 else None
    with open(path) as f:
        first = ""
        for ln in f:
            if ln.strip() and not ln.startswith("#"):
                first = ln.strip()
                break
        if not first:
            return out_bins, out_med
        parts = first.split("\t")
        has_hdr = any(h in first.lower() for h in ("start", "mean_dp", "depth"))
        f.seek(0)
        if has_hdr:
            rows = read_tsv_dicts(path)
            for r in rows:
                rep = (r.get("replicon") or r.get("contig") or r.get("seg") or r.get("chrom") or "").strip()
                if not rep:
                    if sole_rep is not None:
                        rep = sole_rep
                    else:
                        raise ValueError("Ambiguous depth TSV: missing replicon/contig column on multi-FASTA")
                elif rep not in replicon_lens:
                    raise ValueError(f"Unknown replicon {rep!r} in depth TSV (FASTA has {list(replicon_lens)})")
                s = int(float(r.get("start", r.get("pos", "0"))))
                e = int(float(r.get("end", str(s + 1000))))
                m = float(r.get("mean_dp", r.get("depth", "0")))
                mn = int(float(r.get("min_dp", str(m))))
                mx = int(float(r.get("max_dp", str(m))))
                out_bins[rep].append((s, e, m, mn, mx))
        elif len(parts) == 3 and parts[1].isdigit():
            cur_rep: Optional[str] = None
            cur_b = 0
            acc = 0
            cnt = 0
            mn = 10**9
            mx = 0
            win = 1000

            def flush_bin() -> None:
                if cur_rep is not None and cnt > 0:
                    rlen = replicon_lens[cur_rep]
                    out_bins[cur_rep].append((cur_b * win, min(rlen, (cur_b + 1) * win), acc / cnt, mn, mx))

            for ln in f:
                if not ln.strip() or ln.startswith("#"):
                    continue
                rep, p_s, d_s = ln.split("\t")[:3]
                if rep not in replicon_lens:
                    raise ValueError(f"Unknown replicon {rep!r} in samtools depth file")
                p = int(p_s) - 1
                d = int(d_s)
                rwin = max(1000, int(math.ceil(replicon_lens[rep] / 500.0)))
                b = p // rwin
                if rep != cur_rep or b != cur_b:
                    flush_bin()
                    cur_rep = rep
                    win = rwin
                    cur_b = b
                    acc = d
                    cnt = 1
                    mn = mx = d
                else:
                    acc += d
                    cnt += 1
                    if d < mn:
                        mn = d
                    if d > mx:
                        mx = d
            flush_bin()
    for rep, bins in out_bins.items():
        if bins:
            out_med[rep] = statistics.median(b[2] for b in bins)
    return out_bins, out_med


def read_paf_reads(path: Optional[str]) -> List[Dict[str, Any]]:
    if not path or not os.path.exists(path):
        return []
    alns = []
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            alns.append({
                "qname": p[0],
                "qlen": int(p[1]),
                "qstart": int(p[2]),
                "qend": int(p[3]),
                "strand": p[4],
                "tname": p[5],
                "tlen": int(p[6]),
                "tstart": int(p[7]),
                "tend": int(p[8]),
                "nmatch": int(p[9]),
                "blen": int(p[10]),
                "mapq": int(p[11]),
            })
    return alns


def wrap_text(text: str, max_chars: int) -> List[str]:
    """Greedy word-wrap helper so SVG text labels never overflow box boundaries."""
    words = text.split()
    if not words:
        return []
    lines: List[str] = []
    cur = words[0]
    for w in words[1:]:
        if len(cur) + 1 + len(w) <= max_chars:
            cur += " " + w
        else:
            lines.append(cur)
            cur = w
    lines.append(cur)
    return lines


def embed_graphic_html(
    path: Optional[str],
    title_text: str,
    caption: str = "",
    compact: bool = False,
    shared_paths=None,
) -> str:
    """Embed a local SVG (inline, with interactive vector pan/wheel-zoom) or PNG (base64 data URI)."""
    if not path or not os.path.exists(path):
        return ""
    ext = Path(path).suffix.lower()
    if ext == ".svg":
        raw = Path(path).read_text(encoding="utf-8", errors="replace").strip()
        if raw.startswith("<?xml"):
            raw = raw.split("?>", 1)[-1].strip()
        if raw.startswith("<!DOCTYPE"):
            raw = raw.split(">", 1)[-1].strip()
        has_full_vb = "data-full-viewbox=" in raw
        if has_full_vb and shared_paths is not None:
            def share_path(match):
                shape = match.group(0)
                key = shared_paths.setdefault(shape, f"bandage-path-{len(shared_paths)}")
                return f'<use href="#{key}"/>'
            raw = re.sub(r'<path vector-effect="none"[^>]+?/>', share_path, raw)
        full_btn = '<button type="button" data-bz="full">Full graph</button>' if has_full_vb else ""
        m_jump = re.search(r'data-jump-viewbox="([^"]+)"', raw)
        m_jlbl = re.search(r'data-jump-label="([^"]+)"', raw)
        jump_btn = (
            f'<button type="button" data-bz="jump">{html.escape(m_jlbl.group(1) if m_jlbl else "Other end")}</button>'
            if m_jump else ""
        )
        toolbar = (
            '<div class="bandage-bar">'
            '<button type="button" data-bz="out" aria-label="Zoom out">&minus;</button>'
            '<button type="button" data-bz="in" aria-label="Zoom in">+</button>'
            '<button type="button" data-bz="reset">Reset view</button>'
            f'{full_btn}{jump_btn}'
            + ('<button type="button" data-bz="both">Show both ends</button>' if m_jump else '') +
            '<span class="bandage-hint">Scroll wheel to zoom · Drag to pan · Double-click to zoom in</span>'
            '</div>'
        )
        wrap_cls = "bandage-svg-wrap bandage-svg-compact" if compact else "bandage-svg-wrap"
        legend = ""
        graph_key = re.search(r'data-graph-key="([^"]+)"', raw) if compact else None
        if graph_key:
            keys = [item.split(":", 2) for item in graph_key.group(1).split("|")]
            legend = '<div class="crop-key">' + "".join(
                f'<span><i class="key-{kind}" style="--swatch:{color}"></i>{html.escape(html.unescape(label))}</span>'
                for kind, color, label in keys
            ) + '</div>'
        media = f'{toolbar}{legend}<div class="graph-scroll"><div class="{wrap_cls}">{raw}</div></div>'
        attr = ' data-bandage-zoom="1"'
    elif ext in (".png", ".jpg", ".jpeg", ".webp"):
        mime = "image/png" if ext == ".png" else ("image/webp" if ext == ".webp" else "image/jpeg")
        b64 = base64.b64encode(Path(path).read_bytes()).decode("ascii")
        media = f'<img class="bandage-img" src="data:{mime};base64,{b64}" alt="{html.escape(title_text)}"/>'
        attr = ""
    else:
        return ""
    cap_html = f'<figcaption>{html.escape(caption)}</figcaption>' if caption else ""
    fig_cls = "bandage-fig bandage-fig-inline" if compact else "bandage-fig"
    head_tag = f'<h4>{html.escape(title_text)}</h4>' if compact else f'<h3>{html.escape(title_text)}</h3>'
    return f'<figure class="{fig_cls}"{attr}>{head_tag}{media}{cap_html}</figure>'


def load_reader_viewer_html(cfg: Dict[str, Any]) -> str:
    """Optionally embed reader.viewer.render_viewer(cfg) when configured and available."""
    if not cfg.get("reader_packet"):
        return ""
    here = str(Path(__file__).resolve().parent)
    if here not in sys.path:
        sys.path.insert(0, here)
    try:
        mod = importlib.import_module("reader.viewer")
        fn = getattr(mod, "render_viewer", None)
        if callable(fn):
            return fn(cfg) or ""
    except ImportError:
        return ""
    return ""


# ---------------------------------------------------------------------------
# Status / Color Palette (consistent across badges, overview ring, and legends)
# ---------------------------------------------------------------------------

ALLOWED_JUNCTION_STATUSES = {
    "verified",
    "supported",
    "candidate",
    "unverified",
    "graph_only",
    "open",
    "rejected",
}
ALLOWED_TOPOLOGIES = {"circular", "linear", "fragmented", "unassessed"}


def status_style(status: str) -> Tuple[str, str, str]:
    """Return (badge_css_class, human_label, hex_color)."""
    s = (status or "").strip().lower()
    if s == "verified":
        return "badge-green", "Verified", "#16a34a"
    if s == "supported":
        return "badge-blue", "Supported (tiled)", "#2563eb"
    if s in ("candidate", "open"):
        return "badge-amber", "Candidate (open caveat)", "#d97706"
    if s == "graph_only":
        return "badge-red", "Graph-only", "#dc2626"
    if s == "rejected":
        return "badge-gray", "Rejected alternative", "#64748b"
    return "badge-red", "Unverified", "#dc2626"


def short_join_label(j: Dict[str, Any]) -> str:
    """Short human-friendly label for plots (e.g., J1, origin, u3@177k)."""
    if j.get("short_label"):
        return str(j["short_label"])
    nm = j.get("name", "J?")
    if nm.startswith("WRAP_") or j.get("role") == "origin_wrap":
        return "Origin"
    if nm.startswith("u3_177k"):
        return "u3@177k"
    return nm.split("_")[0]


def load_join_confidence(path: Optional[str]) -> Dict[str, Tuple[float, float]]:
    """Read per-join log10 odds from a TSV with columns join, A_lower (order) and B_lower (sequence)."""
    out: Dict[str, Tuple[float, float]] = {}
    if not path or not os.path.exists(path):
        return out
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
            try:
                a, b = float(row["A_lower"]), float(row["B_lower"])
            except (KeyError, TypeError, ValueError):
                continue
            if math.isfinite(a) and math.isfinite(b):
                out[row["join"]] = (a, b)
    return out


def odds_percent(log10_odds: float) -> str:
    """Probability implied by log10 odds, as a percentage a reader can take in at a glance."""
    p = 100.0 / (1.0 + 10 ** (-log10_odds))
    if p > 99.95:
        return "&gt;99.9%"
    return f"{p:.1f}".rstrip("0").rstrip(".") + "%"


def odds_words(log10_odds: float) -> str:
    """Odds in words, rounded to one significant figure (e.g. '300 to 1', '30 million to 1')."""
    if log10_odds < 0:
        against = odds_words(-log10_odds)
        return against if against == "even odds" else "1 to " + against[: -len(" to 1")]
    o = 10 ** log10_odds
    if o < 1.5:
        return "even odds"
    mag = 10 ** math.floor(math.log10(o))
    o = round(o / mag) * mag
    if o >= 1e6:
        return f"{o / 1e6:g} million to 1"
    return f"{int(o):,} to 1"


def confidence_chip(j: Dict[str, Any]) -> str:
    """Neutral confidence label for a join that carries log10 odds; empty when it has none."""
    if j.get("conf_order") is None:
        return ""
    return (
        '<span class="conf-chip">order ' + odds_percent(j["conf_order"]) +
        ' &middot; sequence ' + odds_percent(j["conf_seq"]) + '</span>'
    )


def human_join_title(j: Dict[str, Any]) -> str:
    """Plain-language card heading leading with genomic position rather than raw graph IDs."""
    if j.get("display_title"):
        return str(j["display_title"])
    s = j.get("start", 0)
    e = j.get("end", 0)
    jlen = max(0, e - s)
    lbl = short_join_label(j)
    if j.get("role") == "origin_wrap":
        return f"Circular origin wrap-around ({fmt_bp(s)})"
    if j.get("role") == "internal_check":
        return f"Internal continuity check at {fmt_bp(s)} ({fmt_bp(jlen)} bridge)"
    return f"{lbl} — {fmt_bp(s)} ({fmt_bp(jlen)} join)"


# ---------------------------------------------------------------------------
# SVG Plot Builders (pure stdlib inline SVG, visually balanced & non-overlapping)
# ---------------------------------------------------------------------------

def svg_circular_overview(
    rep: Dict[str, Any],
    junctions: List[Dict[str, Any]],
    multi: bool,
) -> str:
    """Render a clickable overview diagram of one replicon (ring for circular, bar for linear/fragmented)
    with de-collided leader labels colored by evidence strength."""
    rlen = max(1, rep["length"])
    rname = rep["name"]
    topo = rep["topology"]

    W, H = 960, 410
    cx, cy, R = 330.0, 205.0, 140.0

    parts = [
        f'<svg viewBox="0 0 {W} {H}" class="chart-svg" role="img" aria-label="Overview map of {html.escape(rname)}">',
        '<rect x="0" y="0" width="100%" height="100%" fill="#ffffff" rx="8"/>',
    ]

    if topo == "circular":
        ring_col = "#15803d" if rep["is_fully_verified_circle"] else "#0f172a"
        ring_dash = "" if rep["is_fully_verified_circle"] else ""
        parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{R:.1f}" fill="none" stroke="#e2e8f0" stroke-width="14"/>')
        parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{R:.1f}" fill="none" stroke="{ring_col}" stroke-width="3.5"{ring_dash}/>')

        # Mb scale ticks inside ring
        step = 1_000_000 if rlen >= 3_000_000 else max(100_000, int(round(rlen / 6, -5)))
        pos = 0
        while pos < rlen:
            ang = -math.pi / 2.0 + 2.0 * math.pi * (pos / rlen)
            x1, y1 = cx + (R - 10) * math.cos(ang), cy + (R - 10) * math.sin(ang)
            x2, y2 = cx + (R - 2) * math.cos(ang), cy + (R - 2) * math.sin(ang)
            xt, yt = cx + (R - 26) * math.cos(ang), cy + (R - 26) * math.sin(ang)
            parts.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#64748b" stroke-width="1.2"/>')
            lbl = f"{pos/1e6:.0f} Mb" if rlen >= 1_000_000 else f"{pos/1e3:.0f} kb"
            parts.append(f'<text x="{xt:.1f}" y="{yt+3:.1f}" text-anchor="middle" font-size="10" fill="#64748b">{lbl}</text>')
            pos += step

        # Center summary inside ring
        parts.append(f'<text x="{cx:.1f}" y="{cy-14:.1f}" text-anchor="middle" font-size="15" font-weight="700" fill="#0f172a">{fmt_bp(rlen)}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{cy+5:.1f}" text-anchor="middle" font-size="11" fill="#475569">GC {rep["gc_pct"]:.1f}% · {rep["n_bases"]} Ns</text>')
        status_short = "Verified Closed" if rep["is_fully_verified_circle"] else "Candidate Circle"
        st_col = "#15803d" if rep["is_fully_verified_circle"] else "#b45309"
        parts.append(f'<text x="{cx:.1f}" y="{cy+24:.1f}" text-anchor="middle" font-size="11.5" font-weight="700" fill="{st_col}">{status_short}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{cy+41:.1f}" text-anchor="middle" font-size="9.5" fill="#64748b">Click any join to jump to evidence</text>')

        # Place clickable join markers + de-collided left/right callout labels
        left_items: List[Tuple[float, float, float, Dict[str, Any], str]] = []
        right_items: List[Tuple[float, float, float, Dict[str, Any], str]] = []
        for j in junctions:
            if j.get("start") is None or j.get("status") == "rejected":
                continue
            mid = (j["start"] + max(j["start"], j.get("end", j["start"]))) / 2.0
            ang = -math.pi / 2.0 + 2.0 * math.pi * ((mid % rlen) / rlen)
            px = cx + R * math.cos(ang)
            py = cy + R * math.sin(ang)
            _, _, col = status_style(j.get("status", "unverified"))
            if math.cos(ang) >= -0.02:
                right_items.append((py, px, ang, j, col))
            else:
                left_items.append((py, px, ang, j, col))

        def place_side(items: List[Tuple[float, float, float, Dict[str, Any], str]], is_right: bool) -> None:
            items.sort(key=lambda t: t[0])
            min_gap = 21.0
            ys = [max(24.0, min(H - 20.0, t[0])) for t in items]
            # Push downward to remove overlaps
            for i in range(1, len(ys)):
                if ys[i] < ys[i - 1] + min_gap:
                    ys[i] = ys[i - 1] + min_gap
            # Push upward if bottom overflowed
            if ys and ys[-1] > H - 16.0:
                ys[-1] = H - 16.0
                for i in range(len(ys) - 2, -1, -1):
                    if ys[i] > ys[i + 1] - min_gap:
                        ys[i] = ys[i + 1] - min_gap
            for (py, px, ang, j, col), ly in zip(items, ys):
                jid = f"j-{rname}-{j['name']}" if multi else f"j-{j['name']}"
                ox = cx + (R + 12) * math.cos(ang)
                oy = cy + (R + 12) * math.sin(ang)
                tx = (cx + R + 34) if is_right else (cx - R - 34)
                anchor = "start" if is_right else "end"
                lbl = f'{short_join_label(j)} ({fmt_bp(j["start"])})'
                is_aux = j.get("role") != "cycle_join"
                r_dot = 4.5 if is_aux else 6.0
                parts.append(f'<a href="#{html.escape(jid)}">')
                parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.2" opacity="0.75" points="{px:.1f},{py:.1f} {ox:.1f},{oy:.1f} {tx + (-4 if is_right else 4):.1f},{ly:.1f}"/>')
                if is_aux:
                    parts.append(f'<rect x="{px-r_dot:.1f}" y="{py-r_dot:.1f}" width="{r_dot*2:.1f}" height="{r_dot*2:.1f}" fill="{col}" stroke="#ffffff" stroke-width="1.5"/>')
                else:
                    parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="{r_dot:.1f}" fill="{col}" stroke="#ffffff" stroke-width="1.5"/>')
                parts.append(f'<text x="{tx:.1f}" y="{ly+4:.1f}" text-anchor="{anchor}" font-size="11" font-weight="600" fill="#0f172a">{html.escape(lbl)}</text>')
                parts.append("</a>")

        place_side(left_items, False)
        place_side(right_items, True)
    else:
        # Clean horizontal overview bar for linear / fragmented / unassessed replicons
        bx, by, bw = 40.0, 185.0, 560.0
        parts.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="16" rx="4" fill="#e2e8f0" stroke="#64748b"/>')
        parts.append(f'<text x="{bx}" y="{by-12}" font-size="12" font-weight="700" fill="#0f172a">{html.escape(rname)} ({fmt_bp(rlen)}, {topo})</text>')
        for j in junctions:
            if j.get("start") is None or j.get("status") == "rejected":
                continue
            jx = bx + (max(0, min(rlen, j["start"])) / rlen) * bw
            _, _, col = status_style(j.get("status", "unverified"))
            parts.append(f'<circle cx="{jx:.1f}" cy="{by+8:.1f}" r="5.5" fill="{col}" stroke="#ffffff" stroke-width="1.5"/>')

    # Right-hand Legend & Exact Counts Panel (never overlaps the ring)
    lx, ly = 655, 36
    parts.append(f'<rect x="{lx}" y="{ly}" width="288" height="338" rx="10" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{lx+16}" y="{ly+26}" font-size="13" font-weight="700" fill="#0f172a">Join Evidence Key</text>')

    c_joins = [j for j in junctions if j.get("role") == "cycle_join" and j.get("status") != "rejected"]
    aux_joins = [j for j in junctions if j.get("role") != "cycle_join" and j.get("status") != "rejected"]
    n_ver = sum(1 for j in c_joins if j["status"] == "verified")
    n_sup = sum(1 for j in c_joins if j["status"] == "supported")
    n_can = sum(1 for j in c_joins if j["status"] in ("candidate", "open"))
    n_gra = sum(1 for j in c_joins if j["status"] in ("graph_only", "unverified"))

    legend_rows = [
        ("#16a34a", "Verified", f"{n_ver} structural join(s)", "Long molecule(s) across both unique flanks, no open caveat."),
        ("#2563eb", "Supported (tiled)", f"{n_sup} structural join(s)", "Overlapping reads across unique switches; no single full read."),
        ("#d97706", "Candidate (open)", f"{n_can} structural join(s)", "Working path supported, but a specific caveat stays open."),
        ("#dc2626", "Graph-only / unverified", f"{n_gra} structural join(s)", "Inferred from graph parity or lacks spanning molecules."),
    ]
    cy_row = ly + 52
    for col, title_t, cnt_t, desc_t in legend_rows:
        parts.append(f'<circle cx="{lx+22}" cy="{cy_row-4}" r="6" fill="{col}"/>')
        parts.append(f'<text x="{lx+36}" y="{cy_row}" font-size="11.5" font-weight="700" fill="#0f172a">{html.escape(title_t)} — {html.escape(cnt_t)}</text>')
        for k, dl in enumerate(wrap_text(desc_t, 40)):
            parts.append(f'<text x="{lx+36}" y="{cy_row + 15 + k*13}" font-size="10" fill="#475569">{html.escape(dl)}</text>')
        cy_row += 54

    # Auxiliary checks row
    n_aux_v = sum(1 for j in aux_joins if j["status"] == "verified")
    parts.append(f'<rect x="{lx+16}" y="{cy_row-10}" width="11" height="11" fill="#16a34a" stroke="#ffffff" stroke-width="1"/>')
    parts.append(f'<text x="{lx+36}" y="{cy_row}" font-size="11" font-weight="700" fill="#0f172a">Auxiliary checks: {n_aux_v}/{len(aux_joins)} verified</text>')
    parts.append(f'<text x="{lx+36}" y="{cy_row+15}" font-size="10" fill="#475569">Square markers: origin wrap &amp; internal checks</text>')
    parts.append(f'<text x="{lx+36}" y="{cy_row+29}" font-size="10" fill="#475569">(counted separately from structural circle joins).</text>')

    parts.append("</svg>")
    return "\n".join(parts)


def svg_whole_circle_depth(
    rep_len: int,
    gc_bins: List[Tuple[int, int, float]],
    depth_bins: List[Tuple[int, int, float, int, int]],
    median_dp: float,
    anomalies: List[Dict[str, str]],
    junctions: List[Dict[str, Any]],
    depth_label: str = "",
    unique_bins: Optional[List[Tuple[int, int, float, int, int]]] = None,
    unique_med: float = 0.0,
    median_available: bool = True,
) -> str:
    """Render whole-replicon relative short-read depth + GC% track with explicit legend,
    optional uniquely mapped (MAPQ>=20) overlay, automatic out-of-band flagging, and
    de-collided multi-tier junction labels."""
    W, H = 960, 355
    padL, padR, padT = 64, 24, 52
    plotW = W - padL - padR
    dp_top, dp_h = padT, 134
    label_band = 52
    gc_top, gc_h = dp_top + dp_h + label_band + 16, 68

    def x_of(pos: float) -> float:
        return padL + (max(0.0, min(float(rep_len), pos)) / max(1.0, float(rep_len))) * plotW

    parts = [
        f'<svg viewBox="0 0 {W} {H}" class="chart-svg" role="img" aria-label="Whole-replicon depth and GC profile">',
        '<rect x="0" y="0" width="100%" height="100%" fill="#ffffff" rx="8"/>',
        f'<rect x="{padL}" y="{dp_top}" width="{plotW}" height="{dp_h}" fill="#f8fafc" stroke="#cbd5e1"/>',
    ]

    max_rel = 2.5

    def y_dp(rel: float) -> float:
        r = max(0.0, min(max_rel, rel))
        return dp_top + dp_h - (r / max_rel) * dp_h

    # Shaded normal band [0.45x, 1.55x]
    y_hi = y_dp(1.55)
    y_lo = y_dp(0.45)
    parts.append(f'<rect x="{padL}" y="{y_hi:.1f}" width="{plotW}" height="{y_lo - y_hi:.1f}" fill="#ecfdf5" opacity="0.8"/>')

    # Shade repeat-induced MAPQ dips when both all-MAPQ and unique-MAPQ tracks are present
    has_dual = bool(depth_bins and median_dp > 0 and unique_bins and unique_med > 0)
    if has_dual and unique_bins:
        all_by_s = {b[0]: b[2] / median_dp for b in depth_bins}
        for s, e, m, mn, mx in unique_bins:
            urel = m / unique_med
            arel = all_by_s.get(s, float("nan"))
            if urel <= 0.45 and 0.45 <= arel <= 1.55:
                x1, x2 = x_of(s), x_of(e)
                parts.append(
                    f'<rect x="{x1:.1f}" y="{dp_top}" width="{max(1.5, x2-x1):.1f}" height="{dp_h}" '
                    'fill="#cbd5e1" opacity="0.45"><title>MAPQ-dependent dip: all-reads normal, unique-MAPQ &le;0.45x</title></rect>'
                )

    # Reference grid lines
    for rel, col, dash in [(2.0, "#ef4444", "4,4"), (1.55, "#f59e0b", "3,3"), (1.0, "#10b981", ""), (0.45, "#f59e0b", "3,3"), (0.0, "#94a3b8", "")]:
        yy = y_dp(rel)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        parts.append(f'<line x1="{padL}" y1="{yy:.1f}" x2="{padL+plotW}" y2="{yy:.1f}" stroke="{col}" stroke-width="1"{da}/>')
        parts.append(f'<text x="{padL-6}" y="{yy+3.5:.1f}" text-anchor="end" font-size="10" fill="#475569">{rel:.2f}x</text>')

    # Title + clear inline legend
    if has_dual:
        title_str = f'Short-Read Depth Across Replicon — All mapped (median {median_dp:.1f}x) vs Uniquely mapped MAPQ>=20 (median {unique_med:.1f}x)'
    elif median_available:
        title_str = f'Short-Read Depth Across Replicon (median = {median_dp:.1f}x)'
    else:
        title_str = 'Short-Read Depth Across Replicon (median unavailable)'
    parts.append(f'<text x="{padL}" y="17" font-size="11.5" font-weight="700" fill="#0f172a">{html.escape(title_str)}</text>')

    # Legend row at y=35
    parts.append(f'<rect x="{padL}" y="27" width="11" height="8" fill="#dcfce7" stroke="#10b981"/>')
    parts.append(f'<text x="{padL+15}" y="35" font-size="9.5" fill="#334155">0.45x–1.55x normal</text>')
    parts.append(f'<line x1="{padL+118}" y1="31" x2="{padL+133}" y2="31" stroke="#ef4444" stroke-width="1.5" stroke-dasharray="3,2"/>')
    parts.append(f'<text x="{padL+137}" y="35" font-size="9.5" fill="#334155">2.0x repeat flag</text>')
    if has_dual:
        parts.append(f'<line x1="{padL+222}" y1="31" x2="{padL+238}" y2="31" stroke="#1d4ed8" stroke-width="2"/>')
        parts.append(f'<text x="{padL+242}" y="35" font-size="9.5" fill="#334155">All mapped reads</text>')
        parts.append(f'<line x1="{padL+334}" y1="31" x2="{padL+350}" y2="31" stroke="#64748b" stroke-width="1.5"/>')
        parts.append(f'<text x="{padL+354}" y="35" font-size="9.5" fill="#334155">Uniquely mapped (MAPQ≥20)</text>')
        parts.append(f'<rect x="{padL+495}" y="27" width="11" height="8" fill="#cbd5e1" stroke="#94a3b8"/>')
        parts.append(f'<text x="{padL+510}" y="35" font-size="9.5" fill="#334155">MAPQ-dependent dip</text>')
        parts.append(f'<circle cx="{padL+608}" cy="31" r="3.8" fill="#dc2626"/>')
        parts.append(f'<text x="{padL+616}" y="35" font-size="9.5" fill="#334155">All-read anomaly / 0x dip</text>')
    elif depth_bins and median_dp > 0:
        parts.append(f'<line x1="{padL+226}" y1="31" x2="{padL+244}" y2="31" stroke="#2563eb" stroke-width="2"/>')
        parts.append(f'<text x="{padL+248}" y="35" font-size="9.5" fill="#334155">Measured 1-kb depth</text>')
        parts.append(f'<circle cx="{padL+365}" cy="31" r="3.8" fill="#dc2626"/>')
        parts.append(f'<text x="{padL+373}" y="35" font-size="9.5" fill="#334155">Out-of-band (&le;0.45x / &ge;1.55x) or 0x dip</text>')
    else:
        parts.append(f'<circle cx="{padL+235}" cy="31" r="3.8" fill="#2563eb"/>')
        parts.append(f'<text x="{padL+243}" y="35" font-size="9.5" fill="#334155">Per-join depth (normal)</text>')
        parts.append(f'<circle cx="{padL+368}" cy="31" r="3.8" fill="#dc2626"/>')
        parts.append(f'<text x="{padL+376}" y="35" font-size="9.5" fill="#334155">Out-of-band (&le;0.45x / &ge;1.55x) or 0x dip</text>')

    # Plot unique-MAPQ track behind all-MAPQ when dual mode is active
    if has_dual and unique_bins:
        upts = [f"{x_of((s + e) / 2.0):.1f},{y_dp(m / unique_med):.1f}" for s, e, m, mn, mx in unique_bins]
        parts.append(f'<polyline fill="none" stroke="#64748b" stroke-width="1.25" opacity="0.85" points="{" ".join(upts)}"/>')

    # Plot primary measured depth polyline ONLY when windowed depth bins exist; never fabricate a flat measured trace
    flagged_coords = set()
    if depth_bins and median_dp > 0:
        pts = []
        for s, e, m, mn, mx in depth_bins:
            xm = x_of((s + e) / 2.0)
            ym = y_dp(m / median_dp)
            pts.append(f"{xm:.1f},{ym:.1f}")
        pcol = "#1d4ed8" if has_dual else "#2563eb"
        parts.append(f'<polyline fill="none" stroke="{pcol}" stroke-width="1.6" points="{" ".join(pts)}"/>')
        # Automatically flag EVERY out-of-band window on the primary plotted track
        for s, e, m, mn, mx in depth_bins:
            rel = m / median_dp
            if rel <= 0.45 or rel >= 1.55:
                xa = x_of((s + e) / 2.0)
                ya = y_dp(rel)
                flagged_coords.add((int(s), int(e)))
                parts.append(
                    f'<circle cx="{xa:.1f}" cy="{ya:.1f}" r="3.2" fill="#dc2626" opacity="0.85">'
                    f'<title>Out-of-band window {int(s):,}–{int(e):,}: rel={rel:.2f}x, min_dp={mn}</title></circle>'
                )
    else:
        parts.append(
            f'<rect x="{padL+10}" y="{dp_top+6}" width="535" height="19" rx="4" fill="#fffbeb" stroke="#fcd34d"/>'
            f'<text x="{padL+18}" y="{dp_top+19}" font-size="10" fill="#92400e">'
            'No windowed depth trace provided — showing per-join depth measurements &amp; anomaly pins only</text>'
        )
        for j in junctions:
            if j.get("av_rel_dp") is not None and j.get("start") is not None:
                xj = x_of(j["start"])
                yj = y_dp(j["av_rel_dp"])
                col = "#dc2626" if (j["av_rel_dp"] < 0.45 or j["av_rel_dp"] > 1.55) else "#2563eb"
                parts.append(
                    f'<circle cx="{xj:.1f}" cy="{yj:.1f}" r="4.2" fill="{col}" stroke="#fff" stroke-width="1.2">'
                    f'<title>{html.escape(j["name"])}: {j["av_rel_dp"]:.2f}x (min {j.get("av_min_dp","?")}x)</title></circle>'
                )

    # Anomaly pins from depth_anomalies_tsv (e.g. min_dp == 0 dips even when 1-kb mean is in-band)
    for an in anomalies:
        try:
            s = float(an["start"])
            e = float(an["end"])
            rel = float(an.get("rel_dp", 1.0))
            mn = an.get("min_dp", "?")
        except (KeyError, ValueError):
            continue
        if (int(s), int(e)) in flagged_coords:
            continue
        xa = x_of((s + e) / 2.0)
        ya = y_dp(rel)
        parts.append(
            f'<circle cx="{xa:.1f}" cy="{ya:.1f}" r="4.6" fill="#dc2626" stroke="#ffffff" stroke-width="1.2">'
            f'<title>Flagged window {int(s):,}–{int(e):,}: rel={rel:.2f}x, min_dp={mn}</title></circle>'
        )

    # Junction vertical ticks + 3-tier de-collided x-axis labels
    sorted_j = sorted([j for j in junctions if j.get("start") is not None and j.get("status") != "rejected"], key=lambda x: x["start"])
    tier_last_x = [-1e9, -1e9, -1e9]
    for j in sorted_j:
        xj = x_of(j["start"])
        _, _, col = status_style(j.get("status", "unverified"))
        parts.append(f'<line x1="{xj:.1f}" y1="{dp_top}" x2="{xj:.1f}" y2="{dp_top+dp_h}" stroke="{col}" stroke-width="1.0" stroke-dasharray="2,2" opacity="0.65"/>')
        lbl = short_join_label(j)
        # Pick the first tier with >=42 px spacing
        chosen_t = 0
        for t in range(3):
            if xj - tier_last_x[t] >= 44.0:
                chosen_t = t
                break
        else:
            chosen_t = min(range(3), key=lambda t: tier_last_x[t])
        tier_last_x[chosen_t] = xj
        ly = dp_top + dp_h + 13 + chosen_t * 14
        # Short leader stem down to staggered label
        parts.append(f'<line x1="{xj:.1f}" y1="{dp_top+dp_h}" x2="{xj:.1f}" y2="{ly-9}" stroke="{col}" stroke-width="0.8" opacity="0.7"/>')
        # Keep label inside horizontal bounds
        tx = max(padL + 16, min(W - padR - 16, xj))
        parts.append(
            f'<text x="{tx:.1f}" y="{ly}" text-anchor="middle" font-size="9.5" font-weight="600" fill="{col}">'
            f'<title>{html.escape(j["name"])} @ {j["start"]:,}</title>{html.escape(lbl)}</text>'
        )

    # GC% track
    parts.append(f'<rect x="{padL}" y="{gc_top}" width="{plotW}" height="{gc_h}" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{padL}" y="{gc_top-6}" font-size="11.5" font-weight="700" fill="#0f172a">GC% Profile (windowed along replicon)</text>')
    if gc_bins:
        vals = [g[2] for g in gc_bins]
        gmin = max(0.0, math.floor((min(vals) - 5) / 5.0) * 5.0)
        gmax = min(100.0, math.ceil((max(vals) + 5) / 5.0) * 5.0)
        if gmax <= gmin:
            gmax = gmin + 10.0

        def y_gc(v: float) -> float:
            return gc_top + gc_h - ((v - gmin) / (gmax - gmin)) * gc_h

        for v in (gmin, (gmin + gmax) / 2.0, gmax):
            yy = y_gc(v)
            parts.append(f'<line x1="{padL}" y1="{yy:.1f}" x2="{padL+plotW}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
            parts.append(f'<text x="{padL-6}" y="{yy+3:.1f}" text-anchor="end" font-size="9.5" fill="#475569">{v:.0f}%</text>')

        gpts = [f"{x_of((s+e)/2.0):.1f},{y_gc(v):.1f}" for s, e, v in gc_bins]
        parts.append(f'<polyline fill="none" stroke="#7c3aed" stroke-width="1.4" points="{" ".join(gpts)}"/>')

    # X-axis Mb ticks
    step_mb = 1_000_000 if rep_len >= 3_000_000 else max(100_000, int(round(rep_len / 6, -5)))
    p = 0
    while p <= rep_len:
        xx = x_of(p)
        parts.append(f'<line x1="{xx:.1f}" y1="{gc_top+gc_h}" x2="{xx:.1f}" y2="{gc_top+gc_h+5}" stroke="#64748b"/>')
        lbl = f"{p/1e6:.1f} Mb" if rep_len >= 1_000_000 else f"{p/1e3:.0f} kb"
        parts.append(f'<text x="{xx:.1f}" y="{gc_top+gc_h+17}" text-anchor="middle" font-size="10" fill="#475569">{lbl}</text>')
        p += step_mb

    parts.append("</svg>")
    return "\n".join(parts)


def svg_junction_pileup(
    j: Dict[str, Any],
    paf_reads: List[Dict[str, Any]],
    rep_len: int,
    flank_bp: int = 2500,
) -> str:
    """Render an annotated long-read pileup SVG with labeled read names, coordinate axis,
    explicit legend, and clear drop count."""
    s = j["start"]
    e = j["end"]
    jlen = max(1, e - s)
    win_s = max(0, s - flank_bp)
    win_e = min(rep_len, e + flank_bp)
    span = max(1, win_e - win_s)

    ov = [a for a in paf_reads if a["tend"] > win_s and a["tstart"] < win_e]
    ov.sort(key=lambda a: (
        -(1 if (a["tstart"] <= s - 100 and a["tend"] >= e + 100) else 0),
        -(1 if ((a["tstart"] <= s - 100 and a["tend"] >= s + 100) or (a["tstart"] <= e - 100 and a["tend"] >= e + 100)) else 0),
        -a["mapq"],
        -(a["tend"] - a["tstart"]),
    ))
    max_tracks = 12
    shown = ov[:max_tracks]
    dropped = max(0, len(ov) - len(shown))

    W = 920
    padL, padR = 148, 22
    plotW = W - padL - padR
    track_y0 = 66
    row_h = 16
    axis_y = track_y0 + max(2, len(shown)) * row_h + 10
    H = axis_y + 28

    def x_of(pos: float) -> float:
        return padL + ((max(win_s, min(win_e, pos)) - win_s) / span) * plotW

    xs = x_of(s)
    xe = x_of(e)

    parts = [
        f'<svg viewBox="0 0 {W} {H}" class="junc-svg" role="img" aria-label="Long-read alignments at {html.escape(j["name"])}">',
        '<rect x="0" y="0" width="100%" height="100%" fill="#ffffff" rx="6" stroke="#e2e8f0"/>',
        # Header & Legend
        f'<text x="14" y="18" font-size="11" font-weight="700" fill="#0f172a">Long-read overview (±{flank_bp/1000:.1f} kb around join; {jlen:,} bp span)</text>',
        f'<text x="{W-padR}" y="18" text-anchor="end" font-size="10" fill="#475569">Showing top {len(shown)} of {len(ov)} overlapping long reads'
        + (f' ({dropped} shorter/lower-MAPQ omitted)' if dropped else '')
        + '</text>',
        # Legend swatches at y=33
        '<rect x="14" y="25" width="11" height="8" fill="#fef3c7" stroke="#f59e0b"/>',
        '<text x="29" y="33" font-size="9.5" fill="#475569">Join interval</text>',
        '<rect x="102" y="25" width="12" height="8" rx="1.5" fill="#1d4ed8"/>',
        '<text x="118" y="33" font-size="9.5" fill="#475569">Full span (MQ≥20)</text>',
        '<rect x="220" y="25" width="12" height="8" rx="1.5" fill="#38bdf8"/>',
        '<text x="236" y="33" font-size="9.5" fill="#475569">Flanking read (MQ≥20)</text>',
        '<rect x="358" y="25" width="12" height="8" rx="1.5" fill="#94a3b8"/>',
        '<text x="374" y="33" font-size="9.5" fill="#475569">Ambiguous (MQ&lt;20)</text>',
        '<rect x="480" y="25" width="6" height="8" fill="#dc2626"/>',
        '<text x="490" y="33" font-size="9.5" fill="#475569">Soft clip ≥200 bp</text>',
        # Shaded join column
        f'<rect x="{xs:.1f}" y="42" width="{max(3.0, xe-xs):.1f}" height="{axis_y - 42}" fill="#fef3c7" opacity="0.8"/>',
        # Reference backbone bar
        f'<text x="{padL-8}" y="54" text-anchor="end" font-size="9.5" font-weight="700" fill="#334155">Reference</text>',
        f'<rect x="{padL}" y="46" width="{plotW}" height="10" fill="#e2e8f0" rx="2"/>',
        f'<rect x="{xs:.1f}" y="46" width="{max(3.0, xe-xs):.1f}" height="10" fill="#f59e0b" rx="2"/>',
        f'<line x1="{xs:.1f}" y1="42" x2="{xs:.1f}" y2="{axis_y}" stroke="#d97706" stroke-width="1" stroke-dasharray="3,2"/>',
        f'<line x1="{xe:.1f}" y1="42" x2="{xe:.1f}" y2="{axis_y}" stroke="#d97706" stroke-width="1" stroke-dasharray="3,2"/>',
    ]

    if not shown:
        parts.append(
            f'<text x="{padL + plotW/2:.1f}" y="{track_y0 + 18}" text-anchor="middle" font-size="11" fill="#64748b">'
            'No long reads cross this interval.</text>'
        )
    else:
        for idx, a in enumerate(shown):
            y = track_y0 + idx * row_h
            x1 = x_of(a["tstart"])
            x2 = x_of(a["tend"])
            is_full = a["tstart"] <= s - 100 and a["tend"] >= e + 100
            if is_full and a["mapq"] >= 20:
                col = "#1d4ed8"
            elif a["mapq"] >= 20:
                col = "#38bdf8"
            else:
                col = "#94a3b8"
            lclip = a["qstart"] if a["strand"] == "+" else (a["qlen"] - a["qend"])
            rclip = (a["qlen"] - a["qend"]) if a["strand"] == "+" else a["qstart"]
            short_id = a["qname"].split(".")[-1] if "." in a["qname"] else a["qname"]
            if len(short_id) > 12:
                short_id = short_id[-12:]
            lbl = f'{short_id} ({a["qlen"]/1000:.1f}k, Q{a["mapq"]})'
            parts.append(f'<text x="{padL-8}" y="{y+8}" text-anchor="end" font-size="9" fill="#475569">{html.escape(lbl)}</text>')
            tip = f'{a["qname"]} ({a["strand"]}, MQ={a["mapq"]}, {a["tstart"]:,}..{a["tend"]:,}, len={a["qlen"]:,}, clipL={lclip}, clipR={rclip})'
            parts.append(
                f'<rect x="{x1:.1f}" y="{y}" width="{max(2.5, x2-x1):.1f}" height="10" rx="2" fill="{col}">'
                f'<title>{html.escape(tip)}</title></rect>'
            )
            if lclip >= 200 and a["tstart"] > win_s:
                parts.append(f'<rect x="{max(padL, x1-6):.1f}" y="{y}" width="5" height="10" fill="#dc2626"><title>Left clip {lclip} bp</title></rect>')
            if rclip >= 200 and a["tend"] < win_e:
                parts.append(f'<rect x="{min(W-padR-5, x2+1):.1f}" y="{y}" width="5" height="10" fill="#dc2626"><title>Right clip {rclip} bp</title></rect>')

    # Coordinate x-axis at bottom
    parts.append(f'<line x1="{padL}" y1="{axis_y}" x2="{padL+plotW}" y2="{axis_y}" stroke="#94a3b8" stroke-width="1"/>')
    for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
        pos = int(round(win_s + frac * span))
        xx = padL + frac * plotW
        parts.append(f'<line x1="{xx:.1f}" y1="{axis_y}" x2="{xx:.1f}" y2="{axis_y+5}" stroke="#64748b"/>')
        parts.append(f'<text x="{xx:.1f}" y="{axis_y+17}" text-anchor="middle" font-size="9.5" fill="#475569">{pos:,} bp</text>')

    parts.append("</svg>")
    return "\n".join(parts)


def svg_before_after_graph(gfa_sum: Optional[Dict[str, Any]], replicons: List[Dict[str, Any]]) -> str:
    """Render a side-by-side summary comparing pre-closure graph vs post-closure replicons
    with word-wrapped labels that never clip at the right box boundary."""
    W = 960
    left_lines: List[str] = []
    if gfa_sum:
        de_str = ", ".join(gfa_sum["dead_ends"][:6]) + ("..." if len(gfa_sum["dead_ends"]) > 6 else "")
        left_lines = [
            f'Total graph pieces: {gfa_sum["n_segments"]} ({gfa_sum["n_major_ge20kb"]} major ≥20 kb)',
            f'Total assembled sequence: {fmt_bp(gfa_sum["total_bp"])} ({gfa_sum["total_bp"]:,} bp)',
            f'Graph links: {gfa_sum["n_links"]} · Connected components: {gfa_sum["n_components"]}',
            f'Unconnected major ends (dead ends): {len(gfa_sum["dead_ends"])} ({de_str or "none"})',
            f'High-depth repeat hubs (≥1.5x): {gfa_sum["n_high_dp_hubs"]} pieces',
        ]
    else:
        left_lines = ["No pre-closure assembly graph file provided."]

    right_entries: List[Tuple[Dict[str, Any], List[str]]] = []
    for rep in replicons[:5]:
        head = f'{rep["name"]}'
        meta_line = f'Length: {fmt_bp(rep["length"])} ({rep["length"]:,} bp) · GC {rep["gc_pct"]:.2f}% · {rep["n_bases"]} Ns'
        join_line = f'Structural joins: {rep["n_joins"]} ({rep["n_verified"]} verified, {rep["n_unverified"]} non-verified) · Aux checks: {rep["n_aux"]}'
        status_wrapped = wrap_text(f'Status: {rep["honest_status"]}', 48)
        right_entries.append((rep, [head, meta_line, join_line] + status_wrapped))

    right_h = 54 + sum(len(lines) * 18 + 8 for _, lines in right_entries)
    left_h = 54 + len(left_lines) * 20 + 8
    box_h = max(144, left_h, right_h)
    H = box_h + 28

    parts = [
        f'<svg viewBox="0 0 {W} {H}" class="chart-svg" role="img" aria-label="Assembly graph before and after closure">',
        '<rect x="0" y="0" width="100%" height="100%" fill="#ffffff" rx="8"/>',
        f'<rect x="16" y="16" width="424" height="{box_h}" rx="8" fill="#f8fafc" stroke="#cbd5e1"/>',
        '<text x="32" y="39" font-size="13" font-weight="700" fill="#0f172a">Before Closure (Raw Assembly Graph)</text>',
    ]
    for i, ln in enumerate(left_lines):
        parts.append(f'<text x="32" y="{63 + i*20}" font-size="11.5" fill="#334155">{html.escape(ln)}</text>')

    mid_y = 16 + box_h / 2.0
    parts.append(f'<line x1="452" y1="{mid_y:.1f}" x2="504" y2="{mid_y:.1f}" stroke="#0284c7" stroke-width="3"/>')
    parts.append(f'<polygon points="502,{mid_y-7:.1f} 516,{mid_y:.1f} 502,{mid_y+7:.1f}" fill="#0284c7"/>')

    parts.append(f'<rect x="520" y="16" width="424" height="{box_h}" rx="8" fill="#f0fdf4" stroke="#86efac"/>')
    parts.append('<text x="536" y="39" font-size="13" font-weight="700" fill="#14532d">After Closure (Replicon Status)</text>')
    ry = 63
    for rep, lines in right_entries:
        topo = rep["topology"]
        if rep["is_fully_verified_circle"]:
            parts.append(f'<circle cx="546" cy="{ry-4}" r="7" fill="none" stroke="#15803d" stroke-width="2.5"/>')
        elif topo == "circular":
            parts.append(f'<circle cx="546" cy="{ry-4}" r="7" fill="none" stroke="#b45309" stroke-width="2.2" stroke-dasharray="3,2"/>')
        elif topo == "linear":
            parts.append(f'<line x1="538" y1="{ry-4}" x2="554" y2="{ry-4}" stroke="#0284c7" stroke-width="3"/>')
        elif topo == "fragmented":
            parts.append(f'<line x1="538" y1="{ry-4}" x2="554" y2="{ry-4}" stroke="#dc2626" stroke-width="2.5" stroke-dasharray="3,2"/>')
        else:
            parts.append(f'<text x="546" y="{ry}" text-anchor="middle" font-size="11" font-weight="700" fill="#64748b">?</text>')
        for idx, ln in enumerate(lines):
            fw = "700" if idx == 0 else "400"
            col = "#0f172a" if idx == 0 else "#334155"
            parts.append(f'<text x="562" y="{ry + idx*16}" font-size="11" font-weight="{fw}" fill="{col}">{html.escape(ln)}</text>')
        ry += len(lines) * 16 + 10

    parts.append("</svg>")
    return "\n".join(parts)


def svg_checkm2_bars(rows: List[Dict[str, str]]) -> str:
    """Grouped bar chart comparing completeness & contamination across translation tables / controls
    with ample right-margin padding and an actually plotted contamination marker."""
    if not rows:
        return ""
    W = 960
    bar_h = 26
    padL, padR, padT = 235, 195, 52
    plotW = W - padL - padR
    H = padT + len(rows) * (bar_h + 16) + 28
    parts = [
        f'<svg viewBox="0 0 {W} {H}" class="chart-svg" role="img" aria-label="Completeness across translation tables">',
        '<rect x="0" y="0" width="100%" height="100%" fill="#ffffff" rx="8"/>',
        f'<text x="{padL}" y="19" font-size="12.5" font-weight="700" fill="#0f172a">CheckM2 Completeness &amp; Contamination by Genetic Code / Control</text>',
        # Explicit legend matching every drawn element
        f'<rect x="{padL}" y="28" width="12" height="8" rx="1.5" fill="#2563eb"/>',
        f'<text x="{padL+16}" y="36" font-size="10" fill="#334155">General model (%)</text>',
        f'<rect x="{padL+128}" y="28" width="12" height="8" rx="1.5" fill="#0d9488"/>',
        f'<text x="{padL+144}" y="36" font-size="10" fill="#334155">Specific model (%)</text>',
        f'<circle cx="{padL+266}" cy="32" r="4" fill="#dc2626" stroke="#ffffff" stroke-width="1"/>',
        f'<text x="{padL+275}" y="36" font-size="10" fill="#334155">Contamination (%)</text>',
    ]
    for pct in (0, 25, 50, 75, 100):
        x = padL + (pct / 100.0) * plotW
        parts.append(f'<line x1="{x:.1f}" y1="{padT}" x2="{x:.1f}" y2="{H-22}" stroke="#e2e8f0"/>')
        parts.append(f'<text x="{x:.1f}" y="{H-7}" text-anchor="middle" font-size="10" fill="#64748b">{pct}%</text>')

    for idx, r in enumerate(rows):
        y = padT + idx * (bar_h + 16) + 4
        nm = r.get("label") or r.get("Name") or f"Row {idx+1}"
        gen = float(r.get("Completeness_General", r.get("completeness", "0")) or 0)
        spec = float(r.get("Completeness_Specific", r.get("completeness_specific", str(gen))) or gen)
        con = float(r.get("Contamination", r.get("contamination", "0")) or 0)
        parts.append(f'<text x="{padL-10}" y="{y+16}" text-anchor="end" font-size="11" font-weight="600" fill="#1e293b">{html.escape(nm)}</text>')
        w1 = (max(0.0, min(100.0, gen)) / 100.0) * plotW
        w2 = (max(0.0, min(100.0, spec)) / 100.0) * plotW
        xc = padL + (max(0.0, min(100.0, con)) / 100.0) * plotW
        parts.append(f'<rect x="{padL}" y="{y}" width="{w1:.1f}" height="10" rx="2" fill="#2563eb"/>')
        parts.append(f'<rect x="{padL}" y="{y+13}" width="{w2:.1f}" height="10" rx="2" fill="#0d9488"/>')
        parts.append(
            f'<circle cx="{xc:.1f}" cy="{y+11.5:.1f}" r="4.2" fill="#dc2626" stroke="#ffffff" stroke-width="1.2">'
            f'<title>Contamination: {con:.2f}%</title></circle>'
        )
        parts.append(
            f'<text x="{padL + plotW + 10:.1f}" y="{y+15}" font-size="10.5" fill="#334155">'
            f'{gen:.2f}% / {spec:.2f}% (c={con:.2f}%)</text>'
        )
    parts.append("</svg>")
    return "\n".join(parts)


# ---------------------------------------------------------------------------
# HTML Report Assembly
# ---------------------------------------------------------------------------

def build_executive_summary_html(
    cfg: Dict[str, Any],
    rep_summaries: List[Dict[str, Any]],
    j_rows_raw: List[Dict[str, Any]],
) -> str:
    """Build a plain-English top-of-page summary consistent with every count in the table."""
    es = cfg.get("executive_summary") or {}
    c_joins = [j for j in j_rows_raw if j["role"] == "cycle_join" and j["status"] != "rejected"]
    aux_joins = [j for j in j_rows_raw if j["role"] != "cycle_join" and j["status"] != "rejected"]
    n_ver = sum(1 for j in c_joins if j["status"] == "verified")
    n_sup = sum(1 for j in c_joins if j["status"] == "supported")
    n_can = sum(1 for j in c_joins if j["status"] in ("candidate", "open"))
    n_gra = sum(1 for j in c_joins if j["status"] in ("graph_only", "unverified"))
    n_aux_v = sum(1 for j in aux_joins if j["status"] == "verified")

    org_data = es.get("organism_and_data") or (
        f'This report evaluates {len(rep_summaries)} assembled replicon(s) from a {cfg.get("dataset_type", "unspecified")} dataset.'
    )
    bottom_line = es.get("bottom_line") or (
        f'Across {len(c_joins)} structural join(s) forming the assembly: {n_ver} are verified, '
        f'{n_sup} are supported by multi-read tiles, {n_can} are candidate joins with explicit open caveats, '
        f'and {n_gra} are graph-only or unverified'
        + (f' (plus {n_aux_v}/{len(aux_joins)} auxiliary verification checks verified).' if aux_joins else '.')
    )
    solid = es.get("what_is_solid") or ""
    open_pts = es.get("what_is_still_open") or ""
    caveat_line = es.get("do_not_rely_on") or ""

    blocks = [
        f'<p class="lead"><strong>What was sequenced:</strong> {html.escape(org_data)}</p>',
        f'<p class="lead"><strong>Bottom line:</strong> {html.escape(bottom_line)}</p>',
    ]
    if solid:
        blocks.append(f'<p><strong>What is solid:</strong> {html.escape(solid)}</p>')
    if open_pts:
        blocks.append(f'<p><strong>What remains open:</strong> {html.escape(open_pts)}</p>')
    if caveat_line:
        blocks.append(f'<div class="caveat"><strong>What a reader should not yet rely on:</strong> {html.escape(caveat_line)}</div>')

    # Exact count strip matching the table row-for-row
    blocks.append(
        '<div class="stat-strip">'
        f'<div class="stat-box"><span class="stat-num">{len(c_joins)}</span><span class="stat-lbl">Structural circle joins</span></div>'
        f'<div class="stat-box stat-green"><span class="stat-num">{n_ver}</span><span class="stat-lbl">Verified joins</span></div>'
        f'<div class="stat-box stat-blue"><span class="stat-num">{n_sup}</span><span class="stat-lbl">Supported (tiled)</span></div>'
        f'<div class="stat-box stat-amber"><span class="stat-num">{n_can}</span><span class="stat-lbl">Candidate (open caveat)</span></div>'
        f'<div class="stat-box stat-red"><span class="stat-num">{n_gra}</span><span class="stat-lbl">Graph-only / unverified</span></div>'
        f'<div class="stat-box"><span class="stat-num">{n_aux_v}/{len(aux_joins)}</span><span class="stat-lbl">Auxiliary checks verified</span></div>'
        '</div>'
    )
    return f'<section class="card summary-card"><h2>Executive Summary</h2>{"".join(blocks)}</section>'


def build_how_to_read_html(cfg: Dict[str, Any]) -> str:
    """Plain-language key explaining joins, evidence tiers, colors, and any glossary terms."""
    glossary = cfg.get("glossary") or []
    gloss_html = ""
    if glossary:
        items = "".join(
            f'<li><strong>{html.escape(g["term"])}:</strong> {html.escape(g["meaning"])}</li>'
            for g in glossary
        )
        gloss_html = f'<div class="gloss-box"><strong>Name &amp; coordinate key:</strong><ul>{items}</ul></div>'

    return (
        '<section class="card">'
        '<h2>How to Read This Report</h2>'
        '<p><strong>What is a join?</strong> Draft genome assemblers break DNA at long repeats into separate pieces (contigs). '
        'A <em>join</em> is the bridge connecting two piece ends across a repeat or gap. Every structural join needed to close a replicon into a circle is listed below and shown on the overview ring.</p>'
        '<div class="key-grid">'
        '<div class="key-item"><span class="badge badge-green">Verified</span> Single long DNA molecule(s) span both unique sides of the repeat (or long + short reads independently agree) with consistent read depth and no open caveat.</div>'
        '<div class="key-item"><span class="badge badge-blue">Supported (tiled)</span> Multiple overlapping long reads tile across unique internal sequence switches, with consistent depth, though no single read spans the entire repeat end-to-end.</div>'
        '<div class="key-item"><span class="badge badge-amber">Candidate (open caveat)</span> Working path supported by paired short reads, single-molecule flanks, or repeat-depth balance, but a named uncertainty (repeat copy count, rare isomer, local depth dip, or single-read support) stays open.</div>'
        '<div class="key-item"><span class="badge badge-red">Graph-only / Unverified</span> Inferred from assembly-graph parity once other ends were paired, or lacking qualifying spanning reads; cannot be counted as independently verified.</div>'
        '</div>'
        f'{gloss_html}'
        '</section>'
    )


def build_html(cfg: Dict[str, Any], out_path: str) -> None:
    title = cfg.get("title", "Circular Genome Closure Report")
    dataset_type = cfg.get("dataset_type", "unspecified")
    fasta_path = cfg["fasta"]
    fa_stats = read_fasta_stats(fasta_path)
    if not fa_stats:
        raise ValueError(f"No sequences found in FASTA: {fasta_path}")
    fasta_sha = sha256_file(fasta_path)

    # Validate explicit per-replicon metadata keys strictly
    rep_meta_cfg: Dict[str, Dict[str, Any]] = cfg.get("replicons") or {}
    for rk, rmeta in rep_meta_cfg.items():
        if rk not in fa_stats:
            raise ValueError(f"Unknown replicon in config.replicons: {rk!r} (FASTA has {list(fa_stats.keys())})")
        topo = (rmeta.get("topology") or "unassessed").strip().lower()
        if topo not in ALLOWED_TOPOLOGIES:
            raise ValueError(f"Invalid topology {topo!r} for replicon {rk!r}; allowed: {sorted(ALLOWED_TOPOLOGIES)}")

    gfa_sum = read_gfa_summary(cfg["gfa_before"]) if cfg.get("gfa_before") and os.path.exists(cfg["gfa_before"]) else None
    paf_reads = read_paf_reads(cfg.get("long_paf"))
    paf_by_rep: Dict[str, List[Dict[str, Any]]] = collections.defaultdict(list)
    for a in paf_reads:
        paf_by_rep[a["tname"]].append(a)

    # Load junction rows (prefer config list; else load TSV)
    j_rows_raw: List[Dict[str, Any]] = [dict(x) for x in cfg.get("junctions", [])]
    if not j_rows_raw and cfg.get("junctions_tsv"):
        for r in read_tsv_dicts(cfg["junctions_tsv"]):
            j_rows_raw.append({
                "replicon": r.get("replicon", ""),
                "name": r.get("junction") or r.get("name", "J?"),
                "role": r.get("role", "cycle_join"),
                "start": int(r.get("pol_start0") or r.get("rot_start") or r.get("rot_start0") or 0),
                "end": int(r.get("pol_end") or r.get("rot_end") or 0),
                "evidence_type": r.get("evidence_type", "unspecified"),
                "evidence_detail": r.get("evidence_detail", r.get("note", "")),
                "rejected_alternative": r.get("rejected_alternative", "not recorded"),
                "open_question": r.get("open_question", ""),
                "status": r.get("status", "unverified"),
                "hifi_span_full": int(r["hifi_span_full"]) if r.get("hifi_span_full", "").isdigit() else None,
                "hifi_span_left": int(r["hifi_span_left"]) if r.get("hifi_span_left", "").isdigit() else None,
                "hifi_span_right": int(r["hifi_span_right"]) if r.get("hifi_span_right", "").isdigit() else None,
                "hifi_clip_1kb": int(r["hifi_clip_1kb"]) if r.get("hifi_clip_1kb", "").isdigit() else None,
                "av_min_dp": float(r["av_min_dp"]) if r.get("av_min_dp", "").replace(".", "", 1).isdigit() else None,
                "av_mean_dp": float(r["av_mean_dp"]) if r.get("av_mean_dp", "").replace(".", "", 1).isdigit() else None,
                "av_rel_dp": float(r["av_rel_dp"]) if r.get("av_rel_dp", "").replace(".", "", 1).isdigit() else None,
                "av_clip20_1kb": r.get("av_clip20_1kb", ""),
            })

    # Strict validation of replicon IDs, junction statuses, and duplicate cycle-join IDs (SCORING.md Section D)
    sole_rep = next(iter(fa_stats.keys())) if len(fa_stats) == 1 else None
    seen_cycle_ids: set = set()
    for j in j_rows_raw:
        rname = (j.get("replicon") or "").strip()
        if not rname:
            if sole_rep is not None:
                j["replicon"] = sole_rep
            else:
                raise ValueError(
                    f"Missing replicon ID for junction {j.get('name')!r} on multi-FASTA ({len(fa_stats)} sequences)"
                )
        elif rname not in fa_stats:
            raise ValueError(
                f"Unknown replicon {rname!r} for junction {j.get('name')!r}; FASTA has {list(fa_stats.keys())}"
            )
        st_raw = (j.get("status") or "").strip().lower()
        if st_raw not in ALLOWED_JUNCTION_STATUSES:
            raise ValueError(
                f"Invalid junction status {j.get('status')!r} for {j.get('name')!r}; "
                f"must be one of {sorted(ALLOWED_JUNCTION_STATUSES)}"
            )
        j["status"] = st_raw
        j["role"] = (j.get("role") or "cycle_join").strip().lower()
        if j["role"] == "cycle_join" and j["status"] != "rejected":
            ck = (j["replicon"], j["name"])
            if ck in seen_cycle_ids:
                raise ValueError(f"Duplicate cycle-join ID {j['name']!r} on replicon {j['replicon']!r}")
            seen_cycle_ids.add(ck)

    # Merge verification metrics strictly scoped by (replicon, junction)
    if cfg.get("verification_tsv"):
        ver_map: Dict[Tuple[str, str], Dict[str, str]] = {}
        for r in read_tsv_dicts(cfg["verification_tsv"]):
            vrep = (r.get("replicon") or r.get("contig") or "").strip()
            if not vrep:
                if sole_rep is not None:
                    vrep = sole_rep
                else:
                    raise ValueError("Ambiguous verification_tsv: missing replicon column on multi-FASTA")
            elif vrep not in fa_stats:
                raise ValueError(f"Unknown replicon {vrep!r} in verification_tsv")
            ver_map[(vrep, r.get("junction") or r.get("name", ""))] = r
        for j in j_rows_raw:
            vr = ver_map.get((j["replicon"], j["name"]))
            if not vr:
                continue
            for k in ("hifi_span_full", "hifi_span_left", "hifi_span_right", "hifi_clip_1kb"):
                if j.get(k) is None and vr.get(k, "").isdigit():
                    j[k] = int(vr[k])
            for k in ("av_min_dp", "av_mean_dp", "av_rel_dp"):
                if j.get(k) is None and vr.get(k, "").replace(".", "", 1).isdigit():
                    j[k] = float(vr[k])
            if not j.get("av_clip20_1kb") and vr.get("av_clip20_1kb"):
                j["av_clip20_1kb"] = vr["av_clip20_1kb"]

    # Partition depth anomalies strictly by replicon ID
    anomalies_by_rep: Dict[str, List[Dict[str, str]]] = {r: [] for r in fa_stats}
    for an in read_tsv_dicts(cfg.get("depth_anomalies_tsv")):
        arep = (an.get("replicon") or an.get("contig") or an.get("seg") or "").strip()
        if not arep:
            if sole_rep is not None:
                arep = sole_rep
            else:
                raise ValueError("Ambiguous depth_anomalies_tsv: missing replicon column on multi-FASTA")
        elif arep not in fa_stats:
            raise ValueError(f"Unknown replicon {arep!r} in depth_anomalies_tsv")
        anomalies_by_rep[arep].append(an)

    cm2_rows = cfg.get("checkm2_rows") or read_tsv_dicts(cfg.get("checkm2_tsv"))

    def require_strict_bool(val: Any, field: str, rname: str) -> bool:
        if val is None:
            return False
        if not isinstance(val, bool):
            raise ValueError(f"Field {field!r} on replicon {rname!r} must be a JSON boolean, got {val!r}")
        return val

    # Per-replicon summary enforcing strict full-cycle attestation & honest topology (SCORING.md D)
    rep_summaries = []
    for rname, st in fa_stats.items():
        rmeta = rep_meta_cfg.get(rname, {})
        topo = (rmeta.get("topology") or "unassessed").strip().lower()
        full_cycle_attested = require_strict_bool(rmeta.get("full_cycle_attested"), "full_cycle_attested", rname)
        expected_joins = rmeta.get("expected_joins", None)
        if expected_joins is not None:
            if isinstance(expected_joins, bool) or not isinstance(expected_joins, int):
                raise ValueError(f"expected_joins on {rname!r} must be an int, got {expected_joins!r}")
        origin_wrap_verified = require_strict_bool(rmeta.get("origin_wrap_verified"), "origin_wrap_verified", rname)

        rj = [j for j in j_rows_raw if j["replicon"] == rname]
        cycle_joins = [j for j in rj if j["role"] == "cycle_join" and j["status"] != "rejected"]
        aux_joins = [j for j in rj if j["role"] != "cycle_join" and j["status"] != "rejected"]
        n_ver = sum(1 for j in cycle_joins if j["status"] == "verified")
        n_non_ver = sum(1 for j in cycle_joins if j["status"] != "verified")

        is_full_circle = False
        if topo == "linear":
            honest = (
                f"Linear replicon ({n_ver} verified, {n_non_ver} non-verified join(s))"
                if cycle_joins
                else "Linear replicon (no joins recorded)"
            )
        elif topo == "fragmented":
            honest = f"Fragmented / incomplete assembly ({n_ver} verified, {n_non_ver} non-verified join(s))"
        elif not cycle_joins:
            topo_eff = "unassessed" if topo == "unassessed" else topo
            honest = f"Topology unassessed — no cycle joins recorded (declared: {topo_eff})"
        elif topo == "unassessed":
            honest = f"Topology unassessed ({n_ver} verified, {n_non_ver} non-verified join(s); full-cycle not attested)"
        else:
            reasons = []
            if not full_cycle_attested:
                reasons.append("full-cycle attestation missing")
            if expected_joins is None or expected_joins < 1:
                reasons.append("expected_joins not declared")
            elif len(cycle_joins) != expected_joins:
                reasons.append(f"recorded {len(cycle_joins)} != expected {expected_joins} joins")
            if n_non_ver > 0:
                reasons.append(f"{n_non_ver} non-verified join(s)")
            if not origin_wrap_verified:
                reasons.append("origin wrap unverified")
            if st["n_bases"] > 0:
                reasons.append(f"{st['n_bases']} N-bases")
            if not reasons:
                is_full_circle = True
                honest = f"Verified closed circular replicon ({n_ver}/{expected_joins} joins + origin wrap verified)"
            else:
                extra = [r for r in reasons if not r.endswith("non-verified join(s)")]
                extra_txt = f"; {'; '.join(extra)}" if extra else ""
                honest = f"Candidate circle ({n_ver} verified, {n_non_ver} non-verified{extra_txt})"

        rep_summaries.append({
            "name": rname,
            "length": st["length"],
            "gc_pct": st["gc_pct"],
            "n_bases": st["n_bases"],
            "start_18bp": st["start_18bp"],
            "start_gene": rmeta.get("start_gene") or cfg.get("start_gene", "not stated"),
            "topology": topo,
            "n_joins": len(cycle_joins),
            "n_aux": len(aux_joins),
            "n_verified": n_ver,
            "n_unverified": n_non_ver,
            "is_fully_verified_circle": is_full_circle,
            "honest_status": honest,
        })

    n_verified_circles = sum(1 for r in rep_summaries if r["is_fully_verified_circle"])
    all_verified_circles = (len(rep_summaries) > 0 and n_verified_circles == len(rep_summaries))
    banner_cls = "banner-green" if all_verified_circles else "banner-amber"
    if all_verified_circles:
        banner_text = f"All {len(rep_summaries)} Replicon(s) Verified Closed Circular"
    else:
        summary_bits = "; ".join(f"{r['name']}: {r['honest_status']}" for r in rep_summaries)
        banner_text = f"Closure Status ({n_verified_circles}/{len(rep_summaries)} verified closed circular) — {summary_bits}"

    multi = len(fa_stats) > 1

    # Clickable circular/linear overview + depth/GC per replicon (strictly partitioned by replicon ID)
    rep_lens = {rn: st["length"] for rn, st in fa_stats.items()}
    depth_by_rep, med_by_rep = read_depth_windows(cfg.get("depth_tsv"), rep_lens)
    unique_by_rep, umed_by_rep = read_depth_windows(cfg.get("depth_unique_tsv"), rep_lens)
    overview_blocks_html = []
    rep_blocks_html = []
    for rep in rep_summaries:
        rname = rep["name"]
        st = fa_stats[rname]
        depth_bins = depth_by_rep[rname]
        med_dp = med_by_rep[rname]
        supplied_median = rep_meta_cfg.get(rname, {}).get("median_depth", cfg.get("median_depth"))
        if not depth_bins and supplied_median is not None:
            med_dp = float(supplied_median)
        ubins = unique_by_rep[rname]
        umed = umed_by_rep[rname]
        rj = [j for j in j_rows_raw if j["replicon"] == rname]
        svg_ov = svg_circular_overview(rep, rj, multi)
        overview_blocks_html.append(
            f'<section class="card"><h2>Genome Overview Map — <code>{html.escape(rname)}</code></h2>'
            f'{svg_ov}</section>'
        )
        dp_lbl = rep_meta_cfg.get(rname, {}).get("depth_label") or cfg.get("depth_label", "")
        svg_dp = svg_whole_circle_depth(
            st["length"], st["gc_bins"], depth_bins, med_dp, anomalies_by_rep[rname], rj,
            depth_label=dp_lbl, unique_bins=ubins, unique_med=umed,
            median_available=bool(depth_bins) or supplied_median is not None,
        )
        # Compute exact window summary counts so prose and plotted curve always match
        win_bits = []
        if depth_bins and med_dp > 0:
            n_oob = sum(1 for b in depth_bins if (b[2] / med_dp) <= 0.45 or (b[2] / med_dp) >= 1.55)
            n_z = sum(1 for b in depth_bins if b[3] == 0)
            win_bits.append(f'Primary track: {len(depth_bins):,} windows, {n_oob} outside 0.45x–1.55x, {n_z} containing a 0x base')
        if ubins and umed > 0:
            n_ulow = sum(1 for b in ubins if (b[2] / umed) <= 0.45)
            n_uz = sum(1 for b in ubins if b[3] == 0)
            win_bits.append(f'Uniquely mapped (MAPQ≥20): {n_ulow} windows ≤0.45x, {n_uz} containing a 0x base (filter-dependent dips shaded gray)')
        dp_lbl_html = f'<p class="muted"><strong>Depth track basis:</strong> {html.escape(dp_lbl)}</p>' if dp_lbl else ""
        win_sum_html = f'<p class="muted"><strong>Measured window summary:</strong> {html.escape(" | ".join(win_bits))}</p>' if win_bits else ""
        rep_blocks_html.append(
            f'<section class="card"><h2>Read Depth &amp; GC Profile — <code>{html.escape(rname)}</code> '
            f'({fmt_bp(rep["length"])}, GC {rep["gc_pct"]:.2f}%, {rep["n_bases"]} Ns)</h2>'
            f'<p class="muted">Biological start: <strong>{html.escape(rep["start_gene"])}</strong> · '
            f'Status: <strong>{html.escape(rep["honest_status"])}</strong></p>'
            f'{dp_lbl_html}{win_sum_html}'
            f'{svg_dp}</section>'
        )

    # Optional per-join Bandage crop lookup (from cfg["join_graphs_tsv"] and/or cfg["join_graphs_dir"])
    jg_meta: Dict[Tuple[str, str], Dict[str, str]] = {}
    if cfg.get("join_graphs_tsv"):
        for r in read_tsv_dicts(cfg["join_graphs_tsv"]):
            jrep = (r.get("replicon") or r.get("contig") or "").strip()
            if not jrep:
                if sole_rep is not None:
                    jrep = sole_rep
                else:
                    raise ValueError("Ambiguous join_graphs_tsv: missing replicon column on multi-FASTA")
            elif jrep not in fa_stats:
                raise ValueError(f"Unknown replicon {jrep!r} in join_graphs_tsv")
            jkey = (r.get("junction") or r.get("join") or r.get("name") or "").strip()
            if jkey:
                jg_meta[(jrep, jkey)] = r
    jg_dir = cfg.get("join_graphs_dir") or ""

    # Optional shared SVG <defs>/<symbol> sprite referenced via <use> by per-join windowed graphs
    jg_base_html = ""
    jg_base_path = cfg.get("join_graphs_base_svg") or (
        os.path.join(jg_dir, "base_graph.svg") if jg_dir and os.path.exists(os.path.join(jg_dir, "base_graph.svg")) else ""
    )
    if jg_base_path and os.path.exists(jg_base_path):
        braw = Path(jg_base_path).read_text(encoding="utf-8", errors="replace").strip()
        braw = re.sub(r"^\s*<\?xml[^>]*\?>\s*", "", braw)
        braw = re.sub(r"^\s*<!DOCTYPE[^>]*>\s*", "", braw)
        jg_base_html = f'<div style="position:absolute;width:0;height:0;overflow:hidden" aria-hidden="true">{braw}</div>'

    # Optional interactive base-pair + mates viewer assets from reader.viewer (embedded once; mounts inline per card)
    viewer_html = load_reader_viewer_html(cfg)
    has_inline_viewer = bool(viewer_html)

    # Human-first per-join cards (plain sentence -> Bandage crop -> inline viewer or static pileup -> rejected alternative -> collapsed details)
    shared_paths = {}
    j_cards = []
    # Joins with log10 odds are listed most confident first: by order, then by sequence.
    join_conf = load_join_confidence(cfg.get("join_confidence_tsv"))
    for j in j_rows_raw:
        if j["name"] in join_conf:
            j["conf_order"], j["conf_seq"] = join_conf[j["name"]]
    if join_conf:
        j_rows_raw.sort(key=lambda j: (-j.get("conf_order", float("-inf")), -j.get("conf_seq", float("-inf"))))

    for j in j_rows_raw:
        rname = j["replicon"]
        rlen = fa_stats[rname]["length"]
        rpaf = paf_by_rep.get(rname) or (paf_reads if len(fa_stats) == 1 else [])
        bcls, blbl, _ = status_style(j.get("status", "unverified"))
        jid = f"j-{rname}-{j['name']}" if multi else f"j-{j['name']}"
        rep_tag = f'<code>{html.escape(rname)}</code> · ' if multi else ""
        plain_title = human_join_title(j)
        plain_dec = j.get("plain_decision") or (
            f'Classified as {blbl.lower()} based on {j.get("evidence_type", "recorded read evidence")}.'
        )
        plain_rej = j.get("plain_rejected") or j.get("rejected_alternative", "No alternative path recorded.")
        oq = j.get("open_question")
        oq_html = f'<div class="caveat"><strong>What stays open:</strong> {html.escape(oq)}</div>' if oq else ""

        # Resolve per-join Bandage crop SVG & caption (per-join config overrides TSV/dir lookup)
        jgm = jg_meta.get((rname, j["name"])) or jg_meta.get((rname, short_join_label(j))) or {}
        jb_svg = j.get("bandage_svg") or jgm.get("svg") or jgm.get("path") or ""
        if jb_svg and jg_dir and not os.path.isabs(jb_svg) and not os.path.exists(jb_svg):
            jb_svg = os.path.join(jg_dir, jb_svg)
        if not jb_svg and jg_dir and os.path.isdir(jg_dir):
            for cand in (f'{j["name"]}.svg', f'{short_join_label(j)}.svg'):
                cp = os.path.join(jg_dir, cand)
                if os.path.exists(cp):
                    jb_svg = cp
                    break
        jb_cap = j.get("bandage_caption") or jgm.get("caption") or ""
        jb_html = embed_graphic_html(
            jb_svg,
            j.get("bandage_title", "Bandage graph at this join"),
            jb_cap,
            compact=True, shared_paths=shared_paths,
        )

        if has_inline_viewer:
            visual_html = (
                f'<div class="join-viewer-mount" data-reader-mount="{html.escape(j["name"])}" '
                f'data-reader-join="{html.escape(j["name"])}"></div>'
            )
        else:
            visual_html = svg_junction_pileup(j, rpaf, rlen) if j.get("start") is not None else ""
        metrics_rows = (
            f'<tr><th>Internal join ID &amp; role</th><td><code>{html.escape(j["name"])}</code> ({html.escape(j["role"])})</td></tr>'
            f'<tr><th>Exact coordinates</th><td>{j.get("start",0):,}..{j.get("end",0):,} bp ({max(0, j.get("end",0)-j.get("start",0)):,} bp)</td></tr>'
            f'<tr><th>Evidence class</th><td>{html.escape(j.get("evidence_type",""))}</td></tr>'
            f'<tr><th>Long-read spans (full / left / right)</th><td>{j.get("hifi_span_full","?")} / {j.get("hifi_span_left","?")} / {j.get("hifi_span_right","?")} (clips ±1 kb: {j.get("hifi_clip_1kb","?")})</td></tr>'
            f'<tr><th>Short-read depth (min / mean / relative)</th><td>{j.get("av_min_dp","?")}x / {j.get("av_mean_dp","?")}x / {j.get("av_rel_dp","?")}x (clips ≥20 bp: {j.get("av_clip20_1kb","?")})</td></tr>'
            f'<tr><th>Read IDs &amp; segment trace</th><td>{html.escape(j.get("evidence_detail",""))}</td></tr>'
        )
        j_cards.append(
            f'<article class="jcard" id="{html.escape(jid)}">'
            f'<div class="jhead">'
            f'<h3>{rep_tag}{html.escape(plain_title)} <span class="coords">({html.escape(j["name"])})</span></h3>'
            f'<div class="jhead-actions">{confidence_chip(j) or f"""<span class="badge {bcls}">{html.escape(blbl)}</span>"""}</div>'
            f'</div>'
            f'<p class="decision-line">{html.escape(plain_dec)}</p>'
            f'{jb_html}'
            f'{visual_html}'
            f'<p class="rejected-line"><strong>Alternative ruled out:</strong> {html.escape(plain_rej)}</p>'
            f'{oq_html}'
            f'<details class="tech-details"><summary>Technical numbers, read IDs &amp; coordinates</summary>'
            f'<table class="ev-table">{metrics_rows}</table>'
            f'</details>'
            f'</article>'
        )

    if shared_paths:
        shapes = "".join(shape.replace("<path ", f'<path id="{key}" style="vector-effect:var(--bandage-effect,none);stroke-width:var(--bandage-width,inherit)" ', 1)
                         for shape,key in shared_paths.items())
        jg_base_html += '<svg width="0" height="0" aria-hidden="true" style="position:absolute"><defs>'+shapes+'</defs></svg>'

    # Genetic code / CheckM2 panel (+ optional phylogenetic distribution tree SVG)
    cm2_html = ""
    if cm2_rows:
        cm2_svg = svg_checkm2_bars(cm2_rows)
        gc_note = cfg.get("genetic_code_note", "")
        gc_tree_html = embed_graphic_html(
            cfg.get("genetic_code_tree_svg", ""),
            cfg.get("genetic_code_tree_title", "Phylogenetic Distribution Across Myxococcota (GTDB r232)"),
            cfg.get("genetic_code_tree_caption", ""),
        ) if cfg.get("genetic_code_tree_svg") else ""
        if gc_tree_html:
            gc_tree_html = f'<div class="phylogeny-panel">{gc_tree_html}</div>'
        full_tree = cfg.get("genetic_code_full_tree_svg")
        if full_tree:
            graphic = embed_graphic_html(full_tree, "Fully annotated phylogenetic tree",
                                         cfg.get("genetic_code_full_tree_caption", ""))
            if graphic:
                gc_tree_html += (
                    "<details><summary>View all annotations and supporting measurements</summary>"
                    + graphic + "</details>"
                )
        cm2_html = (
            f'<section class="card"><h2>Completeness &amp; Genetic Code Audit</h2>'
            f'{f"<p>{html.escape(gc_note)}</p>" if gc_note else ""}'
            f'{cm2_svg}{gc_tree_html}</section>'
        )

    # Separation / inventory panel (tucked cleanly in readable bullets)
    sep_notes = cfg.get("separation_notes", [])
    sep_html = ""
    if sep_notes:
        li = "".join(f"<li>{html.escape(x)}</li>" for x in sep_notes)
        sep_html = f'<section class="card"><h2>Sequencing Data &amp; Read Separation</h2><ul>{li}</ul></section>'

    # Optional Bandage assembly graph images (raw pre-closure graph + optional phased-path graph)
    raw_b_path = cfg.get("bandage_raw_svg") or cfg.get("bandage_svg")
    phased_b_path = cfg.get("bandage_phased_svg")
    bandage_figs = []
    raw_fig = embed_graphic_html(
        raw_b_path,
        cfg.get("bandage_raw_title", "Bandage View — Pre-Closure Assembly Graph (Junctions Labeled)"),
        cfg.get("bandage_raw_caption", ""),
    )
    if raw_fig:
        bandage_figs.append(raw_fig)
    phased_fig = embed_graphic_html(
        phased_b_path,
        cfg.get("bandage_phased_title", "Bandage View — Resolved Candidate Path (Split at Junctions)"),
        cfg.get("bandage_phased_caption", ""),
    )
    if phased_fig:
        bandage_figs.append(phased_fig)
    bandage_html = f'<div class="bandage-grid">{"".join(bandage_figs)}</div>' if bandage_figs else ""

    # Summary table of all joins (clicking jumps straight to the join card & its inline viewer)
    sum_rows = []
    has_conf = any(j.get("conf_order") is not None for j in j_rows_raw)
    for j in j_rows_raw:
        bcls, blbl, _ = status_style(j.get("status", "unverified"))
        rname = j["replicon"]
        jid = f"j-{rname}-{j['name']}" if multi else f"j-{j['name']}"
        rep_td = f'<td><code>{html.escape(rname)}</code></td>' if multi else ""
        m_what = re.search(r"\(([^()]*)\)\s*$", human_join_title(j))
        what = m_what.group(1) if m_what else f'{max(0, j.get("end",0)-j.get("start",0)):,} bp'
        if j.get("conf_order") is not None:
            conf_tds = "".join(
                f'<td class="num"><strong>{odds_percent(v)}</strong><br><span class="muted">{odds_words(v)}</span></td>'
                for v in (j["conf_order"], j["conf_seq"])
            )
        elif has_conf:
            conf_tds = '<td class="num">&ndash;</td><td class="num">&ndash;</td>'
        else:
            conf_tds = f'<td><span class="badge {bcls}">{html.escape(blbl)}</span></td>'
        sum_rows.append(
            f'<tr>{rep_td}<td class="nowrap"><a href="#{html.escape(jid)}"><strong>{html.escape(short_join_label(j))}</strong></a>'
            f'<br><span class="muted">{fmt_bp(j.get("start",0))}</span></td>'
            f'<td>{html.escape(what)}</td>'
            f'{conf_tds}'
            f'<td>{html.escape(j.get("open_question","") or "Nothing open")}</td></tr>'
        )
    conf_th = (
        "<th>Order correct</th><th>Sequence correct</th>" if has_conf else "<th>Status</th>"
    )
    conf_note = (
        '<p class="muted">Sorted from most to least confident. <strong>Order correct</strong>: the two contig ends are '
        'neighbours in this orientation. <strong>Sequence correct</strong>: the bases written between them are right '
        '(repeat copy number, which variant sits in which copy). Each figure is the lower of two estimates, one from '
        'each of two different model families working from the same evidence, shown as a probability with the odds '
        'beneath. The estimates are not fully independent: the second family had seen an earlier, coarser set of '
        'figures from the first. They are judgements from read counts, not measured error rates.</p>'
    ) if has_conf else ""
    rep_th = "<th>Replicon</th>" if multi else ""
    n_cycle = sum(1 for j in j_rows_raw if j["role"] == "cycle_join" and j["status"] != "rejected")
    n_aux = sum(1 for j in j_rows_raw if j["role"] != "cycle_join" and j["status"] != "rejected")

    # Provenance table (hashes & file paths kept cleanly here, out of top prose)
    prov_items = [
        ("Target FASTA", f"{fasta_path} (sha256: {fasta_sha})"),
        ("Dataset type", dataset_type),
        ("Pre-closure GFA", f'{cfg.get("gfa_before","N/A")} (sha256: {sha256_file(cfg.get("gfa_before"))})'),
        ("Long-read PAF", f'{cfg.get("long_paf","N/A")} (sha256: {sha256_file(cfg.get("long_paf"))})'),
        ("Depth track TSV (primary)", f'{cfg.get("depth_tsv","Not supplied")} (sha256: {sha256_file(cfg.get("depth_tsv"))})'),
        ("Depth track TSV (MAPQ≥20 overlay)", f'{cfg.get("depth_unique_tsv","Not supplied")} (sha256: {sha256_file(cfg.get("depth_unique_tsv"))})'),
        ("Bandage raw graph", f'{raw_b_path or "Not supplied"} (sha256: {sha256_file(raw_b_path)})'),
        ("Bandage phased graph", f'{phased_b_path or "Not supplied"} (sha256: {sha256_file(phased_b_path)})'),
        ("Base-pair viewer packet", f'{cfg.get("reader_packet","Not supplied")} (sha256: {sha256_file(cfg.get("reader_packet"))})'),
        ("Polishing summary", cfg.get("polishing_summary", "Not stated")),
        ("Generated UTC", datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")),
    ]
    prov_rows = "".join(f"<tr><th>{html.escape(k)}</th><td><code>{html.escape(v)}</code></td></tr>" for k, v in prov_items)

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>{html.escape(title)}</title>
<style>
  :root {{ --bg:#f1f5f9; --card:#ffffff; --ink:#0f172a; --muted:#475569; --line:#e2e8f0; }}
  * {{ box-sizing:border-box; }}
  body {{ margin:0; font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif; background:var(--bg); color:var(--ink); line-height:1.52; }}
  .wrap {{ max-width:1080px; margin:0 auto; padding:24px 18px 64px; }}
  header {{ background:#0f172a; color:#f8fafc; padding:22px 26px; border-radius:12px; margin-bottom:16px; }}
  header h1 {{ margin:0 0 6px; font-size:1.55rem; }}
  header p {{ margin:0; color:#cbd5e1; font-size:0.95rem; }}
  .banner {{ padding:12px 16px; border-radius:8px; font-weight:600; margin-bottom:18px; border-left:5px solid; }}
  .banner-green {{ background:#dcfce7; color:#14532d; border-color:#16a34a; }}
  .banner-amber {{ background:#fef3c7; color:#78350f; border-color:#d97706; }}
  .card {{ background:var(--card); border:1px solid var(--line); border-radius:10px; padding:18px 22px; margin-bottom:18px; }}
  .summary-card p {{ margin:0 0 10px; }}
  .lead {{ font-size:1.01rem; }}
  .stat-strip {{ display:grid; grid-template-columns:repeat(auto-fit, minmax(135px, 1fr)); gap:10px; margin-top:14px; }}
  .stat-box {{ background:#f8fafc; border:1px solid var(--line); border-radius:8px; padding:10px 12px; text-align:center; }}
  .stat-green {{ background:#f0fdf4; border-color:#bbf7d0; }}
  .stat-blue {{ background:#eff6ff; border-color:#bfdbfe; }}
  .stat-amber {{ background:#fffbeb; border-color:#fde68a; }}
  .stat-red {{ background:#fef2f2; border-color:#fecaca; }}
  .stat-num {{ display:block; font-size:1.35rem; font-weight:700; color:var(--ink); }}
  .stat-lbl {{ display:block; font-size:0.78rem; color:var(--muted); margin-top:2px; }}
  .key-grid {{ display:grid; grid-template-columns:repeat(auto-fit, minmax(220px, 1fr)); gap:12px; margin-top:10px; }}
  .key-item {{ background:#f8fafc; border:1px solid var(--line); border-radius:8px; padding:10px 12px; font-size:0.88rem; color:#334155; }}
  .key-item .badge {{ margin-bottom:6px; }}
  .gloss-box {{ margin-top:14px; padding:10px 14px; background:#f8fafc; border-radius:8px; border:1px solid var(--line); font-size:0.88rem; }}
  .gloss-box ul {{ margin:6px 0 0; padding-left:20px; }}
  h2 {{ margin:0 0 12px; font-size:1.18rem; border-bottom:1px solid var(--line); padding-bottom:6px; }}
  .muted {{ color:var(--muted); font-size:0.9rem; }}
  .chart-svg, .junc-svg {{ width:100%; height:auto; display:block; margin:10px 0; }}
  table {{ width:100%; border-collapse:collapse; font-size:0.88rem; }}
  th, td {{ text-align:left; padding:7px 9px; border-bottom:1px solid var(--line); vertical-align:top; }}
  th {{ background:#f8fafc; color:#334155; font-weight:600; }}
  .ev-table th {{ width:235px; }}
  .jcard {{ background:#ffffff; border:1px solid #cbd5e1; border-radius:10px; padding:16px 20px; margin-bottom:16px; }}
  .jhead {{ display:flex; justify-content:space-between; align-items:center; gap:12px; flex-wrap:wrap; margin-bottom:8px; }}
  .jhead h3 {{ margin:0; font-size:1.06rem; }}
  .jhead-actions {{ display:flex; align-items:center; gap:8px; flex-wrap:wrap; }}
  .coords {{ font-weight:400; color:var(--muted); font-size:0.84rem; }}
  .decision-line {{ margin:4px 0 10px; font-size:0.95rem; color:#0f172a; }}
  .rejected-line {{ margin:8px 0 6px; font-size:0.9rem; color:#334155; }}
  .tech-details {{ margin-top:10px; background:#f8fafc; border:1px solid var(--line); border-radius:6px; padding:6px 12px; }}
  .tech-details summary {{ cursor:pointer; font-size:0.86rem; font-weight:600; color:#334155; padding:4px 0; }}
  .tech-details table {{ margin-top:8px; }}
  .badge {{ display:inline-block; padding:2px 10px; border-radius:999px; font-size:0.78rem; font-weight:600; }}
  .conf-chip {{ display:inline-block; padding:2px 10px; border-radius:999px; font-size:0.78rem; font-weight:600; background:#e2e8f0; color:#1e293b; white-space:nowrap; }}
  .join-summary td {{ vertical-align:top; }}
  .join-summary td.num {{ white-space:nowrap; }}
  .join-summary td.nowrap {{ white-space:nowrap; }}
  .badge-green {{ background:#dcfce7; color:#166534; }}
  .badge-blue {{ background:#dbeafe; color:#1e40af; }}
  .badge-amber {{ background:#fef3c7; color:#92400e; }}
  .badge-red {{ background:#fee2e2; color:#991b1b; }}
  .badge-gray {{ background:#e2e8f0; color:#334155; }}
  .reader-btn {{ background:#0369a1; color:#ffffff; border:none; border-radius:6px; padding:5px 11px; font-size:0.8rem; font-weight:600; cursor:pointer; }}
  .reader-btn:hover {{ background:#075985; }}
  .reader-btn-sm {{ padding:3px 8px; font-size:0.76rem; }}
  .jump-link {{ display:inline-block; padding:2px 8px; border-radius:5px; background:#e0f2fe; color:#0369a1; font-size:0.78rem; font-weight:600; white-space:nowrap; }}
  .jump-link:hover {{ background:#bae6fd; text-decoration:none; }}
  .join-viewer-mount {{ margin:10px 0; }}
  .bandage-grid {{ display:grid; grid-template-columns:1fr; gap:16px; margin-top:14px; }}
  .bandage-fig {{ margin:0; padding:12px 14px; background:#f8fafc; border:1px solid var(--line); border-radius:8px; }}
  .bandage-fig-inline {{ margin:10px 0 12px; padding:10px 12px; }}
  .bandage-fig h3 {{ margin:0 0 8px; font-size:0.98rem; color:#0f172a; }}
  .bandage-fig h4 {{ margin:0 0 6px; font-size:0.9rem; color:#0f172a; }}
  .bandage-bar {{ display:flex; align-items:center; flex-wrap:wrap; gap:6px 10px; margin-bottom:8px; }}
  .bandage-bar button {{ font:inherit; font-size:0.84rem; background:#ffffff; color:#19334c; border:1px solid #a6b6c5; border-radius:4px; padding:3px 9px; cursor:pointer; }}
  .bandage-bar button:hover {{ background:#f1f5f9; }}
  .bandage-hint {{ font-size:0.83rem; color:var(--muted); }}
  .bandage-svg-wrap {{ overflow:hidden; background:#ffffff; border-radius:6px; border:1px solid #e2e8f0; cursor:grab; touch-action:none; }}
  .graph-scroll {{ overflow-x:auto; }}
  .bandage-svg-compact {{ min-width:720px; }}
  .phylogeny-panel {{ max-width:1000px;margin-inline:auto; }}
  .phylogeny-panel .bandage-svg-wrap svg {{ max-height:86vh; }}
  @media print {{
    .phylogeny-panel {{ break-inside:avoid;page-break-inside:avoid;max-width:100%; }}
    .phylogeny-panel .bandage-bar {{ display:none; }}
    .phylogeny-panel .bandage-svg-wrap svg {{ max-height:205mm; }}
    .phylogeny-panel .bandage-fig {{ padding:2mm; }}
    .phylogeny-panel .graph-scroll {{ overflow:visible; }}
  }}
  .bandage-svg-compact svg {{ max-height:560px; }}
  .crop-key {{ display:flex;flex-wrap:wrap;gap:4px 16px;margin:6px 0;font-size:14px; }}
  .crop-key i.key-order {{ width:65px; }}
  .crop-key i {{ display:inline-block;width:14px;height:10px;margin-right:5px;background:var(--swatch); }}
  .crop-key .key-dash {{ height:0;vertical-align:middle;background:none;border-top:2px dashed var(--swatch); }}
  .crop-key .key-dot {{ width:10px;border-radius:50%; }}
  .wide-graph .segment-label {{ visibility:hidden }}
  .wide-graph [data-segment] {{ stroke:#94a3b8;stroke-width:1.4px }}
  .wide-graph [data-edge] {{ --bandage-effect:non-scaling-stroke;--bandage-width:1.2px;stroke-opacity:.9 }}
  .bandage-svg-wrap:active {{ cursor:grabbing; }}
  .bandage-svg-wrap svg {{ width:100%; height:auto; display:block; user-select:none; }}
  .bandage-img {{ width:100%; height:auto; display:block; background:#ffffff; border-radius:6px; border:1px solid #e2e8f0; }}
  .bandage-fig figcaption {{ margin-top:8px; font-size:0.86rem; color:var(--muted); }}
  .caveat {{ background:#fffbeb; border-left:4px solid #f59e0b; padding:8px 12px; margin-top:8px; font-size:0.88rem; color:#78350f; border-radius:4px; }}
  code {{ background:#f1f5f9; padding:1px 5px; border-radius:4px; font-size:0.85em; }}
  a {{ color:#0369a1; text-decoration:none; }}
  a:hover {{ text-decoration:underline; }}
</style>
</head>
<body>
<div class="wrap">
  <header>
    <h1>{html.escape(title)}</h1>
    <p>{html.escape(dataset_type)} · {len(rep_summaries)} replicon(s) · {n_cycle} structural join(s) + {n_aux} auxiliary check(s)</p>
  </header>
  <div class="banner {banner_cls}">{html.escape(banner_text)}</div>

  {build_executive_summary_html(cfg, rep_summaries, j_rows_raw)}
  {"".join(overview_blocks_html)}
  {build_how_to_read_html(cfg)}

  <section class="card">
    <h2>Assembly Graph: Before vs After Closure</h2>
    {svg_before_after_graph(gfa_sum, rep_summaries)}
    {bandage_html}
  </section>

  {sep_html}
  {"".join(rep_blocks_html)}
  {cm2_html}

  <section class="card">
    <h2>Join Ledger Summary ({n_cycle} structural circle joins + {n_aux} auxiliary checks)</h2>
    {conf_note}
    <table class="join-summary">
      <thead><tr>{rep_th}<th>Join</th><th>What it crosses</th>{conf_th}<th>Still open</th></tr></thead>
      <tbody>{"".join(sum_rows)}</tbody>
    </table>
  </section>

  <section class="card">
    <h2>Per-Join Evidence &amp; Interactive Read Viewers</h2>
    {jg_base_html}
    {"".join(j_cards)}
  </section>
  {viewer_html}

  <section class="card">
    <h2>Provenance &amp; File Checksums</h2>
    <table class="ev-table">{prov_rows}</table>
  </section>
</div>
<script>
(()=>{{
  'use strict';
  document.querySelectorAll('[data-bandage-zoom]').forEach(fig=>{{
    const wrap=fig.querySelector('.bandage-svg-wrap'),svg=wrap&&wrap.querySelector('svg');
    if(!svg)return;
    let vb=(svg.getAttribute('viewBox')||'').trim().split(/[\\s,]+/).map(Number);
    if(vb.length!==4||vb.some(isNaN)){{
      const w=parseFloat(svg.getAttribute('width'))||1000,h=parseFloat(svg.getAttribute('height'))||600;
      vb=[0,0,w,h];
    }}
    svg.removeAttribute('width');svg.removeAttribute('height');
    const [x0,y0,w0,h0]=vb;
    let fvb=(svg.getAttribute('data-full-viewbox')||'').trim().split(/[\\s,]+/).map(Number);
    if(fvb.length!==4||fvb.some(isNaN))fvb=[x0,y0,w0,h0];
    const [fx0,fy0,fw0,fh0]=fvb;
    const aspect=h0/Math.max(1e-6,w0);
    const maxW=Math.max(w0,fw0,fh0/aspect);
    const minW=Math.min(w0,fw0)/25;
    let vx=x0,vy=y0,vw=w0,vh=h0;
    const marks=[];
    if(svg.hasAttribute('data-full-viewbox')){{
      for(const el of svg.querySelectorAll('.segment-label,.overview-name,circle')){{
        marks.push([el,Number(el.getAttribute('x')||el.getAttribute('cx')),Number(el.getAttribute('y')||el.getAttribute('cy'))]);
      }}
      for(const rect of svg.querySelectorAll('rect[rx]')){{
        const label=rect.nextElementSibling;
        if(label?.localName==='text'){{
          const x=Number(rect.getAttribute('x'))+Number(rect.getAttribute('width'))/2;
          const y=Number(rect.getAttribute('y'))+Number(rect.getAttribute('height'))/2;
          marks.push([rect,x,y],[label,x,y]);
        }}
      }}
      for(const line of svg.querySelectorAll('path[stroke-width]')){{
        for(const attr of ['stroke-width','stroke-dasharray']){{
          if(line.hasAttribute(attr))line.setAttribute(attr,line.getAttribute(attr).split(',').map(n=>Number(n)*840/w0).join(','));
        }}
        line.setAttribute('vector-effect','non-scaling-stroke');
      }}
    }}
    const apply=()=>{{
      svg.setAttribute('viewBox',`${{vx.toFixed(2)}} ${{vy.toFixed(2)}} ${{vw.toFixed(2)}} ${{vh.toFixed(2)}}`);
      const ratio=vw/w0;
      marks.forEach(([el,x,y])=>el.setAttribute('transform',`translate(${{x}},${{y}}) scale(${{ratio}}) translate(${{-x}},${{-y}})`));
      const overview=ratio>1.8;
      svg.querySelector('.graph-overview')?.setAttribute('display',overview?'inline':'none');
      svg.classList.toggle('wide-graph',overview);
      if(svg.dataset.jumpViewbox){{
        const [jx,jy]=svg.dataset.jumpViewbox.split(' ').map(Number);
        const nearTarget=!overview && Math.abs(vx+vw/2-jx-w0/2)<w0 && Math.abs(vy+vh/2-jy-h0/2)<h0;
        svg.querySelectorAll('.far-labels').forEach(el=>el.setAttribute('display',nearTarget?'inline':'none'));
      }}
    }};
    const clampBox=()=>{{
      vw=Math.max(minW,Math.min(maxW,vw));vh=vw*aspect;
      const bx0=Math.min(x0,fx0),by0=Math.min(y0,fy0);
      const bx1=Math.max(x0+w0,fx0+fw0),by1=Math.max(y0+h0,fy0+fh0);
      const bw=bx1-bx0,bh=by1-by0;
      vx=Math.max(bx0-bw*0.15,Math.min(bx1+bw*0.15-vw,vx));
      vy=Math.max(by0-bh*0.15,Math.min(by1+bh*0.15-vh,vy));
    }};
    const zoomAt=(factor,fx,fy)=>{{
      const nw=Math.max(minW,Math.min(maxW,vw*factor)),nh=nw*aspect;
      vx+= (vw-nw)*fx; vy+= (vh-nh)*fy; vw=nw; vh=nh; clampBox(); apply();
    }};
    apply();
    fig.querySelectorAll('[data-bz]').forEach(btn=>btn.addEventListener('click',()=>{{
      const a=btn.dataset.bz;
      if(a==='in')zoomAt(0.6,0.5,0.5);
      else if(a==='out')zoomAt(1/0.6,0.5,0.5);
      else if(a==='jump'||a==='both'){{
        const [x,y,w,h]=(a==='jump'?svg.dataset.jumpViewbox:svg.dataset.bothViewbox).split(' ').map(Number);
        vw=Math.max(w,h/aspect);vh=vw*aspect;vx=x+(w-vw)/2;vy=y+(h-vh)/2;apply();
      }}
      else if(a==='full'){{
        vw=Math.max(fw0,fh0/aspect);vh=vw*aspect;
        vx=fx0+(fw0-vw)/2;vy=fy0+(fh0-vh)/2;apply();
      }}
      else{{vx=x0;vy=y0;vw=w0;vh=h0;apply();}}
    }}));
    wrap.addEventListener('wheel',e=>{{
      e.preventDefault();
      const r=wrap.getBoundingClientRect();
      const fx=Math.max(0,Math.min(1,(e.clientX-r.left)/Math.max(1,r.width)));
      const fy=Math.max(0,Math.min(1,(e.clientY-r.top)/Math.max(1,r.height)));
      const dy=Math.max(-300,Math.min(300,e.deltaY*(e.deltaMode===1?16:1)));
      zoomAt(Math.exp(dy*0.004),fx,fy);
    }},{{passive:false}});
    wrap.addEventListener('dblclick',e=>{{
      const r=wrap.getBoundingClientRect();
      zoomAt(0.5,(e.clientX-r.left)/Math.max(1,r.width),(e.clientY-r.top)/Math.max(1,r.height));
    }});
    let drag=null;
    wrap.addEventListener('pointerdown',e=>{{if(e.button!==0)return;drag=[e.clientX,e.clientY,vx,vy];wrap.setPointerCapture(e.pointerId);}});
    wrap.addEventListener('pointermove',e=>{{
      if(!drag)return;
      const r=wrap.getBoundingClientRect();
      vx=drag[2]-(e.clientX-drag[0])*(vw/Math.max(1,r.width));
      vy=drag[3]-(e.clientY-drag[1])*(vh/Math.max(1,r.height));
      clampBox();apply();
    }});
    wrap.addEventListener('pointerup',()=>{{drag=null;}});
    wrap.addEventListener('pointercancel',()=>{{drag=null;}});
  }});
}})();
</script>
</body>
</html>
"""
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    with open(out_path, "w") as out:
        out.write(doc)
    print(f"Wrote self-contained HTML report: {out_path} ({len(doc):,} bytes, sha256={sha256_file(out_path)})")


def main() -> None:
    ap = argparse.ArgumentParser(description="Generate self-contained HTML circular-genome closure report.")
    ap.add_argument("--config", help="JSON configuration describing FASTA, junctions, depth, PAF, GFA, and CheckM2.")
    ap.add_argument("--fasta", help="Closed/candidate replicon FASTA (if not using --config).")
    ap.add_argument("--junctions-tsv", help="Junction manifest TSV.")
    ap.add_argument("--verification-tsv", help="Per-junction verification metrics TSV.")
    ap.add_argument("--depth-tsv", help="Windowed or per-base depth TSV.")
    ap.add_argument("--depth-anomalies-tsv", help="1kb depth anomalies TSV.")
    ap.add_argument("--long-paf", help="Long-read PAF aligned to the candidate replicon.")
    ap.add_argument("--gfa-before", help="Pre-closure GFA file.")
    ap.add_argument("--checkm2-tsv", help="CheckM2 comparison TSV.")
    ap.add_argument("--reader-packet", help="Optional JSON packet for the interactive base-pair & short-read mates viewer.")
    ap.add_argument("--title", default="Circular Genome Closure Report")
    ap.add_argument("--dataset-type", default="unspecified")
    ap.add_argument("--median-depth", type=float)
    ap.add_argument("--out", required=True, help="Output HTML file path.")
    args = ap.parse_args()

    if args.config:
        with open(args.config) as f:
            cfg = json.load(f)
    else:
        if not args.fasta:
            ap.error("Provide either --config or --fasta")
        cfg = {
            "title": args.title,
            "dataset_type": args.dataset_type,
            "fasta": args.fasta,
            "junctions_tsv": args.junctions_tsv,
            "verification_tsv": args.verification_tsv,
            "depth_tsv": args.depth_tsv,
            "depth_anomalies_tsv": args.depth_anomalies_tsv,
            "long_paf": args.long_paf,
            "gfa_before": args.gfa_before,
            "checkm2_tsv": args.checkm2_tsv,
            "reader_packet": args.reader_packet,
            "median_depth": args.median_depth,
        }
    build_html(cfg, args.out)


if __name__ == "__main__":
    main()

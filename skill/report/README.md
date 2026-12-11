# Circular Genome HTML Report Generator

Standalone, stdlib-only Python 3 report generator producing a single self-contained HTML file with inline SVG visual evidence for any single-genome, host+contaminant, or multi-genome circular assembly.

## Usage

### Option 1 — JSON config (recommended, full evidence cards + rejected alternatives)
```bash
python3 report/generate_report.py --config report_config.json --out closure_report.html
```

### Option 2 — Direct CLI flags (quick mode from TSVs)
```bash
python3 report/generate_report.py \
  --fasta candidate_circle.fna \
  --junctions-tsv junctions.tsv \
  --verification-tsv junction_verification.tsv \
  --depth-tsv windowed_depth.tsv \
  --depth-anomalies-tsv depth_anomalies_1kb.tsv \
  --long-paf longreads_vs_circle.paf \
  --gfa-before raw_assembly.gfa \
  --checkm2-tsv checkm2_comparison.tsv \
  --title "Strain X Circular Closure Report" \
  --dataset-type "host plus contaminant" \
  --out closure_report.html
```

## Strict Validation & Honest Closure Rules (`SCORING.md` Section D)

- **Multi-FASTA replicon isolation:** On any multi-sequence FASTA, every row in `junctions`, `depth_tsv`, `depth_anomalies_tsv`, and `verification_tsv` MUST carry a valid `replicon` (or `contig`/`seg`) ID present in the FASTA; missing or unknown IDs raise `ValueError`. Depth tracks, anomaly pins, verification metrics, and HTML anchors (`#j-<replicon>-<name>`) are strictly scoped per replicon.
- **Allowed enums:**
  - `replicons.<id>.topology`: `circular`, `linear`, `fragmented`, `unassessed`.
  - `junction.status`: `verified`, `unverified`, `graph_only`, `open`, `caveated`, `rejected`.
  - `replicons.<id>.full_cycle_attested` & `origin_wrap_verified`: strict JSON booleans (`true`/`false`); string values like `"false"` raise `ValueError`.
  - Duplicate active cycle-join IDs (`role == "cycle_join"`, `status != "rejected"`) on the same replicon raise `ValueError`.
- **Full-cycle promotion gate:** A replicon is labeled `Verified closed circular` **only** when `topology == "circular"`, `full_cycle_attested is True`, `expected_joins >= 1`, `len(active_cycle_joins) == expected_joins`, zero non-verified joins remain, `origin_wrap_verified is True`, and `N == 0`.
- **No fabricated depth trace:** When no windowed `depth_tsv` is supplied, the depth SVG renders per-junction depth points and anomaly pins only (never a synthetic flat line at `1.0x`).

## Unit Tests

```bash
python3 -m unittest discover -s report -p test_generate_report.py -v
```

## Required & Optional Visual Evidence Sections

1. **Honest Closure Status Banner** — Evaluates every replicon against the full-cycle promotion gate above; reports exact counts and per-replicon reasons whenever any replicon is a candidate circle, linear, fragmented, or unassessed.
2. **Before vs After Assembly Graph SVG** — Summarizes raw GFA segments, links, components, dead ends, and high-depth repeat hubs against the final replicon(s).
3. **Whole-Replicon Depth & GC% SVG** — Plots relative short-read depth (`0.45x–1.55x` normal band, `2.0x` collapsed-repeat threshold, anomaly pins) and windowed GC% with junction tick marks for each replicon.
4. **Per-Junction Pileup & Evidence Cards** — For every resolved join (plus the circular wrap-around origin): inline SVG long-read alignment track (`±2.5 kb` flanks, colored by full-span vs flanking MAPQ≥20 vs MAPQ<20, with red soft-clip markers ≥200 bp), short-read depth/clip metrics, chosen path, rejected alternative(s), and explicit open caveats.
5. **Completeness & Genetic Code Audit SVG** — Grouped bar chart comparing CheckM2 completeness & contamination across tested translation tables and negative controls whenever completeness lags a closed replicon.
6. **Provenance & Reproducibility Table** — Exact file paths, SHA256 hashes, polishing summary, and UTC timestamp.

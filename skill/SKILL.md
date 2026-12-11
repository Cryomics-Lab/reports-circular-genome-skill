---
name: circular-genome
description: >-
  Assembles single-genome or mixed microbial samples from short, long or hybrid
  reads, tests every proposed join in the assembly graph against individual
  molecules, decides per replicon whether a circle is supported, and writes a
  self-contained HTML evidence report. Use for local de novo assembly of an
  isolate or co-culture, for closing a draft into a circular replicon, for
  reviewing someone else's closure, or for a downsampling benchmark. Do not use
  to bin a complex metagenome, to annotate genes, to scaffold against a
  reference genome, or to assess quality without the reads.
---

# Circular genome assembly

## Overview

Takes reads and their provenance, builds an assembly graph, resolves the graph
into replicons join by join, and records for each join the evidence for it and
for its strongest alternative. Output is a FASTA, a coordinate ledger of every
segment and join, and an offline HTML report with a figure at every proposed or
rejected join. A replicon is called circular only when every join on it is
supported; otherwise it stays open and the report says why.

## Prerequisites

- Tools: SPAdes 3.15 or later (hybridSPAdes), Flye, minimap2, samtools,
  Python 3. Optional: Unicycler, Bandage, Polypolish, Pypolca. The container in
  `tests/Containerfile` provides SPAdes, Flye, minimap2 and samtools; run tools
  inside it rather than installing on the host.
- Inputs: paired short reads and/or long reads (HiFi or ONT), with sequencing
  technology, read filtering, and the BioProject or run accessions recorded.
- Resources: record available RAM, scratch space and threads before assembling.
  A bacterial hybrid assembly needed 10 threads and 22 GB in the benchmark.

## Core Rules

- **Never use the reference as an input.** A known genome may score the result
  after assembly. Keep it out of assembly, read selection and polishing when
  testing de novo recovery, and say so whenever two methods "agree".
- **Count molecules, not records.** Group records from one original molecule
  (for example one PacBio ZMW) and count PCR duplicates conservatively.
- **Label every join with its evidence class** (see Workflow step 3). Do not
  call a replicon circular while any join on it is unverified.
- **Keep the unresolved visible.** Report linear replicons, dead ends,
  unassigned components and alternative strain paths. Do not infer the number of
  genomes from contig count, N50 or total length; use **unknown** when there is
  no independent evidence.
- **Record provenance.** Save input hashes, exact commands, tool versions, raw
  assembler output (FASTA, GFA, logs) and the seed of any subsampling. Write
  results to files, not to the terminal.

## Quick Start

Run from the skill directory, with the reads in `READS/` (`R1.fq`, `R2.fq`,
`hifi.fq`) and an empty output directory `OUT/`:

```bash
# 1. Build the tools image
docker build -t circular-genome-eval:1210 -f tests/Containerfile tests
# A shell inside the image, reads read-only, skill and output mounted
docker run --rm -it --user "$(id -u):$(id -g)" \
  -v "$PWD/READS":/reads:ro -v "$PWD":/skill:ro -v "$PWD/OUT":/out \
  circular-genome-eval:1210 bash
# 2. Hybrid assembly (inside the container)
spades.py --only-assembler -1 /reads/R1.fq -2 /reads/R2.fq --pacbio /reads/hifi.fq \
  -t THREADS -m RAM_GB -o /out/asm
# 3. Summarise the graph: components, dead ends, reachable big-segment ends
python3 /skill/scripts/gfa_summary.py /out/asm/assembly_graph_with_scaffolds.gfa --big 20000 \
  > /out/graph_summary.txt
# 4. Write every graph segment to FASTA and map the long reads to it
awk '$1 == "S" {print ">" $2; print $3}' /out/asm/assembly_graph_with_scaffolds.gfa > /out/segments.fa
minimap2 -x map-hifi -c /out/segments.fa /reads/hifi.fq > /out/hifi_vs_segments.paf
```

For the benchmark, `tests/run_assembly.sh READ_DIRECTORY NEW_OUTPUT_DIRECTORY`
runs a fixed hybrid assembly and tests the longest contig's end-to-start join,
from the host.

## Utility Scripts

- `scripts/gfa_summary.py GRAPH.gfa [--big N]`: lists components, each
  segment's length, depth and linked ends, dead ends of big segments, and for
  each big-segment end the big-segment ends reachable through small segments,
  with the cheapest path. Use it to enumerate candidate joins before testing
  them.
- `report/generate_report.py`: builds the offline HTML evidence report. The
  minimal run is `python3 report/generate_report.py --fasta candidate.fa --out
  closure.html`; add `--junctions-tsv`, `--depth-tsv`, `--long-paf`,
  `--gfa-before` and `--checkm2-tsv` as the evidence becomes available, or pass
  them together with `--config` (see `report/README.md`). Run its tests with
  `python3 -m unittest discover -s report -p test_generate_report.py`.
- `tests/`: the container benchmark (downsampling, assembly, model trials and
  scoring); see `tests/README.md` and `tests/SCORING.md`.

## Workflow

### 1. Prepare independent inputs

Determine the unit of analysis: isolate, co-culture, enrichment or community,
and whether the genome count is known. One genome can carry several chromosomes
and plasmids. In mixed culture keep the original reads. If you separate them,
prefer **competitive mapping** to target plus contaminant, keeping each read where
its best hit is, over k-mer subtraction; record the anchored, shared and unmapped
counts, and keep the shared and unmapped pairs as named files rather than
discarding them. Measure a mapped
fraction against the set actually tested. Downsample both mates together with a
recorded seed.

### 2. Assemble

Choose a graph-producing assembler for the read types and community complexity:
a short-read graph for short reads alone, a long-read assembler when long-read
depth supports it, hybridSPAdes for accurate short reads with sparse long reads.
Save contigs, scaffolds, graph, logs and the exact invocation. Report gaps and
unresolved components even when N50 is high.

### 3. Test each join

Write every graph segment to FASTA and map long reads to all of them, keeping
supplementary alignments and, when judging uniqueness, secondary ones. For each
candidate join, check that alignments end near the claimed segment end in the
strand-correct direction (scale the tolerance to read length and library; 2 kb
was used for HiFi reads in the worked example); a read ending in an internal
repeat can imitate an end link. Compare alternative traversals, orientations and
repeat counts, and assign one evidence class:

| Class | Evidence | Join status |
|---|---|---|
| Spanning | One molecule crosses the join with unique sequence on both sides | supported |
| Tiled | Overlapping molecules cover the join, each pair sharing a diagnostic overlap (for example a junction-switch k-mer) | supported, tiled |
| Paired | Short-read pairs with both mates uniquely placed across a join shorter than the insert | supported, pairs |
| Graph only | The assembly graph links the ends, no read crosses | candidate |
| None | No link and no read | unverified |

A tile is weaker than a span because it depends on each overlap being unique;
say which overlaps carry it. A doubled-depth stretch can mark a collapsed repeat
copy; place it with anchored reads. Where repeat copy counts tie, keep the
ambiguity and state which allele the working sequence uses.

### 4. Check the proposed circle

Use a coordinate manifest of all segments and joins. Check the sequence
alphabet, full-length coverage and copy use. Map to a copy rotated by about half
the length to test the wrap-around; record the biological or conventional
origin separately and rotate only supported circles. Test both orientations of
invertible repeats. A molecule spanning a FASTA origin inside a contig validates
only that location. Check depth across the whole replicon with every primary
alignment and with uniquely placed reads separately: a dip only among unique
reads suggests multi-mapping, often a repeat; a dip that persists with all
reads counted is a finding to explain.

### 5. Polish with provenance

Keep the input FASTA and its checksum. Inside repeats, assign copy-specific
variants with long reads anchored outside the repeat and cross-check with short
reads. Lift junction coordinates across length-changing edits and retest the
changed sites. If marker completeness disagrees with the physical evidence,
investigate the gene-calling assumptions (for example a non-standard genetic
code) separately from the assembly.

### 6. Deliver the evidence

Write the HTML report beside the FASTA and the coordinate ledger. Include a
whole-replicon depth plot and, at every proposed or rejected join, a read
pile-up that shows mismatches, clipping and alternative placements. Pair each
choice with its strongest alternative and the observation that separates them.
Embed figures so the file opens offline. Give one summary row per replicon or
unassigned component, including any uncertainty about host, copy count or
topology.

## Interpreting sparse or negative evidence

Sparse depth can give zero spanning reads across a genuine join. Zero direct
spans alone does not reject a join, and does not undo diagnostic tiled or paired
support: such a join keeps its class from the table above. A join with none of
that support is a candidate or unverified; keep both a continuation into another
fragment and a genuine join with insufficient coverage open. A test at one site cannot establish whole-sample topology.

## Model comparisons

Fix the input hashes, tool menu and scoring sheet (`tests/SCORING.md`) before
running trials. Keep the known genome and other models' answers hidden during
each trial. Record which commands the model chose, which ran, and what the
measured output supports. Score each run from its own output, by a different
reviewer from the one who ran it.

## Common Mistakes

- **K-mer subtraction of a contaminant.** Removing every read that shares a
  k-mer with the contaminant strips the target's conserved regions, rRNA above
  all. Use competitive mapping.
- **An incomplete contaminant reference.** A missing locus lets its reads pass
  as target and assemble into a false contig. Use the most complete reference
  available.
- **A single chimeric molecule.** In low-input libraries one read joining
  segments the graph does not link may be a chimera. Require graph consistency
  or a second molecule.
- **End links by strand alone.** Strand does not say which end a read used;
  check coordinates against the segment end.
- **Non-independent "agreement".** A run given a draft as trusted contigs, or
  reads selected against an assembly, is not independent of it.
- **Read normalisation.** It can remove low-coverage, GC-extreme stretches and
  open false dead ends; keep an unnormalised run to compare.

## References

- Antipov D et al. (2016) hybridSPAdes. Bioinformatics.
  https://doi.org/10.1093/bioinformatics/btv688
- Li H (2018) Minimap2. Bioinformatics. https://doi.org/10.1093/bioinformatics/bty191
- Wick RR et al. (2017) Unicycler. PLOS Comput Biol.
  https://doi.org/10.1371/journal.pcbi.1005595
- Wick RR et al. (2015) Bandage. Bioinformatics. https://doi.org/10.1093/bioinformatics/btv383
- Wick RR et al. (2022) Polypolish. PLOS Comput Biol.
  https://doi.org/10.1371/journal.pcbi.1009802
- Bouras G et al. (2024) Short-read polishing of ONT assemblies (Pypolca).
  Microbial Genomics. https://doi.org/10.1099/mgen.0.001254

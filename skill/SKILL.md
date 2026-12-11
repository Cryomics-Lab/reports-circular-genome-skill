---
name: circular-genome
description: >-
  Closes a bacterial or archaeal genome from an assembly graph (GFA) and the
  raw reads: reads the graph, names the shape at every open join, tests each
  candidate join against individual molecules, resolves repeats and dead ends,
  builds and checks the circular sequence, and writes a self-contained HTML
  evidence report. Use when you have a GFA from an isolate or co-culture
  assembly plus the reads behind it and want circular replicons, or to review
  someone else's closure. Do not use to assemble from scratch, to bin a complex
  metagenome, to annotate genes, or to scaffold against a reference genome.
---

# Circular genome closure

## Overview

Starts from an assembly graph and the reads that built it. The graph already
holds the sequence; closure is the problem of choosing, at every place where the
graph branches or stops, which way the chromosome goes, and showing the reads
that say so. Output: one sequence per replicon, a ledger of every segment and
junction with coordinates, and an offline HTML report giving the evidence for
each join and for its strongest alternative. A replicon is called circular only
when every join on it is supported.

## Prerequisites

- Inputs: a GFA 1 assembly graph (SPAdes, Unicycler, Flye or similar) and the
  long reads (HiFi or ONT) and/or paired short reads used to build it. For a
  co-culture, the other organism's genome or contigs help separate components
  but are not required.
- Tools: minimap2, samtools, Python 3. Optional: Bandage to draw the graph.
  `tests/Containerfile` builds an image with these; run them inside it rather
  than installing on the host. Assembling from raw reads is out of scope; for a
  starting graph see `tests/README.md`.

## Core Rules

- **The graph proposes; reads decide.** A graph link, or two dead ends being the
  only ones left, makes a join a candidate, not a supported join.
- **Count molecules, not alignments.** Group records from one original molecule
  (one PacBio ZMW, one read split into supplementary pieces) and treat PCR
  duplicates as one.
- **Every join gets an evidence class** (step 5). A replicon with any join that
  is only a candidate stays open, or is reported as a candidate circle.
- **Keep alternatives.** Where two traversals, orientations or repeat counts fit
  equally, keep both, name the working one, and say so.
- **Never use a reference genome to decide a join.** It may score the result
  afterwards.
- **Write results to files**, and record input hashes, commands and versions.

## Quick Start

Run the block as a script so it stops at the first error. Run only the mapping
lines for the read libraries you have.

```bash
set -eo pipefail
# Graph overview: components, depth, dead ends, ends reachable through repeats
python3 scripts/gfa_summary.py graph.gfa --big 20000 > graph_summary.txt
# Every segment as FASTA, short ones included: repeats live there.
# Stop here if any S line holds "*" instead of sequence (some Flye graphs):
# use the assembler's own segment FASTA instead, or do not go on.
awk '$1 == "S" && $3 == "*" {n++} END {if (n) {print n " segments without sequence" > "/dev/stderr"; exit 1}}' graph.gfa
awk '$1 == "S" {print ">" $2; print $3}' graph.gfa > segments.fa
# Long reads against all segments, keeping supplementary and secondary hits
minimap2 -x map-hifi -c -N 20 segments.fa long.fq.gz > long_vs_segments.paf
# Short read pairs against all segments, for depth and short joins
minimap2 -ax sr --secondary=yes -N 20 segments.fa R1.fq.gz R2.fq.gz | samtools sort -o sr.bam
samtools index sr.bam
```

Use `-x map-ont` for nanopore reads.

## Utility Scripts

- `scripts/gfa_summary.py GRAPH.gfa [--big N]`: components with segment count and
  length; each segment's length, depth and linked ends; dead ends of big
  segments; and, for each big-segment end, the big-segment ends reachable through
  small segments, with the cheapest path. Ends are written `5R`, `9L`; "5R ->
  9L" means leaving segment 5 by its right end arrives at the left end of 9. It
  reports one cheapest path per pair and ignores link overlaps, so read the `L`
  lines for other paths between the same ends.
- `report/generate_report.py`: builds the offline HTML evidence report. Minimal
  run: `python3 report/generate_report.py --fasta candidate.fa --out
  closure.html`; add `--junctions-tsv`, `--depth-tsv`, `--long-paf`,
  `--gfa-before` and `--checkm2-tsv` as the evidence becomes available (see
  `report/README.md`). Tests: `python3 -m unittest discover -s report -p
  test_generate_report.py`.
- `tests/`: a container benchmark on downsampled reads, with model trials and a
  scoring sheet (`tests/README.md`, `tests/SCORING.md`).

Numbers in the examples below come from one worked genome (1-FT3.2, a 7.7 Mb
hybrid assembly). They are settings that worked there, not rules.

## Workflow

### 1. Read the graph before mapping anything

A contig FASTA hides what the assembler knew; the graph shows which ends it
connected, through what, and where it gave up. Run `gfa_summary.py` and draw the
graph in Bandage. One component with a few small knots is close to closed;
hundreds of components need more data or another assembler, not junction work.
In a co-culture, assign components to organisms by depth, GC and, if needed, by
mapping reads competitively to both genomes, and keep any you cannot assign. Do
not assume a component is one replicon.

Per component, write down: the big segments and their total length against the
expected genome size; the dead ends and whether their number is odd; and every
small segment at about 2× depth or with more than one link on a side. Copy
numbers read from depth are hypotheses until diagnostic reads separate the
alternatives. Choose
`--big` above the longest repeat you expect. Read graph depth as "about one
copy", "about two", "more": it follows the assembler's own normalisation and is
unreliable where reads were removed or shared with another genome, such as rRNA
after separating a co-culture.

### 2. Name the shape at each open join

Most open joins are one of a few shapes, and the shape says which reads to look
for:

- **Simple bubble.** Two big ends joined through small segments with no other
  exit. The neighbours are fixed. Two parallel branches at about half depth each
  suggest two variants, two copies that differ or two strains, until reads that
  carry one variant or the other show which.
- **Tandem direct repeat.** A chain of small segments between two big ends plus
  one segment linking the end of the chain back to its start: unit, spacer,
  unit. Small bubbles inside the unit are probably the differences between copies,
  each branch then used once; confirm with reads that carry one branch from a
  unique flank. Reads must settle which variant belongs to which copy, and
  whether there are more than two copies; one long read across a whole copy sets
  the phase. (Worked example: a 0.9 kb unit, a 1,254 bp spacer and a 6 bp bubble;
  three long reads phased it.)
- **Inverted repeat around a segment.** One 2× segment linked to both ends of the
  same big segment and to two other big ends. The middle segment's place is
  fixed; only its orientation is open, and both orientations may exist in the
  culture. Look for reads supporting each, anchored outside both copies. (Worked
  example: a 52 kb segment between 959 bp inverted copies; one long read set the
  orientation and a minor isomer stayed open.)
- **Repeat node short of a partner.** A 2× segment whose links account for fewer
  than two passes on one side. The missing pass is where a dead end belongs;
  search the reads overhanging each dead end for that node. (Worked example: a
  1,556 bp node at depth 1.98 with one left link; a long read ran from a dead end
  into it.)
- **Collapsed repeat inside a big segment.** Invisible in the links: a stretch at
  twice the depth inside a big segment, while elsewhere two ends cannot connect.
  A plausible explanation is that the second copy belongs between them; find
  the 2× stretch with windowed short-read depth on the contigs, then test that
  placement with reads anchored on both sides. (Worked example: 2.63 kb and 6.75 kb blocks at 2× explained two
  joins the links could not.)
- **Hub.** Several big ends meeting through shared small segments, usually rRNA
  operons or insertion sequences. The graph permits many pairings; list them and
  resolve each with reads, not by depth or the shortest path.
- **Lone dead end.** Coverage ran out (GC-extreme or low-complexity sequence;
  check whether filtering or normalisation removed it), the partner is another
  dead end with a short unassembled gap, or the replicon is linear. An odd number
  of dead ends means at least one joins a repeat node, or a segment is missing.

### 3. Write the question for each join

Before looking at reads, write one row per open join: the two ends, the shape,
the alternatives the graph allows, and the observation that would separate them
(a read spanning both unique flanks; a read from a unique flank into a specific
variant; read pairs with one mate in each flank; depth returning to 1× after the
repeat). This list is the start of the junction ledger. Count the circular orders
the graph allows; if there is only one, the reads only need to confirm it.

### 4. Map the reads to the segments

Map to all segments with secondary and supplementary alignments kept: competing
placements show that a locus is repeated. For each long read, record its ordered
segment hits with read coordinates, segment coordinates, strand and mapping
quality. A read that moves from one segment to another in order along the read
is a link observation.

### 5. Test each join

Keep only link observations whose alignments end near the claimed segment ends in
the strand-correct direction. Scale the tolerance to read length and library; 2
kb worked for HiFi in the worked example. A read that ends in an internal copy of
a repeat can look like an end link, and strand alone does not say which end was
used. Then assign one class:

| Class | Evidence | Join status |
|---|---|---|
| Spanning | One molecule crosses the join with unique sequence on both sides (about 1 kb or more) | supported |
| Tiled | Overlapping molecules cover the join, each pair sharing a diagnostic overlap | supported, tiled |
| Paired | Short-read pairs with both mates uniquely placed across a join shorter than the insert | supported, pairs |
| Graph only | The graph links the ends, no read crosses | candidate |
| None | No link and no read | unverified |

Two spanning molecules are much stronger than one; after that, more reads add
little against a shared systematic error. A single molecule joining segments the
graph does not link may be a chimera, especially in low-input libraries: require
graph consistency or a second molecule. Record for each join its strongest
alternative and the observation that rules it out.

### 6. Repeats longer than the reads

When no read spans a repeat, take a unique 40–50 bp sequence across each
candidate switch point (repeat into unique flank) and search the raw reads for it
on both strands. Molecules carrying it anchor one side. Chain overlapping
molecules through the repeat and accept the chain only where neighbouring
molecules share a diagnostic overlap, a variant that tells the copies apart.
Record the result as a tile. If no read spans a whole tandem array, report its
unit count as provisional.

### 7. Dead ends

For each dead end, count reads that align within about 200 bp of the end and
carry at least 300 bp beyond it, then look where the overhang goes: into another
dead end (a candidate pair); into a multi-copy repeat at low mapping quality in
several places (the end joins a hub, not a tip); or nowhere (no long-read
evidence: check short-read depth there, since a GC-extreme or homopolymer stretch
can leave a gap of a few bases that read pairs bridge). Pairing the last dead ends
because they are the only ones left is a prior that depends on every other join
being right; do not count it as evidence.

### 8. Choose the path

List every circular order consistent with the evidence. Prefer the one with the
fewest joins below "supported"; if more than one remains, report all of them and
name the working one. Do not choose by total length or by agreement with a
reference.

### 9. Build the circle and check it

Before writing any sequence, check that every segment on the path has sequence
(no `*`) and that every link overlap is a plain match (`NM` or `0M`); resolve
anything else first. Concatenate segments in the chosen order and orientation,
removing the overlap given in each GFA link (`L` lines carry it as a CIGAR:
`55M` in a SPAdes graph, `0M` in a Unicycler graph). Remove the overlap of the
closing link, last segment back to the first, exactly once, so the circle is
not lengthened or shortened at its seam. Write a manifest of every segment and junction with
its circle coordinates. Remap all reads to the circle and check:

- spans and clipped-read pile-ups at every junction; many reads clipped at the
  same base mark a wrong join;
- depth along the whole circle with every primary alignment and with uniquely
  placed reads separately: a dip only among unique reads suggests multi-mapping,
  a dip with all reads counted is a finding to explain;
- the file origin: map to a copy rotated by about half its length so reads cross
  the original base 1. A read across a FASTA origin that lies inside a segment
  checks only that point, not the closure.

Rotate a supported circle to dnaA if that is the convention, and record the
origin chosen.

### 10. Polish the junctions and report

Polish with short and long reads, keeping the pre-polish FASTA and checksum.
Inside repeats, assign copy-specific variants only with long reads anchored
outside the repeat. Lift junction coordinates across length-changing edits and
retest the changed sites. Then write the HTML report beside the FASTA and the
manifest: a whole-circle depth plot; at every junction a read pile-up showing
mismatches, clipping and alternative placements; the class and rejected
alternative for each join; and one row per replicon or unassigned component,
with any uncertainty about copy number, orientation or topology. Say plainly
which replicons closed and which did not.

## What the graph cannot tell you

- A link is the assembler's inference from k-mers: a reason to look, recorded as
  "graph only" until a read supports it.
- Two assemblers agreeing on a join from the same reads is one observation.
- The shortest path through a hub is not more likely than a longer one.
- Depth near 2× flags a region for inspection; it does not give the copy count.
- Zero spanning reads at low depth does not reject a join, and does not undo
  tiled or paired support. A result at one junction says nothing about the rest
  of the sample.

## Common Mistakes

- **End links by strand only.** Check alignment coordinates against the segment
  end; an internal repeat hit is not an end link.
- **Counting subreads or PCR copies as separate molecules.** One ZMW, one
  molecule.
- **Trusting one chimeric read.** A lone molecule that contradicts the graph needs
  a second one.
- **Forgetting the link overlap** when stitching segments, which duplicates up to
  the assembler's k-mer length at every junction.
- **Treating the last dead-end pairing as proven.** It is conditional on the
  other joins.
- **Missing an inversion.** Between inverted repeats the two orientations give
  different sequences that can have the same depth everywhere.
- **Checking a sequence against reads selected with it.** Reads chosen by mapping
  to an assembly are not independent of that assembly.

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

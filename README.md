# Closing a 7.7 Mb myxobacterial chromosome: per-join evidence and a reusable agent skill

Material behind the cryomics.org report at https://cryomics.org/reports/circular-genome-skill/ (draft).

Strain 1-FT3.2, a predatory Polyangiaceae bacterium, was sequenced in a mixed culture with its prey,
*Mucilaginibacter cryoferens*, at about 250x short-read and 3.6x long-read depth. The assembly graph left 13
large pieces. They were joined into one candidate circular chromosome of 7,683,220 bp, and the evidence for each
of the 13 joins was recorded. The procedure is written down as a skill that an AI agent can follow.

The chromosome is a candidate, not a finished reference. The open items are listed in the report: the repeat
copy number at join 11, the variants inside two expanded repeats, a 35 bp spot at join 7, the far side of the
ribosomal RNA operon at join 5, and the orientation of a 52 kb segment.

## What is here

| Path | What it is |
|---|---|
| `skill/SKILL.md` | The circular-genome skill: the instructions an agent loads to close a genome, starting from an assembly graph (GFA) and the raw reads. |
| `skill/scripts/gfa_summary.py` | Summarises an assembly graph: components, links at each segment end, dead ends, what each large segment reaches. |
| `skill/report/` | The evidence-report generator, its reader view and unit tests (`python3 -m unittest discover -p "test_*.py"` from that folder). |
| `skill/tests/` | The container recipe, downsampling and scoring material used to test the skill on small models. |
| `scripts/thumb.py` | Draws the report's listing figure from `report/data/` (written for the site repository's layout). |
| `evidence/full-evidence-report.html` | The detailed evidence report (30 MB, self-contained HTML): the graph and the individual reads at every join. Download it and open it in a browser. |
| `results/1-FT3.2_candidate_circle.fasta.gz` | The candidate chromosome: one record, 7,683,220 bp, starting at *dnaA*. |
| `results/1-FT3.2_candidate_circle.junctions.tsv` | Coordinates of every large piece and join in that sequence. |
| `results/join_confidence_consensus.tsv` | Estimated log10 odds that each join's order (A) and sequence (B) are correct, from two AI tools of different model families, with the lower value of each pair. |
| `report/` | A copy of the report folder as built for cryomics.org. |

## Data

Reads: NCBI BioProject PRJNA1337162 (PacBio HiFi run SRR37974964; AVITI run SRR35705333). The candidate
chromosome is not deposited in a sequence archive.

## Where the numbers in the report come from

`report/data/join_confidence.csv` is `results/join_confidence_consensus.tsv` with plain-language columns added
(what each join crosses, what is still open). Read counts, depths and polishing figures in the report are taken
from the evidence report in `evidence/`.

## How this was made

AI tools ran the read separation, assembly, join testing and polishing, wrote the evidence report and the
skill, and drafted the text: Claude Fable 5.2, Claude Opus 5.5, OpenAI GPT-6.2 Astra via Codex, and Gemini 4
Neon (High) via Antigravity CLI. The report has not yet been reviewed by a person.

## Licence

MIT (see `LICENSE`).

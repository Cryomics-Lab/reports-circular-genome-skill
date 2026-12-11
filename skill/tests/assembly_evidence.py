"""Summarize the assembly and examine the proposed end-to-start join of its longest contig."""
import argparse
import collections
import json
import re
import subprocess
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("assembly", type=Path)
parser.add_argument("long_reads", type=Path)
parser.add_argument("out", type=Path)
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)
records = {}
name = None
with args.assembly.open() as handle:
    for line in handle:
        if line.startswith(">"):
            name = line[1:].split()[0]
            records[name] = []
        else:
            records[name].append(line.strip())
records = {name: "".join(lines) for name, lines in records.items()}
name = max(records, key=lambda key: len(records[key]))
sizes = sorted(map(len, records.values()), reverse=True)
total = sum(sizes)
running = 0
for n50 in sizes:
    running += n50
    if running * 2 >= total:
        break
# Rotating the candidate puts the proposed join inside one mapping target.
# Other contigs compete for placements at repeated ends.
longest = records[name]
half = len(longest) // 2
join = len(longest) - half
reference = args.out / "rotation.fna"
with reference.open("w") as handle:
    for key, seq in records.items():
        if key == name:
            seq = seq[half:] + seq[:half]
        print(">" + key, seq, sep="\n", file=handle)
paf = args.out / "rotation.paf"
command = ["minimap2", "-x", "map-hifi", "-t", "4", "-c", str(reference), str(args.long_reads)]
with paf.open("w") as output:
    subprocess.run(command, stdout=output, check=True)
tracks = []
witnesses = set()
with paf.open() as handle:
    for line in handle:
        fields = line.rstrip().split("\t")
        if fields[5] != name:
            continue
        start, end, quality = map(int, (fields[7], fields[8], fields[11]))
        if start > join + 2000 or end < join - 2000:
            continue
        tags = {tag[:2]: tag[5:] for tag in fields[12:]}
        # Require contiguous aligned sequence on both sides. M includes mismatches.
        pos = start
        supported = False
        for count, op in re.findall(r"(\d+)([MIDNSHP=X])", tags["cg"]):
            count = int(count)
            if op in "M=X" and pos <= join - 100 and pos + count >= join + 100:
                supported = True
            if op in "MDN=X":
                pos += count
        supported = supported and quality >= 20 and tags.get("tp") == "P"
        if supported:
            witnesses.add(fields[0])
        tracks.append([fields[0], start-join, end-join, quality, supported])
summary = dict(contigs=len(sizes), total_bp=total, n50_bp=n50, largest_bp=sizes[0],
               total_ge_1000=sum(n for n in sizes if n>=1000), contigs_ge_1000=sum(n>=1000 for n in sizes),
               largest_id=name, top_lengths=sizes[:12], junction_spanning_read_names=len(witnesses),
               local_tracks=tracks, input=str(args.assembly), mapping_command=command)
(args.out / "evidence.json").write_text(json.dumps(summary, indent=2))
(args.out / "junctions.tsv").write_text("contig\tproposal\tspanning_read_names\tdecision\n"
    + f"{name}\tend-to-start\t{len(witnesses)}\tclosure unverified\n")

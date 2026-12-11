"""Recover reported secondary sites for the primary short-read pairs in an offline packet."""
import argparse
import hashlib
import json
import re
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path


def original_sequence(read):
    seq = read["seq"]
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1] if read["flag"] & 16 else seq


def supplement(sites, reference, mapper, directory):
    mates = defaultdict(list)
    for site in sites:
        for pair in site["pairs"]:
            for read in pair["mates"]:
                mates[read["id"], 1 if read["flag"] & 64 else 2].append(read)
    files = [directory / f"mates{i}.fa" for i in (1, 2)]
    names = sorted({name for name, _ in mates})
    for i, file in enumerate(files, 1):
        with file.open("w") as out:
            for name in names:
                out.write(f">{name}\n{original_sequence(mates[name, i][0])}\n")
    sam = directory / "placements.sam"
    with sam.open("w") as out:
        subprocess.run([mapper, "-ax", "sr", "--secondary=yes", "-N", "5",
                        str(reference), *map(str, files)], stdout=out, check=True)
    placements = defaultdict(list)
    with sam.open() as handle:
        for line in handle:
            if line.startswith("@"):
                continue
            f = line.rstrip().split("\t")
            flag = int(f[1])
            if flag & (4 | 2048):
                continue
            key = (f[0], 1 if flag & 64 else 2)
            start = int(f[3]) - 1
            score = next(int(t[5:]) for t in f[11:] if t.startswith("AS:i:"))
            span = sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5]) if op in "MDN=X")
            placements[key].append(dict(ref=f[2], s=start, e=start+span, cigar=f[5],
                                        flag=flag, score=score))
    ref = sites[0]["replicon"]
    unmatched = 0
    for key, reads in mates.items():
        for read in reads:
            def same_site(hit):
                return (hit["ref"], hit["s"], hit["flag"] & 16, hit["cigar"]) == (
                    ref, read["s"], read["flag"] & 16, read["cigar"])
            matches = [hit for hit in placements[key] if same_site(hit)]
            if not matches:
                unmatched += 1
                continue
            read["score"] = matches[0]["score"]
            read["alternatives"] = sorted((hit for hit in placements[key] if not same_site(hit)),
                                          key=lambda a: -a["score"])
    print(f"{len(mates)} distinct mates; original placement unreproduced for {unmatched} displayed entries")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("packet", "reference", "rotated_reference", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--mapper", default="minimap2")
    args = p.parse_args()
    packet = json.loads(args.packet.read_text())
    for rotated, reference in ((False, args.reference), (True, args.rotated_reference)):
        sites = [s for s in packet["sites"] if bool(s.get("origin_rotation")) == rotated]
        if not sites:
            continue
        expected = sites[0]["mapping_sha256"] if rotated else packet["mapping_sha256"]
        if hashlib.sha256(reference.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Reference checksum mismatch: {reference}")
        with tempfile.TemporaryDirectory() as tmp:
            supplement(sites, reference, args.mapper, Path(tmp))
    args.output.write_text(json.dumps(packet, separators=(",", ":")))


if __name__ == "__main__":
    main()

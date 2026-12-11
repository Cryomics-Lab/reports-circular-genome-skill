"""Build a compact offline alignment packet for the displayed junctions.

Short-read input is name-grouped SAM with both primary mates present. Coordinates
are zero-based, half-open internally. Reference and SAM must use the same FASTA.
"""
import argparse
import collections
import gzip
import hashlib
import itertools
import json
import re
from pathlib import Path


def alignments(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("@"):
                continue
            f = line.rstrip().split("\t")
            flag = int(f[1])
            if flag & (4 | 256 | 2048) or f[9] == "*":
                continue
            start = int(f[3]) - 1
            length = sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", f[5]) if op in "MDN=X")
            yield f[2], {"id": f[0], "s": start, "e": start+length, "q": int(f[4]),
                         "flag": flag, "cigar": f[5], "seq": f[9], "tlen": int(f[8])}


def stable_id(name):
    return hashlib.sha256(name.encode()).hexdigest()


def sequences(path):
    result = {}
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            key = line[1:].split()[0]
            if key in result:
                raise ValueError(f"Duplicate FASTA record: {key}")
            result[key] = []
        else:
            result[key].append(line.strip())
    return {key:"".join(parts).upper() for key,parts in result.items()}


def collect(sites, short_sam, long_sam, highlights, flank=300):
    for ref, read in alignments(long_sam):
        for j in sites:
            if ref == j["replicon"] and read["s"] < j["end"]+flank and read["e"] > j["start"]-flank:
                j["reads"].append(read)
    for _, group in itertools.groupby(alignments(short_sam), key=lambda x:x[1]["id"]):
        rec = list(group)
        if len(rec)!=2 or rec[0][0]!=rec[1][0]:
            continue
        a,b=sorted((r for _,r in rec),key=lambda r:r["s"])
        for j in sites:
            if rec[0][0]!=j["replicon"]:
                continue
            bounds=(j["start"],j["end"])
            if not any(r["s"]<p+flank and r["e"]>p-flank for p in bounds for r in (a,b)):
                continue
            cited = a["id"] in highlights.get(j["name"], ())
            if not a["flag"] & 2 or not b["flag"] & 2:
                kind="discordant"
            elif min(a["q"],b["q"])<20:
                kind="ambiguous"
            elif a["s"] < bounds[0] and b["e"] > bounds[1]:
                kind="across both boundaries"
            elif any(a["s"] < p < b["e"] for p in bounds):
                kind="across one boundary"
            else:
                kind="nearby"
            j["counts"][kind]+=1
            j["pairs"].append({"mates":[a,b],"kind":kind,"cited":cited})
    for j in sites:
        all_reads = j["reads"]
        j["long_total"] = len(all_reads)
        j["reads"] = sorted(all_reads,key=lambda r:(-(r["s"]<j["start"] and r["e"]>j["end"]),-r["q"],stable_id(r["id"])))
        j["pairs"].sort(key=lambda pair: (
            not pair["cited"], pair["kind"] != "discordant",
            pair["mates"][0]["s"], pair["mates"][0]["id"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ("config", "short_sam", "long_sam", "out"):
        ap.add_argument(arg, type=Path)
    ap.add_argument("--mapping-fasta", required=True, type=Path, help="Exact FASTA passed to the aligner, including decoys")
    ap.add_argument("--highlight", type=Path, help="JSON mapping junction names to previously cited read names")
    ap.add_argument("--origin-rotation", type=int, help="Bases moved from the start to the end for origin mapping")
    for arg in ("origin-mapping-fasta", "origin-short-sam", "origin-long-sam"):
        ap.add_argument("--" + arg, type=Path)
    args = ap.parse_args()
    rotation_args = (args.origin_rotation, args.origin_mapping_fasta, args.origin_short_sam, args.origin_long_sam)
    if any(arg is not None for arg in rotation_args) and not all(rotation_args):
        ap.error("provide the rotation offset, rotated FASTA and both rotated SAM inputs together")
    cfg = json.loads(args.config.read_text())
    fasta = Path(cfg["fasta"])
    refs = sequences(fasta)
    mapped = sequences(args.mapping_fasta)
    for key, seq in refs.items():
        if mapped.get(key) != seq:
            raise ValueError(f"Reference sequence or coordinate origin mismatch: {key}")
    highlights = json.loads(args.highlight.read_text()) if args.highlight else {}
    sites = [{**{k:j[k] for k in ("name","replicon","start","end","status")},
              "reads":[], "pairs":[], "counts":collections.Counter()} for j in cfg["junctions"]]
    origins = [j for j in sites if j["start"] == 0 and j["name"].startswith("WRAP")]
    if all(rotation_args):
        if len(origins) != 1:
            ap.error("rotated alignments require exactly one origin junction")
        origin = origins[0]
        key = origin["replicon"]
        seq = refs[key]
        offset = args.origin_rotation
        if not 0 < offset < len(seq) or origin["end"] >= offset:
            ap.error("rotation cut must be beyond the origin interval and within the replicon")
        expected = {**mapped, key: seq[offset:] + seq[:offset]}
        if sequences(args.origin_mapping_fasta) != expected:
            ap.error("origin mapping reference or decoys differ from the specified rotation")
        shift = len(seq) - offset
        origin["start"] += shift
        origin["end"] += shift
        collect([origin], args.origin_short_sam, args.origin_long_sam, highlights, flank=1200)
        origin["start"] -= shift
        origin["end"] -= shift
        origin["origin_rotation"] = offset
        origin["mapping_sha256"] = hashlib.sha256(args.origin_mapping_fasta.read_bytes()).hexdigest()
        ordinary = [j for j in sites if j is not origin]
    else:
        ordinary = sites
    collect(ordinary, args.short_sam, args.long_sam, highlights)
    packet={"sha256":hashlib.sha256(fasta.read_bytes()).hexdigest(),
            "mapping_sha256":hashlib.sha256(args.mapping_fasta.read_bytes()).hexdigest(),
            "sites":sites,"reference":refs}
    args.out.write_text(json.dumps(packet,separators=(",",":")))


if __name__=="__main__":
    main()

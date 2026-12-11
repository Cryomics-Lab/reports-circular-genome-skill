"""Sample complete FASTQ pairs and long reads reproducibly into a new directory."""
import argparse
import gzip
import json
import random
from pathlib import Path

def records(handle):
    while header := handle.readline():
        seq, plus, qual = (handle.readline() for _ in range(3))
        if not header.startswith(b"@") or not plus.startswith(b"+") or not seq.strip() or len(seq.strip()) != len(qual.strip()):
            raise ValueError("Invalid FASTQ record")
        yield header, seq, plus, qual

def identifier(record):
    return record[0].split()[0].removesuffix(b"/1").removesuffix(b"/2")

def opener(path):
    return gzip.open(path, "rb") if path.suffix == ".gz" else path.open("rb")

parser = argparse.ArgumentParser()
for arg in ("r1", "r2", "long", "out"):
    parser.add_argument(arg, type=Path)
parser.add_argument("--pair-fraction", type=float, default=0.2)
parser.add_argument("--long-fraction", type=float, default=0.8)
parser.add_argument("--seed", type=int, default=183)
args = parser.parse_args()
if any(not 0 <= fraction <= 1 for fraction in (args.pair_fraction, args.long_fraction)):
    parser.error("fractions must be in [0, 1]")
args.out.mkdir(exist_ok=False, parents=True)
source_pairs = pairs = short_bp = long_n = long_bp = 0
rng = random.Random(args.seed)
with opener(args.r1) as a, opener(args.r2) as b, (args.out/"R1.fq").open("wb") as c, (args.out/"R2.fq").open("wb") as d:
    for x, y in zip(records(a), records(b), strict=True):
        if identifier(x) != identifier(y):
            raise ValueError("Mate identifiers disagree")
        source_pairs += 1
        if rng.random() < args.pair_fraction:
            c.writelines(x)
            d.writelines(y)
            pairs += 1
            short_bp += len(x[1].strip()) + len(y[1].strip())
rng = random.Random(args.seed + 1)
with opener(args.long) as a, (args.out/"hifi.fq").open("wb") as b:
    for record in records(a):
        if rng.random() < args.long_fraction:
            b.writelines(record)
            long_n += 1
            long_bp += len(record[1].strip())
(args.out/"sample.json").write_text(json.dumps(dict(source_pairs=source_pairs, pairs=pairs, short_bp=short_bp, long_n=long_n, long_bp=long_bp))+"\n")

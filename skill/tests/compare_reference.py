"""Compute the union of reference intervals in primary assembly alignments."""
import json
import sys
from collections import defaultdict
lengths = {}
intervals = defaultdict(list)
for line in sys.stdin:
    cols = line.rstrip("\n").split("\t")
    if "tp:A:P" not in cols[12:]:
        continue
    target = cols[5]
    lengths[target] = int(cols[6])
    intervals[target].append((int(cols[7]), int(cols[8])))
rows = []
for name, ranges in intervals.items():
    right = covered = 0
    for start, finish in sorted(ranges):
        covered += max(0, finish - max(right, start))
        right = max(right, finish)
    rows.append(dict(reference=name, length=lengths[name], interval_union_bp=covered,
                     interval_breadth=covered/lengths[name]))
print(json.dumps(rows, indent=2))

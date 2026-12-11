"""Apply the span predicate to unchanged interior sites of the same rotated target."""
import json
import re
import sys
from pathlib import Path

folder = Path(sys.argv[1])
e = json.loads((folder/"evidence.json").read_text())
sites = {e["largest_bp"]*n//10: set() for n in (1,2,3,4,6,7,8,9)}
for line in (folder/"rotation.paf").open():
    f = line.rstrip().split("\t")
    if f[5] != e["largest_id"] or int(f[11]) < 20 or "tp:A:P" not in f[12:]:
        continue
    cg = next(tag[5:] for tag in f[12:] if tag.startswith("cg:Z:"))
    pos = int(f[7])
    for count, op in re.findall(r"(\d+)([MIDNSHP=X])", cg):
        count = int(count)
        if op in "M=X":
            for s in sites:
                if pos <= s-100 and pos+count >= s+100:
                    sites[s].add(f[0])
        if op in "MDN=X":
            pos += count
print(json.dumps({s:len(reads) for s,reads in sites.items()}, indent=2))

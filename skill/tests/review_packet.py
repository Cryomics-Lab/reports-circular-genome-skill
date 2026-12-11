"""Turn measured output into the same blinded second-round prompt for each model."""
import json
import sys
from pathlib import Path
evidence = json.loads(Path(sys.argv[1]).read_text())
evidence.pop("mapping_command")
tracks = evidence.pop("local_tracks")
evidence["end_region_alignments"] = len(tracks)
print("The hybrid baseline completed. Here are its observed results.")
print(json.dumps(evidence))
print("N50 and total_bp include all emitted contigs. The tested join connects the ends of the longest contig. A counted read requires a primary alignment with MAPQ >=20 and a contiguous aligned block extending at least 100 bp onto both flanks in the rotated contig, with other contigs present as competitors. No other join has been examined. Give the decision for this join, whole-sample closure status, and strongest alternative explanation. What can be inferred about genome count? Limit your report to 130 words. Do not invent observations.")

#!/usr/bin/env bash
# Build the tools image first. Input files are R1.fq, R2.fq, and hifi.fq.
set -euo pipefail
if [[ $# != 2 ]]; then
  echo "Usage: run_assembly.sh READ_DIRECTORY NEW_OUTPUT_DIRECTORY" >&2
  exit 2
fi
reads=$(realpath "$1")
mkdir "$2"
work=$(realpath "$2")
tests=$(cd "$(dirname "$0")" && pwd)
engine=${CONTAINER_ENGINE:-docker}
image=${ASSEMBLY_IMAGE:-circular-genome-eval:1210}
common=(--rm --network none --read-only --tmpfs /tmp --cap-drop ALL
        --security-opt no-new-privileges --user "$(id -u):$(id -g)"
        -v "$reads:/reads:ro" -v "$work:/work" -v "$tests:/skill:ro")
"$engine" run "${common[@]}" "$image" spades.py --only-assembler \
    -k 21,33,55,77 -t "${THREADS:-10}" -m "${RAM_GB:-22}" \
    -1 /reads/R1.fq -2 /reads/R2.fq --pacbio /reads/hifi.fq -o /work/hybrid \
    >"$work/assembly.log" 2>&1
"$engine" run "${common[@]}" "$image" python3 /skill/assembly_evidence.py \
    /work/hybrid/contigs.fasta /reads/hifi.fq /work/evidence

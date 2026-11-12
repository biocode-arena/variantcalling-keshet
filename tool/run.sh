#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 4 ]]; then
    echo "usage: $0 <reads.bam> <ref.fa> <out.vcf> <threads>" >&2
    exit 2
fi

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
bam="$1"
ref="$2"
out="$3"
threads="$4"

if [[ ! -x "$script_dir/keshet" ]]; then
    echo "keshet binary is missing; run build.sh first" >&2
    exit 1
fi

python3 "$script_dir/bam_stream.py" "$bam" | "$script_dir/keshet" "$ref" "$out" "$threads"

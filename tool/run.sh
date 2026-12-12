#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 4 ]]; then
    printf 'Usage: %s reads.bam ref.fa out.vcf threads\n' "$0" >&2
    exit 2
fi
cd_path=$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
exec python3 "$cd_path/stream.py" "$@"

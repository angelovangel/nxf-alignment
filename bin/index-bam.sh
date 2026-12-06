#!/usr/bin/env bash
# Index a coordinate-sorted BAM, choosing BAI or CSI automatically.
# BAI cannot store positions >= 2^29 (536,870,912 bp); if any @SQ contig
# is longer than that, a CSI index is created instead.
# Usage: index-bam.sh <bam> [threads]
set -euo pipefail

bam="$1"
threads="${2:-1}"

maxlen=$(samtools view -H "$bam" | awk -F'\t' '
    $1 == "@SQ" { for (i = 2; i <= NF; i++) if ($i ~ /^LN:/) { l = substr($i, 4) + 0; if (l > m) m = l } }
    END { print m + 0 }')

if [ "$maxlen" -gt 536870911 ]; then
    echo "Longest contig is ${maxlen} bp (> 2^29), creating CSI index for ${bam}" >&2
    samtools index -c -@ "$threads" "$bam"
else
    samtools index -@ "$threads" "$bam"
fi

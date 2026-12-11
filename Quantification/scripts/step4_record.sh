#!/usr/bin/env bash
# Usage: step4_record.sh <SRR> <GROUP> <EXPECTED_READ_COUNT>
set -euo pipefail

[[ $# -eq 3 ]] || { echo "Usage: $0 SRR GROUP EXPECTED_READS"; exit 1; }
PROJ="${PROJ:-/mnt/d/Projects/ibc2027_tf_signatures}"
SRR="$1"; GROUP="$2"; EXPECT="$3"

QC="$PROJ/results/step4/qc/$GROUP"
LOG="$PROJ/logs/step4"
OUT="$PROJ/results/step4/quant/$GROUP/$SRR"
MAN="$PROJ/results/step4/step4_manifest_${GROUP}.tsv"

[[ -s "$OUT/quant.sf" ]] || { echo "ERROR: quant.sf missing for $SRR"; exit 1; }

FASTP_N=$(grep -m1 '"total_reads"' "$QC/${SRR}.json" \
  | sed -E 's/.*"total_reads": *([0-9]+).*/\1/')

LINE=$(grep -m1 -E 'mapped [0-9,]+ / [0-9,]+ fragments' "$LOG/${SRR}_salmon_direct.log")
read -r MAPPED TOTAL PCT < <(echo "$LINE" \
  | sed -E 's/.*mapped ([0-9,]+) \/ ([0-9,]+) fragments \(([0-9.]+)%\).*/\1 \2 \3/' \
  | tr -d ',')

STATUS="FAIL"
[[ "$FASTP_N" == "$EXPECT" && "$TOTAL" == "$EXPECT" ]] && STATUS="PASS"

SALMON_V=$(salmon --version 2>&1 | awk '{print $2}')
FASTP_V=$(fastp --version 2>&1 | awk '{print $2}')

if [[ ! -s "$MAN" ]]; then
  printf "run\tgroup\texpected_reads\tfastp_total_reads\tsalmon_total_fragments\tmapped_fragments\tmapped_percent\tstatus\tsalmon_version\tfastp_version\tindex\tfastq_source\tqc_html\tquant_dir\tdate\n" > "$MAN"
fi

printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
  "$SRR" "$GROUP" "$EXPECT" "$FASTP_N" "$TOTAL" "$MAPPED" "$PCT" "$STATUS" \
  "$SALMON_V" "$FASTP_V" "mm9_ensembl67 transcriptome-only (k=31)" \
  "SRA Toolkit (ENA bytes/MD5 not applicable)" \
  "$QC/${SRR}.html" "$OUT" "$(date +%F)" >> "$MAN"

echo "Recorded $SRR: $PCT% mapped, status $STATUS"


#!/usr/bin/env bash
# Usage: step4_run.sh <SRR> <GROUP> <EXPECTED_READS>
set -euo pipefail

[[ $# -eq 3 ]] || { echo "Usage: $0 SRR GROUP EXPECTED_READS"; exit 1; }
PROJ="${PROJ:-/mnt/d/Projects/ibc2027_tf_signatures}"
SRR="$1"; GROUP="$2"; EXPECT="$3"

FASTQ="$PROJ/work/fastq_tmp/${SRR}.fastq.gz"
QC="$PROJ/results/step4/qc/$GROUP"
LOG="$PROJ/logs/step4"
OUT="$PROJ/results/step4/quant/$GROUP/$SRR"
INDEX="$PROJ/reference/mm9_ensembl67/salmon_index"

command -v fastp >/dev/null && command -v salmon >/dev/null \
  || { echo "ERROR: activate the rnaseq environment first"; exit 1; }
[[ -s "$FASTQ" ]] || { echo "ERROR: FASTQ not found: $FASTQ"; exit 1; }
[[ ! -s "$OUT/quant.sf" ]] || { echo "ERROR: $SRR already quantified"; exit 1; }
mkdir -p "$QC" "$LOG"

echo "[1/5] Local MD5 check"
if [[ -f "${FASTQ}.md5" ]]; then
  (cd "$(dirname "$FASTQ")" && md5sum -c "${SRR}.fastq.gz.md5")
else
  echo "No .md5 file found, skipping"
fi

echo "[2/5] Read count"
N=$(( $(zcat "$FASTQ" | wc -l) / 4 ))
echo "Reads in file: $N (expected $EXPECT)"
[[ "$N" == "$EXPECT" ]] || { echo "STOP: read count mismatch"; exit 1; }

echo "[3/5] fastp (QC only)"
fastp -i "$FASTQ" \
  --disable_adapter_trimming --disable_quality_filtering --disable_length_filtering \
  --thread 2 \
  --json "$QC/${SRR}.json" --html "$QC/${SRR}.html" \
  2> "$LOG/${SRR}_fastp.log"
FASTP_N=$(grep -m1 '"total_reads"' "$QC/${SRR}.json" | sed -E 's/.*"total_reads": *([0-9]+).*/\1/')
echo "fastp total_reads: $FASTP_N"
[[ "$FASTP_N" == "$EXPECT" ]] || { echo "STOP: fastp count mismatch"; exit 1; }

echo "[4/5] Salmon"
if [[ -d "$OUT" && ! -s "$OUT/quant.sf" ]]; then
  mv "$OUT" "${OUT}.partial.$(date +%Y%m%d-%H%M%S)"
fi
salmon quant -i "$INDEX" -l A -r "$FASTQ" \
  --validateMappings -p 2 -o "$OUT" \
  2> "$LOG/${SRR}_salmon_direct.log"

echo "[5/5] Record result"
bash "$PROJ/scripts/step4_record.sh" "$SRR" "$GROUP" "$EXPECT"
echo "Salmon result:"
grep -E 'mapped [0-9,]+ / [0-9,]+ fragments' "$LOG/${SRR}_salmon_direct.log" | head -1


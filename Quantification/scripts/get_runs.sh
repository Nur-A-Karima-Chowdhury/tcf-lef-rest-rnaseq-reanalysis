#!/usr/bin/env bash
# Usage: ./get_runs.sh SRR2182344 SRR2182345 ...
PROJ=/mnt/d/Projects/ibc2027_tf_signatures
OUT=$PROJ/work/fastq_tmp
WORK=$HOME/sra_work
mkdir -p "$OUT" "$WORK/fastq"
cd "$WORK" || exit 1

if command -v pigz >/dev/null; then GZ="pigz -p 8"; else GZ="gzip"; fi

reads_for() {
  case "$1" in
    SRR2182342) echo 37384850 ;;
    SRR2182344) echo 58344302 ;;
    SRR2182345) echo 53928704 ;;
    SRR2182346) echo 42101755 ;;
    SRR2182347) echo 27050342 ;;
  esac
}

process() {
  RUN=$1; READS=$2
  FQ="$WORK/fastq/$RUN.fastq"; GZF="$FQ.gz"

  ok=0
  for i in 1 2 3 4 5 6 7 8 9 10; do
    prefetch "$RUN" --max-size 50G && { ok=1; break; }
    echo "[$RUN] prefetch attempt $i failed, retrying in 30s"; sleep 30
  done
  [ $ok -eq 1 ] || { echo "[$RUN] FAILED: download"; return 1; }

  vdb-validate "$RUN" 2>&1 | grep -q "is consistent" || { echo "[$RUN] FAILED: vdb-validate"; return 1; }

  rm -f "$FQ" "$GZF"
  fasterq-dump "$RUN" --split-files -e 8 -O "$WORK/fastq" || { echo "[$RUN] FAILED: fasterq-dump"; return 1; }
  [ "$(ls "$WORK/fastq/$RUN"*.fastq | wc -l)" -eq 1 ] || { echo "[$RUN] STOPPED: not a single FASTQ (paired-end?)"; return 1; }

  $GZ "$FQ" || { echo "[$RUN] FAILED: compress"; return 1; }
  gzip -t "$GZF" || { echo "[$RUN] FAILED: gzip -t"; return 1; }

  LINES=$(zcat "$GZF" | wc -l)
  [ "$LINES" -eq $((READS * 4)) ] || { echo "[$RUN] FAILED: line count $LINES, expected $((READS * 4))"; return 1; }

  cp "$GZF" "$OUT/" || { echo "[$RUN] FAILED: copy"; return 1; }
  A=$(md5sum < "$GZF" | cut -d' ' -f1)
  B=$(md5sum < "$OUT/$RUN.fastq.gz" | cut -d' ' -f1)
  [ "$A" = "$B" ] || { echo "[$RUN] FAILED: copy MD5 mismatch"; return 1; }

  (cd "$OUT" && md5sum "$RUN.fastq.gz" > "$RUN.fastq.gz.md5")
  rm -f "$GZF"
  echo "[$RUN] DONE and verified: MD5 $A, $LINES lines"
}

for RUN in "$@"; do
  READS=$(reads_for "$RUN")
  [ -n "$READS" ] || { echo "[$RUN] unknown run, skipping"; continue; }
  if [ -f "$OUT/$RUN.fastq.gz.md5" ]; then echo "[$RUN] already done, skipping"; continue; fi
  echo "[$RUN] started $(date)"
  process "$RUN" "$READS" || echo "[$RUN] NEEDS ATTENTION, moving to next run"
done
echo "ALL FINISHED $(date)"

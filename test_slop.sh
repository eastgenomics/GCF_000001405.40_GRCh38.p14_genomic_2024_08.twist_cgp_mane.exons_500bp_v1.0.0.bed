#!/usr/bin/env bash
# Verify that a `bedtools slop` output contains exactly the intended regions.
#
# Usage:
#   test_slop.sh original.bed padded.bed genome.chrom.sizes [flank]
#   test_slop.sh --selftest     # prove the command and these checks on a tiny fixture
#
# flank defaults to 495. padded.bed must be the direct slop output, because
# checks 4 and 6 compare input and output row by row.

set -uo pipefail
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

PASS=0; FAIL=0
report() {  # report <exit-status> <description>
  if [ "$1" -eq 0 ]; then echo "  PASS  $2"; PASS=$((PASS+1))
  else                    echo "  FAIL  $2"; FAIL=$((FAIL+1)); fi
}

# bedtools drops track/browser/# lines unless -header is given, so ignore them
strip_headers() { grep -vE '^(#|track|browser)' "$1" || true; }

run_checks() {
  local orig=$1 slop=$2 genome=$3 n=$4 d no ns nc nid
  d=$(mktemp -d -p "$WORK")
  strip_headers "$orig" > "$d/orig.bed"
  strip_headers "$slop" > "$d/slop.bed"
  PASS=0; FAIL=0

  # 1. One output row per input row
  no=$(wc -l < "$d/orig.bed"); ns=$(wc -l < "$d/slop.bed")
  [ "$no" -eq "$ns" ]; report $? "1. row count preserved (input $no, output $ns)"

  # 2. Every chromosome in the output exists in the genome file
  awk 'BEGIN{FS="\t"} NR==FNR{len[$1]; next}
       !($1 in len) && !seen[$1]++ { print "        unknown chromosome: " $1; bad=1 }
       END{exit bad}' "$genome" "$d/slop.bed"
  report $? "2. all chromosomes present in genome file"

  # 3. Every interval is valid: 0 <= start < end <= chromosome length
  awk 'BEGIN{FS="\t"} NR==FNR{len[$1]=$2; next}
       ($1 in len) && !($2 >= 0 && $2 < $3 && $3 <= len[$1]) {
         if (bad < 5) print "        row " FNR ": " $1 ":" $2 "-" $3; bad++ }
       END{exit bad > 0}' "$genome" "$d/slop.bed"
  report $? "3. all intervals valid (0 <= start < end <= chrom length)"

  # 4. Row by row: start = max(0, start-N), end = min(chrom length, end+N),
  #    chromosome and all extra columns unchanged
  awk -v N="$n" -v SLOP="$d/slop.bed" '
    BEGIN{FS="\t"}
    NR==FNR {len[$1]=$2; next}
    {
      if ((getline got < SLOP) <= 0) { print "        output ends early at row " FNR; bad++; exit }
      split(got, g, "\t")
      es = $2 - N; if (es < 0) es = 0
      ee = $3 + N; if (($1 in len) && ee > len[$1]) ee = len[$1]
      ro = $0;  sub(/^[^\t]*\t[^\t]*\t[^\t]*/, "", ro)
      rg = got; sub(/^[^\t]*\t[^\t]*\t[^\t]*/, "", rg)
      if (g[1] != $1 || g[2] != es || g[3] != ee || ro != rg) {
        if (bad < 5) printf "        row %d: expected %s:%d-%d, got %s:%s-%s%s\n", FNR, $1, es, ee, g[1], g[2], g[3], (ro != rg ? " (extra columns differ)" : "")
        bad++
      }
    }
    END{ if (bad) printf "        %d mismatching rows\n", bad; exit bad > 0 }' "$genome" "$d/orig.bed"
  report $? "4. every row has exactly the expected coordinates; other columns unchanged"

  # 5. Independent tool: each original interval lies entirely inside an output interval
  if command -v bedtools >/dev/null; then
    nc=$(bedtools intersect -a <(cut -f1-3 "$d/orig.bed") -b <(cut -f1-3 "$d/slop.bed") -f 1.0 -u 2>/dev/null | wc -l)
    [ "$nc" -eq "$no" ]; report $? "5. every original interval fully contained in the output ($nc of $no)"
  else
    echo "  SKIP  5. bedtools not found"
  fi

  # 6. Width grows by exactly 2N, and by less only where clamped at a chromosome end
  awk -v N="$n" -v SLOP="$d/slop.bed" 'BEGIN{FS="\t"} NR==FNR{len[$1]=$2; next}
    { if ((getline got < SLOP) <= 0) exit
      split(got, g, "\t"); delta = (g[3] - g[2]) - ($3 - $2)
      if (delta == 2*N) full++
      else if (delta < 2*N && (g[2] == 0 || g[3] == len[$1])) clamped++
      else { if (bad < 5) print "        row " FNR ": width changed by " delta; bad++ } }
    END{ printf "        %d rows grew by %d bp, %d clamped at a chromosome end\n", full, 2*N, clamped
         exit bad > 0 }' "$genome" "$d/orig.bed"
  report $? "6. width increase is 2N, or less only at chromosome ends"

  # 7. Output is sorted: chromosomes in the same order as the genome file, each
  #    chromosome in one block, and starts in ascending order within each chromosome
  #    (padded regions may overlap, so overlaps are allowed)
  awk 'BEGIN{FS="\t"}
    NR==FNR { rank[$1] = FNR; next }
    { if ($1 != prev) {
        if (!($1 in rank)) { if (bad < 5) print "        row " FNR ": " $1 " is not in the genome file"; bad++ }
        else if ($1 in done) { if (bad < 5) print "        row " FNR ": " $1 " appears in more than one block"; bad++ }
        else if (prev != "" && rank[$1] < rank[prev]) { if (bad < 5) print "        row " FNR ": " $1 " comes after " prev ", against the genome file order"; bad++ }
        done[prev]; prev = $1; pstart = -1
      } else if ($2 < pstart) {
        if (bad < 5) print "        row " FNR ": " $1 ":" $2 "-" $3 " starts before the previous row"; bad++
      }
      pstart = $2 }
    END{exit bad > 0}' "$genome" "$d/slop.bed"
  report $? "7. output sorted in genome-file order, then by start"

  # 8. Every row keeps a non-empty 4th column (the name, e.g. a transcript ID)
  awk 'BEGIN{FS="\t"} NF < 4 || $4 == "" { if (bad < 5) print "        row " NR ": no 4th column"; bad++ }
       END{exit bad > 0}' "$d/slop.bed"
  local st=$?
  nid=$(awk -F'\t' 'NF >= 4 && $4 != "" {print $4}' "$d/slop.bed" | sort -u | wc -l)
  report $st "8. every row has a name in column 4 ($nid distinct names)"

  echo "  -- $PASS passed, $FAIL failed"
  [ "$FAIL" -eq 0 ]
}

selftest() {
  local d=$WORK/fixture ok=0
  mkdir -p "$d"
  printf 'chrA\t10000\nchrB\t2000\n' > "$d/genome"
  # Edge cases, sorted in genome order then by start
  printf '%s\n' 'track name=fixture' > "$d/in.bed"
  printf 'chrA\t%s\t%s\t%s\t0\t%s\n' \
    100 200 near_start -   494 600 one_inside_495 +   495 600 exactly_495_from_start + \
    1000 1100 middle +   5000 5001 single_bp .   9800 9900 near_end + >> "$d/in.bed"
  printf 'chrB\t0\t2000\twhole_chrom\t0\t+\n' >> "$d/in.bed"
  # Hand-computed answers
  printf 'chrA\t%s\t%s\t%s\t0\t%s\n' \
    0 695 near_start -   0 1095 one_inside_495 +   0 1095 exactly_495_from_start + \
    505 1595 middle +   4505 5496 single_bp .   9305 10000 near_end + > "$d/expected.bed"
  printf 'chrB\t0\t2000\twhole_chrom\t0\t+\n' >> "$d/expected.bed"

  bedtools slop -i "$d/in.bed" -g "$d/genome" -b 495 > "$d/out.bed"

  echo "== A. bedtools slop output matches hand-computed answers"
  if diff <(strip_headers "$d/out.bed") "$d/expected.bed"; then echo "  PASS"; else echo "  FAIL"; ok=1; fi

  echo "== B. all checks pass on the correct output"
  run_checks "$d/in.bed" "$d/out.bed" "$d/genome" 495 || ok=1

  echo "== C. negative control: off-by-one flank (-b 494) must be caught"
  bedtools slop -i "$d/in.bed" -g "$d/genome" -b 494 > "$d/out494.bed"
  run_checks "$d/in.bed" "$d/out494.bed" "$d/genome" 495 && { echo "  ERROR: not detected"; ok=1; } || echo "  -> detected, as it should be"

  echo "== D. negative control: no clamping at chromosome ends must be caught"
  strip_headers "$d/in.bed" | awk 'BEGIN{FS=OFS="\t"} {$2 -= 495; $3 += 495; print}' > "$d/noclamp.bed"
  run_checks "$d/in.bed" "$d/noclamp.bed" "$d/genome" 495 && { echo "  ERROR: not detected"; ok=1; } || echo "  -> detected, as it should be"

  echo "== E. negative control: chromosomes out of genome-file order must be caught"
  { awk -F'\t' '$1=="chrB"' "$d/in.bed"; awk -F'\t' '$1=="chrA"' "$d/in.bed"; } > "$d/in_misordered.bed"
  bedtools slop -i "$d/in_misordered.bed" -g "$d/genome" -b 495 > "$d/out_misordered.bed"
  run_checks "$d/in_misordered.bed" "$d/out_misordered.bed" "$d/genome" 495 && { echo "  ERROR: not detected"; ok=1; } || echo "  -> detected, as it should be"

  echo "== F. negative control: rows out of start order within a chromosome must be caught"
  strip_headers "$d/in.bed" | awk -F'\t' 'NR==4{held=$0; next} {print} NR==5{print held}' > "$d/in_unsorted.bed"
  bedtools slop -i "$d/in_unsorted.bed" -g "$d/genome" -b 495 > "$d/out_unsorted.bed"
  run_checks "$d/in_unsorted.bed" "$d/out_unsorted.bed" "$d/genome" 495 && { echo "  ERROR: not detected"; ok=1; } || echo "  -> detected, as it should be"

  echo "== G. negative control: output without a 4th column must be caught"
  strip_headers "$d/in.bed" | cut -f1-3 > "$d/in_3col.bed"
  bedtools slop -i "$d/in_3col.bed" -g "$d/genome" -b 495 > "$d/out_3col.bed"
  run_checks "$d/in_3col.bed" "$d/out_3col.bed" "$d/genome" 495 && { echo "  ERROR: not detected"; ok=1; } || echo "  -> detected, as it should be"

  echo
  [ "$ok" -eq 0 ] && echo "SELF-TEST OK" || echo "SELF-TEST FAILED"
  return "$ok"
}

if [ "${1:-}" = "--selftest" ]; then selftest; exit $?; fi
if [ $# -lt 3 ]; then sed -n '2,9p' "$0"; exit 2; fi
for f in "$1" "$2" "$3"; do [ -r "$f" ] || { echo "cannot read $f" >&2; exit 2; }; done
echo "Checking $2 against $1 (flank ${4:-495} bp)"
run_checks "$1" "$2" "$3" "${4:-495}"

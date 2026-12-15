#!/usr/bin/env bash
# Run from WSL with: bash tests/run_paired_offtarget_controls.sh
set -euo pipefail
cd "$(dirname "$0")/.."

make -j2
out=$(mktemp -d)
echo "Control outputs: $out"

objects=()
for object in build/*.o; do
    if [[ $object != build/main.o ]]; then
        objects+=("$object")
    fi
done
for test in test_amplicon_stage test_amplicon_search; do
    g++ -std=c++17 -pthread -Isrc -Iprimer3/src "tests/$test.cpp" \
        "${objects[@]}" \
        primer3/src/{libprimer3,thal_primer,dpal_primer,oligotm,p3_seq_lib,read_boulder,print_boulder,format_output,masker,amplicontm}.o \
        -lm -o "$out/$test"
done
"$out/test_amplicon_stage" "$out/synthetic"
"$out/test_amplicon_search" primer3/src/primer3_config "$out/brute-force"

# Screening the alignment against itself should leave a candidate group empty.
input=scripts/aligned_sequences/segment_10.aligned.fasta
log="$out/btv-positive.log"
if ./bin/dpro -i "$input" -r "$input" -o "$out/btv-positive" \
    --off-target-mode paired --dimer-iterations 5 > "$log" 2>&1; then
    cat "$log"
    echo "Expected BTV positive control to reject all pairs in a candidate group." >&2
    exit 1
fi
cat "$log"
if ! grep -Eq 'Off-target output [0-9]+: [1-9][0-9]* -> 0 pairs \([1-9][0-9]* rejected by paired products\)' "$log" ||
   ! grep -Fq 'Paired off-target screening left no valid pairs' "$log"; then
    echo "BTV positive control failed for an unexpected reason." >&2
    exit 1
fi
echo "PASS: BTV paired off-target positive control"

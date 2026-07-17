#!/usr/bin/env bash
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)

echo "Checking Bash syntax..."
bash -n "$ROOT/scripts/regulatory_sequence/extract_upstream_2kb_sequence.sh"
bash -n "$ROOT/workflows/commands_used/alignmentSieve_rat_commands.sh"
bash -n "$ROOT/workflows/commands_used/macs3_rat_commands.sh"

echo "Checking Perl syntax..."
perl -c "$ROOT/scripts/annotation/select_longest_cds_transcript.pl"
perl -c "$ROOT/scripts/sequence_comparison/batch_distmat.pl"
perl -c "$ROOT/scripts/sequence_comparison/calculate_identity.pl"
perl -c "$ROOT/scripts/sequence_comparison/genepair_multiple_alignment.pl"

echo "Checking Python syntax..."
python3 -m py_compile "$ROOT/scripts/annotation/LongestTranscript.py"

echo "Checking for editing artifacts..."
if grep -RFn --exclude='smoke_test.sh' --exclude='README.md' '(@ref)' "$ROOT"; then
  echo "ERROR: editing-reference artifacts found" >&2
  exit 1
fi
if grep -RFn --exclude='smoke_test.sh' '编写者姓名' "$ROOT"; then
  echo "ERROR: author placeholder found" >&2
  exit 1
fi

echo "All static checks passed."

#!/bin/bash
# usage: run.sh <msa.fasta> <out.nwk> <threads>
set -e
DIR="$(cd "$(dirname "$0")" && pwd)"
if [ ! -x "$DIR/treebuild_bin" ]; then
  "$DIR/build.sh"
fi
exec "$DIR/treebuild_bin" "$1" "$2" "${3:-8}"

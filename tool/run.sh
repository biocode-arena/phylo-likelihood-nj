#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
  echo "usage: $0 <msa.fasta> <out.nwk> <threads>" >&2
  exit 2
fi

here="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
if [[ ! -x "$here/treebuild" ]]; then
  "$here/build.sh"
fi
exec "$here/treebuild" "$1" "$2" "$3"

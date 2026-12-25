#!/bin/bash

set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 GRAPH_NAME" >&2
  exit 2
fi

GRAPH=$1
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
REPRO_ROOT=${REPRO_ROOT:-$(cd -- "$SCRIPT_DIR/.." && pwd)}
: "${ASSEMBLY_ROOT:?Set ASSEMBLY_ROOT to the directory containing the FASTA hierarchy}"

if [[ -n "${CACTUS_ACTIVATE:-}" ]]; then
  # shellcheck disable=SC1090
  set +u
  source "$CACTUS_ACTIVATE"
  set -u
fi

CACTUS_PANGENOME=${CACTUS_PANGENOME:-cactus-pangenome}
RUN_ROOT=${RUN_ROOT:-$PWD/minigraph-cactus-runs}
TOTAL_CORES=${TOTAL_CORES:-128}
MG_CORES=${MG_CORES:-128}
MAP_CORES=${MAP_CORES:-32}
CONS_CORES=${CONS_CORES:-128}
INDEX_CORES=${INDEX_CORES:-128}

command -v "$CACTUS_PANGENOME" >/dev/null 2>&1 || {
  echo "ERROR: cactus-pangenome is not available; activate Cactus v3.0.0 first" >&2
  exit 1
}
command -v python3 >/dev/null 2>&1 || {
  echo "ERROR: python3 is required" >&2
  exit 1
}

ANALYSIS_DIR=$RUN_ROOT/analysis/$GRAPH
RESULT_DIR=$RUN_ROOT/results/$GRAPH
WORK_DIR=$RUN_ROOT/work/$GRAPH
JOBSTORE=$ANALYSIS_DIR/jobstore
SEQFILE=$ANALYSIS_DIR/seqlist_${GRAPH}.tsv
LOGFILE=$ANALYSIS_DIR/cactus-pangenome.log

if [[ -e "$JOBSTORE" ]]; then
  echo "ERROR: job store already exists: $JOBSTORE" >&2
  echo "Remove it only if you intend to start the workflow from scratch." >&2
  exit 1
fi
if [[ -s "$RESULT_DIR/succeeded.log" ]]; then
  echo "ERROR: graph is already marked complete: $RESULT_DIR" >&2
  exit 1
fi

mkdir -p "$ANALYSIS_DIR" "$RESULT_DIR" "$WORK_DIR"
export TOIL_HOME=${TOIL_HOME:-$RUN_ROOT/toil-home}
export TMPDIR=${TMPDIR:-$RUN_ROOT/tmp}
mkdir -p "$TOIL_HOME" "$TMPDIR"

python3 "$REPRO_ROOT/scripts/make_seqfile.py" \
  --graph "$GRAPH" \
  --assembly-root "$ASSEMBLY_ROOT" \
  --output "$SEQFILE"

CMD=(
  "$CACTUS_PANGENOME"
  "$JOBSTORE"
  "$SEQFILE"
  --outDir "$RESULT_DIR"
  --outName "$GRAPH"
  --reference CHM13 GRCh38
  --filter 3
  --haplo
  --giraffe filter
  --viz
  --odgi
  --chrom-vg clip filter
  --chrom-og
  --gbz clip filter full
  --gfa clip full
  --vcf
  --vcfReference CHM13 GRCh38
  --logFile "$LOGFILE"
  --workDir "$WORK_DIR"
  --mgCores "$MG_CORES"
  --mapCores "$MAP_CORES"
  --consCores "$CONS_CORES"
  --indexCores "$INDEX_CORES"
)

{
  printf '#!/bin/bash\n'
  printf '%q ' "${CMD[@]}"
  printf '\n'
} > "$ANALYSIS_DIR/command.sh"
chmod +x "$ANALYSIS_DIR/command.sh"

{
  printf 'graph\t%s\n' "$GRAPH"
  printf 'started_at\t%s\n' "$(date --iso-8601=seconds)"
  printf 'host\t%s\n' "$(hostname)"
  printf 'total_cores\t%s\n' "$TOTAL_CORES"
  python3 -c 'import importlib.metadata as m; print("Cactus\t" + m.version("Cactus")); print("Toil\t" + m.version("toil"))'
} > "$ANALYSIS_DIR/run_metadata.tsv"

if [[ "${DRY_RUN:-0}" == "1" ]]; then
  printf 'Dry run; command written to %s\n' "$ANALYSIS_DIR/command.sh"
  exit 0
fi

echo "Running $GRAPH with ${#CMD[@]} command arguments"
"${CMD[@]}"

printf 'finished_at\t%s\n' "$(date --iso-8601=seconds)" >> "$ANALYSIS_DIR/run_metadata.tsv"
"$SCRIPT_DIR/verify_outputs.sh" "$GRAPH" "$RESULT_DIR"

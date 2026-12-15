#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
case_dir=${1:?Usage: bash run.sh CASE_DIR [--settled-from DIR] [--tail-seconds S] [prepare.py new options]}
shift
settled_from=''
tail_seconds=5
prepare_args=()
while (( $# )); do
  case "$1" in
    --settled-from) settled_from=${2:?--settled-from needs a directory}; shift 2 ;;
    --tail-seconds) tail_seconds=${2:?--tail-seconds needs seconds}; shift 2 ;;
    *) prepare_args+=("$1"); shift ;;
  esac
done
if [[ $case_dir != /* ]]; then case_dir="$root/$case_dir"; fi
if [[ -n $settled_from ]]; then settled_from=$(cd "$settled_from" && pwd); fi
lmp=${LMP:-$root/../build_package/build/lmp}
np=${NP:-1}
python_cmd=${PYTHON:-python3}
[[ -x "$lmp" ]] || { echo "Missing executable: $lmp. Run bash ../build_package/build.sh first." >&2; exit 1; }
# Resolve binary before entering the case directory.
lmp=$(cd "$(dirname "$lmp")" && pwd)/$(basename "$lmp")
"$python_cmd" "$root/prepare.py" new "$case_dir" "${prepare_args[@]}"
case_dir=$(cd "$case_dir" && pwd)
# prepare.py creates a new case; do not pre-create it just to redirect a log.
case_name=${case_dir##*/}
launcher_log="$case_dir/${case_name}_launcher.log"
printf 'Case log: %s\n' "$launcher_log"
exec 3>&2
exec > "$launcher_log" 2>&1
printf 'Case directory: %s\nExecutable: %s\nMPI processes: %s\n' "$case_dir" "$lmp" "$np"
launch=("$lmp")
if [[ $np -gt 1 ]]; then launch=("${MPIEXEC:-mpiexec}" -np "$np" "$lmp"); fi
cd "$case_dir"
# Historical protocols remain available to standalone regression tests only.
"$python_cmd" - <<'PY' 2>&3
import json
from pathlib import Path
c = json.loads(Path('config.json').read_text())
if c['preset'] == 'paper' and c.get('upper', {}).get('lid_action') != 'abort_first_contact':
    raise SystemExit('Paper runs require the strict V6.5.2 lid. Use periodic_unsteady.slurm or --wind-solver unsteady --bed-drag sheltered --air-cells 518.')
PY
if [[ -n $settled_from ]]; then
  "$python_cmd" "$root/prepare.py" reuse-settled . "$settled_from"
else
  "${launch[@]}" -in in.settle.lmp -log log.settle > screen.settle 2>&1
  "$python_cmd" "$root/prepare.py" finish .
fi
rc=0
"${launch[@]}" -in in.transport.lmp -log log.transport > screen.transport 2>&1 || rc=$?
if [[ -e INVALID_CASE.json ]]; then
  msg="INVALID CASE. Particle touched top. See $case_dir/INVALID_CASE.json"
  echo "$msg" >&2
  echo "$msg" >&3
  exit 65
fi
if (( rc != 0 )); then
  echo "Transport failed. See $case_dir/screen.transport" >&3
  exit "$rc"
fi
"$python_cmd" "$root/analyze.py" . --tail-seconds "$tail_seconds"
"$python_cmd" "$root/analyze_motion.py" .
"$python_cmd" "$root/analyze_branches.py" . --match-flux all --cycle-anchor trough --max-mismatch 0.02 --max-target-error 0.02

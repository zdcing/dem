#!/bin/bash -l
#SBATCH --job-name=DEM_unsteady
#SBATCH --partition=wzacnormal
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --time=48:00:00
#SBATCH --output=unsteady_%j.out
#SBATCH --error=unsteady_%j.err

set -eo pipefail
module purge
module load apps/anaconda3/2023.09
module load compiler/gcc/9.3.0
module load compiler/cmake/3.25.0
module load mpi/openmpi/4.1.5/gcc-9.3.0
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 PYTHONUTF8=1
export NP="$SLURM_NTASKS"
export LMP="$PWD/../build_package/build/lmp"
export MPIEXEC="$(command -v mpiexec)"
export PYTHON="$(command -v python3)"

# sbatch periodic_unsteady.slurm 1 1e-6 pressure [reference_amplitude_mps]
# sbatch periodic_unsteady.slurm 1 1e-6 stress   [reference_amplitude_mps]
period=${1:-0.5}
tol=${2:-1e-6}
driver=${3:-pressure}
target=${4:-}
# V6.5.2. Abort on first particle surface contact. Use AIR_CELLS=1036 for the paired refinement study.
air_cells=${AIR_CELLS:-518}
air_top=${AIR_TOP_M:-0.30}
case "$air_cells" in
  518|1036) ;;
  *) echo 'AIR_CELLS must be 518 or 1036.' >&2; exit 2 ;;
esac
if (( $# > 4 )); then echo "Use period, tolerance, pressure|stress and optional reference amplitude." >&2; exit 2; fi
# V6.3 accepted a numeric third argument for the stress calibration.
if (( $# == 3 )) && [[ "$driver" =~ ^[0-9.]+([eE][-+]?[0-9]+)?$ ]]; then
  target=$driver
  driver=stress
  echo "Numeric third argument selects the historical stress calibration."
fi
case "$driver" in
  pressure)
    # u_tau = sqrt(0.412^2 + 0.103^2/2) preserves the stress control's cycle mean.
    drive_args=(--wind-driver pressure --ustar 0.4183879778387519 --pressure-amplitude 0.10)
    ;;
  stress)
    drive_args=(--wind-driver stress --ustar 0.412 --gust-amplitude 0.103)
    ;;
  *) echo 'Choose pressure or stress.' >&2; exit 2 ;;
esac
pilot_args=()
if [[ -n "$target" ]]; then pilot_args=(--target-ref-amplitude "$target"); fi
[[ "$period" =~ ^[0-9]+([.][0-9]+)?$ && "$tol" =~ ^[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$ ]] || exit 2
case_name="mono200_air_v652_N${air_cells}_${driver}_T${period}_tol${tol}_${SLURM_JOB_ID}"
if [[ -n "$target" ]]; then case_name="${case_name}_ref"; fi
echo "Air cells: $air_cells, coupling: projected area"
echo "Driver: $driver, air top: $air_top m, calibration: ${target:-none}"
echo "Output directory: $PWD/runs/$case_name"
# Optional reuse: export SETTLED_FROM=/absolute/path/to/mono200_T1_51130626 before sbatch
bed_args=()
if [[ -n "${SETTLED_FROM:-}" ]]; then bed_args=(--settled-from "$SETTLED_FROM"); fi
bash run.sh "runs/$case_name" "${bed_args[@]}" "${pilot_args[@]}" \
  --startup fluid \
  --bed-drag sheltered \
  --air-offset-dm 0 \
  --shelter-dm 1.5 \
  --shelter-strips 12 \
  --bed-surface sliced \
  --bed-dz-dm 0.125 \
  --bed-phi 0.10 \
  --dem-top-m 0.30 \
  --air-cells "$air_cells" \
  --air-top-m "$air_top" \
  --wind-ref-m 0.010 \
  --wind-solver unsteady \
  --wind-tol "$tol" \
  --wind-max-evals 40 \
  --wind-every 20 \
  --seconds 20 \
  --settle 0.5 \
  "${drive_args[@]}" \
  --gust-start 5 \
  --gust-period "$period" \
  --preset paper \
  --grain-preset mono200 \
  --seed 20261007 \
  --dt 0.0000005 \
  --motion-criteria v3 \
  --origin-model evidence \
  --motion-memory 0.002 \
  --origin-chain-s 0.0002 \
  --origin-approach 0.01 \
  --origin-work-factor 1.0 \
  --motion-support-cos 0.15 \
  --motion-support-on 0.05 \
  --motion-support-off 0.02 \
  --motion-support-fraction 0.90 \
  --motion-gap-s 0.0001 \
  --motion-gap-dm 0.1 \
  --motion-creep-window 0.005 \
  --motion-creep-net-dm 0.25 \
  --motion-creep-coherence 0.7 \
  --motion-hop-dm 1 \
  --motion-vz 0.01 \
  --motion-min-flight 0.0001 \
  --motion-dump-every 10000
"$PYTHON" check_periodic.py "runs/$case_name"

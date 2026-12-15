#!/bin/bash -l
#SBATCH --job-name=DEM_coupled_build
#SBATCH --partition=wzacnormal
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=2
#SBATCH --time=01:00:00
#SBATCH --output=build_coupled_%j.out
#SBATCH --error=build_coupled_%j.err

set -eo pipefail
module purge
module load apps/anaconda3/2023.09
module load compiler/gcc/9.3.0
module load compiler/cmake/3.25.0
module load mpi/openmpi/4.1.5/gcc-9.3.0
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 PYTHONUTF8=1
python3 verify_bundle.py
BUILD_JOBS=4 bash build_package/build.sh
g++ -std=c++17 -O2 build_package/tests/test_origin.cpp -o build_package/build/test_origin
build_package/build/test_origin
g++ -std=c++17 -O2 build_package/tests/test_motion_v3.cpp -o build_package/build/test_motion_v3
build_package/build/test_motion_v3
g++ -std=c++17 -O2 build_package/tests/test_coupling.cpp -o build_package/build/test_coupling
build_package/build/test_coupling < build_package/tests/fixtures/coupling_snapshot.txt
g++ -std=c++17 -O2 build_package/tests/test_bed_v6.cpp -o build_package/build/test_bed_v6
build_package/build/test_bed_v6
g++ -std=c++17 -O2 build_package/tests/test_shelter_v61.cpp -o build_package/build/test_shelter_v61
build_package/build/test_shelter_v61
python3 -B -m unittest discover -s run_cases/tests -p 'test_v6*.py'
g++ -std=c++17 -O2 build_package/tests/test_mesh65.cpp -o build_package/build/test_mesh65
build_package/build/test_mesh65
g++ -std=c++17 -O2 build_package/tests/test_unsteady.cpp -o build_package/build/test_unsteady
build_package/build/test_unsteady
g++ -std=c++17 -O2 build_package/tests/test_pressure_v64.cpp -o build_package/build/test_pressure_v64
build_package/build/test_pressure_v64
g++ -std=c++17 -O2 build_package/tests/test_boundary_v62.cpp -o build_package/build/test_boundary_v62
build_package/build/test_boundary_v62
python3 run_cases/tests/check_moving_bed_v62.py --pressure --lmp build_package/build/lmp --report "pressure_moving_${SLURM_JOB_ID}.json"
python3 run_cases/tests/check_upper_v63.py --lmp build_package/build/lmp
python3 run_cases/tests/check_upper_v63.py --lmp build_package/build/lmp --pressure
python3 run_cases/tests/check_moving_bed_v62.py --upper --lmp build_package/build/lmp --report "upper_moving_${SLURM_JOB_ID}.json"
python3 run_cases/tests/check_lid651.py --lmp build_package/build/lmp
python3 run_cases/tests/check_air_restart.py --lmp build_package/build/lmp
python3 run_cases/tests/check_moving_bed_v62.py --lmp build_package/build/lmp --report "moving_bed_${SLURM_JOB_ID}.json"
# Verify MPI reduction and restart with a small case before submitting production.
python3 run_cases/tests/check_branch_run.py --lmp build_package/build/lmp --wind-solver unsteady --driver stress --air-cells 1036 --ranks 2 --resume-ranks 2 --report "mpi_stress_${SLURM_JOB_ID}.json"
python3 run_cases/tests/check_branch_run.py --lmp build_package/build/lmp --wind-solver unsteady --driver pressure --air-cells 518 --ranks 2 --resume-ranks 2 --report "mpi_check_${SLURM_JOB_ID}.json"

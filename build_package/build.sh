#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd -P)
rev=611ca3b7f8525ba802373b04f9e3d632d515f7e3
# Source supplied in the archive: pinned core + GRANULAR + CMake subset.
# LAMMPS license is retained under vendor/lammps/LICENSE.
src=${LAMMPS_SOURCE:-$root/vendor/lammps}
[[ -f "$src/src/fix.h" ]] || { echo "LAMMPS source missing: $src" >&2; exit 1; }
src=$(cd "$src" && pwd -P)
for file in pair_granular.h pair_granular.cpp; do
  cmp -s "$src/src/GRANULAR/$file" "$root/vendor/lammps/src/GRANULAR/$file" || {
    echo "Motion v3 requires the bundled GRANULAR contact observer. Unset LAMMPS_SOURCE to build the bundled source." >&2
    exit 1
  }
done
# CMake caches contain absolute paths and cannot be reused after relocation.
# Keep the previous build intact so local binaries are never silently deleted.
cache="$root/build/CMakeCache.txt"
if [[ -f "$cache" ]]; then
  cached_build=$(sed -n 's/^CMAKE_CACHEFILE_DIR:INTERNAL=//p' "$cache")
  cached_source=$(sed -n 's/^CMAKE_HOME_DIRECTORY:INTERNAL=//p' "$cache")
  if [[ "$cached_build" != "$root/build" || "$cached_source" != "$src/cmake" ]]; then
    backup=$(mktemp -d "$root/build.backup.XXXXXX")
    mv "$root/build" "$backup/build"
    printf 'Relocated CMake cache detected; previous build saved to %s\n' "$backup/build"
  fi
fi
cp "$root"/src/*.h "$root"/src/*.cpp "$src/src/"
cmake -S "$src/cmake" -B "$root/build" -D CMAKE_BUILD_TYPE=Release -D BUILD_MPI="${BUILD_MPI:-ON}" -D PKG_GRANULAR=ON
cmake --build "$root/build" --parallel "${BUILD_JOBS:-4}"
"$root/build/lmp" -h > "$root/build/lammps-help.txt"
python3 - "$root/build/lammps-help.txt" <<'PY'
import sys
assert 'kamath/wind' in open(sys.argv[1]).read(), 'Custom fix not registered'
assert 'aeolian/motion' in open(sys.argv[1]).read(), 'Motion fix not registered'
PY
"${CXX:-g++}" -std=c++17 -O2 "$root/tools/air_calibrate.cpp" -o "$root/build/air_calibrate"
printf 'Ready: %s\nPinned LAMMPS commit: %s\n' "$root/build/lmp" "$rev"

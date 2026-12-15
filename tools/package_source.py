#!/usr/bin/env python3
"""Create an upload ZIP containing sources, without builds or run results."""
import argparse
import os
from pathlib import Path
import tempfile
import zipfile


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path,
                        default=root.parent / "AeoLmp.zip")
    output = parser.parse_args().output.expanduser().resolve()
    if output == root or root in output.parents:
        parser.error("Output ZIP must be outside the AeoLmp source directory")
    output.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=output.name + ".", suffix=".tmp",
                                     dir=output.parent)
    os.close(fd)
    count = 0
    try:
        with zipfile.ZipFile(temporary, "w", zipfile.ZIP_DEFLATED,
                             compresslevel=6) as archive:
            for directory, dirs, files in os.walk(root):
                relative = Path(directory).relative_to(root)
                dirs[:] = sorted(name for name in dirs
                                 if name not in {".git", "__MACOSX", "__pycache__", ".pytest_cache", ".validation"}
                                 and not name.startswith("._")
                                 and not (relative == Path("build_package")
                                          and (name == "build" or name.startswith(("build_", "build.", "build-"))))
                                 and not (relative in (Path("."), Path("run_cases")) and name == "runs"))
                for name in sorted(files):
                    if name == ".DS_Store" or name.startswith("._") or name.endswith((".pyc", ".pyo")):
                        continue
                    if relative in (Path("."), Path("run_cases")) and name.endswith((".out", ".err")):
                        continue
                    if relative == Path(".") and name.startswith(("pressure_moving_", "upper_moving_",
                            "moving_bed_", "mpi_check_", "mpi_stress_")) and name.endswith(".json"):
                        continue
                    path = Path(directory) / name
                    archive.write(path, Path("AeoLmp") / path.relative_to(root))
                    count += 1
        os.replace(temporary, output)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    print(f"Ready: {output} ({count} files, {output.stat().st_size / 1024**2:.1f} MiB)")


if __name__ == "__main__":
    main()

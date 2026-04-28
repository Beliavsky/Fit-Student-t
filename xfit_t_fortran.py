"""Run the Fortran fixed-DOF Student-t fitter and parse its output."""

from __future__ import annotations

import re
import subprocess
import sys
import time
from pathlib import Path


DEFAULT_EXE = Path("xfit_t.exe")
DEFAULT_DATA = Path("fit_density_student_t_data.bin")

METHOD_NAMES = {
    "Nelder-Mead using density only",
    "BFGS using density and first derivative",
    "Damped Newton using density and first two derivatives",
}


def parse_output(text: str) -> dict:
    methods: dict[str, dict[str, float | int]] = {}
    current: str | None = None

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if line in METHOD_NAMES:
            current = line
            methods[current] = {}
            continue
        if current is None:
            continue
        if line.startswith("location estimated:"):
            methods[current]["location"] = float(line.split()[-1])
        elif line.startswith("scale estimated:"):
            methods[current]["scale"] = float(line.split()[-1])
        elif line.startswith("log-likelihood:"):
            methods[current]["log_likelihood"] = float(line.split()[-1])
        elif line.startswith("iterations:"):
            methods[current]["iterations"] = int(line.split()[-1])
        elif line.startswith("fit wall time elapsed:"):
            methods[current]["fit_seconds"] = float(line.split()[-2])

    read_match = re.search(r"data read wall time elapsed:\s+([0-9.]+)", text)
    total_match = re.search(r"total wall time elapsed:\s+([0-9.]+)", text)
    return {
        "methods": methods,
        "read_seconds": float(read_match.group(1)) if read_match else None,
        "total_seconds": float(total_match.group(1)) if total_match else None,
    }


def main() -> int:
    exe = Path(sys.argv[1]) if len(sys.argv) >= 2 else DEFAULT_EXE
    data = Path(sys.argv[2]) if len(sys.argv) >= 3 else DEFAULT_DATA

    start = time.perf_counter()
    result = subprocess.run(
        [str(exe), str(data)],
        check=False,
        text=True,
        capture_output=True,
    )
    subprocess_elapsed = time.perf_counter() - start

    if result.stdout:
        print(result.stdout, end="" if result.stdout.endswith("\n") else "\n")
    if result.stderr:
        print(result.stderr, file=sys.stderr, end="" if result.stderr.endswith("\n") else "\n")
    if result.returncode != 0:
        return result.returncode

    parsed = parse_output(result.stdout)
    print()
    print("Python wrapper summary")
    print(f"subprocess wall time: {subprocess_elapsed:.6f} seconds")
    if parsed["read_seconds"] is not None:
        print(f"Fortran data read wall time: {parsed['read_seconds']:.6f} seconds")
    if parsed["total_seconds"] is not None:
        print(f"Fortran total wall time: {parsed['total_seconds']:.6f} seconds")

    methods = parsed["methods"]
    if methods:
        fastest = min(methods.items(), key=lambda item: item[1].get("fit_seconds", float("inf")))
        name, values = fastest
        print("fastest parsed method:", name)
        print(f"location: {values.get('location'):.6f}")
        print(f"scale: {values.get('scale'):.6f}")
        print(f"fit wall time: {values.get('fit_seconds'):.6f} seconds")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())

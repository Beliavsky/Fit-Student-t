"""Fit fixed-DOF standardized Student-t location and scale with SciPy.

The default binary input format is int32 nobs, int32 nu, then float64
observations. Text input with comment metadata is also supported when a
``.txt`` path is supplied; only ``# nobs: ...`` and ``# nu: ...`` are used.
The script reports wall times for module imports, data reading, parameter
fitting, and total runtime.
"""

_import_start = __import__("time").perf_counter()

import sys
from pathlib import Path

import numpy as np
from scipy import optimize, stats

_timer = __import__("time").perf_counter
_import_elapsed = _timer() - _import_start
_program_start = _import_start


def read_student_t_data(path):
    if path.suffix.lower() == ".bin":
        with path.open("rb") as handle:
            header = np.fromfile(handle, dtype=np.int32, count=2)
            if header.size != 2:
                raise ValueError(f"{path} does not contain the two-int32 binary header")
            nobs, nu = map(int, header)
            data = np.fromfile(handle, dtype=np.float64, count=nobs)
        if data.size != nobs:
            raise ValueError(f"{path} contains {data.size} observations, expected {nobs}")
        return data, nu

    metadata = {}
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            text = line[1:].strip()
            if ":" not in text:
                continue
            key, value = text.split(":", 1)
            metadata[key.strip().lower()] = value.strip()

    if "nu" not in metadata:
        raise ValueError(f"{path} does not contain a '# nu: ...' metadata line")
    if "nobs" not in metadata:
        raise ValueError(f"{path} does not contain a '# nobs: ...' metadata line")

    data = np.loadtxt(path, comments="#", dtype=float)
    nobs = int(metadata["nobs"])
    if data.size != nobs:
        raise ValueError(f"{path} contains {data.size} observations, expected {nobs}")
    return data, int(metadata["nu"])


def fit_standardized_t(x, nu):
    s = np.sqrt((nu - 2.0) / nu)

    def objective(theta):
        location = theta[0]
        scale = np.exp(theta[1])
        z = (x - location) / scale
        t = z / s
        nll = x.size * np.log(scale * s) - np.sum(stats.t.logpdf(t, df=nu))

        score = -(nu + 1.0) * z / (nu * s * s + z * z)
        grad_location = np.sum(score / scale)
        grad_log_scale = x.size + np.sum(z * score)
        return nll, np.array([grad_location, grad_log_scale])

    start = np.array([np.mean(x), np.log(np.std(x, ddof=1))])
    result = optimize.minimize(
        objective,
        start,
        jac=True,
        method="L-BFGS-B",
        options={"gtol": 1.0e-6, "ftol": 1.0e-15, "maxiter": 200},
    )
    location = result.x[0]
    scale = np.exp(result.x[1])
    return location, scale, -result.fun, result


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("fit_density_student_t_data.bin")

    read_start = _timer()
    x, nu = read_student_t_data(path)
    read_elapsed = _timer() - read_start

    fit_start = _timer()
    location, scale, llf, result = fit_standardized_t(x, nu)
    fit_elapsed = _timer() - fit_start

    total_elapsed = _timer() - _program_start

    print("xfit_t.py: fixed-nu standardized Student-t MLE")
    print(f"data file: {path}")
    print(f"nobs: {x.size}")
    print(f"nu: {nu}")
    print(f"location estimated: {location:.6f}")
    print(f"scale estimated: {scale:.6f}")
    print(f"log-likelihood: {llf:.3f}")
    print(f"optimizer success: {result.success}")
    print(f"optimizer iterations: {result.nit}")
    print(f"module import wall time: { _import_elapsed:.6f} seconds")
    print(f"data read wall time: {read_elapsed:.6f} seconds")
    print(f"fit wall time: {fit_elapsed:.6f} seconds")
    print(f"total wall time: {total_elapsed:.6f} seconds")


if __name__ == "__main__":
    main()

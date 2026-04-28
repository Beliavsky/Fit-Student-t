"""Read fixed-nu Student-t data and fit it by calling Fortran with ctypes.

The default binary input format is int32 nobs, int32 nu, then float64
observations. Text input with comment metadata is also supported when a
``.txt`` path is supplied; only ``# nobs: ...`` and ``# nu: ...`` are used.
The Fortran shared library is expected to export ``fit_t_c`` from
``fit_t_ctypes.f90``.
"""

_import_start = __import__("time").perf_counter()

import ctypes
import platform
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

_timer = __import__("time").perf_counter
_import_elapsed = _timer() - _import_start
_program_start = _import_start

DEFAULT_DATA = Path("fit_density_student_t_data.bin")
DEFAULT_DLL = Path("fit_t_ctypes.dll")
DEFAULT_MAKEFILE = Path("Makefile")
MAX_NOBS = 10**6
PRINT_PLATFORM_INFO = True

METHODS = (
    (0, "Nelder-Mead using density only"),
    (1, "BFGS using density and first derivative"),
    (2, "Damped Newton using density and first two derivatives"),
    (3, "SciPy Nelder-Mead using density only"),
    (4, "SciPy L-BFGS-B using density and first derivative"),
    (5, "SciPy trust-exact using density and first two derivatives"),
)
RUN_METHODS = [0, 1, 2, 3, 4, 5] # [0, 1, 2, 3, 4, 5]
METHOD_TIMING_KEYS = {
    0: ("Nelder-Mead", "Fortran"),
    1: ("1st derivative", "Fortran"),
    2: ("2nd derivative", "Fortran"),
    3: ("Nelder-Mead", "Python"),
    4: ("1st derivative", "Python"),
    5: ("2nd derivative", "Python"),
}


def print_platform_info():
    fortran_compiler, fortran_flags = read_fortran_build_settings(DEFAULT_MAKEFILE)
    print("")
    print("Platform information")
    print(f"Python: {sys.version.split()[0]} ({platform.python_implementation()})")
    print(f"OS: {platform.platform()}")
    print(f"machine: {platform.machine()}")
    print(f"processor: {platform.processor()}")
    print(f"CPU count: {os_cpu_count()}")
    print(f"NumPy: {np.__version__}")
    print(f"pandas: {pd.__version__}")
    print(f"SciPy: {stats.__version__ if hasattr(stats, '__version__') else scipy_version()}")
    print(f"Fortran compiler: {fortran_compiler}")
    print(f"Fortran compiler version: {fortran_compiler_version(fortran_compiler)}")
    print(f"Fortran compiler options: {fortran_flags}")


def read_fortran_build_settings(path):
    compiler = "unknown"
    flags = "unknown"
    try:
        with path.open("r", encoding="utf-8") as handle:
            for line in handle:
                stripped = line.strip()
                if stripped.startswith("FC") and "=" in stripped:
                    compiler = stripped.split("=", 1)[1].strip()
                elif stripped.startswith("FFLAGS") and "=" in stripped:
                    flags = stripped.split("=", 1)[1].strip()
    except OSError:
        pass
    return compiler, flags


def fortran_compiler_version(compiler):
    if compiler == "unknown":
        return "unknown"
    try:
        result = subprocess.run(
            [compiler, "--version"],
            check=False,
            capture_output=True,
            text=True,
            timeout=5,
        )
    except Exception:
        return "unknown"
    first_line = result.stdout.splitlines()[0] if result.stdout else ""
    return first_line if first_line else "unknown"


def os_cpu_count():
    try:
        return __import__("os").cpu_count()
    except Exception:
        return "unknown"


def scipy_version():
    try:
        return __import__("scipy").__version__
    except Exception:
        return "unknown"

def read_student_t_data(path, max_nobs=None):
    if path.suffix.lower() == ".bin":
        with path.open("rb") as handle:
            header = np.fromfile(handle, dtype=np.int32, count=2)
            if header.size != 2:
                raise ValueError(f"{path} does not contain the two-int32 binary header")
            nobs, nu = map(int, header)
            read_nobs = requested_nobs(nobs, max_nobs)
            data = np.fromfile(handle, dtype=np.float64, count=read_nobs)
        if data.size != read_nobs:
            raise ValueError(f"{path} contains {data.size} readable observations, expected {read_nobs}")
        return np.ascontiguousarray(data, dtype=np.float64), nu, nobs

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

    nobs = int(metadata["nobs"])
    read_nobs = requested_nobs(nobs, max_nobs)
    data = np.loadtxt(path, comments="#", dtype=np.float64, max_rows=read_nobs)
    if data.size != read_nobs:
        raise ValueError(f"{path} contains {data.size} readable observations, expected {read_nobs}")
    return np.ascontiguousarray(data, dtype=np.float64), int(metadata["nu"]), nobs


def requested_nobs(file_nobs, max_nobs):
    if max_nobs is None:
        return file_nobs
    if max_nobs <= 0:
        raise ValueError("MAX_NOBS must be positive or None")
    return min(file_nobs, int(max_nobs))


def load_fortran_library(path):
    lib = ctypes.CDLL(str(path.resolve()))
    lib.fit_t_c.argtypes = [
        ctypes.c_int,
        np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags="C_CONTIGUOUS"),
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.fit_t_c.restype = None
    return lib


def fit_with_fortran(lib, x, nu, method):
    location = ctypes.c_double()
    scale = ctypes.c_double()
    log_likelihood = ctypes.c_double()
    n_iter = ctypes.c_int()
    status = ctypes.c_int()

    lib.fit_t_c(
        ctypes.c_int(x.size),
        x,
        ctypes.c_int(nu),
        ctypes.c_int(method),
        ctypes.byref(location),
        ctypes.byref(scale),
        ctypes.byref(log_likelihood),
        ctypes.byref(n_iter),
        ctypes.byref(status),
    )
    return location.value, scale.value, log_likelihood.value, n_iter.value, status.value


def fit_with_scipy_nelder(x, nu):
    s = np.sqrt((nu - 2.0) / nu)

    def objective(theta):
        location = theta[0]
        scale = np.exp(theta[1])
        z = (x - location) / scale
        t = z / s
        return x.size * np.log(scale * s) - np.sum(stats.t.logpdf(t, df=nu))

    start = np.array([np.mean(x), np.log(np.std(x, ddof=1))])
    result = optimize.minimize(
        objective,
        start,
        method="Nelder-Mead",
        options={"xatol": 1.0e-8, "fatol": 1.0e-8, "maxiter": 1000},
    )
    return result.x[0], np.exp(result.x[1]), -result.fun, result.nit, int(not result.success)


def fit_with_scipy_score(x, nu):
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
    return result.x[0], np.exp(result.x[1]), -result.fun, result.nit, int(not result.success)


def fit_with_scipy_hess(x, nu):
    s = np.sqrt((nu - 2.0) / nu)
    nu_s2 = nu * s * s

    def value_grad_hess(theta):
        location = theta[0]
        scale = np.exp(theta[1])
        z = (x - location) / scale
        t = z / s
        nll = x.size * np.log(scale * s) - np.sum(stats.t.logpdf(t, df=nu))

        d = nu_s2 + z * z
        score = -(nu + 1.0) * z / d
        score_deriv = -(nu + 1.0) * (nu_s2 - z * z) / (d * d)

        grad = np.array([
            np.sum(score / scale),
            x.size + np.sum(z * score),
        ])
        hess = np.array([
            [-np.sum(score_deriv / (scale * scale)),
             -np.sum((score + z * score_deriv) / scale)],
            [0.0,
             -np.sum(z * score + z * z * score_deriv)],
        ])
        hess[1, 0] = hess[0, 1]
        return nll, grad, hess

    def objective(theta):
        return value_grad_hess(theta)[0]

    def gradient(theta):
        return value_grad_hess(theta)[1]

    def hessian(theta):
        return value_grad_hess(theta)[2]

    start = np.array([np.mean(x), np.log(np.std(x, ddof=1))])
    result = optimize.minimize(
        objective,
        start,
        jac=gradient,
        hess=hessian,
        method="trust-exact",
        options={"gtol": 1.0e-6, "maxiter": 200},
    )
    return result.x[0], np.exp(result.x[1]), -result.fun, result.nit, int(not result.success)


def main():
    data_path = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_DATA
    dll_path = Path(sys.argv[2]) if len(sys.argv) > 2 else DEFAULT_DLL

    read_start = _timer()
    x, nu, file_nobs = read_student_t_data(data_path, MAX_NOBS)
    read_elapsed = _timer() - read_start

    run_fortran = any(method in (0, 1, 2) for method in RUN_METHODS)
    if run_fortran:
        load_start = _timer()
        lib = load_fortran_library(dll_path)
        load_elapsed = _timer() - load_start
    else:
        lib = None
        load_elapsed = 0.0

    print("xfit_t_ctypes.py: fixed-nu standardized Student-t MLE via Fortran ctypes")
    print(f"data file: {data_path}")
    print(f"Fortran library: {dll_path}")
    print(f"nobs in file: {file_nobs}")
    print(f"max nobs to read: {MAX_NOBS}")
    print(f"nobs actually read: {x.size}")
    print(f"nu: {nu}")
    if PRINT_PLATFORM_INFO:
        print_platform_info()

    method_labels = dict(METHODS)
    timing_table = pd.DataFrame(
        np.nan,
        index=["Nelder-Mead", "1st derivative", "2nd derivative"],
        columns=["Fortran", "Python"],
    )
    for method in RUN_METHODS:
        if method not in method_labels:
            raise ValueError(f"unknown method code in RUN_METHODS: {method}")
        label = method_labels[method]
        fit_start = _timer()
        if method == 3:
            location, scale, llf, n_iter, status = fit_with_scipy_nelder(x, nu)
        elif method == 4:
            location, scale, llf, n_iter, status = fit_with_scipy_score(x, nu)
        elif method == 5:
            location, scale, llf, n_iter, status = fit_with_scipy_hess(x, nu)
        else:
            location, scale, llf, n_iter, status = fit_with_fortran(lib, x, nu, method)
        fit_elapsed = _timer() - fit_start

        print("")
        print(label)
        print(f"location estimated: {location:12.6f}")
        print(f"scale estimated:    {scale:12.6f}")
        print(f"log-likelihood: {llf:.3f}")
        print(f"iterations: {n_iter}")
        print(f"status: {status}")
        print(f"fit wall time elapsed: {fit_elapsed:10.6f} seconds")
        algorithm, language = METHOD_TIMING_KEYS[method]
        timing_table.loc[algorithm, language] = fit_elapsed

    timing_table["Python/Fortran"] = timing_table["Python"] / timing_table["Fortran"]
    geom_row = {}
    for column in timing_table.columns:
        values = timing_table[column].dropna()
        values = values[values > 0.0]
        if values.empty:
            geom_row[column] = np.nan
        else:
            geom_row[column] = np.exp(np.mean(np.log(values)))
    timing_table.loc["Geometric average"] = geom_row

    total_elapsed = _timer() - _program_start
    total_times = pd.Series(
        {
            "Fortran fit": timing_table.loc[
                timing_table.index != "Geometric average", "Fortran"
            ].sum(skipna=True),
            "Python fit": timing_table.loc[
                timing_table.index != "Geometric average", "Python"
            ].sum(skipna=True),
            "module import": _import_elapsed,
            "data read": read_elapsed,
            "Fortran library load": load_elapsed,
            "total": total_elapsed,
        }
    )
    print("")
    print("Fit wall time elapsed by algorithm and language (seconds)")
    print(timing_table.to_string(float_format=lambda value: f"{value:.4f}"))
    print("")
    print("Total wall times (seconds)")
    print(total_times.to_string(float_format=lambda value: f"{value:.4f}"))


if __name__ == "__main__":
    main()

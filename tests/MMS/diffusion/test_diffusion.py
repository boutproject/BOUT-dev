#!/usr/bin/env python3

# MMS test of a 1D diffusion equation: run at a series of resolutions
# and check that the error in the solution converges at second order

from pathlib import Path

import numpy as np
import pytest
from boutdata.collect import collect
from boututils.run_wrapper import launch_safe

# List of NX values to use
nxlist = [4, 8, 16, 32, 64, 128]

nout = 1
timestep = 0.1

nproc = 1

# Expected convergence order of the l-2 error norm, and allowed deviation
expected_order = 2.0
order_tolerance = 0.2

def run_case(nx: int) -> tuple[float, float]:
    """Run the model with mesh:nx=nx, and return the l-2 (RMS) and
    l-inf (maximum) norms of the error at the final time"""

    args = f"mesh:nx={nx} nout={nout} timestep={timestep}"
    print(f"Running with {args}")

    # Delete old data
    for dump_file in Path("data").glob("BOUT.dmp.*.nc"):
        dump_file.unlink()

    _, out = launch_safe(f"./cyto {args}", nproc=nproc, pipe=True)

    # Save output to log file
    with open(f"run.log.{nx}", "w") as f:
        f.write(out)

        E_N = collect("E_N", tind=[nout, nout], path="data", info=False)
        E_N = E_N[0, :, 0, 0]

        # Average error over domain, not including guard cells
        l2 = np.sqrt(np.mean(E_N[1:-1] ** 2))
        linf = np.max(np.abs(E_N[1:-1]))

        print(f"Error norm: l-2 {l2:e} l-inf {linf:e}")
    return l2, linf


def plot_errors(dx, error_2, error_inf, order):
    """Save a plot of the error scaling to norm.pdf in the run directory.
    This is only a diagnostic, so it's skipped if matplotlib is missing"""
    try:
        # Use Figure directly rather than pyplot, so the plot doesn't
        # depend on the current (possibly interactive) backend
        from matplotlib.figure import Figure
    except ImportError:
        return

    fig = Figure()
    ax = fig.subplots()

    ax.plot(dx, error_2, "-o", label=r"$l^2$")
    ax.plot(dx, error_inf, "-x", label=r"$l^\infty$")
    ax.plot(dx, error_2[-1] * (dx / dx[-1]) ** order, "--", label=f"Order {order:.1f}")

    ax.legend(loc="upper left")
    ax.grid()

    ax.set_yscale("log")
    ax.set_xscale("log")

    ax.set_xlabel(r"Mesh spacing $\delta x$")
    ax.set_ylabel("Error norm")

    fig.savefig("norm.pdf")


def test_diffusion():
    errors = np.array([run_case(nx) for nx in nxlist])
    error_2 = errors[:, 0]  # The L2 error (RMS)
    error_inf = errors[:, 1]  # The maximum error

    # Calculate grid spacing
    dx = 1.0 / (np.array(nxlist) - 2.0)

    order = np.log(error_2[-1] / error_2[-2]) / np.log(dx[-1] / dx[-2])
    print(f"Convergence order = {order:f}")

    plot_errors(dx, error_2, error_inf, order)

    assert order == pytest.approx(expected_order, abs=order_tolerance), (
        f"l-2 error converges at order {order:.3f}, "
        f"expected {expected_order} ± {order_tolerance}"
    )

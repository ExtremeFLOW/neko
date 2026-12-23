"""Time accuracy of the scalar with rho * cp varying in time.

A box is periodic in x and z. The fluid is at rest, and the scalar starts at
zero. Either the density of the fluid or the specific heat capacity of the
scalar is 1 + 5t, the other one is 1. The density is set by the fluid, which is
advanced before the scalar in each time step. There are two ways to drive the
scalar, with an exact solution for each.

- A source term of 1 per unit rho * cp with zero flux on the boundaries. Then
  rho cp ds/dt = rho cp, so s = t. The source is an explicit term, extrapolated
  in time after being multiplied by rho * cp.
- A flux of 1 through both boundaries. The balance for the volume average is
  rho cp d<s>/dt = 2, so <s> = 2 ln(1 + 5t) / 5. The material properties only
  enter the time derivative.

Both must converge with second order in the time step.
"""

import json
import math
import re
import subprocess
from os.path import abspath, dirname, join

import pytest

import conftest
from testlib import (
    configure_nprocs,
    get_genmeshbox,
    get_makeneko,
    run_neko,
)

USER_FILE = join(
    dirname(abspath(__file__)), "test_scalar_material_properties.f90"
)
SOLVER_TOLERANCE = {"dp": 1.0e-11, "sp": 1.0e-7}
TIMESTEPS = (0.02, 0.01)
MIN_ORDER = 1.7


@pytest.fixture(scope="module")
def build(tmp_path_factory):
    """Build the user file and generate the mesh once for all cases."""
    build_dir = tmp_path_factory.mktemp("scalar_material_properties")

    result = subprocess.run(
        [get_makeneko(), USER_FILE],
        cwd=build_dir,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr

    result = subprocess.run(
        [
            get_genmeshbox(),
            "0", "1", "0", "1", "0", "1",
            "3", "3", "3",
            ".true.", ".false.", ".true.",
        ],
        cwd=build_dir,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr

    return build_dir


def make_case(mesh, output_dir, varying, forcing, dt, start_time, end_time):
    def solver(type, preconditioner):
        return {
            "type": type,
            "preconditioner": {"type": preconditioner},
            "projection_space_size": 0,
            "absolute_tolerance": SOLVER_TOLERANCE[conftest.RP],
            "max_iterations": 500,
        }

    case = {
        "version": 1,
        "varying": varying,
        "case": {
            "mesh_file": str(mesh),
            "output_directory": str(output_dir),
            "output_at_end": False,
            "output_boundary": False,
            "output_checkpoints": False,
            "time": {
                "start_time": start_time,
                "end_time": end_time,
                "timestep": dt,
            },
            "numerics": {
                "time_order": 2,
                "polynomial_order": 3,
                "dealias": False,
            },
            "fluid": {
                "scheme": "pnpn",
                "advection": False,
                "material_properties_variation": (
                    "time_dependent" if varying == "rho" else "constant"
                ),
                "output_control": "never",
                "initial_condition": {
                    "type": "uniform",
                    "value": [0.0, 0.0, 0.0],
                },
                "velocity_solver": solver("cg", "jacobi"),
                "pressure_solver": solver("gmres", "hsmg"),
                "boundary_conditions": [
                    {
                        "type": "no_slip",
                        "zone_indices": [3, 4],
                    }
                ],
            },
            "scalar": {
                "name": "s",
                "output_control": "never",
                "initial_condition": {"type": "uniform", "value": 0.0},
                "solver": solver("cg", "jacobi"),
                "boundary_conditions": [
                    {
                        "type": "neumann",
                        "flux": 1.0 if forcing == "flux" else 0.0,
                        "zone_indices": [3, 4],
                    }
                ],
            },
        },
    }
    if forcing == "source":
        case["case"]["scalar"]["source_terms"] = [
            {"type": "constant", "values": [1.0]}
        ]
    return case


def mean_scalar(launcher_script, log_file, build, run_dir, *args):
    """Run a case and return the final volume average of s."""
    run_dir.mkdir()
    case_file = run_dir / "scalar_material_properties.case"
    case_file.write_text(
        json.dumps(make_case(build / "box.nmsh", run_dir, *args), indent=2)
    )

    result = run_neko(
        launcher_script,
        configure_nprocs(1),
        str(case_file),
        str(build / "neko"),
        log_file,
    )
    assert result.returncode == 0, f"neko failed, see {log_file}"

    with open(log_file) as f:
        matches = re.findall(r"Mean s:\s+(\S+)\s+(\S+)", f.read())
    assert matches, f"no mean scalar in {log_file}"
    t, s_mean = map(float, matches[-1])
    assert t == pytest.approx(args[-1]), f"last mean scalar at t = {t}"
    return s_mean


# The run starting at t = 1 checks that the material properties at the starting
# time, and not at t = 0, are used in the first time step.
@pytest.mark.parametrize("start_time", [0.0, 1.0])
@pytest.mark.parametrize("forcing", ["source", "flux"])
@pytest.mark.parametrize("varying", ["rho", "cp"])
def test_rho_cp_time_order(
    launcher_script, log_file, build, tmp_path, varying, forcing, start_time
):
    """The error for rho * cp varying in time is of second order."""
    end_time = start_time + 0.2
    if forcing == "source":
        expected = end_time - start_time
    else:
        expected = 0.4 * math.log(
            (1.0 + 5.0 * end_time) / (1.0 + 5.0 * start_time)
        )

    errors = [
        abs(
            mean_scalar(
                launcher_script, log_file, build, tmp_path / f"run_{i}",
                varying, forcing, dt, start_time, end_time,
            )
            - expected
        )
        for i, dt in enumerate(TIMESTEPS)
    ]

    order = math.log(errors[0] / errors[1]) / math.log(
        TIMESTEPS[0] / TIMESTEPS[1]
    )
    assert order > MIN_ORDER, f"errors {errors}, observed order {order}"

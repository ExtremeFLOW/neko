"""Time accuracy of the fluid with a density that varies in time.

A box is periodic in x and z. The fluid starts at rest and there is no
advection, so u = u(y, t) and v = w = p = 0. The density is rho = 1 + 5t. There
are two ways to drive the flow, with an exact solution for each.

- A body force of 1 per unit mass with zero traction on the boundaries. Then
  rho du/dt = rho, so u = t. The force is an explicit term, extrapolated in time
  after being multiplied by the density.
- A traction of 1 on both boundaries. The x-momentum balance for the volume
  average is rho d<u>/dt = 2, so <u> = 2 ln(1 + 5t) / 5. The density only enters
  the time derivative.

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
    dirname(abspath(__file__)), "test_fluid_material_properties.f90"
)
SOLVER_TOLERANCE = {"dp": 1.0e-11, "sp": 1.0e-7}
TIMESTEPS = (0.02, 0.01)
MIN_ORDER = 1.7


@pytest.fixture(scope="module")
def build(tmp_path_factory):
    """Build the user file and generate the mesh once for all cases."""
    build_dir = tmp_path_factory.mktemp("fluid_material_properties")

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


def make_case(mesh, output_dir, variation, forcing, dt, start_time, end_time):
    full_stress = variation == "field"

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
                "material_properties_variation": variation,
                "full_stress_formulation": full_stress,
                "output_control": "never",
                "initial_condition": {
                    "type": "uniform",
                    "value": [0.0, 0.0, 0.0],
                },
                "velocity_solver": solver(
                    "coupled_cg" if full_stress else "cg", "jacobi"
                ),
                "pressure_solver": solver("gmres", "hsmg"),
                "boundary_conditions": [
                    {
                        "velocity": {
                            "type": "neumann",
                            "flux": [
                                1.0 if forcing == "traction" else 0.0,
                                0.0,
                                0.0,
                            ],
                        },
                        "pressure": {"type": "zero_dirichlet"},
                        "zone_indices": [3, 4],
                    }
                ],
            },
        },
    }
    if forcing == "body_force":
        case["case"]["fluid"]["source_terms"] = [
            {"type": "constant", "values": [1.0, 0.0, 0.0]}
        ]
    return case


def mean_velocity(launcher_script, log_file, build, run_dir, *args):
    """Run a case and return the final volume average of u."""
    run_dir.mkdir()
    case_file = run_dir / "fluid_material_properties.case"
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
        matches = re.findall(r"Mean u:\s+(\S+)\s+(\S+)", f.read())
    assert matches, f"no mean velocity in {log_file}"
    t, u_mean = map(float, matches[-1])
    assert t == pytest.approx(args[-1]), f"last mean velocity at t = {t}"
    return u_mean


# The run starting at t = 1 checks that the density at the starting time, and
# not at t = 0, is used in the first time step.
@pytest.mark.parametrize("start_time", [0.0, 1.0])
@pytest.mark.parametrize("forcing", ["body_force", "traction"])
@pytest.mark.parametrize("variation", ["time_dependent", "field"])
def test_density_time_order(
    launcher_script, log_file, build, tmp_path, variation, forcing, start_time
):
    """The error for a density varying in time is of second order."""
    end_time = start_time + 0.2
    if forcing == "body_force":
        expected = end_time - start_time
    else:
        expected = 0.4 * math.log(
            (1.0 + 5.0 * end_time) / (1.0 + 5.0 * start_time)
        )

    errors = [
        abs(
            mean_velocity(
                launcher_script, log_file, build, tmp_path / f"run_{i}",
                variation, forcing, dt, start_time, end_time,
            )
            - expected
        )
        for i, dt in enumerate(TIMESTEPS)
    ]

    order = math.log(errors[0] / errors[1]) / math.log(
        TIMESTEPS[0] / TIMESTEPS[1]
    )
    assert order > MIN_ORDER, f"errors {errors}, observed order {order}"

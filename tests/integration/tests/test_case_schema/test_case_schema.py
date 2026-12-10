import json
from pathlib import Path
import re
import subprocess
import sys

import json5
import pytest


REPO_ROOT = Path(__file__).resolve().parents[4]
VALIDATOR = REPO_ROOT / "contrib" / "validate_case_schema.py"
EXAMPLES_DIR = REPO_ROOT / "examples"
TESTS_DIR = REPO_ROOT / "tests"
CASE_FILES = (
    sorted(EXAMPLES_DIR.rglob("*.case"))
    + sorted(EXAMPLES_DIR.rglob("*.json"))
    + sorted(TESTS_DIR.rglob("*.case"))
)


@pytest.mark.parametrize(
    "case_file",
    CASE_FILES,
    ids=lambda path: path.relative_to(REPO_ROOT).as_posix(),
)
def test_example_case_schema(case_file):
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, (
        f"schema validation failed for {case_file}\n"
        f"stdout:\n{result.stdout}\n"
        f"stderr:\n{result.stderr}"
    )


@pytest.mark.parametrize(
    "property_path",
    [
        ("case", "load_balance"),
        ("case", "joblimit"),
        ("case", "output_format"),
        ("case", "fluid", "variable_material_properties"),
    ],
)
def test_rejects_known_ignored_properties(tmp_path, property_path):
    with (EXAMPLES_DIR / "tgv" / "tgv.case").open(encoding="utf-8") as handle:
        data = json5.load(handle)

    target = data
    for key in property_path[:-1]:
        target = target[key]
    target[property_path[-1]] = False

    case_file = tmp_path / "invalid.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode != 0


@pytest.mark.parametrize(
    "property_name", ["c_avisc_low", "c_avisc_entropy"]
)
def test_rejects_legacy_artificial_viscosity_parameters(
    tmp_path, property_name
):
    with (EXAMPLES_DIR / "tgv" / "tgv.case").open(encoding="utf-8") as handle:
        data = json5.load(handle)

    data["case"]["numerics"][property_name] = 0.5
    case_file = tmp_path / "invalid.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode != 0
    assert property_name in result.stdout


def test_allows_user_extension_properties(tmp_path):
    with (EXAMPLES_DIR / "tgv" / "tgv.case").open(encoding="utf-8") as handle:
        data = json5.load(handle)
    data["case"]["fluid"]["user_parameter"] = 42

    case_file = tmp_path / "custom.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stdout + result.stderr


def test_allows_custom_fluid_scheme(tmp_path):
    with (EXAMPLES_DIR / "tgv" / "tgv.case").open(encoding="utf-8") as handle:
        data = json5.load(handle)
    data["case"]["fluid"]["scheme"] = "custom_fluid_scheme"

    case_file = tmp_path / "custom_fluid_scheme.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stdout + result.stderr


def test_allows_custom_scalar_pnpn_boundary_condition(tmp_path):
    with (EXAMPLES_DIR / "scalar_mms" / "scalar_mms.case").open(
        encoding="utf-8"
    ) as handle:
        data = json5.load(handle)

    boundary = data["case"]["scalar"]["boundary_conditions"][0]
    boundary.clear()
    boundary.update(
        {
            "type": "custom_scalar_bc",
            "zone_indices": [1],
            "custom_parameter": 2.0,
        }
    )

    case_file = tmp_path / "custom_scalar_bc.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stdout + result.stderr


def test_rejects_custom_properties_for_builtin_scalar_bc(tmp_path):
    with (EXAMPLES_DIR / "scalar_mms" / "scalar_mms.case").open(
        encoding="utf-8"
    ) as handle:
        data = json5.load(handle)

    boundary = data["case"]["scalar"]["boundary_conditions"][0]
    boundary["custom_parameter"] = 2.0

    case_file = tmp_path / "invalid_scalar_bc.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode != 0


@pytest.mark.parametrize(
    "example, property_path, value",
    [
        ("tgv/tgv.case",
         ("case", "fluid", "initial_condition", "amplitude"), 1.0),
        ("scalar_mms/scalar_mms.case",
         ("case", "scalar", "initial_condition", "value"), 1.0),
        ("scalar_mms/scalar_mms.case",
         ("case", "scalar", "boundary_conditions", 0),
         {"type": "user_dirichlet", "zone_indices": [1],
          "custom_parameter": 2.0}),
        ("scalar_mms/scalar_mms.case",
         ("case", "scalar", "boundary_conditions", 1),
         {"type": "user_neumann", "zone_indices": [2],
          "custom_parameter": 2.0}),
        ("cylinder/cylinder.case",
         ("case", "fluid", "boundary_conditions", 0),
         {"type": "user_velocity", "zone_indices": [1],
          "profile": "parabolic"}),
        ("tgv/tgv.case",
         ("case", "fluid", "source_terms"),
         [{"type": "user", "custom_parameter": 2.0}]),
        ("tgv/tgv.case", ("postprocess",), {"tool": "custom"}),
    ],
    ids=[
        "fluid_user_initial_condition",
        "scalar_user_initial_condition",
        "user_dirichlet",
        "user_neumann",
        "user_velocity",
        "user_source_term",
        "top_level_section",
    ],
)
def test_allows_custom_keys_in_user_components(
    tmp_path, example, property_path, value
):
    """User-defined components take parameters the user file defines, and
    other tools may add sections next to the case."""
    with (EXAMPLES_DIR / example).open(encoding="utf-8") as handle:
        data = json5.load(handle)

    target = data
    for key in property_path[:-1]:
        target = target[key]
    target[property_path[-1]] = value

    case_file = tmp_path / "custom.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stdout + result.stderr


def validate_tgv_simcomp(tmp_path, simcomp):
    with (EXAMPLES_DIR / "tgv" / "tgv.case").open(encoding="utf-8") as handle:
        data = json5.load(handle)
    data["case"]["simulation_components"].append(simcomp)

    case_file = tmp_path / "simcomp.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    return subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )


def test_allows_injected_simcomp_type(tmp_path):
    """A simcomp type registered with register_simulation_component takes
    the parameters its own module defines."""
    result = validate_tgv_simcomp(
        tmp_path,
        {"type": "my_simcomp", "compute_control": "tsteps",
         "compute_value": 1, "custom_parameter": 2.0},
    )

    assert result.returncode == 0, result.stdout + result.stderr


def test_rejects_invalid_base_keys_in_injected_simcomp(tmp_path):
    result = validate_tgv_simcomp(
        tmp_path, {"type": "my_simcomp", "compute_control": "sometimes"}
    )

    assert result.returncode != 0


def test_rejects_custom_keys_in_builtin_initial_condition(tmp_path):
    with (EXAMPLES_DIR / "cylinder" / "cylinder.case").open(
        encoding="utf-8"
    ) as handle:
        data = json5.load(handle)

    data["case"]["fluid"]["initial_condition"]["custom_parameter"] = 2.0

    case_file = tmp_path / "invalid_initial_condition.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode != 0


def test_rejects_real_encoding_for_integer_controller_value(tmp_path):
    with (EXAMPLES_DIR / "rayleigh_benard_cylinder" / "rayleigh.case").open(
        encoding="utf-8"
    ) as handle:
        data = json5.load(handle)
    data["case"]["fluid"]["output_value"] = 10.0

    case_file = tmp_path / "invalid.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode != 0


def test_rejects_integer_encoding_for_real_parameter(tmp_path):
    with (EXAMPLES_DIR / "api" / "c" / "cylinder.case").open(
        encoding="utf-8"
    ) as handle:
        data = json5.load(handle)
    data["case"]["fluid"]["Re"] = 200

    case_file = tmp_path / "invalid.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode != 0


def test_rejects_integer_encoding_in_real_array(tmp_path):
    # The first boundary condition is a velocity_value, whose value is real
    with (EXAMPLES_DIR / "cylinder" / "cylinder.case").open(
        encoding="utf-8"
    ) as handle:
        data = json5.load(handle)
    boundary = data["case"]["fluid"]["boundary_conditions"][0]
    boundary["value"] = [1, 0, 0]

    case_file = tmp_path / "invalid.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode != 0


@pytest.mark.parametrize(
    "boundary_type",
    ["outflow", "normal_outflow", "outflow+user", "normal_outflow+user"],
)
@pytest.mark.parametrize("property_name", ["delta", "velocity_scale"])
def test_rejects_dong_parameters_for_non_dong_outflow(
    tmp_path, boundary_type, property_name
):
    with (EXAMPLES_DIR / "cylinder" / "cylinder.case").open(
        encoding="utf-8"
    ) as handle:
        data = json5.load(handle)

    boundary = data["case"]["fluid"]["boundary_conditions"][1]
    boundary["type"] = boundary_type
    boundary[property_name] = 0.1

    case_file = tmp_path / "invalid.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode != 0


@pytest.mark.parametrize("boundary_type", ["outflow+dong", "normal_outflow+dong"])
def test_allows_dong_outflow_parameters(tmp_path, boundary_type):
    with (EXAMPLES_DIR / "cylinder" / "cylinder.case").open(
        encoding="utf-8"
    ) as handle:
        data = json5.load(handle)

    boundary = data["case"]["fluid"]["boundary_conditions"][1]
    boundary["type"] = boundary_type
    if boundary_type == "normal_outflow+dong":
        boundary["value"] = [1.0, 0.0, 0.0]
    boundary["delta"] = 0.01
    boundary["velocity_scale"] = 1.0

    case_file = tmp_path / "valid.case"
    case_file.write_text(json.dumps(data), encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(case_file)],
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stdout + result.stderr


def collect_const_values(value, property_name):
    values = set()
    if isinstance(value, dict):
        property_schema = value.get(property_name)
        if isinstance(property_schema, dict) and "const" in property_schema:
            values.add(property_schema["const"])
        for child in value.values():
            values.update(collect_const_values(child, property_name))
    elif isinstance(value, list):
        for child in value:
            values.update(collect_const_values(child, property_name))
    return values


def factory_case_values(path):
    source = path.read_text(encoding="utf-8")
    return set(re.findall(r"case \([\"']([^\"']+)[\"']\)", source))


def referenced_definition_consts(schema, union_name, property_name):
    definition = schema["$defs"][union_name]
    property_schema = definition.get("properties", {}).get(property_name, {})
    if "const" in property_schema:
        return {property_schema["const"]}

    values = set()
    for variant in definition["oneOf"]:
        definition_name = variant["$ref"].removeprefix("#/$defs/")
        values.update(
            referenced_definition_consts(schema, definition_name, property_name)
        )
    return values


def test_all_builtin_simcomps_have_schemas():
    runtime_types = factory_case_values(
        REPO_ROOT / "src/simulation_components/simulation_component_fctry.f90"
    )
    with (REPO_ROOT / "doc/schemas/simulation-components.schema.json").open(
        encoding="utf-8"
    ) as handle:
        schema = json.load(handle)
    refs = json.dumps(schema["$defs"]["simulationComponent"])
    schema_types = set(re.findall(r"urn:neko:schema:simcomps:([^#]+)#", refs))
    custom_schemas = [
        branch
        for branch in schema["$defs"]["simulationComponent"]["oneOf"]
        if "not" in branch
    ]
    assert len(custom_schemas) == 1
    excluded_custom_types = set(
        custom_schemas[0]["not"]["properties"]["type"]["enum"]
    )

    assert schema_types == runtime_types == excluded_custom_types


def test_all_builtin_scalar_pnpn_bc_types_have_schemas():
    runtime_types = factory_case_values(
        REPO_ROOT / "src/scalar/scalar_pnpn_bc_fctry.f90"
    )
    with (REPO_ROOT / "doc/schemas/scalar.schema.json").open(
        encoding="utf-8"
    ) as handle:
        schema = json.load(handle)
    schema_types = collect_const_values(
        schema["$defs"]["scalarBoundaryCondition"], "type"
    )
    custom_schema = schema["$defs"]["scalarBoundaryCondition"]["oneOf"][-1]
    excluded_custom_types = set(
        custom_schema["not"]["properties"]["type"]["enum"]
    )

    assert schema_types == runtime_types == excluded_custom_types


@pytest.mark.parametrize(
    ("factory", "schema", "property_name", "extra_runtime_types"),
    [
        (
            "src/fluid/fluid_base_fctry.f90",
            "doc/schemas/fluid.schema.json",
            "scheme",
            set(),
        ),
        (
            "src/wall_models/wall_model_fctry.f90",
            "doc/schemas/fluid-pnpn-boundary-conditions.schema.json",
            "model",
            set(),
        ),
        (
            "src/source_terms/source_term_fctry.f90",
            "doc/schemas/source-terms.schema.json",
            "type",
            {"user"},
        ),
        (
            "src/mesh/point_zone_fctry.f90",
            "doc/schemas/point-zones.schema.json",
            "geometry",
            {"combine"},
        ),
    ],
)
def test_all_builtin_factory_types_have_schemas(
    factory, schema, property_name, extra_runtime_types
):
    runtime_types = factory_case_values(REPO_ROOT / factory) | extra_runtime_types
    with (REPO_ROOT / schema).open(encoding="utf-8") as handle:
        schema_data = json.load(handle)
    if schema == "doc/schemas/source-terms.schema.json":
        schema_types = referenced_definition_consts(
            schema_data, "fluidSourceTerm", property_name
        )
    else:
        schema_types = collect_const_values(schema_data, property_name)

    assert schema_types == runtime_types

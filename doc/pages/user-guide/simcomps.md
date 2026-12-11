# Simulation components {#simcomps}

\tableofcontents

## What are simulation components?
Simulation components, or simcomps for short, encapsulate additional
functionalities that may be useful for certain cases but not necessary to run the
solver.
This can include computation and output of additional fields, in-situ
post-processing operations, data sampling, etc.

By design, simulation components can tap into every aspect of the simulation,
so they can be quite powerful.
As the code grows, we expect to add more and more simcomps to the code.

## Adding simulation components to the case
Each simcomp is defined as a single JSON object at are added to an array
of objects called `simulation_components`, which resides directly under the
`case` object.

All simcomps support a `name` keyword in their JSON object. When ommitted, a
default `name` is used, which as a rule coincides with its `type`. There are
exceptions: the default name of `data_streamer` is `data_streamer_simcomp`,
and the default names of the scalar statistics simcomps include the field name,
see the [statistics guide](@ref statistics-guide). However, each simcomp's name
must be unique, so if two or more simcomps of the same type are present in
case, a unique `name` for each must be provided manually.

Besides `type` and `name`, all simcomps accept the following keywords, in
addition to the `compute_` and `output_` ones described
[below](@ref simcomps_execution):

- `order`: An integer setting the position of the simcomp in the execution
  order. When given, the values of all simcomps must be unique and contiguous,
  starting at 1. Simcomps without `order` are placed after those that have it,
  in their order of appearance in the case file. By default, the order of
  appearance is used. The value `-1`, which is also the default, stands for no
  order given. Other values below 1 are not valid.
- `preprocess_control` and `preprocess_value`: Control when the preprocessing
  step of the simcomp is executed. They follow the same rules as the `compute_`
  keywords, including `fluid_output`, and default to `tsteps` and `1`.
- `is_user`: If `true`, no built-in simcomp is created for the entry, i.e. the
  factory returns without allocating one, and `type`, which must still be given,
  can be any non-empty string. Simcomps registered with
  `register_simulation_component` must not set `is_user`, see
  @ref extending. The executor then stops with the error "Simulation component not
  initialized" at the end of the setup, unless the simcomp has been set up by
  the user code. Defaults to `false`.
- `comment`: A free-form string, which may be empty.

## List of simulation components

The following is a list of simulation components that are currently available
in Neko. The list will be updated as new simcomps are added.

- Differential operators
  - Computation of the curl of a vector field \ref simcomp_curl
  - Computation of the gradient of a scalar field \ref simcomp_gradient
  - Computation of the weak gradient of a field \ref simcomp_weak_gradient
  - Computation of the derivative of a scalar field \ref simcomp_derivative
  - Computation of the divergence of a vector field \ref simcomp_divergence
- Computation of \f$ \lambda_2 \f$ \ref simcomp_lambda2
- Probing of fields at selected points \ref simcomp_probes
- Output of registered fields to a file \ref simcomp_field_writer
- Computation of forces and torque on a surface \ref simcomp_force_torque
- Computation of the wall shear stress on labelled zones \ref
  simcomp_wall_shear_stress
- Boundary operations on labelled zones \ref simcomp_boundary_operation
- Total vector flux through labelled zones \ref simcomp_boundary_flux
- Sampling of fields on labelled boundary zones to CSV or HDF5 \ref
  simcomp_boundary_data_writer
- Lagrangian particle tracking \ref simcomp_lagrangian_particles
- Computation of subgrid-scale (SGS) eddy viscosity via a SGS model \ref
  simcomp_les_model
- User defined components, see the `is_user` keyword above
- Fluid statistics simcomp, "fluid_stats", for more details see the
  [statistics guide](@ref statistics-guide)
- Fluid SGS statistics simcomp, "fluid_sgs_stats", for more details see the
  [statistics guide](@ref statistics-guide)
- Scalar statistics simcomp, "scalar_stats", for more details see the
  [statistics guide](@ref statistics-guide). Unless `name` is specified, the
  default simcomp name is `scalar_stats_{field}`, where `field` defaults to `s`,
  so `scalar_stats_s` if no `field` is given.
- Scalar SGS statistics simcomp, "scalar_sgs_stats", for more details see the
  [statistics guide](@ref statistics-guide). Unless `name` is specified, the
  default simcomp name is `scalar_sgs_stats_{field}`.
- User statistics simcomp, "user_stats" \ref user_stats
- Spatial averages of fields \ref simcomp_spatial_average
- Computation of the spectral error indicator \ref simcomp_speri
- Streaming of data for in-situ field manipulation \ref simcomp_data_streamer
- Sub-sampling of fields by changing polynomial order and masking by point
  zones \ref simcomp_field_subsampler
- Computation of the viscous coefficient in artificial viscosity method (AVM)
  via a particular model \ref simcomp_avm

## Controlling execution and file output {#simcomps_execution}
Each simulation component is, by default, executed once per time step to perform
associated computations and output. However, this can be modified by using the
`compute_control` and `compute_value` parameters for the computation and the
`output_control` and `output_value` for the output to disk. The parameters
for the `_control` values are the same as for the fluid and checkpointing.
Additionally, one can set `output_control` to `global` and `never`. The former
will sync the `output_` parameter to that of the fluid. For most components,
choosing `never` suppresses output altogether. If no `output_` parameters are
provided, they are set to be the same as for `compute_`. In order to simplify
the configuration, the `compute_control` can be set to `fluid_output` to sync
the computation to the fluid output. All `_value` keywords can also be strings
pointing to an entry under `constants.scalars`.

The [probes component](@ref simcomp_probes_sampling_output) writes every
computed sample immediately. Its `output_` parameters control HDF5 file
rotation and do not suppress samples or control CSV output. Use
`compute_control: "never"` to disable probe sampling.

For simcomps that compute 3D fields, the output can be either added to the main
`.fld` file, containing velocity and pressure, or saved to a separate file. For
the latter, the `output_filename` keyword should be provided. One can
additionally provide the `output_precision` keyword, which can be set to either
`single` or `double` to control the precision of the written data.

For example, in the `tgv` example case the `curl` component is executed
once per 50 time steps. The `output_` parameters are synced to that, and the
vorticity fields will be added to the main `.fld` file.
~~~~~~~~~~~~~~~{.json}
{
  "type": "curl",
  "name": "curl",
  "fields": ["u", "v", "w"],
  "computed_field": "vorticity",
  "compute_control": "tsteps",
  "compute_value": 50
}
~~~~~~~~~~~~~~~

### Differential operators

There is a set of simcomps that allow one to apply various differential
operators on registered fields. They share common configuration traits. The
field or fields that the operators is applied to us controlled, respectively, by
the `field` or `feilds` keyword. The produced fields are also added to the
registry, and each operator provides a default name. However, it can be
overriden using the `computed_field` keyword. Operators that output a vector
field will register three fields, adding `_x`, `_y`, and `_z` to the base of the
name.

All of these simcomps also support saving the result to `.fld` files. The \ref
simcomp_field_writer simcomp is used for that under the hood, so the associated
JSON keywords can be found in its documentation (`output_filename`,
`output_precision`).

#### derivative {#simcomp_derivative}
Computes the derivative of field along a chosen direction (x, y, or z). The
field to derivate is controlled by the `field` keyword and the direction by the
`direction` keyword. The simcomp will, by default, register the computed
derivative in the registry as `d[field]_d[direction]`, where the values in the
brackets correspond to the choice of the user keywords.

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "derivative",
   "name": "derivative",
   "field": "u",
   "direction": "y",
   "computed_field": "dudy"
 }
 ~~~~~~~~~~~~~~~

#### curl {#simcomp_curl}
Takes a list of three field names from the `fields` keyword, and computes
the curl.  By default, registers the result in `curl_x`, `curl_y` and `curl_z`.

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "curl",
   "name": "curl",
   "fields": ["u", "v", "w"],
   "computed_field": "vorticity"
 }
 ~~~~~~~~~~~~~~~

#### divergence {#simcomp_divergence}
Takes a list of three field names from the `fields` keyword, and computes
the divergence.  By default, registers the result in `divergence`.

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "divergence",
   "name": "divergence",
   "fields": ["u", "v", "w"],
   "computed_field": "continuity"
 }
 ~~~~~~~~~~~~~~~

#### gradient {#simcomp_gradient}
Computes the gradient of a field.
The field to derivate is controlled by the `field` keyword. The simcomp will, by
default, register the computed components of the gradients in the registry as
`gradient_[field]_x`, `gradient_[field]_y`, `gradient_[field]_z` where the
value in the brackets corresponds to the choice of the user keyword.

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "gradient",
   "name": "gradient",
   "field": "u"
 }
 ~~~~~~~~~~~~~~~

#### weak_gradient {#simcomp_weak_gradient}
Computes the weak gradient of a field. The weak gradient is value of the
gradient multiplied by the local value of the mass matrix. This is how a
gradient term appears in the weak formulation of the governing equations. The
field to derivate is controlled by the `field` keyword. The simcomp will, by
default, register the computed components of the gradients in the registry as
`weak_gradient_[field]_x`, `weak_gradient_[field]_y`, `weak_gradient_[field]_z` where the
value in the brackets corresponds to the choice of the user keyword.

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "weak_gradient",
   "name": "weak_gradient",
   "field": "u"
 }
 ~~~~~~~~~~~~~~~

### lambda2 {#simcomp_lambda2}
Computes \f$ \lambda_2 \f$ for the velocity field and stores it in the normal
output files as the first unused field. This means that \f$ \lambda_2 \f$ can be
found in the temperature field in then fld files if running without a scalar and
s1 if neko is run with one scalar. To output in a different `fld` series, use
the `"output_filename"` parameter.

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "lambda2",
   "name": "lambda2"
 }
 ~~~~~~~~~~~~~~~

### boundary_operation {#simcomp_boundary_operation}
Computes boundary operations on one or more labelled boundary zones. The
supported operations are `integral`, `average`, `min`, and `max`. Any subset of
these can be requested. The `integral` and `average` use the facet area weights.

Mandatory fields for this simcomp are:
- `zone_indices`: the labelled boundary zones to include.
- `field_name`: the name of the registered field to integrate.
- `operations`: array containing any subset of `integral`, `average`, `min`,
  and `max`.

Optional fields for this simcomp are:
- `log`: if `true` (default), print the requested operations in the log each
  time the simcomp computes.
- `output_filename`: if set to a `.csv` file, write `tstep`, `time`, and the
  requested operations to that file. These writes respect `output_control` and
  `output_value`.

~~~~~~~~~~~~~~~{.json}
{
  "type": "boundary_operation",
  "name": "wall_pressure_integral",
  "zone_indices": [1, 2],
  "field_name": "p",
  "operations": ["integral", "average"],
  "log": true,
  "output_filename": "wall_pressure.csv"
}
~~~~~~~~~~~~~~~

### boundary_flux {#simcomp_boundary_flux}
Computes the total flux of a registered vector field through one or more
labelled boundary zones. The computed value is the surface integral of the
vector field dotted with the *inward* unit normal.

Mandatory fields for this simcomp are:
- `zone_indices`: the labelled boundary zones to include.
- `field_names`: the three registered field names containing the vector
  components, for example `["u", "v", "w"]`.

Optional fields for this simcomp are:
- `log`: if `true` (default), print the flux in the log each time the simcomp
  computes.
- `output_filename`: should be set to a `.csv` file. Writes `tstep`, `time`, and
  `flux` to that file. These writes respect `output_control` and
  `output_value`.

~~~~~~~~~~~~~~~{.json}
{
  "type": "boundary_flux",
  "name": "inlet_flux",
  "zone_indices": [1],
  "field_names": ["u", "v", "w"],
  "log": true,
  "output_filename": "inlet_flux.csv"
}
~~~~~~~~~~~~~~~

### boundary_data_writer {#simcomp_boundary_data_writer}
Samples registered fields at the boundary points of one or more labelled zones and writes them to a CSV or HDF5 file. Unlike \ref simcomp_field_writer, which writes whole volume fields, this simcomp writes only the points on the selected zones, together with their coordinates and, optionally, the surface quadrature weight `area` and the unit normals. It works for both static and moving (e.g. ALE) simulations.

The simcomp only samples fields that are already in the registry. To write a derived quantity, add the simcomp that produces it first and then list its registered field names here. For example, use \ref simcomp_gradient or \ref simcomp_derivative for spatial derivatives, or \ref simcomp_wall_shear_stress for the wall shear stress.

Mandatory fields for this simcomp are:
- `zone_indices`: the labelled boundary zones to include.
- `fields`: the registered field names to sample, one column each.
- `output_filename`: the output file, ending in `.csv`, `.h5` or `.hdf5`.

Optional fields for this simcomp are:
- `output_normals`: if `true`, include the unit normal components `n_x`, `n_y` and `n_z`. The normals point out of the wall into the fluid. Default `true`.
- `output_area`: if `true`, include the surface quadrature weight `area`. Default `true`.
- `append_output`: HDF5 only. Selects between appending samples into shared datasets and writing each sample into its own `Step_i` subgroup, exactly as for \ref simcomp_probes. Default `true`.
- `start_time`: only write samples after this time. Default `0.0`.

@note The sampling itself is performed at every time step: `compute_control`
and `compute_value` are ignored, with a warning if they are given. Use
`output_control` and `output_value` to set how often data is written.

~~~~~~~~~~~~~~~{.json}
{
  "type": "boundary_data_writer",
  "name": "wall_data",
  "zone_indices": [7],
  "fields": ["p", "u", "v", "w", "tau_mag"],
  "output_filename": "wall_data.csv",
  "output_normals": true,
  "output_area": true,
  "output_control": "tsteps",
  "output_value": 50
}
~~~~~~~~~~~~~~~

@note Each boundary quadrature point is written once per facet, so points shared between facets appear more than once. This is intended: `area` is the per-facet quadrature weight.

#### Output files

The geometry (coordinates, plus the optional normals and `area`) is written differently for a static and a moving mesh, so that it is stored only where it is actually needed.

On a **static mesh**, the geometry is constant and is written once to a companion file, while the main file holds only `time` and the sampled fields:
- CSV: geometry in `<name>_mesh.csv` (columns `x, y, z`, then `n_x, n_y, n_z` if `output_normals`, then `area` if `output_area`); data in `<name>.csv` (columns `time` then the sampled fields).
- HDF5: geometry in the `coordinates` dataset; the samples are appended under the `boundary_data` group.

On a **moving mesh (ALE)**, the geometry changes every step, so it is written inline as leading columns of every sample; in addition, the initial (undeformed) geometry is written once as a reference:
- CSV: `<name>.csv` has columns `time, x, y, z, [n_x, n_y, n_z,] [area]`, then the sampled fields; the initial geometry is in `<name>_initial_mesh.csv`.
- HDF5: the per-sample geometry is written with each sample under the `boundary_data` group, and the initial geometry is in the `initial_coordinates` dataset.

@attention The `mesh` / `initial_mesh` CSV rows correspond one-to-one, in order, with the points of each time block of the data file.

### probes {#simcomp_probes}
Probes selected solution fields at a list of points. This list of points can be
generated in a variety of ways, but the most common is to use the `file` type.

Mandatory fields for this simcomp are:
- `fields`: a list of fields to probe. Should be a list of field names that
  exist in the registry. Example: `"fields": ["u", "v", "p", "s"]`.
- `output_file`: Name of the file in which to output the probed fields, ending
  in `.csv`, `.h5` or `.hdf5`; the last two need Neko built with HDF5. By
  default, will be written in the `case.output_directory` folder.

Optional arguments:
- `points_file`: The legacy way of specifying the points, the name of a file
  in the format described for the `file` point type below. It is read in
  addition to any `points`.
- Interpolation parameters can be provided as a JSON sub-dictionary,
  `interpolation`. If not provided, default values defined in
  the `global_interpolation` module will be used.
  ~~~~~~~~~~~~~~~{.json}
  "interpolation": {
    "tolerance": 1e-8,
    "padding": 1e-3
  }
  ~~~~~~~~~~~~~~~

It is also possible to set a `start_time` before which the probes will not be
executed (same behavior as the statistics).

#### Sampling and output {#simcomp_probes_sampling_output}

Use `compute_control` and `compute_value` to set the probe sampling schedule.
Every computed sample is written to disk immediately, after `start_time` has
been reached. Probes do not buffer samples for a later output event. If
`compute_control` is omitted, probes compute and write following `compute_control`,
even if `output_control` is specified.

The output format determines the meaning of `output_control` and
`output_value`:

- **CSV:** Every computed sample is appended to the same file. The
  `output_` parameters do not filter samples or rotate files. In particular,
  `output_control: "never"` still writes every computed sample.
- **HDF5:** Every computed sample is written to the current file. The
  `output_` parameters set the schedule for closing that file and opening
  the next numbered file. At a sampling step when an output event is due,
  the current sample is written before the file is rotated.
  `output_control: "never"` is the default behaviour and disables rotation, keeping all samples in one
  file for the run. Omitting the output schedule, or setting it to the same
  control mode and value as the compute schedule, also keeps one file for
  the run.

To disable probe sampling and sample output in either format, set
`compute_control: "never"`. The output file and probe coordinates are still
initialised.

For example, the following configuration requests a compute interval of 10
time steps and an HDF5 file rotation interval of 100 time steps:

~~~~~~~~~~~~~~~{.json}
{
  "type": "probes",
  "fields": ["u", "v", "w", "p"],
  "output_file": "probes.hdf5",
  "compute_control": "tsteps",
  "compute_value": 10,
  "output_control": "tsteps",
  "output_value": 100,
  "points": [
    {"type": "points", "coordinates": [0.25, 0.25, 0.25]}
  ]
}
~~~~~~~~~~~~~~~

Changing `output_file` to `probes.csv` writes the same samples every 10 time
steps to one CSV file; the output schedule has no effect on those samples.

The `output_control` is meant to be used for fault-tolerance, to avoid losing all probes on node failure, since HDF5 files might be unrecoverable if not closed properly. THe default is, however, to simply use one file per run.

#### Supported types

- `file`: Reads a list of points from a CSV file. The name of the file is
   provided with the `file_name` keyword. The CSV file should have the
   following format:
   ~~~~~~~~~~~~~~~{.csv}
   x_0, y_0, z_0
   x_1, y_1, z_1
   ...
   x_N, y_N, z_N
   ~~~~~~~~~~~~~~~
   The points are assumed to be in the same units as the simulation.
   It is also possible to read the probes from a `hdf5` file. The probes
   need to be in the same format as csv and must be saved in the root directory
   of the file under the `xyz` keyword.
- `points`: Reads a list of points from a JSON file. The points are specified
  based in the `coordinates` keyword and should be a list of x,y,z values.
  The file should have the following format:
  ~~~~~~~~~~~~~~~{.json}
  {
    "type": "points",
    "coordinates": [
      0.0, 0.0, 0.0,
      1.0, 0.0, 0.0,
      0.0, 1.0, 0.0,
      0.0, 0.0, 1.0,
      ...
    ]
  }
  ~~~~~~~~~~~~~~~
  The points are assumed to be in the same units as the simulation.
  The `coordinates` can also be the name of an entry under `constants`.
- `point_zone`: Uses the points of a point zone, whose name is given with the
  `name` keyword. See the [point zones](@ref point-zones) page.
- `line`: Generates a list of points along a line. The line is defined by two
  points, `start` and `end`, and the number of points to generate, `amount`.
  The points are generated by linearly interpolating between `start` and `end`.
  The line is defined as:
  ~~~~~~~~~~~~~~~{.json}
  {
    "type": "line",
    "start": [0.0, 0.0, 0.0],
    "end": [1.0, 1.0, 1.0],
    "amount": 10
  }
  ~~~~~~~~~~~~~~~
- `circle`: Generates a list of points along a circle. The circle is defined by
  a center, `center`, a radius, `radius` and the normal, `normal`, the number of
  points to generate is controlled by `amount`. The points are generated by
  rotating a point around the center starting from the specified axis projected
  onto the circle. The circle is defined:
  ~~~~~~~~~~~~~~~{.json}
  {
    "type": "circle",
    "center": [0.0, 0.0, 0.0],
    "radius": 1.0,
    "normal": [0.0, 0.0, 1.0],
    "axis": "x",
    "amount": 4
  }
  ~~~~~~~~~~~~~~~
  The `axis` must be one of `"x"`, `"y"` or `"z"`.
  Leads to the following points:
  ~~~~~~~~~~~~~~~{.csv}
  1.0, 0.0, 0.0
  0.0, 1.0, 0.0
  -1.0, 0.0, 0.0
  0.0, -1.0, 0.0
  ~~~~~~~~~~~~~~~

 #### Example usage

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "probes",
   "name": "probes",
   "compute_control": "simulationtime",
   "compute_value"    : 1.0,
   "fields": ["w", "s"],
   "output_file":  "output.csv",
   "append_output" : false,
   "points": [
      {
        "type": "file",
        "file_name": "points.csv"
      }
    ]
 }
 ~~~~~~~~~~~~~~~
This probes the fields 'w', and 's' in the points described by points.csv and
outputs into output.csv every 1 time units.

The probed information will be saved in the output file in the following format:

~~~~~~~~~~~~~~~{.csv}
N_p, N_f, fields[0], fields[1], ..., fields[N_f-1]
p_0_x, p_0_y, p_0_z
p_1_x, p_1_y, p_1_z
...
p_N_p_x, p_N_p_y, p_N_p_z
time_0, p_0_field_0, p_0_field_1, ..., p_0_field_N_f-1
time_0, p_1_field_0, p_1_field_1, ..., p_1_field_N_f-1
...
time_0, p_N_p_field_0, p_N_p_field_1, ..., p_N_p_field_N_f-1
time_1, p_0_field_0, p_0_field_1, ..., p_0_field_N_f-1
time_1, p_1_field_0, p_1_field_1, ..., p_1_field_N_f-1
...
time_N_p, p_N_p_field_0, p_N_p_field_1, ..., p_N_p_field_N_f-1
~~~~~~~~~~~~~~~

The `append_output` keyword only works for `hdf5` files.
It sets the behaviour of the written probes.
If `true` they are written in one group and each sample appends its data.

As an example, the file structure for a simulation where we sample "u", "v",
and "w" is the following when `append_output=false`:
~~~~~~~~~~~~~~~{.bash}
/                        Group
/probes                  Group
/probes/Step_1           Group
/probes/Step_1/u         Dataset {200/Inf}
/probes/Step_1/v         Dataset {200/Inf}
/probes/Step_1/w         Dataset {200/Inf}
/probes/Step_2           Group
/probes/Step_2/u         Dataset {200/Inf}
/probes/Step_2/v         Dataset {200/Inf}
/probes/Step_2/w         Dataset {200/Inf}
/probes/coordinates      Dataset {200/Inf, 3}
~~~~~~~~~~~~~~~

Note that every sampled field is saved under the `probes/Step_i` group. Where
`i` is the sample number. In this case, the sampled time is saved as an attribute
of the `Step_i` group and accessed by the `time` keyword.

The default behaviour is `append_output=true`. This mode behaves as the `.csv`
output, where each new sample is appended directly under the `probes` group:
~~~~~~~~~~~~~~~{bash}
/                        Group
/probes                  Group
/probes/coordinates      Dataset {200/Inf, 3}
/probes/time             Dataset {2/Inf}
/probes/u                Dataset {400/Inf}
/probes/v                Dataset {400/Inf}
/probes/w                Dataset {400/Inf}
~~~~~~~~~~~~~~~

Note that here the sample time is stored as a dedicated variable.
With `append_output=true`, the HDF5 file stays open until the simulation ends.
Each sample is written when it is produced.

### field_writer {#simcomp_field_writer}
Outputs registered 3D fields to a file. Requires a list of field names
in the `fields` keyword. Primarily to be used for outputting new fields defined
in the user file. The fields are added to the `neko_registry` object and
are expected to be updated in the user file, or, perhaps, by other simcomps.
Since this simcomp does not compute anything, `compute_` configuration is
irrelevant.

Unless `output_filename` is specified, the `fields` are appended to the
fluid output as additional scalars.

- The output format is controlled by the `output_format` keyword, which can be
  set to `nek5000` (default), `fld`, `vtkhdf`, or `adios2`. The values `hdf5`
  and `h5` select the HDF5 file writer, which needs Neko built with HDF5. A
  `point_zone` given to a simcomp with these keywords, other than the
  `field_subsampler`, is only supported with `nek5000` or `fld`.
- The `output_precision` keyword controls the precision of the written data
  and can be set to `single` (default) or `double`.
- When using the `vtkhdf` format, the `output_subdivide` keyword can be set to
`true` to subdivide spectral elements into linear sub-cells instead of
writing high-order Lagrange cells. See the [cell representation](@ref
vtkhdf-cell-representation) section for more details.

@note If `output_filename` is specified, files will be written in the
`case.output_directory` folder. If an alternative path is desired, it must
be specified relative to the `case.output_directory`, since the
`case.output_directory` path will always be prepended to `output_filename`.

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "field_writer",
   "name": "field_writer",
   "fields": ["my_field1", "my_field2"],
   "output_filename": "myfields",
   "output_precision": "double",
   "output_format": "nek5000",
   "output_subdivide": false,
   "output_control" : "simulationtime",
   "output_value" : 1.0
 }
 ~~~~~~~~~~~~~~~


The `field_writer` may be used in conjunction with a `point_zone` to sample
the corresponding subsection of the domain. At the moment, this capability
can only be used with `nek5000` files.
@attention When using `point_zone`, an `output_filename` must be provided.

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "field_writer",
   "name": "field_writer",
   "fields": ["my_field1", "my_field2"],
   "output_format": "nek5000",
   "output_control" : "simulationtime",
   "output_value" : 1.0,
   "output_filename": "my_point_zone_field",
   "point_zone": "my_point_zone"
 }
 ~~~~~~~~~~~~~~~

### lagrangian_particles {#simcomp_lagrangian_particles}
Tracks point particles through the flow using the Lagrangian particle tracking
component. The particles are advected by the interpolated fluid velocity. With
`inertia` enabled, particle velocity, nonlinear drag, particle diameter, density,
and elastic wall rebounds can also be included.

Mandatory fields for this simcomp are:
- `inertia`: whether to track inertial particles. If `false`, particles are
  passive tracers.
- Either `coordinates` or `points_file`:
  - `coordinates`: a flat list of particle coordinates,
    `[x1, y1, z1, x2, y2, z2, ...]`.
  - `points_file`: a CSV file containing the initial particle coordinates.

When `inertia` is `true`, the JSON particle input also requires:
- `velocities`: a flat list of initial particle velocities,
  `[u1, v1, w1, u2, v2, w2, ...]`.
- `diameters`: one particle diameter per particle.
- `densities`: one particle density per particle.

Optional fields for this simcomp are:
- `migration_strategy`: controls particle ownership migration. Supported values
  are `owner` (default) and `none`.
- `nonlinear_coefficient`: nonlinear drag coefficient for inertial particles.
  Defaults to `0.15`.
- `nonlinear_exponent`: nonlinear drag exponent for inertial particles.
  Defaults to `0.687`.
- `interpolation`: sub-dictionary passed to the global interpolation setup.
- `output_filename`: base name for the trajectory output. Defaults to the
  simcomp name.
- `output_format`: trajectory output format. Supported values are `csv`, `h5`,
  and `hdf5`. Defaults to `csv`.
- `snapshots_per_file`: controls how many written trajectory snapshots are
  stored in each file. The default value `all` keeps all snapshots in the
  current output sequence. A positive integer writes that many output snapshots
  per file.

The `output_control` and `output_value` keywords control when trajectory
snapshots are written. The initial particle state is always written during
initialisation.

Inertial particles (`inertia` set to `true`) can rebound elastically from
walls. The wall zones are listed in the `fluid` section of the case file, in
one of two keywords that select the collision method:
- `flat_wall_indices`: zone indices of walls treated as flat. Each wall facet of
  the element that holds the particle is taken as the plane through the facet
  centre with the normal there, and a particle that ends a time step
  overlapping that plane while moving towards it is mirrored back. This is
  cheap and exact for planar walls. Supported on the CPU, CUDA and HIP
  backends.
- `curved_wall_indices`: zone indices of curved walls. The swept particle is
  intersected with the high-order wall surface along its trajectory, so
  contacts on curved walls, edges and corners are found where they happen.
  This is more expensive and is meant for walls that the flat treatment
  represents poorly.

Both keywords can be used in the same case, for different zones; a zone may
not appear in both. The former keyword `wall_zone_indices` is no longer
accepted.

```json
"fluid": {
  "flat_wall_indices": [1, 2],
  "curved_wall_indices": [3]
}
```

The `compute_control` and `compute_value` keywords determine when the LPT
component advances the particles. The time interval between two LPT compute
executions is therefore the time step used by the particle time integration.

For CSV output, the columns are:

~~~~~~~~~~~~~~~{.csv}
tstep,time,particle_id,x,y,z,u,v,w
~~~~~~~~~~~~~~~

For inertial particles, the particle diameter and density are appended:

~~~~~~~~~~~~~~~{.csv}
tstep,time,particle_id,x,y,z,u,v,w,d,rho
~~~~~~~~~~~~~~~

For HDF5 output, the data are written under the `lpt` group with datasets for
`tsteps`, `t`, `ids`, `position`, and `velocity`. Inertial-particle output also
contains `diameter` and `density`.

If `snapshots_per_file` is a positive integer, output files are named by adding
`_0`, `_1`, ... before the format suffix, for example `tracers_0.h5`,
`tracers_1.h5`, and so on.

~~~~~~~~~~~~~~~{.json}
{
  "type": "lagrangian_particles",
  "name": "tracers",
  "inertia": true,
  "coordinates": [
    0.0, 0.0, 0.0,
    0.1, 0.0, 0.0
  ],
  "velocities": [
    1.0, 0.0, 0.0,
    0.5, 0.0, 0.0
  ],
  "diameters": [1e-3, 1e-3],
  "densities": [1e3, 1e3],
  "output_filename": "tracers",
  "output_format": "h5",
  "snapshots_per_file": "all",
  "output_control": "tsteps",
  "output_value": 10
}
~~~~~~~~~~~~~~~

The `examples/rebounding_particles` case demonstrates CSV input and output,
JSON input with HDF5 output, nonlinear drag, and elastic wall rebounds.

### force_torque {#simcomp_force_torque}
Computes the force on a specified zone and the corresponding torque around a
center point. The compute control specifies how often they are computed and
printed into the log. Scale specifies a scale for the computed force/torque.
Conventient if one wants to scale with the area or similar. long_print is
default false and can be set to true to print all digits in the calculation.
The name of the fluid whose forces are computed is set with `fluid_name`,
which defaults to `"fluid"`.
Subroutines used in the simcomp can be found in src/qoi/drag_torque.f90

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "force_torque",
   "name": "force_torque",
   "zone_id": 1,
   "center_type": "fixed",
   "center": [0.0, 0.0, 0.0],
   "zone_name": "some chosen name, optional",
   "scale": 1.0,
   "long_print" : false,
   "compute_control" : "tsteps",
   "compute_value" : 10
 }
 ~~~~~~~~~~~~~~~

#### Torque calculation for moving bodies

When an object undergoes translational or rotational movement, it is often necessary to calculate the torque around its dynamic center of rotation, or around another specific reference point that moves rigidly with the body. The `center_type` parameter enables accurate torque computation for these scenarios by dictating how the tracking point behaves:

* `"fixed"` <i>(Default):</i> The torque is calculated around the static coordinates provided in the `center` array, regardless of how the body moves.
* `"pivot"` <i>(ALE only):</i> The torque is calculated directly around the ALE body's dynamic pivot point. If this is selected, the `center` array in the JSON is ignored, and the pivot coordinate at each time step is used automatically.
* `"body_attached"` <i>(ALE only):</i> The torque is calculated around a custom point that translates and rotates *with* the rigid movement of the ALE body. The initial position of this point is defined by the `center` array.
  > <i>Example use case:</i> If you are simulating a pitching and heaving airfoil, you might want to calculate the torque acting on a trailing-edge flap. By using `"body_attached"`, you simply define the initial coordinates of the hinge in the `center` array, and the code will automatically track its dynamic position as the main airfoil moves.

@attention For static simulations, the `center_type` parameter is completely optional. If omitted from the case file, the code will automatically default to `"fixed"`.

@note If `center_type` is set to `"pivot"` or `"body_attached"` but the specified `zone_id` is not registered as an ALE body (or ALE is globally inactive), the code will print a warning and automatically revert back to `"fixed"` using the provided `"center"` in the case file.

@attention For ALE simulations, the wall normal vectors are re-calculated at every time step to account for body movement and deformation. If the ALE module is not enabled, this calculation is performed only once during initialization.

@note **Restarting Simulations:** When restarting an ALE simulation, the code automatically calculates the correct current position of the torque center at the restart time. Therefore, if the intended torque calculation point remains the same, the `center` array in the JSON file should **not** be modified between restarts. If you wish to calculate torque around a *new* point upon restart, the `center` array must specify the coordinates of that new point in the **original, undeformed mesh** (at \f$ t=0 \f$), not its current spatial location.

### wall_shear_stress {#simcomp_wall_shear_stress}
Computes the wall shear stress on one or more labelled boundary zones and registers the result in the field registry. With \f$ \hat{n} \f$ the unit normal pointing out of the fluid domain and \f$ S \f$ the strain rate tensor, the computed quantity is the tangential part of the traction that the fluid exerts on the wall, \f$ \tau = -2 \mu S \cdot \hat{n} + 2 \mu (\hat{n}^T S \hat{n}) \hat{n} \f$. The pressure contribution is purely wall normal and so drops out of the tangential projection. The results are registered as `<computed_field>_x`, `_y`, `_z` and `_mag`, which are zero away from the marked zones.

This simcomp does not write any output of its own. To get the fields onto disk, add a \ref simcomp_field_writer listing the field names to write them to an fld file, or a \ref simcomp_boundary_data_writer to sample them on the boundary and write CSV or HDF5.

@attention For a moving mesh (ALE) simulation: A \ref simcomp_field_writer with an `output_filename` writes to a separate fld series that (as for now) stores the mesh only in its first file, so later files would show the registered stresses on the initial geometry. For an ALE case, either use a \ref simcomp_field_writer **without** an `output_filename`, so the fields are appended to the main fluid output (which re-writes the deformed mesh every step), or use a \ref simcomp_boundary_data_writer, which writes the current wall geometry alongside every sample. On a static mesh this distinction does not matter and either `field_writer` form is fine.

Mandatory fields for this simcomp are:
- `zone_indices`: the labelled boundary zones to include.

Optional fields for this simcomp are:
- `computed_field`: base name of the registered fields. Default `"tau"`.
- `fluid_name`: used to build the default viscosity field name. Default
  `"fluid"`.
- `viscosity_field`: the registered field used as \f$ \mu \f$. Default
  `<fluid_name>_mu_tot`.
- `components`: which of the four fields to register, given as a list of `"x"`,
  `"y"`, `"z"` and `"mag"`, or as the list `["all"]` (default). A bare string
  is not accepted. This only controls what is
  stored, to save memory; the full traction vector is always computed.

~~~~~~~~~~~~~~~{.json}
{
  "type": "wall_shear_stress",
  "name": "wss",
  "zone_indices": [7],
  "computed_field": "tau",
  "components": ["x", "y", "mag"],
  "compute_control": "tsteps",
  "compute_value": 10
}
~~~~~~~~~~~~~~~

@note `<computed_field>_mag` is always the magnitude of the full traction vector, regardless of which components are registered.

@attention When several zones are given to a single simcomp, they are computed into the same fields. To keep two walls apart, use one simcomp per wall with a different `computed_field` for each.

@note For ALE simulations the wall normals are re-gathered at every time step to account for the moving mesh. If the ALE module is not enabled, they are gathered once during initialization.

### les_model {#simcomp_les_model}
Computes a subgrid eddy viscosity field using an SGS model. **Note*:* The simcomp
*only* computes the eddy viscosity field. You have to select the corresponding
`nut_field` in the fluid and/or scalar JSON object to actually enable LES, see
corresponding documentation. The simcomp is controlled by the following
keywords:

- `model`: Selects the SGS model. Currently available models are:
  - `smagorinsky`: The standard Smagorinsky model. Configured by the
    following additional keyword:
    - `c_s`: The Smagorinsky constant, defaults to 0.17.
  - `dynamic_smagorinsky`: The dynamic Smagorinsky model.
    - `test_filter`: The test filter for the dynamic Smagorinsky model, an
      object, see below. Required.
  - `vreman`: The Vreman model. Configured by the following additional keywords:
    - `c`: The model constant, defaults to 0.07, which corresponds to the
      Smagorinsky constant 0.17 through `c = 2.5 c_s^2` (Vreman 2004).
    - `buoyancy_correction`: Whether or not to apply the buoyancy correction
      of Lilly (1962) to the eddy viscosity, `nut * sqrt(1 - Ri / Ri_c)` for
      `Ri <= Ri_c` and zero above, with the local Richardson number
      `Ri = N^2 / |S|^2`. Here `N^2` is the squared Brunt-Vaisala frequency and
      `|S|^2 = 2 S_ij S_ij` the squared magnitude of the resolved strain rate,
      both averaged over the elements sharing a node. Defaults to `false`.
      - `true`: Add a buoyancy correction according to the following parameters:
        - `scalar_field`: Name of the scalar field based on which the buoyancy
          effect is computed.
        - `Ri_c`: The critical Richardson number.
        - `reference_temperature`: The reference temperature for computation of
          the Richardson number.
        - `g`: The gravity vector, pointing in the direction of gravity, e.g.
          `[0, 0, -9.81]`.
      - `false`: Compute the standard Vreman eddy viscosity.
    - With `buoyancy_correction`, the scalar eddy diffusivity then follows from the (corrected) eddy viscosity
      through a constant turbulent Prandtl number, i.e. `"alphat":
      {"nut_dependency": true, "nut_field": <nut_field>, "Pr_t": Pr_t}` in the
      scalar. In Lilly's derivation the critical Richardson number equals the
      turbulent Prandtl number, so a consistent choice is `Ri_c = Pr_t`
      (e.g. 1/3).
  - `sigma`: The Sigma model. Configured by the following additional keyword:
    - `c`: The model constant, defaults to 1.35.
  - `wale`: The WALE model. Configured by the following additional keyword:
    - `c_w`: The WALE constant, defaults to 0.55.
  - `deardorff`: The Deardorff model dedicated for atmospheric boundary-layer
    applications. Please find the usage in `examples/shear_convection_ABL`.
    Configured by the following additional keyword:
    - `c_k`: The model constant, defaults to 0.1.
    - `T0`: The reference temperature.
    - `g`: The gravity vector, pointing in the direction of gravity, e.g.
      `[0, 0, -9.81]`.
    - `temperature_field`: The field name of the temperature field,
      defaults to `temperature`.
    - `TKE_field`: The field name of the turbulent kinetic energy (TKE) field,
      defaults to `TKE`.
    - `temperature_alphat_field`: The field name of the eddy diffusivity field
      for the temperature equation, defaults to `temperature_alphat`.
    - `TKE_alphat_field`: The field name of the eddy diffusivity field
      for the TKE equation, defaults to `TKE_alphat`.
    - `TKE_source_field`: The field name of the source terms in the TKE equation
      including shear production, buoyancy contribution and dissipation,
      defaults to `TKE_source`.
- `delta_type`: Selects the way to compute the LES filter length scale. Currently
  three alternatives are provided and the default one is `pointwise` if nothing
  is specified:
  - `pointwise`: Computes a local value based on the spacing of the GLL nodes.
  - `elementwise_average`: Computes a single value for the whole element based
    on the average spacing of the GLL nodes within the element.
  - `elementwise_max`: Computes a single value for the whole element based on
    the maximum spacing of the GLL nodes within the element. The `les_delta`
  field is added to the registry and written to the .fld files.
- `nut_field`: The name of the SGS eddy viscosity field added to the registry.
  Defaults to `nut`. This allows two different SGS models to be active and saved
  to different fields, for example one for the scalar and one for the fluid.
- `extrapolation`: Whether or not to extrapolate the velocity to
  compute the eddy viscosity. The `deardorff` model does not implement it and
  stops with an error if it is `true`.
  - `true`: extrapolate the velocity to the same order as
  the time scheme.
  - `false`: the default option, disables extrapolation.
  In this case, the estimation of the eddy viscosity is of first order, while
  circumventing the risk of unstable extrapolation.

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "les_model",
   "name": "les_model",
   "model": "smagorinsky",
   "delta_type": "pointwise",
   "output_control" : "never"
 }
 ~~~~~~~~~~~~~~~

 Please also note that for the dynamic Smagorinsky model, one needs to specify
 the test filter with the `test_filter` object, in the following way for the
 Boyd filter as the test filter (one could also use "nonBoyd" as the option,
 which is the default):
 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "les_model",
   "model": "dynamic_smagorinsky",
   "test_filter": {
      "type": "elementwise",
      "elementwise_filter_type": "Boyd"
   }
 }
 ~~~~~~~~~~~~~~~
 The keywords directly inside `test_filter` are `elementwise_filter_type`,
 which is `Boyd` or `nonBoyd`, and an optional `type`, which can only be
 `elementwise`. A transfer function cannot be specified in the case file: a
 `transfer_function` in `test_filter` is an error. If one needs to change the
 default test filter's kernel, he/she needs to dig into the code in
 src/les/dynamic_smagorinsky.f90.

 ### User statistics {#user_stats}

 Allows to compute the time-average of an arbitrary collection of fields form
 the field registry. Just like the `fluid_stats` simcomp, it supports spatial
 averaging across homogeneous directions, both 1D and 2D.  The fields to average
 are prescribed via the `fields` keyword, and the optional averaging
 direction(s) via the `avg_direction`, which can be `x`, `y`, `z`, `xy`, `xz` or
  `yz`. Averaging across two directions will lead to the average being saved as
  a .csv, whereas a 2D .fld file will be produced when averaging across only one
  axis. The base filename is controlled by the `output_filename` keyword and
  defaults to `user_stats`. The run and per-run counters follow the convention
  in the [statistics guide](@ref statistics-guide). We encourage reading that
  guide for further details regarding how statistics are computed in Neko.

  Keep in mind that simcomps execute before `user%compute`, so if you update
  some custom averaged field in that routine, it will not affect the average
  until the next time step. You can consider using `user%preprocess` instead,
  which runs at the beginning of the time step.

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "user_stats",
   "name": "user_stats",
   "fields": ["s"],
   "avg_direction": "xz",
   "output_filename": "s_average"
 }
 ~~~~~~~~~~~~~~~

The statistics fields created by this simcomp are accessible from the
neko registry and retrievable under the following naming convention:
`name_in_registry = name_of_simcomp + "/mean_" + name_of_field`. Unless
specified, the name of the simcomp will default to `user_stats`.
For example, if `"fields": ["s", "my_field"]` and `"name": "my_stats"` then
the fields `"my_stats/mean_s"` and `"my_stats/mean_my_field"` will be added
to the registry.

### Spatial average {#simcomp_spatial_average}

Writes the instantaneous spatial average of an arbitrary collection of registry
fields. The fields are prescribed via the `fields` keyword. The
`avg_direction` keyword follows the same semantics as the statistics simcomps:
`x`, `y`, or `z` produce a 2D `.fld` file, while `xy`, `xz`, or `yz` produce a
1D `.csv` file. The `avg_direction` keyword is required for this simcomp. The
base filename is controlled by `output_filename` and defaults to `spatial_average`.

~~~~~~~~~~~~~~~{.json}
{
  "type": "spatial_average",
  "name": "spatial_average",
  "fields": ["u", "s"],
  "avg_direction": "xz",
  "output_filename": "xz_average"
}
~~~~~~~~~~~~~~~

### Spectral error indicator {#simcomp_speri}

Computes the spectral error indicator as developed by Mavriplis (1989)
(https://doi.org/10.1007/978-3-663-13975-1_34). This is an a posteriori error
measure, based on the local properties of the spectral solution. This method
formally only gives an indication of the error.

The spectral error indicator is computed for the 3 velocity fields, resulting
in 3 additional fields appended to the field files.

~~~~~~~~~~~~~~~{.json}
 {
   "type": "spectral_error",
   "name": "spectral_error"
 }
 ~~~~~~~~~~~~~~~

### Data streamer {#simcomp_data_streamer}

Enables data streaming of a set of given `fields` with the `ADIOS2` library.
The simcomp is controlled by the following keywords:
- `"fields"`: A list of field names corresponding to the fields to stream
  (must exist in the registry). The fields will be streamed in the order
  given in the list.
- `"stream_mesh"`: Whether or not to stream mesh coordinates, in the order
  `x`, `y`, `z`. The mesh coordinates will always be streamed first, in
  that exact order, before the fields in `"fields"`. Defaults to `false`.
- `"start_time"`: The simulation time before which no data is streamed.
  It can be the name of a constant. Defaults to `-1.0`.

See the `cylinder` or `turb_pipe` examples for more details on how this
simcomp cam be coupled to Python scripts for in-situ data processing.

@note This simcomp requires configuration of Neko with the ADIOS2 library
(`--with-adios2=DIR`).

~~~~~~~~~~~~~~~{.json}
 {
   "type": "data_streamer",
   "name": "data_streamer",
   "fields": ["u", "omega_z", "fluid_stats/mean_u"],
   "stream_mesh": true,
   "compute_control": "tsteps",
   "compute_value": 10
 }
 ~~~~~~~~~~~~~~~

### Field subsampler {#simcomp_field_subsampler}

Creates sub-sections of the domain from a `point_zone` and/or at a lower
`polynomial_order`. The fields are added to the registry under the name
`name_of_simcomp + "/" + name_of_base_field`. For example,
`field_subsampler/u`.

The simcomp is controlled by the following keywords:
- `"source_fields"`: A list of names corresponding to the fields to subsample
  (must exist in the registry).
- `point_zone` (optional): The name of the point zone to use to mask the fields.
- `polynomial_order` (optional): The new polynomial at which to interpolate
  the fields. When no `point_zone` is given, it must be different from the
  order used in the simulation, as Neko stops otherwise. At least one of
  `point_zone` and `polynomial_order` is required.

The `field_subsampler` contains its own `field_writer`. Therefore, all the
keywords used by the latter can also be specified, with the exception of
`point_zone` and `fields` which will be handled by the `field_subsampler`.
Unlike for the `field_writer`, `output_filename` is not needed with a
`point_zone`: it defaults to the name of the simcomp.

~~~~~~~~~~~~~~~{.json}
 {
   "type": "field_subsampler",
   "name": "field_subsampler",
   "source_fields": ["u", "omega_z", "fluid_stats/mean_u"],
   "point_zone": "my_point_zone",
   "polynomial_order": 3,
   "compute_control": "tsteps",
   "compute_value": 10
 }
 ~~~~~~~~~~~~~~~

### artificial_viscosity_model {#simcomp_avm}
Computes an artificial viscosity field using a particular model. **Note:** The simcomp
*only* computes the artificial viscosity field. You have to select the 
corresponding `reg_coeff_name` in the compressible fluid solver's
`viscous_regularization` JSON object to actually enable artificial viscosity;
see @ref case-file_viscous-regularization. The simcomp is controlled by the
following keywords:

- `model`: Selects the artificial viscosity model. Currently available models are:
  - `entropy_viscosity`: An entropy-based viscosity aimed at shock capturing;
    see Guermond et al. (https://doi.org/10.1016/j.jcp.2010.11.043).
    - `c_avisc_low`: Coefficient for low-order artificial viscosity, defaults
    to 0.5
    - `c_avisc_entropy`: Coefficient for entropy-based artificial viscosity,
    defaults to 1.0

    Both coefficients must be given as literal reals, they cannot refer to
    constants.

- `field_name`: The name of the artificial viscosity field added to the registry.
  Defaults to the model name.
  It must match the `reg_coeff_name` selected by the consuming regularization
  object.

 ~~~~~~~~~~~~~~~{.json}
 {
   "type": "artificial_viscosity_model",
   "name": "artificial_viscosity_model",
   "model": "entropy_viscosity",
   "field_name": "entropy_viscosity"
 }
 ~~~~~~~~~~~~~~~

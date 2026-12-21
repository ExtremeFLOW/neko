# Scalar {#case-file_scalar}
The scalar object allows to add a scalar transport equation to the solution. The
solution variable is called `s` by default, but can be controlled by the
 `field_name` entry in the case file. In the fld files, it is saved as
`temperature`. Some properties of the object are inherited from `fluid`: the
value of the density, and the output control.

## Material properties

The scalar equation requires defining additional material properties: the
specific heat capacity and thermal conductivity. These are provided as `cp` and
`lambda`. Similarly to the fluid, one can provide the Peclet number, `Pe`, as an
alternative. In this case, `cp` is set to 1 and `lambda` to the inverse of `Pe`.

The material properties can also be set in the user file, see
[Setting material properties](@ref user-file_mat-prop). For the scalar, the
routine is called at every time step, with the name of the scalar as
`scheme_name`, so `cp` and `lambda` may vary both in space and in time. There is
no counterpart of the fluid's `material_properties_variation`. The density is
taken from the fluid, so a density that varies must be declared there, see
[Material properties](@ref case-file_fluid).

Different from the setup in the fluid, turbulence modelling is enabled by setting the `alphat` json entry.

## Turbulence modelling

The user could choose to either relate the eddy diffusivity field to the eddy viscosity
field in the Fluid, or model the eddy diffusivity field by some particular SGS models,
by setting up the `nut_dependency` entry.
If the eddy diffusivity field is associated to the eddy viscosity field by a coefficient
`Pr_t`, the eddy viscosity values will be divided by it to produce eddy diffusivity.
And the corresponding setting could be done by the following:

```json
{
  "alphat": {
    "nut_dependency": true,
    "nut_field": "nut",
    "Pr_t": 0.7
  }
}
```

Otherwise one could have some SGS models providing an eddy diffusivity field, and the
user could set it up by the following manner to include an eddy diffusivity field called
`temperature_alphat`:

```json
{
  "alphat": {
    "nut_dependency": false,
    "alphat_field": "temperature_alphat"
  }
}
```

In both cases, the eddy diffusivity is multiplied by the density and `cp` and
added to `lambda`.

## Boundary conditions {#case-file_scalar-boundary-conditions}

The boundary conditions for the scalar are specified through the
`boundary_conditions` keyword, which follows the same format as the fluid, for
specifying the type of the condition and where it is applied.
The following types of conditions are available for the scalar:

* `dirichlet`. Sets the value of the scalar, controlled by the `value` keyword.
  ```json
  {
    "type": "dirichlet",
    "value": 1,
    "zone_indices": [1, 2]
  }
  ```
* `expression_dirichlet`. Sets the value of the scalar from a mathematical
  expression, given as a string under the `value` keyword. See
  [expressions](@ref case-file_expressions) for the syntax.
  ```json
  {
    "type": "expression_dirichlet",
    "value": "T_wall + dT*tanh((x - x0)/L)",
    "zone_indices": [1, 2]
  }
  ```
* `neumann`. Sets the flux of the scalar, controlled by the `flux` keyword.
  ```json
  {
    "type": "neumann",
    "flux": 1,
    "zone_indices": [1, 2]
  }
  ```
* `user_dirichlet`. User-updated Dirichlet boundary condition, see the
  [user-file documentation](@ref user-file_field-dirichlet-update).
  ```json
  {
    "type": "user_dirichlet",
    "zone_indices": [1, 2]
  }
  ```
* `user_neumann`. User-updated Neumann boundary condition, see the
  [user-file documentation](@ref user-file_field-neumann-update).
  ```json
  {
    "type": "user_neumann",
    "zone_indices": [1, 2]
  }
  ```
* `user_neumann`. User-defined scalar flux, configured through the
  [user-file Neumann callback](@ref user-file_field-neumann-update).
  ```json
  {
    "type": "user_neumann",
    "zone_indices": [1, 2]
  }
  ```
* `overset_interface`. Retrieves scalar Dirichlet data from another concurrent
  Neko simulation on an overlapping domain. It accepts `name`, `order`,
  `relaxation`, `interpolation.tolerance`, `interpolation.padding`, and `log`
  with the same meanings and defaults as the
  [fluid overset interface](@ref case-file_overset-interface). The first IEXT
  update of each physical timestep is unrelaxed; relaxation is applied only if
  the boundary is updated again at the same timestep.
  ```json
  {
    "type": "overset_interface",
    "zone_indices": [1, 2],
    "order": 3,
    "relaxation": 0.7,
    "interpolation": {
      "tolerance": 1.0e-8,
      "padding": 0.01
    },
    "log": false
  }
  ```

## Initial conditions

The object `initial_condition` is used to provide initial conditions.
It is mandatory.
The means of prescribing the values are controlled via the `type` keyword:

1. `user`, the values are set inside the compiled user file as explained in the
[user defined initial condition](@ref user-file_user-ic) section of the user
file documentation.
2. `uniform`, the value is a constant scalar, looked up under the `value`
   keyword.
3. `expression`, the `value` keyword holds a single string, a mathematical
   expression prescribing the initial value. See
   [expressions](@ref case-file_expressions) for the syntax. For example
   ~~~~~~~~~~~~~~~{.json}
   {
     "type": "expression",
     "value": "T_hot + dT*tanh((z - z0)/L)"
   }
   ~~~~~~~~~~~~~~~
4. `point_zone`, the values are set to a constant base value, supplied under the
   `base_value` keyword, and then assigned a zone value inside a point zone. The
   point zone is specified by the `zone_name` keyword, and should be defined in the
   `case.point_zones` object. See more about [point zones](@ref point-zones).
5. `field`, where the initial condition is retrieved from a field file. Works
   in the same way as for the fluid. See the
   [fluid section](@ref case-file_fluid-ic) for detailed explanations.

## Source terms

The configuration of source terms is the same as for the
[fluid](@ref case-file_fluid-source-term). A demonstration of using source terms
for the scalar can be found in the `scalar_mms` example.

### Implicit treatment of linear sources {#case-file_scalar-implicit-source}

A part of the source that is linear in the scalar \f$ s \f$ can be treated
implicitly with the `field` source term. The keyword
`implicit_coefficient_field_names` names a field \f$ a \f$ in the
`neko_registry`, and the source becomes \f$ b + a s \f$, where \f$ b \f$ is the
field in `field_names`. Like `field_names`, it is an array with one entry for
each component, so for the scalar it holds a single name. The term \f$ a s \f$
is moved into the Helmholtz operator of the scalar, using \f$ a \f$ as given and
the new value of \f$ s \f$, whereas \f$ b \f$ is extrapolated in time like other
explicit terms. Both \f$ a \f$ and \f$ b \f$ are per unit \f$ \rho c_p \f$. A
negative \f$ a \f$, a sink, makes the system more diagonally dominant and
removes the time-step restriction of the explicit treatment.

Leave `solver.projection_space_size` at its default of `0` for any scalar with
an implicit source. A change in the coefficient changes the Helmholtz operator
and invalidates the stored projection data. Therefore, a positive projection
space size is treated as a setup error when implicit sources are present in the
case file.

~~~~~~~~~~~~~~~{.json}
"source_terms": [
   {
      "type": "field",
      "field_names": ["source_b"],
      "implicit_coefficient_field_names": ["source_a"]
   }
]
~~~~~~~~~~~~~~~

## Linear solver configuration

Should be provided as an object under the `solver` keyword. For available
configuration options, see the corresponding documentation for the fliud. A
standard choice would be `"type": "cg"` and `"preconditioner": "jacobi"`.

As for the fluid, the solver can be configured with strict convergence
criteria, by setting the `strict_convergence` keyword of the scalar to `true`.
If the solver does not converge to the specified tolerance within the specified
number of iterations, the simulation will then be terminated, rather than only
reporting it in the log. Unlike the fluid, a scalar has no
`allow_stabilization` keyword, so a strict scalar terminates the simulation at
its first solve that does not converge, including at the start of the run. The
keyword belongs to each scalar, so with several scalars under `case.scalars` it
is set for each of them separately. The `case.fluid.strict_convergence` keyword
does not apply to the scalars.

## Full parameter table

| Name                           | Description                                                           | Admissible values                           | Default value |
| ------------------------------ | --------------------------------------------------------------------- | ------------------------------------------- | ------------- |
| `enabled`                      | Whether to enable the scalar computation.                             | `true` or `false`                           | `true`        |
| `name`                         | The name associated to the scalar solver.                             | String                                      | `scalar`      |
| `field_name`                   | The name of the solution in the field registry.                       | A string                                    | `s`           |
| `Pe`                           | The Peclet number.                                                    | Positive real                               | -             |
| `cp`                           | Specific heat capacity.                                               | Positive real                               | -             |
| `lambda`                       | Thermal conductivity.                                                 | Positive real                               | -             |
| `alphat.nut_dependency`        | Whether the eddy diffusivity depends on the eddy kinematic viscosity. | `true` or `false`                           | -             |
| `alphat.alphat_field`          | Name of the turbulent diffusivity field.                              | String                                      | Empty string  |
| `alphat.nut_field`             | Name of the turbulent kinematic viscosity field.                      | String                                      | Empty string  |
| `alphat.Pr_t`                  | Turbulent Prandtl number                                              | Positive real                               | -             |
| `boundary_types`               | Boundary types/conditions labels.                                     | Array of strings                            | -             |
| `initial_condition.type`       | Initial condition type.                                               | `user`, `uniform`, `expression`, `point_zone`, `field` | -           |
| `initial_condition.value`      | Value of the scalar initial condition.                                | Real, or a string if `"type" = "expression"` | -             |
| `source_terms`                 | Array of JSON objects, defining additional source terms.              | See list of source terms above              | -             |
| `gradient_jump_penalty`        | Array of JSON objects, defining additional gradient jump penalty.     | See list of gradient jump penalty above     | -             |
| `advection`                    | Whether to compute the advetion term.                                 | `true` or `false`                           | `true`        |
| `solver.type`                  | Linear solver for scalar equation.                                    | `cg`, `pipecg`, `bicgstab`, `cacg`, `gmres` | -             |
| `solver.preconditioner.type`   | Linear solver preconditioner for the momentum equation.               | `ident`, `hsmg`, `jacobi`                   | -             |
| `solver.absolute_tolerance`    | Linear solver convergence criterion for the momentum equation.        | Positive real                               | -             |
| `solver.max_iterations`        | Linear solver max iteration count for the scalar equation.            | Positive integer                            | 1000          |
| `solver.space_size`            | Krylov space size of `gmres` for the scalar equation.                 | Positive integer                            | 30            |
| `solver.projection_space_size` | Projection space size for the scalar equation.                        | Positive integer                            | 0             |
| `solver.projection_hold_steps` | Holding steps of the projection for the scalar equation.              | Positive integer                            | 5             |
| `strict_convergence`           | Whether to enforce strict convergence in the linear solver.           | `true` or `false`                           | `false`       |

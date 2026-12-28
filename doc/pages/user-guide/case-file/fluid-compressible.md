# Compressible fluid {#case-file_fluid-compressible}

Neko supports compressible flow simulations via the compressible solver.
To enable compressible flow, set `"scheme": "compressible"` in the fluid
configuration. This solver integrates the compressible Navier-Stokes equations
using a Runge-Kutta time integration scheme with artificial viscosity for
stability.

The compressible solver accepts the following parameters:

| Name    | Description                                      | Admissible values | Default value |
| ------- | ------------------------------------------------ | ----------------- | ------------- |
| `gamma` | Ratio of specific heats for ideal gas            | Positive reals    | `1.4`         |
| `mu`    | Constant physical dynamic viscosity              | Non-negative real | `0.0`         |
| `kappa` | Constant physical thermal conductivity           | Non-negative real | `0.0`         |

The compressible solver uses variable time-stepping controlled by the CFL
number. Set `variable_timestep` to `true` and specify `target_cfl` in the time
control object.

Constant physical viscosity and thermal conductivity can be specified as `mu`
and `kappa` in the fluid section of the case file. Alternatively, they can be
set via the `material_properties` user interface in the user file, which also
allows spatially or temporally varying values. When a user material-properties
routine is provided, it takes precedence over the constant JSON values.
Stabilization uses the existing Laplacian artificial viscosity, computed as the
minimum of entropy-based and low-order viscosities. When `fluid_mu` or
`fluid_kappa` are nonzero, the solver also applies the compressible
Navier-Stokes viscous stress flux and conductive energy flux. If neither
property is provided, both default to zero and no physical viscous flux is added.
See the user file documentation for details on implementing
`material_properties`.

Example configuration:
~~~~~~~~~~~~~~~{.json}
{
  "fluid": {
    "scheme": "compressible",
    "gamma": 1.4,
    "viscous_regularization":{
        "type": "artificial_viscosity",
        "reg_coeff_name": "entropy_viscosity"
    },
    "initial_condition": {
      "type": "user"
    },
    "boundary_conditions": [
      {
        "type": "velocity_value",
        "zone_indices": [1],
        "value": [3, 0, 0]
      },
      {
        "type": "density_value",
        "zone_indices": [1],
        "value": 1.4
      },
      {
        "type": "pressure_value",
        "zone_indices": [1],
        "value": 1
      }
    ],
    "output_control": "nsamples",
    "output_value": 20
  },
  "simulation_components": [
    {
      "type": "artificial_viscosity_model",
      "model": "entropy_viscosity",
      "field_name": "entropy_viscosity"
    }
  ]
}
~~~~~~~~~~~~~~~

## Invariant-domain-preserving Euler scheme {#case-file_fluid-compressible-idp}

For inviscid flows, the compressible solver can replace the standard
Runge-Kutta update with an invariant-domain-preserving (IDP) scheme on the GLL
nodes. Each Forward Euler stage first computes a low-order update with graph
viscosity. This update keeps density and internal energy positive. A limiter
then adds as much of the high-order correction as the local bounds allow. The
scheme runs on the CPU, CUDA, HIP, OpenCL and Metal backends. It is enabled in
the `euler_idp` object of the fluid configuration:

~~~~~~~~~~~~~~~{.json}
"fluid": {
  "scheme": "compressible",
  "euler_idp": {
    "enabled": true
  }
}
~~~~~~~~~~~~~~~

| Name                              | Description                                                                                           | Admissible values            | Default value |
| --------------------------------- | ----------------------------------------------------------------------------------------------------- | ---------------------------- | ------------- |
| `enabled`                         | Use the IDP scheme instead of the standard compressible update.                                       | `true` or `false`            | `false`       |
| `low_order_only`                  | Skip the high-order correction and advance with the low-order graph-viscosity update.                 | `true` or `false`            | `false`       |
| `limit_internal_energy`           | Limit the correction so that the internal energy stays above `internal_energy_floor`.                 | `true` or `false`            | `true`        |
| `limit_entropy`                   | Limit the correction against a local lower bound on the specific entropy.                             | `true` or `false`            | `true`        |
| `mesh_scaled_relaxation`          | Use a relative allowance based on the mean subcell volume for each enabled relaxation.                 | `true` or `false`            | `false`       |
| `relax_density_bounds`            | Relax the local density bounds by a mesh-dependent amount to reduce clipping at smooth extrema.       | `true` or `false`            | `false`       |
| `density_bound_relaxation_factor` | Scale of the density bound relaxation.                                                                | Positive real                | `1.0`         |
| `relax_entropy_bounds`            | Relax the local entropy bounds in the same way.                                                       | `true` or `false`            | `false`       |
| `entropy_bound_relaxation_factor` | Scale of the entropy bound relaxation.                                                                | Positive real                | `1.0`         |
| `internal_energy_floor`           | Smallest internal energy density accepted by the limiter and by the initial-condition check.          | Positive real                | `1e-12`       |
| `correction_tolerance`            | Tolerance of the consistency checks on the reconstructed high-order correction.                      | Positive real                | `1e-10`       |
| `diagnostics_level`               | `off`: no checks. `safety`: abort if an invariant is violated. `full`: also collect and log per-stage limiter and timestep statistics, at extra cost. | `off`, `safety` or `full` | `safety` |
| `diagnostics_interval`            | With `full` diagnostics, log every this many time steps.                                              | Positive integer             | `1`           |

The real-valued options and `diagnostics_interval` can also name an entry of
the case file's `constants` array instead of giving a number.

By default, the optional density and entropy relaxations depend on local
second differences and midpoint entropy, respectively. With
`mesh_scaled_relaxation`, each enabled relaxation instead uses a relative
margin `r = min(0.5, factor * M^(-1.5/d))`, where M is the global number of
tensor subcells (elements times the product of active polynomial degrees)
and d is the graph dimension. The two factors are independent. Density
bounds are multiplied by `1-r` and `1+r`, and the logarithmic entropy
lower bound is shifted by `log(1-r)`. The internal energy floor is unchanged.
Both relaxation flags default to false. The mesh option alone leaves
the bounds strict. This option is intended for quasi-uniform meshes. It
permits local overshoots even at discontinuities and does not guarantee
a particular convergence rate.

The IDP scheme has the following requirements. The solver checks them at start
up and stops with an error if one is not met:

- `case.numerics.time_order` is 1 (Forward Euler) or 3 (SSPRK3).
- `mu` and `kappa` are zero, and no user material properties are set.
- `gamma` satisfies \f$ 1 < \gamma \leq 5/3 \f$.
- Every exterior facet is periodic or belongs to a labeled boundary zone.
- Dealiasing, OIFS, ALE, rotational periodicity and fluid source terms are not
  used.
- An `artificial_viscosity_model` simulation component with the
  `entropy_viscosity` model runs every time step, and its field is the one set
  in `fluid.viscous_regularization.reg_coeff_name`. The entropy viscosity sets
  how much of the high-order correction each node may receive.

With the IDP scheme, `target_cfl` refers to the graph CFL number
\f$ \Delta t \max_i 2 \sum_{j \neq i} d_{ij} / m_i \f$, where \f$ d_{ij} \f$
is the graph viscosity and \f$ m_i \f$ the lumped mass. The low-order update is
invariant-domain preserving when this number is at most one. When
`limit_internal_energy` is enabled, the internal energy floor can require a
smaller step than the graph CFL alone. The reported CFL number therefore also
includes the tightening seen in the previous step. With SSPRK3, the wave speeds
can grow between stages. If a stage would still exceed either limit, the
simulation stops with an error naming the largest admissible time step. In that
case, lower `target_cfl`.

On curved `slip` or `symmetry` walls, removing the wall-normal velocity after
the limited update does not preserve the local entropy bound, so set
`limit_entropy` to `false` in such cases (see the `euler_mach3_cylinder`
example).

## Compressible boundary conditions

The compressible solver supports the following boundary conditions:

| Boundary Condition | Description                               |
| ------------------ | ----------------------------------------- |
| velocity_value     | Dirichlet condition for velocity (inflow) |
| density_value      | Dirichlet condition for density           |
| pressure_value     | Dirichlet condition for pressure          |
| no_slip            | Zero velocity wall                        |
| slip               | A slip wall                               |
| symmetry           | Symmetry plane                            |
| outflow            | Pressure outlet (zero gradient)           |
| normal_outflow     | Normal outflow condition                  |

For examples of compressible flow setups, see the `euler_1d_sod`,
`euler_2d_forward_facing_step`, and `euler_tgv` examples.


## Viscous regularization {#case-file_viscous-regularization}

Users can use the viscous regularization object to enhance the smoothness or 
the numerical stability of the solution via a diffusion term. For example, 
artificial viscosity can be set up by this object to perform shock capturing.
Note that some regularization techniques do not have a diffusive mathematical 
form, for example gradient jump penalty and high-pass filter relaxation terms,
and they are included in the source terms instead. The viscous regularization
can be set up with the following options:

* `type`, the viscous regularization type.
  - `artificial_viscosity`, the standard second-order diffusion term,
    \f$\frac{\partial}{\partial x}\left(\mu_\mathrm{artificial}\frac{\partial u}{\partial x}\right)\f$.
* `reg_coeff_name`, name of the \f$\mu_\mathrm{artificial}\f$ field, usually 
computed by a simulation component.

Viscous regularization is currently supported by the compressible fluid
solver. Artificial viscosity requires both the regularization object that
consumes the coefficient and a simulation component that computes it. The
`reg_coeff_name` and `field_name` values must match:

~~~~~~~~~~~~~~~{.json}
{
  "fluid": {
    "scheme": "compressible",
    "viscous_regularization": {
      "type": "artificial_viscosity",
      "reg_coeff_name": "entropy_viscosity"
    }
  },
  "simulation_components": [
    {
      "type": "artificial_viscosity_model",
      "model": "entropy_viscosity",
      "field_name": "entropy_viscosity"
    }
  ]
}
~~~~~~~~~~~~~~~

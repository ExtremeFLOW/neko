# Input-output {#io}

\tableofcontents

## Mesh

Neko has its own mesh format, `.nmsh`. All meshes should be 3D and consist of
hexahedral elements. A 2D or 1D case can be mimicked by having a single element
across selected axes and applying periodic boundary conditions.

A native mesh generator for simple box meshes, called `genmeshbox`, is part of
Neko, and is used in some of the examples, for example `advecting_cone`. The
usage is straightforward, and is well described by the help string provided when
running the utility.

Gmsh `.msh` meshes can be converted directly to `.nmsh` with the `gmsh2nmsh`
utility, see the [meshing guide](@ref constructing-meshes-gmsh). The other main
way of obtaining a `.nmsh` is converting a Nek5000 `.re2` mesh file using the
`rea2nbin` utility. Nek5000, in turn, has several converters among its tools,
such as `gmsh2nek`. The workflow is then to export your mesh into a format
which can be converted to `.re2`, and then convert the `.re2` to `.nmsh`. Of
course one can also use native Nek5000 tools to produce the `.re2`, such as
`genbox`.
In the future, native support for other formats than `.nmsh` will be added for
convenience.

It should be noted, that the `.re2` format allows to store boundary conditions.
This is relevant for users that have old Nek5000 cases, who wish to convert them
to Neko. Boundary conditions are not converted by Neko as such, but the faces
where they were applied are saved into regular boundary zones. The relevant
conditions should then be prescribed in the case file as usual. Note also that
periodic boundaries are directly encoded into the mesh file, and this will
remain so in the future.

If you already have an `.nmsh` with labeled boundary zones and later decide
that some of those zones should instead be periodic, Neko also provides the
`create_periodic_zones` utility under `contrib`. It reads an existing `.nmsh`,
converts selected pairs of labeled zones into periodic ones, and writes a new
`.nmsh` while preserving the remaining zone data.

## Three-dimensional field output
Neko stores the 3D fields with results in the `.f#####` format, which is the same
as in Nek5000. The advantage of adopting this format, is that there is a reader
in Paraview and VisIt, which can be used to visualize them. Note that the latest
version of Paraview actually has two readers for `.f#####`. For now, Neko has
been thoroughly tested with the older reader, which uses VisIt under the hood.
However, the new reader was used for the smaller cases as well. A file with
the `.nek5000` extension is used as the entry point for the readers and stores
some metadata. Users may also find the Python package
[`pysemtools`](https://github.com/ExtremeFLOW/pySEMTools) useful for
working with `.f#####`s. Note that only the first output `.f#####` file stores the
mesh. Detailded description of the file format can be found in
[Nek5000 documentation](https://nek5000.github.io/NekDoc/problem_setup/case_files.html#restart-output-files-f).
Notice, for brievity in this manual we often call `.f#####` file format an `.fld` one
and in some cases Neko even outputs files with `.fld` extension. However, in all cases
we refer to the binary `.f#####` format and not to the Nek5000 text file format with
the same extension.

### Compression of field output
Neko supports compression of the 3D field data when writing through the ADIOS2.
If the ADIOS2 dependency was compiled with compression library support like
BigWhoop, SZ, or ZFP the field output can be compressed using one of these lossy
compressors (and other lossless compression techniques.) Using algorithms based
on image compression, such as BigWhoop and ZFP, the local structure from higher
order elements needs to be regarded. Setting `output\_layout=2` uses the
implicit neighbourhood relations of DoFs in x,y,z in a 4D layout. The first
three dimensions represent the DoFs and the fourth dimension refers to the
number of elements in numeric order. This layout can be used for BigWhoop and
ZFP. Additionally, benefits in compression efficiency can be observed for
BigWhoop when packing and compressing field parameters together, effectively
adding a fifth dimension for the number of field parameters. This layout is
enabled when `output\_format=3`. (The default `output_layout=1` creates a
contiguous 1D array access pattern equivalent to the data layout in the nek5000
files.)

The compression algorithms are controlled by an additional file `adios2.xml`.
Please refer to the documentation of ADIOS2 (and the specific compression
library) to configure the data "operators" of the parallel I/O library.

The tool `adios2_to_nek5000` can be used to decompress the field data for
postprocessing and visualisation with the conventional nek5000 format.
Additionally, the data can be compressed using this tool as a postprocessing
step using the `adios2.xml` configuration and a given uncompressed data set as
input.
```
adios2_to_nek5000 input.bp/fld output.fld/bp .false. 1
```
The bool parameter specifies whether output is written using double precision.
The parsed integer specifies the data layout in the case of an ADIOS2 `.bp`
output file.

The tool `psnr` can be used to analyze the Peak-Signal-to-Noise Ratio (PSNR),
quantifying the compression efficiency, namely, the relation between compression
ratio and the lost accuracy due to lossy data compression.
```
psnr compressed_fields.bp uncompressed_fields.fld/bp .false.
```
(The bool parameter specifies whether output should be double precision.) Test
data sets can be generated during preprocessing and in an initial case setup
workflow to compare and find an optimal compression rate with an acceptable
accuracy loss. The value of the PSNR decreases with increasing accuracy loss.
Tune the compression by increasing the compression ratio until a desired lower
limiting value for the PSNR is reached. As a rule of thumb, target values of 60
or 40 can be used as lower limit for accurate postprocessing or visualisation,
respectively.  Separately, it is recommended to check for compression errors
from lossy compressors in the specific quantities of interest in postprocessing
and visualisation.

## Checkpoint files {#checkpoint-files}

Simulations cannot be restarted from `.fld` files, although an `.fld` file can
provide initial conditions. Instead, separate checkpoint files can be written
for restarts. These contain additional information that allows a clean restart,
including the time-integration history.

The default `.chkp` format supports the fluid, ALE state, and at most one
scalar. HDF5 checkpoints use the `.h5` suffix and support multiple scalars as
well as ALE state. Both formats support restarting from the same mesh with a
different polynomial order. Select HDF5 with `"checkpoint_format": "hdf5"` in
the [case file](@ref case-file). HDF5 checkpointing requires Neko to be built
with HDF5 support.

## VTKHDF output {#vtkhdf-output}

Neko supports output in the
[VTKHDF](https://docs.vtk.org/en/latest/design_documents/VTKFileFormats.html#vtkhdf-file-format)
file format, which stores field data in HDF5 files following the VTKHDF
UnstructuredGrid specification (version 2.6). The resulting `.vtkhdf` files can
be opened directly in ParaView (version 5.12 or later) without any additional
metadata files.

@attention The VTKHDF output format is still experimental and may change in
future releases.

### Prerequisites {#vtkhdf-prerequisites}

VTKHDF output requires that Neko is built with HDF5 support. If HDF5 is not
available, attempting to use the VTKHDF format will result in an error. The
HDF5 library must be compiled with MPI (parallel) support, since all I/O is
performed collectively.

### Enabling VTKHDF output {#vtkhdf-enabling}

To use VTKHDF as the output format, set `output_format` to `vtkhdf` in the
`case` object of the case file:

```json
{
  "case": {
    "output_format": "vtkhdf",
    "output_precision": "single"
  }
}
```

The `output_precision` setting controls whether field data is written in
single or double precision, defaulting to current working precision.

### File structure {#vtkhdf-file-structure}

The file contains a top-level `VTKHDF` group with the following structure:

- **Mesh datasets**: `NumberOfPoints`, `NumberOfCells`,
  `NumberOfConnectivityIds`, `Points`, `Connectivity`, `Offsets`, and `Types`.
  For static meshes, these are written once on the first output call.
- **PointData group**: Contains field datasets. The velocity components `u`,
  `v`, `w` are automatically grouped into a three-component `Velocity` vector
  dataset. The pressure field `p` is stored as `Pressure`. All other fields are
  written as scalar datasets under their original names.
- **Steps group**: Stores temporal metadata including time values, the number
  of steps written, and offset arrays that allow ParaView to locate each time
  step's data within the concatenated datasets.

### Cell representation {#vtkhdf-cell-representation}

By default, each spectral element is written as a single high-order VTK
Lagrange cell (`VTK_LAGRANGE_HEXAHEDRON` in 3D, `VTK_LAGRANGE_QUADRILATERAL`
in 2D). This preserves the polynomial basis of the spectral element and
produces compact output files.

Alternatively, spectral elements can be subdivided into linear sub-cells
(`VTK_HEXAHEDRON` in 3D, `VTK_QUAD` in 2D), writing one degree of freedom per
sub-cell vertex. This results in larger files but may offer broader
compatibility with visualisation tools that have limited support for high-order
Lagrange cells. This subdivision mimics more closely how tools like ParaView
read the Nek5000 fld files, and may be necessary for visualising the output.
Subdivision is enabled by setting `output_subdivide` to `true` in the `case`
object of the case file:

```json
{
  "case": {
    "fluid": {
      "output_format": "vtkhdf",
      "output_subdivide": true
    }
  }
}
```

### Temporal vs non-temporal output {#vtkhdf-temporal-vs-non-temporal}

The VTKHDF system in Neko can write both temporal and non-temporal data.
Non-temporal data (called in code without time) is written to a single VTKHDF
file, following all the standards defined above. Temporal data (called in code
with time) is split into a main VTKHDF file containing the mesh and metadata,
and separate HDF5 files containing any field data for each timestep. Each
timestep is saved under `filename.data/###.h5`, while the main VTKHDF file
`filename.vtkhdf` loads these files seamlessly when opened in ParaView. This
approach allows for efficient storage and access of large temporal datasets
while maintaining compatibility with the VTKHDF specification. Please note that
the data must be stored as specified above to function. A run interrupted while
writing a timestep normally leaves the file of the timestep being written in
`filename.data/` without data. Readers ignore such a file, and the next write
of that timestep replaces it.

Please see the HDF5 documentation for Virtual Datasets if needed:
https://support.hdfgroup.org/documentation/hdf5/latest/_v_d_s_t_n.html

### Limitations {#vtkhdf-limitations}

- High order Lagrange cells are not supported by all visualisation tools. If you
  encounter issues visualising the output, try enabling subdivision into linear
  sub-cells as described above.
- Neko reads back `.vtkhdf` files written by Neko on the mesh of the case, for
  example in a Brinkman `file` object. The file may have another polynomial
  order than the case: in 3D it is interpolated to the order of the case,
  element by element, as an `fld` file is; in 2D the orders must match. A file
  whose element count or dimension differs from the case stops with an error.
  The elements must also be numbered as in the case, which is not checked, so
  a file from a load-balanced run must be read with its load-balanced mesh.
  A file written without a time holds one step, so only its step 0 can be
  read.
- Adaptive mesh refinement (AMR) output is not yet implemented.

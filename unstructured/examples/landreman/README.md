# Landreman family-1 heat-balance comparator

This case uses the closed B/J/p from KIN6D NN2's Landreman family-1 test:
eps=0.02, p_a=0.25, mu0=1. Its wall is the exact flux surface psi=0.09,
rather than NN2's circle R_c=0.99, r_w=0.3. The two domains share the same
analytic solution, but wall conditions and integral reference values differ.
The analytic geometry and contravariant B are stored in the subset of the
VMEC NetCDF format consumed by M3D-C1. No VMEC solver is run, and the file
is not evidence of a converged VMEC equilibrium. The uniform iota=2 family
has closed field lines; a prescribed-iota VMEC solve is degenerate here.

`iread_heatsource=2` loads `profile_heatsource_3d` before element assembly.
The source is added to the existing heating models, only in plasma elements,
at physical R/Z in the stellarator build. The file has two header records:

```
nr nz nphi
r0 dr z0 dz toroidal_period
```

Each subsequent record contains nr normalized volumetric Q values, with Z
varying between records and phi varying between Z blocks. R and Z nodes are
uniform; phi nodes are j*period/nphi with no duplicated endpoint. Trilinear
interpolation is periodic in phi. Signed values are preserved and scaled by
ghs_rate. Missing/malformed files and points outside R/Z coverage stop the
run. Mode 1 retains its original flux-profile behavior. This new mode assumes
the cylindrical physical angle for toroidal geometry.

With n=1, equal ion/electron temperatures, kappai_fac=1 and ipres=0,
the steady source is Q=-kappat laplacian(p). Both heat diffusion and Q carry
the same Gamma-1 factor in the time equation. No Gamma factor is applied to
Q alone. kappat=1e-3; kappar=0 or .999 gives chi_parallel/chi_perp=1 or 1000.
eta=1e-7 and viscosity=1e-3 permit small resistive motion. Ohmic heating is
disabled. Boundary B and the initial wall pressure are held, and flow is
zero at the wall. eps=0 removes the random perturbation seed; analytic eps
is in the input geometry and fields, not the M3D-C1 perturbation parameter.

From this directory, `python3 prepare.py CASE_DIR` makes the analytic inputs;
copy C1input and the existing circular logical mesh/model and MUMPS options
to CASE_DIR. `job.sbatch` expects the case, a patched `bin/m3dc1_3d_st`,
and the existing dependencies in `$HOME/m3dc1-build`. It is an unsubmitted
three-task array: source on at both ratios, then a ratio-1 source-off control.
All cases run 300 steps of dt=5. They refuse to overwrite an existing run.
Solver divergences that otherwise return zero are treated as errors.

`analyze.py ROOT` is run locally after outputs are collected. The job exports
small signals.h5 files using h5copy; large C1.h5 field files stay on scluster.
The pre-declared decision rule is in analyze.py. PASS means integral heat
balance and energy retention only: pressure and magnetic energy <=5% error,
injected power <=1%, kinetic/magnetic <=1e-4, and pressure stationarity on
the last 150 tau_A; the control must lose >=10% pressure. Initial volume and
energy checks distinguish invalid initialization from a physical FAIL.
This does not establish spatial B/p errors, D3, convergence orders or V.
M3D-C1's uniform scalar resistivity does not match NN2's g_parallel(R,Z,phi)
or its current-constrained loop voltage. Do not claim full NN2 reproduction.

Native focused checks: configure/build `../../tests` with CMake, optionally
setting `LANDREMAN_CASE_DIR` to the prepared case directory, then run CTest.
The optional native reader checks the generated geometry, B and heat table
against the analytic state. The checks also cover signed interpolation against
a trilinear oracle, the heat
source against finite differences of p, curl B and force balance, and verdict
behavior on manufactured steady/decaying time histories.

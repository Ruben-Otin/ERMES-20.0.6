# Conventions in ERMES 20.0.6

This page collects the conventions that someone writing ERMES input files without GiD, or reading ERMES output with
their own scripts, has to know. Every item gives the rule, where it lives in the source, and the run that checked it.
The runs used the ERMES 20.0.6 release built from this repository. One exception: the constants check (item 7)
compared fields beyond the 6 digits the release prints, so it was run on the same code with only the output precision
raised.

## 1. Time dependence: e^(−iωt)

Fields are complex amplitudes F, with the physical field F(r, t) = Re[F e^(−iωt)].
- A wave travelling along the unit vector k̂ is e₀ e^(+i k₀ k̂·r).
- A lossy material has Im(ε_r) > 0: the conductivity enters as ε + iσ/ω.
- The field at time t is E(t) = rE cos ωt + iE sin ωt (`Kernel::CalculateOnGaussPoints`, `sources/kernel.cpp` l. 1367-1369).

**Checked:** a plane wave launched through a plane-wave Robin face (`GRC`) at y = 0 into a box periodic in x and z
(30 GHz, mesh λ/6, second-order edge elements) is e₀ e^(+i k₀ y): the computed field matches it with amplitude
0.99963 and phase +0.0009 rad (relative L2 error 3.1 %, all of it mesh error).

## 2. Units

| Quantity | Unit |
|---|---|
| Coordinates (nodes, port corners, beam waist, plasma geometry) | m |
| `ProblemFrequency`, `SweepFrequency` | rad/s (ω = 2πf, not f) |
| Frequency column of the output tables (`Integrals/`) | Hz |
| Permittivity, permeability | relative to ε₀, μ₀ |
| Conductivity | S/m |
| Field amplitudes (ports, plane waves, beams) | V/m |
| Phases (inputs and outputs) | rad |

**Checked:** the same plane-wave run, with `ProblemFrequency = 188495559215.39` for 30 GHz.

## 3. Boundary faces: the node order sets the normal

ERMES never looks at the tetrahedron next to a boundary face. Each boundary triangle takes its normal from its own
three nodes, as

    n = (P2 − P0) × (P1 − P0)

(for example `GenericRobin_2eg_FullWave::Calculate_Exterior_Normal`). This must point **out of the domain**: seen
from outside, the nodes go clockwise. A mesh converter can check each triangle against the fourth node of the
tetrahedron it belongs to.

Where the direction matters:
- **`GRC` plane-wave and Gaussian-beam sources:** the source term is linear in n,
  (n n − I) − (k̂ n − (k̂·n) I) acting on the incident field (`GenericRobin_2eg_FullWave.cpp`, l. 1082-1092). With n
  pointing out of the domain, against the incoming k̂, it gives twice the incident tangential field, the usual Robin
  source. With n pointing in, the two terms cancel and **the source vanishes without a message.**
- **`PSIE` surface integrals:** the normal flux of S and J takes its sign from n (item 4).
- **`PEC`, `PMC`, `TEC`:** the face normals are summed at each node, so the faces must be oriented consistently.

Where it does not matter: the `GRC` and `FF` stiffness terms are quadratic in n.

**Checked:** in the plane-wave run of item 1, writing only the 72 source triangles at y = 0 the other way round
(nodes 2 and 3 swapped) gives a largest field component of 3.8e-17 V/m instead of a field of 1 V/m. The run finishes
normally (exit status 0) and prints no warning.

## 4. Poynting vector: the nodal result and the surface integral differ by a factor of 2

- The nodal result `Poynting_vector` (`ProblemType = Show_Poynting_Vector;`) is the time average
  ½ Re(E × H̄), in W/m² (`sources/modeler.cpp`, l. 12716-12718).
- In `Integrals/Surface-<id>-Integrals.dat`, the last column of the S row is ∫ Re(E × H̄)·n dS, **without the ½**
  (`Modeler::Generate_Srf_Intgrl_Element_FullWave`, l. 5605-5618). The power through the surface is half of it.
  n is the normal of item 3, so the sign follows the node order of the `PSIE` triangles.
- The integral uses the nodal fields at the three vertices of each triangle, each weighted by a third of its area.

**Checked:** in the plane-wave run of item 1, on three surfaces (the entry face, an interior plane and the exit face),
the file's ∫ Re(Sn) equals twice the area integral of the printed nodal `Poynting_vector`·n, with the same vertex rule,
to 2e-16. Its sign is negative on the entry face, whose normal points out of the box against the wave, and positive
on the other two. The three fluxes agree in magnitude to 0.2 %.

## 5. Nodal results are less accurate than Gauss-point results

With `Results_On_Nodes`, E and H are given at the mesh vertices, where an edge-element field is least accurate; H,
from the curl of E, is less accurate than E. With `Results_On_4GP` or `Results_On_1GP`, they are given at Gauss points
inside each element.

**Checked:** in the plane-wave run of item 1 (|e₀| = 1 V/m), averaged over an interior plane:

| Mesh | \|E\| at the nodes | η₀\|H\| at the nodes | Poynting vector at the nodes, over the plane-wave value |
|---|---|---|---|
| λ/6 | 1.028 | 1.085 | 1.115 |
| λ/12 | 1.0075 | 1.022 | 1.030 |

The excess falls about four times when the mesh size halves (as h²). At the Gauss points of the λ/6 mesh, the
amplitude of E is 0.99963. For quantitative work, use Gauss-point results or a finer mesh.

## 6. The Gaussian beam's E₀

The Gaussian-beam source's amplitude E₀ is the peak electric field at the centre of the waist. The beam then carries
P = π w₀² E₀² / (4 η₀), with w₀ the waist radius (1/e of the field).

**Checked:** in a vacuum box of 6λ × 6λ × 3λ (30 GHz, w₀ = 1.5λ, E₀ = 1 V/m, `GB_port_match` Standard), the power
injected, from `ProblemType = Calculate_Power_Balance;`, matches π w₀² E₀² / (4 η₀) = 4.684e-7 W to 3.1e-3 on a
λ/2.5 mesh and to 9.2e-4 on a λ/3 mesh.

## 7. Physical constants

Every live code path takes ε₀, μ₀ and c₀ from `ERMES/Utils/PhysicalConstants.h` (CODATA 2022). The older,
hard-coded values remain only in `Legacy_Elements`. Since ε₀μ₀c₀² = 1 only to about 1e-12, ERMES's wavenumber
k₀ = ω √(μ₀ ε₀) is 6.0e-13 above ω/c₀. This matters only when comparing fields with another code beyond about
12 significant digits; such a code should use ERMES's k₀.

**Checked:** on the plane-wave case of item 1, an independent finite-element solver of the same discrete problem
agrees with ERMES to 9.8e-14 when it uses ERMES's k₀, and to 3.3e-12 when it uses ω/c₀.

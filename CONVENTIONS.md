# Conventions in ERMES 20.0.6

This page collects the conventions that someone writing ERMES input files without GiD, or reading ERMES output with
their own scripts, has to know. Every item gives the rule, where it lives in the source, and how it was checked: by a
run, or, where it says so, by reading the source only.

Source paths are relative to `ERMES_CPP_20.0.6/`, and line numbers are those of the 20.0.6 release.

Which build each run used: items 1, 2, 3, 4, 5 and 7 ran on ERMES 20.0.6 built from this repository with one change, the
output precision raised to 17 significant digits (the full-precision change, proposed separately). Item 4's agreement
to 2e-16 and item 7's to 1e-13 need those digits; the release, which prints 6, shows them only to about 1e-6. Item 6
ran on the 20.0.6 release. Every run is the same small case unless the item says otherwise: a plane wave launched
through a plane-wave Robin face (`GRC`) at y = 0 into a box periodic in x and z, at 30 GHz, second-order edge
elements, mesh λ/6 (λ the vacuum wavelength), with a plane wave of amplitude |e₀| = 1 V/m.

## 1. Time dependence: e^(−iωt)

Fields are complex amplitudes F, with the physical field F(r, t) = Re[F e^(−iωt)].
- A wave travelling along the unit vector k̂ is e₀ e^(+i k₀ k̂·r).
- The field at time t is E(t) = E_r cos ωt + E_i sin ωt, where E_r and E_i are the printed real and imaginary parts
  (the results `rE` and `iE`; `Kernel::CalculateOnGaussPoints`, `sources/kernel.cpp` l. 1367-1369).
- A lossy material, in the frequency-domain mode, has the effective permittivity ε + iσ/ω (relative: ε_r + iσ/(ωε₀)),
  so Im(ε_r) > 0 (`w2cEps`, `ERMES/VolumeElement_2eg_FullWave.cpp` l. 951). This was read from the source, not run; the complex-frequency mode was not checked.

**Checked:** in the plane-wave case, the computed field matches e₀ e^(+i k₀ y) with amplitude 0.99963 and phase
+0.0009 rad. This checks the sign of the spatial phase and the time convention, not the lossy line. The relative L2
difference from the exact wave is 3.1 % on this mesh; item 7's comparison with a second solver of the same discrete
problem (9.8e-14) shows that it belongs to the discretisation, not to ERMES's solve.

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

The parser hands the number after `ProblemFrequency` (or the three after `SweepFrequency`) to the kernel unchanged
(`sources/input_c_parser.cpp` l. 2473 and 2478; `Kernel::SetFrequency`, `sources/kernel.cpp` l. 972, or
`Kernel::SweepFrequency`, l. 59-79, which calls `Modeler::Set_Frequency`, `sources/modeler.cpp` l. 9104), and ERMES
uses it as ω, for example in k₀ = ω √(μ₀ ε₀) (item 7). The writers of the `Integrals/` files print ω / 2π
(`ERMES/Utils/MatrixFileWritting.cpp` l. 589 for volumes, l. 1199 for surfaces). In the complex-frequency mode they
print instead the real and imaginary parts of the complex frequency as read from its input file, with no 2π
(l. 662-663, 1272-1273), so the "Hz" of the table holds in the frequency mode only (read from the source).

**Checked:** only the two frequency rows were run: `ProblemFrequency = 188495559215.38757` (2π × 30 GHz) gives the
30 GHz wave of item 1, and the `Integrals/` files print 2.9999999999999996e+10 in their frequency column (ω / 2π, one
unit in the last place below 3e10). The other rows were not
run.

## 3. Boundary faces: the node order sets the normal

To orient a boundary face, ERMES does not look at the tetrahedron next to it. Each boundary triangle P0 P1 P2 takes its unit normal n
from its own three nodes, along

    (P2 − P0) × (P1 − P0)

(for example `GenericRobin_2eg_FullWave::Calculate_Exterior_Normal`; the cross product's length, twice the area, is
not used). n must point **out of the domain**: seen from outside, the nodes go clockwise. A mesh converter can check
each boundary triangle against the fourth node P3 of its tetrahedron: (P2 − P0) × (P1 − P0) · (P3 − P0) < 0. For an
interior integration surface (item 4), order the triangles so that n points the way the flux is to be counted.

Where the direction matters:
- **`GRC` plane-wave and Gaussian-beam sources.** The source acting on the incident field is
  (n n − I) − (k̂ n − (k̂·n) I) (`ERMES/GenericRobin_2eg_FullWave.cpp`, l. 695-705 for the plane wave, l. 1082-1092
  for the beam). Its first part is even in n and its second odd. With n out of the domain and the wave at normal
  incidence it gives −2 times the incident tangential field, the usual Robin source; the residual adds jk/μ times its
  integral over the face (l. 777, 797; beam l. 1210, 1230).
  If the face is written the other way round:
  - at normal incidence the two parts cancel and **the source vanishes without a message** (run below);
  - at an angle θ from the normal, the Standard port keeps a fraction tan²(θ/2) of the source's magnitude: 0.008 at 10°, 0.07 at
    30°, 0.17 at 45° (evaluated from the source matrix above, not run);
  - with the Matched beam port, the source is zero at every angle up to 60° from the normal (|k̂·n| ≥ 0.5); on faces
    at more than 60° the Matched port falls back to the Standard one, with a warning on screen, printed once per run (`Get_Matched_Port_Tensor`,
    l. 201-215), and the fraction is tan²(θ/2) again (read from the source, not run).

  ERMES gives no warning here: from the face's own nodes, a reversed source face is the same as an exit face
  carrying the same property. Telling them apart takes the tetrahedron next to the face, as in the converter test
  above.
- **`PSIE` surface integrals:** the normal flux of S and J takes its sign from n (item 4; run for S, J was zero in that run).
- **`PEC`, `PMC`, `TEC`:** the face normals are summed at each node, so the faces must be oriented consistently
  (read from the source, not run; what a user would see with mixed orientation was not tried).
- **Contact surfaces** (dielectric discontinuities, where ERMES pairs the nodes of the two materials): the same
  holds. Each face's normal comes from the same cross product and is averaged at each node
  (`Modeler::Calculate_Contact_Normals` and `Set_AvgNormals_Contact`, `sources/modeler.cpp` l. 471-540), so faces
  with mixed orientation spoil the average. The contact matrix itself uses only n n (`Get_Contact_Matrix_FullWave`),
  and which side is which is set by the two materials (the one with the larger |ε + iσ/ω| is the "R" side, l. 181-190), so turning the
  whole surface round changes nothing in the contact term. Read from the source, not run.

Where it does not matter: the `GRC` and `FF` stiffness terms are quadratic in n (read from the source).

**Checked:** in the plane-wave case, writing only the 72 source triangles at y = 0 the other way round (P1 and P2
swapped) gives a largest printed field component of 3.8e-17 V/m, against 1 V/m. The run finishes with exit status 0,
and its `.info` and `.err` files hold no warning. The same on a λ/12 mesh: 7.1e-17 V/m.

## 4. Poynting vector: the nodal result and the surface integral differ by a factor of 2

- The nodal result `Poynting_vector` (`ProblemType = Show_Poynting_Vector;`) is the time average
  ½ Re(E × H̄), in W/m² (`sources/modeler.cpp`, l. 12716-12718).
- In `Integrals/Surface-<id>-Integrals.dat`, the last column of the S row ("si( r(Sn) )") is ∫ Re(E × H̄)·n dS,
  **without the ½** (`Modeler::Generate_Srf_Intgrl_Element_FullWave`, `sources/modeler.cpp` l. 5605-5618; the real
  part is taken when the file is written). The power through the surface is half of it. n is the normal of item 3,
  so the sign follows the node order of the `PSIE` triangles.
- The integral uses the nodal fields at the three vertices of each triangle, each weighted by a third of its area. It
  therefore carries the error of the nodal fields (item 5): in the plane-wave case on the λ/6 mesh, half the integral
  is 11 % above the plane wave's power.

**The rows of an integrals file.** `Integrals/Surface-<id>-Integrals.dat` and `Volume-<id>-Integrals.dat` get five
rows for each frequency, in this order: E, H, B, J, and last S (surfaces) or F (volumes). Every row starts with the
frequency in Hz (item 2). In the E, H, B and J rows, with V standing for that row's field, the next six columns are the modulus and
the phase (rad) of the integral of each complex component, |∫V_x| and arg ∫V_x, then the same for y and z, and the
last two are ∫|V| and ∫|V|², with |V|² = |V_x|² + |V_y|² + |V_z|². The last row differs:
- **S (surfaces):** the integrals of the components of E × H̄ (modulus and phase), then |∫ J·n dS| and
  ∫ Re(E × H̄)·n dS, the column of the bullet above (`MatrixFileWritting.cpp` l. 1247-1252; `modeler.cpp`
  l. 5605-5618).
- **F (volumes):** the integrals of the components of J × B, the product of the two complex amplitudes, with no
  conjugate and no ½, so it is not the time-averaged force density ½ Re(J × B̄); then ∫|J × B| and Re ∫ J̄·E dV,
  again without the ½ of the time-averaged power (`MatrixFileWritting.cpp` l. 589-641; the sums in
  `Modeler::Generate_Vol_Intgrl_Element_FullWave`, `modeler.cpp` l. 5313-5420).

The layout was read from the source and seen in the files of a run with three surfaces and one volume, in vacuum,
so its J and F rows were zero; only the S
row's last column was checked against an independent number (below). The complex-frequency mode writes two frequency
columns, Re and Im, in place of the one.

**Checked:** in the plane-wave case, on three surfaces (the entry face, an interior plane and the exit face), the
file's ∫ Re(Sn) equals twice the area integral of the printed nodal `Poynting_vector`·n, with the same vertex rule,
to 2e-16 (λ/6 and λ/12 meshes). Its sign is negative on the entry face, whose normal points out of the box against
the wave, and positive on the other two.

## 5. Nodal results differ from Gauss-point results

With `Results_On_Nodes`, E and H are given at the mesh vertices: each vertex's value is the average, over the elements
that share it, of each element's field at that vertex (`Calculate_E_Element`). With
`Results_On_4GP` or `Results_On_1GP`, they are given at Gauss points inside each element.

**Checked:** in the plane-wave case, averaged over an interior plane (y = 4L/9 on the λ/6 mesh, L/2 on the λ/12 mesh,
L the box length):

| Mesh | \|E\| at the nodes | η₀\|H\| at the nodes (η₀ the impedance of free space) | Poynting vector at the nodes, over the plane-wave value |
|---|---|---|---|
| λ/6 | 1.028 | 1.085 | 1.115 |
| λ/12 | 1.0075 | 1.022 | 1.030 |

On the λ/6 mesh, the amplitude of E fitted at the Gauss points is 0.99963 (H was not compared there). The nodal
excess fell between these two meshes, but two meshes don't give a rate, and in a Gaussian-beam box on coarser meshes
(λ/2 to λ/6) it did not fall steadily. For quantitative work, compare nodal results with Gauss-point results, or check
them on a finer mesh.

## 6. The Gaussian beam's amplitude

The Gaussian-beam source has two field amplitudes, E_1 and E_2 (the two polarisations), and two waist radii,
w_1 and w_2. The entries of the beam's `GRC` property that hold them (counted from 0;
`GenericRobin_2eg_FullWave::GetResidualVector_Gauss_Beams`, `ERMES/GenericRobin_2eg_FullWave.cpp`, at the lines
given):

| Input | Entry | Lines |
|---|---|---|
| E_1, along the polarisation vector: modulus (V/m), phase (rad) | `COMPLEX_NEUMANN_FLOW` [3], [4] | 1030-1031 |
| E_2, along k̂ × p̂: modulus (V/m), phase (rad) | `COMPLEX_IBC` [0], [1] | 1042-1043 |
| w_1, along p̂; w_2, along k̂ × p̂: 1/e field radii (m) | `COMPLEX_IBC_2o` [0], [1] | 976-977, 1161-1165 |
| Centre of the waist (m) | `COMPLEX_NEUMANN_FLOW` [0], [1], [2] | 1067-1069 |
| Polarisation vector p̂; beam direction k̂ | `SINUSOIDAL_SURFACE_CURRENT` [0-2]; [3-5] | 984-995 |
| Port type: 3 Standard, 4 Matched | `COMPLEX_NEUMANN_FLOW` [5] | 179, 239 |

ERMES normalises k̂, removes from p̂ its part along k̂, and takes the perpendicular direction as k̂ × p̂
(l. 996-1019). At the waist the field falls as exp(−x²/w²) across it (from the beam's complex parameter, with the
Rayleigh range ½ k w², l. 1063-1064 and 1140-1174), so w is the radius at which the field falls to 1/e. If either
radius is zero or negative, or p̂ is parallel to k̂, the face gets no source and ERMES says nothing (l. 979, 1010).
The entries are the same for the other element orders (`GenericRobin_1eg`, `1st`, `2nd`, `3sb`). The beam port's
Robin coefficient uses ε₀ and μ₀ whatever the material next to the face (`Calculate_jK_div_Mu`, l. 236-245), so the
source face should border vacuum. These rows were read from the source; the run below set only E_1, a round waist
and the Standard port. For a beam at normal incidence with its waist
on the source face, the amplitude is the peak field at the centre of the waist, and the beam carries
P = π w_1 w_2 (|E_1|² + |E_2|²) / (4 η₀); with one polarisation and a round waist
of radius w₀ and amplitude E₀, P = π w₀² E₀² / (4 η₀).

**Checked** (power only, one polarisation, round waist, normal incidence, Standard port): in a vacuum box of
6λ × 6λ × 3λ (30 GHz, w₀ = 1.5λ, E₀ = 1 V/m), the injected power reported by `ProblemType = Calculate_Power_Balance;`
matches π w₀² E₀² / (4 η₀) = 4.684e-7 W to 3.1e-3 on a λ/2.5 mesh and to 9.2e-4 on a λ/3 mesh. ERMES computes
this power from the solved field, not from the formula: on each source face it adds Im[x^H (A x − b)] / (2ω), with
x the solved unknowns and A, b the face's matrix and source (`Modeler::Add_Element_Power`, `sources/modeler.cpp`
l. 9450-9561, the face branch at l. 9550-9555), and `End_Power_Balance` (l. 9570-9590) sums these into P_in. So the check is not circular (read from the source), but it measures the net power in
through the source face: the incident power less any power that comes back out through it. The peak field
itself was not checked in this run: the box field read at the nodes is 5-8 % above E₀, as item 5 leads one to
expect.

## 7. Physical constants

The non-legacy sources take ε₀, μ₀ and c₀ from `ERMES/Utils/PhysicalConstants.h` (CODATA 2022); a search of them
found no other copy. Older hard-coded values remain in `Legacy_Elements`. Since the three stored constants satisfy
ε₀μ₀c₀² = 1 only to about 1e-12, ERMES's wavenumber k₀ = ω √(μ₀ ε₀) is 6.0e-13 above ω/c₀ (relative). The phase this
puts between ERMES and a code using ω/c₀ grows with distance, as (k₀ − ω/c₀) ℓ. A code compared with ERMES's complex
fields should use ERMES's k₀ (and, for an exact plane wave, the impedance ω μ₀ / k₀).

**Checked:** on the plane-wave case, an independent finite-element solver of the same discrete problem agrees with
ERMES to 9.8e-14 when it uses ERMES's k₀, and to 3.3e-12 when it uses ω/c₀.

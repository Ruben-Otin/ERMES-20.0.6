# ERMES 20.0.6 — changes with respect to ERMES 20.0.5

## 1. New "Build_B" solving mode
- `sources/kernel.cpp`, `includes/kernel.h`: new `Kernel::Build_B_Vector()`, called from `Build_Linear_System()`
  when `Build_B_Mode` is selected. It reads only the files that can contribute to the B vector ( `-5.dat` J
  sources, `-7.dat` Robin and port elements, and `-4.dat` volume elements only if there are fixed voltages ),
  runs the imported volume element / Robin / J source builders, writes the files and stops ( exit status 0 ).
- `sources/modeler.cpp`, `includes/modeler.h`:
  - `Set_System_Matrix_Size()`: in Build_B mode only `b_vector` is allocated ( no `A_matrix`, `A_matrix_aux`
    or `x_vector` ); `A_matrix_aux_new` is allocated when imported Robin conditions are used.
  - Volume elements ( full wave, cold plasma, electrostatic ): skipped unless a node has a fixed voltage; then
    only the Dirichlet residual is assembled ( new `BuildB_Element_Has_Dirichlet_FullWave/_Electrostatic()` ).
  - Far-field elements ( full wave and cold plasma ): skipped ( no source term ).
  - Generic Robin ( full wave and electrostatic ), rectangular TE10 and coaxial TEM ports: the stiffness matrix is
    not calculated; only the residual vector is transformed and assembled. Release mode is unchanged ( same call
    order ).
  - `Build_Imported_VolElmts()`: only the residual ( `Vector_R_IVEM.bin` + Dirichlet term of `Matrix_K_IVEM.bin` ).
  - `Build_Imported_RobinBCs()`: the matrix `Matrix_P_IRBC.bin` is assembled on `A_matrix_aux_new` with the new
    `Assemble_ElementMatrix_to_Global_Aux_New()`, always full ( non-symmetric ) storage.
  - New `Write_Build_B_Files()`: `Vector_B_new.bin`, and `Matrix_A_aux_int_new.bin` / `Matrix_A_aux_cmplx_new.bin`
    ( stale `_new` matrix files are removed when no imported Robin condition is used ).
  - `Check_Consistency()`: a frequency sweep no longer turns Build_B into Release; the initial frequency is used.
  - `Print_Set_Up_Info()`: shows "Solving mode: Build_B". New `Is_BuildBMode_On()`, `BuildB_Needs_Volume_Elements()`.
- `ERMES/Utils/MatrixFileWritting.cpp/.h`: `WriteVectorInFile( b, FileName )` and
  `WriteAuxMatrixInFile( A, IntFileName, CmplxFileName )` overloads ( same formats ); the old functions call them.
- Verified on test problems ( all element types, AV potentials On/Off, electrostatic, frequency sweep, imported
  Robin / J / volume matrices, PEC, ports, plane waves, Gaussian beams, fixed voltages ): `Vector_B_new.bin` is
  bitwise identical to the `Vector_B.bin` of the Release mode, and the Release mode output is bitwise identical
  to ERMES 20.0.5 ( before the corrections of section 3, which change the results of the cases listed there ).

## 2. Problemtype
- `ERMES.prb`: help text of "Solving mode" updated ( four modes, Build_B file names ).
- Manual: Build_B mode described in Chapter 3 ( Solving mode ).

## 3. Corrections ( reported with reproduction cases on a 48-tetrahedra cube; checked against exact solutions )

Every modified spot carries an "ERMES 20.0.6" comment in the code.

### Field reconstruction in frequency sweeps (`includes/modeler.h`) **[results change]**
- `Save_System_Solution_FullWave()` only refreshed the free DOFs. The coordinate updates that follow ( `UpdateCoord_EPEC`,
  `UpdateAxisToCartesian`, `UpdateCoord_DisctAV` ) rotate the nodal values from ( n, t, b ) to ( x, y, z ) in the same
  storage, so from the second point of a sweep on the fixed local components started from the rotated Cartesian value
  ( e.g. Ez read back as the fixed Eb: a transverse field equal to half of the Ez integral of an earlier frequency ).
  The prescribed value of every fixed DOF is now stored before the first rotation ( `mPrescribedFixedValue` ) and
  restored at every solve. All formulations; single-frequency runs and first sweep points are bitwise unchanged.

### TE10 / TEM port projection (`ERMES/RWPortTE10_*`, `ERMES/CoaxialPortTEM_*`, new `ERMES/Utils/TriangleGradient.h`) **[results change]**
- `GetProjection()` and `GetNormalization()` are multiplied by the Jacobian 2 * area of each triangle ( the weights of
  the reference triangle add up to 1/2 ). S parameters no longer depend on the grading of the port mesh.
- With AV potentials, the tangential gradient of phi' on the port triangle is added to A before the projection
  ( E = jw ( A + grad(phi') ) ). Only jw A was projected: with edge elements the result depended on the gauge.

### Charge of the impressed currents in A-phi (`ERMES/JSource_*`, new `ERMES/Utils/ChargeSource.h`, `includes/element.h`, `sources/modeler.cpp`, `sources/kernel.cpp`) **[results change]**
- The scalar equation is the divergence of Ampere's law, div( w^2 eps ( A + grad(phi') ) ) = - div( J ); its weak form
  has the right-hand side int J . grad(lambda_i), which was taken as zero. The J source elements now add, in A-phi mode,
  the 4 phi' entries R_i = grad(lambda_i) . int_K J dV ( exact for the linear current of the elements ), with the same
  DOF layout as the volume elements ( new `Element::GetScalarSourceVector()` ). With edge elements this is the
  consistency condition of the singular system. Covers J sources, imported nodal J and imported element J.
- `Modeler::Report_Impressed_Charge()` writes the charging current ( sum over the nodes of |int J . grad(lambda_i)|, PEC
  excluded ) when it is above 1e-8 of the element-wise sum, with a warning for nodal E formulations, which do not include
  the charge.
- The term is controlled by the GiD option `Imp_J_charge` ( Off by default ); see "Imp_J_charge option" in section 6.
  With Off nothing of this section applies: no scalar source, no diagnostic, the ERMES 20.0.5 behaviour.
- Verified with a current normal to a lossy conductor ( entering it through its surface ), sigma / ( w eps0 ) = 1.8 to
  18 000: against the exact 1D solution all the A-phi formulations ( RME1, RME2, LL2P, EDG1 ) and the edge E
  formulations are exact ( 6 printed digits ); nodal E is wrong by about 110 % and warns. In 3D ( current column
  entering a grounded conductor ) nodal A-phi converges to the EDG2 solution as edge E does ( 8 % -> 3 % from h = 1/8 to 1/16 ).
- Manual: equations ( B.13 ), ( B.19 ) and the regularized / LL2P A-phi forms, with a note on the natural boundary
  condition and on coils interpolated on faceted meshes.

### Prescribed voltages with AV potentials (`sources/modeler.cpp`, `includes/modeler.h`) **[results change]**
- `FixCDof()` stores the voltage and `Update_FullWv_Voltage_Scaling()` recomputes phi' = phi / ( -jw ) ( -s in complex
  frequency mode, as in the field reconstruction ) in `Set_Frequency()`. Before, phi' was computed once with
  -j * mProblemFrequency: wrong in complex frequency mode ( 90 degree rotation for a real s, factor 1/(2 pi) for an
  imaginary s because mProblemFrequency = 2 pi Imag(s) ) and in frequency sweeps ( initial frequency at every point ).

### LL2P quadrature (`ERMES/VolumeElement_3sb_FullWave.cpp`, `ERMES/VolumeElement_3sb_ColdPlasma.cpp`) **[results change, accuracy]**
- `Add_CurlDiv_LL2P_Matrix()` ( and the cold plasma `Get_CurlDiv_LL2P_Matrix_Ef/_AV()` ) use `GaussPoints3D_Order5`
  ( 125 points, exact to degree 9 ) instead of `GaussPoints3D_Order4` ( 64 points, degree 7 ). The bubble-bubble mass
  terms have degree 8 ( 4 % error in one entry of the reference mass matrix with the 64-point rule ).

### Iterative solvers (`linear_solvers/*_complex_solver.cpp`, `complex_solver.cpp/.h`, `sources/main.cpp`)
All the iterative solvers ( BiCG and QMR, with and without diagonal preconditioner, and their cold plasma versions for
Full_matrix, Herm-Symm and Herm-Full storage ) now behave in the same way, with or without Imp_J_charge:
- The true relative residual ||b - A x|| / ||b|| of the original system is printed every `Iteration_step` iterations.
  Before, BiCG and the diagonally preconditioned QMR printed the residual of their recurrence or of the scaled system,
  and the cold plasma solvers their recursive estimate ( e.g. Eddy_Currents with Imp_J_charge On: 4e-11 printed, true
  residual 2e-4 ).
- The true residual is the stopping test: a solve stops when it is below the tolerance, or at `Max_iterations`. It is
  computed every `Iteration_step` iterations and whenever the recursive estimate of the solver falls below its
  threshold; if the estimate has drifted below the true residual, its threshold is tightened and the iterations
  continue ( the recurrences are not changed ). Before, BiCG and the cold plasma BiCG stopped on their estimate ( e.g.
  diagonal BiCG on Eddy_Currents: stopped at 108 iterations with a true residual of 5.4e-5 > 1e-5; now 120 iterations,
  5.9e-6 ), and QMR only checked the true residual when its estimate reached the tolerance.
- The final true residual decides the result: below the tolerance, "CONVERGENCE ACHIEVED"; otherwise "NO CONVERGENCE",
  the fields are still written, `FinishSolver()` counts the solve and `main()` returns exit status 2 ( with a message on
  stderr ) instead of 0. The "solver estimation" and the "residual gap" warning are no longer printed.
- New `ComplexSolver::IterationCheck()` ( called after each iteration by the ten solver loops ) and
  `ComplexSolver::TrueRelativeResidual()` ( product of each storage; for the diagonally preconditioned solvers, residual
  of the original system computed from the scaled y and P b ). Checked with a harness on random systems for the 16
  combinations of solver, storage and preconditioner ( true residual computed independently; converged and
  not-converged cases ), and on Eddy_Currents ( all solvers; Imp_J_charge Off converges in 116 QMR iterations as before ).
  The true residual is only computed when it is printed or checked: one extra matrix-vector product per
  `Iteration_step` iterations.

### Cold plasma (`ERMES/ColdPlasma.cpp/.h`)
- New `Check_Imported_Tensor_vs_Storage()`: Hermitian storage requires a Hermitian tensor; an imported non-Hermitian
  tensor ( lossy with damping off ) switches to full storage with a warning, as `Check_Matrix_Storage_vs_Damping()`.

### Python scripts (GiD package: `Import_Scripts/Current_J_Scripts/*.py`, `Plasma_Scripts/eqdsk_reader.py`)
- `RectBivariateSpline( R, Z )` returns a ( 1, 1 ) array, which NumPy >= 2 does not assign to a scalar element.
  `.ev( R, Z )` is used instead ( same values ).

### LL2P elements in cold plasma mode (`ERMES/VolumeElement_3sb_ColdPlasma.cpp`) **[results change]**
- `Get_CurlDiv_LL2P_Matrix_Ef()`: the regularization term was assembled as D^T M D, with D the projected divergence of
  [e]*N ( complex: the Stix off-diagonal terms are imaginary ). It is now D^H M D, i.e. Div( conj([e])*Ni ) on the test
  side, as in the RME cold plasma elements. The plasma element matrix is now Hermitian ( deviation 1e-4 before, 1e-16
  now ), so Herm-Full, Herm-Symm and Full_matrix give the same solution ( they differed by 0.1-0.2 % in a test, also in
  20.0.5 ), and the iterative solvers converge ( BiCG did not converge in 10 000 iterations in the same test ). Results
  of LL2P cold plasma models change with every storage. The A-phi version ( `Get_CurlDiv_LL2P_Matrix_AV()` ) has a real
  divergence matrix and is not affected.

### Results files (`sources/gid_output.cpp`, `includes/gid_output.h`)
- The destructor of `GidOutput` called `GiD_ClosePostResultFile()` also when no results file had been opened ( frequency
  sweeps ), which fails an assert of gidpost in debug builds ( `make DEBUG=1`, Visual Studio Debug: abort at the end of
  every sweep; harmless in release builds ). Only the files opened by `SetFileFormat()` are closed now, and the ASCII
  mesh file ( `.post.msh` ) is closed explicitly. `mFirstWrite` was not initialized by the second constructor.

### Full-wave voltages with AV potentials Off (`sources/modeler.cpp`)
- They were ignored silently ( they are only defined for the A-phi formulations ); a warning is written now. The help of
  the GiD conditions says so, and gives the phase unit ( rad ).

### GiD interface (`ERMES.gid`)
- `18-Solve_and_Print.bas`: `GenData(Problem)` relied on GiD abbreviating the field name; `GenData(Problem_mode)` is used,
  as in the other templates.
- `ERMES.tcl`: the splash timer tested the window when the timer was set, not when it fired ( braces instead of quotes ).
- `ERMES.prb`, `ERMES.cnd`: help texts for the solver ( QMR stopping test, exit status 2 ), `Max_iterations` and the
  full-wave voltage conditions.

### Checks performed for this release
- AddressSanitizer / UndefinedBehaviorSanitizer build ( `make SANITIZE=1` ) run on all the reproduction cases with the
  five element types, AV potentials On/Off, frequency sweeps, waveguide ports, prescribed voltages ( real and complex
  frequency, sweeps ), Build_B mode and a cold plasma case ( RME1, LL2P, EDG1; Full, Herm-Full and Herm-Symm storages,
  with and without damping ): no memory error. A probe of the plasma element matrices found the LL2P issue above. The only UBSan report is in the parser generated by bison++
  ( `yyssp = yyss - 1`, a pointer before the array, never dereferenced ); it is harmless and left as generated.
- Imported tensor check: a damped tensor written by `Documents/Plasma_Scripts/permittivity_tensor.py` with Herm-Full
  storage is switched to Full_matrix ( same result as Full_matrix; 20.0.5 gave a 0.9 % different solution in the test ),
  and an undamped one keeps the Hermitian storage.
- Build_B: `Vector_B_new.bin` is bitwise identical to the `Vector_B.bin` of the Release mode, also with the new charge
  term and port changes.
- Compilation with additional warnings ( `-Wmaybe-uninitialized -Wduplicated-cond -Wduplicated-branches -Wlogical-op
  -Wnull-dereference` ): only unused variables in the cold plasma far-field elements and a few others ( left as they are ).

### Physical constants (`ERMES/Utils/PhysicalConstants.h`, all elements, `ERMES/ColdPlasma.cpp`, Python scripts) **[results change, ~1e-9 relative]**
- One set of constants for the whole code: CODATA 2022 in `PhysicalConstants.h` ( eps0 = 8.8541878188e-12 F/m,
  mu0 = 1.25663706127e-6 N/A^2, me = 9.1093837139e-31 kg, u = 1.66053906892e-27 kg; c and e exact ).
- Before, the volume, Robin, port, far-field, J source and electrostatic elements had their own literals ( eps0 =
  8.8541878176e-12, mu0 = 4 pi 1e-7, pi written with 14 to 32 significant digits ) and the cold plasma model used CODATA 2018.
  All 39 compiled files now use `PhysConst::Eps0`, `PhysConst::Mu0` and `PhysConst::Pi` ( the `Legacy_*` folders,
  which are not compiled, are unchanged ).
- Effect: eps0 and mu0 change by 1.4e-10 and 1.3e-10 relative to the old element values ( eps0 mu0 c^2 = 1 within
  1.2e-12 ); in the cold plasma model eps0 and mu0 change by 6.8e-10 ( CODATA 2018 -> 2022 ) and the squared plasma
  frequency by 2.0e-9 ( electron mass ). In the regression set ( RME1/2, LL2P, EDG1/2, AV On/Off, sweeps, ports,
  charged currents, cold plasma with and without damping ) the largest change is 1.6e-11 in full wave and below the
  6 printed digits of the results file in cold plasma ( EDG2 cold plasma output reproduced exactly by the old binary
  with ne scaled by the electron mass change, 1.4e-9 ). The reproduction cases and `make test` are unchanged.
- Python scripts that compute ERMES input with these constants use the same values: `permittivity_tensor.py`
  ( `Documents/Plasma_Scripts` ), `IVEM_Utils.py` and `IRBC_Plane_Wave.py` ( `Documents/Import_Scripts` ).
  The Scotty interface `scotty_to_gid.py` ( not part of the problemtype ) keeps its own constants ( it only
  converts Scotty output ).

## 4. Contributed changes ( pull requests 1-4 to the ERMES-20.0.5 GitHub repository, V. Hall-Chen )

- Written for 20.0.5 and ported to 20.0.6. Pull request 1 applied and extended to the Right-Left ( and cyclic )
  pairing; pull request 4 applied and the matched port extended to the nodal formulations and to AV potentials
  ( all formulations, see below ). The power balance of pull request 2 gives P_in, P_out and P_abs only ( no
  residual column ). `GB_port_match` is the first field of the Gaussian beam material. Pull request 2: its power pass
  is placed before the new Build_B branch of each assembly function ( a power pass inside a Build_B sweep must not
  assemble ) and before the charge diagnostic of the J sources. Pull request 3: one exit-status-2 implementation
  ( see below ). The matched-port unit test uses
  the CODATA constants of `PhysicalConstants.h`. The GiD batch scripts that enter the Gaussian beam material by
  position ( `utilities.py`, `GiD_offscreen.bch` ) now also fill its new `GB_port_match` field ( see section 6 ).
- Checked on 20.0.6: every regression case ( 40 full-wave cases, 10 cold-plasma cases, the 3 reproduction cases )
  gives results identical to 20.0.6 without the pull requests; periodic pairing ( Front-Back, Right-Left, cyclic )
  identical on faces of up to 22 801 nodes ( 24 s -> under 1 s ); power balance exact against an analytic absorbed
  power ( edge elements ) and P_in - P_out - P_abs below 1e-12 of P_in in every formulation; matched port: reflection of a wave returning to a port tilted 20 / 30 deg reduced from
  3.1 % / 7.0 % ( tan^2( theta / 2 ) ) to the mesh level ( 0.3 % ); exit statuses and messages as described.

### Periodic boundary conditions: node pairing (`sources/modeler.cpp`, `Modeler::Set_FrontBack_PBC`) ( pull request 1 )
- Pairing Front and Back nodes searched the whole Back list for every Front node, inside an
  `omp critical` copy of the list: O(N^2), and threads gave little. On a cold-plasma model with
  66 000 mesh nodes it took 3918 s of a 4032 s run. The Back nodes are now put in a uniform
  grid of cells and each search looks only at nearby cells: about O(N) for copied, roughly
  uniform faces (19 000 nodes, GCC build: 258 s before, under 1 s after).
- The pairs are the ones the old search gave with one thread (ties to the larger Back id);
  results are byte-for-byte identical on a test model. The pairing is serial and deterministic.
- Faces that do not match in XY, or a few Back nodes far from a dense cluster, can make the
  search slower, at worst O(N^2), still much faster than the old search.
- `Modeler::Set_RightLeft_PBC` ( added in 20.0.6 ): the same grid search for the Right-Left faces, on ( Z, Y ) for
  periodic faces and on ( Z, sqrt( X^2 + Y^2 ) ) for cyclic symmetry ( tilted Right face ). Nodes on the axis of a
  tilted face are fixed as before and not paired. Same pairs and identical results as the old search ( RME_1st,
  EDG_1st, periodic and cyclic test models ); 22 801 nodes per face: 24 s -> under 1 s.

### New: power balance per frequency (`sources/kernel.cpp`, `sources/modeler.cpp`, GiD `Power_balance` option) ( pull request 2 )
- `ProblemType = Calculate_Power_Balance;` after the solve computes, from the element matrices and the
  solution, the net power in through the source boundaries, J sources and prescribed voltages ( P_in ), the power out through
  the other absorbing boundaries ( P_out ) and the power absorbed in each volume ( P_abs ). It prints the three
  totals and P_in - P_out - P_abs in the `.info` file, and writes one line per frequency ( frequency, P_in, P_out,
  P_abs ) to `Integrals/Power_Balance.dat` ( final form, see section 6 ). The difference closes to round-off for the
  solved system, so it checks the solve, not the discretization.
- AV potentials ( added in 20.0.6 ): the element dofs are A and phi' ( E = jw ( A + grad phi' ) ), so x^H ( A x - b ) is
  multiplied by w^2. Prescribed voltages are Dirichlet sources of phi': the power they deliver, - Im[ x_D^H ( A x - b )_D ] / ( 2 w )
  over their rows ( the other rows of A x - b are zero ), is added to P_in and printed. Checked: edge elements give the same
  powers with and without potentials ( J source in a lossy slab, Gaussian beam in a lossy box ); nodal elements agree with
  edge elements and the exact 1D value where the E formulation cannot ( charged current ), and within the discretization
  elsewhere ( Gaussian beam: 6.8700e-4 / 6.8703e-4 W RME_2nd, 5.8675e-4 / 5.8864e-4 W RME_1st ); with a voltage-only drive
  P_in ( voltages ) equals P_abs to 7 digits.
- Skipped in electrostatic mode and complex frequency mode; warns for imported elements, phase-shifted periodic boundaries
  and stabilized formulations.
- GiD: new `Power_balance` option in the frequency-domain results ( `ERMES.prb`, after `Lorentz_force` ), which adds the call
  after the solve in `18-Solve_and_Print.bas`, also in sweep mode. Off by default.
- Manual: chapter 3 ( frequency-domain results ) and chapter 4 ( section "Power balance file" ).
- Not checked in GiD: the generated `.dat` with the option on and off, and a model saved with the previous
  problemtype.

### Error messages, exit status and memory checks (`sources/main.cpp`, `sources/kernel.cpp`, `linear_solvers/complex_solver.*`, `linear_solvers/direct_complex_solver.cpp`, `ERMES/ColdPlasma.cpp`) ( pull request 3 )
- Exit status 2 for a run whose linear solve did not reach the tolerance was already in 20.0.6 ( section 3,
  "Iterative solvers" ); the 20.0.6 implementation is kept ( `ComplexSolver::NotConvergedCount`, a warning per
  solve ), with the end-of-run message of this pull request and its constant `ERMES_EXIT_NOT_CONVERGED` ( = 2 ).
- Direct solver: when the factorization does not fit in memory, or every
  factorization breaks down, ERMES stopped with the misleading message "iterative solver breakdown
  ( NaN / Inf )". It now stops with the real reason ( "not enough memory: predicted peak X GB, job
  memory limit Y GB" ), and does not retry as LU after an out-of-memory LDL^T. If LDL^T gave a
  solution that missed the tolerance and the LU retry does not fit in memory, that solution is
  kept and written ( status 2 ).
- Memory check of the direct solver: the limit is now the smallest of the
  physical memory, a Windows job object limit, the cgroup v2 limit in `/sys/fs/cgroup/memory.max`
  ( a container's own limit ) and `ulimit -v` ( `ComplexSolver::MemoryLimitBytes`; nested cgroups,
  e.g. a SLURM job step, and cgroup v1 are not read ). The predicted peak adds the memory already
  in use and the GMRES basis to the factors and work, and the measured peak is printed after the
  solve. The solver refuses to factorize when the predicted peak exceeds the smaller of the limit
  and 80 % of the physical memory ( previously: factors + work above 80 % of the physical memory
  ). The prediction is an estimate for one thread's work space: on a test waveguide ( EDG_2nd,
  0.1-5.4 GB ) it was 3-15 % above the measured peak with 1 thread, and up to 12 % below with 2
  threads and 18 % below with 4, the shortfall growing with the problem size; ERMES says so when
  it runs with several threads. A run that passes the check and then runs out of memory while
  factorizing stops with the out-of-memory message ( exit 1 ) when a hard limit is set; without
  one, the system may swap or kill the process, as before. The new rule is stricter: on the test
  waveguide, factors + work was 70 % of the measured peak and the new prediction 103 %, so a run
  whose true peak lies between about 0.8 and 1.15 times the physical memory was attempted before
  and is now refused, and in that band a symmetric problem whose LDL^T misses the tolerance now
  keeps the LDL^T solution instead of running the LU retry.
- `Kernel::Execute` caught every exception of the analysis as "External Error
  ... check memory quotas or input files". Out of memory ( `std::bad_alloc` ) is now reported as
  such, with the peak memory used and the limit, and other exceptions print their message ( e.g.
  the line of a parse error, or the data file that could not be opened ).
- Error exits print "ERMES analysis stopped with an error." instead of "ERMES
  analysis finished.".
- `ColdPlasma::Send_Error_Msg` still returned 0 and printed "ERMES analysis
  finished." ( about 25 cold-plasma input errors: a missing or empty plasma, density or field
  file, a bad profile line, an exact cyclotron resonance ). It now prints to stderr and returns
  `EXIT_FAILURE`, as `Modeler::Send_Error_Msg` does. The unused copy in `Legacy_Elements` is
  unchanged.

### New: Gaussian beam with a matched port (`ERMES/GenericRobin_{1eg,2eg,1st,2nd,3sb}_FullWave.cpp`, `ERMES/Utils/MatchedPort.h`, GiD `GB_port_match` field) ( pull request 4 )
- New value `COMPLEX_NEUMANN_FLOW[ 5 ] = 4`: a Gaussian beam with every input as for value 3, but the
  port's Robin term is matched to the beam direction on each face. The bare term ( I - n n ) is replaced
  by T = |k.n| ( I - n n ) + k_t k_t / |k.n| ( k the beam direction, k_t its tangential part ), and the
  source's ( n n - I ) part by -T, the curl term being kept: it injects a plane wave along k exactly, and
  the beam to the same accuracy as value 3.
- Why: the first-order absorbing condition of value 3 is exact only at normal incidence. A beam that
  meets its port at angle theta reflects back into the domain, ( 1 - cos theta ) / ( 1 + cos theta ) = tan( theta / 2 )^2 in
  amplitude for both polarisations ( 0.8 % at 10 deg, 3.1 % at 20 deg, 7 % at 30 deg in a vacuum-box test ). With value 4
  the reflection of a wave leaving along the mirror direction, or back along the beam, is zero for both
  TE and TM. In a vacuum-box test, on the beam axis at 10-30 deg, |r| <= 3.3e-4 with second-order edge
  elements at h = lambda/10 ( mesh limited ); with first-order edge elements it is 0.6 % ( TM, 20 deg ) at lambda/10 and
  falls as about h^2; TE is 1.4 % there and levels off near 0.6 % unless the mesh is refined across the box.
- Values 0 to 3 run exactly the code they ran before ( identical results files on test cases ).
- Nodal formulations ( added in 20.0.6, `ERMES/GenericRobin_{1st,2nd,3sb}_FullWave.cpp`, `ERMES/Utils/MatchedPort.h` ):
  the bare nodal term acts on the three Cartesian components ( identity ); with value 4 the identity becomes the
  same tensor T, which has no normal part, and the source ( exact - I ) E_inc becomes ( exact - T ) E_inc. For a
  plane wave the divergence term is zero, so the zero normal row is exact; keeping the bare normal part ( or
  |k.n| times it ) made the TM reflection larger than with value 3. PEC wall returning the beam to a port tilted
  by 30 deg: 7.0 % ( TE ) and 11.3 % ( TM ) with value 3, 0.2 % with value 4 ( RME_2nd, h = lambda/12; edge
  EDG_2nd at lambda/10: 0.35 % TE, 0.6 % TM ); RME_1st falls as about h^2 ( 5.5, 2.7, 1.5 % at lambda/16, /24,
  /32 ) while value 3 stays at 7 % and 11 %; LL2P behaves as RME_1st. The incident beam stays exact ( tilted
  ports at both ends: |r| <= 2e-4 ). A Python imported Robin condition built independently ( plane wave, RME_1st )
  gives the same reflections to 3 digits.
- AV potentials ( added in 20.0.6, all formulations ): E = j w ( A + grad phi' ), and the matched term now acts on
  the tangential field A_t + grad_s( phi' ) ( T has no normal part ). With phi' linear on the face vertices
  ( grad_s lambda_m from `MatchedPort::SurfaceGradients` ) this adds the A-phi' and phi'-phi' blocks
  c_R int N_j ( T g_m ) and c_R Area g_m.T g_l, and the phi' rows of the source jK/mu int g_m.( C E_inc ), C being
  the tangential part of the source tensor ( the n n part acts on A only ). Edge elements use the same blocks in
  the face's coplanar axes. Without the phi' part, value 4 removed only the TE reflection ( EDG_2nd 30 deg TM
  4.4 % with both values ). Same PEC-wall test, 30 deg, potentials On: RME_2nd ( lambda/12 ) 0.19 % TE, 0.20 % TM;
  EDG_2nd ( lambda/10 ) 0.35 % TE, 0.62 % TM; EDG_1st identical to potentials Off; RME_1st TM 7.9, 5.1, 3.8 % at
  lambda/16, /24, /32 ( grad phi' is constant per element, so it falls as h; potentials Off 5.7, 2.7, 1.6 %;
  value 3 with potentials 20 % and 14 % ); LL2P ( lambda/8 ) TE 7.6 -> 5.8 %, TM 17.2 -> 5.9 %.
- Faces more than 60 deg from the beam direction ( |k.n| < 0.5 ) keep the
  bare port ( one warning ); faces the beam leaves through inject nothing ( tested ) and, by the algebra, absorb the
  beam's plane wave exactly.
- Unit test `tests/test_matched_port.cpp` ( `make test` ): for both elements, on random triangles,
  checks the stiffness and source of matched faces, that fallback faces are exactly value 3, and that
  exit faces inject nothing.
- GiD: the Gaussian beam material has a new field `GB_port_match` ( Matched, the default, or Standard; see
  section 6 ), which writes value 4 or 3 ( `ERMES.mat`, `11-Materials_Properties.bas` ).
  `GB_port_match` is the first field of the material ( as `Multiple_waves` in the plane-wave material ). The manual
  describes it in the Gaussian beam section of chapter 3 ( eq. GBRCMatched ). The batch scripts
  `Documents/Batch_Scripts/GiD_offscreen.bch` and `Documents/Plasma_Scripts/utilities.py`, which enter the
  material's fields by position, write `Matched` first. Not checked in GiD: the
  generated `.dat` for both values, a model saved with the previous problemtype, and these batch scripts.
- Examples: the 7 projects of `Examples` updated to the 20.0.6 problemtype ( Read_X solving mode, Power_balance =
  0, GB_port = Standard, help texts, problemtype name ); no value changed. The field was renamed `GB_port_match`
  afterwards ( section 6 ): the Examples must be opened and saved again with the final problemtype.

## 5. Version 20.0.6
- Version number 20.0.6 in `main.cpp` ( `ERMES --version` ), folder, executable, manual and problemtype names,
  README files, batch and Python scripts, `RELEASE_NOTES_20.0.6.txt` ( replaces `RELEASE_NOTES_20.0.5.txt`;
  the 20.0.5 notes are kept at its end ).


## 6. Final changes of the 20.0.6 package ( December 2026 )

### GiD problemtype
- `ERMES.mat`, `11-Materials_Properties.bas`: the Gaussian beam field is named `GB_port_match`, options
  `Matched` ( default ) and `Standard`. `Standard` reproduces the port of ERMES 20.0.5.
- `ERMES.prb`: the default value of `Symmetry` was `E3D`, which is not one of its options ( 3D, XY, ZZ, AY ):
  with it no symmetry line was written to the `.dat` file. Now `3D`. ( Without that line ERMES still solved the
  general 3D problem, because `Full_Wave` already clears the symmetry flags, so results were not affected. ) Help of `Solver_parameters` ( default
  `../PETSc/ERMES2PETSc.sh` ): relative paths start in the problem folder.

### Imp_J_charge option ( charge of the impressed currents )
GiD: `ERMES.prb` ( Problem data -> General -> `Imp_J_charge`, after the element type, Off by default ), `ERMES.bas`
( `ProblemType = Imp_J_charge_On;` / `Imp_J_charge_Off;` ). A `.dat` file without the line is read as Off.

- Weak forms (`ERMES/JSource_*_FullWave.h/.cpp`, `includes/element.h`, `sources/modeler.cpp`): new
  `Element::SetImpJCharge()`, called with `mImp_J_charge` wherever a J source element is built ( J sources, imported
  nodal and element J, J on nodes ). The 4 phi' entries of the element ( `GetEquationIdVector`, `GetResidualVector` )
  exist only with AV potentials On **and** `Imp_J_charge` On ( `ScalarSourceOn()` ); otherwise the element has the
  3*N DOFs of ERMES 20.0.5. Off: the charge term is in no weak form, including the edge AV formulations. The edge E
  formulations keep their source term int J . N, which contains the charge ( as in 20.0.5 ); the nodal E formulations
  cannot represent it. Checked: Off is bitwise identical to the solve without the term ( Eddy_Currents test, direct
  and QMR with 1 thread, and a cube with J entering a conductor ); On is bitwise identical to the previous 20.0.6 code
  in E and B for RME1, RME2, LL2P, EDG1, EDG2 with potentials On and Off.
- Diagnostic (`Report_Impressed_Charge()`, `JSource_Charge_Before/After_BCs()`): only with On. The `.info` file says
  whether the charge enters the weak form ( AV ), has no effect ( edge E: already in int J . N; nodal E: warning ),
  and when to use Off. `Print_Set_Up_Info()` shows `Imp J charge : On/Off`.
- Why Off by default: for a current that should be divergence-free ( a coil interpolated at the nodes of a faceted
  mesh ) the charge is a discretization error whose field, in a non-conducting region, grows as 1/w ( 1/w^2 relative to
  the inductive field ). Eddy_Currents test ( RME1 AV, 50 Hz, coil in air, 0.39 % spurious charge ): with the charge,
  |E| = 4.7e11 V/m instead of 0.12 V/m in the air ( B, J and Joule heating change by 1e-4 - 1e-3 ), and QMR does not
  converge ( see next item ). Refining the mesh cannot remove this at low frequency.
- Solver with On: in the Eddy_Currents test the residual of the diagonally scaled system reaches 7e-11 while the true
  residual ||b-Ax||/||b|| stalls at about 6e-4, all of it in the phi' equations ( max |phi'| / max |A| = 2.5e11: in the
  conductors, where the phi' equations have the large coefficients jw sigma, the rounding of phi' sets the limit ). The
  solvers are the same as with Off ( see "Iterative solvers" in section 3 ): the true residual printed every
  `Iteration_step` iterations shows the stagnation, and the solve runs up to `Max_iterations` and ends with exit status 2.
- Nodal J at the impressed J / conductor interface (`Modeler::Calculate_J_Imposed_OnNodes()`,
  `Calculate_Imported_Currents()`, `Calculate_J_Induced_OnNodes()`, `End_J_Calculation()`, `Ini_J_Calculation()`): with
  On, a node of a J source region ( J source elements, imported element J, or tetrahedra with imported nodal J on their
  4 corners ) that also belongs to a conducting tetrahedron outside that region takes the impressed J as nodal J, as
  the nodes with a prescribed current do. Before, the impressed J of one side and sigma E of the other were added
  ( closed loop: a frame whose left side is an impressed Jy = 1e6 A/m2 in air and the other three sides a conductor,
  RME1 AV, 50 Hz: about 1e7 A/m2 at the interface nodes, now 1e6; the other nodes are unchanged ). Results on Gauss
  points are not affected. With Off the nodal J is computed as before.
- Scripts: `Documents/Batch_Scripts/GiD_offscreen.bch` and the batch file written by
  `Documents/Plasma_Scripts/utilities.py` set the problem data by position: `Off` added for `Imp_J_charge` after the
  element type ( checked field by field against `ERMES.prb`: 90 fields ). Same in the GitHub `Utilities` copies.

### Periodic boundary conditions with a phase difference (`sources/modeler.cpp`, `includes/modeler.h`, `ERMES/ColdPlasma.h`) **[results change]**
- The eliminated nodes ( Front, Right ) are u_e = T u_k, T = exp(j*phase) ( times the rotation in cyclic symmetry ).
  Their rows were added to the kept nodes with Trans(T) = exp(j*phase). The face integrals of the weak form only cancel
  if the test functions carry the conjugate phase, so the rows need Inv(T) = exp(-j*phase); both coincide only for a
  phase difference of 0 or pi. Now `PBC_FrontBack_TKT/TR` and `PBC_RightLeft_TKT/TR` use `PBC_RowFactor()` =
  conj( exp(j*phase) ) when the phase factor is complex ( `Is_PBC_NonSymmetric()`, set in `Generate_PBC_Element()` when
  |sin(phase)| > 1e-12 ).
- The system is then non-symmetric: `Assemble_ElementMatrix_to_Global_Symmetric()` assembles the full matrix,
  `Generate_LinearSolver_FullWave()` uses the solvers of the full storage ( `QMR_CP`, `BiCG_CP`, direct LU ) and writes
  "Periodic boundary conditions with a complex phase factor: non-symmetric system ( full matrix storage )". The external
  solvers detect the full format ( both triangles ). In cold plasma mode the Herm-Symm / Herm-Full storages are
  switched to Full_matrix with a warning ( `ColdPlasma::Use_Full_Matrix_Storage()`, from `Set_PBC()` ).
- Right-hand side of the eliminated nodes: the phi' row ( AV potentials ) was not multiplied by the phase factor, and in
  `PBC_RightLeft_TR` / `PBC_FrontBack_TR` its equation number was not moved to the kept node, so that source was lost.
  Now it is transformed like the vector rows. It matters for prescribed voltages and for the charge of the impressed
  currents ( Imp_J_charge On ) at a periodic face.
- Checks: a 1D model ( exact solution ) and 3D ERMES tests comparing one periodic cell ( phase difference phi ) with a
  domain of 5 identical cells whose total phase is a multiple of 2 pi ( phase factor 1, where both forms coincide ), all
  with the direct solver. Old: phi = 4 pi / 5 and 2 pi / 5 gave 88 % and 81 % errors ( Front-Back ), cyclic symmetry
  ( one 72 degree sector against the full ring without PBC ) 90 %. New: bitwise equal to the reference for Front-Back,
  Right-Left and cyclic, RME1, RME2, LL2P, EDG1, EDG2, with and without AV potentials ( for AV and edge elements at the
  nodes inside the cell: the nodal E on the periodic faces is averaged from one side of the face only, in the old and
  new code ), and with QMR / BiCG ( full storage ) against the direct solver. phi' source at a periodic face ( Imp_J_charge
  On, current crossing the face ): exact, 55 % error without the right-hand side fix. phi = 0 and pi: bitwise
  unchanged; Eddy_Currents unchanged.

### Periodic boundary conditions: faces with a different material on each side (`sources/modeler.cpp`) **[results change]**
- `Set_FrontBack_PBC` / `Set_RightLeft_PBC` pair the nodes material by material ( the material of the volume next to
  each PBC element; this keeps duplicated contact nodes in their own material ). A Front / Right node whose material
  has no Back / Left element was never paired: that part of the face had no periodic condition ( natural boundary ) and
  no message was given. Example: a conductor that ends on the Right face, with air on the Left face; a current loop
  closed through the periodic faces was then open, with no current in the conductor and about 1e14 V/m in the air.
- Now a last pass pairs the Front / Right nodes still unpaired with the closest Back / Left nodes still unused, whatever
  their material, with the same search, and writes "WARNING: N nodes of the Right PBC face are paired with nodes of the
  Left PBC face that are in a different material ...": the periodic condition is applied, but no contact
  ( discontinuity ) condition across the periodic faces.
- Checks ( cyclic sector against the full ring without PBC, direct solver, interior nodes ): conductor on the Right face
  and air with impressed current on the Left face, RME1 with AV potentials ( Imp_J_charge On and Off ) and nodal E: old
  1e12, 1.5 and 5.6 relative error; new exact. Faces relabelled with a different material ( Front-Back and Right-Left ):
  warning, results bitwise equal to the unlabelled faces. Faces with the same material on both sides: unchanged ( no
  last pass ).

### Folders of the problemtype
- The former `Utilities` scripts are now in the problemtype: `Documents/Plasma_Scripts` ( replaces
  `Documents/Plasma_Files`; scripts, `EQDSK_Samples`, `Plasma_Samples` ), `Documents/Import_Scripts`
  ( `IRBC_Plane_Wave_v2.py` renamed `IRBC_Plane_Wave.py` ), `Documents/Batch_Scripts` and `External_Solvers`
  ( `PETSc_Solvers`, `NumPy_Solvers` ). The mesh refiner, the results filter, `Scotty_GiD` and `PETSc_Python` are not
  part of the problemtype; they are distributed in the `Utilities` folder of the package, which also keeps copies of
  the scripts above. README files and manual updated to these paths.

### Package files ( release check, 10 December 2026 )
- `Examples`: three projects ( `Eddy_Currents`, `Inductive_Filter`, `Scattering` ), opened and saved with the final
  problemtype ( fields `Imp_J_charge`, `Power_balance`, `GB_port_match` present; checked against `ERMES.prb`,
  `ERMES.mat` and `ERMES.cnd` ). `Examples/README.txt` rewritten for these three projects ( it described seven ).
- `Plasma_Scripts/Plasma_Samples` ( 1D and 3D ne / B sample files described in `Plasma_Scripts/README.md` ) was
  missing from both copies ( `Utilities` and the problemtype `Documents` ); restored from 20.0.5 ( unchanged format ).
- README files and release notes: dates set to December 2026, version 20.0.6 in the headers, `GB_port_match`
  ( Matched by default ) instead of `GB_port` / Standard in `Utilities/README.txt` and `README.md`, script name
  `IRBC_Plane_Wave.py`, exit status 2 in `README.txt` and `unix/README.txt`, and the External_solver workflow
  in `README.txt` ( ERMES calls the solver and reads `Vector_Xo.bin`; it does not just write the matrix ).

### Power balance output (`sources/modeler.cpp`, `Modeler::End_Power_Balance()`)
- The `.info` file shows the totals P_in, P_out, P_abs and P_in - P_out - P_abs ( the per-boundary and
  per-volume lines were removed ); `Power_Balance.dat` has a shorter header and aligned columns, same values.
- Elements skipped by `Add_Element_Power()` ( matrix of unexpected size ) are reported with a warning again
  ( the count was kept but no longer printed ).

### Scripts
- `Documents/Batch_Scripts/GiD_offscreen.bch`: the value of `Power_balance` was missing in the problem data, so
  every later field was shifted by one ( `Initial_time` read into `Power_balance`, ... ). Added. The external
  solver call now uses `ERMES2PETSc.sh` ( `win2wsl.sh` does not exist ); the Gaussian beam writes `Matched`.
- `Documents/Plasma_Scripts`: `problem_generator.py` takes the case on the command line ( FREQ TOR POL EPOL MESH
  ETYP [SOLV] ), with O- or X-mode ( `utilities.Calculate_X_Mode` ) and names `MASTU-2D-t<tor>_p<pol>_e<O|X>`;
  usage message corrected. `batch_script.sh` passes the case to `problem_generator.py` and builds the problem
  name from it ( it still used `MASTU-2D-t20_p20` ). `README.md` updated.
- `Documents/Plasma_Scripts/utilities.py`: default external solver `bash ../PETSc/ERMES2PETSc.sh` ( it was
  `python3 ../PETSc/ERMES2PETSc.py`, a script that does not exist ), as in `problem_generator.py`; header comment
  corrected. `Documents/Import_Scripts/Current_J_Scripts`: the sample EQDSK file is read from
  `../../Plasma_Scripts/EQDSK_Samples` ( there is no `EQDSK_Samples` folder next to these scripts ).
- All Python scripts: compile and pass `pyflakes` ( no undefined names ); `problem_generator.py` checked up to
  the GiD step ( O and X modes; the generated GiD batch file matches the 20.0.6 problem data field by field ).

### Compiler warnings
- Unused local variables removed ( 74 lines: `pi`, `eo`, `Bx/By/Bz`, `D`, `invMu`, `cUnit`, `mod_epc_R` in the
  element files and `modeler.cpp` ); string literals passed to gidpost as `char*` in `gid_output.cpp` cast
  explicitly. Generated code unchanged ( object code compared: identical instructions, except register and
  stack-slot allocation in 5 files ). The remaining GCC `-Wall -Wextra` warnings are signed/unsigned comparisons,
  member initialization order and implicit copy constructors of the legacy Kratos containers, and two string
  literals in the bison++ parser ( left as generated ).

### Visual Studio code analysis warnings ( second pass )
The warnings of the editor's code analysis ( C26495, C6031, C6262, C6255, C6001 and IntelliSense ) were reviewed:
- C26495 "variable is uninitialized": the 108 members listed ( `ColdPlasma`, `Dof`, `Kernel`, `Model`, `Modeler`,
  `ProcessInfo`, `ComplexSparseLU` ) get a default value in their declaration ( `= false`, `= 0`, `= 0.0`, `= {}` ).
  All of them were already set before use, so results do not change. `InputCParser::yychar`, `yylval` and
  `yynerrs` are set to zero in the parser constructor.
- `Modeler::mProblemType` and its one-value enum `ProblemTypeType { E3D }` removed: the member was written in
  `Set_Problem_Type()` but never read. ( `E3D` here has nothing to do with the old `Symmetry` default in
  `ERMES.prb`. )
- C6031 "return value ignored":
  - `Modeler::Create_Directory()`: the result of `mkdir` is checked, and a warning is printed if the directory
    cannot be created ( an existing directory is not an error ).
  - `sscanf` in the readers of imported element matrices and imported currents ( `-4.dat`, `-1.dat` ): a line that
    does not match ( e.g. a blank line ) is skipped. Before, it kept the values of the previous line, so that
    element was assembled twice.
  - `matrix.h`: `OStream.width();` ( a getter with no effect ) removed.
- Unused variables: 8 more `cUnit` declarations removed from the cold plasma elements.
- Not changed, and harmless:
  - IntelliSense "function definition not found" for `alloca`, `yyoverflow`, `__yy_bcopy`, ...: macros of the
    bison++ skeleton of `input_c_parser.cpp`.
  - C6262 ( 51,940 bytes of stack ) and C6255 ( `_alloca` ): the parser stacks of `yyparse`, 200 entries of a
    255-byte union. Far below the 1 MB default stack.
  - C6001 "uninitialized memory `yyval`": the standard bison code copies `yyvsp[1-yylen]` into `yyval` before use.
- Checked: a synthetic plane-wave case ( 10 GHz, vacuum box with PEC, PMC, plane-wave port and far field ) with
  RME_1st, RME_2nd, EDG_1st, EDG_2nd and LL2P_3sb, direct and QMR solvers, potentials On and Off, gives
  byte-identical results and power balance files before and after these changes. P_in agrees with the analytic
  value within 0.5 % ( first order ) and 0.02 % ( second order and LL2P ).
- `windows/ERMES.vcxproj(.filters)`: `ERMES/Utils/MatchedPort.h` added ( header only, used by the Gaussian beam
  elements; it was missing from the project tree ).

## 7. Absorbing layers for the edge elements in full-wave and cold plasma modes
- New optional file `<problem_name>-20.dat`: one absorbing layer ( perfectly matched layer, PML ) per line,
  `x y z  nx ny nz  L  [ a b p ]`: a point of the layer's inner face, the normal pointing into it ( any direction ), the
  thickness in metres and the stretch s = 1 + ( a + j b ) u^p at the fraction u of the thickness ( default 4, 8, 2 ).
  Lines starting with `//` are comments. Every volume element beyond the inner face is in the layer and keeps its own
  material, which must not change along the normal inside the layer ( not checked ); the outer face is normally a PEC ( perfect electric conductor ).
  Layers on perpendicular faces may overlap ( edges and corners of a box ).
- New `ERMES/Utils/AbsorbingLayer.h` ( reading, checks, tensors ). `VolumeElement_1eg_FullWave` and
  `VolumeElement_2eg_FullWave`: new `Add_Absorbing_Layer()`, which adds the layer's terms to the element matrix with the
  216-point rule. The matrix stays symmetric. `sources/modeler.cpp`, `sources/kernel.cpp`: reading after
  `Check_Consistency()`, check of every volume element while the edge DOFs are set, and a summary on screen with the
  layer's own reflection in vacuum ( at the first frequency of a sweep, where it is largest ). That number leaves out the
  mesh's error, which is the larger part for a strong, thin layer ( b = 32, a quarter of a wavelength thick, 45 degrees: 5e-11 printed, 3.5e-3 in the solution ). It is the larger part for the
  default layer too ( 45 degrees, 12 elements per wavelength: 5e-11 printed, about 1e-5 in the solution ).
- Default layer, one wavelength thick, in vacuum, 12 and 16 elements per wavelength, 0 to 60 degrees: a plane wave's
  reflection read from the solution is below 1e-3 with second-order elements ( `EDG_2nd` ). First-order elements
  ( `EDG_1st` ) reflect more: up to about 2e-3 ( E along the layer's face ) at 45 degrees and 12 elements per wavelength.
- ERMES stops if the file is malformed or a layer cannot absorb ( b <= 0 ), if the mesh goes beyond a layer's end, a layer
  has no element or a material in it has Re( mu ) <= 0 or Re( eps ) < 0 ( at either end of a frequency sweep ),
  and for nodal elements, the electrostatic and complex frequency modes, AV potentials, edge stabilization and imported volume element matrices. It warns
  if the mesh ends before a layer does, if elements are longer than 1/12 of a wavelength across it, and if a port,
  far-field or other Robin face, or a J source element, lies wholly or partly inside a layer. Imported nodal currents
  inside a layer give no warning; no current is stretched.
- E inside a layer is the field of the stretched problem, not the physical one, and H there is the curl of that E with the
  unstretched mu. The Joule heating knows only the conductivity, so it does not include what the layer absorbs. The power
  balance does include it, in the power absorbed by the materials: a vacuum box ending in a layer shows all its input
  power there, and none going out.
- Cold plasma mode ( `VolumeElement_1eg_ColdPlasma`, `VolumeElement_2eg_ColdPlasma`: new `Add_Absorbing_Layer()` ): the
  permittivity tensor K becomes det( S ) S^-1 K S^-1 ( interpolated from the vertices as without the layer ) and 1 / mu
  becomes S S / ( mu det( S ) ). K has an antisymmetric part and the stretch is complex, so the matrix is neither
  symmetric nor Hermitian: a Hermitian storage ( 1 or 2 ) is switched to full storage, with a warning.
- In a magnetised plasma a stretch can amplify instead of absorb ( a backward wave ). Before assembly ERMES runs a guard
  for each layer and each distinct permittivity tensor in it: over the tangential indices |N_t| <= 1 of the layer's face it
  finds the four normal indices, tells outgoing from incoming by limiting absorption, and prints E_min, the smallest
  round-trip exponent over its samples ( a round trip multiplies a pair of modes by exp( -K0 L E ); a sampled minimum,
  not a bound ). It stops if E_min < -1e-3, printing where and
  for which pair. It also prints N_mesh, the largest index there, and warns where elements are longer across the layer
  than 1 / ( 12 N_mesh ) vacuum wavelengths. Two optional keyword lines: `band <N>` sets the tested band for the
  layers after it, `guard warn` turns the stop into a warning ( for tests ). Checked: the printed E_min and N_mesh equal a
  Python transcription of the same test within 5e-6 for four plasmas; a backward-wave plasma ( Omega_pe^2 / Omega^2 = 1.05, Omega_ce / Omega = 0.3, B along the
  face ) is refused before assembly ( E_min = -1.633 ). Told to go on ( `guard warn` ), the field in front of the layer is
  about 50 times that of a plasma the guard accepts; the field does not grow into the layer, and no run without the layer
  was made in that plasma, so this does not show that the layer is the cause.
- Default layer, one longest normal wavelength thick, in a uniform plasma ( Omega_pe^2 / Omega^2 = 0.51, Omega_ce / Omega = 0.3 at 30 GHz, three directions
  of B ), both outgoing modes launched, 12 and 16 elements per vacuum wavelength, second-order elements, angle theta
  defined by the beam's central tangential index N_t = sin( theta ): the wave read back in front of the layer is at most
  1.6e-4 of the incoming one at 0 and 15 degrees. At 30 degrees ( a beam 5 vacuum wavelengths wide ) the readings are 3e-4
  to 1.7e-3, each with the difference between fits on two halves of the reading region below 1.5e-3; reading plus that
  difference is below 2.8e-3. At 40-45 degrees, where the X mode is evanescent at the central N_t and the O mode near its
  turning point, the beam test could not read the reflection; why is not established.
  One collision frequency for the whole plasma means a graded collisional layer cannot be built.
- Without the file nothing changes.

---

# ERMES 20.0.5 — corrections and improvements with respect to ERMES 20.0.4

All changes keep the input format, the GiD interface and the results of correct
models unchanged, except where a result was wrong (marked **[results change]**).
Every modified spot carries a comment in the code explaining what changed and why.

## 1. Bug fixes

### External solver command (`ERMES/Utils/MatrixFileWritting.cpp`, `ERMES.gid/14-External_Solver.bas`)
- The `-14.dat` reader looped with `for( f >> s; !f.eof(); f >> s )`, which drops the last
  token when the file does not end with a newline. GiD writes `-14.dat` without one, so
  `bash ./Scripts/PETSc/ERMES2PETSc.sh` was executed as `bash` alone: bash exited at once
  with status 0 and no `Vector_Xo.bin` was written. Now `while( f >> s )`. Same fix in
  `ReadInfoSolverFromFile`. The `.bas` template also ends with a newline now.

### Gaussian beam source (`ERMES/GenericRobin_{1st,2nd,3sb,1eg,2eg}_FullWave.cpp`)
- **[results change]** Amplitude normalization was a fourth root; correct is
  `sqrt( zR_pol zR_per / (|q_pol||q_per|) )`. The old code overdrove ports placed away
  from the waist by `sqrt(w/w0)`. No effect when the port is at the waist plane.
  Manual equation (3.11) corrected in the same way. Note: the old fourth root coincides with a
  2D beam ( slab models ) when both radii are equal; for 2D models set the radius of the invariant
  direction very large ( e.g. 1e3 ), which gives the exact 2D beam with 20.0.5 ( verified: |E| = 0.99
  and Poynting 1.33e-3 W/m^2 = 1/(2 eta0) at the waist, against 1.15 / 1.79e-3 with 20.0.4 ).
- Polarization vector is made orthogonal to the propagation vector (Gram–Schmidt)
  instead of silently producing a distorted beam when they are not perpendicular.
- Zero-length vectors and non-positive waist radii no longer produce NaN.
- **[results change, accuracy]** Nodal elements (1st, 2nd, 3sb) now evaluate the beam at
  the 12th-order Gauss points of each face, like the edge elements already did, instead
  of interpolating nodal values. Resolves the beam phase better on coarse port meshes.
  Curl and divergence terms are applied in one pass.
- **[results change, accuracy]** The same applies to the plane wave sources of the nodal Robin
  elements ( single plane wave and multiple plane waves, 1st, 2nd and 3sb ): the field
  E0 exp( jk k.r ) is now evaluated at the Gauss points instead of interpolating nodal values.
  Checked and unchanged: rectangular waveguide TE10 and coaxial TEM ports ( nodal elements
  already used Gauss points ), far field ( no source ), J sources and imported fluxes ( data
  given at the nodes, interpolated identically in nodal and edge elements ).

### Cold plasma (`ERMES/ColdPlasma.cpp/.h`)
- **[results change]** Hermitian storage (`Herm-Full`, `Herm-Symm`) with active damping
  produced a wrong matrix (the lower triangle is rebuilt as the conjugate, which is only
  valid for a lossless tensor). ERMES now switches to `Full_matrix` with a warning.
- B = 0 at a node gave a NaN tensor (division by |B| in the rotation). Now identity
  (the tensor is isotropic there).
- **[results change when grids differ]** The 1D B-field file positions were read and
  discarded: B was interpolated on the density grid, wrong if the grids differed and an
  out-of-bounds read if the B file was shorter. B now has its own grid (`mLo_B`).
- Both 1D grids are checked to be strictly ascending (required by the interpolation).
- Profile readers no longer drop lines that start with blanks, a sign or a decimal point;
  malformed data lines and out-of-range node ids stop with a clear error.
- Imported K-tensor file: header lines no longer consume a tensor nor write to index -1;
  a short binary file is an error (previously a silent zero tensor); bounds-checked lookup.
- All input files are checked for successful opening.
- **[results change, ~1e-4 relative]** CODATA 2018 constants from the new
  `ERMES/Utils/PhysicalConstants.h` (previously mixed values, e.g. me = 9.1095e-31).
  Ion masses subtract the removed electrons (neutral masses were ~0.05 % heavy for H+,
  shifting ion-cyclotron resonances by ~1 mm at R ~ 2 m).
- Species table built once in `Load_Data` instead of 15 heap-allocated species per node
  evaluation; absent species are skipped. Quasi-neutrality warning if sum(Z n_i)/n_e != 1.
- Exact resonance check fixed (it tested `w ± Wc` without the collision term).

### Iterative solvers (`linear_solvers/`)
- A NaN/Inf residual (solver breakdown) was reported as **"CONVERGENCE ACHIEVED"**
  (`NaN > tol` is false). Now reported as breakdown and ERMES stops with a failure status.
- The `_cp_` solvers ran to the iteration limit on NaN; they now stop.
- Warning when the true residual exceeds 10x the tolerance while the recursive estimate
  says converged (residual gap).
- `IniSolver(const char*)`, virtual destructor in `ComplexSolver`.

### Error handling and exit status
- All fatal errors returned exit status 0 (`exit(EXIT_SUCCESS)`), so SLURM `afterok`
  chains and scripts treated failed runs as successful. They now return `EXIT_FAILURE`
  and also print to stderr (`Modeler`, `ColdPlasma`, `Kernel` input reading, solver
  breakdown).
- `main()`: usage message instead of an uncaught exception when no argument is given;
  any escaping exception ends with a message and a failure status (previously abort).
### Portability / undefined behaviour
- `includes/compare_pdof.h`: comparator made `const` — required since C++17; the old code
  **did not compile with GCC >= 11** in its default mode.
- `includes/vector.h`: missing `#include <ios>`.
- `ERMES/Utils/*.h`: wrong relative include paths (`../includes`) that only worked through
  the `-I../external_libraries/` search path.
- `includes/node.h`: `pDof()` could fall off the end of a non-void function.
- `includes/csr_space.h`: `GetColumn` declared non-void without return.
- `sources/input_c_parser.cpp`: virtual destructors for `Statement` and `ValueStatement`
  (objects deleted through base pointers).

## 2. Performance

### Sparse matrix-vector products (`linear_solvers/complex_matrix_operations.*`)
- Every product used to allocate a full-size vector per thread, then add them serially
  in an `omp critical` section. Now:
  - per-thread scatter buffers are allocated once and reused,
  - each thread's buffer only spans the rows it can touch (upper-triangular storage),
    ~half the memory of the old implementation,
  - the reduction is parallel,
  - full-storage products write rows directly with no buffers at all.
- Dot products, norms and vector updates (all serial before) are OpenMP-parallel above
  20 000 entries, removing the serial fraction of each solver iteration.
- One templated kernel replaces ten hand-copied variants; semantics are identical
  (verified against dense references by `tests/test_matrix_operations.cpp`).
- Note: the sandbox where this was prepared has a single core, so the parallel speed-up
  could not be measured; single-thread speed is unchanged. Please benchmark on a node.

### Build
- `-O3` instead of `-O2`; optional `NATIVE=1` (`-march=native`).

## 3. Build system (`unix/`)
- New hand-written `Makefile` (old one kept as `Makefile_codeblocks`):
  explicit `-std=c++11`, warnings enabled for ERMES code (no more `-w -fpermissive`),
  header dependency tracking, automatic source discovery, `DEBUG=1`, `SANITIZE=1`,
  `NATIVE=1`, and `make test`.
- With the new flags the whole ERMES code compiles without warnings ( -O0 and -O3 ); the
  static link only reports the usual glibc `dlopen` note.
- `unix/README.txt` rewritten.
- `windows/.vs/` (50 MB Visual Studio cache) removed from the distribution. The Visual
  Studio project needs no change (only a new header was added).

## 4. New: internal direct solver (`linear_solvers/direct_complex_solver.*`)
- Sparse LU for complex matrices in every ERMES storage (full-wave symmetric,
  plasma Full, Herm-Symm, Herm-Full): approximate minimum degree ordering
  (AMD-type degree, aggressive absorption) + left-looking LU (Gilbert–Peierls) with
  threshold partial pivoting + up to 3 steps of iterative refinement.
- Selected with `Direct_solver` in GiD (the option has to be added to the problemtype,
  which is not part of this source tree) or with the environment variable
  `ERMES_SOLVER=Direct`, which overrides the GiD choice.
- Prints n, nnz(L+U), memory, fill ratio, off-diagonal pivots and the true residual;
  singular matrices stop ERMES with a failure status.
- Serial; for small and medium problems (one core, 3D 7-point grid: n = 27 000 in 45 s,
  280 MB). Large problems: iterative solvers or PETSc/MUMPS via the external solver.
- Symbolic analysis before the factorization: predicted nnz(L+U), memory and rough time are
  printed, and ERMES stops with an error if the factors would exceed 80% of the physical memory.
  Progress ( % of predicted work, elapsed and remaining time ) is printed every 5%.
- Tested by `tests/test_direct_solver.cpp` (all storages, zero diagonals needing
  pivoting, n = 1 … 729, singular detection; relative residuals ~1e-15).
- Added to the Visual Studio project.

### Multifrontal version ( 20.0.5 )
- The direct solver now uses a supernodal multifrontal factorization
  ( `linear_solvers/multifrontal_complex_solver.*` ): LDL^T for complex symmetric matrices,
  LU otherwise, relaxed supernodes, cache-blocked dense kernels parallel with OpenMP, static
  pivoting with iterative refinement and automatic fallback to the threshold-pivoting LU.
- One core: 4-7x faster than the first version on 3D FEM-like matrices; additionally
  parallel. Verified against all storage formats by `tests/test_direct_solver.cpp` and with
  1-8 threads.

### Direct solver optimization ( 20.0.5 )
- Blocked factorization of each front ( 64-column blocks ): almost all the work now goes through
  the dense kernel, including the Schur complement.
- Dense kernel with packed real / imaginary blocks and 4-column register blocking, so the inner
  loops vectorize; runtime CPU dispatch ( GCC ): generic, AVX2/FMA and AVX-512 versions in the
  same portable executable.
- Two-level parallelism: independent subtrees of the elimination tree are factorized in parallel
  ( one thread each ), then the large fronts at the top use all threads in the dense kernels.
- One core, 3D test grids: n = 27 000 in 4.6 s ( LDL^T ) / 8.5 s ( LU ), versus 45 s with the first
  direct solver ( ~10x ). Parallel speed-up not measured ( single-core test machine ).
- `Element` base class with a virtual destructor ( all elements are deleted polymorphically ).

### Direct solver robustness ( 20.0.5 )
- Fix: an indefinite matrix ( 165 856 unknowns, 32 518 perturbed pivots ) ended in NaN. Causes: no
  scaling, too small static perturbation ( 1e-10 ) and plain iterative refinement; the fallback to
  the threshold LU was also never reached ( pivot counter cleared before the check ).
- Now: Ruiz equilibration, pivoting inside the fronts ( partial pivoting for LU, symmetric 1x1 for
  LDL^T ), perturbation 1e-8, NaN/Inf detection during the factorization, GMRES(30) preconditioned
  by the factorization instead of iterative refinement, and automatic refactorization as LU if
  LDL^T fails. Saddle-point stress tests with 11% perturbed pivots converge in 2 GMRES iterations
  to 1e-14.
- External BLAS: called only outside OpenMP parallel regions ( top fronts, using the BLAS's own
  threads ); inside parallel subtrees ERMES's kernel is used. Concurrent calls to a single-threaded
  BLAS build ( not thread-safe ) were the likely cause of the NaN seen with OpenBLAS + METIS.
  The BLAS is used for the top fronts only if it is multithreaded ( openblas_get_parallel /
  bli_info_get_enable_threading ) or ERMES runs with one thread; otherwise ERMES's parallel kernel
  is faster. ERMES_BLAS=OFF forces ERMES's kernel. The .info file shows the kernel used.

### METIS bundled ( 20.0.5 )
- METIS 5 and GKlib sources ( KarypisLab, Apache-2.0 ) bundled in `external_libraries/metis` and
  `external_libraries/GKlib`, compiled automatically by the Makefile ( default, `METIS=0` to
  disable, `METIS_DIR` for an installed METIS ) and by the Visual Studio project ( all
  configurations, separate object folders because both contain a graph.c ). The vcpkg-based
  `Release_Libs` configuration was removed: no installation is needed anywhere.

### Linux executable with METIS ( 20.0.5 )
- The distributed static Linux executable now includes METIS 5 and GKlib ( KarypisLab sources,
  built statically, 32-bit indices ). Test, n = 119 164 FEM-like matrix: METIS 2.4e11 operations
  against 1.2e12 with minimum degree ( 5x less work, 2x less memory ).
- execs/licenses/: METIS / GKlib licenses and THIRD_PARTY_NOTICES.txt for the executables.

### Ordering speed ( 20.0.5 )
- The built-in minimum degree ordering ( used without METIS, e.g. the distributed Linux executable )
  was very slow for large FEM matrices ( 161 s for n = 165 856; it seemed to hang on a cluster ).
  Now: graph compression of indistinguishable unknowns ( Ax, Ay, Az, V of the same node ), weighted
  approximate minimum degree on the compressed graph and O(1) bucket degree lists. 30-40x faster
  ( n = 119 164, 4 unknowns per node, 27-point coupling: 0.8 s ) with similar fill.

### External libraries ( 20.0.5 )
- **Boost removed**: `boost::shared_ptr` replaced by `std::shared_ptr` ( C++11 ) everywhere
  ( Legacy folders excepted ). The 364 MB `external_libraries/boost` folder is no longer needed;
  missing standard includes that came through Boost added. `std::bind2nd` ( removed in C++17,
  rejected by Visual C++ 2022 ) replaced by plain loops in `includes/vector.h`; the whole code
  compiles as C++11 and C++17.
- Visual Studio project: reference to `external_libraries/libc.lib` removed ( a 32-bit lcc-win32
  library, ignored by the x64 linker ); the file can be deleted.
- Optional, open-source libraries for the direct solver ( `make BLAS=openblas METIS=1` ):
  optimized BLAS ( `cblas_zgemm`, OpenBLAS / BLIS ) for the dense kernels and METIS nested
  dissection ordering. Without them ERMES uses its own kernel and minimum degree ordering.
  The four combinations were tested ( BLAS with the reference BLAS, METIS with a stand-in
  library ); the real OpenBLAS / METIS were not available on the test machine.
- ERMES sets OpenBLAS / BLIS to one thread itself ( no environment variable needed ).
- Visual Studio: new configuration `Release_Libs | x64` ( METIS through vcpkg, static library and
  static runtime ); `Release | x64` is unchanged and needs no libraries. OpenBLAS is not used on
  Windows ( vcpkg's Visual C++ build has generic kernels only: 122 s vs 57 s with ERMES's kernel ).
- Measured ( Windows, n = 165 856, 16 threads ): previous direct solver 582 s; with METIS and the
  robust multifrontal solver 62 s, relative residual 8e-13, 1 perturbed pivot, 1 GMRES iteration.
- `INSTALL_OPTIONAL_LIBRARIES.txt`: step-by-step portable builds for Windows, Linux and clusters
  ( removed when METIS was bundled, see below: METIS is now described in section 4 of `README.txt`
  and in `external_libraries/metis/ERMES_README.txt` ).

## 5. Compatibility fixes with the GiD problemtype and utilities
- External solver: any old `Vector_Xo.bin` is deleted before the external solver is called,
  and a missing or incomplete solution now stops ERMES with an error ( previously it wrote a
  zero or stale solution as if valid ). The solver exit status is printed. Also applies to the
  second ERMES call that only reads the solution.
- Old `Matrix_A_aux_*.bin` files are deleted when the current storage has no auxiliary matrix,
  so external solvers that detect the format from the files ( ERMESPETScSolver, NumPy scripts )
  cannot mix files from different runs.
- Failure to create the system matrix files is fatal ( was silently ignored ).
- Cold plasma: file paths in the plasma data file may contain spaces.
- Periodic boundary conditions: a face node without partner on the opposite face stops ERMES
  with an error ( it was paired with an uninitialized node id ).
- Variables reported as possibly uninitialized by the -O3 build initialized ( 2nd order edge
  face bases, BiCG residual when no iteration runs, edge node loop ).
- `make STATIC=1`: fully static executable for distribution with the GiD problemtype.

## 6. Version 20.0.5
- Version number 20.0.5 in folder, executable, manual and problemtype names, README files and
  scripts ( historical references to 20.0.4 kept where they describe the previous version ).
- ERMES prints its version at start-up ( first line of the `.info` file:
  `ERMES 20.0.5 analysis started...` ) and with `ERMES --version`.
- Manual: Direct solver, exit status, external-solver checks and Hermitian/damping storage
  documented; Gaussian beam equation (3.11) corrected ( square root ); duplicated LaTeX label
  fixed. PDF rebuilt.

## 7. Documentation
- Manual ( chapters 1-3 ) and GiD help updated: bundled METIS, no Boost / cbp2make, `make` and
  Release x64 builds, static Linux executable, final direct solver description. PDF rebuilt.
- `RELEASE_NOTES_20.0.5.txt` ( user summary, in the problemtype, source and Utilities folders ).
- Solver header comments updated to the final direct solver design.
- `README.txt`, `unix/README.txt`, `windows/README.txt` completed; new
  `linear_solvers/README.txt` (storages, solvers, how to choose, limits).

## 8. Not changed (recommendations)
- The per-element-order code duplication (5 copies of each boundary/volume element) is
  the main maintainability issue; merging it needs regression cases to validate.
- Suggested regression suite: plane wave, Gaussian-beam power conservation, TE10 port,
  cold-plasma slab vs dispersion relation.
- `Kij_Tol` drops element-matrix entries by absolute value before summation.
- Gaussian beam assumes vacuum (k0) at the port; a refractive-index input would need
  new GUI fields.
- `sources/update.cpp` does not compile and is excluded from the build (legacy).
- `Legacy_*` folders are kept untouched.

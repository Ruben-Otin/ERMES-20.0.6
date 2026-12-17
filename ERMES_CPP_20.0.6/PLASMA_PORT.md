# The Gaussian-beam port inside a cold magnetised plasma ( COMPLEX_NEUMANN_FLOW[ 5 ] = 5 )

The derivation of the value-5 port, implemented in `ERMES/Utils/PlasmaPort.h` ( the algebra, free of ERMES types )
and `ERMES/Utils/PlasmaPortElement.h` ( the side of the generic Robin condition elements ). Equation and section
numbers in their comments refer to this file.

The beam ports 3 and 4 are vacuum ports ( T = I_t and T = Y_vac( k ) of eq. ( 9 ) ). Inside a plasma they reflect a
returning beam by the index mismatch, about |N - 1| / ( N + 1 ) at normal incidence ( 0.18 for N = 0.7 ). The plasma far field is exact
for one mode at normal incidence with B in the face. Value 5 takes as T the plasma's own admittance at the port's
tangential index: a 2x2 tensor built from both outgoing modes ( O and X ), for any angle and any direction of B.

## 1. Conventions

- Time dependence exp( -i w t ); plane waves exp( i K0 N.r ), N the refractive-index vector, K0 = w / c.
- n is the exterior normal of the port face; subscript t is the part tangential to the face. 2-vectors and 2x2
  tensors are in an orthonormal basis ( t1, t2 ) of the face ( in the code, ERMES's co-planar axes ).
- h = Z0 H, Z0 = ( mu0 / eps0 )^1/2. For a plane wave

      N x E = h,        N x h = -eps.E,                                                                  (1)

  so D( N ).E = 0 with D = N N - N^2 I + eps. D is even in N: -N is a mode whenever N is. For a plane wave
  curl E = i K0 h, so ( n x curl E )_t = i K0 ( n x h )_t.
- eps is the relative electron cold-plasma tensor ( Stix ); in the frame of b = B / |B|

      eps = [ [ S, -iD, 0 ], [ iD, S, 0 ], [ 0, 0, P ] ],
      S = 1 - ( w_pe^2 / w^2 ) / ( 1 - w_ce^2 / w^2 ),   D = -( w_pe^2 / w^2 )( w_ce / w ) / ( 1 - w_ce^2 / w^2 ),
      P = 1 - w_pe^2 / w^2,                                                                              (2)

  with w_pe the electron plasma frequency and w_ce = e |B| / m_e the electron cyclotron frequency, written here
  without collisions. Under exp( -i w t ), S + D = 1 - ( w_pe^2 / w^2 ) / ( 1 - w_ce / w ) resonates at w_ce = w, as
  the R wave should. The port does not use ( 2 ): it takes eps at each face from ERMES's own `ColdPlasma` material,
  with its species and its damping as ERMES computes them ( collisions there enter the momentum equation,
  P = 1 - w_pe^2 / ( w ( w + i nu_c ) ), and likewise R and L ). Section 3 needs only that eps be passive.
- N = N_t + nu n: N_t is the tangential index ( conserved across a plane face ), nu the index along n. N0 is the
  beam's central index vector ( K / K0, the launched mode's own ), N_t0 its tangential part, theta its angle to the
  inward normal -n. N_m is the tangential index the port is matched to.
- S_n = 1/2 Re( E x h* ).n is the normal power flux times Z0.

## 2. The boundary condition

The natural boundary term of the curl-curl operator is + int mu^-1 N_i.( n x curl E ) dS. In ERMES's cold-plasma
volume elements, mu^-1 ( curl N_i ).( curl N_j ) - w^2 eps N_i.N_j with mu = mu0, eps sits only in the mass term and
does not enter the boundary term. So a Robin port on a plasma face imposes, as in vacuum,

    -( n x curl E )_t - i K0 T.E_t = g,                                                                  (3)

with T a 2x2 tangential tensor and g the source. In the boundary term this gives the element matrix and source vector

    -( i K0 / mu0 ) int N_i.T.N_j dS,        ( i K0 / mu0 ) int N_i.( g / ( i K0 ) ) dS:                (4)

value 4's Robin term, and value 3's source with C E_inc replaced by g / ( i K0 ). The plasma changes only T and g.

## 3. The plasma's admittance at a given tangential index

**The four modes.** At fixed N_t, eq. ( 1 ) becomes an eigenproblem for ( E, h ) in nu:

    nu ( n x E ) = h - N_t x E,        nu ( n x h ) = -eps.E - N_t x h.                                 (5)

Its normal components carry no nu:

    h_n = n.( N_t x E ),        eps_nn E_n = -n.( N_t x h ) - sum_a eps_na E_a,                          (6)

with eps_nn = n.eps.n = S + ( P - S )( b.n )^2 and a over t1, t2. Where eps_nn != 0, ( 6 ) gives E_n and h_n, and
the tangential components of ( 5 ) are a 4x4 eigenproblem in ( E_t, h_t ): the four plane waves at this N_t ( two
modes, each leaving and entering ). This is Berreman's 4x4 method, with the normal components eliminated
numerically. `PlasmaPort.h` solves it without LAPACK; a repeated root ( an isotropic medium at normal incidence ) gets
a two-dimensional eigenspace.

**Which two leave.** A mode is outgoing if Im nu > 0 when it is evanescent or the plasma is lossy ( the radiation
condition ), and if S_n > 0 when nu is real. The two rules agree in the lossless limit, backward waves included: with
a small loss, Poynting's theorem for one plane wave of ( 5 ) gives 2 K0 Im nu S_n = the power absorbed per unit
length along the normal, which is positive, so Im nu has the sign of S_n whatever the sign of Re nu. The code uses
Im nu when |Im nu| > 1e-9 max( 1, |nu| ), else S_n, and stops unless exactly two modes leave. Two leave and two enter
at any N_t, provided eps_nn != 0 and no propagating mode carries zero normal flux ( section 5.4 ).

**The admittances.** Y is defined by ( n x curl E )_t = -i K0 Y E_t for a leaving field. With the outgoing modes 1, 2
and the incoming modes 3, 4 as columns,

    Y_out( N_t ) = -[ ( n x h1 )_t  ( n x h2 )_t ] . [ E1,t  E2,t ]^-1,                                 (7)
    Y_in ( N_t ) = +[ ( n x h3 )_t  ( n x h4 )_t ] . [ E3,t  E4,t ]^-1,                                 (8)

so that ( n x curl E )_t = -i K0 Y_out E_t for any combination of outgoing modes and +i K0 Y_in E_t for any
combination of incoming ones, whatever the eigenvectors' normalisation. In an isotropic medium eps = N^2 I both reduce
to N Y_vac( k' ), with k' the direction of the wave at that N_t and

    Y_vac( k ) = |k.n| I_t + k_t k_t / |k.n|,                                                           (9)

the vacuum admittance of value 4, for a propagating wave ( an evanescent one takes the outgoing root for k.n in
place of |k.n| ).

## 4. Three properties that shape the port

### 4.1 Reversing the tangential index swaps the two admittances

D is even in N, so the modes at -N_t are those at +N_t reversed ( same E, opposite h ): the outgoing modes at -N_t
are the incoming modes at +N_t. From ( 7 ), ( 8 ):

    Y_out( -N_t ) = Y_in( N_t ),        Y_in( -N_t ) = Y_out( N_t ).                                    (10)

A wave returning along -K ( the signal of Doppler backscattering ) meets the port with the admittance Y_in( N_t0 ).

### 4.2 In a magnetised plasma, Y_in and Y_out differ at oblique incidence

In an isotropic medium Y depends on N_t only through N_t N_t, so Y_in = Y_out, and a vacuum port is matched at once to
its beam's specular return and to the beam returning along its own axis. In a magnetised plasma it is not. Take B
along y in the face, plane of incidence x-z, d/dy = 0, n = -z, N_x = N sin theta, N_n = N cos theta. O mode ( E along
y ) is isotropic. X mode ( h = h_y y, N^2 = RL / S, RL = S^2 - D^2 ) has, from ( 1 ), E_x = h_y ( S N_z +- i D N_x )
/ RL, the sign set by the orientation of B, so

    Y_out,xx = ( RL / S ) / ( N_n -+ i d N_x ),     Y_in,xx = ( RL / S ) / ( N_n +- i d N_x ),     d = D / S.   (11)

The term in d is odd in N_t and reactive; at D = 0, S = 1 this is the vacuum TM admittance 1 / cos theta. This is the
non-reciprocity of a gyrotropic medium, not a property of the port.

### 4.3 Symmetry, and the matrix storage it needs

Y_out is symmetric when B lies in the face:

- *Reciprocity.* eps( -B ) = eps( B )^T. For an outgoing field at N_t with B and one at -N_t with -B, the Lorentz
  identity between a medium and its transpose makes n.( E_a x h_b - E_b x h_a ) independent of the normal coordinate;
  with a small loss both decay outwards, so it is zero ( the lossless case is the limit ). Hence
  Y_out( N_t; B )^T = Y_out( -N_t; -B ).
- *A half-turn about n* maps ( -N_t, -B_t, -B_n ) to ( N_t, B_t, -B_n ) and leaves a 2x2 tangential tensor unchanged:

      Y_out( N_t; B_t, B_n )^T = Y_out( N_t; B_t, -B_n ),                                              (12)

  which is Y_out itself when B_n = 0. With B out of the face, T is in general not symmetric.

**Storage.** In plasma mode boundary terms go on the auxiliary matrix A_aux ( `Assemble_BC_Plasma_Element_On_AuxMatrix`
), stored as symmetric under Herm-Symm and in full under Herm-Full. The element tests |T12 - T21| / max|T| on each
face and, under Herm-Symm, stops with a message asking for Herm-Full ( 1 ) or Full ( 0 ). With B in the face
Herm-Symm is enough.

## 5. The port

### 5.1 The port tensor, and what it reflects

Take T = Y_out( N_m ). An outgoing wave at N_t = N_m, of either mode or any mix, satisfies ( 3 ) with g = 0 and leaves
without reflection. At another N_t, split the field on the face into a leaving part D and a returned part U ( both
on E_t ); ( 3 ) with g = 0 gives ( Y_in + T ) U = ( Y_out - T ) D, so

    R( N_t ) = ( Y_in( N_t ) + T )^-1 ( Y_out( N_t ) - T ),                                             (13)

a 2x2 matrix that can turn O into X. It vanishes at N_m and near it is first order:

    R ~ ( Y_in( N_m ) + T )^-1 ( dY_out / dN_t ).( N_t - N_m ).                                         (14)

The denominator is Y_in( N_m ) + T, which is 2T only where Y_in = Y_out. On modal amplitudes ( each mode normalised
to unit power through the face ) R_modal = E_in^-1 R E_out.

### 5.2 The two returns of a launched beam, and the matched index

A beam launched at N_t0 returns to the port in two ways: the **specular return** keeps its tangential index ( a slab,
or a reflector parallel to the port ), arrives at +N_t0, displaced, and carries nearly all the power; the
**backscattered return** comes back along -K and arrives at -N_t0, at the launch spot. By ( 10 ) the backscatter
meets the port with admittance Y_out( -N_t0 ) = Y_in( N_t0 ), so a port matched to the specular return,
T = Y_out( N_t0 ), reflects it with

    R_bs = ( 2T )^-1 ( Y_in( N_t0 ) - Y_out( N_t0 ) ),                                                  (15)

zero only where Y_in = Y_out. ( Matched to the backscatter instead, T = Y_in( N_t0 ), the port reflects the specular
return with ( 2 Y_in( N_t0 ) )^-1 ( Y_out( N_t0 ) - Y_in( N_t0 ) ). ) In the X-mode case of ( 11 ),

    |r_bs| = |d| tan theta / ( 1 + d^2 tan^2 theta )^1/2,                                               (16)

independent of N: 0.14 at 20 degrees for w_pe^2 / w^2 = 0.51, w_ce / w = 0.3 ( d = -0.38 ). With B in the face at an angle to the plane
of incidence the modes couple, and O mode is reflected too.

**What one tensor can and cannot do.** T = Y_out( N_m ) absorbs both modes at N_m, but not at +N_t0 and -N_t0 at once,
which would need T equal to both Y_out( N_t0 ) and Y_in( N_t0 ). A tensor that absorbs only the launched mode's two
returns exists where their tangential fields are not parallel, but reflects the other mode strongly, and does not
exist with B along y. Hence the design:

- **N_m is an input**, separate from the beam. The default is N_m = -N0, matched to the backscatter: the launch faces
  are where a backscattered signal returns, and in vacuum this is value 4's tensor.
- **The specular return** is absorbed by a second value-5 material on the faces where it lands, with the "absorbing
  only" flag ( g = 0 ) and N_m pointing out of the domain with the specular return's tangential index +N_t0: on a
  plane port N_m = N0 - 2 ( N0.n ) n. This vector is a representative of the tangential index, not the reflected
  wave's own index vector ( with B tilted out of the face, the outgoing mode's normal index at +N_t0 differs from
  -N0.n ); the port takes the outgoing normal indices from the roots of ( 5 ). Only N_m's tangential part enters T;
  its normal part serves only to check that N_m points out of the domain ( N_m = +N0 points in, and the run stops ).
  Each material absorbs both modes at its own index, so mode conversion elsewhere is absorbed too.
- A port matched to both modes at both returns would need a tangential-derivative term in ( 3 ), awkward with edge
  elements; it is not implemented.

On a curved port N_m is projected onto each face. A face where N_m points into the domain at 60 degrees or less
from the inward normal ( N_m.n <= -0.5 |N_m| ) stops the run: a wrong sign of N_m or an inward normal. The other
faces at more than 60 degrees to N_m ( |N_m.n| < 0.5 |N_m|, whether slightly outward or slightly inward ) take
T = Y_out( 0 ), the plasma's analogue of value 4's fallback to the bare port, with a warning.

### 5.3 The existing ports in a plasma

Values 3 and 4 are matched to vacuum, so in a plasma they reflect by the index mismatch, at normal incidence and in
general at oblique incidence too ( for a single mode the mismatch can vanish at one angle: in an isotropic medium of
index N, value 3 matches the TM wave at cos theta = N ). The plasma far field is a scalar Robin term with one mode's
normal index ( sqrt( P ) or sqrt( RL / S ) ): exact for that mode at normal incidence with B in the face only. Value 5 is its tensor generalisation: both modes, any angle, any B.

### 5.4 Where the port cannot go

- **A resonance of the face's normal field**, eps_nn -> 0: ( 6 ) cannot be solved for E_n. ( Y_out itself need not
  diverge: with B along n at normal incidence eps_nn = P, and the modes N^2 = S +- D stay finite as P -> 0. ) With
  B in the face eps_nn = S, so eps_nn -> 0 is the upper-hybrid resonance S = 0; with B tilted out of the face, eps_nn
  can vanish with S far from 0. The code stops when |eps_nn| / max|eps_ij| < 1e-6.
- **Singular traces**: [ E1,t E2,t ] in ( 7 ) must be invertible. This is not the cut-off condition ( at the X-mode
  cut-off with B along y the traces are orthogonal and Y_out is finite ). The code warns when their condition number,
  columns scaled to unit length, exceeds 1e3.
- **Near a cut-off of the launched mode** the outgoing rule degenerates where an outgoing and an incoming root of nu
  meet, and the mode then carries no power through the face. With B in the face or along n this happens at nu = 0;
  with B tilted, the normal group velocity, and so S_n, need not vanish at nu = 0, and the roots can meet at nu != 0.
  The code does not locate that point. It keeps away from nu = 0 by a margin, an implementation limit rather than the
  physical condition: it stops if the launched mode does not propagate into the domain ( S_n must point inwards and
  |Im nu| <= 0.1 |Re nu|, which also refuses a collisional launch that is damped too strongly near grazing ) or if
  |nu| < 0.02, and warns if |nu| < 0.1 or if the beam's band ( to its 1/e edges, N_t0 +- 2 / ( K0 W ) at a waist )
  crosses a branch point of either mode ( a change in the number of real nu ). The other mode may be evanescent at the
  port: ( 7 ) handles that exactly.
- **A density gradient**: ( 7 ) uses the local eps on each face, as for a uniform plasma. An estimate of the error is
  the scalar one: for E'' + k_n^2 E = 0, with k_n = K0 nu, the first WKB correction to the outgoing logarithmic
  derivative is |d_n k_n| / ( 2 |k_n|^2 ) relative, of order 1 / ( K L_n ) at ordinary incidence and unbounded as
  nu -> 0. It is an estimate, not the electromagnetic correction: the variation of eps along n, of the polarisation
  and of the coupling between the modes adds terms of the same order ( already in an isotropic medium, the TM wave's
  admittance gains a term in eps' / eps ). Both assume the two modes stay separated over the gradient length.

## 6. The source

**Exact for any T that keeps the problem well posed.** Take g = -( n x curl E_inc )_t - i K0 T.E_inc,t. Then E_inc
satisfies ( 3 ), and E - E_inc satisfies it with g = 0: the port injects E_inc and absorbs, through T, whatever comes
back. For an incoming plane wave, ( 8 ) gives

    g = -i K0 ( Y_in( N_t ) + T ).E_inc,t.                                                              (17)

In a half-space with nothing returning, the incoming trace U obeys ( Y_in + T ) U = ( Y_in + T ) E_inc,t, so
U = E_inc,t wherever Y_in + T is invertible across the beam's band ( in vacuum, with T = Y, it is 2Y ); the code warns when its
condition number exceeds 1e3 at N_t0 or at the band's edges. Only the trace E_inc,t is used. Value 3's source is ( 17 )
with Y_in = Y_vac( k ) and T = I_t.

**A beam is not one plane wave.** Y_in and the polarisation e at N_t0 alone ( as value 3 does ) inject each plane
wave of the spectrum with an error of first order in its offset dN_t. Instead, the beam's phase K.dr + 1/2 dr.Psi.dr
( section 7 ) gives its local tangential index at the point rho of the port,

    N_loc,t( rho ) = ( K_t + Psi_t.rho ) / K0      ( complex ),                                          (18)

and N_loc,t A = -( i / K0 ) grad_t A exactly for the Gaussian A of ( 21 ). To first order in dN = N_loc,t - N_t0,

    g( rho ) = -i K0 E0 A( rho ) [ S0 + sum_k dN_k G_k ],
    S0  = ( Y_in( N_t0 ) + T ) e_t( N_t0 ),
    G_k = J_Y,k e_t( N_t0 ) + ( Y_in( N_t0 ) + T ) J_e,k,                                               (19)

with J_Y,k = dY_in / dN_t,k and J_e,k = de_t / dN_t,k by central differences ( step 1e-5 ). This reproduces each
plane wave's own Y_in( N_t ) and e( N_t ) to first order, so the injected E_t, and its purity in the launched mode,
are right to second order in dN_t. The product of the two first-order factors is expanded to first order as a whole;
its quadratic term, kept pointwise, would differ from the operator product by i ( Psi_t )_jl A / K0^2, of the order
of the neglected error. These orders hold where the launched mode's branch is smooth and isolated across the beam's
band and Y_in + T has a bounded inverse there; near a degeneracy of the modes, a branch point ( a cut-off ) or
singular traces the remainder need not be small. These are the conditions the code warns about ( section 5.4, and
the condition number of Y_in + T above ). At the 1/e edge of the spectrum of a beam of width 2.5 lambda0 ( w_pe^2 / w^2 = 0.51,
w_ce / w = 0.3, theta up to 30 degrees ), the other mode's injected amplitude is at most 0.013 of the launched one's
with this source, against up to 0.15 with Y_in and e at N_t0 alone, where the modes couple. This is the purity of the
launched beam, a different quantity from the port's reflection ( section 5 ). It is a measurement at that width and
those angles, not a test of the second-order scaling.

**The amplitude convention.** How e( N_t ) is normalised away from N_t0 is a choice, and J_e depends on it at first
order. The choice here is **unit power through the face per plane wave**: e( N_t ) is the incoming mode of ( 5 ) at
N_t that overlaps most with e( N_t0 ), normalised to |S_n| = 1, its phase fixed by the 3D overlap
conj( e( N_t0 ) ).e( N_t ) real and positive; e( N_t0 ) has its phase fixed by the reference vector p ( p.e real and
positive ); and the whole is scaled by c = 1 / |e_t( N_t0 )|. Then the beam's power spectrum through the port is the
Gaussian's whatever the mode, and E0 is the tangential field at the beam's centre on the port, the meaning it has for
value 3. The power through the port is

    P = |E0|^2 c^2 pi / ( Z0 det( Im Psi_t )^1/2 ),                                                     (20)

printed once per material, so that a run can be scaled to a launched power. ( 20 ) is exact for the ideal
Gaussian spectrum when its weight outside the propagating band is negligible ( evanescent plane waves carry no power
through the face ) and the plasma is uniform along the port ( c is computed face by face ); otherwise it is the
nominal power of that spectrum. With the source ( 19 ), first order in dN, it holds to that order.

**Which mode.** The port computes e from ( 5 ) with ERMES's eps at the face. The launched mode is the incoming mode at
N_t0 whose nu is nearest N0.n; the run stops if that distance is not below 0.1 of the gap between the two incoming
modes' nu. This needs no O/X label, works where the usual labels tie ( propagation along B ), and catches an N0
computed with an eps different from ERMES's.

## 7. The port's field from a beam-tracing Psi

A beam-tracing code such as Scotty gives the beam near the point q of its central ray as
A_q e exp( i s + i K.dr + ( i/2 ) dr.Psi.dr ), dr = r - q, with Psi the 3x3 complex symmetric matrix of the beam
( Hall-Chen, Parra and Hillesheim, Plasma Phys. Control. Fusion 64, 095002 ( 2022 ) ). Let q_p be where the central
ray crosses the port plane. On it dr = rho is tangential, and the port's field is

    E_inc,t( rho ) = E0 e_t A( rho ),    A( rho ) = exp( i K_t.rho + ( i/2 ) rho.Psi_t.rho ),    Psi_t = I_t Psi I_t.   (21)

( 21 ) is the injected trace at zeroth order in dN; ( 19 ) adds its first-order variation, which vanishes at the
centre, and the factor c of section 6 is inside e_t. The code evaluates A at each Gauss point as exp( i K0 N0.dr + ( i/2 ) dr.Psi.dr ), dr = r - q_p, and dN in ( 19 ) as
( Psi.dr )_t / K0; on a plane port these are ( 21 ) and ( 18 ).

- **Psi_t is Psi restricted to the plane**, not Psi_w ( the part perpendicular to the ray ). In a uniform medium the
  beam-tracing equations give Psi.g = dK/dtau = 0, so the group velocity g is a null vector of Psi, and a circular
  beam's footprint is W / cos theta_g along the stretched direction, theta_g the angle of the group velocity, not of K,
  to the normal. In a gradient Psi.g != 0, so the input is the full 3x3 Psi in Cartesian lab coordinates. Rotated
  width and curvature axes, which value 3 cannot launch, are simply a general complex symmetric Psi_t.
- **The centre moves along the group velocity**, which in a magnetised plasma is not along K.
- **The paraxial error of the Gaussian** ( the third-order term of N_z( N_x ), of relative size about ( z / ( 6 K0^2 W^3 ) ) d^3 N_z / dN_x^3
  along the beam, z the distance travelled )
  belongs to the beam-tracing input, not to the port.

## 8. Inputs of a value-5 material

| entry | meaning |
|---|---|
| COMPLEX_NEUMANN_FLOW[ 0..2 ] | q_p, where the central ray crosses the port plane [ m ] |
| COMPLEX_NEUMANN_FLOW[ 3, 4 ] | E0 and its phase: the tangential field at q_p [ V/m, rad ] |
| COMPLEX_NEUMANN_FLOW[ 5 ] | 5 |
| COMPLEX_NEUMANN_FLOW[ 6..17 ] | Psi, Cartesian, complex symmetric [ 1/m^2 ]: ( Re, Im ) of xx, xy, xz, yy, yz, zz |
| COMPLEX_NEUMANN_FLOW[ 18 ] | 1: absorbing only ( g = 0 ), for the faces where the specular return lands; else 0 |
| COMPLEX_NEUMANN_FLOW[ 19..21 ] | N_m, the matched index vector, pointing out of the domain; ( 0, 0, 0 ) means -N0, the backscatter |
| SINUSOIDAL_SURFACE_CURRENT[ 0..2 ] | p, the phase reference of the polarisation |
| SINUSOIDAL_SURFACE_CURRENT[ 3..5 ] | N0 = K / K0, the launched mode's own index vector ( its normal component, equivalently its length, picks the mode ) |

eps at a face is the average of ERMES's tensor at its three vertices. Value 5 needs the cold-plasma mode, the E-field
formulation ( not the AV potentials ) and edge elements ( the modeler stops nodal ones ). An absorbing-only material
still needs a nonzero N0, which the input check requires and which gives the default N_m; its p and E0 are unused.

## 9. How it was checked

The algebra of sections 3 to 6 was checked numerically in a separate implementation ( in Python ),
over a few hundred random geometries per check. To rounding error ( about 1e-15 ): the isotropic limit
N Y_vac( k' ) for N from 0.3 to 2, vacuum included; every mode of ( 5 ) against D( N ).E = 0 and the Appleton-Hartree
index; ( 10 ); the reciprocity identity, ( 12 ) and the symmetry of Y_out with B in the face; ( 3 ) satisfied by
D + R D with R from ( 13 ); ( 15 ) against ( 13 ) at -N_t0; and the half-space solution with data ( 17 ), which
returns E_inc. The first-order formula ( 14 ) was checked against ( 13 ) at finite offsets |N_t - N_m| = 1e-3 and
1e-4, where the relative difference fell from 2e-3 to 2e-4, as a second-order remainder should. The S_n and Im nu rules classify every real mode alike ( collision frequency 1e-5 w ) in 1443 random
plasmas and geometries away from the cyclotron and normal-field resonances, 52 of the modes backward in the normal
direction, and two modes leave in every case. `PlasmaPort.h` uses only the standard library so that a stand-alone
unit test can include it, and was tested in that way against the same algebra.

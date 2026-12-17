//**********************************************************************************************************************
//* PlasmaPortElement.h - the GRC side of the Gaussian-beam port inside a cold magnetised plasma
//*                       ( COMPLEX_NEUMANN_FLOW[ 5 ] = 5; GenericRobin_1eg_FullWave and GenericRobin_2eg_FullWave )
//*
//* The algebra is in PlasmaPort.h; this file reads the inputs, takes the plasma's
//* tensor at the face from ERMES's own ColdPlasma, and builds the port tensor T and the source g of
//*
//*     -( n x curl E )_t - i K0 T.E_t = g,    T = Y_out( N_m,t ),
//*     g( r ) = -i K0 E0 A( r ) [ S0 + sum_k dN_k G_k ],     A( r ) = exp( i K0 N0.dr + ( i/2 ) dr.Psi.dr ),
//*     dN = ( Psi.dr )_t / K0,  dr = r - q_p
//*
//* ( derivation: PLASMA_PORT.md in ERMES_CPP_20.0.6, eqs. 3, 7, 18, 19, 21; the inputs are listed in its section 8 ).
//* The element's Robin term is -( i K0 / mu0 ) int N_i.T.N_j dS, as for value 4, and its source vector is
//* ( i K0 / mu0 ) int N_i.( g / ( i K0 ) ) dS, in the place of value 3's ( i K0 / mu0 ) int N_i.( C E_inc ) dS.
//*
//* Inputs of a value-5 material:
//*   COMPLEX_NEUMANN_FLOW[ 0..2 ]   q_p, where the central ray crosses the port plane [ m ]
//*   COMPLEX_NEUMANN_FLOW[ 3, 4 ]   E0 and its phase: the tangential field at q_p [ V/m, rad ]
//*   COMPLEX_NEUMANN_FLOW[ 5 ]      5
//*   COMPLEX_NEUMANN_FLOW[ 6..17 ]  Psi, Cartesian, complex symmetric [ 1/m^2 ], as Scotty's Psi_3D: the pairs
//*                                  ( Re, Im ) of xx, xy, xz, yy, yz, zz, in that order ( 6, 7 = Re, Im of xx; ... )
//*   COMPLEX_NEUMANN_FLOW[ 18 ]     1: absorbing only ( g = 0; the faces where the specular return lands ), else 0
//*   COMPLEX_NEUMANN_FLOW[ 19..21 ] N_m, the matched index vector ( 0, 0, 0: -N0, the backscatter )
//*   SINUSOIDAL_SURFACE_CURRENT[ 0..2 ] p, the polarisation's phase reference ( p.e( Nt0 ) real and positive )
//*   SINUSOIDAL_SURFACE_CURRENT[ 3..5 ] N0 = K / K0, the launched mode's own index vector ( its length picks the mode )
//*   COMPLEX_IBC, COMPLEX_IBC_2o    unused
//**********************************************************************************************************************

#if !defined(ERMES_PLASMA_PORT_ELEMENT_H)
#define ERMES_PLASMA_PORT_ELEMENT_H

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "../ColdPlasma.h"
#include "PhysicalConstants.h"
#include "PlasmaPort.h"

namespace Kratos
{
namespace PlasmaPortElement
{
    typedef PlasmaPort::cd  cd;
    typedef PlasmaPort::R3  R3;
    typedef PlasmaPort::C2  C2;
    typedef PlasmaPort::C3  C3;
    typedef PlasmaPort::CM2 CM2;
    typedef PlasmaPort::CM3 CM3;

    // Thresholds of the warnings ( PLASMA_PORT.md section 5.4 )
    const double COND_WARN     = 1.0e3;    // cond of [ E1,t E2,t ] ( unit columns ) and of Y_in + T
    const double NU_SMALL_WARN = 0.1;      // |nu| of the launched mode
    const double MATCH_MIN     = 0.5;      // |N_m.n| / |N_m| below this ( 60 degrees ): T = Y_out( 0 ), as value 4
    const double SYMM_TOL      = 1.0e-10;  // |T12 - T21| / max|T| above this: T is not symmetric

    // Stops ERMES as ColdPlasma::Send_Error_Msg does: the message on stdout and stderr, then a failure status
    inline void Stop( const std::string& Msg )
    {
        #pragma omp critical ( plasma_port_stop )
        {
            std::cout << std::endl << "!!!!!!!!!! Plasma beam port ( COMPLEX_NEUMANN_FLOW[ 5 ] = 5 ): " << Msg
                      << " !!!!!!!!!!" << std::endl << std::endl << "ERMES analysis stopped with an error." << std::endl;
            std::cerr << "ERMES error: plasma beam port: " << Msg << std::endl;
            exit( EXIT_FAILURE );
        }
    }

    // True the first time it is called for ( material, kind ): prints once per material
    inline bool First( const void* Material, int Kind )
    {
        static std::set< std::pair<const void*, int> > seen;
        bool first = false;
        #pragma omp critical ( plasma_port_once )
        {
            first = seen.insert( std::make_pair( Material, Kind ) ).second;
        }
        return first;
    }

    inline void Warn( const void* Material, int Kind, const std::string& Msg )
    {
        if( !First( Material, Kind ) ) return;
        #pragma omp critical ( plasma_port_print )
        {
            std::cout << "Warning: plasma beam port ( COMPLEX_NEUMANN_FLOW[ 5 ] = 5 ): " << Msg
                      << " ( printed once per material )" << std::endl;
        }
    }

    struct Inputs
    {
        R3   qp;
        cd   E0;
        CM3  Psi;
        bool absorbOnly;
        R3   Nm, N0, p;
    };

    inline Inputs Read( const Vector<double>& cNF, const Vector<double>& S )
    {
        if( cNF.size() < 22 )
        {
            std::ostringstream s;
            s << "COMPLEX_NEUMANN_FLOW has " << cNF.size() << " entries; value 5 needs 22 ( q_p, E0, phase, 5, Psi, "
                 "absorbing flag, N_m )";
            Stop( s.str() );
        }
        if( S.size() < 6 ) Stop( "SINUSOIDAL_SURFACE_CURRENT needs 6 entries ( p, N0 )" );

        Inputs in;
        for( int i=0; i<3; i++ ) in.qp[ i ] = cNF[ i ];
        in.E0 = std::polar( cNF[ 3 ], cNF[ 4 ] );

        // ( Re, Im ) pairs of xx, xy, xz, yy, yz, zz
        const int ij[ 6 ][ 2 ] = { { 0, 0 }, { 0, 1 }, { 0, 2 }, { 1, 1 }, { 1, 2 }, { 2, 2 } };
        for( int k=0; k<6; k++ )
        {
            cd v( cNF[ 6 + 2*k ], cNF[ 7 + 2*k ] );
            in.Psi[ ij[ k ][ 0 ] ][ ij[ k ][ 1 ] ] = v;
            in.Psi[ ij[ k ][ 1 ] ][ ij[ k ][ 0 ] ] = v;
        }

        in.absorbOnly = ( cNF[ 18 ] == 1.0 );

        for( int i=0; i<3; i++ ) { in.p[ i ] = S[ i ]; in.N0[ i ] = S[ 3 + i ]; in.Nm[ i ] = cNF[ 19 + i ]; }

        if( in.Nm[ 0 ] == 0.0 && in.Nm[ 1 ] == 0.0 && in.Nm[ 2 ] == 0.0 )
        {
            for( int i=0; i<3; i++ ) in.Nm[ i ] = -in.N0[ i ];
        }

        double n0 = std::sqrt( in.N0[ 0 ]*in.N0[ 0 ] + in.N0[ 1 ]*in.N0[ 1 ] + in.N0[ 2 ]*in.N0[ 2 ] );
        if( !( n0 > 0.0 ) ) Stop( "N0 ( SINUSOIDAL_SURFACE_CURRENT[ 3..5 ] ) is zero" );

        return in;
    }

    // The face in ERMES's co-planar axes: t1 = X_axis, t2 = Y_axis ( = X_axis x n, a left-handed set; PlasmaPort's
    // algebra takes either handedness ), so that the 2-vectors and 2x2 tensors below are in the axes of Nx, Ny
    inline PlasmaPort::Face MakeFace( const Vector<double>& Next, const Vector<double>& Xa, const Vector<double>& Ya )
    {
        PlasmaPort::Face f;
        for( int i=0; i<3; i++ ) { f.n[ i ] = Next[ i ]; f.t1[ i ] = Xa[ i ]; f.t2[ i ] = Ya[ i ]; }
        return f;
    }

    // The relative tensor at the face: ERMES's own, at the three vertices, averaged ( Get_PermittivityTensor_OnNode / eps0 )
    inline CM3 FaceEpsilon( ColdPlasma::Pointer pPlasma, Node::Pointer v[ 3 ], double wFreq )
    {
        CM3 eps;
        for( int i=0; i<3; i++ ) for( int j=0; j<3; j++ ) eps[ i ][ j ] = 0.0;

        for( int m=0; m<3; m++ )
        {
            Matrix< std::complex<double> > TEn;
            pPlasma->Get_PermittivityTensor_OnNode( TEn, v[ m ], wFreq );
            for( int i=0; i<3; i++ ) for( int j=0; j<3; j++ ) eps[ i ][ j ] += TEn[ i ][ j ] / ( 3.0 * PhysConst::Eps0 );
        }
        return eps;
    }

    // The port on one face
    struct Port
    {
        Inputs           in;
        PlasmaPort::Face f;
        CM3              eps;
        CM2              T;          // Y_out( N_m,t ), or Y_out( 0 ) on faces at more than 60 degrees to N_m
        double           K0;
        bool             fallback;
    };

    inline Port Make( const Vector<double>& cNF, const Vector<double>& S, ColdPlasma::Pointer pPlasma,
                      Node::Pointer v[ 3 ], const Vector<double>& Next, const Vector<double>& Xa,
                      const Vector<double>& Ya, double wFreq, bool PotentialsOn, const void* Material )
    {
        if( !pPlasma ) Stop( "value 5 needs the cold plasma mode ( the port takes the plasma's tensor at its faces )" );
        if( PotentialsOn ) Stop( "value 5 is not available with the AV potentials; use the E-field formulation" );

        Port P;
        P.in  = Read( cNF, S );
        P.f   = MakeFace( Next, Xa, Ya );
        P.K0  = wFreq * std::sqrt( PhysConst::Eps0 * PhysConst::Mu0 );
        P.eps = FaceEpsilon( pPlasma, v, wFreq );

        try
        {
            const R3& Nm = P.in.Nm;
            double nm  = std::sqrt( Nm[ 0 ]*Nm[ 0 ] + Nm[ 1 ]*Nm[ 1 ] + Nm[ 2 ]*Nm[ 2 ] );
            double nmn = ( nm > 0.0 ) ? ( Nm[ 0 ]*P.f.n[ 0 ] + Nm[ 1 ]*P.f.n[ 1 ] + Nm[ 2 ]*P.f.n[ 2 ] ) / nm : 0.0;

            // N_m is the wave the port absorbs, so it leaves the domain. T uses only its tangential part, so without
            // this a normal pointing inwards, or a wrong sign of N_m, would give a wrong port in silence
            if( nmn <= -MATCH_MIN )
            {
                std::ostringstream s;
                s << "the matched index N_m enters the domain through a face of the port ( N_m.n / |N_m| = " << nmn
                  << ", n the exterior normal ); it must leave it. Check the sign of N_m and the order of the face's nodes";
                throw std::runtime_error( s.str() );
            }
            nmn = std::fabs( nmn );

            P.fallback = ( nmn < MATCH_MIN );

            C2 Nmt = { { 0.0, 0.0 } };
            if( !P.fallback ) Nmt = PlasmaPort::tang( P.f, PlasmaPort::c3( Nm ) );
            else Warn( Material, 1, "faces at more than 60 degrees to N_m ( |N_m.n| < 0.5 |N_m| ) take T = Y_out( 0 )" );

            PlasmaPort::Modes M = PlasmaPort::modes( P.eps, P.f, Nmt );
            P.T = M.Yout;

            if( M.cond_out > COND_WARN )
            {
                std::ostringstream s;
                s << "cond[ E1,t E2,t ] of the outgoing modes at N_m,t is " << M.cond_out << " > " << COND_WARN;
                Warn( Material, 2, s.str() );
            }
        }
        catch( std::exception& e )
        {
            Stop( e.what() );
        }

        // The Hermitian-symmetric storage keeps only the upper triangle of the boundary matrix ( modeler.cpp,
        // Assemble_BC_Plasma_Element_On_AuxMatrix ). T is symmetric when B lies in the face ( PLASMA_PORT.md section 4.3 );
        // otherwise the whole element matrix is needed
        if( pPlasma->Is_HermSymm_Matrix() )
        {
            double tmax = 0.0;
            for( int a=0; a<2; a++ ) for( int b=0; b<2; b++ ) tmax = std::max( tmax, std::abs( P.T[ a ][ b ] ) );
            double asym = std::abs( P.T[ 0 ][ 1 ] - P.T[ 1 ][ 0 ] );
            if( asym > SYMM_TOL * tmax )
            {
                std::ostringstream s;
                s << "the port tensor T is not symmetric on a face ( |T12 - T21| / max|T| = " << asym / tmax
                  << ": B has a component normal to the face ), and the Hermitian-symmetric storage keeps only the "
                     "upper triangle of the boundary matrix. Set the matrix storage to Hermitian full ( 1 ) or Full ( 0 )";
                Stop( s.str() );
            }
        }

        return P;
    }

    // The 2x2 complex matrix's components as text
    inline std::string Str( const CM2& M )
    {
        std::ostringstream s;
        s << std::setprecision( 6 ) << "[ [ " << M[ 0 ][ 0 ] << ", " << M[ 0 ][ 1 ] << " ], [ " << M[ 1 ][ 0 ] << ", "
          << M[ 1 ][ 1 ] << " ] ]";
        return s.str();
    }

    // The source g / ( i K0 ) at the points r, as its components in the face axes ( t1, t2 ): gx, gy
    inline void Source( const Port& P, const std::vector<R3>& r, std::vector<cd>& gx, std::vector<cd>& gy,
                        const void* Material )
    {
        const Inputs& in = P.in;
        const cd I( 0.0, 1.0 );

        PlasmaPort::Launch L;
        PlasmaPort::Source S;

        // Psi_t, the restriction of Psi to the face ( 2x2, face axes )
        CM2 Psit;
        {
            const R3* t[ 2 ] = { &P.f.t1, &P.f.t2 };
            for( int a=0; a<2; a++ ) for( int b=0; b<2; b++ )
            {
                cd s( 0.0 );
                for( int i=0; i<3; i++ ) for( int j=0; j<3; j++ ) s += (*t[ a ])[ i ] * in.Psi[ i ][ j ] * (*t[ b ])[ j ];
                Psit[ a ][ b ] = s;
            }
        }

        try
        {
            L = PlasmaPort::launch( P.eps, P.f, in.N0, in.p );
            S = PlasmaPort::source( L, P.T );
        }
        catch( std::exception& e )
        {
            Stop( e.what() );
        }

        // Guards ( PLASMA_PORT.md section 5.4 ), each printed once per material
        if( std::abs( L.nu0 ) < NU_SMALL_WARN )
        {
            std::ostringstream s;
            s << "the launched mode's normal index |nu| = " << std::abs( L.nu0 ) << " < " << NU_SMALL_WARN
              << " ( near grazing, or near its cut-off )";
            Warn( Material, 3, s.str() );
        }
        if( L.M0.cond_in > COND_WARN || L.M0.cond_out > COND_WARN )
        {
            std::ostringstream s;
            s << "cond[ E1,t E2,t ] at the launched N_t0 is " << L.M0.cond_in << " ( incoming ), " << L.M0.cond_out
              << " ( outgoing ) > " << COND_WARN;
            Warn( Material, 4, s.str() );
        }
        if( S.condYT > COND_WARN )
        {
            std::ostringstream s;
            s << "cond( Y_in + T ) at N_t0 is " << S.condYT << " > " << COND_WARN << " ( the source is ill-conditioned )";
            Warn( Material, 5, s.str() );
        }

        // The band's 1/e edges, N_t0 +/- dN ( 2 / ( K0 W ) at a waist, wider for a curved beam )
        {
            C2 dN[ 2 ];
            if( !PlasmaPort::band_edges( Psit, P.K0, dN ) )
            {
                Warn( Material, 6, "Im Psi_t is not positive definite on the port face: the beam does not decay "
                                   "across it" );
            }
            else
            {
                int real0 = PlasmaPort::real_modes( L.M0 );
                for( int k=0; k<2; k++ )
                {
                    for( int sgn=-1; sgn<=1; sgn+=2 )
                    {
                        C2 Nt = L.Nt0;
                        Nt[ 0 ] += double( sgn ) * dN[ k ][ 0 ];
                        Nt[ 1 ] += double( sgn ) * dN[ k ][ 1 ];
                        try
                        {
                            PlasmaPort::Modes Me = PlasmaPort::modes( P.eps, P.f, Nt );
                            if( PlasmaPort::real_modes( Me ) != real0 )
                            {
                                Warn( Material, 7, "the beam's band ( to its 1/e edges ) crosses a branch point ( a "
                                                   "cut-off ) of one of the modes" );
                            }
                            double cyt = PlasmaPort::cond( PlasmaPort::add( Me.Yin, P.T ) );
                            if( cyt > COND_WARN )
                            {
                                std::ostringstream s;
                                s << "cond( Y_in + T ) at an edge of the beam's band is " << cyt << " > " << COND_WARN;
                                Warn( Material, 8, s.str() );
                            }
                            if( Me.cond_in > COND_WARN || Me.cond_out > COND_WARN )
                            {
                                std::ostringstream s;
                                s << "cond[ E1,t E2,t ] at an edge of the beam's band is " << std::max( Me.cond_in, Me.cond_out )
                                  << " > " << COND_WARN;
                                Warn( Material, 9, s.str() );
                            }
                        }
                        catch( std::exception& e )
                        {
                            Warn( Material, 10, std::string( "at an edge of the beam's band: " ) + e.what() );
                        }
                    }
                }
            }
        }

        // Once per material: the port at its first face
        if( First( Material, 0 ) )
        {
            double detImPsit = Psit[ 0 ][ 0 ].imag() * Psit[ 1 ][ 1 ].imag() - Psit[ 0 ][ 1 ].imag() * Psit[ 1 ][ 0 ].imag();
            double Z0 = std::sqrt( PhysConst::Mu0 / PhysConst::Eps0 );
            double Pw = ( detImPsit > 0.0 ) ? std::norm( in.E0 ) * L.c * L.c * PhysConst::Pi / ( Z0 * std::sqrt( detImPsit ) ) : 0.0;

            #pragma omp critical ( plasma_port_print )
            {
                std::cout << std::setprecision( 10 );
                std::cout << "Plasma beam port ( COMPLEX_NEUMANN_FLOW[ 5 ] = 5 ), at its first face:" << std::endl;
                std::cout << "  n = ( " << P.f.n[ 0 ] << ", " << P.f.n[ 1 ] << ", " << P.f.n[ 2 ] << " ), |eps_nn| / max|eps| = "
                          << L.M0.eps_nn_rel << std::endl;
                std::cout << "  nu of the four modes at N_t0 ( out / in ):";
                for( int k=0; k<4; k++ ) std::cout << "  " << L.M0.m[ k ].nu << ( L.M0.m[ k ].out ? " out" : " in" );
                std::cout << std::endl;
                std::cout << "  launched mode: nu = " << L.nu0 << ", distance / gap = " << L.mode_ratio
                          << ", |p.e| / |p||e| = " << L.p_overlap << ", c = 1/|e_t| = " << L.c << std::endl;
                std::cout << "  T ( face axes ) = " << Str( P.T ) << ( P.fallback ? " ( Y_out( 0 ): face at more than 60 degrees to N_m )" : "" ) << std::endl;
                std::cout << "  cond( Y_in + T ) = " << S.condYT << ", cond[ E_t ] in / out = " << L.M0.cond_in << " / "
                          << L.M0.cond_out << std::endl;
                std::cout << "  launched power through the port = |E0|^2 c^2 pi / ( Z0 det( Im Psi_t )^1/2 ) = " << Pw << " W" << std::endl;
                std::cout << std::setprecision( 6 );
            }
        }

        gx.assign( r.size(), cd( 0.0 ) );
        gy.assign( r.size(), cd( 0.0 ) );

        for( std::size_t g=0; g<r.size(); g++ )
        {
            R3 dr;
            for( int i=0; i<3; i++ ) dr[ i ] = r[ g ][ i ] - in.qp[ i ];

            C3 Pdr = PlasmaPort::mul( in.Psi, PlasmaPort::c3( dr ) );

            cd phase = P.K0 * ( in.N0[ 0 ]*dr[ 0 ] + in.N0[ 1 ]*dr[ 1 ] + in.N0[ 2 ]*dr[ 2 ] ) + 0.5 * PlasmaPort::dot( dr, Pdr );
            cd A = std::exp( I * phase );

            C2 dN = PlasmaPort::tang( P.f, Pdr );
            dN[ 0 ] /= P.K0; dN[ 1 ] /= P.K0;

            cd v0 = S.S0[ 0 ] + dN[ 0 ] * S.G[ 0 ][ 0 ] + dN[ 1 ] * S.G[ 1 ][ 0 ];
            cd v1 = S.S0[ 1 ] + dN[ 0 ] * S.G[ 0 ][ 1 ] + dN[ 1 ] * S.G[ 1 ][ 1 ];

            gx[ g ] = -in.E0 * A * v0;
            gy[ g ] = -in.E0 * A * v1;
        }
    }
}
}

#endif

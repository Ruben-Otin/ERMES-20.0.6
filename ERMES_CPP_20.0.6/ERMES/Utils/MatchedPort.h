#ifndef ERMES_MATCHED_PORT_H
#define ERMES_MATCHED_PORT_H

//**********************************************************************************************************************
//* - Gaussian-beam port matched to the beam direction ( COMPLEX_NEUMANN_FLOW[ 5 ] = 4 ), nodal formulations.
//*
//*   The bare nodal port term is jK/Mu * Int Ni Nj I ( all three Cartesian components ). With the matched port, the
//*   identity is replaced by the tensor of the edge formulations,
//*
//*       T = |k.n| ( I - n n ) + k_t k_t / |k.n|      ( k the beam direction, k_t its tangential part ),
//*
//*   which has no normal part. The tangential rows of T are exact for a plane wave travelling along the beam axis
//*   ( in either sense ) or along its mirror direction, for both polarisations; the normal row is zero, which is also
//*   exact, since the divergence term of a plane wave is zero ( the bare term, n.E, is exact only at normal incidence:
//*   keeping it, or |k.n| n.E, made TM reflections worse than the bare port in the tests ).
//*   The source becomes ( exact - T ) E_inc instead of ( exact - I ) E_inc, so the incident beam stays an exact
//*   solution of the boundary condition.
//*   Faces at more than 60 degrees to the beam ( |k.n| < 0.5 ) keep the bare port.
//**********************************************************************************************************************

#include <cmath>
#include <iostream>

namespace Kratos
{
    namespace MatchedPort
    {
        // M ( row major 3 x 3 ) for beam direction Kraw and unit exterior normal N. False: bare port ( M = I ).
        inline bool NodalTensor( const double Kraw[ 3 ], const double N[ 3 ], double M[ 3 ][ 3 ] )
        {
            double nk = std::sqrt( Kraw[ 0 ]*Kraw[ 0 ] + Kraw[ 1 ]*Kraw[ 1 ] + Kraw[ 2 ]*Kraw[ 2 ] );

            if( !( nk > 0.0 ) ) return false;

            double K[ 3 ] = { Kraw[ 0 ] / nk, Kraw[ 1 ] / nk, Kraw[ 2 ] / nk };

            double kn  = K[ 0 ]*N[ 0 ] + K[ 1 ]*N[ 1 ] + K[ 2 ]*N[ 2 ];
            double akn = std::fabs( kn );

            if( akn < 0.5 )
            {
                static bool warned = false;

                #pragma omp critical ( matched_port_warning )
                if( !warned )
                {
                    warned = true;

                    std::cout << "Warning: Gaussian beam with matched port ( flag 4 ): faces at more than 60 degrees to the beam "
                              << "direction ( |k.n| < 0.5 ) keep the bare Gaussian-beam port ( flag 3 )." << std::endl;
                }

                return false;
            }

            double Kt[ 3 ];

            for( int i=0; i<3; i++ ) Kt[ i ] = K[ i ] - kn * N[ i ];

            for( int i=0; i<3; i++ )
            {
                for( int j=0; j<3; j++ )
                {
                    M[ i ][ j ] = akn * ( ( ( i == j ) ? 1.0 : 0.0 ) - N[ i ]*N[ j ] ) + Kt[ i ]*Kt[ j ] / akn;
                }
            }

            return true;
        }

        //**************************************************************************************************************
        //* - AV potentials: surface gradients of the three linear vertex functions ( 3D vectors in the face plane ) and
        //*   the face area. With E = jw ( A + grad phi' ), T acts on A_t + grad_s phi' only ( T n = 0 ), so the port
        //*   term couples phi' through these gradients ( constant on the face ).
        //**************************************************************************************************************
        inline void SurfaceGradients( const double P[ 3 ][ 3 ], double G[ 3 ][ 3 ], double& Area )
        {
            double e1[ 3 ], e2[ 3 ], nn[ 3 ];

            for( int i=0; i<3; i++ ){ e1[ i ] = P[ 1 ][ i ] - P[ 0 ][ i ]; e2[ i ] = P[ 2 ][ i ] - P[ 0 ][ i ]; }

            nn[ 0 ] = e1[ 1 ]*e2[ 2 ] - e1[ 2 ]*e2[ 1 ];
            nn[ 1 ] = e1[ 2 ]*e2[ 0 ] - e1[ 0 ]*e2[ 2 ];
            nn[ 2 ] = e1[ 0 ]*e2[ 1 ] - e1[ 1 ]*e2[ 0 ];

            double twoA = std::sqrt( nn[ 0 ]*nn[ 0 ] + nn[ 1 ]*nn[ 1 ] + nn[ 2 ]*nn[ 2 ] );

            Area = 0.5 * twoA;

            // grad L_m = ( nn x ( P_{m+2} - P_{m+1} ) ) / ( 2 A )^2, nn not normalized ( |nn| = 2 A )
            for( int m=0; m<3; m++ )
            {
                const double* Pa = P[ ( m + 1 ) % 3 ];
                const double* Pb = P[ ( m + 2 ) % 3 ];

                double d[ 3 ] = { Pb[ 0 ] - Pa[ 0 ], Pb[ 1 ] - Pa[ 1 ], Pb[ 2 ] - Pa[ 2 ] };

                G[ m ][ 0 ] = ( nn[ 1 ]*d[ 2 ] - nn[ 2 ]*d[ 1 ] ) / ( twoA * twoA );
                G[ m ][ 1 ] = ( nn[ 2 ]*d[ 0 ] - nn[ 0 ]*d[ 2 ] ) / ( twoA * twoA );
                G[ m ][ 2 ] = ( nn[ 0 ]*d[ 1 ] - nn[ 1 ]*d[ 0 ] ) / ( twoA * twoA );
            }
        }
    }
}

#endif

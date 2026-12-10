#if !defined(ERMES_TRIANGLE_GRADIENT_H)
#define ERMES_TRIANGLE_GRADIENT_H

//*********************************************************************************************************************
//* ERMES 20.0.6 - Tangential gradient of a function that is linear on a triangle ( values at the 3 vertices ).
//*
//* Used by the TE10 and TEM port projections of the A-phi formulations, where E = jw ( A + grad(phi') ). Up to 20.0.6
//* only jw A was projected. With edge elements the split between A and grad(phi') depends on the gauge selected by the
//* solver ( the A-phi system is singular ), so the S parameters depended on it ( e.g. 0.2-0.8 % error in S21 of a TEM
//* port with EDG1/EDG2 A-phi in a uniform field test ). The port directions are tangential, so the tangential gradient
//* of phi' on the port triangle is all that is needed.
//*
//*   grad(lambda_1) = n x ( P3 - P2 ) / |n|^2,  grad(lambda_2) = n x ( P1 - P3 ) / |n|^2,  grad(lambda_3) = n x ( P2 - P1 ) / |n|^2
//*   with n = ( P2 - P1 ) x ( P3 - P1 ).
//*********************************************************************************************************************

#include <complex>

namespace Kratos
{
    template< class TNodes >
    inline void Triangle_Linear_Gradient( TNodes& rNodes, const std::complex<double> V[ 3 ], std::complex<double> Grad[ 3 ] )
    {
        double P[ 3 ][ 3 ];

        for( int i=0; i<3; i++ )
        {
            P[ i ][ 0 ] = rNodes[ i ]->X();
            P[ i ][ 1 ] = rNodes[ i ]->Y();
            P[ i ][ 2 ] = rNodes[ i ]->Z();
        }

        double a[ 3 ], b[ 3 ], n[ 3 ];

        for( int k=0; k<3; k++ ) { a[ k ] = P[ 1 ][ k ] - P[ 0 ][ k ]; b[ k ] = P[ 2 ][ k ] - P[ 0 ][ k ]; }

        n[ 0 ] = a[ 1 ]*b[ 2 ] - a[ 2 ]*b[ 1 ];
        n[ 1 ] = a[ 2 ]*b[ 0 ] - a[ 0 ]*b[ 2 ];
        n[ 2 ] = a[ 0 ]*b[ 1 ] - a[ 1 ]*b[ 0 ];

        double n2 = n[ 0 ]*n[ 0 ] + n[ 1 ]*n[ 1 ] + n[ 2 ]*n[ 2 ];

        for( int k=0; k<3; k++ ) Grad[ k ] = std::complex<double>( 0.0, 0.0 );

        if( n2 == 0.0 ) return;

        // Opposite edges ( P3 - P2 ), ( P1 - P3 ), ( P2 - P1 )
        const int ia[ 3 ] = { 2, 0, 1 };
        const int ib[ 3 ] = { 1, 2, 0 };

        for( int i=0; i<3; i++ )
        {
            double e[ 3 ];

            for( int k=0; k<3; k++ ) e[ k ] = P[ ia[ i ] ][ k ] - P[ ib[ i ] ][ k ];

            double g[ 3 ] = { ( n[ 1 ]*e[ 2 ] - n[ 2 ]*e[ 1 ] ) / n2, ( n[ 2 ]*e[ 0 ] - n[ 0 ]*e[ 2 ] ) / n2, ( n[ 0 ]*e[ 1 ] - n[ 1 ]*e[ 0 ] ) / n2 };

            for( int k=0; k<3; k++ ) Grad[ k ] += V[ i ] * g[ k ];
        }
    }
}

#endif

#if !defined(ERMES_CHARGE_SOURCE_H)
#define ERMES_CHARGE_SOURCE_H

//*********************************************************************************************************************
//* ERMES 20.0.6 - Scalar ( charge ) source term of the impressed currents in the A-phi formulations.
//*
//* The scalar equation of the A-phi formulations is the divergence of Ampere's law:
//*
//*     div( w^2 eps ( A + grad(phi') ) ) = - div( J )
//*
//* and its weak form, tested with the first order nodal functions G = lambda_i of phi', is the vector equation tested
//* with F = grad(lambda_i):
//*
//*     - w^2 int eps ( A + grad(phi') ) . grad(lambda_i) = int J . grad(lambda_i)
//*
//* Up to ERMES 20.0.5 the right-hand side was taken as zero, which is only correct for divergence-free currents with
//* no normal jumps. For a current that deposits charge, the field was wrong without any warning ( nodal elements ) or
//* the singular system of the edge elements was inconsistent ( EDG1/EDG2 A-phi gave meaningless fields ).
//*
//* In all the J source elements the current is the linear interpolation of the values at the 4 vertices and phi' is
//* first order on the same vertices, so the term is exactly:
//*
//*     R_i = grad(lambda_i) . int_K J dV = grad(lambda_i) . ( Vol / 4 ) ( J_1 + J_2 + J_3 + J_4 ),   i = 1..4
//*
//* With edge elements grad(lambda_i) belongs to the Nedelec space, so R_i is the same combination of the A-row source
//* entries that the matrix uses to couple phi' and A: the linear system becomes consistent.
//*
//* The term is assembled only with the GiD option Imp_J_charge On ( Element::SetImpJCharge(), Modeler::mImp_J_charge ). With
//* Imp_J_charge Off, the default, the J source elements have the DOFs and the source vector of ERMES 20.0.5 ( no phi' rows ).
//* For a current that should be divergence-free but is interpolated at the nodes of a faceted mesh, the term is a spurious
//* charge whose field, in non-conducting regions, grows as 1/w ( 1/w^2 relative to the inductive field ).
//*********************************************************************************************************************

#include <complex>
#include <cmath>

namespace Kratos
{
    //*****************************************************************************************************************
    //* - Gradients of the barycentric coordinates of a tetrahedron: DN[ k ][ i ] = d lambda_i / d x_k.
    //*   x, y, z: coordinates of the 4 vertices. Returns the ( signed ) determinant 6 * Vol.
    //*****************************************************************************************************************
    inline double Tetrahedron_Barycentric_Gradients( const double x[ 4 ], const double y[ 4 ], const double z[ 4 ], double DN[ 3 ][ 4 ] )
    {
        // Edges from vertex 1
        double a[ 3 ] = { x[ 1 ] - x[ 0 ], y[ 1 ] - y[ 0 ], z[ 1 ] - z[ 0 ] };
        double b[ 3 ] = { x[ 2 ] - x[ 0 ], y[ 2 ] - y[ 0 ], z[ 2 ] - z[ 0 ] };
        double c[ 3 ] = { x[ 3 ] - x[ 0 ], y[ 3 ] - y[ 0 ], z[ 3 ] - z[ 0 ] };

        // Rows of the inverse Jacobian: grad(lambda_2) = ( b x c ) / det, grad(lambda_3) = ( c x a ) / det, grad(lambda_4) = ( a x b ) / det
        double bxc[ 3 ] = { b[ 1 ]*c[ 2 ] - b[ 2 ]*c[ 1 ], b[ 2 ]*c[ 0 ] - b[ 0 ]*c[ 2 ], b[ 0 ]*c[ 1 ] - b[ 1 ]*c[ 0 ] };
        double cxa[ 3 ] = { c[ 1 ]*a[ 2 ] - c[ 2 ]*a[ 1 ], c[ 2 ]*a[ 0 ] - c[ 0 ]*a[ 2 ], c[ 0 ]*a[ 1 ] - c[ 1 ]*a[ 0 ] };
        double axb[ 3 ] = { a[ 1 ]*b[ 2 ] - a[ 2 ]*b[ 1 ], a[ 2 ]*b[ 0 ] - a[ 0 ]*b[ 2 ], a[ 0 ]*b[ 1 ] - a[ 1 ]*b[ 0 ] };

        double det = a[ 0 ]*bxc[ 0 ] + a[ 1 ]*bxc[ 1 ] + a[ 2 ]*bxc[ 2 ];

        for( int k=0; k<3; k++ )
        {
            DN[ k ][ 1 ] = bxc[ k ] / det;
            DN[ k ][ 2 ] = cxa[ k ] / det;
            DN[ k ][ 3 ] = axb[ k ] / det;
            DN[ k ][ 0 ] = - DN[ k ][ 1 ] - DN[ k ][ 2 ] - DN[ k ][ 3 ];
        }

        return det;
    }

    //*****************************************************************************************************************
    //* - Scalar source R_i = grad(lambda_i) . int_K J dV of a tetrahedron with a linear current ( vertex values ).
    //*   Units: A ( current leaving the patch of vertex i through the element, with the sign of div J ).
    //*****************************************************************************************************************
    template< class TNodes, class TCVector >
    inline void Tetrahedron_Charge_Source( TNodes& rNodes, TCVector& cJx, TCVector& cJy, TCVector& cJz, std::complex<double> R[ 4 ] )
    {
        double x[ 4 ], y[ 4 ], z[ 4 ];

        for( int i=0; i<4; i++ )
        {
            x[ i ] = rNodes[ i ]->X();
            y[ i ] = rNodes[ i ]->Y();
            z[ i ] = rNodes[ i ]->Z();
        }

        double DN[ 3 ][ 4 ];

        double Vol = std::fabs( Tetrahedron_Barycentric_Gradients( x, y, z, DN ) ) / 6.0;

        // int_K J dV
        std::complex<double> IntJx = 0.25 * Vol * ( cJx[ 0 ] + cJx[ 1 ] + cJx[ 2 ] + cJx[ 3 ] );
        std::complex<double> IntJy = 0.25 * Vol * ( cJy[ 0 ] + cJy[ 1 ] + cJy[ 2 ] + cJy[ 3 ] );
        std::complex<double> IntJz = 0.25 * Vol * ( cJz[ 0 ] + cJz[ 1 ] + cJz[ 2 ] + cJz[ 3 ] );

        for( int i=0; i<4; i++ )
        {
            R[ i ] = DN[ 0 ][ i ] * IntJx + DN[ 1 ][ i ] * IntJy + DN[ 2 ][ i ] * IntJz;
        }
    }
}

#endif

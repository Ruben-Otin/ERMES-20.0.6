//**********************************************************************************************************************
//* PlasmaPort.h - the algebra of the Gaussian-beam port inside a cold magnetised plasma ( COMPLEX_NEUMANN_FLOW[ 5 ] = 5 )
//*
//* Derivation: PLASMA_PORT.md ( in ERMES_CPP_20.0.6 ), sections 3 and 6; equation numbers below are its own.
//*
//* Header-only, std::complex<double> and std::array only ( no ERMES types ), so that a stand-alone unit test can
//* include it.
//*
//* Conventions ( PLASMA_PORT.md section 1 ): time dependence exp( -i w t ), plane waves exp( i K0 N.r ), h = Z0 H,
//* N x E = h, N x h = -eps E, eps the relative cold-plasma tensor ( Stix ). n is the exterior normal of the port face,
//* ( t1, t2 ) an orthonormal basis of the face; 2-vectors and 2x2 matrices are in that basis. N = Nt + nu n.
//*
//* What it computes, per face:
//*   modes   : the four plane-wave modes at a tangential index Nt ( eq. 5 reduced to 4x4: Berreman's method without
//*             eliminating the normal components ), each with nu, E, h, the normal power flux Sn and whether it leaves
//*             the domain ( Im nu > 0 if |Im nu| > 1e-9 max( 1, |nu| ), else Sn > 0 ), and Yout, Yin ( eqs. 7, 8 ).
//*   launch  : the launched mode ( the incoming mode whose nu is nearest N0.n; it must propagate into the domain )
//*             and its power-normalised polarisation.
//*   source  : e_t( Nt ) by the amplitude convention of section 6, the derivatives J_Y, J_e by central differences,
//*             and the pieces of eq. ( 19 ).
//*
//* Errors are thrown as std::runtime_error; the element turns them into an ERMES stop with the message.
//**********************************************************************************************************************

#if !defined(ERMES_PLASMA_PORT_H)
#define ERMES_PLASMA_PORT_H

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <sstream>
#include <stdexcept>
#include <string>

namespace PlasmaPort
{
    typedef std::complex<double> cd;
    typedef std::array<double, 3> R3;
    typedef std::array<cd, 3>     C3;
    typedef std::array<C3, 3>     CM3;
    typedef std::array<cd, 2>     C2;
    typedef std::array<C2, 2>     CM2;
    typedef std::array<cd, 4>     C4;
    typedef std::array<C4, 4>     CM4;

    //******************************************************************************************************************
    //* Small vector and matrix helpers
    //******************************************************************************************************************
    inline C3 c3( const R3& v ) { C3 r = { { cd( v[ 0 ] ), cd( v[ 1 ] ), cd( v[ 2 ] ) } }; return r; }

    inline C3 cross( const C3& a, const C3& b )
    {
        C3 r = { { a[ 1 ]*b[ 2 ] - a[ 2 ]*b[ 1 ], a[ 2 ]*b[ 0 ] - a[ 0 ]*b[ 2 ], a[ 0 ]*b[ 1 ] - a[ 1 ]*b[ 0 ] } };
        return r;
    }

    // a.b without conjugation
    inline cd dot( const C3& a, const C3& b ) { return a[ 0 ]*b[ 0 ] + a[ 1 ]*b[ 1 ] + a[ 2 ]*b[ 2 ]; }
    inline cd dot( const R3& a, const C3& b ) { return a[ 0 ]*b[ 0 ] + a[ 1 ]*b[ 1 ] + a[ 2 ]*b[ 2 ]; }

    // conj( a ).b ( numpy vdot )
    inline cd vdot( const C3& a, const C3& b )
    {
        return std::conj( a[ 0 ] )*b[ 0 ] + std::conj( a[ 1 ] )*b[ 1 ] + std::conj( a[ 2 ] )*b[ 2 ];
    }

    inline double norm( const C3& a ) { return std::sqrt( std::norm( a[ 0 ] ) + std::norm( a[ 1 ] ) + std::norm( a[ 2 ] ) ); }
    inline double norm( const C2& a ) { return std::sqrt( std::norm( a[ 0 ] ) + std::norm( a[ 1 ] ) ); }

    inline C3 mul( const CM3& M, const C3& v )
    {
        C3 r;
        for( int i=0; i<3; i++ ) r[ i ] = M[ i ][ 0 ]*v[ 0 ] + M[ i ][ 1 ]*v[ 1 ] + M[ i ][ 2 ]*v[ 2 ];
        return r;
    }

    inline C2 mul( const CM2& M, const C2& v )
    {
        C2 r = { { M[ 0 ][ 0 ]*v[ 0 ] + M[ 0 ][ 1 ]*v[ 1 ], M[ 1 ][ 0 ]*v[ 0 ] + M[ 1 ][ 1 ]*v[ 1 ] } };
        return r;
    }

    inline CM2 mul( const CM2& A, const CM2& B )
    {
        CM2 C;
        for( int i=0; i<2; i++ ) for( int j=0; j<2; j++ ) C[ i ][ j ] = A[ i ][ 0 ]*B[ 0 ][ j ] + A[ i ][ 1 ]*B[ 1 ][ j ];
        return C;
    }

    inline CM2 add( const CM2& A, const CM2& B )
    {
        CM2 C;
        for( int i=0; i<2; i++ ) for( int j=0; j<2; j++ ) C[ i ][ j ] = A[ i ][ j ] + B[ i ][ j ];
        return C;
    }

    inline CM2 inv( const CM2& A )
    {
        cd det = A[ 0 ][ 0 ]*A[ 1 ][ 1 ] - A[ 0 ][ 1 ]*A[ 1 ][ 0 ];
        if( det == cd( 0.0 ) ) throw std::runtime_error( "PlasmaPort: singular 2x2 matrix" );
        CM2 B;
        B[ 0 ][ 0 ] =  A[ 1 ][ 1 ] / det; B[ 0 ][ 1 ] = -A[ 0 ][ 1 ] / det;
        B[ 1 ][ 0 ] = -A[ 1 ][ 0 ] / det; B[ 1 ][ 1 ] =  A[ 0 ][ 0 ] / det;
        return B;
    }

    // Largest singular value over smallest, of a 2x2 complex matrix ( exact: s1^2 + s2^2 = |A|_F^2, s1 s2 = |det A| )
    inline double cond( const CM2& A )
    {
        double f2 = std::norm( A[ 0 ][ 0 ] ) + std::norm( A[ 0 ][ 1 ] ) + std::norm( A[ 1 ][ 0 ] ) + std::norm( A[ 1 ][ 1 ] );
        double d  = std::abs( A[ 0 ][ 0 ]*A[ 1 ][ 1 ] - A[ 0 ][ 1 ]*A[ 1 ][ 0 ] );
        if( d == 0.0 ) return 1.0e300;
        double disc = std::sqrt( std::max( 0.0, f2*f2 - 4.0*d*d ) );
        double s1 = std::sqrt( 0.5*( f2 + disc ) );
        double s2 = d / s1;
        return s1 / s2;
    }

    // The columns scaled to unit length, then cond ( PLASMA_PORT.md section 5.4: cond[ E1,t E2,t ] )
    inline double cond_unit_columns( const CM2& A )
    {
        CM2 B = A;
        for( int j=0; j<2; j++ )
        {
            double c = std::sqrt( std::norm( A[ 0 ][ j ] ) + std::norm( A[ 1 ][ j ] ) );
            if( c == 0.0 ) return 1.0e300;
            B[ 0 ][ j ] /= c; B[ 1 ][ j ] /= c;
        }
        return cond( B );
    }

    //******************************************************************************************************************
    //* The face: exterior normal n and an orthonormal tangential basis ( t1, t2 ), all real
    //******************************************************************************************************************
    struct Face
    {
        R3 n, t1, t2;
    };

    inline C3 lift( const Face& f, const C2& v )      // 2-vector in ( t1, t2 ) -> 3-vector
    {
        C3 r;
        for( int i=0; i<3; i++ ) r[ i ] = v[ 0 ]*f.t1[ i ] + v[ 1 ]*f.t2[ i ];
        return r;
    }

    inline C2 tang( const Face& f, const C3& v ) { C2 r = { { dot( f.t1, v ), dot( f.t2, v ) } }; return r; }

    inline CM3 lift( const Face& f, const CM2& M )    // 2x2 in ( t1, t2 ) -> 3x3 tangential tensor sum M_ab t_a t_b
    {
        CM3 r;
        const R3* t[ 2 ] = { &f.t1, &f.t2 };
        for( int i=0; i<3; i++ )
            for( int j=0; j<3; j++ )
            {
                cd s( 0.0 );
                for( int a=0; a<2; a++ ) for( int b=0; b<2; b++ ) s += M[ a ][ b ] * (*t[ a ])[ i ] * (*t[ b ])[ j ];
                r[ i ][ j ] = s;
            }
        return r;
    }

    // Face basis from an exterior normal: t1 any unit vector perpendicular to n, t2 = n x t1
    inline Face face_from_normal( const R3& n )
    {
        Face f; f.n = n;
        R3 a = ( std::fabs( n[ 0 ] ) < 0.9 ) ? R3{ { 1.0, 0.0, 0.0 } } : R3{ { 0.0, 1.0, 0.0 } };
        double an = a[ 0 ]*n[ 0 ] + a[ 1 ]*n[ 1 ] + a[ 2 ]*n[ 2 ];
        R3 t = { { a[ 0 ] - an*n[ 0 ], a[ 1 ] - an*n[ 1 ], a[ 2 ] - an*n[ 2 ] } };
        double tn = std::sqrt( t[ 0 ]*t[ 0 ] + t[ 1 ]*t[ 1 ] + t[ 2 ]*t[ 2 ] );
        for( int i=0; i<3; i++ ) t[ i ] /= tn;
        f.t1 = t;
        R3 t2 = { { n[ 1 ]*t[ 2 ] - n[ 2 ]*t[ 1 ], n[ 2 ]*t[ 0 ] - n[ 0 ]*t[ 2 ], n[ 0 ]*t[ 1 ] - n[ 1 ]*t[ 0 ] } };
        f.t2 = t2;
        return f;
    }

    //******************************************************************************************************************
    //* The relative cold-plasma tensor in the lab frame from S, D, P and B, as ERMES builds it
    //* ( ColdPlasma::Get_PermittivityTensor_OnNode and ColdPlasma::Rotation_Matrix, 20.0.6 ): K = [ [ S, -iD, 0 ],
    //* [ iD, S, 0 ], [ 0, 0, P ] ] in the right-handed frame ( n, t, b ), b = B/|B|, eps = T K T^T. ERMES's element
    //* takes eps from ColdPlasma itself; this copy is for the unit test.
    //******************************************************************************************************************
    inline CM3 Epsilon( cd S, cd D, cd P, const R3& B )
    {
        double Bn = std::sqrt( B[ 0 ]*B[ 0 ] + B[ 1 ]*B[ 1 ] + B[ 2 ]*B[ 2 ] );
        double T[ 3 ][ 3 ];
        if( Bn == 0.0 )
        {
            for( int i=0; i<3; i++ ) for( int j=0; j<3; j++ ) T[ i ][ j ] = ( i == j ) ? 1.0 : 0.0;
        }
        else
        {
            double b[ 3 ] = { B[ 0 ]/Bn, B[ 1 ]/Bn, B[ 2 ]/Bn }, n[ 3 ], t[ 3 ];
            double nn = std::sqrt( b[ 0 ]*b[ 0 ] + b[ 1 ]*b[ 1 ] );
            if( nn > 0.0 ) { n[ 0 ] = b[ 1 ]/nn; n[ 1 ] = -b[ 0 ]/nn; n[ 2 ] = 0.0; }
            else           { n[ 0 ] = b[ 2 ];    n[ 1 ] = 0.0;        n[ 2 ] = 0.0; }
            t[ 0 ] = b[ 1 ]*n[ 2 ] - b[ 2 ]*n[ 1 ];
            t[ 1 ] = b[ 2 ]*n[ 0 ] - b[ 0 ]*n[ 2 ];
            t[ 2 ] = b[ 0 ]*n[ 1 ] - b[ 1 ]*n[ 0 ];
            for( int r=0; r<3; r++ ) { T[ r ][ 0 ] = n[ r ]; T[ r ][ 1 ] = t[ r ]; T[ r ][ 2 ] = b[ r ]; }
        }
        const cd I( 0.0, 1.0 );
        cd K[ 3 ][ 3 ] = { { S, -I*D, 0.0 }, { I*D, S, 0.0 }, { 0.0, 0.0, P } };
        CM3 E;
        for( int i=0; i<3; i++ )
            for( int j=0; j<3; j++ )
            {
                cd s( 0.0 );
                for( int a=0; a<3; a++ ) for( int c=0; c<3; c++ ) s += T[ i ][ a ] * K[ a ][ c ] * T[ j ][ c ];
                E[ i ][ j ] = s;
            }
        return E;
    }

    //******************************************************************************************************************
    //* 4x4 complex eigenproblem ( no LAPACK in the build ): characteristic polynomial by Faddeev-LeVerrier, roots by
    //* Aberth's simultaneous iteration ( roots4 ), then Newton on det( M - nu I ), eigenvectors by
    //* full-pivot elimination of M - nu I. Roots closer than 1e-6 max( 1, |nu| ) are one repeated root ( isotropic media
    //* at normal incidence, vacuum ) and get a two-dimensional eigenspace.
    //******************************************************************************************************************

    // tr( A^-1 ) by LU with partial pivoting; false if exactly singular. For the Newton polish.
    inline bool trace_inverse( const CM4& A0, cd& tr )
    {
        CM4 A = A0;
        int p[ 4 ] = { 0, 1, 2, 3 };
        for( int k=0; k<4; k++ )
        {
            int piv = k; double best = std::abs( A[ k ][ k ] );
            for( int i=k+1; i<4; i++ ) if( std::abs( A[ i ][ k ] ) > best ) { best = std::abs( A[ i ][ k ] ); piv = i; }
            if( best == 0.0 ) return false;
            if( piv != k ) { std::swap( A[ piv ], A[ k ] ); std::swap( p[ piv ], p[ k ] ); }
            for( int i=k+1; i<4; i++ )
            {
                A[ i ][ k ] /= A[ k ][ k ];
                for( int j=k+1; j<4; j++ ) A[ i ][ j ] -= A[ i ][ k ] * A[ k ][ j ];
            }
        }
        tr = 0.0;
        for( int j=0; j<4; j++ )
        {
            C4 x;
            for( int i=0; i<4; i++ ) x[ i ] = ( p[ i ] == j ) ? 1.0 : 0.0;
            for( int i=0; i<4; i++ ) for( int k=0; k<i; k++ ) x[ i ] -= A[ i ][ k ] * x[ k ];
            for( int i=3; i>=0; i-- )
            {
                for( int k=i+1; k<4; k++ ) x[ i ] -= A[ i ][ k ] * x[ k ];
                x[ i ] /= A[ i ][ i ];
            }
            tr += x[ j ];
        }
        return true;
    }

    // p( x ) = a[ 0 ] + a[ 1 ] x + ... + a[ 4 ] x^4 and p'( x ) by Horner's rule; err bounds the rounding error of p
    inline cd quartic( const cd* a, cd x, cd& dp, double& err )
    {
        cd p = a[ 4 ];
        dp = 0.0;
        err = std::abs( p );
        const double ax = std::abs( x );
        for( int j=3; j>=0; j-- )
        {
            dp = dp*x + p;
            p = p*x + a[ j ];
            err = err*ax + std::abs( p );
        }
        err *= 4.0e-16;
        return p;
    }

    // The four roots of the monic quartic a[ 0 ] + a[ 1 ] x + ... + x^4 ( a[ 4 ] = 1 ) by Aberth's simultaneous
    // iteration: each estimate takes the Newton step of p divided by 1 - ( p/p' ) sum_{l != k} 1 / ( x_k - x_l ), so
    // that the estimates repel and converge to different roots. Start: four points on a circle of radius half the
    // Cauchy bound 1 + max|a_j|. Stops when every |p( x_k )| is at its rounding level or no step exceeds 1e-15 of the
    // bound; then one Newton step per root, kept only if it lowers |p|.
    inline void roots4( const cd* a, cd* x )
    {
        double bound = 0.0;
        for( int j=0; j<4; j++ ) bound = std::max( bound, std::abs( a[ j ] ) );
        bound += 1.0;
        for( int k=0; k<4; k++ ) x[ k ] = std::polar( 0.5*bound, 0.4 + 1.5707963267948966*double( k ) );
        for( int it=0; it<500; it++ )
        {
            double change = 0.0;
            bool settled = true;
            for( int k=0; k<4; k++ )
            {
                cd dp; double err;
                cd p = quartic( a, x[ k ], dp, err );
                if( std::abs( p ) <= err ) continue;
                settled = false;
                if( dp == cd( 0.0 ) ) continue;
                cd ratio = p/dp, sum( 0.0 );
                for( int l=0; l<4; l++ ) if( l != k && x[ l ] != x[ k ] ) sum += 1.0/( x[ k ] - x[ l ] );
                cd step = ratio/( 1.0 - ratio*sum );
                x[ k ] -= step;
                change = std::max( change, std::abs( step ) );
            }
            if( settled || change < 1.0e-15*bound ) break;
        }
        for( int k=0; k<4; k++ )
        {
            cd dp; double err;
            cd p = quartic( a, x[ k ], dp, err );
            if( std::abs( p ) <= err || dp == cd( 0.0 ) ) continue;
            cd y = x[ k ] - p/dp, dq; double e2;
            if( std::abs( quartic( a, y, dq, e2 ) ) < std::abs( p ) ) x[ k ] = y;
        }
    }

    // Null vectors of A ( 4x4 ) by full-pivot elimination: the last 'nullity' pivots are taken as zero.
    // dropped_rel = the largest dropped pivot over the first pivot.
    inline void null_vectors( const CM4& A0, int nullity, C4* out, double& dropped_rel )
    {
        CM4 A = A0;
        int col[ 4 ] = { 0, 1, 2, 3 };
        double first = 0.0;
        const int rank = 4 - nullity;
        dropped_rel = 0.0;
        for( int k=0; k<4; k++ )
        {
            int pr = k, pc = k; double best = -1.0;
            for( int i=k; i<4; i++ ) for( int j=k; j<4; j++ ) if( std::abs( A[ i ][ j ] ) > best ) { best = std::abs( A[ i ][ j ] ); pr = i; pc = j; }
            if( k == 0 ) first = best;
            if( k >= rank ) { if( first > 0.0 ) dropped_rel = std::max( dropped_rel, best / first ); continue; }
            std::swap( A[ pr ], A[ k ] );
            if( pc != k ) { for( int i=0; i<4; i++ ) std::swap( A[ i ][ pc ], A[ i ][ k ] ); std::swap( col[ pc ], col[ k ] ); }
            for( int i=k+1; i<4; i++ )
            {
                cd f = A[ i ][ k ] / A[ k ][ k ];
                for( int j=k; j<4; j++ ) A[ i ][ j ] -= f * A[ k ][ j ];
            }
        }
        for( int q=0; q<nullity; q++ )
        {
            C4 y; for( int i=0; i<4; i++ ) y[ i ] = 0.0;
            y[ rank + q ] = 1.0;
            for( int i=rank-1; i>=0; i-- )
            {
                cd s( 0.0 );
                for( int j=i+1; j<4; j++ ) s += A[ i ][ j ] * y[ j ];
                y[ i ] = -s / A[ i ][ i ];
            }
            C4 x; for( int i=0; i<4; i++ ) x[ col[ i ] ] = y[ i ];
            out[ q ] = x;
        }
    }

    struct Eig4
    {
        C4  nu;     // eigenvalues
        CM4 V;      // V[ k ] = eigenvector of nu[ k ]
    };

    inline Eig4 eig4( const CM4& M )
    {
        // Faddeev-LeVerrier: p( x ) = c[ 0 ] + c[ 1 ] x + ... + c[ 4 ] x^4, c[ 4 ] = 1
        cd c[ 5 ]; c[ 4 ] = 1.0;
        CM4 Mk = M;
        for( int k=1; k<=4; k++ )
        {
            if( k > 1 )
            {
                CM4 B = Mk, Ak; for( int i=0; i<4; i++ ) B[ i ][ i ] += c[ 4 - k + 1 ];
                for( int i=0; i<4; i++ ) for( int j=0; j<4; j++ )
                {
                    cd s( 0.0 ); for( int l=0; l<4; l++ ) s += M[ i ][ l ] * B[ l ][ j ];
                    Ak[ i ][ j ] = s;
                }
                Mk = Ak;
            }
            cd tr = Mk[ 0 ][ 0 ] + Mk[ 1 ][ 1 ] + Mk[ 2 ][ 2 ] + Mk[ 3 ][ 3 ];
            c[ 4 - k ] = -tr / double( k );
        }
        Eig4 r;
        roots4( c, r.nu.data() );

        double scale = 1.0;
        for( int k=0; k<4; k++ ) scale = std::max( scale, std::abs( r.nu[ k ] ) );
        const double ctol = 1.0e-6 * scale;

        int cluster[ 4 ] = { -1, -1, -1, -1 };
        int nc = 0;
        for( int k=0; k<4; k++ )
        {
            if( cluster[ k ] >= 0 ) continue;
            cluster[ k ] = nc;
            for( int l=k+1; l<4; l++ ) if( cluster[ l ] < 0 && std::abs( r.nu[ l ] - r.nu[ k ] ) < ctol ) cluster[ l ] = nc;
            nc++;
        }

        for( int ci=0; ci<nc; ci++ )
        {
            int idx[ 4 ], m = 0;
            for( int k=0; k<4; k++ ) if( cluster[ k ] == ci ) idx[ m++ ] = k;
            cd nu( 0.0 );
            for( int q=0; q<m; q++ ) nu += r.nu[ idx[ q ] ];
            nu /= double( m );
            // Newton on det( M - nu I ) for a root of multiplicity m: d/dnu log det( M - nu I ) = -tr( ( M - nu I )^-1 )
            // ~ -m / ( nu - nu_root ), so the step is m / tr. ( Without it a repeated root keeps the polynomial's
            // 1e-8 error, enough to give a real root a spurious Im nu. )
            // A step is taken only while the steps shrink ( the first below the cluster tolerance, each later one below
            // half the last ): at the rounding level the step is noise and could throw nu off the root.
            double last = ctol;
            for( int it=0; it<8; it++ )
            {
                CM4 A = M; for( int i=0; i<4; i++ ) A[ i ][ i ] -= nu;
                cd tr;
                if( !trace_inverse( A, tr ) || tr == cd( 0.0 ) ) break;
                cd d = double( m ) / tr;
                if( !( std::abs( d ) < last ) ) break;
                nu += d;
                if( std::abs( d ) <= 1.0e-15 * std::max( 1.0, std::abs( nu ) ) ) break;
                last = 0.5 * std::abs( d );
            }
            CM4 A = M; for( int i=0; i<4; i++ ) A[ i ][ i ] -= nu;
            C4 v[ 4 ];
            double dropped;
            null_vectors( A, m, v, dropped );
            if( m > 1 && dropped > 1.0e-6 )
            {
                throw std::runtime_error( "PlasmaPort: a repeated plane-wave index without a full set of modes "
                                          "( a defective point, such as a cut-off of the normal index )" );
            }
            for( int q=0; q<m; q++ ) { r.nu[ idx[ q ] ] = nu; r.V[ idx[ q ] ] = v[ q ]; }
        }
        return r;
    }

    //******************************************************************************************************************
    //* The four modes at Nt, and the admittances ( PLASMA_PORT.md section 3 )
    //******************************************************************************************************************
    struct Mode
    {
        cd     nu;
        C3     E, h;     // power-normalised ( |Sn| = 1 ) when |Sn| > 1e-12 before scaling, else |E| = 1
        double Sn;       // normal power flux of the normalised mode, 1/2 Re( E x h* ).n
        bool   out;
    };

    struct Modes
    {
        std::array<Mode, 4> m;
        int    iout[ 2 ], iin[ 2 ];
        CM2    Yout, Yin;
        double eps_nn_rel;          // |eps_nn| / max |eps_ij|
        double cond_out, cond_in;   // cond_unit_columns of [ E1,t E2,t ] for the outgoing and the incoming pair
    };

    // Below this, the face's normal-field resonance is refused ( PLASMA_PORT.md section 5.4 )
    const double EPS_NN_MIN = 1.0e-6;

    inline Modes modes( const CM3& eps, const Face& f, const C2& Nt2 )
    {
        Modes R;
        const C3 n  = c3( f.n );
        const C3 Nt = lift( f, Nt2 );

        double emax = 0.0;
        for( int i=0; i<3; i++ ) for( int j=0; j<3; j++ ) emax = std::max( emax, std::abs( eps[ i ][ j ] ) );
        const cd enn = dot( n, mul( eps, n ) );
        R.eps_nn_rel = ( emax > 0.0 ) ? std::abs( enn ) / emax : 0.0;
        if( !( R.eps_nn_rel >= EPS_NN_MIN ) )
        {
            std::ostringstream s;
            s << "PlasmaPort: |eps_nn| / max|eps| = " << R.eps_nn_rel << " < " << EPS_NN_MIN
              << " on the port face ( a resonance of the face's normal field; the port is not defined there, "
                 "PLASMA_PORT.md section 5.4 )";
            throw std::runtime_error( s.str() );
        }
        const cd eps_n1 = dot( n, mul( eps, c3( f.t1 ) ) ), eps_n2 = dot( n, mul( eps, c3( f.t2 ) ) );   // n.eps.t_a

        // u = ( E1, E2, h1, h2 ), the tangential components -> full E, h ( the normal rows of eq. 5, i.e. eq. 6 )
        struct Full
        {
            const Face& f; const C3& n; const C3& Nt; cd enn, e1, e2;
            void operator()( const C4& u, C3& E, C3& h ) const
            {
                C2 a = { { u[ 0 ], u[ 1 ] } }, b = { { u[ 2 ], u[ 3 ] } };
                C3 Et = lift( f, a ), ht = lift( f, b );
                cd hn = dot( n, cross( Nt, Et ) );
                cd En = ( -dot( n, cross( Nt, ht ) ) - e1*u[ 0 ] - e2*u[ 1 ] ) / enn;
                for( int i=0; i<3; i++ ) { E[ i ] = Et[ i ] + En*n[ i ]; h[ i ] = ht[ i ] + hn*n[ i ]; }
            }
        } full = { f, n, Nt, enn, eps_n1, eps_n2 };

        // Tangential rows: nu J E_t = ( h - Nt x E )_t,  nu J h_t = ( -eps E - Nt x h )_t,  J_ba = t_b.( n x t_a )
        CM2 J;
        {
            C3 nt1 = cross( n, c3( f.t1 ) ), nt2 = cross( n, c3( f.t2 ) );
            J[ 0 ][ 0 ] = dot( f.t1, nt1 ); J[ 0 ][ 1 ] = dot( f.t1, nt2 );
            J[ 1 ][ 0 ] = dot( f.t2, nt1 ); J[ 1 ][ 1 ] = dot( f.t2, nt2 );
        }
        const CM2 Ji = inv( J );
        CM4 M;
        for( int k=0; k<4; k++ )
        {
            C4 u; for( int i=0; i<4; i++ ) u[ i ] = ( i == k ) ? 1.0 : 0.0;
            C3 E, h; full( u, E, h );
            C3 r1, r2, NxE = cross( Nt, E ), Nxh = cross( Nt, h ), eE = mul( eps, E );
            for( int i=0; i<3; i++ ) { r1[ i ] = h[ i ] - NxE[ i ]; r2[ i ] = -eE[ i ] - Nxh[ i ]; }
            C2 a = mul( Ji, tang( f, r1 ) ), b = mul( Ji, tang( f, r2 ) );
            M[ 0 ][ k ] = a[ 0 ]; M[ 1 ][ k ] = a[ 1 ]; M[ 2 ][ k ] = b[ 0 ]; M[ 3 ][ k ] = b[ 1 ];
        }

        Eig4 ev = eig4( M );
        int no = 0, ni = 0;
        for( int k=0; k<4; k++ )
        {
            Mode& md = R.m[ k ];
            md.nu = ev.nu[ k ];
            full( ev.V[ k ], md.E, md.h );
            // LAPACK's normalisation of the 6-vector ( E, h ), largest |Re| + |Im| = 1, so that the Sn threshold below
            // means what it means in the stand-alone unit test
            double big = 0.0;
            for( int i=0; i<3; i++ )
            {
                big = std::max( big, std::abs( md.E[ i ].real() ) + std::abs( md.E[ i ].imag() ) );
                big = std::max( big, std::abs( md.h[ i ].real() ) + std::abs( md.h[ i ].imag() ) );
            }
            for( int i=0; i<3; i++ ) { md.E[ i ] /= big; md.h[ i ] /= big; }
            C3 hc = { { std::conj( md.h[ 0 ] ), std::conj( md.h[ 1 ] ), std::conj( md.h[ 2 ] ) } };
            double Sn = 0.5 * dot( n, cross( md.E, hc ) ).real();
            if( std::abs( md.nu.imag() ) > 1.0e-9 * std::max( 1.0, std::abs( md.nu ) ) ) md.out = ( md.nu.imag() > 0.0 );
            else md.out = ( Sn > 0.0 );
            double scale = ( std::abs( Sn ) > 1.0e-12 ) ? std::sqrt( std::abs( Sn ) ) : norm( md.E );
            for( int i=0; i<3; i++ ) { md.E[ i ] /= scale; md.h[ i ] /= scale; }
            md.Sn = Sn / ( scale*scale );
            if( md.out ) { if( no < 2 ) R.iout[ no ] = k; no++; }
            else         { if( ni < 2 ) R.iin [ ni ] = k; ni++; }
        }
        if( no != 2 )
        {
            std::ostringstream s;
            s << "PlasmaPort: " << no << " outgoing modes at the port's tangential index, not 2 ( a mode with zero "
                 "normal power flux: a cut-off of the normal index or a turning point; PLASMA_PORT.md section 5.4 )";
            throw std::runtime_error( s.str() );
        }
        CM2 Eo, Ho, Ei, Hi;
        for( int q=0; q<2; q++ )
        {
            const Mode& mo = R.m[ R.iout[ q ] ];
            const Mode& mi = R.m[ R.iin [ q ] ];
            C2 eo = tang( f, mo.E ), ho = tang( f, cross( n, mo.h ) );
            C2 ei = tang( f, mi.E ), hi = tang( f, cross( n, mi.h ) );
            for( int a=0; a<2; a++ ) { Eo[ a ][ q ] = eo[ a ]; Ho[ a ][ q ] = ho[ a ]; Ei[ a ][ q ] = ei[ a ]; Hi[ a ][ q ] = hi[ a ]; }
        }
        R.cond_out = cond_unit_columns( Eo );
        R.cond_in  = cond_unit_columns( Ei );
        CM2 Yo = mul( Ho, inv( Eo ) );                                       // eq. ( 7 )
        for( int a=0; a<2; a++ ) for( int b=0; b<2; b++ ) Yo[ a ][ b ] = -Yo[ a ][ b ];
        R.Yout = Yo;
        R.Yin  = mul( Hi, inv( Ei ) );                                       // eq. ( 8 )
        return R;
    }

    // Number of modes with a real nu ( |Im nu| <= 1e-9 max( 1, |nu| ) ). A change across the beam's band means the
    // band crosses a branch point ( a cut-off ) of one of the modes ( PLASMA_PORT.md sections 5.4, 6 ).
    inline int real_modes( const Modes& M )
    {
        int r = 0;
        for( int k=0; k<4; k++ ) if( std::abs( M.m[ k ].nu.imag() ) <= 1.0e-9 * std::max( 1.0, std::abs( M.m[ k ].nu ) ) ) r++;
        return r;
    }

    //******************************************************************************************************************
    //* The launched mode and its polarisation across the beam's band ( PLASMA_PORT.md section 6, "The amplitude
    //* convention" ). e( Nt ) is the incoming mode at Nt that overlaps most with e( Nt0 ), power-normalised, its phase
    //* fixed by the 3D overlap with e( Nt0 ). e( Nt0 ) itself has its phase fixed by the polarisation reference p
    //* ( p.e0 real and positive, p real: SINUSOIDAL_SURFACE_CURRENT[ 0..2 ], value 3's polarisation vector ), and the
    //* whole is scaled by c = 1 / |e0_t|, so that E0 is the tangential field at the beam's centre on the port.
    //******************************************************************************************************************
    struct Launch
    {
        Face   f;
        CM3    eps;
        C2     Nt0;          // tangential index of the launched beam ( face basis )
        cd     nu0;          // its normal index
        int    which;        // index of the launched mode in M0.m
        double mode_ratio;   // min |nu_in - N0.n| / |nu_in,a - nu_in,b|; must be < MODE_MATCH_MAX
        C3     e0;           // power-normalised, phase-fixed launched E at Nt0 ( 3D, before the scale c )
        double c;            // 1 / |e0_t|
        double p_overlap;    // |p.e0| / ( |p| |e0| )
        Modes  M0;           // the modes at Nt0
    };

    // The launched mode's match ( PLASMA_PORT.md section 6, "Which mode": 0.1 of the gap between the two incoming modes' nu )
    const double MODE_MATCH_MAX = 0.1;
    // The launched mode must propagate into the domain: it carries power inwards
    // ( Sn = -1 after normalisation, which needs |Sn| > 1e-12 before it; an evanescent mode of a collisionless
    // plasma carries none ) and its normal index is mostly real, |Im nu| <= LAUNCH_DECAY_MAX |Re nu| ( a damped
    // plasma's propagating mode has |Im nu| / |Re nu| of order nu / omega; one past its cut-off has Re nu -> 0 ).
    const double LAUNCH_DECAY_MAX = 0.1;
    // ... and not at its cut-off, where the rule that tells incoming from outgoing degenerates. The limit is a safety
    // margin: the derivatives of the source ( step JAC_STEP in N_t ) reach across the cut-off only for |nu| < 0.005
    const double LAUNCH_NU_MIN = 0.02;

    inline Launch launch( const CM3& eps, const Face& f, const R3& N0, const R3& p )
    {
        Launch L;
        L.f = f; L.eps = eps;
        L.Nt0 = tang( f, c3( N0 ) );
        const double N0n = N0[ 0 ]*f.n[ 0 ] + N0[ 1 ]*f.n[ 1 ] + N0[ 2 ]*f.n[ 2 ];   // nu of the launched wave
        L.M0 = modes( eps, f, L.Nt0 );
        const Mode& a = L.M0.m[ L.M0.iin[ 0 ] ];
        const Mode& b = L.M0.m[ L.M0.iin[ 1 ] ];
        double da = std::abs( a.nu - N0n ), db = std::abs( b.nu - N0n ), gap = std::abs( a.nu - b.nu );
        L.which = ( da <= db ) ? L.M0.iin[ 0 ] : L.M0.iin[ 1 ];
        L.mode_ratio = ( gap > 0.0 ) ? std::min( da, db ) / gap : 1.0e300;
        if( !( L.mode_ratio < MODE_MATCH_MAX ) )
        {
            std::ostringstream s;
            s << "PlasmaPort: the launched index N0 matches neither incoming mode at the port ( N0.n = " << N0n
              << ", the incoming modes' nu = " << a.nu << ", " << b.nu << "; distance / gap = " << L.mode_ratio
              << " >= " << MODE_MATCH_MAX << " ). N0 must be the launched mode's own index vector ( K / K0 ).";
            throw std::runtime_error( s.str() );
        }
        L.nu0 = L.M0.m[ L.which ].nu;
        if( !( L.M0.m[ L.which ].Sn < -0.5 ) || !( std::abs( L.nu0.imag() ) <= LAUNCH_DECAY_MAX * std::abs( L.nu0.real() ) ) )
        {
            std::ostringstream s;
            s << "PlasmaPort: the launched mode does not propagate into the domain ( nu = " << L.nu0
              << ", normal power flux of the normalised mode " << L.M0.m[ L.which ].Sn << " ( -1 if it carries power "
              << "inwards ), |Im nu| / |Re nu| must be <= " << LAUNCH_DECAY_MAX << " ): it is evanescent, past its "
              << "cut-off at this tangential index. Launch a propagating mode.";
            throw std::runtime_error( s.str() );
        }
        if( !( std::abs( L.nu0 ) >= LAUNCH_NU_MIN ) )
        {
            std::ostringstream s;
            s << "PlasmaPort: the launched mode is at its cut-off on the port ( |nu| = " << std::abs( L.nu0 ) << " < "
              << LAUNCH_NU_MIN << " ). Put the port where the beam enters at a larger normal index.";
            throw std::runtime_error( s.str() );
        }
        C3 e = L.M0.m[ L.which ].E;
        cd pe = dot( p, e );
        double pn = std::sqrt( p[ 0 ]*p[ 0 ] + p[ 1 ]*p[ 1 ] + p[ 2 ]*p[ 2 ] );
        L.p_overlap = ( pn > 0.0 ) ? std::abs( pe ) / ( pn * norm( e ) ) : 0.0;
        if( !( L.p_overlap > 1.0e-3 ) )
        {
            throw std::runtime_error( "PlasmaPort: the phase reference p ( SINUSOIDAL_SURFACE_CURRENT[ 0..2 ] ) is zero "
                                      "or orthogonal to the launched mode's polarisation" );
        }
        cd ph = std::conj( pe ) / std::abs( pe );
        for( int i=0; i<3; i++ ) e[ i ] *= ph;
        L.e0 = e;
        L.c = 1.0 / norm( tang( f, e ) );
        return L;
    }

    // e( Nt ) in 3D ( before the scale c ); the modes at Nt in *Mout
    inline C3 ehat3( const Launch& L, const C2& Nt, Modes* Mout = 0 )
    {
        Modes M = modes( L.eps, L.f, Nt );
        int best = M.iin[ 0 ]; double bo = -1.0;
        for( int q=0; q<2; q++ )
        {
            const Mode& mi = M.m[ M.iin[ q ] ];
            double o = std::abs( vdot( L.e0, mi.E ) ) / norm( mi.E );
            if( o > bo ) { bo = o; best = M.iin[ q ]; }
        }
        C3 e = M.m[ best ].E;
        cd ov = vdot( L.e0, e );
        cd ph = std::conj( ov ) / std::abs( ov );
        for( int i=0; i<3; i++ ) e[ i ] *= ph;
        if( Mout ) *Mout = M;
        return e;
    }

    // e_t( Nt ) with the scale c: the injected tangential polarisation ( |e_t( Nt0 )| = 1 )
    inline C2 ehat_t( const Launch& L, const C2& Nt, Modes* Mout = 0 )
    {
        C2 e = tang( L.f, ehat3( L, Nt, Mout ) );
        e[ 0 ] *= L.c; e[ 1 ] *= L.c;
        return e;
    }

    //******************************************************************************************************************
    //* The 1/e half-widths of the beam's spectrum on the face, as two tangential index vectors. The field
    //* exp( ( i/2 ) x.Psi_t.x ) has the spectrum exp( -( i/2 ) k.Psi_t^-1.k ), of modulus exp( -( 1/2 ) k.M.k ) with
    //* M = -Im( Psi_t^-1 ): along an eigenvector of M ( eigenvalue m ) it is 1/e at k = ( 2/m )^1/2. At a waist
    //* ( Psi_t = 2i/W^2 ) this is 2/W; a curved beam's spectrum is wider, k = ( 2 |Psi|^2 / Im Psi )^1/2 in one dimension.
    //* False if Im Psi_t is not positive definite: the beam does not decay across the face.
    //******************************************************************************************************************
    inline bool band_edges( const CM2& Psit, double K0, C2 dN[ 2 ] )
    {
        double a = Psit[ 0 ][ 0 ].imag(), b = 0.5*( Psit[ 0 ][ 1 ] + Psit[ 1 ][ 0 ] ).imag(), c = Psit[ 1 ][ 1 ].imag();
        if( !( a > 0.0 && a*c - b*b > 0.0 ) ) return false;
        CM2 P = inv( Psit );
        a = -P[ 0 ][ 0 ].imag(); b = -0.5*( P[ 0 ][ 1 ] + P[ 1 ][ 0 ] ).imag(); c = -P[ 1 ][ 1 ].imag();
        double th = 0.5 * std::atan2( 2.0*b, a - c );                          // the principal axes of M
        for( int k=0; k<2; k++ )
        {
            double x = ( k == 0 ) ? std::cos( th ) : -std::sin( th ), y = ( k == 0 ) ? std::sin( th ) : std::cos( th );
            double m = a*x*x + 2.0*b*x*y + c*y*y;
            double w = std::sqrt( 2.0 / m ) / K0;
            dN[ k ][ 0 ] = w*x; dN[ k ][ 1 ] = w*y;
        }
        return true;
    }

    //******************************************************************************************************************
    //* The source of eq. ( 19 ), expanded to first order as a whole ( section 6 allows it ):
    //*   g( rho ) = -i K0 E0 A( rho ) [ S0 + sum_k dN_k G_k ],   S0 = ( Y_in( Nt0 ) + T ) e_t( Nt0 ),
    //*   G_k = J_Y[ k ] e_t( Nt0 ) + ( Y_in( Nt0 ) + T ) J_e[ k ],   dN = N_loc,t - Nt0 ( face basis, eq. 18 ).
    //* J_Y[ k ] = dY_in / dNt_k and J_e[ k ] = de_t / dNt_k by central differences of step h.
    //******************************************************************************************************************
    struct Source
    {
        CM2    Yin0;
        C2     e0t;           // e_t( Nt0 ), |e0t| = 1
        CM2    JY[ 2 ];
        C2     Je[ 2 ];
        C2     S0, G[ 2 ];
        double condYT;        // cond( Y_in( Nt0 ) + T )
    };

    const double JAC_STEP = 1.0e-5;

    inline Source source( const Launch& L, const CM2& T, double h = JAC_STEP )
    {
        Source S;
        S.Yin0 = L.M0.Yin;
        S.e0t  = ehat_t( L, L.Nt0 );
        for( int k=0; k<2; k++ )
        {
            C2 Np = L.Nt0, Nm = L.Nt0;
            Np[ k ] += h; Nm[ k ] -= h;
            Modes Mp, Mm;
            C2 ep = ehat_t( L, Np, &Mp ), em = ehat_t( L, Nm, &Mm );
            for( int a=0; a<2; a++ )
            {
                S.Je[ k ][ a ] = ( ep[ a ] - em[ a ] ) / ( 2.0*h );
                for( int b=0; b<2; b++ ) S.JY[ k ][ a ][ b ] = ( Mp.Yin[ a ][ b ] - Mm.Yin[ a ][ b ] ) / ( 2.0*h );
            }
        }
        CM2 YT = add( S.Yin0, T );
        S.condYT = cond( YT );
        S.S0 = mul( YT, S.e0t );
        for( int k=0; k<2; k++ )
        {
            C2 a = mul( S.JY[ k ], S.e0t ), b = mul( YT, S.Je[ k ] );
            S.G[ k ][ 0 ] = a[ 0 ] + b[ 0 ];
            S.G[ k ][ 1 ] = a[ 1 ] + b[ 1 ];
        }
        return S;
    }
}

#endif

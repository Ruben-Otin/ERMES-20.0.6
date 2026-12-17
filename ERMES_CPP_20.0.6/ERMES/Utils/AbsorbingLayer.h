
#ifndef ERMES_ABSORBING_LAYER_H
#define ERMES_ABSORBING_LAYER_H

//**********************************************************************************************************************
//* - Absorbing layers ( perfectly matched layers, PML ) for the edge elements in full-wave and cold plasma modes.
//*
//*   Read from the optional file <problem_name>-20.dat. Lines starting with // are comments and every other line is one
//*   plane layer:
//*
//*       x y z   nx ny nz   L   [ a b p ]
//*
//*   a point of the layer's inner face, the normal pointing into the layer ( any direction, any length ), the thickness
//*   in metres and, optionally, the stretch ( 4, 8, 2 by default ). Without the file there is no layer.
//*
//*   Inside the layer, at the fraction u = depth / L, lengths along the normal are stretched by the complex factor
//*
//*       s = 1 + ( a + j b ) u^p       ( waves exp( -j w t ), so b > 0 absorbs ).
//*
//*   With S = I + ( s - 1 ) n n^T, the product of these tensors where layers on perpendicular faces overlap, the element
//*   matrix uses eps Te and Tm / mu in place of eps and 1 / mu:
//*
//*       Te = det( S ) S^-1 S^-1 ,   Tm = S S / det( S ) .
//*
//*   The extra terms, with ( Tm - I ) and ( Te - I ), are added to the matrix of the element without layer. Both tensors
//*   are symmetric, so in full-wave mode the matrix stays symmetric. The layer keeps the eps, mu and sigma of the materials
//*   inside it, which must not change along the normal inside the layer: a change reflects. This is not checked.
//*
//*   E inside the layer is the field of the stretched problem, not the physical one, and H there is the curl of that E
//*   with the unstretched mu. A layer of thickness L ending on a perfect conductor reflects, in vacuum, a plane wave at
//*   the angle t to the normal with amplitude exp( -2 cos( t ) K0 L b / ( p + 1 ) ). The mesh adds its own error, which is
//*   not in that number and is the larger part for a strong, thin layer: with b = 32, L = a quarter of a wavelength and 12
//*   elements per wavelength, the formula gives 5e-11 at 45 degrees and the solution reflects 3.5e-3.
//*
//*   Keep J sources out of the layer: their current is not stretched. A J source element in a layer gives a warning,
//*   imported nodal currents do not.
//*
//*   Cold plasma mode. The permittivity tensor K of the plasma ( and eps I of an isotropic material ) becomes
//*   det( S ) S^-1 K S^-1, interpolated from the vertices as without the layer. K has an antisymmetric part, so the matrix
//*   is neither symmetric nor Hermitian: a Hermitian storage ( 1 or 2 ) is switched to full storage, with a warning.
//*   In an anisotropic medium a stretch can amplify instead of absorb ( a backward wave: the outgoing mode's phase
//*   velocity points out of the layer ). Before assembly ERMES runs a guard for each layer and each distinct tensor at
//*   the vertices of its elements: over the disk |N_t| <= band of the layer's face ( 41 radii x 72 directions ) it finds
//*   the four normal indices, labels them outgoing or incoming by limiting absorption ( K + j 1e-4 I ), and takes
//*   E_min, the smallest Im[ ( N_out - N_in ) ( 1 + ( a + j b ) / ( p + 1 ) ) ] over the pairs ( pairs closer than 1e-3,
//*   turning points, left out ). A pair's round trip multiplies it by exp( -K0 L E ). E_min is the minimum over these
//*   samples only, not over the disk, so neither the refusal nor the printed factor is a bound. ERMES stops if
//*   E_min < -1e-3, printing E_min,
//*   where it occurs and the tensor. It also prints N_mesh, the largest |N| of the roots, and warns where elements are
//*   longer across the layer than 1 / ( 12 N_mesh ) vacuum wavelengths. Near a turning point, where a mode runs along
//*   the face, E tends to zero: the layer barely absorbs those waves, and no stretch of this kind can.
//*   Two optional keyword lines in the file: 'band <N>' sets the band for the layers after it ( default 1, every
//*   direction a vacuum launcher reaches ), 'guard warn' turns the stop into a warning, for tests only ( 'guard refuse'
//*   turns it back ). The guard does not know the beam: it tests the whole disk. One collision frequency for the whole
//*   plasma means a graded collisional layer cannot be built.
//**********************************************************************************************************************

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "../../includes/vector.h"
#include "../../includes/matrix.h"
#include "PhysicalConstants.h"

namespace Kratos
{
    class AbsorbingLayer
    {
      public:

        typedef std::shared_ptr<AbsorbingLayer> Pointer;

        typedef std::complex<double> Complex;

        int NumberOfLayers() const { return (int) mLayers.size(); }

        //**************************************************************************************************************
        //* - Reads the layers. Returns an empty string, or the reason why the file cannot be used.
        //**************************************************************************************************************
        std::string Read( std::istream& rFile )
        {
            std::string line;

            for( int LineNumber=1; std::getline( rFile, line ); LineNumber++ )
            {
                std::istringstream Words( line );

                std::vector<double> Values;

                std::string Word, Error;

                // Keyword lines ( cold plasma mode ): band <N>, guard warn | refuse
                {
                    std::istringstream First( line );

                    std::string Key;

                    First >> Key;

                    if( ( Key == "band" ) || ( Key == "guard" ) )
                    {
                        Error = Keyword( Key, First );

                        if( !Error.empty() ) return "line " + std::to_string( LineNumber ) + ": " + Error;

                        continue;
                    }
                }

                while( Error.empty() && ( Words >> Word ) )
                {
                    if( Word.compare( 0, 2, "//" ) == 0 ) break;

                    char* End = 0;

                    double Value = std::strtod( Word.c_str(), &End );

                    if( ( *End != '\0' ) || !std::isfinite( Value ) ) Error = "'" + Word + "' is not a number";

                    Values.push_back( Value );
                }

                if( Error.empty() && Values.empty() ) continue;

                if( Error.empty() ) Error = Add( Values, LineNumber );

                if( !Error.empty() ) return "line " + std::to_string( LineNumber ) + ": " + Error;
            }

            return "";
        }

        //**************************************************************************************************************
        //* - Is any part of the tetrahedron in a layer?
        //**************************************************************************************************************
        bool Touches( const double V[ 4 ][ 3 ] ) const
        {
            for( size_t l=0; l<mLayers.size(); l++ )
            {
                for( int i=0; i<4; i++ )
                {
                    if( Depth( mLayers[ l ], V[ i ] ) > Tolerance( mLayers[ l ] ) ) return true;
                }
            }

            return false;
        }

        bool Contains( const double P[ 3 ] ) const
        {
            for( size_t l=0; l<mLayers.size(); l++ )
            {
                if( Depth( mLayers[ l ], P ) > Tolerance( mLayers[ l ] ) ) return true;
            }

            return false;
        }

        //**************************************************************************************************************
        //* - Tensors Te and Tm at a point.
        //**************************************************************************************************************
        void Tensors( const double P[ 3 ], Complex Te[ 3 ][ 3 ], Complex Tm[ 3 ][ 3 ] ) const
        {
            // S = I + sum_l ( s_l - 1 ) n_l n_l^T : the normals of layers that overlap are perpendicular
            Complex Det( 1.0, 0.0 );

            std::vector<Complex> s( mLayers.size(), Complex( 1.0, 0.0 ) );

            for( size_t l=0; l<mLayers.size(); l++ )
            {
                double d = Depth( mLayers[ l ], P );

                if( d > 0.0 ) s[ l ] += Complex( mLayers[ l ].a, mLayers[ l ].b ) * std::pow( d / mLayers[ l ].L, mLayers[ l ].p );

                Det *= s[ l ];
            }

            for( int i=0; i<3; i++ )
            {
                for( int j=0; j<3; j++ )
                {
                    Complex InvSS( ( i == j ) ? 1.0 : 0.0, 0.0 );
                    Complex    SS( ( i == j ) ? 1.0 : 0.0, 0.0 );

                    for( size_t l=0; l<mLayers.size(); l++ )
                    {
                        double nn = mLayers[ l ].n[ i ] * mLayers[ l ].n[ j ];

                        InvSS += ( 1.0 / ( s[ l ] * s[ l ] ) - 1.0 ) * nn;
                        SS    += ( s[ l ] * s[ l ]           - 1.0 ) * nn;
                    }

                    Te[ i ][ j ] = Det * InvSS;
                    Tm[ i ][ j ] = SS  / Det;
                }
            }
        }

        //**************************************************************************************************************
        //* - Adds to the matrix of an edge element
        //*
        //*       cMuInv * Int curl( Ni ).( Tm - I ).curl( Nj )  -  w2cEps * Int Ni.( Te - I ).Nj
        //*
        //*   N[ c ][ i ][ gp ] and Curl[ c ][ i ][ gp ] are the component c of the base function i and of its curl at the
        //*   integration point gp, L[ v ][ gp ] the linear functions of the four vertices V, and W the weights times detJ.
        //**************************************************************************************************************
        void Add_To_Edge_Matrix( Matrix<Complex>& rMatrix, int numBases, const double V[ 4 ][ 3 ], Matrix<double>& L, Vector<double>& W,
                                 Matrix<double>* N[ 3 ], Matrix<double>* Curl[ 3 ], Complex cMuInv, Complex w2cEps ) const
        {
            int numPoints = W.size();

            for( int gp=0; gp<numPoints; gp++ )
            {
                double P[ 3 ] = { 0.0, 0.0, 0.0 };

                for( int v=0; v<4; v++ )
                {
                    for( int c=0; c<3; c++ ) P[ c ] += L[ v ][ gp ] * V[ v ][ c ];
                }

                if( !Contains( P ) ) continue;

                Complex Te[ 3 ][ 3 ], Tm[ 3 ][ 3 ];

                Tensors( P, Te, Tm );

                for( int c=0; c<3; c++ )
                {
                    Te[ c ][ c ] -= 1.0;
                    Tm[ c ][ c ] -= 1.0;
                }

                for( int j=0; j<numBases; j++ )
                {
                    Complex TeN[ 3 ], TmC[ 3 ];

                    for( int r=0; r<3; r++ )
                    {
                        TeN[ r ] = Complex( 0.0, 0.0 );
                        TmC[ r ] = Complex( 0.0, 0.0 );

                        for( int c=0; c<3; c++ )
                        {
                            TeN[ r ] += Te[ r ][ c ] * (*N   [ c ])[ j ][ gp ];
                            TmC[ r ] += Tm[ r ][ c ] * (*Curl[ c ])[ j ][ gp ];
                        }
                    }

                    for( int i=0; i<=j; i++ )
                    {
                        Complex CurlCurl( 0.0, 0.0 ), NiNj( 0.0, 0.0 );

                        for( int r=0; r<3; r++ )
                        {
                            CurlCurl += (*Curl[ r ])[ i ][ gp ] * TmC[ r ];
                            NiNj     += (*N   [ r ])[ i ][ gp ] * TeN[ r ];
                        }

                        Complex Term = W[ gp ] * ( cMuInv * CurlCurl - w2cEps * NiNj );

                        rMatrix[ i ][ j ] += Term;

                        if( i != j ) rMatrix[ j ][ i ] += Term;
                    }
                }
            }
        }

        //**************************************************************************************************************
        //* - Cold plasma mode: adds to the matrix of an edge element
        //*
        //*       cMuInv * Int curl( Ni ).( Tm - I ).curl( Nj )  -  w2 * Int Ni.( det( S ) S^-1 K S^-1 - K ).Nj
        //*
        //*   K: the absolute permittivity tensor, linear in the element from its values Kv at the four vertices, as the
        //*   element without layer takes it. The terms are neither symmetric nor Hermitian: every entry is computed.
        //**************************************************************************************************************
        void Add_To_Edge_Matrix_Plasma( Matrix<Complex>& rMatrix, int numBases, const double V[ 4 ][ 3 ], Matrix<double>& L, Vector<double>& W,
                                        Matrix<double>* N[ 3 ], Matrix<double>* Curl[ 3 ], Complex cMuInv, double w2, const Complex Kv[ 4 ][ 3 ][ 3 ] ) const
        {
            int numPoints = W.size();

            for( int gp=0; gp<numPoints; gp++ )
            {
                double P[ 3 ] = { 0.0, 0.0, 0.0 };

                for( int v=0; v<4; v++ )
                {
                    for( int c=0; c<3; c++ ) P[ c ] += L[ v ][ gp ] * V[ v ][ c ];
                }

                if( !Contains( P ) ) continue;

                Complex K[ 3 ][ 3 ], SInv[ 3 ][ 3 ], Tm[ 3 ][ 3 ], Det;

                for( int r=0; r<3; r++ )
                {
                    for( int c=0; c<3; c++ )
                    {
                        K[ r ][ c ] = Complex( 0.0, 0.0 );

                        for( int v=0; v<4; v++ ) K[ r ][ c ] += L[ v ][ gp ] * Kv[ v ][ r ][ c ];
                    }
                }

                Stretch( P, SInv, Tm, Det );

                // Te = det( S ) S^-1 K S^-1 - K
                Complex Te[ 3 ][ 3 ];

                for( int r=0; r<3; r++ )
                {
                    for( int c=0; c<3; c++ )
                    {
                        Complex Sum( 0.0, 0.0 );

                        for( int k=0; k<3; k++ )
                        {
                            for( int m=0; m<3; m++ ) Sum += SInv[ r ][ k ] * K[ k ][ m ] * SInv[ m ][ c ];
                        }

                        Te[ r ][ c ] = Det * Sum - K[ r ][ c ];
                    }

                    Tm[ r ][ r ] -= 1.0;
                }

                for( int j=0; j<numBases; j++ )
                {
                    Complex TeN[ 3 ], TmC[ 3 ];

                    for( int r=0; r<3; r++ )
                    {
                        TeN[ r ] = Complex( 0.0, 0.0 );
                        TmC[ r ] = Complex( 0.0, 0.0 );

                        for( int c=0; c<3; c++ )
                        {
                            TeN[ r ] += Te[ r ][ c ] * (*N   [ c ])[ j ][ gp ];
                            TmC[ r ] += Tm[ r ][ c ] * (*Curl[ c ])[ j ][ gp ];
                        }
                    }

                    for( int i=0; i<numBases; i++ )
                    {
                        Complex CurlCurl( 0.0, 0.0 ), NiNj( 0.0, 0.0 );

                        for( int r=0; r<3; r++ )
                        {
                            CurlCurl += (*Curl[ r ])[ i ][ gp ] * TmC[ r ];
                            NiNj     += (*N   [ r ])[ i ][ gp ] * TeN[ r ];
                        }

                        rMatrix[ i ][ j ] += W[ gp ] * ( cMuInv * CurlCurl - w2 * NiNj );
                    }
                }
            }
        }

        //**************************************************************************************************************
        //* - Cold plasma mode: checks an element before the matrix is built ( depths, and the guard below for the relative
        //*   permittivity tensors Kr at its four vertices ), and keeps what Report needs. K0: the vacuum wavenumber.
        //**************************************************************************************************************
        std::string Check_Element_Plasma( const double V[ 4 ][ 3 ], const Complex Kr[ 4 ][ 3 ][ 3 ], double K0 )
        {
            for( size_t l=0; l<mLayers.size(); l++ )
            {
                Layer& rLayer = mLayers[ l ];

                double dMin = Depth( rLayer, V[ 0 ] );
                double dMax = dMin;

                for( int i=1; i<4; i++ )
                {
                    dMin = (std::min)( dMin, Depth( rLayer, V[ i ] ) );
                    dMax = (std::max)( dMax, Depth( rLayer, V[ i ] ) );
                }

                if( dMax <= Tolerance( rLayer ) ) continue;

                if( dMax > rLayer.L + Tolerance( rLayer ) )
                {
                    std::ostringstream Error;

                    Error << "the mesh goes beyond the end of " << Name( rLayer ) << " ( a node at the depth " << dMax
                          << " m, thickness " << rLayer.L << " m )";

                    return Error.str();
                }

                rLayer.numElements++;

                rLayer.MeshDepth = (std::max)( rLayer.MeshDepth, dMax );

                // Length across the layer in vacuum wavelengths ( Report multiplies it by N_mesh )
                rLayer.ElementLength0 = (std::max)( rLayer.ElementLength0, ( dMax - dMin ) * K0 / ( 2.0 * PhysConst::Pi ) );

                for( int v=0; v<4; v++ ) Guard( rLayer, Kr[ v ] );
            }

            return "";
        }

        //**************************************************************************************************************
        //* - Checks an element before the matrix is built, and keeps what Report needs. Returns an empty string, or the
        //*   reason to stop. EpsR and MuR are the real parts of the relative eps ( Im sigma included ) and mu. In a frequency
        //*   sweep LowestEpsR is the lower value of EpsR at the two ends, and EpsR and the angular Frequency are the last
        //*   point's, where the wavelength is shortest.
        //**************************************************************************************************************
        std::string Check_Element( const double V[ 4 ][ 3 ], double LowestEpsR, double EpsR, double MuR, double Frequency )
        {
            for( size_t l=0; l<mLayers.size(); l++ )
            {
                Layer& rLayer = mLayers[ l ];

                double dMin = Depth( rLayer, V[ 0 ] );
                double dMax = dMin;

                for( int i=1; i<4; i++ )
                {
                    dMin = (std::min)( dMin, Depth( rLayer, V[ i ] ) );
                    dMax = (std::max)( dMax, Depth( rLayer, V[ i ] ) );
                }

                if( dMax <= Tolerance( rLayer ) ) continue;

                std::ostringstream Error;

                if( dMax > rLayer.L + Tolerance( rLayer ) )
                {
                    Error << "the mesh goes beyond the end of " << Name( rLayer ) << " ( a node at the depth " << dMax
                          << " m, thickness " << rLayer.L << " m )";
                }
                else if( !( MuR > 0.0 ) || ( LowestEpsR < 0.0 ) )
                {
                    Error << "a material in " << Name( rLayer ) << " has Re( mu ) <= 0 or Re( eps ) < 0 ( relative mu " << MuR
                          << ", relative eps " << LowestEpsR << " )";
                }

                if( !Error.str().empty() ) return Error.str();

                rLayer.numElements++;

                rLayer.MeshDepth = (std::max)( rLayer.MeshDepth, dMax );

                // Length across the layer over the wavelength in the element's material
                double Length = ( dMax - dMin ) * Frequency * std::sqrt( EpsR * MuR * PhysConst::Eps0 * PhysConst::Mu0 ) / ( 2.0 * PhysConst::Pi );

                rLayer.ElementLength = (std::max)( rLayer.ElementLength, Length );
            }

            return "";
        }

        //**************************************************************************************************************
        //* - Prints the layers and the warnings, after Check_Element has seen every element. Returns the reason to stop.
        //*   Frequency: the lowest angular frequency, where the layer reflects most.
        //**************************************************************************************************************
        std::string Report( double Frequency ) const
        {
            for( size_t l=0; l<mLayers.size(); l++ )
            {
                const Layer& rLayer = mLayers[ l ];

                if( rLayer.numElements == 0 ) return Name( rLayer ) + " has no element in it";

                std::cout << "Absorbing layer " << l + 1 << ": normal ( " << rLayer.n[ 0 ] << ", " << rLayer.n[ 1 ] << ", " << rLayer.n[ 2 ]
                          << " ), thickness " << rLayer.L << " m, stretch a = " << rLayer.a << ", b = " << rLayer.b << ", p = " << rLayer.p
                          << ", " << rLayer.numElements << " elements." << std::endl;

                std::cout << "  Reflection of the layer in vacuum, without the mesh's error ( the larger part for a strong, thin layer ):";

                const double Angles[ 4 ] = { 0.0, 45.0, 60.0, 75.0 };

                double K0L = Frequency * std::sqrt( PhysConst::Eps0 * PhysConst::Mu0 ) * rLayer.L;

                for( int i=0; i<4; i++ )
                {
                    double Cos = std::cos( Angles[ i ] * PhysConst::Pi / 180.0 );

                    std::cout << ( i ? ", " : " " ) << std::exp( - 2.0 * Cos * K0L * rLayer.b / ( rLayer.p + 1.0 ) ) << " at " << Angles[ i ] << " deg";
                }

                std::cout << "." << std::endl;

                if( rLayer.MeshDepth < rLayer.L - Tolerance( rLayer ) )
                {
                    std::cout << "WARNING: the mesh ends before " << Name( rLayer ) << " does ( at the depth " << rLayer.MeshDepth
                              << " m ): the layer absorbs less than the reflection above says." << std::endl;
                }

                if( rLayer.ElementLength > ( 1.0 + 1.0e-3 ) / 12.0 )
                {
                    std::cout << "WARNING: elements in " << Name( rLayer ) << " are up to 1/" << 1.0 / rLayer.ElementLength
                              << " of a wavelength long across it: 1/12 or less is advised." << std::endl;
                }

                // Cold plasma mode: the guard
                if( rLayer.numTensors > 0 )
                {
                    const GuardResult& G = rLayer.Worst;

                    std::cout << "  Guard: " << rLayer.numTensors << " permittivity tensor(s) in the layer, tangential index |N_t| <= " << rLayer.NBand
                              << " ( " << rLayer.numSkipped << " samples left out: degenerate or unlabelled roots )." << std::endl;

                    std::cout << "  Smallest round-trip exponent over the guard's samples, E_min = " << G.EMin;

                    if( G.EMin < 1.0e300 )
                    {
                        std::cout << " ( pair " << G.Kind << ", N_t = ( " << G.Nt[ 0 ] << ", " << G.Nt[ 1 ] << ", " << G.Nt[ 2 ] << " ), N_out = " << G.NOut
                                  << ", N_in = " << G.NIn << " ): a sampled minimum, not a bound; at that sample the layer returns exp( -K0 L E_min ) = " << std::exp( -K0L * G.EMin ) << " of the mode pair";
                    }

                    std::cout << "." << std::endl;

                    std::cout << "  N_mesh = " << rLayer.NMesh << ": elements in and next to the layer should be at most " << 1.0 / ( 12.0 * rLayer.NMesh )
                              << " vacuum wavelengths long across it." << std::endl;

                    if( rLayer.ElementLength0 * rLayer.NMesh > ( 1.0 + 1.0e-3 ) / 12.0 )
                    {
                        std::cout << "WARNING: elements in " << Name( rLayer ) << " are up to " << rLayer.ElementLength0
                                  << " vacuum wavelengths long across it, more than 1/( 12 N_mesh )." << std::endl;
                    }

                    if( G.EMin < -1.0e-3 )
                    {
                        std::ostringstream Msg;

                        Msg << Name( rLayer ) << " amplifies a pair of modes of the plasma in it ( E_min = " << G.EMin << ", pair " << G.Kind
                            << ", N_out = " << G.NOut << ", N_in = " << G.NIn << ", relative tensor K = " << G.Tensor
                            << " ): no stretch of this kind absorbs every outgoing wave there. Move the layer into a medium where it absorbs";

                        if( !mGuardWarn ) return Msg.str();

                        std::cout << "WARNING ( guard warn ): " << Msg.str() << "." << std::endl;
                    }
                }
            }

            std::cout << std::endl;

            return "";
        }

        //**************************************************************************************************************
        //* - Warns, once, about a port or another Robin face with any part inside a layer.
        //**************************************************************************************************************
        void Check_Face( const double V[ 3 ][ 3 ] )
        {
            for( int i=0; i<3; i++ )
            {
                if( mFaceWarned || !Contains( V[ i ] ) ) continue;

                mFaceWarned = true;

                std::cout << "WARNING: a port, far-field or other Robin face lies wholly or partly inside an absorbing layer ( vertex " << V[ i ][ 0 ]
                          << ", " << V[ i ][ 1 ] << ", " << V[ i ][ 2 ] << " ): its boundary condition does not include the layer's stretch." << std::endl;
            }
        }

        //**************************************************************************************************************
        //* - Warns, once, about a J source element with any part inside a layer.
        //**************************************************************************************************************
        void Check_Source( const double V[ 4 ][ 3 ] )
        {
            if( mSourceWarned || !Touches( V ) ) return;

            mSourceWarned = true;

            std::cout << "WARNING: a J source element lies wholly or partly inside an absorbing layer ( vertex " << V[ 0 ][ 0 ] << ", " << V[ 0 ][ 1 ]
                      << ", " << V[ 0 ][ 2 ] << " ): its current does not include the layer's stretch." << std::endl;
        }

      private:

        struct GuardResult
        {
            double      EMin = 1.0e300;
            double      Nt[ 3 ] = { 0.0, 0.0, 0.0 };
            Complex     NOut, NIn;
            std::string Kind, Tensor;
        };

        struct Layer
        {
            double Point[ 3 ];
            double n[ 3 ];

            double L, a, b, p;

            int LineNumber;

            // Seen by Check_Element
            long   numElements;
            double MeshDepth;
            double ElementLength;   // in wavelengths

            // Cold plasma mode ( Check_Element_Plasma and Guard )
            double NBand;            // the guard's disk |N_t| <= NBand
            double ElementLength0;   // in vacuum wavelengths
            double NMesh;
            long   numTensors;
            long   numSkipped;

            GuardResult Worst;

            std::vector< std::vector<Complex> > Tested;   // the tensors already tested, 9 entries each
        };

        std::vector<Layer> mLayers;

        bool mFaceWarned   = false;
        bool mSourceWarned = false;

        double mNBand     = 1.0;     // set by "band <N>" for the layers after it
        bool   mGuardWarn = false;   // "guard warn": a failed guard warns instead of stopping ( for tests )

        std::string Keyword( const std::string& Key, std::istream& rRest )
        {
            std::string Word;

            std::vector<std::string> Words;

            while( rRest >> Word )
            {
                if( Word.compare( 0, 2, "//" ) == 0 ) break;

                Words.push_back( Word );
            }

            if( Key == "guard" )
            {
                if( ( Words.size() == 1 ) && ( Words[ 0 ] == "warn"   ) ){ mGuardWarn = true ; return ""; }
                if( ( Words.size() == 1 ) && ( Words[ 0 ] == "refuse" ) ){ mGuardWarn = false; return ""; }

                return "'guard' takes one word, warn or refuse";
            }

            // band <N>
            if( Words.size() != 1 ) return "'band' takes one number, the largest tangential index |N_t| the guard tests";

            char* End = 0;

            double Value = std::strtod( Words[ 0 ].c_str(), &End );

            if( ( *End != '\0' ) || !std::isfinite( Value ) || ( Value < 0.0 ) ) return "'" + Words[ 0 ] + "' is not a number >= 0 for 'band'";

            mNBand = Value;

            return "";
        }

        //**************************************************************************************************************
        //* - S^-1 = I + sum_l ( 1 / s_l - 1 ) n_l n_l^T, Tm = S S / det( S ) and det( S ) at a point.
        //**************************************************************************************************************
        void Stretch( const double P[ 3 ], Complex SInv[ 3 ][ 3 ], Complex Tm[ 3 ][ 3 ], Complex& Det ) const
        {
            Det = Complex( 1.0, 0.0 );

            std::vector<Complex> s( mLayers.size(), Complex( 1.0, 0.0 ) );

            for( size_t l=0; l<mLayers.size(); l++ )
            {
                double d = Depth( mLayers[ l ], P );

                if( d > 0.0 ) s[ l ] += Complex( mLayers[ l ].a, mLayers[ l ].b ) * std::pow( d / mLayers[ l ].L, mLayers[ l ].p );

                Det *= s[ l ];
            }

            for( int i=0; i<3; i++ )
            {
                for( int j=0; j<3; j++ )
                {
                    SInv[ i ][ j ] = Complex( ( i == j ) ? 1.0 : 0.0, 0.0 );
                    Tm  [ i ][ j ] = Complex( ( i == j ) ? 1.0 : 0.0, 0.0 );

                    for( size_t l=0; l<mLayers.size(); l++ )
                    {
                        double nn = mLayers[ l ].n[ i ] * mLayers[ l ].n[ j ];

                        SInv[ i ][ j ] += ( 1.0 / s[ l ] - 1.0 ) * nn;
                        Tm  [ i ][ j ] += ( s[ l ] * s[ l ] - 1.0 ) * nn;
                    }

                    Tm[ i ][ j ] /= Det;
                }
            }
        }

        //**************************************************************************************************************
        //* - The guard. In a uniform medium the layer returns an outgoing mode
        //*   ( normal index N_out ) as an incoming one ( N_in ) with the factor exp( -K0 L E ), E = Im[ ( N_out - N_in )
        //*   ( 1 + ( a + j b ) / ( p + 1 ) ) ], so it absorbs only if E > 0 for every pair, evanescent ones included. The
        //*   four roots of the normal index are found over the disk |N_t| <= NBand of the face; outgoing and incoming are
        //*   told apart by limiting absorption ( K + j 1e-4 I ). Pairs closer than 1e-3 ( turning points ) are left out.
        //**************************************************************************************************************
        static Complex Det3( const Complex M[ 3 ][ 3 ] )
        {
            return M[ 0 ][ 0 ] * ( M[ 1 ][ 1 ] * M[ 2 ][ 2 ] - M[ 1 ][ 2 ] * M[ 2 ][ 1 ] )
                 - M[ 0 ][ 1 ] * ( M[ 1 ][ 0 ] * M[ 2 ][ 2 ] - M[ 1 ][ 2 ] * M[ 2 ][ 0 ] )
                 + M[ 0 ][ 2 ] * ( M[ 1 ][ 0 ] * M[ 2 ][ 1 ] - M[ 1 ][ 1 ] * M[ 2 ][ 0 ] );
        }

        // The four roots nu of det( N N^T - ( N.N ) I + K ) = 0, N = Nt + nu n. False if the quartic degenerates
        static bool Normal_Roots( const double Nt[ 3 ], const double n[ 3 ], const Complex K[ 3 ][ 3 ], Complex Roots[ 4 ] )
        {
            // The quartic, fitted exactly through five samples
            double  x[ 5 ];
            Complex A[ 5 ][ 6 ];

            for( int k=0; k<5; k++ )
            {
                x[ k ] = 1.3 * ( k - 2 ) + 0.1;

                double N[ 3 ];

                for( int c=0; c<3; c++ ) N[ c ] = Nt[ c ] + x[ k ] * n[ c ];

                double NN = N[ 0 ]*N[ 0 ] + N[ 1 ]*N[ 1 ] + N[ 2 ]*N[ 2 ];

                Complex M[ 3 ][ 3 ];

                for( int r=0; r<3; r++ )
                {
                    for( int c=0; c<3; c++ ) M[ r ][ c ] = N[ r ] * N[ c ] - ( ( r == c ) ? NN : 0.0 ) + K[ r ][ c ];
                }

                // Row k: c0 + c1 x + ... + c4 x^4 = det
                for( int p=0; p<5; p++ ) A[ k ][ p ] = Complex( std::pow( x[ k ], p ), 0.0 );

                A[ k ][ 5 ] = Det3( M );
            }

            // Gaussian elimination with partial pivoting
            for( int c=0; c<5; c++ )
            {
                int Piv = c;

                for( int r=c+1; r<5; r++ ) if( std::abs( A[ r ][ c ] ) > std::abs( A[ Piv ][ c ] ) ) Piv = r;

                for( int k=0; k<6; k++ ) std::swap( A[ c ][ k ], A[ Piv ][ k ] );

                for( int r=c+1; r<5; r++ )
                {
                    Complex f = A[ r ][ c ] / A[ c ][ c ];

                    for( int k=c; k<6; k++ ) A[ r ][ k ] -= f * A[ c ][ k ];
                }
            }

            Complex Coef[ 5 ];

            for( int r=4; r>=0; r-- )
            {
                Complex Sum = A[ r ][ 5 ];

                for( int k=r+1; k<5; k++ ) Sum -= A[ r ][ k ] * Coef[ k ];

                Coef[ r ] = Sum / A[ r ][ r ];
            }

            double CMax = 0.0;

            for( int p=0; p<5; p++ ) CMax = (std::max)( CMax, std::abs( Coef[ p ] ) );

            if( !( std::abs( Coef[ 4 ] ) > 1.0e-12 * CMax ) ) return false;

            // Aberth's iteration on the monic quartic, then two Newton steps
            Complex a[ 5 ];

            for( int p=0; p<5; p++ ) a[ p ] = Coef[ p ] / Coef[ 4 ];

            double Bound = 0.0;

            for( int p=0; p<4; p++ ) Bound = (std::max)( Bound, std::abs( a[ p ] ) );

            Bound = 1.0 + Bound;

            for( int k=0; k<4; k++ ) Roots[ k ] = std::polar( 0.5 * Bound, 0.4 + 2.0 * PhysConst::Pi * k / 4.0 );

            auto Poly = [ & ]( Complex z, Complex& dP ) -> Complex
            {
                Complex P = a[ 4 ];

                dP = Complex( 0.0, 0.0 );

                for( int p=3; p>=0; p-- ){ dP = dP * z + P; P = P * z + a[ p ]; }

                return P;
            };

            for( int It=0; It<500; It++ )
            {
                double Change = 0.0;

                for( int k=0; k<4; k++ )
                {
                    Complex dP, P = Poly( Roots[ k ], dP );

                    if( P == Complex( 0.0, 0.0 ) ) continue;

                    Complex Ratio = P / dP, Sum( 0.0, 0.0 );

                    for( int m=0; m<4; m++ ) if( m != k ) Sum += 1.0 / ( Roots[ k ] - Roots[ m ] );

                    Complex Step = Ratio / ( 1.0 - Ratio * Sum );

                    Roots[ k ] -= Step;

                    Change = (std::max)( Change, std::abs( Step ) );
                }

                if( Change < 1.0e-15 * Bound ) break;
            }

            for( int k=0; k<4; k++ )
            {
                for( int It=0; It<2; It++ )
                {
                    Complex dP, P = Poly( Roots[ k ], dP );

                    if( std::abs( dP ) > 0.0 ) Roots[ k ] -= P / dP;
                }
            }

            return true;
        }

        void Guard( Layer& rLayer, const Complex Kr[ 3 ][ 3 ] )
        {
            // Each tensor once
            double KMax = 0.0;

            for( int r=0; r<3; r++ ) for( int c=0; c<3; c++ ) KMax = (std::max)( KMax, std::abs( Kr[ r ][ c ] ) );

            for( size_t t=0; t<rLayer.Tested.size(); t++ )
            {
                double Dev = 0.0;

                for( int r=0; r<3; r++ ) for( int c=0; c<3; c++ ) Dev = (std::max)( Dev, std::abs( Kr[ r ][ c ] - rLayer.Tested[ t ][ 3*r + c ] ) );

                if( Dev <= 1.0e-9 * KMax ) return;
            }

            std::vector<Complex> Entries( 9 );

            for( int r=0; r<3; r++ ) for( int c=0; c<3; c++ ) Entries[ 3*r + c ] = Kr[ r ][ c ];

            rLayer.Tested.push_back( Entries );

            rLayer.numTensors++;

            // Two unit vectors in the face
            const double* n = rLayer.n;

            double Ref[ 3 ] = { 1.0, 0.0, 0.0 };

            if( std::fabs( n[ 0 ] ) > 0.9 ){ Ref[ 0 ] = 0.0; Ref[ 1 ] = 1.0; }

            double t1[ 3 ] = { Ref[ 1 ]*n[ 2 ] - Ref[ 2 ]*n[ 1 ], Ref[ 2 ]*n[ 0 ] - Ref[ 0 ]*n[ 2 ], Ref[ 0 ]*n[ 1 ] - Ref[ 1 ]*n[ 0 ] };

            double Norm1 = std::sqrt( t1[ 0 ]*t1[ 0 ] + t1[ 1 ]*t1[ 1 ] + t1[ 2 ]*t1[ 2 ] );

            for( int c=0; c<3; c++ ) t1[ c ] /= Norm1;

            double t2[ 3 ] = { n[ 1 ]*t1[ 2 ] - n[ 2 ]*t1[ 1 ], n[ 2 ]*t1[ 0 ] - n[ 0 ]*t1[ 2 ], n[ 0 ]*t1[ 1 ] - n[ 1 ]*t1[ 0 ] };

            Complex KLoss[ 3 ][ 3 ];

            for( int r=0; r<3; r++ ) for( int c=0; c<3; c++ ) KLoss[ r ][ c ] = Kr[ r ][ c ] + Complex( 0.0, ( r == c ) ? 1.0e-4 : 0.0 );

            Complex f = 1.0 + Complex( rLayer.a, rLayer.b ) / ( rLayer.p + 1.0 );

            const int numRadii = 41, numAngles = 72;

            for( int ir=0; ir<numRadii; ir++ )
            {
                double Radius = rLayer.NBand * ir / ( numRadii - 1.0 );

                for( int ia=0; ia<( ( ir == 0 ) ? 1 : numAngles ); ia++ )
                {
                    double Phi = 2.0 * PhysConst::Pi * ia / numAngles;

                    double Nt[ 3 ];

                    for( int c=0; c<3; c++ ) Nt[ c ] = Radius * ( std::cos( Phi ) * t1[ c ] + std::sin( Phi ) * t2[ c ] );

                    Complex R0[ 4 ], R1[ 4 ];

                    if( !Normal_Roots( Nt, n, Kr, R0 ) || !Normal_Roots( Nt, n, KLoss, R1 ) ){ rLayer.numSkipped++; continue; }

                    // Labels by limiting absorption: the lossy root nearest each lossless one
                    Complex Out[ 4 ], In[ 4 ];

                    int numOut = 0, numIn = 0;

                    bool Used[ 4 ] = { false, false, false, false };

                    for( int k=0; k<4; k++ )
                    {
                        int Best = -1;

                        for( int m=0; m<4; m++ )
                        {
                            if( !Used[ m ] && ( ( Best < 0 ) || ( std::abs( R1[ m ] - R0[ k ] ) < std::abs( R1[ Best ] - R0[ k ] ) ) ) ) Best = m;
                        }

                        Used[ Best ] = true;

                        bool IsOut = ( std::fabs( R0[ k ].imag() ) > 1.0e-6 ) ? ( R0[ k ].imag() > 0.0 ) : ( R1[ Best ].imag() > 0.0 );

                        if( IsOut ){ if( numOut < 4 ) Out[ numOut ] = R0[ k ]; numOut++; }
                        else       { if( numIn  < 4 ) In [ numIn  ] = R0[ k ]; numIn++;  }
                    }

                    if( ( numOut != 2 ) || ( numIn != 2 ) ){ rLayer.numSkipped++; continue; }

                    for( int k=0; k<4; k++ ) rLayer.NMesh = (std::max)( rLayer.NMesh, std::abs( R0[ k ] ) );

                    for( int o=0; o<2; o++ )
                    {
                        for( int i=0; i<2; i++ )
                        {
                            if( std::abs( Out[ o ] - In[ i ] ) < 1.0e-3 ) continue;

                            double E = ( ( Out[ o ] - In[ i ] ) * f ).imag();

                            if( E < rLayer.Worst.EMin )
                            {
                                GuardResult& G = rLayer.Worst;

                                G.EMin = E;
                                G.NOut = Out[ o ];
                                G.NIn  = In [ i ];

                                for( int c=0; c<3; c++ ) G.Nt[ c ] = Nt[ c ];

                                G.Kind = std::string( ( std::fabs( Out[ o ].imag() ) <= 1.0e-6 ) ? "p" : "e" ) + ">" + ( ( std::fabs( In[ i ].imag() ) <= 1.0e-6 ) ? "p" : "e" );

                                std::ostringstream T;

                                T << "[";

                                for( int r=0; r<3; r++ ) for( int c=0; c<3; c++ ) T << ( ( r || c ) ? ", " : " " ) << Kr[ r ][ c ];

                                T << " ]";

                                G.Tensor = T.str();
                            }
                        }
                    }
                }
            }
        }

        static double Depth( const Layer& rLayer, const double P[ 3 ] )
        {
            return ( P[ 0 ] - rLayer.Point[ 0 ] ) * rLayer.n[ 0 ] + ( P[ 1 ] - rLayer.Point[ 1 ] ) * rLayer.n[ 1 ] + ( P[ 2 ] - rLayer.Point[ 2 ] ) * rLayer.n[ 2 ];
        }

        // Rounding of the coordinates in the input files
        static double Tolerance( const Layer& rLayer ){ return 1.0e-5 * rLayer.L; }

        static std::string Name( const Layer& rLayer )
        {
            return "the absorbing layer of line " + std::to_string( rLayer.LineNumber );
        }

        std::string Add( const std::vector<double>& Values, int LineNumber )
        {
            if( ( Values.size() != 7 ) && ( Values.size() != 10 ) )
            {
                return "7 numbers ( x y z nx ny nz L ) or 10 ( and a b p ) are needed, " + std::to_string( Values.size() ) + " found";
            }

            Layer NewLayer;

            double Norm = std::sqrt( Values[ 3 ]*Values[ 3 ] + Values[ 4 ]*Values[ 4 ] + Values[ 5 ]*Values[ 5 ] );

            if( !( Norm > 0.0 ) ) return "the normal is zero";

            for( int i=0; i<3; i++ )
            {
                NewLayer.Point[ i ] = Values[ i ];
                NewLayer.n    [ i ] = Values[ i + 3 ] / Norm;
            }

            NewLayer.L = Values[ 6 ];

            NewLayer.a = ( Values.size() == 10 ) ? Values[ 7 ] : 4.0;
            NewLayer.b = ( Values.size() == 10 ) ? Values[ 8 ] : 8.0;
            NewLayer.p = ( Values.size() == 10 ) ? Values[ 9 ] : 2.0;

            NewLayer.LineNumber    = LineNumber;
            NewLayer.numElements   = 0;
            NewLayer.MeshDepth     = 0.0;
            NewLayer.ElementLength = 0.0;

            NewLayer.NBand          = mNBand;
            NewLayer.ElementLength0 = 0.0;
            NewLayer.NMesh          = 0.0;
            NewLayer.numTensors     = 0;
            NewLayer.numSkipped     = 0;

            if( !( NewLayer.L > 0.0 ) ) return "the thickness L must be positive";
            if( !( NewLayer.b > 0.0 ) ) return "b must be positive ( a layer with b <= 0 does not absorb )";

            if( NewLayer.a < 0.0 ) return "a must not be negative";
            if( NewLayer.p < 1.0 ) return "p must be 1 or more";

            for( size_t l=0; l<mLayers.size(); l++ )
            {
                const Layer& Other = mLayers[ l ];

                double Dot = NewLayer.n[ 0 ]*Other.n[ 0 ] + NewLayer.n[ 1 ]*Other.n[ 1 ] + NewLayer.n[ 2 ]*Other.n[ 2 ];

                if( std::fabs( Dot ) < 1.0e-6 ) continue;

                if( Dot > -1.0 + 1.0e-12 )
                {
                    return "its normal is neither perpendicular nor opposite to that of line " + std::to_string( Other.LineNumber );
                }

                // Opposite normals: each layer fills the space beyond its inner face, so neither inner face may be inside the other layer
                if( Depth( Other, NewLayer.Point ) > (std::min)( Tolerance( Other ), Tolerance( NewLayer ) ) )
                {
                    return "it overlaps the opposite layer of line " + std::to_string( Other.LineNumber );
                }
            }

            mLayers.push_back( NewLayer );

            return "";
        }
    };
}

#endif

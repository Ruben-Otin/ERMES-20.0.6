
#include "ColdPlasma.h"
#include "Utils/PhysicalConstants.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <cmath>
#include <cctype>
#include <algorithm>
#include <cstdlib>
#include <string>
#include <vector>

namespace Kratos
{
	//***************************************************************************************************************************
	//* - Load plasma data from files.
	//***************************************************************************************************************************
	//***************************************************************************************************************************
	//* - Next non-empty line of the plasma data file, without leading/trailing blanks ( file paths ).
	//***************************************************************************************************************************
	String ColdPlasma::Read_Path_Line( std::istream& rStream )
	{
		std::string line;

		while( std::getline( rStream, line ) )
		{
			std::size_t b = line.find_first_not_of( " \t\r" );

			if( b == std::string::npos ) continue;

			std::size_t e = line.find_last_not_of( " \t\r" );

			line = line.substr( b, e - b + 1 );

			return String( line.c_str() );
		}

		return String( "" );
	}

	//***************************************************************************************************************************
	//* - Load plasma data from files ( written by 12-Cold_Plasma.bas ).
	//***************************************************************************************************************************
	void ColdPlasma::Load_Data( String data_file_name )
	{
		// Open cold plasma properties data file in reading mode
		std::fstream dataFile( data_file_name, std::fstream::in );

		if( !dataFile.is_open() )
		{
			Send_Error_Msg_Str( "Error opening cold plasma data file " + data_file_name, "Please, check the plasma input files." );
		}

		// Plasma material Id
		dataFile >> mMaterialId;

		if( dataFile.eof() )
		{
			Send_Error_Msg( "No cold plasma applied", "Please, apply plasma material to volumes." );
		}

		// Plasma geometry type:
		// 0 = Flat1D
		// 1 = Curved
		// 2 = Full3D 
		// 3 = Tensor
		dataFile >> mGeometryExtType;

		// Poloidal curvatures
		dataFile >> mPoloidalCurv_ne;
		dataFile >> mPoloidalCurv_Be;

		// First point of the 1D measurement line
		mL1_O.resize( 3 );

		dataFile >> mL1_O[ 0 ];
		dataFile >> mL1_O[ 1 ];
		dataFile >> mL1_O[ 2 ];

		// Coordinates of the center of the tokamak
		mTK_O.resize( 3 );	

		dataFile >> mTK_O[ 0 ];
		dataFile >> mTK_O[ 1 ];
		dataFile >> mTK_O[ 2 ];

		// Central axis of the tokamak
		mTK_n.resize( 3 );

		dataFile >> mTK_n[ 0 ];
		dataFile >> mTK_n[ 1 ];
		dataFile >> mTK_n[ 2 ];

		// Electron density data file
		String eDensityFile;

		// File paths are read as whole lines: they may contain spaces ( e.g. Windows folders )
		eDensityFile = Read_Path_Line( dataFile );

		// External static B fields data file
		String sBfieldsFile;

		sBfieldsFile = Read_Path_Line( dataFile );

		// Densities relative to the electron density
		dataFile >> mH1_div_ne;
        dataFile >> mH2_div_ne;
        dataFile >> mH3_div_ne;

        dataFile >> mHe3_q1_div_ne;
        dataFile >> mHe3_q2_div_ne;

        dataFile >> mHe4_q1_div_ne;
        dataFile >> mHe4_q2_div_ne;

        dataFile >> mBe9_q1_div_ne;
        dataFile >> mBe9_q2_div_ne;
        dataFile >> mBe9_q3_div_ne;
        dataFile >> mBe9_q4_div_ne;

        dataFile >> mNe20_q10_div_ne; 
        dataFile >> mNi60_q20_div_ne; 
        dataFile >> mW184_q25_div_ne;

        // Matrix storage format: 
		// 0 = Full_matrix
		// 1 = Herm-Full
		// 2 = Herm-Symm 
        dataFile >> mMatrixStorageFormat;

        // Elements matrix tolerance
        dataFile >> mKij_Tol;

        // E parallel tolerance
        dataFile >> mEpar_Tol;

        // Damping mode:
		// 0 = No_damping
		// 1 = Background_ctc
		// 2 = Background_den
		// 3 = ComplexFreq_all
		// 4 = ComplexFreq_ele 
        dataFile >> mDamping_mode;

		// Damping value
		dataFile >> mDamping_value;

		// Optional profiles of the damping value and of the species densities relative to ne
		std::string DampingFile, SpeciesFile, MidEdgeFile;

		if( dataFile.fail() && !dataFile.eof() )
		{
			Send_Error_Msg( "Unreadable damping value in cold plasma data file", "Please, check the plasma input files." );
		}

		Read_Profile_Paths( dataFile, DampingFile, SpeciesFile, MidEdgeFile );

		// Closing cold plasma data file
        dataFile.close();

        // The species of the profile are part of the species table
        if( mIs_Species_Profile ) Read_Species_Header( SpeciesFile );

        // Build the species table once ( it is used in every permittivity evaluation )
        Set_Species_Table();

        // Hermitian matrix storage is only valid for a lossless ( Hermitian ) plasma tensor
        // ( with a damping profile this is checked after reading it, in Read_Damping_Profile() )
        if( !mIs_Damping_Profile ) Check_Matrix_Storage_vs_Damping();

		// Complete cold plasma set-up
		if( mGeometryExtType < 2 )
		{
			Set_Tokamak_ntb();	
			Read_eDensity_File_1D( eDensityFile );
		    Read_sBfields_File_1D( sBfieldsFile );

			// lower_bound() based interpolation needs strictly ascending grids
			Check_1D_Grid( mLo  , eDensityFile );
			Check_1D_Grid( mLo_B, sBfieldsFile );
		}
		else
		{
			Set_3D_Vector_Ne_Bxyz();
			Read_eDensity_File_3D( eDensityFile );
		    Read_sBfields_File_3D( sBfieldsFile );		
		}

		if( mIs_Damping_Profile ) Read_Damping_Profile( DampingFile );
		if( mIs_Species_Profile ) Read_Species_Profile( SpeciesFile );

		if( !MidEdgeFile.empty() ) Read_MidEdge_File( MidEdgeFile );

		if( mGeometryExtType == 3 )
		{
		    Read_K_Tensor_File_3D( eDensityFile );

		    // ERMES 20.0.6: Hermitian storage also requires a Hermitian imported tensor ( it can be lossy with damping off )
		    Check_Imported_Tensor_vs_Storage();
		}
	}

	//***************************************************************************************************************************
	//* - ERMES 20.0.6: the Hermitian storages rebuild the lower triangle of the plasma block as the conjugate of the upper one,
	//*   which is only exact if the tensor is Hermitian. Check_Matrix_Storage_vs_Damping() covers the analytical tensor with
	//*   damping; an imported tensor ( Tensor_K_CPGE.bin ) can be lossy with damping off. Previously the compressed system,
	//*   which is not the real one, was solved without warning ( 3.6 % residual on the full equation in a test case ).
	//***************************************************************************************************************************
	void ColdPlasma::Check_Imported_Tensor_vs_Storage()
	{
		if( ( mMatrixStorageFormat != 1 ) && ( mMatrixStorageFormat != 2 ) ) return;

		double MaxDev = 0.0;   // max | K_ij - conj( K_ji ) | / max | K_ij |, over the nodes

		for( unsigned int n=0; n<mImp_K_Tensor.size(); n++ )
		{
			Matrix< std::complex<double> >& K = mImp_K_Tensor[ n ];

			double KMax = 0.0, Dev = 0.0;

			for( int i=0; i<3; i++ )
			{
				for( int j=0; j<3; j++ )
				{
					KMax = std::max( KMax, std::abs( K[ i ][ j ] ) );
					Dev  = std::max( Dev , std::abs( K[ i ][ j ] - std::conj( K[ j ][ i ] ) ) );
				}
			}

			if( KMax > 0.0 ) MaxDev = std::max( MaxDev, Dev / KMax );
		}

		if( MaxDev > 1.0e-10 )
		{
			std::cout << std::endl;
			std::cout << "Warning: Hermitian matrix storage requires a Hermitian ( lossless ) plasma tensor, but the imported tensor" << std::endl;
			std::cout << "         is not Hermitian ( max |K_ij - conj(K_ji)| / max |K_ij| = " << MaxDev << " )." << std::endl;
			std::cout << "         Switching to Full_matrix storage." << std::endl;
			std::cout << std::endl;

			mMatrixStorageFormat = 0;
		}
	}

	//***************************************************************************************************************************
	//* - Profiles of the damping value and of the species fractions: reads the optional lines that end the data of the plasma
	//*   material, "Damping_profile <path>", "Species_profile <path>", "Profile_order <1 or 2>" and "Midedge_profile <path>"
	//*   ( any order ). GiD writes one block of data per plasma material and only the first one is used: reading stops at a line
	//*   that starts a new block ( a number ).
	//***************************************************************************************************************************
	void ColdPlasma::Read_Profile_Paths( std::istream& rStream, std::string& DampingFile, std::string& SpeciesFile, std::string& MidEdgeFile )
	{
		std::string line, Order;

		while( std::getline( rStream, line ) )
		{
			std::size_t b = line.find_first_not_of( " \t\r" );

			if( b == std::string::npos ) continue;

			if( Is_Data_Line( line ) ) break;

			line = line.substr( b, line.find_last_not_of( " \t\r" ) - b + 1 );

			const std::size_t e       = line.find_first_of( " \t" );
			const std::string Keyword = line.substr( 0, e );
			const std::string Path    = ( e == std::string::npos ) ? std::string() : line.substr( line.find_first_not_of( " \t", e ) );

			std::string* pFile = nullptr;

			if( Keyword == "Damping_profile" ) pFile = &DampingFile;
			if( Keyword == "Species_profile" ) pFile = &SpeciesFile;
			if( Keyword == "Midedge_profile" ) pFile = &MidEdgeFile;
			if( Keyword == "Profile_order"   ) pFile = &Order;

			if( pFile == nullptr )
			{
				Send_Error_Msg_Str( "Unknown line in cold plasma data file: " + line,
				                    "Expected: Damping_profile <path>, Species_profile <path>, Profile_order <1 or 2> or Midedge_profile <path>" );
			}

			std::string& File = *pFile;

			if( Path.empty() )
			{
				if( pFile == &Order ) Send_Error_Msg( "No number after Profile_order in cold plasma data file", "Expected: Profile_order 1 or Profile_order 2" );

				Send_Error_Msg_Str( "No file path after " + Keyword + " in cold plasma data file", "Expected: " + Keyword + " <path>" );
			}
			if( !File.empty() ) Send_Error_Msg_Str( "Repeated " + Keyword + " line in cold plasma data file", "Please, keep only one." );

			File = Path;
		}

		if( !DampingFile.empty() && ( mDamping_mode == 0 ) )
		{
			Send_Error_Msg( "Damping profile with No_damping", "Please, select a damping mode or remove the damping profile." );
		}

		if( ( mGeometryExtType == 3 ) && !( DampingFile.empty() && SpeciesFile.empty() ) )
		{
			Send_Error_Msg( "Damping or species profile with an imported permittivity tensor", "Please, include the profiles in the imported tensor." );
		}

		if( !Order.empty() && ( Order != "1" ) && ( Order != "2" ) )
		{
			Send_Error_Msg_Str( "Unknown Profile_order in cold plasma data file: " + Order, "Expected: Profile_order 1 or Profile_order 2" );
		}

		mProfile_Order = ( Order == "2" ) ? 2 : 1;

		if( ( mProfile_Order == 2 ) && ( mGeometryExtType == 3 ) )
		{
			Send_Error_Msg( "Profile_order 2 with an imported permittivity tensor", "Please, remove the line Profile_order 2." );
		}

		// The files of Full_3D only have values at the nodes of the mesh
		if( ( mProfile_Order == 2 ) && ( mGeometryExtType == 2 ) && MidEdgeFile.empty() )
		{
			Send_Error_Msg( "Profile_order 2 in Full_3D without the plasma in the middle of the edges", "Please, add the line Midedge_profile <path>." );
		}

		if( !MidEdgeFile.empty() && ( ( mProfile_Order != 2 ) || ( mGeometryExtType != 2 ) ) )
		{
			Send_Error_Msg( "Midedge_profile is only used in Full_3D with Profile_order 2", "Please, add the line Profile_order 2 or remove Midedge_profile." );
		}

		if( mProfile_Order == 2 ) std::cout << "Cold plasma: second-order interpolation of the plasma tensor" << std::endl;

		mIs_Damping_Profile = !DampingFile.empty();
		mIs_Species_Profile = !SpeciesFile.empty();
	}

	//***************************************************************************************************************************
	//* - Species named in the first line of the species profile file: "Species H1_1+ H2_1+ ...". It is read before the species
	//*   table is built, because a species of the profile belongs to the table even if its constant fraction is zero.
	//***************************************************************************************************************************
	void ColdPlasma::Read_Species_Header( const std::string& FileName )
	{
		// Names of the species, as in GiD without the ending "_/_ne" ( same order as in Set_Species_Table() )
		const char* Names[ mMaxSpecies ] = { "", "H1_1+", "H2_1+", "H3_1+", "He3_1+", "He3_2+", "He4_1+", "He4_2+",
		                                     "Be9_1+", "Be9_2+", "Be9_3+", "Be9_4+", "Ne20_10+", "Ni60_20+", "W184_25+" };

		std::ifstream File( FileName );

		if( !File.is_open() )
		{
			Send_Error_Msg_Str( "Error opening species profile file " + FileName, "Please, check file path." );
		}

		std::string line, word;

		// Blank and comment lines may come before it
		while( std::getline( File, line ) && ( ( line.find_first_not_of( " \t\r" ) == std::string::npos ) || Is_Comment_Line( line ) ) ) {}

		std::stringstream LineStrm( line );

		if( !( LineStrm >> word ) || ( word != "Species" ) )
		{
			Send_Error_Msg_Str( "No species names in species profile file " + FileName, "Expected first line: Species H1_1+ H2_1+ ..." );
		}

		mNumProfSpecies = 0;

		while( LineStrm >> word )
		{
			int s = 1;

			while( ( s < mMaxSpecies ) && ( word != Names[ s ] ) ) s++;

			if( s == mMaxSpecies )
			{
				Send_Error_Msg_Str( "Unknown species in species profile file: " + word, "Names as in GiD, without _/_ne: H1_1+, H2_1+, He3_2+ ..." );
			}

			for( int k=0; k<mNumProfSpecies; k++ )
			{
				if( mProfSp_Table[ k ] == s ) Send_Error_Msg_Str( "Repeated species in species profile file: " + word, "Please, keep only one column per species." );
			}

			mProfSp_Table[ mNumProfSpecies++ ] = s;
		}

		if( mNumProfSpecies == 0 )
		{
			Send_Error_Msg_Str( "No species names in species profile file " + FileName, "Expected first line: Species H1_1+ H2_1+ ..." );
		}

		while( std::getline( File, line ) )
		{
			std::stringstream NextStrm( line );

			if( ( NextStrm >> word ) && ( word == "Species" ) )
			{
				Send_Error_Msg_Str( "Second Species line in species profile file " + FileName + ": " + line, "Please, keep only one." );
			}
		}
	}

	//***************************************************************************************************************************
	//* - Reads a profile file: "position value_1 ... value_n" per line in the 1D geometries, "nodeId value_1 ... value_n" in
	//*   Full_3D. Blank lines and the lines that start with # or // are ignored, and so are the text lines before the first line
	//*   of data ( titles, printed ), if they have no number in them. Any other line must have all its numbers readable and no value
	//*   negative. In Full_3D every node with density must have its values; the other nodes are zero unless they are given.
	//*   Returns how many nodes are not in the file ( zero in the 1D geometries ).
	//***************************************************************************************************************************
	int ColdPlasma::Read_Profile_File( const std::string& FileName, const std::string& What, int NumColumns, Vector<double>& Grid, Vector<double>& Values )
	{
		std::ifstream File( FileName );

		if( !File.is_open() )
		{
			Send_Error_Msg_Str( "Error opening " + What + " profile file " + FileName, "Please, check file path." );
		}

		const bool Is_1D = ( mGeometryExtType < 2 );

		std::vector<char> Given;   // Full_3D: nodes found in the file

		if( !Is_1D )
		{
			Given.assign( mNe.size(), 0 );

			Values.resize( mNe.size() * NumColumns, 0.0 );
		}

		std::string line;

		bool Is_Data_Found   = false;
		bool Is_Species_Line = ( What == "species" );   // The first line with text is the one with the names, already read

		while( std::getline( File, line ) )
		{
			if( line.find_first_not_of( " \t\r" ) == std::string::npos || Is_Comment_Line( line ) ) continue;

			// A title: no number in it, and no data before it
			if( !Is_Data_Found && Is_Title_Line( line ) )
			{
				if( !Is_Species_Line ) std::cout << "Cold plasma " << What << " profile file, line taken as a title: " << line << std::endl;

				Is_Species_Line = false;

				continue;
			}

			Is_Data_Found = true;

			const std::vector<double> Row = Read_Numbers( line, What, FileName );

			if( (int)Row.size() != NumColumns + 1 )
			{
				Send_Error_Msg_Str( "Wrong number of columns in " + What + " profile file " + FileName + ": " + line,
				                    ( Is_1D ? "Expected: position and " : "Expected: nodeId and " ) + std::to_string( NumColumns ) + " value(s)" );
			}

			for( int k=1; k<=NumColumns; k++ )
			{
				if( Row[ k ] < 0.0 ) Send_Error_Msg_Str( "Negative value in " + What + " profile file " + FileName + ": " + line, "Please, check file data." );
			}

			if( Is_1D )
			{
				Grid.push_back( Row[ 0 ] );

				Values.insert( Values.end(), Row.begin() + 1, Row.end() );
			}
			else
			{
				if( !( ( Row[ 0 ] >= 1.0 ) && ( Row[ 0 ] <= (double)mNe.size() ) && ( Row[ 0 ] == std::floor( Row[ 0 ] ) ) ) )
				{
					Send_Error_Msg_Str( "Node index out of range in " + What + " profile file " + FileName + ": " + line, "Please, check file data." );
				}

				const std::size_t n = (std::size_t)Row[ 0 ] - 1;

				if( Given[ n ] ) Send_Error_Msg_Str( "Repeated node in " + What + " profile file " + FileName + ": " + line, "Please, check file data." );

				Given[ n ] = 1;

				std::copy( Row.begin() + 1, Row.end(), Values.begin() + n * NumColumns );
			}
		}

		if( Is_1D )
		{
			// Not empty and strictly ascending
			Check_1D_Grid( Grid, String( FileName.c_str() ) );
		}
		else
		{
			for( std::size_t n=0; n<Given.size(); n++ )
			{
				if( ( mNe[ n ] > 0.0 ) && !Given[ n ] )
				{
					Send_Error_Msg_Str( "Node " + std::to_string( n + 1 ) + " has electron density but no value in " + What + " profile file " + FileName,
					                    "Please, give a value to every node with density." );
				}
			}
		}

		std::cout << "Cold plasma " << What << " profile read from " << FileName << std::endl;

		return (int)std::count( Given.begin(), Given.end(), 0 );
	}

	//***************************************************************************************************************************
	//* - True for the lines of a profile file that start with # or //.
	//***************************************************************************************************************************
	bool ColdPlasma::Is_Comment_Line( const std::string& FileLine )
	{
		const std::size_t pos = FileLine.find_first_not_of( " \t\r" );

		return ( pos != std::string::npos ) && ( ( FileLine[ pos ] == '#' ) || ( FileLine.compare( pos, 2, "//" ) == 0 ) );
	}

	//***************************************************************************************************************************
	//* - True for a line of text without any number in it.
	//***************************************************************************************************************************
	bool ColdPlasma::Is_Title_Line( const std::string& FileLine )
	{
		if( Is_Data_Line( FileLine ) ) return false;

		std::stringstream TextStrm( FileLine );

		std::string word;

		while( TextStrm >> word )
		{
			char* End = nullptr;

			std::strtod( word.c_str(), &End );

			if( *End == '\0' ) return false;
		}

		return true;
	}

	//***************************************************************************************************************************
	//* - All the numbers of a line of a profile file. Anything that is not a finite number is an error.
	//***************************************************************************************************************************
	std::vector<double> ColdPlasma::Read_Numbers( const std::string& FileLine, const std::string& What, const std::string& FileName )
	{
		std::vector<double> Row;

		std::stringstream LineStrm( FileLine );

		std::string word;

		while( LineStrm >> word )
		{
			char* End = nullptr;

			const double Number = std::strtod( word.c_str(), &End );

			if( ( *End != '\0' ) || !std::isfinite( Number ) )
			{
				Send_Error_Msg_Str( "Unreadable number in " + What + " profile file " + FileName + ": " + FileLine, "Please, check file format." );
			}

			Row.push_back( Number );
		}

		return Row;
	}

	//***************************************************************************************************************************
	//* - Edge between two nodes, in any order, as one number.
	//***************************************************************************************************************************
	unsigned long long ColdPlasma::MidEdge_Key( int NodeIdA, int NodeIdB )
	{
		const unsigned long long Lo = (unsigned int)std::min( NodeIdA, NodeIdB );
		const unsigned long long Hi = (unsigned int)std::max( NodeIdA, NodeIdB );

		return ( Hi << 32 ) | Lo;
	}

	//***************************************************************************************************************************
	//* - Plasma in the middle of the edges ( Full_3D, Profile_order 2 ): "nodeA nodeB ne Bx By Bz" per line, then the damping
	//*   value if there is a damping profile, then the fractions of the species of the species profile, in the order of its file.
	//*   Comments, blank lines and titles as in Read_Profile_File(). An edge of the plasma volume that is not in the file is an
	//*   error, but the edges are only known when the elements ask for them ( see Get_PermittivityTensor_OnMidEdge() ).
	//***************************************************************************************************************************
	void ColdPlasma::Read_MidEdge_File( const std::string& FileName )
	{
		std::ifstream File( FileName );

		if( !File.is_open() )
		{
			Send_Error_Msg_Str( "Error opening mid-edge profile file " + FileName, "Please, check file path." );
		}

		mNumMidEdgeColumns = 4 + ( mIs_Damping_Profile ? 1 : 0 ) + ( mIs_Species_Profile ? mNumProfSpecies : 0 );

		std::string line;

		bool Is_Data_Found = false;

		while( std::getline( File, line ) )
		{
			if( line.find_first_not_of( " \t\r" ) == std::string::npos || Is_Comment_Line( line ) ) continue;

			if( !Is_Data_Found && Is_Title_Line( line ) )
			{
				std::cout << "Cold plasma mid-edge profile file, line taken as a title: " << line << std::endl;

				continue;
			}

			Is_Data_Found = true;

			const std::vector<double> Row = Read_Numbers( line, "mid-edge", FileName );

			if( (int)Row.size() != mNumMidEdgeColumns + 2 )
			{
				Send_Error_Msg_Str( "Wrong number of columns in mid-edge profile file " + FileName + ": " + line,
				                    "Expected: nodeA nodeB ne Bx By Bz, and the damping value and the fractions if they are profiles ( " + std::to_string( mNumMidEdgeColumns + 2 ) + " columns )" );
			}

			for( int k=0; k<2; k++ )
			{
				if( !( ( Row[ k ] >= 1.0 ) && ( Row[ k ] <= (double)mNe.size() ) && ( Row[ k ] == std::floor( Row[ k ] ) ) ) )
				{
					Send_Error_Msg_Str( "Node index out of range in mid-edge profile file " + FileName + ": " + line, "Please, check file data." );
				}
			}

			if( Row[ 0 ] == Row[ 1 ] ) Send_Error_Msg_Str( "Edge with only one node in mid-edge profile file " + FileName + ": " + line, "Please, check file data." );

			// All the values but the B field are densities, damping or fractions
			for( int k=2; k<(int)Row.size(); k++ )
			{
				if( ( Row[ k ] < 0.0 ) && ( ( k < 3 ) || ( k > 5 ) ) ) Send_Error_Msg_Str( "Negative value in mid-edge profile file " + FileName + ": " + line, "Please, check file data." );
			}

			if( !mMidEdge_Index.emplace( MidEdge_Key( (int)Row[ 0 ], (int)Row[ 1 ] ), mMidEdge_Index.size() ).second )
			{
				Send_Error_Msg_Str( "Repeated edge in mid-edge profile file " + FileName + ": " + line, "Please, keep only one line per edge." );
			}

			mMidEdge_Values.insert( mMidEdge_Values.end(), Row.begin() + 2, Row.end() );
		}

		if( !Is_Data_Found ) Send_Error_Msg_Str( "No data read from mid-edge profile file " + FileName, "Please, check file format." );

		std::cout << "Cold plasma mid-edge profile read from " << FileName << " ( " << mMidEdge_Index.size() << " edges )" << std::endl;

		// The damping of the edges counts too for the Hermitian storages
		if( mIs_Damping_Profile ) Check_Matrix_Storage_vs_Damping();
	}

	//***************************************************************************************************************************
	//* - Second-order profiles are only used by the second-order edge elements: with the others the line would have no effect.
	//***************************************************************************************************************************
	void ColdPlasma::Check_Profile_Order_vs_Elements( bool Is_2eg_Element )
	{
		if( ( mProfile_Order == 2 ) && !Is_2eg_Element )
		{
			Send_Error_Msg( "Profile_order 2 is only available with second-order edge elements", "Please, select those elements or remove the line Profile_order 2." );
		}
	}

	//***************************************************************************************************************************
	//* - Damping value profile. It replaces the constant damping value, with the meaning that the damping mode gives to that value.
	//***************************************************************************************************************************
	void ColdPlasma::Read_Damping_Profile( const std::string& FileName )
	{
		const int NotGiven = Read_Profile_File( FileName, "damping", 1, mDamping_Grid, mDamping_Prof );

		// This mode adds the damping also where there is no density, and there a node may be missing from the file
		if( ( mDamping_mode == 1 ) && ( NotGiven > 0 ) )
		{
			std::cout << "Warning: " << NotGiven << " nodes are not in the damping profile file and take zero damping. Background_ctc adds damping "
			          << "also where there is no density: give a value to every node of the plasma volume." << std::endl;
		}

		// The storage was not checked when only the constant damping value was known
		Check_Matrix_Storage_vs_Damping();
	}

	//***************************************************************************************************************************
	//* - Species fractions profile. The species that are not in the file keep their constant fraction.
	//***************************************************************************************************************************
	void ColdPlasma::Read_Species_Profile( const std::string& FileName )
	{
		Read_Profile_File( FileName, "species", mNumProfSpecies, mSpecies_Grid, mSpecies_Prof );

		// Largest departure from quasi-neutrality, over the positions of the file or the nodes with density.
		// Only a warning, as for the constant fractions ( see Set_Species_Table() ).
		double ConstantCharge = 0.0;

		for( int s=1; s<mNumSpecies; s++ )
		{
			bool Is_In_Profile = false;

			for( int k=0; k<mNumProfSpecies; k++ ) Is_In_Profile = Is_In_Profile || ( mProfSp_Index[ k ] == s );

			if( !Is_In_Profile ) ConstantCharge += mSp_Q[ s ] / PhysConst::Qe * mSp_Ratio[ s ];
		}

		double Worst = 1.0;

		for( std::size_t n=0; n<mSpecies_Prof.size() / mNumProfSpecies; n++ )
		{
			if( ( mGeometryExtType == 2 ) && !( mNe[ n ] > 0.0 ) ) continue;

			double Charge = ConstantCharge;

			for( int k=0; k<mNumProfSpecies; k++ ) Charge += mSp_Q[ mProfSp_Index[ k ] ] / PhysConst::Qe * mSpecies_Prof[ n * mNumProfSpecies + k ];

			if( std::abs( Charge - 1.0 ) > std::abs( Worst - 1.0 ) ) Worst = Charge;
		}

		if( std::abs( Worst - 1.0 ) > 1.0e-3 )
		{
			std::cout << "Warning: cold plasma species profile is not quasi-neutral, farthest sum( Z_i n_i ) / n_e = " << Worst << std::endl;
		}
	}

	//***************************************************************************************************************************
	//* - Linear interpolation of a 1D profile, clamped to its ends. Written so that a constant profile returns the constant exactly.
	//***************************************************************************************************************************
	void ColdPlasma::Interpolate_Profile_1D( Vector<double>& Grid, Vector<double>& Values, int NumColumns, double incR, double* Result )
	{
		Vector<int> index = Get_Indexes_In_Grid( Grid, incR );

		double alpha = 0.0;

		if( index[ 0 ] != index[ 1 ] )
		{
			alpha = ( incR - Grid[ index[ 0 ] ] ) / ( Grid[ index[ 1 ] ] - Grid[ index[ 0 ] ] );
		}

		for( int k=0; k<NumColumns; k++ )
		{
			const double V0 = Values[ index[ 0 ] * NumColumns + k ];
			const double V1 = Values[ index[ 1 ] * NumColumns + k ];

			Result[ k ] = V0 + alpha * ( V1 - V0 );
		}
	}

	//***************************************************************************************************************************
	//* - Damping value on pNode: the constant, or the damping profile.
	//***************************************************************************************************************************
	double ColdPlasma::Get_Damping_OnNode( Node::Pointer pNode )
	{
		if( !mIs_Damping_Profile ) return mDamping_value;

		double Damping = 0.0;

		if( mGeometryExtType < 2 )
		{
			Interpolate_Profile_1D( mDamping_Grid, mDamping_Prof, 1, Node_XYZ_to_incR( pNode, mPoloidalCurv_ne ), &Damping );
		}
		else
		{
			const int indxp = pNode->Id() - 1;

			if( ( indxp >= 0 ) && ( indxp < (int)mDamping_Prof.size() ) ) Damping = mDamping_Prof[ indxp ];
		}

		return Damping;
	}

	//***************************************************************************************************************************
	//* - Densities relative to ne on pNode, for every species of the table: the constants, or the species profile for the species
	//*   in it. Ratios has space for mMaxSpecies values. The class is not modified.
	//***************************************************************************************************************************
	void ColdPlasma::Get_Species_Ratios_OnNode( double* Ratios, Node::Pointer pNode )
	{
		for( int s=0; s<mNumSpecies; s++ ) Ratios[ s ] = mSp_Ratio[ s ];

		if( !mIs_Species_Profile ) return;

		double Fractions[ mMaxSpecies ] = {};

		if( mGeometryExtType < 2 )
		{
			Interpolate_Profile_1D( mSpecies_Grid, mSpecies_Prof, mNumProfSpecies, Node_XYZ_to_incR( pNode, mPoloidalCurv_ne ), Fractions );
		}
		else
		{
			const int indxp = pNode->Id() - 1;

			if( ( indxp >= 0 ) && ( (std::size_t)indxp < mSpecies_Prof.size() / mNumProfSpecies ) )
			{
				for( int k=0; k<mNumProfSpecies; k++ ) Fractions[ k ] = mSpecies_Prof[ (std::size_t)indxp * mNumProfSpecies + k ];
			}
		}

		for( int k=0; k<mNumProfSpecies; k++ ) Ratios[ mProfSp_Index[ k ] ] = Fractions[ k ];
	}

	//***************************************************************************************************************************
	//* - Full_3D: damping and species profiles on a node added by the second-order nodal elements, from the vertices' values.
	//*   The sum starts from the first value so that a constant profile stays exactly constant.
	//***************************************************************************************************************************
	void ColdPlasma::Interpolate_Profiles_HONode( int HONodeId, const int* NodesId, const double* Weights, int NumNodes )
	{
		for( int p=0; p<2; p++ )
		{
			const bool      Is_On      = ( p == 0 ) ? mIs_Damping_Profile : mIs_Species_Profile;
			const int       NumColumns = ( p == 0 ) ? 1                   : mNumProfSpecies;
			Vector<double>& Values     = ( p == 0 ) ? mDamping_Prof       : mSpecies_Prof;

			if( !Is_On ) continue;

			for( int k=0; k<NumColumns; k++ )
			{
				const double V0 = Values[ (std::size_t)( NodesId[ 0 ] - 1 ) * NumColumns + k ];

				double V = V0;

				for( int i=1; i<NumNodes; i++ ) V += Weights[ i ] * ( Values[ (std::size_t)( NodesId[ i ] - 1 ) * NumColumns + k ] - V0 );

				Values[ (std::size_t)( HONodeId - 1 ) * NumColumns + k ] = V;
			}
		}
	}

	//***************************************************************************************************************************
	//* - Full_3D: damping and species profiles on the nodes added by the second-order nodal elements, with the weights that
	//*   Linear_Profile_Interpolate() gives to the density and the B field.
	//***************************************************************************************************************************
	void ColdPlasma::Interpolate_Profiles_HONodes( Vector<int>& HONodesId )
	{
		if( ( mGeometryExtType != 2 ) || !( mIs_Damping_Profile || mIs_Species_Profile ) ) return;

		// 2nd order elements: one node in the middle of each edge
		if( HONodesId.size() == 10 )
		{
			const int    Edges[ 6 ][ 2 ] = { { 0, 1 }, { 1, 2 }, { 2, 0 }, { 0, 3 }, { 1, 3 }, { 2, 3 } };
			const double Weights[ 2 ]    = { 0.5, 0.5 };

			for( int e=0; e<6; e++ )
			{
				const int Ids[ 2 ] = { HONodesId[ Edges[ e ][ 0 ] ], HONodesId[ Edges[ e ][ 1 ] ] };

				Interpolate_Profiles_HONode( HONodesId[ 4 + e ], Ids, Weights, 2 );
			}
		}
		// 3sb elements: three nodes inside each face, each one closer to one vertex. The 17th node, inside the volume, gets no
		// value, as it gets no density in Linear_Profile_Interpolate(): the element takes the tensor at its four vertices.
		else if( HONodesId.size() == 17 )
		{
			const int Faces[ 4 ][ 3 ] = { { 0, 1, 2 }, { 0, 1, 3 }, { 1, 2, 3 }, { 0, 2, 3 } };

			for( int f=0; f<4; f++ )
			{
				const int Ids[ 3 ] = { HONodesId[ Faces[ f ][ 0 ] ], HONodesId[ Faces[ f ][ 1 ] ], HONodesId[ Faces[ f ][ 2 ] ] };

				for( int v=0; v<3; v++ )
				{
					const double Weights[ 3 ] = { ( v == 0 ) ? 0.50 : 0.25, ( v == 1 ) ? 0.50 : 0.25, ( v == 2 ) ? 0.50 : 0.25 };

					Interpolate_Profiles_HONode( HONodesId[ 4 + 3 * f + v ], Ids, Weights, 3 );
				}
			}
		}
	}

	//***************************************************************************************************************************
	//* - Resize 3D vectors plasma profiles.
	//***************************************************************************************************************************
	void ColdPlasma::Resize_Profile_3D_Vectors( unsigned int NewSize )
	{
	    mNe.resize( NewSize, 0.0 );
		mBx.resize( NewSize, 0.0 );
		mBy.resize( NewSize, 0.0 );
		mBz.resize( NewSize, 0.0 );

		// In the 1D geometries the damping and species profiles are functions of the position, not of the node
		if( mGeometryExtType == 2 )
		{
			if( mIs_Damping_Profile ) mDamping_Prof.resize( NewSize, 0.0 );
			if( mIs_Species_Profile ) mSpecies_Prof.resize( (std::size_t)NewSize * mNumProfSpecies, 0.0 );
		}

		if( mGeometryExtType == 3 ) 
		{
			int OldSize = mImp_K_Tensor.size();
			
			mImp_K_Tensor.resize( NewSize );

			for( unsigned int ki=OldSize; ki<NewSize; ki++ ) 
		    { 
			    mImp_K_Tensor[ ki ].Resize( 3, 3, std::complex<double>( 0.0, 0.0 ) );
		    }
		}
	}

	//***************************************************************************************************************************
	//* - Tokamak coordinates system with origen mTK_O and main axis mTK_n.
	//***************************************************************************************************************************
	void ColdPlasma::Set_Tokamak_ntb()
	{
		// Tokamak central axis unitary vector n
		double n_norm = std::sqrt( mTK_n[ 0 ]*mTK_n[ 0 ] + mTK_n[ 1 ]*mTK_n[ 1 ] + mTK_n[ 2 ]*mTK_n[ 2 ] );

		if( n_norm > 0.0 ) 
		{
			mTK_n *= ( 1.0 / n_norm );
		}
		else 
		{
			Send_Error_Msg( "Wrong tokamak vertical axis", "Please, check plasma input data." );
		}

	    // Position vector of 1D line start point from mTK_O
		Vector<double> R1D( 3 );

		R1D[ 0 ] = mL1_O[ 0 ] - mTK_O[ 0 ];
		R1D[ 1 ] = mL1_O[ 1 ] - mTK_O[ 1 ];
		R1D[ 2 ] = mL1_O[ 2 ] - mTK_O[ 2 ];

		// Unitary vector b = ( n x R1D ) / || n x R1D ||
		mTK_b.resize( 3 );

		mTK_b[ 0 ] = mTK_n[ 1 ] * R1D[ 2 ] - mTK_n[ 2 ] * R1D[ 1 ];
		mTK_b[ 1 ] = mTK_n[ 2 ] * R1D[ 0 ] - mTK_n[ 0 ] * R1D[ 2 ];
		mTK_b[ 2 ] = mTK_n[ 0 ] * R1D[ 1 ] - mTK_n[ 1 ] * R1D[ 0 ];

		double b_norm = std::sqrt( mTK_b[ 0 ]*mTK_b[ 0 ] + mTK_b[ 1 ]*mTK_b[ 1 ] + mTK_b[ 2 ]*mTK_b[ 2 ] );

		if( b_norm > 0.0 ) 
		{
			mTK_b *= ( 1.0 / b_norm );
		}
		else 
		{
			Send_Error_Msg( "Wrong L1_O_XYZ point coordinates", "Please, check plasma input data." );
		}

		// Unitary vector t = ( b x n ) / || b x n ||
		mTK_t.resize( 3 );

		mTK_t[ 0 ] = mTK_b[ 1 ] * mTK_n[ 2 ] - mTK_b[ 2 ] * mTK_n[ 1 ];
		mTK_t[ 1 ] = mTK_b[ 2 ] * mTK_n[ 0 ] - mTK_b[ 0 ] * mTK_n[ 2 ];
		mTK_t[ 2 ] = mTK_b[ 0 ] * mTK_n[ 1 ] - mTK_b[ 1 ] * mTK_n[ 0 ];

		mTK_t *= ( 1.0 / std::sqrt( mTK_t[ 0 ]*mTK_t[ 0 ] + mTK_t[ 1 ]*mTK_t[ 1 ] + mTK_t[ 2 ]*mTK_t[ 2 ] ) );

		// 1D line start point in cylindrical mTK system
		Vector<double> RZ_O( 3 );

		RZ_O[ 0 ] = R1D[ 0 ] * mTK_t[ 0 ] + R1D[ 1 ] * mTK_t[ 1 ] + R1D[ 2 ] * mTK_t[ 2 ];
		RZ_O[ 1 ] = R1D[ 0 ] * mTK_b[ 0 ] + R1D[ 1 ] * mTK_b[ 1 ] + R1D[ 2 ] * mTK_b[ 2 ];
		RZ_O[ 2 ] = R1D[ 0 ] * mTK_n[ 0 ] + R1D[ 1 ] * mTK_n[ 1 ] + R1D[ 2 ] * mTK_n[ 2 ];

		mR_start = std::sqrt( RZ_O[ 0 ]*RZ_O[ 0 ] + RZ_O[ 1 ]*RZ_O[ 1 ]);

		mZ_start = RZ_O[ 2 ];
	}

	//***************************************************************************************************************************
	//* - Transform node cartesian coordinates to tokamak coordinates.
	//***************************************************************************************************************************
	Vector<double> ColdPlasma::Node_XYZ_to_TK_XYZ( Node::Pointer pNode )
	{
		// Node cartesian coordinates 
		Vector<double> OG_XYZ( 3 );

		OG_XYZ[ 0 ] = pNode->X();
		OG_XYZ[ 1 ] = pNode->Y();
		OG_XYZ[ 2 ] = pNode->Z();

		// Position vector of node from mTK_O
		Vector<double> Ptk( 3 );

		Ptk[ 0 ] = OG_XYZ[ 0 ] - mTK_O[ 0 ];
		Ptk[ 1 ] = OG_XYZ[ 1 ] - mTK_O[ 1 ];
		Ptk[ 2 ] = OG_XYZ[ 2 ] - mTK_O[ 2 ];

		// TK coordinates of the node
		Vector<double> TK_XYZ( 3 );

		TK_XYZ[ 0 ] = Ptk[ 0 ] * mTK_t[ 0 ] + Ptk[ 1 ] * mTK_t[ 1 ] + Ptk[ 2 ] * mTK_t[ 2 ];
		TK_XYZ[ 1 ] = Ptk[ 0 ] * mTK_b[ 0 ] + Ptk[ 1 ] * mTK_b[ 1 ] + Ptk[ 2 ] * mTK_b[ 2 ];
		TK_XYZ[ 2 ] = Ptk[ 0 ] * mTK_n[ 0 ] + Ptk[ 1 ] * mTK_n[ 1 ] + Ptk[ 2 ] * mTK_n[ 2 ];

		return TK_XYZ;
	}

	//***************************************************************************************************************************
	//* - Node cartesian coordinates to incR ( distance from Lo[ 0 ] ).
	//***************************************************************************************************************************
	double ColdPlasma::Node_XYZ_to_incR( Node::Pointer pNode, double PoloidalCurv )
	{
		// Node coordinates in tokamak coordinate system
		Vector<double> TK_XYZ = Node_XYZ_to_TK_XYZ( pNode );

		// Node distance to the tokamak axis
		double R;
		
		if( mGeometryExtType == 0 )
		{
			R = std::abs( TK_XYZ[ 0 ] );
		}
		else
		{
			R = std::sqrt( TK_XYZ[ 0 ]*TK_XYZ[ 0 ] + TK_XYZ[ 1 ]*TK_XYZ[ 1 ] );
		}

		// Add poloidal curvature
		if( PoloidalCurv > 0.0 )
		{
			double Z = TK_XYZ[ 2 ];

			double Ro = mR_start - PoloidalCurv;
			double Zo = mZ_start;

			double dist = std::sqrt( ( R - Ro )*( R - Ro ) + ( Z - Zo )*( Z - Zo ) );

			R = Ro + dist;
		}

        return ( mR_start - R );
	}

	//***************************************************************************************************************************
	//* - B field in XYZ cartesian coordinate system from [ modB, angB ] 1D format on pNode.
	//***************************************************************************************************************************
	Vector<double> ColdPlasma::TK_Bfield_to_XYZ( Node::Pointer pNode, double modB, double angB )
	{
		// B in ntb coordinates and xyz coordinates
		Vector<double> B_ntb( 3 );
		Vector<double> B_xyz( 3 );

		// Degrees to radians
		double pi       = PhysConst::Pi;
		double angB_rad = angB * pi / 180;

		// B field in curved geometry mode
		if( mGeometryExtType == 1 )
		{
			Vector<double> N_tbn = Node_XYZ_to_TK_XYZ( pNode );

			double modN_tb = std::sqrt( N_tbn[ 0 ]*N_tbn[ 0 ] + N_tbn[ 1 ]*N_tbn[ 1 ] );

            double modB_tb = modB * std::cos( angB_rad );

			double inv_mod;

			if( modN_tb != 0.0 ) 
			{
				inv_mod = 1.0 / modN_tb;
			}
			else
			{
				inv_mod = 0.0;
			}

			B_ntb[ 0 ] = + modB_tb * N_tbn[ 1 ] * inv_mod;
			B_ntb[ 1 ] = - modB_tb * N_tbn[ 0 ] * inv_mod;
			B_ntb[ 2 ] = + modB    * std::sin( angB_rad );
		}
		// B field in flat geometry mode
		else
		{
			B_ntb[ 0 ] = + 0.0;
			B_ntb[ 1 ] = - modB * std::cos( angB_rad );
			B_ntb[ 2 ] = + modB * std::sin( angB_rad );
		}

		// Add poloidal curvature to Be field
		if( mPoloidalCurv_Be > 0.0 ) 
		{
			Add_PoloidalCurv_to_TKBfield( pNode, B_ntb );
		}

		// B in ntb CS to xyz CS
		B_xyz[ 0 ] = B_ntb[ 0 ] * mTK_t[ 0 ] + B_ntb[ 1 ] * mTK_b[ 0 ] + B_ntb[ 2 ] * mTK_n[ 0 ];
		B_xyz[ 1 ] = B_ntb[ 0 ] * mTK_t[ 1 ] + B_ntb[ 1 ] * mTK_b[ 1 ] + B_ntb[ 2 ] * mTK_n[ 1 ];
		B_xyz[ 2 ] = B_ntb[ 0 ] * mTK_t[ 2 ] + B_ntb[ 1 ] * mTK_b[ 2 ] + B_ntb[ 2 ] * mTK_n[ 2 ];

		return B_xyz;
	}

	//***************************************************************************************************************************
	//* - Add poloidal curvature to B ext.
	//***************************************************************************************************************************
	void ColdPlasma::Add_PoloidalCurv_to_TKBfield( Node::Pointer pNode, Vector<double>& B_ntb )
	{
		// Node coordinates in TK system
		Vector<double> rNode = Node_XYZ_to_TK_XYZ( pNode );

		// Curvature center coordinates in TK sytem
		Vector<double> rCurC( 3 );

		// Curved geometry mode
		if( mGeometryExtType == 1 )
		{
		    double modN_tb = std::sqrt( rNode[ 0 ]*rNode[ 0 ] + rNode[ 1 ]*rNode[ 1 ] );

		    double inv_modN_tb;

			if( modN_tb != 0.0 ) 
			{
				inv_modN_tb = 1.0 / modN_tb;
			}
			else  
			{
				inv_modN_tb = 0.0;
			}

			rCurC[ 0 ] = ( mR_start - mPoloidalCurv_Be ) * rNode[ 0 ] * inv_modN_tb;
			rCurC[ 1 ] = ( mR_start - mPoloidalCurv_Be ) * rNode[ 1 ] * inv_modN_tb;
			rCurC[ 2 ] = ( mZ_start );
		}
		// Flat geometry mode
		else
		{
			rNode[ 1 ] = 0.0;

			rCurC[ 0 ] = mR_start - mPoloidalCurv_Be;
			rCurC[ 1 ] = 0.0;
			rCurC[ 2 ] = mZ_start;
		}

		// Node position vector from curvature center
		Vector<double> rN_CC( 3 );

		rN_CC[ 0 ] = rNode[ 0 ] - rCurC[ 0 ];
		rN_CC[ 1 ] = rNode[ 1 ] - rCurC[ 1 ];
		rN_CC[ 2 ] = rNode[ 2 ] - rCurC[ 2 ];

		// Vector perpendicular to rN_CC and mTK_n axis ( P_rN_n = rN_CC x mTK_n ) 
		Vector<double> P_rN_n( 3 );

		P_rN_n[ 0 ] = + rN_CC[ 1 ];
		P_rN_n[ 1 ] = - rN_CC[ 0 ];
		P_rN_n[ 2 ] = 0.0;

		// Vector perpendicular to P_rN_n and rN_CC ( P_rN_CC = P_rN_n x rN_CC )
		Vector<double> P_rN_CC( 3 );

		P_rN_CC[ 0 ] = P_rN_n[ 1 ] * rN_CC[ 2 ] - P_rN_n[ 2 ] * rN_CC[ 1 ];
		P_rN_CC[ 1 ] = P_rN_n[ 2 ] * rN_CC[ 0 ] - P_rN_n[ 0 ] * rN_CC[ 2 ];
		P_rN_CC[ 2 ] = P_rN_n[ 0 ] * rN_CC[ 1 ] - P_rN_n[ 1 ] * rN_CC[ 0 ];

		// Change direction after crossing mTK_n axis
		if( rN_CC[ 0 ] < 0 )
		{
		    P_rN_CC *= -1;
		}

		// Change direction after crossing mTK_b axis
		if( rCurC[ 0 ] < 0 )
		{
		    P_rN_CC *= -1;
		}

		// Redefine P_rN_CC if rN_CC is parallel to mTK_n
		if( ( rN_CC[ 0 ] == 0.0 ) && ( rN_CC[ 1 ] == 0.0 ) )
		{
		    P_rN_CC = rCurC;
			
			if( rN_CC[ 2 ] > 0.0 ) 
			{
				P_rN_CC *= -1;
			}
		}
		
		// P_rN_CC vector normalization
		double modPrNCC = std::sqrt( P_rN_CC[ 0 ]*P_rN_CC[ 0 ] + P_rN_CC[ 1 ]*P_rN_CC[ 1 ] + P_rN_CC[ 2 ]*P_rN_CC[ 2 ] );

	    if( modPrNCC > 0.0 ) 
		{
			P_rN_CC *= ( 1.0 / modPrNCC );
		}
		
		// Projection of Bz on the normalized vector P_rN_CC
		B_ntb[ 0 ] += B_ntb[ 2 ] * P_rN_CC[ 0 ];
		B_ntb[ 1 ] += B_ntb[ 2 ] * P_rN_CC[ 1 ];
		B_ntb[ 2 ]  = B_ntb[ 2 ] * P_rN_CC[ 2 ];
	}

	//***************************************************************************************************************************
	//* - Lower and upper indexes in mLo containing incR:
	//*   index_in_Lo[ 0 ] = lower_index
	//*   index_in_Lo[ 1 ] = upper_index
	//***************************************************************************************************************************
	Vector<int> ColdPlasma::Get_Indexes_In_Lo( double incR )
	{
		return Get_Indexes_In_Grid( mLo, incR );
	}

	//***************************************************************************************************************************
	//* - Lower and upper indexes of an ascending grid containing x:
	//*   index[ 0 ] = lower_index
	//*   index[ 1 ] = upper_index
	//*   Values outside the grid are clamped to the first / last point ( index[ 0 ] == index[ 1 ] ).
	//***************************************************************************************************************************
	Vector<int> ColdPlasma::Get_Indexes_In_Grid( Vector<double>& Grid, double x )
	{
		Vector<double>::iterator it_G = std::lower_bound( Grid.begin(), Grid.end(), x );

		Vector<int> index( 2 );

		if( it_G == Grid.begin() )
		{
			index[ 0 ] = 0;
			index[ 1 ] = 0;
		}
		else if( it_G == Grid.end() )
		{
			index[ 0 ] = Grid.size() - 1;
			index[ 1 ] = Grid.size() - 1;
		}
		else
		{
			index[ 0 ] = it_G - Grid.begin() - 1;
			index[ 1 ] = it_G - Grid.begin();
		}

		return index;
	}

	//***************************************************************************************************************************
	//* - Bext in XYZ cartesian components from vectors mB_mod and mB_ang by linear interpolation.
	//***************************************************************************************************************************
	Vector<double> ColdPlasma::Get_Bext_1D( double incR, Vector<int>& index, Node::Pointer pNode )
	{
		// index refers to the B field grid mLo_B ( see Get_Indexes_In_Grid ), which may differ from the density grid
		double modB, angB;

		if( index[ 0 ] == index[ 1 ] )
		{
			modB = mB_mod[ index[ 0 ] ];
			angB = mB_ang[ index[ 0 ] ];
		}
		else
		{
			double alpha = ( incR - mLo_B[ index[ 0 ] ] ) / ( mLo_B[ index[ 1 ] ] - mLo_B[ index[ 0 ] ] );

			modB = alpha * mB_mod[ index[ 1 ] ] + ( 1.0 - alpha ) * mB_mod[ index[ 0 ] ];
			angB = alpha * mB_ang[ index[ 1 ] ] + ( 1.0 - alpha ) * mB_ang[ index[ 0 ] ];
		}

		return TK_Bfield_to_XYZ( pNode, modB, angB );
	}

	//****************************************************************************************************************************
	//* - Electron density from vector mNe by linear interpolation.
	//****************************************************************************************************************************
	double ColdPlasma::Get_eDensity_1D( double incR, Vector<int>& index )
	{
		if( index[ 0 ] == index[ 1 ] )
		{
			return mNe[ index[ 0 ] ];
		}

		double alpha = ( incR - mLo[ index[ 0 ] ] ) / ( mLo[ index[ 1 ] ] - mLo[ index[ 0 ] ] );

		return alpha * mNe[ index[ 1 ] ] + ( 1.0 - alpha ) * mNe[ index[ 0 ] ];
	}

	//***************************************************************************************************************************
	//* - eDensity on pNode.
	//***************************************************************************************************************************
	double ColdPlasma::Get_eDensity_OnNode( Node::Pointer pNode )
	{
		double eDensity = 0.0;

	    if( mGeometryExtType < 2 )
	    {
		    double      incRe = Node_XYZ_to_incR ( pNode, mPoloidalCurv_ne );
		    Vector<int> indxe = Get_Indexes_In_Lo( incRe );
		    
		    eDensity = Get_eDensity_1D( incRe, indxe );
		}
		else
		{
			int indxp = pNode->Id() - 1;

			if( ( indxp >= 0 ) && ( indxp < (int)mNe.size() ) )
			{
                eDensity = mNe[ indxp ];
			}			
		}

		return eDensity;
	}

	//***************************************************************************************************************************
	//* - Bext on pNode.
	//***************************************************************************************************************************
	Vector<double> ColdPlasma::Get_Bext_OnNode( Node::Pointer pNode )
	{
		Vector<double> Bext( 3, 0.0 );

	    if( mGeometryExtType < 2 )
	    {
		    double      incRb = Node_XYZ_to_incR ( pNode, mPoloidalCurv_Be );
		    Vector<int> indxb = Get_Indexes_In_Grid( mLo_B, incRb );
		    
		    Bext = Get_Bext_1D( incRb, indxb, pNode );
		}
		else
		{
			int indxp = pNode->Id() - 1;

			if( ( indxp >= 0 ) && ( indxp < (int)mBx.size() ) )
			{
                Bext[ 0 ] = mBx[ indxp ];
			    Bext[ 1 ] = mBy[ indxp ];
			    Bext[ 2 ] = mBz[ indxp ];
			}			
		}

		return Bext;
	}

    //***************************************************************************************************************************
    // - eDensity and Bext on pNode.
    //***************************************************************************************************************************
    void ColdPlasma::Get_eDensity_Bext_OnNode( double& eDensity, Vector<double>& Bext, Node::Pointer pNode )
    {
	    eDensity = 0.0;
			
		Bext.resize( 3, 0.0 );	    
		
		if( mGeometryExtType < 2 )
	    {
		    double      incRe = Node_XYZ_to_incR ( pNode, mPoloidalCurv_ne );
		    Vector<int> indxe = Get_Indexes_In_Lo( incRe );

            eDensity = Get_eDensity_1D( incRe, indxe );
		    
		    double      incRb = Node_XYZ_to_incR ( pNode, mPoloidalCurv_Be );
		    Vector<int> indxb = Get_Indexes_In_Grid( mLo_B, incRb );

		    Bext = Get_Bext_1D( incRb, indxb, pNode );
		}
		else
		{
			int indxp = pNode->Id() - 1;

			if( ( indxp >= 0 ) && ( indxp < (int)mNe.size() ) )
			{
                eDensity = mNe[ indxp ];
			}

			if( ( indxp >= 0 ) && ( indxp < (int)mBx.size() ) )
			{
                Bext[ 0 ] = mBx[ indxp ];
			    Bext[ 1 ] = mBy[ indxp ];
			    Bext[ 2 ] = mBz[ indxp ];
			}			
		}
    }

    //***************************************************************************************************************************
	// - eDensity, Bext and [ S, D, P, R, L ] components of the permittivity tensor on pNode.
    //***************************************************************************************************************************
	void ColdPlasma::Get_AllPlasmaParameters_OnNode( double& eDensity, Vector<double>& Bext, ComplexVector& SDPRL, Node::Pointer pNode, double wFreq )
	{
		Get_eDensity_Bext_OnNode( eDensity, Bext, pNode ); 

        SDPRL = Calculate_PlasmaPermittivity_SDPRL( eDensity, Bext, pNode, wFreq );
	}

    //***************************************************************************************************************************
    // - Bext and [ S, D, P, R, L ] components of the permittivity tensor on pNode.
    //***************************************************************************************************************************
    void ColdPlasma::Get_Bext_SDPRL_OnNode( Vector<double>& Bext, ComplexVector& SDPRL, Node::Pointer pNode, double wFreq )
    {
        double eDensity; 

		Get_eDensity_Bext_OnNode( eDensity, Bext, pNode ); 

        SDPRL = Calculate_PlasmaPermittivity_SDPRL( eDensity, Bext, pNode, wFreq );
    }

	//***************************************************************************************************************************
	//* - [ S, D, P, R, L ] components of the permittivity tensor on pNode.
	//***************************************************************************************************************************
    ColdPlasma::ComplexVector ColdPlasma::Get_SDPRL_OnNode( Node::Pointer pNode, double wFreq )
	{
		double eDensity;

		Vector<double> Bext;

		Get_eDensity_Bext_OnNode( eDensity, Bext, pNode ); 

        return Calculate_PlasmaPermittivity_SDPRL( eDensity, Bext, pNode, wFreq );
	}

	//***************************************************************************************************************************
	//* - [ S, D, P, R, L ] components of the permittivity tensor.
	//***************************************************************************************************************************
    ColdPlasma::ComplexVector ColdPlasma::Calculate_PlasmaPermittivity_SDPRL( double eDensity, Vector<double>& Bext, Node::Pointer pNode, double wFreq )
	{
		// Damping value and densities relative to ne on this node ( constants, or profiles in space )
		double Sp_Ratio[ mMaxSpecies ];

		Get_Species_Ratios_OnNode( Sp_Ratio, pNode );

		return Calculate_PlasmaPermittivity_SDPRL( eDensity, Bext, Get_Damping_OnNode( pNode ), Sp_Ratio, wFreq );
	}

	//***************************************************************************************************************************
	//* - The same from the values of the plasma. Sp_Ratio: densities relative to ne, for every species of the table.
	//***************************************************************************************************************************
    ColdPlasma::ComplexVector ColdPlasma::Calculate_PlasmaPermittivity_SDPRL( double eDensity, Vector<double>& Bext, double Damping, const double* Sp_Ratio, double wFreq )
	{
		// Stix cold plasma dielectric tensor ( time convention exp(-i*w*t) ):
		//
		//   R = 1 - sum_s wps^2 / ( w ( w + i*nu_s + Wcs ) )
		//   L = 1 - sum_s wps^2 / ( w ( w + i*nu_s - Wcs ) )
		//   P = 1 - sum_s wps^2 / ( w ( w + i*nu_s ) )
		//
		// with signed cyclotron frequencies Wcs = q_s |B| / m_s ( negative for electrons ).
		// Collisions enter as w -> w + i*nu ( damping modes 3 and 4 ); modes 1 and 2 add i*delta to R, L and P.
		// The species table ( charge, mass, density ratio ) is built once in Set_Species_Table().

		const double modBext = std::sqrt( Bext[ 0 ]*Bext[ 0 ] + Bext[ 1 ]*Bext[ 1 ] + Bext[ 2 ]*Bext[ 2 ] );
		const double Wf      = wFreq;
		const double eo      = PhysConst::Eps0;

		const std::complex<double> cUnit( 0.0, 1.0 );

		std::complex<double> R( 1.0, 0.0 );
		std::complex<double> L( 1.0, 0.0 );
		std::complex<double> P( 1.0, 0.0 );

		for( int s=0; s<mNumSpecies; s++ )
		{
			const double Qs = mSp_Q[ s ];
			const double Ms = mSp_M[ s ];
			const double Ns = eDensity * Sp_Ratio[ s ];

			if( Ns == 0.0 ) continue;

			// Plasma and ( signed ) cyclotron frequencies
			const double W2_ps   = Qs * Qs * Ns / ( eo * Ms );
			const double Omega_s = Qs * modBext / Ms;

			// Complex frequency w + i*nu ( collisional damping )
			std::complex<double> W_col( Wf, 0.0 );

			if( ( mDamping_mode == 3 ) || ( ( mDamping_mode == 4 ) && ( s == 0 ) ) )
			{
				W_col = std::complex<double>( Wf, Damping );
			}

			const std::complex<double> den_R = Wf * ( W_col + Omega_s );
			const std::complex<double> den_L = Wf * ( W_col - Omega_s );
			const std::complex<double> den_P = Wf * ( W_col );

			if( ( den_R == 0.0 ) || ( den_L == 0.0 ) || ( den_P == 0.0 ) )
			{
				Send_Error_Msg( "Exact cyclotron resonance or zero frequency in cold plasma tensor ( R, L or P infinite )", "Please, check input data or add some damping." );
			}

			R -= W2_ps / den_R;
			L -= W2_ps / den_L;
			P -= W2_ps / den_P;
		}

		// Adding damping in 'Background_const' damping mode
		if( mDamping_mode == 1 )
		{
		    R += cUnit * Damping;
		    L += cUnit * Damping;
		    P += cUnit * Damping;
		}

		// Adding damping in 'Background_denst' damping mode
		if( ( mDamping_mode == 2 ) && ( eDensity > 0.0 ) )
		{
	        R += cUnit * Damping;
	        L += cUnit * Damping;
	        P += cUnit * Damping;
		}

		// Components S, D and P of the plasma permittivity tensor (Stix notation)
		// Components R, L and P from the diagonal plasma permittivity tensor
        ComplexVector SDPRL( 5 );

		SDPRL[ 0 ] = 0.5 * ( R + L );
	    SDPRL[ 1 ] = 0.5 * ( R - L );
	    SDPRL[ 2 ] = P;
		SDPRL[ 3 ] = R;
		SDPRL[ 4 ] = L;

        return SDPRL;
	}

	//***************************************************************************************************************************
	//* - Species table: charge, mass and density ratio of every species with non-zero density.
	//*   Index 0 is always the electron ( used by damping mode 4 ). Ion masses are neutral atomic masses minus the mass of
	//*   the removed electrons ( previous versions used neutral masses, ~0.05% too heavy for H+ ).
	//***************************************************************************************************************************
	void ColdPlasma::Set_Species_Table()
	{
		using namespace PhysConst;

		struct SpeciesData { double ChargeState; double AtomicMass_u; double Ratio; };

		const SpeciesData Table[ mMaxSpecies ] =
		{
			{  0.0, 0.0     , 1.0                }, // electron ( mass/charge set below )
			{  1.0, M_H1    , mH1_div_ne         }, // H1   +1
			{  1.0, M_H2    , mH2_div_ne         }, // H2   +1
			{  1.0, M_H3    , mH3_div_ne         }, // H3   +1
			{  1.0, M_He3   , mHe3_q1_div_ne     }, // He3  +1
			{  2.0, M_He3   , mHe3_q2_div_ne     }, // He3  +2
			{  1.0, M_He4   , mHe4_q1_div_ne     }, // He4  +1
			{  2.0, M_He4   , mHe4_q2_div_ne     }, // He4  +2
			{  1.0, M_Be9   , mBe9_q1_div_ne     }, // Be9  +1
			{  2.0, M_Be9   , mBe9_q2_div_ne     }, // Be9  +2
			{  3.0, M_Be9   , mBe9_q3_div_ne     }, // Be9  +3
			{  4.0, M_Be9   , mBe9_q4_div_ne     }, // Be9  +4
			{ 10.0, M_Ne20  , mNe20_q10_div_ne   }, // Ne20 +10
			{ 20.0, M_Ni60  , mNi60_q20_div_ne   }, // Ni60 +20
			{ 25.0, M_W184  , mW184_q25_div_ne   }  // W184 +25
		};

		// Electron is always the first species
		mNumSpecies = 0;
		mSp_Q    [ mNumSpecies ] = -Qe;
		mSp_M    [ mNumSpecies ] =  Me;
		mSp_Ratio[ mNumSpecies ] =  1.0;
		mNumSpecies++;

		double ChargeNeutrality = 0.0;

		for( int s=1; s<mMaxSpecies; s++ )
		{
			if( Table[ s ].Ratio < 0.0 )
			{
				Send_Error_Msg( "Negative ion density ratio in cold plasma data", "Please, check plasma species densities." );
			}

			ChargeNeutrality += Table[ s ].ChargeState * Table[ s ].Ratio;

			// A species of the species profile is kept in the table even if its constant fraction is zero
			bool Is_In_Profile = false;

			for( int k=0; k<mNumProfSpecies; k++ )
			{
				if( mProfSp_Table[ k ] != s ) continue;

				Is_In_Profile = true;

				mProfSp_Index[ k ] = mNumSpecies;
			}

			if( ( Table[ s ].Ratio == 0.0 ) && !Is_In_Profile ) continue;

			mSp_Q    [ mNumSpecies ] = Table[ s ].ChargeState * Qe;
			mSp_M    [ mNumSpecies ] = IonMass( Table[ s ].AtomicMass_u, Table[ s ].ChargeState );
			mSp_Ratio[ mNumSpecies ] = Table[ s ].Ratio;
			mNumSpecies++;
		}

		// Quasi-neutrality check ( sum Z_i n_i / n_e should be 1 ). Only a warning: some studies use non-neutral mixtures.
		// With a species profile the check is made after reading it ( see Read_Species_Profile() ).
		if( !mIs_Species_Profile && ( std::abs( ChargeNeutrality - 1.0 ) > 1.0e-3 ) )
		{
			std::cout << "Warning: cold plasma species are not quasi-neutral, sum( Z_i n_i ) / n_e = " << ChargeNeutrality << std::endl;
		}
	}

	//***************************************************************************************************************************
	//* - Hermitian storage ( Herm-Full / Herm-Symm ) keeps only the upper triangle of the plasma block and rebuilds the lower
	//*   triangle as its complex conjugate. That is exact only for a lossless ( Hermitian ) tensor. With damping the result
	//*   would be wrong, so full storage is selected instead.
	//***************************************************************************************************************************
	void ColdPlasma::Check_Matrix_Storage_vs_Damping()
	{
		const bool HermitianStorage = ( mMatrixStorageFormat == 1 ) || ( mMatrixStorageFormat == 2 );

		bool DampingOn = ( mDamping_value != 0.0 );

		if( mIs_Damping_Profile )
		{
			DampingOn = std::any_of( mDamping_Prof.begin(), mDamping_Prof.end(), []( double v ) { return v != 0.0; } );

			for( std::size_t n=0; n<mMidEdge_Index.size(); n++ ) DampingOn = DampingOn || ( mMidEdge_Values[ n * mNumMidEdgeColumns + 4 ] != 0.0 );
		}

		DampingOn = DampingOn && ( mDamping_mode != 0 );

		if( HermitianStorage && DampingOn )
		{
			std::cout << std::endl;
			std::cout << "Warning: Hermitian matrix storage requires a lossless plasma tensor, but damping is active." << std::endl;
			std::cout << "         Switching to Full_matrix storage." << std::endl;
			std::cout << std::endl;

			mMatrixStorageFormat = 0;
		}
	}

	//***************************************************************************************************************************
	//* - Checks that a 1D profile grid is not empty and strictly ascending ( required by Get_Indexes_In_Grid ).
	//***************************************************************************************************************************
	void ColdPlasma::Check_1D_Grid( Vector<double>& Grid, String FileName )
	{
		if( Grid.size() == 0 )
		{
			Send_Error_Msg_Str( "No data read from 1D profile file " + FileName, "Please, check file format." );
		}

		for( unsigned int i=1; i<Grid.size(); i++ )
		{
			if( !( Grid[ i ] > Grid[ i - 1 ] ) )
			{
				Send_Error_Msg_Str( "Positions not strictly ascending in 1D profile file " + FileName, "Please, sort the file by its first column." );
			}
		}
	}

	//***************************************************************************************************************************
	//* - True if a profile file line holds numerical data ( first non-blank character starts a number ).
	//*   Blank lines and text/comment lines are skipped. Previous versions only accepted lines starting with a digit, which
	//*   silently dropped lines with leading blanks, signs ( "-0.01" ) or a leading decimal point ( ".5" ).
	//***************************************************************************************************************************
	bool ColdPlasma::Is_Data_Line( const std::string& FileLine )
	{
		std::size_t pos = FileLine.find_first_not_of( " \t\r" );

		if( pos == std::string::npos ) return false;

		char c = FileLine[ pos ];

		if( std::isdigit( (unsigned char)c ) ) return true;

		if( ( c == '-' ) || ( c == '+' ) || ( c == '.' ) )
		{
			return ( pos + 1 < FileLine.size() ) && ( std::isdigit( (unsigned char)FileLine[ pos + 1 ] ) || ( FileLine[ pos + 1 ] == '.' ) );
		}

		return false;
	}

    //***************************************************************************************************************************
    //* - Rotation matrix.
    //***************************************************************************************************************************
    void ColdPlasma::Rotation_Matrix( Matrix<std::complex<double> >& T, double Bx, double By, double Bz )
    {
         T.Resize( 3, 3 );

         double Bnorm = std::sqrt( Bx*Bx + By*By + Bz*Bz );

         // With B = 0 the cold plasma tensor is isotropic ( D = 0, S = P ), so any frame is valid.
         // Return the identity instead of dividing by zero ( previous versions produced NaN ).
         if( Bnorm == 0.0 )
         {
             for( int row=0; row<3; row++ )
             {
                 for( int col=0; col<3; col++ )
                 {
                     T[ row ][ col ] = std::complex<double>( ( row == col ) ? 1.0 : 0.0, 0.0 );
                 }
             }

             return;
         }

         // Unit vectors
         Vector<double> n( 3 ), t( 3 ), b( 3 );

         // b = B / |B|
         b[ 0 ] = Bx / Bnorm;
         b[ 1 ] = By / Bnorm;
         b[ 2 ] = Bz / Bnorm;

         // n _|_ b
         double nnorm = std::sqrt( b[ 0 ]*b[ 0 ] + b[ 1 ]*b[ 1 ] );

         if( nnorm > 0.0 )
         {
             n[ 0 ] = b[ 1 ] / nnorm;
             n[ 1 ] =-b[ 0 ] / nnorm;
             n[ 2 ] = 0.0;
         }
         else
         {
             n[ 0 ] = b[ 2 ];
             n[ 1 ] = 0.0;
             n[ 2 ] = 0.0;
         }

         // t = b x n  ( ( n, t, b ) is right-handed, as required by the Stix tensor with K_xy = -i*D )
         t[ 0 ] = b[ 1 ]*n[ 2 ] - b[ 2 ]*n[ 1 ];
         t[ 1 ] = b[ 2 ]*n[ 0 ] - b[ 0 ]*n[ 2 ];
         t[ 2 ] = b[ 0 ]*n[ 1 ] - b[ 1 ]*n[ 0 ];

         // Rotation matrix
         // T = [ nx tx bx
         //       ny ty by
         //       nz tz bz ]
         for( int row=0; row<3; row++ )
         {
             T[ row ][ 0 ] = std::complex<double>( n[ row ] );
             T[ row ][ 1 ] = std::complex<double>( t[ row ] );
             T[ row ][ 2 ] = std::complex<double>( b[ row ] );
         }
    }

	//***************************************************************************************************************************
	// - Permittivity tensor on pNode.
	//***************************************************************************************************************************
	void ColdPlasma::Get_PermittivityTensor_OnNode( Matrix<std::complex<double> >& TEn, Node::Pointer pNode, double wFreq )
	{
		// Bext on node
		Vector<double> Bext = Get_Bext_OnNode( pNode );

		// Get K relative in b = B/|B| coordinates
		if( mGeometryExtType == 3 )
		{
		    int indxp = pNode->Id() - 1;

		    if( ( indxp < 0 ) || ( indxp >= (int)mImp_K_Tensor.size() ) )
		    {
		        Send_Error_Msg( "Node without imported K tensor", "Please, check Tensor_K_CPGE.bin and the 3D density file." );
		    }

		    Matrix<std::complex<double> > K = mImp_K_Tensor[ indxp ];

		    Rotate_K_to_XYZ( TEn, K, Bext );
		}
		else
		{
		    double eDensity = Get_eDensity_OnNode( pNode );

		    ColdPlasma::ComplexVector SDPRL;

            SDPRL = Calculate_PlasmaPermittivity_SDPRL( eDensity, Bext, pNode, wFreq );

		    Rotate_SDPRL_to_XYZ( TEn, SDPRL, Bext );
	    }
	}

	//***************************************************************************************************************************
	//* - Permittivity tensor in the middle of the edge between two vertices, for Profile_order 2. In the 1D geometries the 1D
	//*   profiles are evaluated at the middle point ( the elements have straight edges ). In Full_3D the values are those of the
	//*   mid-edge file. Called from several threads: the class is not modified.
	//***************************************************************************************************************************
	void ColdPlasma::Get_PermittivityTensor_OnMidEdge( Matrix<std::complex<double> >& TEn, Node::Pointer pNodeA, Node::Pointer pNodeB, double wFreq )
	{
		if( mGeometryExtType < 2 )
		{
			Node::Pointer pMiddle( new Node( 0, 0.5 * ( pNodeA->X() + pNodeB->X() ), 0.5 * ( pNodeA->Y() + pNodeB->Y() ), 0.5 * ( pNodeA->Z() + pNodeB->Z() ) ) );

			Get_PermittivityTensor_OnNode( TEn, pMiddle, wFreq );

			return;
		}

		const std::unordered_map<unsigned long long, std::size_t>::const_iterator it = mMidEdge_Index.find( MidEdge_Key( pNodeA->Id(), pNodeB->Id() ) );

		if( it == mMidEdge_Index.end() )
		{
			Send_Error_Msg_Str( "Edge between nodes " + std::to_string( pNodeA->Id() ) + " and " + std::to_string( pNodeB->Id() ) + " is not in the mid-edge profile file",
			                    "Please, give every edge of the plasma volume." );
		}

		const double* Values = &mMidEdge_Values[ it->second * mNumMidEdgeColumns ];

		Vector<double> Bext( 3 );

		Bext[ 0 ] = Values[ 1 ];
		Bext[ 1 ] = Values[ 2 ];
		Bext[ 2 ] = Values[ 3 ];

		const double  Damping   = mIs_Damping_Profile ? Values[ 4 ] : mDamping_value;
		const double* Fractions = Values + ( mIs_Damping_Profile ? 5 : 4 );

		double Sp_Ratio[ mMaxSpecies ];

		for( int s=0; s<mNumSpecies; s++ ) Sp_Ratio[ s ] = mSp_Ratio[ s ];

		if( mIs_Species_Profile )
		{
			for( int k=0; k<mNumProfSpecies; k++ ) Sp_Ratio[ mProfSp_Index[ k ] ] = Fractions[ k ];
		}

		ColdPlasma::ComplexVector SDPRL = Calculate_PlasmaPermittivity_SDPRL( Values[ 0 ], Bext, Damping, Sp_Ratio, wFreq );

		Rotate_SDPRL_to_XYZ( TEn, SDPRL, Bext );
	}

	//***************************************************************************************************************************
	//* - Permittivity tensor in cartesian coordinates from its [ S, D, P, R, L ] components.
	//***************************************************************************************************************************
	void ColdPlasma::Rotate_SDPRL_to_XYZ( Matrix<std::complex<double> >& TEn, ComplexVector& SDPRL, Vector<double>& Bext )
	{
		// Relative permittivity tensor in b = B/|B| coordinates
		Matrix<std::complex<double> > K( 3, 3 );

		std::complex<double> S = SDPRL[ 0 ];
		std::complex<double> D = SDPRL[ 1 ];
		std::complex<double> P = SDPRL[ 2 ];

		std::complex<double> cZero( 0.0, 0.0 );
		std::complex<double> cUnit( 0.0, 1.0 );

		K[ 0 ][ 0 ] = S        ; K[ 0 ][ 1 ] =-cUnit * D; K[ 0 ][ 2 ] = cZero;
		K[ 1 ][ 0 ] = cUnit * D; K[ 1 ][ 1 ] = S        ; K[ 1 ][ 2 ] = cZero;
		K[ 2 ][ 0 ] = cZero    ; K[ 2 ][ 1 ] = cZero    ; K[ 2 ][ 2 ] = P    ;

		Rotate_K_to_XYZ( TEn, K, Bext );
	}

	//***************************************************************************************************************************
	//* - Permittivity tensor in cartesian coordinates from the relative tensor K in b = B/|B| coordinates ( K is changed ).
	//***************************************************************************************************************************
	void ColdPlasma::Rotate_K_to_XYZ( Matrix<std::complex<double> >& TEn, Matrix<std::complex<double> >& K, Vector<double>& Bext )
	{
		TEn.Resize( 3, 3 );

		// Constants
        double eo = PhysConst::Eps0;

		// K absolute
		K *= eo;

		// Rotation matrix
		Matrix< std::complex<double> > T;

		Rotation_Matrix( T, Bext[0], Bext[1], Bext[2] );

		// TEn = T * K * Tt
		// Be carefull!!, T.Transpose() changes T permanently
		TEn = T   * K;
		TEn = TEn * T.Transpose();
	}

    //***************************************************************************************************************************
	// - Conductivity tensor on pNode.
	//***************************************************************************************************************************
	void ColdPlasma::Get_ConductivityTensor_OnNode( Matrix<std::complex<double> >& TCn, Node::Pointer pNode, double wFreq )
	{
		// Coductivity tensor in a node
		TCn.Resize( 3, 3 );

        // Permittivity tensor in a node
        Matrix< std::complex<double> > TEn;

        Get_PermittivityTensor_OnNode( TEn, pNode, wFreq );

        // Constants
        double eo = PhysConst::Eps0;

        std::complex<double> iw( 0.0, wFreq );

        TCn[ 0 ][ 0 ] = -iw * ( TEn[ 0 ][ 0 ] - eo );
		TCn[ 1 ][ 0 ] = -iw * ( TEn[ 1 ][ 0 ]      );
		TCn[ 2 ][ 0 ] = -iw * ( TEn[ 2 ][ 0 ]      );

        TCn[ 0 ][ 1 ] = -iw * ( TEn[ 0 ][ 1 ]      );
		TCn[ 1 ][ 1 ] = -iw * ( TEn[ 1 ][ 1 ] - eo );
		TCn[ 2 ][ 1 ] = -iw * ( TEn[ 2 ][ 1 ]      );

        TCn[ 0 ][ 2 ] = -iw * ( TEn[ 0 ][ 2 ]      );
		TCn[ 1 ][ 2 ] = -iw * ( TEn[ 1 ][ 2 ]      );
		TCn[ 2 ][ 2 ] = -iw * ( TEn[ 2 ][ 2 ] - eo );
	}

	//***************************************************************************************************************************
	//* - Read electron density file in 1D format.
	//***************************************************************************************************************************
	void ColdPlasma::Read_eDensity_File_1D( String FileName )
	{
		// Format: one "position density" pair per line. Text / blank lines are ignored.
		std::fstream eDensityFile( FileName, std::fstream::in );

		if( !eDensityFile.is_open() )
		{
			Send_Error_Msg_Str( "Error opening 1D electron density file " + FileName, "Please, check file path." );
		}

        String FileLine;

        while( std::getline( eDensityFile, FileLine ) ) 
		{ 
		    if( !Is_Data_Line( FileLine ) ) continue;

		    std::stringstream LineStrm( FileLine );

			double Lo, Ne;

		    if( !( LineStrm >> Lo >> Ne ) )
			{
				Send_Error_Msg_Str( "Wrong line in 1D electron density file " + FileName + ": " + FileLine, "Expected: position density" );
			}

            mLo.push_back( Lo );
            mNe.push_back( Ne );	
        } 

		eDensityFile.close();
	}

	//***************************************************************************************************************************
	//* - Set 3D Ne and Bxyz vectors size.
	//***************************************************************************************************************************
	void ColdPlasma::Set_3D_Vector_Ne_Bxyz()
	{
        int MaxNodeId = 0;

        std::fstream Nodes_File( mBase_FileName + "-1.dat", std::fstream::in );  

		if( !Nodes_File.is_open() )
		{
			Send_Error_Msg_Str( "Error opening nodes file " + mBase_FileName + "-1.dat", "Please, check the problem files." );
		}

        // Line from nodes file
		std::string line;

        while( std::getline( Nodes_File, line ) )
        {
            // Ignore comments
            if( line.substr( 0, 2 ) == "//" ) continue;

            // Read formatted line ( lines that do not match are ignored )
            int NodeId = 0; double X, Y, Z;

            if( std::sscanf( line.c_str(), "No[%d] = p(%lf,%lf,%lf);", &NodeId, &X, &Y, &Z ) != 4 ) continue;

			// Update MaxNodeId
            if( NodeId > MaxNodeId ) MaxNodeId = NodeId;
        }

        Nodes_File.close();

		Resize_Profile_3D_Vectors( MaxNodeId );
	}

	//***************************************************************************************************************************
	//* - Read electron density file in 3D format.
	//***************************************************************************************************************************
	void ColdPlasma::Read_eDensity_File_3D( String FileName )
	{
		// Format: one "nodeId density" pair per line ( nodeId starts at 1 ). Text / blank lines are ignored.
		std::fstream eDensityFile( FileName, std::fstream::in );

		if( !eDensityFile.is_open() )
		{
			Send_Error_Msg_Str( "Error opening 3D electron density file " + FileName, "Please, check file path." );
		}

		String FileLine;

		while( std::getline( eDensityFile, FileLine ) ) 
		{ 
		    if( !Is_Data_Line( FileLine ) ) continue;

		    std::stringstream LineStrm( FileLine );

			long nId; double nNe;

		    if( !( LineStrm >> nId >> nNe ) )
			{
				Send_Error_Msg_Str( "Wrong line in 3D electron density file " + FileName + ": " + FileLine, "Expected: nodeId density" );
			}

			if( ( nId < 1 ) || ( nId > (long)mNe.size() ) )
			{
				Send_Error_Msg_Str( "Node index out of range in density file " + FileName, "Please, check density file." );
			}

            mNe[ nId - 1 ] = nNe;	
        } 

		eDensityFile.close();
	}

	//***************************************************************************************************************************
	//* - Read external static B fields file in 1D format.
	//***************************************************************************************************************************
	void ColdPlasma::Read_sBfields_File_1D( String FileName )
	{
		// Format: one "position |B| angle(deg)" triplet per line. Text / blank lines are ignored.
		// The positions are stored in mLo_B: the B grid does not need to match the density grid
		// ( previous versions discarded them and indexed B with the density grid ).
		std::fstream sBfieldsFile( FileName, std::fstream::in );

		if( !sBfieldsFile.is_open() )
		{
			Send_Error_Msg_Str( "Error opening 1D external static B fields file " + FileName, "Please, check file path." );
		}

        String FileLine;

        while( std::getline( sBfieldsFile, FileLine ) )  
		{ 
		    if( !Is_Data_Line( FileLine ) ) continue;

		    std::stringstream LineStrm( FileLine );

			double Lo, modB, angB;

		    if( !( LineStrm >> Lo >> modB >> angB ) )
			{
				Send_Error_Msg_Str( "Wrong line in 1D B field file " + FileName + ": " + FileLine, "Expected: position modB angB" );
			}

            mLo_B .push_back( Lo   );
            mB_mod.push_back( modB );
            mB_ang.push_back( angB );	
        } 

		sBfieldsFile.close();
	}

	//***************************************************************************************************************************
	//* - Read external static B fields file in 3D format.
	//***************************************************************************************************************************
	void ColdPlasma::Read_sBfields_File_3D( String FileName )
	{
		// Format: one "nodeId Bx By Bz" line per node ( nodeId starts at 1 ). Text / blank lines are ignored.
		std::fstream sBfieldsFile( FileName, std::fstream::in );

		if( !sBfieldsFile.is_open() )
		{
			Send_Error_Msg_Str( "Error opening 3D external static B fields file " + FileName, "Please, check file path." );
		}

		String FileLine;

        while( std::getline( sBfieldsFile, FileLine ) )  
		{ 
		    if( !Is_Data_Line( FileLine ) ) continue;

		    std::stringstream LineStrm( FileLine );

			long nId; double nBx, nBy, nBz;

		    if( !( LineStrm >> nId >> nBx >> nBy >> nBz ) )
			{
				Send_Error_Msg_Str( "Wrong line in 3D B field file " + FileName + ": " + FileLine, "Expected: nodeId Bx By Bz" );
			}

			if( ( nId < 1 ) || ( nId > (long)mBx.size() ) )
			{
				Send_Error_Msg_Str( "Node index out of range in Be field file " + FileName, "Please, check Be field file." );
			}

			mBx[ nId - 1 ] = nBx;
            mBy[ nId - 1 ] = nBy;
			mBz[ nId - 1 ] = nBz;	
        } 

		sBfieldsFile.close();
	}

	//***************************************************************************************************************************
	//* - Read imported K tensor from file.
	//***************************************************************************************************************************
	void ColdPlasma::Read_K_Tensor_File_3D( String FileName )
	{
		// Binary file with one 3x3 complex<double> tensor ( row major ) per data line of the 3D density file, in the
		// same order. The file name is fixed ( "Tensor_K_CPGE.bin", in the working directory ).
		std::ifstream K_Tensor_file( "Tensor_K_CPGE.bin", std::ios::binary );

		if( !K_Tensor_file.is_open() )
		{
			Send_Error_Msg( "Error opening imported K tensor file Tensor_K_CPGE.bin", "Please, check file location." );
		}

		// 3D density file gives the node index of each tensor 
		std::fstream Ne_file( FileName, std::fstream::in );

		if( !Ne_file.is_open() )
		{
			Send_Error_Msg_Str( "Error opening 3D electron density file " + FileName, "Please, check file path." );
		}

		// Binary matrix size
        const int VectorSize         = 3; 
        const int MatrixSize         = VectorSize * VectorSize; 
        const int Chunck_Size_Matrix = MatrixSize * sizeof( std::complex<double> );

		// Resize K tensors vector
		mImp_K_Tensor.resize( mNe.size() );

		for( unsigned int ki=0; ki<mNe.size(); ki++ ) 
		{ 
			mImp_K_Tensor[ ki ].Resize( VectorSize, VectorSize, std::complex<double>( 0.0, 0.0 ) );
		}

		// Read imported K tensors
		std::string line;	

		Vector< std::complex<double> > Kb( MatrixSize, std::complex<double>( 0.0, 0.0 ) );

        while( std::getline( Ne_file, line ) ) 
        {
			// Only data lines have a tensor in the binary file ( previous versions also consumed a tensor for
			// header lines and used an undefined node index for them )
			if( !Is_Data_Line( line ) ) continue;

			std::stringstream LineStrm( line );

			long nId; double nNe;

			if( !( LineStrm >> nId >> nNe ) )
			{
				Send_Error_Msg_Str( "Wrong line in 3D electron density file " + FileName + ": " + line, "Expected: nodeId density" );
			}

			if( ( nId < 1 ) || ( nId > (long)mImp_K_Tensor.size() ) )
			{
				Send_Error_Msg_Str( "Node index out of range in density file " + FileName, "Please, check density file." );
			}

            K_Tensor_file.read( reinterpret_cast<char*>( Kb.data() ), Chunck_Size_Matrix );

            if( K_Tensor_file.gcount() != Chunck_Size_Matrix )
            {
				Send_Error_Msg( "Imported K tensor file Tensor_K_CPGE.bin is shorter than the density file", "Please, check that both files correspond to the same mesh." );
            }

			Matrix< std::complex<double> >& K_Tensor = mImp_K_Tensor[ nId - 1 ];

            for( int i=0; i<VectorSize; i++ )
            {
                for( int j=0; j<VectorSize; j++ )
                {
                    K_Tensor[ i ][ j ] = Kb[ i * VectorSize + j ];
                }
            }
        }

        Ne_file      .close();
        K_Tensor_file.close();
	}

	//***************************************************************************************************************************
	//* - Linear interpolation of plasma profiles to high-order nodes.
	//***************************************************************************************************************************
	void ColdPlasma::Linear_Profile_Interpolate( Vector<int> HONodesId )
	{
		// Damping and species profiles, if there are any
		Interpolate_Profiles_HONodes( HONodesId );

		// Interpolate plasma profile to 2nd order middle nodes
		if( HONodesId.size() == 10 )
		{
		    // 2nd order edge node Ids
		    int iniNId, midNId, endNId; 
		    
		    // Edge[ 0 , 1 ]
		    iniNId = HONodesId[ 0 ] - 1; 
		    midNId = HONodesId[ 4 ] - 1; 
		    endNId = HONodesId[ 1 ] - 1;
		    
		    mNe[ midNId ] = 0.5 * ( mNe[ iniNId ] + mNe[ endNId ] );
		    mBx[ midNId ] = 0.5 * ( mBx[ iniNId ] + mBx[ endNId ] );
		    mBy[ midNId ] = 0.5 * ( mBy[ iniNId ] + mBy[ endNId ] );
		    mBz[ midNId ] = 0.5 * ( mBz[ iniNId ] + mBz[ endNId ] );

			if( mGeometryExtType == 3 ) 
			{
				mImp_K_Tensor[ midNId ]  = mImp_K_Tensor[ iniNId ];
				mImp_K_Tensor[ midNId ] += mImp_K_Tensor[ endNId ];
				mImp_K_Tensor[ midNId ] *= 0.5;
			}

		    // Edge[ 1 , 2 ]
		    iniNId = HONodesId[ 1 ] - 1; 
		    midNId = HONodesId[ 5 ] - 1; 
		    endNId = HONodesId[ 2 ] - 1;
		    
		    mNe[ midNId ] = 0.5 * ( mNe[ iniNId ] + mNe[ endNId ] );
		    mBx[ midNId ] = 0.5 * ( mBx[ iniNId ] + mBx[ endNId ] );
		    mBy[ midNId ] = 0.5 * ( mBy[ iniNId ] + mBy[ endNId ] );
		    mBz[ midNId ] = 0.5 * ( mBz[ iniNId ] + mBz[ endNId ] );

			if( mGeometryExtType == 3 ) 
			{
				mImp_K_Tensor[ midNId ]  = mImp_K_Tensor[ iniNId ];
				mImp_K_Tensor[ midNId ] += mImp_K_Tensor[ endNId ];
				mImp_K_Tensor[ midNId ] *= 0.5;
			}

		    // Edge[ 2 , 0 ]
		    iniNId = HONodesId[ 2 ] - 1; 
		    midNId = HONodesId[ 6 ] - 1; 
		    endNId = HONodesId[ 0 ] - 1;
		    
		    mNe[ midNId ] = 0.5 * ( mNe[ iniNId ] + mNe[ endNId ] );
		    mBx[ midNId ] = 0.5 * ( mBx[ iniNId ] + mBx[ endNId ] );
		    mBy[ midNId ] = 0.5 * ( mBy[ iniNId ] + mBy[ endNId ] );
		    mBz[ midNId ] = 0.5 * ( mBz[ iniNId ] + mBz[ endNId ] );

			if( mGeometryExtType == 3 ) 
			{
				mImp_K_Tensor[ midNId ]  = mImp_K_Tensor[ iniNId ];
				mImp_K_Tensor[ midNId ] += mImp_K_Tensor[ endNId ];
				mImp_K_Tensor[ midNId ] *= 0.5;
			}
		    
		    // Edge[ 0 , 3 ]
		    iniNId = HONodesId[ 0 ] - 1; 
		    midNId = HONodesId[ 7 ] - 1; 
		    endNId = HONodesId[ 3 ] - 1;
		    
		    mNe[ midNId ] = 0.5 * ( mNe[ iniNId ] + mNe[ endNId ] );
		    mBx[ midNId ] = 0.5 * ( mBx[ iniNId ] + mBx[ endNId ] );
		    mBy[ midNId ] = 0.5 * ( mBy[ iniNId ] + mBy[ endNId ] );
		    mBz[ midNId ] = 0.5 * ( mBz[ iniNId ] + mBz[ endNId ] );

			if( mGeometryExtType == 3 ) 
			{
				mImp_K_Tensor[ midNId ]  = mImp_K_Tensor[ iniNId ];
				mImp_K_Tensor[ midNId ] += mImp_K_Tensor[ endNId ];
				mImp_K_Tensor[ midNId ] *= 0.5;
			}
		    
		    // Edge[ 1 , 3 ]
		    iniNId = HONodesId[ 1 ] - 1; 
		    midNId = HONodesId[ 8 ] - 1; 
		    endNId = HONodesId[ 3 ] - 1;
		    
		    mNe[ midNId ] = 0.5 * ( mNe[ iniNId ] + mNe[ endNId ] );
		    mBx[ midNId ] = 0.5 * ( mBx[ iniNId ] + mBx[ endNId ] );
		    mBy[ midNId ] = 0.5 * ( mBy[ iniNId ] + mBy[ endNId ] );
		    mBz[ midNId ] = 0.5 * ( mBz[ iniNId ] + mBz[ endNId ] );

			if( mGeometryExtType == 3 ) 
			{
				mImp_K_Tensor[ midNId ]  = mImp_K_Tensor[ iniNId ];
				mImp_K_Tensor[ midNId ] += mImp_K_Tensor[ endNId ];
				mImp_K_Tensor[ midNId ] *= 0.5;
			}
		    
		    // Edge[ 2 , 3 ]
		    iniNId = HONodesId[ 2 ] - 1; 
		    midNId = HONodesId[ 9 ] - 1; 
		    endNId = HONodesId[ 3 ] - 1;
		    
		    mNe[ midNId ] = 0.5 * ( mNe[ iniNId ] + mNe[ endNId ] );
		    mBx[ midNId ] = 0.5 * ( mBx[ iniNId ] + mBx[ endNId ] );
		    mBy[ midNId ] = 0.5 * ( mBy[ iniNId ] + mBy[ endNId ] );
		    mBz[ midNId ] = 0.5 * ( mBz[ iniNId ] + mBz[ endNId ] );

			if( mGeometryExtType == 3 ) 
			{
				mImp_K_Tensor[ midNId ]  = mImp_K_Tensor[ iniNId ];
				mImp_K_Tensor[ midNId ] += mImp_K_Tensor[ endNId ];
				mImp_K_Tensor[ midNId ] *= 0.5;
			}
		}
		// Interpolate plasma profile to 3sb surface middle nodes
		else if ( HONodesId.size() == 17 )
		{
		    // 3sb surface vertices nodes Ids
		    int vNId0, vNId1, vNId2; 

			// 3sb surface inner nodes Ids
			int sNId0, sNId1, sNId2;  
		    
		    // Face[ 0 , 1 , 2 ]
		    vNId0 = HONodesId[ 0 ] - 1; 
		    vNId1 = HONodesId[ 1 ] - 1; 
		    vNId2 = HONodesId[ 2 ] - 1;

			sNId0 = HONodesId[ 4 ] - 1; 
		    sNId1 = HONodesId[ 5 ] - 1; 
		    sNId2 = HONodesId[ 6 ] - 1;

		    mNe[ sNId0 ] = 0.50 * mNe[ vNId0 ] + 0.25 * mNe[ vNId1 ] + 0.25 * mNe[ vNId2 ];
		    mBx[ sNId0 ] = 0.50 * mBx[ vNId0 ] + 0.25 * mBx[ vNId1 ] + 0.25 * mBx[ vNId2 ];
		    mBy[ sNId0 ] = 0.50 * mBy[ vNId0 ] + 0.25 * mBy[ vNId1 ] + 0.25 * mBy[ vNId2 ];
		    mBz[ sNId0 ] = 0.50 * mBz[ vNId0 ] + 0.25 * mBz[ vNId1 ] + 0.25 * mBz[ vNId2 ];

		    mNe[ sNId1 ] = 0.25 * mNe[ vNId0 ] + 0.50 * mNe[ vNId1 ] + 0.25 * mNe[ vNId2 ];
		    mBx[ sNId1 ] = 0.25 * mBx[ vNId0 ] + 0.50 * mBx[ vNId1 ] + 0.25 * mBx[ vNId2 ];
		    mBy[ sNId1 ] = 0.25 * mBy[ vNId0 ] + 0.50 * mBy[ vNId1 ] + 0.25 * mBy[ vNId2 ];
		    mBz[ sNId1 ] = 0.25 * mBz[ vNId0 ] + 0.50 * mBz[ vNId1 ] + 0.25 * mBz[ vNId2 ];

		    mNe[ sNId2 ] = 0.25 * mNe[ vNId0 ] + 0.25 * mNe[ vNId1 ] + 0.50 * mNe[ vNId2 ];
		    mBx[ sNId2 ] = 0.25 * mBx[ vNId0 ] + 0.25 * mBx[ vNId1 ] + 0.50 * mBx[ vNId2 ];
		    mBy[ sNId2 ] = 0.25 * mBy[ vNId0 ] + 0.25 * mBy[ vNId1 ] + 0.50 * mBy[ vNId2 ];
		    mBz[ sNId2 ] = 0.25 * mBz[ vNId0 ] + 0.25 * mBz[ vNId1 ] + 0.50 * mBz[ vNId2 ];

			if( mGeometryExtType == 3 ) 
			{
				Matrix< std::complex<double> > K0, K1, K2;

				K0 = mImp_K_Tensor[ vNId0 ]; K0 *= 0.50; mImp_K_Tensor[ sNId0 ]  = K0; 
				K1 = mImp_K_Tensor[ vNId1 ]; K1 *= 0.25; mImp_K_Tensor[ sNId0 ] += K1;
				K2 = mImp_K_Tensor[ vNId2 ]; K2 *= 0.25; mImp_K_Tensor[ sNId0 ] += K2;
				
				K0 = mImp_K_Tensor[ vNId0 ]; K0 *= 0.25; mImp_K_Tensor[ sNId1 ]  = K0;
				K1 = mImp_K_Tensor[ vNId1 ]; K1 *= 0.50; mImp_K_Tensor[ sNId1 ] += K1;
				K2 = mImp_K_Tensor[ vNId2 ]; K2 *= 0.25; mImp_K_Tensor[ sNId1 ] += K2;

				K0 = mImp_K_Tensor[ vNId0 ]; K0 *= 0.25; mImp_K_Tensor[ sNId2 ]  = K0;
				K1 = mImp_K_Tensor[ vNId1 ]; K1 *= 0.25; mImp_K_Tensor[ sNId2 ] += K1;
				K2 = mImp_K_Tensor[ vNId2 ]; K2 *= 0.50; mImp_K_Tensor[ sNId2 ] += K2;
			}

			// Face[ 0 , 1 , 3 ]
		    vNId0 = HONodesId[ 0 ] - 1; 
		    vNId1 = HONodesId[ 1 ] - 1; 
		    vNId2 = HONodesId[ 3 ] - 1;

			sNId0 = HONodesId[ 7 ] - 1; 
		    sNId1 = HONodesId[ 8 ] - 1; 
		    sNId2 = HONodesId[ 9 ] - 1;

		    mNe[ sNId0 ] = 0.50 * mNe[ vNId0 ] + 0.25 * mNe[ vNId1 ] + 0.25 * mNe[ vNId2 ];
		    mBx[ sNId0 ] = 0.50 * mBx[ vNId0 ] + 0.25 * mBx[ vNId1 ] + 0.25 * mBx[ vNId2 ];
		    mBy[ sNId0 ] = 0.50 * mBy[ vNId0 ] + 0.25 * mBy[ vNId1 ] + 0.25 * mBy[ vNId2 ];
		    mBz[ sNId0 ] = 0.50 * mBz[ vNId0 ] + 0.25 * mBz[ vNId1 ] + 0.25 * mBz[ vNId2 ];

		    mNe[ sNId1 ] = 0.25 * mNe[ vNId0 ] + 0.50 * mNe[ vNId1 ] + 0.25 * mNe[ vNId2 ];
		    mBx[ sNId1 ] = 0.25 * mBx[ vNId0 ] + 0.50 * mBx[ vNId1 ] + 0.25 * mBx[ vNId2 ];
		    mBy[ sNId1 ] = 0.25 * mBy[ vNId0 ] + 0.50 * mBy[ vNId1 ] + 0.25 * mBy[ vNId2 ];
		    mBz[ sNId1 ] = 0.25 * mBz[ vNId0 ] + 0.50 * mBz[ vNId1 ] + 0.25 * mBz[ vNId2 ];

		    mNe[ sNId2 ] = 0.25 * mNe[ vNId0 ] + 0.25 * mNe[ vNId1 ] + 0.50 * mNe[ vNId2 ];
		    mBx[ sNId2 ] = 0.25 * mBx[ vNId0 ] + 0.25 * mBx[ vNId1 ] + 0.50 * mBx[ vNId2 ];
		    mBy[ sNId2 ] = 0.25 * mBy[ vNId0 ] + 0.25 * mBy[ vNId1 ] + 0.50 * mBy[ vNId2 ];
		    mBz[ sNId2 ] = 0.25 * mBz[ vNId0 ] + 0.25 * mBz[ vNId1 ] + 0.50 * mBz[ vNId2 ];

			if( mGeometryExtType == 3 ) 
			{
				Matrix< std::complex<double> > K0, K1, K2;

				K0 = mImp_K_Tensor[ vNId0 ]; K0 *= 0.50; mImp_K_Tensor[ sNId0 ]  = K0; 
				K1 = mImp_K_Tensor[ vNId1 ]; K1 *= 0.25; mImp_K_Tensor[ sNId0 ] += K1;
				K2 = mImp_K_Tensor[ vNId2 ]; K2 *= 0.25; mImp_K_Tensor[ sNId0 ] += K2;
				
				K0 = mImp_K_Tensor[ vNId0 ]; K0 *= 0.25; mImp_K_Tensor[ sNId1 ]  = K0;
				K1 = mImp_K_Tensor[ vNId1 ]; K1 *= 0.50; mImp_K_Tensor[ sNId1 ] += K1;
				K2 = mImp_K_Tensor[ vNId2 ]; K2 *= 0.25; mImp_K_Tensor[ sNId1 ] += K2;

				K0 = mImp_K_Tensor[ vNId0 ]; K0 *= 0.25; mImp_K_Tensor[ sNId2 ]  = K0;
				K1 = mImp_K_Tensor[ vNId1 ]; K1 *= 0.25; mImp_K_Tensor[ sNId2 ] += K1;
				K2 = mImp_K_Tensor[ vNId2 ]; K2 *= 0.50; mImp_K_Tensor[ sNId2 ] += K2;
			}

			// Face[ 1 , 2 , 3 ]
		    vNId0 = HONodesId[ 1 ] - 1; 
		    vNId1 = HONodesId[ 2 ] - 1; 
		    vNId2 = HONodesId[ 3 ] - 1;

			sNId0 = HONodesId[ 10 ] - 1; 
		    sNId1 = HONodesId[ 11 ] - 1; 
		    sNId2 = HONodesId[ 12 ] - 1;

		    mNe[ sNId0 ] = 0.50 * mNe[ vNId0 ] + 0.25 * mNe[ vNId1 ] + 0.25 * mNe[ vNId2 ];
		    mBx[ sNId0 ] = 0.50 * mBx[ vNId0 ] + 0.25 * mBx[ vNId1 ] + 0.25 * mBx[ vNId2 ];
		    mBy[ sNId0 ] = 0.50 * mBy[ vNId0 ] + 0.25 * mBy[ vNId1 ] + 0.25 * mBy[ vNId2 ];
		    mBz[ sNId0 ] = 0.50 * mBz[ vNId0 ] + 0.25 * mBz[ vNId1 ] + 0.25 * mBz[ vNId2 ];

		    mNe[ sNId1 ] = 0.25 * mNe[ vNId0 ] + 0.50 * mNe[ vNId1 ] + 0.25 * mNe[ vNId2 ];
		    mBx[ sNId1 ] = 0.25 * mBx[ vNId0 ] + 0.50 * mBx[ vNId1 ] + 0.25 * mBx[ vNId2 ];
		    mBy[ sNId1 ] = 0.25 * mBy[ vNId0 ] + 0.50 * mBy[ vNId1 ] + 0.25 * mBy[ vNId2 ];
		    mBz[ sNId1 ] = 0.25 * mBz[ vNId0 ] + 0.50 * mBz[ vNId1 ] + 0.25 * mBz[ vNId2 ];

		    mNe[ sNId2 ] = 0.25 * mNe[ vNId0 ] + 0.25 * mNe[ vNId1 ] + 0.50 * mNe[ vNId2 ];
		    mBx[ sNId2 ] = 0.25 * mBx[ vNId0 ] + 0.25 * mBx[ vNId1 ] + 0.50 * mBx[ vNId2 ];
		    mBy[ sNId2 ] = 0.25 * mBy[ vNId0 ] + 0.25 * mBy[ vNId1 ] + 0.50 * mBy[ vNId2 ];
		    mBz[ sNId2 ] = 0.25 * mBz[ vNId0 ] + 0.25 * mBz[ vNId1 ] + 0.50 * mBz[ vNId2 ];

			if( mGeometryExtType == 3 ) 
			{
				Matrix< std::complex<double> > K0, K1, K2;

				K0 = mImp_K_Tensor[ vNId0 ]; K0 *= 0.50; mImp_K_Tensor[ sNId0 ]  = K0; 
				K1 = mImp_K_Tensor[ vNId1 ]; K1 *= 0.25; mImp_K_Tensor[ sNId0 ] += K1;
				K2 = mImp_K_Tensor[ vNId2 ]; K2 *= 0.25; mImp_K_Tensor[ sNId0 ] += K2;
				
				K0 = mImp_K_Tensor[ vNId0 ]; K0 *= 0.25; mImp_K_Tensor[ sNId1 ]  = K0;
				K1 = mImp_K_Tensor[ vNId1 ]; K1 *= 0.50; mImp_K_Tensor[ sNId1 ] += K1;
				K2 = mImp_K_Tensor[ vNId2 ]; K2 *= 0.25; mImp_K_Tensor[ sNId1 ] += K2;

				K0 = mImp_K_Tensor[ vNId0 ]; K0 *= 0.25; mImp_K_Tensor[ sNId2 ]  = K0;
				K1 = mImp_K_Tensor[ vNId1 ]; K1 *= 0.25; mImp_K_Tensor[ sNId2 ] += K1;
				K2 = mImp_K_Tensor[ vNId2 ]; K2 *= 0.50; mImp_K_Tensor[ sNId2 ] += K2;
			}

			// Face[ 0 , 2 , 3 ]
		    vNId0 = HONodesId[ 0 ] - 1; 
		    vNId1 = HONodesId[ 2 ] - 1; 
		    vNId2 = HONodesId[ 3 ] - 1;

			sNId0 = HONodesId[ 13 ] - 1; 
		    sNId1 = HONodesId[ 14 ] - 1; 
		    sNId2 = HONodesId[ 15 ] - 1;

		    mNe[ sNId0 ] = 0.50 * mNe[ vNId0 ] + 0.25 * mNe[ vNId1 ] + 0.25 * mNe[ vNId2 ];
		    mBx[ sNId0 ] = 0.50 * mBx[ vNId0 ] + 0.25 * mBx[ vNId1 ] + 0.25 * mBx[ vNId2 ];
		    mBy[ sNId0 ] = 0.50 * mBy[ vNId0 ] + 0.25 * mBy[ vNId1 ] + 0.25 * mBy[ vNId2 ];
		    mBz[ sNId0 ] = 0.50 * mBz[ vNId0 ] + 0.25 * mBz[ vNId1 ] + 0.25 * mBz[ vNId2 ];

		    mNe[ sNId1 ] = 0.25 * mNe[ vNId0 ] + 0.50 * mNe[ vNId1 ] + 0.25 * mNe[ vNId2 ];
		    mBx[ sNId1 ] = 0.25 * mBx[ vNId0 ] + 0.50 * mBx[ vNId1 ] + 0.25 * mBx[ vNId2 ];
		    mBy[ sNId1 ] = 0.25 * mBy[ vNId0 ] + 0.50 * mBy[ vNId1 ] + 0.25 * mBy[ vNId2 ];
		    mBz[ sNId1 ] = 0.25 * mBz[ vNId0 ] + 0.50 * mBz[ vNId1 ] + 0.25 * mBz[ vNId2 ];

		    mNe[ sNId2 ] = 0.25 * mNe[ vNId0 ] + 0.25 * mNe[ vNId1 ] + 0.50 * mNe[ vNId2 ];
		    mBx[ sNId2 ] = 0.25 * mBx[ vNId0 ] + 0.25 * mBx[ vNId1 ] + 0.50 * mBx[ vNId2 ];
		    mBy[ sNId2 ] = 0.25 * mBy[ vNId0 ] + 0.25 * mBy[ vNId1 ] + 0.50 * mBy[ vNId2 ];
		    mBz[ sNId2 ] = 0.25 * mBz[ vNId0 ] + 0.25 * mBz[ vNId1 ] + 0.50 * mBz[ vNId2 ];

			if( mGeometryExtType == 3 ) 
			{
				Matrix< std::complex<double> > K0, K1, K2;

				K0 = mImp_K_Tensor[ vNId0 ]; K0 *= 0.50; mImp_K_Tensor[ sNId0 ]  = K0; 
				K1 = mImp_K_Tensor[ vNId1 ]; K1 *= 0.25; mImp_K_Tensor[ sNId0 ] += K1;
				K2 = mImp_K_Tensor[ vNId2 ]; K2 *= 0.25; mImp_K_Tensor[ sNId0 ] += K2;
				
				K0 = mImp_K_Tensor[ vNId0 ]; K0 *= 0.25; mImp_K_Tensor[ sNId1 ]  = K0;
				K1 = mImp_K_Tensor[ vNId1 ]; K1 *= 0.50; mImp_K_Tensor[ sNId1 ] += K1;
				K2 = mImp_K_Tensor[ vNId2 ]; K2 *= 0.25; mImp_K_Tensor[ sNId1 ] += K2;

				K0 = mImp_K_Tensor[ vNId0 ]; K0 *= 0.25; mImp_K_Tensor[ sNId2 ]  = K0;
				K1 = mImp_K_Tensor[ vNId1 ]; K1 *= 0.25; mImp_K_Tensor[ sNId2 ] += K1;
				K2 = mImp_K_Tensor[ vNId2 ]; K2 *= 0.50; mImp_K_Tensor[ sNId2 ] += K2;
			}
		}
	}

	//***************************************************************************************************************************
	//* - Print error messages and exit ERMES.
	//***************************************************************************************************************************
	void ColdPlasma::Send_Error_Msg( String ErrorMsg, String CheckMsg )
	{
		std::cout << std::endl;

		std::cout << "!!!!!!!!!! " << ErrorMsg << " !!!!!!!!!!" << std::endl;

		std::cout << std::endl;

		std::cout << CheckMsg << std::endl;

		std::cout << std::endl;

		std::cout << "ERMES analysis stopped with an error." << std::endl;

		// Also report on stderr and return a failure status, as Modeler::Send_Error_Msg does, so batch systems
		// (SLURM afterok, scripts) see the error; previously cold-plasma input errors returned 0
		std::cerr << "ERMES error: " << ErrorMsg << std::endl;

		exit( EXIT_FAILURE );
	}

	//***************************************************************************************************************************
	//* - Clear cold plasma properties.
	//***************************************************************************************************************************
	ColdPlasma::~ColdPlasma()
	{
	    mLo.clear(); Vector<double>().swap( mLo );
		mNe.clear(); Vector<double>().swap( mNe );
	    
	    mBx.clear(); Vector<double>().swap( mBx );
	    mBy.clear(); Vector<double>().swap( mBy );
	    mBz.clear(); Vector<double>().swap( mBz );

		mL1_O.clear(); Vector<double>().swap( mL1_O );
	    mTK_O.clear(); Vector<double>().swap( mTK_O );	

		mTK_n.clear(); Vector<double>().swap( mTK_n );
	    mTK_t.clear(); Vector<double>().swap( mTK_t );
	    mTK_b.clear(); Vector<double>().swap( mTK_b );

	    mLo_B .clear(); Vector<double>().swap( mLo_B  );
	    mB_mod.clear(); Vector<double>().swap( mB_mod );
	    mB_ang.clear(); Vector<double>().swap( mB_ang );

		mImp_K_Tensor.clear(); Vector< Matrix<std::complex<double> > >().swap( mImp_K_Tensor ); 
	}
} 


#if !defined(KRATOS_COLD_PLASMA)
#define KRATOS_COLD_PLASMA

#include "../includes/kratos_string.h"
#include "../includes/node.h"
#include "../includes/vector.h"
#include <memory>
#include <iostream>
#include <string>
#include <unordered_map>

namespace Kratos
{
	class ColdPlasma 
	{
	  public:
      
	    typedef std::shared_ptr<ColdPlasma> Pointer;

        typedef Vector<std::complex<double> > ComplexVector;

        ColdPlasma( String base_file_name )
        {
            mBase_FileName = base_file_name;

            mNumSpecies = 0;
        };

	  	~ColdPlasma();

	    int Get_Material_Id()
	    {
		    return mMaterialId;
	    }

        double Get_Kij_Tol() 
        { 
            return mKij_Tol; 
        }

        double Get_Epar_Tol() 
        { 
            return mEpar_Tol; 
        }

        bool Is_Epar_Tol_Off() 
        { 
            if( mEpar_Tol == 0.0 )
            {
                return true;
            }
            else
            {
                return false; 
            }
        }

        bool Is_Full_Matrix() 
        { 
            if( mMatrixStorageFormat == 0 )
            {
                return true;
            }
            else
            {
                return false; 
            }
        }

        // ERMES 20.0.6: switches a Hermitian storage to Full_matrix, with a warning ( Reason: why the Hermitian storage cannot be used )
        void Use_Full_Matrix_Storage( const char* Reason )
        {
            if( ( mMatrixStorageFormat != 1 ) && ( mMatrixStorageFormat != 2 ) ) return;

            std::cout << std::endl;

            std::cout << "WARNING:"                                                       << std::endl;
            std::cout << "Hermitian matrix storage cannot be used with " << Reason << "." << std::endl;
            std::cout << "Switching to Full_matrix storage."                              << std::endl;

            std::cout << std::endl;

            mMatrixStorageFormat = 0;
        }

        bool Is_HermFull_Matrix() 
        { 
            if( mMatrixStorageFormat == 1 )
            {
                return true;
            }
            else
            {
                return false; 
            }
        }

        bool Is_HermSymm_Matrix() 
        { 
            if( mMatrixStorageFormat == 2 )
            {
                return true;
            }
            else
            {
                return false; 
            }
        }

	  	void Load_Data( String data_file_name );

        // True if the plasma tensor is also wanted at the middle of the edges ( line "Profile_order 2" )
        bool Is_Second_Order_Profile()
        {
            return ( mProfile_Order == 2 );
        }

        // Second-order profiles are only used by the second-order edge elements
        void Check_Profile_Order_vs_Elements( bool Is_2eg_Element );

	  	void Get_PermittivityTensor_OnMidEdge( Matrix<std::complex<double> >& TEn, Node::Pointer pNodeA, Node::Pointer pNodeB, double wFreq );

        void Resize_Profile_3D_Vectors( unsigned int NewSize );

        void Linear_Profile_Interpolate( Vector<int> HONodesId );

        void Get_Bext_SDPRL_OnNode( Vector<double>& Bext, ComplexVector& SDPRL, Node::Pointer pNode, double wFreq );

	  	void Get_PermittivityTensor_OnNode( Matrix<std::complex<double> >& TEn, Node::Pointer pNode, double wFreq );

	  	void Get_ConductivityTensor_OnNode( Matrix<std::complex<double> >& TCn, Node::Pointer pNode, double wFreq );

        void Get_AllPlasmaParameters_OnNode( double& eDensity, Vector<double>& Bext, ComplexVector& SDPRL, Node::Pointer pNode, double wFreq );
      
	  	double Get_eDensity_OnNode( Node::Pointer pNode );

	  	Vector<double> Get_Bext_OnNode( Node::Pointer pNode );

        ComplexVector Get_SDPRL_OnNode( Node::Pointer pNode, double wFreq );

	  private:

	    // Cold plasma material Id
	    int mMaterialId = 0;
        
	    // Plasma geometry extrusion type:
        // 0 = Flat-1D
        // 1 = Curved
        // 2 = Full-3D
        // 3 = Tensor
        int mGeometryExtType = 0;

	    // Tokamak cartesian coordinate system
	    Vector<double> mTK_O; 
	    Vector<double> mTK_n;
        Vector<double> mTK_t;
        Vector<double> mTK_b;

        // First point of the 1D measurement line
        Vector<double> mL1_O; 
        
	    // Poloidal curvatures
	    double mPoloidalCurv_ne = 0.0;
        double mPoloidalCurv_Be = 0.0;
        
	    // Hydrogen ion isotopes relative density
	    double mH1_div_ne = 0.0; 
        double mH2_div_ne = 0.0; 
        double mH3_div_ne = 0.0;
        
        // Helium ion isotopes relative density
        double mHe3_q1_div_ne = 0.0; 
        double mHe3_q2_div_ne = 0.0; 
        double mHe4_q1_div_ne = 0.0; 
        double mHe4_q2_div_ne = 0.0;
        
        // Berylium ion isotopes relative density
        double mBe9_q1_div_ne = 0.0; 
        double mBe9_q2_div_ne = 0.0; 
        double mBe9_q3_div_ne = 0.0; 
        double mBe9_q4_div_ne = 0.0;
        
        // Heavy ion isotopes relative density
        double mNe20_q10_div_ne = 0.0; 
        double mNi60_q20_div_ne = 0.0;
        double mW184_q25_div_ne = 0.0;
        
        // Matrix storage format: 
        // 0 = Full_matrix
        // 1 = Herm-Full
        // 2 = Herm-Symm 
        int mMatrixStorageFormat = 0;

        // Damping mode:
        // 0 = No_damping 
        // 1 = Background_ctc
        // 2 = Background_den
        // 3 = ComplexFreq_all
        // 4 = ComplexFreq_ele 
        int mDamping_mode = 0;

        // Damping value
        double mDamping_value = 0.0;

        // Minimum value for matrix elements
        double mKij_Tol = 0.0;

        // E parallel tolerance
        double mEpar_Tol = 0.0;

	    // 1D line start point 
	    double mR_start = 0.0; 
        double mZ_start = 0.0;

        // Problem file name
        String mBase_FileName;

	    // 1D measurement points of the electron density file (strictly ascending)
	    Vector<double> mLo;

	    // 1D measurement points of the B field file (strictly ascending, may differ from mLo)
	    Vector<double> mLo_B;

	    // Measured electron density 
	    Vector<double> mNe;
        
	    // 1D measured B field
	    Vector<double> mB_mod, mB_ang;

	    // 3D measured B field
	    Vector<double> mBx, mBy, mBz;

        // Imported TE tensor
        Vector< Matrix<std::complex<double> > > mImp_K_Tensor; 

        // Species table (charge [C], mass [kg], density relative to ne), built once in Load_Data().
        // Only species with non-zero density are stored, so absent species cost nothing in the
        // per-node permittivity evaluation and cannot trigger spurious resonance errors.
        static const int mMaxSpecies = 15;
        int    mNumSpecies;
        double mSp_Q    [ mMaxSpecies ] = {};
        double mSp_M    [ mMaxSpecies ] = {};
        double mSp_Ratio[ mMaxSpecies ] = {};

        // Optional profiles in space of the damping value and of the species densities relative to ne, read from the
        // files named in the lines "Damping_profile <path>" and "Species_profile <path>" at the end of the plasma data
        // file. Without those lines the constants above are used. In the 1D geometries each profile has its own grid,
        // with positions measured as the density's are; in Full_3D the index is the node Id - 1.
        bool           mIs_Damping_Profile = false;
        bool           mIs_Species_Profile = false;
        Vector<double> mDamping_Grid;                       // 1D positions of the damping profile
        Vector<double> mDamping_Prof;                       // Damping value per position / node
        Vector<double> mSpecies_Grid;                       // 1D positions of the species profile
        Vector<double> mSpecies_Prof;                       // mNumProfSpecies fractions per position / node
        int            mNumProfSpecies = 0;                 // Number of species named in the species profile
        int            mProfSp_Table[ mMaxSpecies ] = {};   // Their indexes ( 1 .. 14 ) in the list of Set_Species_Table()
        int            mProfSp_Index[ mMaxSpecies ] = {};   // Their indexes in mSp_Q, mSp_M, mSp_Ratio

        // Order of the interpolation of the plasma tensor inside the second-order edge elements ( line "Profile_order" ):
        // 1 = linear, from the vertices
        // 2 = second order, from the vertices and the middle of the edges
        int            mProfile_Order = 1;

        // Full_3D with mProfile_Order = 2: plasma in the middle of the edges, from the file of the line "Midedge_profile <path>".
        // Values of an edge: ne, Bx, By, Bz, damping ( if it is a profile ), fractions ( of the species in the species profile ).
        // They are not kept with the nodes' values: the Ids after the last node of the mesh belong to the high-order nodes.
        int                                                 mNumMidEdgeColumns = 0;
        Vector<double>                                      mMidEdge_Values;
        std::unordered_map<unsigned long long, std::size_t> mMidEdge_Index;

	    // Private functions:
	    void Set_Tokamak_ntb();

        void Set_Species_Table();

        String Read_Path_Line( std::istream& rStream );

        void Check_Matrix_Storage_vs_Damping();

        // Optional profiles of the damping value and of the species fractions
        void Read_Profile_Paths( std::istream& rStream, std::string& DampingFile, std::string& SpeciesFile, std::string& MidEdgeFile );

        void Read_Species_Header( const std::string& FileName );

        int  Read_Profile_File( const std::string& FileName, const std::string& What, int NumColumns, Vector<double>& Grid, Vector<double>& Values );

        bool Is_Comment_Line( const std::string& FileLine );

        bool Is_Title_Line( const std::string& FileLine );

        std::vector<double> Read_Numbers( const std::string& FileLine, const std::string& What, const std::string& FileName );

        void Read_MidEdge_File( const std::string& FileName );

        unsigned long long MidEdge_Key( int NodeIdA, int NodeIdB );

        void Read_Damping_Profile( const std::string& FileName );
        void Read_Species_Profile( const std::string& FileName );

        void Interpolate_Profile_1D( Vector<double>& Grid, Vector<double>& Values, int NumColumns, double incR, double* Result );

        void Interpolate_Profiles_HONode( int HONodeId, const int* NodesId, const double* Weights, int NumNodes );

        void Interpolate_Profiles_HONodes( Vector<int>& HONodesId );

        double Get_Damping_OnNode( Node::Pointer pNode );

        void Get_Species_Ratios_OnNode( double* Ratios, Node::Pointer pNode );

        void Check_Imported_Tensor_vs_Storage();

        void Check_1D_Grid( Vector<double>& Grid, String FileName );

        bool Is_Data_Line( const std::string& FileLine );

        void Set_3D_Vector_Ne_Bxyz();

        void Read_eDensity_File_1D( String FileName );
	    void Read_sBfields_File_1D( String FileName );
            
        void Read_eDensity_File_3D( String FileName );
        void Read_sBfields_File_3D( String FileName );

        void Read_K_Tensor_File_3D( String FileName );

	    void Send_Error_Msg( String ErrorMsg, String CheckMsg );

        // Same as Send_Error_Msg for messages built with std::string concatenation
	    void Send_Error_Msg_Str( const std::string& ErrorMsg, const std::string& CheckMsg )
        {
            Send_Error_Msg( String( ErrorMsg.c_str() ), String( CheckMsg.c_str() ) );
        }

        void Add_PoloidalCurv_to_TKBfield( Node::Pointer pNode, Vector<double>& B_ntb );

        void Rotation_Matrix( Matrix<std::complex<double> >& T, double Bx, double By, double Bz );

        void Get_eDensity_Bext_OnNode( double& eDensity, Vector<double>& Bext, Node::Pointer pNode );

        double Get_eDensity_1D( double incR, Vector<int>& index );
        
        double Node_XYZ_to_incR( Node::Pointer pNode, double PoloidalCurv );

        Vector<int> Get_Indexes_In_Lo( double incR );

        Vector<int> Get_Indexes_In_Grid( Vector<double>& Grid, double x );
        
        Vector<double> Node_XYZ_to_TK_XYZ( Node::Pointer pNode );

        Vector<double> TK_Bfield_to_XYZ( Node::Pointer pNode, double modB, double angB );

        Vector<double> Get_Bext_1D( double incR, Vector<int>& index, Node::Pointer pNode );

        ComplexVector Calculate_PlasmaPermittivity_SDPRL( double eDensity, Vector<double>& Bext, Node::Pointer pNode, double wFreq );

        ComplexVector Calculate_PlasmaPermittivity_SDPRL( double eDensity, Vector<double>& Bext, double Damping, const double* Sp_Ratio, double wFreq );

        void Rotate_SDPRL_to_XYZ( Matrix<std::complex<double> >& TEn, ComplexVector& SDPRL, Vector<double>& Bext );

        void Rotate_K_to_XYZ( Matrix<std::complex<double> >& TEn, Matrix<std::complex<double> >& K, Vector<double>& Bext );
	};
}

#endif
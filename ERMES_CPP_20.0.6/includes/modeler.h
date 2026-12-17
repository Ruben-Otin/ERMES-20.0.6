
#if !defined(KRATOS_MODELER)
#define KRATOS_MODELER

#include <time.h>
#include <math.h>
#include <complex>
#include <map>
#include <set>
#include <array>
#include <algorithm>

#include <memory>

#include "../includes/model.h"
#include "../includes/kratos_string.h"
#include "../includes/exception.h"
#include "../includes/point.h"
#include "../includes/process.h"

#include "../linear_solvers/complex_solver.h"

#include "../ERMES/ColdPlasma.h"
#include "../ERMES/Utils/AbsorbingLayer.h"

namespace Kratos
{
    class Modeler
    {
      public:
    

        typedef unsigned int IndexType;
    
        typedef std::shared_ptr<Modeler> Pointer;
        typedef Vector<Node::Pointer>      NodesArrayType;

        typedef Vector< double >                VectorType;
        typedef Vector< std::complex<double> > cVectorType;

        typedef Vector< Vector< double > >                Vector2Type;
        typedef Vector< Vector< std::complex<double> > > cVector2Type;

        typedef Vector< Vector< Vector< double > > > ResultsOnGPsType;

        struct ContactPairData
	    {
	  	    short int matR;
	  	    short int matL;

	  	    unsigned int ctcNode;

	  	    Vector<double> ctcNormal;
	    };
    
        //******************************************************************************************************************
        //* - Modeler constructor
        //******************************************************************************************************************
        Modeler( Model::Pointer pModel ) : mpModel( pModel )
        {
            mNonSmooth_Surf_Counter = 0;

            // ERMES 20.0.6: charge of the impressed currents ( see Utils/ChargeSource.h )
            mJChargeReported = false;
            mJChargeScale    = 0.0;

            mFullWvVoltageIgnored = false;

            mPowerBalanceOn   = false;
            mPwr_File_Started = false;
        }
    
        //******************************************************************************************************************
        //* - Modeler destructor 
        //******************************************************************************************************************
        virtual ~Modeler()
        {
        }
    
        //******************************************************************************************************************
        //* - Set properties
        //******************************************************************************************************************
        template<class TDataType>
	    void SetProperties( IndexType PropertiesId, const Variable<TDataType>& rVariable, const TDataType& Value )
        {
	        if ( mpModel->GetProperties( PropertiesId ).get() == 0 )
            {
	            mpModel->AddProperties( PropertiesId, Properties::Pointer( new Properties( *mpModel ) ) );
            }
    
	        typename PropertyFunction<TDataType>::Pointer constant_property( new ConstantProperty<TDataType>( Value ) );
    
	        mpModel->GetProperties( PropertiesId )->SetProperty( rVariable, constant_property );
        }
    
        //******************************************************************************************************************
        //* - Stores solution on variable ( full wave mode - complex values )
        //******************************************************************************************************************
        template<class TDataType>
        void Save_System_Solution_FullWave( const Variable<TDataType>& rVariable )
        {
            std::set<Dof::Pointer,ComparePDof>::iterator itDof;
    
            int varKey = rVariable.getKey();
    
	        for( itDof = mDofSet.begin(); itDof != mDofSet.end(); ++itDof )
            {
                if( (*itDof)->GetVariableKey() != varKey ) continue;

	  	        if( !(*itDof)->IsFixed() )
                {
	  	            mpModel->Value( rVariable, *itDof ) = x_vector[ (*itDof)->EquationId() ];
                }
                else
                {
                    // ERMES 20.0.6: the coordinate updates that follow ( UpdateCoord_EPEC, UpdateAxisToCartesian,
                    // UpdateCoord_DisctAV, ... ) rotate the nodal values from local ( n, t, b ) to Cartesian
                    // components in the same storage. Free DOFs are overwritten from x_vector at every solve,
                    // but fixed DOFs were not, so from the second point of a frequency sweep on they started
                    // from the already rotated Cartesian value ( e.g. Ez was read back as the fixed local Eb ).
                    // The prescribed local value is stored the first time ( before any rotation ) and restored
                    // here at every solve. Single-frequency results are unchanged.
                    std::pair< std::map<Dof::Pointer, std::complex<double>, ComparePDof>::iterator, bool > entry =
                        mPrescribedFixedValue.insert( std::make_pair( *itDof, mpModel->Value( rVariable, *itDof ) ) );

                    mpModel->Value( rVariable, *itDof ) = entry.first->second;
                }
            }
        }
    
        //******************************************************************************************************************
        //* - Stores solution on variable ( electrostatic mode - real values )
        //******************************************************************************************************************
        template<class TDataType>
        void Save_System_Solution_Electrostatic( const Variable<TDataType>& rVariable )
        {
            std::set<Dof::Pointer,ComparePDof>::iterator itDof;
    
            int varKey = rVariable.getKey();
    
            for( itDof = mDofSet.begin(); itDof != mDofSet.end(); ++itDof )
            {
                if( ( (*itDof)->GetVariableKey() == varKey ) && ( !(*itDof)->IsFixed() ) )
                {
                    mpModel->Value( rVariable, *itDof ) = std::real( x_vector[ (*itDof)->EquationId() ] );
                }
            }
        }

        //******************************************************************************************************************
        //* - Set base file name
        //******************************************************************************************************************
	    void SetBaseFileName( String baseFileName ) 
        { 
            mBaseFileName = baseFileName; 
        }

        void Add_NodalFieldIntegral( Vector<double>& F_real, Vector<double>& F_imag, double Intg_Ni, Vector< std::complex<double> >& VolIntg_F );
    
        void GetGrad_forSrfIntg_SmoothingOff_Electrostatic( int* NodesId );
        
        void Generate_Node( IndexType NodeId, double X, double Y, double Z );
    
        void Generate_PEC_Element( Vector<int>& LONodesId );
	    void Generate_PMC_Element( Vector<int>& LONodesId );
        void Generate_TEC_Element( Vector<int>& LONodesId );
        void Generate_PBC_Element( int* NodesId, unsigned int PropertiesId );

        void Generate_Volume_Element_Electrostatic( int* NodesId, unsigned int PropertiesId );
        void Generate_Volume_Element_ColdPlasma   ( int* NodesId, unsigned int PropertiesId );
        void Generate_Volume_Element_FullWave     ( int* NodesId, unsigned int PropertiesId );
        void Generate_Source_Element              ( int* NodesId, unsigned int PropertiesId );
    
        void Generate_Vol_Intgrl_Element_FullWave     ( int* NodesId, unsigned int PropertiesId );
        void Generate_Vol_Intgrl_Element_Electrostatic( int* NodesId, unsigned int PropertiesId );
    
        void Generate_Srf_Intgrl_Element_FullWave     ( int* NodesId, unsigned int PropertiesId );
        void Generate_Srf_Intgrl_Element_Electrostatic( int* NodesId, unsigned int PropertiesId );

        void Set_Volume_Element_Parameters( int* NodesId, Element::Pointer pElement );

        void Clear_ElecStatic_Maps();
        void Clear_Projection_Maps();
        void Clear_VolumeIntg_Maps();
        void Clear_SurfacIntg_Maps();

        void Set_PBC          ();
	    void Set_FrontBack_PBC();
	    void Set_RightLeft_PBC();

        void SetAll_Epar_ToZero();
        void SetAll_cFzo_ToZero();
	    void SetAll_cFxy_ToZero();
	    void SetAll_cFyz_ToZero();

		void Set_Contacts          ();          
		void Set_DisctAV_Nodes     ();      
	    void Set_AvgNormals_Contact();

        void Set_Node_Elements_DOFs();
        void Set_System_Matrix_Size();

        void Set_Normals    ();
	    void Set_PEC_Normals();
	    void Set_PMC_Normals();
	    void Set_TEC_Normals();

        void Set_Problem_Type  ( const String& ProblemType      );
        void Set_Frequency_Mode( bool          SweepingFreq     );
        void Set_Frequency     ( double        ProblemFrequency );

        void Fix_All_DOFs_In_Node( Node::Pointer pNode );

        void PBC_InvRot( int NodeId, double& cos_A, double& sin_A );

	    void PBC_FrontBack_TKT( Vector<int>& HONodesId, Vector<int>& IdVector, Matrix< std::complex<double> >& StiffMatrix );
	    void PBC_RightLeft_TKT( Vector<int>& HONodesId, Vector<int>& IdVector, Matrix< std::complex<double> >& StiffMatrix );
    
	    void PBC_FrontBack_TR ( Vector<int>& HONodesId, Vector<int>& IdVector, Vector< std::complex<double> >& ResVector );
	    void PBC_RightLeft_TR ( Vector<int>& HONodesId, Vector<int>& IdVector, Vector< std::complex<double> >& ResVector );

	    bool PBC_LeftNodeIsFrontNode( int rightNodeId, Vector<int>& leftNodesId, Vector<int>& FrontLeftNodesId );

        void Update_Static_Voltage();
        void Update_FullWv_Voltage();
        void UpdateAxisToCartesian();

        void UpdateCoord_Contact  ();
        void UpdateCoord_DisctAV  ();
        void UpdateCoord_PlasmaRLP();
        void UpdateCoord_EPEC     ();
	    void UpdateCoord_EPBC     ();

        void UpdateCoord_FB_PBC(                             );
	    void UpdateCoord_RL_PBC( Vector<int>& FrontLeftNodes );
	    void UpdateCoord_LF_PBC( Vector<int>& FrontLeftNodes );
    
	    void Generate_RectPort_TE10_Element( int* NodesId, unsigned int PropertiesId );
	    void Generate_CoaxPort_TEM_Element ( int* NodesId, unsigned int PropertiesId );
                                                                                         
	    void Generate_GenericRobin_Element_FullWave     ( int* NodesId, unsigned int PropertiesId );
        void Generate_GenericRobin_Element_Electrostatic( int* NodesId, unsigned int PropertiesId );
                                                                                         
	    void Generate_Projection_RectPort_TE10( int* NodesId, unsigned int PropertiesId );
	    void Generate_Projection_CoaxPort_TEM ( int* NodesId, unsigned int PropertiesId );
                                                                                         
        void Generate_FarField_Element_FullWave  ( int* NodesId                            );
        void Generate_FarField_Element_ColdPlasma( int* NodesId, unsigned int PropertiesId );

        void Assemble_BC_Plasma_Element_On_AuxMatrix( Vector<int>& EleIdVector, Matrix<std::complex<double> >& EleStiffMatrix );
    
        void FixDof ( unsigned int NodeId, const Variable<double>& rVariable, const double& Value          );
        void FixCDof( unsigned int NodeId, const Variable<double>& rVariable, const Vector<double>& vValue );
        std::complex<double> FullWv_Voltage_Factor();
        void Update_FullWv_Voltage_Scaling();
    
	    void Finish_Step      ();
        void Finish_First_Step();

        void Create_Directory( String Directory_Name );

        void Initz_VolIntgs_Fields_OnFiles();
        void Initz_SrfIntgs_Fields_OnFiles();

        void Write_VolIntgs_Fields_OnFiles();
        void Write_SrfIntgs_Fields_OnFiles();

        void Solve_Linear_System        ();        
        void Solve_Problem_FullWave     ();
        void Solve_Problem_Electrostatic();
 
	    void Ortogonalization( Vector<double>& vToBeOrto, Vector<double>& vAxis, Vector<double>& vOrto );

        void Generate_LinearSolver_FullWave  ( String Name, String SolverType, int MaxNumberOfIterations, int StepIterations, double Tolerance );
        void Generate_LinearSolver_ColdPlasma( String Name, String SolverType, int MaxNumberOfIterations, int StepIterations, double Tolerance );

        bool Use_Direct_Solver( const String& SolverType );

        // ERMES 20.0.6: charge ( scalar source ) of the impressed currents
        void JSource_Charge_Before_BCs( Element::Pointer pElement, Vector<Node::Pointer>& pNodes, Vector< std::complex<double> >& EleResVector );
        void JSource_Charge_After_BCs ( Vector<int>& EleIdsVector, Vector< std::complex<double> >& EleResVector );
        void Report_Impressed_Charge  ();
        
        void TangencialCoordinates( Vector<double>& n, Vector<double>& t, Vector<double>& b );

        void Calculate_Sij_Parameters();

        void Calculate_JouleH_Element_FullWave    ( int* NodesId, unsigned int PropertiesId, ResultsOnGPsType& JOULE_HEATING_OnGP );
        void Calculate_Joule_Heating_OnGaussPoints( int* NodesId, unsigned int PropertiesId, ResultsOnGPsType& JOULE_HEATING_OnGP );
	    void Calculate_Joule_Heating_OnNodes      ( int* NodesId, unsigned int PropertiesId );

        void Calculate_E_Element( int* NodesId, unsigned int PropertiesId, ResultsOnGPsType& REAL_E_OnGP, ResultsOnGPsType& IMAG_E_OnGP );
	    void Calculate_H_Element( int* NodesId, unsigned int PropertiesId, ResultsOnGPsType& REAL_H_OnGP, ResultsOnGPsType& IMAG_H_OnGP );
        void Calculate_B_Element( int* NodesId, unsigned int PropertiesId, ResultsOnGPsType& REAL_B_OnGP, ResultsOnGPsType& IMAG_B_OnGP );
        void Calculate_J_Element( int* NodesId, unsigned int PropertiesId, ResultsOnGPsType& REAL_J_OnGP, ResultsOnGPsType& IMAG_J_OnGP );

        void Split_Complex_VectorVector( Vector2Type& real_VV, Vector2Type& imag_VV, cVector2Type& complex_VV );

        void Apply_PEC_and_PMC_To_H();
        void Apply_PEC_and_PMC_To_E();
    
        void Ini_Electrostatic_E_Derivation     ();
        void Ini_Electrostatic_J_Derivation     ();
        void Ini_Electrostatic_JouleH_Derivation();
    
        void End_Electrostatic_E_Derivation     ();
        void End_Electrostatic_J_Derivation     ();
        void End_Electrostatic_JouleH_Derivation();
                                                                   
        void Calculate_E_Element_Electrostatic     ( int* NodesId, unsigned int PropertiesId, ResultsOnGPsType& ResultsOnGPs );
        void Calculate_J_Element_Electrostatic     ( int* NodesId, unsigned int PropertiesId, ResultsOnGPsType& ResultsOnGPs );
        void Calculate_JouleH_Element_Electrostatic( int* NodesId, unsigned int PropertiesId, ResultsOnGPsType& ResultsOnGPs );
    
        void Ini_Exporting_Electrostatic_Current();       
        void End_Exporting_Electrostatic_Current();

        void Build_Imported_Currents();
        void Build_Imported_RobinBCs();
        void Build_Imported_VolElmts();

        void Write_Build_B_Files();

        void Calculate_Imported_Currents();
        void Read_Imported_Nodal_Current( std::fstream& Import_J_File, Vector< Vector< std::complex<double> > >& Import_cJ_Nodal );

        void Assemble_Imported_Current_Element( int* NodesId, Vector<double>& Element_J );
        void Assemble_Imported_Current_OnNodes( Vector< Vector< std::complex<double> > >& Import_cJ_Nodal );

        void Export_Electrostatic_J_Element_GP( int* NodesId, unsigned int PropertiesId  );

	    bool Ini_Power_Balance();
        void End_Power_Balance();

        void Add_Element_Power( Vector<Node::Pointer>& pNodes, Matrix< std::complex<double> >& EleStiffMatrix,
                                Vector< std::complex<double> >& EleResVector, unsigned int PropertiesId, char EleType );

	    void Ini_E_Derivation();
        void End_E_Derivation();
            
	    void Ini_H_Derivation();
        void End_H_Derivation();
                             
        void Ini_B_Derivation();
        void End_B_Derivation();

	    void Ini_J_Calculation();
	    void End_J_Calculation();

	    void Ini_Joule_Heating_Calculation();
	    void End_Joule_Heating_Calculation();

	    void FindSing2L( int* NodesId );
	    void FindSing3L( int* NodesId );
	    void FindSing4L( int* NodesId );
	    void FindSing5L( int* NodesId );
	    void FindSing6L( int* NodesId );

        void Clear_Singularities();

        bool Is_AbsorbingLayer_On();
        void Check_Absorbing_Layer_Element( int* NodesId, unsigned int PropertiesId, double LastFrequency );

        void Check_Absorbing_Layer_Element_Plasma( int* NodesId, Properties::Pointer pProperties, double V[ 4 ][ 3 ], double LastFrequency );
        void Report_Absorbing_Layers();

        void Set_Edge_Elements_DOFs    ( int* NodesId );
        void Collapse_LL2P_Bubbles     ( int* NodesId );
        void Plasma_Profile_Interpolate( int* NodesId );

        void Apply_Rotation_To_Matrix( Vector<int>& HONodesId, Matrix< std::complex<double> >& StiffMatrix );
	    void Apply_Rotation_To_Vector( Vector<int>& HONodesId, Vector< std::complex<double> >& ResVector   );

        void TransT_K_T( Matrix< std::complex<double> >& K, Matrix< std::complex<double> >& T, Vector<int>& NodesIds, int NodeIndex );
        void TransT_B  ( Vector< std::complex<double> >& B, Matrix< std::complex<double> >& T, Vector<int>& NodesIds, int NodeIndex );

        void Get_Rotation_Matrix_DisctAV( Matrix< std::complex<double> >& RotMatrix , int NodeId );
        void Get_Rotation_Matrix        ( Matrix< std::complex<double> >& RotMatrix , Vector<double>& n );
    
        void ColdPlasma_TKT( Vector<int>& HONodesId, Matrix< std::complex<double> >& StiffMatrix );
        void ColdPlasma_TR ( Vector<int>& HONodesId, Vector< std::complex<double> >& ResVector   );
    
        void Rotation_Matrix_SDP_T_CC( Matrix< std::complex<double> >& T, unsigned int NodeId );
    
	    void Push_HONodes_OnVolume( int*         NodesId, Vector<int>& HONodesId );
		void Push_HONodes_OnVolume( Vector<int>& NodesId, Vector<int>& HONodesId );

	    void Push_HONodes_OnSurface( int*         NodesId, Vector<int>& HONodesId );
	    void Push_HONodes_OnSurface( Vector<int>& NodesId, Vector<int>& HONodesId );
    
	    void HONodes_OnEdge  ( int  IdNode1, int IdNode2,              Vector<int>& HONodesId );
	    void HONodes_OnFace  ( int  IdNode1, int IdNode2, int IdNode3, Vector<int>& HONodesId );
	    void HONodes_OnVolume( int* NodesId,                           Vector<int>& HONodesId );

        void Get_Volume_Element_Nodes ( int* NodesId, Vector<Node::Pointer>& pNodes );
        void Get_Surface_Element_Nodes( int* NodesId, Vector<Node::Pointer>& pNodes );

        void Get_Volume_Element_Nodes ( int* NodesId, Vector<int>& HONodesId, Vector<Node::Pointer>& pNodes );
        void Get_Surface_Element_Nodes( int* NodesId, Vector<int>& HONodesId, Vector<Node::Pointer>& pNodes );
    
	    void Reorder_HONodes_OnFace_4th( int orderingCase, Vector<unsigned int>& face, Vector<int>& HONodesId );
    
	    void Create_HONodes        ( int* NodesId );
	    void Create_HONodes_OnEdges( int* NodesId );
	    void Create_HONodes_OnFaces( int* NodesId );
	    void Create_HONodes_OnVolum( int* NodesId );
    
	    void Create_HONodes_OnEdge_2nd( int IdNode1, int IdNode2 );
	    void Create_HONodes_OnEdge_3rd( int IdNode1, int IdNode2 );
	    void Create_HONodes_OnEdge_4th( int IdNode1, int IdNode2 );
                                       
	    void Create_HONodes_OnFace_3rd( int IdNode1, int IdNode2, int IdNode3 );
	    void Create_HONodes_OnFace_4th( int IdNode1, int IdNode2, int IdNode3 );
   
	    void Print_Projection              ();
        void Print_Projection_Electrostatic();
    
	    void JoinContactNormalsInDirichletS();
	    void ForceDirichletNormalsInContact();
	    void OrtogonalizeContactNormals    ();

	    void Contact_Properties       ( int* NodesId, unsigned int PropertiesId );
	    void Generate_Contact_Pairs   ( Vector<int>& CtCNodesId );
        void Calculate_Contact_Normals( Vector<int>& NodesId    );

        void Set_TempContactPairs_E ( Vector<int>& sR_NodesId, Vector<int>& sL_NodesId, double mod_epc_L );
        void Set_TempContactPairs_A ( Vector<int>& sR_NodesId, Vector<int>& sL_NodesId, double mod_epc_L );

        void Apply_DisctAV_TKT_AV( int local_i, Vector<int>& HONodesId, Vector<int>& DIdVector, Matrix< std::complex<double> >& StiffMatrix );
        void Apply_Contact_TKT_AV( int local_i, Vector<int>& HONodesId, Vector<int>& DIdVector, Matrix< std::complex<double> >& StiffMatrix );
        void Apply_Contact_TKT_Ef( int local_i, Vector<int>& HONodesId, Vector<int>& DIdVector, Matrix< std::complex<double> >& StiffMatrix );

	    void DelTempContactVectors();
    
	    void Apply_Contact_Matrix_TKT( Vector<int>& HONodesId, Vector<int>& DIdVector, Matrix< std::complex<double> >& StiffMatrix );
	    void Apply_Contact_Vector_TR ( Vector<int>& HONodesId, Vector<int>& DIdVector, Vector< std::complex<double> >& ResVector   );
    
        void Get_Contact_Matrix_ColdPlasma( Matrix< std::complex<double> >& CtCMatrix, int RNodesId );
        void Get_Contact_Matrix_FullWave  ( Matrix< std::complex<double> >& CtCMatrix, int RNodesId );

        void Assemble_ElementMatrix_to_Global_Symmetric       ( Vector<int>& EleIdVector, Matrix              <double>  & EleStiffMatrix );
        void Assemble_ElementMatrix_to_Global_Symmetric       ( Vector<int>& EleIdVector, Matrix< std::complex<double> >& EleStiffMatrix );
        void Assemble_ElementMatrix_to_Global_NonSymmetric    ( Vector<int>& EleIdVector, Matrix< std::complex<double> >& EleStiffMatrix );
        void Assemble_ElementMatrix_to_Global_Aux_Symmetric   ( Vector<int>& EleIdVector, Matrix< std::complex<double> >& EleStiffMatrix );
        void Assemble_ElementMatrix_to_Global_Aux_NonSymmetric( Vector<int>& EleIdVector, Matrix< std::complex<double> >& EleStiffMatrix );

        void Assemble_ResidualVector_to_Global( Vector<int>& EleIdsVector, Vector< std::complex<double> >& EleResVector );
        void Assemble_ResidualVector_to_Global( Vector<int>& EleIdsVector, Vector              <double>  & EleResVector );

        // Build_B mode: imported Robin matrices are assembled on A_matrix_aux_new, always in full ( non-symmetric ) storage
        void Assemble_ElementMatrix_to_Global_Aux_New( Vector<int>& EleIdVector, Matrix< std::complex<double> >& EleStiffMatrix );

        // Build_B mode: true if the element has a fixed voltage node, i.e. a Dirichlet contribution to the B vector
        bool BuildB_Element_Has_Dirichlet_FullWave     ( Vector<Node::Pointer>& pNodes );
        bool BuildB_Element_Has_Dirichlet_Electrostatic( Vector<Node::Pointer>& pNodes );

        void Apply_Element_Boundary_Conditions( Vector<int>& HONodesId, Vector<int>& EleIdVector, Matrix< std::complex<double> >& EleStiffMatrix );
        void Apply_Element_Boundary_Conditions( Vector<int>& HONodesId, Vector<int>& EleIdVector, Vector< std::complex<double> >& EleResVector   );

	    void AxisymmetricCoordinates( unsigned int NodeId, Vector<double>& n, Vector<double>& t, Vector<double>& b );
    
	    void Apply_Axisymmetric_TKT( Vector<int>& HONodesId, Matrix< std::complex<double> >& StiffMatrix );
	    void Apply_Axisymmetric_TR ( Vector<int>& HONodesId, Vector< std::complex<double> >& ResVector   );
    
        void Calculate_J_Induced_OnNodes( int* NodesId, unsigned int PropertiesId );
        void Calculate_J_Imposed_OnNodes( int* NodesId, unsigned int PropertiesId );

        void Calculate_J_Induced_OnGaussPoints( int* NodesId, unsigned int PropertiesId, cVector2Type& cJ_eddy_OnGP );
        void Calculate_J_Imposed_OnGaussPoints( int* NodesId, unsigned int PropertiesId, cVector2Type& cJ_imps_OnGP );

	    void LoadPlasmaParameters( String plasma_file_name );
        void LoadPWavesParameters( String pwaves_file_name );
        void LoadComplexFrequency( String cpxfrq_file_name );

        void Get_Boundary_Normal( Vector<double>& BoundaryNormal, int NodeId );
        void Get_ContactP_Normal( Vector<double>& ContactPNormal, int NodeId );

	    void Extract_ColdPlasma_ElectronDensity   ();
	    void Extract_ColdPlasma_Bexternal         ();
	    void Extract_ColdPlasma_PermittivityTensor();
        void Extract_ColdPlasma_Eparallel         ();
        void Extract_ColdPlasma_Eperpendicular    ();
	    void Extract_ColdPlasma_AllParameters     ();
    
        void Check_Consistency();
        void Read_Absorbing_Layers();
        void Check_Absorbing_Layer_Face( int* NodesId );
        void Check_Absorbing_Layer_Source( int* NodesId );
        void Get_Vertices_Coordinates( int* NodesId, int numNodes, double V[][ 3 ] );
        void Print_Set_Up_Info();
    
        void Send_Error_Msg( String ErrorMsg, String CheckMsg, int VerticalSpaces );
    
        void Show_Global_Matrix();

        void Calculate_Nodal( int variableKey );

	    bool Is_OutputFileFormat_BIN  ();
	    bool Is_OutputFileFormat_ASCII();

        bool Is_Plasma_Profile_Resized();
    
        bool Is_ElectrostaticMode_On();
        bool Is_ColdPlasmaMode_On   ();
        bool Is_FullWaveMode_On     ();

        bool Is_Potentials_On    ();
		bool Is_EdgeElements_On  ();
        bool Is_LL2PSmoothing_On ();
        bool Is_ResultsOnNodes_On();
        
        bool Is_ReadXMode_On ();
        bool Is_DebugMode_On ();
        bool Is_BuildBMode_On();

        bool BuildB_Needs_Volume_Elements();

        bool Is_DisctAVNode( int NodeId );

        int Get_Element_Order();
        int Get_Number_Of_GPs();

        double Get_Problem_Frequency();

	    double VolumeOfTetrahedra( Vector<Node::Pointer>& cnodes );
	    double AreaOfTriangle    ( Vector<Node::Pointer>& cnodes );
	    double DistanceToAxis    ( unsigned int NodeId );

        std::complex<double> Determinant( Matrix< std::complex<double> >& M, int n );

        Vector<double> Calculate_Geom_Averaged_Normal( Vector< Vector<double> >& vectorSet );
        Vector<double> Calculate_Area_Weighted_Normal( Vector< Vector<double> >& vectorSet );
    
      private:

        Modeler();

        time_t mStart = 0;
        time_t mEnd = 0;

        Model::Pointer mpModel;


	    Vector< std::complex<double> > x_vector;
	    Vector< std::complex<double> > b_vector;

        CSRMatrix< std::complex<double> > A_matrix;
        CSRMatrix< std::complex<double> > A_matrix_aux;
        CSRMatrix< std::complex<double> > A_matrix_aux_new;   // Build_B mode only ( imported Robin boundary conditions )
    
        std::set<Dof::Pointer, ComparePDof> mDofSet;
        std::map<Dof::Pointer, std::complex<double>, ComparePDof> mPrescribedFixedValue; // Prescribed value of each fixed DOF ( local coordinates )

	    ColdPlasma::Pointer mpColdPlasma;

        AbsorbingLayer::Pointer mpAbsorbingLayer;   // empty without <problem_name>-20.dat

        ComplexSolver::Pointer mpLinearSolver;

	    String mExternalSolverPath;
	    String mBaseFileName;

        const String mDefaultInputFileName;
        const String mDefaultOutputFileName;
    
        Vector<int> mNeighbourElements;
        Vector<int> mDisctAVNodes     ;

        Vector< Vector<int> > mVolIntg_Nodes;
        Vector< Vector<int> > mSrfIntg_Nodes;

        Vector< Vector<double> > mPlaneWavesParameters;
        Vector< Vector<double> > mSurfInt_NonSmooth_E_Electrostatic;

        std::map<int, Vector< Vector<int> > > mVolIntg_Elements;
        std::map<int, Vector< Vector<int> > > mSrfIntg_Elements;

	    std::map<double, double> mVolume_m3;
        std::map<double, double> mSurfce_m2;

        std::map<double, std::complex<double> > mInputPorts;
	    std::map<double, std::complex<double> > mProjection;
        std::map<double, std::complex<double> > mNormalization;
	    std::map<double, std::complex<double> > mProjectionNormalized;
	    
	    std::map<double, Vector< std::complex<double> > > mVolIntg_E;
	    std::map<double, Vector< std::complex<double> > > mVolIntg_H;
	    std::map<double, Vector< std::complex<double> > > mVolIntg_B;
	    std::map<double, Vector< std::complex<double> > > mVolIntg_J;
        std::map<double, Vector< std::complex<double> > > mVolIntg_F;
                                 
	    std::map<double, Vector< std::complex<double> > > mSrfIntg_E;
        std::map<double, Vector< std::complex<double> > > mSrfIntg_H;
        std::map<double, Vector< std::complex<double> > > mSrfIntg_B;
        std::map<double, Vector< std::complex<double> > > mSrfIntg_J;
        std::map<double, Vector< std::complex<double> > > mSrfIntg_S;
    
        std::map<double, Vector<double> > mVolIntg_E_Electrostatic;
        std::map<double, Vector<double> > mSrfIntg_E_Electrostatic;

	    std::map<unsigned int, double> mSingular   ;
        std::map<unsigned int, double> mNSingular2L;
        std::map<unsigned int, double> mNSingular3L;
        std::map<unsigned int, double> mNSingular4L;
	    std::map<unsigned int, double> mNSingular5L;
        std::map<unsigned int, double> mNSingular6L;

        std::map<unsigned int, double               > mFix_Static_Voltage;
        std::map<unsigned int, std::complex<double> > mFix_FullWv_Current;
        std::map<unsigned int, std::complex<double> > mFix_FullWv_Voltage;
        std::map<unsigned int, std::complex<double> > mFix_FullWv_Voltage_Input;   // ERMES 20.0.6: prescribed voltage phi ( phasor )
        
	    std::map<unsigned int, Vector< Vector<unsigned int> > > mEdgeHONodes;
        std::map<unsigned int, Vector< Vector<unsigned int> > > mFaceHONodes;
	    std::map<unsigned int, Vector< Vector<unsigned int> > > mVolmHONodes;
    
        std::map<unsigned int, Vector< Vector<double> > > mSetContactNormals;
    
	    std::map<unsigned int, Vector<double> > mContactNormals;
	    std::map<unsigned int, ContactPairData> mContactPairs  ;
    
	    std::map<unsigned int, unsigned short int> mTempNodeProperties;
	    std::map<unsigned int, unsigned int>       mTempContactPairs  ;
    
	    std::map<unsigned int, Vector<double> > tmp_rJ;
	    std::map<unsigned int, Vector<double> > tmp_iJ;
    
        std::map<unsigned int, Vector<double> > tmp_ist_rJ;
	    std::map<unsigned int, Vector<double> > tmp_ist_iJ;

        // ERMES 20.0.6 ( Imp_J_charge On ): nodes shared by the impressed currents and a conductor that is not a J source region. At these
        // nodes the nodal J is the impressed J only, as at nodes with a prescribed current, so that the current entering the conductor is
        // not counted twice ( impressed J of the source side + sigma E of the conductor side ).
        std::set< std::array<int,4> > mJSourceElementKeys;   // Sorted corner nodes of J source elements and imported element J
        std::set< unsigned int >      mImportedNodalJNodes;  // Nodes with a non-zero imported nodal J
        std::set< unsigned int >      mJInterfaceNodes;      // Nodes of the impressed J / conductor interface

        static std::array<int,4> Tetrahedron_Key( const int* NodesId )
        {
            std::array<int,4> Key = {{ NodesId[ 0 ], NodesId[ 1 ], NodesId[ 2 ], NodesId[ 3 ] }};
            std::sort( Key.begin(), Key.end() );
            return Key;
        }

        std::map<unsigned int, Vector<double> > mNormals   ;
        std::map<unsigned int, Vector<double> > mCtCNormals;

        std::map<unsigned int, Vector< Vector<int> > > mPBCFrontElements;
	    std::map<unsigned int, Vector< Vector<int> > > mPBCBackElements ;
    
	    std::map<unsigned int, Vector< Vector<int> > > mPBCRightElements;
        std::map<unsigned int, Vector< Vector<int> > > mPBCLeftElements ;

        std::map<unsigned int, Vector< Vector<double> > > mSetPECnormals;
	    std::map<unsigned int, Vector< Vector<double> > > mSetPMCnormals;
	    std::map<unsigned int, Vector< Vector<double> > > mSetTECnormals;

        // 'E' = PEC | 'H' = PMC | 'T' = TEC
        std::map<unsigned int, char> mType_Of_BC_Normal;
    
	    std::map<unsigned int, int> mPBC_NodeNodePairs_Front;
	    std::map<unsigned int, int> mPBC_NodeNodePairs_Right;

        std::fstream mExportCurrentFile;

        std::complex<double> mComplexFrequency;

        std::complex<double> mExp_jPha_FB;
        std::complex<double> mExp_jPha_RL;

        // ERMES 20.0.6: periodic boundary conditions with a complex phase factor exp(j*phase) ( phase not a multiple of pi ). The
        // eliminated node ( Front, Right ) is u_e = T u_k with T = exp(j*phase) ( times a rotation in cyclic symmetry ). The face
        // integrals of the weak form cancel only if the test functions carry the conjugate phase, so the rows of the eliminated node
        // are multiplied by conj( exp(j*phase) ) = Inv(T), not by Trans(T) as before ( 30 % - 90 % errors in 3D tests ). The system
        // is then non-symmetric: full matrix storage and solvers ( see Assemble_ElementMatrix_to_Global_Symmetric,
        // Generate_LinearSolver_FullWave, Set_PBC ). For a real phase factor ( 0, pi ) Inv(T) = Trans(T) and nothing changes.
        bool Is_PBC_NonSymmetric() const { return mPBC_NonSymmetric; }

        // Set in Generate_PBC_Element for each PBC element whose phase factor is complex ( |sin(phase)| > 1e-12 )
        bool mPBC_NonSymmetric = false;

        // Factor of the rows of an eliminated PBC node: conj( Exp_jPha ) for a non-symmetric PBC system, Exp_jPha ( real ) otherwise
        std::complex<double> PBC_RowFactor( const std::complex<double>& Exp_jPha ) const
        {
            return Is_PBC_NonSymmetric() ? std::conj( Exp_jPha ) : Exp_jPha;
        }

	    unsigned int mItSolverNumThreads = 0;

        double mProblemFrequency = 0.0;

        // Power balance: absorbed power per volume, net power in per boundary, boundaries carrying a source
        std::map<unsigned int, double> mPwr_Abs_Vol;
        std::map<unsigned int, double> mPwr_In_Srf ;
        std::map<unsigned int, bool  > mPwr_Src_Srf;

        double mPwr_In_JSrc = 0.0;
        double mPwr_In_Volt = 0.0;   // with potentials: power in through the nodes with a prescribed voltage

        unsigned int mPwr_Skipped = 0;

        bool mPowerBalanceOn;
        bool mPwr_File_Started;

        double mGeoTolerance   = 0.0;
        double mLL2P_hk_factor = 0.0;

        bool mImp_J_charge   = false;   // ERMES 20.0.6: GiD option Imp_J_charge ( charge of the impressed currents in the AV weak forms )
        bool mPotentials     = false;
        bool mAVContinuity   = false;
        bool mLL2PSmoothing  = false;
        bool mResultsOnNodes = false;

        bool mComplxFreqMode = false;
		bool mEdgeElementsOn = false;
        bool mEDGE_stabilize = false;
        bool mRMED_stabilize = false;

        bool mFrequencySweep = false;

        // ERMES 20.0.6: charge of the impressed currents
        bool  mJChargeReported;                                       // Diagnostic accumulated and printed only once ( first build )
        bool  mFullWvVoltageIgnored;                                  // ERMES 20.0.6: warning already printed ( voltages with AV potentials Off )

        double mJChargeScale;                                         // Sum of |grad(lambda_i) . int_K J| over elements and vertices

        std::map< int,          std::complex<double> > mJChargeRow;   // Assembled scalar source per phi' equation
        std::map< unsigned int, std::complex<double> > mJChargeNode;  // Scalar source per node ( E field formulations, not assembled )

        bool mImportRobinBCs = false;
        bool mImportCurrents = false;
        bool mImportEleMatrx = false;
        bool mExportFields   = false;

	    bool mNormalsGeomAvg   = false;
	    bool mNormalsAreaWtd   = false;
        bool mIsRightPBCTilted = false;

	    bool mSetAllFzoToZero = false;
	    bool mSetAllFxyToZero = false;
	    bool mAxisymmetric    = false;

	    bool mColdPlasmaMode    = false;
        bool mElectrostaticMode = false;
        bool mFullWaveMode      = false;

	    bool mSolveWithExternal         = false;
        bool mA_matrix_aux_Required     = false;
        bool mA_matrix_aux_new_Required = false;   // Build_B mode with imported Robin boundary conditions

	    bool mReleaseSolutionMode = false;
	    bool mDebugSolutionMode   = false;
        bool mBuildBSolutionMode  = false;
        bool mReadXSolutionMode   = false;

	    bool mWriteSolutionEveryStep = false;
	    bool mWriteSolutionFinalStep = false;
	    bool mReadFileInitialGuess   = false;
    
	    bool mOutputFileFormatIsBIN   = false;
	    bool mOutputFileFormatIsASCII = false;

	    int mSystemSize   = 0;
        int mResultsOnGPs = 0;
        int mElementOrder = 0;

        int mNonSmooth_Surf_Counter;
    };
}

#endif


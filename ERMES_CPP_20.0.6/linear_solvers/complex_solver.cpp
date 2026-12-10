
#include <iostream>
#include <cmath>
#include <string>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include "complex_solver.h"

#if defined(_WIN32)
    #ifndef NOMINMAX
        #define NOMINMAX
    #endif
    #include <windows.h>
    #include <psapi.h>
#else
    #include <unistd.h>
    #include <sys/resource.h>
#endif

namespace Kratos
{
#if !defined(_WIN32)
    //*********************************************************************
    //* - Value in bytes of a "Name:   1234 kB" line of /proc/self/status ( 0 if not found )
    //*********************************************************************
    static double ProcStatusBytes( const char* Name )
    {
        std::ifstream File( "/proc/self/status" );
        std::string   Line;

        while( std::getline( File, Line ) )
        {
            if( Line.compare( 0, std::string(Name).size(), Name ) == 0 )
            {
                std::istringstream Stream( Line.substr( std::string(Name).size() ) );
                double kB = 0.0;
                Stream >> kB;
                return kB * 1024.0;
            }
        }
        return 0.0;
    }
#endif

    //*********************************************************************
    //* - Memory available to ERMES ( bytes, 0 if unknown ) and the kind of limit
    //*********************************************************************
    double ComplexSolver::MemoryLimitBytes( std::string& Kind )
    {
        double Limit = 0.0;
        Kind = "unknown";

#if defined(_WIN32)
        MEMORYSTATUSEX Status;
        Status.dwLength = sizeof( Status );
        if( GlobalMemoryStatusEx( &Status ) ){ Limit = (double) Status.ullTotalPhys; Kind = "physical memory"; }

        // Job object ( e.g. a batch system or a memory cap set by the user ): limits the committed memory
        JOBOBJECT_EXTENDED_LIMIT_INFORMATION Job;
        if( QueryInformationJobObject( NULL, JobObjectExtendedLimitInformation, &Job, sizeof( Job ), NULL ) )
        {
            double JobLimit = 0.0;
            if( Job.BasicLimitInformation.LimitFlags & JOB_OBJECT_LIMIT_PROCESS_MEMORY ) JobLimit = (double) Job.ProcessMemoryLimit;
            if( Job.BasicLimitInformation.LimitFlags & JOB_OBJECT_LIMIT_JOB_MEMORY )
            {
                if( JobLimit == 0.0 || (double) Job.JobMemoryLimit < JobLimit ) JobLimit = (double) Job.JobMemoryLimit;
            }
            if( JobLimit > 0.0 && ( Limit == 0.0 || JobLimit < Limit ) ){ Limit = JobLimit; Kind = "job memory limit"; }
        }
#else
        const long Pages    = sysconf( _SC_PHYS_PAGES );
        const long PageSize = sysconf( _SC_PAGE_SIZE  );
        if( Pages > 0 && PageSize > 0 ){ Limit = (double) Pages * (double) PageSize; Kind = "physical memory"; }

        // cgroup v2 ( containers, batch systems )
        std::ifstream CGroup( "/sys/fs/cgroup/memory.max" );
        std::string   Value;
        if( CGroup >> Value && Value != "max" )
        {
            const double CGroupLimit = atof( Value.c_str() );
            if( CGroupLimit > 0.0 && ( Limit == 0.0 || CGroupLimit < Limit ) ){ Limit = CGroupLimit; Kind = "cgroup memory limit"; }
        }

        // Address space limit ( ulimit -v )
        struct rlimit RLimit;
        if( getrlimit( RLIMIT_AS, &RLimit ) == 0 && RLimit.rlim_cur != RLIM_INFINITY )
        {
            const double ASLimit = (double) RLimit.rlim_cur;
            if( Limit == 0.0 || ASLimit < Limit ){ Limit = ASLimit; Kind = "address space limit"; }
        }
#endif
        return Limit;
    }

    //*********************************************************************
    //* - Memory in use now, counted as the limit of that kind counts it ( bytes, 0 if unknown )
    //*********************************************************************
    double ComplexSolver::MemoryInUseBytes( const std::string& Kind )
    {
#if defined(_WIN32)
        PROCESS_MEMORY_COUNTERS Counters;
        if( !GetProcessMemoryInfo( GetCurrentProcess(), &Counters, sizeof( Counters ) ) ) return 0.0;

        // A job limit counts committed memory; physical memory is counted by the working set
        return ( Kind == "job memory limit" ) ? (double) Counters.PagefileUsage : (double) Counters.WorkingSetSize;
#else
        return ( Kind == "address space limit" ) ? ProcStatusBytes( "VmSize:" ) : ProcStatusBytes( "VmRSS:" );
#endif
    }

    //*********************************************************************
    //* - Peak memory of this process so far ( bytes, 0 if unknown )
    //*********************************************************************
    double ComplexSolver::PeakMemoryBytes( const std::string& Kind )
    {
#if defined(_WIN32)
        PROCESS_MEMORY_COUNTERS Counters;
        if( !GetProcessMemoryInfo( GetCurrentProcess(), &Counters, sizeof( Counters ) ) ) return 0.0;
        return ( Kind == "job memory limit" ) ? (double) Counters.PeakPagefileUsage : (double) Counters.PeakWorkingSetSize;
#else
        return ( Kind == "address space limit" ) ? ProcStatusBytes( "VmPeak:" ) : ProcStatusBytes( "VmHWM:" );
#endif
    }

    //*********************************************************************
    //* - Initializing private properties
    //*********************************************************************    
    ComplexSolver::ComplexSolver( unsigned int NumThreads, unsigned int MaxIterations, unsigned int StepIterations, double Tolerance, String& Precond )
    {
        mNumThreads      = NumThreads;
		mMaxIterations   = MaxIterations;
		mStepIterations  = StepIterations;
        mTolerance       = Tolerance; 
        mResidualNorm    = 0.0;
		mResEstimation   = 0.0;
        msPreconditioner = Precond;

		mWriteSolutionEveryStep = false;
    }

    //*********************************************************************
    //* - Show info
    //*********************************************************************    
    void ComplexSolver::PrintInfo()
    {
        // ERMES 20.0.6: mResidualNorm is the true residual ||b - A*x|| of the original system after the iterations, and the iterative
        // solvers set mResEstimation to the true relative residual ||b - A*x|| / ||b||, which decides convergence ( see complex_solver.h )
        const double TrueRelResidual = ( mBNorm != 0.00 ) ? ( mResidualNorm / mBNorm ) : 0.00;

        const bool Breakdown = !std::isfinite( mResEstimation ) || !std::isfinite( mResidualNorm );

        if (mBNorm == 0.00)
        {
            std::cout << "!!!!!!!!!!!!!!! ||b|| = 0 !!!!!!!!!!!!!!!" << std::endl;
        }
        else if ( Breakdown )
        {
            // NaN / Inf: previous versions reported this case as "CONVERGENCE ACHIEVED" because NaN > tol is false
            std::cout << "!!!!!!!!!!! SOLVER BREAKDOWN ( NaN / Inf ) !!!!!!!!!!!" << std::endl;
			std::cout << std::endl;
            std::cout << "||b||             = " << mBNorm          << std::endl;
            std::cout << "||Ax-b||          = " << mResidualNorm   << std::endl;
			std::cout << "Solver estimation = " << mResEstimation  << std::endl;
        }
        else if (mResEstimation > mTolerance)
        {
            std::cout << "!!!!!!!!!!! NO CONVERGENCE !!!!!!!!!!!" << std::endl;
			std::cout << std::endl;
            std::cout << "||b||             = " << mBNorm          << std::endl;
            std::cout << "||Ax-b||          = " << mResidualNorm   << std::endl;
            std::cout << "||Ax-b||/||b||    = " << TrueRelResidual << std::endl;
        }
        else
        {
            std::cout << "--------> CONVERGENCE ACHIEVED <-------- " << std::endl;  
            std::cout << std::endl;
            std::cout << "||b||             = " << mBNorm          << std::endl;
            std::cout << "||Ax-b||          = " << mResidualNorm   << std::endl;
            std::cout << "||Ax-b||/||b||    = " << TrueRelResidual << std::endl;
        }

        std::cout << std::endl;
        std::cout << "Max. iterations: " << mMaxIterations << std::endl;
        std::cout << "Tolerance      : " << mTolerance     << std::endl;
        std::cout << "Problem size   : " << mProblemSize   << std::endl;
        std::cout << std::endl;
        std::cout << "Iterations     : " << mIterationNumber                      << std::endl;
        std::cout << "Time spent     : " << difftime(mcEnd,mcStart) << " seconds" << std::endl;
        std::cout << std::endl; 
    }

    //***********************************************************
    //* - Initialization of iterative solver
    //***********************************************************
    bool ComplexSolver::IniSolver( const char* SolverName, ComplexMatrixType& A, ComplexVectorType& b )
    {
        // The direct solver ( "Direct sparse LU..." ) uses no preconditioner
        const bool Direct = ( std::string( SolverName ).find( "Direct" ) != std::string::npos );

        std::cout << ( Direct ? "Direct solver   : " : "Iterative solver: " ) << SolverName << std::endl;

        if( !Direct ) std::cout << "Preconditioner  : " << msPreconditioner << std::endl;
        std::cout << std::endl;

        mProblemSize     = b.size();
        mIterationNumber = 0;
        mInfoCount       = 0;
 
        time(&mcStart);

        mBNorm = sqrt(cTwoNorm(b));

        if (mBNorm == 0.00) 
        {
            time(&mcEnd);
            return false;
        }

        return true;
    }

	//***********************************************************
    //* - Write the x_vector every step iteration
    //***********************************************************
    void ComplexSolver::SetWriteStepResult( bool ToWriteStepResult )
    {
		mWriteSolutionEveryStep = ToWriteStepResult;
    }

    //*********************************************************************
    //* - ERMES 20.0.6: true relative residual ||b - A x|| / ||b|| of the original system ( see complex_solver.h )
    //*********************************************************************
    double ComplexSolver::TrueRelativeResidual( DisplayStorage Storage, ComplexMatrixType& A, ComplexMatrixType* pA_aux,
                                                ComplexVectorType& b, ComplexVectorType& x, const std::vector<ComplexType>* pDiag )
    {
        const int n = (int) b.size();

        ComplexVectorType xo( x ), bo( b ), Ax( n ), Aux( n );

        // Scaled system: x = P y, b = inv(P) ( P b )
        if( pDiag != NULL )
        {
            for( int i = 0 ; i < n ; ++i )
            {
                xo[ i ] = x[ i ] * (*pDiag)[ i ];
                bo[ i ] = b[ i ] / (*pDiag)[ i ];
            }
        }

        if     ( Storage == STORAGE_SYMM ) cMultSymm( A, xo, Ax, mNumThreads );
        else if( Storage == STORAGE_FULL ) cMultFull( A, xo, Ax, mNumThreads );
        else
        {
            cMultHerm( A, xo, Ax, mNumThreads );

            if( Storage == STORAGE_HERM_SYMM ) cMultSymm( *pA_aux, xo, Aux, mNumThreads );
            else                               cMultFull( *pA_aux, xo, Aux, mNumThreads );

            cAdd( Aux, Ax );
        }

        double BNorm = sqrt( cTwoNorm( bo ) );

        cDeduct( bo, Ax );

        return ( BNorm != 0.0 ) ? sqrt( cTwoNorm( Ax ) ) / BNorm : 0.0;
    }

    //*********************************************************************
    //* - ERMES 20.0.6: check after each iteration ( see complex_solver.h ). Returns true if the true residual is below the tolerance.
    //*********************************************************************
    bool ComplexSolver::IterationCheck( double Estimate, double& TolEstimate, DisplayStorage Storage, ComplexMatrixType& A, ComplexMatrixType* pA_aux,
                                        ComplexVectorType& b, ComplexVectorType& x, const std::vector<ComplexType>* pDiag )
    {
        const bool Display = ( mInfoCount >= mStepIterations );
        const bool Trigger = std::isfinite( Estimate ) && ( Estimate <= TolEstimate );

        if( !Display && !Trigger ) return false;

        const double TrueRel = TrueRelativeResidual( Storage, A, pA_aux, b, x, pDiag );

        if( Display )
        {
            std::cout << "it = " << mIterationNumber << "   res = " << TrueRel;

            mInfoCount = 0;

            if( mWriteSolutionEveryStep )
            {
                if( pDiag != NULL )
                {
                    ComplexVectorType xo( x );

                    for( int i = 0 ; i < (int) xo.size() ; ++i ) xo[ i ] *= (*pDiag)[ i ];

                    WriteStepResultsInFile( xo );
                }
                else
                {
                    WriteStepResultsInFile( x );
                }

                std::cout << "     <Write result on file done>";
            }

            std::cout << std::endl;
        }

        if( TrueRel <= mTolerance ) return true;

        // The recursive estimate has drifted below the true residual: tighten its threshold and continue
        if( Trigger && ( TrueRel > 0.0 ) ) TolEstimate *= 0.5 * mTolerance / TrueRel;

        return false;
    }

    //***********************************************************
    //* - Finishing iterative solver
    //***********************************************************
    void ComplexSolver::FinishSolver()
    {
        time(&mcEnd);
        std::cout << std::endl;
        PrintInfo();

        // A NaN/Inf solution is useless: stop with a failure status instead of writing garbage results
        if( ( mBNorm != 0.00 ) && ( !std::isfinite( mResEstimation ) || !std::isfinite( mResidualNorm ) ) )
        {
            std::cout << "ERMES analysis stopped with an error." << std::endl;
            std::cerr << "ERMES error: iterative solver breakdown ( NaN / Inf )" << std::endl;
            exit( EXIT_FAILURE );
        }

        // ERMES 20.0.6: a solve that ran out of iterations used to write the fields and end with status 0, as if it had converged.
        // The fields are still written ( useful to inspect the problem ), but the run now ends with exit status 2 ( ERMES_EXIT_NOT_CONVERGED ).
        if( ( mBNorm != 0.00 ) && ( mResEstimation > mTolerance ) )
        {
            NotConvergedCount()++;

            std::cout << "WARNING:"                            << std::endl;
            std::cout << "The linear system did not converge." << std::endl;
            std::cout << "ERMES will end with exit status 2."  << std::endl;
            std::cout << std::endl;
        }
    }

}
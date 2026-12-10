

#if !defined(COMPLEX_SOLVER_H_INCLUDED)
#define  COMPLEX_SOLVER_H_INCLUDED

#include <complex>
#include <time.h>

#include <memory>

#include "../includes/vector.h"
#include "../includes/csr_matrix.h"
#include "../includes/kratos_string.h"
#include "complex_matrix_operations.h"

#include "../ERMES/Utils/MatrixFileWritting.h"

namespace Kratos
{
    //*********************************************************************
    //* - Base class for complex solvers. 
    //*********************************************************************    
    class ComplexSolver 
    {
        public:

            typedef std::shared_ptr<ComplexSolver> Pointer;

            typedef std::complex<double> ComplexType;

            typedef CSRMatrix<ComplexType> ComplexMatrixType;

            typedef Vector<ComplexType> ComplexVectorType;

            ComplexSolver(unsigned int NumThreads, unsigned int MaxIterations, unsigned int StepIterations, double Tolerance, String& Precond);
    
            virtual void Solve         ( ComplexMatrixType& A,                           ComplexVectorType& b, ComplexVectorType& x ){};
            virtual void Solve_HermSymm( ComplexMatrixType& A, ComplexMatrixType& A_aux, ComplexVectorType& b, ComplexVectorType& x ){};
            virtual void Solve_HermFull( ComplexMatrixType& A, ComplexMatrixType& A_aux, ComplexVectorType& b, ComplexVectorType& x ){};

            virtual ~ComplexSolver(){}

            virtual void PrintInfo();

            bool IniSolver( const char* SolverName, ComplexMatrixType& A, ComplexVectorType& b );

            void SetWriteStepResult( bool ToWriteStepResult );

            void FinishSolver();

            // ERMES 20.0.6: number of iterative solves of this run that did not reach the tolerance ( main() returns status 2 if > 0 )
            static int& NotConvergedCount(){ static int Count = 0; return Count; }

            // Memory available to ERMES in bytes ( 0 if unknown ): the smallest of the physical memory, a job object
            // limit ( Windows ), the address-space limit ( ulimit -v ) and the cgroup limit ( Linux ). Kind names it.
            static double MemoryLimitBytes( std::string& Kind );

            // Memory in use now, measured the way the limit of that Kind counts it ( 0 if unknown )
            static double MemoryInUseBytes( const std::string& Kind );

            // Peak memory of this process so far, counted the same way ( 0 if unknown )
            static double PeakMemoryBytes( const std::string& Kind );

        protected:

            double mTolerance;
            double mResidualNorm;
            double mBNorm;
            double mResEstimation;


            // ERMES 20.0.6: all the iterative solvers ( BiCG, QMR and their cold plasma versions, with and without preconditioner ) use
            // the true relative residual ||b - A x|| / ||b|| of the original system:
            // - it is printed every Iteration_step iterations;
            // - it is the stopping test: a solve converges when it is below the tolerance, otherwise it runs up to Max_iterations;
            // - it decides the final status ( FinishSolver: converged, or not converged with exit status 2 ).
            // It is computed every Iteration_step iterations and whenever the recursive estimate of the solver falls below its
            // threshold; if the true residual is still above the tolerance, the threshold of the estimate is tightened. The recurrences
            // of the solvers are not changed.
            enum DisplayStorage { STORAGE_SYMM, STORAGE_FULL, STORAGE_HERM_SYMM, STORAGE_HERM_FULL };

            // True relative residual. Storage: matrix-vector product of the solver. Diag != NULL: x and b are the diagonally scaled
            // y = inv(P) x and P b ( P = Diag ), and the residual of the original system is computed from them.
            double TrueRelativeResidual( DisplayStorage Storage, ComplexMatrixType& A, ComplexMatrixType* pA_aux,
                                         ComplexVectorType& b, ComplexVectorType& x, const std::vector<ComplexType>* pDiag = NULL );

            // Called after each iteration ( after mIterationNumber++ and mInfoCount++ ). Estimate: recursive relative residual of the
            // solver; TolEstimate: its threshold ( initially the tolerance ). Prints the true residual every Iteration_step iterations
            // ( and writes the step solution if requested ). Returns true if the true residual is below the tolerance.
            bool IterationCheck( double Estimate, double& TolEstimate, DisplayStorage Storage, ComplexMatrixType& A, ComplexMatrixType* pA_aux,
                                 ComplexVectorType& b, ComplexVectorType& x, const std::vector<ComplexType>* pDiag = NULL );

            unsigned int mNumThreads;
            unsigned int mMaxIterations;
            unsigned int mStepIterations;
            unsigned int mIterationNumber;
            unsigned int mProblemSize;

            unsigned short int mInfoCount;

            bool mWriteSolutionEveryStep;

            time_t mcStart;
            time_t mcEnd;

            String msPreconditioner;

    };
}

// Exit status of a run that finished and wrote its results, but where a linear solve did not reach the tolerance ( ComplexSolver::NotConvergedCount )
#define ERMES_EXIT_NOT_CONVERGED 2

#endif 
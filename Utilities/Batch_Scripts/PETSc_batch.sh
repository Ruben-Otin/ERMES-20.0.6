###################################################################################################
# - Example of a direct call to ERMESPETScSolver from Linux bash ( see also
#   External_Solvers/PETSc_Solvers/ERMES2PETSc.sh, the recommended way ).
###################################################################################################

# Set GiD problem path
MY_PATH=$HOME/Simulations/ProblemName.gid/

# Set PETSc files paths
MPI_EXE=$PETSC_DIR/lib/petsc/bin/petscmpiexec
PETSC_EXE=$MY_PATH/PETSc/ERMESPETScSolver
SOLVER_INFO=$MY_PATH/PETSc/SolverInfo.info

# PETSc solver type and options
PETSC_SOLVER='-ksp_type richardson -pc_type lu -pc_factor_mat_solver_type mumps'
SOLVER_PARAMETERS='-ksp_max_it 1 -ksp_monitor_true_residual -memory_view -log_view'

# Run PETSc solver 
$MPI_EXE -n 36 $PETSC_EXE $PETSC_SOLVER $SOLVER_PARAMETERS -ermes_folder $MY_PATH > $SOLVER_INFO

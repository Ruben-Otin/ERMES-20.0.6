###################################################################################################
# - Example of batch script to run ERMES on Linux bash.
###################################################################################################

# Set paths
ERMES_EXE=$HOME/GiDx64/gid-15.0.4/problemtypes/ERMES_20.0.6/ERMES.gid/execs/unix/ERMES_20.0.6
PROBLEM_NAME=GiDProblemName
PROBLEM_PATH=$HOME/Projects/$PROBLEM_NAME.gid
SOLVER_PATH=$HOME/Projects/PETSc

# Set working directory
cd $PROBLEM_PATH

# Execute ERMES ( non-zero exit status on error, 2 if the linear solver did not converge; stderr also goes to the .info file )
$ERMES_EXE $PROBLEM_NAME > $PROBLEM_PATH/$PROBLEM_NAME.info 2>&1 || { st=$?; echo "ERMES failed ( exit status $st; 2 = linear solver did not converge, fields written ), see $PROBLEM_NAME.info"; exit 1; }

# Solve the system with PETSc ( ERMES "External_solver" with empty settings writes the system and stops )
bash $SOLVER_PATH/ERMES2PETSc.sh >> $PROBLEM_PATH/$PROBLEM_NAME.info || { echo "PETSc solver failed, see $PROBLEM_NAME.info"; exit 1; }
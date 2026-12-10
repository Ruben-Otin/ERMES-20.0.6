#!/bin/bash

# SLURM job: builds the model with problem_generator.py and runs ERMES

#SBATCH -J MAST-U

#SBATCH -p cpu

#SBATCH --nodes=8
#SBATCH --ntasks-per-node=32
#SBATCH --mem=330GB 

#SBATCH --output=%j_output.txt 
#SBATCH --error=%j_error.txt   

#SBATCH --time=36:00:00

###################################################################################################

source ~/.bashrc

export SLURM_NTASKS=256

GID_PATH=/lustre/home/rotin/GiDx64/gid-15.0.4

ERMES_EXE=$GID_PATH/problemtypes/ERMES_20.0.6/ERMES.gid/execs/unix/ERMES_20.0.6

###################################################################################################

WORK_PATH=$HOME/projects/MAST-U

cd $WORK_PATH

# problem_generator.py: geometry + mesh (GiD) and plasma files only;
# ERMES is run by this script, below (RUN_ERMES=0)
export GID_EXE=$GID_PATH/gid_offscreen
export ERMES_EXE
export RUN_ERMES=0

# Case parameters ( see the header of problem_generator.py )
FREQ=28e9
TOR=20
POL=20
EPOL=O                 # O or X
MESH=0.003
ETYP=RME_1st
SOLV=Direct_solver     # Direct_solver or External_solver

python3 problem_generator.py $FREQ $TOR $POL $EPOL $MESH $ETYP $SOLV || { echo "problem_generator.py failed"; exit 1; }

###################################################################################################

# Same as Problem_Name in problem_generator.py ('MASTU-2D-t<tor>_p<pol>_e<O|X>'; TOR and POL written
# as Python's %g writes them, e.g. 20 and not 20.0)
PROBLEM_NAME=MASTU-2D-t${TOR}_p${POL}_e${EPOL^^}

PROBLEM_PATH=$WORK_PATH/$PROBLEM_NAME.gid

cd $PROBLEM_PATH

# ERMES returns a non-zero exit status on error ( 2 = linear solver did not converge ); stderr also goes to the .info file
$ERMES_EXE $PROBLEM_NAME > $PROBLEM_PATH/$PROBLEM_NAME.info 2>&1 || { st=$?; echo "ERMES failed ( exit status $st; 2 = linear solver did not converge, fields written ), see $PROBLEM_NAME.info"; exit 1; }

###################################################################################################

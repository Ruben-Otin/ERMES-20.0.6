************************************************************************************
* ERMES 20.0.6 - Graphical user interface and documentation
************************************************************************************
* Ruben Otin
*
* United Kingdom Atomic Energy Authority (UKAEA)
*
* E-mail: ruben.otin@ukaea.uk
*
* Oxford (UK) - December 2026
************************************************************************************

This folder contains the ERMES 20.0.6 graphical user interface and documentation.

To install ERMES 20.0.6 follow these steps:

1) Download and install GiD (https://www.gidsimulation.com/).

2) Copy&Paste the whole "ERMES_20.0.6" folder in the "problemtypes" folder of GiD.

3) Restart GiD and select Data -> Problem type -> ERMES_20.0.6 -> ERMES.

The folder "\Documents" contains the ERMES 20.0.6 manual, license information and
auxiliary scripts:

   \Documents\Manual            ERMES 20.0.6 user manual ( PDF and LaTeX sources ).
   \Documents\License           ERMES license.
   \Documents\Batch_Scripts     Examples of batch scripts for Linux, SLURM clusters and
                                GiD in offscreen mode.
   \Documents\Import_Scripts    Examples of how to generate the files of the imported
                                Robin conditions ( IRBC_Scripts ), imported element
                                matrices ( IVEM_Scripts ) and imported currents
                                ( Current_J_Scripts ).
   \Documents\Plasma_Scripts    Cold plasma module: Python scripts that convert EQDSK
                                equilibria into ERMES plasma files and build complete
                                models, with sample EQDSK files ( EQDSK_Samples ) and
                                sample plasma files ( Plasma_Samples ). See its README.md.

The folder "\ERMES.gid" contains the ERMES 20.0.6 problemtype for GiD and its
executables for Windows and Linux.

The folder "\External_Solvers" contains documentation and examples of scripts to
interface ERMES 20.0.6 with the solver libraries PETSc ( PETSc_Solvers ) and Python
NumPy / SciPy ( NumPy_Solvers ).

The mesh refiner, the results filter, the Scotty / Gaussian beam to GiD scripts and the
early Python interface to PETSc are not part of the problemtype: they are in the
"Utilities" folder of the ERMES 20.0.6 package, together with copies of the scripts above.

------------------------------------------------------------------------------------
Changes in ERMES 20.0.6: see RELEASE_NOTES_20.0.6.txt in this folder.
------------------------------------------------------------------------------------

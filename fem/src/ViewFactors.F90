!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
! *
! *  This program is free software; you can redistribute it and/or
! *  modify it under the terms of the GNU General Public License
! *  as published by the Free Software Foundation; either version 2
! *  of the License, or (at your option) any later version.
! *
! *  This program is distributed in the hope that it will be useful,
! *  but WITHOUT ANY WARRANTY; without even the implied warranty of
! *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! *  GNU General Public License for more details.
! *
! *  You should have received a copy of the GNU General Public License
! *  along with this program (in file fem/GPL-2); if not, write to the
! *  Free Software Foundation, Inc., 51 Franklin Street, Fifth Floor,
! *  Boston, MA 02110-1301, USA.
! *
! *****************************************************************************/
!
!/******************************************************************************
! *
! * ELMER/FEM Viewfactor computation
! *
! ******************************************************************************
! *
! *  Authors: Juha Ruokolainen
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 02 Jun 1997
! *
! *****************************************************************************/

!> \ingroup Programs
!> \{

!> \defgroup ViewFactors Program ViewFactors
!> \{

!------------------------------------------------------------------------------
!> A separate program that computes the view factors to an external file.
!> This file is later used within the ElmerSolver. If the view factor files
!> do not exist, a system call for this program is performed.
!------------------------------------------------------------------------------

   PROGRAM ViewFactors

     USE ViewFactorUtils, ONLY : ComputeViewFactors, ViewFactorThreads
     USE DefUtils
     USE ParallelUtils, ONLY : ParallelInit, ParallelFinalize
     USE MeshTransform, ONLY : RigidMeshMapping
     USE MainUtils, ONLY : AddEquationBasics, AddEquationSolution, SingleSolver

     IMPLICIT NONE

!------------------------------------------------------------------------------
!    Local variables
!------------------------------------------------------------------------------
     TYPE(Model_t), POINTER :: Model
     TYPE(Mesh_t),  POINTER  :: Mesh

     TYPE(Solver_t), POINTER :: RadSolver

     ! misc variables
     ! --------------
     CHARACTER(:), ALLOCATABLE :: str, MeshDirName, FactorsSuffix
     CHARACTER(LEN=MAX_NAME_LEN) :: ModelName
     LOGICAL :: DoRadiators, DoMapping, Found, Radiation
     INTEGER :: i,k

     ! .TRUE. only when InitMPI() really took MPI up.  ELMER_NO_MPI leaves it
     ! down, and MPI must then not be touched again on the way out either.
     LOGICAL :: MPIInitDone = .FALSE.

     CHARACTER(*), PARAMETER :: Caller = 'ViewFactors'
!------------------------------------------------------------------------------
     ! MPI initialisation — must come before any Elmer or MPI calls.
     ! Sets ParEnv%MyPE, ParEnv%PEs and ELMER_COMM_WORLD.
     CALL InitMPI()
     ! Only the first task writes the messages, except for the errors
     IF( ParEnv % MyPE > 0 ) OutputPE = -1
     CALL Info( Caller, ' ', Level=3 )
     CALL Info( Caller, '==================================================', Level=3 )
     CALL Info( Caller, ' E L M E R  V I E W F A C T O R S,  W E L C O M E',  Level=3  )
     CALL Info( Caller, '==================================================', Level=3 )

!------------------------------------------------------------------------------
!    Read element definition file, and initialize element types
!------------------------------------------------------------------------------
     CALL InitializeElementDescriptions()
!------------------------------------------------------------------------------
!    Read Model from Elmer Data Base
!------------------------------------------------------------------------------
     CALL ReadCommandLineArguments(ModelName, DoRadiators)
     CALL Info(Caller,'Computing view factors/radiator factors as defined in file: ' &
                //TRIM(ModelName),Level=5)

     CALL InitModel( Model, Mesh, RadSolver )

!------------------------------------------------------------------------------

     ! Lets do mapping if requested.
     CALL SetCurrentMesh( Model,Mesh )

     DoMapping = .FALSE.
     ! We can execute the radiation solver in a true way
     DO i=1,Model % NumberOfSolvers
       IF(ListGetLogical(Model % Solvers(i) % Values,'Viewfactor Mapping Solver',Found ) ) THEN
         DoMapping = .TRUE.
         CALL AddAndExecuteSingleSolver(i)
       END IF
     END DO
     ! Or only use the rigid mesh mapping of the bodies/boundaries
     IF(.NOT. DoMapping) THEN
       IF(GetLogical( RadSolver % Values,'Viewfactor Rigid Mesh Mapping', Found ) ) THEN
         DoMapping = .TRUE.
         CALL RigidMeshMapping( Model, Mesh, .TRUE. )
       END IF
     END IF

!------------------------------------------------------------------------------

     IF ( MPIInitDone ) THEN
       ! The tasks and threads are those with which the program was started
       CALL ComputeViewFactors( Model, RadSolver % Values, Mesh, DoRadiators, &
           MeshDirName, FactorsSuffix, DoMapping )
     ELSE
       ! Started by ElmerSolver, whose number of threads we have got
       CALL ComputeViewFactors( Model, RadSolver % Values, Mesh, DoRadiators, &
           MeshDirName, FactorsSuffix, DoMapping, &
           NoThreads = ViewFactorThreads( RadSolver % Values ) )
     END IF

     CALL FLUSH(6)
     ! Skipped under ELMER_NO_MPI: ParEnvFinalize() opens with an
     ! MPI_BARRIER on ELMER_COMM_WORLD, and handing MPI_Comm_f2c a
     ! communicator before MPI_Init aborts the process.  That abort came
     ! after the factors were computed and written, so with the exit status
     ! of the spawn discarded it used to leave no trace at all.
     IF ( MPIInitDone ) CALL ParallelFinalize()

CONTAINS

!------------------------------------------------------------------------------
!> Adds flags for active solvers.
!------------------------------------------------------------------------------
  SUBROUTINE AddAndExecuteSingleSolver(Solver_ind)
!------------------------------------------------------------------------------
    INTEGER :: Solver_ind

    INTEGER :: i,j,nlen
    LOGICAL :: Found
    INTEGER, POINTER :: ActiveSolvers(:)
    CHARACTER(:), ALLOCATABLE :: eq
    REAL(KIND=dp), POINTER :: sTime(:), sStep(:)
    TYPE(Solver_t), POINTER :: Solver

    CALL Info(Caller,'Running Viewfactor Mapping Solver: '//I2S(Solver_ind),Level=5)

    CALL Info(Caller,'Setting mesh coordinates and time',Level=12)

    CALL SetCurrentMesh( Model,Mesh )

    CALL VariableAdd( Mesh % Variables, Mesh, &
        Name='Coordinate 1',DOFs=1,Values=Mesh % Nodes % x )
    CALL VariableAdd(Mesh % Variables,Mesh, &
        Name='Coordinate 2',DOFs=1,Values=Mesh % Nodes % y )
    CALL VariableAdd(Mesh % Variables,Mesh, &
        Name='Coordinate 3',DOFs=1,Values=Mesh % Nodes % z )

    ALLOCATE(sTime(1),sStep(1))
    sTime = 0.0_dp
    sStep = 1.0_dp
    CALL VariableAdd( Mesh % Variables, Mesh, Name='Time',DOFs=1, Values=sTime )
    CALL VariableAdd( Mesh % Variables, Mesh, Name='Timestep', DOFs=1, Values=sStep )


    CALL Info('AddSolver','Setting up solver: '//I2S(Solver_ind),Level=10)
    Solver => Model % Solvers(Solver_ind)

    eq = ListGetString( Solver % Values,'Equation', Found )
    IF ( Found ) THEN
      nlen = LEN_TRIM(eq)
      DO j=1,Model % NumberOFEquations
        ActiveSolvers => ListGetIntegerArray( Model % Equations(j) % Values, &
            'Active Solvers', Found )
        IF ( Found ) THEN
          DO k=1,SIZE(ActiveSolvers)
            IF ( ActiveSolvers(k) == Solver_ind ) THEN
              CALL ListAddLogical( Model % Equations(j) % Values, eq(1:nlen), .TRUE. )
              EXIT
            END IF
          END DO
        END IF
      END DO
    END IF

    Solver % Mesh => Mesh
    Model % Solver => Solver
    CALL AddEquationBasics( Solver, eq, Transient = .FALSE.)
    CALL AddEquationSolution( Solver, Transient = .FALSE.)

    CALL Info(Caller,'Executing solver '//I2S(Solver_ind)//' within ViewFactors!,Level=10')
    CALL SingleSolver( Model, Solver, 0.0_dp, .FALSE. )

    CALL Info(Caller,'Execution of mapping solver done',Level=12)

!------------------------------------------------------------------------------
  END SUBROUTINE AddAndExecuteSingleSolver
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Thin wrapper around ParallelInit() so TYPE(ParEnv_t) stays out of the
!> PROGRAM specification section (avoids parser confusion near INTERFACE).
!------------------------------------------------------------------------------
   SUBROUTINE InitMPI()
     TYPE(ParEnv_t), POINTER :: penv
     CHARACTER(LEN=4) :: val
     INTEGER :: vlen, vstat
     ! When spawned from within ElmerSolver via SystemCommand, the subprocess
     ! inherits the parent's PMI/PMIx environment, which can cause MPI_Init to
     ! hang waiting for a rendezvous that never comes.  The caller sets
     ! ELMER_NO_MPI=1 to request serial-only operation in this case.
     CALL GET_ENVIRONMENT_VARIABLE('ELMER_NO_MPI', val, vlen, vstat)
     IF (vstat == 0 .AND. vlen > 0) THEN
       ParEnv % MyPE = 0
       ParEnv % PEs  = 1
       ParEnv % ActiveComm = 0
       ParEnv % ExternalInit = .FALSE.
       MPIInitDone = .FALSE.
     ELSE
       penv => ParallelInit()
       MPIInitDone = .TRUE.

       ! Without OMP_NUM_THREADS every task would start a thread for each core it
       ! may use, i.e. usually far too many in total. Use one thread per task then,
       ! as ElmerSolver does. A single task may still use all the cores.
       CALL GET_ENVIRONMENT_VARIABLE('OMP_NUM_THREADS', LENGTH=vlen, STATUS=vstat)
       IF ( ParEnv % PEs > 1 .AND. ( vstat /= 0 .OR. vlen == 0 ) ) THEN
         CALL Info(Caller,'OMP_NUM_THREADS not set. Using only 1 thread per task.',Level=6)
         !$ CALL omp_set_num_threads(1)
       END IF
     END IF
   END SUBROUTINE InitMPI
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE InitModel(Model,Mesh,RadSolver)
!------------------------------------------------------------------------------
     TYPE(Model_t), POINTER :: Model
     TYPE(Mesh_t),  POINTER :: Mesh
     TYPE(Solver_t), POINTER :: RadSolver
!------------------------------------------------------------------------------
     INTEGER :: i
     TYPE(Solver_t), POINTER  :: Solver
!------------------------------------------------------------------------------

     CALL Info( Caller, ' ', Level=3 )
     CALL Info( Caller, ' ', Level=3 )
     CALL Info( Caller, 'Reading Model... ', Level=3 )
!------------------------------------------------------------------------------
     Model => LoadModel( ModelName,.FALSE.,1,0 )
     CurrentModel => Model
!------------------------------------------------------------------------------

     Mesh => NULL()
     RadSolver => NULL()

     DO i=1,Model % NumberOfSolvers
       Solver => Model % Solvers(i)
       Radiation = ListGetLogical( Solver % Values, 'Radiation Solver', Found )
       IF ( Radiation ) THEN
         CALL Info(Caller,'Radiation treated by solver '//I2S(i),Level=10)
         Mesh => Solver % Mesh
         Model % Solver => Solver
         RadSolver => Solver
         EXIT
       ENDIF
     END DO

     IF ( .NOT. ASSOCIATED(Mesh) ) THEN
       CALL Fatal(Caller,'No heat equation definition. Cannot compute factors.')
     END IF

     ! Factor files go to the directory of the mesh on disk, i.e. that of the finest level.
     MeshDirName = Mesh % Name

     ! Radiation may be resolved on a coarser mesh of the "Mesh Levels" hierarchy
     ! than the heat equation. Then the factors are computed for that mesh.
     BLOCK
       INTEGER :: RadLevel, j
       FactorsSuffix = ''

       ! Radiation may be resolved on an independent mesh. Then the view factors are
       ! computed for that mesh and saved in its directory.
       str = ListGetString( RadSolver % Values,'Radiation Mesh',Found )
       IF( Found .AND. .NOT. DoRadiators ) THEN
         Mesh => LoadMesh2( Model, OutputPath, TRIM(OutputPath)//'/'//str, .FALSE., 1, 0 )
         IF(.NOT. ASSOCIATED(Mesh)) CALL Fatal(Caller,'Could not load radiation mesh: '//str)
         Mesh % Name = str
         MeshDirName = str
         RadSolver % Mesh => Mesh
         CALL Info(Caller,'Computing view factors for radiation mesh "'//str//'" with '//&
             I2S(Mesh % NumberOfBoundaryElements)//' boundary elements',Level=5)
       END IF

       RadLevel = ListGetInteger( RadSolver % Values,'Radiation Relative Mesh Level',Found )
       IF( Found .AND. RadLevel < 0 ) THEN
         ! Radiator factors are resolved on the finer mesh anyways.
         IF( .NOT. DoRadiators ) THEN
           DO j=-1,RadLevel,-1
             IF(.NOT. ASSOCIATED(Mesh % Parent)) THEN
               CALL Fatal(Caller,'Could not find radiation relative mesh level: '//I2S(RadLevel))
             END IF
             Mesh => Mesh % Parent
           END DO
           CALL Info(Caller,'Computing factors for relative mesh level '//I2S(RadLevel)//&
               ' with '//I2S(Mesh % NumberOfBoundaryElements)//' boundary elements',Level=5)
           RadSolver % Mesh => Mesh
         END IF

         ! Files are named by the mesh level, the mesh on disk being level 1.
         BLOCK
           TYPE(Mesh_t), POINTER :: pMesh
           j = 1
           pMesh => Mesh
           DO WHILE( ASSOCIATED(pMesh % Parent) )
             j = j + 1
             pMesh => pMesh % Parent
           END DO
           FactorsSuffix = 'L'//I2S(j)
         END BLOCK
       END IF
     END BLOCK

!------------------------------------------------------------------------------
   END SUBROUTINE InitModel
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE ReadCommandlineArguments(ModelName,DoRadiators)
!------------------------------------------------------------------------------
     CHARACTER(*) :: ModelName
     LOGICAL :: DoRadiators
!------------------------------------------------------------------------------
     INTEGER :: NoArgs, iostat
!------------------------------------------------------------------------------
     NoArgs = COMMAND_ARGUMENT_COUNT()

     DoRadiators = .FALSE.
     IF ( NoArgs > 0 ) THEN
       CALL GET_COMMAND_ARGUMENT(1, ModelName)
       IF ( ModelName(1:10) == '-radiators' ) THEN
          DoRadiators = .TRUE.
       END  IF
     END IF

     ! A single argument is the sif to read.  Without this it fell through to
     ! ELMERSOLVER_STARTINFO and the name given on the command line was
     ! silently ignored, so "ViewFactors a.sif" and "ViewFactors b.sif" both
     ! computed whichever case STARTINFO happened to name -- wrong, and quiet
     ! about it.  "-radiators" on its own is a flag, not a model name.
     IF ( NoArgs > 1 ) THEN
       CALL GET_COMMAND_ARGUMENT(NoArgs, ModelName)
     ELSE IF ( NoArgs == 1 .AND. .NOT. DoRadiators ) THEN
       CONTINUE                       ! ModelName already holds the argument
     ELSE
       OPEN( 1,file='ELMERSOLVER_STARTINFO', STATUS='OLD', IOSTAT=iostat )
       IF( iostat /= 0 ) THEN
         CALL Fatal( Caller, 'Unable to find ELMERSOLVER_STARTINFO, cannot execute.' )
       END IF
       READ(1,'(a)') ModelName
       CLOSE(1)
     END IF
!------------------------------------------------------------------------------
   END SUBROUTINE ReadCommandlineArguments
!------------------------------------------------------------------------------

  END PROGRAM ViewFactors

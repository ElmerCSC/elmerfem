!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
! *
! *  This library is free software; you can redistribute it and/or
! *  modify it under the terms of the GNU Lesser General Public
! *  License as published by the Free Software Foundation; either
! *  version 2.1 of the License, or (at your option) any later version.
! *
! *  This library is distributed in the hope that it will be useful,
! *  but WITHOUT ANY WARRANTY; without even the implied warranty of
! *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
! *  Lesser General Public License for more details.
! *
! *  You should have received a copy of the GNU Lesser General Public
! *  License along with this library (in file ../LGPL-2.1); if not, write
! *  to the Free Software Foundation, Inc., 51 Franklin Street,
! *  Fifth Floor, Boston, MA  02110-1301  USA
! *
! *****************************************************************************/
!
!/******************************************************************************
! *
! *  ELMER/FEM Solver main program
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

!> \defgroup Solvers Dynamically linked solvers

!> \defgroup UDF Dynamically linked functions

!> \defgroup Programs Utility programs

!> \degroup ElmerLib Elmer library routines

!> \ingroup ElmerLib
!> \{

#include "../config.h"

!------------------------------------------------------------------------------
!> The main program for Elmer. Solves the equations as defined by the input files.
!------------------------------------------------------------------------------
   SUBROUTINE ElmerSolver(initialize, args, NoArgs)
!------------------------------------------------------------------------------

     USE Lists
     USE SParIterGlobals
     USE ParallelUtils, ONLY : ParallelInit, ParallelFinalize
     USE ElementUtils, ONLY: FreeMatrix, TangentDirections, CreateMatrix
     USE ElementDescription, ONLY : InitializeElementDescriptions, NormalVector
#ifdef HAVE_PERMON
     USE PermonInterface, ONLY : permon_init, permon_finalize
#endif
#ifdef HAVE_EXTOPTIM
     USE OptimizationUtils, ONLY : ControlParameters, ControlResetMesh, &
         ExternalOptimization_minpack, ExternalOptimization_newuoa, &
         ExternalOptimization_bobyqa, GetCostFunction
     USE ModelDescription , ONLY : SaveResult, OutputPath, InFileUnit, LoadInputFile, &
         ReloadInputFile, LoadRestartFile, GetProcAddr, LoadModel, FreeModel, WritePostFile, &
         CompleteModelKeywords, SetIntegerParametersMatc, SetRealParametersMatc, &
         SetRealParametersKeywordCoeff
#else
     USE OptimizationUtils, ONLY : ControlParameters, ControlResetMesh, GetCostFunction
     USE ModelDescription , ONLY : SaveResult, OutputPath, InFileUnit, LoadInputFile, &
         ReloadInputFile, LoadRestartFile, GetProcAddr, LoadModel, FreeModel, WritePostFile, &
         CompleteModelKeywords, SetIntegerParametersMatc, SetRealParametersMatc
#endif
     USE SolverBasics, ONLY: UpdateExportedVariables, UpdateIpPerm, VectorValuesRange
     USE SolveCore, ONLY: GetControlValue, FinalizeLumpedMatrix
     USE MeshBasics, ONLY : InitializeElementDescriptions, ReleaseMesh, &
         CalculateMeshPieces, SetActiveElementsTable, SetCurrentMesh, &
         MarkSharpEdges, MeshStabParams
     USE MeshTransform, ONLY : CoordinateTransformation, RigidMeshMapping
     USE MeshTagging, ONLY : TagBodiesUsingCondition
     USE MeshExtrusion, ONLY : MeshExtrude, MeshExtrudeSlices
     USE MortarUtils, ONLY : PeriodicProjector, CheckPeriodicProjectorBasis
     USE MainUtils, ONLY : AddEquationBasics, AddEquationSolution, AddExecWhenFlag, &
         PredictorCorrectorControl, SingleSolver, SolveEquations, SolverActivate, &
         SetGlobalBubblesFlag, SwapMesh
     USE SplitFEMUtils, ONLY : SplitFEMRevert
     USE DefUtils, ONLY : GetSimulation, GetCompilationDate, GetRevision, GetVersion, GetBranch, &
         GetReal, GetCReal, GetLogical, GetElementNOFNodes, GetElementDOFs, GetBC, &
         GetElementFamily, GetElementNodes, VectorElementEdgeDOFs

     IMPLICIT NONE
!------------------------------------------------------------------------------

     INTEGER :: Initialize
     INTEGER :: NoArgs
     TYPE(ArgStr_t) :: args(:)

!------------------------------------------------------------------------------
!    Local variables
!------------------------------------------------------------------------------

     INTEGER :: i,j,k,n,l,t,k1,k2,iter,Ndeg,istat,nproc,tlen,nthreads
     CHARACTER(LEN=MAX_STRING_LEN) :: threads
     CHARACTER(:), ALLOCATABLE :: CoordTransform

     REAL(KIND=dp) :: s,dt,dtfunc
     REAL(KIND=dP), POINTER :: WorkA(:,:,:) => NULL()
     REAL(KIND=dp), POINTER, SAVE :: sTime(:), sStep(:), sInterval(:), sSize(:), &
         steadyIt(:),nonlinIt(:),sPrevSizes(:,:),sPeriodicTime(:),sPeriodicCycle(:),&
         sScan(:),sSweep(:),sPar(:),sFinish(:),sProduce(:),sSlice(:),sSliceRatio(:),&
         sSliceWeight(:), sAngle(:), sAngleVelo(:),sSector(:)

     LOGICAL :: GotIt,Transient,Scanning, LastSaved, MeshMode = .FALSE.

     INTEGER :: TimeIntervals,interval,timestep, &
       TotalTimesteps,SavedSteps,CoupledMaxIter,CoupledMinIter

     INTEGER, POINTER, SAVE :: Timesteps(:),OutputIntervals(:) => NULL(), ActiveSolvers(:)
     REAL(KIND=dp), POINTER, SAVE :: TimestepSizes(:,:),TimestepRatios(:,:)

     TYPE(C_FUNPTR) :: ControlProcedure

     ! Time-stepping state of the solvers, saved and restored when a timestep
     ! is subdivided (adaptive timestepping, convergence control).
     TYPE TimeVarState_t
       TYPE(Variable_t), POINTER :: Var => NULL()
       REAL(KIND=dp), ALLOCATABLE :: Values(:), PrevValues(:,:)
       REAL(KIND=dp) :: Norm = 0.0_dp, PrevNorm = 0.0_dp
       ! Accuracy order of the method in the full step of step doubling
       INTEGER :: Order = 0
     END TYPE TimeVarState_t
     TYPE TimeSolverState_t
       INTEGER :: TimeLevels = 0
       LOGICAL :: HaveForce = .FALSE.
       REAL(KIND=dp), ALLOCATABLE :: Force(:,:)
       INTEGER :: nVars = 0
       TYPE(TimeVarState_t), ALLOCATABLE :: Vars(:)
     END TYPE TimeSolverState_t
     ! The other variables of a mesh (not saved with the solvers) and its
     ! node coordinates, which a moving mesh changes.
     TYPE TimeMeshState_t
       TYPE(Mesh_t), POINTER :: Mesh => NULL()
       REAL(KIND=dp), ALLOCATABLE :: x(:), y(:), z(:)
       INTEGER :: nVars = 0
       TYPE(TimeVarState_t), ALLOCATABLE :: Vars(:)
     END TYPE TimeMeshState_t
     ! The history the circuit solvers keep on their own, see CircuitModel_t.
     TYPE TimeCircuitState_t
       LOGICAL :: Built = .FALSE.
       REAL(KIND=dp), ALLOCATABLE :: Crt(:), CrtPrev(:), CrtAcc(:), CrtAcc2(:), EEC_Az0(:)
       INTEGER :: CrtHist = 0, EEC_cnt = 0, OutGen = -1
       LOGICAL :: CrtAccValid = .FALSE.
       REAL(KIND=dp) :: CrtDt = 0.0_dp, EEC_time_0 = 0.0_dp
     END TYPE TimeCircuitState_t
     TYPE TimeState_t
       TYPE(TimeCircuitState_t), ALLOCATABLE :: Circuits(:)
       LOGICAL :: HaveTorque = .FALSE.
       REAL(KIND=dp) :: Torque = 0.0_dp
       TYPE(TimeSolverState_t), ALLOCATABLE :: Solvers(:)
       INTEGER :: nMeshes = 0
       TYPE(TimeMeshState_t), ALLOCATABLE :: Meshes(:)
       REAL(KIND=dp) :: Time, Size
       REAL(KIND=dp), ALLOCATABLE :: PrevSizes(:,:)
       LOGICAL :: PushSize
     END TYPE TimeState_t
     TYPE(TimeState_t), SAVE, TARGET :: SubstepState
     ! "Adaptive Reject Not Converged", see SolversDiverged
     LOGICAL, SAVE :: RejectNotConverged = .FALSE.
     ! Solutions of the full step of adaptive timestepping
     TYPE(TimeVarState_t), ALLOCATABLE, SAVE, TARGET :: FullStep(:)
     ! History of accepted solutions of the solvers for the predictor error
     ! estimate of adaptive timestepping: Values(:,j) is the solution at
     ! time t(j), j=0 the latest, n the number of valid entries.
     INTEGER, PARAMETER :: MaxHist = 6
     TYPE TimeHist_t
       TYPE(Variable_t), POINTER :: Var => NULL()
       INTEGER :: n = 0
       REAL(KIND=dp) :: t(0:MaxHist-1) = 0.0_dp
       REAL(KIND=dp), ALLOCATABLE :: Values(:,:)
     END TYPE TimeHist_t
     TYPE(TimeHist_t), ALLOCATABLE, SAVE, TARGET :: StepHist(:)
     ! Solutions after the 1st half step of step doubling, and their time
     TYPE(TimeVarState_t), ALLOCATABLE, SAVE, TARGET :: HalfStep(:)
     REAL(KIND=dp), SAVE :: HalfTime = 0.0_dp
     ! Is the current timestep size to be pushed to the history of sizes
     ! when the next substep is started?
     LOGICAL, SAVE :: SubstepPushSize = .FALSE.

     LOGICAL :: InitDirichlet, ExecThis, GotTimestepRatios = .FALSE.

     TYPE(ElementType_t),POINTER :: elmt

     TYPE(ParEnv_t), POINTER :: ParallelEnv

     CHARACTER(:), ALLOCATABLE :: ModelName, OptionString, eq

     CHARACTER(:), ALLOCATABLE :: str, PostFile, ExecCommand, OutputFile, RestartFile, &
          OutputName, PostName, When

     TYPE(Variable_t), POINTER :: Var
     TYPE(Mesh_t), POINTER :: Mesh
     TYPE(Solver_t), POINTER :: Solver, iSolver

     REAL(KIND=dp) :: CT0,RT0,tt

     LOGICAL :: Silent=.FALSE., Version=.FALSE., GotModelName, FinishEarly=.FALSE.
     LOGICAL :: FirstLoad = .TRUE., FirstTime=.TRUE., Found
#ifdef HAVE_PERMON
  LOGICAL, SAVE :: PermonInitialized = .FALSE.
#endif

     INTEGER :: iostat, iSweep = 1, OptimIters
     LOGICAL :: GotOptimIters
     INTEGER :: MeshIndex
     TYPE(Mesh_t), POINTER :: ExtrudedMesh

     TYPE(Model_t), POINTER, SAVE :: Control
     LOGICAL :: DoControl=.FALSE., ProcControl=.FALSE., GotParams=.FALSE., DoIt
     INTEGER :: nr,ni,ExtMethod
     INTEGER, ALLOCATABLE :: ipar(:)
     REAL(KIND=dp), ALLOCATABLE :: rpar(:)
     CHARACTER(LEN=MAX_PATH_LEN) :: MeshDir, MeshName

     INTERFACE
       ! Pin LC_NUMERIC="C" and, on Windows, neutralize libgfortran's unsafe
       ! per-I/O setlocale switching (see GFortranLocaleFix.c). Idempotent.
       SUBROUTINE ElmerFixNumericLocale() BIND(C, name="elmer_fix_numeric_locale")
       END SUBROUTINE ElmerFixNumericLocale
     END INTERFACE

     CALL ElmerFixNumericLocale()

     ! Start the watches, store later
     !--------------------------------
     RT0 = RealTime()
     CT0 = CPUTime()

     ! If parallel execution requested, initialize parallel environment:
     !------------------------------------------------------------------
     IF(FirstTime)  ParallelEnv => ParallelInit()

     OutputPE = -1
     IF( ParEnv % MyPe == 0 ) THEN
       OutputPE = 0
     END IF

     IF ( FirstTime ) THEN
       !
       ! Print banner to output:
       ! -----------------------
       ! Info Level is always true until the model has been read!
       ! This makes it possible to cast something
       Silent = .FALSE.
       Version = .FALSE.

       IF( NoArgs > 0 ) THEN
         i = 0
         DO WHILE( i < NoArgs )
           i = i + 1
           OptionString = args(i) % astr
           IF( OptionString=='-rpar' ) THEN
             ! Followed by number of parameters + the parameter values
             i = i + 1
             OptionString = args(i) % astr
             READ( OptionString,*) nr
             ALLOCATE( rpar(nr) )
             DO j=1,nr
               i = i + 1
               OptionString = args(i) % astr
               READ( OptionString,*) rpar(j)
             END DO
             CALL Info('MAIN','Read '//I2S(nr)//' real parameters from command line!')
             CALL SetRealParametersMATC(nr,rpar)
           END IF

           IF( OptionString=='-ipar' ) THEN
             ! Followed by number of parameters + the parameter values
             i = i + 1
             OptionString = args(i) % astr
             PRINT *, OptionString
             READ( OptionString,*) ni
             ALLOCATE( ipar(nr) )
             DO j=1,ni
               i = i + 1
               OptionString = args(i) % astr
               READ( OptionString,*) ipar(j)
             END DO
             CALL Info('MAIN','Read '//I2S(ni)//' integer parameters from command line!')
             CALL SetIntegerParametersMATC(ni,ipar)
           END IF

           Silent = Silent .OR. &
               ( OptionString=='-s' .OR. OptionString=='--silent' )
           Version = Version .OR. &
               ( OptionString=='-v' .OR. OptionString == '--version' )
         END DO
       END IF

       ! Set number of OpenMP threads
       nthreads = 1
       !$ nthreads = omp_get_max_threads()
       IF (nthreads > 1 ) THEN
         ! Check if OMP_NUM_THREADS environment variable is set
         CALL envir( 'OMP_NUM_THREADS', threads, tlen )

         IF (tlen==0) THEN
           CALL Info('MAIN','OMP_NUM_THREADS not set. Using only 1 thread per task.',Level=6)
           nthreads = 1
           ! Set number of threads to 1
           !$ CALL omp_set_num_threads(nthreads)
#ifdef HAVE_MKL
           CALL mkl_set_num_threads(nthreads)
#endif
         END IF
       END IF
       ParEnv % NumberOfThreads = nthreads


       IF( .NOT. Silent ) THEN
         CALL Info( 'MAIN', ' ')
         CALL Info( 'MAIN', '=============================================================')
         CALL Info( 'MAIN', 'ElmerSolver finite element software, Welcome!                ')
         CALL Info( 'MAIN', 'This program is free software licensed under (L)GPL          ')
         CALL Info( 'MAIN', 'Copyright April 1st 1995 -> , CSC - IT Center for Science Ltd.     ')
         CALL Info( 'MAIN', 'Repository https://www.github.org/elmerCSC/elmerfem          ')
         CALL Info( 'MAIN', 'Homepage https://www.elmerfem.org/,  Email elmeradm@csc.fi   ')
         CALL Info( 'MAIN', 'Version: ' // GetVersion() //'-'// GetBranch() // ' (Rev: ' // GetRevision() // &
                            ', Compiled: ' // GetCompilationDate() // ')' )

         IF ( ParEnv % PEs > 1 ) THEN
           CALL Info( 'MAIN', ' Running in parallel using ' // &
               i2s(ParEnv % PEs) // ' tasks.')
         ELSE
           CALL Info('MAIN', ' Running one task without MPI parallelization.',Level=10)
         END IF

         ! Print out number of threads in use
         IF ( nthreads > 1 ) THEN
           CALL Info('MAIN', ' Running in parallel with ' // &
               i2s(nthreads) // ' threads per task.')
         ELSE
           CALL Info('MAIN', ' Running with just one thread per task.',Level=10)
         END IF

#ifdef HAVE_FETI4I
         CALL Info( 'MAIN', ' FETI4I library linked in.')
#endif
#ifdef HAVE_HYPRE
         CALL Info( 'MAIN', ' HYPRE library linked in.')
#endif
#ifdef HAVE_MUMPS
         CALL Info( 'MAIN', ' MUMPS library linked in.')
#endif
#ifdef HAVE_CHOLMOD
         CALL Info( 'MAIN', ' CHOLMOD library linked in.')
#endif
#ifdef HAVE_SUPERLU
         CALL Info( 'MAIN', ' SUPERLU library linked in.')
#endif
#ifdef HAVE_PARDISO
         CALL Info( 'MAIN', ' PARDISO library linked in.')
#endif
#ifdef HAVE_MMG
         CALL Info( 'MAIN', ' MMG library linked in.')
#endif
#ifdef HAVE_PARMMG
         CALL Info( 'MAIN', ' ParMMG library linked in.')
#endif
#ifdef HAVE_MKL
         CALL Info( 'MAIN', ' Intel MKL linked in.' )
#endif
#ifdef HAVE_LUA
         CALL Info( 'MAIN', ' Lua interpreter linked in.' )
#endif
#ifdef HAVE_EXTOPTIM
         CALL Info( 'MAIN', ' External optimization routines linked in.' )
#endif
#ifdef HAVE_ZOLTAN
         CALL Info( 'MAIN', ' Zoltan library linked in.' )
#endif
#ifdef HAVE_AMGX
         CALL Info( 'MAIN', ' AMGX library linked in.' )
#endif
#ifdef HAVE_ROCALUTION
         CALL Info( 'MAIN', ' ROCALUTION library linked in.' )
#endif
#ifdef HAVE_ADIOS2
         CALL Info( 'MAIN', ' ADIOS2 library linked in.' )
#endif
#ifdef HAVE_CUDSS
         CALL Info( 'MAIN', ' cuDSS library linked in.' )
#endif
         CALL Info( 'MAIN', '=============================================================')
       END IF

       IF( Version ) RETURN

       CALL InitializeElementDescriptions()
     END IF

     ! Read input file name either as an argument, or from the default file:
     !----------------------------------------------------------------------
     GotModelName = .FALSE.
     IF ( NoArgs > 0 ) THEN
       ModelName = args(1) % astr
       IF( ModelName(1:1) /= '-') THEN
         GotModelName = .TRUE.
         IF (NoArgs > 1) eq = args(2) % astr
       END IF
     END IF

     IF( .NOT. GotModelName ) THEN
       OPEN( 1, File='ELMERSOLVER_STARTINFO', STATUS='OLD', IOSTAT=iostat )
       IF( iostat /= 0 ) THEN
         CALL FatalInput( 'MAIN', 'Unable to find ELMERSOLVER_STARTINFO, can not execute.' )
       END IF
       ALLOCATE(CHARACTER(MAX_PATH_LEN)::ModelName)
       READ(1,'(a)') ModelName
       CLOSE(1)
     END IF

     ! This sets optionally some internal parameters for doing scanning
     ! over a parameter space / optimization.
     !-----------------------------------------------------------------
     IF( FirstTime ) THEN
       OPEN( Unit=InFileUnit, Action='Read',File=ModelName,Status='OLD',IOSTAT=iostat)
       IF( iostat /= 0 ) THEN
         CALL FatalInput( 'MAIN', 'Unable to find input file [' // &
             TRIM(Modelname) // '], can not execute.' )
       END IF
       ALLOCATE( Control )
       ! Read only the "Run Control" section of the sif file.
       CALL LoadInputFile( Control,InFileUnit,ModelName,MeshDir,MeshName, &
           .FALSE., .TRUE., ControlOnly = .TRUE.)
       DoControl =  ASSOCIATED( Control % Control )

       IF( DoControl ) THEN
         CALL Info('MAIN','Run Control section active!')
         OptimIters = ListGetInteger( Control % Control,'Run Control Iterations', GotOptimIters )
         IF(.NOT. GotOptimIters) OptimIters = 1

         ! If there are no parameters this does nothing
         CALL ControlParameters(Control % Control,1,GotParams,FinishEarly)
       ELSE
         OptimIters = 1
       END IF
     END IF

!------------------------------------------------------------------------------
!    Read element definition file, and initialize element types
!------------------------------------------------------------------------------
     IF ( Initialize==1 ) THEN
       CALL FreeModel(CurrentModel)
       FirstLoad=.TRUE.
     END IF

!------------------------------------------------------------------------------
!    Read Model and mesh from Elmer mesh data base
!------------------------------------------------------------------------------
     MeshIndex = 0
     DO WHILE( .TRUE. )

       IF ( initialize==2 ) GOTO 1

       IF(MeshMode) THEN
         CALL FreeModel(CurrentModel)
         MeshIndex = MeshIndex + 1
         FirstLoad = .TRUE.
       END IF

       IF ( FirstLoad ) THEN
         IF( .NOT. Silent ) THEN
           CALL Info( 'MAIN', ' ')
           CALL Info( 'MAIN', ' ')
           CALL Info( 'MAIN', '-------------------------------------')
           CALL Info( 'MAIN', 'Reading Model: '//TRIM( ModelName) )
         END IF

         INQUIRE(Unit=InFileUnit, Opened=GotIt)
         IF ( gotIt ) CLOSE(inFileUnit)

         ! Here we read the whole model including command file and default mesh file
         !---------------------------------------------------------------------------------
         OPEN( Unit=InFileUnit, Action='Read',File=ModelName,Status='OLD',IOSTAT=iostat)
         IF( iostat /= 0 ) THEN
           CALL FatalInput( 'MAIN', 'Unable to find input file [' // &
               TRIM(Modelname) // '], can not execute.' )
         END IF

         CurrentModel => LoadModel(ModelName,.FALSE.,ParEnv % PEs,ParEnv % MyPE,MeshIndex)
         IF(.NOT.ASSOCIATED(CurrentModel)) EXIT


         IF( nthreads > 1 ) THEN
           MaxOutputThread = ListGetInteger( CurrentModel % Simulation,'Max Output Thread',GotIt)
           IF(.NOT. GotIt) MaxOutputThread = 1
         END IF

         !----------------------------------------------------------------------------------
         ! Set namespace searching mode
         !----------------------------------------------------------------------------------
         CALL SetNamespaceCheck( ListGetLogical( CurrentModel % Simulation, &
                    'Additive namespaces', Found ) )

         !----------------------------------------------------------------------------------
         MeshMode = ListGetLogical( CurrentModel % Simulation, 'Mesh Mode', Found)

         !------------------------------------------------------------------------------
         ! Some keywords automatically require other keywords to be set
         ! We could complain on the missing keywords later on, but sometimes
         ! it may be just as simple to add them directly.
         !------------------------------------------------------------------------------
         CALL CompleteModelKeywords( )

         !----------------------------------------------------------------------------------
         ! Optionally perform simple extrusion to increase the dimension of the mesh
         !----------------------------------------------------------------------------------
         CALL CreateExtrudedMesh()
         DO j=1,CurrentModel % NumberOfSolvers
           CALL CreateExtrudedMesh(j)
         END DO

         !----------------------------------------------------------------------------------
         ! If requested perform coordinate transformation directly after is has been obtained.
         ! Don't maintain the original mesh.
         !----------------------------------------------------------------------------------
         CoordTransform=ListGetString(CurrentModel % Simulation,'Coordinate Transformation',GotIt)
         IF( GotIt ) THEN
           CALL CoordinateTransformation( CurrentModel % Meshes, CoordTransform, &
               CurrentModel % Simulation, .TRUE. )
         END IF

         IF( ListGetLogical( CurrentModel % Simulation,'Internal Rigid Mesh Mapping', Found ) ) THEN
           CALL RigidMeshMapping( CurrentModel, Mesh, .FALSE.)
         END IF

         IF( ListGetLogical( CurrentModel % Simulation,'Mark Sharp Edges',GotIt) ) THEN
           BLOCK
             LOGICAL, ALLOCATABLE :: SharpEdge(:)
             REAL(KIND=dp) :: phi
             phi = ListGetConstReal( CurrentModel % Simulation,'Sharp Edge',GotIt)
             IF(.NOT. GotIt) phi = 30.0_dp
             CALL MarkSharpEdges( CurrentModel % Meshes, SharpEdge, phi )
           END BLOCK
         END IF

         IF(.NOT. Silent ) THEN
            CALL Info( 'MAIN', '-------------------------------------')
          END IF
       ELSE
         IF ( Initialize==3 ) THEN
           INQUIRE(Unit=InFileUnit, Opened=GotIt)
           IF ( gotIt ) CLOSE(inFileUnit)
           OPEN( Unit=InFileUnit, Action='Read', &
               File=ModelName,Status='OLD',IOSTAT=iostat)
           IF( iostat /= 0 ) THEN
             CALL FatalInput( 'MAIN', 'Unable to find input file [' // &
                 TRIM(Modelname) // '], can not execute.' )
           END IF
         END IF

         IF ( .NOT.ReloadInputFile(CurrentModel) ) EXIT

         Mesh => CurrentModel % Meshes
         DO WHILE( ASSOCIATED(Mesh) )
           Mesh % SavesDone = 0
           Mesh => Mesh % Next
         END DO
       END IF

1      CONTINUE

       CALL ListAddLogical( CurrentModel % Simulation, &
             'Initialization Phase', .TRUE. )

       ! Save the start time to the list so that it may be retrieved when necessary
       ! This could perhaps also be a global variable etc, but this will do for now.
       !-------------------------------------------------------------------------
       IF( ListGetLogical( CurrentModel % Simulation,'Simulation Timing',GotIt) ) THEN
         CALL ListAddConstReal( CurrentModel % Simulation,'cputime0',ct0 )
         CALL ListAddConstReal( CurrentModel % Simulation,'realtime0',rt0 )
       END IF

!------------------------------------------------------------------------------
!      Check for transient case
!------------------------------------------------------------------------------
       eq = ListGetString( CurrentModel % Simulation, 'Simulation Type', GotIt )
       Scanning  = ( eq == 'scanning' )
       Transient = ( eq == 'transient' )

!------------------------------------------------------------------------------
!      To more conveniently support the use of VTK based visualization there
!      is a hack that recognizes VTU suffix and creates a instance of output solver.
!      Note that this is really quite a dirty hack, and is not a good example.
!-----------------------------------------------------------------------------
       CALL AddVtuOutputSolverHack()

! Support easily saving scalars to a file activated by "Scalars File" keyword.
!-----------------------------------------------------------------------------
       CALL AddSaveScalarsHack()


!------------------------------------------------------------------------------
!      Add coordinates such that if there is a solver that is run on creation
!      the coordinates are already usable then.
!------------------------------------------------------------------------------
       IF ( FirstLoad ) THEN
         CALL AddMeshCoordinates()

         ! We can toggle with the body indexes already at this moment.
         CALL TagBodiesUsingCondition( CurrentModel, CurrentModel % Meshes )
       END IF

!------------------------------------------------------------------------------
!      Figure out what (flow,heat,stress,...) should be computed, and get
!      memory for the dofs
!------------------------------------------------------------------------------
       CALL AddSolvers()

#ifdef HAVE_PERMON
  CALL MaybeInitPermon()
#endif

!------------------------------------------------------------------------------
!      Time integration and/or steady state steps
!------------------------------------------------------------------------------
       CALL InitializeIntervals()

!------------------------------------------------------------------------------
!      Add time and other global variables so that we can have dependence on these.
!------------------------------------------------------------------------------
       IF ( FirstLoad ) CALL AddTimeEtc()

!------------------------------------------------------------------------------
!      Initialize the random seeds so that all simulation depending on that
!      give consistent results.
!------------------------------------------------------------------------------
       IF( FirstLoad ) CALL InitializeRandomSeed()

!------------------------------------------------------------------------------
!      Get Output File Options
!------------------------------------------------------------------------------

       ! Initial Conditions:
       ! -------------------
       IF ( FirstLoad ) THEN
         CALL SetInitialConditions()

         DO i=1,CurrentModel % NumberOfSolvers
           Solver => CurrentModel % Solvers(i)
           IF( ListGetLogical( Solver % Values, 'Initialize Exported Variables', GotIt ) ) THEN
             CurrentModel % Solver => Solver
             CALL UpdateExportedVariables( Solver )
           END IF
         END DO
       END IF

       ! Compute the total number of steps that will be saved to the files
       ! Particularly look if the last step will be saved, or if it has
       ! to be saved separately.
       !------------------------------------------------------------------
       CALL CountSavedTimesteps()

       CALL ListAddLogical( CurrentModel % Simulation,  &
            'Initialization Phase', .FALSE. )

       FirstLoad = .FALSE.
       IF ( Initialize == 1 ) EXIT


       ! Mark potential SplitFEM solvers with a flag.
       BLOCK
         TYPE(Mesh_t), POINTER :: Mesh
         INTEGER :: i,j,imin,imax,icnt

         j = CurrentModel % NumberOfSolvers
         icnt = 0
         imax = 0
         imin = j
         DO i=1,j
           IF(ListGetLogical(CurrentModel % Solvers(i) % Values,'SplitFEM',Found ) ) THEN
             icnt = icnt + 1
             imax = MAX(imax,i)
             imin = MIN(imin,i)
             CurrentModel % Solvers(i) % SplitFEM = .TRUE.
           END IF
         END DO
         IF( icnt > 0) THEN
           CALL Info('MAIN','We have '//I2S(icnt)//' SplitFEM solvers in interval: '//I2S(imin)//'-'//I2S(imax))  
         END IF
       END BLOCK


       ! Check whether we are using external optimization routine that
       ! needs to have basically Elmer given as a function that returns
       ! the cost function. Hence this is treated separately from the internal
       ! optimization methods.
       !---------------------------------------------------------------------
       ExtMethod = 0
       str = ListGetString( CurrentModel % Control,'Optimization Method',Found)
       IF( Found ) THEN
         IF( SEQL(str, 'hybrd') ) THEN
           ExtMethod = 1
         ELSE IF( SEQL(str,'newuoa') ) THEN
           ExtMethod = 2
         ELSE IF( SEQL(str,'bobyqa') ) THEN
           ExtMethod = 3
         END IF
       END IF

       ExecCommand = ListGetString( CurrentModel % Simulation, &
           'Control Procedure', ProcControl )
       IF ( ProcControl ) THEN
         ControlProcedure = GetProcAddr( ExecCommand )
         CALL ExecSimulationProc( ControlProcedure, CurrentModel )

       ELSE IF( ExtMethod > 0 ) THEN
#ifdef HAVE_EXTOPTIM
         SELECT CASE( ExtMethod )
         CASE(1)
           CALL ExternalOptimization_minpack(ExecSimulationFunVec)
         CASE(2)
           CALL ExternalOptimization_newuoa(ExecSimulationFunCost)
         CASE(3)
           CALL ExternalOptimization_bobyqa(ExecSimulationFunCost)
         END SELECT
#else
         CALL Fatal('MAIN','Compile WITH_EXTOPTIM to activate method: '//TRIM(str))
#endif

       ELSE IF( DoControl ) THEN

         ! This sets optionally some internal parameters for doing scanning
         ! over a parameter space / optimization.
         !-----------------------------------------------------------------
         iSweep = 0
         DO WHILE (.TRUE.)
           iSweep = iSweep + 1
           CALL Info('MAIN','========================================================',Level=5)
           CALL Info('MAIN','Control Loop '//I2S(iSweep))
           CALL Info('MAIN','========================================================',Level=5)

           sSweep = 1.0_dp * iSweep
           ! If there are no parameters this does nothing
           CALL ControlResetMesh(CurrentModel % Control, iSweep )
           IF( iSweep > 1 ) THEN
             CALL ControlParameters(CurrentModel % Control,iSweep,&
                 GotParams,FinishEarly)
             IF( FinishEarly ) EXIT
             Found = ReloadInputFile(CurrentModel,RewindFile=.TRUE.)
             CALL InitializeIntervals()
           END IF

           ! This is another calling slot as here we have formed the model structure and
           ! may toggle with the keyword coefficients.
           CALL ControlParameters(CurrentModel % Control,iSweep,&
               GotParams,FinishEarly,SetCoeffs=.TRUE.)

           IF( iSweep > 1 ) THEN
             IF( ListGetLogical( CurrentModel % Control,'Reset Adaptive Mesh',Found ) ) THEN
               CALL ResetAdaptiveMesh()
             END IF
             IF( ListGetLogical( CurrentModel % Control,'Reset Initial Conditions',Found ) ) THEN
               CALL SetInitialConditions()
             END IF
           END IF

           CALL ExecSimulation( TimeIntervals, CoupledMinIter, &
               CoupledMaxIter, OutputIntervals, Transient, Scanning)

           ! This evaluates the cost function and saves the results of control
           CALL ControlParameters(CurrentModel % Control, &
               iSweep,GotParams,FinishEarly,.TRUE.)

           IF( iSweep == 1 ) THEN
             DO i=1,CurrentModel % NumberOfSolvers
               iSolver => CurrentModel % Solvers(i)
               j = iSolver % NumberOfConstraintModes
               IF( j <= 0 ) CYCLE
               IF( ListGetLogical( iSolver % Values,'Run Control Constraint Modes', Found ) .OR. &
                   ListGetLogical( CurrentModel % Control,'Constraint Modes Analysis',Found ) ) THEN
                 IF( GotOptimIters ) THEN
                   IF( OptimIters /= j ) THEN
                     CALL Warn('MAIN','Incompatible number of run control iterations and constraint modes!')
                   END IF
                 ELSE
                   CALL Info('MAIN','Setting run control iterations to constraint modes count: '//I2S(j))
                   OptimIters = j
                 END IF
                 EXIT
               END IF
             END DO
           END IF

           ! We use this type of condition so that OptimIters can be changed on-the-fly
           IF(iSweep == OptimIters) EXIT
         END DO

         DO i=1,CurrentModel % NumberOfSolvers
           iSolver => CurrentModel % Solvers(i)
           IF( iSolver % NumberOfConstraintModes > 0 ) THEN
             IF( ListGetLogical( iSolver % Values,'Run Control Constraint Modes', Found ) .OR. &
                 ListGetLogical( CurrentModel % Control,'Constraint Modes Analysis',Found ) ) THEN
               CALL FinalizeLumpedMatrix( iSolver )
             END IF
           END IF
         END DO

         DO i=1,CurrentModel % NumberOfSolvers
           iSolver => CurrentModel % Solvers(i)
           IF ( .NOT. C_ASSOCIATED(iSolver % PROCEDURE) ) CYCLE
           When = ListGetString( iSolver % Values, 'Exec Solver', Found )
           IF ( Found ) THEN
             DoIt = ( When == 'after control' )
           ELSE
             DoIt = ( iSolver % SolverExecWhen == SOLVER_EXEC_AFTER_CONTROL )
           END IF
           IF(DoIt) CALL SolverActivate( CurrentModel,iSolver,dt,Transient )
         END DO
       ELSE
         CALL ExecSimulation( TimeIntervals, CoupledMinIter, &
             CoupledMaxIter, OutputIntervals, Transient, Scanning)
       END IF

       ! Comparison to reference is done to enable consistency test under ctest.
       !-------------------------------------------------------------------------
       CALL CompareToReferenceSolution( )

       IF ( Initialize >= 2 ) EXIT
     END DO

     IF( ListGetLogical( CurrentModel % Simulation,'Echo Keywords at End', GotIt ) ) THEN
       CALL ListEchoKeywords( CurrentModel )
     END IF

     CALL CompareToReferenceSolution( Finalize = .TRUE. )

#ifdef DEVEL_LISTUSAGE
     IF(InfoActive(10) .AND. ParEnv % MyPe == 0 ) THEN
       CALL Info('MAIN','Reporting unused list entries for sif improvement!')
       CALL Info('MAIN','If you do not want these lines undefine > DEVEL_LISTUSAGE < !')
       CALL ReportListCounters( CurrentModel, 2 )
     END IF
#endif
#ifdef DEVEL_LISTCOUNTER
     IF( ParEnv % MyPe == 0 ) THEN
       CALL Info('MAIN','Reporting list counters for code optimization purposes only!')
       CALL Info('MAIN','If you get these lines with production code undefine > DEVEL_LISTCOUNTER < !')
       CALL ReportListCounters( CurrentModel, 3 )
     END IF
#endif

!------------------------------------------------------------------------------
!    THIS IS THE END (...,at last, the end, my friend,...)
!------------------------------------------------------------------------------
     IF ( Initialize /= 1 ) CALL Info( 'MAIN', '*** Elmer Solver: ALL DONE ***',Level=3 )

     ! This may be used to study problems at the finish
     IF( ListGetLogical( CurrentModel % Simulation,'Dirty Finish', GotIt ) ) THEN
       CALL Info('MAIN','Skipping freeing of the Model structure',Level=4)
       RETURN
     END IF

     IF ( Initialize <= 0 ) CALL FreeModel(CurrentModel)

#ifdef HAVE_PERMON
  IF ( FirstTime .AND. PermonInitialized ) CALL permon_finalize()
#endif

     IF ( FirstTime ) CALL ParallelFinalize()
     FirstTime = .FALSE.

     CALL Info('MAIN','The end',Level=3)

     RETURN

   CONTAINS

#ifdef HAVE_PERMON
     ! Initialize PERMON when a solver actually requests it.
     SUBROUTINE MaybeInitPermon()
       INTEGER :: i
       LOGICAL :: use_permon, found_local

       IF( PermonInitialized ) RETURN

       use_permon = .FALSE.
       DO i=1,CurrentModel % NumberOfSolvers
         use_permon = ListGetLogical( CurrentModel % Solvers(i) % Values, &
             'Linear System Use Permon', found_local )
         IF( use_permon ) EXIT
       END DO

       IF( use_permon ) THEN
         CALL permon_init()
         PermonInitialized = .TRUE.
       END IF
     END SUBROUTINE MaybeInitPermon
#endif


     ! If we want to start a new adaptive simulation with the original mesh
     ! call this subroutine.
     !---------------------------------------------------------------------
     SUBROUTINE ResetAdaptiveMesh()

       TYPE(Mesh_t), POINTER :: pMesh, pMesh0
       TYPE(Solver_t), POINTER :: iSolver
       TYPE(Variable_t), POINTER :: pVar
       LOGICAL :: GB, BO
       CHARACTER(*), PARAMETER :: Caller = 'ResetAdaptiveMesh'

       ! Find the 1st mesh
       pMesh0 => CurrentModel % Mesh
       DO WHILE( ASSOCIATED(pMesh0 % Parent) )
         pMesh0 => pMesh0 % Parent
       END DO
       !PRINT *,'First mesh:',pMesh0 % AdaptiveDepth, TRIM(pMesh0 % Name)

       ! Find the last mesh
       pMesh => CurrentModel % Mesh
       DO WHILE( ASSOCIATED(pMesh % Child) )
         pMesh => pMesh % Child
       END DO
       !PRINT *,'Last mesh:',pMesh % AdaptiveDepth, TRIM(pMesh % Name)

       ! Move point to the 1st mesh and related fields
       CALL SetCurrentMesh( CurrentModel, pMesh0 )

       DO i=1,CurrentModel % NumberOfSolvers
         iSolver => CurrentModel % Solvers(i)

         IF(.NOT. ASSOCIATED(iSolver % Variable)) THEN
           CALL Info(Caller,'No Variable in this mesh for solver index '//I2S(i),Level=10)
           CYCLE
         END IF

         ! Set Solver mesh
         IF(ASSOCIATED(iSolver % Mesh)) iSolver % Mesh => pMesh0

         ! Set Solver variable point to the field in the original mesh
         IF(ASSOCIATED(iSolver % Variable)) THEN
           pVar => VariableGet(pMesh0 % Variables, &
               iSolver % Variable % Name, ThisOnly = .TRUE.)
           IF(.NOT. ASSOCIATED(pVar)) THEN
             CALL Info(Caller,'No Variable in coarsest mesh for solver index '//I2S(i),Level=10)
             CYCLE
           END IF
           iSolver % Variable => pVar
         END IF

         ! Reset active element table
         IF( iSolver % NumberOfActiveElements == 0 ) THEN
           CALL Info(Caller,'No active elements for solver index '//I2S(i),Level=10)
           CYCLE
         END IF

         iSolver % NumberOfActiveElements = 0
         CALL SetActiveElementsTable( CurrentModel, iSolver )

         ! Create the matrix related to the original mesh
         IF( .NOT. ASSOCIATED( iSolver % Matrix ) ) THEN
           CALL Info(Caller,'No matrix for solver index '//I2S(i),Level=10)
           CYCLE
         END IF

         CALL FreeMatrix( iSolver % Matrix)

         GB = SetGlobalBubblesFlag(iSolver)

         BO = ListGetLogical( iSolver % Values,'Optimize Bandwidth', Found )
         IF ( .NOT. Found ) BO = .TRUE.

         iSolver % Matrix => CreateMatrix( CurrentModel, iSolver, iSolver % Mesh,  &
             iSolver % Variable % Perm, iSolver % Variable % DOFs, MATRIX_CRS, &
             BO, ListGetString( iSolver % Values, 'Equation' ), GlobalBubbles=GB )
         ALLOCATE( iSolver % Matrix % rhs(iSolver % Matrix % NumberOfRows ) )
         iSolver % Matrix % rhs = 0.0_dp
       END DO

       ! Release the old adaptive meshes
       DO WHILE( ASSOCIATED(pMesh % Parent))
         pMesh => pMesh % Parent
         CALL ReleaseMesh( pMesh % Child )
       END DO
       pMesh % Child => NULL()

     END SUBROUTINE ResetAdaptiveMesh



     SUBROUTINE InitializeRandomSeed()
       INTEGER :: i,n
       INTEGER, ALLOCATABLE :: seeds(:)

       CALL RANDOM_SEED() ! initialize with system generated seed

       i = ListGetInteger( CurrentModel % Simulation,'Random Number Seed',Found )
       IF( .NOT. Found ) i = 314159265

       CALL RANDOM_SEED(size=j) ! find out size of seed
       ALLOCATE(seeds(j))
       !CALL RANDOM_SEED(get=seeds) ! get system generated seed
       !WRITE(*,*) seeds            ! writes system generated seed
       seeds = i
       CALL RANDOM_SEED(put=seeds) ! set current seed
       !CALL RANDOM_SEED(get=seeds) ! get current seed
       !WRITE(*,*) seeds            ! writes 314159265
       DEALLOCATE(seeds)

       CALL Info('MAIN','Random seed initialized to: '//I2S(i),Level=10)
     END SUBROUTINE InitializeRandomSeed


     ! Optionally create extruded mesh on-the-fly.
     !--------------------------------------------------------------------
     SUBROUTINE CreateExtrudedMesh(SolverId)
       INTEGER, OPTIONAL :: SolverId

       LOGICAL :: SliceVersion
       TYPE(ValueList_t), POINTER :: VList
       TYPE(Mesh_t), POINTER :: Mesh_in, pMesh, prevMesh
       LOGICAL :: PrimaryMesh

       IF(PRESENT(SolverId)) THEN
         Vlist => CurrentModel % Solvers(SolverId) % Values
         Mesh_in => CurrentModel % Solvers(SolverId) % Mesh
         PrimaryMesh = .FALSE.
       ELSE
         Vlist => CurrentModel % Simulation
         Mesh_in => CurrentModel % Meshes
         PrimaryMesh = .TRUE.
       END IF

       IF(.NOT. ListCheckPrefix(VList,'Extruded Mesh') ) RETURN
       IF(.NOT. PrimaryMesh) THEN
         CALL Info('CreateExtrudedMesh','Extruding mesh associated to solver '//I2S(SolverId))
       END IF

       SliceVersion = GetLogical(Vlist,'Extruded Mesh Slices',Found )
       IF( SliceVersion ) THEN
         ExtrudedMesh => MeshExtrudeSlices(Mesh_in, Vlist )
       ELSE
         ExtrudedMesh => MeshExtrude(Mesh_in, Vlist )
       END IF

       ! Make the solvers point to the extruded mesh, not the original mesh
       !-------------------------------------------------------------------
       DO i=1,CurrentModel % NumberOfSolvers
         IF(ASSOCIATED(CurrentModel % Solvers(i) % Mesh,Mesh_in)) THEN
           CALL Info('CreateExtrudedMesh','Pointing solver '//I2S(i)//' to the new extruded mesh!')
           CurrentModel % Solvers(i) % Mesh => ExtrudedMesh
         END IF
       END DO

       ! LoadModel computed the element sizes (hK, mK) for the mesh as read, not
       ! for this one. Without them a stabilised solver gets a zero element size
       ! ("Stabilization element size is zero" in IncompressibleNS). Called after
       ! the solvers have been repointed, as Mesh % Stabilize is decided from the
       ! solvers using the mesh.
       CALL MeshStabParams( ExtrudedMesh )

       ! Put the extruded mesh in a correct place in the list of meshes.
       i = 0
       NULLIFY(prevMesh)
       pMesh => CurrentModel % Meshes
       DO WHILE(ASSOCIATED(pMesh))
         i = i+1
         IF(ASSOCIATED(pMesh,Mesh_in)) EXIT
         prevMesh => pMesh
         pMesh => pMesh % Next
       END DO
       CALL Info('CreateExtrudedMesh','Extruded mesh order is '//I2S(i),Level=25)

       ExtrudedMesh % Next => Mesh_in % Next
       IF(ASSOCIATED(prevMesh)) THEN
         prevMesh % Next => ExtrudedMesh
       ELSE
         CurrentModel % Meshes => ExtrudedMesh
       END IF

       ! If periodic BC given, compute boundary mesh projector:
       ! but only for the primary mesh.
       ! ------------------------------------------------------
       IF(.NOT. PrimaryMesh) RETURN

       CALL CheckPeriodicProjectorBasis( CurrentModel, CurrentModel % Solver )

       DO i = 1,CurrentModel % NumberOfBCs
         IF(ASSOCIATED(CurrentModel % Bcs(i) % PMatrix)) &
             CALL FreeMatrix( CurrentModel % BCs(i) % PMatrix )
         CurrentModel % BCs(i) % PMatrix => NULL()
         k = ListGetInteger( CurrentModel % BCs(i) % Values, 'Periodic BC', GotIt )
         IF( GotIt ) THEN
           CurrentModel % BCs(i) % PMatrix =>  PeriodicProjector( CurrentModel, ExtrudedMesh, i, k )
         END IF
       END DO

     END SUBROUTINE CreateExtrudedMesh


     ! Given geometric ratio of timesteps redistribute them so that the ratio
     ! is met as closely as possible, maintaining total time and sacrificing
     ! number of timesteps.
     !----------------------------------------------------------------------
     SUBROUTINE GeometricTimesteps(m,n0,dt0,r)
       INTEGER :: m
       INTEGER :: n0(:)
       REAL(KIND=dp) :: dt0(:),r(:)

       INTEGER :: i,n
       REAL(KIND=dp) :: q
       LOGICAL :: Visited = .FALSE.

       ! Only do this once since it tampers stuff in lists.
       IF(Visited) RETURN
       Visited = .TRUE.

       CALL Info('MAIN','Creating geometric timestepping strategy',Level=6)

       DO i=1,m
         ! Some users may give zero ratio, assume that they mean one.
         IF(ABS(r(i)) < EPSILON(q) ) r(i) = 1.0_dp
         ! Ratio one means even distribution.
         IF(ABS(r(i)-1.0) < EPSILON(q) ) CYCLE

         q = 1 + (r(i)-1)/n0(i)
         n = NINT( LOG(1+(q-1)*n0(i)) / LOG(q) )
         dt = n0(i)*dt0(i)*(1-q)/(1-q**n)

         !PRINT *,'ratio:',i,n0(i),dt0(i),r(i),n,dt,q

         ! Replace the new distribution
         r(i) = q
         dt0(i) = dt
         n0(i) = n
       END DO

     END SUBROUTINE GeometricTimesteps


     ! Initialize intervals for steady state, transient and scanning types.
     !----------------------------------------------------------------------
     SUBROUTINE InitializeIntervals()

       IF ( Transient .OR. Scanning ) THEN
         Timesteps => ListGetIntegerArray( CurrentModel % Simulation, &
             'Timestep Intervals', GotIt )

         IF ( .NOT.GotIt ) THEN
           CALL FatalInput('MAIN', 'Keyword > Timestep Intervals < MUST be ' //  &
               'defined for transient and scanning simulations' )
         END IF

         TimestepSizes => ListGetConstRealArray( CurrentModel % Simulation, &
             'Timestep Sizes', GotIt )
         IF ( .NOT.GotIt ) THEN
           IF( Scanning .OR. ListCheckPresent( CurrentModel % Simulation,'Timestep Size') ) THEN
             ALLOCATE(TimestepSizes(SIZE(Timesteps),1))
             TimestepSizes = 1.0_dp
           ELSE
             CALL FatalInput( 'MAIN', 'Keyword [Timestep Sizes] MUST be ' //  &
                 'defined for time dependent simulations' )
           END IF
         END IF

         CoupledMaxIter = ListGetInteger( CurrentModel % Simulation, &
             'Steady State Max Iterations', GotIt, minv=1 )
         IF ( .NOT. GotIt ) CoupledMaxIter = 1

         TimeIntervals = SIZE(Timesteps)

         TimestepRatios => ListGetConstRealArray( CurrentModel % Simulation, &
             'Timestep Ratios', GotTimestepRatios )


         IF ( GotTimestepRatios ) THEN
           CALL GeometricTimesteps(TimeIntervals,Timesteps,TimestepSizes(:,1),TimestepRatios(:,1))
         END IF


       ELSE
         ! Steady state
         !------------------------------------------------------------------------------
         IF( .NOT. ASSOCIATED(Timesteps) ) THEN
           ALLOCATE(Timesteps(1))
         END IF
         Timesteps(1) = ListGetInteger( CurrentModel % Simulation, &
             'Steady State Max Iterations', GotIt,minv=1 )
         IF ( .NOT. GotIt ) Timesteps(1) = 1
         CoupledMaxIter = 1

         ALLOCATE(TimestepSizes(1,1))
         TimestepSizes(1,1) = 1.0_dp
         TimeIntervals  = 1
       END IF


       CoupledMinIter = ListGetInteger( CurrentModel % Simulation, &
           'Steady State Min Iterations', GotIt )
       IF( .NOT. GotIt ) CoupledMinIter = 1

       OutputIntervals => ListGetIntegerArray( CurrentModel % Simulation, &
           'Output Intervals', GotIt )
       IF( GotIt ) THEN
         IF( SIZE(OutputIntervals) /= SIZE(TimeSteps) ) THEN
           CALL FatalInput('MAIN','> Output Intervals < should have the same size as > Timestep Intervals < !')
         END IF
       ELSE
         IF( .NOT. ASSOCIATED( OutputIntervals ) ) THEN
           ALLOCATE( OutputIntervals(SIZE(TimeSteps)) )
           OutputIntervals = 1
         END IF
       END IF


       IF ( FirstLoad ) &
           ALLOCATE( sTime(1), sStep(1), sInterval(1), sSize(1), &
           steadyIt(1), nonLinit(1), sPrevSizes(1,5), sPeriodicTime(1), &
           sPeriodicCycle(1), sPar(1), sScan(1), sSweep(1), sFinish(1), &
           sProduce(1),sSlice(1), sSector(1), sSliceRatio(1), sSliceWeight(1), sAngle(1), &
           sAngleVelo(1) )

       dt = 0._dp
       sTime = 0._dp
       sStep = 0
       sPeriodicTime = 0._dp
       sPeriodicCycle = 0._dp
       sScan = 0._dp
       sSize = dt
       sPrevSizes = 0_dp
       sInterval = 0._dp
       steadyIt = 0
       nonlinIt = 0
       sPar = 0
       sFinish = -1.0_dp
       sProduce = -1.0_dp
       sSlice = 0._dp
       sSector = 0._dp
       sSliceRatio = 0._dp
       sSliceWeight = 1.0_dp
       sAngle = 0.0_dp
       sAngleVelo = 0.0_dp

     END SUBROUTINE InitializeIntervals


     ! Calculate the number of timesteps for saving.
     ! This is needed for some legacy formats.
     !-----------------------------------------------------------------
     SUBROUTINE CountSavedTimesteps()

       INTEGER :: i

       TotalTimesteps = 0
       LastSaved = .FALSE.
       DO i=1,TimeIntervals
         DO timestep = 1,Timesteps(i)
           IF( OutputIntervals(i) == 0 ) CYCLE
           LastSaved = .FALSE.
           IF ( MOD(Timestep-1, OutputIntervals(i))==0 ) THEN
             LastSaved = .TRUE.
             TotalTimesteps = TotalTimesteps + 1
           END IF
         END DO
       END DO

       DO i=1,CurrentModel % NumberOfSolvers
         Solver => CurrentModel % Solvers(i)
         IF(.NOT.ASSOCIATED(Solver % Variable)) CYCLE
         IF(.NOT.ASSOCIATED(Solver % Variable % Values)) CYCLE
         When = ListGetString( Solver % Values, 'Exec Solver', GotIt )
         IF ( GotIt ) THEN
           IF ( When == 'after simulation' .OR. When == 'after all' ) THEN
             LastSaved = .FALSE.
           END IF
         ELSE
           IF ( Solver % SolverExecWhen == SOLVER_EXEC_AFTER_ALL ) THEN
             LastSaved = .FALSE.
           END IF
         END IF
       END DO

       IF ( .NOT.LastSaved ) TotalTimesteps = TotalTimesteps + 1
       IF( TotalTimesteps == 0 ) TotalTimesteps = 1

       CALL Info('MAIN','Number of timesteps to be saved: '//I2S(TotalTimesteps))

     END SUBROUTINE CountSavedTimesteps


     ! The user may request unit tests to be performed.
     ! This will be done if any reference norm is given.
     ! The success will be written to file TEST.PASSED as 0/1.
     !--------------------------------------------------------
     SUBROUTINE CompareToReferenceSolution( Finalize )
       LOGICAL, OPTIONAL :: Finalize

       INTEGER :: i, j, k, n, solver_id, TestCount=0, PassCount=0, FailCount, Dofs
       REAL(KIND=dp) :: Norm, RefNorm, Tol, Err, val, refval, dt
       TYPE(Solver_t), POINTER :: Solver
       TYPE(Variable_t), POINTER :: Var
       LOGICAL :: Found, Success = .TRUE., FinalizeOnly, CompareNorm, CompareSolution, AbsoluteErr
       CHARACTER(:), ALLOCATABLE :: PassedMsg

       REAL(KIND=dp), ALLOCATABLE :: Norms(:)

       SAVE TestCount, PassCount

       ! This is called by all partitions, also by the ones that do not make the comparison.
       IF( .NOT. PRESENT( Finalize ) ) CALL GetActiveNorms( Norms )

       IF( ParEnv % MyPe > 0 ) RETURN

       ! Write the success to a file for further use e.g. by cmake
       !----------------------------------------------------------
       FinalizeOnly = .FALSE.
       IF( PRESENT( Finalize ) ) FinalizeOnly = .TRUE.

       IF( FinalizeOnly ) THEN

         ! Nothing tested
         IF( TestCount == 0 ) RETURN

         Success = ( PassCount == TestCount )
         FailCount = TestCount - PassCount

         IF( Success ) THEN
           CALL Info('CompareToReferenceSolution',&
               'PASSED all '//I2S(TestCount)//' tests!',Level=3)
         ELSE
           CALL Warn('CompareToReferenceSolution','FAILED '//I2S(FailCount)//&
               ' tests out of '//I2S(TestCount)//'!')
         END IF

         IF( FinalizeOnly ) THEN
           IF( ParEnv % MyPe == 0 ) THEN
             IF( ParEnv % PEs > 1 ) THEN
               ! Parallel test, add the number of tasks as a suffix
               PassedMsg = "TEST.PASSED_"//I2S(ParEnv % PEs)
               OPEN( 10, FILE = PassedMsg )
             ELSE
               OPEN( 10, FILE = 'TEST.PASSED' )
             END IF
             IF( Success ) THEN
               WRITE( 10,'(I1)' ) 1
             ELSE
               WRITE( 10,'(I1)' ) 0
             END IF
             CALL FLUSH( 10 )
             CLOSE( 10 )

             dt = ListGetConstReal(CurrentModel % Simulation,'Test Passed Delay', Found )
             IF(Found) CALL WaitSec(dt)
           END IF
         END IF

         RETURN
       END IF


       DO solver_id=1,CurrentModel % NumberOfSolvers
         Solver => CurrentModel % Solvers(solver_id)

         RefNorm = ListGetConstReal( Solver % Values,'Reference Norm', CompareNorm )
         CompareSolution = ListCheckPrefix( Solver % Values,'Reference Solution')

         IF(.NOT. ( CompareNorm .OR. CompareSolution ) ) CYCLE

         Var => Solver % Variable
         IF( .NOT. ASSOCIATED( Var ) ) THEN
           CALL Warn('CompareToReferenceSolution','Variable in Solver '&
               //I2S(i)//' not associated, cannot compare')
           CYCLE
         END IF

         TestCount = TestCount + 1
         Success = .TRUE.

         ! Compare either to existing norm (ensures consistency)
         ! or to existing solution (may also be used to directly verify)
         ! Usually only either of these is given but for the sake of completeness
         ! both may be used at the same time.
         IF( CompareNorm ) THEN
           Tol = ListGetConstReal( Solver % Values,'Reference Norm Tolerance', Found )
           IF(.NOT. Found ) Tol = 1.0d-5
           Norm = Norms(solver_id)
           AbsoluteErr = ListGetLogical( Solver % Values,'Reference Norm Absolute', Found )
           Err = ABS( Norm - RefNorm )

           IF(.NOT. AbsoluteErr ) THEN
             IF( RefNorm < TINY( RefNorm ) ) THEN
               CALL Warn('CompareToReferenceSolution','Refenrece norm too small for relative error')
               AbsoluteErr = .TRUE.
             ELSE
               Err = Err / RefNorm
             END IF
           END IF

           ! Compare to given reference norm
           IF( Err > Tol .OR. Err /= Err ) THEN
             ! Warn only in the main core
             IF( ParEnv % MyPe == 0 ) THEN
               WRITE( Message,'(A,I0,A,ES15.8,A,ES15.8)') &
                   'Solver ',solver_id,' FAILED:  Norm =',Norm,'  RefNorm =',RefNorm
               CALL Warn('CompareToReferenceSolution',Message)
             END IF
             Success = .FALSE.
           ELSE
             WRITE( Message,'(A,I0,A,ES15.8,A,ES15.8)') &
                 'Solver ',solver_id,' PASSED:  Norm =',Norm,'  RefNorm =',RefNorm
             CALL Info('CompareToReferenceSolution',Message,Level=3)
           END IF
           IF( AbsoluteErr ) THEN
             WRITE( Message,'(A,ES13.6)') 'Absolute Error to reference norm:',Err
           ELSE
             WRITE( Message,'(A,ES13.6)') 'Relative Error to reference norm:',Err
           END IF
           CALL Info('CompareToReferenceSolution',Message, Level = 3 )
         END IF

         IF( CompareSolution ) THEN
           Tol = ListGetConstReal( Solver % Values,'Reference Solution Tolerance', Found )
           IF(.NOT. Found ) Tol = 1.0d-5
           Dofs = Var % Dofs
           n = 0
           RefNorm = 0.0_dp
           Norm = 0.0_dp
           Err = 0.0_dp
           DO i=1,Solver % Mesh % NumberOfNodes
             j = Var % Perm(i)
             IF( j == 0 ) CYCLE
             DO k=1,Dofs
               IF( Dofs == 1 ) THEN
                 refval = ListGetRealAtNode( Solver % Values,'Reference Solution',i,Found )
               ELSE
                 refval = ListGetRealAtNode( Solver % Values,'Reference Solution '//I2S(k),i,Found )
               END IF
               IF( Found ) THEN
                 val = Var % Values( Dofs*(j-1)+k)
                 RefNorm = RefNorm + refval**2
                 Norm = Norm + val**2
                 Err = Err + (refval-val)**2
                 n = n + 1
               END IF
             END DO
           END DO
           IF( ParEnv % PEs > 1 ) CALL Warn('CompareToReferefenSolution','Not implemented in parallel!')
           IF( n == 0 ) CALL Fatal('CompareToReferenceSolution','Could not find any reference solution')
           RefNorm = SQRT( RefNorm / n )
           Norm = SQRT( Norm / n )
           Err = SQRT( Err / n )

           IF( Err > Tol ) THEN
             ! Normally warning is done for every partition but this time it is the same for all
             IF( ParEnv % MyPe == 0 ) THEN
               WRITE( Message,'(A,I0,A,ES15.8,A,ES15.8)') &
                   'Solver ',solver_id,' FAILED:  Solution = ',Norm,'  RefSolution =',RefNorm
               CALL Warn('CompareToReferenceSolution',Message)
               WRITE( Message,'(A,ES13.6)') 'Relative Error to reference solution:',Err
               CALL Info('CompareToReferenceSolution',Message, Level = 3 )
             END IF
             Success = .FALSE.
           ELSE
             WRITE( Message,'(A,I0,A,ES15.8,A,ES15.8)') &
                 'Solver ',solver_id,' PASSED:  Solution =',Norm,'  RefSolution =',RefNorm
             CALL Info('CompareToReferenceSolution',Message,Level=3)
           END IF
         END IF

         IF( Success ) PassCount = PassCount + 1
       END DO

     END SUBROUTINE CompareToReferenceSolution


     ! Norms of the solvers for the comparison made by the 1st partition. A partition without
     ! active elements does not take part in the solution, and its norm is not up to date.
     ! If the 1st partition is such, use the norm of the first active partition.
     !----------------------------------------------------------------------------------------
     SUBROUTINE GetActiveNorms( Norms )
#if defined(ELMER_HAVE_MPI_MODULE)
       USE mpi
#endif
       REAL(KIND=dp), ALLOCATABLE :: Norms(:)
#if defined(ELMER_HAVE_MPIF_HEADER)
       INCLUDE "mpif.h"
#endif

       INTEGER :: i, n, ierr
       INTEGER, ALLOCATABLE :: Owner(:)
       TYPE(Solver_t), POINTER :: Solver

       n = CurrentModel % NumberOfSolvers
       ALLOCATE( Norms(n), Owner(n) )
       Norms = 0.0_dp
       Owner = ParEnv % PEs

       DO i=1,n
         Solver => CurrentModel % Solvers(i)
         IF( ASSOCIATED( Solver % Variable ) ) Norms(i) = Solver % Variable % Norm
         IF( .NOT. Solver % PassivePartition ) Owner(i) = ParEnv % MyPe
       END DO

       IF( ParEnv % PEs == 1 ) RETURN

       CALL MPI_ALLREDUCE( MPI_IN_PLACE, Owner, n, MPI_INTEGER, MPI_MIN, ELMER_COMM_WORLD, ierr )

       WHERE( Owner /= ParEnv % MyPe ) Norms = 0.0_dp

       CALL MPI_ALLREDUCE( MPI_IN_PLACE, Norms, n, MPI_DOUBLE_PRECISION, MPI_SUM, ELMER_COMM_WORLD, ierr )
     END SUBROUTINE GetActiveNorms


     SUBROUTINE AppendNewSolver(Model,pSolver)
       TYPE(Model_t) :: Model
       TYPE(Solver_t), POINTER :: pSolver

       TYPE(Solver_t), POINTER :: OldSolvers(:),NewSolvers(:)
       INTEGER :: i, j,j2,j3,n, AllocStat

       n = Model % NumberOfSolvers+1
       ALLOCATE( NewSolvers(n), STAT = AllocStat )
       IF( AllocStat /= 0 ) CALL Fatal('AppendNewSolver','Allocation error 1')

       OldSolvers => Model % Solvers

       CALL Info('AppendNewSolver','Increasing number of solvers to: '&
           //I2S(n),Level=8)
       DO i=1,n-1
         ! Def_Dofs is the only allocatable structure within Solver_t:
         IF( ALLOCATED( OldSolvers(i) % Def_Dofs ) ) THEN
           j = SIZE(OldSolvers(i) % Def_Dofs,1)
           j2 = SIZE(OldSolvers(i) % Def_Dofs,2)
           j3 = SIZE(OldSolvers(i) % Def_Dofs,3)
           ALLOCATE( NewSolvers(i) % Def_Dofs(j,j2,j3), STAT = AllocStat )
           IF( AllocStat /= 0 ) CALL Fatal('AppendNewSolver','Allocation error 2')
         END IF

         ! Copy the content of the Solver structure
         NewSolvers(i) = OldSolvers(i)

         ! Nullify the old structure since otherwise bad things may happen at deallocation
         NULLIFY( OldSolvers(i) % ActiveElements )
         NULLIFY( OldSolvers(i) % Mesh )
         NULLIFY( OldSolvers(i) % BlockMatrix )
         NULLIFY( OldSolvers(i) % Matrix )
         NULLIFY( OldSolvers(i) % Variable )
       END DO

       ! Deallocate the old structure and set the pointer to the new one
       DEALLOCATE( Model % Solvers )
       Model % Solvers => NewSolvers
       Model % NumberOfSolvers = n

       pSolver => NewSolvers(n)

       NULLIFY( pSolver % Matrix )
       NULLIFY( pSolver % Mesh )
       NULLIFY( pSOlver % BlockMatrix )
       NULLIFY( pSolver % Variable )
       NULLIFY( pSolver % ActiveElements )

       pSolver % PROCEDURE = C_NULL_FUNPTR
       pSolver % NumberOfActiveElements = 0
       pSolver % SolverId = n
       j = CurrentModel % NumberOfBodies
       ALLOCATE( pSolver % Def_Dofs(10,j,6),STAT=AllocStat)
       IF( AllocStat /= 0 ) CALL Fatal('AppendNewSolver','Allocation error 3')
       pSolver % Def_Dofs = -1
       pSolver % Def_Dofs(:,:,1) =  1

       pSolver % SolverId = n
       
       ! Create empty list to add some keywords to
       pSolver % Values => ListAllocate()

     END SUBROUTINE AppendNewSolver


     !------------------------------------------------------------------------
     !> Given name of a solver module find it among the active solvers and
     !> upon success return its index.
     !------------------------------------------------------------------------
     FUNCTION FindSolverByProcName(Model,ProcName) RESULT (solver_id)
       IMPLICIT NONE

       TYPE(Model_t), POINTER :: Model
       CHARACTER(*) :: ProcName
       INTEGER :: solver_id

       LOGICAL :: Found
       INTEGER :: i,j
       CHARACTER(:), ALLOCATABLE :: str
       TYPE(Solver_t), POINTER :: pSolver

       solver_id = 0
       Found = .FALSE.

       DO i=1, Model % NumberOfSolvers
         pSolver => CurrentModel % Solvers(i)
         str = ListGetString(pSolver % Values,'Procedure',Found)
         IF(.NOT. Found) CYCLE

         j = INDEX(str,ProcName)
         IF( j > 0 ) THEN
           solver_id = i
           EXIT
         END IF
       END DO

     END FUNCTION FindSolverByProcName
     !------------------------------------------------------------------------------



     ! This is a dirty hack that adds an instance of ResultOutputSolver to the list of Solvers.
     ! The idea is that it is much easier for the end user to take into use the vtu output this way.
     ! The solver itself has limited set of parameters needed and is therefore approapriate for this
     ! kind of hack. It can of course be also added as a regular solver also.
     !----------------------------------------------------------------------------------------------
     SUBROUTINE AddVtuOutputSolverHack()
       TYPE(Solver_t), POINTER :: pSolver
       CHARACTER(:), ALLOCATABLE :: str
       INTEGER :: j,k
       TYPE(ValueList_t), POINTER :: Params, Simu
       LOGICAL :: Found, VtuFormat
       INTEGER :: AllocStat
       LOGICAL, SAVE :: Visited = .FALSE.

       Simu => CurrentModel % Simulation
       str = ListGetString( Simu,'Post File',Found)
       IF(.NOT. Found) RETURN

       k = INDEX( str,'.vtu' )
       VtuFormat = ( k /= 0 )
       IF(.NOT. VtuFormat ) RETURN

       ! No use to create the same solver twice
       IF( Visited ) RETURN
       Visited = .TRUE.

       CALL Info('AddVtuOutputSolverHack','Adding ResultOutputSolver to write VTU output in file: '&
           //TRIM(str(1:k-1)))

       j = FindSolverByProcName(CurrentModel,'ResultOutputSolver')
       IF(j>0) THEN
         pSolver => CurrentModel % Solvers(j)
         IF( ListGetLogical( pSolver % Values,'Vtu Format',Found) .OR. &
             ListGetString(pSolver % Values,'Output Format',Found) == 'vtu' ) THEN
           CALL Warn('AddVtuOutputSolverHack','ResultOutputSolver instance with VTU format already exists, doing nothing!')
           RETURN
         END IF
       END IF

       ! Remove the post file from the simulation list as it will be dealt by the solver section
       CALL ListRemove( Simu,'Post File')

       ! Allocate one new solver to the end of list and get pointer to it
       CALL AppendNewSolver(CurrentModel,pSolver)

       ! Now create the ResultOutputSolver instance on-the-fly
       Params => pSolver % Values
       CALL ListAddString(Params,'Procedure', 'ResultOutputSolve ResultOutputSolver',.FALSE.)
       CALL ListAddString(Params,'Equation','InternalVtuOutputSolver')
       CALL ListAddString(Params,'Output Format','vtu')
       CALL ListAddString(Params,'Output File Name',str(1:k-1),.FALSE.)
       CALL ListAddLogical(Params,'No Matrix',.TRUE.)
       CALL ListAddNewString(Params,'Variable','-global vtu_internal_dummy')
       CALL ListAddString(Params,'Exec Solver','after saving')
       CALL ListAddLogical(Params,'Save Geometry IDs',.TRUE.)

       ! Add a few often needed keywords also if they are given in simulation section
       CALL ListCopyPrefixedKeywords( Simu, Params, 'vtu:' )

       ! It makes sense to inherit global ascii/binary flags if not given
       CALL ListCompareAndCopy(CurrentModel % Simulation, Params, 'ascii output', nooverwrite = .TRUE. )
       CALL ListCompareAndCopy(CurrentModel % Simulation, Params, 'binary output', nooverwrite = .TRUE. )

       CALL Info('AddVtuOutputSolverHack','Finished appending VTU output solver',Level=12)

     END SUBROUTINE AddVtuOutputSolverHack


     ! This is a dirty hack that adds an instance of SaveScalars to the list of Solvers.
     ! The idea is that it is much easier for the end user to add a basic instance.
     !----------------------------------------------------------------------------------------------
     SUBROUTINE AddSaveScalarsHack()
       TYPE(Solver_t), POINTER :: ABC(:), PSolver
       CHARACTER(:), ALLOCATABLE :: str
       INTEGER :: k
       TYPE(ValueList_t), POINTER :: Params, Simu
       LOGICAL :: Found, VtuFormat
       INTEGER :: AllocStat
       LOGICAL, SAVE :: Visited = .FALSE.

       Simu => CurrentModel % Simulation
       str = ListGetString( Simu,'Scalars File',Found)
       IF(.NOT. Found) RETURN

       ! No use to create the same solver twice
       IF( Visited ) RETURN
       Visited = .TRUE.

       CALL Info('AddSaveScalarsHack','Adding SaveScalars solver to write scalars into file: '&
           //TRIM(str))

       k = FindSolverByProcName(CurrentModel,'SaveScalars')
       IF(k>0) THEN
         CALL Warn('AddSaveScalarsHack','SaveScalars instance already exists, doing nothing!')
         RETURN
       END IF

       ! Allocate one new solver to the end of list and get pointer to it
       CALL AppendNewSolver(CurrentModel,pSolver)

       ! Add some keywords to the list
       Params => pSolver % Values
       CALL ListAddString(Params,'Procedure', 'SaveData SaveScalars',.FALSE.)
       CALL ListAddString(Params,'Equation','InternalSaveScalars')
       CALL ListAddString(Params,'Filename',TRIM(str),.FALSE.)
       CALL ListAddString(Params,'Exec Solver','after saving')

       ! Add a few often needed keywords also if they are given in simulation section
       CALL ListCopyPrefixedKeywords( Simu, Params, 'scalars:' )

       CALL Info('AddSaveScalarsHack','Finished appending SaveScalars solver',Level=12)

     END SUBROUTINE AddSaveScalarsHack



!------------------------------------------------------------------------------
!> Adds flags for active solvers.
!------------------------------------------------------------------------------
    SUBROUTINE AddSolvers()
!------------------------------------------------------------------------------
      INTEGER :: i,j,k,n,nlen
      LOGICAL :: InitSolver, Found, DoTiming
      TYPE(Mesh_t), POINTER :: pMesh
!------------------------------------------------------------------------------

      CALL Info('AddSolvers','Setting up '//I2S(CurrentModel % NumberOfSolvers)//&
          ' solvers',Level=10)

      ! This is a hack that sets Equation flags True for the "Active Solvers".
      ! The Equation flag is the legacy way of setting a Solver active and is still
      ! used internally. Also set WhenExec flag since we might want to call some
      ! solvers immediately.
      !----------------------------------------------------------------------------
      DO i=1,CurrentModel % NumberOfSolvers
        Solver => CurrentModel % Solvers(i)

        eq = ListGetString( Solver % Values,'Equation', Found )
        IF ( Found ) THEN
          nlen = LEN_TRIM(eq)
          DO j=1,CurrentModel % NumberOFEquations
            ActiveSolvers => ListGetIntegerArray( CurrentModel % Equations(j) % Values, &
                'Active Solvers', Found )
            IF ( Found ) THEN
              DO k=1,SIZE(ActiveSolvers)
                IF ( ActiveSolvers(k) == i ) THEN
                  CALL ListAddLogical( CurrentModel % Equations(j) % Values, eq(1:nlen), .TRUE. )
                  EXIT
                END IF
              END DO
            END IF
          END DO
        END IF

        CALL AddExecWhenFlag( Solver )
     END DO


     ! Add the dynamically linked solver to be called later
     ! First do the initialization for solvers that other solvers except
     ! before initialization having the "when created" slot.
     !---------------------------------------------------------------------
     DO i=1,CurrentModel % NumberOfSolvers
       Solver => CurrentModel % Solvers(i)
       IF ( Solver % SolverExecWhen /= SOLVER_EXEC_WHENCREATED ) CYCLE

       eq = ListGetString( Solver % Values,'Equation', Found )
       CALL Info('AddSolvers','Setting up solver '//I2S(i)//': '//TRIM(eq),Level=10)

       InitSolver = ListGetLogical( Solver % Values, 'Initialize', Found )
       IF ( Found .AND. InitSolver ) THEN
         CALL FreeMatrix( Solver % Matrix )
         CALL ListAddLogical( Solver % Values, 'Initialize', .FALSE. )
       END IF

       IF ( .NOT. C_ASSOCIATED(Solver % PROCEDURE) .OR. InitSolver ) THEN
         IF ( .NOT. ASSOCIATED( Solver % Mesh ) ) THEN
           Solver % Mesh => CurrentModel % Meshes
         END IF

         n = ListGetInteger( Solver % Values,'Relative Mesh Level',Found )
         IF( Found .AND. n /= 0) THEN
           IF( n > 0 ) CALL Fatal('AddSolvers','Relative Mesh Level should ne negative!')
           j = 0
           DO WHILE(j > n)
             pMesh => pMesh % Parent
             IF(.NOT. ASSOCIATED(pMesh)) EXIT
             j = j-1
           END DO
           IF(ASSOCIATED(pMesh) ) THEN
             CALL Info('AddSolvers','Using relative mesh level '//I2S(n),Level=10)
           ELSE
             CALL Fatal('AddSolvers','Could not find relative mesh level: '//I2S(n))
           END IF
           Solver % Mesh => pMesh
         END IF


         DoTiming = ListGetLogical( Solver % Values,'Solver Timing', Found )
         IF( DoTiming ) CALL ResetTimer('SolverInitialization')

         CurrentModel % Solver => Solver
         CALL AddEquationBasics( Solver, eq, Transient )
         CALL AddEquationSolution( Solver, Transient )

         IF( DoTiming ) CALL CheckTimer('SolverInitialization',Level=7,Delete=.TRUE.)

         CALL Info('AddSolvers','Executing solver '//I2S(i)//' immediately when created!,Level=5')
         CALL SetCurrentMesh( CurrentModel, Solver % Mesh )
         CALL SingleSolver( CurrentModel, Solver, 0.0_dp, .FALSE. )
       END IF
     END DO


     ! And now initialize the other solvers
     !---------------------------------------------------------------------
     DO i=1,CurrentModel % NumberOfSolvers
       Solver => CurrentModel % Solvers(i)
       IF ( Solver % SolverExecWhen == SOLVER_EXEC_WHENCREATED ) CYCLE

       eq = ListGetString( Solver % Values,'Equation', Found )
       CALL Info('AddSolvers','Setting up solver '//I2S(i)//': '//TRIM(eq),Level=10)

       InitSolver = ListGetLogical( Solver % Values, 'Initialize', Found )
       IF ( Found .AND. InitSolver ) THEN
         CALL FreeMatrix( Solver % Matrix )
         CALL ListAddLogical( Solver % Values, 'Initialize', .FALSE. )
       END IF

       IF ( .NOT. C_ASSOCIATED(Solver % PROCEDURE) .OR. InitSolver ) THEN
         IF ( .NOT. ASSOCIATED( Solver % Mesh ) ) THEN
           Solver % Mesh => CurrentModel % Meshes
         END IF
         CurrentModel % Solver => Solver

         DoTiming = ListGetLogical( Solver % Values,'Solver Timing', Found )
         IF( DoTiming ) CALL ResetTimer('SolverInitialization')

         CALL AddEquationBasics( Solver, eq, Transient )
         CALL AddEquationSolution( Solver, Transient )

         IF( DoTiming ) CALL CheckTimer('SolverInitialization',Level=7,Delete=.TRUE.)
       END IF
     END DO

     CALL Info('AddSolvers','Setting up solvers done',Level=12)

!------------------------------------------------------------------------------
  END SUBROUTINE AddSolvers
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Adds coordinate as variables to the current mesh structure.
!------------------------------------------------------------------------------
  SUBROUTINE AddMeshCoordinates()
!------------------------------------------------------------------------------
     CALL Info('AddMeshCoordinates','Setting mesh coordinates and time',Level=10)

     Mesh => CurrentModel % Meshes
     DO WHILE( ASSOCIATED( Mesh ) )
       CALL VariableAdd( Mesh % Variables, Mesh, &
           Name='Coordinate 1',DOFs=1,Values=Mesh % Nodes % x )

       CALL VariableAdd(Mesh % Variables,Mesh, &
           Name='Coordinate 2',DOFs=1,Values=Mesh % Nodes % y )

       CALL VariableAdd(Mesh % Variables,Mesh, &
           Name='Coordinate 3',DOFs=1,Values=Mesh % Nodes % z )
       Mesh => Mesh % Next
     END DO

!------------------------------------------------------------------------------
   END SUBROUTINE AddMeshCoordinates
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!> Adds coordinate and time variables to the current mesh structure.
!------------------------------------------------------------------------------
  SUBROUTINE AddTimeEtc()
!------------------------------------------------------------------------------
     TYPE(Variable_t), POINTER :: DtVar

     CALL Info('AddTimeEtc','Setting time and other global variables',Level=10)

     NULLIFY( Solver )

     Mesh => CurrentModel % Meshes
     DO WHILE( ASSOCIATED( Mesh ) )
       CALL VariableAdd( Mesh % Variables, Mesh, Name='Time',DOFs=1, Values=sTime )
       CALL VariableAdd( Mesh % Variables, Mesh, Name='Timestep', DOFs=1, Values=sStep )
       CALL VariableAdd( Mesh % Variables, Mesh, Name='Timestep size', DOFs=1, Values=sSize )
       CALL VariableAdd( Mesh % Variables, Mesh, Name='Timestep interval', DOFs=1, Values=sInterval )

       ! Save some previous timesteps for variable timestep multistep methods
       DtVar => VariableGet( Mesh % Variables, 'Timestep size' )
       DtVar % PrevValues => sPrevSizes

       CALL VariableAdd( Mesh % Variables, Mesh, &
               Name='nonlin iter', DOFs=1, Values=nonlinIt )
       CALL VariableAdd( Mesh % Variables, Mesh, &
               Name='coupled iter', DOFs=1, Values=steadyIt )


       IF( ListCheckPrefix( CurrentModel % Simulation,'Periodic Time') .OR. &
           ListCheckPresent( CurrentModel % Simulation,'Time Period') ) THEN
         ! For periodic systems we may do several cycles.
         CALL VariableAdd( Mesh % Variables, Mesh, Name='Periodic Time',DOFs=1, Values=sPeriodicTime )
         CALL VariableAdd( Mesh % Variables, Mesh, Name='Periodic Cycle',DOFs=1, Values=sPeriodicCycle )

         ! After convergence is reached we may start producing the results.
         CALL VariableAdd( Mesh % Variables, Mesh, Name='Finish',DOFs=1, Values=sFinish )
         CALL VariableAdd( Mesh % Variables, Mesh, Name='Produce',DOFs=1, Values=sProduce )
       END IF

       IF( ListCheckPresent( CurrentModel % Simulation,'Rotor Angle') ) THEN
         CALL VariableAdd( Mesh % Variables, Mesh, Name='rotor angle',DOFs=1, Values=sAngle )
         CALL VariableAdd( Mesh % Variables, Mesh, Name='rotor velo',DOFs=1, Values=sAngleVelo )
       END IF

       IF( ListCheckPresentAnySolver( CurrentModel,'Scanning Loops') ) THEN
         CALL VariableAdd( Mesh % Variables, Mesh, Name='scan', DOFs=1, Values=sScan )
       END IF

       IF( DoControl ) THEN
         sSweep = 1.0_dp * iSweep
         CALL VariableAdd( Mesh % Variables, Mesh, Name='run', DOFs=1, Values=sSweep )
       END IF

       sPar(1) = 1.0_dp * ParEnv % MyPe
       CALL VariableAdd( Mesh % Variables, Mesh, Name='Partition', DOFs=1, Values=sPar )

       IF( ListCheckPresent( CurrentModel % Simulation,'Parallel Slices') ) THEN
         CALL VariableAdd( Mesh % Variables, Mesh, Name='slice', DOFs=1, Values=sSlice )
         CALL VariableAdd( Mesh % Variables, Mesh, Name='slice ratio', DOFs=1, Values=sSliceRatio )
         CALL VariableAdd( Mesh % Variables, Mesh, Name='slice weight', DOFs=1, Values=sSliceWeight )
       END IF

       IF( ListCheckPresent( CurrentModel % Simulation,'Parallel Timestepping') ) THEN
         CALL VariableAdd( Mesh % Variables, Mesh, Name='time sector', DOFs=1, Values=sSector )
       END IF

       ! Add partition as a elemental field in case we have just one partition
       ! and have asked still for partitioning into many.
       IF( ParEnv % PEs == 1 .AND. ASSOCIATED( Mesh % Repartition ) ) THEN
         BLOCK
           REAL(KIND=dp), POINTER :: PartField(:)
           INTEGER, POINTER :: PartPerm(:)
           INTEGER :: i,n

           CALL Info('AddTimeEtc','Adding partitioning also as a field')

           n = Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements

           NULLIFY( PartField, PartPerm )
           ALLOCATE( PartField(n), PartPerm(n) )
           DO i=1,n
             PartPerm(i) = i
             PartField(i) = 1.0_dp * Mesh % RePartition(i)
           END DO

           CALL VariableAdd( Mesh % Variables, Mesh, Name='PartField',DOFs=1, &
               Values=PartField, Perm=PartPerm, TYPE=Variable_on_elements)
         END BLOCK
       END IF

       Mesh => Mesh % Next

     END DO
!------------------------------------------------------------------------------
   END SUBROUTINE AddTimeEtc
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Sets initial conditions for the fields.
!------------------------------------------------------------------------------
   SUBROUTINE SetInitialConditions()
!------------------------------------------------------------------------------
     USE CoordinateSystems, ONLY : CoordinateSystemDimension

     INTEGER :: DOFs
     CHARACTER(:), ALLOCATABLE :: str
     LOGICAL :: Found, NamespaceFound
     TYPE(Solver_t), POINTER :: Solver
     INTEGER, ALLOCATABLE :: Indexes(:)
     REAL(KIND=dp),ALLOCATABLE :: Work(:)

     INTEGER :: i,j,k,l,m,vect_dof,real_dof,dim

     REAL(KIND=dp) :: nrm(3),t1(3),t2(3),vec(3),tmp(3),udot
     TYPE(ValueList_t), POINTER :: BC
     TYPE(Nodes_t), SAVE :: Nodes
     LOGICAL :: nt_boundary, DG
     TYPE(Element_t), POINTER :: Element
     TYPE(Variable_t), POINTER :: var, vect_var
     LOGICAL :: AnyNameSpace
     TYPE(Element_t), POINTER :: p

     CALL Info('SetInitialConditions','Setting up initial conditions (if any)',Level=10)


     dim = CoordinateSystemDimension()

     IF (GetLogical(GetSimulation(),'Restart Before Initial Conditions',Found)) THEN
       CALL Restart()
       CALL InitCond()
     ELSE
       CALL InitCond()
       CALL Restart()
     END IF

     CALL Info('SetInitialConditions','Initial conditions set',Level=20)

!------------------------------------------------------------------------------
!    Make sure that initial values at boundaries are set correctly.
!    NOTE: This overrides the initial condition setting for field variables!!!!
!-------------------------------------------------------------------------------
     InitDirichlet = ListGetLogical( CurrentModel % Simulation, &
            'Initialize Dirichlet Conditions', GotIt )
     IF ( .NOT. GotIt ) InitDirichlet = .TRUE.

     AnyNameSpace = ListCheckPresentAnySolver( CurrentModel,'Namespace')
     NamespaceFound = .FALSE.

     vect_var => NULL()
     IF ( InitDirichlet ) THEN
       Mesh => CurrentModel % Meshes
       DO WHILE( ASSOCIATED(Mesh) )
         ALLOCATE( Work(Mesh % MaxElementDOFs) )
         CALL SetCurrentMesh( CurrentModel, Mesh )

         DO t = Mesh % NumberOfBulkElements + 1, &
                 Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements

           Element => Mesh % Elements(t)

           ! Set also the current element pointer in the model structure to
           ! reflect the element being processed:
           ! ---------------------------------------------------------------
           CurrentModel % CurrentElement => Element
           n = Element % TYPE % NumberOfNodes

           BC => GetBC()
           IF(.NOT.ASSOCIATED(BC)) CYCLE

           Var => Mesh % Variables
           DO WHILE( ASSOCIATED(Var) )
             Solver => Var % Solver
             IF ( .NOT. ASSOCIATED(Solver) ) Solver => CurrentModel % Solver

             IF( AnyNameSpace ) THEN
               str = ListGetString( Solver % Values, 'Namespace', NamespaceFound )
               IF (NamespaceFound) CALL ListPushNamespace(str)
             END IF

             ! This seems to be a more robust marker for DG type
             DG = ( Var % Type == Variable_on_nodes_on_elements )


             IF ( Var % DOFs <= 1 ) THEN
               Work(1:n) = GetReal( BC,Var % Name, gotIt )
               IF ( GotIt ) THEN

                 nt_boundary = .FALSE.
                 IF ( GetElementFamily() /= 1 ) THEN
                   k = LEN_TRIM(var % name)
                   vect_dof = ICHAR(Var % Name(k:k))-ICHAR('0');
                   IF ( vect_dof>=1 .AND. vect_dof<= 3 ) THEN
                     nt_boundary =  GetLogical( BC, &
                        'normal-tangential '//var % name(1:k-2), gotIt)

                     IF ( nt_boundary ) THEN
                       nt_boundary = .FALSE.
                       Vect_var => Mesh % Variables
                       DO WHILE( ASSOCIATED(Vect_var) )
                         IF ( Vect_var % Dofs>=dim ) THEN
                           DO real_dof=1,Vect_var % Dofs
                             nt_boundary = ASSOCIATED(Var % Values, &
                               Vect_var % Values(real_dof::Vect_var % Dofs))
                             IF ( nt_boundary ) EXIT
                           END DO
                           IF ( nt_boundary ) EXIT
                         END IF
                         Vect_var => Vect_var % Next
                       END DO
                     END IF

                     IF ( nt_boundary ) THEN
                       CALL GetElementNodes(Nodes)
                       nrm = NormalVector(Element,Nodes,0._dp,0._dp,.TRUE.)
                       SELECT CASE(Element % TYPE % DIMENSION)
                       CASE(1)
                         t1(1) =  nrm(2)
                         t1(2) = -nrm(1)
                       CASE(2)
                         CALL TangentDirections(nrm,t1,t2)
                       END SELECT

                       SELECT CASE(vect_dof)
                         CASE(1)
                           vec = nrm
                         CASE(2)
                           vec = t1
                         CASE(3)
                           vec = t2
                       END SELECT
                     END IF
                   END IF
                 END IF

                 DO j=1,n
                   IF ( DG ) THEN
                     k = 0
                     p => Element % BoundaryInfo % Left
                     IF( ASSOCIATED( p ) ) THEN
                       DO i=1,p % TYPE % NumberOfNodes
                         IF(p % NodeIndexes(i) == Element % NodeIndexes(j) ) THEN
                           k = p % DGIndexes(i); EXIT
                         END IF
                       END DO
                       IF ( ASSOCIATED(Var % Perm) ) k = Var % Perm(k)
                     END IF
                     ! The active BC could be on either side!
                     ! If this is an internal BC this may really be poorly defined.
                     IF( k == 0 ) THEN
                       p => Element % BoundaryInfo % Right
                       IF( ASSOCIATED( p ) ) THEN
                         DO i=1,p % TYPE % NumberOfNodes
                           IF(p % NodeIndexes(i) == Element % NodeIndexes(j) ) THEN
                             k = p % DGIndexes(i); EXIT
                           END IF
                         END DO
                         IF ( ASSOCIATED(Var % Perm) ) k = Var % Perm(k)
                       END IF
                     END IF
                   ELSE
                     k = Element % NodeIndexes(j)
                     IF ( ASSOCIATED(Var % Perm) ) k = Var % Perm(k)
                   END IF

                   IF ( k>0 ) THEN
                     IF ( nt_boundary ) THEN
                       DO l=1,dim
                         m = l+real_dof-vect_dof
                         tmp(l)=Vect_var % Values(Vect_var % Dofs*(k-1)+m)
                       END DO
                       udot = SUM(vec(1:dim)*tmp(1:dim))
                       tmp(1:dim)=tmp(1:dim)+(work(j)-udot)*vec(1:dim)
                       DO l=1,dim
                         m = l+real_dof-vect_dof
                         Vect_var % Values(Vect_var % Dofs*(k-1)+m)=tmp(l)
                       END DO
                     ELSE
                       Var % Values(k) = Work(j)
                     END IF
                   END IF
                 END DO
               END IF

               IF ( Transient .AND. Solver % TimeOrder==2 ) THEN
                  Work(1:n) = GetReal( BC, TRIM(Var % Name) // ' Velocity', GotIt )
                  IF ( GotIt ) THEN
                    DO j=1,n
                      k = Element % NodeIndexes(j)
                      IF ( ASSOCIATED(Var % Perm) ) k = Var % Perm(k)
                      IF ( k>0 ) Var % PrevValues(k,1) = Work(j)
                    END DO
                  END IF
                  Work(1:n) = GetReal( BC, TRIM(Var % Name) // ' Acceleration', GotIt )
                  IF ( GotIt ) THEN
                    DO j=1,n
                      k = Element % NodeIndexes(j)
                      IF ( ASSOCIATED(Var % Perm) ) k = Var % Perm(k)
                      IF ( k>0 ) THEN
                        Var % PrevValues(k,2) = Work(j)
                        Var % PrevValues(k,6) = Work(j)
                      END IF
                    END DO
                  END IF
               END IF
             ELSE
               CALL ListGetRealArray( BC, &
                 Var % Name, WorkA, n, Element % NodeIndexes, gotIt )
               IF ( GotIt ) THEN
                 DO j=1,n
                   k = Element % NodeIndexes(j)
                   IF ( ASSOCIATED(Var % Perm) ) k = Var % Perm(k)
                   IF(k>0) THEN
                     DO l=1,MIN(SIZE(WorkA,1),Var % DOFs)
                       Var % Values(Var % DOFs*(k-1)+l) = WorkA(l,1,j)
                     END DO
                   END IF
                 END DO
               ELSE
               END IF
             END IF

             IF(NamespaceFound) CALL ListPopNamespace()
             Var => Var % Next
           END DO
         END DO
         DEALLOCATE( Work )
         Mesh => Mesh % Next
       END DO
     END IF

     CALL Info('SetInitialConditions','Initial values for boundaries set',Level=20)


!------------------------------------------------------------------------------
   END SUBROUTINE SetInitialConditions
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
   SUBROUTINE InitCond()
!------------------------------------------------------------------------------
     USE Integration, ONLY : GaussIntegrationPoints_t
     USE SolverBasics, ONLY : GaussPointsAdapt
     USE ElementDescription, ONLY : ElementInfo

     TYPE(Element_t), POINTER :: Edge
     INTEGER :: DOFs,i,i2,j,k,k1,k2,l,n,n2,m,nsize
     CHARACTER(:), ALLOCATABLE :: str, VarName
     LOGICAL :: Found, ThingsToDO, NamespaceFound, AnyNameSpace
     TYPE(Solver_t), POINTER :: Solver, CSolver
     INTEGER, ALLOCATABLE :: Indexes(:)
     REAL(KIND=dp) :: Val
     REAL(KIND=dp),ALLOCATABLE :: Work(:)
     TYPE(ValueList_t), POINTER :: IC
     TYPE(Nodes_t) :: Nodes
     TYPE(GaussIntegrationPoints_t) :: IP
     REAL(KIND=dp), ALLOCATABLE :: Basis(:)
     REAL(KIND=dp) :: DetJ
     TYPE(Element_t), POINTER :: Element, p
     TYPE(ValueHandle_t) :: LocalSol_h
     LOGICAL :: Stat, FoundIC, PrevFoundIC
     INTEGER :: VarOrder, PrevBodyId
     !------------------------------------------------------------------------------

     AnyNameSpace = ListCheckPresentAnySolver( CurrentModel,'namespace')
     NameSpaceFound = .FALSE.

     Mesh => CurrentModel % Meshes
     DO WHILE( ASSOCIATED( Mesh ) )

       CALL SetCurrentMesh( CurrentModel, Mesh )

       IF( InfoActive( 30 ) ) THEN
         j = 0
         CALL Info('InitCond','Initial conditions for '//I2S(Mesh % MeshDim)//'D mesh:'//TRIM(Mesh % Name))
         Var => Mesh % Variables
         DO WHILE( ASSOCIATED(Var) )
           IF( ListCheckPresentAnyIC( CurrentModel, Var % Name ) ) THEN
             !CALL VectorValuesRange(Var % Values,SIZE(Var % Values),'PreInit: '//TRIM(Var % Name))
           END IF
           IF(Var % TYPE == Variable_on_nodes ) THEN
             IF( ASSOCIATED(Var % Perm) ) THEN
               IF(MAXVAL(Var % Perm) /= COUNT(Var % Perm > 0) ) THEN
                 PRINT *,'Perm range for: '//TRIM(Var % Name), MAXVAL(Var % Perm), COUNT(Var % Perm /= 0), &
                     SIZE(Var % Perm)
                 j = j+1
               END IF
             END IF
           END IF
           Var => Var % Next
         END DO
         IF(j>0) CALL Fatal('InitCond','Mismatch in '//I2S(j)//' nodal permutations!')
       END IF

       m = Mesh % MaxElementDofs
       n = Mesh % MaxElementNodes
       ALLOCATE( Indexes(m), Work(m) , Basis(m), Nodes % x(n), Nodes % y(n), Nodes % z(n) )

       ! First set the global variables and check whether there is anything left to do
       ThingsToDo = .FALSE.
       DO j=1,CurrentModel % NumberOfICs

         IC => CurrentModel % ICs(j) % Values

         Var => Mesh % Variables
         DO WHILE( ASSOCIATED(Var) )

           IF( .NOT. ASSOCIATED( Var % Values ) ) THEN
             Var => Var % Next
             CYCLE
           END IF

           IF( SIZE( Var % Values ) == 0 ) THEN
             Var => Var % Next
             CYCLE
           END IF

           Solver => Var % Solver
           IF ( .NOT. ASSOCIATED(Solver) ) Solver => CurrentModel % Solver

           IF( AnyNameSpace ) THEN
             str = ListGetString( Solver % Values, 'Namespace', NamespaceFound )
             IF (NamespaceFound) CALL ListPushNamespace(TRIM(str))
           END IF

           ! global variable
           IF( SIZE( Var % Values ) == Var % DOFs .OR. Var % Type == Variable_global ) THEN
             Val = ListGetCReal( IC, Var % Name, GotIt )
             IF( GotIt ) THEN
               WRITE( Message,'(A,ES12.3)') 'Initializing global variable: > '&
                   //TRIM(Var % Name)//' < to :',Val
               CALL Info('InitCond', Message,Level=8)
               Var % Values = Val
             END IF
           ELSE
             ThingsToDo = ThingsToDo .OR. &
                 ListCheckPresent( IC, TRIM(Var % Name) )
             ThingsToDo = ThingsToDo .OR. &
                 ListCheckPresent( IC, TRIM(Var % Name)//' Velocity' )
             ThingsToDo = ThingsToDo .OR. &
                 ListCheckPresent( IC, TRIM(Var % Name)//' Acceleration' )
             ThingsToDo = ThingsToDo .OR. &
                  ListCheckPresent( IC, TRIM(Var % Name)//' {e}' )
           END IF
           IF (NamespaceFound) CALL ListPopNamespace()
           Var => Var % Next
         END DO
       END DO


       ! And now do the ordinary fields
       !--------------------------------
       IF( ThingsToDo ) THEN
         DO t=1, Mesh % NumberOfBulkElements+Mesh % NumberOfBoundaryElements

           Element =>  Mesh % Elements(t)

           GotIt = .FALSE.
           IF ( ASSOCIATED(Element % BoundaryInfo) ) THEN
             i = Element % BoundaryInfo % Constraint
             IF ( i >= 1 .AND. i <= CurrentModel % NumberOfBCs) THEN
               j = ListGetInteger(CurrentModel % BCs(i) % Values, &
                   'Initial Condition',GotIt, 1, CurrentModel % NumberOfBCs )
             END IF
           END IF

           IF ( .NOT. GotIt ) THEN
             i = Element % BodyId
             IF( i == 0 ) CYCLE

             j = ListGetInteger(CurrentModel % Bodies(i) % Values, &
                 'Initial Condition',GotIt, 1, CurrentModel % NumberOfICs )
             IF ( .NOT. GotIt ) CYCLE
           END IF

           IC => CurrentModel % ICs(j) % Values
           CurrentModel % CurrentElement => Element
           n = GetElementNOFNodes()

           Var => Mesh % Variables
           DO WHILE( ASSOCIATED(Var) )

             IF( .NOT. ASSOCIATED( Var % Values ) ) THEN
               Var => Var % Next
               CYCLE
             END IF

             IF( SIZE( Var % Values ) == 0 ) THEN
               Var => Var % Next
               CYCLE
             END IF

             IF( t == 1 ) THEN
               CALL Info('InitCond','Trying to initialize variable: '//TRIM(Var % Name),Level=20)
             END IF

             Solver => Var % Solver
             IF ( .NOT. ASSOCIATED(Solver) ) THEN
              Solver => CurrentModel % Solver
            END IF
            CSolver => CurrentModel % Solver
            CurrentModel % Solver => Solver

             IF( AnyNameSpace ) THEN
               str = ListGetString( Solver % Values, 'Namespace', NamespaceFound )
               IF (NamespaceFound) CALL ListPushNamespace(TRIM(str))
             END IF

             ! global variables were already set
             IF( SIZE( Var % Values ) == Var % DOFs .OR. Var % Type == Variable_global ) THEN
               CONTINUE

             ELSE IF( Var % TYPE == Variable_on_elements ) THEN
               IF( Var % DOFs > 1 ) THEN
                 CALL Fatal('InitCond','Initialization only for scalar elements fields!')
               END IF

               Work(1:n) = GetReal( IC, Var % Name, GotIt )
               IF ( GotIt ) THEN
                 k1 = Element % ElementIndex
                 IF ( ASSOCIATED(Var % Perm) ) k1 = Var % Perm(k1)
                 IF ( k1>0 ) Var % Values(k1) = SUM( Work(1:n) ) / n
               END IF

             ELSE IF( Var % TYPE == Variable_on_gauss_points ) THEN
               ! We do this elsewhere in a more efficient manner
               CONTINUE

             ELSE IF ( Var % DOFs == 1 ) THEN

               Work(1:n) = ListGetReal( IC, Var % Name, n, Element % NodeIndexes, GotIt )

               IF ( GotIt ) THEN
                 ! Sometimes you may have both DG and bubbles,
                 ! this way DG always has priority.
                 IF( Var % TYPE == Variable_on_nodes_on_elements ) THEN
                   DO k=1,n
                     IF( ASSOCIATED( Element % DGIndexes) ) THEN
                       ! DG variable has always a permutation associated to it!
                       k1 = Var % Perm(Element % DgIndexes(k))
                     ELSE
                       k1 = 0
                       p => Element % BoundaryInfo % Left
                       IF( ASSOCIATED( p ) ) THEN
                         DO i=1,p % TYPE % NumberOfNodes
                           IF(p % NodeIndexes(i) == Element % NodeIndexes(k) ) THEN
                             k1 = Var % Perm(p % DGIndexes(i)); EXIT
                           END IF
                         END DO
                       END IF
                       IF( k1 == 0 ) THEN
                         p => Element % BoundaryInfo % Right
                         IF( ASSOCIATED( p ) ) THEN
                           DO i=1,p % TYPE % NumberOfNodes
                             IF(p % NodeIndexes(i) == Element % NodeIndexes(k) ) THEN
                               k1 = Var % Perm(p % DGIndexes(i)); EXIT
                             END IF
                           END DO
                         END IF
                       END IF
                     END IF

                     IF ( k1>0 ) Var % Values(k1) = Work(k)
                   END DO

                 ELSE
                   DOFs = GetElementDOFs( Indexes, USolver=Var % Solver )
                   DO k=1,n
                     k1 = Indexes(k)
                     IF ( ASSOCIATED(Var % Perm) ) k1 = Var % Perm(k1)
                     IF ( k1>0 ) Var % Values(k1) = Work(k)
                   END DO
                 END IF

               END IF

               IF ( Transient .AND. Solver % TimeOrder==2 ) THEN
                 Work(1:n) = GetReal( IC, TRIM(Var % Name) // ' Velocity', GotIt )
                 IF ( GotIt ) THEN
                   IF( Var % TYPE == Variable_on_nodes_on_elements ) THEN
                     Indexes(1:n) = Element % DgIndexes(1:n)
                   ELSE
                     DOFs = GetElementDOFs( Indexes, USolver=Var % Solver )
                   END IF

                   DO k=1,n
                     k1 = Indexes(k)
                     IF ( ASSOCIATED(Var % Perm) ) k1 = Var % Perm(k1)
                     IF ( k1>0 ) Var % PrevValues(k1,1) = Work(k)
                   END DO
                 END IF
                 Work(1:n) = GetReal( IC, TRIM(Var % Name) // ' Acceleration', GotIt )
                 IF ( GotIt ) THEN
                   IF( Var % TYPE == Variable_on_nodes_on_elements ) THEN
                     Indexes(1:n) = Element % DgIndexes(1:n)
                   ELSE
                     DOFs = GetElementDOFs( Indexes, USolver=Var % Solver )
                   END IF

                   DO k=1,n
                     k1 = Indexes(k)
                     IF ( ASSOCIATED(Var % Perm) ) k1 = Var % Perm(k1)
                     IF ( k1>0 ) THEN
                       Var % PrevValues(k1,2) = Work(k)
                       Var % PrevValues(k1,6) = Work(k)
                     END IF
                   END DO
                 END IF
               END IF

               IF(ASSOCIATED(Mesh % Edges)) THEN
                 IF ( i<=Mesh % NumberOfBulkElements) THEN
                   BLOCK
                     Gotit = ListCheckPresent( IC, Var % Name//' {e}' )
                   END BLOCK
                   IF ( Gotit ) THEN
                     DO k=1,Element % TYPE % NumberOfedges
                       Edge => Mesh % Edges(Element % EdgeIndexes(k))
                       l = Var % Perm(Element % EdgeIndexes(k)+Mesh % NumberOfNodes)
                       IF ( l>0 ) THEN
                         CALL VectorElementEdgeDOFs( IC, &
                             Edge, Edge % TYPE % NumberOfNodes, Element, n, &
                             TRIM(Var % Name)//' {e}', Work )
                         Var % Values(l) = Work(1)
                       END IF
                     END DO
                   END IF
                 END IF
               END IF

             ELSE
               CALL ListGetRealArray( IC, &
                   Var % Name, WorkA, n, Element % NodeIndexes, gotIt )

               IF ( GotIt ) THEN
                 DO k=1,n
                   k1 = Indexes(k)
                   IF ( ASSOCIATED(Var % Perm) ) k1 = Var % Perm(k1)
                   IF(k1>0) THEN
                     DO l=1,MIN(SIZE(WorkA,1),Var % DOFs)
                       IF ( k1>0 ) Var % Values(Var % DOFs*(k1-1)+l) = WorkA(l,1,k)
                     END DO
                   END IF
                 END DO
               END IF
             END IF
             IF(NamespaceFound) CALL ListPopNamespace()
             Var => Var % Next
           END DO
           CSolver => CurrentModel % Solver
         END DO

         ! Here we do just the gauss point values for now.
         ! It would really make sense to do the ICs in this order since probably
         ! there are quite few IC variables to set but quite many elements.

         Var => Mesh % Variables
         DO WHILE( ASSOCIATED(Var) )

           VarName = TRIM(Var % Name)
           Solver => Var % Solver
           IF ( .NOT. ASSOCIATED(Solver) ) Solver => CurrentModel % Solver

           IF( AnyNameSpace ) THEN
             str = ListGetString( Solver % Values, 'Namespace', NamespaceFound )
             IF (NamespaceFound) CALL ListPushNamespace(TRIM(str))
           END IF

           VarOrder = -1
           DO VarOrder = 0, 2
             IF( VarOrder == 0 ) THEN
               VarName = TRIM(Var % Name)
             ELSE IF( VarOrder == 1 ) THEN
               VarName = TRIM(Var % Name )//' Velocity'
             ELSE IF( VarOrder == 2 ) THEN
               VarName = TRIM(Var % Name )//' Acceleration'
             END IF

             !CALL ListInitElementKeyword( LocalSol_h,'Initial Condition',VarName, &
             !    FoundSomewhere = Found )
             Found = ListCheckPresentAnyIC( CurrentModel, VarName )

             IF( Found .AND. VarOrder > 0 ) THEN
               IF ( .NOT. ( Transient .AND. Solver % TimeOrder==2 ) ) THEN
                 CALL Warn('InitCond','We can only set timederivative for transients')
                 Found = .FALSE.
               END IF
             END IF

             IF( Found ) THEN

               CALL ListInitElementKeyword( LocalSol_h,'Initial Condition',VarName )

               IF( Var % TYPE /= Variable_on_gauss_points ) CYCLE

               CALL Info('InitCond','Initializing gauss point field: '//TRIM(VarName),Level=7)
               IF( Var % DOFs > 1 ) THEN
                 CALL Fatal('InitCond','Initialization only for scalar elemental fields!')
               END IF

100            PrevBodyId = -1
               DO t=1, Mesh % NumberOfBulkElements+Mesh % NumberOfBoundaryElements

                 Element => Mesh % Elements(t)

                 i = Element % BodyId
                 IF( i == 0 ) CYCLE

                 IF( i == PrevBodyId ) THEN
                   FoundIC = PrevFoundIC
                 ELSE
                   j = ListGetInteger(CurrentModel % Bodies(i) % Values, &
                       'Initial Condition',FoundIC, 1, CurrentModel % NumberOfICs )
                   IF ( FoundIC ) THEN
                     IC => CurrentModel % ICs(j) % Values
                     FoundIC = ListCheckPresent( IC, VarName )
                   END IF
                   PrevFoundIC = FoundIC
                 END IF

                 IF( .NOT. FoundIC ) CYCLE

                 CurrentModel % CurrentElement => Element
                 n = GetElementNOFNodes()

                 k1 = Var % Perm( Element % ElementIndex )
                 k2 = Var % Perm( Element % ElementIndex + 1 )

                 IF( k2- k1 > 0 ) THEN

                   IP = GaussPointsAdapt( Element, Solver )

                   IF( k2 - k1 /= Ip % n ) THEN
                     CALL Info('InitCond','Number of Gauss points has changed, redoing permutations!',Level=8)
                     CALL UpdateIpPerm( Solver, Var % Perm )
                     nsize = MAXVAL( Var % Perm )

                     CALL Info('InitCond','Total number of new IP dofs: '//I2S(nsize))

                     IF( SIZE( Var % Values ) /= Var % Dofs * nsize ) THEN
                       DEALLOCATE( Var % Values )
                       ALLOCATE( Var % Values( nsize * Var % Dofs ) )
                     END IF
                     Var % Values = 0.0_dp
                     GOTO 100
                   END IF

                   Nodes % x(1:n) = Mesh % Nodes % x(Element % NodeIndexes)
                   Nodes % y(1:n) = Mesh % Nodes % y(Element % NodeIndexes)
                   Nodes % z(1:n) = Mesh % Nodes % z(Element % NodeIndexes)

                   DO k=1,IP % n
                     stat = ElementInfo( Element, Nodes, IP % U(k), IP % V(k), &
                         IP % W(k), detJ, Basis )

                     val = ListGetElementReal( LocalSol_h,Basis,Element,Found,GaussPoint=k)

                     IF( VarOrder == 0 ) THEN
                       Var % Values(k1+k) = val
                     ELSE
                       Var % PrevValues(k1+k,VarOrder) = val
                     END IF

                   END DO

                 END IF
               END DO
             END IF
           END DO
           IF(NamespaceFound) CALL ListPopNamespace()
           Var => Var % Next
         END DO
       END IF

       DEALLOCATE( Indexes, Work, Basis, Nodes % x, Nodes % y, Nodes % z)

       IF( InfoActive( 20 ) ) THEN
         Var => Mesh % Variables
         DO WHILE( ASSOCIATED(Var) )
           IF( ListCheckPresentAnyIC( CurrentModel, Var % Name ) ) THEN
             CALL VectorValuesRange(Var % Values,SIZE(Var % Values),'PostInit: '//TRIM(Var % Name))
           END IF
           Var => Var % Next
         END DO
       END IF

       Mesh => Mesh % Next
     END DO

!------------------------------------------------------------------------------
   END SUBROUTINE InitCond
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Check if we are restarting and if yes, read in field values.
!------------------------------------------------------------------------------
   SUBROUTINE Restart()
!------------------------------------------------------------------------------
     LOGICAL :: Gotit, DoIt
     INTEGER :: i, j, k, l
     REAL(KIND=dp) :: StartTime
     TYPE(Mesh_t), POINTER :: Mesh, pMesh
     TYPE(ValueList_t), POINTER :: RestartList
     LOGICAL, ALLOCATABLE :: MeshDone(:)
     INTEGER, POINTER :: MeshesToRestart(:)
     LOGICAL :: CheckMesh, DoMesh, isParallel
!------------------------------------------------------------------------------


     ! Count the number of meshes first so that we can identify them
     j = 0
     pMesh => CurrentModel % Meshes
     DO WHILE( ASSOCIATED(pMesh) )
       j = j + 1
       pMesh => pMesh % Next
     END DO
     ALLOCATE( MeshDone( j ) )
     MeshDone = .FALSE.


     ! Do Solver-mesh specific restart only
     !-----------------------------------------------------------------
     IF ( ListCheckPresentAnySolver( CurrentModel,'Restart File') ) THEN
       DO i=1, CurrentModel % NumberOfSolvers
         RestartList => CurrentModel % Solvers(i) % Values

         RestartFile = ListGetString( RestartList, 'Restart File', GotIt )
         IF ( GotIt ) THEN

           Mesh => CurrentModel % Solvers(i) % Mesh
           IF( .NOT. ASSOCIATED(Mesh) ) THEN
             CALL Warn('Restart','Solver has no mesh associated!')
             CYCLE
           END IF

           DoIt = .TRUE.
           pMesh => CurrentModel % Meshes
           j = 0
           DO WHILE( ASSOCIATED(pMesh) )
             j = j + 1
             pMesh => pMesh % Next
             IF( ASSOCIATED( Mesh, pMesh ) ) THEN
               IF( MeshDone(j) ) THEN
                 DoIt = .FALSE.
               ELSE
                 MeshDone(j) = .TRUE.
               END IF
             END IF
           END DO

           ! Variables for this mesh already done!
           IF(.NOT. DoIt ) CYCLE

           CALL Info('Restart','Perfoming solver specific Restart for: '//TRIM(Mesh % Name),Level=6)
           IF ( LEN_TRIM(Mesh % Name) > 0 ) THEN
             OutputName = TRIM(Mesh % Name) // '/' // TRIM(RestartFile)
           ELSE
             OutputName = RestartFile
           END IF

           ! If we have single mesh we have the luxury of using either parallel or serial restart
           isParallel = ParEnv % PEs > 1
           IF(isParallel .AND. Mesh % SingleMesh ) THEN
             isParallel = ListGetLogical( RestartList,'Restart Parallel',Found )
           END IF
           IF(isParallel) OutputName = OutputName // '.' // i2s(ParEnv % MyPe)

           CALL SetCurrentMesh( CurrentModel, Mesh )

           k = ListGetInteger( RestartList,'Restart Position',GotIt, minv=0 )
           CALL LoadRestartFile( OutputName, k, Mesh, SolverId = i )

           StartTime = ListGetConstReal( RestartList ,'Restart Time',GotIt)
           IF( GotIt ) THEN
             Var  => VariableGet( Mesh % Variables, 'Time' )
             IF ( ASSOCIATED( Var ) )  Var % Values(1) = StartTime
           END IF
         END IF

       END DO
     END IF

     ! Do the standard global restart
     !-----------------------------------------------------------------
     RestartList => CurrentModel % Simulation

     ! We may suppress restart from certain meshes.
     ! This was initially only related to calving, but no need to limit to that.
     l = 0
     MeshesToRestart => ListGetIntegerArray(RestartList,&
         'Meshes To Restart', CheckMesh )

     RestartFile = ListGetString( RestartList, 'Restart File', GotIt )
     IF ( GotIt ) THEN
       k = ListGetInteger( RestartList,'Restart File Number',GotIt)
       IF( GotIt ) RestartFile = TRIM(RestartFile)//'_'//I2S(k)//'nc'

       k = ListGetInteger( RestartList,'Restart Position',GotIt, minv=0 )
       Mesh => CurrentModel % Meshes

       j = 0
       DO WHILE( ASSOCIATED(Mesh) )
         j = j + 1

         ! Make sure that if a mesh has already been restarted
         ! it is not being done again.
         IF( MeshDone(j) ) THEN
           CALL Info('Restart','Already done mesh: '//TRIM(Mesh % Name))
           Mesh => Mesh % Next
           CYCLE
         END IF
         MeshDone(j) = .TRUE.

         CALL Info('Restart','Perfoming global Restart for: '//TRIM(Mesh % Name),Level=6)

         IF ( LEN_TRIM(Mesh % Name) > 0 ) THEN
           OutputName = TRIM(Mesh % Name) // '/' // TRIM(RestartFile)
         ELSE
           OutputName = TRIM(RestartFile)
         END IF

         isParallel = ParEnv % PEs > 1
         IF(isParallel .AND. Mesh % SingleMesh ) THEN
           isParallel = ListGetLogical( RestartList,'Restart Parallel',Found )
         END IF
         IF(isParallel ) OutputName = TRIM(OutputName) // '.' // i2s(ParEnv % MyPe)

         l = l+1

         DoMesh = .TRUE.
         IF(CheckMesh) THEN
           DoMesh = (ANY(MeshesToRestart == l))
         END IF

         IF( DoMesh ) THEN
           CALL SetCurrentMesh( CurrentModel, Mesh )
           CALL LoadRestartFile( OutputName, k, Mesh )

           StartTime = ListGetConstReal( RestartList ,'Restart Time',GotIt)
           IF( GotIt ) THEN
             Var  => VariableGet( Mesh % Variables, 'Time' )
             IF ( ASSOCIATED( Var ) )  Var % Values(1) = StartTime
           END IF
         END IF
         Mesh => Mesh % Next
       END DO
     ELSE
       StartTime = ListGetConstReal( CurrentModel % Simulation  ,'Start Time',GotIt)
       Mesh => CurrentModel % Meshes

       j = 0
       IF( GotIt ) THEN
         DO WHILE( ASSOCIATED(Mesh) )
           j = j + 1

           ! Make sure that if a mesh has already been restarted
           ! it is not being done again.
           IF( MeshDone(j) ) THEN
             CALL Info('Restart','Already done mesh: '//TRIM(Mesh % Name))
             Mesh => Mesh % Next
             CYCLE
           END IF
           MeshDone(j) = .TRUE.
           Var  => VariableGet( Mesh % Variables, 'Time' )
           IF ( ASSOCIATED( Var ) )  Var % Values(1) = StartTime
           WRITE(Message,*) 'Found "Start Time" (without restart) and setting time-variable to t=',StartTime
           CALL INFO("Restart",Message,Level=1)
         END DO
       END IF
     END IF


!------------------------------------------------------------------------------
   END SUBROUTINE Restart
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Execute the individual solvers in defined sequence.
!------------------------------------------------------------------------------
   SUBROUTINE ExecSimulation(TimeIntervals,  CoupledMinIter, &
       CoupledMaxIter, OutputIntervals, Transient, Scanning)
!------------------------------------------------------------------------------
     USE Integration, ONLY : GaussPointsInitialized, GaussPointsInit
     IMPLICIT NONE
     INTEGER :: TimeIntervals,CoupledMinIter, CoupledMaxIter,OutputIntervals(:)
     LOGICAL :: Transient,Scanning
!------------------------------------------------------------------------------
     INTEGER :: interval, timestep, i, j, k, n
     REAL(KIND=dp) :: dt, ddt, dtfunc, timeleft
     INTEGER :: cum_timestep
     INTEGER, SAVE ::  stepcount, RealTimestep
     LOGICAL :: ExecThis,SteadyStateReached=.FALSE.,PredCorrControl, &
         DivergenceControl, HaveDivergence
     REAL(KIND=dp) :: CumTime, MaxErr, AdaptiveLimit, &
         AdaptiveMinTimestep, AdaptiveMaxTimestep, timePeriod
     ! With "Adaptive Rough Timestep" the last substep may overshoot the end of
     ! the timestep. RoughShift is the time the solution is ahead of the nominal
     ! time, StepLength the length that remains to the nominal end of the step.
     REAL(KIND=dp) :: RoughShift, StepLength, ProbeStep, ReqStep
     ! The size the controller asked for before the end of the interval cut or
     ! stretched it, and how much a step may be stretched to reach the end.
     REAL(KIND=dp) :: DdtWanted, AdaptiveStretch, Remains, StretchLimit
     LOGICAL :: AdaptiveLookahead, GotSmart
     ! A solver of the try diverged (or did not converge, if so asked)
     LOGICAL :: TryDiverged
     LOGICAL :: GotReq
     ! SmallestCount counts the steps since the last rejection over the intervals:
     ! with few substeps per interval a reset at each would never let the step grow.
     INTEGER :: SmallestCount=0, AdaptiveKeepSmallest, StepControl=-1, nSolvers
     INTEGER :: TryNonlinIter = 0
     LOGICAL :: AdaptiveTime = .TRUE., AdaptiveRough, AdaptiveSmart, Found, DoIt
     INTEGER :: AllocStat
     REAL(KIND=dp) :: AdaptiveIncrease, AdaptiveDecrease, AdaptiveSafety, &
         AdaptiveAbsError, StepFactor
     LOGICAL :: WeightedError, GotAbsError, StepAccepted, PredictorError, UsePredictor
     INTEGER :: ErrorOrder, ErrorSolver
     CHARACTER(:), ALLOCATABLE :: ErrorType
     TYPE(Solver_t), POINTER :: Solver
     ! Solver norms after the full step of adaptive timestepping
     REAL(KIND=dp), ALLOCATABLE, SAVE :: FullNorm(:)
     REAL(KIND=dp) :: newtime, prevtime=0, maxtime, exitcond
     INTEGER, SAVE :: PrevMeshI = 0
     INTEGER :: nPeriodic, nSlices, nTimes, iSlice, iTime
     LOGICAL :: ParallelTime, ParallelSlices, IsPeriodic
     CHARACTER(*), PARAMETER :: Caller = 'ExecSimulation'

     !$OMP PARALLEL
     IF(.NOT.GaussPointsInitialized()) CALL GaussPointsInit()
     !$OMP END PARALLEL

     nSolvers = CurrentModel % NumberOfSolvers
     DO i=1,nSolvers
        Solver => CurrentModel % Solvers(i)
        IF ( .NOT. C_ASSOCIATED(Solver % PROCEDURE) ) CYCLE
        DoIt = ( Solver % SolverExecWhen == SOLVER_EXEC_AHEAD_ALL )
        IF(.NOT. DoIt) THEN
          DoIt = ListGetLogical( Solver % Values,'Before All',Found ) .OR. &
              ListGetLogical( Solver % Values,'Before Simulation',Found )
        END IF

        IF( DoIt ) THEN
          ! solver to be called prior to time looping can never be transient
          dt = 1.0_dp
          CALL SolverActivate( CurrentModel,Solver,dt,.FALSE. )
        END IF
     END DO

     IF( ListGetLogical( CurrentModel % Simulation,'Calculate Mesh Pieces',Found ) .OR. &
         ListCheckPresent( CurrentModel % Simulation,'Desired Mesh Pieces') ) THEN
       CALL CalculateMeshPieces( CurrentModel % Mesh )
     END IF

     ! Predictor-Corrector time stepping control
     PredCorrControl = ListGetLogical( CurrentModel % Simulation, &
         'Predictor-Corrector Control', gotIt)

     ! Divergence control
     DivergenceControl = ListGetLogical( CurrentModel % Simulation, &
         'Convergence Control', gotIt)

     AdaptiveTime = ListGetLogical( CurrentModel % Simulation, &
         'Adaptive Timestepping', GotIt )

     stepcount = 0
     DO interval = 1, TimeIntervals
        stepcount = stepcount + Timesteps(interval)
     END DO

     dt = 1.0_dp
     cum_Timestep = 0
     ddt = -1.0_dp
     RoughShift = 0.0_dp

     ! For parallel timestepping we need to divide the periodic timesteps for each partition.
     ParallelTime = ListGetLogical( CurrentModel % Simulation,'Parallel Timestepping', GotIt ) &
         .AND. ( ParEnv % PEs > 1 )

     ! For parallel slices we need to introduce the slices
     ! Let this be active even for serial case to have consistent setup
     ParallelSlices = ListGetLogical( CurrentModel % Simulation,'Parallel Slices',GotIt )
         !.AND. ( ParEnv % PEs > 1 )

     IF( ParallelTime .OR. ParallelSlices ) THEN
       IF( ParEnv % PEs > 1 ) THEN
         IF(.NOT. ListGetLogical( CurrentModel % Simulation,'Single Mesh',GotIt ) ) THEN
           CALL FatalInput(Caller,'Parallel time and slices only available with "Single Mesh"')
         END IF
       END IF
     END IF


     nSlices = 1
     nTimes = 1
     iTime = 0
     iSlice = 0

     IF( ParallelTime .AND. ParallelSlices ) THEN
       nSlices = ListGetInteger( CurrentModel % Simulation,'Number Of Slices',GotIt)
       IF(GotIt) THEN
         IF( nSlices > ParEnv % PEs ) THEN
           CALL FatalInput(Caller,'"Number Of Slices" cannot be be larger than #np')
         END IF
       ELSE
         IF( ParEnv % PEs == 1 ) THEN
           CALL ListAddInteger( CurrentModel % Simulation,'Number Of Slices',nSlices)
         ELSE
           CALL FatalInput(Caller,'We need "Number Of Slices" with parallel timestepping')
         END IF
       END IF
       IF( MODULO( ParEnv % PEs, nSlices ) /= 0 ) THEN
         CALL FatalInput(Caller,'For hybrid parallelism #np must be divisible with "Number of Slices"')
       END IF
       nTimes = ParEnv % PEs / nSlices
       CALL ListAddInteger( CurrentModel % Simulation,'Number Of Times',nTimes )
       iSlice = MODULO( ParEnv % MyPe, nSlices )
       iTime = ParEnv % MyPe / nSlices
     ELSE IF( ParallelTime ) THEN
       nTimes = ParEnv % PEs
       iTime = ParEnv % MyPe
       CALL ListAddInteger( CurrentModel % Simulation,'Number Of Times',nTimes )
       CALL ListAddInteger( CurrentModel % Simulation,'Number Of Slices',nSlices )
       CALL Info(Caller,'Setting one time sector for each partition!')
     ELSE IF( ParallelSlices ) THEN
       nSlices = ParEnv % PEs
       iSlice = ParEnv % MyPe
       CALL ListAddInteger( CurrentModel % Simulation,'Number Of Times',nTimes )
       CALL ListAddInteger( CurrentModel % Simulation,'Number Of Slices',nSlices )
       CALL Info(Caller,'Setting one slice for each partition!')
     END IF

     IF( nTimes > 1 ) THEN
       DO i=1,SIZE(Timesteps,1)
         IF( MODULO( Timesteps(i), nTimes ) /= 0 ) THEN
           CALL FatalInput(Caller,'"Timestep Intervals" should be divisible by nTimes: '//I2S(nTimes))
         END IF
         Timesteps(i) = Timesteps(i) / nTimes
       END DO
       CALL Info(Caller,'Divided timestep intervals equally for each partition!',Level=4)
     END IF

     IsPeriodic = ListCheckPrefix( CurrentModel % Simulation,'Periodic Time') .OR. &
         ListCheckPresent( CurrentModel % Simulation,'Time Period' )

     nPeriodic = ListGetInteger( CurrentModel % Simulation,'Periodic Timesteps',GotIt )
     IF( ParallelTime ) THEN
       IF( nPeriodic <= 0 ) THEN
         CALL FatalInput(Caller,'Parallel timestepping requires "Periodic Timesteps"')
       END IF
       IF( MODULO( nPeriodic, nTimes ) /= 0 ) THEN
         CALL FatalInput(Caller,'For parallel timestepping "Periodic Timesteps" must be divisible by #np')
       END IF
       nPeriodic = nPeriodic / nTimes
     END IF

     IF( ListGetLogical( CurrentModel % Simulation,'Parallel Slices',GotIt ) ) THEN
       IF( nSlices <= 1 ) THEN
         sSlice = 0.0_dp
         sSliceRatio = 0.0_dp
         sSliceWeight = 1.0_dp
       ELSE
         sSlice = 1.0_dp * iSlice
         sSliceRatio = ( iSlice + 0.5_dp ) / nSlices - 0.5_dp
         sSliceWeight = 1.0_dp / nSlices
       END IF

       BLOCK
         REAL :: z_min, z_max, z_mid
         z_min = ListGetConstReal(CurrentModel % Simulation,'Extruded Min Coordinate',GotIt)
         z_max = ListGetConstReal(CurrentModel % Simulation,'Extruded Max Coordinate',GotIt)

         IF( GotIt .AND. nSlices > 1) THEN
           z_mid = 0.5_dp * ( z_min + z_max )
           CALL Info(Caller,'Moving parallel slices in z-direction!',Level=6)
           i = CurrentModel % Mesh % NumberOfNodes
           CurrentModel % Mesh % Nodes % z(1:i) = z_mid + (z_max-z_min) * sSliceRatio(1)
         END IF
       END BLOCK
     END IF

     IF( ListGetLogical( CurrentModel % Simulation,'Parallel Timestepping',GotIt ) ) THEN
       IF( nTimes <= 1 ) THEN
         sSector = 0.0_dp
       ELSE
         sSector = 1.0_dp * iTime
       END IF
     END IF

     DO interval = 1,TimeIntervals

!------------------------------------------------------------------------------
!      go through number of timesteps within an interval
!------------------------------------------------------------------------------
       timePeriod = ListGetCReal(CurrentModel % Simulation, 'Time Period',gotIt)
       IF(.NOT.GotIt) timePeriod = HUGE(timePeriod)

       IF(GetNameSpaceCheck()) THEN
         IF(Scanning) THEN
           CALL ListPushNamespace('scan:')
         ELSE IF(Transient) THEN
           CALL ListPushNamespace('time:')
         ELSE
           CALL ListPushNamespace('steady:')
         END IF
       END IF

       RealTimestep = 1

       timestep = 1
       DO WHILE(timestep <= Timesteps(interval))

         cum_Timestep = cum_Timestep + 1
         sStep(1) = cum_Timestep

         IF ( GetNamespaceCheck() ) THEN
           IF( Scanning ) THEN
             CALL ListPushNamespace('scan '//i2s(cum_Timestep)//':')
           ELSE IF ( Transient ) THEN
             CALL ListPushNamespace('time '//i2s(cum_Timestep)//':')
           ELSE
             CALL ListPushNamespace('steady '//i2s(cum_Timestep)//':')
           END IF
         END IF

         ! Sometimes when timestep depends on time we need to have first timestep size
         ! given separately to avoid problems.
         GotIt = .FALSE.
         IF( cum_Timestep == 1 ) THEN
           dtfunc = ListGetCReal( CurrentModel % Simulation,'First Timestep Size',GotIt )
           IF(GotIt) dt = dtfunc
         END IF

         IF ( ( Transient .OR. Scanning ) .AND. .NOT. GotIt ) THEN
           dtfunc = ListGetCReal( CurrentModel % Simulation,'Timestep Function',GotIt )
           IF(GotIt) THEN
             CALL Warn(Caller,'Obsolete keyword > Timestep Function < , use > Timestep Size < instead')
           ELSE
             dtfunc = ListGetCReal( CurrentModel % Simulation,'Timestep Size', gotIt)
           END IF
           IF( GotIt ) THEN
             BLOCK
               TYPE(Variable_t), POINTER :: tVar
               INTEGER :: dtiter
               REAL(KIND=dp) :: t0
               dtiter = ListGetInteger( CurrentModel % Simulation,'Timestep Size Iterations',Found)

               ! If timestep size depends on time i.e. dt=dt(t) we may sometimes want to iterate
               ! so that the timestep is consistent with the new time t+dt i.e. dt=dt(t+dt).
               IF( dtiter > 0 ) THEN
                 tVar => VariableGet( CurrentModel % Mesh % Variables, 'time' )
                 IF(ASSOCIATED(tVar)) THEN
                   t0 = tVar % Values(1)
                   ! Iterate for consistent time + timestep size.
                   DO i=1,dtiter
                     tVar % Values(1) = t0 + dtfunc
                     dtfunc = ListGetCReal( CurrentModel % Simulation,'Timestep Size' )
                   END DO
                   ! Revert back to original time, this will be added later on again.
                   tVar % Values(1) = t0
                 END IF
               END IF
             END BLOCK
           END IF

           IF(GotIt) THEN
             dt = dtfunc
             IF(dt < EPSILON(dt) ) THEN
               WRITE(Message,'(A,ES12.3)') 'Timestep smaller than epsilon: ',dt
               CALL Fatal(Caller, Message)
             END IF
           ELSE
             dt = TimestepSizes(interval,1)
             IF( GotTimestepRatios ) THEN
               BLOCK
                 REAL(KIND=dp) :: q
                 q = TimestepRatios(interval,1)
                 IF( ABS(1-q) > EPSILON(q) ) dt = dt * q**(timestep-1)
               END BLOCK
             END IF

           END IF
         END IF

!------------------------------------------------------------------------------
         ! Predictor-Corrector time stepping control
         IF ( PredCorrControl ) THEN
           CALL PredictorCorrectorControl( CurrentModel, dt, timestep )
         END IF

!------------------------------------------------------------------------------

         IF( AdaptiveTime ) THEN
           AdaptiveLimit = ListGetConstReal( CurrentModel % Simulation, &
               'Adaptive Time Error', GotIt )
           IF ( .NOT. GotIt ) THEN
             CALL FatalInput('MAIN','Adaptive Time Error must be given for ' // &
                 'adaptive stepping scheme.')
           END IF
           AdaptiveKeepSmallest = ListGetInteger( CurrentModel % Simulation, &
               'Adaptive Keep Smallest', GotIt, minv=0  )

           ! "weighted": weighted RMS norm of the difference between the solutions
           ! of the full step and the two half steps, see WeightedTimeError.
           ! "norm": relative change in the norms of the solvers (or an external
           ! "Adaptive Error Measure"), the original measure.
           ! "predictor" (default): the weighted norm of the local error estimated
           ! from the difference of the solution and its extrapolation from the
           ! history (BDF methods), one solve per try. Step doubling is used until
           ! the history is long enough, and for other methods. See PredictorTimeError.
           ErrorType = ListGetString( CurrentModel % Simulation, &
               'Adaptive Error Type', GotIt )
           IF( .NOT. GotIt ) ErrorType = 'predictor'
           PredictorError = .FALSE.
           SELECT CASE( ErrorType )
           CASE( 'weighted' )
             WeightedError = .TRUE.
           CASE( 'predictor' )
             WeightedError = .TRUE.
             PredictorError = .TRUE.
           CASE( 'norm' )
             WeightedError = .FALSE.
           CASE DEFAULT
             CALL FatalInput(Caller,'Unknown "Adaptive Error Type": '//TRIM(ErrorType))
           END SELECT

           AdaptiveAbsError = ListGetConstReal( CurrentModel % Simulation, &
               'Adaptive Time Error Absolute', GotAbsError )
           AdaptiveSafety = ListGetConstReal( CurrentModel % Simulation, &
               'Adaptive Safety Factor', GotIt )
           IF(.NOT. GotIt) AdaptiveSafety = 0.9_dp
        END IF

         IF( AdaptiveTime .OR. DivergenceControl ) THEN
           AdaptiveMaxTimestep = ListGetConstReal( CurrentModel % Simulation, &
               'Adaptive Max Timestep', GotIt )
           IF ( GotIt ) THEN
             AdaptiveMaxTimestep =  MIN(AdaptiveMaxTimeStep, dt)
           ELSE
             AdaptiveMaxTimestep =  dt
           END IF

           AdaptiveMinTimestep = ListGetConstReal( CurrentModel % Simulation, &
               'Adaptive Min Timestep', GotIt )
           IF(.NOT. GotIt) AdaptiveMinTimestep = 1.0d-8 * AdaptiveMaxTimestep

           AdaptiveIncrease =  ListGetConstReal( CurrentModel % Simulation, &
               'Adaptive Increase Coefficient', GotIt )
           IF(.NOT. GotIt) AdaptiveIncrease = 2.0_dp

           AdaptiveDecrease =  ListGetConstReal( CurrentModel % Simulation, &
               'Adaptive Decrease Coefficient', GotIt )
           IF(.NOT. GotIt) AdaptiveDecrease = 0.5_dp

           AdaptiveRough = ListGetLogical( CurrentModel % Simulation, &
               'Adaptive Rough Timestep', GotIt )

           AdaptiveSmart = ListGetLogical( CurrentModel % Simulation, &
               'Adaptive Smart Timestep', GotSmart )

           AdaptiveStretch = ListGetConstReal( CurrentModel % Simulation, &
               'Adaptive Timestep Stretch', GotIt )
           IF(.NOT. GotIt) AdaptiveStretch = 0.1_dp

           RejectNotConverged = ListGetLogical( CurrentModel % Simulation, &
               'Adaptive Reject Not Converged', GotIt )
         END IF


!------------------------------------------------------------------------------
         IF(cum_Timestep == 1 .AND. ListGetLogical( CurrentModel % Simulation,'Timestep Start Zero',GotIt) ) THEN
           CALL Info(Caller,'Not advancing the 1st timestep!')
         ELSE
           ! The nominal end of the step, see RoughShift
           sTime(1) = sTime(1) + dt - RoughShift
         END IF

         IF( nPeriodic > 0 ) THEN
           IF( ParallelTime ) THEN
             timePeriod = nTimes * nPeriodic * dt
             IF( cum_Timestep == 1 ) THEN
               sTime(1) = sTime(1) + iTime * nPeriodic * dt
             ELSE IF( MODULO( cum_Timestep, nPeriodic ) == 1 ) THEN
               CALL Info(Caller,'Making jump in time-parallel scheme!')
               sTime(1) = sTime(1) + nPeriodic * (nTimes - 1) * dt
             END IF
           ELSE
             timePeriod = nPeriodic * dt
           END IF
         END IF

         IF( isPeriodic ) THEN
           sPeriodicCycle(1) = sTime(1) / timePeriod
           sPeriodicTime(1) = MODULO( sTime(1), timePeriod )
         END IF

         ! Move the old timesteps one step down the ladder
         IF(timestep > 1 .OR. interval > 1) THEN
           DO i = SIZE(sPrevSizes,2),2,-1
             sPrevSizes(1,i) = sPrevSizes(1,i-1)
           END DO
           sPrevSizes(1,1) = sSize(1)
         END IF
         sSize(1) = dt

         sInterval(1) = interval
         IF (.NOT. Transient ) steadyIt(1) = steadyIt(1) + 1

!-----------------------------------------------------------------------------
         IF( ListCheckPresent( CurrentModel % Simulation,'Rotor Angle') ) THEN
           BLOCK
             REAL(KIND=dp) :: PrevAngle
             PrevAngle = sAngle(1)
             sAngle(1) = ListGetCReal( CurrentModel % Simulation,'Rotor Angle')
             sAngleVelo(1) = (sAngle(1)-PrevAngle)/dt
             WRITE(Message,'(A,ES12.3)') '"Rotor Angle" set to value: ',sAngle(1)
             CALL Info(Caller,Message,Level=6)
             WRITE(Message,'(A,ES12.3)') '"Rotor Velo" set to value: ',sAngleVelo(1)
             CALL Info(Caller,Message,Level=6)
           END BLOCK
         END IF

!------------------------------------------------------------------------------

         BLOCK
           TYPE(Mesh_t), POINTER :: Mesh
           REAL(KIND=dp) :: MeshR
           CHARACTER(:), ALLOCATABLE :: MeshStr

           IF( ListCheckPresent( GetSimulation(), 'Mesh Name Index') ) THEN
             ! we cannot have mesh depend on "time" or "timestep" if they are not available as
             ! variables.
             Mesh => CurrentModel % Meshes
             CALL VariableAdd( Mesh % Variables, Mesh, Name='Time',DOFs=1, Values=sTime )
             CALL VariableAdd( Mesh % Variables, Mesh, Name='Timestep', DOFs=1, Values=sStep )

             MeshR = GetCREal( GetSimulation(), 'Mesh Name Index',gotIt )
             i = NINT( MeshR )

             IF( i > 0 .AND. i /= PrevMeshI ) THEN
               MeshStr = ListGetString( GetSimulation(),'Mesh Name '//I2S(i),GotIt)
               IF( GotIt ) THEN
                 CALL Info(Caller,'Swapping mesh to: '//MeshStr,Level=5)
               ELSE
                 CALL FatalInput(Caller,'Could not find >Mesh Name '//I2S(i)//'<')
               END IF
               CALL SwapMesh( CurrentModel, Mesh, MeshStr )
               PrevMeshI = i
             END IF
           END IF
         END BLOCK

!------------------------------------------------------------------------------

                  
!------------------------------------------------------------------------------
         IF ( ParEnv % MyPE == 0 ) THEN
           CALL Info( 'MAIN', ' ', Level=3 )
           CALL Info( 'MAIN', '-------------------------------------', Level=3 )

           IF ( Transient .OR. Scanning ) THEN
             WRITE( Message,'(A,ES12.3)') 'Time: '//i2s(cum_Timestep)//'/'// &
                   i2s(stepcount)//':', sTime(1)
             CALL Info( 'MAIN', Message, Level=3 )

             newtime= RealTime()

             IF( cum_Timestep > 1 ) THEN
               maxtime = ListGetConstReal( CurrentModel % Simulation,'Real Time Max',GotIt)
               IF( GotIt ) THEN
                 WRITE( Message,'(A,F8.3)') 'Fraction of real time left: ',&
                     1.0_dp-(RealTime()-RT0)/ maxtime
               END IF

               ! This gives elapsed time in same format as estimated time
               timeleft = (newtime-RT0)
               IF( timeleft > 1 ) THEN
                 IF (timeleft >= 10 * 3600) THEN
                   WRITE( Message,'(A)') 'Elapsed time: '//I2S(NINT(timeleft/3600))//' hours'
                 ELSE IF (timeleft >= 3600) THEN
                   WRITE( Message,'(A,F5.1,A)') 'Elapsed time:',timeleft/3600,' hours'
                 ELSE IF(timeleft >= 60) THEN
                   WRITE( Message,'(A,F5.1,A)') 'Elapsed time:',timeleft/60,' minutes'
                 ELSE
                   WRITE( Message,'(A,F5.1,A)') 'Elapsed time:',timeleft,' seconds'
                 END IF
                 CALL Info( 'MAIN', Message, Level=6 )
               END IF

               ! Compute estimated time left in seconds
               timeleft = (stepcount-(cum_Timestep-1))*(newtime-prevtime)

               ! No sense to show too short estimated times
               IF( timeleft > 1 ) THEN
                 IF (timeleft >= 10 * 3600) THEN ! >10 hours
                   WRITE( Message,'(A)') 'Estimated time left: '//I2S(NINT(timeleft/3600))//' hours'
                 ELSE IF (timeleft >= 3600) THEN   ! >1 hours
                   WRITE( Message,'(A,F5.1,A)') 'Estimated time left:',timeleft/3600,' hours'
                 ELSE IF(timeleft >= 60) THEN ! 1 to 60 minutes
                   WRITE( Message,'(A,F5.1,A)') 'Estimated time left:',timeleft/60,' minutes'
                 ELSE                         ! 1 to 60 seconds
                   WRITE( Message,'(A,F5.1,A)') 'Estimated time left:',timeleft,' seconds'
                 END IF
                 CALL Info( 'MAIN', Message, Level=3 )
               END IF

             END IF
             prevtime = newtime
           ELSE
             WRITE( Message, * ) 'Steady state iteration: ',cum_Timestep
             CALL Info( 'MAIN', Message, Level=3 )
           END IF

           CALL Info( 'MAIN', '-------------------------------------', Level=3 )
           CALL Info( 'MAIN', ' ', Level=3 )
         END IF

!------------------------------------------------------------------------------
!        Solve any and all governing equations in the system
!------------------------------------------------------------------------------

         IF ( Transient .AND. AdaptiveTime ) THEN

            IF(.NOT. ALLOCATED( FullNorm ) ) ALLOCATE( FullNorm( nSolvers ) )

            CumTime = 0.0d0
            IF ( ddt > AdaptiveMaxTimestep ) ddt = AdaptiveMaxTimestep

            s = sTime(1) - dt + RoughShift
            CALL BeginSubsteps( timestep > 1 .OR. interval > 1 )
            StepLength = dt - RoughShift

            ! The size of the first substep. Starting from the largest size may
            ! take many rejections: far from it the error estimate does not
            ! scale with the step and each rejection cuts it by a bounded factor.
            ! By default the error of a small probe step, which is discarded,
            ! gives the size that meets the tolerance.
            IF( ddt < 0.0_dp .AND. WeightedError ) THEN
              ProbeStep = ListGetConstReal( CurrentModel % Simulation, &
                  'Adaptive Initial Timestep', GotIt )
              IF( GotIt ) THEN
                ddt = MAX( MIN( ProbeStep, AdaptiveMaxTimestep ), AdaptiveMinTimestep )
              ELSE
                DoIt = ListGetLogical( CurrentModel % Simulation, &
                    'Adaptive Initial Probe', GotIt )
                IF( .NOT. GotIt ) DoIt = .TRUE.
                IF( DoIt ) THEN
                  ProbeStep = MAX( 1.0d-3 * AdaptiveMaxTimestep, AdaptiveMinTimestep )
                  CALL SaveTimeState( SubstepState )
                  CALL ListRemove( CurrentModel % Simulation,'Adaptive Timestep Request')
                  CALL ResetConvergence()
                  CALL SetSubstep( ProbeStep, s + ProbeStep )
                  CALL SolveEquations( CurrentModel, ProbeStep, Transient, &
                      CoupledMinIter, CoupledMaxIter, SteadyStateReached, RealTimestep, &
                      BeforeTime = .TRUE., AtTime = .TRUE., AfterTime = .FALSE.)
                  CALL StoreFullStep()
                  CALL RestoreTimeState( SubstepState )
                  CALL SetSubstep( ProbeStep/2, s + ProbeStep/2 )
                  CALL SolveEquations( CurrentModel, ProbeStep/2, Transient, &
                      CoupledMinIter, CoupledMaxIter, SteadyStateReached, RealTimestep, &
                      BeforeTime = .TRUE., AtTime = .TRUE., AfterTime = .FALSE.)
                  CALL SetSubstep( ProbeStep/2, s + ProbeStep )
                  CALL SolveEquations( CurrentModel, ProbeStep/2, Transient, &
                      CoupledMinIter, CoupledMaxIter, SteadyStateReached, RealTimestep, &
                      BeforeTime = .TRUE., AtTime = .TRUE., AfterTime = .FALSE.)
                  CALL WeightedTimeError( AdaptiveLimit, AdaptiveAbsError, GotAbsError, &
                      MaxErr, ErrorOrder, ErrorSolver )
                  IF( ListCheckPresent( CurrentModel % Simulation,'Adaptive Error Measure') ) THEN
                    MaxErr = MAX( MaxErr, ListGetConstReal( CurrentModel % Simulation, &
                        'Adaptive Error Measure' ) / AdaptiveLimit )
                  END IF
                  ! A diverged probe gives no error: start below its size
                  IF( SolversDiverged() ) MaxErr = HUGE( MaxErr )
                  CALL RestoreTimeState( SubstepState )

                  IF( MaxErr /= MaxErr .OR. MaxErr > HUGE(MaxErr) ) THEN
                    ddt = AdaptiveDecrease * ProbeStep
                  ELSE IF( MaxErr <= TINY(MaxErr) .OR. ErrorOrder == HUGE(ErrorOrder) ) THEN
                    ddt = AdaptiveMaxTimestep
                  ELSE
                    ddt = AdaptiveSafety * ProbeStep * MaxErr**(-1.0_dp/(ErrorOrder+1))
                  END IF
                  ReqStep = ListGetConstReal( CurrentModel % Simulation, &
                      'Adaptive Timestep Request', GotReq )
                  IF( GotReq ) ddt = MIN( ddt, ReqStep )
                  ddt = MAX( MIN( ddt, AdaptiveMaxTimestep ), AdaptiveMinTimestep )
                  WRITE(Message,'(A,ES12.4,A,ES12.4,A,ES12.4)') 'Probe step ',ProbeStep,&
                      ' error ',MaxErr,': initial substep ',ddt
                  CALL Info(Caller, Message, Level=4)
                END IF
              END IF
            END IF
            IF ( ddt < 0.0_dp ) ddt = AdaptiveMaxTimestep

            ! With the error controlled steps look ahead to the end of the
            ! interval, so that no sliver of a step is left to be taken there:
            ! besides its own solve, it would make the next interval start from
            ! its size. "Adaptive Smart Timestep" given selects the old ways.
            AdaptiveLookahead = WeightedError .AND. .NOT. GotSmart
            StretchLimit = AdaptiveMaxTimestep

            DO WHILE( CumTime < StepLength-1.0d-12 )
              DdtWanted = ddt
              IF( .NOT. AdaptiveRough ) THEN
                Remains = StepLength - CumTime
                ddt = MIN( Remains, ddt )
                IF( AdaptiveLookahead ) THEN
                  IF( Remains <= DdtWanted * (1+1.0d-10) ) THEN
                    ! Fits, but for roundoff
                    ddt = Remains
                  ELSE IF( Remains <= (1.0_dp + AdaptiveStretch) * DdtWanted .AND. &
                      Remains <= StretchLimit * (1+1.0d-10) .AND. StepControl /= -1 ) THEN
                    ! A little longer than asked for, to reach the end, but not
                    ! right after a rejection nor beyond what a solver asked for
                    ddt = Remains
                  ELSE IF( Remains < 2 * DdtWanted ) THEN
                    ! Two equal steps, rather than the one asked for and a sliver
                    ddt = Remains / 2
                  END IF
                ELSE IF( AdaptiveSmart ) THEN
                  ! If the next timestep will not get us home but the next one would
                  ! then split the timestep equally into two parts.
                  IF( StepLength - CumTime - ddt > 1.0d-12 ) THEN
                    CALL Info(Caller,'Splitted timestep into two equal parts',Level=12)
                    ddt = MIN( ddt, ( StepLength - CumTime ) / 2.0_dp )
                  END IF
                END IF

              END IF

               ! Store the state before the start of the step
               CALL SaveTimeState( SubstepState )
               ! A solver may ask for a smaller step during the try (the PNEWDT
               ! of a UMAT): the smallest size asked for.
               CALL ListRemove( CurrentModel % Simulation,'Adaptive Timestep Request')

               UsePredictor = .FALSE.
               IF( PredictorError ) UsePredictor = PredictorReady()

               ! Solve with full timestep
               CALL ResetConvergence()
               CALL SetSubstep( ddt, s + CumTime + ddt )
               CALL SolveEquations( CurrentModel, ddt, Transient, &
                   CoupledMinIter, CoupledMaxIter, SteadyStateReached, RealTimestep, &
                   BeforeTime = .TRUE., AtTime = .TRUE., AfterTime = .FALSE.)

               ! A solver that diverged rejects the try, without its error estimate
               ! and the rest of its solves.
               TryDiverged = SolversDiverged()
               IF( .NOT. TryDiverged ) THEN

                 IF( UsePredictor ) THEN
                   CALL PredictorTimeError( AdaptiveLimit, AdaptiveAbsError, GotAbsError, &
                       MaxErr, ErrorOrder, ErrorSolver )
                 ELSE IF( WeightedError ) THEN
                   CALL StoreFullStep()
                 ELSE
                   ! External adaptive error given
                   MaxErr = ListGetConstReal( CurrentModel % Simulation, &
                       'Adaptive Error Measure', GotIt )

                   FullNorm = 0.0_dp
                   DO i=1,nSolvers
                     Solver => CurrentModel % Solvers(i)
                     IF ( .NOT. ASSOCIATED( Solver % Variable ) ) CYCLE
                     IF ( .NOT. ASSOCIATED( Solver % Variable % Values ) ) CYCLE
                     FullNorm(i) = Solver % Variable % Norm
                   END DO
                 END IF

                 IF( .NOT. UsePredictor ) THEN
                   ! Test the error for two steps of half the size
                   CALL RestoreTimeState( SubstepState )

                   CALL ResetConvergence()
                   CALL SetSubstep( ddt/2, s + CumTime + ddt/2 )
                   CALL SolveEquations( CurrentModel, ddt/2, Transient, &
                       CoupledMinIter, CoupledMaxIter, SteadyStateReached, RealTimestep, &
                       BeforeTime = .TRUE., AtTime = .TRUE., AfterTime = .FALSE.)
                   IF( PredictorError ) CALL StoreHalfStep()

                   CALL SetSubstep( ddt/2, s + CumTime + ddt )
                   CALL SolveEquations( CurrentModel, ddt/2, Transient, &
                       CoupledMinIter, CoupledMaxIter, SteadyStateReached, RealTimestep, &
                       BeforeTime = .TRUE., AtTime = .TRUE., AfterTime = .FALSE.)
                 END IF
                 TryDiverged = SolversDiverged()
               END IF

               TryNonlinIter = 0
               IF( TryDiverged ) THEN
                 StepAccepted = .FALSE.
                 MaxErr = HUGE( MaxErr )
                 StepFactor = AdaptiveDecrease
               ELSE IF( WeightedError ) THEN
                 ! Error relative to the tolerances, the step is fine if it is <= 1
                 IF( .NOT. UsePredictor ) CALL WeightedTimeError( AdaptiveLimit, &
                     AdaptiveAbsError, GotAbsError, MaxErr, ErrorOrder, ErrorSolver )

                 ! An embedded estimate of the last half step (Runge-Kutta 2 sets it)
                 ! detects also the instability of an explicit method, which the
                 ! step doubling may not.
                 IF( ListCheckPresent( CurrentModel % Simulation,'Adaptive Error Measure') ) THEN
                   MaxErr = MAX( MaxErr, ListGetConstReal( CurrentModel % Simulation, &
                       'Adaptive Error Measure' ) / AdaptiveLimit )
                 END IF
                 StepAccepted = ( MaxErr <= 1.0_dp )

                 ! The optimal size for the next step, within the given bounds
                 IF( MaxErr /= MaxErr .OR. MaxErr > HUGE(MaxErr) ) THEN
                   StepFactor = AdaptiveDecrease
                 ELSE IF( MaxErr <= TINY(MaxErr) ) THEN
                   StepFactor = AdaptiveIncrease
                 ELSE
                   StepFactor = AdaptiveSafety * MaxErr**(-1.0_dp/(ErrorOrder+1))
                 END IF
                 StepFactor = MAX( AdaptiveDecrease, MIN( AdaptiveIncrease, StepFactor ) )

                 ! For the log: the nonlinear iterations the try took
                 TryNonlinIter = TryNonlinIterations()
               ELSE
                 MaxErr = ABS( MaxErr - ListGetConstReal( CurrentModel % Simulation, &
                     'Adaptive Error Measure', GotIt ) )

                 ! If not measure given then use the maximum change in norm as the measure
                 IF ( .NOT. GotIt ) THEN
                   MaxErr = 0.0d0
                   DO i=1,nSolvers
                     Solver => CurrentModel % Solvers(i)
                     IF ( .NOT. ASSOCIATED( Solver % Variable ) ) CYCLE
                     IF ( .NOT. ASSOCIATED( Solver % Variable % Values ) ) CYCLE
                     IF ( FullNorm(i) /= Solver % Variable % Norm ) THEN
                       Maxerr = MAX(Maxerr,ABS(FullNorm(i) - Solver % Variable % Norm)/&
                           FullNorm(i) )
                     END IF
                   END DO
                 END IF
                 StepAccepted = ( MaxErr < AdaptiveLimit )
               END IF

               ! The step is rejected when a solver asks for a smaller size than
               ! that of the substeps which would be accepted: the full step with
               ! the predictor estimate, the half steps with step doubling.
               ReqStep = ListGetConstReal( CurrentModel % Simulation, &
                   'Adaptive Timestep Request', GotReq )
               IF( GotReq ) THEN
                 IF( UsePredictor ) THEN
                   IF( ReqStep < ddt * (1-1.0d-10) ) StepAccepted = .FALSE.
                 ELSE
                   IF( ReqStep < ddt/2 * (1-1.0d-10) ) StepAccepted = .FALSE.
                 END IF
               END IF

               WRITE(Message,'(A,3ES20.12)') 'Adaptive(cum,ddt,err): ', CumTime, ddt, MaxErr
               IF( UsePredictor ) Message = TRIM(Message)//' (predictor)'
               IF( TryDiverged ) Message = TRIM(Message)//' (diverged)'
               IF( TryNonlinIter > 0 ) Message = TRIM(Message)//' iter '//I2S(TryNonlinIter)
               IF( GotReq ) THEN
                 WRITE(Message,'(A,ES12.4)') TRIM(Message)//' request ',ReqStep
               END IF
               CALL Info(Caller, Message, Level=4)

               ! We have a success no need to redo this step
               IF ( StepAccepted .OR. ddt <= AdaptiveMinTimestep ) THEN
                 IF( .NOT. StepAccepted ) THEN
                   WRITE(Message,'(A,ES12.4,A,ES12.4)') 'Accepting timestep ',ddt,&
                       ' at the minimum size with error ',MaxErr
                   CALL Warn(Caller, Message)
                   IF( TryDiverged ) CALL Warn(Caller,'A solver diverged even at the minimum timestep size')
                   IF( WeightedError .AND. ErrorSolver > 0 ) THEN
                     CALL Warn(Caller,'The error is from solver '//I2S(ErrorSolver)//&
                         ': if its field starts from zero give it "Adaptive Time Error Absolute"')
                   END IF
                 END IF
                 CumTime = CumTime + ddt
                 RealTimestep = RealTimestep+1

                 IF( PredictorError ) CALL PushStepHistory( .NOT. UsePredictor )

                 ! Finally solve only the postprocessing solver after the timestep has
                 ! been accepted. The last step taken was the 2nd half step, or the
                 ! full step with the predictor estimate.
                 IF( UsePredictor ) THEN
                   CALL SolveEquations( CurrentModel, ddt, Transient, &
                       CoupledMinIter, CoupledMaxIter, SteadyStateReached, RealTimestep, &
                       BeforeTime = .FALSE., AtTime = .FALSE., AfterTime = .TRUE.)
                 ELSE
                   CALL SolveEquations( CurrentModel, ddt/2, Transient, &
                       CoupledMinIter, CoupledMaxIter, SteadyStateReached, RealTimestep, &
                       BeforeTime = .FALSE., AtTime = .FALSE., AfterTime = .TRUE.)
                 END IF

                 IF( WeightedError ) THEN
                   ! After a rejection keep the size for "Adaptive Keep Smallest" steps
                   IF ( SmallestCount >= AdaptiveKeepSmallest .OR. StepControl > 0 ) THEN
                     StepControl   = 1
                     SmallestCount = 0
                   ELSE
                     StepFactor = MIN( StepFactor, 1.0_dp )
                     StepControl   = 0
                     SmallestCount = SmallestCount + 1
                   END IF
                   ! A step cut short by the end of the interval says little of
                   ! the size the next one could have: when its error does not
                   ! object, continue from the size asked for before the cut. The
                   ! growth is still limited, as the step history of the
                   ! variable step BDF continues over the cut.
                   IF( AdaptiveLookahead .AND. StepControl == 1 .AND. StepFactor >= 1.0_dp .AND. &
                       ddt < DdtWanted * (1-1.0d-10) ) THEN
                     ddt = MAX( StepFactor * ddt, MIN( DdtWanted, AdaptiveIncrease * ddt ) )
                   ELSE
                     ddt = StepFactor * ddt
                   END IF
                   ddt = MIN( ddt, AdaptiveMaxTimeStep )
                   ddt = MAX( ddt, AdaptiveMinTimestep )
                 ELSE IF ( SmallestCount >= AdaptiveKeepSmallest .OR. StepControl > 0 ) THEN
                   ddt = MIN( AdaptiveIncrease * ddt, AdaptiveMaxTimeStep )
                   StepControl   = 1
                   SmallestCount = 0
                 ELSE
                   StepControl   = 0
                   SmallestCount = SmallestCount + 1
                 END IF
               ELSE
                 CALL RestoreTimeState( SubstepState )
                 IF( WeightedError ) THEN
                   ddt = MAX( StepFactor * ddt, AdaptiveMinTimestep )
                   SmallestCount = 0
                 ELSE
                   ddt = AdaptiveDecrease * ddt
                 END IF
                 StepControl = -1
               END IF
               IF( GotReq ) ddt = MAX( MIN( ddt, ReqStep ), AdaptiveMinTimestep )
               StretchLimit = AdaptiveMaxTimestep
               IF( GotReq ) StretchLimit = MIN( StretchLimit, ReqStep )
             END DO
            ! "Timestep size" is left to the size of the last substep, as the
            ! history of sizes continues from it.
            IF( AdaptiveRough ) THEN
              ! The last substep may have overshot: label the solution with the
              ! time it really is at, and shorten the next step by the overshoot
              ! so that the nominal times are kept on average.
              sTime(1) = s + CumTime
              RoughShift = CumTime - StepLength
              IF( ABS( RoughShift ) > 1.0d-12 ) THEN
                WRITE(Message,'(A,ES12.5,A,ES12.5)') 'Rough timestep ends at ',sTime(1),&
                    ', ahead of the nominal time by ',RoughShift
                CALL Info(Caller,Message,Level=6)
              END IF
            ELSE
              sTime(1) = s + dt
            END IF

          ELSE IF( DivergenceControl ) THEN
            ! This is still tentative
            CALL Info(Caller,'Solving equations with divergence control',Level=6)

            CumTime = 0.0d0
            ddt = AdaptiveIncrease * ddt
            IF ( ddt < 0.0_dp .OR. ddt > AdaptiveMaxTimestep ) ddt = AdaptiveMaxTimestep
            s = sTime(1) - dt + RoughShift
            CALL BeginSubsteps( timestep > 1 .OR. interval > 1 )
            !StepControl = 0

            StepLength = dt - RoughShift
            DO WHILE( CumTime < StepLength-1.0d-12 )

              IF( .NOT. AdaptiveRough ) THEN
                ddt = MIN( StepLength - CumTime, ddt )
                IF( AdaptiveSmart ) THEN
                  IF( StepLength - CumTime - ddt > 1.0d-12 ) THEN
                    CALL Info(Caller,'Splitted timestep into two equal parts',Level=12)
                    ddt = MIN( ddt, ( StepLength - CumTime ) / 2.0_dp )
                  END IF
                END IF
              END IF

              CALL SaveTimeState( SubstepState )
              CALL SetSubstep( ddt, s + CumTime + ddt )

              CALL SolveEquations( CurrentModel, ddt, Transient, &
                  CoupledMinIter, CoupledMaxIter, SteadyStateReached, RealTimestep, &
                  BeforeTime = .TRUE., AtTime = .TRUE., AfterTime = .FALSE.)

              HaveDivergence = .FALSE.
              DO i=1,nSolvers
                Solver => CurrentModel % Solvers(i)
                IF( ASSOCIATED( Solver % Variable ) ) THEN
                  IF( Solver % Variable % NonlinConverged > 1 ) THEN
                    CALL Info(Caller,'Solver '//I2S(i)//' has diverged',Level=8)
                    HaveDivergence = .TRUE.
                    EXIT
                  END IF
                END IF
              END DO

              IF( .NOT. HaveDivergence ) THEN
                CALL Info(Caller,'No solver has diverged',Level=8)

                ! Finally solve only the postprocessing solver after the timestep has been accepted
                CALL SolveEquations( CurrentModel, ddt, Transient, &
                    CoupledMinIter, CoupledMaxIter, SteadyStateReached, RealTimestep, &
                    BeforeTime = .FALSE., AtTime = .FALSE., AfterTime = .TRUE.)

                ! If step control was active for this interval then we can
                ! again start to increase timestep, otherwise not

                CumTime = CumTime + ddt
                RealTimestep = RealTimestep+1

                !IF ( StepControl > 0 ) THEN
                  ddt = AdaptiveIncrease * ddt
                  IF( ddt > AdaptiveMaxTimestep ) THEN
                    ddt = AdaptiveMaxTimestep
                    StepControl = 0
                  END IF
                !END IF
             ELSE
               IF( ddt < AdaptiveMinTimestep * (1+1.0d-8) ) THEN
                 CALL Fatal(Caller,'Could not find stable timestep above given minimum')
               END IF

               CALL Info(Caller,'Reducing timestep due to divergence problems!',Level=6)

               ddt = MAX( AdaptiveDecrease * ddt, AdaptiveMinTimestep )
               StepControl = 1

               CALL Info(Caller,'Reverting to previous timestep as initial guess',Level=8)
               CALL RestoreTimeState( SubstepState )
             END IF
            END DO
            IF( AdaptiveRough ) THEN
              ! The last substep may have overshot: label the solution with the
              ! time it really is at, and shorten the next step by the overshoot
              ! so that the nominal times are kept on average.
              sTime(1) = s + CumTime
              RoughShift = CumTime - StepLength
              IF( ABS( RoughShift ) > 1.0d-12 ) THEN
                WRITE(Message,'(A,ES12.5,A,ES12.5)') 'Rough timestep ends at ',sTime(1),&
                    ', ahead of the nominal time by ',RoughShift
                CALL Info(Caller,Message,Level=6)
              END IF
            ELSE
              sTime(1) = s + dt
            END IF
          ELSE
            CALL SolveEquations( CurrentModel, dt, Transient, &
              CoupledMinIter, CoupledMaxIter, SteadyStateReached, RealTimestep )
            RealTimestep = RealTimestep+1
         END IF
!------------------------------------------------------------------------------
!        Save results to disk, if requested
!------------------------------------------------------------------------------

         LastSaved = .FALSE.

         IF( OutputIntervals(Interval) /= 0 ) THEN

           CALL SaveToPost(0)
           k = MOD( Timestep-1, OutputIntervals(Interval) )

           IF ( k == 0 .OR. SteadyStateReached ) THEN
             DO i=1,nSolvers
               Solver => CurrentModel % Solvers(i)
               IF ( .NOT. C_ASSOCIATED(Solver % PROCEDURE) ) CYCLE
               ExecThis = ( Solver % SolverExecWhen == SOLVER_EXEC_AHEAD_SAVE)
               When = ListGetString( Solver % Values, 'Exec Solver', GotIt )
               IF ( GotIt ) ExecThis = ( When == 'before saving')
               IF( ExecThis ) CALL SolverActivate( CurrentModel,Solver,dt,Transient )
             END DO

             ! Output file is used to Save the results for restart.
             ! Optionally we may save just the final stage which saves disk space and time.
             IF( .NOT. ListGetLogical( CurrentModel % Simulation,'Output File Final Only',GotIt) ) THEN
               CALL SaveCurrent(Timestep)
             END IF

             CALL SaveToPost(TimeStep)
             LastSaved = .TRUE.

             DO i=1,nSolvers
               Solver => CurrentModel % Solvers(i)
               IF ( .NOT. C_ASSOCIATED(Solver % PROCEDURE) ) CYCLE
               ExecThis = ( Solver % SolverExecWhen == SOLVER_EXEC_AFTER_SAVE)
               When = ListGetString( Solver % Values, 'Exec Solver', GotIt )
               IF ( GotIt ) ExecThis = ( When == 'after saving')
               IF( ExecThis ) CALL SolverActivate( CurrentModel,Solver,dt,Transient )
             END DO
           END IF
         END IF

         ! SplitFEM: This probably takes place after all visualization etc. are done.
         ! We do not need the old meshes any more. Next timestep we should make a fresh start.
         IF( ANY( CurrentModel % Solvers(1:nSolvers) % SplitFEM ) ) THEN
           CALL SplitFEMRevert(CurrentModel)
         END IF
         !----------------------------------------------------------------------------
         
!------------------------------------------------------------------------------
         CALL ListPopNameSpace()
!------------------------------------------------------------------------------

         maxtime = ListGetCReal( CurrentModel % Simulation,'Real Time Max',GotIt)
         IF( GotIt .AND. RealTime() - RT0 > maxtime ) THEN
            CALL Info('MAIN','Reached allowed maximum real time, exiting...',Level=3)
            GOTO 100
         END IF

         exitcond = ListGetCReal( CurrentModel % Simulation,'Exit Condition',GotIt)
         IF( GotIt .AND. exitcond > 0.0_dp ) THEN
            CALL Info('MAIN','Found a positive exit condition, exiting...',Level=3)
            GOTO 100
         END IF

         IF( sFinish(1) > 0.0_dp ) THEN
           CALL Info('MAIN','Finishing condition "finish" found to be positive, exiting...',Level=3)
           GOTO 100
         END IF

!------------------------------------------------------------------------------

         IF ( SteadyStateReached .AND. .NOT. (Transient .OR. Scanning) ) THEN
            IF ( Timestep >= CoupledMinIter ) EXIT
         END IF

         ! if extra steps have been added need to check if the loop needs extended
         ! (used for calving algorithm)
         IF(Transient) THEN
            Timesteps => ListGetIntegerArray( CurrentModel % Simulation, &
            'Timestep Intervals', GotIt )
            IF ( .NOT.GotIt ) THEN
                CALL FatalInput('ElmerSolver', 'Keyword > Timestep Intervals < MUST be ' //  &
                    'defined for transient and scanning simulations' )
            END IF
         END IF
         Timestep = Timestep + 1

         stepcount = 0
         DO i = 1, TimeIntervals
            stepcount = stepcount + Timesteps(i)
         END DO

!------------------------------------------------------------------------------
       END DO ! timestep within an iterval
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
     END DO ! timestep intervals, i.e. the simulation
!------------------------------------------------------------------------------

     BLOCK
       TYPE(Solver_t), POINTER :: iSolver

       DO i=1,CurrentModel % NumberOfSolvers
         iSolver => CurrentModel % Solvers(i)
         IF( iSolver % NumberOfConstraintModes > 0 ) THEN
           IF( ListGetLogical( iSolver % Values,'Steady State Constraint Modes', Found ) ) THEN
             CALL FinalizeLumpedMatrix( iSolver )
           END IF
         END IF
       END DO
     END BLOCK

100  CONTINUE

     CALL ListPopNamespace()

     DO i=1,nSolvers
        Solver => CurrentModel % Solvers(i)
        IF ( .NOT. C_ASSOCIATED(Solver % PROCEDURE) ) CYCLE
        When = ListGetString( Solver % Values, 'Exec Solver', GotIt )
        IF ( GotIt ) THEN
           IF ( When == 'after simulation' .OR. When == 'after all' ) THEN
              CALL SolverActivate( CurrentModel,Solver,dt,Transient )
              !IF( ASSOCIATED(Solver % Variable) ) THEN
              ! This construct seems to be for cases when we solve something "after all"
              ! that affects results elsewhere. Hence we set "LastSaved" to false even
              ! if it would be true before.
              !IF (ASSOCIATED(Solver % Variable % Values) ) LastSaved = .FALSE.
              !END IF
           END IF
        ELSE
           IF ( Solver % SolverExecWhen == SOLVER_EXEC_AFTER_ALL ) THEN
              CALL SolverActivate( CurrentModel,Solver,dt,Transient )
              !IF( ASSOCIATED(Solver % Variable) ) THEN
              !  IF (ASSOCIATED(Solver % Variable % Values) ) LastSaved = .FALSE.
              !END IF
           END IF
        END IF
     END DO

!------------------------------------------------------------------------------
!    Always save the last step to output
!-----------------------------------------------------------------------------
     IF ( .NOT.LastSaved ) THEN
       DO i=1,CurrentModel % NumberOfSolvers
         Solver => CurrentModel % Solvers(i)
         IF ( .NOT. C_ASSOCIATED(Solver % PROCEDURE) ) CYCLE
         ExecThis = ( Solver % SolverExecWhen == SOLVER_EXEC_AHEAD_SAVE)
         When = ListGetString( Solver % Values, 'Exec Solver', GotIt )
         IF ( GotIt ) ExecThis = ( When == 'before saving')
         IF( ExecThis ) CALL SolverActivate( CurrentModel,Solver,dt,Transient )
       END DO

       CALL SaveToPost(0)
       CALL SaveToPost(TimeStep)

       IF( .NOT. ListGetLogical( CurrentModel % Simulation,'Output File Final Only',GotIt) ) THEN
         CALL SaveCurrent(Timestep)
       END IF

       DO i=1,CurrentModel % NumberOfSolvers
         Solver => CurrentModel % Solvers(i)
         IF ( .NOT. C_ASSOCIATED(Solver % PROCEDURE) ) CYCLE
         ExecThis = ( Solver % SolverExecWhen == SOLVER_EXEC_AFTER_SAVE)
         When = ListGetString( Solver % Values, 'Exec Solver', GotIt )
         IF ( GotIt ) ExecThis = ( When == 'after saving')
         IF( ExecThis ) CALL SolverActivate( CurrentModel,Solver,dt,Transient )
       END DO
     ELSE IF( ListGetLogical( CurrentModel % Simulation,'Output File Final Only',GotIt) ) THEN
       CALL SaveCurrent(Timestep)
     END IF

!------------------------------------------------------------------------------
   END SUBROUTINE ExecSimulation
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Start subdividing the current timestep. The size of the full timestep
!> was already pushed to the history of sizes: undo that, the substeps push
!> their own sizes.
!------------------------------------------------------------------------------
   SUBROUTINE BeginSubsteps( Shifted )
     LOGICAL :: Shifted
     INTEGER :: i, n

     IF( Shifted ) THEN
       n = SIZE(sPrevSizes,2)
       sSize(1) = sPrevSizes(1,1)
       DO i=1,n-1
         sPrevSizes(1,i) = sPrevSizes(1,i+1)
       END DO
     END IF
     SubstepPushSize = Shifted
!------------------------------------------------------------------------------
   END SUBROUTINE BeginSubsteps
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Start a substep of size "h" ending at time "t".
!------------------------------------------------------------------------------
   SUBROUTINE SetSubstep( h, t )
     REAL(KIND=dp) :: h, t
     INTEGER :: i

     IF( SubstepPushSize ) THEN
       DO i = SIZE(sPrevSizes,2),2,-1
         sPrevSizes(1,i) = sPrevSizes(1,i-1)
       END DO
       sPrevSizes(1,1) = sSize(1)
     END IF
     sSize(1) = h
     sTime(1) = t
     SubstepPushSize = .TRUE.
!------------------------------------------------------------------------------
   END SUBROUTINE SetSubstep
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Save the time-stepping state of the solvers: the values and history of the
!> primary and exported variables and of all the other variables of the meshes,
!> the node coordinates of the meshes, the number of timesteps in the history
!> (TimeLevels, it sets the order at the BDF startup), the force vectors of earlier timesteps
!> (Crank-Nicolson) and the time, timestep size and history of sizes.
!------------------------------------------------------------------------------
   SUBROUTINE SaveTimeState( State )
     USE SolverBasics, ONLY : VariableNameParser
     TYPE(TimeState_t), TARGET :: State
!------------------------------------------------------------------------------
     TYPE(Solver_t), POINTER :: Solver
     TYPE(Variable_t), POINTER :: Var
     TYPE(TimeSolverState_t), POINTER :: SState
     CHARACTER(LEN=MAX_NAME_LEN) :: str, var_name
     INTEGER :: i, k, n, VarNo
     LOGICAL :: Found

     n = CurrentModel % NumberOfSolvers
     IF( ALLOCATED( State % Solvers ) ) THEN
       IF( SIZE( State % Solvers ) /= n ) DEALLOCATE( State % Solvers )
     END IF
     IF( .NOT. ALLOCATED( State % Solvers ) ) ALLOCATE( State % Solvers(n) )

     DO i=1,n
       Solver => CurrentModel % Solvers(i)
       SState => State % Solvers(i)

       SState % TimeLevels = Solver % TimeLevels

       SState % HaveForce = .FALSE.
       IF( ASSOCIATED( Solver % Matrix ) ) THEN
         IF( ASSOCIATED( Solver % Matrix % Force ) ) THEN
           SState % Force = Solver % Matrix % Force
           SState % HaveForce = .TRUE.
         END IF
       END IF

       ! Count the exported variables, the primary variable is the 1st one
       VarNo = 0
       DO WHILE( .TRUE. )
         str = ComponentName( 'exported variable', VarNo+1 )
         IF( .NOT. ListCheckPresent( Solver % Values, str ) ) EXIT
         VarNo = VarNo + 1
       END DO
       IF( ALLOCATED( SState % Vars ) ) THEN
         IF( SIZE( SState % Vars ) /= VarNo+1 ) DEALLOCATE( SState % Vars )
       END IF
       IF( .NOT. ALLOCATED( SState % Vars ) ) ALLOCATE( SState % Vars(VarNo+1) )

       SState % nVars = 0
       DO k=0,VarNo
         IF( k == 0 ) THEN
           Var => Solver % Variable
         ELSE
           var_name = ListGetString( Solver % Values, &
               ComponentName( 'exported variable', k ), Found )
           CALL VariableNameParser( var_name )
           Var => VariableGet( Solver % Mesh % Variables, var_name )
         END IF
         IF( .NOT. ASSOCIATED( Var ) ) CYCLE
         IF( .NOT. ASSOCIATED( Var % Values ) ) CYCLE

         SState % nVars = SState % nVars + 1
         ASSOCIATE( VState => SState % Vars( SState % nVars ) )
           VState % Var => Var
           VState % Values = Var % Values
           VState % Norm = Var % Norm
           VState % PrevNorm = Var % PrevNorm
           IF( ASSOCIATED( Var % PrevValues ) ) THEN
             VState % PrevValues = Var % PrevValues
           ELSE IF( ALLOCATED( VState % PrevValues ) ) THEN
             DEALLOCATE( VState % PrevValues )
           END IF
         END ASSOCIATE
       END DO
     END DO

     CALL SaveMeshStates( State )
     CALL SaveCircuitStates( State )

     State % Time = sTime(1)
     State % Size = sSize(1)
     State % PrevSizes = sPrevSizes
     State % PushSize = SubstepPushSize

!------------------------------------------------------------------------------
   END SUBROUTINE SaveTimeState
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Restore the time-stepping state saved by SaveTimeState.
!------------------------------------------------------------------------------
   SUBROUTINE RestoreTimeState( State )
     TYPE(TimeState_t), TARGET :: State
!------------------------------------------------------------------------------
     TYPE(Solver_t), POINTER :: Solver
     TYPE(Variable_t), POINTER :: Var
     TYPE(TimeSolverState_t), POINTER :: SState
     INTEGER :: i, k

     DO i=1,SIZE( State % Solvers )
       Solver => CurrentModel % Solvers(i)
       SState => State % Solvers(i)

       ! DoneTime is not restored: solvers use it to detect a new timestep.
       Solver % TimeLevels = SState % TimeLevels

       IF( SState % HaveForce ) THEN
         IF( ANY( SHAPE( Solver % Matrix % Force ) /= SHAPE( SState % Force ) ) ) THEN
           CALL Fatal('RestoreTimeState','Size of the force vector of solver '&
               //I2S(i)//' changed!')
         END IF
         Solver % Matrix % Force = SState % Force
       END IF

       DO k=1,SState % nVars
         ASSOCIATE( VState => SState % Vars(k) )
           Var => VState % Var
           IF( SIZE( Var % Values ) /= SIZE( VState % Values ) ) THEN
             CALL Fatal('RestoreTimeState','Size of variable changed: '//TRIM(Var % Name))
           END IF
           Var % Values = VState % Values
           Var % Norm = VState % Norm
           Var % PrevNorm = VState % PrevNorm
           IF( ALLOCATED( VState % PrevValues ) ) THEN
             Var % PrevValues = VState % PrevValues
           END IF
         END ASSOCIATE
       END DO
     END DO

     CALL RestoreMeshStates( State )
     CALL RestoreCircuitStates( State )

     sTime(1) = State % Time
     sSize(1) = State % Size
     sPrevSizes = State % PrevSizes
     SubstepPushSize = State % PushSize

!------------------------------------------------------------------------------
   END SUBROUTINE RestoreTimeState
!------------------------------------------------------------------------------



   ! Save the node coordinates and the variables of all meshes that are not
   ! saved with the solvers: e.g. variables of solvers executed only at
   ! certain times, integration point and elemental variables (material
   ! history), and fields of other meshes.
   SUBROUTINE SaveMeshStates( State )
     TYPE(TimeState_t), TARGET :: State
     TYPE(Mesh_t), POINTER :: Mesh
     TYPE(Variable_t), POINTER :: MVar
     INTEGER :: m, nv

     m = 0
     Mesh => CurrentModel % Meshes
     DO WHILE( ASSOCIATED( Mesh ) )
       m = m + 1
       Mesh => Mesh % Next
     END DO
     IF( ALLOCATED( State % Meshes ) ) THEN
       IF( SIZE( State % Meshes ) < m ) DEALLOCATE( State % Meshes )
     END IF
     IF( .NOT. ALLOCATED( State % Meshes ) ) ALLOCATE( State % Meshes(m) )
     State % nMeshes = m

     m = 0
     Mesh => CurrentModel % Meshes
     DO WHILE( ASSOCIATED( Mesh ) )
       m = m + 1
       ASSOCIATE( MState => State % Meshes(m) )
         MState % Mesh => Mesh
         IF( ASSOCIATED( Mesh % Nodes % x ) ) THEN
           MState % x = Mesh % Nodes % x
           MState % y = Mesh % Nodes % y
           MState % z = Mesh % Nodes % z
         END IF

         nv = 0
         MVar => Mesh % Variables
         DO WHILE( ASSOCIATED( MVar ) )
           nv = nv + 1
           MVar => MVar % Next
         END DO
         IF( ALLOCATED( MState % Vars ) ) THEN
           IF( SIZE( MState % Vars ) < nv ) DEALLOCATE( MState % Vars )
         END IF
         IF( .NOT. ALLOCATED( MState % Vars ) ) ALLOCATE( MState % Vars(MAX(nv,1)) )

         MState % nVars = 0
         MVar => Mesh % Variables
         DO WHILE( ASSOCIATED( MVar ) )
           IF( SaveMeshVar( State, MVar, Mesh ) ) THEN
             MState % nVars = MState % nVars + 1
             ASSOCIATE( VState => MState % Vars( MState % nVars ) )
               VState % Var => MVar
               VState % Values = MVar % Values
               VState % Norm = MVar % Norm
               VState % PrevNorm = MVar % PrevNorm
               IF( ASSOCIATED( MVar % PrevValues ) ) THEN
                 VState % PrevValues = MVar % PrevValues
               ELSE IF( ALLOCATED( VState % PrevValues ) ) THEN
                 DEALLOCATE( VState % PrevValues )
               END IF
             END ASSOCIATE
           END IF
           MVar => MVar % Next
         END DO
       END ASSOCIATE
       Mesh => Mesh % Next
     END DO
   END SUBROUTINE SaveMeshStates

   ! A mesh variable is saved unless it is saved with a solver, aliases a part
   ! of another variable (components of a vector field) or is a coordinate
   ! (the coordinates are saved separately).
   FUNCTION SaveMeshVar( State, MVar, Mesh ) RESULT( DoSave )
     TYPE(TimeState_t), TARGET :: State
     TYPE(Variable_t), POINTER :: MVar
     TYPE(Mesh_t), POINTER :: Mesh
     LOGICAL :: DoSave
     INTEGER :: i, k

     DoSave = .FALSE.
     IF( .NOT. ASSOCIATED( MVar % Values ) ) RETURN
     IF( SIZE( MVar % Values ) == 0 ) RETURN
     IF( .NOT. IS_CONTIGUOUS( MVar % Values ) ) RETURN
     IF( ASSOCIATED( MVar % PrevValues ) ) THEN
       IF( .NOT. IS_CONTIGUOUS( MVar % PrevValues ) ) RETURN
     END IF
     IF( ASSOCIATED( Mesh % Nodes % x ) ) THEN
       IF( ASSOCIATED( MVar % Values, Mesh % Nodes % x ) .OR. &
           ASSOCIATED( MVar % Values, Mesh % Nodes % y ) .OR. &
           ASSOCIATED( MVar % Values, Mesh % Nodes % z ) ) RETURN
     END IF
     DO i=1,SIZE( State % Solvers )
       DO k=1,State % Solvers(i) % nVars
         IF( ASSOCIATED( State % Solvers(i) % Vars(k) % Var, MVar ) ) RETURN
       END DO
     END DO
     DoSave = .TRUE.
   END FUNCTION SaveMeshVar


   ! The meshes and variables are matched by pointer while walking the
   ! current lists, so a mesh or variable deleted in between is skipped and
   ! never referenced.
   SUBROUTINE RestoreMeshStates( State )
     TYPE(TimeState_t), TARGET :: State
     TYPE(Mesh_t), POINTER :: Mesh
     TYPE(Variable_t), POINTER :: MVar
     INTEGER :: m, k

     Mesh => CurrentModel % Meshes
     DO WHILE( ASSOCIATED( Mesh ) )
       DO m=1,State % nMeshes
         IF( ASSOCIATED( State % Meshes(m) % Mesh, Mesh ) ) EXIT
       END DO
       IF( m > State % nMeshes ) THEN
         Mesh => Mesh % Next
         CYCLE
       END IF

       ASSOCIATE( MState => State % Meshes(m) )
         IF( ALLOCATED( MState % x ) .AND. ASSOCIATED( Mesh % Nodes % x ) ) THEN
           IF( SIZE( Mesh % Nodes % x ) /= SIZE( MState % x ) ) THEN
             CALL Fatal('RestoreTimeState','Number of nodes changed in mesh: '//TRIM(Mesh % Name))
           END IF
           Mesh % Nodes % x = MState % x
           Mesh % Nodes % y = MState % y
           Mesh % Nodes % z = MState % z
         END IF

         MVar => Mesh % Variables
         DO WHILE( ASSOCIATED( MVar ) )
           DO k=1,MState % nVars
             IF( ASSOCIATED( MState % Vars(k) % Var, MVar ) ) EXIT
           END DO
           IF( k <= MState % nVars ) THEN
             ASSOCIATE( VState => MState % Vars(k) )
               IF( SIZE( MVar % Values ) /= SIZE( VState % Values ) ) THEN
                 CALL Fatal('RestoreTimeState','Size of variable changed: '//TRIM(MVar % Name))
               END IF
               MVar % Values = VState % Values
               MVar % Norm = VState % Norm
               MVar % PrevNorm = VState % PrevNorm
               IF( ALLOCATED( VState % PrevValues ) .AND. ASSOCIATED( MVar % PrevValues ) ) THEN
                 IF( ALL( SHAPE( MVar % PrevValues ) == SHAPE( VState % PrevValues ) ) ) &
                     MVar % PrevValues = VState % PrevValues
               END IF
             END ASSOCIATE
           END IF
           MVar => MVar % Next
         END DO
       END ASSOCIATE
       Mesh => Mesh % Next
     END DO
   END SUBROUTINE RestoreMeshStates


   ! The circuit solvers keep the history of the circuit variables themselves.
   ! The variables are in the Lagrange multiplier of the A solver, which is
   ! saved with the other variables.
   SUBROUTINE SaveCircuitStates( State )
     TYPE(TimeState_t), TARGET :: State
     TYPE(CircuitModel_t), POINTER :: Ckt
     INTEGER :: i

     IF( .NOT. ASSOCIATED( CurrentModel % CircuitModels ) ) RETURN
     IF( .NOT. ALLOCATED( State % Circuits ) ) &
         ALLOCATE( State % Circuits( SIZE( CurrentModel % CircuitModels ) ) )

     DO i=1,SIZE( State % Circuits )
       Ckt => CurrentModel % CircuitModels(i)
       ASSOCIATE( CState => State % Circuits(i) )
         CState % Built = ALLOCATED( Ckt % Crt )
         IF( .NOT. CState % Built ) CYCLE
         CState % Crt = Ckt % Crt
         CState % CrtPrev = Ckt % CrtPrev
         CState % CrtAcc = Ckt % CrtAcc
         CState % CrtAcc2 = Ckt % CrtAcc2
         CState % CrtHist = Ckt % CrtHist
         CState % CrtAccValid = Ckt % CrtAccValid
         CState % CrtDt = Ckt % CrtDt
         CState % OutGen = Ckt % OutGen
         CState % EEC_cnt = Ckt % EEC_cnt
         CState % EEC_time_0 = Ckt % EEC_time_0
         IF( ALLOCATED( CState % EEC_Az0 ) ) DEALLOCATE( CState % EEC_Az0 )
         IF( ALLOCATED( Ckt % EEC_Az0 ) ) CState % EEC_Az0 = Ckt % EEC_Az0
       END ASSOCIATE
     END DO

     ! The torque of the previous step drives the rotor.
     State % Torque = ListGetConstReal( CurrentModel % Simulation, &
         'res: Air Gap Torque', State % HaveTorque )
   END SUBROUTINE SaveCircuitStates


   ! Tstep and DoneTime of the circuit model are not restored: they tell the
   ! circuit solver that a new step has started.
   SUBROUTINE RestoreCircuitStates( State )
     TYPE(TimeState_t), TARGET :: State
     TYPE(CircuitModel_t), POINTER :: Ckt
     TYPE(Variable_t), POINTER :: MVar
     INTEGER :: i, k, m
     LOGICAL :: Known

     IF( .NOT. ALLOCATED( State % Circuits ) ) RETURN

     DO i=1,SIZE( State % Circuits )
       Ckt => CurrentModel % CircuitModels(i)
       IF( .NOT. ALLOCATED( Ckt % Crt ) ) CYCLE

       ASSOCIATE( CState => State % Circuits(i) )
         IF( CState % Built ) THEN
           IF( SIZE( CState % Crt ) /= SIZE( Ckt % Crt ) ) &
               CALL Fatal('RestoreTimeState','Number of circuit variables changed!')
           Ckt % Crt = CState % Crt
           Ckt % CrtPrev = CState % CrtPrev
           Ckt % CrtAcc = CState % CrtAcc
           Ckt % CrtAcc2 = CState % CrtAcc2
           Ckt % CrtHist = CState % CrtHist
           Ckt % CrtAccValid = CState % CrtAccValid
           Ckt % CrtDt = CState % CrtDt
           Ckt % OutGen = CState % OutGen
           Ckt % EEC_cnt = CState % EEC_cnt
           Ckt % EEC_time_0 = CState % EEC_time_0
           IF( ALLOCATED( CState % EEC_Az0 ) ) Ckt % EEC_Az0 = CState % EEC_Az0
         ELSE
           ! The circuits were built during the step, i.e. it was the first one.
           Ckt % Crt = 0.0_dp
           Ckt % CrtPrev = 0.0_dp
           Ckt % CrtAcc = 0.0_dp
           Ckt % CrtAcc2 = 0.0_dp
           Ckt % CrtHist = 0
           Ckt % CrtAccValid = .FALSE.
           Ckt % CrtDt = 0.0_dp
           Ckt % OutGen = -1
           Ckt % EEC_cnt = 0
           Ckt % EEC_time_0 = 0.0_dp
         END IF
       END ASSOCIATE

       ! A multiplier created during the step starts again from zero
       IF( .NOT. ALLOCATED( Ckt % MultName ) ) CYCLE
       MVar => VariableGet( Ckt % ASolver % Mesh % Variables, Ckt % MultName, ThisOnly=.TRUE. )
       IF( .NOT. ASSOCIATED( MVar ) ) CYCLE
       Known = .FALSE.
       DO m=1,SIZE( State % Solvers )
         DO k=1,State % Solvers(m) % nVars
           Known = Known .OR. ASSOCIATED( State % Solvers(m) % Vars(k) % Var, MVar )
         END DO
       END DO
       DO m=1,State % nMeshes
         DO k=1,State % Meshes(m) % nVars
           Known = Known .OR. ASSOCIATED( State % Meshes(m) % Vars(k) % Var, MVar )
         END DO
       END DO
       IF( .NOT. Known ) THEN
         MVar % Values = 0.0_dp
         IF( ASSOCIATED( MVar % PrevValues ) ) MVar % PrevValues = 0.0_dp
       END IF
     END DO

     IF( State % HaveTorque ) THEN
       CALL ListAddConstReal( CurrentModel % Simulation,'res: Air Gap Torque', State % Torque )
     ELSE
       CALL ListRemove( CurrentModel % Simulation,'res: Air Gap Torque')
     END IF
   END SUBROUTINE RestoreCircuitStates


!------------------------------------------------------------------------------
!> Is the solver included in the error estimate of adaptive timestepping:
!> a time-integrated equation solved at the time of the timestep, not
!> excluded with "Adaptive Error Exclude".
!------------------------------------------------------------------------------
   FUNCTION TimeErrorSolver( Solver ) RESULT ( IsErr )
     TYPE(Solver_t), POINTER :: Solver
     LOGICAL :: IsErr
!------------------------------------------------------------------------------
     CHARACTER(:), ALLOCATABLE :: Method
     LOGICAL :: Found

     IsErr = .FALSE.
     IF( .NOT. ASSOCIATED( Solver % Variable ) ) RETURN
     IF( .NOT. ASSOCIATED( Solver % Variable % Values ) ) RETURN
     IF( .NOT. ASSOCIATED( Solver % Variable % PrevValues ) ) RETURN
     IF( .NOT. ASSOCIATED( Solver % Matrix ) ) RETURN
     IF( Solver % TimeOrder <= 0 ) RETURN
     IF( .NOT. ( Solver % SolverExecWhen == SOLVER_EXEC_ALWAYS .OR. &
         Solver % SolverExecWhen == SOLVER_EXEC_AHEAD_TIME .OR. &
         Solver % SolverExecWhen == SOLVER_EXEC_PREDCORR ) ) RETURN
     ! Only solvers with a time derivative term are counted, unless forced by
     ! "Adaptive Error Exclude = False" (a solver integrating in time on its own).
     IF( ListGetLogical( Solver % Values,'Adaptive Error Exclude', Found ) ) RETURN
     IF( .NOT. ( Found .OR. Solver % TimeIntegrated ) ) RETURN
     Method = ListGetString( Solver % Values,'Timestepping Method', Found )
     IF( Method == 'none' ) RETURN
     IsErr = .TRUE.
!------------------------------------------------------------------------------
   END FUNCTION TimeErrorSolver
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Order of accuracy of the time integration of the solver.
!------------------------------------------------------------------------------
   FUNCTION TimeAccuracyOrder( Solver ) RESULT ( p )
     TYPE(Solver_t), POINTER :: Solver
     INTEGER :: p
!------------------------------------------------------------------------------
     CHARACTER(:), ALLOCATABLE :: Method
     LOGICAL :: Found

     IF( Solver % TimeOrder > 1 ) THEN
       ! Newmark, Bossak and generalized-alpha for 2nd order systems
       p = 2
       RETURN
     END IF

     Method = ListGetString( Solver % Values,'Timestepping Method', Found )
     SELECT CASE( Method )
     CASE( 'bdf' )
       p = MAX( MIN( Solver % TimeLevels, Solver % Order ), 1 )
     CASE( 'runge-kutta' )
       p = MAX( Solver % Order, 2 )
     CASE( 'crank-nicolson', 'fs' )
       p = 2
     CASE( 'newmark' )
       p = 1
       IF( ABS( Solver % Beta - 0.5_dp ) < 1.0d-12 ) p = 2
     CASE DEFAULT
       ! implicit and explicit Euler, Adams methods, unknown
       p = 1
     END SELECT
!------------------------------------------------------------------------------
   END FUNCTION TimeAccuracyOrder
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Store the solutions of the full step of adaptive timestepping.
!------------------------------------------------------------------------------
   SUBROUTINE StoreFullStep()
     TYPE(Solver_t), POINTER :: Solver
     INTEGER :: i, n

     n = CurrentModel % NumberOfSolvers
     IF( ALLOCATED( FullStep ) ) THEN
       IF( SIZE( FullStep ) /= n ) DEALLOCATE( FullStep )
     END IF
     IF( .NOT. ALLOCATED( FullStep ) ) ALLOCATE( FullStep(n) )

     DO i=1,n
       Solver => CurrentModel % Solvers(i)
       FullStep(i) % Var => NULL()
       IF( .NOT. TimeErrorSolver( Solver ) ) CYCLE
       FullStep(i) % Var => Solver % Variable
       FullStep(i) % Values = Solver % Variable % Values
       ! The BDF startup raises the order in the half steps that follow
       FullStep(i) % Order = TimeAccuracyOrder( Solver )
     END DO
!------------------------------------------------------------------------------
   END SUBROUTINE StoreFullStep
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The order of the BDF method of the solver for the predictor error estimate,
!> 0 if the method is not a BDF method.
!------------------------------------------------------------------------------
   FUNCTION PredictorOrder( Solver ) RESULT ( k )
     TYPE(Solver_t), POINTER :: Solver
     INTEGER :: k
!------------------------------------------------------------------------------
     CHARACTER(:), ALLOCATABLE :: Method
     LOGICAL :: Found

     k = 0
     IF( Solver % TimeOrder /= 1 ) RETURN
     Method = ListGetString( Solver % Values,'Timestepping Method', Found )
     SELECT CASE( Method )
     CASE( 'bdf' )
       k = MAX( MIN( Solver % Order, MaxHist-1 ), 1 )
     CASE( 'implicit euler' )
       k = 1
     END SELECT
!------------------------------------------------------------------------------
   END FUNCTION PredictorOrder
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Can the next try use the predictor error estimate? All the solvers of the
!> error estimate must use BDF methods at their full order, and their histories
!> of accepted solutions must be long enough. The partitions decide together.
!------------------------------------------------------------------------------
   !------------------------------------------------------------------------------
   !> Forget the convergence of the solvers before the solves of a try, so that
   !> SolversDiverged sees only what this try did.
   !------------------------------------------------------------------------------
   SUBROUTINE ResetConvergence()
     INTEGER :: i
     DO i=1,CurrentModel % NumberOfSolvers
       IF( ASSOCIATED( CurrentModel % Solvers(i) % Variable ) ) THEN
         CurrentModel % Solvers(i) % Variable % NonlinConverged = -1
         CurrentModel % Solvers(i) % Variable % NonlinIter = 0
       END IF
     END DO
   END SUBROUTINE ResetConvergence

   !------------------------------------------------------------------------------
   !> The largest number of nonlinear iterations a solver took in its last solve
   !> of the try, over the partitions. ComputeChange counts them, also when the
   !> solver skips the computation of the change (ElasticSolve with a UMAT).
   !------------------------------------------------------------------------------
   FUNCTION TryNonlinIterations() RESULT ( nIter )
     USE ParallelUtils, ONLY : ParallelReduction
     INTEGER :: nIter
     INTEGER :: i
     nIter = 0
     DO i=1,CurrentModel % NumberOfSolvers
       IF( .NOT. ASSOCIATED( CurrentModel % Solvers(i) % Variable ) ) CYCLE
       nIter = MAX( nIter, CurrentModel % Solvers(i) % Variable % NonlinIter )
     END DO
     IF( ParEnv % PEs > 1 ) nIter = ParallelReduction( nIter, 2 )
   END FUNCTION TryNonlinIterations

   !------------------------------------------------------------------------------
   !> Did the nonlinear iteration of a solver diverge in the try (NonlinConverged
   !> 2, see ComputeChange and ElasticSolve)? With "Adaptive Reject Not
   !> Converged" also an iteration that ended at its limit (0) counts.
   !------------------------------------------------------------------------------
   FUNCTION SolversDiverged() RESULT ( Diverged )
     USE ParallelUtils, ONLY : ParallelReduction
     LOGICAL :: Diverged
     INTEGER :: i, d
     d = 0
     DO i=1,CurrentModel % NumberOfSolvers
       IF( .NOT. ASSOCIATED( CurrentModel % Solvers(i) % Variable ) ) CYCLE
       SELECT CASE( CurrentModel % Solvers(i) % Variable % NonlinConverged )
       CASE( 2 )
         d = 1
       CASE( 0 )
         IF( RejectNotConverged ) d = 1
       END SELECT
     END DO
     IF( ParEnv % PEs > 1 ) d = ParallelReduction( d, 2 )
     Diverged = ( d > 0 )
   END FUNCTION SolversDiverged

   FUNCTION PredictorReady() RESULT ( Ready )
     USE ParallelUtils, ONLY : ParallelReduction
     LOGICAL :: Ready
!------------------------------------------------------------------------------
     TYPE(Solver_t), POINTER :: Solver
     INTEGER :: i, k, nErr, iReady

     iReady = 1
     nErr = 0
     DO i=1,CurrentModel % NumberOfSolvers
       Solver => CurrentModel % Solvers(i)
       IF( .NOT. TimeErrorSolver( Solver ) ) CYCLE
       nErr = nErr + 1
       k = PredictorOrder( Solver )
       IF( k == 0 ) THEN
         iReady = 0
       ELSE IF( Solver % TimeLevels < k ) THEN
         iReady = 0
       ELSE IF( .NOT. ALLOCATED( StepHist ) ) THEN
         iReady = 0
       ELSE IF( SIZE( StepHist ) < i ) THEN
         iReady = 0
       ELSE IF( StepHist(i) % n < k+1 .OR. &
           .NOT. ASSOCIATED( StepHist(i) % Var, Solver % Variable ) ) THEN
         iReady = 0
       ELSE IF( SIZE( StepHist(i) % Values, 1 ) /= SIZE( Solver % Variable % Values ) ) THEN
         iReady = 0
       END IF
     END DO
     IF( nErr == 0 ) iReady = 0
     IF( ParEnv % PEs > 1 ) THEN
       ! A partition without the solvers of the error estimate does not vote
       IF( nErr == 0 ) iReady = 1
       nErr = ParallelReduction( nErr, 2 )
       iReady = ParallelReduction( iReady, 1 )
       IF( nErr == 0 ) iReady = 0
     END IF
     Ready = ( iReady == 1 )
!------------------------------------------------------------------------------
   END FUNCTION PredictorReady
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Store the solutions after the 1st half step of step doubling: they are
!> added to the history when the step is accepted.
!------------------------------------------------------------------------------
   SUBROUTINE StoreHalfStep()
     TYPE(Solver_t), POINTER :: Solver
     INTEGER :: i, n

     n = CurrentModel % NumberOfSolvers
     IF( ALLOCATED( HalfStep ) ) THEN
       IF( SIZE( HalfStep ) /= n ) DEALLOCATE( HalfStep )
     END IF
     IF( .NOT. ALLOCATED( HalfStep ) ) ALLOCATE( HalfStep(n) )

     DO i=1,n
       Solver => CurrentModel % Solvers(i)
       HalfStep(i) % Var => NULL()
       IF( .NOT. TimeErrorSolver( Solver ) ) CYCLE
       HalfStep(i) % Var => Solver % Variable
       HalfStep(i) % Values = Solver % Variable % Values
     END DO
     HalfTime = sTime(1)
!------------------------------------------------------------------------------
   END SUBROUTINE StoreHalfStep
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Add the accepted solutions to the history of the predictor error estimate.
!> After step doubling (WithHalf) the solutions of the 1st half step are added
!> first. A history whose variable changed is started anew.
!------------------------------------------------------------------------------
   SUBROUTINE PushStepHistory( WithHalf )
     LOGICAL :: WithHalf
!------------------------------------------------------------------------------
     TYPE(Solver_t), POINTER :: Solver
     TYPE(Variable_t), POINTER :: Var
     INTEGER :: i, n, nloc

     n = CurrentModel % NumberOfSolvers
     IF( ALLOCATED( StepHist ) ) THEN
       IF( SIZE( StepHist ) /= n ) DEALLOCATE( StepHist )
     END IF
     IF( .NOT. ALLOCATED( StepHist ) ) ALLOCATE( StepHist(n) )

     DO i=1,n
       Solver => CurrentModel % Solvers(i)
       IF( .NOT. TimeErrorSolver( Solver ) ) THEN
         StepHist(i) % n = 0
         CYCLE
       END IF
       Var => Solver % Variable
       nloc = SIZE( Var % Values )
       IF( .NOT. ASSOCIATED( StepHist(i) % Var, Var ) ) StepHist(i) % n = 0
       IF( ALLOCATED( StepHist(i) % Values ) ) THEN
         IF( SIZE( StepHist(i) % Values, 1 ) /= nloc ) DEALLOCATE( StepHist(i) % Values )
       END IF
       IF( .NOT. ALLOCATED( StepHist(i) % Values ) ) THEN
         ALLOCATE( StepHist(i) % Values( nloc, 0:MaxHist-1 ) )
         StepHist(i) % n = 0
       END IF
       StepHist(i) % Var => Var

       IF( WithHalf ) THEN
         IF( ALLOCATED( HalfStep ) ) THEN
           IF( ASSOCIATED( HalfStep(i) % Var, Var ) ) THEN
             IF( SIZE( HalfStep(i) % Values ) == nloc ) &
                 CALL PushHist( StepHist(i), HalfStep(i) % Values, HalfTime )
           END IF
         END IF
       END IF
       CALL PushHist( StepHist(i), Var % Values, sTime(1) )
     END DO

!------------------------------------------------------------------------------
   END SUBROUTINE PushStepHistory
!------------------------------------------------------------------------------

!> Add a solution to the front of a history.

   SUBROUTINE PushHist( H, u, tu )
     TYPE(TimeHist_t) :: H
     REAL(KIND=dp) :: u(:), tu
     INTEGER :: j
     DO j=MIN( H % n, MaxHist-1 ), 1, -1
       H % Values(:,j) = H % Values(:,j-1)
       H % t(j) = H % t(j-1)
     END DO
     H % Values(:,0) = u
     H % t(0) = tu
     H % n = MIN( H % n + 1, MaxHist )
   END SUBROUTINE PushHist


!------------------------------------------------------------------------------
!> The predictor error estimate of BDF methods (Milne's device). The solution
!> u at t = t_{n+1} is compared to the prediction P(t) extrapolated through the
!> k+1 latest accepted solutions at t_n,...,t_{n-k}. With D the (k+1)th
!> derivative of the exact solution over (k+1)!,
!>   exact - P = D * Ep,  Ep = prod_{j=0..k} (t - t_{n-j})
!>   exact - u = -D * Ec, Ec = prod_{j=0..k-1} (t - t_{n-j}) / sum_{j=0..k-1} 1/(t - t_{n-j})
!> for the variable coefficient BDF of order k, so the local error is
!>   Ec/(Ep+Ec) * |u - P|,
!> 1/3 for implicit Euler and 2/11 for BDF2 with constant steps. The weighted
!> norm is then that of WeightedTimeError.
!------------------------------------------------------------------------------
   SUBROUTINE PredictorTimeError( rtol0, atol0, GotAtol0, Err, ErrOrder, ErrSolver )
     REAL(KIND=dp) :: rtol0, atol0, Err
     LOGICAL :: GotAtol0
     INTEGER :: ErrOrder, ErrSolver
!------------------------------------------------------------------------------
     TYPE(Solver_t), POINTER :: Solver
     REAL(KIND=dp), ALLOCATABLE :: Factor(:)
     REAL(KIND=dp) :: tn1, L, Ep, Ec, a0
     INTEGER :: i, j, m, k, n

     n = CurrentModel % NumberOfSolvers
     IF( ALLOCATED( FullStep ) ) THEN
       IF( SIZE( FullStep ) /= n ) DEALLOCATE( FullStep )
     END IF
     IF( .NOT. ALLOCATED( FullStep ) ) ALLOCATE( FullStep(n) )
     ALLOCATE( Factor(n) )
     Factor = 0.0_dp
     tn1 = sTime(1)

     DO i=1,n
       Solver => CurrentModel % Solvers(i)
       FullStep(i) % Var => NULL()
       IF( .NOT. TimeErrorSolver( Solver ) ) CYCLE
       k = PredictorOrder( Solver )
       IF( k == 0 .OR. .NOT. ALLOCATED( StepHist ) ) &
           CALL Fatal('PredictorTimeError','No history for solver '//I2S(i))
       IF( StepHist(i) % n < k+1 ) &
           CALL Fatal('PredictorTimeError','Too short history for solver '//I2S(i))

       ASSOCIATE( H => StepHist(i) )
         ! Lagrange extrapolation through t(0:k)
         FullStep(i) % Var => Solver % Variable
         IF( ALLOCATED( FullStep(i) % Values ) ) THEN
           IF( SIZE( FullStep(i) % Values ) /= SIZE( H % Values, 1 ) ) &
               DEALLOCATE( FullStep(i) % Values )
         END IF
         IF( .NOT. ALLOCATED( FullStep(i) % Values ) ) &
             ALLOCATE( FullStep(i) % Values( SIZE( H % Values, 1 ) ) )
         FullStep(i) % Values = 0.0_dp
         DO j=0,k
           L = 1.0_dp
           DO m=0,k
             IF( m /= j ) L = L * ( tn1 - H % t(m) ) / ( H % t(j) - H % t(m) )
           END DO
           FullStep(i) % Values = FullStep(i) % Values + L * H % Values(:,j)
         END DO

         Ep = 1.0_dp
         DO j=0,k
           Ep = Ep * ( tn1 - H % t(j) )
         END DO
         Ec = 1.0_dp
         a0 = 0.0_dp
         DO j=0,k-1
           Ec = Ec * ( tn1 - H % t(j) )
           a0 = a0 + 1.0_dp / ( tn1 - H % t(j) )
         END DO
         Ec = Ec / a0
         Factor(i) = Ec / ( Ep + Ec )
       END ASSOCIATE
     END DO

     CALL WeightedTimeError( rtol0, atol0, GotAtol0, Err, ErrOrder, ErrSolver, Factor )
!------------------------------------------------------------------------------
   END SUBROUTINE PredictorTimeError
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The components of the variable of the solver included in the error estimate
!> of adaptive timestepping: those given by "Adaptive Error Components", by
!> default all except the ones named "pressure" in the definition of the
!> variable (e.g. Flow Solution[Velocity:2 Pressure:1]). The pressure of
!> incompressible flow is not integrated in time but a constraint, its
!> difference between a step and two half steps does not decrease with the
!> step and would drive the timestep to the minimum.
!------------------------------------------------------------------------------
   SUBROUTINE TimeErrorComponents( Solver, dofs, Incl )
     TYPE(Solver_t), POINTER :: Solver
     INTEGER :: dofs
     LOGICAL :: Incl(:)
!------------------------------------------------------------------------------
     INTEGER, POINTER :: Comps(:)
     CHARACTER(:), ALLOCATABLE :: str
     CHARACTER(LEN=MAX_NAME_LEN) :: lstr, tok
     INTEGER :: i, j, k, c, n, ncomp, l
     LOGICAL :: Found

     Comps => ListGetIntegerArray( Solver % Values,'Adaptive Error Components', Found )
     IF( Found ) THEN
       Incl = .FALSE.
       DO i=1,SIZE(Comps)
         IF( Comps(i) < 1 .OR. Comps(i) > dofs ) THEN
           CALL Fatal('TimeErrorComponents','"Adaptive Error Components" out of range 1..'&
               //I2S(dofs)//': '//I2S(Comps(i)))
         END IF
         Incl( Comps(i) ) = .TRUE.
       END DO
       RETURN
     END IF

     Incl = .TRUE.
     IF( dofs < 2 ) RETURN
     str = ListGetString( Solver % Values,'Variable', Found )
     IF( .NOT. Found ) RETURN
     ! Note: the returned length ends before '[', use the full string
     l = StringToLowerCase( lstr, str )
     l = LEN_TRIM( lstr )
     i = INDEX( lstr(1:l), '[' )
     j = INDEX( lstr(1:l), ']' )
     IF( i == 0 .OR. j <= i ) RETURN

     ! Components of "name:n" items, separated by spaces
     c = 0
     k = i+1
     DO WHILE( k < j )
       DO WHILE( k < j .AND. lstr(k:k) == ' ' )
         k = k + 1
       END DO
       IF( k >= j ) EXIT
       n = INDEX( lstr(k:j-1), ' ' )
       IF( n == 0 ) THEN
         tok = lstr(k:j-1)
         k = j
       ELSE
         tok = lstr(k:k+n-2)
         k = k + n
       END IF
       n = INDEX( tok, ':' )
       IF( n == 0 ) RETURN
       READ( tok(n+1:), *, ERR=10 ) ncomp
       IF( tok(1:n-1) == 'pressure' ) THEN
         IF( c + ncomp <= dofs ) THEN
           Incl( c+1:c+ncomp ) = .FALSE.
           CALL Info('TimeErrorComponents','Excluding pressure of solver '&
               //I2S(Solver % SolverId)//' from the error estimate',Level=10)
         END IF
       END IF
       c = c + ncomp
     END DO
     RETURN
10   Incl = .TRUE.
!------------------------------------------------------------------------------
   END SUBROUTINE TimeErrorComponents
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Error estimate of adaptive timestepping from the solutions of the full step
!> (stored by StoreFullStep) and of the two half steps (current values).
!>
!> For each solver the estimate is the RMS of the weighted differences
!>   (u_half - u_full) / ( atol + rtol*|u| ),  |u| = max(|u_0|,min(|u_half|,|u_full|))
!> divided by 2^p-1 (Richardson) where p is the order of the time integration
!> and u_0 the solution at the start of the step. A trial solution alone does
!> not set the scale: a blown-up one would make its own error look small.
!> rtol is "Adaptive Time Error" and atol "Adaptive Time Error Absolute", both
!> may be given for the solver, otherwise those of the Simulation section are
!> used. The default atol is rtol times the maximum of |u|, separately for each
!> component of the variable. A field that starts from zero is then scaled by
!> its own small values: give it an atol. The estimate of the timestep is the
!> maximum over the solvers, it is acceptable if <= 1. ErrOrder returns the
!> lowest p, ErrSolver the solver of the maximum.
!------------------------------------------------------------------------------
   SUBROUTINE WeightedTimeError( rtol0, atol0, GotAtol0, Err, ErrOrder, ErrSolver, Factor )
     USE ParallelUtils, ONLY : ParallelReduction
     REAL(KIND=dp) :: rtol0, atol0, Err
     LOGICAL :: GotAtol0
     INTEGER :: ErrOrder, ErrSolver
     ! With the predictor estimate FullStep holds the predictions and the
     ! error is the weighted difference times Factor(i), not divided by 2^p-1.
     REAL(KIND=dp), OPTIONAL :: Factor(:)
!------------------------------------------------------------------------------
     TYPE(Solver_t), POINTER :: Solver
     TYPE(Variable_t), POINTER :: Var
     REAL(KIND=dp), ALLOCATABLE :: atol(:), csum(:), cmax(:)
     LOGICAL, ALLOCATABLE :: Incl(:)
     REAL(KIND=dp) :: rtol, a, uh, uf, u0, w, ssum, cnt, e
     INTEGER :: k0, nloc, iHave
     INTEGER :: i, j, c, dofs, p
     LOGICAL :: Found, GotAtol, Parallel, Owned, HaveLocal

     Err = 0.0_dp
     ErrOrder = HUGE(ErrOrder)
     ErrSolver = 0

     ! All the partitions take part in the reductions of a solver that is
     ! included in some partition: a solver may be active only in some of them.
     DO i=1,SIZE( FullStep )
       HaveLocal = ASSOCIATED( FullStep(i) % Var )
       iHave = 0
       IF( HaveLocal ) iHave = 1
       IF( ParEnv % PEs > 1 ) iHave = ParallelReduction( iHave, 2 )
       IF( iHave == 0 ) CYCLE

       Solver => CurrentModel % Solvers(i)
       Var => NULL()
       nloc = 0
       dofs = 1
       IF( HaveLocal ) THEN
         Var => Solver % Variable
         IF( SIZE( Var % Values ) /= SIZE( FullStep(i) % Values ) ) THEN
           CALL Fatal('WeightedTimeError','Size of variable changed: '//TRIM(Var % Name))
         END IF
         nloc = SIZE( Var % Values )
         dofs = MAX( Var % Dofs, 1 )
       END IF
       IF( ParEnv % PEs > 1 ) dofs = ParallelReduction( dofs, 2 )

       rtol = ListGetConstReal( Solver % Values,'Adaptive Time Error', Found )
       IF(.NOT. Found ) rtol = rtol0
       a = ListGetConstReal( Solver % Values,'Adaptive Time Error Absolute', GotAtol )
       IF(.NOT. GotAtol .AND. GotAtol0 ) THEN
         a = atol0
         GotAtol = .TRUE.
       END IF

       ! Count the shared dofs once, in the owner partition
       Parallel = ( ParEnv % PEs > 1 .AND. HaveLocal )
       IF( Parallel ) THEN
         Parallel = ASSOCIATED( Solver % Matrix % ParallelInfo )
         IF( Parallel ) Parallel = &
             ( SIZE( Solver % Matrix % ParallelInfo % NeighbourList ) >= nloc )
       END IF

       IF( ALLOCATED( atol ) ) DEALLOCATE( atol, Incl )
       ALLOCATE( atol( dofs ), Incl( dofs ) )
       CALL TimeErrorComponents( Solver, dofs, Incl )

       ! The values at the start of the step, saved by SaveTimeState
       k0 = 0
       IF( HaveLocal .AND. ALLOCATED( SubstepState % Solvers ) ) THEN
         IF( SIZE( SubstepState % Solvers ) >= i ) THEN
           DO k0 = SubstepState % Solvers(i) % nVars, 1, -1
             IF( ASSOCIATED( SubstepState % Solvers(i) % Vars(k0) % Var, Var ) ) EXIT
           END DO
         END IF
       END IF
       IF( k0 > 0 ) THEN
         IF( SIZE( SubstepState % Solvers(i) % Vars(k0) % Values ) /= nloc ) k0 = 0
       END IF
       IF( GotAtol ) THEN
         atol = a
       ELSE
         atol = 0.0_dp
         DO j=1,nloc
           c = MOD( j-1, dofs ) + 1
           IF( .NOT. Incl(c) ) CYCLE
           u0 = 0.0_dp
           IF( k0 > 0 ) u0 = ABS( SubstepState % Solvers(i) % Vars(k0) % Values(j) )
           atol(c) = MAX( atol(c), u0, &
               MIN( ABS( Var % Values(j) ), ABS( FullStep(i) % Values(j) ) ) )
         END DO
         IF( ParEnv % PEs > 1 ) THEN
           DO c=1,dofs
             atol(c) = ParallelReduction( atol(c), 2 )
           END DO
         END IF
         atol = rtol * atol
         ! A component that is zero (e.g. a constrained displacement component)
         ! would compare roundoff to roundoff: limit by the largest component.
         IF( ANY( Incl ) ) atol = MAX( atol, 1.0d-6 * MAXVAL( atol, MASK=Incl ) )
       END IF

       ssum = 0.0_dp
       cnt = 0.0_dp
       IF( ALLOCATED( csum ) ) DEALLOCATE( csum, cmax )
       ALLOCATE( csum(dofs), cmax(dofs) )
       csum = 0.0_dp
       cmax = 0.0_dp
       DO j=1,nloc
         IF( Parallel ) THEN
           Owned = ( Solver % Matrix % ParallelInfo % NeighbourList(j) % Neighbours(1) &
               == ParEnv % MyPe )
           IF( .NOT. Owned ) CYCLE
         END IF
         c = MOD( j-1, dofs ) + 1
         IF( .NOT. Incl(c) ) CYCLE
         uh = Var % Values(j)
         uf = FullStep(i) % Values(j)
         u0 = 0.0_dp
         IF( k0 > 0 ) u0 = ABS( SubstepState % Solvers(i) % Vars(k0) % Values(j) )
         w = atol(c) + rtol * MAX( u0, MIN( ABS(uh), ABS(uf) ) )
         cnt = cnt + 1
         ! w = 0 only if the component is zero in both solutions
         IF( w > 0.0_dp ) THEN
           ssum = ssum + ( (uh-uf) / w )**2
           csum(c) = csum(c) + ( (uh-uf) / w )**2
         END IF
         cmax(c) = MAX( cmax(c), ABS(uh-uf) )
       END DO
       IF( ParEnv % PEs > 1 ) THEN
         ssum = ParallelReduction( ssum )
         cnt = ParallelReduction( cnt )
         DO c=1,dofs
           csum(c) = ParallelReduction( csum(c) )
           cmax(c) = ParallelReduction( cmax(c), 2 )
         END DO
       END IF
       IF( cnt < 1.0_dp ) CYCLE

       IF( PRESENT( Factor ) ) THEN
         p = TimeAccuracyOrder( Solver )
         e = SQRT( ssum / cnt ) * Factor(i)
       ELSE
         ! The order of the full step: the half steps of the BDF startup
         ! have already raised it.
         p = FullStep(i) % Order
         e = SQRT( ssum / cnt ) / ( 2.0_dp**p - 1 )
       END IF
       ErrOrder = MIN( ErrOrder, p )

       WRITE(Message,'(A,ES12.4,A,I0)') 'Error estimate of solver '//I2S(i)//': ',e,&
           ', order ',p
       CALL Info('WeightedTimeError', Message, Level=6)
       IF( e > Err ) ErrSolver = i
       IF( InfoActive(8) ) THEN
         DO c=1,dofs
           IF( .NOT. Incl(c) ) THEN
             CALL Info('WeightedTimeError','  component '//I2S(c)//': excluded',Level=8)
             CYCLE
           END IF
           WRITE(Message,'(A,I0,A,3ES12.4)') '  component ',c,&
               ': sum of squares, max |difference|, atol: ',csum(c),cmax(c),atol(c)
           CALL Info('WeightedTimeError', Message, Level=8)
         END DO
       END IF
       Err = MAX( Err, e )
     END DO

     IF( ErrOrder == HUGE(ErrOrder) ) THEN
       CALL Warn('WeightedTimeError','No solver for the error estimate of adaptive timestepping!')
       ErrOrder = 1
     END IF
!------------------------------------------------------------------------------
   END SUBROUTINE WeightedTimeError
!------------------------------------------------------------------------------


#ifdef HAVE_EXTOPTIM
!------------------------------------------------------------------------------
!> This is a handle for doing parametric simulation using minpack optimization
!> library. The function returns a set of function values.
!------------------------------------------------------------------------------
   SUBROUTINE ExecSimulationFunVec(NoParam,Param,Fvec,iflag )
     INTEGER, INTENT(in) :: NoParam
     REAL(KIND=dp), INTENT(in) :: Param(NoParam)
     REAL(KIND=dp), INTENT(out) :: Fvec(NoParam)
     INTEGER, INTENT(inout) :: iflag

     INTEGER :: i, cnt, iSweep = 0
     LOGICAL :: Found

     iSweep = iSweep + 1

     CALL Info('ExecSimulationFunVec','Calling Elmer as a cost function: '//I2S(iSweep))

     IF(iSweep==1) THEN
       CONTINUE
     ELSE
       CALL ControlResetMesh(Control % Control, iSweep )
     END IF

     ! Optionally reset the mesh if it has been modified
     CALL ControlResetMesh(Control % Control, iSweep )

     ! Set parameters to be accessible to the MATC preprocessor when reading sif file.
     CALL SetRealParametersMATC(NoParam,Param)
     ! Reread the sif file for MATC changes to take effect
     Found = ReloadInputFile(CurrentModel,RewindFile=.TRUE.)

     ! Update the parameters also as coefficient as we don't know which one we are using
     CALL SetRealParametersKeywordCoeff(NoParam,Param,cnt)
     CALL Info('ExecSimulationFunVec','Set '//I2S(cnt)//&
         ' coefficients with parameter tags!',Level=10)

     CALL InitializeIntervals()
     CALL SetInitialConditions()

     CALL ExecSimulation( TimeIntervals, CoupledMinIter, &
         CoupledMaxIter, OutputIntervals, Transient, Scanning)

     DO i=1,NoParam
       Fvec(i) = GetControlValue(CurrentModel % Mesh,CurrentModel % Control,i)
     END DO

     PRINT *,'Fvec:',iSweep, Fvec

   END SUBROUTINE ExecSimulationFunVec


!------------------------------------------------------------------------------
!> This is a handle for doing parametric simulation with optimizers that
!> except one single value of cost function.
!------------------------------------------------------------------------------

   SUBROUTINE ExecSimulationFunCost(NoParam,Param,Cost)
     INTEGER, INTENT(in) :: NoParam
     REAL(KIND=dp), INTENT(in) :: Param(NoParam)
     REAL(KIND=dp), INTENT(out) :: Cost

     INTEGER :: i, cnt, iSweep = 0
     LOGICAL :: Found

     iSweep = iSweep + 1

     CALL Info('ExecSimulationFunCost','Calling Elmer as a cost function: '//I2S(iSweep))

     IF(iSweep==1) THEN
       CONTINUE
     ELSE
       CALL ControlResetMesh(Control % Control, iSweep )
     END IF

     ! Optionally reset the mesh if it has been modified
     CALL ControlResetMesh(Control % Control, iSweep )

     ! Set parameters to be accessible to the MATC preprocessor when reading sif file.
     CALL SetRealParametersMATC(NoParam,Param)
     ! Reread the sif file for MATC changes to take effect
     Found = ReloadInputFile(CurrentModel,RewindFile=.TRUE.)

     ! Update the parameters also as coefficient as we don't know which one we are using
     CALL SetRealParametersKeywordCoeff(NoParam,Param,cnt)
     CALL Info('ExecSimulationFunCost','Set '//I2S(cnt)//&
         ' coefficients with parameter tags!',Level=10)

     CALL InitializeIntervals()
     CALL SetInitialConditions()

     CALL ExecSimulation( TimeIntervals, CoupledMinIter, &
         CoupledMaxIter, OutputIntervals, Transient, Scanning)

     CALL GetCostFunction(CurrentModel % Control,Cost,Found)
     IF(.NOT. Found ) THEN
       CALL Fatal('ExecSimulationFunCost','Could not find cost function!')
     END IF

     PRINT *,'Cost:',iSweep, Cost

   END SUBROUTINE ExecSimulationFunCost
!------------------------------------------------------------------------------
#endif

!------------------------------------------------------------------------------
!> Saves current timestep to external files.
!------------------------------------------------------------------------------
  SUBROUTINE SaveCurrent( CurrentStep )
!------------------------------------------------------------------------------
    INTEGER :: i, j,k,l,n,m,q,CurrentStep,nlen,Time
    TYPE(Variable_t), POINTER :: Var, TimeVar
    LOGICAL :: EigAnal, GotIt, BinaryOutput, SaveAll, OutputActive, EveryTime
    TYPE(ValueList_t), POINTER :: vList
    TYPE(Solver_t), POINTER :: pSolver

    CALL Info('SaveCurrent','Saving information on current step',Level=20)

    ! There are currently global definitions that apply also for solver specific meshes
    vList => CurrentModel % Simulation
    BinaryOutput = ListGetLogical( vList,'Binary Output',GotIt )
    SaveAll = .NOT. ListGetLogical( vList,'Omit unchanged variables in output',GotIt )
    IF ( .NOT.GotIt ) SaveAll = .TRUE.


    Mesh => CurrentModel % Meshes
    DO WHILE( ASSOCIATED( Mesh ) )

      ! We want to be able to give the "output file" a different name for solver-specific
      ! meshes. Otherwise we might write data on the same file.
      vList => CurrentModel % Simulation
      OutputActive = Mesh % OutputActive
      m = Mesh % SolverId
      IF( m > 0 ) THEN
        pSolver => CurrentModel % Solvers(m)
        IF( ListCheckPresent( pSolver % Values,'Output File') ) THEN
          vList => pSolver % Values
          OutputActive = ListGetLogical( vList,'Mesh Output',GotIt)
          IF(.NOT. GotIt) OutputActive = Mesh % OutputActive
        END IF
      END IF

      IF(.NOT. OutputActive ) THEN
        Mesh => Mesh % Next
        CYCLE
      END IF

      OutputFile = ListGetString( vList,'Output File',GotIt)
      IF(GotIt) THEN
        i = INDEX( OutputFile,'/')
        IF( i > 0 ) THEN
          CALL Warn('SaveCurrent','> Output File < for restart should not include directory: '&
              //TRIM(OutputFile))
        END IF

        ! This was added for needs of calving where remeshing is applied and can go wrong but
        ! we want to study the results.
        EveryTime = ListGetLogical( vList,'Output File Each Timestep',GotIt)
        IF(EveryTime) THEN
          TimeVar => VariableGet( CurrentModel % Variables, 'Timestep' )
          Time = INT(TimeVar % Values(1))

          OutputFile = OutputFile // '.' // i2s(Time)

          ! set saves to zero. This will insure new save file even if remeshing fails
          Mesh % SavesDone = 0
        END IF

        !IF ( ParEnv % PEs > 1 ) THEN
        !  DO i=1,MAX_NAME_LEN
        !    IF ( OutputFile(i:i) == ' ' ) EXIT
        !  END DO
        !  OutputFile(i:i) = '.'
        !  WRITE( OutputFile(i+1:), '(a)' ) i2s(ParEnv % MyPE)
        !END IF

        ! Always write the output with respect to mesh file
        nlen = LEN_TRIM(Mesh % Name )
        IF ( nlen > 0 ) THEN
          OutputName = Mesh % Name(1:nlen) // '/' // TRIM(OutputFile)
        END IF

        EigAnal = .FALSE.
        DO i=1,CurrentModel % NumberOfSolvers
          pSolver => CurrentModel % Solvers(i)
          IF ( ASSOCIATED( pSolver % Mesh, Mesh ) ) THEN
            EigAnal = ListGetLogical( pSolver % Values,'Eigen Analysis', GotIt ) .OR. &
                ListGetLogical( pSolver % Values,'Harmonic Analysis', GotIt )

            IF ( EigAnal ) THEN
              Var => pSolver % Variable
              IF ( ASSOCIATED(Var % EigenValues) ) THEN
                IF ( TotalTimesteps == 1 ) THEN
                  DO j=1,pSolver % NOFEigenValues
                    IF ( pSolver % Matrix % COMPLEX ) THEN

                      n = SIZE(Var % Values)/Var % DOFs
                      DO k=1,n
                        DO l=1,Var % DOFs/2
                          q = Var % DOFs*(k-1)
                          Var % Values(q+l) = REAL(Var % EigenVectors(j,q/2+l))
                          Var % Values(q+l+Var % DOFs/2) = AIMAG(Var % EigenVectors(j,q/2+l))
                        END DO
                      END DO
                    ELSE
                      Var % Values = REAL( Var % EigenVectors(j,:) )
                    END IF
                    SavedSteps = SaveResult( OutputName, Mesh, &
                        j, sTime(1), BinaryOutput, SaveAll, vList = vList )
                  END DO
                ELSE
                  j = MIN( CurrentStep, SIZE( Var % EigenVectors,1 ) )
                  IF ( pSolver % Matrix % COMPLEX ) THEN
                    n = SIZE(Var % Values)/Var % DOFs
                    DO k=1,n
                      DO l=1,Var % DOFs/2
                        q = Var % DOFs*(k-1)
                        Var % Values(q+l) = REAL(Var % EigenVectors(j,q/2+l))
                        Var % Values(q+l+Var % DOFs/2) = AIMAG(Var % EigenVectors(j,q/2+l))
                      END DO
                    END DO
                  ELSE
                    Var % Values = REAL(Var % EigenVectors(j,:))
                  END IF
                  SavedSteps = SaveResult( OutputName, Mesh, &
                      CurrentStep, sTime(1), BinaryOutput, SaveAll, vList = vList )
                END IF
                Var % Values = 0.0d0
              END IF
            END IF
          END IF
        END DO

        IF ( .NOT. EigAnal ) THEN
          SavedSteps = SaveResult( OutputName,Mesh, NINT(sStep(1)), &
              sTime(1), BinaryOutput, SaveAll, vList = vList )
        END IF
      ELSE
        Mesh % SavesDone = Mesh % SavesDone+1
      END IF
      Mesh => Mesh % Next
    END DO

!------------------------------------------------------------------------------
  END SUBROUTINE SaveCurrent
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Saves results file to post processing file of ElmerPost format, if requested.
!------------------------------------------------------------------------------
  SUBROUTINE SaveToPost(CurrentStep)
!------------------------------------------------------------------------------
    TYPE(Variable_t), POINTER :: Var
    LOGICAL :: EigAnal = .FALSE., Found
    INTEGER :: i, j,k,l,n,q,CurrentStep,nlen,nlen2,timesteps,SavedEigenValues
    CHARACTER(LEN=MAX_NAME_LEN) :: Simul, SaveWhich
    CHARACTER(MAX_PATH_LEN) :: OutputDirectory
    TYPE(Solver_t), POINTER :: pSolver
    TYPE(Mesh_t), POINTER :: OrigMesh

    Simul = ListGetString( CurrentModel % Simulation,'Simulation Type' )

    OutputFile = ListGetString( CurrentModel % Simulation,'Output File',GotIt )

    IF ( Gotit ) THEN
      IF ( ParEnv % PEs > 1 ) THEN
        OutputFile = OutputFile // '.' // i2s(ParEnv % MyPE)
      END IF
    END IF

    PostFile = ListGetString( CurrentModel % Simulation,'Post File',GotIt )
    IF( .NOT. GotIt ) RETURN

    IF ( ParEnv % PEs > 1 ) THEN
      PostFile = PostFile // '.' // i2s(ParEnv % MyPE)
    END IF

    ! Remember the current mesh so that it can be restored after the loop.
    OrigMesh => CurrentModel % Mesh

    ! Loop over all meshes
    !---------------------------------------------------
    Mesh => CurrentModel % Meshes
    DO WHILE( ASSOCIATED( Mesh ) )
      IF ( CurrentStep == 0 .AND. Mesh % SavesDone > 0) THEN
        Mesh => Mesh % Next
        CYCLE
      END IF

      ! Check whether this mesh is active for saving
      !--------------------------------------------------
      IF ( Mesh % OutputActive ) THEN
        nlen = LEN_TRIM(Mesh % Name)

        IF ( nlen==0 .OR. FileNameQualified(OutputFile) ) THEN
          OutputName = OutputFile
        ELSE
          OutputName = Mesh % Name(1:nlen)//'/'//TRIM(OutputFile)
        END IF

        nlen2 = LEN_TRIM(OutputPath)
        IF(nlen2 == 1) THEN
          IF(OutputPath(1:1) == '.') nlen2 = 0
        END IF

        ! If "Results Directory" is given (nlen2>0) we want to give that
        ! priority over mesh directory.
        IF ( FileNameQualified(PostFile) .OR. nlen2 > 0 .OR. nlen==0 ) THEN
          PostName = PostFile
        ELSE
          PostName = Mesh % Name(1:nlen)//'/'//TRIM(PostFile)
        END IF

        IF ( ListGetLogical( CurrentModel % Simulation,'Filename Numbering',GotIt) ) THEN
          IF( CurrentStep == 0 ) THEN
            PostName = NextFreeFilename(PostName)
          ELSE
            PostName = NextFreeFilename(PostName,LastExisting = .TRUE. )
          END IF
        END IF

        ! Set the Mesh pointer in the CurrentModel
        CALL SetCurrentMesh( CurrentModel, Mesh )

        ! Use number of timesteps or number of eigenmodes
        !------------------------------------------------
        EigAnal = .FALSE.
        timesteps = TotalTimeSteps
        DO i=1,CurrentModel % NumberOfSolvers
          pSolver => CurrentModel % Solvers(i)
          IF (ASSOCIATED(pSolver % Mesh, Mesh)) THEN
            EigAnal = ListGetLogical( pSolver % Values, 'Eigen Analysis', GotIt ) .OR. &
                ListGetLogical( pSolver % Values, 'Harmonic Analysis', GotIt )
            IF ( EigAnal ) timesteps = MAX( timesteps, pSolver % NOFEigenValues )
          END IF
        END DO

        DO i=1,CurrentModel % NumberOfSolvers
          pSolver => CurrentModel % Solvers(i)
          IF (ASSOCIATED(pSolver % Mesh, Mesh)) THEN
            EigAnal = ListGetLogical( pSolver % Values, 'Eigen Analysis', GotIt ) .OR. &
                ListGetLogical( pSolver % Values, 'Harmonic Analysis', GotIt )

            IF ( EigAnal ) THEN
              SaveWhich = ListGetString( pSolver % Values, &
                  'Eigen and Harmonic Solution Output', Found )
              SavedEigenValues = pSolver % NOFEigenValues

              DO j=1, SavedEigenValues
                Var => Mesh % Variables
                DO WHILE(ASSOCIATED(Var))
                  IF ( .NOT. ASSOCIATED(Var % EigenValues) ) THEN
                    Var => Var % Next
                    CYCLE
                  END IF

                  IF ( pSolver % Matrix % COMPLEX ) THEN
                    IF(Var % DOFs==1) THEN
                      Var => Var % Next
                      CYCLE
                    END IF

                    n = SIZE(Var % Values)/Var % DOFs
                    DO k=1,n
                      DO l=1,Var % DOFs/2
                        q = Var % DOFs*(k-1)
                        Var % Values(q+l) = REAL(Var % EigenVectors(j,q/2+l))
                        Var % Values(q+l+Var % DOFs/2) = AIMAG(Var % EigenVectors(j,q/2+l))
                      END DO
                    END DO

                  ELSE
                    SELECT CASE( SaveWhich )
                    CASE('real part')
                      Var % Values = Var % EigenVectors(j,:)
                    CASE('imag part')
                      Var % Values = AIMAG(Var % EigenVectors(j,:))
                    CASE('abs value')
                      Var % Values = ABS(Var % EigenVectors(j,:))
                    CASE('phase angle')
                      Var % Values = ATAN2(AIMAG(Var % EigenVectors(j,:)), &
                          REAL(Var % EigenVectors(j,:)))
                    CASE DEFAULT
                      Var % CValues => Var % EigenVectors(j,:)
                    END SELECT
                  END IF
                  Var => Var % Next
                END DO

                IF ( CurrentStep > 0 ) THEN
                  IF ( Mesh % SavesDone /= 0 ) THEN
                    IF( TotalTimeSteps == 1 ) THEN
                      Mesh % SavesDone = j
                    ELSE
                      Mesh % SavesDone = CurrentStep
                    END IF
                  END IF
                  CALL WritePostFile( PostName,OutputName, CurrentModel, &
                      pSolver % NOFEigenValues, .TRUE. )
                END IF
              END DO
              EXIT
            END IF
          END IF
        END DO

        ! If this mesh has not been saved, then do so
        !----------------------------------------------------------------------------
        IF ( .NOT. EigAnal .OR. CurrentStep == 0 ) THEN
          CALL WritePostFile( PostName, OutputName, CurrentModel, timesteps, .TRUE. )
        END IF

        Var => Mesh % Variables
        DO WHILE(ASSOCIATED(Var))
          IF ( ASSOCIATED(Var % EigenValues) ) THEN
            Var % Values = 0._dp
            Var % CValues => NULL()
          END IF
          Var => Var % Next
        END DO
      END IF
      Mesh => Mesh % Next
    END DO

    ! Restore the original mesh. Otherwise CurrentModel % Mesh is left pointing to the
    ! last saved mesh which may be freed later (e.g. SplitFEM meshes).
    IF( ASSOCIATED(OrigMesh) ) CALL SetCurrentMesh( CurrentModel, OrigMesh )
!------------------------------------------------------------------------------
  END SUBROUTINE SaveToPost
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  END SUBROUTINE ElmerSolver
!------------------------------------------------------------------------------

!> \} ElmerLib

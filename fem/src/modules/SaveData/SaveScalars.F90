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
!/******************************************************************************
! *
! *  Subroutine for saving scalar data to files
! *
! ******************************************************************************
! *
! *  Authors: Peter Råback
! *  Email:   Peter.Raback@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 20 Nov 2001
! *
! *****************************************************************************/

!> \ingroup Solvers
!> \{

SUBROUTINE SaveScalars_init( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t), TARGET :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
! Local variables
!------------------------------------------------------------------------------
  INTEGER :: LineInd, MarkerUnit, i
  LOGICAL :: GotIt, MarkFailed, AvoidFailed
  CHARACTER(LEN=MAX_NAME_LEN) :: Name


  ! If we want to show a pseudonorm add a variable for which the norm
  ! is associated with.
  IF ( ListCheckPresent( Solver % Values,'Show Norm Index') .OR. &
      ListCheckPresent( Solver % Values,'Show Norm Name') .OR. &
      ListCheckPresent( Solver % Values,'Reference Values') ) THEN
    Name = ListGetString( Solver % Values, 'Equation',GotIt)
    IF(.NOT. GotIt) Name = "SaveScalars"
    IF( .NOT. ListCheckPresent( Solver % Values,'Variable') ) THEN
      CALL ListAddString( Solver % Values,'Variable',&
          '-nooutput -global '//TRIM(Name)//'_var')
    END IF
  END IF

  IF( ParEnv % MyPe == 0 ) THEN
    MarkFailed = ListGetLogical( Solver % Values,'Mark Failed Strategy',GotIt)
    AvoidFailed = ListGetLogical( Solver % Values,'Avoid Failed Strategy',GotIt)
    IF(.NOT. GotIt) AvoidFailed = MarkFailed

    IF( MarkFailed .OR. AvoidFailed ) THEN
      LineInd = ListGetInteger( Solver % Values,'Line Marker',GotIt)
      IF(.NOT. GotIt) THEN
        CALL Fatal('SaveScalars_init','Failed strategy marked requires > Line Marker <')
      END IF
      Name = 'FINISHED_MARKER_'//I2S(LineInd)
    END IF

    IF( AvoidFailed ) THEN
      INQUIRE(FILE=TRIM(Name),EXIST=GotIt)
      IF( GotIt ) THEN
        OPEN(NEWUNIT=MarkerUnit, FILE=Name)
        READ(MarkerUnit,*) i
        IF( i == 0 ) THEN
          CALL Fatal('SaveScalars_init','Strategy already failed before!')
        END IF
        CLOSE(MarkerUnit)
      END IF
    END IF

    ! Save a negative status during the execution such that if the
    ! program terminates the negative status will prevail
    IF( MarkFailed ) THEN
      CALL Info('SaveScalars_init','Saving False marker at start')
      i = 0
      OPEN(NEWUNIT=MarkerUnit,FILE=Name,STATUS='Unknown')
      WRITE(MarkerUnit,'(I0)') i
      CLOSE(MarkerUnit)
    END IF
  END IF



END SUBROUTINE SaveScalars_init



!------------------------------------------------------------------------------
!> This subroutine saves scalar values in ascii format to an external file.
!> This is a dynamically loaded solver with a standard interface.
!------------------------------------------------------------------------------
SUBROUTINE SaveScalars( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils
  USE SplitFEMUtils, ONLY : SplitFEMParallelBegin, SplitFEMParallelEnd
  USE SegmentSearch, ONLY : GatherSegmentData
  USE Interpolation
  USE ElementUtils
  USE MeshBasics, ONLY : ClosestElementInMesh, ClosestNodeInMesh, NodeToDGIndex
  USE SaveUtils
  USE ParallelUtils, ONLY : ParallelSlicesComm, ParallelTimesComm, &
      ParallelPieceRank, ParallelPieceSize

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t), TARGET :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
! Local variables
!------------------------------------------------------------------------------
  TYPE(Solver_t), POINTER :: ParSolver, SavedSolver => NULL()
  TYPE(ValueList_t), POINTER :: Params
  TYPE(ValueListEntry_t), POINTER :: Lst
  TYPE(Variable_t), POINTER :: Var, OldVar, Var2, Var3
  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(Nodes_t) :: ElementNodes
  TYPE(Element_t),POINTER :: Element

  LOGICAL :: MovingMesh, GotCoeff, &
      GotIt, GotOper, GotParOper, GotVar, GotOldVar, ExactCoordinates, VariablesExist, &
      ComplexEigenVectors, ComplexEigenValues, IsParallel, ParallelWrite, SaveCVS, &
      FileAppend, SaveEigenValue, SaveEigenFreq, IsInteger, ParallelReduce, WriteCore, &
      Hit, SaveToFile, EchoValues, BodyOper, BodyForceOper, &
      MaterialOper, MaskOper, GotMaskName, GotOldOper, ElementalVar, ComponentVar, &
      Numbering, NodalOper, GotNodalOper, SaveFluxRange, PosOper, NegOper, SaveJson, &
      StartNewFile, SimulationVisited

  LOGICAL, ALLOCATABLE :: ValuesInteger(:)

  LOGICAL, ALLOCATABLE :: ActiveBC(:)

  REAL (KIND=DP) :: Minimum, Maximum, AbsMinimum, AbsMaximum, &
      Mean, Variance, MinDist, x, y, z, Vol, Intmean, intvar, &
      KineticEnergy, PotentialEnergy, &
      Coords(3), LocalCoords(3), TempCoordinates(3), Val, Val2, &
      Change = 0._dp, Norm = 0.0_dp, PrevNorm, ParallelHits, ParallelCands

  REAL (KIND=DP), ALLOCATABLE :: Values(:), &
      CoordinateBasis(:), ElementValues(:), BoundaryFluxes(:),BoundaryAreas(:)

  REAL (KIND=DP), POINTER :: PointCoordinates(:,:), LineCoordinates(:,:), WrkPntr(:)
  INTEGER, ALLOCATABLE :: BoundaryHits(:)
  INTEGER, POINTER :: PointIndex(:), NodeIndexes(:), SaveIndex(:)
  INTEGER, ALLOCATABLE, TARGET :: ClosestIndex(:)
  CHARACTER(LEN=MAX_NAME_LEN), ALLOCATABLE :: ValueNames(:)
  CHARACTER(LEN=MAX_PATH_LEN) :: ScalarsFile, ScalarNamesFile, ScalarParFile
  CHARACTER(LEN=MAX_NAME_LEN) ::  DateStr, VariableName, OldVariableName, ResultPrefix, &
      Suffix, Oper, Oper0, OldOper0, ParOper, Name, CoefficientName, &
      MinOper, MaxOper, MaskName, OldMaskName, SaveName
  CHARACTER(:), ALLOCATABLE :: OutputDirectory
  INTEGER :: i,j,k,l,lpar,q,n,ierr,No,NoPoints,NoCoordinates,NoLines,NumberOfVars,&
      NoDims, NoDofs, NoOper, NoElements, NoVar, NoValues, PrevNoValues, DIM, &
      MaxVars, NoEigenValues, Ind, EigenDofs, LineInd, NormInd, CostInd, istat, nlen, &
      jsonpos, PassiveCoordinate
  INTEGER :: IntVal, FirstInd, LastInd, ScalarsUnit, MarkerUnit, NamesUnit, RunInd, PrevRunInd=-1
  LOGICAL, ALLOCATABLE :: NodeMask(:)
  INTEGER, ALLOCATABLE :: DGIndex(:)
  REAL (KIND=DP) :: CT, RT
  LOGICAL :: SlicesReduce, TimesReduce, DoIt
  INTEGER :: PrevComm, CommRank, CommSize, nSlices, nTimes
  REAL(KIND=dp) :: Vals(100)
  LOGICAL :: GotEigen, GotEdge, EigenActive
  INTEGER :: NoVals, nImported, nEigenActive
  COMPLEX(KIND=dp) :: EigVal
  CHARACTER(LEN=MAX_NAME_LEN), ALLOCATABLE :: ImportedNames(:)
  CHARACTER(*), PARAMETER :: Caller = 'SaveScalars'

  SAVE :: jsonpos, PrevRunInd

!------------------------------------------------------------------------------

  CALL Info(Caller, '-----------------------------------------', Level=4 )
  CALL Info(Caller,'Saving scalar values of various kinds',Level=4)


  Mesh => GetMesh()
  DIM = CoordinateSystemDimension()
  Params => GetSolverParams()

  MovingMesh = ListGetLogical(Params,'Moving Mesh',GotIt )

  FileAppend = ListGetLogical( Params,'File Append',GotIt)

  SaveFluxRange = ListGetLogical( Params,'Save Flux Range',GotIt)
  IF(.NOT. GotIt) SaveFluxRange = .TRUE.

  RunInd = 0
  Var => VariableGet( Model % Variables,'run')
  IF( ASSOCIATED( Var ) ) RunInd = NINT( Var % Values(1) )

  SimulationVisited = .FALSE.
  nImported = 0

  ScalarsFile = ListGetString(Params,'Filename',SaveToFile )
  IF( SaveToFile ) THEN
    ! Optionally number files by the number of partitions
    ! This makes the benchmarking more convenient since each case
    ! may use the same command file
    IF(ListGetLogical(Params,'Partition Numbering',GotIt)) THEN
      i = INDEX( ScalarsFile,'.',.TRUE. )
      j = LEN_TRIM(ScalarsFile)
      IF(i > 0) THEN
        Suffix = ScalarsFile(i:j)
        WRITE( ScalarsFile,'(A,I0,A)') &
            ScalarsFile(1:i-1)//'_np',ParEnv % PEs,Suffix(1:j-i+1)
      ELSE
        WRITE( ScalarsFile,'(A,I0)') &
            ScalarsFile(1:j)//'_np',ParEnv % PEs
      END IF
    END IF

    ! Optionally number files by the run control loop.
    IF(ListGetLogical(Params,'Run Control Numbering',GotIt)) THEN
      i = INDEX( ScalarsFile,'.',.TRUE. )
      j = LEN_TRIM(ScalarsFile)
      IF(i > 0) THEN
        Suffix = ScalarsFile(i:j)
        WRITE( ScalarsFile,'(A,I0,A)') &
            ScalarsFile(1:i-1)//'_run',RunInd,Suffix(1:j-i+1)
      ELSE
        WRITE( ScalarsFile,'(A,I0)') &
            ScalarsFile(1:j)//'_run',RunInd
      END IF
      IF( RunInd /= PrevRunInd ) Solver % TimesVisited = 0
    END IF

    CALL SolverOutputDirectory( Solver, ScalarsFile, OutputDirectory )
    ! Make parallel reduction to ensure that the output directory has been created
    IF( Solver % TimesVisited == 0 ) THEN
      i = 1; i = ParallelReduction(i)
    END IF

    ScalarsFile = TRIM(OutputDirectory)// '/' //TRIM(ScalarsFile)

    Numbering = ListGetLogical(Params,'Filename Numbering',GotIt)

    IF( Numbering  ) THEN
      IF( Solver % TimesVisited > 0  ) THEN
        ScalarsFile = NextFreeFilename( ScalarsFile, LastExisting = .TRUE. )
      ELSE
        ScalarsFile = NextFreeFilename( ScalarsFile )
      END IF
    END IF

    ScalarNamesFile = TRIM(ScalarsFile) // TRIM(".names")
    SaveCVS = ListGetLogical(Params,'Live Graph',GotIt)
    IF(.NOT. GotIt) SaveCVS = ListGetLogical(Params,'CVS Format',GotIt)
    SaveJson = ListGetLogical(Params,'Json Format',GotIt)
  END IF

  EchoValues = ListGetLogical( Params,'Echo Values',GotIt)
  IF(.NOT. GotIt) EchoValues = .NOT. SaveToFile

  ResultPrefix = ListGetString(Params,'Scalars Prefix',GotIt )
  IF(.NOT. gotIt) ResultPrefix = 'res:'


  IsParallel = .FALSE.
  WriteCore = .TRUE.
  ParallelWrite = .FALSE.
  ParallelReduce = .FALSE.
  SlicesReduce = .FALSE.
  TimesReduce = .FALSE.
  PrevComm = 0
  CommRank = 0
  CommSize = ParEnv % PEs

  IF( CommSize > 1 ) THEN
    IsParallel = .TRUE.
    ParallelReduce = GetLogical( Params,'Parallel Reduce',GotIt)

    SlicesReduce = GetLogical( Params,'Slices Reduce',GotIt)
    TimesReduce = GetLogical( Params,'Times Reduce',GotIt)

    nSlices = 0
    nTimes = 0
    IF( SlicesReduce .OR. TimesReduce ) THEN
      ParallelReduce = .TRUE.
      nSlices = ListGetInteger( Model % Simulation,'Number Of Slices',GotIt)
      nTimes = ListGetInteger( Model % Simulation,'Number Of Times',GotIt)
      IF( nSlices > 1 .AND. nTimes > 1 ) THEN
        PrevComm = ParEnv % ActiveComm
        IF( SlicesReduce ) ParEnv % ActiveComm = ParallelSlicesComm()
        IF( TimesReduce ) ParEnv % ActiveComm = ParallelTimesComm()
      END IF
      CommRank = ParallelPieceRank(ParEnv % ActiveComm)
      CommSize = ParallelPieceSize(ParEnv % ActiveComm)
    ELSE
      CommRank = ParEnv % MyPe
    END IF

    IF( CommRank > 0 ) EchoValues = .FALSE.

    IF( ParallelReduce ) THEN
      WriteCore = ( CommRank == 0 )
      ParallelWrite = ( CommSize < ParEnv % PEs )
    ELSE
      ParallelWrite = .TRUE.
    END IF
  END IF

  NoLines = 0
  LineCoordinates => ListGetConstRealArray(Params,'Polyline Coordinates',gotIt)
  IF(gotIt) THEN
    NoLines = SIZE(LineCoordinates,1) / 2
    NoDims = SIZE(LineCoordinates,2)
  END IF

  NoPoints = 0
  PointIndex => ListGetIntegerArray( Params,'Save Points',GotIt)
  IF ( gotIt ) THEN
    NoPoints = SIZE(PointIndex)
  END IF

  NoCoordinates = 0
  NoElements = 0
  PointCoordinates => ListGetConstRealArray(Params,'Save Coordinates',gotIt)
  IF(gotIt) THEN
    NoDims = SIZE(PointCoordinates,2)
    ExactCoordinates = ListGetLogical(Params,'Exact Coordinates',GotIt )

    IF( ParallelReduce .AND. .NOT. ExactCoordinates) THEN
      CALL Warn(Caller,'Only Exact Save Coordinates works in parallel, enforcing...')
      ExactCoordinates = .TRUE.
    END IF

    IF(ExactCoordinates) THEN
      ! Look for the value at the given coordinate point really.
      NoElements = SIZE(PointCoordinates,1)
      GotIt = .FALSE.

      IF( .NOT. MovingMesh ) THEN
        SaveIndex => ListGetIntegerArray( Params,'Save Coordinate Elements',GotIt )
      END IF
      IF(.NOT. GotIt ) THEN
        CALL Info(Caller,'Searching for elements containing save coordinates',Level=8)

        ALLOCATE(ClosestIndex(NoElements), STAT=istat)
        IF( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for CoordinateElemNo')
        DO j=1,NoElements
          Coords(1:NoDims) = PointCoordinates(j,1:NoDims)
          IF(NoDims < 3 ) Coords(NoDims+1:3) = 0.0_dp
          ClosestIndex(j) = ClosestElementInMesh( Mesh, Coords )
        END DO

        SaveIndex => ClosestIndex
        IF( .NOT. MovingMesh ) THEN
          CALL ListAddIntegerArray( Params,'Save Coordinate Elements',&
              NoElements,ClosestIndex )
        END IF
      END IF
    ELSE
      ! Find the indexes of minimum distances
      NoCoordinates = SIZE(PointCoordinates,1)
      GotIt = .FALSE.
      IF( .NOT. MovingMesh ) THEN
        SaveIndex => ListGetIntegerArray( Params,'Save Coordinate Indexes',GotIt )
      END IF
      IF( .NOT. GotIt ) THEN
        CALL Info(Caller,'Searching for closest nodes to coordinates',Level=8)
        ALLOCATE(ClosestIndex(NoCoordinates), STAT=istat)
        IF( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for SaveIndex')
        DO j=1,NoCoordinates
          Coords(1:NoDims) = PointCoordinates(j,1:NoDims)
          IF(NoDims < 3 ) Coords(NoDims+1:3) = 0.0_dp
          ClosestIndex(j) = ClosestNodeInMesh( Mesh, Coords, DoParallel = .TRUE. )
        END DO

        SaveIndex => ClosestIndex
        IF( .NOT. MovingMesh ) THEN
          CALL ListAddIntegerArray( Params,'Save Coordinate Indexes',&
              NoCoordinates,ClosestIndex )
        END IF
      END IF
    END IF
  END IF

  n = NoPoints + NoCoordinates
  IF( n > 0 ) THEN
    IF( ASSOCIATED( Mesh % Elements(1) % DGIndexes ) ) THEN
      ALLOCATE( DGIndex(n) )
      DGIndex = 0
      DO i=1,n
        IF( i<= NoPoints ) THEN
          DGIndex(i) = NodeToDGIndex(Mesh,PointIndex(i))
        ELSE
          j = SaveIndex(i-NoPoints)
          IF(j>0) DGIndex(i) = NodeToDGIndex(Mesh,j)
        END IF
      END DO
    END IF
  END IF


!------------------------------------------------------------------------------

  n = Mesh % MaxElementNodes
  ALLOCATE(ElementValues( n ), CoordinateBasis(n), STAT=istat)
  IF( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error 1')

  n = MAX( Model % NumberOfBodies, MAX(Model % NumberOfBCs, NoLines))
  ALLOCATE( BoundaryFluxes(n), BoundaryAreas(n), BoundaryHits(n), STAT=istat )
  IF( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error 2')

  ALLOCATE( ActiveBC( Model % NumberOfBCs ), STAT=istat )
  IF( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error 3')

  ComplexEigenVectors = ListGetLogical(Params,'Complex Eigen Vectors',GotIt)


  !------------------------------------------------------------------------------
  ! Go through the variables and compute the desired statistical data
  !------------------------------------------------------------------------------
  NoValues = 0
  GotVar  = .TRUE.
  GotOper = .FALSE.
  GotOldOper = .FALSE.
  NULLIFY(OldVar)
  NoVar = 0
  MinOper = 'min'
  MaxOper = 'max'
  GotNodalOper = .FALSE.
  OldMaskName = 'save scalars'
  PosOper = .FALSE.
  NegOper = .FALSE.


  DO WHILE(GotVar .OR. GotOper)

    GotOper = .FALSE.
    NULLIFY(Var)

    NoVar = NoVar + 1
    WRITE (Name,'(A,I0)') 'Variable ',NoVar

    VariableName = ListGetString( Params, TRIM(Name), GotVar )


    IF(TRIM(VariableName) == 'cpu time' .OR. TRIM(VariableName) == 'cpu memory') THEN
      CALL Warn(Caller,'This variable should now be invoked as an operator: '//TRIM(VariableName))
      CYCLE
    END IF

    GotOldVar = .FALSE.

    IF(GotVar) THEN
      Var => VariableGet( Model % Variables, TRIM(VariableName) )
      IF ( .NOT. ASSOCIATED( Var ) )  THEN
        Var => VariableGet( Model % Variables, TRIM(VariableName)//' 1' )
        IF( ASSOCIATED( Var ) ) THEN
          CALL Info(Caller,'Treating a component variable: '//TRIM(VariableName),Level=8)
          ComponentVar = .TRUE.
          Var2 => VariableGet( Model % Variables, TRIM(VariableName)//' 2' )
          Var3 => VariableGet( Model % Variables, TRIM(VariableName)//' 3' )
        ELSE
          val = ListGetConstReal( Model % Simulation, TRIM(VariableName), GotIt )
          IF( GotIt ) THEN
            CALL Info(Caller,'Adding keyword from simulation section as variable: '&
                //TRIM(VariableName),Level=10)
            CALL AddToSaveList(TRIM(VariableName), val, .FALSE.)
            SimulationVisited = .TRUE.
            CYCLE
          ELSE
            CALL Warn(Caller,'Requested variable does not exist: '//TRIM(VariableName))
            CYCLE
          END IF
        END IF
      ELSE
        ComponentVar = .FALSE.
      END IF
      OldVar => Var
      OldVariableName = VariableName

      ! A 0D variable cannot really be much operated, hence save it as is
      !-------------------------------------------------------------------
      IF(SIZE(Var % Values) == Var % Dofs) THEN
        IsInteger = .FALSE.
        IF( VariableName == 'timestep' ) IsInteger = .TRUE.
        IF( VariableName == 'nonlin iter' ) IsInteger = .TRUE.
        IF( VariableName == 'coupled iter' ) IsInteger = .TRUE.
        IF( VariableName == 'run' ) IsInteger = .TRUE.

        IF( Var % Dofs == 1 ) THEN
          CALL AddToSaveList('value: '//TRIM(VariableName)//' scalar variable', &
                              Var % Values(1), IsInteger )
        ELSE
          DO j=1,Var % DOfs
            CALL AddToSaveList('value: '//ComponentName(VariableName,j)//' scalar variable', Var % Values(j))
          END DO
        END IF
        CYCLE
      END IF

      !EdgeBasis = ( Var % TYPE == variable_on_edges )
      !DGVar = ( Var % TYPE == variable_on_nodes_on_elements )
      !IpVar = ( Var % TYPE == variable_on_gauss_points )
      !ElemVar = ( Var % TYPE == Variable_on_elements )
      !PiolaVersion = .FALSE.
      !pElem = .FALSE.

      WRITE (Name,'(A,I0)') 'Nodal Variable ',NoVar
      NodalOper = ListGetLogical(Params,TRIM(Name),GotNodalOper)
    ELSE
      IF(ASSOCIATED(OldVar)) THEN
        Var => OldVar
        VariableName = OldVariableName
        GotOldVar = .TRUE.
      END IF
    END IF

    WRITE (Name,'(A,I0)') 'Nodal Variable ',NoVar
    IF( ListCheckPresent( Params,TRIM(Name) ) ) THEN
      NodalOper = ListGetLogical(Params,TRIM(Name),GotNodalOper)
    END IF

    NoOper = NoVar
    MaskOper = .FALSE.
    WRITE (Name,'(A,I0)') 'Operator ',NoOper
    Oper0 = ListGetString(Params,TRIM(Name),GotOper)
    IF(.NOT. GotOper .AND. GotOldOper ) Oper0 = OldOper0


    WRITE (Name,'(A,I0)') 'Mask Name ',NoOper
    MaskName = ListGetString(Params,TRIM(Name),GotMaskName)
    IF( GotMaskName ) THEN
      OldMaskName = MaskName
    ELSE
      MaskName = OldMaskName
    END IF


    IF(.NOT. (GotOper .OR. GotVar .OR. GotMaskName ) ) CYCLE


    IF( ASSOCIATED( Var ) ) THEN
      CALL Info(Caller,'Treating variable: '//TRIM(VariableName),Level=12)
      ElementalVar = ( Var % TYPE == Variable_on_nodes_on_elements )
    END IF

    IF( GotOper ) THEN
      CALL Info(Caller,'Treating operator: '//TRIM(Oper0),Level=12)
      OldOper0 = Oper0
      GotOldOper = .TRUE.
    ELSE IF( GotOldOper ) THEN
      Oper0 = OldOper0
      GotOper = GotOldOper
    ELSE
      CALL Info(Caller,'No operator given for variable: '//TRIM(VariableName))
      CYCLE
    END IF

    Oper = ""
    BodyOper = .FALSE.
    BodyForceOper = .FALSE.
    MaterialOper = .FALSE.
    nlen = LEN_TRIM(Oper0)
    IF( Oper0(1:11) == 'body force ') THEN
      BodyForceOper = .TRUE.
      j = 11
    ELSE IF( Oper0(1:5) == 'body ') THEN
      BodyOper = .TRUE.
      j = 5
    ELSE IF( Oper0(1:9) == 'material ') THEN
      MaterialOper = .TRUE.
      j = 9
    ELSE
      j = 0
    END IF
    Oper(1:nlen-j) = Oper0(1+j:nlen)

    MaskOper = ( BodyForceOper .OR. BodyOper .OR. MaterialOper )
    IF( MaskOper ) THEN
      CALL Info(Caller,'Operator to be masked: '//TRIM(Oper),Level=12)
    END IF

    nlen = LEN_TRIM(Oper)
    PosOper = .FALSE.
    NegOper = .FALSE.
    j = 0
    IF( Oper(1:9) == 'positive ') THEN
      PosOper = .TRUE.
      j = 9
    ELSE IF( Oper(1:9) == 'negative ') THEN
      NegOper = .TRUE.
      j = 9
    END IF
    IF(j>0) Oper(1:nlen-j) = Oper(1+j:nlen)

    ! We may want to do integrals over projected surfaces
    PassiveCoordinate = ListGetInteger( Params,'Passive Coordinate',GotIt )
    IF(.NOT. GotIt ) THEN
      PassiveCoordinate = ListGetInteger( Params,'Passive Coordinate '//I2S(NoOper), GotIt )
    END IF

    WRITE (Name,'(A,I0)') 'Coefficient ',NoOper
    CoefficientName = ListGetString(Params,TRIM(Name),GotCoeff )

    WRITE (Name,'(A,I0)') 'Parallel Operator ',NoOper
    ParOper = ListGetString(Params,TRIM(Name),GotParOper)
    IF(.NOT. GotParOper) ParOper = OperToParOperMap(Oper)

    IF( MaskOper ) THEN
      GotIt = .FALSE.
      IF( BodyOper ) THEN
        GotIt = ListGetLogicalAnyBody( Model, MaskName )
      ELSE IF( BodyForceOper ) THEN
        GotIt = ListGetLogicalAnyBodyForce( Model, MaskName )
      ELSE IF( MaterialOper ) THEN
        GotIt = ListGetLogicalAnyMaterial( Model, MaskName )
      END IF
      IF(.NOT. GotIt ) THEN
        CALL Warn(Caller,'Masked operators require mask: '//TRIM(MaskName))
      END IF
    END IF

    ActiveBC = .FALSE.
    DO j=1,Model % NumberOfBCs
      ActiveBC(j) =  &
          ListGetLogical(Model % BCs(j) % Values,'Flux Integrate',gotIt) .OR. &
          ListGetLogical(Model % BCs(j) % Values, MaskName, gotIt)
    END DO

    IF ( GotOper ) THEN

      SELECT CASE( Oper )

      CASE ('partitions')
      CASE ('partition checksum')
      CASE ('partition neighbours checksum')
      CASE ('cpu time')
      CASE ('wall time')
      CASE ('cpu memory')
      CASE ('nodes')
      CASE ('elements')
      CASE ('bounding box')
      CASE ('area')
      CASE ('volume')
      CASE ('threads')

      CASE DEFAULT
        IF( .NOT. (GotVar .OR. GotOldVar ) ) THEN
          CALL Error(Caller,'Operator > '//TRIM(Oper)//' < requires variable')
          CYCLE
        END IF
      END SELECT


      ! Set default name for saving
      IF(GotVar .OR. GotOldVar ) THEN
        SaveName = TRIM(Oper0)//': '//TRIM(VariableName)
        IF( GotMaskName ) THEN
          SaveName = TRIM(SaveName)//' mask '//TRIM(MaskName)
        END IF
        IF( GotNodalOper ) THEN
          IF( NodalOper ) THEN
            SaveName = TRIM(SaveName)//' nodal'
          ELSE
            SaveName = TRIM(SaveName)//' non-nodal'
          END IF
        END IF
      END IF


      SELECT CASE(Oper)

      CASE ('partitions')
        Val = 1.0_dp * ParEnv % PEs
        SaveName = 'value: number of partitions'
        CALL AddToSaveList(SaveName,Val,.TRUE.,ParOper)

      CASE ('threads')
        Val = 1.0_dp * ParEnv % NumberOfThreads
        SaveName = 'value: number of threads'
        CALL AddToSaveList(SaveName,Val,.TRUE.,ParOper)

      CASE ('partition checksum')
        Val = 0.0_dp
        IF( IsParallel ) THEN
          Val = 1.0_dp * SUM( 1.0_dp * Mesh % ParallelInfo % GlobalDOFS )
          ! Give different partition different weight to create something like a checksum
          Val = ( ParEnv % MyPe + 1 ) * Val
        END IF
        SaveName = 'value: partition checksum'
        ! Don't use integer as type because it can exceed the bounds, long should be used
        CALL AddToSaveList(SaveName,Val,.FALSE.,ParOper)

      CASE ('partition neighbours checksum')
        Val = 0.0_dp
        IF( IsParallel ) THEN
          DO j=1,Mesh % NumberOfNodes
            Val = Val + 1.0_dp * SUM( Mesh % ParallelInfo % NeighbourList(j) % Neighbours )
          END DO
          Val = ( ParEnv % MyPe + 1 ) * Val
        END IF
        SaveName = 'value: partition neighbours checksum'
        ! Don't use integer as type because it can exceed the bounds, long should be used
        CALL AddToSaveList(SaveName,Val,.FALSE.,ParOper)

      CASE ('cpu time')
        Val = CPUTime()
        SaveName = 'value: cpu time (s)'
        CALL AddToSaveList(SaveName,Val,.FALSE.,ParOper)

      CASE ('wall time')
        Val = RealTime()
        SaveName = 'value: real time (s)'
        CALL AddToSaveList(SaveName,Val,.FALSE.,ParOper)

      CASE ('cpu memory')
        Val = CPUMemory()
        SaveName = 'value: maximum memory usage (kb)'
        CALL AddToSaveList(SaveName,Val,.FALSE.,ParOper)

      CASE ('nodes')
        Val = 1.0_dp * Solver % Mesh % NumberOfNodes
        SaveName = TRIM(Oper)//': '//TRIM(VariableName)
        CALL AddToSaveList(SaveName,Val,.TRUE.,ParOper)

      CASE ('elements')
        Val = 1.0_dp * Solver % Mesh % NumberOfBulkElements
        SaveName = TRIM(Oper)//': '//TRIM(VariableName)
        CALL AddToSaveList(SaveName,Val,.TRUE.,ParOper)

      CASE ('bounding box')
        Val = MINVAL( Solver % Mesh % Nodes % x )
        CALL AddToSaveList(TRIM(Oper)//' min x',Val,ParallelOperator=MinOper)
        Val = MAXVAL( Solver % Mesh % Nodes % x )
        CALL AddToSaveList(TRIM(Oper)//' max x',Val,ParallelOperator=MaxOper)
        Val = MINVAL( Solver % Mesh % Nodes % y )
        CALL AddToSaveList(TRIM(Oper)//' min y',Val,ParallelOperator=MinOper)
        Val = MAXVAL( Solver % Mesh % Nodes % y )
        CALL AddToSaveList(TRIM(Oper)//' max y',Val,ParallelOperator=MaxOper)
        IF( Solver % Mesh % MeshDim > 2 ) THEN
          Val = MINVAL( Solver % Mesh % Nodes % z )
          CALL AddToSaveList(TRIM(Oper)//' min z',Val,ParallelOperator=MinOper)
          Val = MAXVAL( Solver % Mesh % Nodes % z )
          CALL AddToSaveList(TRIM(Oper)//' max z',Val,ParallelOperator=MaxOper)
        END IF

      ! Operators that require a variable (except for 'area' and 'volume')
      !-----------------------------------------------------------------
      CASE ('norm')
        Val = Var % Norm
        CALL AddToSaveList(SaveName,Val,.FALSE.,ParOper)

      CASE ('nonlin change')
        Val = Var % NonlinChange
        CALL AddToSaveList(SaveName,Val,.FALSE.,ParOper)

      CASE ('steady state change')
        Val = Var % SteadyChange
        CALL AddToSaveList(SaveName,Val,.FALSE.,ParOper)

      CASE ('nonlin iter')
        Val = Var % NonlinIter
        CALL AddToSaveList(SaveName,Val,.TRUE.,ParOper)

      CASE ('nonlin converged')
        Val = 1.0_dp * Var % NonlinConverged
        CALL AddToSaveList(SaveName,Val,.TRUE.,ParOper)

      CASE ('steady converged')
        Val = 1.0_dp * Var % SteadyConverged
        CALL AddToSaveList(SaveName,Val,.TRUE.,ParOper)

      CASE ('dofs')
        Val = 1.0_dp * SIZE(Var % Values)
        CALL AddToSaveList(SaveName,Val,.TRUE.,ParOper)

      CASE ('nans')  ! number of NaN:s in vector
        GotIt = .FALSE.
        j = 0
        DO i=1,SIZE(Var % Values)
          IF( Var % Values(i) /= Var % Values(i) ) THEN
            j = j + 1
          END IF
        END DO
        Val = 1.0_dp * j
        CALL AddToSaveList(SaveName,Val,.TRUE.,ParOper)

      CASE ('sum','sum abs','mean abs','max','max abs','min','min abs',&
          'mean','variance','range','sum square','mean square','rms')
        IF( MaskOper ) CALL CreateNodeMask()
        IF( GotNodalOper ) THEN
          Val = VectorStatistics(Var,Oper,NodalOper)
        ELSE
          Val = VectorStatistics(Var,Oper)
        END IF
        CALL AddToSaveList(SaveName,Val,.FALSE.,ParOper)

      CASE ('deviation')
        IF( MaskOper ) CALL CreateNodeMask()
        Val = VectorMeanDeviation(Var,Oper)
        CALL AddToSaveList(SaveName, Val,.FALSE.,ParOper)

      CASE ('int','int mean','int square','int square mean','int rms','int abs','int abs mean',&
          'int variance','volume','potential energy','diffusive energy','convective energy')

        IF( MaskOper ) CALL CreateNodeMask()
        CALL UseSolverOfVariable(Var)
        Val = BulkIntegrals(Var, Oper, GotCoeff, CoefficientName)
        CALL RestoreSolver()
        IF(GotCoeff) THEN
          SaveName = TRIM(SaveName)//' with '//TRIM(CoefficientName)
        END IF
        CALL AddToSaveList(SaveName, Val,.FALSE.,ParOper)

      CASE('boundary sum','boundary dofs','boundary max','boundary max abs','boundary min',&
          'boundary min abs','boundary mean')

        IF( .NOT. ANY( ActiveBC ) ) THEN
          CALL Error(Caller,'No flag > '//TRIM(MaskName)// &
              ' < active for operator: '// TRIM(Oper))
          CYCLE
        END IF

        ! Statistical operators do not really like being split among bundaries.
        ! So if you want split the results use different mask names.
        BoundaryHits = 0
        BoundaryFluxes = 0.0_dp

        CALL BoundaryStatistics(Var, Oper, GotCoeff, &
            CoefficientName, BoundaryFluxes, BoundaryHits)

        IF( TRIM(Oper) == 'boundary mean' ) THEN
          IF( ParallelReduce ) THEN
            BoundaryFluxes(1) = ParallelReduction(BoundaryFluxes(1))
            BoundaryHits(1) = ParallelReduction(BoundaryHits(1))
          END IF
          IF( BoundaryHits(1) > 0 ) BoundaryFluxes(1) = BoundaryFluxes(1) / BoundaryHits(1)
        END IF
        WRITE (Name,'(A,A,A,A,I0)') TRIM(Oper),': ',TRIM(VariableName),' over bc '//TRIM(MaskName)
        CALL AddToSaveList( TRIM(Name), BoundaryFluxes(1),.FALSE.,ParOper)

      CASE ('boundary int','boundary int mean','area','diffusive flux','convective flux')

        IF( .NOT. ANY( ActiveBC ) ) THEN
          ! The integrals over the polylines do not need any boundary
          IF( NoLines == 0 ) CALL Fatal(Caller,'No flag > '//TRIM(MaskName)// &
              '< active for operator: '// TRIM(Oper))
        ELSE
          BoundaryHits = 0
          BoundaryFluxes = 0.0_dp
          BoundaryAreas = 0.0_dp
          IF( SaveFluxRange ) THEN
            Minimum = HUGE(Minimum)
            Maximum = -HUGE(Maximum)
          END IF

          CALL UseSolverOfVariable(Var)
          CALL BoundaryIntegrals(Var, Oper, GotCoeff, CoefficientName,&
              BoundaryFluxes,BoundaryAreas,BoundaryHits)
          CALL RestoreSolver()

          DO j=1,Model % NumberOfBCs
            IF( ActiveBC(j) ) THEN
              IF( TRIM(Oper) == 'boundary int mean' ) THEN
                IF( ParallelReduce ) THEN
                  BoundaryFluxes(j) = ParallelReduction(BoundaryFluxes(j))
                  BoundaryAreas(j) = ParallelReduction(BoundaryAreas(j))
                END IF
                IF( BoundaryAreas(j) > 0.0 ) BoundaryFluxes(j) = BoundaryFluxes(j) / BoundaryAreas(j)
              END IF
              WRITE (Name,'(A,A,A,A,I0)') TRIM(Oper),': ',TRIM(VariableName),' over bc ',j
              CALL AddToSaveList( TRIM(Name), BoundaryFluxes(j),.FALSE.,ParOper)
            END IF
          END DO

          IF( SaveFluxRange ) THEN
            IF(TRIM(Oper) == 'diffusive flux' .OR. TRIM(Oper) == 'convective flux') THEN
              ParOper = 'min'
              WRITE (Name,'(A,A,A,A)') 'min ',TRIM(Oper),': ',TRIM(VariableName)
              CALL AddToSaveList( TRIM(Name), Minimum,.FALSE.,ParOper)

              ParOper = 'max'
              WRITE (Name,'(A,A,A,A)') 'max ',TRIM(Oper),': ',TRIM(VariableName)
              CALL AddToSaveList( TRIM(Name), Maximum,.FALSE.,ParOper)
            END IF
          END IF
        END IF


        IF(NoLines > 0) THEN
          BoundaryHits = 0
          BoundaryFluxes = 0.0_dp
          BoundaryAreas = 0.0_dp

          CALL UseSolverOfVariable(Var)
          CALL PolylineIntegrals(Var, Oper, GotCoeff, CoefficientName,&
              BoundaryFluxes,BoundaryAreas, BoundaryHits)
          CALL RestoreSolver()

          DO j=1,NoLines
            IF( TRIM(Oper) == 'boundary int mean' ) THEN
              IF( ParallelReduce ) THEN
                BoundaryFluxes(j) = ParallelReduction(BoundaryFluxes(j))
                BoundaryAreas(j) = ParallelReduction(BoundaryAreas(j))
              END IF
              IF( BoundaryAreas(j) > 0.0 ) BoundaryFluxes(j) = BoundaryFluxes(j) / BoundaryAreas(j)
            END IF
            WRITE (Name,'(A,A,A,A,I0)') TRIM(Oper),': ',TRIM(VariableName),' over polyline ',j
            CALL AddToSaveList( TRIM(Name), BoundaryFluxes(j),.FALSE.,ParOper)
          END DO
        END IF

      CASE DEFAULT

        WRITE (Message,'(A,A)') 'Unknown operator: ',TRIM(Oper)
        CALL WARN(Caller,Message)

      END SELECT

    END IF
  END DO

  IF( NoVar > 0 ) THEN
    WRITE (Message,'(A,I0,A)') 'Performed ',NoVar-1,' reduction operations'
    CALL Info(Caller,Message,Level=7)
  END IF


  !------------------------------------------------------------------------------
  !   Add eigenvalues on the list if told to
  !------------------------------------------------------------------------------

  SaveEigenValue = ListGetLogical( Params, 'Save Eigenvalues', GotIt )
  IF(.NOT. GotIt) &
      SaveEigenValue = ListGetLogical( Params, 'Save Eigen values', GotIt )

  SaveEigenFreq = ListGetLogical( Params, 'Save Eigenfrequencies', GotIt )
  IF(.NOT. GotIt) &
      SaveEigenFreq = ListGetLogical( Params, 'Save Eigen Frequencies', GotIt )

  IF ( SaveEigenValue .OR. SaveEigenFreq ) THEN
    ComplexEigenValues = ListGetLogical(Params,'Complex Eigen Values',GotIt)
    IF(.NOT. GotIt) &
        ComplexEigenValues = ListGetLogical(Params,'Complex EigenValues',GotIt)

    l = 0
    DO i = 1, Model % NumberOfSolvers

      ! When we have strong coupling then two solvers will have exactly same eigenvalues.
      ! Let's skip the one which is passive.
      IF( ListGetLogical( Model % Solvers(i) % Values,'Linear System Solver Disabled',GotIt ) ) CYCLE

      IF ( Model % Solvers(i) % NOFEigenValues > 0 ) THEN

        ! In parallel the eigen solver may not have been active in all partitions
        ! (e.g. when it is solved over a subset of the mesh). The eigenvalues are then
        ! left zero in such partitions, so take them from those which were active.
        ! Otherwise the values (and the norm) would depend on the partition.
        ! The solver's matrix cannot tell the active partitions since it may have
        ! been freed already (e.g. by EMPort), so check for nonzero eigenvalues.
        EigenActive = .FALSE.
        nEigenActive = 1
        IF( ParEnv % PEs > 1 ) THEN
          EigenActive = ANY( ABS( Model % Solvers(i) % Variable % EigenValues( &
              1:Model % Solvers(i) % NOFEigenValues ) ) > 0.0_dp )
          nEigenActive = 0
          IF( EigenActive ) nEigenActive = 1
          nEigenActive = ParallelReduction( nEigenActive )
        END IF

        DO k = 1, Model % Solvers(i) % NOFEigenValues

          EigVal = Model % Solvers(i) % Variable % EigenValues(k)
          IF( ParEnv % PEs > 1 .AND. nEigenActive > 0 ) THEN
            IF( .NOT. EigenActive ) EigVal = CMPLX( 0.0_dp, 0.0_dp, KIND=dp )
            EigVal = ParallelReduction( EigVal ) / nEigenActive
          END IF

          Val = REAL( EigVal )
          l = l + 1

          IF ( SaveEigenValue ) THEN
            WRITE( Name, '("eigen: Re value ", I0)' ) k
            CALL AddToSaveList(TRIM(Name), Val)
            IF( ComplexEigenValues ) THEN
              Val2 = AIMAG( EigVal )
              WRITE( Name, '("eigen: Im value ", I0)' ) k
              CALL AddToSaveList(TRIM(Name), Val2)
            END IF
          END IF

          IF ( SaveEigenFreq ) THEN
            WRITE( Name, '("eigen: frequency ", I0, " [Hz]")' ) k
            IF ( Val >= 0.0 ) THEN
              Val = SQRT(Val) / (2*PI)
            ELSE
              ! If the eigenvalue is negative take take take a square root of its absolute value and
              ! return a negative frequency.
              Val = -SQRT(-Val) / (2*PI)
            END IF
            CALL AddToSaveList(TRIM(Name), Val)
          END IF

        END DO
      END IF
    END DO
    WRITE (Message,'(A,I0,A)') 'Found ',l,' Eigenvalues'
    CALL Info(Caller,Message)
  END IF

  !------------------------------------------------------------------------------
  ! Get the info at given node points
  !------------------------------------------------------------------------------
  DO k=1,NoPoints+NoCoordinates

    IF(k <= NoPoints) THEN
      l = PointIndex(k)
    ELSE
      l = SaveIndex(k-NoPoints)
    END IF

    lpar = ParallelReduction(l, 2 )
    IF( lpar == 0 ) CYCLE

    Var => Model % Variables

    DO WHILE( ASSOCIATED( Var ) )

      ! Only nodal variables have a value at a node: the others (on edges, faces,
      ! integration points or elements, such as the state of a UMAT) are not
      ! indexed by the node number, and reading them so went out of bounds.
      IF ( .NOT. Var % Output .OR. SIZE(Var % Values) == Var % DOFs .OR. &
          .NOT. ( Var % TYPE == Variable_on_nodes .OR. &
          Var % TYPE == Variable_on_nodes_on_elements ) ) THEN

        CONTINUE

      ELSE IF (ASSOCIATED (Var % EigenVectors)) THEN

        NoEigenValues = SIZE(Var % EigenValues)
        EigenDofs = SIZE( Var % EigenVectors(1,:) ) / SIZE( Var % Perm )

        IF(EigenDofs == Var % DOFs) THEN
          DO j=1,NoEigenValues
            DO i=1,Var % DOFs
              Ind = 0
              IF( l>0 ) Ind = Var % Perm(l)

              NoVals = 0
              IF( Ind > 0 ) THEN
                Vals(1) = REAL( Var % EigenVectors(j, Var%Dofs*(Ind-1)+i) )
                NoVals = 1
                IF(ComplexEigenVectors) THEN
                  Vals(2) = AIMAG( Var % EigenVectors(j, Var%Dofs*(Ind-1)+i) )
                  NoVals = 2
                END IF
              END IF

              NoVals = ParallelReduction(NoVals)
              IF( NoVals > 0 ) THEN
                IF(Var % DOFs == 1) THEN
                  WRITE(Name,'("value: Re Eigen ",I0," ",A," at node ",I0)') j,TRIM(Var % Name),lpar
                ELSE
                  WRITE(Name,'("value: Re Eigen ",I0," ",A,I2," at node ",I0)') j,TRIM(Var % Name),i,lpar
                END IF
                CALL AddToSaveList( TRIM(Name), Vals(1))
                IF(ComplexEigenVectors) THEN
                  IF(Var % DOFs == 1) THEN
                    WRITE(Name,'("value: Im Eigen ",I0," ",A," at node ",I0)') j,TRIM(Var % Name),lpar
                  ELSE
                    WRITE(Name,'("value: Im Eigen ",I0," ",A,I2," at node ",I0)') j,TRIM(Var % Name),i,lpar
                  END IF
                  CALL AddToSaveList( TRIM(Name), Vals(2))
                END IF
              END IF
            END DO
          END DO
        END IF

      ELSE IF( Var % Dofs == 1) THEN
        ! The variables exist always also as scalars, therefore omit vectors.
        Ind = l
        NoVals = 0
        IF(l>0) THEN
          IF(ASSOCIATED(Var % Perm)) THEN
            IF( Var % TYPE == variable_on_nodes_on_elements ) THEN
              Ind = Var % Perm(DGIndex(k))
            ELSE
              IF(ASSOCIATED(Var % Perm)) Ind = Var % Perm(l)
            END IF
          END IF
          val = 0.0_dp
          IF(Ind > 0) THEN
            val = Var % Values(Ind)
            NoVals = 1
          END IF
        ELSE
          val = -HUGE(val)
        END IF

        NoVals = ParallelReduction(NoVals,2)
        IF(NoVals > 0) THEN
          val = ParallelReduction(val,2)
          WRITE(Name,'("value: ",A," at node ",I0)') TRIM( Var % Name ), lpar
          CALL AddToSaveList( TRIM(Name), val)
        END IF
      END IF

      Var => Var % Next
    END DO
  END DO

  IF( NoPoints + NoCoordinates > 0 ) THEN
    WRITE (Message,'(A,I0,A)') 'Tabulated all field values at ',NoPoints+NoCoordinates,' points'
    CALL Info(Caller,Message)
  END IF

  !------------------------------------------------------------------------------
  ! Get the info at exact coordinates within elements
  !------------------------------------------------------------------------------

  !------------------------------------------------------------------------------
  ! For parallel cases set the default to -HUGE and take the max of the values
  ParOper = 'max'

  DO k=1,NoElements
    l = SaveIndex(k)

    ! In parallel only one partition should have found the element.
    lpar = l
    IF( l > 0 ) THEN
      Element => Mesh % Elements(l)
      IF( IsParallel ) lpar = Element % GElementIndex
    END IF

    lpar = ParallelReduction(lpar, 2 )
    IF( lpar == 0 ) CYCLE

    ! Only try to find the data in the active element/partition.
    IF( l > 0 ) THEN
      n = Element % TYPE % NumberOfNodes

      NodeIndexes => Element % NodeIndexes

      Coords(1:NoDims) = PointCoordinates(k,1:NoDims)
      IF(NoDims < 3 ) Coords(NoDims+1:3) = 0.0_dp

      CALL CopyElementNodesFromMesh(ElementNodes, Mesh, n, NodeIndexes)

      Hit = PointInElement( Element, ElementNodes, &
          Coords, LocalCoords, GlobalEps = 1.0_dp, LocalEps=0.1_dp )

      ElementValues(1:n) = 0.0d0
      CoordinateBasis = 0.0_dp
      DO q=1,N
        ElementValues(q) = 1.0d0
        CoordinateBasis(q) = InterpolateInElement( Element, ElementValues, &
            LocalCoords(1), LocalCoords(2), LocalCoords(3) )
        ElementValues(q) = 0.0d0
      END DO
    END IF


    GotEigen = .FALSE.
    GotEdge  = .FALSE.

    Var => Model % Variables
    DO WHILE( ASSOCIATED( Var ) )

      IF ( .NOT. Var % Output .OR. SIZE(Var % Values) == Var % DOFs) THEN
        CONTINUE
      ELSE IF( Var % Dofs == 1 ) THEN
        NoVals = 0

        ! The active partition knows the number of variables.
        IF(l>0) THEN
          CALL EvaluateVariableAtGivenPoint(NoVals,Vals,Mesh,Var,Element=Element,&
              LocalCoord=LocalCoords, GotEigen=GotEigen, GotEdge=GotEdge)
        END IF
        NoVals = ParallelReduction(NoVals,2)

        DO i = 1, NoVals
          IF(l>0) THEN
            val = Vals(i)
          ELSE
            val = -HUGE(val)
          END IF
          val = ParallelReduction(val,2)

          IF( GotEigen ) THEN
            Name = "value: Eigen "//TRIM(I2S(i))//" "//TRIM(Var % Name)
          ELSE IF( GotEdge ) THEN
            IF( i <= 3 ) THEN
              Name = "value: "//TRIM(Var % Name)//' {e} '//TRIM(I2S(i))
            ELSE IF(i == 4 ) THEN
              Name = "value: "//TRIM(Var % Name)//' nodal'
            END IF
          ELSE
            IF( NoVals == 1 ) THEN
              Name = "value: "//TRIM(Var % Name)
            ELSE
              Name = "value: "//TRIM(Var % Name)
            END IF
          END IF
          Name = TRIM(Name)//' in element '//TRIM(I2S(lpar))
          CALL AddToSaveList(TRIM(Name), val,.FALSE.,ParOper)
        END DO
      END IF

      Var => Var % Next
    END DO
  END DO

  IF( NoElements > 0 ) THEN
    WRITE (Message,'(A,I0,A)') 'Tabulated points within ',NoElements,' elements'
    CALL Info(Caller,Message)
  END IF

  !------------------------------------------------------------------------------
  ! Update time elapsed from start if requested
  !------------------------------------------------------------------------------
  IF( ListGetLogical( Model % Simulation,'Simulation Timing',GotIt ) ) THEN
    CALL Info(Caller,'Adding information on simulation timing',Level=10)
    CT = CPUTime() - ListGetConstReal( Model % Simulation,'cputime0',GotIt)
    RT = RealTime() - ListGetConstReal( Model % Simulation,'realtime0',GotIt)
    CALL AddToSaveList('simulation: cpu time (s)',CT )
    CALL AddToSaveList('simulation: real time (s)',RT )
  END IF

  !------------------------------------------------------------------------------
  ! Read the scalars defined in other modules
  !------------------------------------------------------------------------------
  CALL AddResultScalars( l )
  IF(l > 0 ) THEN
    WRITE (Message,'(A,I0,A)') 'Found ',l,' result scalars in simulation section'
    CALL Info(Caller,Message,Level=7)
  END IF

  !------------------------------------------------------------------------------
  !   Add free form expressions with GetCReal
  !------------------------------------------------------------------------------
  NoVar = 0
  GotVar = .TRUE.
  DO WHILE( GotVar )
    NoVar = NoVar + 1
    WRITE (Name,'(A,I0)') 'Expression ',NoVar
    Val = ListGetCReal( Params, TRIM(Name), GotVar )
    IF( GotVar ) CALL AddToSaveList(TRIM(Name),Val)
  END DO

  !------------------------------------------------------------------------------
  ! Add results in Components
  !------------------------------------------------------------------------------
  DoIt = ListGetLogical( Params,'Save Component Results',GotIt )
  IF(.NOT. GotIt) DoIt = (Model % NumberOfComponents > 0)
  IF(DoIt) THEN
    CALL Info(Caller,'Saving results from component - if any',Level=10)
    l = 0
    DO i = 1, Model % NumberOfComponents
      Lst => ListHead( Model % Components(i) % Values )
      DO WHILE( ASSOCIATED( Lst ) )
        IF ( Lst % Name(1:4) == TRIM(ResultPrefix) ) THEN
          IF ( ASSOCIATED(Lst % Fvalues) ) THEN
            CALL AddToSaveList('component '//I2S(i)//': '//TRIM(Lst % Name), Lst % Fvalues(1,1,1))
            l = l + 1
           END IF
        END IF
        Lst => Lst % Next
      END DO
    END DO
    IF(l > 0 ) THEN
      WRITE (Message,'(A,I0,A)') 'Found ',l,' result scalars in components section'
      CALL Info(Caller,Message,Level=7)
    END IF
  END IF


  !------------------------------------------------------------------------------
  ! If there are no values
  !------------------------------------------------------------------------------
  IF( NoValues == 0 ) THEN
    CALL Warn(Caller,'Found no values to save')
    ! Other partitions may have values (e.g. "res:" keywords of a solver
    ! active only there) and wait in the final sync below: join it.
    n = 1
    n = ParallelReduction(n)
    IF( PrevComm > 0 ) ParEnv % ActiveComm = PrevComm
    RETURN
  ELSE
    CALL Info(Caller,'Found '//I2S(NoValues)//' values to save in total',Level=6)
  END IF



  !------------------------------------------------------------------------------
  ! Finally save all the scalars into a file
  !------------------------------------------------------------------------------
  IF( SaveToFile ) THEN

    LineInd = ListGetInteger( Params,'Line Marker',GotIt)
    PrevNoValues = ListGetInteger( Params,'Save Scalars Dofs',GotIt)

    IF(WriteCore .AND. ( NoValues /= PrevNoValues .OR. RunInd /= PrevRunInd ) ) THEN
      CALL ListAddInteger( Params,'Save Scalars Dofs',NoValues )

      WRITE( Message, '(A)' ) 'Saving names of values to file: '//TRIM(ScalarNamesFile)
      CALL Info( Caller, Message, Level=4 )

      IF( Solver % TimesVisited > 0 .AND. NoValues /= PrevNoValues ) THEN
        WRITE ( Message,'(A,I0,A,I0)') 'Number of scalar values differ from previous time: ',&
            NoValues,' vs. ',PrevNoValues
        CALL Warn(Caller,Message)
      END IF

      IF(ParallelWrite) CALL Info(Caller,'Parallel data is written into separate files',Level=6)
      IF(ParallelReduce) CALL Info(Caller,'Parallel data is reduced into one file',Level=6)
      IF(FileAppend) CALL Info(Caller,'Data is appended to existing file',Level=6)

      OPEN(NEWUNIT=NamesUnit, FILE=ScalarNamesFile,IOSTAT=istat)
      IF(istat /= 0) THEN
        CALL Fatal(Caller,'Could not open fie for saving: '//TRIM(ScalarNamesFile))
      END IF

      Message = ListGetString(Model % Simulation,'Comment',GotIt)
      IF( GotIt ) THEN
        WRITE(NamesUnit,'(A)') TRIM(Message)
      END IF

      Message = ListGetString(Params,'Comment',GotIt)
      IF( GotIt ) THEN
        WRITE(NamesUnit,'(A)') TRIM(Message)
      END IF

      WRITE(NamesUnit,'(A,A)') 'Metadata for SaveScalars file: ',TRIM(ScalarsFile)

      DateStr = GetVersion()
      WRITE( NamesUnit,'(A)') 'Elmer version: '//TRIM(DateStr)

      DateStr = GetRevision( GotIt )
      IF( GotIt ) THEN
        WRITE( NamesUnit,'(A)') 'Elmer revision: '//TRIM(DateStr)
      END IF

      DateStr = GetCompilationDate( GotIt )
      IF( GotIt ) THEN
        WRITE( NamesUnit,'(A)') 'Elmer compilation date: '//TRIM(DateStr)
      END IF

      DateStr = GetSifName( GotIt )
      IF( GotIt ) THEN
        WRITE( NamesUnit,'(A)') 'Solver input file: '//TRIM(DateStr)
      END IF

      DateStr = FormatDate()
      WRITE( NamesUnit,'(A)') 'File started at: '//TRIM(DateStr)

      WRITE(NamesUnit,'(A)') ' '
      WRITE(NamesUnit,'(A)') 'Variables in columns of matrix: '
      IF( LineInd /= 0 ) THEN
        i = 1
        WRITE(NamesUnit,'(I4,": ",A)') 1,'Line Marker'
      ELSE
        i = 0
      END IF
      DO No=1,NoValues
        WRITE(NamesUnit,'(I4,": ",A)') No+i,TRIM(ValueNames(No))
      END DO
      CLOSE(NamesUnit)
    END IF

    !------------------------------------------------------------------------------
    ! In parallel case save the data in different files
    !------------------------------------------------------------------------------

    WRITE( Message,'(A)' ) 'Saving values to file: '// TRIM(ScalarsFile)
    CALL Info( Caller, Message, Level=4 )

    IF ( ParallelWrite ) THEN
      IF(WriteCore) WRITE( ScalarParFile, '(A,i0)' ) TRIM(ScalarsFile)//'.', ParEnv % MyPe
      IF( Solver % TimesVisited > 0 .OR. FileAppend) THEN
        OPEN(NEWUNIT=ScalarsUnit, FILE=ScalarParFile,POSITION='APPEND',IOStat=istat)
      ELSE
        OPEN(NEWUNIT=ScalarsUnit, FILE=ScalarParFile,IOSTAT=istat)
      END IF
    ELSE IF( WriteCore ) THEN
      IF( Solver % TimesVisited > 0 .OR. FileAppend) THEN
        OPEN(NEWUNIT=ScalarsUnit, FILE=ScalarsFile,POSITION='APPEND',IOStat=istat)
      ELSE
        OPEN(NEWUNIT=ScalarsUnit, FILE=ScalarsFile,IOStat=istat)
      END IF
    END IF
    IF( istat /= 0) THEN
      CALL Fatal(Caller,'Could not open file for saving: '//TRIM(ScalarsFile))
    END IF


    IF( WriteCore ) THEN
      ! If there are multiple lines it may be a good idea to mark each by an index
      IF( LineInd /= 0) THEN
        WRITE (ScalarsUnit,'(I10)',advance='no') LineInd
      END IF
      DO No=1,NoValues-1
        IF( ValuesInteger(No) ) THEN
          IntVal = NINT( Values(No) )
          WRITE (ScalarsUnit,'(I10)',advance='no') IntVal
        ELSE
          WRITE (ScalarsUnit,'(ES22.12E3)',advance='no') Values(No)
        END IF
      END DO
      IF( ValuesInteger(NoValues) ) THEN
        IntVal = NINT( Values(No) )
        WRITE (ScalarsUnit,'(I10)') IntVal
      ELSE
        WRITE (ScalarsUnit,'(ES22.12E3)') Values(NoValues)
      END IF
      CLOSE(ScalarsUnit)

      !------------------------------------------------------------------------------
      ! Save comments by line in a metadata file
      !------------------------------------------------------------------------------
      IF( Solver % TimesVisited == 0 .AND. FileAppend .AND. LineInd /= 0 ) THEN
        Message = ListGetString(Params,'Comment',GotIt)
        Name = TRIM(ScalarsFile) // '.' // TRIM("marker")
        IF( GotIt ) THEN
          OPEN(NEWUNIT=ScalarsUnit, FILE=Name,POSITION='APPEND',IOstat=istat)
          WRITE(ScalarsUnit,'(I6,A,A)') LineInd,': ',TRIM(Message)
          CLOSE(ScalarsUnit)
        END IF
      END IF

      !------------------------------------------------------------------------------
      ! Save data in CVS format for, e.g. Livegraph
      !------------------------------------------------------------------------------

      IF(SaveCVS .AND. WriteCore ) THEN
        ! Save data as comma-separated-values (cvs-file)
        IF( Solver % TimesVisited > 0 .OR. FileAppend) THEN
          OPEN(NEWUNIT=ScalarsUnit, FILE=TRIM(ScalarsFile)//'.csv',POSITION='APPEND')
        ELSE
          OPEN(NEWUNIT=ScalarsUnit, FILE=TRIM(ScalarsFile)//'.csv')
          DO No=1,NoValues-1
            WRITE (ScalarsUnit,'(A)',advance='no') TRIM(ValueNames(No))//","
          END DO
          WRITE (ScalarsUnit,'(A)') TRIM(ValueNames(NoValues))
        END IF

        DO No=1,NoValues-1
          WRITE (ScalarsUnit,'(ES22.12E3,A)',advance='no') Values(No),","
        END DO
        WRITE (ScalarsUnit,'(ES22.12E3)') Values(NoValues)
        CLOSE(ScalarsUnit)
      END IF

      IF(SaveJson .AND. WriteCore ) THEN
        CALL Info(Caller,'Saving data in jason format o file: '&
            //TRIM(ScalarsFile)//'.json',Level=6)

        IF(ParallelWrite) CALL Warn(Caller,'Use "Parallel Reduce=True" with JSON format!')
        IF(FileAppend) CALL Info(Caller,'Data is appended to existing file',Level=6)

        ! Save data in JSON format
        StartNewFile = ( Solver % TimesVisited == 0 .AND. .NOT. FileAppend)

        IF( StartNewFile ) THEN
          OPEN(NEWUNIT=ScalarsUnit, ACCESS='stream',FORM='formatted',&
              FILE=TRIM(ScalarsFile)//'.json')

          WRITE( ScalarsUnit, '(A)' ) '{'

          DateStr = GetVersion()
          WRITE( ScalarsUnit,'(A)') '  "elmerver": "'//TRIM(DateStr)//'",'

          DateStr = GetRevision( GotIt )
          IF( GotIt ) THEN
            WRITE( ScalarsUnit,'(A)') '  "elmerrev": "'//TRIM(DateStr)//'",'
          END IF

          DateStr = GetCompilationDate( GotIt )
          IF( GotIt ) THEN
            WRITE( ScalarsUnit,'(A)') '  "elmercompiled": "'//TRIM(DateStr)//'",'
          END IF

          DateStr = GetSifName( GotIt )
          IF( GotIt ) THEN
            WRITE( ScalarsUnit,'(A)') '  "siffile": "'//TRIM(DateStr)//'",'
          END IF

          DateStr = FormatDate()
          WRITE( ScalarsUnit,'(A)') '  "starttime": "'//TRIM(DateStr)//'",'

          WRITE( ScalarsUnit,'(A)') '  "columns": '//I2S(NoValues)//','

          WRITE( ScalarsUnit, '(A)',ADVANCE='no' ) '  "names":['

          DO No=1,NoValues
            WRITE(ScalarsUnit,'(A)',ADVANCE='no') '"'//TRIM(ValueNames(No))//'"'
            IF(No<NoValues) WRITE(ScalarsUnit,'(A)',ADVANCE='no') ','
          END DO
          WRITE( ScalarsUnit, '(A)' ) '],'
          WRITE( ScalarsUnit, '(A)' ) '  "values":'
          WRITE( ScalarsUnit, '(A)' ) '  ['
          WRITE( ScalarsUnit, '(A)', ADVANCE='no' ) '    ['
        ELSE
          OPEN(NEWUNIT=ScalarsUnit, ACCESS='stream',FORM='formatted',&
              STATUS='old', POSITION='append',&
              FILE=TRIM(ScalarsFile)//'.json')

          ! Jump to the start position from previous visit
          WRITE( ScalarsUnit,'(A)', POS=jsonpos, ADVANCE='no' ) '   ,['
        END IF

        DO No=1,NoValues-1
          WRITE (ScalarsUnit,'(ES22.12E3,A)',advance='no') Values(No),","
        END DO
        WRITE (ScalarsUnit,'(ES22.12E3,A)') Values(No),"]"

        ! Mark the start position for next visit
        INQUIRE(ScalarsUnit,POS=jsonpos)

        WRITE( ScalarsUnit, '(A)' ) '  ]'
        WRITE( ScalarsUnit, '(A)' ) '}'

        CLOSE(ScalarsUnit)
      END IF


    END IF
  END IF ! of SaveFile

  !------------------------------------------------------------------------------
  ! Echo values if requested, this is the default if no output to file
  !------------------------------------------------------------------------------
  IF( EchoValues ) THEN
    CALL Info( Caller,'Showing computed results:')
    DO No=1,NoValues
      WRITE(Message,'(I4,": ",A,ES22.12E3)') No,TRIM(ValueNames(No)),Values(No)
      CALL Info(Caller,Message)
    END DO
  END IF

  !------------------------------------------------------------------------------
  ! Add data to the Simulation block for possible future use
  !------------------------------------------------------------------------------
  ! Result scalars received from other partitions are not stored: they
  ! belong to the solvers of those partitions.
  DO No=1,NoValues
    IF( nImported > 0 ) THEN
      IF( ANY( ImportedNames(1:nImported) == ValueNames(No) ) ) CYCLE
    END IF
    CALL ListAddConstReal(Model % Simulation,TRIM(ValueNames(No)),Values(No))
  END DO

  !------------------------------------------------------------------------------
  ! For consistency checks one may print out a value imitating ComputeChange
  !------------------------------------------------------------------------------
  CALL SetPseudoNorm()

  !------------------------------------------------------------------------------
  ! One may also export desired data as a cost function for FindOptimum solver
  !------------------------------------------------------------------------------
  CostInd = ListGetInteger( Params,'Cost Function Index',GotIt)
  IF( CostInd > 0 .AND. CostInd <= NoValues ) THEN
    CALL ListAddConstReal( Model % Simulation,'Cost Function',Values(CostInd) )
  END IF


  IF( ParEnv % MyPe == 0 ) THEN
    IF( ListGetLogical( Params,'Mark Failed Strategy',GotIt) ) THEN
      LineInd = ListGetInteger( Params,'Line Marker',GotIt)
      IF(.NOT. GotIt) THEN
        CALL Fatal(Caller,'Failed strategy marked requires > Line Marker <')
      END IF

      CALL Info(Caller,'Saving True marker at end')
      Name = 'FINISHED_MARKER_'//I2S(LineInd)
      i = 1
      OPEN(NEWUNIT=MarkerUnit,FILE=Name,STATUS='Unknown')
      WRITE(MarkerUnit,'(I0)') i
      CLOSE(MarkerUnit)
    END IF
  END IF

  n = 1
  n = ParallelReduction(n)

  PrevRunInd = RunInd

  IF( PrevComm > 0 ) ParEnv % ActiveComm = PrevComm


  CALL Info(Caller, '-----------------------------------------', Level=7 )


!------------------------------------------------------------------------------

CONTAINS


!------------------------------------------------------------------------------
!> Add the result scalars ("res:" keywords of the Simulation section) to the
!> list of saved values. Without "Parallel Reduce" each partition saves its
!> own scalars only. With it the saved scalars are global, but a solver may
!> have been run only on some partitions and only those have its result
!> scalars. Hence the union of the scalars over the partitions is saved, in the
!> same order everywhere (so that parallel operators and indexes match). A
!> partition uses its own value if it has one, otherwise the value of the
!> lowest partition having it. The values received are only saved, not added
!> to the Simulation section.
!------------------------------------------------------------------------------
  SUBROUTINE AddResultScalars( nres )
    INTEGER :: nres
!------------------------------------------------------------------------------
    CHARACTER(LEN=MAX_NAME_LEN), ALLOCATABLE :: LocNames(:), AllNames(:), ResNames(:)
    REAL(KIND=dp), ALLOCATABLE :: LocVals(:), AllVals(:), ResVals(:)
    LOGICAL, ALLOCATABLE :: ResImported(:)
    INTEGER, ALLOCATABLE :: Counts(:), Displs(:)
    INTEGER :: nloc, nall, j, k, m, ip, comm, csize, PrevNo

    ! Local result scalars
    nloc = 0
    DO k=1,2
      Lst => ListHead(Model % Simulation)
      nloc = 0
      DO WHILE( ASSOCIATED( Lst ) )
        IF ( Lst % Name(1:4) == TRIM(ResultPrefix) ) THEN
          IF ( ASSOCIATED(Lst % Fvalues) ) THEN
            nloc = nloc + 1
            IF( k == 2 ) THEN
              LocNames(nloc) = Lst % Name
              LocVals(nloc) = Lst % Fvalues(1,1,1)
            END IF
          END IF
        END IF
        Lst => Lst % Next
      END DO
      IF( k == 1 ) ALLOCATE( LocNames(nloc), LocVals(nloc) )
    END DO

    IF( .NOT. ParallelReduce ) THEN
      DO m=1,nloc
        CALL AddToSaveList(LocNames(m), LocVals(m), CheckForDuplicates = SimulationVisited )
      END DO
      nres = nloc
      RETURN
    END IF

    ! Gather the result scalars of all partitions
    comm = ParEnv % ActiveComm
    CALL MPI_COMM_SIZE( comm, csize, ierr )
    ALLOCATE( Counts(csize), Displs(csize) )
    CALL MPI_ALLGATHER( nloc, 1, MPI_INTEGER, Counts, 1, MPI_INTEGER, comm, ierr )
    Displs(1) = 0
    DO ip=2,csize
      Displs(ip) = Displs(ip-1) + Counts(ip-1)
    END DO
    nall = SUM(Counts)

    ALLOCATE( AllNames(MAX(nall,1)), AllVals(MAX(nall,1)) )
    CALL MPI_ALLGATHERV( LocVals, nloc, MPI_DOUBLE_PRECISION, &
        AllVals, Counts, Displs, MPI_DOUBLE_PRECISION, comm, ierr )
    Counts = Counts * MAX_NAME_LEN
    Displs = Displs * MAX_NAME_LEN
    CALL MPI_ALLGATHERV( LocNames, nloc*MAX_NAME_LEN, MPI_CHARACTER, &
        AllNames, Counts, Displs, MPI_CHARACTER, comm, ierr )

    ! Union in the order of the partitions, own values preferred
    ALLOCATE( ResNames(MAX(nall,1)), ResVals(MAX(nall,1)), ResImported(MAX(nall,1)) )
    nres = 0
    DO j=1,nall
      IF( ANY( ResNames(1:nres) == AllNames(j) ) ) CYCLE
      nres = nres + 1
      ResNames(nres) = AllNames(j)
      ResVals(nres) = AllVals(j)
      ResImported(nres) = .TRUE.
      DO m=1,nloc
        IF( LocNames(m) == AllNames(j) ) THEN
          ResVals(nres) = LocVals(m)
          ResImported(nres) = .FALSE.
          EXIT
        END IF
      END DO
    END DO

    IF( COUNT(ResImported(1:nres)) > 0 ) THEN
      CALL Info(Caller,'Received '//I2S(COUNT(ResImported(1:nres)))//&
          ' result scalars from other partitions',Level=8)
      ALLOCATE( ImportedNames(COUNT(ResImported(1:nres))) )
    END IF

    DO m=1,nres
      PrevNo = NoValues
      CALL AddToSaveList(ResNames(m), ResVals(m), CheckForDuplicates = SimulationVisited )
      IF( ResImported(m) .AND. NoValues > PrevNo ) THEN
        nImported = nImported + 1
        ImportedNames(nImported) = ResNames(m)
      END IF
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE AddResultScalars
!------------------------------------------------------------------------------


  FUNCTION OperToParOperMap( LocalOper ) RESULT ( ParOper )

    CHARACTER(LEN=MAX_NAME_LEN) :: LocalOper, ParOper


    ParOper = 'none'
    IF(.NOT. ParallelReduce ) RETURN

    SELECT CASE(LocalOper)

    CASE('nodes','elements','dofs','sum','sum square','sum abs','int','int square','int abs','volume',&
        'potential energy', 'convective energy','diffusive energy','boundary sum','boundary dofs',&
        'boundary int','area','diffusive flux','convective flux','nans','partition checksum',&
        'partition neighbours checksum')
      ParOper = 'sum'

    CASE('max','boundary max')
      ParOper = 'max'

    CASE('min','boundary min')
      ParOper = 'min'

      ! These return the signed value having the largest/smallest magnitude. Hence
      ! they cannot be reduced with a plain 'max' or 'min' of the signed values.
    CASE('max abs','boundary max abs')
      ParOper = 'max abs'

    CASE('min abs','boundary min abs')
      ParOper = 'min abs'

      ! These operators should already be more of less parallel
    CASE('partitions','cpu time','wall time','cpu memory','norm','nonlin change','steady state change',&
        'nonlin iter','nonlin converged','steady converged','threads',&
        'mean','mean abs','mean square','rms','variance','deviation','int mean','int square mean', &
        'int abs mean','int variance','boundary mean','boundary int mean')
      ParOper = 'none'

    CASE DEFAULT
      ParOper = ListGetString( Params,'Default Parallel Operator',GotIt)
      IF( .NOT. GotIt ) THEN
        ParOper = 'none'
        CALL Warn(Caller,'Reduction not implemented in parallel:'//TRIM(LocalOper))
      END IF

    END SELECT

    CALL Info('OperToParOperMap',TRIM(LocalOper)//' -> '//TRIM(ParOper),Level=12)

  END FUNCTION OperToParOperMap




  SUBROUTINE AddToSaveList(Name, Val, ValueIsInteger, ParallelOperator, CheckForDuplicates )

    CHARACTER(LEN=*) :: Name
    REAL(KIND=dp) :: Val
    LOGICAL, OPTIONAL :: ValueIsInteger
    CHARACTER(LEN=*), OPTIONAL :: ParallelOperator
    LOGICAL, OPTIONAL :: CheckForDuplicates
    !------------------------------------------------------------------------
    INTEGER :: i,n
    REAL(KIND=dp) :: ParVal, ParVal2, AbsVal
    CHARACTER(LEN=MAX_NAME_LEN) :: Str, ParOper

    LOGICAL, ALLOCATABLE :: TmpValuesInteger(:)
    REAL(KIND=dp), ALLOCATABLE :: TmpValues(:)
    CHARACTER(LEN=MAX_NAME_LEN), ALLOCATABLE :: TmpValueNames(:)

    TYPE(Variable_t), POINTER :: TargetVar
    INTEGER :: MPIOper
    INTEGER :: istat
    LOGICAL :: GotParOper, GotIt

    SAVE TmpValues, TmpValueNames

    ! For the first time allocate some space
    IF(.NOT. ALLOCATED(Values)) THEN
      n = 20
      ALLOCATE( Values(n), ValueNames(n), ValuesInteger(n), STAT=istat )
      IF( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error 6')
      Values = 0._dp
    END IF

    n = NoValues

    ! We save always in lower case as we may be doing string comparisons etc.
    nlen = StringToLowerCase(str,Name)

    IF( PRESENT( CheckForDuplicates ) ) THEN
      IF( CheckForDuplicates ) THEN
        DO i=1,n
          IF( TRIM(ValueNames(i)) == str(1:nlen) ) EXIT
        END DO
        IF( i<=n) THEN
          CALL Info(Caller,'Found duplicate at '//I2S(i)//' for: '//TRIM(str),Level=12)
          RETURN
        END IF
      END IF
    END IF

    ! If vectors are too small make some more room in a rather dummy way
    IF(n >= SIZE(Values) ) THEN
      ALLOCATE(TmpValues(n), TmpValueNames(n), TmpValuesInteger(n),STAT=istat)
      IF( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error 8')

      TmpValues(1:n) = Values(1:n)
      TmpValuesInteger(1:n) = ValuesInteger(1:n)
      TmpValueNames(1:n) = ValueNames(1:n)
      DEALLOCATE(Values,ValueNames,ValuesInteger)

      ALLOCATE(Values(n+10), ValueNames(n+10), ValuesInteger(n+10), STAT=istat )
      IF( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error 9')
      Values = 0._dp

      Values(1:n) = TmpValues(1:n)
      ValuesInteger(1:n) = TmpValuesInteger(1:n)
      ValueNames(1:n) = TmpValueNames(1:n)
      DEALLOCATE(TmpValues,TmpValueNames,TmpValuesInteger)
    END IF

    n = n + 1
    Values(n) = Val

    ! If we have positive or negative operator then revert that back in the save name
    IF( PosOper ) THEN
      ValueNames(n) = 'positive '//TRIM(str)
    ELSE IF( NegOper ) THEN
     ValueNames(n) = 'negative '//TRIM(str)
    ELSE
      ValueNames(n) = TRIM(str)
    END IF

    IF( PRESENT( ValueIsInteger ) ) THEN
      ValuesInteger(n) = ValueIsInteger
    ELSE
      ValuesInteger(n) = .FALSE.
    END IF
    NoValues = n

    IF( ParallelReduce ) THEN
      GotParOper = .FALSE.
      IF( PRESENT(ParallelOperator)) THEN
        ParOper = ParallelOperator
        GotParOper = .TRUE.
      ELSE

!------------------------------------------------------------------------------------------------
! This is to ensure that parallel operators may be applied to also other scalars than those
! computed within this solver with the serial operators. The indexing may not be known in advance
! but may be checked by a trial run. Note that the indexing does not often coinsice with the
! normal operators but then this loop is never reached.
!------------------------------------------------------------------------------------------------

        WRITE (Str,'(A,I0)') 'Parallel Operator ',n
        ParOper = ListGetString(Params,TRIM(Str),GotParOper)
      END IF

      ! Note: the parallel operators for ParallelReduction have different numbering
      ! conventions that MPI_MIN, MPI_MAX, etc.

      IF( GotParOper ) THEN
        SELECT CASE( ParOper )

        CASE('sum' )
          MPIOper = 0
        CASE('min' )
          MPIOper = 1
        CASE('max' )
          MPIOper = 2
        CASE('mean' )
          MPIOper = 3
        CASE('max abs' )
          MPIOper = 4
        CASE('min abs' )
          MPIOper = 5
        CASE('none' )
          MPIOper = -1

        CASE DEFAULT
          CALL Warn(Caller,'Unknown parallel operator: '//TRIM(ParOper))
          MPIOper = -1

        END SELECT

        IF( MPIOper == 4 ) THEN
          ! Signed value of largest magnitude: it is either the global max or the global min.
          ParVal = ParallelReduction( Val, 2 )
          ParVal2 = ParallelReduction( Val, 1 )
          IF( ABS(ParVal2) > ABS(ParVal) ) ParVal = ParVal2
          Values(n) = ParVal
          WRITE( ValueNames(n),'(A)') TRIM( ValueNames(n) )//' : mpi_max'
        ELSE IF( MPIOper == 5 ) THEN
          ! Signed value of smallest magnitude: find the magnitude first and then the
          ! value among the partitions having it.
          AbsVal = ParallelReduction( ABS(Val), 1 )
          IF( ABS(Val) == AbsVal ) THEN
            ParVal2 = Val
          ELSE
            ParVal2 = -HUGE(Val)
          END IF
          ParVal = ParallelReduction( ParVal2, 2 )
          Values(n) = ParVal
          WRITE( ValueNames(n),'(A)') TRIM( ValueNames(n) )//' : mpi_min'
        ELSE IF( MPIOper >= 0 ) THEN
          ParVal = ParallelReduction( Val, MPIOper )
          Values(n) = ParVal
          WRITE( ValueNames(n),'(A)') TRIM( ValueNames(n) )//' : mpi_'//TRIM(ParOper)
        END IF

      END IF
    END IF

    !------------------------------------------------------------------------------
    ! If requested, create variable of the result
    ! This is performed already here so the variable can be used
    ! in subsequent definitions within SaveScalars.
    !------------------------------------------------------------------------------
    WRITE (Str,'(A,I0)') 'Target Variable ',n
    VariableName = ListGetString( Params, TRIM(Str), GotIt )
    IF( GotIt ) THEN
      TargetVar => VariableGet( Model % Variables, TRIM(VariableName) )
      IF(.NOT. ASSOCIATED(TargetVar)) THEN
        WrkPntr => Null()
        ALLOCATE(WrkPntr(1),STAT=istat)
        IF( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error 5')

        CALL VariableAdd( Model % Variables, Mesh, Solver, &
            TRIM(VariableName), 1, WrkPntr )
        TargetVar => VariableGet( Model % Variables, TRIM(VariableName) )
      END IF
      TargetVar % Values(1) = Values(n)
      CALL Info(Caller,'Defining: '//TRIM(VariableName)//' = '//TRIM(ValueNames(n)),Level=8)
    END IF

  END SUBROUTINE AddToSaveList


  ! Create table for masking nodes in statistical operators.
  !-------------------------------------------------------------------------
  SUBROUTINE CreateNodeMask( )

    INTEGER :: t
    TYPE(Element_t), POINTER :: Element

    IF(.NOT. MaskOper ) RETURN

    CALL Info(Caller,'Creating mask for: '//TRIM(MaskName),Level=10)

    IF( ALLOCATED( NodeMask ) ) THEN
      IF( SIZE( NodeMask ) /= SIZE( Var % Perm ) ) DEALLOCATE( NodeMask )
    END IF

    IF(.NOT. ALLOCATED( NodeMask ) ) THEN
      ALLOCATE( NodeMask( SIZE( Var % Perm ) ) )
    END IF
    NodeMask = .FALSE.

    DO t = 1, Mesh % NumberOfBulkElements
      Element => Mesh % Elements(t)
      n = Element % TYPE % NumberOfNodes

      IF( ElementalVar ) THEN
        NodeIndexes => Element % DgIndexes
      ELSE
        NodeIndexes => Element % NodeIndexes
      END IF

      IF( ElementInMask( Element ) ) NodeMask(NodeIndexes(1:n)) = .TRUE.
    END DO

    t = COUNT( NodeMask )
    CALL Info(Caller,'Created mask of size: '&
        //I2S(t),Level=12)

  END SUBROUTINE CreateNodeMask


  !> If we are masking operators with correct (body, body force, or material) then do it here
  FUNCTION ElementInMask( Element ) RESULT ( InMask )
    TYPE(Element_t), POINTER :: Element
    LOGICAL :: InMask
    TYPE(ValueList_t), POINTER :: MaskList

    InMask = .FALSE.
    IF( BodyOper ) THEN
      MaskList => GetBodyParams( Element )
      IF(.NOT. ASSOCIATED(MaskList)) RETURN
    ELSE IF( BodyForceOper ) THEN
      MaskList => GetBodyForce( Element, GotIt )
      IF( .NOT. GotIt ) RETURN
    ELSE IF( MaterialOper ) THEN
      MaskList => GetMaterial( Element, GotIt )
      IF(.NOT. GotIt ) RETURN
    ELSE
      CALL Fatal('MaskNodes','Unknown mask strategy')
    END IF
    InMask = ListGetLogical( MaskList, MaskName, GotIt )
  END FUNCTION ElementInMask




  FUNCTION VectorStatistics(Var,OperName,NodalOper) RESULT (operx)

    TYPE(Variable_t), POINTER :: Var
    CHARACTER(LEN=MAX_NAME_LEN) :: OperName
    LOGICAL, OPTIONAL :: NodalOper
    REAL(KIND=dp) :: operx

    REAL(KIND=dp) :: Minimum, Maximum, AbsMinimum, AbsMaximum, &
        Mean, sumx, sumxx, sumabsx, x, Variance2
    INTEGER :: Nonodes, i, j, k, l, NoDofs, sumi
    INTEGER, POINTER :: PPerm(:)
    LOGICAL :: Sampled
    INTEGER :: t, npoints
    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp), ALLOCATABLE :: xs(:)

    CALL Info(Caller,'Computing operator: '//TRIM(OperName),Level=12)

    operx = 0.0_dp

    sumi = 0
    sumx = 0.0
    sumxx = 0.0
    sumabsx = 0.0

    Maximum = -HUGE(x)
    Minimum = HUGE(x)
    AbsMaximum = 0.0_dp
    AbsMinimum = HUGE(x)

    PPerm => Var % Perm
    IF( Var % TYPE == Variable_on_gauss_points .OR. &
        Var % TYPE == Variable_on_elements ) THEN
      NULLIFY( PPerm )
    END IF


    NoDofs = Var % Dofs
    IF(ASSOCIATED (PPerm)) THEN
      Nonodes = SIZE(PPerm)
    ELSE
      Nonodes = SIZE(Var % Values) / NoDofs
    END IF


    IF( MaskOper ) THEN
      IF( NoNodes > SIZE(NodeMask) ) THEN
        CALL Info(Caller,'Decreasing operator range to size of mask: '&
            //I2S(NoNodes)//' vs. '//I2S(SIZE(NodeMask)), Level=8)
        NoNodes = SIZE(NodeMask)
      END IF
    END IF

    IF( PRESENT( NodalOper ) ) THEN
      IF( NodalOper ) THEN
        FirstInd = 1
        LastInd = Mesh % NumberOfNodes
      ELSE
        FirstInd = Mesh % NumberOfNodes + 1
        LastInd = SIZE( PPerm )
      END IF
    ELSE
      FirstInd = 1
      LastInd = NoNodes
    END IF

    ! The extreme values of a p-element field are found from the values at the nodes and at
    ! sampling points in the elements, not from the coefficients of the p-basis.
    Sampled = .FALSE.
    SELECT CASE(OperName)
    CASE('max','min','range','max abs','min abs')
      IF(.NOT. PRESENT( NodalOper ) ) Sampled = IsPField(Var)
    END SELECT
    IF( Sampled ) LastInd = MIN( LastInd, Mesh % NumberOfNodes )

    DO i=FirstInd,LastInd
      IF( MaskOper ) THEN
        IF( .NOT. NodeMask(i) ) CYCLE
      END IF

      j = i
      IF(ASSOCIATED(PPerm)) j = Var % Perm(i)

      IF(j > 0) THEN
        ! Count each dof only once, in the partition that owns it
        IF( ASSOCIATED( Var % Solver ) ) THEN
          IF( .NOT. OwnedDof(Var, PPerm, i) ) CYCLE
        END IF

        IF(NoDofs <= 1) THEN
          x = Var % Values(j)
        ELSE
          x = 0.0d0
          DO l=1,NoDofs
            x = x + Var % Values(NoDofs*(j-1)+l) ** 2
          END DO
          x = SQRT(x)
        END IF

        IF( PosOper .AND. x < 0 ) CYCLE
        IF( NegOper .AND. x > 0 ) CYCLE

        sumi = sumi + 1
        sumx = sumx + x
        sumxx = sumxx + x*x
        sumabsx = sumabsx + ABS( x )

        Maximum = MAX(x,Maximum)
        Minimum = MIN(x,Minimum)
        IF(ABS(x) > ABS(AbsMaximum) ) AbsMaximum = x
        IF(ABS(x) < ABS(AbsMinimum) ) AbsMinimum = x
      END IF
    END DO

    IF( Sampled ) THEN
      CALL UseSolverOfVariable(Var)
      l = sumi
      DO t = 1, Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements
        ! The boundary elements are needed only for fields living just there
        IF( t == Mesh % NumberOfBulkElements + 1 .AND. sumi > l ) EXIT

        Element => Mesh % Elements(t)
        Model % CurrentElement => Element
        IF( ANY( Var % Perm( Element % NodeIndexes ) == 0 ) ) CYCLE
        IF( MaskOper ) THEN
          IF( .NOT. ElementInMask( Element ) ) CYCLE
        END IF

        CALL SampleElement(Var, Element, npoints, xs)
        sumi = sumi + npoints
        DO i=1,npoints
          x = xs(i)
          IF( PosOper .AND. x < 0 ) CYCLE
          IF( NegOper .AND. x > 0 ) CYCLE
          Maximum = MAX(x,Maximum)
          Minimum = MIN(x,Minimum)
          IF(ABS(x) > ABS(AbsMaximum) ) AbsMaximum = x
          IF(ABS(x) < ABS(AbsMinimum) ) AbsMinimum = x
        END DO
      END DO
      CALL RestoreSolver()
    END IF

    ! These operators cannot be done in parallel afterwards, since they are more complex
    ! than 'min','max', or 'sum'
    IF( ParallelReduce ) THEN
      IF( OperName == 'mean' .OR. OperName == 'mean abs' .OR. &
          OperName == 'mean square' .OR. OperName == 'rms' .OR. OperName == 'variance' ) THEN
        sumi = ParallelReduction(sumi)
      ELSE IF( ParOper == OperName .AND. ( OperName == 'min' .OR. &
          OperName == 'max' .OR. OperName == 'min abs' ) ) THEN
        ! The extreme value is found later by parallel reduction. If this partition does not
        ! have any values, but some other has, then do not let the default zero to take part in it.
        IF( sumi == 0 ) THEN
          IF( OperName == 'min' ) operx = Minimum
          IF( OperName == 'max' ) operx = Maximum
          IF( OperName == 'min abs' ) operx = AbsMinimum
        END IF
        IF( ParallelReduction(sumi) == 0 ) operx = 0.0_dp
      END IF
    END IF

    ! If there are no dofs avoid division by zero
    IF(sumi == 0) RETURN


    SELECT CASE(OperName)

    CASE ('sum')
      operx = sumx

    CASE ('sum square')
      operx = sumxx

    CASE ('sum abs')
      operx = sumabsx

    CASE ('max')
      operx = Maximum

    CASE ('min')
      operx = Minimum

    CASE ('range')
      operx = Maximum - Minimum

    CASE ('max abs')
      operx = AbsMaximum

    CASE ('min abs')
      operx = AbsMinimum

    CASE ('mean')
      IF(ParallelReduce) sumx = ParallelReduction(sumx)
      operx = sumx / sumi

    CASE ('mean square')
      IF(ParallelReduce) sumxx = ParallelReduction(sumxx)
      operx = sumxx / sumi

    CASE ('rms')
      IF(ParallelReduce) sumxx = ParallelReduction(sumxx)
      operx = SQRT( sumxx / sumi )

    CASE ('mean abs')
      IF(ParallelReduce) sumabsx = ParallelReduction(sumabsx)
      operx = sumabsx / sumi

    CASE('variance')
      IF(ParallelReduce) THEN
        sumx = ParallelReduction(sumx)
        sumxx = ParallelReduction(sumxx)
      END IF
      mean = sumx / sumi
      Variance2 = sumxx/sumi-mean*mean
      IF(Variance2 > 0.0d0) operx = SQRT(Variance2)

    CASE DEFAULT
      CALL Warn(Caller,'Unknown statistical operator!')

    END SELECT

    CALL Info(Caller,'Finished computing operator',Level=12)

  END FUNCTION VectorStatistics




!------------------------------------------------------------------------------

  FUNCTION VectorMeanDeviation(Var,OperName) RESULT (Deviation)

    TYPE(Variable_t), POINTER :: Var
    CHARACTER(LEN=MAX_NAME_LEN) :: OperName
    REAL(KIND=dp) :: Mean, Deviation
    REAL(KIND=dp) :: sumx, sumdx, x, dx
    INTEGER :: Nonodes, i, j, k, NoDofs, sumi
    INTEGER, POINTER :: PPerm(:)

    NoDofs = Var % Dofs

    PPerm => Var % Perm
    IF( Var % TYPE == Variable_on_gauss_points .OR. &
        Var % TYPE == Variable_on_elements ) THEN
      NULLIFY( PPerm )
    END IF

    IF(ASSOCIATED (PPerm)) THEN
      Nonodes = SIZE(PPerm)
    ELSE
      Nonodes = SIZE(Var % Values) / NoDofs
    END IF

    IF( MaskOper ) THEN
      IF( NoNodes > SIZE(NodeMask) ) THEN
        CALL Info(Caller,'Decreasing operator range to size of mask: '&
            //I2S(NoNodes)//' vs. '//I2S(SIZE(NodeMask)) )
        NoNodes = SIZE(NodeMask)
      END IF
    END IF

    sumi = 0
    sumx = 0.0
    Deviation = 0.0

    DO i=1,Nonodes
      IF( MaskOper ) THEN
        IF( .NOT. NodeMask(i) ) CYCLE
      END IF

      j = i
      IF( IsParallel ) THEN
        IF( .NOT. OwnedDof(Var, PPerm, i) ) CYCLE
      END IF

      IF(ASSOCIATED(PPerm)) j = PPerm(i)
      IF(j > 0) THEN
        IF(NoDofs <= 1) THEN
          x = Var % Values(j)
        ELSE
          x = 0.0d0
          DO k=1,NoDofs
            x = x + Var % Values(NoDofs*(j-1)+k) ** 2
          END DO
          x = SQRT(x)
        END IF

        IF( PosOper .AND. x < 0 ) CYCLE
        IF( NegOper .AND. x > 0 ) CYCLE

        sumi = sumi + 1
        sumx = sumx + x
      END IF
    END DO

    IF( ParallelReduce ) sumi = ParallelReduction(sumi)

    IF(sumi == 0) RETURN

    IF( ParallelReduce ) sumx = ParallelReduction(sumx)
    Mean = sumx / sumi
    sumi = 0
    sumdx = 0.0
    DO i=1,Nonodes
      IF( MaskOper ) THEN
        IF( .NOT. NodeMask(i) ) CYCLE
      END IF

      j = i
      IF( IsParallel ) THEN
        IF( .NOT. OwnedDof(Var, PPerm, i) ) CYCLE
      END IF

      IF(ASSOCIATED(PPerm)) j = PPerm(i)
      IF(j > 0) THEN
        IF(NoDofs <= 1) THEN
          x = Var % Values(j)
        ELSE
          x = 0.0d0
          DO k=1,NoDofs
            x = x + Var % Values(NoDofs*(j-1)+k) ** 2
          END DO
          x = SQRT(x)
        END IF

        IF( PosOper .AND. x < 0 ) CYCLE
        IF( NegOper .AND. x > 0 ) CYCLE

        dx = ABS(x-Mean)
        sumi = sumi + 1
        sumdx = sumdx + dx
      END IF
    END DO
    IF(ParallelReduce) THEN
      sumdx = ParallelReduction(sumdx)
      sumi = ParallelReduction(sumi)
    END IF
    Deviation = sumdx / sumi

  END FUNCTION VectorMeanDeviation

  !> Does this partition own the values at index i of the permutation (or at i:th node if there
  !> is no permutation)? The matrix knows the owner of each row, and it takes into account where
  !> the solver is active. Hence its information is preferred to that of the mesh nodes. For a
  !> variable with several components the rows are Dofs*(Perm-1)+1,...,Dofs*Perm.
  !---------------------------------------------------------------------------------------------
  FUNCTION OwnedDof(Var, PPerm, i) RESULT(Owned)
    TYPE(Variable_t), POINTER :: Var
    INTEGER, POINTER :: PPerm(:)
    INTEGER :: i, k
    LOGICAL :: Owned
    TYPE(Variable_t), POINTER :: SolverVar
    TYPE(NeighbourList_t), POINTER :: nlist(:)

    Owned = .TRUE.
    IF( .NOT. IsParallel ) RETURN

    IF( ASSOCIATED( PPerm ) ) THEN
      IF( PPerm(i) == 0 ) RETURN

      nlist => NULL()
      SolverVar => NULL()
      IF( ASSOCIATED( Var % Solver ) ) THEN
        SolverVar => Var % Solver % Variable
        IF( ASSOCIATED( Var % Solver % Matrix ) ) THEN
          IF( ASSOCIATED( Var % Solver % Matrix % ParallelInfo ) ) &
              nlist => Var % Solver % Matrix % ParallelInfo % NeighbourList
        END IF
      END IF

      ! The rows of the matrix are relevant only if the variable is numbered alike.
      IF( ASSOCIATED( SolverVar ) .AND. ASSOCIATED( nlist ) ) THEN
        IF( ASSOCIATED( PPerm, SolverVar % Perm ) ) THEN
          k = SolverVar % Dofs * (PPerm(i)-1) + 1
          IF( k <= SIZE( nlist ) ) THEN
            IF( ASSOCIATED( nlist(k) % Neighbours ) ) THEN
              Owned = ( nlist(k) % Neighbours(1) == ParEnv % MyPE )
              RETURN
            END IF
          END IF
        END IF
      END IF
    ELSE
      IF( SIZE( Var % Values ) /= Var % Dofs * Mesh % NumberOfNodes ) RETURN
    END IF

    ! The values in elements or at integration points are not shared.
    IF( Var % TYPE /= Variable_on_nodes ) RETURN

    IF( ASSOCIATED( Mesh % ParallelInfo % NeighbourList ) ) THEN
      IF( i <= SIZE( Mesh % ParallelInfo % NeighbourList ) ) &
          Owned = ( Mesh % ParallelInfo % NeighbourList(i) % Neighbours(1) == ParEnv % MyPE )
    END IF
  END FUNCTION OwnedDof

!------------------------------------------------------------------------------

  !> The values of a p-element field are directly available only at the nodes, the other
  !> dofs being coefficients of the edge, face and bubble functions. Evaluate the field at
  !> a lattice of points in the element, for finding the extreme values.
  !> To be called between UseSolverOfVariable and RestoreSolver.
  SUBROUTINE SampleElement(Var, Element, npoints, x)
    TYPE(Variable_t), POINTER :: Var
    TYPE(Element_t), POINTER :: Element
    INTEGER :: npoints
    REAL(KIND=dp), ALLOCATABLE :: x(:)

    INTEGER :: i, j, k, m, nc, No, family
    REAL(KIND=dp) :: h, Corner(3,8), Vals(100)
    REAL(KIND=dp), ALLOCATABLE :: uvw(:,:)

    npoints = 0
    IF( .NOT. isActivePElement(Element) ) RETURN

    ! Have p+1 points on each edge, but at least the midpoint. The last point is the center,
    ! where the lowest bubble has its maximum.
    m = MAX(2, MAXVAL(Var % Solver % Def_Dofs(:,:,6)))
    h = 1.0_dp / m
    ALLOCATE( uvw(3,(m+1)**3+1) )
    uvw = 0.0_dp

    ! The number of corners
    family = Element % TYPE % ElementCode / 100
    nc = family
    IF( family >= 5 .AND. family <= 7 ) nc = family-1
    Corner(1,1:nc) = Element % TYPE % NodeU(1:nc)
    Corner(2,1:nc) = Element % TYPE % NodeV(1:nc)
    Corner(3,1:nc) = Element % TYPE % NodeW(1:nc)

    SELECT CASE( family )
    CASE(2,4,8)
      DO k=0,MERGE(m,0,family==8)
        DO j=0,MERGE(m,0,family>=4)
          DO i=0,m
            npoints = npoints + 1
            uvw(1,npoints) = 2*i*h-1
            IF(family >= 4) uvw(2,npoints) = 2*j*h-1
            IF(family == 8) uvw(3,npoints) = 2*k*h-1
          END DO
        END DO
      END DO
    CASE(3,7)
      DO k=0,MERGE(m,0,family==7)
        DO j=0,m
          DO i=0,m-j
            npoints = npoints + 1
            uvw(:,npoints) = MATMUL( Corner(:,1:3), [(m-i-j)*h, i*h, j*h] )
            IF(family == 7) uvw(3,npoints) = 2*k*h-1
          END DO
        END DO
      END DO
    CASE(5)
      DO k=0,m
        DO j=0,m-k
          DO i=0,m-k-j
            npoints = npoints + 1
            uvw(:,npoints) = MATMUL( Corner(:,1:4), [(m-i-j-k)*h, i*h, j*h, k*h] )
          END DO
        END DO
      END DO
    CASE(6)
      ! The basis is singular at the apex, which is a node anyway
      DO k=0,m-1
        DO j=0,m
          DO i=0,m
            npoints = npoints + 1
            uvw(1,npoints) = (1-k*h)*(2*i*h-1)
            uvw(2,npoints) = (1-k*h)*(2*j*h-1)
            uvw(3,npoints) = k*h*Corner(3,5)
          END DO
        END DO
      END DO
    CASE DEFAULT
      RETURN
    END SELECT
    npoints = npoints + 1
    uvw(:,npoints) = SUM( Corner(:,1:nc), 2 ) / nc

    IF( ALLOCATED(x) ) THEN
      IF( SIZE(x) < npoints ) DEALLOCATE(x)
    END IF
    IF( .NOT. ALLOCATED(x) ) ALLOCATE( x(SIZE(uvw,2)) )

    DO i=1,npoints
      No = 0
      Vals(1) = 0.0_dp
      CALL EvaluateVariableAtGivenPoint(No,Vals,Mesh,Var,Element=Element,LocalCoord=uvw(:,i))
      IF(No > 1) THEN
        x(i) = SQRT(SUM(Vals(1:No)**2))
      ELSE
        x(i) = Vals(1)
      END IF
    END DO
  END SUBROUTINE SampleElement

  !> Is this a field with p-element dofs, the extreme values of which must be sampled?
  FUNCTION IsPField(Var) RESULT(pField)
    TYPE(Variable_t), POINTER :: Var
    LOGICAL :: pField

    pField = .FALSE.
    IF(.NOT. ASSOCIATED(Var)) RETURN
    IF(.NOT. ASSOCIATED(Var % Solver)) RETURN
    IF(.NOT. ASSOCIATED(Var % Perm)) RETURN
    IF(Var % TYPE /= Variable_on_nodes) RETURN
    IF(.NOT. ASSOCIATED(Var % Solver % Mesh, Mesh)) RETURN
    IF(SIZE(Var % Perm) <= Mesh % NumberOfNodes) RETURN
    IF(.NOT. isActivePSolver(Var % Solver)) RETURN
    pField = ANY(Var % Perm(Mesh % NumberOfNodes+1:) > 0)
  END FUNCTION IsPField

  !> The p-elements may be active only for the solver of the variable, when "Element" is
  !> given in its Solver section. The current solver defines the Gauss points and the
  !> reference element, so integrate a p-element field as if we were in that solver.
  SUBROUTINE UseSolverOfVariable(Var)
    TYPE(Variable_t), POINTER :: Var

    IF(.NOT. ASSOCIATED(Var)) RETURN
    IF(.NOT. ASSOCIATED(Var % Solver)) RETURN
    IF(.NOT. ASSOCIATED(Var % Solver % Mesh, Mesh)) RETURN
    IF(.NOT. isActivePSolver(Var % Solver)) RETURN

    ! In nested calls remember the original solver
    IF(.NOT. ASSOCIATED(SavedSolver)) SavedSolver => CurrentModel % Solver
    CurrentModel % Solver => Var % Solver
    CALL SwapRefElemNodes(.TRUE.)
  END SUBROUTINE UseSolverOfVariable

  SUBROUTINE RestoreSolver()
    IF(.NOT. ASSOCIATED(SavedSolver)) RETURN
    CurrentModel % Solver => SavedSolver
    CALL SwapRefElemNodes(isActivePSolver(SavedSolver))
    SavedSolver => NULL()
  END SUBROUTINE RestoreSolver

!------------------------------------------------------------------------------

  FUNCTION BulkIntegrals(Var, OperName, GotCoeff, CoeffName) RESULT (operx)
    TYPE(Variable_t), POINTER :: Var
    CHARACTER(LEN=MAX_NAME_LEN) :: OperName, CoeffName
    LOGICAL :: GotCoeff
    REAL(KIND=dp) :: operx, vol

    INTEGER :: t, hits
    TYPE(Element_t), POINTER :: Element
    INTEGER, POINTER :: NodeIndexes(:), PermIndexes(:)
    REAL(KIND=dp) :: Basis(Model % MaxElementNodes)
    REAL(KIND=dp) :: EnergyTensor(3,3,Model % MaxElementNodes),&
        EnergyCoeff(Model % MaxElementNodes), ElemVals(Model % MaxElementNodes)
    REAL(KIND=dp) :: DetJ,U,V,W,S,A,L,C(3,3),x,y,z,Vals(100),uvw(3)
    REAL(KIND=dp) :: func, coeff, integral1, integral2, Grad(3), CoeffGrad(3)
    REAL(KIND=DP), POINTER :: Pwrk(:,:,:) => Null()
    LOGICAL :: Stat
    TYPE(ValueList_t), POINTER :: MaskList, Material

    INTEGER :: i,j,k,p,q,DIM,NoDofs,No

    TYPE(GaussIntegrationPoints_t) :: IntegStuff
    LOGICAL :: DiffEnergy

    hits = 0
    integral1 = 0._dp
    integral2 = 0._dp
    vol = 0._dp
    EnergyCoeff = 1.0d0

    NoDofs = Var % Dofs

    DIM = CoordinateSystemDimension()

    DiffEnergy = ( OperName == 'diffusive energy' )


    DO t = 1, Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements

      IF(t == Mesh % NumberOfBulkElements + 1 .AND. hits > 0) GOTO 10

      Element => Mesh % Elements(t)
      Model % CurrentElement => Mesh % Elements(t)
      n = Element % TYPE % NumberOfNodes

      IF ( Element % TYPE % ElementCode == 101 ) CYCLE

      ! Skip halo elements, they are owned and integrated by another partition.
      IF( ParEnv % PEs > 1 ) THEN
        IF( Element % PartIndex /= ParEnv % MyPe ) CYCLE
      END IF

      IF( ElementalVar ) THEN
        PermIndexes => Element % DgIndexes
      ELSE
        PermIndexes => Element % NodeIndexes
      END IF

      IF(ASSOCIATED(Var % Perm)) THEN
        IF ( ANY(Var % Perm(PermIndexes) == 0 ) ) CYCLE
      END IF
      hits = hits + 1

      NodeIndexes => Element % NodeIndexes
      CALL CopyElementNodesFromMesh( ElementNodes, Mesh, n, NodeIndexes)

      IF( PassiveCoordinate > 0 ) THEN
        SELECT CASE( PassiveCoordinate )
        CASE(1)
          ElementNodes % x(1:n) = 0.0_dp
        CASE(2)
          ElementNodes % y(1:n) = 0.0_dp
        CASE(3)
          ElementNodes % z(1:n) = 0.0_dp
        END SELECT
      END IF

      ! If we are masking operators with correct (body, body force, or material) then do it here
      IF( BodyOper ) THEN
        MaskList => GetBodyParams( Element )
      ELSE IF( BodyForceOper ) THEN
        MaskList => GetBodyForce( Element, GotIt )
        IF( .NOT. GotIt ) CYCLE
      ELSE IF( MaterialOper ) THEN
        MaskList => GetMaterial( Element, GotIt )
        IF(.NOT. GotIt ) CYCLE
      END IF
      IF( MaskOper ) THEN
        IF( .NOT. ListGetLogical( MaskList, MaskName, GotIt ) ) CYCLE
      END IF

      IF( GotCoeff ) Material => GetMaterial( Element, GotIt )

      IF( DiffEnergy ) THEN
        EnergyTensor = 0.0d0
        IF(GotCoeff) THEN
          CALL ListGetRealArray( Material, TRIM(CoeffName), Pwrk, n, NodeIndexes )

          IF ( SIZE(Pwrk,1) == 1 ) THEN
            DO i=1,3
              EnergyTensor( i,i,1:n ) = Pwrk( 1,1,1:n )
            END DO
          ELSE IF ( SIZE(Pwrk,2) == 1 ) THEN
            DO i=1,MIN(3,SIZE(Pwrk,1))
              EnergyTensor(i,i,1:n) = Pwrk(i,1,1:n)
            END DO
          ELSE
            DO i=1,MIN(3,SIZE(Pwrk,1))
              DO j=1,MIN(3,SIZE(Pwrk,2))
                EnergyTensor( i,j,1:n ) = Pwrk(i,j,1:n)
              END DO
            END DO
          END IF
        ELSE
          DO i=1,3
            EnergyTensor(i,i,1:n) = 1.0d0
          END DO
        END IF
      ELSE
        IF(GotCoeff) THEN
          EnergyCoeff = ListGetReal( Material, TRIM(CoeffName), n, NodeIndexes(1:n) )
        ELSE
          EnergyCoeff(1:n) = 1.0d0
        END IF
      END IF

!------------------------------------------------------------------------------
!    Numerical integration
!------------------------------------------------------------------------------
      IntegStuff = GaussPoints( Element )

      DO i=1,IntegStuff % n
        U = IntegStuff % u(i)
        V = IntegStuff % v(i)
        W = IntegStuff % w(i)
!------------------------------------------------------------------------------
!        Basis function values & derivatives at the integration point
!------------------------------------------------------------------------------
        stat = ElementInfo( Element,ElementNodes,U,V,W,DetJ,Basis)
!------------------------------------------------------------------------------
!      Coordinatesystem dependent info
!------------------------------------------------------------------------------

        s = DetJ * IntegStuff % s(i)
        IF ( CurrentCoordinateSystem() /= Cartesian ) THEN
          x = SUM( ElementNodes % x(1:n)*Basis(1:n) )
          s = 2._dp * PI * x * s
        END IF

        coeff = SUM( EnergyCoeff(1:n) * Basis(1:n))
        vol = vol + coeff * S

        uvw(1)=u;uvw(2)=v;uvw(3)=w;

        No = 0
        IF( DiffEnergy ) THEN
          CALL EvaluateVariableAtGivenPoint(No,Vals,Mesh,Var,Element=Element,LocalCoord=uvw,&
              DoGrad=.TRUE.)
          Grad(1:dim) = Vals(1:dim)
        ELSE
          CALL EvaluateVariableAtGivenPoint(No,Vals,Mesh,Var,Element=Element,LocalCoord=uvw)
        END IF

        IF(No > 1) THEN
          func = SQRT(SUM(Vals(1:No)**2))
        ELSE
          func = Vals(1)
        END IF


        SELECT CASE(OperName)

        CASE ('volume')
          integral1 = integral1 + coeff * S

        CASE ('int','int mean')
          !          func = SUM( ElemVals(1:n) * Basis(1:n) )
          IF( PosOper ) func = MAX( 0.0_dp, func )
          IF( NegOper ) func = MIN( 0.0_dp, func )
          integral1 = integral1 + S * coeff * func

        CASE ('int square','int square mean','int rms')
          !          func = SUM( ElemVals(1:n) * Basis(1:n) )
          IF( PosOper ) func = MAX( 0.0_dp, func )
          IF( NegOper ) func = MIN( 0.0_dp, func )
          integral1 = integral1 + S * coeff * func**2

        CASE ('int abs','int abs mean')
          !          func = ABS( SUM( ElemVals(1:n) * Basis(1:n) ) )
          func = ABS(func)
          IF( PosOper ) func = MAX( 0.0_dp, func )
          IF( NegOper ) func = MIN( 0.0_dp, func )
          integral1 = integral1 + S * coeff * func

        CASE ('int variance')
          !          func = SUM( ElemVals(1:n) * Basis(1:n) )
          IF( PosOper ) func = MAX( 0.0_dp, func )
          IF( NegOper ) func = MIN( 0.0_dp, func )
          integral1 = integral1 + S * coeff * func
          integral2 = integral2 + S * coeff * func**2

        CASE ('diffusive energy')
          CoeffGrad = 0.0d0
          DO j = 1, DIM
            DO k = 1, DIM
              CoeffGrad(j) = CoeffGrad(j) + SUM( EnergyTensor(j,k,1:n) * Basis(1:n) ) * Grad(k)
            END DO
          END DO

          integral1 = integral1 + s * SUM( Grad(1:DIM) * CoeffGrad(1:DIM) )

        CASE ('convective energy')
          IF( PosOper ) func = MAX( 0.0_dp, func )
          IF( NegOper ) func = MIN( 0.0_dp, func )

          IF(NoDofs == 1) THEN
            integral1 = integral1 + s * coeff * func**2
          ELSE
            j=MIN(DIM,NoDofs)
            integral1 = integral1 + s * coeff * SUM(Grad(1:j)**2)
          END IF

        CASE ('potential energy')

          IF( PosOper ) func = MAX( 0.0_dp, func )
          IF( NegOper ) func = MIN( 0.0_dp, func )

          integral1 = integral1 + s * coeff * func

        CASE DEFAULT
          CALL Warn(Caller,'Unknown statistical operator!')

        END SELECT

      END DO

    END DO

10  CONTINUE

    operx = 0.0d0
    IF(ParallelReduce) THEN
      IF( OperName == 'int mean' .OR. OperName == 'int square mean' .OR. &
          OperName == 'int abs mean' .OR. OperName == 'int variance' ) THEN
        hits = ParallelReduction(hits)
      END IF
    END IF


    IF(hits == 0) RETURN

    SELECT CASE(OperName)

    CASE ('volume','int','int abs','int square')
      operx = integral1

    CASE ('int mean','int square mean','int abs mean')
      IF( ParallelReduce ) THEN
        integral1 = ParallelReduction(integral1)
        vol = ParallelReduction(vol)
      END IF
      operx = integral1 / vol

    CASE ('int rms')
      IF( ParallelReduce ) THEN
        integral1 = ParallelReduction(integral1)
        vol = ParallelReduction(vol)
      END IF
      operx = SQRT( integral1 / vol )

    CASE ('int variance')
      IF( ParallelReduce ) THEN
        integral1 = ParallelReduction(integral1)
        integral2 = ParallelReduction(integral2)
        vol = ParallelReduction(vol)
      END IF
      operx = SQRT(integral2/vol-(integral1/vol)**2)

    CASE ('diffusive energy','convective energy')
      operx = 0.5d0 * integral1

    CASE ('potential energy')
      operx = integral1

    END SELECT


  END FUNCTION BulkIntegrals
!------------------------------------------------------------------------------


  SUBROUTINE BoundaryIntegrals(Var, OperName, GotCoeff, &
      CoeffName, fluxes, areas, fluxescomputed)

    TYPE(Variable_t), POINTER :: Var
    CHARACTER(LEN=MAX_NAME_LEN) :: OperName, CoeffName
    LOGICAL :: GotCoeff
    REAL(KIND=dp) :: fluxes(:), areas(:)
    INTEGER :: fluxescomputed(:)

    TYPE(Variable_t), POINTER :: VeloVar
    INTEGER :: t, FluxBody, LBody, RBody, NActive
    TYPE(Element_t), POINTER :: Element, Parent
    TYPE(ValueList_t), POINTER :: Material, BCVal
    REAL(KIND=dp) :: Basis(Model % MaxElementNodes),ParentBasis(Model % MaxElementNodes),&
        EnergyTensor(3,3,Model % MaxElementNodes),EnergyCoeff(Model % MaxElementNodes)
    REAL(KIND=dp) :: DetJ,U,V,W,up,vp,wp,S,A,L,C(3,3),x,y,z
    REAL(KIND=dp) :: func, coeff, Normal(3), Flow(3), Grad(3), flux
    REAL(KIND=DP), POINTER :: Pwrk(:,:,:) => Null()
    INTEGER, POINTER :: ParentIndexes(:), PermIndexes(:)
    ! The first dimension must hold all the dofs of the variable, e.g. 4 for the "flow solution" in 3D.
    REAL(KIND=dp) :: LocalVectorSolution(MAX(4,Var % Dofs),MAX(35,Mesh % MaxElementDOFs)), &
        LocalVeloSolution(4,MAX(35,Mesh % MaxElementDOFs))

    LOGICAL :: Stat, Permutated, PField
    LOGICAL, ALLOCATABLE :: CountElem(:)
    INTEGER, ALLOCATABLE :: NormalSign(:)
    REAL(KIND=dp) :: uvw(3), Vals(100)
    INTEGER :: i,j,k,p,q,DIM,bc,NoDofs,pn,hits,istat
    TYPE(GaussIntegrationPoints_t) :: IntegStuff
    TYPE(Nodes_t) :: ParentNodes

    n = Model % MaxElementNodes

    DIM = CoordinateSystemDimension()

    ALLOCATE(ParentNodes % x(n), ParentNodes % y(n), ParentNodes % z(n), PermIndexes(n), STAT=istat )
    IF( istat /= 0 ) CALL Fatal('BoundaryIntegrals','Memory allocation error')


    IF( SaveFluxRange ) THEN
      Minimum = HUGE(minimum)
      Maximum = -HUGE(maximum)
    END IF

    IF( OperName == 'area' ) THEN
      NoDofs = 1
      Permutated = .FALSE.
    ELSE
      NoDofs = Var % Dofs
      Permutated = ASSOCIATED(Var % Perm)
    END IF

    DO i=1,3
      EnergyTensor(i,i,:) = 1.0d0
    END DO

    ! A vector given by its components, e.g. "velocity 1", "velocity 2" and "velocity 3".
    ! The number of components is a property of the variable, not of the visited element.
    IF( ComponentVar .AND. NoDofs == 1 .AND. OperName == 'convective flux' ) THEN
      IF( ASSOCIATED( Var2 ) ) NoDofs = 2
      IF( ASSOCIATED( Var3 ) ) NoDofs = 3
    END IF

    VeloVar => NULL()
    SELECT CASE(OperName)

      CASE('diffusive flux')
      IF(NoDofs /= 1) THEN
        CALL Fatal(Caller,'diffusive flux & NoDofs /= 1?')
      END IF

      CASE ('convective flux')
      IF( NoDofs < DIM) THEN
        IF( NoDofs == 1 ) THEN
          VeloVar => VariableGet( Mesh % Variables,'Flow Solution')
          IF( .NOT. ASSOCIATED( VeloVar ) ) THEN
            CALL Fatal(Caller,'For convective flux of a scalar we need the convective field!')
          END IF
        ELSE
          CALL Warn(Caller,'convective flux & NoDofs < DIM?')
          GOTO 100
        END IF
      END IF

      CASE ('area','boundary int','boundary int mean')

    CASE DEFAULT
      CALL Warn(Caller,'Unknown statistical OPERATOR')

    END SELECT

    ! For a p-element field the nodal values are not enough to define the field
    PField = .FALSE.
    IF( OperName /= 'area' .AND. OperName /= 'diffusive flux' ) THEN
      PField = IsPField(Var)
      IF( .NOT. PField .AND. OperName == 'convective flux' .AND. NoDofs == 1 ) THEN
        PField = IsPField(VeloVar)
        IF( PField ) CALL UseSolverOfVariable(VeloVar)
      END IF
    END IF

    fluxes = 0.0_dp
    areas = 0.0_dp
    coeff = 1.0_dp


    NActive = GetNOFBoundaryElements()

    IF( ParallelReduce .AND. IsParallel ) &
        CALL SetCountedElements(Var, Permutated, OperName, GotCoeff, CoeffName, CountElem, NormalSign)

    DO t = 1, NActive

      IF( ALLOCATED( CountElem ) ) THEN
        IF( .NOT. CountElem(t) ) CYCLE
      END IF

      Element => GetBoundaryElement(t, Var % Solver)
      BCVal => GetBC()
      IF (.NOT. ASSOCIATED(BCVal) ) CYCLE

      IF( NoDofs > 1 .AND. .NOT. ComponentVar ) THEN
        CALL GetVectorLocalSolution(LocalVectorSolution, &
            UElement=Element, USolver=Var % Solver, UVariable=Var)
      ELSE
        CALL GetScalarLocalSolution(LocalVectorSolution(1,:), &
            UElement=Element, USolver=Var % Solver, UVariable=Var)
        IF( ComponentVar ) THEN
          IF( ASSOCIATED( Var2 ) ) THEN
            CALL GetScalarLocalSolution(LocalVectorSolution(2,:), &
                UElement=Element, USolver=Var % Solver, UVariable=Var2)
          ELSE
            LocalVectorSolution(2,:) = 0.0_dp
          END IF
          IF( ASSOCIATED( Var3 ) ) THEN
            CALL GetScalarLocalSolution(LocalVectorSolution(3,:), &
                UElement=Element, USolver=Var % Solver, UVariable=Var3)
          ELSE
            LocalVectorSolution(3,:) = 0.0_dp
          END IF
        END IF
      END IF

      Model % CurrentElement => Element

      IF ( Element % TYPE % ElementCode == 101 ) CYCLE

      n = Element % TYPE % NumberOfNodes
      NodeIndexes => Element % NodeIndexes

      IF(Permutated) THEN
        PermIndexes(1:n) = Var % Perm(NodeIndexes(1:n))
        IF (ANY( PermIndexes(1:n) == 0)) CYCLE
      ELSE
        PermIndexes(1:n) = NodeIndexes(1:n)
      END IF


      bc = ElementBCIndex( Element )
      IF ( bc > 0 ) THEN

        IF(.NOT. ListGetLogical(Model % BCs(bc) % Values,'Flux Integrate',gotIt ) .AND. &
            .NOT. ListGetLogical(Model % BCs(bc) % Values, MaskName, gotIt ) ) CYCLE

        CALL CopyElementNodesFromMesh( ElementNodes, Mesh, n, NodeIndexes)

        IF( PassiveCoordinate > 0 ) THEN
          SELECT CASE( PassiveCoordinate )
          CASE(1)
            ElementNodes % x(1:n) = 0.0_dp
          CASE(2)
            ElementNodes % y(1:n) = 0.0_dp
          CASE(3)
            ElementNodes % z(1:n) = 0.0_dp
          END SELECT
        END IF


        SELECT CASE(OperName)

        CASE('diffusive flux')

          FluxBody = ListGetInteger( Model % BCs(bc) % Values,'Flux Integrate Body', gotIt )
          IF ( GotIt ) THEN
            Lbody = 0
            Rbody = 0
            IF ( ASSOCIATED( Element  % BoundaryInfo % Left ) ) &
                Lbody = Element % BoundaryInfo % Left % BodyId
            IF ( ASSOCIATED( Element  % BoundaryInfo % Right ) ) &
                Rbody = Element % BoundaryInfo % Right % BodyId

            IF ( Lbody == FluxBody ) THEN
              Parent => Element % BoundaryInfo % Left
            ELSEIF ( Rbody == FluxBody ) THEN
              Parent => Element % BoundaryInfo % Right
            ELSE
              CALL Fatal( Caller,'No such flux integrate body on bc '&
                  //I2S(Element % BoundaryInfo % Constraint))
            END IF
          ELSE
            Parent => IntegralParent(Var, Permutated, Element, .TRUE., GotCoeff, CoeffName)
            IF ( .NOT. ASSOCIATED( Parent ) )  CALL Fatal( Caller,&
                'No solution available for specified boundary' )
          END IF

          ParentIndexes => Parent % NodeIndexes
          i = ListGetInteger( Model % Bodies(Parent % BodyId) % Values, 'Material', &
              minv=1, maxv=Model % NumberOFMaterials )
          Material => Model % Materials(i) % Values

          EnergyTensor = 0._dp

          IF(GotCoeff) THEN
            CALL ListGetRealArray( Material, CoeffName, Pwrk, n, Element % NodeIndexes )

            IF ( SIZE(Pwrk,1) == 1 ) THEN
              DO i=1,3
                EnergyTensor( i,i,1:n ) = Pwrk( 1,1,1:n )
              END DO
            ELSE IF ( SIZE(Pwrk,2) == 1 ) THEN
              DO i=1,MIN(3,SIZE(Pwrk,1))
                EnergyTensor(i,i,1:n) = Pwrk(i,1,1:n)
              END DO
            ELSE
              DO i=1,MIN(3,SIZE(Pwrk,1))
                DO j=1,MIN(3,SIZE(Pwrk,2))
                  EnergyTensor( i,j,1:n ) = Pwrk(i,j,1:n)
                END DO
              END DO
            END IF
          ELSE
            DO i=1,3
              EnergyTensor(i,i,1:n) = 1.0_dp
            END DO
          END IF
          EnergyCoeff(1:n) = 1.0_dp
          fluxescomputed(bc) = fluxescomputed(bc) + 1


        CASE ('convective flux')

          FluxBody = ListGetInteger( Model % BCs(bc) % Values, &
              'Flux Integrate Body', gotIt )
          IF ( GotIt ) THEN
            Lbody = 0
            Rbody = 0
            IF ( ASSOCIATED( Element  % BoundaryInfo % Left ) ) &
                Lbody = Element % BoundaryInfo % Left % BodyId
            IF ( ASSOCIATED( Element  % BoundaryInfo % Right ) ) &
                Rbody = Element % BoundaryInfo % Right % BodyId

            IF ( Lbody == FluxBody ) THEN
              Parent => Element % BoundaryInfo % Left
            ELSEIF ( Rbody == FluxBody ) THEN
              Parent => Element % BoundaryInfo % Right
            ELSE
              WRITE( Message, * ) 'No such flux integrate body on bc ', &
                  Element % BoundaryInfo % Constraint
              CALL Fatal( Caller, Message )
            END IF
          ELSE
            Parent => IntegralParent(Var, Permutated, Element, .TRUE., GotCoeff, CoeffName)
            IF ( .NOT. ASSOCIATED( Parent ) )  CALL Fatal( Caller,&
                'No solution available for specified boundary' )
          END IF

          IF( NoDofs == 1 ) THEN
            CALL GetVectorLocalSolution(LocalVeloSolution, &
                UElement=Element, USolver=VeloVar % Solver, UVariable=VeloVar)

          END IF

          pn = Parent % TYPE % NumberOfNodes
          ParentIndexes => Parent % NodeIndexes
          i = ListGetInteger( Model % Bodies(Parent % BodyId) % Values, 'Material', &
              minv=1, maxv=Model % NumberOFMaterials )
          Material => Model % Materials(i) % Values

          CALL CopyElementNodesFromMesh( ParentNodes, Mesh, pn, ParentIndexes)

          IF(GotCoeff) THEN
            EnergyCoeff(1:n) = ListGetReal( Material, CoeffName, n, NodeIndexes )
          ELSE
            EnergyCoeff(1:n) = 1.0d0
          END IF
          fluxescomputed(bc) = fluxescomputed(bc) + 1

        CASE ('area','boundary int','boundary int mean')
           IF(GotCoeff) THEN
             ! An ordinary boundary element has no body, use that of the parent
             j = Element % BodyId
             IF( j <= 0 ) THEN
               Parent => IntegralParent(Var, Permutated, Element, .FALSE., GotCoeff, CoeffName)
               IF(.NOT. ASSOCIATED( Parent ) ) CALL Fatal( Caller,&
                   'No parent element to give the coefficient for boundary integral' )
               j = Parent % BodyId
             END IF
             i = ListGetInteger( Model % Bodies(j) % Values, 'Material', &
                 minv=1, maxv=Model % NumberOFMaterials )
             Material => Model % Materials(i) % Values
             EnergyCoeff(1:n) = ListGetReal( Material, CoeffName, n, NodeIndexes )
          ELSE
            EnergyCoeff(1:n) = 1.0d0
          END IF
          fluxescomputed(bc) = fluxescomputed(bc) + 1


        END SELECT

!------------------------------------------------------------------------------
!    Numerical integration
!------------------------------------------------------------------------------
        IntegStuff = GaussPoints( Element )

        DO i=1,IntegStuff % n
          U = IntegStuff % u(i)
          V = IntegStuff % v(i)
          W = IntegStuff % w(i)
!------------------------------------------------------------------------------
!        Basis function values & derivatives at the integration point
!------------------------------------------------------------------------------
          stat = ElementInfo( Element,ElementNodes,U,V,W,DetJ,Basis)
!------------------------------------------------------------------------------
!      Coordinatesystem dependent info
!------------------------------------------------------------------------------
          s = DetJ * IntegStuff % s(i)
          IF ( CurrentCoordinateSystem() /= Cartesian ) THEN
            x = SUM( ElementNodes % x(1:n)*Basis(1:n) )
            s = 2._dp * PI * x * s
          END IF


          SELECT CASE(OperName)

          CASE ('diffusive flux')

            BLOCK
              REAL(KIND=dp) :: uvw(3)
              uvw(1) = u
              uvw(2) = v
              uvw(3) = w
              Grad = 0.0_dp
              k = 0
              ! This can use p-element basis etc. when evaluating the gradient in the parent element.
              CALL EvaluateVariableAtGivenPoint(k,Grad,Mesh,Var,Element=Element,LocalCoord=uvw,&
                  LocalBasis=Basis,DoGrad=.TRUE.,Parent=Parent)
            END BLOCK

            Flow = 0.0d0
            DO j = 1, DIM
              DO k = 1, DIM
                Flow(j) = Flow(j) + SUM( EnergyTensor(j,k,1:n) * Basis(1:n) ) * Grad(k)
              END DO
            END DO

            IF( ALLOCATED( NormalSign ) ) THEN
              Normal = NormalVector( Element,ElementNodes,u,v,NormalSign(t) /= 0 )
              IF( NormalSign(t) < 0 ) Normal = -Normal
            ELSE
              Normal = NormalVector( Element,ElementNodes,u,v,.TRUE. )
            END IF
            flux = SUM(Normal(1:DIM) * Flow(1:DIM))

            IF( SaveFluxRange ) THEN
              Minimum = MIN(flux,Minimum)
              Maximum = MAX(flux,Maximum)
            END IF

            IF( PosOper ) flux = MAX( flux, 0.0_dp )
            IF( NegOper ) flux = MIN( flux, 0.0_dp )

            fluxes(bc) = fluxes(bc) + s * flux

          CASE ('convective flux')

            IF( ALLOCATED( NormalSign ) ) THEN
              Normal = NormalVector( Element,ElementNodes,u,v,NormalSign(t) /= 0 )
              IF( NormalSign(t) < 0 ) Normal = -Normal
            ELSE
              Normal = NormalVector( Element,ElementNodes,u,v,.TRUE. )
            END IF
            coeff = SUM( EnergyCoeff(1:n) * Basis(1:n))

            IF(PField) THEN
              uvw = [u,v,w]
              k = 0
              IF(NoDofs == 1) THEN
                CALL EvaluateVariableAtGivenPoint(k,Vals,Mesh,Var,Element=Element,LocalCoord=uvw)
                func = Vals(1)
                k = 0
                CALL EvaluateVariableAtGivenPoint(k,Vals,Mesh,VeloVar,Element=Element,LocalCoord=uvw)
                Flow(1:DIM) = coeff * func * Vals(1:DIM)
              ELSE
                IF( ComponentVar ) THEN
                  CALL EvaluateVariableAtGivenPoint(k,Vals,Mesh,Var,Var2,Var3,Element=Element,LocalCoord=uvw)
                ELSE
                  CALL EvaluateVariableAtGivenPoint(k,Vals,Mesh,Var,Element=Element,LocalCoord=uvw)
                END IF
                Flow(1:DIM) = coeff * Vals(1:DIM)
              END IF
            ELSE IF(NoDofs == 1) THEN
              DO j=1,DIM
                Flow(j) = coeff * SUM(LocalVectorSolution(1,1:n) * LocalVeloSolution(j,1:n)*Basis(1:n))
              END DO
            ELSE
              DO j=1,DIM
                Flow(j) = coeff * SUM(LocalVectorSolution(j,1:n)*Basis(1:n))
              END DO
            END IF

            flux = SUM( Normal(1:dim) * Flow(1:dim) )

            IF( SaveFluxRange ) THEN
              Minimum = MIN(flux,Minimum)
              Maximum = MAX(flux,Maximum)
            END IF

            ! Enable positive and negative flux integrals
            IF( PosOper ) flux = MAX( flux, 0.0_dp )
            IF( NegOper ) flux = MIN( flux, 0.0_dp )

            fluxes(bc) = fluxes(bc) + s * flux

          CASE ('boundary int','boundary int mean')

            coeff = SUM( EnergyCoeff(1:n) * Basis(1:n))

            IF(PField) THEN
              uvw = [u,v,w]
              k = 0
              CALL EvaluateVariableAtGivenPoint(k,Vals,Mesh,Var,Element=Element,LocalCoord=uvw)
              IF(NoDofs == 1) THEN
                flux = coeff * Vals(1)
              ELSE
                flux = coeff * SQRT( SUM( Vals(1:NoDofs)**2 ) )
              END IF
              IF( PosOper ) flux = MAX( flux, 0.0_dp )
              IF( NegOper ) flux = MIN( flux, 0.0_dp )
              fluxes(bc) = fluxes(bc) + s * flux
            ELSE IF(NoDofs == 1) THEN
              func = SUM( LocalVectorSolution(1,1:n) * Basis(1:n) )
              flux = coeff * func
              IF( PosOper ) flux = MAX( flux, 0.0_dp )
              IF( NegOper ) flux = MIN( flux, 0.0_dp )
              fluxes(bc) = fluxes(bc) + s * flux
            ELSE
              flux = 0.0_dp
              DO j=1,NoDofs
                flux = flux + SUM( Var % Values(NoDofs*(PermIndexes(1:n)-1)+j) * Basis(1:n) )**2
              END DO
              flux = coeff * SQRT( flux )
              IF( PosOper ) flux = MAX( flux, 0.0_dp )
              IF( NegOper ) flux = MIN( flux, 0.0_dp )
              fluxes(bc) = fluxes(bc) + s * flux
            END IF

          CASE ('area')
            coeff = SUM( EnergyCoeff(1:n) * Basis(1:n))
            fluxes(bc) = fluxes(bc) + s * coeff

         END SELECT

         areas(bc) = areas(bc) + s * coeff

        END DO

      END IF

    END DO

100 CONTINUE

    DEALLOCATE(PermIndexes)

  END SUBROUTINE BoundaryIntegrals

  !> Which one of the parents, left (1) or right (2), does the normal of a boundary element point
  !> out from? This is the convention of CheckNormalDirection: if there is no target body for the
  !> normal, it points out from the body with the larger index. The left parent is a matter of
  !> the mesh file, and may be in different bodies within the same boundary.
  !---------------------------------------------------------------------------------------------
  FUNCTION NormalParent(LBody, RBody, OutBody) RESULT(j)
    INTEGER :: LBody, RBody, OutBody, j

    j = 1
    IF( RBody <= 0 ) RETURN
    IF( LBody <= 0 ) THEN
      j = 2
    ELSE IF( OutBody > 0 ) THEN
      IF( LBody == OutBody ) j = 2
    ELSE IF( RBody > LBody ) THEN
      j = 2
    END IF
  END FUNCTION NormalParent


  !> How suitable is a parent element for the integration? Zero means that it cannot be used.
  !> The field must exist in the parent if its gradient etc. is needed there. Otherwise it is
  !> more important that the material of the parent has the coefficient.
  !---------------------------------------------------------------------------------------------
  FUNCTION ParentRank(Var, Permutated, Parent, NeedField, GotCoeff, CoeffName) RESULT(rank)
    TYPE(Variable_t), POINTER :: Var
    LOGICAL :: Permutated, NeedField, GotCoeff
    TYPE(Element_t), POINTER :: Parent
    CHARACTER(LEN=*) :: CoeffName
    INTEGER :: rank, i
    LOGICAL :: HasField, HasCoeff, Found

    rank = 0
    IF( .NOT. ASSOCIATED( Parent ) ) RETURN

    HasField = .TRUE.
    IF( Permutated ) HasField = ALL( Var % Perm(Parent % NodeIndexes) > 0 )
    IF( NeedField .AND. .NOT. HasField ) RETURN

    HasCoeff = .TRUE.
    IF( GotCoeff ) THEN
      HasCoeff = .FALSE.
      i = ListGetInteger( Model % Bodies(Parent % BodyId) % Values, 'Material', Found )
      IF( Found ) HasCoeff = ListCheckPresent( Model % Materials(i) % Values, CoeffName )
    END IF

    rank = 1
    IF( HasField ) rank = rank + 1
    IF( HasCoeff ) rank = rank + 2
  END FUNCTION ParentRank


  !> The parent element that gives the material, and for the fluxes also the field, when the body
  !> is not given: the one that the normal points out from, unless the other one suits better.
  !---------------------------------------------------------------------------------------------
  FUNCTION IntegralParent(Var, Permutated, Element, NeedField, GotCoeff, CoeffName) RESULT(Parent)
    TYPE(Variable_t), POINTER :: Var
    LOGICAL :: Permutated, NeedField, GotCoeff
    CHARACTER(LEN=*) :: CoeffName
    TYPE(Element_t), POINTER :: Element, Parent
    INTEGER :: j, Body(2), Rank(2)

    Body = 0
    IF( ASSOCIATED( Element % BoundaryInfo % Left ) ) Body(1) = Element % BoundaryInfo % Left % BodyId
    IF( ASSOCIATED( Element % BoundaryInfo % Right ) ) Body(2) = Element % BoundaryInfo % Right % BodyId
    Rank(1) = ParentRank(Var, Permutated, Element % BoundaryInfo % Left, NeedField, GotCoeff, CoeffName)
    Rank(2) = ParentRank(Var, Permutated, Element % BoundaryInfo % Right, NeedField, GotCoeff, CoeffName)

    j = NormalParent( Body(1), Body(2), Element % BoundaryInfo % OutBody )
    IF( Rank(3-j) > Rank(j) ) j = 3-j

    Parent => NULL()
    IF( Rank(j) == 0 ) RETURN
    IF( j == 1 ) THEN
      Parent => Element % BoundaryInfo % Left
    ELSE
      Parent => Element % BoundaryInfo % Right
    END IF
  END FUNCTION IntegralParent

  !> When a boundary follows the interface of the partitions, both of them may have the same
  !> boundary element, each with only its own parent element. Integrate such an element only
  !> once, in the partition having the parent that is used in a serial run. The direction
  !> of the normal depends on both of the parents: NormalSign tells whether the normal given by
  !> the local parent is as in serial (1), opposite (-1), or should not be checked at all (0).
  !---------------------------------------------------------------------------------------------
  SUBROUTINE SetCountedElements(Var, Permutated, OperName, GotCoeff, CoeffName, CountElem, NormalSign)
    TYPE(Variable_t), POINTER :: Var
    LOGICAL :: Permutated, GotCoeff
    CHARACTER(LEN=*) :: OperName, CoeffName
    LOGICAL, ALLOCATABLE :: CountElem(:)
    INTEGER, ALLOCATABLE :: NormalSign(:)

    INTEGER :: t, i, j, jn, k, l, n, nc, ntot, bc, FluxBody, Phase, Id
    INTEGER, ALLOCATABLE :: Head(:), Next(:), Ind(:), Body(:,:), Part(:,:), Pid(:,:), Rank(:,:)
    LOGICAL :: Found, NodesOk, NeedParent, Both
    LOGICAL, ALLOCATABLE :: Ordered(:)
    REAL(KIND=dp) :: x
    REAL(KIND=dp), ALLOCATABLE :: Keys(:,:), AllKeys(:,:)
    TYPE(Element_t), POINTER :: Element, Parent

    n = Mesh % NumberOfBoundaryElements
    ALLOCATE( CountElem(n), NormalSign(n), Keys(12,n), Ind(n) )
    CountElem = .TRUE.
    NormalSign = 1

    ! The fluxes need a parent where the field is known, the others just the boundary nodes.
    NeedParent = ( OperName == 'diffusive flux' .OR. OperName == 'convective flux' )

    ! An element is identified by its constraint and the ordered global indexes of its corners.
    ! 1-4: corners, 5: constraint, 6: partition, 7-8: bodies of the left and right parent,
    ! 9-10: suitability of the left and right parent, see ParentRank, 11-12: indexes of the parents
    nc = 0
    DO t=1,n
      Element => Mesh % Elements(Mesh % NumberOfBulkElements+t)
      IF( ForeignBoundaryElement( Element ) ) THEN
        ! A copy of a radiation surface, integrated by its owner
        CountElem(t) = .FALSE.
        CYCLE
      END IF
      IF( Element % TYPE % ElementCode < 200 ) CYCLE
      IF( .NOT. ALL( Mesh % ParallelInfo % GInterface(Element % NodeIndexes) ) ) CYCLE
      nc = nc + 1
      Ind(nc) = t
      Keys(:,nc) = 0.0_dp
      DO i=1,MIN( 4, Element % TYPE % ElementCode / 100 )
        x = Mesh % ParallelInfo % GlobalDOFs(Element % NodeIndexes(i))
        k = i
        DO WHILE( k > 1 )
          IF( Keys(k-1,nc) <= x ) EXIT
          Keys(k,nc) = Keys(k-1,nc)
          k = k-1
        END DO
        Keys(k,nc) = x
      END DO
      Keys(5,nc) = Element % BoundaryInfo % Constraint
      Keys(6,nc) = ParEnv % MyPe

      NodesOk = .TRUE.
      IF( Permutated ) NodesOk = ALL( Var % Perm(Element % NodeIndexes) > 0 )
      DO i=1,2
        IF( i==1 ) THEN
          Parent => Element % BoundaryInfo % Left
        ELSE
          Parent => Element % BoundaryInfo % Right
        END IF
        IF( .NOT. ASSOCIATED( Parent ) ) CYCLE
        Keys(6+i,nc) = Parent % BodyId
        Keys(10+i,nc) = Parent % GElementIndex
        IF( NodesOk ) Keys(8+i,nc) = ParentRank(Var, Permutated, Parent, NeedParent, GotCoeff, CoeffName)
      END DO
    END DO

    ntot = nc
    ALLOCATE( AllKeys(12,nc) )
    AllKeys = Keys(:,1:nc)
    CALL SplitFEMParallelBegin( Mesh )
    CALL GatherSegmentData( ntot, AllKeys )
    CALL SplitFEMParallelEnd()
    IF( nc == 0 ) RETURN

    ! Own elements in linked lists, for a fast search
    ALLOCATE( Head(0:nc-1), Next(nc) )
    Head = 0
    DO i=1,nc
      k = MODULO( NINT(Keys(1,i)), nc )
      Next(i) = Head(k)
      Head(k) = i
    END DO

    ! Collect the two parents of each own element: their bodies, and the first partition able to
    ! integrate using them. If some partition has both parents it also knows their order.
    ALLOCATE( Body(2,nc), Part(2,nc), Pid(2,nc), Rank(2,nc), Ordered(nc) )
    Body = 0
    Rank = 0
    Part = -1
    Pid = 0
    Ordered = .FALSE.
    DO Phase=1,2
      DO t=1,ntot
        Both = ALL( AllKeys(7:8,t) > 0.5_dp )
        IF( Both .NEQV. (Phase==1) ) CYCLE

        i = Head( MODULO( NINT(AllKeys(1,t)), nc ) )
        DO WHILE( i > 0 )
          IF( ALL( Keys(1:5,i) == AllKeys(1:5,t) ) ) THEN
            IF( Both ) Ordered(i) = .TRUE.
            DO j=1,2
              IF( AllKeys(6+j,t) < 0.5_dp ) CYCLE
              Id = NINT(AllKeys(10+j,t))
              ! Is this parent already known, and if not is there room for it?
              l = 0
              DO k=1,2
                IF( l == 0 .AND. Body(k,i) > 0 .AND. Id > 0 .AND. Pid(k,i) == Id ) l = k
              END DO
              DO k=1,2
                IF( l == 0 .AND. Body(k,i) == 0 ) l = k
              END DO
              IF( l == 0 ) CYCLE
              Body(l,i) = NINT(AllKeys(6+j,t))
              Pid(l,i) = Id

              ! The most suitable, and of those the first partition
              k = NINT(AllKeys(8+j,t))
              IF( k == 0 .OR. k < Rank(l,i) ) CYCLE
              IF( k > Rank(l,i) .OR. NINT(AllKeys(6,t)) < Part(l,i) ) Part(l,i) = NINT(AllKeys(6,t))
              Rank(l,i) = k
            END DO
          END IF
          i = Next(i)
        END DO
      END DO
    END DO

    ! A single parent is always the left one when the mesh is read, so the original order is not
    ! known if nobody has both of them. Normally the parent with the smaller index is the left one.
    DO i=1,nc
      IF( Ordered(i) .OR. Body(2,i) == 0 .OR. Pid(1,i) <= Pid(2,i) ) CYCLE
      Body(:,i) = Body([2,1],i)
      Part(:,i) = Part([2,1],i)
      Pid(:,i) = Pid([2,1],i)
      Rank(:,i) = Rank([2,1],i)
    END DO

    DO i=1,nc
      Element => Mesh % Elements(Mesh % NumberOfBulkElements+Ind(i))

      ! The parent to be used, see IntegralParent
      jn = NormalParent( Body(1,i), Body(2,i), Element % BoundaryInfo % OutBody )
      j = jn
      IF( Rank(3-j,i) > Rank(j,i) ) j = 3-j
      IF( NeedParent ) THEN
        FluxBody = 0
        bc = ElementBCIndex( Element )
        IF( bc > 0 ) FluxBody = ListGetInteger( Model % BCs(bc) % Values,'Flux Integrate Body', Found )
        IF( FluxBody > 0 ) THEN
          IF( Body(1,i) == FluxBody ) THEN
            j = 1
          ELSE IF( Body(2,i) == FluxBody ) THEN
            j = 2
          END IF
        END IF
      END IF

      ! Nobody has a proper parent, leave the case for the integration to deal with
      IF( Part(j,i) < 0 ) CYCLE

      CountElem(Ind(i)) = ( Part(j,i) == ParEnv % MyPe )

      ! If both parents are here the normal is already as in serial.
      IF( Body(1,i) == 0 .OR. Body(2,i) == 0 ) CYCLE
      IF( NINT(Keys(7,i)) > 0 .AND. NINT(Keys(8,i)) > 0 ) CYCLE

      ! With just one parent the normal points out from it, unless it is the target body.
      k = Element % BoundaryInfo % OutBody
      IF( Body(1,i) == Body(2,i) .AND. k <= 0 ) THEN
        ! No preferred direction within a body
        NormalSign(Ind(i)) = 0
      ELSE IF( ( Body(j,i) /= k ) .NEQV. ( j == jn ) ) THEN
        NormalSign(Ind(i)) = -1
      END IF
    END DO
  END SUBROUTINE SetCountedElements


!------------------------------------------------------------------------------
! Take nodal sum over given boundaries
!------------------------------------------------------------------------------

  SUBROUTINE BoundaryStatistics(Var, OperName, GotCoeff, &
      CoeffName, fluxes, fluxescomputed)

    TYPE(Variable_t), POINTER :: Var
    CHARACTER(LEN=MAX_NAME_LEN) :: OperName, CoeffName
    LOGICAL :: GotCoeff, FindMinMax
    REAL(KIND=dp) :: fluxes(:), val
    INTEGER :: fluxescomputed(:)
    LOGICAL, ALLOCATABLE :: nodescomputed(:), CountNode(:)
    TYPE(Element_t), POINTER :: Element, Parent
    TYPE(ValueList_t), POINTER :: Material
    LOGICAL :: Stat, Permutated, NodalVar
    INTEGER :: i,j,j2,k,p,q,t,DIM,bc,n,nd,hits,istat
    INTEGER, TARGET :: Indexes(MAX(100,Mesh % MaxElementDOFs))
    LOGICAL :: Sampled
    INTEGER :: npoints
    REAL(KIND=dp), ALLOCATABLE :: xs(:)

    IF( ASSOCIATED( Var % Perm ) ) THEN
      n = SIZE( Var % Perm )
    ELSE
      n = Mesh % NumberOfNodes
    END IF
    ALLOCATE(NodesComputed(n),STAT=istat)
    IF( istat /= 0 ) CALL Fatal('BoundaryStatistics','Memory allocation error')

    NodesComputed = .FALSE.
    hits = 0

    NoDofs = Var % Dofs
    Permutated = ASSOCIATED(Var % Perm)
    FindMinMax = .FALSE.

    SELECT CASE(OperName)

    CASE('boundary sum','boundary dofs','boundary mean')
      fluxes = 0.0_dp

    CASE('boundary min','boundary min abs')
      fluxes = HUGE( val )
      FindMinMax = .TRUE.

    CASE('boundary max')
      fluxes = -HUGE( val )
      FindMinMax = .TRUE.

    CASE('boundary max abs')
      fluxes = 0.0_dp
      FindMinMax = .TRUE.

    CASE DEFAULT
      CALL Warn(Caller,'Unknown statistical operator')

    END SELECT


    ! The extreme values are not found from the coefficients of the p-basis
    Sampled = .FALSE.
    IF( FindMinMax ) Sampled = IsPField(Var)
    IF( Sampled ) CALL UseSolverOfVariable(Var)

    IF( ParallelReduce .AND. IsParallel .AND. .NOT. FindMinMax ) CALL SetCountedNodes(Var, CountNode)

    DO t = Mesh % NumberOfBulkElements+1, Mesh % NumberOfBulkElements &
        + Mesh % NumberOfBoundaryElements

      Element => Mesh % Elements(t)
      Model % CurrentElement => Mesh % Elements(t)

      n = Element % TYPE % NumberOfNodes
      IF( Var % TYPE == variable_on_nodes_on_elements )  THEN
        NodeIndexes => Element % NodeIndexes
        nd = n
        NodalVar = .TRUE.
      ELSE
        ! Do we have p-elements
        IF( ASSOCIATED( Var % Solver ) ) THEN
          nd = mGetElementDOFs( Indexes, Element, Var % Solver)
        ELSE
          nd = mGetElementDOFs( Indexes, Element )
        END IF
        NodeIndexes => Indexes
        NodalVar = .FALSE.
        IF( Sampled ) nd = n
      END IF

      DO bc=1, Model % NumberOfBCs

        IF ( Model % BCs(bc) % Tag /= Element % BoundaryInfo % Constraint ) CYCLE
        IF(.NOT. ListGetLogical(Model % BCs(bc) % Values, MaskName, gotIt ) ) CYCLE

        hits = hits + 1

        IF( Sampled ) THEN
          IF( ALL( Var % Perm( Element % NodeIndexes ) > 0 ) ) THEN
            CALL SampleElement(Var, Element, npoints, xs)
            DO i=1,npoints
              CALL UpdateMinMax( OperName, xs(i), fluxes(1) )
            END DO
          END IF
        END IF

        DO i=1,nd
          j = NodeIndexes(i)

          j2 = j
          IF( Permutated ) j2 = Var % Perm(j)
          IF( j2 == 0) CYCLE
          IF( nodescomputed(j2) ) CYCLE


          ! Sum up each dof only once
          IF( .NOT. FindMinMax .AND. IsParallel ) THEN
            IF( ALLOCATED( CountNode ) .AND. j <= Mesh % NumberOfNodes ) THEN
              IF( .NOT. CountNode(j) ) CYCLE
            ELSE IF( ASSOCIATED( Var % Solver ) ) THEN
              IF( .NOT. OwnedDof(Var, Var % Perm, j) ) CYCLE
            END IF
          END IF

          IF( NoDofs == 1 ) THEN
            val = Var % Values(j2)
          ELSE
            val = 0.0_dp
            DO k=1,NoDofs
              val = val + Var % Values(NoDofs*(j2-1)+k)**2
            END DO
            val = SQRT( val )
          END IF


          IF(FindMinMax) THEN
            CALL UpdateMinMax( OperName, val, fluxes(1) )
          ELSE
            fluxes(1) = fluxes(1) + val
          END IF

          nodescomputed(j2) = .TRUE.
          fluxescomputed(1) = fluxescomputed(1) + 1
        END DO
      END DO
    END DO


    IF( Sampled ) CALL RestoreSolver()

    SELECT CASE(OperName)

    CASE('boundary dofs')
      fluxes = 1.0 * fluxescomputed

    END SELECT

  END SUBROUTINE BoundaryStatistics

  !> Set the partition where each node of the active boundaries is counted. The owner of the node
  !> will not do since it does not necessarily have any element of the boundary. Hence we use the
  !> first partition that has one.
  !---------------------------------------------------------------------------------------------
  SUBROUTINE SetCountedNodes(Var, CountNode)
    TYPE(Variable_t), POINTER :: Var
    LOGICAL, ALLOCATABLE :: CountNode(:)

    INTEGER :: i, j, k, t, bc, nc, ntot
    INTEGER, ALLOCATABLE :: Head(:), Next(:), Ind(:)
    REAL(KIND=dp), ALLOCATABLE :: Keys(:,:)
    TYPE(Element_t), POINTER :: Element

    ALLOCATE( CountNode(Mesh % NumberOfNodes) )
    CountNode = .FALSE.

    DO t = Mesh % NumberOfBulkElements+1, Mesh % NumberOfBulkElements &
        + Mesh % NumberOfBoundaryElements
      Element => Mesh % Elements(t)
      IF( ForeignBoundaryElement( Element ) ) CYCLE
      DO bc=1, Model % NumberOfBCs
        IF ( Model % BCs(bc) % Tag /= Element % BoundaryInfo % Constraint ) CYCLE
        IF(.NOT. ListGetLogical(Model % BCs(bc) % Values, MaskName, gotIt ) ) CYCLE
        DO i=1, Element % TYPE % NumberOfNodes
          j = Element % NodeIndexes(i)
          IF( ASSOCIATED( Var % Perm ) ) THEN
            IF( Var % Perm(j) == 0 ) CYCLE
          END IF
          CountNode(j) = .TRUE.
        END DO
      END DO
    END DO

    ! The nodes that may be in other partitions too: global index and partition
    nc = COUNT( CountNode .AND. Mesh % ParallelInfo % GInterface(1:Mesh % NumberOfNodes) )
    ALLOCATE( Keys(2,nc), Ind(nc) )
    nc = 0
    DO i=1,Mesh % NumberOfNodes
      IF( .NOT. ( CountNode(i) .AND. Mesh % ParallelInfo % GInterface(i) ) ) CYCLE
      nc = nc + 1
      Ind(nc) = i
      Keys(1,nc) = Mesh % ParallelInfo % GlobalDOFs(i)
      Keys(2,nc) = ParEnv % MyPe
    END DO

    ntot = nc
    CALL SplitFEMParallelBegin( Mesh )
    CALL GatherSegmentData( ntot, Keys )
    CALL SplitFEMParallelEnd()
    IF( nc == 0 ) RETURN

    ! Own nodes in linked lists, for a fast search
    ALLOCATE( Head(0:nc-1), Next(nc) )
    Head = 0
    DO i=1,nc
      k = MODULO( Mesh % ParallelInfo % GlobalDOFs(Ind(i)), nc )
      Next(i) = Head(k)
      Head(k) = i
    END DO

    DO t=1,ntot
      IF( NINT(Keys(2,t)) >= ParEnv % MyPe ) CYCLE
      k = NINT(Keys(1,t))
      i = Head( MODULO( k, nc ) )
      DO WHILE( i > 0 )
        IF( Mesh % ParallelInfo % GlobalDOFs(Ind(i)) == k ) CountNode(Ind(i)) = .FALSE.
        i = Next(i)
      END DO
    END DO
  END SUBROUTINE SetCountedNodes

  !> Update the extreme value of a "boundary min" etc. operator
  SUBROUTINE UpdateMinMax(OperName, val, extreme)
    CHARACTER(LEN=*) :: OperName
    REAL(KIND=dp) :: val, extreme

    SELECT CASE(OperName)
    CASE('boundary min')
      extreme = MIN( val, extreme )
    CASE('boundary max')
      extreme = MAX( val, extreme )
    CASE('boundary min abs')
      IF(ABS(val) < ABS(extreme)) extreme = val
    CASE('boundary max abs')
      IF(ABS(val) > ABS(extreme)) extreme = val
    END SELECT
  END SUBROUTINE UpdateMinMax


!------------------------------------------------------------------------------


  SUBROUTINE PolylineIntegrals(Var, OperName, GotCoeff, &
      CoeffName, fluxes, areas, fluxescomputed)

    TYPE(Variable_t), POINTER :: Var
    CHARACTER(LEN=MAX_NAME_LEN) :: OperName, CoeffName
    LOGICAL :: GotCoeff
    REAL(KIND=dp) :: fluxes(:),areas(:)
    INTEGER :: fluxescomputed(:)

    TYPE(Variable_t), POINTER :: VeloVar
    TYPE(Element_t), POINTER :: Parent
    TYPE(ValueList_t), POINTER :: Material
    REAL(KIND=dp) :: ParentBasis(Model % MaxElementNodes), Vals(100), &
        EnergyTensor(3,3,Model % MaxElementNodes), EnergyCoeff(Model % MaxElementNodes)
    REAL(KIND=dp) :: LineStart(3), LineVec(3), LineLen, Normal(3), Point(3), uvw(3), &
        Grad(3), Flow(3), DetJ, t0, t1, s, coeff, flux
    REAL(KIND=DP), POINTER :: Pwrk(:,:,:)
    INTEGER, POINTER :: ParentIndexes(:), PermIndexes(:)
    INTEGER, ALLOCATABLE :: OnLine(:,:)
    LOGICAL :: Stat, GotIt
    INTEGER :: t,i,j,k,DIM,NoDofs,pn,np,Line,NoSides,Side
    TYPE(GaussIntegrationPoints_t) :: IntegStuff
    TYPE(Nodes_t), SAVE :: ParentNodes

    CALL Info('PolylineIntegrals','OPERATOR: '//TRIM(OperName),Level=8)

    DIM = CoordinateSystemDimension()

    fluxes = 0.0_dp
    areas = 0.0_dp

    NoDofs = Var % Dofs
    VeloVar => NULL()

    ! A vector given by its components, as in BoundaryIntegrals
    IF( ComponentVar .AND. NoDofs == 1 .AND. OperName == 'convective flux' ) THEN
      IF( ASSOCIATED( Var2 ) ) NoDofs = 2
      IF( ASSOCIATED( Var3 ) ) NoDofs = 3
    END IF

    SELECT CASE(OperName)

    CASE('diffusive flux')
      IF(NoDofs /= 1) THEN
        CALL Warn(Caller,'diffusive flux & NoDofs /= 1?')
        RETURN
      END IF

    CASE ('convective flux')
      IF(NoDofs == 1) THEN
        VeloVar => VariableGet( Mesh % Variables,'Flow Solution')
        IF( .NOT. ASSOCIATED( VeloVar ) ) THEN
          CALL Fatal(Caller,'For convective flux of a scalar we need the convective field!')
        END IF
      ELSE IF(NoDofs < DIM) THEN
        CALL Warn(Caller,'convective flux & NoDofs < DIM?')
        RETURN
      END IF

    CASE ('area','boundary int','boundary int mean')

    CASE DEFAULT
      CALL Warn(Caller,'Unknown physical operator')
      RETURN

    END SELECT

    ALLOCATE( OnLine(Mesh % NumberOfNodes,2) )

!   /* Go through the line segments */
    DO Line = 1,NoLines

      LineStart = 0.0_dp
      LineVec = 0.0_dp
      k = MIN(3,SIZE(LineCoordinates,2))
      LineStart(1:k) = LineCoordinates(2*Line-1,1:k)
      LineVec(1:k) = LineCoordinates(2*Line,1:k) - LineStart(1:k)
      LineLen = SQRT(SUM(LineVec**2))
      IF( LineLen < TINY(LineLen) ) CYCLE

      ! The normal points to the right when going from the 1st to the 2nd point
      Normal = 0.0_dp
      Normal(1) = LineVec(2) / LineLen
      Normal(2) = -LineVec(1) / LineLen

      OnLine = 0

      DO t = 1, Mesh % NumberOfBulkElements

        Parent => Mesh % Elements(t)
        Model % CurrentElement => Parent

        ! Skip halo elements, they are owned and integrated by another partition.
        IF( ParEnv % PEs > 1 ) THEN
          IF( Parent % PartIndex /= ParEnv % MyPe ) CYCLE
        END IF

        NoSides = Parent % TYPE % ElementCode / 100
        IF(NoSides < 3 .OR. NoSides > 4) CYCLE

        pn = Parent % TYPE % NumberOfNodes
        ParentIndexes => Parent % NodeIndexes

        IF( OperName /= 'area' .AND. ASSOCIATED(Var % Perm) ) THEN
          PermIndexes => ParentIndexes
          IF( Var % TYPE == Variable_on_nodes_on_elements ) PermIndexes => Parent % DGIndexes
          IF(.NOT. ASSOCIATED( PermIndexes ) ) CYCLE
          IF( ANY( Var % Perm(PermIndexes) == 0 ) ) CYCLE
        END IF

        CALL CopyElementNodesFromMesh( ParentNodes, Mesh, pn, ParentIndexes)

        ! The part of the line within the element
        CALL ClipLineToElement( ParentNodes, NoSides, LineStart, LineVec, t0, t1, Side )
        IF( t1 - t0 < 1.0e-8_dp ) CYCLE

        ! If the line goes along the side of the element the other element would
        ! give the same contribution again.
        IF( Side > 0 ) THEN
          IF( SideAlreadyDone( OnLine, ParentIndexes(Side), ParentIndexes(MOD(Side,NoSides)+1) ) ) CYCLE
        END IF

        fluxescomputed(Line) = fluxescomputed(Line) + 1

        EnergyTensor = 0.0_dp
        DO i=1,3
          EnergyTensor(i,i,1:pn) = 1.0_dp
        END DO
        EnergyCoeff(1:pn) = 1.0_dp

        IF( GotCoeff ) THEN
          Material => GetMaterial( Parent, GotIt )
          IF( .NOT. GotIt ) CALL Fatal(Caller,'No material to give the coefficient for polyline integral')
          IF( OperName == 'diffusive flux' ) THEN
            Pwrk => NULL()
            CALL ListGetRealArray( Material, CoeffName, Pwrk, pn, ParentIndexes, GotIt )
            IF( GotIt ) THEN
              EnergyTensor = 0.0_dp
              IF ( SIZE(Pwrk,1) == 1 ) THEN
                DO i=1,3
                  EnergyTensor( i,i,1:pn ) = Pwrk( 1,1,1:pn )
                END DO
              ELSE IF ( SIZE(Pwrk,2) == 1 ) THEN
                DO i=1,MIN(3,SIZE(Pwrk,1))
                  EnergyTensor(i,i,1:pn) = Pwrk(i,1,1:pn)
                END DO
              ELSE
                DO i=1,MIN(3,SIZE(Pwrk,1))
                  DO j=1,MIN(3,SIZE(Pwrk,2))
                    EnergyTensor( i,j,1:pn ) = Pwrk(i,j,1:pn)
                  END DO
                END DO
              END IF
            END IF
            IF( ASSOCIATED(Pwrk) ) DEALLOCATE( Pwrk )
          ELSE
            EnergyCoeff(1:pn) = ListGetReal( Material, CoeffName, pn, ParentIndexes, GotIt )
            IF(.NOT. GotIt) EnergyCoeff(1:pn) = 1.0_dp
          END IF
        END IF

!------------------------------------------------------------------------------
!    Numerical integration. In a quadrilateral the field of degree p may be of degree
!    2p along the line, and then there is the coefficient and the axisymmetric weight.
!------------------------------------------------------------------------------
        np = Parent % TYPE % BasisFunctionDegree
        IF( IsPField(Var) ) np = MAX( np, MAXVAL(Var % Solver % Def_Dofs(:,:,6)) )
        IntegStuff = GaussPoints1D( MIN( np+2, 13 ) )

        DO i=1,IntegStuff % n
          s = t0 + (t1-t0) * (1.0_dp + IntegStuff % u(i)) / 2
          Point = LineStart + s * LineVec

          s = IntegStuff % s(i) * LineLen * (t1-t0) / 2
          IF(CurrentCoordinateSystem() /= Cartesian ) s = 2._dp * PI * Point(1) * s

          ! The field variables must be evaluated using the basis of the parent element.
          IF( .NOT. PointInElement( Parent, ParentNodes, Point, uvw ) ) THEN
            CALL Warn('PolylineIntegrals','The point should be in the element by construction!')
            CYCLE
          END IF

          stat = ElementInfo( Parent,ParentNodes,uvw(1),uvw(2),uvw(3),DetJ,ParentBasis)

          coeff = SUM( EnergyCoeff(1:pn) * ParentBasis(1:pn) )

          k = 0
          Vals(1:3) = 0.0_dp

          SELECT CASE(OperName)

          CASE ('diffusive flux')
            CALL EvaluateVariableAtGivenPoint(k,Vals,Mesh,Var,Element=Parent,LocalCoord=uvw,&
                DoGrad=.TRUE.)
            Grad = 0.0_dp
            Grad(1:DIM) = Vals(1:DIM)
            DO j = 1, 3
              Flow(j) = 0.0_dp
              DO k = 1, 3
                Flow(j) = Flow(j) + SUM( EnergyTensor(j,k,1:pn) * ParentBasis(1:pn) ) * Grad(k)
              END DO
            END DO
            flux = SUM( Normal * Flow )

          CASE ('convective flux')
            Flow = 0.0_dp
            IF(NoDofs == 1) THEN
              CALL EvaluateVariableAtGivenPoint(k,Vals,Mesh,Var,Element=Parent,LocalCoord=uvw)
              flux = Vals(1)
              k = 0
              CALL EvaluateVariableAtGivenPoint(k,Vals,Mesh,VeloVar,Element=Parent,LocalCoord=uvw)
              Flow(1:DIM) = flux * Vals(1:DIM)
            ELSE
              IF( ComponentVar ) THEN
                CALL EvaluateVariableAtGivenPoint(k,Vals,Mesh,Var,Var2,Var3,Element=Parent,LocalCoord=uvw)
              ELSE
                CALL EvaluateVariableAtGivenPoint(k,Vals,Mesh,Var,Element=Parent,LocalCoord=uvw)
              END IF
              Flow(1:DIM) = Vals(1:DIM)
            END IF
            flux = coeff * SUM( Normal * Flow )

          CASE ('boundary int','boundary int mean')
            CALL EvaluateVariableAtGivenPoint(k,Vals,Mesh,Var,Element=Parent,LocalCoord=uvw)
            IF(NoDofs == 1) THEN
              flux = coeff * Vals(1)
            ELSE
              flux = coeff * SQRT( SUM( Vals(1:NoDofs)**2 ) )
            END IF

          CASE ('area')
            flux = coeff

          END SELECT

          IF( PosOper ) flux = MAX( flux, 0.0_dp )
          IF( NegOper ) flux = MIN( flux, 0.0_dp )

          fluxes(Line) = fluxes(Line) + s * flux
          areas(Line) = areas(Line) + s * coeff
        END DO

      END DO

    END DO

  END SUBROUTINE PolylineIntegrals


  !> Has the line already been integrated along this side? If not, mark it as done.
  !> The nodes on a line have at most two neighbours on it.
  FUNCTION SideAlreadyDone( OnLine, n1, n2 ) RESULT ( Done )
    INTEGER :: OnLine(:,:), n1, n2
    LOGICAL :: Done
    INTEGER :: i, j

    Done = ANY( OnLine(n1,:) == n2 )
    IF( Done ) RETURN

    i = MERGE( 1, 2, OnLine(n1,1) == 0 )
    OnLine(n1,i) = n2
    i = MERGE( 1, 2, OnLine(n2,1) == 0 )
    OnLine(n2,i) = n1

    ! On a partition interface the side is integrated by the partition with the lowest rank,
    ! unless both elements are here.
    IF( ParEnv % PEs == 1 .OR. .NOT. ParallelReduce ) RETURN
    IF( .NOT. ASSOCIATED( Mesh % ParallelInfo % GInterface ) ) RETURN
    IF( .NOT. ALL( Mesh % ParallelInfo % GInterface([n1,n2]) ) ) RETURN

    DO i=1, SIZE( Mesh % ParallelInfo % NeighbourList(n1) % Neighbours )
      j = Mesh % ParallelInfo % NeighbourList(n1) % Neighbours(i)
      IF( j >= ParEnv % MyPe ) CYCLE
      IF( ANY( Mesh % ParallelInfo % NeighbourList(n2) % Neighbours == j ) ) Done = .TRUE.
    END DO
    IF( .NOT. Done ) RETURN

    j = 0
    DO i=1, Mesh % NumberOfBulkElements
      IF( Mesh % Elements(i) % PartIndex /= ParEnv % MyPe ) CYCLE
      IF( ANY( Mesh % Elements(i) % NodeIndexes == n1 ) ) THEN
        IF( ANY( Mesh % Elements(i) % NodeIndexes == n2 ) ) j = j + 1
      END IF
    END DO
    IF( j > 1 ) Done = .FALSE.
  END FUNCTION SideAlreadyDone


  !> The part [t0,t1] of the line x=LineStart+t*LineVec, 0<=t<=1, that is within a triangle or
  !> a quadrilateral in the xy-plane. If the line goes along a side of the element
  !> also the side is returned, otherwise it is zero.
  !------------------------------------------------------------------------------
  SUBROUTINE ClipLineToElement( Nodes, NoSides, LineStart, LineVec, t0, t1, OnSide )
    TYPE(Nodes_t) :: Nodes
    INTEGER :: NoSides, OnSide
    REAL(KIND=dp) :: LineStart(3), LineVec(3), t0, t1

    REAL(KIND=dp), PARAMETER :: eps = 1.0e-8_dp
    REAL(KIND=dp) :: x(5), y(5), area, h, d0, d1
    INTEGER :: i

    OnSide = 0
    t0 = 0.0_dp
    t1 = 1.0_dp

    x(1:NoSides) = Nodes % x(1:NoSides) - LineStart(1)
    y(1:NoSides) = Nodes % y(1:NoSides) - LineStart(2)
    x(NoSides+1) = x(1)
    y(NoSides+1) = y(1)

    ! The sign tells the orientation of the element
    area = SUM( x(1:NoSides) * y(2:NoSides+1) - x(2:NoSides+1) * y(1:NoSides) )

    DO i=1,NoSides
      h = SQRT( (x(i+1)-x(i))**2 + (y(i+1)-y(i))**2 )

      ! The distances of the line ends from the side, positive being inside.
      d0 = ( (y(i+1)-y(i)) * x(i) - (x(i+1)-x(i)) * y(i) ) * SIGN(1.0_dp,area) / h
      d1 = d0 + ( (x(i+1)-x(i)) * LineVec(2) - (y(i+1)-y(i)) * LineVec(1) ) * &
          SIGN(1.0_dp,area) / h

      IF( ABS(d1-d0) <= eps * SQRT( SUM( LineVec(1:2)**2 ) ) ) THEN
        ! The line is parallel to the side
        IF( ABS(d0) <= eps * h ) THEN
          OnSide = i
        ELSE IF( d0 < 0.0_dp ) THEN
          t1 = t0
          RETURN
        END IF
      ELSE IF( d1 > d0 ) THEN
        t0 = MAX( t0, d0 / (d0-d1) )
      ELSE
        t1 = MIN( t1, d0 / (d0-d1) )
      END IF
    END DO
  END SUBROUTINE ClipLineToElement



  SUBROUTINE SetPseudoNorm()
    LOGICAL :: GotNorm
    REAL(KIND=dp) :: c
    REAL(KIND=dp), POINTER :: RefVals(:,:)

    GotNorm = .FALSE.

    NormInd = 0
    Name = ListGetString( Params,'Show Norm Name',GotIt)
    IF(GotIt) THEN
      DO No=1,NoValues
        ! With "Parallel Reduce" the name of a reduced value has a suffix, e.g. " : mpi_max"
        IF( TRIM(Name) == TRIM(ValueNames(No)) .OR. &
            INDEX( ValueNames(No), TRIM(Name)//' : mpi_' ) == 1 ) THEN
          NormInd = No
          CALL Info(Caller,'Associating scalar '//I2S(No)//' to norm!',Level=8)
          EXIT
        END IF
      END DO
      IF(NormInd == 0 ) THEN
        CALL Warn(Caller,'Could not find scalar for norm: '//TRIM(Name))
      END IF
    ELSE
      NormInd = ListGetInteger( Params,'Show Norm Index',GotIt)
    END IF

    IF( NormInd > 0 .AND. NormInd <= NoValues ) THEN
      Norm = Values( NormInd )
      GotNorm = .TRUE.

      Name = ListGetString( Params, 'Equation',GotIt)
      IF(.NOT. GotIt) Name = Caller

    ELSE IF( ListCheckPresent( Params,'Reference Values') ) THEN
      RefVals => ListGetConstRealArray( Params,'Reference Values')
      n = SIZE( RefVals, 1 )
      IF( n > NoValues ) THEN
        CALL Fatal('SaveScalars','Size of "Reference Values" bigger than computed values!')
      END IF
      Norm = 0.0_dp
      DO i=1,n
        IF( ABS(RefVals(i,1)) > EPSILON(c) ) THEN
          c = Values(i) / RefVals(i,1)
          c = MAX( c, 1.0_dp /c )
        ELSE
          c = 1.0_dp + ABS(Values(i))
        END IF
        Norm = Norm + c
      END DO
      Norm = Norm / n
      GotNorm = .TRUE.

      ! By construction the reference norm is 1.
      CALL ListAddNewConstReal( Params,'Reference Norm',1.0_dp)

      IF( InfoActive(20 ) ) THEN
        PRINT *,'Reference  for SaveScalars:'
        PRINT *,'ThisResults:',Values(1:n)
        PRINT *,'RefResults:',RefVals(1:n,1)
      END IF
    END IF

    IF( GotNorm ) THEN
      Solver % Variable % Values = Norm
      Solver % Variable % Norm = ABS( Norm )

      ! Here the name is ComputeChange in order to get the change also to ElmerGUI
      ! albeit in a very dirty style. One could also edit ElmerGUI....
      WRITE( Message, '(a,g15.8,g15.8,a)') &
          'SS (ITER=1) (NRM,RELC): (',Norm, Change,&
          ' ) :: '//TRIM( Name )
      CALL Info( 'ComputeChange', Message, Level=3 )
    END IF

  END SUBROUTINE SetPseudoNorm


!------------------------------------------------------------------------------
END SUBROUTINE SaveScalars
!------------------------------------------------------------------------------

!> \}

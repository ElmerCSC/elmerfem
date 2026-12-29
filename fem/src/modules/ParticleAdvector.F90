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
! *  Authors: Peter Raback & Juha Ruokolainen
! *  Email:   Peter.Raback@csc.fi & Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 16.6.2011
! *
! *****************************************************************************/


!-------------------------------------------------------------------------------
!> Subroutine for advecting fields in time using particles to follow them
!> backwards in time, and taking the field value from the given point. This should overcome
!> all problems with diffusion.
!> This is a dynamically loaded solver with a standard interface.
!> \ingroup Solvers
!-------------------------------------------------------------------------------
SUBROUTINE ParticleAdvector( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils
  USE Interpolation
  USE MeshBasics
  USE ElementUtils
  USE ParticleUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t), TARGET :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
! Local variables
!------------------------------------------------------------------------------

  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(ValueList_t), POINTER :: Params
  TYPE(Solver_t), POINTER :: PSolver
  TYPE(Variable_t), POINTER :: Var, PTimeVar
  LOGICAL :: GotIt, InitTimestep, Found, ParticleInfo, InitAllVelo, ReverseTime, Reinitialize, SaveOrigin
  CHARACTER(LEN=MAX_NAME_LEN) :: ParticleVarName
  INTEGER :: i, j, n, dim, ElementIndex, VisitedTimes = 0, nstep, TimeOrder, TimeStepsTaken=0, &
      ParticleStepsTaken=0, istep, iorder, NoMoving
  REAL(KIND=dp) :: maxdt, dertime = 0.0_dp, tottime = 0.0_dp
    TYPE(Particle_t), POINTER  :: Particles
  CHARACTER(*), PARAMETER :: Caller = 'ParticleAdvector'


  SAVE Nstep, VisitedTimes, TimeOrder, &
      tottime, dertime, TimeStepsTaken, ParticleStepsTaken, ParticleInfo

!------------------------------------------------------------------------------

  CALL Info(Caller,'-----------------------------------------', Level=4 )
  CALL Info(Caller,'Advecting fields using particle tracking',Level=4)

  Particles => GlobalParticles
  VisitedTimes = VisitedTimes + 1

  Params => GetSolverParams()
  Mesh => Solver % Mesh
  PSolver => Solver
  DIM = CoordinateSystemDimension()

  ReverseTime = ListGetLogical( Params,'Particle time reverse',GotIt)
  Reinitialize = GetLogical( Params,'Reinitialize Particles',GotIt )
  IF( ReverseTime .AND. .NOT. Reinitialize) THEN
    IF(GotIt) THEN
      CALL Fatal(Caller,'Reverse time and no reinitialization are in conflict!')
    ELSE
      CALL Info(Caller,'Enforcing reinitialization because of reversed time!')
      Reinitialize = .TRUE.
    END IF
  END IF

  IF( ListGetLogical( Params,'Fix Tangent Velocity',GotIt ) ) THEN
    CALL ApplyTangentFix(.FALSE.)
  END IF


  maxdt = 0.0_dp
  istep = 1
  iorder = 1

  InitAllVelo = .TRUE.

  ! Do some initialization: allocate space, check fields
  !------------------------------------------------------------------------
  IF( VisitedTimes == 1 ) THEN
    TimeOrder = GetInteger( Params,'Time Order',GotIt)
    CALL SetParticlePreliminaries( Particles, dim, TimeOrder )
    Nstep = GetInteger( Params,'Max Timestep Intervals',Found)
    IF(.NOT. Found) Nstep = 1
    ParticleInfo = GetLogical( Params,'Particle Info',Found)
  END IF

  ! Initialize particles always since we just advance -dt each time
  !-------------------------------------------------------------------------
  IF( VisitedTimes == 1 .OR. Reinitialize ) THEN
    CALL InitializeParticles( Particles, IsAdvector = .TRUE.)
    ! Time over which the "derivative" operator is computed
    dertime = 0.0_dp
    CALL ReleaseWaitingParticles(Particles)
    Particles % Status = PARTICLE_LOCATED

    ! The initial position is needed for the displacement
    SaveOrigin = ReverseTime
    i = 0
    DO WHILE( .NOT. SaveOrigin )
      i = i + 1
      ParticleVarName = ListGetString( Params,'Variable '//I2S(i),Found )
      IF(.NOT. Found ) EXIT
      SaveOrigin = ( ParticleVarName == 'particle disp' .OR. ParticleVarName == 'particle disp abs' )
    END DO

    IF( SaveOrigin ) THEN
      ! The initial position is saved as particle variables since particles
      ! may be reordered when they move between partitions.
      DO j=1,dim
        CALL ParticleVariableCreate( Particles,'particle origin '//I2S(j) )
        Var => ParticleVariableGet( Particles,'particle origin '//I2S(j) )
        n = Particles % NumberOfParticles
        Var % Values(1:n) = Particles % Coordinate(1:n,j)
      END DO
    END IF
  ELSE
    ! in case the velocity field is changed update also the particle velocities
    CALL SetParticleVelocities(InitAllVelo)
    InitAllVelo = .FALSE.
  END IF


  IF( VisitedTimes == 1 ) THEN
    CALL ParticleVariableCreate( Particles,'particle time')
    CALL ParticleVariableCreate( Particles,'particle distance')
  END IF
  PtimeVar => ParticleVariableGet( Particles, 'particle time' )
  IF( ASSOCIATED( PTimeVar ) ) THEN
    PTimeVar % Values = 0.0_dp
  END IF
  Var => ParticleVariableGet( Particles, 'particle distance' )
  IF( ASSOCIATED( Var ) ) THEN
    Var % Values = 0.0_dp
  END IF


  ! Freeze particles that are known not to move (e.g. no-slip wall)
  !----------------------------------------------------------------
  CALL SetFixedParticles( )

  ! We are advecting backwards in time!
  !----------------------------------------------------
  InitTimestep = .TRUE.
  IF( Particles % RK2 ) THEN
    iorder = 2
  ELSE
    iorder = 1
  END IF

!  CALL ParticleStatusCount( Particles )

  ! This is the default for particle advector!
  Particles % DtSign = -1

1 CONTINUE

  DO i=1,nstep
    ! Get the timestep size, initialize at 1st round
    !--------------------------------------------------------------
    maxdt = GetParticleTimeStep( Particles, InitTimestep )

    ! If size of timestep goes to zero then no more steps are needed
    !---------------------------------------------------------------
    IF( ABS( maxdt ) < TINY( maxdt ) ) THEN
      WRITE (Message,'(A,I0)') 'Number of steps used: ',i-1
      CALL Info(Caller,Message,Level=6)
      EXIT
    END IF

    dertime = dertime + maxdt
    tottime = tottime + maxdt

    TimeStepsTaken = TimeStepsTaken + 1
    ParticleStepsTaken = ParticleStepsTaken + Particles % NumberOfParticles

    ! If there are periodic BCs apply them just before locating the particles
    !------------------------------------------------------------------------
    ! CALL ParticleBoxPeriodic( Particles )


    ! Loop over possible runge-kutta steps
    !------------------------------------------------------------------------

    DO istep = 1, iorder

      ! Set velocity field at points. This is not done the first time.
      ! This has to be here since the velocity field could have changed
      ! between calls.
      !------------------------------------------------------------------
      !IF( .NOT. InitTimestep ) CALL SetParticleVelocities()

      ! Advance the coordinate, r = r0 + v * dt
      ! either with 2nd order Runge-Kutta, or with 1st order explicit scheme.
      !------------------------------------------------------------------
      CALL ParticleAdvanceTimestep( Particles, istep )

      IF( InfoActive( 20 ) ) THEN
        CALL ParticleStatusCount( Particles )
      END IF

      ! Find the elements (and only the elements) in which the particles are in.
      !------------------------------------------------------------------------
      CALL LocateParticles( Particles )

      CALL SetParticleVelocities(InitAllVelo)
      InitAllVelo = .FALSE.

      ! Integrate over the particle path (\int f(r) ds or \int f(r) dt )
      !------------------------------------------------------------------
      IF(.NOT. ReverseTime .OR. Particles % DtSign == 1 ) THEN
        CALL ParticlePathIntegral( Particles, istep )
      END IF

      InitTimestep = .FALSE.
    END DO

    NoMoving = Particles % NumberOfMovingParticles
    NoMoving = ParallelReduction( NoMoving )
    WRITE (Message,'(A,I0,A,I0,A)') 'Timestep ',i,' with ',NoMoving,' moving particles'
    CALL Info(Caller,Message,Level=6)

    ! Freeze particles that are too old
    !----------------------------------------------------------------
    CALL SetRetiredParticles( )

    IF( InfoActive( 15 ) ) THEN
      CALL ParticleInformation(Particles, ParticleStepsTaken, &
          TimeStepsTaken, tottime )
    END IF

  END DO


  ! Set the advected field giving the final locations of the particles backward in time
  !------------------------------------------------------------------------------------
  CALL SetAdvectedField()

  ! In the end show some statistical info
  !---------------------------------------------------------------
  IF( ParticleInfo ) THEN
    CALL ParticleInformation(Particles, ParticleStepsTaken, &
        TimeStepsTaken, tottime )
  END IF

  IF( ReverseTime ) THEN
    IF( Particles % DtSign == -1 ) THEN
      CALL Info(Caller,'Reversing time and restarting integration', Level=7)
      Particles % DtSign = 1
      InitTimestep = .TRUE.
      IF( ASSOCIATED( PTimeVar ) ) THEN
        PTimeVar % Values = 0.0_dp
      END IF
      DO i = 1, Particles % NumberOfParticles
        CALL SetParticleStatus( Particles, i, PARTICLE_MOVING)
      END DO
      GOTO 1
    ELSE
      CALL Info(Caller,'Time reversal finished!',Level=7)
    END IF
  END IF

  IF( ListGetLogical( Params,'Fix Tangent Velocity',GotIt ) ) THEN
    CALL ApplyTangentFix(.TRUE.)
  END IF


  CALL Info(Caller,'All done',Level=4)
  CALL Info(Caller, '-----------------------------------------', Level=4 )


CONTAINS

  !> Eliminate particles that sit an fixed boundaries.
  !-------------------------------------------------------------------------
  SUBROUTINE SetFixedParticles( )

    INTEGER :: i,j,k
    TYPE( ValueList_t), POINTER :: BC, BodyForce
    TYPE( Element_t ), POINTER :: Element
    REAL(KIND=dp), ALLOCATABLE :: PTime(:), PCond(:)
    REAL(KIND=dp) :: PTimeConst
    LOGICAL :: Found, SomeBodyForce, SomeBC
    INTEGER :: FixedCount
    TYPE(ValueList_t), POINTER :: Params
    TYPE(Variable_t), POINTER :: AdvVar
    INTEGER :: VarType, m
    LOGICAL :: GotPTime


    Params => GetSolverParams()

    SomeBC = ListCheckPresentAnyBC( Model,'Particle Fixed Condition')
    SomeBodyForce = ListCheckPresentAnyBodyForce( Model,'Particle Fixed Condition')

    IF( .NOT. (SomeBC .OR. SomeBodyForce ) ) RETURN

    i = Model % MaxElementNodes
    ALLOCATE( PTime(i), PCond(i) )

    PtimeVar => ParticleVariableGet( Particles, 'particle time' )

    PTimeConst = ListGetCReal( Params,'Fixed Particle Time',Found)
    FixedCount = 0

    ! The particles may be associated to nodes, elements, or integration points.
    AdvVar => VariableGet( Mesh % Variables,'AdvectorData')
    VarType = Variable_on_nodes
    IF( ASSOCIATED( AdvVar ) ) VarType = AdvVar % TYPE

    IF( SomeBC ) THEN
      IF( VarType /= Variable_on_nodes .AND. VarType /= Variable_on_nodes_on_elements ) THEN
        CALL Warn('SetFixedParticles','Particles inside elements cannot be fixed by boundary conditions')
      ELSE
        DO j=Mesh % NumberOfBulkElements+1,&
            Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements
          Element => Mesh % Elements(j)
          Model % CurrentElement => Element
          BC => GetBC( Element )
          IF(.NOT. ASSOCIATED(BC) ) CYCLE
          n = GetElementNOFNodes()

          PCond(1:n) = GetReal( BC,'Particle Fixed Condition',Found)
          IF(.NOT. Found ) CYCLE
          PTime(1:n) = GetReal( BC,'Particle Time',GotPTime)
          IF(.NOT. GotPTime ) PTime(1:n) = PTimeConst

          DO i=1,n
            IF( PCond(i) < 0.0_dp ) CYCLE
            IF( VarType == Variable_on_nodes ) THEN
              CALL FixParticle( NodalParticle( AdvVar, Element % NodeIndexes(i) ), PTime(i), FixedCount )
            ELSE
              CALL FixDgParticles( AdvVar, Element % BoundaryInfo % Left, Element % NodeIndexes(i), PTime(i), FixedCount )
              CALL FixDgParticles( AdvVar, Element % BoundaryInfo % Right, Element % NodeIndexes(i), PTime(i), FixedCount )
            END IF
          END DO
        END DO
      END IF
    END IF


    IF( SomeBodyForce ) THEN
      DO j=1, Mesh % NumberOfBulkElements
        Element => Mesh % Elements(j)
        Model % CurrentElement => Element
        BodyForce => GetBodyForce( Element )
        IF(.NOT. ASSOCIATED(BodyForce) ) CYCLE
        n = GetElementNOFNodes()

        PCond(1:n) = GetReal( BodyForce,'Particle Fixed Condition',Found)
        IF(.NOT. Found ) CYCLE
        PTime(1:n) = GetReal( BodyForce,'Particle Time',GotPTime)
        IF(.NOT. GotPTime ) PTime(1:n) = PTimeConst

        SELECT CASE( VarType )
        CASE( Variable_on_nodes )
          DO i=1,n
            IF( PCond(i) < 0.0_dp ) CYCLE
            CALL FixParticle( NodalParticle( AdvVar, Element % NodeIndexes(i) ), PTime(i), FixedCount )
          END DO

        CASE( Variable_on_nodes_on_elements )
          DO i=1,n
            IF( PCond(i) < 0.0_dp ) CYCLE
            CALL FixParticle( AdvVar % Perm( Element % DGIndexes(i) ), PTime(i), FixedCount )
          END DO

        CASE DEFAULT
          ! For elements and integration points use the mean value of the condition
          IF( SUM( PCond(1:n) ) < 0.0_dp ) CYCLE
          PTime(1) = SUM( PTime(1:n) ) / n
          IF( VarType == Variable_on_gauss_points ) THEN
            DO m = AdvVar % Perm(j)+1, AdvVar % Perm(j+1)
              CALL FixParticle( m, PTime(1), FixedCount )
            END DO
          ELSE
            CALL FixParticle( AdvVar % Perm(j), PTime(1), FixedCount )
          END IF
        END SELECT
      END DO
    END IF

    DEALLOCATE( PTime, PCond )

    CALL Info('SetFixedParticles','Number of new fixed particles: '&
        //I2S(FixedCount),Level=7)

  END SUBROUTINE SetFixedParticles


  !> Value of a field at the initial positions of the particles.
  !> The positions must be the same as those set in InitializeParticles.
  !-------------------------------------------------------------------------
  SUBROUTINE GetFieldAtOrigin( Var, AdvVar, Values )
    TYPE(Variable_t), POINTER :: Var, AdvVar
    REAL(KIND=dp) :: Values(:)

    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t) :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: NodalVal(Mesh % MaxElementNodes), Basis(Mesh % MaxElementNodes), &
        detJ, MeanVal, DgScale
    INTEGER :: i,j,k,m,n,Perm(Mesh % MaxElementNodes)
    LOGICAL :: Found, stat

    Values = 0.0_dp

    IF( AdvVar % TYPE == Variable_on_nodes .AND. Var % TYPE == Variable_on_nodes ) THEN
      DO i=1,Mesh % NumberOfNodes
        k = i
        IF( ASSOCIATED( AdvVar % Perm ) ) k = AdvVar % Perm(i)
        j = i
        IF( ASSOCIATED( Var % Perm ) ) j = Var % Perm(i)
        IF( j > 0 .AND. k > 0 ) Values(k) = Var % Values(j)
      END DO
      RETURN
    END IF

    DgScale = ListGetCReal( Solver % Values,'DG Nodes Scale',Found )
    IF(.NOT. Found ) DgScale = 1.0_dp / SQRT( 3.0_dp )

    DO i=1,Mesh % NumberOfBulkElements
      Element => Mesh % Elements(i)
      n = Element % TYPE % NumberOfNodes

      CALL GetFieldIndexes( Var, Element, Perm )
      IF( ANY( Perm(1:n) == 0 ) ) CYCLE

      NodalVal(1:n) = Var % Values( Perm(1:n) )
      MeanVal = SUM( NodalVal(1:n) ) / n

      SELECT CASE( AdvVar % TYPE )
      CASE( Variable_on_nodes )
        ! The particle in a node belongs to the last element, as in InitializeParticles
        DO j=1,n
          k = Element % NodeIndexes(j)
          IF( ASSOCIATED( AdvVar % Perm ) ) k = AdvVar % Perm(k)
          IF( k > 0 ) Values(k) = NodalVal(j)
        END DO

      CASE( Variable_on_elements )
        k = AdvVar % Perm(i)
        IF( k > 0 ) Values(k) = MeanVal

      CASE( Variable_on_nodes_on_elements )
        DO j=1,n
          k = AdvVar % Perm( Element % DGIndexes(j) )
          IF( k > 0 ) Values(k) = MeanVal + ( NodalVal(j) - MeanVal ) * DgScale
        END DO

      CASE( Variable_on_gauss_points )
        m = AdvVar % Perm(i+1) - AdvVar % Perm(i)
        IF( m == 0 ) CYCLE
        CALL GetElementNodes( Nodes, Element )
        IP = GaussPoints( Element, m )
        DO j=1,IP % n
          stat = ElementInfo( Element, Nodes, IP % u(j), IP % v(j), IP % w(j), detJ, Basis )
          Values( AdvVar % Perm(i) + j ) = SUM( Basis(1:n) * NodalVal(1:n) )
        END DO
      END SELECT
    END DO
  END SUBROUTINE GetFieldAtOrigin


  !> Index of the particle in the given node
  !-------------------------------------------------------------------------
  FUNCTION NodalParticle( AdvVar, node ) RESULT ( k )
    TYPE(Variable_t), POINTER :: AdvVar
    INTEGER :: node, k

    k = node
    IF( ASSOCIATED( AdvVar ) ) THEN
      IF( ASSOCIATED( AdvVar % Perm ) ) k = AdvVar % Perm(node)
    END IF
  END FUNCTION NodalParticle


  !> Fix the discontinuous particles of an element that are associated to a node.
  !-------------------------------------------------------------------------
  SUBROUTINE FixDgParticles( AdvVar, Parent, node, t, FixedCount )
    TYPE(Variable_t), POINTER :: AdvVar
    TYPE(Element_t), POINTER :: Parent
    INTEGER :: node, FixedCount, l
    REAL(KIND=dp) :: t

    IF(.NOT. ASSOCIATED( Parent ) ) RETURN
    DO l=1, Parent % TYPE % NumberOfNodes
      IF( Parent % NodeIndexes(l) /= node ) CYCLE
      CALL FixParticle( AdvVar % Perm( Parent % DGIndexes(l) ), t, FixedCount )
    END DO
  END SUBROUTINE FixDgParticles


  !> Fix one particle and set its time.
  !-------------------------------------------------------------------------
  SUBROUTINE FixParticle( k, t, FixedCount )
    INTEGER :: k, FixedCount
    REAL(KIND=dp) :: t

    IF( k == 0 ) RETURN
    IF( Particles % Status( k ) == PARTICLE_FIXEDCOORD ) RETURN

    Particles % Status( k ) = PARTICLE_FIXEDCOORD
    FixedCount = FixedCount + 1
    IF( ASSOCIATED( PTimeVar ) ) PTimeVar % Values( k ) = t
  END SUBROUTINE FixParticle


  !> Eliminate particles that are too old sit an fixed boundaries.
  !-------------------------------------------------------------------------
  SUBROUTINE SetRetiredParticles( )

    INTEGER :: k
    REAL(KIND=dp) :: MaxIntegTime
    LOGICAL :: GotMaxIntegTime
    INTEGER :: FixedCount
    TYPE(ValueList_t), POINTER :: Params

    Params => GetSolverParams()

    MaxIntegTime = ListGetCReal( Params,'Max Integration Time',GotMaxIntegTime )

    IF( .NOT. GotMaxIntegTime ) RETURN

    PtimeVar => ParticleVariableGet( Particles, 'particle time' )
    IF(.NOT. ASSOCIATED( PTimeVar ) ) THEN
      CALL Fatal('SetRetiredParticles','Cannot retire particles without time!')
    END IF

    FixedCount = 0
    DO k=1,SIZE( PTimeVar % Values )
      IF( Particles % Status( k ) == PARTICLE_FIXEDCOORD ) CYCLE
      IF( PTimeVar % Values( k ) >= MaxIntegTime ) THEN
        FixedCount = FixedCount + 1
        Particles % Status( k ) = PARTICLE_FIXEDCOORD
      END IF
    END DO

    IF( FixedCount > 0 ) THEN
      CALL Info('SetRetiredParticles','Number of new retired particles: '&
          //I2S(FixedCount),Level=7)
    END IF

  END SUBROUTINE SetRetiredParticles


  SUBROUTINE ApplyTangentFix(UndoFix)
    LOGICAL :: UndoFix
    INTEGER :: sgn,i,jv,jf,vdofs
    TYPE(Variable_t), POINTER :: VeloVar, FixVar
    CHARACTER(LEN=MAX_NAME_LEN) :: VariableName

    sgn = -1
    IF(UndoFix) sgn=1

    VariableName = ListGetString(Params,'Velocity Variable Name',Found)
    IF(.NOT. Found) VariableName = 'flow solution'
    VeloVar => VariableGet( Mesh % Variables, TRIM(VariableName) )

    FixVar => VariableGet( Mesh % Variables,'fixvelo')
    IF(.NOT. ASSOCIATED(FixVar)) CALL Fatal('ApplyTangentFix','"FixVelo" not found!')

    vdofs = VeloVar % dofs

    DO i=1, Mesh % NumberOfNodes
      jf = FixVar % Perm(i)
      jv = VeloVar % Perm(i)
      IF(jf==0 .OR. jv==0) CYCLE

      VeloVar % Values(vdofs*(jv-1)+3) = VeloVar % Values(vdofs*(jv-1)+3) +&
          sgn * FixVar % Values(jf)
    END DO

  END SUBROUTINE ApplyTangentFix



  !------------------------------------------------------------------------
  !> Compute field values at the given points in the FE mesh.
  !-------------------------------------------------------------------------
  SUBROUTINE SetParticleVelocities( FirstStep )
    LOGICAL :: FirstStep

    TYPE(Element_t), POINTER :: BulkElement
    INTEGER :: No, Status
    REAL(KIND=dp) :: Coord(3), Velo(3)
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Valuelist_t), POINTER :: Params
    REAL(KIND=dp) :: VeloAtPoint(3), GradVeloAtPoint(3,3),dtime
    LOGICAL :: Stat, UseGradVelo, Visited = .FALSE.
    INTEGER :: i, NewLost(3), OldLost, FixedLost
    REAL(KIND=dp) :: SqrtElementMetric, Speed, SpeedMin
    REAL(KIND=dp), POINTER :: Coordinate(:,:), Velocity(:,:)
    REAL(KIND=dp) :: Basis(Solver % Mesh % MaxElementNodes), dBasisdx(Solver % Mesh % MaxElementNodes,3)
    LOGICAL :: SkipZeroTime
    CHARACTER(LEN=MAX_NAME_LEN) :: VariableName
    TYPE(Variable_t), POINTER :: VeloVar
    TYPE(Variable_t), POINTER :: DtVar


    SAVE :: Visited, Mesh, Params, VeloVar, UseGradvelo, DtVar, &
        SpeedMin, NewLost

    IF( .NOT. Visited ) THEN
      Mesh => GetMesh()

      Params => GetSolverParams()

      VariableName = ListGetString(Params,'Velocity Variable Name',Found)
      IF(.NOT. Found) VariableName = 'flow solution'
      VeloVar => VariableGet( Mesh % Variables, TRIM(VariableName) )
      IF(.NOT. ASSOCIATED( VeloVar ) ) THEN
        CALL Fatal('ParticleFieldInteraction','Velocity field variable does not exist: '//TRIM(VariableName))
      END IF
      UseGradVelo = GetLogical( Params,'Velocity Gradient Correction',Found)

      IF(UseGradVelo .AND. Particles % RK2 ) THEN
        CALL Warn('ParticlePathIntegral','Quadratic source correction incompatibe with Runge-Kutta')
        UseGradVelo = .FALSE.
      END IF

      IF( .NOT. Particles % DtConstant ) THEN
        DtVar => ParticleVariableGet( Particles,'particle dt')
        IF( .NOT. ASSOCIATED( DtVar ) ) THEN
          CALL Fatal('SetParticleVelocities','Required field > particle dt < not present!')
        END IF
      END IF

      SpeedMin = ListGetConstReal( Params,'Particle Min Speed',Found)
      IF(.NOT. Found) SpeedMin = EPSILON( SpeedMin )

      NewLost =  0

      Visited = .TRUE.
    END IF

    Coordinate => Particles % Coordinate
    Velocity => Particles % Velocity
    Coord = 0.0_dp
    Velo = 0.0_dp

    OldLost = 0
    FixedLost = 0

    IF( Particles % DtConstant ) THEN
      dtime = Particles % DtSign * Particles % dtime
    END IF

    SkipZeroTime = .NOT. ( Particles % DtConstant .OR.  FirstStep )

    CALL InitParticleThreads()

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,64) DEFAULT(SHARED) &
!$OMP& PRIVATE(No,Status,ElementIndex,BulkElement,Stat,SqrtElementMetric,Basis,dBasisdx, &
!$OMP&   VeloAtPoint,GradVeloAtPoint,i,Speed) FIRSTPRIVATE(Coord,Velo,dtime) &
!$OMP& REDUCTION(+:OldLost,FixedLost,NewLost)
    DO No = 1, Particles % NumberOfParticles
      Status = GetParticleStatus( Particles, No )
      IF( Status >= PARTICLE_LOST .OR. &
          Status <= PARTICLE_INITIATED .OR. &
          Status == PARTICLE_FIXEDCOORD .OR. &
          Status == PARTICLE_WALLBOUNDARY ) THEN
        OldLost = OldLost + 1
        CYCLE
      END IF

      ElementIndex = GetParticleElement( Particles, No )
      IF( ElementIndex == 0 ) THEN
        Particles % Status(No) = PARTICLE_LOST
        NewLost(1) = NewLost(1) + 1
        CYCLE
      END IF

      ! If the particle has not moved then it cannot have
      ! any change in the velocity.
      IF( SkipZeroTime ) THEN
        IF( ABS( DtVar % Values(No) ) < TINY( dtime ) ) CYCLE
      END IF


      BulkElement => Mesh % Elements( ElementIndex )

      Coord(1:dim) = Coordinate( No, 1:dim )

      !-------------------------------------------------------------------------
      ! Get velocity from mesh
      !-------------------------------------------------------------------------
      IF( UseGradVelo ) THEN
        stat = ParticleElementInfo( BulkElement, Coord, &
            SqrtElementMetric, Basis, dBasisdx )
      ELSE
        stat = ParticleElementInfo( BulkElement, Coord, &
            SqrtElementMetric, Basis )
      END IF

      IF(.NOT. Stat ) THEN
        Particles % Status(No) = PARTICLE_LOST
        NewLost(2) = NewLost(2) + 1
        CYCLE
      END IF

      IF( UseGradVelo ) THEN
        CALL GetVectorFieldInMesh(VeloVar,BulkElement, Basis, VeloAtPoint, &
            dBasisdx, GradVeloAtPoint )
        IF( .NOT. Particles % DtConstant ) THEN
          dtime = Particles % DtSign * DtVar % Values(No)
        END IF
        DO i=1,dim
          Velo(i) = VeloAtPoint(i) + &
              0.5_dp * SUM( GradVeloAtPoint(i,1:dim) * VeloAtPoint(1:dim) ) * dtime
        END DO
      ELSE
        CALL GetVectorFieldInMesh(VeloVar, BulkElement, Basis, VeloAtPoint )
        Velo(1:dim) = VeloAtPoint(1:dim)
      END IF

      Speed = SQRT( SUM( Velo(1:dim) ** 2 ) )
      IF( Speed < SpeedMin ) THEN
        Particles % Status(No) = PARTICLE_FIXEDCOORD
        Velocity( No, 1:dim ) = 0.0_dp
        FixedLost = FixedLost + 1
      ELSE
        Velocity( No, 1:dim ) = Velo(1:dim)
      END IF
    END DO
!$OMP END PARALLEL DO

    IF( .FALSE. ) THEN
      IF( NewLost(1) > 0 ) CALL Warn('SetParticleVelocities','Some particles could not be located')
      PRINT *,'Total number of particles:',Particles % NumberOfParticles
      PRINT *,'Passive particles:',OldLost
      PRINT *,'New lost particles:',NewLost
      PRINT *,'New fixed velo particles:',FixedLost
    END IF


  END SUBROUTINE SetParticleVelocities




  !------------------------------------------------------------------------
  !> Compute field values at the given points in the FE mesh.
  !-------------------------------------------------------------------------
  SUBROUTINE SetAdvectedField()

    TYPE(Element_t), POINTER :: BulkElement
    INTEGER :: Status, NoParticles
    REAL(KIND=dp) :: Coord(3), Velo(3), val, vals(10)
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Valuelist_t), POINTER :: Params
    LOGICAL :: Stat, Visited = .FALSE.
    INTEGER :: i, j, k, n, nsize, NoVar, NoNorm, dofs, maxdim, VarType
    INTEGER, POINTER :: PPerm(:)
    REAL(KIND=dp) :: SqrtElementMetric, Norm, PrevNorm = 0.0_dp, Change
    REAL(KIND=dp) :: Basis(Solver % Mesh % MaxElementNodes)
    LOGICAL :: GotIt, Difference, Cumulative, Derivative, GotVar, GotRes, GotOper, &
        InternalVariable, Initiated, Parallel, InitIntegral
    CHARACTER(LEN=MAX_NAME_LEN) :: VariableName, ResultName, OperName, Name
    TYPE(Variable_t), POINTER :: TargetVar, ResultVar, DataVar
    TYPE(Variable_t), POINTER :: ParticleVar
    REAL(KIND=dp), POINTER :: NodeValues(:), NewValues(:)
    REAL(KIND=dp), ALLOCATABLE :: InitValues(:)
    INTEGER, POINTER :: UnitPerm(:)


    SAVE :: Visited, PrevNorm, UnitPerm

    IF( ReverseTime ) THEN
      IF( Particles % DtSign == -1 ) THEN
        CALL Info(Caller,'Setting the advected fields at turning point',Level=10)
      ELSE
        CALL Info(Caller,'Setting the advected fields after reverse tracking',Level=10)
      END IF
    ELSE
      CALL Info(Caller,'Setting the advected fields',Level=10)
    END IF

    Mesh => GetMesh()
    maxdim = dim
    n = Mesh % MaxElementNodes
    Coord = 0.0_dp
    Velo = 0.0_dp

    Params => GetSolverParams()
    NoNorm = GetInteger( Params,'Norm Variable Index',GotIt)
    NoParticles = Particles % NumberOfParticles

    DataVar => VariableGet( Mesh % Variables,'AdvectorData')
    IF( ASSOCIATED( DataVar ) ) THEN
      nsize = SIZE( DataVar % Values )
      DataVar % Output = .FALSE.
    ELSE
      nsize = Mesh % NumberOfNodes
    END IF

    Parallel = ( ParEnv % PEs > 1 )

    Initiated = .FALSE.
100 NoVar = 0
    DO WHILE(.TRUE.)
      NoVar = NoVar + 1

      WRITE (Name,'(A,I0)') 'Variable ',NoVar
      VariableName = GetString( Params,Name,GotVar)
      IF(.NOT. GotVar ) EXIT

      WRITE (Name,'(A,I0)') 'Operator ',NoVar
      OperName = GetString( Params,Name,GotOper)

      InitIntegral = .FALSE.
      IF( ReverseTime ) THEN
        IF( VariableName == 'particle disp' .OR. VariableName == 'particle disp abs' ) THEN
          ! This is done only at end of forward cycle
          IF( Particles % DtSign == -1 ) CYCLE
        ELSE IF( VariableName == 'particle time integral' .OR. &
            VariableName == 'particle distance integral' ) THEN
          ! These are done both at forward and backward cycle
          ! End of backward cycle, initialize the integral
          ! End of forward cycle, project particle info to nodal info
          InitIntegral = ( Particles % DtSign == -1 )
        ELSE
          ! This is done at end of backward cycle
          IF( Particles % DtSign == 1 ) CYCLE
        END IF
      END IF

      CALL Info(Caller,'Setting field '//I2S(NoVar)//' for variable: '//TRIM(VariableName),Level=15)

      ! Get the target variables
      ! Variables starting with 'particle' as associated with particles
      !----------------------------------------------------------------
      TargetVar => NULL()
      ResultVar => NULL()

      IF( VariableName == 'particle coordinate' .OR. &
          VariableName == 'particle velocity' .OR. &
          VariableName == 'particle force' .OR. &
          VariableName == 'particle disp') THEN

        dofs = dim
        InternalVariable = .TRUE.
      ELSE IF( SEQL(VariableName, 'particle') ) THEN
        dofs = 1
        InternalVariable = .TRUE.
      ELSE
        TargetVar => VariableGet( Mesh % Variables, TRIM(VariableName) )
        IF( .NOT. ASSOCIATED(TargetVar)) THEN
          CALL Fatal(Caller,'Could not obtain target variable:'&
              //TRIM(VariableName))
          CYCLE
        END IF
        dofs = TargetVar % dofs
        IF( dofs > 1 ) THEN
          CALL Fatal(Caller,'Advection implemented so far only for scalars')
        END IF
        InternalVariable = .FALSE.
        maxdim = MAX( dofs, maxdim )
      END IF

      IF(.NOT. Initiated ) CYCLE


      ! For internal variables the target name is the field name
      !---------------------------------------------------------
      Difference = .FALSE.
      Derivative = .FALSE.
      Cumulative = .FALSE.

      IF( GotOper ) THEN
        IF( OperName == 'difference' ) THEN
          Difference = .TRUE.
        ELSE IF( OperName == 'derivative') THEN
          Derivative = .TRUE.
        ELSE IF( OperName == 'cumulative' .OR. OperName == 'age' ) THEN
          Cumulative = .TRUE.
        ELSE
          CALL Fatal('SetAdvectedField','Unknown operator: '//TRIM(OperName))
        END IF
      ELSE
        OperName = 'adv'
      END IF

      CALL Info(Caller,'Using operator '//I2S(NoVar)//' for variable: '//TRIM(OperName),Level=15)

      WRITE (Name,'(A,I0)') 'Result Variable ',NoVar
      ResultName = GetString( Params,Name,GotRes)
      IF( .NOT. GotRes ) THEN
        ResultName = TRIM(OperName)//' '//TRIM(VariableName)
      END IF


      ! Create variables if they do not exist
      !---------------------------------------------------------
      ResultVar => VariableGet( Mesh % Variables, TRIM(ResultName) )
      IF( ASSOCIATED(ResultVar) ) THEN
        IF( ASSOCIATED( DataVar) ) THEN
          IF( DataVar % TYPE /= ResultVar % TYPE ) THEN
            CALL Fatal(Caller,'ResultVar is of wrong type, use new name for result variable!')
          END IF
          IF( SIZE( DataVar % Values ) /= SIZE( ResultVar % Values) ) THEN
            CALL Fatal(Caller,'ResultVar is of wrong size, use new name for result variable!')
          END IF
        ELSE IF( ResultVar % TYPE /= Variable_on_nodes ) THEN
          CALL Fatal(Caller,'ResultVar should be a nodal field, use new name for result variable!')
        END IF
        CALL Info(Caller,'Found a pre-existing result variable: '//TRIM(ResultName),Level=20)
      ELSE
        GotIt = .FALSE.
        PPerm => NULL()
        IF( ASSOCIATED( DataVar ) ) THEN
          CALL Info(Caller,'Using non-nodal given permutation for data',Level=15)
          PPerm => DataVar % Perm
          VarType = DataVar % TYPE
        ELSE IF( ASSOCIATED( TargetVar ) ) THEN
          ! The particles are in nodes, hence only a nodal permutation is applicable
          IF( TargetVar % TYPE == Variable_on_nodes ) THEN
            CALL Info(Caller,'Using inherited permutation for data',Level=15)
            PPerm => TargetVar % Perm
            VarType = TargetVar % TYPE
          END IF
        END IF

        IF( .NOT. ASSOCIATED( PPerm ) ) THEN
          IF(.NOT. ASSOCIATED(UnitPerm)) THEN
            CALL Info(Caller,'Creating unity permutation for data',Level=15)
            ALLOCATE( UnitPerm(nsize) )
            DO i=1,nsize
              UnitPerm(i) = i
            END DO
          END IF
          PPerm => UnitPerm
          VarType = 0
        END IF

        CALL VariableAddVector( Mesh % Variables,Mesh,PSolver,ResultName,dofs,&
            Perm = PPerm, VarType = VarType )

        IF( dofs == 1 ) THEN
          CALL Info(Caller,'Created a scalar variable: '//TRIM(ResultName) )
        ELSE
          CALL Info(Caller,'Created a vector variable: '//TRIM(ResultName) )
        END IF
        ResultVar => VariableGet( Mesh % Variables, TRIM(ResultName))
        IF(.NOT. ASSOCIATED(ResultVar)) CALL Fatal(Caller,'Problems in VariableAdd')
      END IF


      ! Finally, set the values
      !---------------------------------------------------------
      IF( InternalVariable .AND. .NOT. InitIntegral ) THEN
        CALL Info(Caller,'Setting particle variable "'//TRIM(VariableName)//'" to fields',Level=15)

        IF( VariableName == 'particle disp abs') THEN
          IF( ResultVar % Dofs /= 1 ) THEN
            CALL Fatal(Caller,'Variable should have one dof: '//TRIM(VariableName))
          END IF
          NewValues(1:NoParticles) = 0.0_dp
          DO j=1,dim
            ParticleVar => ParticleVariableGet( Particles,'particle origin '//I2S(j) )
            NewValues(1:NoParticles) = NewValues(1:NoParticles) + &
                ( Particles % Coordinate(1:NoParticles,j) - ParticleVar % Values(1:NoParticles) )**2
          END DO
          NewValues(1:NoParticles) = SQRT( NewValues(1:NoParticles) )

        ELSE IF( VariableName == 'particle disp') THEN
          IF( ResultVar % Dofs /= dim ) THEN
            CALL Fatal(Caller,'Variable should have dim dofs: '//TRIM(VariableName))
          END IF
          DO j=1,dim
            ParticleVar => ParticleVariableGet( Particles,'particle origin '//I2S(j) )
            DO i=1,NoParticles
              NewValues(dim*(i-1)+j) = Particles % Coordinate(i,j) - ParticleVar % Values(i)
            END DO
          END DO

        ELSE IF( VariableName == 'particle coordinate') THEN
          IF( ResultVar % Dofs /= dim ) THEN
            CALL Fatal(Caller,'Variable should have dim dofs: '//TRIM(VariableName))
          END IF
          DO j=1,dim
            DO i=1,NoParticles
              NewValues(dim*(i-1)+j) = Particles % Coordinate(i,j)
            END DO
          END DO
        ELSE IF( VariableName == 'particle coordinate_abs') THEN
          DO i=1,NoParticles
            val = 0.0_dp
            DO j=1,dim
              val = val + Particles % Coordinate(i,j)**2
            END DO
            NewValues(i) = SQRT( val )
          END DO
        ELSE IF( VariableName == 'particle velocity') THEN
          IF( ResultVar % Dofs /= dim ) THEN
            CALL Fatal(Caller,'Variable should have dim dofs: '//TRIM(VariableName))
          END IF
          DO i=1,NoParticles
            DO j=1,dim
              NewValues(dim*(i-1)+j) = Particles % Velocity(i,j)
            END DO
          END DO

        ELSE IF( VariableName == 'particle velocity_abs') THEN
          DO i=1,NoParticles
            val = 0.0_dp
            DO j=1,dim
              val = val + Particles % Velocity(i,j)**2
            END DO
            NewValues(i) = SQRT( val )
          END DO

        ELSE IF( VariableName == 'particle force') THEN
          IF( ResultVar % Dofs /= dim ) THEN
            CALL Fatal(Caller,'Variable should have dim dofs: '//TRIM(VariableName))
          END IF
          DO i=1,NoParticles
            DO j=1,dim
              NewValues(dim*(i-1)+j) = Particles % Force(i,j)
            END DO
          END DO

        ELSE IF( VariableName == 'particle status') THEN
          NewValues(1:NoParticles) = 1.0_dp * Particles % Status(1:NoParticles)

        ELSE IF( VariableName == 'particle partition') THEN
          IF( ASSOCIATED( Particles % Partition ) ) THEN
            NewValues(1:NoParticles) = ParEnv % MyPe + 1.0_dp
          END IF

        ELSE IF( VariableName == 'particle number') THEN
          DO i=1,NoParticles
            NewValues(i) = 1.0_dp * i
          END DO

        ELSE IF( VariableName == 'particle index') THEN
          NewValues(1:NoParticles) = 1.0_dp * Particles % NodeIndex(1:NoParticles)

        ELSE IF( SEQL(VariableName, 'particle') ) THEN
          ParticleVar => ParticleVariableGet( Particles, VariableName )
          IF( ASSOCIATED( ParticleVar ) ) THEN
            NewValues(1:NoParticles) = ParticleVar % Values(1:NoParticles)
          ELSE
            CALL Warn(Caller,'Field does not exist: '//TRIM(VariableName))
          END IF
        END IF

      ELSE
        CALL Info(Caller,'Setting field variable "'//TRIM(VariableName)//'" to advected fields',Level=15)

        IF( InitIntegral ) THEN
          ! This is a cludge as the path integrals are somewhat special
          TargetVar => ResultVar
        END IF


        CALL InitParticleThreads()
        Coord = 0.0_dp

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,64) DEFAULT(SHARED) &
!$OMP& PRIVATE(i,j,Status,ElementIndex,BulkElement,SqrtElementMetric,Basis,stat,val,vals) &
!$OMP& FIRSTPRIVATE(Coord)
        DO i = 1, NoParticles
          Status = GetParticleStatus( Particles, i )

          IF( Status >= PARTICLE_LOST ) CYCLE
          IF( Status <= PARTICLE_INITIATED ) CYCLE

          ElementIndex = GetParticleElement( Particles, i )

          IF( ElementIndex == 0 ) CYCLE

          BulkElement => Mesh % Elements( ElementIndex )

          Coord(1:dim) = Particles % Coordinate(i, 1:dim)

          stat = ParticleElementInfo( BulkElement, Coord, SqrtElementMetric, Basis )
          IF(.NOT. stat) CYCLE

          IF( dofs == 1 ) THEN
            CALL GetScalarFieldInMesh(TargetVar, BulkElement, Basis, val )
            NewValues( i ) =  val
          ELSE
            CALL GetVectorFieldInMesh(TargetVar, BulkElement, Basis, vals )
            DO j=1,dofs
              NewValues( dofs*(i-1)+j ) = vals(j)
            END DO
          END IF
        END DO
!$OMP END PARALLEL DO

        ! These are initializations related to path integrals.
        ! No parallel communication required for these.
        IF( InitIntegral ) THEN
          IF( ASSOCIATED( TargetVar ) ) THEN
            ParticleVar => ParticleVariableGet( Particles, VariableName )
            IF( ASSOCIATED( ParticleVar ) ) THEN
              CALL Info(Caller,'Initialize "'//TRIM(ParticleVar % Name)//'" with "'//TRIM(TargetVar % Name)//'"')
              ParticleVar % Values = NewValues(1:NoParticles)
            END IF
          END IF
          TargetVar => NULL()
          CYCLE
        END IF

      END IF

      ! In a serial case the nodes and particles are directly associated.
      ! In a parallel case we need to transfer the values from particles in
      ! different partitions to nodes.
      !---------------------------------------------------------------------
      IF( Parallel ) THEN
        NodeValues = 0._dp
        CALL ParticleAdvectParallel( Particles, NewValues, NodeValues, dofs )
      END IF

      ! Finally move the nodal values to the target variable
      !---------------------------------------------------------------------
      IF( Difference .OR. Derivative ) THEN
        IF( InternalVariable ) THEN
          CALL Fatal(Caller,'Operator needs a field variable: '//TRIM(OperName))
        END IF
        IF( ALLOCATED( InitValues ) ) DEALLOCATE( InitValues )
        ALLOCATE( InitValues( SIZE( ResultVar % Values ) ) )
        CALL GetFieldAtOrigin( TargetVar, ResultVar, InitValues )
      END IF

      IF( ASSOCIATED( DataVar ) ) THEN
        n = SIZE(ResultVar % Values)
        IF( Difference .OR. Derivative ) THEN
          ResultVar % Values = NodeValues(1:n) - InitValues
        ELSE IF( Cumulative ) THEN
          ResultVar % Values = NodeValues(1:n) + ResultVar % Values
        ELSE
          ResultVar % Values = NodeValues(1:n)
        END IF
      ELSE
        DO i=1,nsize
          k = i
          IF( ASSOCIATED( ResultVar % Perm ) ) k = ResultVar % Perm( k )
          IF( k == 0 ) CYCLE
          dofs = ResultVar % Dofs
          DO j=1,dofs
            IF( Difference .OR. Derivative ) THEN
              ResultVar % Values( dofs*(k-1)+j ) = NodeValues( dofs*(i-1)+j ) - InitValues( dofs*(k-1)+j )
            ELSE IF( Cumulative ) THEN
              ResultVar % Values( dofs*(k-1)+j ) = NodeValues( dofs*(i-1)+j ) + ResultVar % Values( dofs*(k-1)+j )
            ELSE
              ResultVar % Values( dofs*(k-1)+j ) = NodeValues( dofs*(i-1)+j )
            END IF
          END DO
        END DO
      END IF

      IF( Derivative ) ResultVar % Values = ResultVar % Values / dertime

      BLOCK
        INTEGER :: t, LocalPerm(10)
        REAL(KIND=DP) :: cval
        TYPE(Element_t), POINTER :: Element
        REAL(KIND=dp) :: DgScale
        LOGICAL :: GotScale

        IF( ResultVar % TYPE == variable_on_nodes_on_elements ) THEN

          DGScale = ListGetCReal( Solver % Values,'DG Nodes Scale',GotScale )
          IF(.NOT. GotScale ) DgScale = 1.0 / SQRT( 3.0_dp )
          GotScale = ( ABS( DGScale - 1.0_dp ) > TINY( DgScale ) )

          IF( GotScale ) THEN
            CALL Info(Caller,'Expanding shrinked DG field',Level=12)
            DO t=1, Mesh % NumberOfBulkElements
              Element => Mesh % Elements(t)
              n = Element % TYPE % NumberOfNodes
              LocalPerm(1:n) = ResultVar % Perm( Element % DGIndexes )
              IF( ANY( LocalPerm(1:n) == 0) ) CYCLE
              cval = SUM( ResultVar % Values( LocalPerm(1:n) ) ) / n
              DO i=1,n
                j = LocalPerm(i)
                ResultVar % Values(j) = cval + ( ResultVar % Values(j) - cval ) * ( 1.0_dp / DgScale )
              END DO
            END DO
          END IF
        END IF
      END BLOCK

      ! To allow computation of change in the standard manner the Variable
      ! is set to point to the one of interest. This is mainly used in the
      ! tests, or could be used in for convergence monitoring also.
      !---------------------------------------------------------------
      IF( NoVar == NoNorm ) THEN
        n = SIZE( ResultVar % Values )
        Norm = SUM( ResultVar % Values ** 2)

        ! Nodes at the interfaces belong to several partitions, count them only once
        IF( ParEnv % PEs > 1 .AND. ResultVar % TYPE == Variable_on_nodes ) THEN
          DO i=1,Mesh % NumberOfNodes
            IF( Mesh % ParallelInfo % NeighbourList(i) % Neighbours(1) == ParEnv % MyPe ) CYCLE
            j = i
            IF( ASSOCIATED( ResultVar % Perm ) ) j = ResultVar % Perm(i)
            IF( j == 0 ) CYCLE
            n = n - ResultVar % Dofs
            Norm = Norm - SUM( ResultVar % Values(ResultVar % Dofs*(j-1)+1:ResultVar % Dofs*j)**2 )
          END DO
        END IF

        n = ParallelReduction(n)
        Norm = ParallelReduction(Norm)
        Norm = SQRT(Norm/n)

        Change = 2.0 * ABS( Norm-PrevNorm ) / ( Norm + PrevNorm )
        PrevNorm = Norm

        Solver % Variable % Norm = Norm
        Solver % Variable % NonlinChange = Change
        Solver % Variable % Values = Norm

        ! Here the name is ComputeChange in order to get the change also to ElmerGUI
        ! albeit in a very dirt style. One could also edit ElmerGUI....
        WRITE( Message, '(a,g15.8,g15.8,a)') &
            'SS (ITER=1) (NRM,RELC): (',Norm, Change,' ) :: '//TRIM( ResultName )
        CALL Info( 'ComputeChange', Message, Level=3 )
      END IF
    END DO

    ! Allocate the local new temporal values
    IF(.NOT. Initiated ) THEN
      CALL Info(Caller,'Allocating for temporal value vectors',Level=15)
      NoVar = NoVar - 1
      IF( NoVar < 1 ) THEN
        CALL Fatal(Caller,'No target and result variables exist!')
      END IF
      ALLOCATE( NewValues( maxdim * Particles % NumberOfParticles ) )
      NewValues = 0.0_dp
      IF( Parallel ) THEN
        ALLOCATE( NodeValues( maxdim * nsize ) )
        NodeValues = 0.0_dp
      ELSE
        NodeValues => NewValues
      END IF
      Initiated = .TRUE.
      GOTO 100
    END IF

    DEALLOCATE( NewValues )
    IF( Parallel ) DEALLOCATE( NodeValues )
    Visited = .TRUE.

  END SUBROUTINE SetAdvectedField

!------------------------------------------------------------------------------
END SUBROUTINE ParticleAdvector
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Initialization for the primary solver: ParticleAdvector
!> \ingroup Solvers
!------------------------------------------------------------------------------
SUBROUTINE ParticleAdvector_Init( Model,Solver,dt,TransientSimulation )

  USE DefUtils
  USE Interpolation
  USE MeshBasics
  USE ElementUtils
  USE ParticleUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t), TARGET :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
! Local variables
!------------------------

  TYPE(ValueList_t), POINTER :: Params
  LOGICAL :: Found, AdvectElemental, AdvectDG, AdvectIp

  Params => GetSolverParams()

  ! These are default setting that make the operation of the advection solver
  ! possible. There should always be one passive particle for each active node.
  !---------------------------------------------------------------------------
  AdvectElemental = ListGetLogical( Params,'Advect Elemental',Found)
  AdvectDG = ListGetLogical( Params,'Advect DG',Found)
  AdvectIp = ListGetLogical( Params,'Advect Ip',Found)

  IF( AdvectElemental ) THEN
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),'-elem AdvectorData')
  ELSE IF( AdvectDg ) THEN
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),'-dg AdvectorData')
  ELSE IF( AdvectIp ) THEN
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),'-ip AdvectorData')
    ! This is not a good idea since if the solver is not active this will have size zero!
    !ELSE
    !  CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),'-nodal AdvectorData')
  END IF

  CALL ListAddInteger( Params,'Time Order',0 )
  CALL ListAddNewLogical( Params,'Particle Accurate At Face',.FALSE.)

  ! If we want to show a pseudonorm add a variable for which the norm
  ! is associated with.
  CALL ListAddNewString( Solver % Values,'Variable','-nooutput -global particleadvector_var')
  CALL ListAddNewLogical( Params,'No Matrix',.TRUE.)

END SUBROUTINE ParticleAdvector_Init

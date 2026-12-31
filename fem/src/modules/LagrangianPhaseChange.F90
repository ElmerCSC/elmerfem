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
! ******************************************************************************
! *
! *  Authors: Juha Ruokolainen, Peter Råback, Jussi Heikonen, Ville Savolainen
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 31 Dec 2026, from SteadyPhaseChange and TransientPhaseChange
! *
! *****************************************************************************/

!------------------------------------------------------------------------------
!> State and routines of the solver LagrangianPhaseChange.
!------------------------------------------------------------------------------
MODULE LagrangianPhaseChangeUtils

  USE DefUtils
  USE PhaseChangeUtils, ONLY : InterfaceNormal

  IMPLICIT NONE

  CHARACTER(*), PARAMETER :: Caller = 'LagrangianPhaseChange'

  INTEGER, PARAMETER :: UPDATE_ISOTHERM = 1, UPDATE_FLUX = 2

  !> What is remembered of the interface between the visits. Each solver has its own.
  TYPE Interface_t
    LOGICAL :: Initialized = .FALSE.
    INTEGER :: Visits = 0

    ! Geometry of the interface
    INTEGER, ALLOCATABLE :: Elements(:)      ! indexes to Mesh % Elements

    ! Table of the nodes of the interface. In parallel it is the same in all partitions.
    INTEGER :: nNodes = 0
    INTEGER, ALLOCATABLE :: NodeOf(:)        ! node of the mesh, or zero if not in this partition
    INTEGER, ALLOCATABLE :: IndexOf(:)       ! the inverse of the above, zero if not at interface
    REAL(KIND=dp), ALLOCATABLE :: Coord(:,:)

    INTEGER :: NormalDir = 0, TangentDir = 0 ! coordinates over and along the interface
    INTEGER :: TripNode = 0, AxisNode = 0    ! the ends in 2D, indexes to the table
    REAL(KIND=dp) :: Width = 0.0_dp, PrevNorm = 0.0_dp

    ! Isotherm update
    LOGICAL :: Newton = .FALSE.
    REAL(KIND=dp) :: Acceleration = 1.0_dp, PrevMean(0:3) = 0.0_dp
    REAL(KIND=dp), ALLOCATABLE :: PrevTemp(:)

    ! Isotherm update in transient simulation, see LatentHeatCoefficient
    REAL(KIND=dp) :: StepStart = -HUGE(1.0_dp), MeltPoint = 0.0_dp
    REAL(KIND=dp), ALLOCATABLE :: Slope(:)                    ! dT/dc at the interface
    REAL(KIND=dp), ALLOCATABLE :: Surface(:), StepSurface(:)  ! now, and at the start of the timestep

    ! Flux update
    LOGICAL :: GotPull = .FALSE.
    INTEGER :: PullTimestep = -1
    REAL(KIND=dp) :: PullVelo = 0.0_dp, PullPos = 0.0_dp, PrevPullPos = 0.0_dp
    REAL(KIND=dp), ALLOCATABLE :: Loads(:), PrevLoads(:)
    LOGICAL, ALLOCATABLE :: NoSmoothing(:)   ! the edge of the interface
  END TYPE Interface_t

  TYPE(Interface_t), ALLOCATABLE, TARGET, SAVE :: Interfaces(:)

CONTAINS

!------------------------------------------------------------------------------
!> The interface of the given solver
!------------------------------------------------------------------------------
  FUNCTION GetInterface( Solver ) RESULT( Front )
    TYPE(Solver_t) :: Solver
    TYPE(Interface_t), POINTER :: Front

    IF( .NOT. ALLOCATED( Interfaces ) ) ALLOCATE( Interfaces( CurrentModel % NumberOfSolvers ) )
    Front => Interfaces( Solver % SolverId )
  END FUNCTION GetInterface


!------------------------------------------------------------------------------
!> The method given by "Interface Update". By default the isotherm is followed in
!> steady state, and the heat flux in transient simulation.
!------------------------------------------------------------------------------
  FUNCTION GetUpdateMethod( Params, Transient ) RESULT( Method )
    TYPE(ValueList_t), POINTER :: Params
    LOGICAL, INTENT(IN) :: Transient
    INTEGER :: Method

    CHARACTER(LEN=MAX_NAME_LEN) :: str
    LOGICAL :: Found

    str = ListGetString( Params,'Interface Update',Found )
    IF( .NOT. Found ) THEN
      Method = MERGE( UPDATE_FLUX, UPDATE_ISOTHERM, Transient )
    ELSE IF( str == 'isotherm' ) THEN
      Method = UPDATE_ISOTHERM
    ELSE IF( str == 'flux' ) THEN
      Method = UPDATE_FLUX
      IF( .NOT. Transient ) CALL Fatal(Caller,'"Interface Update = Flux" needs a transient simulation')
    ELSE
      CALL Fatal(Caller,'"Interface Update" should be "Isotherm" or "Flux", not: '//TRIM(str))
    END IF
  END FUNCTION GetUpdateMethod


!------------------------------------------------------------------------------
!> Find the elements and nodes of the interface, and its orientation.
!------------------------------------------------------------------------------
  SUBROUTINE InitInterface( Front, Solver, Method )
    TYPE(Interface_t) :: Front
    TYPE(Solver_t) :: Solver
    INTEGER, INTENT(IN) :: Method

    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp) :: Extent(3)
    INTEGER :: MinNode(3), MaxNode(3), t, j, n, dim
    LOGICAL :: Found, Flagged

    Mesh => Solver % Mesh
    dim = CoordinateSystemDimension()

    ! The isotherm needs no equation, so its interface may be given just by the boundary
    ! condition. The flux is solved with the active elements.
    Flagged = ( Method == UPDATE_ISOTHERM )
    IF( Flagged ) Flagged = ListCheckPresentAnyBC( CurrentModel,'Phase Change' )

    IF( Flagged ) THEN
      ALLOCATE( Front % Elements( Mesh % NumberOfBoundaryElements ) )
      n = 0
      DO t=1,Mesh % NumberOfBoundaryElements
        Element => GetBoundaryElement(t)
        IF( GetElementFamily( Element ) == 1 ) CYCLE
        IF( .NOT. GetLogical( GetBC( Element ),'Phase Change',Found ) ) CYCLE
        n = n + 1
        Front % Elements(n) = Element % ElementIndex
      END DO
      Front % Elements = Front % Elements(1:n)
    ELSE
      n = Solver % NumberOfActiveElements
      ALLOCATE( Front % Elements(n) )
      IF( n > 0 ) Front % Elements = Solver % ActiveElements(1:n)
    END IF

    CALL CreateNodeTable( Front, Mesh )
    CALL CheckSplitElements( Front, Mesh )
    CALL Info(Caller,'Number of interface elements: '//I2S(n),Level=5)
    CALL Info(Caller,'Number of interface nodes: '//I2S(Front % nNodes),Level=5)
    IF( Front % nNodes == 0 ) CALL Fatal(Caller,'There is no phase change interface!')

    CALL GetTableCoordinates( Front, Mesh )
    Extent = 0.0_dp
    DO j=1,dim
      MinNode(j) = MINLOC( Front % Coord(j,:), 1 )
      MaxNode(j) = MAXLOC( Front % Coord(j,:), 1 )
      Extent(j) = Front % Coord(j,MaxNode(j)) - Front % Coord(j,MinNode(j))
    END DO

    ! The interface extends the least in its normal direction
    Front % NormalDir = ListGetInteger( Solver % Values,'Normal Direction',Found,minv=1,maxv=dim )
    IF( .NOT. Found ) Front % NormalDir = MINLOC( Extent(1:dim), 1 )
    CALL Info(Caller,'Normal coordinate of the interface: '//I2S(Front % NormalDir),Level=7)

    ! In 2D the ends of the interface are the axis and the triple point
    IF( dim == 2 ) THEN
      j = 3 - Front % NormalDir
      Front % TangentDir = j
      Front % Width = Extent(j)
      Front % TripNode = MaxNode(j)
      Front % AxisNode = MinNode(j)
    END IF
  END SUBROUTINE InitInterface


!------------------------------------------------------------------------------
!> Create the table of the nodes of the interface. When the partitions are divided along the
!> interface, its elements are only on one side. By the table the other side also knows where
!> the interface is.
!------------------------------------------------------------------------------
  SUBROUTINE CreateNodeTable( Front, Mesh )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh

    INTEGER, ALLOCATABLE :: Ids(:), AllIds(:), Counts(:), Offsets(:)
    LOGICAL, ALLOCATABLE :: HasNode(:)
    INTEGER :: t, i, k, n, m, lo, hi, ierr

    ALLOCATE( HasNode( Mesh % NumberOfNodes ), Front % IndexOf( Mesh % NumberOfNodes ) )
    HasNode = .FALSE.
    Front % IndexOf = 0
    DO t=1,SIZE( Front % Elements )
      HasNode( Mesh % Elements( Front % Elements(t) ) % NodeIndexes ) = .TRUE.
    END DO

    n = COUNT( HasNode )
    Ids = PACK( [(i,i=1,Mesh % NumberOfNodes)], HasNode )

    IF( ParEnv % PEs <= 1 ) THEN
      Front % nNodes = n
      Front % NodeOf = Ids
      DO i=1,n
        Front % IndexOf( Ids(i) ) = i
      END DO
      RETURN
    END IF

    ! Gather the global numbers, sort them and remove the duplicates
    Ids = Mesh % ParallelInfo % GlobalDOFs( Ids )
    CALL MPI_COMM_SIZE( ParEnv % ActiveComm, m, ierr )
    ALLOCATE( Counts(m), Offsets(m) )
    CALL MPI_ALLGATHER( n, 1, MPI_INTEGER, Counts, 1, MPI_INTEGER, ParEnv % ActiveComm, ierr )
    Offsets(1) = 0
    DO i=2,m
      Offsets(i) = Offsets(i-1) + Counts(i-1)
    END DO
    m = SUM( Counts )
    ALLOCATE( AllIds(m) )
    CALL MPI_ALLGATHERV( Ids, n, MPI_INTEGER, AllIds, Counts, Offsets, MPI_INTEGER, &
        ParEnv % ActiveComm, ierr )
    IF( m > 1 ) CALL Sort( m, AllIds )
    k = 0
    DO i=1,m
      IF( k > 0 ) THEN
        IF( AllIds(i) == AllIds(k) ) CYCLE
      END IF
      k = k + 1
      AllIds(k) = AllIds(i)
    END DO

    Front % nNodes = k
    ALLOCATE( Front % NodeOf(k) )
    Front % NodeOf = 0
    DO i=1,Mesh % NumberOfNodes
      n = Mesh % ParallelInfo % GlobalDOFs(i)
      lo = 1
      hi = k
      DO WHILE( lo < hi )
        m = ( lo + hi ) / 2
        IF( AllIds(m) < n ) THEN
          lo = m + 1
        ELSE
          hi = m
        END IF
      END DO
      IF( k == 0 ) CYCLE
      IF( AllIds(lo) /= n ) CYCLE
      Front % IndexOf(i) = lo
      Front % NodeOf(lo) = i
    END DO
  END SUBROUTINE CreateNodeTable


!------------------------------------------------------------------------------
!> When the partitions are divided along the interface and there are no halo elements, both of
!> them may have a copy of the same element of the interface with just their own parent.
!> Then all boundary terms there, also in the heat equation, would be taken twice.
!------------------------------------------------------------------------------
  SUBROUTINE CheckSplitElements( Front, Mesh )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh

    TYPE(Element_t), POINTER :: Element
    INTEGER, ALLOCATABLE :: Keys(:,:), AllKeys(:,:), Counts(:), Offsets(:), First(:), Next(:)
    INTEGER :: t, i, j, k, n, m, nCopies, Ind(4), ierr

    IF( ParEnv % PEs <= 1 ) RETURN

    ! Gather the sorted corner nodes of the elements that miss a parent
    ALLOCATE( Keys( 4,SIZE( Front % Elements ) ) )
    n = 0
    DO t=1,SIZE( Front % Elements )
      Element => Mesh % Elements( Front % Elements(t) )
      IF( ASSOCIATED( Element % BoundaryInfo % Left ) .AND. &
          ASSOCIATED( Element % BoundaryInfo % Right ) ) CYCLE
      k = Element % TYPE % ElementCode / 100
      Ind = 0
      Ind(1:k) = Front % IndexOf( Element % NodeIndexes(1:k) )
      CALL Sort( k, Ind )
      n = n + 1
      Keys(:,n) = Ind
    END DO

    CALL MPI_COMM_SIZE( ParEnv % ActiveComm, m, ierr )
    ALLOCATE( Counts(m), Offsets(m) )
    CALL MPI_ALLGATHER( 4*n, 1, MPI_INTEGER, Counts, 1, MPI_INTEGER, ParEnv % ActiveComm, ierr )
    Offsets(1) = 0
    DO i=2,m
      Offsets(i) = Offsets(i-1) + Counts(i-1)
    END DO
    m = SUM( Counts ) / 4
    ALLOCATE( AllKeys(4,m), Next(m), First( Front % nNodes ) )
    CALL MPI_ALLGATHERV( Keys, 4*n, MPI_INTEGER, AllKeys, Counts, Offsets, MPI_INTEGER, &
        ParEnv % ActiveComm, ierr )

    ! Compare to the previous ones that have the same first node
    nCopies = 0
    First = 0
    DO i=1,m
      k = AllKeys(1,i)
      j = First(k)
      DO WHILE( j > 0 )
        IF( ALL( AllKeys(:,i) == AllKeys(:,j) ) ) nCopies = nCopies + 1
        j = Next(j)
      END DO
      Next(i) = First(k)
      First(k) = i
    END DO

    IF( nCopies > 0 ) CALL Fatal(Caller,'The partitions are divided along the interface so that '// &
        I2S(nCopies)//' of its elements are in two partitions. In ElmerGrid, remove '// &
        '"-partnobcoptim" or add "-halo"!')
  END SUBROUTINE CheckSplitElements


  SUBROUTINE GetTableCoordinates( Front, Mesh )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh
    INTEGER :: i, j

    IF( .NOT. ALLOCATED( Front % Coord ) ) ALLOCATE( Front % Coord(3,Front % nNodes) )
    Front % Coord = -HUGE( 1.0_dp )
    DO i=1,Front % nNodes
      j = Front % NodeOf(i)
      IF( j > 0 ) Front % Coord(:,i) = &
          [ Mesh % Nodes % x(j), Mesh % Nodes % y(j), Mesh % Nodes % z(j) ]
    END DO
    CALL TableReduce( Front % Coord, SIZE( Front % Coord ), MPI_MAX )
  END SUBROUTINE GetTableCoordinates


!------------------------------------------------------------------------------
!> Combine the values of the partitions by the given operation.
!------------------------------------------------------------------------------
  SUBROUTINE TableReduce( x, n, oper )
    INTEGER, INTENT(IN) :: n, oper
    REAL(KIND=dp) :: x(n)
    REAL(KIND=dp), ALLOCATABLE :: y(:)
    INTEGER :: ierr

    IF( ParEnv % PEs <= 1 .OR. n == 0 ) RETURN
    ALLOCATE( y(n) )
    y = x
    CALL MPI_ALLREDUCE( y, x, n, MPI_DOUBLE_PRECISION, oper, ParEnv % ActiveComm, ierr )
  END SUBROUTINE TableReduce


!------------------------------------------------------------------------------
!> The values of a nodal field in the table of the interface nodes.
!------------------------------------------------------------------------------
  FUNCTION TableField( Front, Var ) RESULT( x )
    TYPE(Interface_t) :: Front
    TYPE(Variable_t), POINTER :: Var        !< in parallel this may be missing
    REAL(KIND=dp) :: x( Front % nNodes )
    INTEGER :: i, k

    x = -HUGE( 1.0_dp )
    IF( ASSOCIATED( Var ) ) THEN
      DO i=1,Front % nNodes
        k = Front % NodeOf(i)
        IF( k > 0 ) k = Var % Perm(k)
        IF( k > 0 ) x(i) = Var % Values(k)
      END DO
    END IF
    CALL TableReduce( x, Front % nNodes, MPI_MAX )
    IF( ANY( x <= -HUGE( 1.0_dp ) ) ) &
        CALL Fatal(Caller,'A field does not exist at all nodes of the interface!')
  END FUNCTION TableField


!------------------------------------------------------------------------------
!> With halo elements the same element may be in many partitions. This is the share of
!> this partition, as it is also in DefaultUpdateEquations.
!------------------------------------------------------------------------------
  FUNCTION ElementShare( Element ) RESULT( Share )
    TYPE(Element_t) :: Element
    REAL(KIND=dp) :: Share
    INTEGER :: n, nOwn

    Share = 1.0_dp
    IF( ParEnv % PEs <= 1 ) RETURN
    IF( .NOT. ASSOCIATED( Element % BoundaryInfo ) ) THEN
      IF( Element % PartIndex /= ParEnv % MyPe ) Share = 0.0_dp
      RETURN
    END IF

    n = 0
    nOwn = 0
    IF( ASSOCIATED( Element % BoundaryInfo % Left ) ) THEN
      n = n + 1
      IF( Element % BoundaryInfo % Left % PartIndex == ParEnv % MyPe ) nOwn = nOwn + 1
    END IF
    IF( ASSOCIATED( Element % BoundaryInfo % Right ) ) THEN
      n = n + 1
      IF( Element % BoundaryInfo % Right % PartIndex == ParEnv % MyPe ) nOwn = nOwn + 1
    END IF
    IF( n > 0 ) Share = REAL( nOwn, dp ) / n
  END FUNCTION ElementShare


!------------------------------------------------------------------------------
!> The heat equation should have the other one of the two interface conditions than what is
!> used here. Otherwise the result is wrong, or the interface does not move.
!------------------------------------------------------------------------------
  SUBROUTINE CheckInterfaceBC( Front, Mesh, TempVar, Method )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Variable_t), POINTER :: TempVar
    INTEGER, INTENT(IN) :: Method

    TYPE(Element_t), POINTER :: Element
    TYPE(ValueList_t), POINTER :: BC, Material
    CHARACTER(LEN=MAX_NAME_LEN) :: TempName
    REAL(KIND=dp) :: Pull, Latent( Mesh % MaxElementNodes ), Velo( Mesh % MaxElementNodes )
    INTEGER :: t, i, n, nFixed, nFree, nNoFlux
    LOGICAL :: Found, Flux

    TempName = TempVar % Name
    nFixed = 0
    nFree = 0
    nNoFlux = 0

    DO t=1,SIZE( Front % Elements )
      Element => Mesh % Elements( Front % Elements(t) )
      BC => GetBC( Element )

      IF( ListCheckPresent( BC,TempName ) ) THEN
        ! The condition may be set only at times
        IF( .NOT. ListCheckPresent( BC,TRIM(TempName)//' Condition' ) ) nFixed = nFixed + 1
        CYCLE
      END IF
      nFree = nFree + 1

      Flux = ListCheckPresent( BC,'Heat Flux' ) .OR. ListCheckPrefix( BC,'Phase Velocity' ) .OR. &
          ListCheckPresent( BC,TRIM(TempName)//' Load' )
      IF( Flux ) CYCLE

      ! The flux is needed only if there is something to solidify
      IF( Element % BodyId < 1 ) CYCLE
      Material => GetMaterial( Element, Found )
      IF( .NOT. Found ) CYCLE
      n = Element % TYPE % NumberOfNodes
      Latent(1:n) = ListGetReal( Material,'Latent Heat',n,Element % NodeIndexes,Found )
      IF( .NOT. Found ) CYCLE
      Pull = 0.0_dp
      DO i=1,3
        Velo(1:n) = ListGetReal( Material,'Convection Velocity '//I2S(i),n,Element % NodeIndexes,Found )
        IF( Found ) Pull = Pull + SUM( ABS( Velo(1:n) ) )
      END DO
      IF( Pull > 0.0_dp .AND. ANY( Latent(1:n) /= 0.0_dp ) ) nNoFlux = nNoFlux + 1
    END DO

    nFixed = ParallelReduction( nFixed )
    nFree = ParallelReduction( nFree )
    nNoFlux = ParallelReduction( nNoFlux )

    IF( Method == UPDATE_ISOTHERM ) THEN
      IF( nFixed > 0 ) CALL Fatal(Caller,'The isotherm update cannot move an interface where "'// &
          TRIM(TempName)//'" is fixed by a boundary condition. Give there the latent heat as '// &
          '"Heat Flux" instead, or use "Interface Update = Flux".')
      IF( nNoFlux > 0 ) CALL Warn(Caller,'The material is pulled through the interface but there is '// &
          'no "Heat Flux" for the latent heat, elements: '//I2S(nNoFlux))
    ELSE
      IF( nFree > 0 ) CALL Warn(Caller,'The flux update assumes that "'//TRIM(TempName)// &
          '" is fixed to the melting point by a boundary condition. It is missing from elements: '// &
          I2S(nFree))
    END IF
  END SUBROUTINE CheckInterfaceBC


!> In transient simulation the temperature is carried with the moving mesh unless the heat
!> equation has the mesh velocity, and it uses that only when it has convection.
!------------------------------------------------------------------------------
  SUBROUTINE CheckMeshVelocity( Front, Mesh )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh

    TYPE(Element_t), POINTER :: Element, Parent
    CHARACTER(LEN=MAX_NAME_LEN) :: str
    INTEGER :: t, i, k, nVelo, nNoConv
    LOGICAL :: Found

    nVelo = 0
    IF( ASSOCIATED( VariableGet( Mesh % Variables,'Mesh Velocity',ThisOnly=.TRUE. ) ) ) nVelo = 1
    ! The variable is there also when it is not computed
    DO i=1,CurrentModel % NumberOfSolvers
      IF( .NOT. ListGetLogical( CurrentModel % Solvers(i) % Values,'Compute Mesh Velocity',Found ) &
          .AND. Found ) nVelo = 0
    END DO
    IF( ParallelReduction( nVelo ) == 0 ) THEN
      CALL Warn(Caller,'There is no "Mesh Velocity", and the heat equation neglects the movement '// &
          'of the mesh. Do not set "Compute Mesh Velocity = False" in the mesh update solver.')
    END IF

    nNoConv = 0
    DO t=1,SIZE( Front % Elements )
      Element => Mesh % Elements( Front % Elements(t) )
      DO i=1,2
        IF( i == 1 ) THEN
          Parent => Element % BoundaryInfo % Left
        ELSE
          Parent => Element % BoundaryInfo % Right
        END IF
        IF( .NOT. ASSOCIATED( Parent ) ) CYCLE
        k = ListGetInteger( CurrentModel % Bodies( Parent % BodyId ) % Values,'Equation',Found )
        IF( .NOT. Found ) CYCLE
        str = ListGetString( CurrentModel % Equations(k) % Values,'Convection',Found )
        IF( .NOT. Found ) str = 'none'
        IF( str /= 'constant' .AND. str /= 'computed' ) nNoConv = nNoConv + 1
      END DO
    END DO
    IF( ParallelReduction( nNoConv ) > 0 ) THEN
      CALL Warn(Caller,'The heat equation uses the velocity of the mesh only with convection. '// &
          'Set "Convection = Constant" (or "Computed") in the equation of the solid and the liquid.')
    END IF
  END SUBROUTINE CheckMeshVelocity


!------------------------------------------------------------------------------
  FUNCTION MaterialFlag( BodyId, Name ) RESULT( Flag )
    INTEGER, INTENT(IN) :: BodyId
    CHARACTER(LEN=*) :: Name
    LOGICAL :: Flag, Found
    INTEGER :: k

    Flag = .FALSE.
    k = ListGetInteger( CurrentModel % Bodies(BodyId) % Values,'Material',Found )
    IF( Found ) Flag = ListGetLogical( CurrentModel % Materials(k) % Values,Name,Found )
  END FUNCTION MaterialFlag


!------------------------------------------------------------------------------
!> Update the surface by mapping it to the isotherm of the melting point. Here the heat
!> equation has the latent heat flux as a boundary condition, see MeltingHeat.
!> When close to the solution the position may be found also from how the temperature
!> changed in the previous update (secant method, called Newton in the keywords).
!------------------------------------------------------------------------------
  SUBROUTINE IsothermUpdate( Front, Solver, SurfVar, TempVar, WithVelo )
    TYPE(Interface_t) :: Front
    TYPE(Solver_t), TARGET :: Solver
    TYPE(Variable_t), POINTER :: SurfVar    !< in parallel this may be missing
    TYPE(Variable_t), POINTER :: TempVar
    LOGICAL, INTENT(IN) :: WithVelo         !< include the latent heat of the moving interface

    TYPE(ValueList_t), POINTER :: Params
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Element_t), POINTER :: Element
    TYPE(Variable_t), POINTER :: Var, MoveVar
    TYPE(Solver_t), POINTER :: pSolver
    REAL(KIND=dp), POINTER :: Values(:)
    REAL(KIND=dp), ALLOCATABLE :: Segments(:,:,:), Temp(:), Move(:), Surface(:)
    REAL(KIND=dp) :: MeltPoint, dTemp, Relax, NewtonTol, Norm, Change, TripMove
    LOGICAL :: Found, TripFixed, UseGradient
    INTEGER :: t, i, j, k, nSegments, dim
    CHARACTER(LEN=MAX_NAME_LEN) :: DiffName

    dim = CoordinateSystemDimension()
    Params => Solver % Values
    Mesh => Solver % Mesh
    pSolver => Solver
    TripMove = 0.0_dp

    ! The latest change of the surface
    MoveVar => NULL()
    IF( ASSOCIATED( SurfVar ) ) THEN
      DiffName = TRIM( SurfaceName( Solver ) )//'Diff'
      MoveVar => VariableGet( Mesh % Variables, DiffName )
      IF( .NOT. ASSOCIATED( MoveVar ) ) THEN
        ALLOCATE( Values( SIZE( SurfVar % Values ) ) )
        Values = 0.0_dp
        CALL VariableAdd( Mesh % Variables, Mesh, pSolver, DiffName, 1, Values, SurfVar % Perm )
        MoveVar => VariableGet( Mesh % Variables, DiffName )
      END IF
    END IF

    IF( .NOT. ALLOCATED( Front % PrevTemp ) ) THEN
      ALLOCATE( Front % PrevTemp( Front % nNodes ) )
      Front % PrevTemp = 0.0_dp
    END IF

    TripFixed = ListGetLogical( Params,'Triple Point Fixed',Found )
    IF( dim == 3 .AND. TripFixed ) CALL Fatal(Caller,'"Triple Point Fixed" is not implemented in 3D')

    Temp = TableField( Front, TempVar )
    IF( Front % TripNode > 0 ) CALL ListAddConstReal( CurrentModel % Simulation, &
        'res: Triple point temperature',Temp( Front % TripNode ) )

    IF( .NOT. IsPassive( Front, Params ) ) THEN
      IF( TripFixed ) THEN
        MeltPoint = Temp( Front % TripNode )
      ELSE
        MeltPoint = GetMeltingPoint()
      END IF

      ! The contour lines are only for 2D
      UseGradient = ListGetLogical( Params,'Isotherm From Gradient',Found )
      IF( dim == 3 ) UseGradient = .TRUE.

      k = ListGetInteger( Params,'Nonlinear System Newton After Iterations',Found )
      IF( Found .AND. Front % Visits > k ) Front % Newton = .TRUE.
      NewtonTol = ListGetConstReal( Params,'Nonlinear System Newton After Tolerance',Found )

      CALL GetTableCoordinates( Front, Mesh )

      ALLOCATE( Move( Front % nNodes ) )
      IF( WithVelo ) THEN
        CALL Info(Caller,'Updating the interface with the latent heat of its movement',Level=4)
        CALL TransientMove( Front, Mesh, TempVar, TableField( Front, SurfVar ), Temp, MeltPoint, Move )
      ELSE IF( Front % Newton ) THEN
        CALL Info(Caller,'Updating the interface by the secant method',Level=4)
        Move = TableField( Front, MoveVar )
        DO i=1,Front % nNodes
          dTemp = Temp(i) - Front % PrevTemp(i)
          IF( ABS( dTemp ) < AEPS ) THEN
            CALL Warn(Caller,'Very small temperature update.')
            dTemp = 1.0_dp
          END IF
          Move(i) = Move(i) * ( MeltPoint - Temp(i) ) / dTemp
        END DO
      ELSE IF( UseGradient ) THEN
        CALL Info(Caller,'Updating the interface by the temperature gradient',Level=4)
        CALL GradientDistance( Front, Mesh, TempVar, Temp, MeltPoint, Move )
      ELSE
        CALL Info(Caller,'Updating the interface to the isotherm',Level=4)
        DO t=1,SIZE( Front % Elements )
          Element => Mesh % Elements( Front % Elements(t) )
          IF( Element % TYPE % ElementCode < 200 .OR. Element % TYPE % ElementCode > 203 ) CALL &
              Fatal(Caller,'The isotherm is only for elements 202 and 203, use "Isotherm From Gradient"!')
        END DO
        CALL CreateIsotherm( Front, Mesh, TempVar, MeltPoint, Segments, nSegments )
        IF( ListGetLogical( Params,'Save Isotherm',Found ) ) THEN
          IF( ParEnv % MyPe == 0 ) CALL SaveIsotherm( Segments, nSegments )
        END IF
        DO i=1,Front % nNodes
          Move(i) = DistanceToIsotherm( Front, i, Segments, nSegments )
        END DO
      END IF

      IF( TripFixed ) Move( Front % TripNode ) = 0.0_dp
      Front % PrevTemp = Temp

      Relax = GetCReal( Params,'Nonlinear System Relaxation Factor',Found )
      IF( .NOT. Found ) Relax = 1.0_dp
      IF( .NOT. WithVelo ) CALL LumpedAcceleration( Front, Params, Mesh, Move, Temp, MeltPoint )

      Move = Relax * Front % Acceleration * Move
      IF( Front % TripNode > 0 ) TripMove = Move( Front % TripNode )

      IF( ASSOCIATED( SurfVar ) ) THEN
        DO i=1,Front % nNodes
          j = Front % NodeOf(i)
          IF( j == 0 ) CYCLE
          k = SurfVar % Perm(j)
          IF( k == 0 ) CYCLE
          MoveVar % Values(k) = Move(i)
          SurfVar % Values(k) = SurfVar % Values(k) + Move(i)
        END DO
      END IF
      Surface = TableField( Front, SurfVar )
      IF( WithVelo ) Front % Surface = Surface

      Norm = SUM( Surface**2 )
      Change = SUM( Move**2 )
      IF( Norm > 0.0_dp ) Change = SQRT( Change / Norm )
      Norm = SQRT( Norm / Front % nNodes )
      IF( Change < NewtonTol ) Front % Newton = .TRUE.
      IF( ASSOCIATED( Solver % Variable ) ) Solver % Variable % Norm = Norm
      IF( ParEnv % PEs > 1 ) CALL SteadyChange( Front, Solver, Norm )

      CALL InfoReal('Result norm:',Norm)
      CALL InfoReal('Relative change:',Change)
      CALL InfoReal('Max height:',MAXVAL( ABS( Surface ) ))
      CALL InfoReal('Max change in height:',MAXVAL( ABS( Move ) ))
      IF( Front % Width > 0.0_dp ) CALL InfoReal('Max angle:',MAXVAL( ABS( Surface ) ) / Front % Width)
      CALL InfoReal('Max temperature difference:',MAXVAL( ABS( Temp - MeltPoint ) ))

      IF( ListGetLogical( Params,'Internal Mesh Movement',Found ) ) CALL BoxMoveMesh( Front, Mesh, Move )
    END IF

    IF( Front % TripNode > 0 ) &
        CALL ListAddConstReal( CurrentModel % Simulation,'res: triple point movement',TripMove )

    ! Have the y-coordinate as a variable so that it may be saved
    Var => VariableGet( Mesh % Variables,'NewY',ThisOnly=.TRUE. )
    IF( .NOT. ASSOCIATED( Var ) ) THEN
      Values => Mesh % Nodes % y(1:Mesh % NumberOfNodes)
      CALL VariableAdd( Mesh % Variables, Mesh, pSolver,'NewY',1,Values,Secondary=.TRUE. )
    END IF
  END SUBROUTINE IsothermUpdate


!------------------------------------------------------------------------------
!> The steady state convergence of the surface in parallel, as in ComputeChange with the
!> default measure. The norm is over the nodes of the interface, and hence the same as in serial.
!------------------------------------------------------------------------------
  SUBROUTINE SteadyChange( Front, Solver, Norm )
    TYPE(Interface_t) :: Front
    TYPE(Solver_t) :: Solver
    REAL(KIND=dp), INTENT(IN) :: Norm

    REAL(KIND=dp) :: Change, Tol
    LOGICAL :: Found

    Change = ABS( Norm - Front % PrevNorm )
    IF( .NOT. ListGetLogical( Solver % Values,'Steady State Convergence Absolute',Found ) ) THEN
      IF( Norm + Front % PrevNorm > 0.0_dp ) Change = 2 * Change / ( Norm + Front % PrevNorm )
    END IF
    Front % PrevNorm = Norm

    WRITE( Message,'(A,I0,A,2ES16.8,A)') 'SS (ITER=',Front % Visits,') (NRM,RELC): (',Norm,Change, &
        ' ) :: '//TRIM( ListGetString( Solver % Values,'Equation',Found ) )
    CALL Info(Caller,Message,Level=3)

    ! All partitions must have the result as the solution is finished only if all agree
    IF( .NOT. ASSOCIATED( Solver % Variable ) ) ALLOCATE( Solver % Variable )
    Solver % Variable % Norm = Norm
    Solver % Variable % SteadyChange = Change
    Tol = ListGetCReal( Solver % Values,'Steady State Convergence Tolerance',Found )
    IF( Found ) Solver % Variable % SteadyConverged = MERGE( 1, 0, Change <= Tol )
  END SUBROUTINE SteadyChange


!------------------------------------------------------------------------------
!> The surface is the variable of the solver, or if there is none, "Surface Variable".
!------------------------------------------------------------------------------
  FUNCTION SurfaceName( Solver ) RESULT( Name )
    TYPE(Solver_t) :: Solver
    CHARACTER(LEN=MAX_NAME_LEN) :: Name
    LOGICAL :: Found

    Found = ASSOCIATED( Solver % Variable )
    IF( Found ) Found = ASSOCIATED( Solver % Variable % Perm )
    IF( Found ) THEN
      Name = ComponentName( Solver % Variable )
    ELSE
      Name = ListGetString( Solver % Values,'Surface Variable',Found )
      IF( .NOT. Found ) Name = 'Surface'
    END IF
  END FUNCTION SurfaceName


!------------------------------------------------------------------------------
!> The interface may be kept fixed on the first visits.
!------------------------------------------------------------------------------
  FUNCTION IsPassive( Front, Params ) RESULT( Passive )
    TYPE(Interface_t) :: Front
    TYPE(ValueList_t), POINTER :: Params
    LOGICAL :: Passive, Found

    Passive = ListGetInteger( Params,'Passive Steps',Found ) >= Front % Visits
  END FUNCTION IsPassive


  SUBROUTINE InfoReal( Text, Value )
    CHARACTER(LEN=*) :: Text
    REAL(KIND=dp) :: Value

    WRITE( Message,'(A,T35,ES12.4)') Text,Value
    CALL Info(Caller,Message,Level=5)
  END SUBROUTINE InfoReal


  FUNCTION GetMeltingPoint() RESULT( MeltPoint )
    REAL(KIND=dp) :: MeltPoint
    INTEGER :: k
    LOGICAL :: Found

    DO k=1,CurrentModel % NumberOfMaterials
      MeltPoint = GetCReal( CurrentModel % Materials(k) % Values,'Melting Point',Found )
      IF( Found ) EXIT
    END DO
    IF( .NOT. Found ) CALL Fatal(Caller,'"Melting Point" is not given in any material!')
    CALL InfoReal('Melting point:',MeltPoint)
  END FUNCTION GetMeltingPoint


!------------------------------------------------------------------------------
!> The bodies where the isotherm is searched from.
!------------------------------------------------------------------------------
  FUNCTION PhaseBodies( Front, Mesh ) RESULT( ActiveBody )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh
    LOGICAL :: ActiveBody( CurrentModel % NumberOfBodies )

    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp) :: x( CurrentModel % NumberOfBodies )
    LOGICAL :: AnySolid, AnyLiquid
    INTEGER :: i, t

    ! The isotherm is searched from the solid and the liquid. If the materials do not tell
    ! which they are, then from the bodies next to the interface.
    AnySolid = .FALSE.
    AnyLiquid = .FALSE.
    DO i=1,CurrentModel % NumberOfBodies
      ActiveBody(i) = MaterialFlag(i,'Solid') .OR. MaterialFlag(i,'Liquid')
      AnySolid = AnySolid .OR. MaterialFlag(i,'Solid')
      AnyLiquid = AnyLiquid .OR. MaterialFlag(i,'Liquid')
    END DO
    IF( .NOT. ( AnySolid .AND. AnyLiquid ) ) THEN
      DO t=1,SIZE( Front % Elements )
        Element => Mesh % Elements( Front % Elements(t) )
        IF( ASSOCIATED( Element % BoundaryInfo % Left ) ) &
            ActiveBody( Element % BoundaryInfo % Left % BodyId ) = .TRUE.
        IF( ASSOCIATED( Element % BoundaryInfo % Right ) ) &
            ActiveBody( Element % BoundaryInfo % Right % BodyId ) = .TRUE.
      END DO
    END IF

    ! In parallel some of the bodies may be seen only by other partitions
    IF( ParEnv % PEs > 1 ) THEN
      x = MERGE( 1.0_dp, 0.0_dp, ActiveBody )
      CALL TableReduce( x, SIZE( x ), MPI_MAX )
      ActiveBody = x > 0.5_dp
    END IF
  END FUNCTION PhaseBodies


!------------------------------------------------------------------------------
!> Find the line segments where the temperature is that of the melting point. The ends of
!> each segment are in the order of the coordinate along the interface.
!------------------------------------------------------------------------------
  SUBROUTINE CreateIsotherm( Front, Mesh, TempVar, MeltPoint, Segments, nSegments )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Variable_t), POINTER :: TempVar
    REAL(KIND=dp), INTENT(IN) :: MeltPoint
    REAL(KIND=dp), ALLOCATABLE :: Segments(:,:,:)   !< coordinate, end, segment
    INTEGER, INTENT(OUT) :: nSegments

    TYPE(Element_t), POINTER :: Element
    LOGICAL :: ActiveBody( CurrentModel % NumberOfBodies )
    REAL(KIND=dp) :: T1, T2, Points(2,2)
    REAL(KIND=dp), ALLOCATABLE :: AllSegments(:,:,:)
    INTEGER, ALLOCATABLE :: Counts(:), Offsets(:)
    INTEGER :: t, i, j1, j2, n, nCorners, pass, ierr

    ActiveBody = PhaseBodies( Front, Mesh )

    ! First count the segments, then compute them
    DO pass=1,2
      nSegments = 0

      DO t=1,Mesh % NumberOfBulkElements
        Element => Mesh % Elements(t)
        IF( .NOT. ActiveBody( Element % BodyId ) ) CYCLE
        IF( ElementShare( Element ) <= 0.0_dp ) CYCLE
        nCorners = Element % TYPE % ElementCode / 100
        IF( nCorners < 3 ) CYCLE
        IF( ANY( TempVar % Perm( Element % NodeIndexes ) <= 0 ) ) CYCLE

        n = 0
        DO i=1,nCorners
          j1 = Element % NodeIndexes(i)
          j2 = Element % NodeIndexes( MODULO(i,nCorners) + 1 )
          T1 = TempVar % Values( TempVar % Perm(j1) ) - MeltPoint
          T2 = TempVar % Values( TempVar % Perm(j2) ) - MeltPoint

          IF( .NOT. ( ( T1 < 0.0_dp .AND. T2 >= 0.0_dp ) .OR. &
              ( T2 <= 0.0_dp .AND. T1 > 0.0_dp ) ) ) CYCLE

          n = n + 1
          IF( n > 2 ) THEN
            IF( pass == 2 ) CALL Warn(Caller,'Isotherm is ambiguous in element '//I2S(t))
            EXIT
          END IF
          Points(1,n) = Mesh % Nodes % x(j1) + &
              T1 * ( ( Mesh % Nodes % x(j2) - Mesh % Nodes % x(j1) ) / ( T1 - T2 ) )
          Points(2,n) = Mesh % Nodes % y(j1) + &
              T1 * ( ( Mesh % Nodes % y(j2) - Mesh % Nodes % y(j1) ) / ( T1 - T2 ) )
        END DO
        IF( n < 2 ) CYCLE

        nSegments = nSegments + 1
        IF( pass == 1 ) CYCLE
        IF( Points(Front % TangentDir,1) > Points(Front % TangentDir,2) ) Points = Points(:,[2,1])
        Segments(:,:,nSegments) = Points
      END DO

      IF( pass == 1 ) ALLOCATE( Segments(2,2,nSegments) )
    END DO

    ! All partitions need the whole isotherm
    IF( ParEnv % PEs > 1 ) THEN
      CALL MPI_COMM_SIZE( ParEnv % ActiveComm, n, ierr )
      ALLOCATE( Counts(n), Offsets(n) )
      CALL MPI_ALLGATHER( 4*nSegments, 1, MPI_INTEGER, Counts, 1, MPI_INTEGER, ParEnv % ActiveComm, ierr )
      Offsets(1) = 0
      DO i=2,n
        Offsets(i) = Offsets(i-1) + Counts(i-1)
      END DO
      ALLOCATE( AllSegments( 2,2,SUM( Counts )/4 ) )
      CALL MPI_ALLGATHERV( Segments, 4*nSegments, MPI_DOUBLE_PRECISION, AllSegments, Counts, &
          Offsets, MPI_DOUBLE_PRECISION, ParEnv % ActiveComm, ierr )
      CALL MOVE_ALLOC( AllSegments, Segments )
      nSegments = SIZE( Segments,3 )
    END IF

    IF( nSegments == 0 ) CALL Fatal(Caller,'Isotherm is empty thus cannot map the interface!')
    CALL Info(Caller,'Number of isotherm segments: '//I2S(nSegments),Level=5)
  END SUBROUTINE CreateIsotherm


  SUBROUTINE SaveIsotherm( Segments, nSegments )
    REAL(KIND=dp) :: Segments(:,:,:)
    INTEGER :: nSegments
    INTEGER :: i, j, iounit

    OPEN( NEWUNIT=iounit, FILE='isotherm.dat' )
    DO i=1,nSegments
      DO j=1,2
        WRITE( iounit,* ) 2*(i-1)+j,Segments(1,j,i),Segments(2,j,i)
      END DO
    END DO
    CLOSE( iounit )
    CALL Info(Caller,'Isotherm saved to file isotherm.dat')
  END SUBROUTINE SaveIsotherm


!------------------------------------------------------------------------------
!> Distance from a node to the isotherm in the normal direction of the interface.
!------------------------------------------------------------------------------
  FUNCTION DistanceToIsotherm( Front, Node, Segments, nSegments ) RESULT( Dist )
    TYPE(Interface_t) :: Front
    INTEGER, INTENT(IN) :: Node, nSegments
    REAL(KIND=dp), INTENT(IN) :: Segments(:,:,:)
    REAL(KIND=dp) :: Dist

    REAL(KIND=dp) :: Coord(2), x, y, x1, x2, y1, y2, d, dMin, Eps
    INTEGER :: i, iMin, tang, nrm
    LOGICAL :: Hit

    tang = Front % TangentDir
    nrm = Front % NormalDir
    Coord = Front % Coord(1:2,Node)
    x = Coord(tang)
    y = Coord(nrm)

    Eps = 1.0d-6 * ( MAXVAL( Segments(tang,:,1:nSegments) ) - MINVAL( Segments(tang,:,1:nSegments) ) )
    Hit = .FALSE.
    dMin = HUGE( dMin )
    iMin = 1

    ! Of the segments at this x take the closest in y. If there are none, the closest in x.
    DO i=1,nSegments
      x1 = Segments(tang,1,i)
      x2 = Segments(tang,2,i)
      IF( x > x1 - Eps .AND. x < x2 + Eps ) THEN
        d = MINVAL( ABS( y - Segments(nrm,:,i) ) ) + MAX( 0.0_dp, x1-x ) + MAX( 0.0_dp, x-x2 )
        IF( .NOT. Hit .OR. d <= dMin ) THEN
          dMin = d
          iMin = i
        END IF
        Hit = .TRUE.
      ELSE IF( .NOT. Hit ) THEN
        d = MIN( ABS( x-x1 ), ABS( x-x2 ) )
        IF( d <= dMin ) THEN
          dMin = d
          iMin = i
        END IF
      END IF
    END DO

    x1 = Segments(tang,1,iMin)
    x2 = Segments(tang,2,iMin)
    y1 = Segments(nrm,1,iMin)
    y2 = Segments(nrm,2,iMin)

    IF( .NOT. Hit .AND. dMin > 1.0d-2 * ABS( x1-x2 ) ) THEN
      WRITE( Message,'(A,I0,A,2ES12.4)') 'There is no isotherm at node ',Node,': ',Coord
      CALL Warn(Caller,Message)
    END IF

    IF( ABS( x2-x1 ) > AEPS ) THEN
      Dist = ( y1 - y ) + ( x - x1 ) * ( y2 - y1 ) / ( x2 - x1 )
    ELSE
      Dist = 0.5_dp * ( y1 + y2 ) - y
    END IF
  END FUNCTION DistanceToIsotherm


!------------------------------------------------------------------------------
!> Distance from the nodes to the isotherm in the normal coordinate as estimated from the
!> temperature gradient, (T_melt-T)/(dT/dn). The gradient jumps at the interface, so take the
!> one of the side to where the node moves. The gradient tells nothing of the temperature
!> outside the element next to the node. If the node would move further than that, the
!> isotherm is searched along the normal coordinate instead.
!------------------------------------------------------------------------------
  SUBROUTINE GradientDistance( Front, Mesh, TempVar, Temp, MeltPoint, Dist )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Variable_t), POINTER :: TempVar
    REAL(KIND=dp), INTENT(IN) :: Temp(:), MeltPoint
    REAL(KIND=dp) :: Dist(:)

    LOGICAL :: ActiveBody( CurrentModel % NumberOfBodies )
    REAL(KIND=dp), ALLOCATABLE :: Grad(:,:), Weight(:,:), Reach(:,:), Segments(:,:,:)
    REAL(KIND=dp) :: g, d, dT
    INTEGER, ALLOCATABLE :: FarNodes(:)
    INTEGER :: i, k, n, side, dim, nFlat, nFar, nLost, nSegments
    LOGICAL :: Done, Found

    dim = CoordinateSystemDimension()
    n = Front % nNodes
    ALLOCATE( Grad(n,2), Weight(n,2), Reach(n,2), FarNodes(n) )
    Dist = 0.0_dp
    ActiveBody = PhaseBodies( Front, Mesh )
    CALL SideGradients( Front, Mesh, TempVar, ActiveBody, Grad, Weight, Reach )

    nFlat = 0
    nFar = 0
    DO k=1,n
      dT = MeltPoint - Temp(k)
      IF( ABS( dT ) <= TINY( dT ) ) CYCLE

      ! Take the side where the gradient leads to that side. If that is true for both take
      ! the closer one, and if for neither use the mean gradient.
      Done = .FALSE.
      DO side=1,2
        IF( Weight(k,side) <= 0.0_dp ) CYCLE
        g = Grad(k,side) / Weight(k,side)
        IF( ABS( g ) <= TINY( g ) ) CYCLE
        d = dT / g
        IF( ( d > 0.0_dp ) .NEQV. ( side == 1 ) ) CYCLE
        IF( .NOT. Done .OR. ABS( d ) < ABS( Dist(k) ) ) Dist(k) = d
        Done = .TRUE.
      END DO
      IF( .NOT. Done ) THEN
        g = SUM( Grad(k,:) ) / MAX( SUM( Weight(k,:) ), TINY( g ) )
        IF( ABS( g ) <= TINY( g ) ) THEN
          nFlat = nFlat + 1
          CYCLE
        END IF
        Dist(k) = dT / g
      END IF

      side = MERGE( 1, 2, Dist(k) > 0.0_dp )
      IF( ABS( Dist(k) ) > Reach(k,side) ) THEN
        nFar = nFar + 1
        FarNodes(nFar) = k
      END IF
    END DO
    IF( nFlat > 0 ) CALL Warn(Caller,'No temperature gradient, cannot move nodes: '//I2S(nFlat))
    IF( nFar == 0 ) RETURN

    CALL Info(Caller,'Searching the isotherm for nodes: '//I2S(nFar),Level=6)
    ! The found distances, or a huge value
    IF( dim == 2 ) CALL CreateIsotherm( Front, Mesh, TempVar, MeltPoint, Segments, nSegments )
    Grad(1:nFar,1) = HUGE( d )
    DO i=1,nFar
      k = FarNodes(i)
      side = MERGE( 1, 2, Dist(k) > 0.0_dp )
      IF( dim == 2 ) THEN
        d = DistanceToIsotherm( Front, k, Segments, nSegments )
        Found = ( d > 0.0_dp ) .EQV. ( side == 1 )
      ELSE
        d = SearchAlongNormal( Front, Mesh, TempVar, ActiveBody, k, MeltPoint, side, Found )
      END IF
      IF( Found ) Grad(i,1) = ABS( d )
    END DO
    IF( dim == 3 ) CALL TableReduce( Grad(1:nFar,1), nFar, MPI_MIN )

    nLost = 0
    DO i=1,nFar
      k = FarNodes(i)
      side = MERGE( 1, 2, Dist(k) > 0.0_dp )
      d = Grad(i,1)
      IF( d >= HUGE( d ) ) THEN
        d = Reach(k,side)
        nLost = nLost + 1
      END IF
      Dist(k) = SIGN( d, Dist(k) )
    END DO
    IF( nLost > 0 ) CALL Warn(Caller,'There is no isotherm in the normal direction, moving by '// &
        'one element the nodes: '//I2S(nLost))
  END SUBROUTINE GradientDistance


!------------------------------------------------------------------------------
!> The derivative of temperature in the normal coordinate at both sides of the interface:
!> the sums over the elements weighted by their size, and the weights. Also the height of
!> the elements. The sides are those of the larger (1) and smaller (2) coordinate.
!------------------------------------------------------------------------------
  SUBROUTINE SideGradients( Front, Mesh, TempVar, ActiveBody, Grad, Weight, Reach )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Variable_t), POINTER :: TempVar
    LOGICAL, INTENT(IN) :: ActiveBody(:)
    REAL(KIND=dp) :: Grad(:,:), Weight(:,:), Reach(:,:)

    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t), SAVE :: Nodes
    REAL(KIND=dp) :: Basis( Mesh % MaxElementNodes ), dBasisdx( Mesh % MaxElementNodes,3 ), &
        c( Mesh % MaxElementNodes ), Size, Height, detJ
    INTEGER :: Ind( Mesh % MaxElementNodes ), t, j, k, n, nrm, side, nCorners, dim
    LOGICAL :: Stat

    dim = CoordinateSystemDimension()
    nrm = Front % NormalDir
    Grad = 0.0_dp
    Weight = 0.0_dp
    Reach = 0.0_dp

    ! Go through the elements that have a face at the interface. In parallel they may be in
    ! a partition that does not have the element of the interface itself.
    DO t=1,Mesh % NumberOfBulkElements
      Element => Mesh % Elements(t)
      IF( .NOT. ActiveBody( Element % BodyId ) ) CYCLE
      n = Element % TYPE % NumberOfNodes
      Ind(1:n) = Front % IndexOf( Element % NodeIndexes )
      IF( ALL( Ind(1:n) == 0 ) ) CYCLE

      nCorners = Element % TYPE % ElementCode / 100
      IF( nCorners >= 5 .AND. nCorners <= 7 ) nCorners = nCorners - 1
      IF( COUNT( Ind(1:nCorners) > 0 ) < dim ) CYCLE
      IF( ElementShare( Element ) <= 0.0_dp ) CYCLE
      IF( ANY( TempVar % Perm( Element % NodeIndexes ) <= 0 ) ) CYCLE

      CALL GetElementNodes( Nodes, Element )
      SELECT CASE( nrm )
      CASE( 1 )
        c(1:n) = Nodes % x(1:n)
      CASE( 2 )
        c(1:n) = Nodes % y(1:n)
      CASE DEFAULT
        c(1:n) = Nodes % z(1:n)
      END SELECT

      ! Is this the side of the larger (1) or smaller (2) coordinate
      Height = SUM( c(1:n), Ind(1:n) > 0 ) / COUNT( Ind(1:n) > 0 )
      side = MERGE( 1, 2, SUM( c(1:n) ) / n > Height )
      Size = ElementArea( Mesh, Element, n )

      DO j=1,n
        k = Ind(j)
        IF( k == 0 ) CYCLE
        Stat = ElementInfo( Element, Nodes, Element % TYPE % NodeU(j), &
            Element % TYPE % NodeV(j), Element % TYPE % NodeW(j), detJ, Basis, dBasisdx )
        Grad(k,side) = Grad(k,side) + Size * SUM( dBasisdx(1:n,nrm) * &
            TempVar % Values( TempVar % Perm( Element % NodeIndexes ) ) )
        Weight(k,side) = Weight(k,side) + Size
        Reach(k,side) = MAX( Reach(k,side), MAXVAL( c(1:n) ) - MINVAL( c(1:n) ) )
      END DO
    END DO
    n = Front % nNodes
    CALL TableReduce( Grad, 2*n, MPI_SUM )
    CALL TableReduce( Weight, 2*n, MPI_SUM )
    CALL TableReduce( Reach, 2*n, MPI_MAX )
  END SUBROUTINE SideGradients


!------------------------------------------------------------------------------
!> The movement in transient simulation. The heat equation has the condition set by
!> LatentHeatCoefficient, and the movement must be that assumed there.
!------------------------------------------------------------------------------
  SUBROUTINE TransientMove( Front, Mesh, TempVar, Surface, Temp, MeltPoint, Move )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Variable_t), POINTER :: TempVar
    REAL(KIND=dp), INTENT(IN) :: Surface(:), Temp(:), MeltPoint
    REAL(KIND=dp) :: Move(:)

    REAL(KIND=dp), ALLOCATABLE :: Grad(:,:), Weight(:,:), Reach(:,:), NewSlope(:)
    REAL(KIND=dp) :: Start, SlopeSign, Limit
    INTEGER :: k, n, side

    n = Front % nNodes

    ! The heat of the timestep comes from the movement since its start. A timestep that is
    ! repeated has the same start.
    Start = GetTime() - GetTimestepSize()
    IF( .NOT. SameTime( Start, Front % StepStart ) ) THEN
      Front % StepSurface = Surface
      Front % StepStart = Start
    END IF

    ALLOCATE( Grad(n,2), Weight(n,2), Reach(n,2), NewSlope(n) )
    CALL SideGradients( Front, Mesh, TempVar, PhaseBodies( Front, Mesh ), Grad, Weight, Reach )
    WHERE( Weight > 0.0_dp ) Grad = Grad / Weight

    ! The temperature decreases to the solid. If that is true at both sides take the steeper
    ! one. The result does not depend on the slope, but too small a value may give oscillations.
    SlopeSign = MeltSide( Front, Mesh, Grad )
    NewSlope = SlopeSign * MAX( 0.0_dp, MAXVAL( SlopeSign * Grad, 2 ) )
    Limit = 1.0d-6 * MAXVAL( ABS( Grad ) )
    IF( Limit <= 0.0_dp ) THEN
      CALL Warn(Caller,'No temperature gradient, cannot move the interface')
      Move = 0.0_dp
      RETURN
    END IF
    WHERE( ABS( NewSlope ) < Limit ) NewSlope = SlopeSign * Limit

    IF( ALLOCATED( Front % Slope ) ) THEN
      Move = ( MeltPoint - Temp ) / Front % Slope
    ELSE
      ! The heat equation did not yet have the condition, do not go too far
      Move = ( MeltPoint - Temp ) / NewSlope
      DO k=1,n
        side = MERGE( 1, 2, Move(k) > 0.0_dp )
        Move(k) = SIGN( MIN( ABS( Move(k) ), 0.5_dp * Reach(k,side) ), Move(k) )
      END DO
    END IF
    Front % Slope = NewSlope
    Front % MeltPoint = MeltPoint
  END SUBROUTINE TransientMove


!------------------------------------------------------------------------------
!> Sign of the normal coordinate towards the melt. If the materials do not tell which is
!> which, it is that of the temperature gradient.
!------------------------------------------------------------------------------
  FUNCTION MeltSide( Front, Mesh, Grad ) RESULT( s )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh
    REAL(KIND=dp), INTENT(IN) :: Grad(:,:)
    REAL(KIND=dp) :: s

    TYPE(Element_t), POINTER :: Element, Parent
    REAL(KIND=dp) :: c, Height, x(1)
    INTEGER :: t, i, k

    x = 0.0_dp
    DO t=1,SIZE( Front % Elements )
      Element => Mesh % Elements( Front % Elements(t) )
      Height = SUM( Front % Coord( Front % NormalDir, Front % IndexOf( Element % NodeIndexes ) ) ) / &
          SIZE( Element % NodeIndexes )
      DO i=1,2
        IF( i == 1 ) THEN
          Parent => Element % BoundaryInfo % Left
        ELSE
          Parent => Element % BoundaryInfo % Right
        END IF
        IF( .NOT. ASSOCIATED( Parent ) ) CYCLE
        c = 0.0_dp
        DO k=1,SIZE( Parent % NodeIndexes )
          SELECT CASE( Front % NormalDir )
          CASE( 1 )
            c = c + Mesh % Nodes % x( Parent % NodeIndexes(k) )
          CASE( 2 )
            c = c + Mesh % Nodes % y( Parent % NodeIndexes(k) )
          CASE DEFAULT
            c = c + Mesh % Nodes % z( Parent % NodeIndexes(k) )
          END SELECT
        END DO
        c = c / SIZE( Parent % NodeIndexes ) - Height
        IF( MaterialFlag( Parent % BodyId,'Liquid' ) ) x = x + SIGN( 1.0_dp, c )
        IF( MaterialFlag( Parent % BodyId,'Solid' ) ) x = x - SIGN( 1.0_dp, c )
      END DO
    END DO
    CALL TableReduce( x, 1, MPI_SUM )
    IF( ABS( x(1) ) < 0.5_dp ) x = SUM( Grad )
    s = SIGN( 1.0_dp, x(1) )
  END FUNCTION MeltSide


  FUNCTION SameTime( t1, t2 ) RESULT( Same )
    REAL(KIND=dp), INTENT(IN) :: t1, t2
    LOGICAL :: Same

    Same = ABS( t1 - t2 ) <= 1.0d-6 * GetTimestepSize()
  END FUNCTION SameTime


!------------------------------------------------------------------------------
!> Does the isotherm update include the latent heat of the moving interface?
!------------------------------------------------------------------------------
  FUNCTION IncludeVelocity( Params, Transient ) RESULT( Include )
    TYPE(ValueList_t), POINTER :: Params
    LOGICAL, INTENT(IN) :: Transient
    LOGICAL :: Include, Found

    Include = ListGetLogical( Params,'Moving Interface Latent Heat',Found )
    IF( .NOT. Found ) Include = .TRUE.
    Include = Include .AND. Transient
  END FUNCTION IncludeVelocity


!------------------------------------------------------------------------------
!> Set the condition of the heat equation for the latent heat of the moving interface.
!------------------------------------------------------------------------------
  SUBROUTINE SetLatentHeatBC( Front, Mesh, Params )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(ValueList_t), POINTER :: Params

    TYPE(ValueList_t), POINTER :: BC
    REAL(KIND=dp) :: Zero(1)
    INTEGER :: t, i
    LOGICAL :: Found

    IF( ListCheckPrefix( Params,'Nonlinear System Newton After' ) .OR. &
        ListCheckPresent( Params,'Lumped Acceleration After Iterations' ) ) CALL Warn(Caller, &
        'The secant method and lumped acceleration are not used in transient simulation')

    Zero = 0.0_dp
    DO i=1,CurrentModel % NumberOfBCs
      BC => CurrentModel % BCs(i) % Values
      Found = .FALSE.
      DO t=1,SIZE( Front % Elements )
        IF( ASSOCIATED( BC, GetBC( Mesh % Elements( Front % Elements(t) ) ) ) ) THEN
          Found = .TRUE.
          EXIT
        END IF
      END DO
      IF( .NOT. Found ) CYCLE
      IF( ListCheckPresent( BC,'Heat Transfer Coefficient' ) .OR. &
          ListCheckPresent( BC,'External Temperature' ) ) CALL Fatal(Caller, &
          '"Heat Transfer Coefficient" of the interface is needed for the latent heat')
      CALL ListAddDepReal( BC,'Heat Transfer Coefficient','Time',1,Zero,Zero, &
          GetProcAddr('LagrangianPhaseChange LatentHeatCoefficient') )
      CALL ListAddDepReal( BC,'External Temperature','Time',1,Zero,Zero, &
          GetProcAddr('LagrangianPhaseChange LatentHeatTemperature') )
    END DO
  END SUBROUTINE SetLatentHeatBC


!------------------------------------------------------------------------------
!> The interface that has the node and its index there, if already moved to the isotherm.
!------------------------------------------------------------------------------
  SUBROUTINE FindInterfaceNode( Node, Front, Ind )
    INTEGER, INTENT(IN) :: Node
    TYPE(Interface_t), POINTER :: Front
    INTEGER, INTENT(OUT) :: Ind
    INTEGER :: i

    Ind = 0
    Front => NULL()
    IF( .NOT. ALLOCATED( Interfaces ) ) RETURN
    DO i=1,SIZE( Interfaces )
      IF( .NOT. ALLOCATED( Interfaces(i) % Slope ) ) CYCLE
      Ind = Interfaces(i) % IndexOf( Node )
      IF( Ind > 0 ) THEN
        Front => Interfaces(i)
        RETURN
      END IF
    END DO
  END SUBROUTINE FindInterfaceNode


!------------------------------------------------------------------------------
!> Follow in 3D the line from a node in the normal coordinate, and find the distance to
!> where the temperature first is that of the melting point. In each element the temperature
!> is taken to be linear between the faces that the line goes through.
!------------------------------------------------------------------------------
  FUNCTION SearchAlongNormal( Front, Mesh, TempVar, ActiveBody, Node, MeltPoint, side, Found ) RESULT( Dist )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Variable_t), POINTER :: TempVar
    LOGICAL, INTENT(IN) :: ActiveBody(:)
    INTEGER, INTENT(IN) :: Node, side      !< side 1 is to larger, 2 to smaller coordinate
    REAL(KIND=dp), INTENT(IN) :: MeltPoint
    LOGICAL, INTENT(OUT) :: Found
    REAL(KIND=dp) :: Dist

    ! The faces of the elements as triangles
    INTEGER, PARAMETER :: Tetra(3,4) = RESHAPE( [1,2,3, 1,2,4, 2,3,4, 3,1,4], [3,4] )
    INTEGER, PARAMETER :: Pyramid(3,6) = RESHAPE( [1,2,3, 1,3,4, 1,2,5, 2,3,5, 3,4,5, 4,1,5], [3,6] )
    INTEGER, PARAMETER :: Prism(3,8) = RESHAPE( [1,2,3, 4,5,6, 1,2,5, 1,5,4, 2,3,6, 2,6,5, &
        3,1,4, 3,4,6], [3,8] )
    INTEGER, PARAMETER :: Brick(3,12) = RESHAPE( [1,2,3, 1,3,4, 5,6,7, 5,7,8, 1,2,6, 1,6,5, &
        2,3,7, 2,7,6, 3,4,8, 3,8,7, 4,1,5, 4,5,8], [3,12] )

    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp), POINTER :: a(:), b(:), c(:)
    REAL(KIND=dp) :: da(8), db(8), dc(8), dT(8), w(3), Area, Size2, h, T, &
        hMin, hMax, Tmin, Tmax, d, a0, b0, c0
    INTEGER :: Faces(3,12), nFaces, e, i, n, f(3)

    ! Coordinates a and b are along the interface, c is the normal one
    SELECT CASE( Front % NormalDir )
    CASE( 1 )
      a => Mesh % Nodes % y
      b => Mesh % Nodes % z
      c => Mesh % Nodes % x
    CASE( 2 )
      a => Mesh % Nodes % z
      b => Mesh % Nodes % x
      c => Mesh % Nodes % y
    CASE DEFAULT
      a => Mesh % Nodes % x
      b => Mesh % Nodes % y
      c => Mesh % Nodes % z
    END SELECT

    a0 = Front % Coord( MODULO( Front % NormalDir,3 ) + 1, Node )
    b0 = Front % Coord( MODULO( Front % NormalDir+1,3 ) + 1, Node )
    c0 = Front % Coord( Front % NormalDir, Node )
    Found = .FALSE.
    Dist = 0.0_dp

    DO e=1,Mesh % NumberOfBulkElements
      Element => Mesh % Elements(e)
      IF( .NOT. ActiveBody( Element % BodyId ) ) CYCLE
      IF( ElementShare( Element ) <= 0.0_dp ) CYCLE

      SELECT CASE( Element % TYPE % ElementCode / 100 )
      CASE( 5 )
        n = 4
        nFaces = 4
        Faces(:,1:4) = Tetra
      CASE( 6 )
        n = 5
        nFaces = 6
        Faces(:,1:6) = Pyramid
      CASE( 7 )
        n = 6
        nFaces = 8
        Faces(:,1:8) = Prism
      CASE( 8 )
        n = 8
        nFaces = 12
        Faces = Brick
      CASE DEFAULT
        CYCLE
      END SELECT

      da(1:n) = a( Element % NodeIndexes(1:n) ) - a0
      db(1:n) = b( Element % NodeIndexes(1:n) ) - b0
      Size2 = ( MAXVAL( da(1:n) ) - MINVAL( da(1:n) ) ) * ( MAXVAL( db(1:n) ) - MINVAL( db(1:n) ) )
      d = 1.0d-6 * SQRT( Size2 )
      IF( MINVAL( da(1:n) ) > d .OR. MAXVAL( da(1:n) ) < -d ) CYCLE
      IF( MINVAL( db(1:n) ) > d .OR. MAXVAL( db(1:n) ) < -d ) CYCLE
      IF( ANY( TempVar % Perm( Element % NodeIndexes(1:n) ) <= 0 ) ) CYCLE

      dc(1:n) = c( Element % NodeIndexes(1:n) ) - c0
      dT(1:n) = TempVar % Values( TempVar % Perm( Element % NodeIndexes(1:n) ) ) - MeltPoint

      ! Where the line enters and leaves the element
      hMin = HUGE( hMin )
      hMax = -HUGE( hMax )
      Tmin = 0.0_dp
      Tmax = 0.0_dp
      DO i=1,nFaces
        f = Faces(:,i)
        w(1) = da(f(2)) * db(f(3)) - da(f(3)) * db(f(2))
        w(2) = da(f(3)) * db(f(1)) - da(f(1)) * db(f(3))
        w(3) = da(f(1)) * db(f(2)) - da(f(2)) * db(f(1))
        Area = SUM( w )
        IF( ABS( Area ) <= 1.0d-8 * Size2 ) CYCLE   ! face along the line
        w = w / Area
        IF( ANY( w < -1.0d-6 ) ) CYCLE
        h = SUM( w * dc(f) )
        T = SUM( w * dT(f) )
        IF( h < hMin ) THEN
          hMin = h
          Tmin = T
        END IF
        IF( h > hMax ) THEN
          hMax = h
          Tmax = T
        END IF
      END DO
      IF( hMax <= hMin ) CYCLE
      IF( Tmin * Tmax > 0.0_dp .OR. ABS( Tmin - Tmax ) <= TINY( T ) ) CYCLE

      d = hMin + ( hMax - hMin ) * Tmin / ( Tmin - Tmax )
      IF( side == 2 ) THEN
        IF( d >= 0.0_dp ) CYCLE
      ELSE
        IF( d <= 0.0_dp ) CYCLE
      END IF
      IF( .NOT. Found .OR. ABS( d ) < ABS( Dist ) ) Dist = d
      Found = .TRUE.
    END DO
  END FUNCTION SearchAlongNormal


!------------------------------------------------------------------------------
!> Accelerate the convergence with a common factor for the whole interface. The factor is
!> estimated from the change of a mean value over the interface between the visits.
!------------------------------------------------------------------------------
  SUBROUTINE LumpedAcceleration( Front, Params, Mesh, Move, Temp, MeltPoint )
    TYPE(Interface_t) :: Front
    TYPE(ValueList_t), POINTER :: Params
    TYPE(Mesh_t), POINTER :: Mesh
    REAL(KIND=dp), INTENT(IN) :: Move(:), Temp(:), MeltPoint

    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: Mean(0:3), Area, Factor, Limit, detJ, s, Share
    REAL(KIND=dp) :: Basis( Mesh % MaxElementNodes ), dT( Mesh % MaxElementNodes ), &
        dx( Mesh % MaxElementNodes )
    INTEGER :: i, t, n, Mode
    LOGICAL :: Found, Stat

    ! The mean values are ordered as in "Lumped Acceleration Mode": the change of the
    ! position (0), temperature difference (1), and their absolute values (2 and 3)
    Mean = 0.0_dp
    Area = 0.0_dp
    DO t=1,SIZE( Front % Elements )
      Element => Mesh % Elements( Front % Elements(t) )
      n = Element % TYPE % NumberOfNodes
      CALL GetElementNodes( Nodes, Element )
      Share = ElementShare( Element )
      IF( Share <= 0.0_dp ) CYCLE
      dT(1:n) = Temp( Front % IndexOf( Element % NodeIndexes ) ) - MeltPoint
      dx(1:n) = Move( Front % IndexOf( Element % NodeIndexes ) )

      IP = GaussPoints( Element )
      DO i=1,IP % n
        Stat = ElementInfo( Element, Nodes, IP % u(i), IP % v(i), IP % w(i), detJ, Basis )
        s = Share * IP % s(i) * detJ
        IF( CurrentCoordinateSystem() /= Cartesian ) THEN
          s = s * SUM( Basis(1:n) * Nodes % x(1:n) ) * 2.0_dp * PI
        END IF
        Area = Area + s
        Mean(0) = Mean(0) + s * SUM( Basis(1:n) * dx(1:n) )
        Mean(1) = Mean(1) + s * SUM( Basis(1:n) * dT(1:n) )
        Mean(2) = Mean(2) + s * SUM( Basis(1:n) * ABS( dx(1:n) ) )
        Mean(3) = Mean(3) + s * SUM( Basis(1:n) * ABS( dT(1:n) ) )
      END DO
    END DO
    CALL TableReduce( Mean, 4, MPI_SUM )
    Mean = Mean / ParallelReduction( Area )

    i = ListGetInteger( Params,'Lumped Acceleration After Iterations',Found )
    IF( Found .AND. Front % Visits > i ) THEN
      Mode = ListGetInteger( Params,'Lumped Acceleration Mode',Found )
      IF( Mode < 1 .OR. Mode > 3 ) Mode = 0

      Factor = 0.5_dp * ( Front % PrevMean(Mode) + Mean(Mode) ) / ( Front % PrevMean(Mode) - Mean(Mode) )
      IF( Factor < 0.0_dp ) THEN
        Factor = 1.0_dp
        Front % Acceleration = 1.0_dp
      END IF

      Limit = ListGetConstReal( Params,'Lumped Acceleration Limiter',Found )
      IF( .NOT. Found ) Limit = 100.0_dp
      Front % Acceleration = Front % Acceleration * MAX( 1.0_dp/Limit, MIN( Limit, Factor ) )
      CALL InfoReal('Lumped acceleration:',Front % Acceleration)
    END IF
    Front % PrevMean = Mean
  END SUBROUTINE LumpedAcceleration


!------------------------------------------------------------------------------
!> Move the mesh here, without a separate solver. This is for simple geometries where the
!> axis is at x=0. The movement decays linearly to the distance of the triple point from
!> the axis, both above and below the interface.
!------------------------------------------------------------------------------
  SUBROUTINE BoxMoveMesh( Front, Mesh, Move )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh
    REAL(KIND=dp), INTENT(IN) :: Move(:)

    REAL(KIND=dp) :: x, y, yTop, yBot, x0, x1, x2, yc, d, dMin, q, r
    INTEGER :: k, t, tMin, j(2)

    IF( Front % NormalDir /= 2 ) CALL Fatal(Caller,'"Internal Mesh Movement" is only for the y-direction')

    IF( ParEnv % PEs > 1 ) CALL Fatal(Caller,'"Internal Mesh Movement" is not implemented in parallel')

    x0 = Front % Coord(1,Front % TripNode)
    yTop = Front % Coord(2,Front % TripNode) + x0
    yBot = Front % Coord(2,Front % TripNode) - x0

    DO k=1,Mesh % NumberOfNodes
      ! The nodes of the interface are needed for the others, move them last
      IF( Front % IndexOf(k) > 0 ) CYCLE

      x = Mesh % Nodes % x(k)
      y = Mesh % Nodes % y(k)
      IF( x > x0 .OR. y > yTop .OR. y < yBot ) CYCLE

      ! Find the element of the interface with this x, or the one closest to it
      tMin = 0
      dMin = HUGE( dMin )
      DO t=1,SIZE( Front % Elements )
        j = Mesh % Elements( Front % Elements(t) ) % NodeIndexes(1:2)
        x1 = Mesh % Nodes % x(j(1))
        x2 = Mesh % Nodes % x(j(2))
        IF( ( x-x1 ) * ( x2-x ) >= 0.0_dp ) THEN
          tMin = t
          EXIT
        END IF
        d = MIN( ABS( x-x1 ), ABS( x-x2 ) )
        IF( d < dMin ) THEN
          dMin = d
          tMin = t
        END IF
      END DO

      j = Mesh % Elements( Front % Elements(tMin) ) % NodeIndexes(1:2)
      x1 = Mesh % Nodes % x(j(1))
      x2 = Mesh % Nodes % x(j(2))
      q = ( x-x1 ) / ( x2-x1 )
      yc = ( 1-q ) * Mesh % Nodes % y(j(1)) + q * Mesh % Nodes % y(j(2))
      IF( y > yc ) THEN
        r = 1.0_dp - ( y-yc ) / ( yTop-yc )
      ELSE
        r = 1.0_dp - ( y-yc ) / ( yBot-yc )
      END IF
      Mesh % Nodes % y(k) = y + r * ( ( 1-q ) * Move( Front % IndexOf(j(1)) ) + q * Move( Front % IndexOf(j(2)) ) )
    END DO

    DO t=1,Front % nNodes
      k = Front % NodeOf(t)
      Mesh % Nodes % y(k) = Mesh % Nodes % y(k) + Move(t)
    END DO
  END SUBROUTINE BoxMoveMesh


!------------------------------------------------------------------------------
!> Update the surface by the heat flux that goes to melting. Here the heat equation has
!> the melting point as a boundary condition. First the velocity of the interface is solved,
!> and then the displacement. Hence either of them may be smoothed. The flux is computed
!> from the temperature gradients, or from the nodal loads of the heat equation. The latter
!> is more accurate.
!------------------------------------------------------------------------------
  SUBROUTINE FluxUpdate( Front, Solver, dt, SurfVar, TempVar )
    TYPE(Interface_t) :: Front
    TYPE(Solver_t) :: Solver
    REAL(KIND=dp), INTENT(IN) :: dt
    TYPE(Variable_t), POINTER :: SurfVar, TempVar

    TYPE(ValueList_t), POINTER :: Params
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Element_t), POINTER :: Element
    TYPE(Variable_t), POINTER :: Var, NormalVar
    REAL(KIND=dp), POINTER :: Velo(:)
    REAL(KIND=dp), ALLOCATABLE :: PrevVelo(:), NodalLoads(:), TableVelo(:)
    REAL(KIND=dp) :: Relax, SpeedUp, Smoothing, Norm
    INTEGER :: iter, MaxIter, t, dim
    LOGICAL :: Found, PullControl, TripFixed, UseLoads
    CHARACTER(LEN=MAX_NAME_LEN) :: str

    Params => Solver % Values
    Mesh => Solver % Mesh
    dim = CoordinateSystemDimension()

    PullControl = ListGetLogical( Params,'Pull Rate Control',Found )
    TripFixed = ListGetLogical( Params,'Triple Point Fixed',Found )
    IF( dim == 3 .AND. ( PullControl .OR. TripFixed ) ) THEN
      CALL Fatal(Caller,'"Pull Rate Control" and "Triple Point Fixed" are not implemented in 3D')
    END IF

    IF( .NOT. IsPassive( Front, Params ) ) THEN
      Var => VariableGet( Mesh % Variables, TRIM( SurfaceName( Solver ) )//' Velo' )
      IF( .NOT. ASSOCIATED( Var ) ) CALL Fatal(Caller,'Velocity of the surface should exist!')
      Velo => Var % Values

      str = ListGetString( Params,'Normal Variable',Found )
      IF( .NOT. Found ) str = 'Normals'
      NormalVar => VariableGet( Mesh % Variables, str, ThisOnly=.TRUE. )

      MaxIter = ListGetInteger( Params,'Nonlinear System Max Iterations',Found )
      IF( .NOT. Found ) MaxIter = 1
      IF( ASSOCIATED( NormalVar ) .AND. MaxIter > 1 .AND. Front % Visits == 1 ) THEN
        CALL Warn(Caller,'With external normal field there is no nonlinearity to iterate!')
      END IF

      IF( .NOT. ALLOCATED( Front % NoSmoothing ) ) CALL FindInterfaceEdge( Front, Mesh, SurfVar )

      IF( .NOT. Front % GotPull ) THEN
        Element => GetActiveElement(1)
        Front % PullVelo = ListGetConstReal( GetMaterial( Element ), &
            'Convection Velocity '//I2S(Front % NormalDir),Found )
        Front % GotPull = .TRUE.
      END IF

      UseLoads = ListGetLogical( Params,'Use Nodal Loads',Found )
      IF( UseLoads ) CALL GetNodalLoads( Front, Params, Mesh, Solver % Matrix, SurfVar, TempVar, NodalLoads )

      Relax = GetCReal( Params,'Velocity Relaxation Factor',Found )
      IF( Found ) PrevVelo = Velo

      ! Velocity of the interface
      DO iter=1,MaxIter
        CALL DefaultInitialize()
        IF( UseLoads ) Solver % Matrix % rhs = NodalLoads
        DO t=1,Solver % NumberOfActiveElements
          Element => GetActiveElement(t)
          CALL LocalMatrixVelo( Front, Params, Mesh, Element, GetElementNOFNodes( Element ), &
              SurfVar, TempVar, NormalVar, UseLoads )
        END DO
        CALL SolveSurfaceSystem( Solver, Velo, Norm )
        IF( Solver % Variable % NonlinConverged == 1 ) EXIT
      END DO
      IF( ALLOCATED( PrevVelo ) ) Velo = Relax * Velo + ( 1-Relax ) * PrevVelo

      TableVelo = TableField( Front, Var )
      CALL InfoReal('Minimum surface velocity:',MINVAL( TableVelo ))
      CALL InfoReal('Maximum surface velocity:',MAXVAL( TableVelo ))

      ! Pull such that the triple point stays where it is
      IF( PullControl .OR. TripFixed ) THEN
        Front % PullVelo = -TableVelo( Front % TripNode )
        IF( PullControl ) CALL InfoReal('Pull velocity:',Front % PullVelo)
      END IF

      ! Displacement of the interface. An equation is needed only for the smoothing, or
      ! for higher order timestepping.
      SpeedUp = ListGetConstReal( Params,'Transient SpeedUp',Found )
      IF( .NOT. Found ) SpeedUp = 1.0_dp
      Smoothing = ListGetCReal( Params,'Surface Smoothing Factor',Found )

      IF( Solver % Order <= 1 .AND. ABS( Smoothing ) < EPSILON( Smoothing ) ) THEN
        SurfVar % Values = SurfVar % PrevValues(:,1) + SpeedUp * dt * ( Velo + Front % PullVelo )
      ELSE
        CALL DefaultInitialize()
        DO t=1,Solver % NumberOfActiveElements
          Element => GetActiveElement(t)
          CALL LocalMatrixSurface( Front, Element, GetElementNOFNodes( Element ), SurfVar, Velo, &
              SpeedUp, Smoothing / dt )
        END DO
        CALL SolveSurfaceSystem( Solver, SurfVar % Values, Norm )
      END IF

      ! The pulled distance
      IF( PullControl .OR. TripFixed ) THEN
        IF( Front % PullTimestep /= Solver % DoneTime ) THEN
          Front % PrevPullPos = MERGE( 0.0_dp, Front % PullPos, Solver % DoneTime == 1 )
          Front % PullTimestep = Solver % DoneTime
        END IF
        Front % PullPos = Front % PrevPullPos + Front % PullVelo * dt
        IF( PullControl ) THEN
          CALL GetTableCoordinates( Front, Mesh )
          CALL FindPullBoundary( Front, Mesh )
        END IF
      END IF
    END IF

    IF( PullControl .OR. TripFixed ) THEN
      CALL ListAddConstReal( CurrentModel % Simulation,'res: Pull Position',Front % PullPos )
      CALL ListAddConstReal( CurrentModel % Simulation,'res: Pull Velocity',Front % PullVelo )
    END IF
    IF( PullControl ) THEN
      Var => VariableGet( Mesh % Variables,'pull velocity')
      Var % Values(1) = Front % PullVelo
      Var => VariableGet( Mesh % Variables,'pull position')
      Var % Values(1) = Front % PullPos
    END IF
  END SUBROUTINE FluxUpdate


!------------------------------------------------------------------------------
!> Solve the assembled equation to the given vector.
!------------------------------------------------------------------------------
  SUBROUTINE SolveSurfaceSystem( Solver, x, Norm )
    TYPE(Solver_t) :: Solver
    REAL(KIND=dp) :: x(:), Norm

    CALL DefaultFinishBulkAssembly()
    CALL DefaultFinishBoundaryAssembly()
    CALL DefaultFinishAssembly()

    ! This is intended only for periodic conditions. Setting the position of the interface
    ! would be unphysical, the pull velocity should be controlled instead.
    CALL DefaultDirichletBCs()

    CALL SolveSystem( Solver % Matrix, ParMatrix, Solver % Matrix % rhs, x, Norm, 1, Solver )
  END SUBROUTINE SolveSurfaceSystem


!------------------------------------------------------------------------------
!> The edge of the interface is not smoothed. In 2D it is the ends of the interface, and
!> otherwise it is given by the boundary condition "Phase Change Side".
!------------------------------------------------------------------------------
  SUBROUTINE FindInterfaceEdge( Front, Mesh, SurfVar )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Variable_t), POINTER :: SurfVar

    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp), ALLOCATABLE :: Edge(:)
    INTEGER :: t, i, k
    LOGICAL :: Found

    ALLOCATE( Front % NoSmoothing( SIZE( SurfVar % Values ) ) )
    Front % NoSmoothing = .FALSE.
    ALLOCATE( Edge( Front % nNodes ) )
    Edge = 0.0_dp
    IF( Front % TripNode > 0 ) Edge( Front % TripNode ) = 1.0_dp
    IF( Front % AxisNode > 0 ) Edge( Front % AxisNode ) = 1.0_dp

    DO t=1,Mesh % NumberOfBoundaryElements
      Element => GetBoundaryElement(t)
      IF( .NOT. GetLogical( GetBC( Element ),'Phase Change Side',Found ) ) CYCLE
      DO i=1,Element % TYPE % NumberOfNodes
        k = Front % IndexOf( Element % NodeIndexes(i) )
        IF( k > 0 ) Edge(k) = 1.0_dp
      END DO
    END DO
    CALL TableReduce( Edge, Front % nNodes, MPI_MAX )

    DO i=1,Front % nNodes
      k = Front % NodeOf(i)
      IF( k > 0 ) k = SurfVar % Perm(k)
      IF( k > 0 ) Front % NoSmoothing(k) = Edge(i) > 0.5_dp
    END DO
    CALL Info(Caller,'Number of edge nodes: '//I2S(COUNT(Edge > 0.5_dp)),Level=7)
  END SUBROUTINE FindInterfaceEdge


!------------------------------------------------------------------------------
!> Get the nodal loads of the heat equation at the interface ("Calculate Loads"), possibly
!> averaged with the loads of the previous timestep, or with "Use First Loads" with those
!> of the first iteration of this timestep.
!------------------------------------------------------------------------------
  SUBROUTINE GetNodalLoads( Front, Params, Mesh, Matrix, SurfVar, TempVar, NodalLoads )
    TYPE(Interface_t) :: Front
    TYPE(ValueList_t), POINTER :: Params
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Matrix_t), POINTER :: Matrix
    TYPE(Variable_t), POINTER :: SurfVar, TempVar
    REAL(KIND=dp), ALLOCATABLE :: NodalLoads(:)

    TYPE(Variable_t), POINTER :: Var
    REAL(KIND=dp) :: Relax, LoadsSign
    INTEGER :: i, j, k, CoupledIter, Timestep
    LOGICAL :: Found, UseFirst, UseAverage

    Var => VariableGet( Mesh % Variables,'coupled iter')
    CoupledIter = NINT( Var % Values(1) )
    Var => VariableGet( Mesh % Variables,'timestep')
    Timestep = NINT( Var % Values(1) )

    Var => VariableGet( Mesh % Variables, TRIM( TempVar % Name )//' Loads' )
    IF( .NOT. ASSOCIATED( Var ) ) THEN
      CALL Fatal(Caller,'"Use Nodal Loads" needs "Calculate Loads = True" in the heat equation!')
    END IF

    IF( .NOT. ALLOCATED( Front % Loads ) ) THEN
      ALLOCATE( Front % Loads( SIZE( SurfVar % Values ) ), Front % PrevLoads( SIZE( SurfVar % Values ) ) )
      Front % Loads = 0.0_dp
      Front % PrevLoads = 0.0_dp
    END IF

    UseFirst = ListGetLogical( Params,'Use First Loads',Found )
    IF( .NOT. UseFirst .AND. Timestep > 1 .AND. CoupledIter == 1 ) Front % PrevLoads = Front % Loads

    LoadsSign = 1.0_dp
    IF( ListGetLogical( Params,'Nodal Loads Negative',Found ) ) LoadsSign = -1.0_dp
    DO i=1,Mesh % NumberOfNodes
      k = SurfVar % Perm(i)
      IF( k == 0 ) CYCLE
      j = Var % Perm(i)
      IF( j > 0 ) Front % Loads(k) = LoadsSign * Var % Values(j)
    END DO
    IF( UseFirst .AND. CoupledIter == 1 ) Front % PrevLoads = Front % Loads

    CALL InfoReal('Minimum nodal load at interface:',ParallelReduction( MINVAL( Front % Loads ),1 ))
    CALL InfoReal('Maximum nodal load at interface:',ParallelReduction( MAXVAL( Front % Loads ),2 ))

    NodalLoads = Front % Loads
    Relax = GetCReal( Params,'Loads Relaxation Factor',UseAverage )
    IF( UseAverage .AND. Timestep > 1 .AND. ( .NOT. UseFirst .OR. CoupledIter > 1 ) ) THEN
      NodalLoads = Relax * Front % Loads + ( 1-Relax ) * Front % PrevLoads
    END IF

    ! The load of a shared node is the same in all its partitions, but the r.h.s. is summed up
    IF( ParEnv % PEs > 1 ) THEN
      DO k=1,SIZE( NodalLoads )
        IF( Matrix % ParallelInfo % NeighbourList(k) % Neighbours(1) /= ParEnv % MyPe ) NodalLoads(k) = 0.0_dp
      END DO
    END IF
  END SUBROUTINE GetNodalLoads


!------------------------------------------------------------------------------
!> The velocity v of the interface to the normal coordinate: rho*L*n*v = -[k dT/dn]
!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixVelo( Front, Params, Mesh, Element, n, SurfVar, TempVar, NormalVar, UseLoads )
    TYPE(Interface_t) :: Front
    TYPE(ValueList_t), POINTER :: Params
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n
    TYPE(Variable_t), POINTER :: SurfVar, TempVar, NormalVar
    LOGICAL, INTENT(IN) :: UseLoads

    TYPE(ValueList_t), POINTER :: Material
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: STIFF(n,n), FORCE(n), Basis(n), dBasisdx(n,3), LatentHeat(n), Density(n)
    REAL(KIND=dp) :: Normal(3), detJ, s, RhoL, Smoothing, Flux
    INTEGER :: t, i, p, q, dim
    LOGICAL :: Stat, Found

    dim = CoordinateSystemDimension()
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    Material => GetMaterial( Element )
    LatentHeat = ListGetReal( Material,'Latent Heat',n,Element % NodeIndexes )
    Density = ListGetReal( Material,'Density',n,Element % NodeIndexes )
    Smoothing = ListGetConstReal( Params,'Velocity Smoothing Factor',Found )

    CALL GetElementNodes( Nodes, Element )
    IP = GaussPoints( Element )
    DO t=1,IP % n
      Stat = ElementInfo( Element, Nodes, IP % u(t), IP % v(t), IP % w(t), detJ, Basis, dBasisdx )
      s = IP % s(t) * detJ

      ! There is no need to weight this equation with the radius, but the loads have it
      IF( UseLoads .AND. CurrentCoordinateSystem() /= Cartesian ) s = s * SUM( Nodes % x(1:n) * Basis )

      Found = .FALSE.
      IF( ASSOCIATED( NormalVar ) ) THEN
        Normal = ConsistentNormalVector( CurrentModel % Solver, NormalVar, Element, Found, Basis = Basis )
      END IF
      IF( .NOT. Found ) Normal = InterfaceNormal( Element, Nodes, IP % u(t), IP % v(t) )

      RhoL = SUM( Basis * LatentHeat ) * SUM( Basis * Density )

      DO p=1,n
        DO q=1,n
          STIFF(p,q) = STIFF(p,q) + s * Basis(p) * Basis(q) * Normal( Front % NormalDir ) * RhoL
        END DO
        IF( Front % NoSmoothing( SurfVar % Perm( Element % NodeIndexes(p) ) ) ) CYCLE
        DO i=1,dim
          IF( i /= Front % NormalDir ) &
              STIFF(p,:) = STIFF(p,:) + s * Smoothing * RhoL * dBasisdx(:,i) * dBasisdx(p,i)
        END DO
      END DO

      IF( .NOT. UseLoads ) THEN
        Flux = SUM( ( ParentFlux( Mesh, Element, n, Basis, TempVar, .FALSE. ) - &
            ParentFlux( Mesh, Element, n, Basis, TempVar, .TRUE. ) ) * Normal )
        FORCE = FORCE - s * Basis * Flux
      END IF
    END DO

    CALL DefaultUpdateEquations( STIFF, FORCE, UElement=Element )
  END SUBROUTINE LocalMatrixVelo


!------------------------------------------------------------------------------
!> k*grad(T) at a point of the interface, on the solid or on the liquid side.
!------------------------------------------------------------------------------
  FUNCTION ParentFlux( Mesh, Element, n, Basis, TempVar, Solid ) RESULT( Flux )
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n
    REAL(KIND=dp), INTENT(IN) :: Basis(n)
    TYPE(Variable_t), POINTER :: TempVar
    LOGICAL, INTENT(IN) :: Solid
    REAL(KIND=dp) :: Flux(3)

    TYPE(Element_t), POINTER :: Parent
    TYPE(Nodes_t), SAVE :: Nodes
    REAL(KIND=dp) :: pBasis( Mesh % MaxElementNodes ), dBasisdx( Mesh % MaxElementNodes,3 ), &
        Cond( Mesh % MaxElementNodes ), Temp( Mesh % MaxElementNodes )
    REAL(KIND=dp) :: u, v, w, detJ
    INTEGER :: i, j, m
    LOGICAL :: Stat, LeftSolid

    IF( .NOT. ( ASSOCIATED( Element % BoundaryInfo % Left ) .AND. &
        ASSOCIATED( Element % BoundaryInfo % Right ) ) ) THEN
      IF( ParEnv % PEs > 1 ) CALL Fatal(Caller,'The partitions are divided along the interface, use '// &
          '"Use Nodal Loads = True", or partition the mesh with halo elements!')
      CALL Fatal(Caller,'The interface should have a body on both sides!')
    END IF

    LeftSolid = MaterialFlag( Element % BoundaryInfo % Left % BodyId,'Solid')
    IF( LeftSolid .EQV. MaterialFlag( Element % BoundaryInfo % Right % BodyId,'Solid') ) THEN
      CALL Fatal(Caller,'One and only one of the materials at the interface should have "Solid = True"!')
    END IF
    IF( LeftSolid .EQV. Solid ) THEN
      Parent => Element % BoundaryInfo % Left
    ELSE
      Parent => Element % BoundaryInfo % Right
    END IF
    m = Parent % TYPE % NumberOfNodes

    ! The local coordinates of the point in the parent
    u = 0.0_dp
    v = 0.0_dp
    w = 0.0_dp
    DO i=1,n
      DO j=1,m
        IF( Element % NodeIndexes(i) /= Parent % NodeIndexes(j) ) CYCLE
        u = u + Basis(i) * Parent % TYPE % NodeU(j)
        v = v + Basis(i) * Parent % TYPE % NodeV(j)
        w = w + Basis(i) * Parent % TYPE % NodeW(j)
        EXIT
      END DO
    END DO

    CALL GetElementNodes( Nodes, Parent )
    Stat = ElementInfo( Parent, Nodes, u, v, w, detJ, pBasis, dBasisdx )
    Cond(1:m) = ListGetReal( GetMaterial( Parent ),'Heat Conductivity',m,Parent % NodeIndexes )
    Temp(1:m) = TempVar % Values( TempVar % Perm( Parent % NodeIndexes ) )
    Flux = SUM( Cond(1:m) * pBasis(1:m) ) * MATMUL( Temp(1:m), dBasisdx(1:m,:) )
  END FUNCTION ParentFlux


!------------------------------------------------------------------------------
!> The displacement with smoothing: ds/dt - c*s'' = v
!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixSurface( Front, Element, n, SurfVar, Velo, SpeedUp, Coeff )
    TYPE(Interface_t) :: Front
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n
    TYPE(Variable_t), POINTER :: SurfVar
    REAL(KIND=dp), INTENT(IN) :: Velo(:), SpeedUp, Coeff

    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: MASS(n,n), STIFF(n,n), FORCE(n), Basis(n), dBasisdx(n,3), NodalVelo(n), &
        detJ, s, VeloAtIp
    INTEGER :: t, i, p, q
    LOGICAL :: Stat

    MASS = 0.0_dp
    STIFF = 0.0_dp
    FORCE = 0.0_dp
    NodalVelo = Velo( SurfVar % Perm( Element % NodeIndexes(1:n) ) )

    CALL GetElementNodes( Nodes, Element )
    IP = GaussPoints( Element )
    DO t=1,IP % n
      Stat = ElementInfo( Element, Nodes, IP % u(t), IP % v(t), IP % w(t), detJ, Basis, dBasisdx )
      s = IP % s(t) * detJ
      VeloAtIp = SpeedUp * ( SUM( Basis * NodalVelo ) + Front % PullVelo )

      DO p=1,n
        DO q=1,n
          MASS(p,q) = MASS(p,q) + s * Basis(p) * Basis(q)
        END DO
        FORCE(p) = FORCE(p) + s * Basis(p) * VeloAtIp
        IF( Front % NoSmoothing( SurfVar % Perm( Element % NodeIndexes(p) ) ) ) CYCLE
        DO i=1,CoordinateSystemDimension()
          IF( i /= Front % NormalDir ) &
              STIFF(p,:) = STIFF(p,:) + s * Coeff * dBasisdx(:,i) * dBasisdx(p,i)
        END DO
      END DO
    END DO

    CALL Default1stOrderTime( MASS, STIFF, FORCE, UElement=Element )
    CALL DefaultUpdateEquations( STIFF, FORCE, UElement=Element )
  END SUBROUTINE LocalMatrixSurface


!------------------------------------------------------------------------------
!> Find how far the side of the crystal is still aligned with the pull direction.
!------------------------------------------------------------------------------
  SUBROUTINE FindPullBoundary( Front, Mesh )
    TYPE(Interface_t) :: Front
    TYPE(Mesh_t), POINTER :: Mesh

    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp) :: yBot, yMax, yTop, xTrip
    INTEGER :: t, i, j
    LOGICAL :: Found, AnyBoundary

    IF( Front % NormalDir /= 2 ) CALL Fatal(Caller,'"Pull Rate Control" is only for the y-direction!')

    AnyBoundary = ListCheckPresentAnyBC( CurrentModel,'Pull Boundary' )
    IF( AnyBoundary .AND. ParEnv % PEs > 1 ) THEN
      CALL Warn(Caller,'"Pull Boundary" is not implemented in parallel')
      RETURN
    END IF

    AnyBoundary = .FALSE.
    xTrip = Front % Coord(1,Front % TripNode)
    yBot = Front % Coord(2,Front % TripNode)
    yMax = MAXVAL( Mesh % Nodes % y(1:Mesh % NumberOfNodes) )
    yTop = yMax

    DO t=1,Mesh % NumberOfBoundaryElements
      Element => GetBoundaryElement(t)
      IF( .NOT. GetLogical( GetBC( Element ),'Pull Boundary',Found ) ) CYCLE
      AnyBoundary = .TRUE.
      DO i=1,Element % TYPE % NumberOfNodes
        j = Element % NodeIndexes(i)
        IF( Mesh % Nodes % y(j) > yBot .AND. &
            ABS( Mesh % Nodes % x(j) - xTrip ) > 1.0d-6 * ( yMax-yBot ) ) yTop = Mesh % Nodes % y(j)
      END DO
    END DO

    IF( AnyBoundary ) THEN
      CALL ListAddConstReal( CurrentModel % Simulation,'res: Triple point position',yBot )
      CALL ListAddConstReal( CurrentModel % Simulation,'res: Full pull position',yTop )
    END IF
  END SUBROUTINE FindPullBoundary

END MODULE LagrangianPhaseChangeUtils


!------------------------------------------------------------------------------
!> Lagrangian phase change: move the interface between the solid and the liquid. The mesh
!> is then deformed by a separate solver. Two conditions hold at the interface, the
!> temperature is that of the melting point, and the jump of the heat flux goes to the
!> latent heat. One is a boundary condition of the heat equation, and the other one is used
!> here to find the position of the interface. "Interface Update" tells which one:
!>
!>   Isotherm: move to T=T_melt. The heat equation has the latent heat flux of a known
!>             velocity, see MeltingHeat. The default in steady state. In 2D the isotherm
!>             is searched from the elements. In 3D, or with "Isotherm From Gradient", its
!>             distance is computed from the temperature gradient.
!>             In transient simulation the latent heat of the moving interface is added
!>             to the heat equation here, see LatentHeatCoefficient. Then more than one
!>             iteration is needed in a timestep, "Steady State Max Iterations".
!>             The heat equation needs "Convection" to account for the velocity of the mesh.
!>   Flux:     move with the velocity from the heat flux. The heat equation has T=T_melt.
!>             The default in transient simulation.
!>
!> \ingroup Solvers
!------------------------------------------------------------------------------
SUBROUTINE LagrangianPhaseChange( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE LagrangianPhaseChangeUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t)  :: Model
  TYPE(Solver_t), TARGET :: Solver
  LOGICAL ::  Transient
  REAL(KIND=dp) :: dt
!------------------------------------------------------------------------------
  TYPE(Interface_t), POINTER :: Front
  TYPE(ValueList_t), POINTER :: Params
  TYPE(Variable_t), POINTER :: SurfVar, TempVar
  CHARACTER(LEN=MAX_NAME_LEN) :: str
  INTEGER :: Method
  LOGICAL :: Found

  Params => GetSolverParams()
  Method = GetUpdateMethod( Params, Transient )
  IF( Method == UPDATE_ISOTHERM ) THEN
    CALL Info(Caller,'Moving the phase change interface to the isotherm',Level=4)
  ELSE
    CALL Info(Caller,'Moving the phase change interface by the heat flux',Level=4)
  END IF

  SurfVar => Solver % Variable
  IF( .NOT. ASSOCIATED( SurfVar ) ) &
      SurfVar => VariableGet( Solver % Mesh % Variables, SurfaceName( Solver ) )
  ! In parallel the field exists only where there are elements of the interface
  IF( ASSOCIATED( SurfVar ) ) THEN
    IF( .NOT. ASSOCIATED( SurfVar % Perm ) ) SurfVar => NULL()
  END IF
  IF( ParEnv % PEs <= 1 ) THEN
    IF( .NOT. ASSOCIATED( SurfVar ) ) CALL Fatal(Caller,'Surface field is needed!')
    IF( ALL( SurfVar % Perm <= 0 ) ) CALL Fatal(Caller,'Surface field is not active anywhere!')
  END IF

  str = ListGetString( Params,'Phase Change Variable',Found )
  IF( .NOT. Found ) str = 'Temperature'
  TempVar => VariableGet( Solver % Mesh % Variables, str )
  IF( .NOT. ASSOCIATED( TempVar ) ) CALL Fatal(Caller,'Temperature field is needed: '//TRIM(str))
  IF( ParallelReduction( COUNT( TempVar % Perm > 0 ) ) == 0 ) &
      CALL Fatal(Caller,'Temperature field is not active anywhere!')

  Front => GetInterface( Solver )
  Front % Visits = Front % Visits + 1
  IF( .NOT. Front % Initialized ) THEN
    CALL InitInterface( Front, Solver, Method )
    CALL CheckInterfaceBC( Front, Solver % Mesh, TempVar, Method )
    IF( Method == UPDATE_ISOTHERM ) THEN
      IF( IncludeVelocity( Params, Transient ) ) CALL SetLatentHeatBC( Front, Solver % Mesh, Params )
    END IF
    IF( Method == UPDATE_FLUX .OR. IncludeVelocity( Params, Transient ) ) &
        CALL CheckMeshVelocity( Front, Solver % Mesh )
    Front % Initialized = .TRUE.
  END IF

  IF( Method == UPDATE_ISOTHERM ) THEN
    CALL IsothermUpdate( Front, Solver, SurfVar, TempVar, IncludeVelocity( Params, Transient ) )
  ELSE
    CALL FluxUpdate( Front, Solver, dt, SurfVar, TempVar )
  END IF
!------------------------------------------------------------------------------
END SUBROUTINE LagrangianPhaseChange
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Initialization for the primary solver: LagrangianPhaseChange
!> \ingroup Solvers
!------------------------------------------------------------------------------
SUBROUTINE LagrangianPhaseChange_Init( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE LagrangianPhaseChangeUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t)  :: Model
  TYPE(Solver_t), TARGET :: Solver
  LOGICAL ::  Transient
  REAL(KIND=dp) :: dt
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: Params
  LOGICAL :: Found

  Params => GetSolverParams()
  IF( GetUpdateMethod( Params, Transient ) /= UPDATE_FLUX ) THEN
    ! A solver with a matrix is called only in the partitions where it is active. Here there is
    ! no equation, but the temperature is needed from both sides of the interface.
    ! Then also the norm of the core would not be that of the interface, see SteadyChange.
    IF( ParEnv % PEs > 1 ) THEN
      CALL ListAddNewLogical( Params,'No Matrix',.TRUE. )
      CALL ListAddLogical( Params,'Skip Compute Steady State Change',.TRUE. )
    END IF
    RETURN
  END IF

  CALL ListAddString( Params,NextFreeKeyword('Exported Variable ',Params), &
      '-nooutput '//TRIM(ComponentName(GetString(Params,'Variable')))//' Velo' )
  CALL ListAddNewInteger( Params,'Time Derivative Order',1 )

  IF( ListGetLogical( Params,'Pull Rate Control',Found ) ) THEN
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable ',Params),'-global pull velocity' )
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable ',Params),'-global pull position' )
  END IF
!------------------------------------------------------------------------------
END SUBROUTINE LagrangianPhaseChange_Init
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Heat flux from solidification when the velocity of the interface is known, as in steady
!> state pulling. For the "Heat Flux" of the interface with the isotherm update.
!> \ingroup UDF
!------------------------------------------------------------------------------
FUNCTION MeltingHeat( Model, Node, t ) RESULT( Flux )
!------------------------------------------------------------------------------
  USE DefUtils
  USE PhaseChangeUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  INTEGER :: Node
  REAL(KIND=dp) :: Flux, t

  Flux = PhaseChangePullFlux( Model, Node )
END FUNCTION MeltingHeat


!------------------------------------------------------------------------------
!> The latent heat of a moving interface with the isotherm update in transient simulation.
!> The position s of the interface at the end of the timestep is estimated from the
!> temperature, s = s_k + (T_melt-T)/g, where s_k is the current position and g=dT/ds.
!> The released heat rho*L*|n|*(s-s_0)/dt is then as the condition C*(T_ext-T), where
!> C = rho*L*|n|/(dt*|g|) and T_ext = T_melt + g*(s_k-s_0). When converged T=T_melt, and the
!> result does not depend on g. These are set to the boundary condition of the interface.
!> \ingroup UDF
!------------------------------------------------------------------------------
FUNCTION LatentHeatCoefficient( Model, Node, t ) RESULT( C )
!------------------------------------------------------------------------------
  USE LagrangianPhaseChangeUtils
  USE PhaseChangeUtils, ONLY : PhaseChangeNode
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  INTEGER :: Node
  REAL(KIND=dp) :: C, t

  TYPE(Interface_t), POINTER :: Front
  TYPE(Element_t), POINTER :: Element
  REAL(KIND=dp) :: RhoL, Normal(3)
  INTEGER :: i

  C = 0.0_dp
  CALL FindInterfaceNode( Node, Front, i )
  IF( i == 0 ) RETURN
  Element => GetCurrentElement()
  CALL PhaseChangeNode( Model, Element, Node, RhoL, Normal )
  C = RhoL * ABS( Normal( Front % NormalDir ) / Front % Slope(i) ) / GetTimestepSize()
END FUNCTION LatentHeatCoefficient


FUNCTION LatentHeatTemperature( Model, Node, t ) RESULT( Text )
!------------------------------------------------------------------------------
  USE LagrangianPhaseChangeUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  INTEGER :: Node
  REAL(KIND=dp) :: Text, t

  TYPE(Interface_t), POINTER :: Front
  INTEGER :: i

  Text = 0.0_dp
  CALL FindInterfaceNode( Node, Front, i )
  IF( i == 0 ) RETURN
  Text = Front % MeltPoint
  ! In a new timestep the interface has not yet moved
  IF( SameTime( GetTime() - GetTimestepSize(), Front % StepStart ) ) &
      Text = Text + Front % Slope(i) * ( Front % Surface(i) - Front % StepSurface(i) )
END FUNCTION LatentHeatTemperature

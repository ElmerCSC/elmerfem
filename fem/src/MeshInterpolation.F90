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
! *  Authors: Juha Ruokolainen, Peter Råback, Joe Todd, Mika Malinen
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *
! ******************************************************************************/

!------------------------------------------------------------------------------
!> Interpolation of nodal and DG fields from one mesh to another.
!>
!> The callers use the external routines in InterpolateMeshToMesh.F90. The work is
!> done here, in the following order:
!>
!>   BeginSearch              read the keywords and prepare the search tree
!>   FindElement              find the element of the old mesh where a point is
!>   CollectFields            list the pairs of fields to be interpolated
!>   InterpolateOwnNodes      serial, or the part of the own partition in parallel
!>   InterpolateFromOthers    ask the other partitions for the rest of the nodes
!>   CreateProjector          save the interpolation as a matrix, to be used again
!>   ApplyProjector           interpolate using such a matrix
!>   EndSearch                clean up
!------------------------------------------------------------------------------
MODULE MeshInterpolation

  USE DefUtils

  IMPLICIT NONE

  PRIVATE
  PUBLIC :: MeshSearch_t, PointHit_t, InterpField_t
  PUBLIC :: BeginSearch, EndSearch, FindElement, CollectFields
  PUBLIC :: InterpolateOwnNodes, InterpolateFromOthers
  PUBLIC :: FindProjector, CreateProjector, ApplyProjector

  ! A point this close to an element in local coordinates is taken to be in it.
  REAL(KIND=dp), PARAMETER :: ExactHit = 1.0d-8

  ! Marks the values of fields that are not defined in the element found.
  REAL(KIND=dp), PARAMETER :: NoValue = HUGE(1.0_dp)

  CHARACTER(*), PARAMETER :: Caller = 'InterpolateMeshToMesh'


  !> Everything needed to find points in the old mesh.
  TYPE MeshSearch_t
    TYPE(Mesh_t), POINTER :: Mesh => NULL()     !< The old mesh
    TYPE(Quadrant_t), POINTER :: Root => NULL() !< Search tree, not associated if not used
    LOGICAL :: OwnTree = .FALSE.                !< Was the tree made for this search only?
    INTEGER :: dim = 3
    TYPE(Nodes_t) :: Nodes                      !< Work space for the element nodes
    CHARACTER(:), ALLOCATABLE :: MaskName       !< If given, use only elements with this in the body force

    ! From the keywords:
    INTEGER :: PassiveCoordinate = 0   !< Direction that is ignored in the search
    LOGICAL :: Cylindric = .FALSE.     !< Map (x,y,z) to (r,z)
    REAL(KIND=dp) :: GlobalEps, LocalEps, NumericEps
    INTEGER :: MaxTries                !< How many times the tolerances may be multiplied by ten
    LOGICAL :: TryLinear               !< Go through all elements if the tree does not help
    LOGICAL :: PartialHit              !< Accept elements where only some nodes have the field
    LOGICAL :: EdgeBasis = .FALSE.     !< The projector is for edge elements
    LOGICAL :: PiolaT = .FALSE.

    ! Statistics:
    INTEGER :: TreeFails = 0           !< Points found only by going through all elements
  END TYPE MeshSearch_t


  !> The element where a point was found.
  TYPE PointHit_t
    TYPE(Element_t), POINTER :: Element => NULL()  !< Not associated if not found
    REAL(KIND=dp) :: uvw(3) = 0.0_dp               !< Local coordinates
    REAL(KIND=dp) :: Dist = HUGE(1.0_dp)           !< Distance from the element in local coordinates
  END TYPE PointHit_t


  !> A field in the old mesh and its counterpart in the new one.
  TYPE InterpField_t
    TYPE(Variable_t), POINTER :: Old => NULL(), New => NULL()
  END TYPE InterpField_t

CONTAINS

!------------------------------------------------------------------------------
!> Read the keywords and prepare the search tree of the old mesh.
!------------------------------------------------------------------------------
  SUBROUTINE BeginSearch( Search, OldMesh, UseQuadrantTree, MaskName )
!------------------------------------------------------------------------------
    TYPE(MeshSearch_t) :: Search
    TYPE(Mesh_t), TARGET :: OldMesh
    LOGICAL, OPTIONAL :: UseQuadrantTree
    CHARACTER(LEN=*), OPTIONAL :: MaskName
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Simulation
    LOGICAL :: Found, UseTree
    INTEGER :: n
!------------------------------------------------------------------------------
    Search % Mesh => OldMesh
    IF( PRESENT( MaskName ) ) Search % MaskName = MaskName

    ! These may be given also for the active solver:
    Search % PassiveCoordinate = ListGetInteger( MappingList('Interpolation Passive Coordinate'), &
        'Interpolation Passive Coordinate', Found )
    Search % Cylindric = ListGetLogical( MappingList('Interpolation Cylindric'), &
        'Interpolation Cylindric', Found )

    Simulation => CurrentModel % Simulation

    Search % GlobalEps = ListGetConstReal( Simulation, 'Interpolation Global Epsilon', Found )
    IF(.NOT. Found) Search % GlobalEps = 2.0d-10

    Search % LocalEps = ListGetConstReal( Simulation, 'Interpolation Local Epsilon', Found )
    IF(.NOT. Found) Search % LocalEps = 1.0d-10

    Search % NumericEps = ListGetConstReal( Simulation, 'Interpolation Numeric Epsilon', Found )
    IF(.NOT. Found) Search % NumericEps = 1.0d-10

    Search % MaxTries = ListGetInteger( Simulation, 'Interpolation Max Iterations', Found )
    IF(.NOT. Found) Search % MaxTries = 12

    Search % PartialHit = ListGetLogical( Simulation, 'Interpolation Partial Hit', Found )

    ! In parallel the points that are not found are asked from the other partitions
    Search % TryLinear = ListGetLogical( Simulation, 'Try Linear Search If Qtree Fails', Found )
    IF(.NOT. Found) Search % TryLinear = .TRUE.
    IF( ParEnv % PEs > 1 ) Search % TryLinear = .FALSE.

    CALL GetBasisType( Search % EdgeBasis, Search % PiolaT )

    n = OldMesh % MaxElementNodes
    ALLOCATE( Search % Nodes % x(n), Search % Nodes % y(n), Search % Nodes % z(n) )

    Search % dim = MAX( CoordinateSystemDimension(), OldMesh % MeshDim )

    UseTree = .TRUE.
    IF( PRESENT( UseQuadrantTree ) ) UseTree = UseQuadrantTree
    IF( UseTree .AND. OldMesh % NumberOfNodes > 0 ) CALL PrepareTree( Search )

  CONTAINS

    ! The section where the keyword is: Simulation, or else the active solver.
    FUNCTION MappingList( Keyword ) RESULT( List )
      CHARACTER(*) :: Keyword
      TYPE(ValueList_t), POINTER :: List

      List => CurrentModel % Simulation
      IF( ListCheckPresent( List, Keyword ) ) RETURN
      IF( ASSOCIATED( CurrentModel % Solver ) ) List => CurrentModel % Solver % Values
    END FUNCTION MappingList
!------------------------------------------------------------------------------
  END SUBROUTINE BeginSearch
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE EndSearch( Search )
!------------------------------------------------------------------------------
    TYPE(MeshSearch_t) :: Search
!------------------------------------------------------------------------------
    DEALLOCATE( Search % Nodes % x, Search % Nodes % y, Search % Nodes % z )
    IF( Search % OwnTree ) CALL FreeQuadrantTree( Search % Root )
!------------------------------------------------------------------------------
  END SUBROUTINE EndSearch
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The type of basis functions for a projector is determined by the active solver.
!------------------------------------------------------------------------------
  SUBROUTINE GetBasisType( EdgeBasis, PiolaT )
!------------------------------------------------------------------------------
    LOGICAL :: EdgeBasis, PiolaT
!------------------------------------------------------------------------------
    LOGICAL :: Found
!------------------------------------------------------------------------------
    EdgeBasis = .FALSE.
    PiolaT = .FALSE.
    IF( .NOT. ASSOCIATED( CurrentModel % Solver ) ) RETURN

    EdgeBasis = ListGetLogical( CurrentModel % Solver % Values,'Edge Basis',Found )
    IF( .NOT. EdgeBasis ) RETURN

    IF( .NOT. ASSOCIATED( CurrentModel % Solver % Mesh ) ) CALL Fatal( Caller, &
        'Edge basis functions need an associated mesh' )
    PiolaT = ListGetLogical( CurrentModel % Solver % Values,'Use Piola Transform',Found )
!------------------------------------------------------------------------------
  END SUBROUTINE GetBasisType
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Use the search tree of the old mesh, creating it if needed.
!>
!> The passive coordinate is set to zero for the points and hence it must be zero
!> also for the elements in the tree. If it isn't that already in the mesh, we need
!> a tree of our own since that is no good for anybody else.
!------------------------------------------------------------------------------
  SUBROUTINE PrepareTree( Search )
!------------------------------------------------------------------------------
    TYPE(MeshSearch_t) :: Search
!------------------------------------------------------------------------------
    TYPE(Mesh_t), POINTER :: Mesh
    REAL(KIND=dp) :: BoundingBox(6)
    REAL(KIND=dp), POINTER CONTIG :: Orig(:), Zeros(:)
!------------------------------------------------------------------------------
    Mesh => Search % Mesh

    Orig => NULL()
    SELECT CASE( Search % PassiveCoordinate )
    CASE(1)
      Orig => Mesh % Nodes % x
    CASE(2)
      Orig => Mesh % Nodes % y
    CASE(3)
      Orig => Mesh % Nodes % z
    END SELECT
    IF( ASSOCIATED( Orig ) ) &
        Search % OwnTree = ANY( Orig(1:Mesh % NumberOfNodes) /= 0.0_dp )

    IF( Search % OwnTree ) THEN
      CALL Info( Caller,'Creating quadrant tree without the passive coordinate',Level=10 )

      ! Flatten the mesh for a while
      ALLOCATE( Zeros(SIZE(Orig)) )
      Zeros = 0.0_dp
      CALL SetPassive( Zeros )
      BoundingBox = MeshBoundingBox( Mesh )
      CALL BuildQuadrantTree( Mesh, BoundingBox, Search % Root )
      CALL SetPassive( Orig )
      DEALLOCATE( Zeros )
    ELSE
      IF( .NOT. ASSOCIATED( Mesh % RootQuadrant ) ) THEN
        CALL Info( Caller,'Creating quadrant tree for faster interpolation!',Level=10 )
        BoundingBox = MeshBoundingBox( Mesh )
        CALL BuildQuadrantTree( Mesh, BoundingBox, Mesh % RootQuadrant )
      END IF
      Search % Root => Mesh % RootQuadrant
    END IF

  CONTAINS

    SUBROUTINE SetPassive( Coord )
      REAL(KIND=dp), POINTER CONTIG :: Coord(:)

      SELECT CASE( Search % PassiveCoordinate )
      CASE(1)
        Mesh % Nodes % x => Coord
      CASE(2)
        Mesh % Nodes % y => Coord
      CASE(3)
        Mesh % Nodes % z => Coord
      END SELECT
    END SUBROUTINE SetPassive
!------------------------------------------------------------------------------
  END SUBROUTINE PrepareTree
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Bounding box of the nodes of a mesh, enlarged by 10 % of the largest side.
!> The coordinate vectors may have extra slots after the nodes.
!------------------------------------------------------------------------------
  FUNCTION MeshBoundingBox( Mesh ) RESULT( BB )
!------------------------------------------------------------------------------
    TYPE(Mesh_t) :: Mesh
    REAL(KIND=dp) :: BB(6)
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: margin
    INTEGER :: n
!------------------------------------------------------------------------------
    n = Mesh % NumberOfNodes
    BB(1) = MINVAL(Mesh % Nodes % x(1:n))
    BB(2) = MINVAL(Mesh % Nodes % y(1:n))
    BB(3) = MINVAL(Mesh % Nodes % z(1:n))
    BB(4) = MAXVAL(Mesh % Nodes % x(1:n))
    BB(5) = MAXVAL(Mesh % Nodes % y(1:n))
    BB(6) = MAXVAL(Mesh % Nodes % z(1:n))

    margin = 0.1_dp * MAXVAL(BB(4:6)-BB(1:3))
    BB(1:3) = BB(1:3) - margin
    BB(4:6) = BB(4:6) + margin
!------------------------------------------------------------------------------
  END FUNCTION MeshBoundingBox
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Map a point of the new mesh to the coordinates used by the old mesh.
!------------------------------------------------------------------------------
  FUNCTION MapPoint( Search, x, y, z ) RESULT( Point )
!------------------------------------------------------------------------------
    TYPE(MeshSearch_t) :: Search
    REAL(KIND=dp) :: x, y, z, Point(3)
!------------------------------------------------------------------------------
    Point = [ x, y, z ]
    IF( Search % PassiveCoordinate /= 0 ) Point(Search % PassiveCoordinate) = 0.0_dp

    IF( Search % Cylindric ) THEN
      Point(1) = SQRT( Point(1)**2 + Point(2)**2 )
      Point(2) = Point(3)
      Point(3) = 0.0_dp
    END IF
!------------------------------------------------------------------------------
  END FUNCTION MapPoint
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Find the bulk element of the old mesh where the point (x,y,z) of the new mesh is.
!>
!> The elements in the leaf of the search tree are tested with progressively sloppier
!> tolerances. So the point may also be somewhat outside the element, see Hit % Dist.
!------------------------------------------------------------------------------
  FUNCTION FindElement( Search, x, y, z ) RESULT( Hit )
!------------------------------------------------------------------------------
    TYPE(MeshSearch_t) :: Search
    REAL(KIND=dp) :: x, y, z
    TYPE(PointHit_t) :: Hit
!------------------------------------------------------------------------------
    TYPE(Quadrant_t), POINTER :: Leaf
    REAL(KIND=dp) :: Point(3), GlobalEps, LocalEps
    INTEGER :: i, try
!------------------------------------------------------------------------------
    Point = MapPoint( Search, x, y, z )

    IF( ASSOCIATED( Search % Root ) ) THEN
      CALL FindLeafElements( Point, Search % dim, Search % Root, Leaf )

      IF( ASSOCIATED( Leaf ) ) THEN
        GlobalEps = Search % GlobalEps
        LocalEps = Search % LocalEps

        DO try=1,Search % MaxTries
          DO i=1,Leaf % NElemsInQuadrant
            IF( IsInElement( Leaf % Elements(i), GlobalEps, LocalEps, Search % NumericEps ) ) RETURN
          END DO

          GlobalEps = 10 * GlobalEps
          LocalEps = 10 * LocalEps
          IF( GlobalEps > 1.0_dp ) EXIT
        END DO
      END IF

      IF( .NOT. Search % TryLinear ) RETURN
    END IF

    ! No tree, or it did not help: go through all elements
    DO i=1,Search % Mesh % NumberOfBulkElements
      IF( IsInElement( i ) ) THEN
        IF( ASSOCIATED( Search % Root ) ) Search % TreeFails = Search % TreeFails + 1
        RETURN
      END IF
    END DO

  CONTAINS

    ! Test one element, and set "Hit" if the point is there.
    FUNCTION IsInElement( ind, GlobalEps, LocalEps, NumericEps ) RESULT( Found )
      INTEGER :: ind
      REAL(KIND=dp), OPTIONAL :: GlobalEps, LocalEps, NumericEps
      LOGICAL :: Found
      TYPE(Element_t), POINTER :: Element
      REAL(KIND=dp) :: uvw(3), Dist

      Found = .FALSE.
      Element => Search % Mesh % Elements(ind)
      IF( .NOT. InMask( Search, Element ) ) RETURN

      CALL GetSearchNodes( Search, Element )

      Found = PointInElement( Element, Search % Nodes, Point, uvw, GlobalEps, LocalEps, &
          NumericEps = NumericEps, LocalDistance = Dist, EdgeBasis = Search % PiolaT )
      IF( Found ) THEN
        Hit % Element => Element
        Hit % uvw = uvw
        Hit % Dist = Dist
      END IF
    END FUNCTION IsInElement
!------------------------------------------------------------------------------
  END FUNCTION FindElement
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> May the element be used, i.e. is the mask given in its body force?
!------------------------------------------------------------------------------
  FUNCTION InMask( Search, Element ) RESULT( Use )
!------------------------------------------------------------------------------
    TYPE(MeshSearch_t) :: Search
    TYPE(Element_t) :: Element
    LOGICAL :: Use
!------------------------------------------------------------------------------
    INTEGER :: bf_id
!------------------------------------------------------------------------------
    Use = .TRUE.
    IF( .NOT. ALLOCATED( Search % MaskName ) ) RETURN

    bf_id = ListGetInteger( CurrentModel % Bodies(Element % BodyId) % Values,'Body Force',Use )
    IF( Use ) Use = ListCheckPresent( CurrentModel % BodyForces(bf_id) % Values, Search % MaskName )
!------------------------------------------------------------------------------
  END FUNCTION InMask
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Element nodes in the coordinates used in the search.
!------------------------------------------------------------------------------
  SUBROUTINE GetSearchNodes( Search, Element )
!------------------------------------------------------------------------------
    TYPE(MeshSearch_t) :: Search
    TYPE(Element_t) :: Element
!------------------------------------------------------------------------------
    INTEGER :: n
!------------------------------------------------------------------------------
    n = Element % TYPE % NumberOfNodes
    Search % Nodes % x(1:n) = Search % Mesh % Nodes % x(Element % NodeIndexes)
    Search % Nodes % y(1:n) = Search % Mesh % Nodes % y(Element % NodeIndexes)
    Search % Nodes % z(1:n) = Search % Mesh % Nodes % z(Element % NodeIndexes)

    SELECT CASE( Search % PassiveCoordinate )
    CASE(1)
      Search % Nodes % x(1:n) = 0.0_dp
    CASE(2)
      Search % Nodes % y(1:n) = 0.0_dp
    CASE(3)
      Search % Nodes % z(1:n) = 0.0_dp
    END SELECT
!------------------------------------------------------------------------------
  END SUBROUTINE GetSearchNodes
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> All the historical ways how a variable might be not good for interpolation.
!------------------------------------------------------------------------------
  FUNCTION LegitInterpVar( Var ) RESULT( IsLegit )
!------------------------------------------------------------------------------
    TYPE(Variable_t) :: Var
    LOGICAL :: IsLegit
!------------------------------------------------------------------------------
    ! Only nodal and discontinuous galerkin fields can be interpolated as for now.
    IsLegit = ( Var % TYPE == Variable_on_nodes_on_elements .OR. Var % TYPE == Variable_on_nodes )

    ! Even for vectors the interpolation is done for each scalar component.
    IF( Var % Dofs > 1 ) IsLegit = .FALSE.

    ! Coordinates are special and should not be interpolated.
    IF( LEN(Var % Name) >= 10 ) THEN
      IF( Var % Name(1:10) == 'coordinate' ) IsLegit = .FALSE.
    END IF

    ! This is global variable for which the type has not been properly set.
    IF( .NOT. ASSOCIATED(Var % Perm) .AND. ASSOCIATED(Var % Values) ) THEN
      IF( SIZE(Var % Values) == 1 ) IsLegit = .FALSE.
    END IF
!------------------------------------------------------------------------------
  END FUNCTION LegitInterpVar
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> List the fields to be interpolated. Fields that are missing in the new mesh are
!> also listed, with "New" not associated, so that the list is the same in all partitions.
!> For the same reason a partition may have an "Old" field without any values.
!------------------------------------------------------------------------------
  SUBROUTINE CollectFields( OldVariables, NewMesh, Fields )
!------------------------------------------------------------------------------
    TYPE(Variable_t), POINTER, OPTIONAL :: OldVariables
    TYPE(Mesh_t) :: NewMesh
    TYPE(InterpField_t), ALLOCATABLE :: Fields(:)
!------------------------------------------------------------------------------
    TYPE(Variable_t), POINTER :: Var
    INTEGER :: n, round
!------------------------------------------------------------------------------
    IF( .NOT. PRESENT( OldVariables ) ) THEN
      ALLOCATE( Fields(0) )
      RETURN
    END IF

    DO round=1,2
      n = 0
      Var => OldVariables
      DO WHILE( ASSOCIATED( Var ) )
        IF( LegitInterpVar( Var ) ) THEN
          n = n + 1
          IF( round == 2 ) THEN
            Fields(n) % Old => Var
            Fields(n) % New => VariableGet( NewMesh % Variables, Var % Name, ThisOnly=.TRUE. )
          END IF
        END IF
        Var => Var % Next
      END DO
      IF( round == 1 ) ALLOCATE( Fields(n) )
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CollectFields
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The number of values in a field for each point: the current and the previous ones.
!------------------------------------------------------------------------------
  FUNCTION NumberOfLevels( Var ) RESULT( n )
!------------------------------------------------------------------------------
    TYPE(Variable_t) :: Var
    INTEGER :: n
!------------------------------------------------------------------------------
    n = 1
    IF( ASSOCIATED( Var % PrevValues ) ) n = n + SIZE( Var % PrevValues,2 )
!------------------------------------------------------------------------------
  END FUNCTION NumberOfLevels
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Values of a field of the old mesh at the point found: first the current one and
!> then the previous ones. The ones that are not defined there are "NoValue".
!------------------------------------------------------------------------------
  SUBROUTINE EvaluateField( Search, Hit, Var, Vals )
!------------------------------------------------------------------------------
    TYPE(MeshSearch_t) :: Search
    TYPE(PointHit_t) :: Hit
    TYPE(Variable_t) :: Var
    REAL(KIND=dp) :: Vals(:)
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER, POINTER :: Indexes(:)
    INTEGER :: Dofs(Hit % Element % TYPE % NumberOfNodes)
    REAL(KIND=dp), TARGET :: ElementValues(Hit % Element % TYPE % NumberOfNodes)
    REAL(KIND=dp), POINTER :: pValues(:)
    INTEGER :: i, n, level
!------------------------------------------------------------------------------
    Vals = NoValue
    IF( .NOT. ASSOCIATED( Var % Values ) ) RETURN

    Element => Hit % Element
    n = Element % TYPE % NumberOfNodes

    IF( Var % TYPE == Variable_on_nodes_on_elements ) THEN
      Indexes => Element % DGIndexes
    ELSE
      Indexes => Element % NodeIndexes
    END IF

    IF( ASSOCIATED( Var % Perm ) ) THEN
      Dofs = Var % Perm(Indexes(1:n))
    ELSE
      Dofs = Indexes(1:n)
    END IF

    IF( ALL( Dofs <= 0 ) ) RETURN
    IF( ANY( Dofs <= 0 ) .AND. .NOT. Search % PartialHit ) RETURN

    pValues => ElementValues
    DO level=1,MIN( SIZE(Vals), NumberOfLevels( Var ) )
      DO i=1,n
        IF( Dofs(i) <= 0 ) THEN
          ElementValues(i) = 0.0_dp
        ELSE IF( level == 1 ) THEN
          ElementValues(i) = Var % Values(Dofs(i))
        ELSE
          ElementValues(i) = Var % PrevValues(Dofs(i),level-1)
        END IF
      END DO
      Vals(level) = InterpolateInElement( Element, pValues, Hit % uvw(1), Hit % uvw(2), Hit % uvw(3) )
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE EvaluateField
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Set the values of a field at a node of the new mesh.
!------------------------------------------------------------------------------
  SUBROUTINE SetNodeValues( Var, NewMesh, node, Vals, OneDGIndex, NewMaskPerm )
!------------------------------------------------------------------------------
    TYPE(Variable_t) :: Var
    TYPE(Mesh_t) :: NewMesh
    INTEGER :: node
    REAL(KIND=dp) :: Vals(:)               !< See EvaluateField
    INTEGER, ALLOCATABLE :: OneDGIndex(:)  !< Created when first needed
    INTEGER, OPTIONAL, POINTER :: NewMaskPerm(:)
!------------------------------------------------------------------------------
    INTEGER :: k, level
!------------------------------------------------------------------------------
    IF( Vals(1) == NoValue ) RETURN

    k = node
    IF( Var % TYPE == Variable_on_nodes_on_elements ) THEN
      IF( .NOT. ALLOCATED( OneDGIndex ) ) CALL CreateOneDGIndex( NewMesh, OneDGIndex, NewMaskPerm )
      k = OneDGIndex(node)
      IF( k <= 0 ) RETURN
    END IF
    IF( ASSOCIATED( Var % Perm ) ) k = Var % Perm(k)
    IF( k <= 0 ) RETURN

    Var % Values(k) = Vals(1)
    IF( ASSOCIATED( Var % PrevValues ) ) THEN
      DO level=1,MIN( SIZE(Vals)-1, SIZE(Var % PrevValues,2) )
        IF( Vals(level+1) /= NoValue ) Var % PrevValues(k,level) = Vals(level+1)
      END DO
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE SetNodeValues
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Create a representative dg index to be used for interpolation.
!> This is cheating since it does not work in general. It does work
!> for the reduced basis DG. Even there it works only at intersections
!> if there is an additional mask that is used to pick the correct element.
!> For generic cases we would need a table to all DG indexes.
!------------------------------------------------------------------------------
  SUBROUTINE CreateOneDGIndex( NewMesh, OneDGIndex, NewMaskPerm )
    TYPE(Mesh_t) :: NewMesh
    INTEGER, ALLOCATABLE :: OneDGIndex(:)
    INTEGER, OPTIONAL, POINTER :: NewMaskPerm(:)
    INTEGER :: i,j,k,t,n
    TYPE(Element_t), POINTER :: Element,Parent
    INTEGER, TARGET :: TmpIndexes(27)
    INTEGER, POINTER :: pIndexes(:)

    CALL Info(Caller,'Creating representative DG reindexing table!',Level=12)

    ALLOCATE(OneDGIndex(NewMesh % NumberOfNodes))
    OneDGIndex = 0

    DO t=1,NewMesh % NumberOfBulkElements + NewMesh % NumberOfBoundaryElements
      Element => NewMesh % Elements(t)

      ! This might take away all bulk elements so we need to be able to deal with
      ! boundary elements as well.
      IF( PRESENT( NewMaskPerm ) ) THEN
        IF( ANY( NewMaskPerm(Element % NodeIndexes) == 0 ) ) CYCLE
      END IF

      n = Element % Type % NumberOfNodes
      IF( ASSOCIATED( Element % DGIndexes ) ) THEN
        pIndexes => Element % DGIndexes
      ELSE IF( ASSOCIATED( Element % BoundaryInfo) ) THEN
        pIndexes => TmpIndexes
        pIndexes(1:n) = 0
        DO k=1,2
          IF(k==1) THEN
            Parent => Element % BoundaryInfo % Left
          ELSE
            Parent => Element % BoundaryInfo % Right
          END IF
          IF(.NOT. ASSOCIATED(Parent)) CYCLE
          DO i=1,n
            IF(pIndexes(i) > 0 ) CYCLE
            DO j=1,Parent % TYPE % NumberOfNodes
              IF(Element % NodeIndexes(i) == Parent % NodeIndexes(j) ) THEN
                pIndexes(i) = Parent % DGIndexes(j)
                EXIT
              END IF
            END DO
          END DO
        END DO
      ELSE
        CYCLE
      END IF

      DO i=1,n
        j = Element % NodeIndexes(i)
        IF( OneDGIndex(j) > 0) CYCLE
        OneDGIndex(j) = pIndexes(i)
      END DO
    END DO

  END SUBROUTINE CreateOneDGIndex
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Find the nodes of the new mesh in the own partition of the old mesh, and
!> interpolate the fields there.
!------------------------------------------------------------------------------
  SUBROUTINE InterpolateOwnNodes( Search, NewMesh, Fields, Hits, NewMaskPerm )
!------------------------------------------------------------------------------
    TYPE(MeshSearch_t) :: Search
    TYPE(Mesh_t) :: NewMesh
    TYPE(InterpField_t) :: Fields(:)
    TYPE(PointHit_t), ALLOCATABLE :: Hits(:)       !< Where the nodes were found
    INTEGER, OPTIONAL, POINTER :: NewMaskPerm(:)   !< If given, skip the nodes where this is zero
!------------------------------------------------------------------------------
    INTEGER, ALLOCATABLE :: OneDGIndex(:)
    REAL(KIND=dp), ALLOCATABLE :: Vals(:)
    INTEGER :: i, j, n, NotFound
!------------------------------------------------------------------------------
    ALLOCATE( Hits(NewMesh % NumberOfNodes) )
    IF( Search % Mesh % NumberOfNodes == 0 ) RETURN

    n = 1
    DO j=1,SIZE(Fields)
      n = MAX( n, NumberOfLevels( Fields(j) % Old ) )
    END DO
    ALLOCATE( Vals(n) )

    NotFound = 0
    DO i=1,NewMesh % NumberOfNodes
      IF( PRESENT( NewMaskPerm ) ) THEN
        IF( NewMaskPerm(i) == 0 ) CYCLE
      END IF

      Hits(i) = FindElement( Search, NewMesh % Nodes % x(i), NewMesh % Nodes % y(i), &
          NewMesh % Nodes % z(i) )

      IF( .NOT. ASSOCIATED( Hits(i) % Element ) ) THEN
        NotFound = NotFound + 1
        IF( ParEnv % PEs == 1 .AND. InfoActive(30) ) THEN
          WRITE( Message,'(A,I0,A,3ES10.2,A)' ) 'Point ',i,' at ',NewMesh % Nodes % x(i), &
              NewMesh % Nodes % y(i), NewMesh % Nodes % z(i),' not found!'
          CALL Info( Caller, Message, Level=30 )
        END IF
        CYCLE
      END IF

      DO j=1,SIZE(Fields)
        IF( .NOT. ASSOCIATED( Fields(j) % New ) ) CYCLE
        n = NumberOfLevels( Fields(j) % Old )
        CALL EvaluateField( Search, Hits(i), Fields(j) % Old, Vals(1:n) )
        CALL SetNodeValues( Fields(j) % New, NewMesh, i, Vals(1:n), OneDGIndex, NewMaskPerm )
      END DO
    END DO

    IF( ParEnv % PEs == 1 ) CALL ReportSerial()

  CONTAINS

    SUBROUTINE ReportSerial()
      LOGICAL :: Found

      IF( Search % TreeFails > 0 ) THEN
        CALL Info( Caller,'Number of points not found in quadtree: '//I2S(Search % TreeFails) )
        IF( NotFound == 0 ) CALL Info( Caller,'All nodes still found by N^2 dummy search!' )
      END IF

      IF( NotFound == 0 ) THEN
        CALL Info( Caller,'Found all nodes in the target mesh',Level=6 )
      ELSE
        CALL Warn( Caller,'Points not found: '//I2S(NotFound)//' (found '&
            //I2S(NewMesh % NumberOfNodes - NotFound)//')' )
        IF( ListGetLogical( CurrentModel % Simulation,'Interpolation Abort Not Found',Found ) ) THEN
          CALL Fatal( Caller,'Can not continue with incomplete interpolation!' )
        END IF
      END IF
    END SUBROUTINE ReportSerial
!------------------------------------------------------------------------------
  END SUBROUTINE InterpolateOwnNodes
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Ask the other partitions for the nodes that were not found in the own one.
!>
!> The search accepts also points somewhat outside the elements. Such a point may
!> really be in some other partition, so those are asked for too, and the values are
!> taken from the partition with the closest element. The lowest partition wins a draw.
!> So all copies of a shared node get the same value.
!>
!> This must be called by all active partitions.
!------------------------------------------------------------------------------
  SUBROUTINE InterpolateFromOthers( Search, NewMesh, Fields, Hits, Found )
!------------------------------------------------------------------------------
    TYPE(MeshSearch_t) :: Search
    TYPE(Mesh_t) :: NewMesh
    TYPE(InterpField_t) :: Fields(:)
    TYPE(PointHit_t) :: Hits(:)   !< Where the nodes were found in the own partition
    LOGICAL :: Found(:)           !< Was the node found, updated here
!------------------------------------------------------------------------------
    ! The points asked from, or by, one partition
    TYPE Request_t
      INTEGER :: n = 0
      INTEGER, ALLOCATABLE :: Nodes(:)         ! their node indexes in the asking partition
      REAL(KIND=dp), ALLOCATABLE :: Coord(:,:)
    END TYPE Request_t

    TYPE(Request_t), ALLOCATABLE :: Asked(:), Received(:)
    INTEGER, ALLOCATABLE :: Others(:), BestProc(:), OneDGIndex(:), Levels(:)
    REAL(KIND=dp), ALLOCATABLE :: Dist(:), BB(:,:)
    REAL(KIND=dp) :: myBB(6), nmax
    LOGICAL, ALLOCATABLE :: Missing(:)
    LOGICAL :: SetActive
    INTEGER :: i, nvals, ierr, status(MPI_STATUS_SIZE)

    INTEGER, PARAMETER :: TagBox=999, TagCount=1001, TagCoord=1002, &
        TagHits=2001, TagIndex=2002, TagVals=2003
!------------------------------------------------------------------------------
    IF( InfoActive(20) ) THEN
      i = COUNT( .NOT. Found )
      IF( i>0 ) CALL Info( Caller,'Number of unfound nodes in own partition: '//I2S(i) )
    END IF

    ! If the old mesh is the same everywhere the others don't know any better
    ALLOCATE( Dist(SIZE(Hits)), Missing(SIZE(Hits)) )
    Dist = Hits % Dist
    IF( Search % Mesh % SingleMesh ) THEN
      Missing = .NOT. Found
    ELSE
      Missing = Dist > ExactHit
    END IF

    SetActive = .NOT. ASSOCIATED( ParEnv % Active )
    IF( SetActive ) THEN
      ALLOCATE( ParEnv % Active(ParEnv % PEs) )
      ParEnv % Active = .TRUE.
    END IF

    nmax = COUNT( Missing )
    CALL SParActiveSUM( nmax,2 )

    IF( nmax > 0 ) THEN
      IF( Search % Mesh % SingleMesh ) THEN
        CALL Warn( Caller,'Could not find all dofs in single mesh: '//I2S(NINT(nmax)) )
      ELSE
        CALL AskAndAnswer()
      END IF
    END IF

    IF( SetActive ) THEN
      DEALLOCATE( ParEnv % Active )
      ParEnv % Active => NULL()
    END IF

  CONTAINS

    SUBROUTINE AskAndAnswer()
      Others = PACK( [(i,i=0,ParEnv % PEs-1)], ParEnv % Active .AND. &
          [(i /= ParEnv % MyPE,i=0,ParEnv % PEs-1)] )
      ALLOCATE( Asked(SIZE(Others)), Received(SIZE(Others)), BB(6,SIZE(Others)) )
      ALLOCATE( BestProc(SIZE(Hits)) )
      BestProc = ParEnv % MyPE

      ! Values for each point: distance from the element and then the fields. The
      ! partitions must agree on the size also if the field is missing from some of them.
      ALLOCATE( Levels(SIZE(Fields)) )
      DO i=1,SIZE(Fields)
        Levels(i) = NumberOfLevels( Fields(i) % Old )
        CALL SParActiveSUMInt( Levels(i),2 )
      END DO
      nvals = 1 + SUM( Levels )

      ! The boxes tell which partitions are worth asking for a point. The box of
      ! an empty partition has no points.
      myBB = HUGE( myBB )
      IF( Search % Mesh % NumberOfNodes > 0 ) myBB = MeshBoundingBox( Search % Mesh )
      DO i=1,SIZE(Others)
        CALL ElmerBsend( myBB, 6, MPI_DOUBLE_PRECISION, Others(i), TagBox, ELMER_COMM_WORLD, ierr )
      END DO
      DO i=1,SIZE(Others)
        CALL MPI_RECV( BB(:,i), 6, MPI_DOUBLE_PRECISION, Others(i), TagBox, ELMER_COMM_WORLD, status, ierr )
      END DO

      DO i=1,SIZE(Others)
        CALL SendPoints( Asked(i), Others(i), BB(:,i) )
      END DO
      DO i=1,SIZE(Others)
        CALL ReceivePoints( Received(i), Others(i) )
      END DO
      DO i=1,SIZE(Others)
        CALL SendValues( Received(i), Others(i) )
      END DO
      DO i=1,SIZE(Others)
        CALL ReceiveValues( Asked(i), Others(i) )
      END DO

      CALL MPI_BARRIER( ParEnv % ActiveComm, ierr )

      i = COUNT( .NOT. Found )
      IF( i>0 ) CALL Info( Caller,'Number of unfound nodes in all partitions: '//I2S(i),Level=6 )
    END SUBROUTINE AskAndAnswer


    ! Send the missing points that may be in partition "proc".
    SUBROUTINE SendPoints( Req, proc, Box )
      TYPE(Request_t) :: Req
      INTEGER :: proc, i, j
      REAL(KIND=dp) :: Box(6)
      LOGICAL, ALLOCATABLE :: Ask(:)

      ALLOCATE( Ask(SIZE(Missing)) )
      DO i=1,SIZE(Missing)
        Ask(i) = Missing(i)
        IF( Ask(i) ) Ask(i) = InBox( Box, MapPoint( Search, NewMesh % Nodes % x(i), &
            NewMesh % Nodes % y(i), NewMesh % Nodes % z(i) ) )
      END DO

      Req % n = COUNT( Ask )
      CALL ElmerBsend( Req % n, 1, MPI_INTEGER, proc, TagCount, ELMER_COMM_WORLD, ierr )
      IF( Req % n == 0 ) RETURN

      Req % Nodes = PACK( [(i,i=1,SIZE(Ask))], Ask )
      ALLOCATE( Req % Coord(3,Req % n) )
      DO i=1,Req % n
        j = Req % Nodes(i)
        Req % Coord(:,i) = [ NewMesh % Nodes % x(j), NewMesh % Nodes % y(j), NewMesh % Nodes % z(j) ]
      END DO
      CALL ElmerBsend( Req % Coord, 3*Req % n, MPI_DOUBLE_PRECISION, proc, TagCoord, ELMER_COMM_WORLD, ierr )
      DEALLOCATE( Req % Coord )
    END SUBROUTINE SendPoints


    FUNCTION InBox( Box, Point ) RESULT( Inside )
      REAL(KIND=dp) :: Box(6), Point(3)
      LOGICAL :: Inside
      INTEGER :: c

      Inside = .TRUE.
      DO c=1,3
        IF( c == Search % PassiveCoordinate ) CYCLE
        IF( Point(c) < Box(c) .OR. Point(c) > Box(c+3) ) Inside = .FALSE.
      END DO
    END FUNCTION InBox


    SUBROUTINE ReceivePoints( Req, proc )
      TYPE(Request_t) :: Req
      INTEGER :: proc

      CALL MPI_RECV( Req % n, 1, MPI_INTEGER, proc, TagCount, ELMER_COMM_WORLD, status, ierr )
      IF( Req % n == 0 ) RETURN
      ALLOCATE( Req % Coord(3,Req % n) )
      CALL MPI_RECV( Req % Coord, 3*Req % n, MPI_DOUBLE_PRECISION, proc, TagCoord, &
          ELMER_COMM_WORLD, status, ierr )
    END SUBROUTINE ReceivePoints


    ! Look for the points of partition "proc" here, and send the values back.
    SUBROUTINE SendValues( Req, proc )
      TYPE(Request_t) :: Req
      INTEGER :: proc
      TYPE(PointHit_t) :: Hit
      REAL(KIND=dp), ALLOCATABLE :: Vals(:,:)
      INTEGER, ALLOCATABLE :: Ind(:)
      INTEGER :: i, j, k, n, nfound

      ALLOCATE( Vals(nvals,Req % n), Ind(Req % n) )
      nfound = 0
      IF( Search % Mesh % NumberOfNodes > 0 ) THEN
        DO i=1,Req % n
          Hit = FindElement( Search, Req % Coord(1,i), Req % Coord(2,i), Req % Coord(3,i) )
          IF( .NOT. ASSOCIATED( Hit % Element ) ) CYCLE

          nfound = nfound + 1
          Ind(nfound) = i
          Vals(1,nfound) = Hit % Dist
          k = 1
          DO j=1,SIZE(Fields)
            n = Levels(j)
            CALL EvaluateField( Search, Hit, Fields(j) % Old, Vals(k+1:k+n,nfound) )
            k = k + n
          END DO
        END DO
      END IF

      CALL ElmerBsend( nfound, 1, MPI_INTEGER, proc, TagHits, ELMER_COMM_WORLD, ierr )
      IF( nfound == 0 ) RETURN
      CALL ElmerBsend( Ind, nfound, MPI_INTEGER, proc, TagIndex, ELMER_COMM_WORLD, ierr )
      CALL ElmerBsend( Vals, nvals*nfound, MPI_DOUBLE_PRECISION, proc, TagVals, ELMER_COMM_WORLD, ierr )
    END SUBROUTINE SendValues


    ! Receive the values from partition "proc", and use them if they are the best so far.
    SUBROUTINE ReceiveValues( Req, proc )
      TYPE(Request_t) :: Req
      INTEGER :: proc
      REAL(KIND=dp), ALLOCATABLE :: Vals(:,:)
      INTEGER, ALLOCATABLE :: Ind(:)
      INTEGER :: i, j, k, n, node, nfound

      CALL MPI_RECV( nfound, 1, MPI_INTEGER, proc, TagHits, ELMER_COMM_WORLD, status, ierr )
      IF( nfound == 0 ) RETURN
      ALLOCATE( Vals(nvals,nfound), Ind(nfound) )
      CALL MPI_RECV( Ind, nfound, MPI_INTEGER, proc, TagIndex, ELMER_COMM_WORLD, status, ierr )
      CALL MPI_RECV( Vals, nvals*nfound, MPI_DOUBLE_PRECISION, proc, TagVals, &
          ELMER_COMM_WORLD, status, ierr )

      DO i=1,nfound
        node = Req % Nodes(Ind(i))
        Found(node) = .TRUE.

        IF( Vals(1,i) > Dist(node) ) CYCLE
        IF( Vals(1,i) == Dist(node) .AND. proc > BestProc(node) ) CYCLE
        Dist(node) = Vals(1,i)
        BestProc(node) = proc

        k = 1
        DO j=1,SIZE(Fields)
          n = Levels(j)
          IF( ASSOCIATED( Fields(j) % New ) ) &
              CALL SetNodeValues( Fields(j) % New, NewMesh, node, Vals(k+1:k+n,i), OneDGIndex )
          k = k + n
        END DO
      END DO
    END SUBROUTINE ReceiveValues
!------------------------------------------------------------------------------
  END SUBROUTINE InterpolateFromOthers
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Look for an existing projector from the old mesh to the new one. It can be used
!> only if it was created for the same type of basis functions.
!------------------------------------------------------------------------------
  FUNCTION FindProjector( OldMesh, NewMesh ) RESULT( Projector )
!------------------------------------------------------------------------------
    TYPE(Mesh_t), TARGET :: OldMesh
    TYPE(Mesh_t) :: NewMesh
    TYPE(Projector_t), POINTER :: Projector
!------------------------------------------------------------------------------
    LOGICAL :: EdgeBasis, PiolaT
!------------------------------------------------------------------------------
    CALL GetBasisType( EdgeBasis, PiolaT )

    Projector => NewMesh % Projector
    DO WHILE( ASSOCIATED( Projector ) )
      IF( ASSOCIATED( Projector % Mesh, OldMesh ) .AND. &
          ( Projector % EdgeBasis .EQV. EdgeBasis ) .AND. &
          ( Projector % PiolaT .EQV. PiolaT ) ) THEN
        CALL Info( Caller,'Applying existing projector in interpolation',Level=12 )
        RETURN
      END IF
      Projector => Projector % Next
    END DO
!------------------------------------------------------------------------------
  END FUNCTION FindProjector
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Create a projector matrix from the elements where the nodes of the new mesh were
!> found, and add it to the projectors of the new mesh.
!>
!> Each row has the nodal basis functions at the point. For edge elements these are
!> followed by the three components of each edge basis function, which have the dof
!> index with a minus sign.
!------------------------------------------------------------------------------
  FUNCTION CreateProjector( Search, NewMesh, Hits, KeepUnfound ) RESULT( Projector )
!------------------------------------------------------------------------------
    TYPE(MeshSearch_t) :: Search
    TYPE(Mesh_t) :: NewMesh
    TYPE(PointHit_t) :: Hits(:)
    LOGICAL :: KeepUnfound        !< Have an empty row for the nodes not found?
    TYPE(Projector_t), POINTER :: Projector
!------------------------------------------------------------------------------
    TYPE(Matrix_t), POINTER :: A
    TYPE(Element_t), POINTER :: Element
    INTEGER, ALLOCATABLE :: RowHit(:)
    INTEGER, POINTER :: Indexes(:)
    INTEGER, TARGET :: IndexStore(256)
    INTEGER :: i, k, n, np, nrow
!------------------------------------------------------------------------------
    ! The hit for each row
    n = SIZE(Hits)
    IF( KeepUnfound ) THEN
      RowHit = [(i,i=1,n)]
    ELSE
      RowHit = PACK( [(i,i=1,n)], [(ASSOCIATED(Hits(i) % Element),i=1,n)] )
    END IF
    n = SIZE(RowHit)

    A => AllocateMatrix()
    A % NumberOfRows = n

    ! Row sizes first, then the values
    ALLOCATE( A % Rows(n+1) )
    A % Rows(1) = 1
    DO i=1,n
      nrow = 0
      Element => ProjectorElement( Hits(RowHit(i)) )
      IF( ASSOCIATED( Element ) ) THEN
        CALL ProjectorDofs( Element, k, np )
        nrow = k
        IF( Search % EdgeBasis ) nrow = np + 3*(k-np)
      END IF
      A % Rows(i+1) = A % Rows(i) + nrow
    END DO

    ALLOCATE( A % Cols(A % Rows(n+1)-1), A % Values(A % Rows(n+1)-1) )
    DO i=1,n
      Element => ProjectorElement( Hits(RowHit(i)) )
      IF( ASSOCIATED( Element ) ) CALL FillRow( Element, Hits(RowHit(i)) % uvw, A % Rows(i) )
    END DO

    ALLOCATE( Projector )
    Projector % Matrix => A
    Projector % Mesh => Search % Mesh
    Projector % EdgeBasis = Search % EdgeBasis
    Projector % PiolaT = Search % PiolaT
    Projector % Next => NewMesh % Projector
    NewMesh % Projector => Projector

    ! Store also the transpose of the projector
    Projector % TMatrix => NULL()
    IF( .NOT. Search % EdgeBasis .AND. SIZE(A % Cols) > 0 ) THEN
      Projector % TMatrix => ProjectorTranspose( A, Search % Mesh % NumberOfNodes )
    END IF

  CONTAINS

    ! For edge elements use the face of the parent mesh that has the edge dofs.
    FUNCTION ProjectorElement( Hit ) RESULT( Element )
      TYPE(PointHit_t) :: Hit
      TYPE(Element_t), POINTER :: Element

      Element => Hit % Element
      IF( .NOT. ASSOCIATED( Element ) .OR. .NOT. Search % EdgeBasis ) RETURN
      IF( ASSOCIATED( Search % Mesh % Parent ) ) &
          Element => Search % Mesh % Parent % Faces(Element % ElementIndex)
    END FUNCTION ProjectorElement


    ! The number of all dofs "k" and nodal dofs "np", and the dofs to "Indexes".
    SUBROUTINE ProjectorDofs( Element, k, np )
      TYPE(Element_t), POINTER :: Element
      INTEGER :: k, np

      Indexes => IndexStore
      np = GetElementNOFNodes( Element )
      IF( Search % EdgeBasis ) THEN
        k = GetElementDOFs( Indexes, Element, NotDG=.TRUE. )
        ! There are no nodal dofs in the solver
        IF( ANY( Indexes(1:np) > Element % NodeIndexes(1:np) ) ) np = 0
      ELSE
        ! Here GetElementDOFs would give warnings as the active solver may not have
        ! a mesh, so just assume Lagrange interpolation.
        k = np
        Indexes(1:k) = Element % NodeIndexes(1:k)
      END IF
    END SUBROUTINE ProjectorDofs


    SUBROUTINE FillRow( Element, uvw, First )
      TYPE(Element_t), POINTER :: Element
      REAL(KIND=dp) :: uvw(3)
      INTEGER :: First

      TYPE(Nodes_t), SAVE :: Nodes
      REAL(KIND=dp), ALLOCATABLE :: Basis(:), dBasisdx(:,:), WBasis(:,:), RotWBasis(:,:)
      REAL(KIND=dp) :: detJ
      LOGICAL :: stat
      INTEGER :: j, k, m, np

      CALL ProjectorDofs( Element, k, np )

      m = MAX( k, Element % TYPE % NumberOfNodes )
      ALLOCATE( Basis(m) )

      IF( Search % EdgeBasis ) THEN
        ALLOCATE( dBasisdx(m,3), WBasis(m,3), RotWBasis(m,3) )
        CALL GetElementNodes( Nodes, Element )
        IF( Search % PiolaT ) THEN
          stat = ElementInfo( Element, Nodes, uvw(1), uvw(2), uvw(3), detJ, Basis, EdgeBasis=WBasis )
        ELSE
          stat = ElementInfo( Element, Nodes, uvw(1), uvw(2), uvw(3), detJ, Basis, dBasisdx )
          CALL GetEdgeBasis( Element, WBasis, RotWBasis, Basis, dBasisdx )
        END IF
      ELSE
        CALL GetElementNodes( Nodes, Element, UMesh=Search % Mesh )
        stat = ElementInfo( Element, Nodes, uvw(1), uvw(2), uvw(3), detJ, Basis )
      END IF

      ! Always normalize the weights to one!
      IF( np > 0 ) THEN
        A % Cols(First:First+np-1) = Indexes(1:np)
        A % Values(First:First+np-1) = Basis(1:np) / SUM( Basis(1:np) )
      END IF

      ! The edge dofs, if any
      m = First + np
      DO j=np+1,k
        A % Cols(m:m+2) = -Indexes(j)
        A % Values(m:m+2) = WBasis(j-np,1:3)
        m = m + 3
      END DO
    END SUBROUTINE FillRow
!------------------------------------------------------------------------------
  END FUNCTION CreateProjector
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  FUNCTION ProjectorTranspose( A, MinRows ) RESULT( B )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A
    INTEGER :: MinRows   !< The least number of rows, there may be more if "A" has larger indexes
    TYPE(Matrix_t), POINTER :: B
!------------------------------------------------------------------------------
    INTEGER, ALLOCATABLE :: RowPos(:)
    INTEGER :: i, j, k, n
!------------------------------------------------------------------------------
    n = MAX( MinRows, MAXVAL( A % Cols ) )

    B => AllocateMatrix()
    B % NumberOfRows = n
    ALLOCATE( B % Rows(n+1), B % Cols(SIZE(A % Cols)), B % Values(SIZE(A % Cols)), RowPos(n) )

    RowPos = 0
    DO j=1,SIZE(A % Cols)
      RowPos(A % Cols(j)) = RowPos(A % Cols(j)) + 1
    END DO

    B % Rows(1) = 1
    DO i=1,n
      B % Rows(i+1) = B % Rows(i) + RowPos(i)
    END DO

    RowPos = B % Rows(1:n)
    DO i=1,A % NumberOfRows
      DO j=A % Rows(i),A % Rows(i+1)-1
        k = A % Cols(j)
        B % Cols(RowPos(k)) = i
        B % Values(RowPos(k)) = A % Values(j)
        RowPos(k) = RowPos(k) + 1
      END DO
    END DO
!------------------------------------------------------------------------------
  END FUNCTION ProjectorTranspose
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Interpolate the fields using a projector.
!------------------------------------------------------------------------------
  SUBROUTINE ApplyProjector( Projector, Fields )
!------------------------------------------------------------------------------
    TYPE(Projector_t) :: Projector
    TYPE(InterpField_t) :: Fields(:)
!------------------------------------------------------------------------------
    TYPE(Variable_t), POINTER :: Old, New
    INTEGER :: i, j
!------------------------------------------------------------------------------
    DO i=1,SIZE(Fields)
      Old => Fields(i) % Old
      New => Fields(i) % New
      IF( .NOT. ASSOCIATED( New ) ) CYCLE

      CALL CRS_ApplyProjector( Projector % Matrix, Old % Values, Old % Perm, New % Values, New % Perm )

      IF( ASSOCIATED( Old % PrevValues ) .AND. ASSOCIATED( New % PrevValues ) ) THEN
        DO j=1,MIN( SIZE(Old % PrevValues,2), SIZE(New % PrevValues,2) )
          CALL CRS_ApplyProjector( Projector % Matrix, Old % PrevValues(:,j), Old % Perm, &
              New % PrevValues(:,j), New % Perm )
        END DO
      END IF
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE ApplyProjector
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
END MODULE MeshInterpolation
!------------------------------------------------------------------------------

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

! The routines here are called from the outside for mapping fields between meshes. They are
! external procedures, not in a module, since some of the callers (e.g. Lists.F90) are below
! DefUtils in the module hierarchy. The callers get the interfaces from the module
! MeshInterpolationInterface. There are also copies of the interfaces in other codes,
! so don't change the arguments. The actual work is done in the module MeshInterpolation.

!------------------------------------------------------------------------------
!> Map results from mesh to mesh. The from-mesh is stored in an octree from
!> which it is relatively fast to find the to-nodes. When the node is found
!> interpolation is performed. Optionally there may be an existing projector
!> that speeds up the interpolation.
!>
!> In parallel the nodes that are not in the own partition of the old mesh are
!> looked for in the other ones. There are no projectors in parallel.
!------------------------------------------------------------------------------
SUBROUTINE InterpolateMeshToMesh( OldMesh, NewMesh, OldVariables, &
    NewVariables, UseQuadrantTree, Projector, MaskName, UnfoundNodes )
!------------------------------------------------------------------------------
  USE DefUtils
  USE MeshInterpolation
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Mesh_t), TARGET  :: OldMesh, NewMesh
  TYPE(Variable_t), POINTER, OPTIONAL :: OldVariables   !< The fields to be interpolated
  TYPE(Variable_t), POINTER, OPTIONAL :: NewVariables   !< Not used, the fields of "NewMesh" are set
  LOGICAL, OPTIONAL :: UseQuadrantTree                  !< Use the octree in the search? Default is true.
  TYPE(Projector_t), POINTER, OPTIONAL :: Projector     !< If present, use and create projectors
  CHARACTER(LEN=*),OPTIONAL :: MaskName                 !< Use only elements that have this in their body force
  LOGICAL, POINTER, OPTIONAL :: UnfoundNodes(:)         !< Allocated here, true for nodes that were not found
!------------------------------------------------------------------------------
  INTERFACE
    SUBROUTINE InterpolateMeshToMeshQ( OldMesh, NewMesh, OldVariables, NewVariables, &
        UseQuadrantTree, Projector, MaskName, FoundNodes, NewMaskPerm, KeepUnfoundNodes )
      USE Types
      TYPE(Variable_t), POINTER, OPTIONAL :: OldVariables, NewVariables
      TYPE(Mesh_t), TARGET  :: OldMesh, NewMesh
      LOGICAL, OPTIONAL :: UseQuadrantTree,FoundNodes(:)
      CHARACTER(LEN=*),OPTIONAL :: MaskName
      TYPE(Projector_t), POINTER, OPTIONAL :: Projector
      INTEGER, OPTIONAL, POINTER :: NewMaskPerm(:)
      LOGICAL, OPTIONAL :: KeepUnfoundNodes
    END SUBROUTINE InterpolateMeshToMeshQ
  END INTERFACE
!------------------------------------------------------------------------------
  TYPE(MeshSearch_t) :: Search
  TYPE(InterpField_t), ALLOCATABLE :: Fields(:)
  TYPE(PointHit_t), ALLOCATABLE :: Hits(:)
  LOGICAL, ALLOCATABLE :: Found(:)
  INTEGER :: i, n
!------------------------------------------------------------------------------
  ALLOCATE( Found(NewMesh % NumberOfNodes) )
  Found = .FALSE.

  IF( ParEnv % PEs <= 1 ) THEN
    CALL InterpolateMeshToMeshQ( OldMesh, NewMesh, OldVariables, &
        NewVariables, UseQuadrantTree, Projector, MaskName, Found )

    IF( InfoActive(20) ) THEN
      n = COUNT( .NOT. Found )
      IF( n>0 ) CALL Info('InterpolateMeshToMesh','Number of unfound nodes in serial: '//I2S(n))
    END IF
  ELSE
    IF( PRESENT( Projector ) ) Projector => NULL()

    CALL CollectFields( OldVariables, NewMesh, Fields )
    CALL BeginSearch( Search, OldMesh, UseQuadrantTree, MaskName )
    CALL InterpolateOwnNodes( Search, NewMesh, Fields, Hits )
    DO i=1,SIZE(Hits)
      Found(i) = ASSOCIATED( Hits(i) % Element )
    END DO
    CALL InterpolateFromOthers( Search, NewMesh, Fields, Hits, Found )
    CALL EndSearch( Search )
  END IF

  IF( PRESENT( UnfoundNodes ) ) THEN
    IF( ASSOCIATED( UnfoundNodes ) ) DEALLOCATE( UnfoundNodes )
    ALLOCATE( UnfoundNodes(NewMesh % NumberOfNodes) )
    UnfoundNodes = .NOT. Found
  END IF
!------------------------------------------------------------------------------
END SUBROUTINE InterpolateMeshToMesh
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Interpolate within the own partition only. This is also the way to get
!> just the projector: then there are no "OldVariables".
!------------------------------------------------------------------------------
SUBROUTINE InterpolateMeshToMeshQ( OldMesh, NewMesh, OldVariables, NewVariables, &
    UseQuadrantTree, Projector, MaskName, FoundNodes, NewMaskPerm, KeepUnfoundNodes )
!------------------------------------------------------------------------------
  USE DefUtils
  USE MeshInterpolation
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Mesh_t), TARGET  :: OldMesh, NewMesh
  TYPE(Variable_t), POINTER, OPTIONAL :: OldVariables   !< The fields to be interpolated
  TYPE(Variable_t), POINTER, OPTIONAL :: NewVariables   !< Not used, the fields of "NewMesh" are set
  LOGICAL, OPTIONAL :: UseQuadrantTree                  !< Use the octree in the search? Default is true.
  TYPE(Projector_t), POINTER, OPTIONAL :: Projector     !< If present, use the existing projector or create one
  CHARACTER(LEN=*),OPTIONAL :: MaskName                 !< Use only elements that have this in their body force
  LOGICAL, OPTIONAL :: FoundNodes(:)                    !< Set to true for the nodes that were found
  INTEGER, OPTIONAL, POINTER :: NewMaskPerm(:)          !< Skip the nodes of the new mesh where this is zero
  LOGICAL, OPTIONAL :: KeepUnfoundNodes                 !< Have a row in the projector for unfound nodes? Default is true.
!------------------------------------------------------------------------------
  TYPE(MeshSearch_t) :: Search
  TYPE(InterpField_t), ALLOCATABLE :: Fields(:), NoFields(:)
  TYPE(PointHit_t), ALLOCATABLE :: Hits(:)
  LOGICAL :: KeepUnfound
  INTEGER :: i
!------------------------------------------------------------------------------
  IF( PRESENT( Projector ) ) Projector => NULL()
  IF( OldMesh % NumberOfNodes == 0 ) RETURN

  CALL CollectFields( OldVariables, NewMesh, Fields )

  IF( PRESENT( Projector ) ) THEN
    Projector => FindProjector( OldMesh, NewMesh )
    IF( ASSOCIATED( Projector ) ) THEN
      CALL ApplyProjector( Projector, Fields )
      RETURN
    END IF
  END IF

  CALL BeginSearch( Search, OldMesh, UseQuadrantTree, MaskName )

  IF( PRESENT( Projector ) ) THEN
    ALLOCATE( NoFields(0) )
    CALL InterpolateOwnNodes( Search, NewMesh, NoFields, Hits, NewMaskPerm )

    KeepUnfound = .TRUE.
    IF( PRESENT( KeepUnfoundNodes ) ) KeepUnfound = KeepUnfoundNodes
    Projector => CreateProjector( Search, NewMesh, Hits, KeepUnfound )
    CALL ApplyProjector( Projector, Fields )
  ELSE
    CALL InterpolateOwnNodes( Search, NewMesh, Fields, Hits, NewMaskPerm )
  END IF

  IF( PRESENT( FoundNodes ) ) THEN
    DO i=1,SIZE(Hits)
      IF( ASSOCIATED( Hits(i) % Element ) ) FoundNodes(i) = .TRUE.
    END DO
  END IF

  CALL EndSearch( Search )
!------------------------------------------------------------------------------
END SUBROUTINE InterpolateMeshToMeshQ
!------------------------------------------------------------------------------

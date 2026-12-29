!------------------------------------------------------------------------------
!> The explicit interfaces to the mesh to mesh interpolation routines, which are
!> external procedures: some of the callers, like Lists.F90, sit below them in
!> the module hierarchy and hence cannot USE a module that hosts them. See also
!> the module IpFieldInterface.
!>
!> USE this within the procedure that makes the call, not for a whole module.
!> Otherwise the names would pass on to codes that have their own copies of the
!> interfaces, and those codes would no longer compile.
!------------------------------------------------------------------------------
MODULE MeshInterpolationInterface

  USE Types

  IMPLICIT NONE

  ! Pass on only the interfaces
  PRIVATE
  PUBLIC :: InterpolateMeshToMesh, InterpolateMeshToMeshQ, WeightedProjector

  INTERFACE
    ! Also in parallel. In InterpolateMeshToMesh.F90
    SUBROUTINE InterpolateMeshToMesh( OldMesh, NewMesh, OldVariables, &
        NewVariables, UseQuadrantTree, Projector, MaskName, UnfoundNodes )
      USE Types
      IMPLICIT NONE
      TYPE(Mesh_t), TARGET  :: OldMesh, NewMesh
      TYPE(Variable_t), POINTER, OPTIONAL :: OldVariables, NewVariables
      LOGICAL, OPTIONAL :: UseQuadrantTree
      TYPE(Projector_t), POINTER, OPTIONAL :: Projector
      CHARACTER(LEN=*),OPTIONAL :: MaskName
      LOGICAL, POINTER, OPTIONAL :: UnfoundNodes(:)
    END SUBROUTINE InterpolateMeshToMesh

    ! Within the own partition only. In InterpolateMeshToMesh.F90
    SUBROUTINE InterpolateMeshToMeshQ( OldMesh, NewMesh, OldVariables, NewVariables, &
        UseQuadrantTree, Projector, MaskName, FoundNodes, NewMaskPerm, KeepUnfoundNodes )
      USE Types
      IMPLICIT NONE
      TYPE(Mesh_t), TARGET  :: OldMesh, NewMesh
      TYPE(Variable_t), POINTER, OPTIONAL :: OldVariables, NewVariables
      LOGICAL, OPTIONAL :: UseQuadrantTree, FoundNodes(:)
      TYPE(Projector_t), POINTER, OPTIONAL :: Projector
      CHARACTER(LEN=*),OPTIONAL :: MaskName
      INTEGER, OPTIONAL, POINTER :: NewMaskPerm(:)
      LOGICAL, OPTIONAL :: KeepUnfoundNodes
    END SUBROUTINE InterpolateMeshToMeshQ

    ! In WeightedProjector.F90
    FUNCTION WeightedProjector( BMesh2, BMesh1, InvPerm2, InvPerm1, UseQuadrantTree, &
        Repeating, AntiRepeating, PeriodicScale, NodalJump ) RESULT( Projector )
      USE Types
      IMPLICIT NONE
      TYPE(Mesh_t) :: BMesh1, BMesh2
      REAL(KIND=dp) :: PeriodicScale
      INTEGER :: InvPerm1(:), InvPerm2(:)
      LOGICAL :: UseQuadrantTree, Repeating, AntiRepeating
      TYPE(Matrix_t), POINTER :: Projector
      LOGICAL :: NodalJump
    END FUNCTION WeightedProjector
  END INTERFACE

!------------------------------------------------------------------------------
END MODULE MeshInterpolationInterface
!------------------------------------------------------------------------------

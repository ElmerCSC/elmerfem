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
!------------------------------------------------------------------------------
!> Parsing, storage and validation of singular feature lists shared by the
!> solvers that use SingularEdgeBasis. Feature records are V <gid> [nu] and
!> E <gid> <gid> [nu], with per-feature exponents overriding the global
!> Singularity Exponent.
!------------------------------------------------------------------------------
 MODULE SingularFeatures
!------------------------------------------------------------------------------
   USE Types
   USE Messages
   USE Lists
   USE DefUtils
   USE MeshBasics, ONLY : FindMeshEdges
   USE SParIterComm, ONLY : SParFaceNumbering, SParEdgeNumbering
   USE ParallelUtils, ONLY : ParallelReduction
   USE SingularEdgeBasis, ONLY : SB_ParseFeatureLine, SB_RegisterSolver

   IMPLICIT NONE
   PRIVATE

   TYPE :: Feature_t
      INTEGER :: first, last
      REAL(dp) :: nu
      LOGICAL :: explicit
   END TYPE Feature_t

   TYPE :: SingularFeatureSet_t
      INTEGER :: nVert = 0, nEdge = 0
      TYPE(Feature_t), ALLOCATABLE :: vertices(:), edges(:)
   END TYPE SingularFeatureSet_t

   PUBLIC :: SingularFeatureSet_t
   PUBLIC :: SF_Init, SF_Clear
   PUBLIC :: SF_ReadFeatureFile, SF_RegisterFeatures
   PUBLIC :: SF_EnsureMeshTopology, SF_ValidateFeatures

 CONTAINS

!------------------------------------------------------------------------------
!> Reset a feature set to empty.
!------------------------------------------------------------------------------
   SUBROUTINE SF_Init(set)
     TYPE(SingularFeatureSet_t), INTENT(OUT) :: set
     ALLOCATE(set % vertices(8), set % edges(8))
   END SUBROUTINE SF_Init

   !> Release both feature lists and reset their counts.
   SUBROUTINE SF_Clear(set)
     TYPE(SingularFeatureSet_t), INTENT(INOUT) :: set
     set = SingularFeatureSet_t()
   END SUBROUTINE SF_Clear

   !> An explicit exponent wins over the default in either input order.
   SUBROUTINE SF_Append(records, n, item)
     TYPE(Feature_t), ALLOCATABLE, INTENT(INOUT) :: records(:)
     INTEGER, INTENT(INOUT) :: n
     TYPE(Feature_t), INTENT(IN) :: item
     TYPE(Feature_t), ALLOCATABLE :: tmp(:)
     INTEGER :: i

     DO i = 1, n
       IF (records(i) % first /= item % first .OR. records(i) % last /= item % last) CYCLE
       IF (.NOT. item % explicit) RETURN
       IF (records(i) % explicit .AND. ABS(records(i) % nu - item % nu) > 1.0e-12_dp) &
           CALL Fatal('SingularFeatures', 'Duplicate singular feature with conflicting exponents')
       records(i) = item
       RETURN
     END DO
     IF (n == SIZE(records)) THEN
       ALLOCATE(tmp(2*n))
       tmp(1:n) = records
       CALL MOVE_ALLOC(tmp, records)
     END IF
     n = n + 1
     records(n) = item
   END SUBROUTINE SF_Append

   !> Read vertex and edge records with optional exponents.
   SUBROUTINE SF_ReadFeatureFile(fname, defaultNu, set, caller)
     CHARACTER(LEN=*), INTENT(IN) :: fname, caller
     REAL(dp), INTENT(IN) :: defaultNu
     TYPE(SingularFeatureSet_t), INTENT(INOUT) :: set
     INTEGER :: unitNo, ios, k
     CHARACTER(LEN=1024) :: line
     CHARACTER(LEN=1) :: tag
     INTEGER :: g1, g2
     REAL(dp) :: nuVal
     LOGICAL :: hasNu

     OPEN(NEWUNIT=unitNo, FILE=TRIM(fname), STATUS='OLD', ACTION='READ', &
         IOSTAT=ios)
     IF (ios /= 0) CALL Fatal(caller, &
         'Cannot open Singular Features File: '//TRIM(fname))
     DO
       READ(unitNo, '(A)', IOSTAT=ios) line
       IF (ios /= 0) EXIT
       line = ADJUSTL(line)
       IF (LEN_TRIM(line) == 0) CYCLE
       IF (line(1:1) == '#') CYCLE
       k = INDEX(line, '#')
       IF (k > 1) line = line(1:k-1)
       CALL SB_ParseFeatureLine(line, tag, g1, g2, nuVal, hasNu)
       IF (.NOT. hasNu) nuVal = defaultNu
       IF (tag == 'V') THEN
         CALL SF_Append(set % vertices, set % nVert, Feature_t(g1, g1, nuVal, hasNu))
       ELSE
         CALL SF_Append(set % edges, set % nEdge, Feature_t(MIN(g1,g2), MAX(g1,g2), nuVal, hasNu))
       END IF
     END DO
     IF (ios > 0) CALL Fatal(caller, &
         'Error reading Singular Features File: '//TRIM(fname))
     CLOSE(unitNo)
   END SUBROUTINE SF_ReadFeatureFile

!------------------------------------------------------------------------------
!> Register the feature list in SingularEdgeBasis, optionally for a phi-only
!> H1 potential enrichment.
!------------------------------------------------------------------------------
   SUBROUTINE SF_RegisterFeatures(orderS, defaultNu, set, phiOnly, &
       solverId, Mesh, phiCounts, phiActive)
     INTEGER, INTENT(IN) :: orderS
     REAL(dp), INTENT(IN) :: defaultNu
     TYPE(SingularFeatureSet_t), INTENT(IN) :: set
     LOGICAL, INTENT(IN), OPTIONAL :: phiOnly
     INTEGER, INTENT(IN) :: solverId
     TYPE(Mesh_t), POINTER :: Mesh
     LOGICAL, INTENT(IN) :: phiCounts, phiActive

     CALL SB_RegisterSolver(solverId, Mesh, orderS, defaultNu, &
         set % nVert, set % vertices % first, set % nEdge, set % edges % first, &
         set % edges % last, set % vertices % nu, set % edges % nu, &
         phiCounts, phiActive, phiOnly)
   END SUBROUTINE SF_RegisterFeatures

!------------------------------------------------------------------------------
!> Make sure the mesh has face and edge topology for singular DOF placement.
!------------------------------------------------------------------------------
   SUBROUTINE SF_EnsureMeshTopology(Mesh, caller)
     TYPE(Mesh_t), POINTER :: Mesh
     CHARACTER(LEN=*), INTENT(IN) :: caller
     LOGICAL :: hadFaces, hadEdges
     hadFaces = ASSOCIATED(Mesh % Faces)
     hadEdges = ASSOCIATED(Mesh % Edges)
     IF (.NOT. hadFaces .OR. .NOT. hadEdges) THEN
       CALL Info(caller, 'Creating mesh faces and edges for singular basis', &
           Level=7)
       CALL FindMeshEdges(Mesh)
       IF (ParEnv % PEs > 1) THEN
         IF (.NOT. hadFaces) CALL SParFaceNumbering(Mesh, .TRUE.)
         IF (.NOT. hadEdges) CALL SParEdgeNumbering(Mesh, .TRUE.)
       END IF
     END IF
   END SUBROUTINE SF_EnsureMeshTopology

!------------------------------------------------------------------------------
!> Check that every singular vertex and edge matches the mesh with global node
!> tags (as needed on partitioned and renumbered meshes).
!------------------------------------------------------------------------------
   SUBROUTINE SF_ValidateFeatures(Solver, set, caller)
     TYPE(Solver_t) :: Solver
     TYPE(SingularFeatureSet_t), INTENT(IN) :: set
     CHARACTER(LEN=*), INTENT(IN) :: caller
     TYPE(Mesh_t), POINTER :: Mesh
     INTEGER :: i, j
     LOGICAL :: Found

     Mesh => Solver % Mesh
     DO i = 1, set % nVert
       Found = .FALSE.
       DO j = 1, Mesh % NumberOfNodes
         IF (SF_GlobalNodeId(Mesh, j) == set % vertices(i) % first) THEN
           Found = .TRUE.
           EXIT
         END IF
       END DO
       IF (ParEnv % PEs > 1) &
           Found = ParallelReduction(MERGE(1, 0, Found), 2) > 0
       IF (.NOT. Found) CALL Fatal(caller, &
           'Singular feature vertex does not match any mesh node')
     END DO
     DO i = 1, set % nEdge
       Found = SF_FindEdge(Mesh, set % edges(i) % first, set % edges(i) % last) > 0
       IF (ParEnv % PEs > 1) &
           Found = ParallelReduction(MERGE(1, 0, Found), 2) > 0
       IF (.NOT. Found) CALL Fatal(caller, &
           'Singular feature edge does not match any mesh edge')
     END DO
   END SUBROUTINE SF_ValidateFeatures

!------------------------------------------------------------------------------
!> Find a mesh edge index by global endpoint ids. Returns 0 if not found.
!------------------------------------------------------------------------------
   INTEGER FUNCTION SF_FindEdge(Mesh, g1, g2) RESULT(idx)
     TYPE(Mesh_t), POINTER :: Mesh
     INTEGER, INTENT(IN) :: g1, g2
     TYPE(Element_t), POINTER :: Element
     INTEGER :: j, a, b, ga, gb

     idx = 0
     IF (.NOT. ASSOCIATED(Mesh % Edges)) RETURN
     a = MIN(g1, g2)
     b = MAX(g1, g2)
     DO j = 1, Mesh % NumberOfEdges
       Element => Mesh % Edges(j)
       IF (Element % TYPE % ElementCode /= 202) CYCLE
       ga = SF_GlobalNodeId(Mesh, Element % NodeIndexes(1))
       gb = SF_GlobalNodeId(Mesh, Element % NodeIndexes(2))
       IF (MIN(ga, gb) == a .AND. MAX(ga, gb) == b) THEN
         idx = j
         RETURN
       END IF
     END DO
   END FUNCTION SF_FindEdge

!------------------------------------------------------------------------------
!> Global node id of a mesh node index.
!------------------------------------------------------------------------------
   INTEGER FUNCTION SF_GlobalNodeId(Mesh, node) RESULT(gid)
     TYPE(Mesh_t), POINTER :: Mesh
     INTEGER, INTENT(IN) :: node
     gid = node
     IF (ASSOCIATED(Mesh % ParallelInfo % GlobalDOFs)) &
         gid = Mesh % ParallelInfo % GlobalDOFs(node)
   END FUNCTION SF_GlobalNodeId


 END MODULE SingularFeatures

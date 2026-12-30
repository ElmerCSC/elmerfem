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
   USE GeneralUtils, ONLY : SortI
   USE MeshBasics, ONLY : FindMeshEdges
   USE SParIterComm, ONLY : SParFaceNumbering, SParEdgeNumbering
   USE ParallelUtils, ONLY : ParallelReduction
   USE SingularEdgeBasis, ONLY : SB_ParseFeatureLine, SB_RegisterSolver

   IMPLICIT NONE
   PRIVATE

   REAL(dp), PARAMETER :: SF_PI = ACOS(-1.0_dp)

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
   PUBLIC :: SF_AutoDetectWedges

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
     INTEGER :: i

     DO i = 1, n
       IF (records(i) % first /= item % first .OR. records(i) % last /= item % last) CYCLE
       IF (.NOT. item % explicit) RETURN
       IF (records(i) % explicit .AND. ABS(records(i) % nu - item % nu) > 1.0e-12_dp) &
           CALL Fatal('SingularFeatures', 'Duplicate singular feature with conflicting exponents')
       records(i) = item
       RETURN
     END DO
     CALL SF_Push(records, n, item)
   END SUBROUTINE SF_Append

   SUBROUTINE SF_Push(records, n, item)
     TYPE(Feature_t), ALLOCATABLE, INTENT(INOUT) :: records(:)
     INTEGER, INTENT(INOUT) :: n
     TYPE(Feature_t), INTENT(IN) :: item
     TYPE(Feature_t), ALLOCATABLE :: tmp(:)

     IF (n == SIZE(records)) THEN
       ALLOCATE(tmp(2*n))
       tmp(1:n) = records
       CALL MOVE_ALLOC(tmp, records)
     END IF
     n = n + 1
     records(n) = item
   END SUBROUTINE SF_Push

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
!> Detect metal wedges from marked mesh boundaries. Boundary
!> faces are selected by a "Singular Wedge" boundary keyword, the solver's
!> "Singular Wedge Boundaries" list, or all boundary faces when neither is
!> given. Boundary conditions on the faces classify Dirichlet/PEC wedges.
!> Local partition contributions are gathered by global edge ids so that all
!> ranks agree on the feature records, exponents and feature fill.
!------------------------------------------------------------------------------
   SUBROUTINE SF_AutoDetectWedges(Model, Solver, set, caller)
     TYPE(Model_t) :: Model
     TYPE(Solver_t) :: Solver
     TYPE(SingularFeatureSet_t), INTENT(INOUT) :: set
     CHARACTER(LEN=*), INTENT(IN) :: caller

     TYPE(Mesh_t), POINTER :: Mesh
     TYPE(Element_t), POINTER :: Element, FaceE, EdgeE, BEl
     TYPE(ValueList_t), POINTER :: BC
     INTEGER, POINTER :: wedgeBounds(:)
     LOGICAL :: Found, FoundMarker, UseList, Mark, exterior, detected
     LOGICAL, ALLOCATABLE :: MarkedFace(:), FaceDirichlet(:), IsCand(:)
     INTEGER, ALLOCATABLE :: FaceCounts(:,:), CandIdx(:), LocInt(:,:), AllInt(:,:), RecOrd(:)
     INTEGER :: i, j, q, eIdx, fIdx, c, nCand, n1, n2, g1, g2, tag, nFace, nEdge
     INTEGER :: nRecTot, rec, idx, counts(3), nInput
     REAL(dp), ALLOCATABLE :: LocReal(:), AllReal(:)
     REAL(dp) :: totalAngle, nu
     CHARACTER(LEN=256) :: msg

     Mesh => Solver % Mesh
     IF (.NOT. ASSOCIATED(Mesh % Faces) .OR. &
         .NOT. ASSOCIATED(Mesh % Edges)) THEN
       CALL Info(caller, &
           'Mesh topology unavailable; skipping automatic singular wedge detection', Level=3)
       RETURN
     END IF
     nFace = Mesh % NumberOfFaces
     nEdge = Mesh % NumberOfEdges
     ALLOCATE(MarkedFace(nFace), FaceDirichlet(nFace))
     MarkedFace = .FALSE.
     FaceDirichlet = .FALSE.

     FoundMarker = .FALSE.
     DO i = 1, Model % NumberOfBCs
       BC => Model % BCs(i) % Values
       IF (ListGetLogical(BC, 'Singular Wedge', Found)) FoundMarker = .TRUE.
       IF (ListGetLogical(BC, 'Singular Wedge Boundary', Found)) &
           FoundMarker = .TRUE.
       IF (FoundMarker) EXIT
     END DO
     UseList = .FALSE.
     IF (.NOT. FoundMarker) THEN
       wedgeBounds => ListGetIntegerArray(Solver % Values, &
           'Singular Wedge Boundaries', Found)
       IF (Found .AND. ASSOCIATED(wedgeBounds)) UseList = SIZE(wedgeBounds) > 0
     END IF

     DO i = 1, Mesh % NumberOfBoundaryElements
       BEl => Mesh % Elements(Mesh % NumberOfBulkElements + i)
       IF (.NOT. ASSOCIATED(BEl % TYPE)) CYCLE
       IF (BEl % TYPE % ElementCode /= 303) CYCLE
       IF (.NOT. ASSOCIATED(BEl % BoundaryInfo)) CYCLE
       BC => GetBC(BEl)
       Mark = .FALSE.
       IF (FoundMarker) THEN
         IF (ASSOCIATED(BC)) THEN
           Mark = ListGetLogical(BC, 'Singular Wedge', Found)
           IF (.NOT. Mark) Mark = ListGetLogical(BC, &
               'Singular Wedge Boundary', Found)
         END IF
       ELSE IF (UseList) THEN
         tag = BEl % BoundaryInfo % Constraint
         Mark = ANY(wedgeBounds == tag)
       ELSE
         Mark = .TRUE.
       END IF
       IF (.NOT. Mark) CYCLE
       IF (.NOT. ASSOCIATED(BEl % BoundaryInfo % Left) .AND. &
           .NOT. ASSOCIATED(BEl % BoundaryInfo % Right)) CYCLE
       fIdx = FindBoundaryFaceIndex(Mesh, BEl)
       IF (fIdx <= 0) CYCLE
       MarkedFace(fIdx) = .TRUE.
       IF (ASSOCIATED(BC)) FaceDirichlet(fIdx) = SF_BCIsDirichlet(BC)
     END DO

     ! Count marked, Dirichlet and exterior faces incident on each edge.
     ALLOCATE(FaceCounts(3,nEdge), IsCand(nEdge))
     FaceCounts = 0
     DO fIdx = 1, nFace
       IF (.NOT. MarkedFace(fIdx)) CYCLE
       FaceE => Mesh % Faces(fIdx)
       IF (.NOT. ASSOCIATED(FaceE % EdgeIndexes)) CYCLE
       exterior = .FALSE.
       IF (ASSOCIATED(FaceE % BoundaryInfo)) THEN
         exterior = .NOT. ASSOCIATED(FaceE % BoundaryInfo % Right) .OR. &
                    .NOT. ASSOCIATED(FaceE % BoundaryInfo % Left)
       END IF
       DO j = 1, FaceE % TYPE % NumberOfEdges
         eIdx = FaceE % EdgeIndexes(j)
         IF (eIdx <= 0 .OR. eIdx > nEdge) CYCLE
         FaceCounts(:,eIdx) = FaceCounts(:,eIdx) + &
             [1, MERGE(1, 0, FaceDirichlet(fIdx)), MERGE(1, 0, exterior)]
       END DO
     END DO

     ! A partition may contribute an angle without owning a marked face.
     IsCand = FaceCounts(1,:) > 0
     IF (ParEnv % PEs > 1 .AND. ASSOCIATED(Mesh % ParallelInfo % EdgeInterface)) &
         IsCand = IsCand .OR. Mesh % ParallelInfo % EdgeInterface(1:nEdge)
     DO q = 1, set % nEdge
       IF (set % edges(q) % explicit) CYCLE
       eIdx = SF_FindEdge(Mesh, set % edges(q) % first, set % edges(q) % last)
       IF (eIdx > 0 .AND. eIdx <= nEdge) IsCand(eIdx) = .TRUE.
     END DO
     nCand = COUNT(IsCand)

     ALLOCATE(CandIdx(nEdge), LocInt(5,nCand), LocReal(nCand))
     CandIdx = 0
     c = 0
     DO eIdx = 1, nEdge
       IF (.NOT. IsCand(eIdx)) CYCLE
       c = c + 1
       CandIdx(eIdx) = c
       EdgeE => Mesh % Edges(eIdx)
       g1 = SF_GlobalNodeId(Mesh, EdgeE % NodeIndexes(1))
       g2 = SF_GlobalNodeId(Mesh, EdgeE % NodeIndexes(2))
       LocInt(:,c) = [MIN(g1,g2), MAX(g1,g2), FaceCounts(:,eIdx)]
     END DO

     LocReal = 0.0_dp
     DO i = 1, Mesh % NumberOfBulkElements
       Element => Mesh % Elements(i)
       IF (Element % TYPE % ElementCode /= 504) CYCLE
       IF (.NOT. ASSOCIATED(Element % EdgeIndexes)) CYCLE
       DO j = 1, Element % TYPE % NumberOfEdges
         eIdx = Element % EdgeIndexes(j)
         IF (eIdx <= 0 .OR. eIdx > nEdge) CYCLE
         c = CandIdx(eIdx)
         IF (c == 0) CYCLE
         EdgeE => Mesh % Edges(eIdx)
         n1 = EdgeE % NodeIndexes(1)
         n2 = EdgeE % NodeIndexes(2)
         LocReal(c) = LocReal(c) + SF_TetEdgeAngle(Mesh, Element, n1, n2)
       END DO
     END DO

     CALL SF_GatherEdgeRecords(nCand, LocInt, LocReal, AllInt, AllReal, nRecTot)
     IF (nRecTot == 0) RETURN
     ALLOCATE(RecOrd(nRecTot))
     CALL SF_SortEdgeRecords(nRecTot, AllInt, RecOrd)
     nInput = set % nEdge
     idx = 1
     edgeGroups: DO WHILE (idx <= nRecTot)
       g1 = AllInt(1,RecOrd(idx))
       g2 = AllInt(2,RecOrd(idx))
       counts = 0
       totalAngle = 0.0_dp
       DO WHILE (idx <= nRecTot)
         rec = RecOrd(idx)
         IF (AllInt(1,rec) /= g1 .OR. AllInt(2,rec) /= g2) EXIT
         counts = counts + AllInt(3:5,rec)
         totalAngle = totalAngle + AllReal(rec)
         idx = idx + 1
       END DO
       IF (totalAngle <= SF_PI + 1.0e-6_dp) CYCLE
       nu = SF_PI / totalAngle
       detected = counts(1) >= 2 .AND. counts(3) > 0
       IF (detected .AND. counts(2) == 1) nu = nu / 2.0_dp

       ! Only file entries can duplicate a group of sorted global edge IDs.
       DO q = 1, nInput
         IF (set % edges(q) % first /= g1 .OR. set % edges(q) % last /= g2) CYCLE
         IF (set % edges(q) % explicit) CYCLE edgeGroups
         IF (detected .OR. totalAngle < 2.0_dp * SF_PI - 1.0e-4_dp) set % edges(q) % nu = nu
         CYCLE edgeGroups
       END DO
       IF (.NOT. detected) CYCLE
       CALL SF_Push(set % edges, set % nEdge, Feature_t(g1, g2, nu, .FALSE.))
       WRITE(msg,'(A,I0,A,I0,A,F8.2,A,F10.6)') &
           'Detected metal wedge edge ', g1, '-', g2, &
           ' exterior angle(deg)=', totalAngle * 180.0_dp / SF_PI, &
           ' nu=', nu
       CALL Info(caller, TRIM(msg), Level=5)
     END DO edgeGroups
   END SUBROUTINE SF_AutoDetectWedges

!------------------------------------------------------------------------------
!> Gather the fixed-size local edge records from all ranks. Integer fields are
!> global endpoint IDs and face counts. Each rank contributes its local angle.
!------------------------------------------------------------------------------
   SUBROUTINE SF_GatherEdgeRecords(nCand, locInt, locReal, allInt, allReal, &
       nRecTot)
#if defined(ELMER_HAVE_MPI_MODULE)
     USE mpi
#endif
     INTEGER, INTENT(IN) :: nCand
     INTEGER, ALLOCATABLE, INTENT(INOUT) :: locInt(:,:)
     REAL(dp), ALLOCATABLE, INTENT(INOUT) :: locReal(:)
     INTEGER, ALLOCATABLE, INTENT(OUT) :: allInt(:,:)
     REAL(dp), ALLOCATABLE, INTENT(OUT) :: allReal(:)
     INTEGER, INTENT(OUT) :: nRecTot
     INTEGER, ALLOCATABLE :: counts(:), displs(:)
     INTEGER :: i, comm, ierr
#if defined(ELMER_HAVE_MPIF_HEADER)
     INCLUDE "mpif.h"
#endif

     IF (ParEnv % PEs <= 1) THEN
       nRecTot = nCand
       CALL MOVE_ALLOC(locInt, allInt)
       CALL MOVE_ALLOC(locReal, allReal)
       RETURN
     END IF

     ALLOCATE(counts(ParEnv % PEs), displs(ParEnv % PEs))
     comm = ELMER_COMM_WORLD
     CALL MPI_ALLGATHER(nCand, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, &
         comm, ierr)
     displs(1) = 0
     DO i = 2, ParEnv % PEs
       displs(i) = displs(i - 1) + counts(i - 1)
     END DO
     nRecTot = SUM(counts)
     ALLOCATE(allInt(5,nRecTot), allReal(nRecTot))
     CALL MPI_ALLGATHERV(locInt, 5 * nCand, MPI_INTEGER, allInt, 5 * counts, &
         5 * displs, MPI_INTEGER, comm, ierr)
     CALL MPI_ALLGATHERV(locReal, nCand, MPI_DOUBLE_PRECISION, &
         allReal, counts, displs, MPI_DOUBLE_PRECISION, comm, ierr)
   END SUBROUTINE SF_GatherEdgeRecords

   SUBROUTINE SF_SortEdgeRecords(nRec, recInt, ord)
     INTEGER, INTENT(IN) :: nRec, recInt(:,:)
     INTEGER, INTENT(OUT) :: ord(:)
     INTEGER, ALLOCATABLE :: key(:)
     INTEGER :: i, first, last

     ! Sort each endpoint separately to avoid packing two global IDs into one integer.
     ALLOCATE(key(nRec))
     DO i = 1, nRec
       ord(i) = i
       key(i) = recInt(1,i)
     END DO
     CALL SortI(nRec, key, ord)
     first = 1
     DO WHILE (first <= nRec)
       last = first
       DO WHILE (last < nRec)
         IF (key(last+1) /= key(first)) EXIT
         last = last + 1
       END DO
       IF (last > first) THEN
         DO i = first, last
           key(i) = recInt(2,ord(i))
         END DO
         CALL SortI(last-first+1, key(first:last), ord(first:last))
       END IF
       first = last + 1
     END DO
   END SUBROUTINE SF_SortEdgeRecords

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

!------------------------------------------------------------------------------
!> Whether a boundary condition imposes Dirichlet/PEC data for potential-like
!> variables.
!------------------------------------------------------------------------------
   LOGICAL FUNCTION SF_BCIsDirichlet(BC)
     TYPE(ValueList_t), POINTER :: BC
     SF_BCIsDirichlet = .FALSE.
     IF (.NOT. ASSOCIATED(BC)) RETURN
     IF (ListCheckPresent(BC, 'Potential')) SF_BCIsDirichlet = .TRUE.
     IF (ListCheckPresent(BC, 'Potential re')) SF_BCIsDirichlet = .TRUE.
     IF (ListCheckPresent(BC, 'Potential im')) SF_BCIsDirichlet = .TRUE.
     IF (ListCheckPresent(BC, 'Electric Potential')) SF_BCIsDirichlet = .TRUE.
     IF (ListCheckPrefix(BC, 'E {e}')) SF_BCIsDirichlet = .TRUE.
     IF (ListCheckPrefix(BC, 'E {n}')) SF_BCIsDirichlet = .TRUE.
     IF (ListCheckPrefix(BC, 'E re {e}')) SF_BCIsDirichlet = .TRUE.
     IF (ListCheckPrefix(BC, 'E im {e}')) SF_BCIsDirichlet = .TRUE.
     IF (ListCheckPrefix(BC, 'E re {n}')) SF_BCIsDirichlet = .TRUE.
     IF (ListCheckPrefix(BC, 'E im {n}')) SF_BCIsDirichlet = .TRUE.
   END FUNCTION SF_BCIsDirichlet

!------------------------------------------------------------------------------
!> Interior dihedral angle of a tetrahedron at edge n1-n2.
!------------------------------------------------------------------------------
   REAL(dp) FUNCTION SF_TetEdgeAngle(Mesh, Element, n1, n2) RESULT(angle)
     TYPE(Mesh_t), POINTER :: Mesh
     TYPE(Element_t), POINTER :: Element
     INTEGER, INTENT(IN) :: n1, n2
     INTEGER :: i, j, other(2), ci, di
     REAL(dp) :: pa(3), pb(3), pc(3), pd(3), edgeDir(3), rC(3), rD(3), &
         vC(3), vD(3), nr, nC, nD, cs
     angle = 0.0_dp
     IF (.NOT. ASSOCIATED(Element % TYPE)) RETURN
     IF (Element % TYPE % ElementCode /= 504) RETURN
     j = 0
     DO i = 1, 4
       IF (Element % NodeIndexes(i) == n1 .OR. &
           Element % NodeIndexes(i) == n2) CYCLE
       j = j + 1
       IF (j <= 2) other(j) = Element % NodeIndexes(i)
     END DO
     IF (j /= 2) RETURN
     ci = other(1); di = other(2)
     pa = [Mesh % Nodes % x(n1), Mesh % Nodes % y(n1), Mesh % Nodes % z(n1)]
     pb = [Mesh % Nodes % x(n2), Mesh % Nodes % y(n2), Mesh % Nodes % z(n2)]
     pc = [Mesh % Nodes % x(ci), Mesh % Nodes % y(ci), Mesh % Nodes % z(ci)]
     pd = [Mesh % Nodes % x(di), Mesh % Nodes % y(di), Mesh % Nodes % z(di)]
     edgeDir = pb - pa
     nr = NORM2(edgeDir)
     IF (nr <= TINY(1.0_dp)) RETURN
     edgeDir = edgeDir / nr
     rC = pc - pa; rD = pd - pa
     vC = rC - DOT_PRODUCT(rC, edgeDir) * edgeDir
     vD = rD - DOT_PRODUCT(rD, edgeDir) * edgeDir
     nC = NORM2(vC)
     nD = NORM2(vD)
     IF (nC <= TINY(1.0_dp) .OR. nD <= TINY(1.0_dp)) RETURN
     cs = DOT_PRODUCT(vC,vD) / (nC*nD)
     cs = MAX(-1.0_dp, MIN(1.0_dp, cs))
     angle = ACOS(cs)
   END FUNCTION SF_TetEdgeAngle

 END MODULE SingularFeatures

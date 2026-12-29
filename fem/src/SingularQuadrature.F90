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
!------------------------------------------------------------------------------
!> Cached quadrature rules for the additive singular basis: exact feature-class
!> composite rules and the legacy smoothstep graded Duffy rules for singular
!> tetrahedra, and graded piecewise Duffy rules for singular boundary faces.
!> Shared by the solvers that register singular features (VectorHelmholtz,
!> StatElecSolve) so that any of them can integrate the enriched basis without
!> depending on another solver's module.
!------------------------------------------------------------------------------
 MODULE SingularQuadrature
!------------------------------------------------------------------------------
   USE Types
   USE Messages, ONLY : Fatal
   USE Integration, ONLY : GaussIntegrationPoints_t
   USE, INTRINSIC :: iso_fortran_env, ONLY : int64
!$ USE omp_lib, ONLY : omp_get_thread_num
   USE SingularEdgeBasis, ONLY : GradedDuffyRule, &
       DuffyTriangleRule, GradedTriangleRule, SB_GetFaceFeatures, &
       SB_TriangleFeaturePieces, SingularTrianglePiece_t, SB_GetMixedGrade, &
       SB_ElementHasMixedNu, SB_ElementFeatureClasses, SB_ClassPairRule, &
       SB_ClassPairPointCount, SB_PolyQuadrature, &
       SB_PolyQuadraturePointCount, SB_FeatureVersion, SB_GetOrder, &
       SB_SetQuadCleanup, SB_VertexClassBit, SB_EdgeClassBit, &
       SB_FaceClassPairRule, SB_FaceClassPairPointCount, &
       SB_PolyClassBit, SB_FaceCutoffLimit, SB_CLASS_POLY, SB_CLASS_VERTEX, SB_CLASS_EDGE

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: GetFeatureTetraQuadrature, GetSmoothstepTetraQuadrature
   PUBLIC :: GetFeatureFaceQuadrature, GetSingularFaceQuadrature
   PUBLIC :: RegisterSingularQuadratureCleanup

   INTEGER, PARAMETER :: MaxTetraQuadPoints = 1000000
   INTEGER, PARAMETER :: MaxQuadCacheShards = 1024
   INTEGER, PARAMETER :: MaxQuadCacheEntries = 64

   TYPE :: TetraQuadEntry_t
      INTEGER :: n = 0, nFeat = 0, order = -1, version = -1
      LOGICAL :: piola = .FALSE.
      INTEGER :: fType(10) = 0, fA(10) = 0, fB(10) = 0
      INTEGER(int64) :: nuKey(10) = 0_int64
      REAL(KIND=dp), POINTER :: u(:) => NULL(), v(:) => NULL(), &
          w(:) => NULL(), s(:) => NULL(), forceScale(:) => NULL()
      INTEGER(int64), POINTER :: masks(:) => NULL()
      TYPE(TetraQuadEntry_t), POINTER :: next => NULL()
   END TYPE TetraQuadEntry_t
   TYPE :: SmoothstepQuadEntry_t
      INTEGER :: n = -1, grade = -1
      LOGICAL :: piola = .FALSE.
      REAL(KIND=dp), POINTER :: u(:) => NULL(), v(:) => NULL(), &
          w(:) => NULL(), s(:) => NULL()
      TYPE(SmoothstepQuadEntry_t), POINTER :: next => NULL()
   END TYPE SmoothstepQuadEntry_t
   TYPE :: FaceQuadEntry_t
      INTEGER :: n = -1, nPts = 0, version = -1
      LOGICAL :: hasRule = .FALSE.
      LOGICAL :: vMask(0:2) = .FALSE., eMask(0:2) = .FALSE.
      INTEGER(int64) :: vNuKey(0:2) = 0_int64, eNuKey(0:2) = 0_int64
      REAL(dp) :: cutoff = 0.0_dp, coords(3,3) = 0.0_dp
      REAL(KIND=dp), POINTER :: u(:) => NULL(), v(:) => NULL(), &
          w(:) => NULL(), s(:) => NULL()
      TYPE(FaceQuadEntry_t), POINTER :: next => NULL()
   END TYPE FaceQuadEntry_t
   TYPE :: FeatureFaceEntry_t
      INTEGER :: n = -1, nPts = 0, version = -1, order = -1
      LOGICAL :: piola = .TRUE., hasRule = .FALSE.
      LOGICAL :: vMask(0:2) = .FALSE., eMask(0:2) = .FALSE.
      INTEGER(int64) :: vNuKey(0:2) = 0_int64, eNuKey(0:2) = 0_int64
      REAL(KIND=dp), POINTER :: u(:) => NULL(), v(:) => NULL(), &
          w(:) => NULL(), s(:) => NULL(), forceScale(:) => NULL()
      INTEGER(int64), POINTER :: masks(:) => NULL()
      TYPE(FeatureFaceEntry_t), POINTER :: next => NULL()
   END TYPE FeatureFaceEntry_t
   TYPE :: QuadCacheShard_t
      TYPE(TetraQuadEntry_t), POINTER :: feature => NULL()
      TYPE(SmoothstepQuadEntry_t), POINTER :: smoothstep => NULL()
      TYPE(FaceQuadEntry_t), POINTER :: face => NULL()
      TYPE(FeatureFaceEntry_t), POINTER :: featureFace => NULL()
      INTEGER :: nFeature = 0, nSmoothstep = 0, nFace = 0, nFeatureFace = 0
   END TYPE QuadCacheShard_t
   TYPE(QuadCacheShard_t), SAVE :: QuadCacheShards(MaxQuadCacheShards)

 CONTAINS

!> Each thread owns the rule arrays it lends to element assembly.
   INTEGER FUNCTION QuadCacheIndex() RESULT(tid)
     tid = 1
     !$ tid = omp_get_thread_num() + 1
     IF (tid > MaxQuadCacheShards) CALL Fatal('SingularQuadrature', &
         'too many OpenMP threads for the quadrature cache')
   END FUNCTION QuadCacheIndex

!------------------------------------------------------------------------------
!> Build the component-class composite quadrature for one singular tetrahedron
!> into a cache entry. Each point carries the class bit mask selecting the
!> polynomial and singular basis components, a signed polarization weight and
!> the linear-source scaling. Arrays are sized once from class pair counts.
!------------------------------------------------------------------------------
   SUBROUTINE BuildFeatureTetraQuadrature(gids, n, piola, entry)
     INTEGER, INTENT(IN) :: gids(0:3), n
     LOGICAL, INTENT(IN) :: piola
     TYPE(TetraQuadEntry_t), POINTER, INTENT(INOUT) :: entry

     INTEGER :: nFeat, fType(10), fA(10), fB(10), nClass, nRule
     REAL(KIND=dp) :: fNu(10)
     INTEGER(int64) :: classBit(0:11)
     INTEGER :: classType(0:11), classA(0:11), classB(0:11)
     REAL(KIND=dp) :: classNu(0:11)
     REAL(KIND=dp), ALLOCATABLE :: xi(:,:), wt(:)
     INTEGER :: iClass, jClass, ip, iPt, nPart, nTot, idx
     INTEGER(int64) :: maskPass(3)
     REAL(KIND=dp) :: signPass(3), forcePass(3)
     INTEGER :: nPass
     REAL(KIND=dp) :: uu, vv, ww, ss
     CHARACTER(LEN=256) :: msg

     CALL SB_ElementFeatureClasses(gids, nFeat, fType, fA, fB, fNu)
     nClass = nFeat + 1
     classBit(0) = SB_PolyClassBit()
     classType(0) = SB_CLASS_POLY
     classA(0) = 0; classB(0) = 0; classNu(0) = 1.0_dp
     DO iClass = 1, nFeat
       classType(iClass) = fType(iClass)
       classA(iClass) = fA(iClass)
       classB(iClass) = fB(iClass)
       classNu(iClass) = fNu(iClass)
       IF (fType(iClass) == SB_CLASS_VERTEX) THEN
         classBit(iClass) = SB_VertexClassBit(fA(iClass))
       ELSE
         classBit(iClass) = SB_EdgeClassBit(fA(iClass), fB(iClass))
       END IF
     END DO
     ! Gauss rules are exact for polynomials far below the user point count once
     ! the polynomial degree of the enriched basis is reached.
     nRule = MAX(SB_GetOrder() + 3, MIN(32, MIN(n, SB_GetOrder() + 6)))

     nTot = 0
     DO iClass = 0, nFeat
       DO jClass = iClass, nFeat
         IF (iClass == 0 .AND. jClass == 0) THEN
           nPart = SB_PolyQuadraturePointCount()
         ELSE IF (iClass == 0) THEN
           nPart = SB_ClassPairPointCount(classType(jClass), &
               classA(jClass), classB(jClass), SB_CLASS_POLY, 0, 0, nRule)
         ELSE
           nPart = SB_ClassPairPointCount(classType(iClass), &
               classA(iClass), classB(iClass), classType(jClass), &
               classA(jClass), classB(jClass), nRule)
         END IF
         IF (iClass == jClass) THEN
           nTot = nTot + nPart
         ELSE
           nTot = nTot + 3 * nPart
         END IF
       END DO
     END DO

     IF (nTot > MaxTetraQuadPoints) THEN
       WRITE(msg, '(A,I0,A,I0,A)') 'singular tetrahedron needs ', nTot, &
           ' quadrature points (limit ', MaxTetraQuadPoints, ')'
       CALL Fatal('SingularQuadrature', TRIM(msg))
     END IF
     ALLOCATE(entry % u(nTot), entry % v(nTot), entry % w(nTot), &
         entry % s(nTot), entry % forceScale(nTot), entry % masks(nTot))
     entry % n = n
     entry % order = SB_GetOrder()
     entry % version = SB_FeatureVersion
     entry % piola = piola
     entry % nFeat = nFeat
     DO iClass = 1, nFeat
       entry % fType(iClass) = fType(iClass)
       entry % fA(iClass) = fA(iClass)
       entry % fB(iClass) = fB(iClass)
       entry % nuKey(iClass) = NINT(fNu(iClass) * 1.0e12_dp, int64)
     END DO

     idx = 0
     DO iClass = 0, nFeat
       DO jClass = iClass, nFeat
         IF (iClass == 0 .AND. jClass == 0) THEN
           CALL SB_PolyQuadrature(xi, wt, nPart)
         ELSE IF (iClass == 0) THEN
           CALL SB_ClassPairRule(classType(jClass), classA(jClass), &
               classB(jClass), classNu(jClass) - 2.0_dp, &
               SB_CLASS_POLY, 0, 0, 0.0_dp, nRule, xi, wt, nPart)
         ELSE
           CALL SB_ClassPairRule(classType(iClass), classA(iClass), &
               classB(iClass), classNu(iClass) - 2.0_dp, &
               classType(jClass), classA(jClass), classB(jClass), &
               classNu(jClass) - 2.0_dp, nRule, xi, wt, nPart)
         END IF
         IF (SIZE(wt) /= nPart) CALL Fatal('SingularQuadrature', &
             'class pair quadrature point count mismatch')

         IF (iClass == jClass) THEN
           nPass = 1
           maskPass(1) = classBit(iClass)
           signPass(1) = 1.0_dp
           forcePass(1) = 0.0_dp
           IF (iClass == 0) forcePass(1) = 1.0_dp
         ELSE
           nPass = 3
           maskPass(1) = IOR(classBit(iClass), classBit(jClass))
           signPass(1) = 1.0_dp; forcePass(1) = 0.0_dp
           maskPass(2) = classBit(iClass)
           signPass(2) = -1.0_dp; forcePass(2) = 0.0_dp
           maskPass(3) = classBit(jClass)
           signPass(3) = -1.0_dp; forcePass(3) = 0.0_dp
           IF (iClass == 0) forcePass(3) = -1.0_dp
         END IF

         DO ip = 1, nPass
           DO iPt = 1, nPart
             idx = idx + 1
             IF (piola) THEN
               uu = -1.0_dp + 2.0_dp * xi(1, iPt) + xi(2, iPt) + &
                   xi(3, iPt)
               vv = SQRT(3.0_dp) * xi(2, iPt) + &
                   xi(3, iPt) / SQRT(3.0_dp)
               ww = SQRT(8.0_dp / 3.0_dp) * xi(3, iPt)
               ss = 2.0_dp * SQRT(8.0_dp) * wt(iPt)
             ELSE
               uu = xi(1, iPt)
               vv = xi(2, iPt)
               ww = xi(3, iPt)
               ss = wt(iPt)
             END IF
             entry % u(idx) = uu
             entry % v(idx) = vv
             entry % w(idx) = ww
             entry % s(idx) = ss * signPass(ip)
             entry % masks(idx) = maskPass(ip)
             entry % forceScale(idx) = forcePass(ip)
           END DO
         END DO
         DEALLOCATE(xi, wt)
       END DO
     END DO
     IF (idx /= nTot) CALL Fatal('SingularQuadrature', &
         'composite quadrature point count mismatch')
   END SUBROUTINE BuildFeatureTetraQuadrature

!------------------------------------------------------------------------------
!> Return the cached feature-class composite quadrature of a singular
!> tetrahedron. Cache entries are allocated once and kept in a stable pool, so
!> pointers handed to callers stay valid while other threads add entries.
!------------------------------------------------------------------------------
   SUBROUTINE GetFeatureTetraQuadrature(gids, n, piola, IP, masks, forceScale)
     INTEGER, INTENT(IN) :: gids(0:3), n
     LOGICAL, INTENT(IN) :: piola
     TYPE(GaussIntegrationPoints_t), INTENT(INOUT) :: IP
     INTEGER(int64), POINTER, INTENT(OUT) :: masks(:)
     REAL(KIND=dp), POINTER, INTENT(OUT) :: forceScale(:)

     INTEGER :: nFeat, fType(10), fA(10), fB(10), q, tid
     REAL(KIND=dp) :: fNu(10)
     INTEGER(int64) :: nuKey(10)
     TYPE(TetraQuadEntry_t), POINTER :: entry, prev, tail
     LOGICAL :: match

     tid = QuadCacheIndex()
     CALL SB_ElementFeatureClasses(gids, nFeat, fType, fA, fB, fNu)
     DO q = 1, nFeat
       nuKey(q) = NINT(fNu(q) * 1.0e12_dp, int64)
     END DO
     entry => QuadCacheShards(tid) % feature
     DO WHILE (ASSOCIATED(entry))
       match = .FALSE.
       IF (entry % n == n .AND. (entry % piola .EQV. piola) .AND. &
           entry % nFeat == nFeat .AND. entry % order == SB_GetOrder() .AND. &
           entry % version == SB_FeatureVersion) THEN
         match = .TRUE.
         DO q = 1, nFeat
           IF (entry % fType(q) /= fType(q) .OR. &
               entry % fA(q) /= fA(q) .OR. &
               entry % fB(q) /= fB(q) .OR. &
               entry % nuKey(q) /= nuKey(q)) THEN
             match = .FALSE.
             EXIT
           END IF
         END DO
       END IF
       IF (match) EXIT
       entry => entry % next
     END DO
     IF (.NOT. ASSOCIATED(entry)) THEN
       ALLOCATE(entry)
       CALL BuildFeatureTetraQuadrature(gids, n, piola, entry)
       entry % next => QuadCacheShards(tid) % feature
       QuadCacheShards(tid) % feature => entry
       QuadCacheShards(tid) % nFeature = QuadCacheShards(tid) % nFeature + 1
       IF (QuadCacheShards(tid) % nFeature > MaxQuadCacheEntries) THEN
         tail => QuadCacheShards(tid) % feature
         prev => NULL()
         DO WHILE (ASSOCIATED(tail % next))
           prev => tail
           tail => tail % next
         END DO
         IF (ASSOCIATED(prev)) THEN
           prev % next => NULL()
           IF (ASSOCIATED(tail % u)) DEALLOCATE(tail % u)
           IF (ASSOCIATED(tail % v)) DEALLOCATE(tail % v)
           IF (ASSOCIATED(tail % w)) DEALLOCATE(tail % w)
           IF (ASSOCIATED(tail % s)) DEALLOCATE(tail % s)
           IF (ASSOCIATED(tail % forceScale)) DEALLOCATE(tail % forceScale)
           IF (ASSOCIATED(tail % masks)) DEALLOCATE(tail % masks)
           DEALLOCATE(tail)
           QuadCacheShards(tid) % nFeature = &
               QuadCacheShards(tid) % nFeature - 1
         END IF
       END IF
     END IF

     IP % n = SIZE(entry % u)
     IP % u => entry % u
     IP % v => entry % v
     IP % w => entry % w
     IP % s => entry % s
     masks => entry % masks
     forceScale => entry % forceScale
   END SUBROUTINE GetFeatureTetraQuadrature


!------------------------------------------------------------------------------
!> Build the legacy symmetric smoothstep graded Duffy rule into a cache entry.
!------------------------------------------------------------------------------
   SUBROUTINE BuildSmoothstepTetraQuadrature(n, piola, grade, entry)
     INTEGER, INTENT(IN) :: n, grade
     LOGICAL, INTENT(IN) :: piola
     TYPE(SmoothstepQuadEntry_t), POINTER, INTENT(INOUT) :: entry
     REAL(KIND=dp), ALLOCATABLE :: xi(:,:), wgt(:)
     INTEGER :: i, nPts

     IF (grade > 0) THEN
       CALL GradedDuffyRule(n, xi, wgt, nPts, grade)
     ELSE
       CALL GradedDuffyRule(n, xi, wgt, nPts)
     END IF
     ALLOCATE(entry % u(nPts), entry % v(nPts), entry % w(nPts), &
         entry % s(nPts))
     DO i = 1, nPts
       IF (piola) THEN
         entry % u(i) = -1.0_dp + 2.0_dp * xi(1, i) + xi(2, i) + xi(3, i)
         entry % v(i) = SQRT(3.0_dp) * xi(2, i) + &
             xi(3, i) / SQRT(3.0_dp)
         entry % w(i) = SQRT(8.0_dp / 3.0_dp) * xi(3, i)
         entry % s(i) = 2.0_dp * SQRT(8.0_dp) * wgt(i)
       ELSE
         entry % u(i) = xi(1, i)
         entry % v(i) = xi(2, i)
         entry % w(i) = xi(3, i)
         entry % s(i) = wgt(i)
       END IF
     END DO
     entry % n = n
     entry % grade = grade
     entry % piola = piola
   END SUBROUTINE BuildSmoothstepTetraQuadrature

!------------------------------------------------------------------------------
!> Return the legacy symmetric smoothstep graded quadrature. This is kept as
!> an explicit fallback for reproducing older results; the default feature
!> class rule above is aligned with the singular features of each element.
!------------------------------------------------------------------------------
   SUBROUTINE GetSmoothstepTetraQuadrature(gids, n, piola, IP)
     INTEGER, INTENT(IN) :: gids(0:3), n
     LOGICAL, INTENT(IN) :: piola
     TYPE(GaussIntegrationPoints_t), INTENT(INOUT) :: IP

     INTEGER :: grade, tid
     TYPE(SmoothstepQuadEntry_t), POINTER :: entry, prev, tail

     tid = QuadCacheIndex()
     IF (SB_ElementHasMixedNu(gids)) THEN
       grade = SB_GetMixedGrade()
     ELSE
       grade = 0
     END IF
     entry => QuadCacheShards(tid) % smoothstep
     DO WHILE (ASSOCIATED(entry))
       IF (entry % n == n .AND. entry % grade == grade .AND. &
           (entry % piola .EQV. piola)) EXIT
       entry => entry % next
     END DO
     IF (.NOT. ASSOCIATED(entry)) THEN
       ALLOCATE(entry)
       CALL BuildSmoothstepTetraQuadrature(n, piola, grade, entry)
       entry % next => QuadCacheShards(tid) % smoothstep
       QuadCacheShards(tid) % smoothstep => entry
       QuadCacheShards(tid) % nSmoothstep = &
           QuadCacheShards(tid) % nSmoothstep + 1
       IF (QuadCacheShards(tid) % nSmoothstep > MaxQuadCacheEntries) THEN
         tail => QuadCacheShards(tid) % smoothstep
         prev => NULL()
         DO WHILE (ASSOCIATED(tail % next))
           prev => tail
           tail => tail % next
         END DO
         IF (ASSOCIATED(prev)) THEN
           prev % next => NULL()
           IF (ASSOCIATED(tail % u)) DEALLOCATE(tail % u)
           IF (ASSOCIATED(tail % v)) DEALLOCATE(tail % v)
           IF (ASSOCIATED(tail % w)) DEALLOCATE(tail % w)
           IF (ASSOCIATED(tail % s)) DEALLOCATE(tail % s)
           DEALLOCATE(tail)
           QuadCacheShards(tid) % nSmoothstep = &
               QuadCacheShards(tid) % nSmoothstep - 1
         END IF
       END IF
     END IF

     IP % n = SIZE(entry % u)
     IP % u => entry % u
     IP % v => entry % v
     IP % w => entry % w
     IP % s => entry % s
   END SUBROUTINE GetSmoothstepTetraQuadrature


!------------------------------------------------------------------------------
!> Build the exact feature-class composite quadrature for one singular
!> triangular boundary face into a cache entry. The face classes follow the
!> face trace descriptors: polynomial, vertex and edge classes. Passes use the
!> same signed inclusion-exclusion masks as the tetrahedral rule. This rule
!> requires all face edge exponents to satisfy nu > 1/2; callers must use the
!> cutoff-aware graded rule when SB_FaceNeedsCutoff is true.
!------------------------------------------------------------------------------
   SUBROUTINE BuildFeatureFaceQuadrature(globalIds, n, piola, entry)
     INTEGER, INTENT(IN) :: globalIds(0:2), n
     LOGICAL, INTENT(IN) :: piola
     TYPE(FeatureFaceEntry_t), POINTER, INTENT(INOUT) :: entry

     LOGICAL :: vMask(0:2), eMask(0:2)
     REAL(KIND=dp) :: vNu(0:2), eNu(0:2), classNu(0:7), wtTemp
     INTEGER :: classType(0:7), classA(0:7), classB(0:7)
     INTEGER(int64) :: classBit(0:7), maskPass(3)
     REAL(KIND=dp) :: signPass(3), forcePass(3)
     INTEGER :: nClass, nRule, iClass, jClass, e, a, b, q, nPart, nTot
     INTEGER :: nPass, ip, iPt, idx, nPtsTmp
     REAL(KIND=dp), ALLOCATABLE :: lam(:,:), wt(:)
     REAL(KIND=dp) :: uu, vv, ss, pA, pB, aa
     CHARACTER(LEN=256) :: msg

     CALL SB_GetFaceFeatures(globalIds, vMask, vNu, eMask, eNu)
     nClass = 1
     classType(0) = SB_CLASS_POLY
     classA(0) = 0; classB(0) = 0; classNu(0) = 1.0_dp
     classBit(0) = SB_PolyClassBit()
     DO a = 0, 2
       IF (.NOT. vMask(a)) CYCLE
       IF (nClass > 7) CALL Fatal('SingularQuadrature', &
           'too many face feature classes')
       classType(nClass) = SB_CLASS_VERTEX
       classA(nClass) = a; classB(nClass) = 0
       classNu(nClass) = vNu(a)
       classBit(nClass) = SB_VertexClassBit(a)
       nClass = nClass + 1
     END DO
     DO e = 0, 2
       IF (.NOT. eMask(e)) CYCLE
       a = e; b = MOD(e + 1, 3)
       IF (nClass > 7) CALL Fatal('SingularQuadrature', &
           'too many face feature classes')
       classType(nClass) = SB_CLASS_EDGE
       classA(nClass) = a; classB(nClass) = b
       classNu(nClass) = eNu(e)
       classBit(nClass) = SB_EdgeClassBit(a, b)
       nClass = nClass + 1
     END DO
     IF (nClass == 1) THEN
       entry % hasRule = .FALSE.
       RETURN
     END IF

     nRule = MAX(SB_GetOrder() + 3, MIN(32, MIN(n, SB_GetOrder() + 6)))
     nTot = 0
     DO iClass = 0, nClass - 1
       DO jClass = iClass, nClass - 1
         nPart = SB_FaceClassPairPointCount(classType(iClass), &
             classA(iClass), classB(iClass), classType(jClass), &
             classA(jClass), classB(jClass), nRule)
         IF (nPart <= 0) CALL Fatal('SingularQuadrature', &
             'face class pair rule has no points')
         IF (iClass == jClass) THEN
           nTot = nTot + nPart
         ELSE
           nTot = nTot + 3 * nPart
         END IF
       END DO
     END DO
     IF (nTot > MaxTetraQuadPoints) THEN
       WRITE(msg, '(A,I0,A,I0)') 'singular face needs ', nTot, &
           ' quadrature points (limit ', MaxTetraQuadPoints, ')'
       CALL Fatal('SingularQuadrature', TRIM(msg))
     END IF

     ALLOCATE(entry % u(nTot), entry % v(nTot), entry % w(nTot), &
         entry % s(nTot), entry % forceScale(nTot), entry % masks(nTot))
     entry % n = n
     entry % nPts = nTot
     entry % order = SB_GetOrder()
     entry % version = SB_FeatureVersion
     entry % piola = piola
     entry % vMask = vMask
     entry % eMask = eMask
     DO q = 0, 2
       entry % vNuKey(q) = 0_int64
       entry % eNuKey(q) = 0_int64
       IF (vMask(q)) entry % vNuKey(q) = NINT(vNu(q) * 1.0e12_dp, int64)
       IF (eMask(q)) entry % eNuKey(q) = NINT(eNu(q) * 1.0e12_dp, int64)
     END DO
     entry % hasRule = .TRUE.

     idx = 0
     DO iClass = 0, nClass - 1
       DO jClass = iClass, nClass - 1
         IF (classType(iClass) == SB_CLASS_POLY) THEN
           pA = 0.0_dp
         ELSE
           pA = classNu(iClass) - 2.0_dp
         END IF
         IF (classType(jClass) == SB_CLASS_POLY) THEN
           pB = 0.0_dp
         ELSE
           pB = classNu(jClass) - 2.0_dp
         END IF
         CALL SB_FaceClassPairRule(classType(iClass), classA(iClass), &
             classB(iClass), pA, classType(jClass), classA(jClass), &
             classB(jClass), pB, nRule, lam, wt, nPart)
         IF (SIZE(wt) /= nPart) CALL Fatal('SingularQuadrature', &
             'face class pair quadrature point count mismatch')

         IF (iClass == jClass) THEN
           nPass = 1
           maskPass(1) = classBit(iClass)
           signPass(1) = 1.0_dp
           forcePass(1) = 0.0_dp
           IF (iClass == 0) forcePass(1) = 1.0_dp
         ELSE
           nPass = 3
           maskPass(1) = IOR(classBit(iClass), classBit(jClass))
           signPass(1) = 1.0_dp; forcePass(1) = 0.0_dp
           maskPass(2) = classBit(iClass)
           signPass(2) = -1.0_dp; forcePass(2) = 0.0_dp
           maskPass(3) = classBit(jClass)
           signPass(3) = -1.0_dp; forcePass(3) = 0.0_dp
           IF (iClass == 0) forcePass(3) = -1.0_dp
         END IF

         DO ip = 1, nPass
           DO iPt = 1, nPart
             idx = idx + 1
             IF (piola) THEN
               uu = lam(1, iPt) - lam(0, iPt)
               vv = SQRT(3.0_dp) * lam(2, iPt)
               ss = 2.0_dp * SQRT(3.0_dp) * wt(iPt)
             ELSE
               uu = lam(1, iPt)
               vv = lam(2, iPt)
               ss = wt(iPt)
             END IF
             entry % u(idx) = uu
             entry % v(idx) = vv
             entry % w(idx) = 0.0_dp
             entry % s(idx) = ss * signPass(ip)
             entry % masks(idx) = maskPass(ip)
             entry % forceScale(idx) = forcePass(ip)
           END DO
         END DO
         DEALLOCATE(lam, wt)
       END DO
     END DO
     IF (idx /= nTot) CALL Fatal('SingularQuadrature', &
         'face composite quadrature point count mismatch')
     entry % nPts = nTot
   END SUBROUTINE BuildFeatureFaceQuadrature

!------------------------------------------------------------------------------
!> Return the cached exact feature-class quadrature for a singular boundary
!> face. Piola selects the equilateral (H(curl)) reference triangle mapping;
!> otherwise the standard (0,0),(1,0),(0,1) triangle coordinates are used.
!------------------------------------------------------------------------------
   SUBROUTINE GetFeatureFaceQuadrature(globalIds, n, u, v, w, s, nPts, &
       hasRule, masks, forceScale, Piola)
     INTEGER, INTENT(IN) :: globalIds(0:2), n
     REAL(KIND=dp), POINTER, INTENT(OUT) :: u(:), v(:), w(:), s(:)
     INTEGER, INTENT(OUT) :: nPts
     LOGICAL, INTENT(OUT) :: hasRule
     INTEGER(int64), POINTER, INTENT(OUT) :: masks(:)
     REAL(KIND=dp), POINTER, INTENT(OUT) :: forceScale(:)
     LOGICAL, INTENT(IN), OPTIONAL :: Piola

     LOGICAL :: vMask(0:2), eMask(0:2), match, piolaUse
     REAL(KIND=dp) :: vNu(0:2), eNu(0:2)
     INTEGER(int64) :: vNuKey(0:2), eNuKey(0:2)
     INTEGER :: q, tid
     TYPE(FeatureFaceEntry_t), POINTER :: entry, newEntry, prev, tail

     piolaUse = .TRUE.
     IF (PRESENT(Piola)) piolaUse = Piola
     tid = QuadCacheIndex()
     CALL SB_GetFaceFeatures(globalIds, vMask, vNu, eMask, eNu)
     DO q = 0, 2
       vNuKey(q) = 0_int64
       eNuKey(q) = 0_int64
       IF (vMask(q)) vNuKey(q) = NINT(vNu(q) * 1.0e12_dp, int64)
       IF (eMask(q)) eNuKey(q) = NINT(eNu(q) * 1.0e12_dp, int64)
     END DO

     entry => QuadCacheShards(tid) % featureFace
     DO WHILE (ASSOCIATED(entry))
       match = (entry % n == n) .AND. (entry % order == SB_GetOrder()) .AND. &
           (entry % version == SB_FeatureVersion) .AND. &
           (entry % piola .EQV. piolaUse)
       IF (match) match = ALL(entry % vMask .EQV. vMask) .AND. &
           ALL(entry % eMask .EQV. eMask)
       IF (match) match = ALL(entry % vNuKey == vNuKey) .AND. &
           ALL(entry % eNuKey == eNuKey)
       IF (match) EXIT
       entry => entry % next
     END DO
     IF (.NOT. ASSOCIATED(entry)) THEN
       ALLOCATE(newEntry)
       newEntry % n = n
       newEntry % order = SB_GetOrder()
       newEntry % version = SB_FeatureVersion
       newEntry % piola = piolaUse
       newEntry % hasRule = .FALSE.
       newEntry % nPts = 0
       CALL BuildFeatureFaceQuadrature(globalIds, n, piolaUse, newEntry)
       newEntry % next => QuadCacheShards(tid) % featureFace
       QuadCacheShards(tid) % featureFace => newEntry
       QuadCacheShards(tid) % nFeatureFace = &
           QuadCacheShards(tid) % nFeatureFace + 1
       IF (QuadCacheShards(tid) % nFeatureFace > MaxQuadCacheEntries) THEN
         tail => QuadCacheShards(tid) % featureFace
         prev => NULL()
         DO WHILE (ASSOCIATED(tail % next))
           prev => tail
           tail => tail % next
         END DO
         IF (ASSOCIATED(prev)) THEN
           prev % next => NULL()
           IF (ASSOCIATED(tail % u)) DEALLOCATE(tail % u)
           IF (ASSOCIATED(tail % v)) DEALLOCATE(tail % v)
           IF (ASSOCIATED(tail % w)) DEALLOCATE(tail % w)
           IF (ASSOCIATED(tail % s)) DEALLOCATE(tail % s)
           IF (ASSOCIATED(tail % forceScale)) DEALLOCATE(tail % forceScale)
           IF (ASSOCIATED(tail % masks)) DEALLOCATE(tail % masks)
           DEALLOCATE(tail)
           QuadCacheShards(tid) % nFeatureFace = &
               QuadCacheShards(tid) % nFeatureFace - 1
         END IF
       END IF
       entry => newEntry
     END IF

     hasRule = entry % hasRule
     IF (hasRule) THEN
       nPts = entry % nPts
       u => entry % u
       v => entry % v
       w => entry % w
       s => entry % s
       masks => entry % masks
       forceScale => entry % forceScale
     ELSE
       nPts = 0
       NULLIFY(u, v, w, s, masks, forceScale)
     END IF
   END SUBROUTINE GetFeatureFaceQuadrature

!------------------------------------------------------------------------------
!> Graded Duffy quadrature for a triangular boundary face carrying singular
!> trace modes, mapped to the Piola reference triangle. Returns hasRule=.FALSE.
!> when the face has no singular vertex or edge, so the caller can use the
!> standard face rule.
!------------------------------------------------------------------------------
   SUBROUTINE BuildSingularFaceRule(globalIds, n, u, v, w, s, nPts, hasRule, &
       faceCoords, cutoff)
     INTEGER, INTENT(IN) :: globalIds(0:2), n
     REAL(KIND=dp), ALLOCATABLE, INTENT(OUT) :: u(:), v(:), w(:), s(:)
     INTEGER, INTENT(OUT) :: nPts
     LOGICAL, INTENT(OUT) :: hasRule
     REAL(KIND=dp), INTENT(IN), OPTIONAL :: faceCoords(3,3), cutoff
     LOGICAL :: vMask(0:2), eMask(0:2)
     REAL(KIND=dp) :: vNu(0:2), eNu(0:2)
     TYPE(SingularTrianglePiece_t), ALLOCATABLE :: pieces(:)
     REAL(KIND=dp), ALLOCATABLE :: lam(:,:), wr(:)
     REAL(KIND=dp) :: bf(3), nu1, nu2, etaMin
     REAL(KIND=dp) :: subX(3,3), subE1(3), subE2(3), crossSub(3), &
         edgeLenSub, hAltSub
     INTEGER :: kind, nPieces, ipiece, nSub, ip, ip0, a

     CALL SB_GetFaceFeatures(globalIds, vMask, vNu, eMask, eNu)
     CALL SB_TriangleFeaturePieces(vMask, vNu, eMask, eNu, pieces, nPieces)
     hasRule = nPieces > 0
     nPts = 0
     IF (.NOT. hasRule) RETURN

     nPts = nPieces * n * n
     ALLOCATE(u(nPts), v(nPts), w(nPts), s(nPts))
     ip0 = 0
     DO ipiece = 1, nPieces
       kind = pieces(ipiece) % kind
       SELECT CASE (kind)
       CASE (0)
         CALL DuffyTriangleRule(n, 0, 1.0_dp, 1.0_dp, lam, wr, nSub)
       CASE (1)
         etaMin = 1.0_dp
         IF (pieces(ipiece) % nu <= SB_FaceCutoffLimit) THEN
           IF (.NOT. PRESENT(faceCoords) .OR. .NOT. PRESENT(cutoff)) &
               CALL Fatal('SingularQuadrature', &
               'singular face quadrature with nu <= 1/2 requires face '// &
               'coordinates and a physical cutoff')
           IF (.NOT. (cutoff > 0.0_dp)) CALL Fatal('SingularQuadrature', &
               'singular face cutoff must be positive')
           DO a = 1, 3
             subX(:, a) = MATMUL(faceCoords, pieces(ipiece) % map(:, a))
           END DO
           subE1 = subX(:, 2) - subX(:, 1)
           subE2 = subX(:, 3) - subX(:, 1)
           crossSub(1) = subE1(2) * subE2(3) - subE1(3) * subE2(2)
           crossSub(2) = subE1(3) * subE2(1) - subE1(1) * subE2(3)
           crossSub(3) = subE1(1) * subE2(2) - subE1(2) * subE2(1)
           edgeLenSub = SQRT(SUM(subE1 ** 2))
           hAltSub = SQRT(SUM(crossSub ** 2)) / &
               MAX(edgeLenSub, TINY(1.0_dp))
           etaMin = cutoff / MAX(hAltSub, TINY(1.0_dp))
           IF (etaMin >= 1.0_dp) CALL Fatal('SingularQuadrature', &
               'singular face cutoff is not smaller than the face altitude')
           etaMin = MAX(etaMin, 1.0e-30_dp)
         END IF
         IF (pieces(ipiece) % endFeat(1) .OR. pieces(ipiece) % endFeat(2)) THEN
           nu1 = 0.0_dp
           nu2 = 0.0_dp
           IF (pieces(ipiece) % endFeat(1)) nu1 = pieces(ipiece) % endNu(1)
           IF (pieces(ipiece) % endFeat(2)) nu2 = pieces(ipiece) % endNu(2)
           CALL GradedTriangleRule(n, 1, pieces(ipiece) % nu, lam, wr, nSub, &
               nu1, nu2, etaMin=etaMin)
         ELSE
           CALL GradedTriangleRule(n, 1, pieces(ipiece) % nu, lam, wr, nSub, &
               etaMin=etaMin)
         END IF
       CASE (2)
         CALL GradedTriangleRule(n, 2, pieces(ipiece) % nu, lam, wr, nSub)
       CASE DEFAULT
         CALL Fatal('SingularQuadrature', 'invalid face quadrature piece kind')
       END SELECT
       DO ip = 1, nSub
         bf = MATMUL(pieces(ipiece) % map, lam(:, ip))
         u(ip0 + ip) = bf(2) - bf(1)
         v(ip0 + ip) = SQRT(3.0_dp) * bf(3)
         w(ip0 + ip) = 0.0_dp
         s(ip0 + ip) = 2.0_dp * SQRT(3.0_dp) * wr(ip) * &
             pieces(ipiece) % areaScale
       END DO
       ip0 = ip0 + nSub
       DEALLOCATE(lam, wr)
     END DO
   END SUBROUTINE BuildSingularFaceRule

!------------------------------------------------------------------------------
!> Return a cached graded face quadrature rule for singular trace modes. Entries
!> live in a stable pointer pool so callers can keep the returned pointers while
!> other threads add rules.
!------------------------------------------------------------------------------
   SUBROUTINE GetSingularFaceQuadrature(globalIds, n, u, v, w, s, nPts, &
       hasRule, faceCoords, cutoff)
     INTEGER, INTENT(IN) :: globalIds(0:2), n
     REAL(KIND=dp), POINTER, INTENT(OUT) :: u(:), v(:), w(:), s(:)
     INTEGER, INTENT(OUT) :: nPts
     LOGICAL, INTENT(OUT) :: hasRule
     REAL(KIND=dp), INTENT(IN), OPTIONAL :: faceCoords(3,3), cutoff
     LOGICAL :: vMask(0:2), eMask(0:2), match
     REAL(KIND=dp) :: vNu(0:2), eNu(0:2)
     INTEGER(int64) :: vNuKey(0:2), eNuKey(0:2)
     LOGICAL :: needsCutoff
     INTEGER :: q, nPtsTmp, tid
     REAL(KIND=dp), ALLOCATABLE :: uTmp(:), vTmp(:), wTmp(:), sTmp(:)
     TYPE(FaceQuadEntry_t), POINTER :: entry, newEntry, prev, tail
     LOGICAL :: hasRuleTmp

     CALL SB_GetFaceFeatures(globalIds, vMask, vNu, eMask, eNu)
     DO q = 0, 2
       vNuKey(q) = 0_int64
       eNuKey(q) = 0_int64
       IF (vMask(q)) vNuKey(q) = NINT(vNu(q) * 1.0e12_dp, int64)
       IF (eMask(q)) eNuKey(q) = NINT(eNu(q) * 1.0e12_dp, int64)
     END DO
     ! A physical cutoff maps to a different reference strip on each subtriangle.
     needsCutoff = ANY(eMask .AND. (eNu <= SB_FaceCutoffLimit))
     IF (needsCutoff) THEN
       IF (.NOT. PRESENT(faceCoords) .OR. .NOT. PRESENT(cutoff)) &
           CALL Fatal('SingularQuadrature', 'singular face requires coordinates and a physical cutoff')
     END IF

     tid = QuadCacheIndex()
     entry => QuadCacheShards(tid) % face
     DO WHILE (ASSOCIATED(entry))
       match = (entry % n == n) .AND. (entry % version == SB_FeatureVersion)
       IF (match) match = ALL(entry % vMask .EQV. vMask) .AND. &
           ALL(entry % eMask .EQV. eMask)
       IF (match) match = ALL(entry % vNuKey == vNuKey) .AND. &
           ALL(entry % eNuKey == eNuKey)
       IF (match .AND. needsCutoff) THEN
         match = entry % cutoff == cutoff .AND. ALL(entry % coords == faceCoords)
       END IF
       IF (match) EXIT
       entry => entry % next
     END DO
     IF (.NOT. ASSOCIATED(entry)) THEN
       ALLOCATE(newEntry)
       CALL BuildSingularFaceRule(globalIds, n, uTmp, vTmp, wTmp, sTmp, &
           nPtsTmp, hasRuleTmp, faceCoords, cutoff)
       newEntry % n = n
       newEntry % version = SB_FeatureVersion
       newEntry % vMask = vMask
       newEntry % eMask = eMask
       newEntry % vNuKey = vNuKey
       newEntry % eNuKey = eNuKey
       IF (needsCutoff) THEN
         newEntry % cutoff = cutoff
         newEntry % coords = faceCoords
       END IF
       newEntry % hasRule = hasRuleTmp
       newEntry % nPts = nPtsTmp
       IF (hasRuleTmp) THEN
         ALLOCATE(newEntry % u(nPtsTmp), newEntry % v(nPtsTmp), &
             newEntry % w(nPtsTmp), newEntry % s(nPtsTmp))
         newEntry % u = uTmp
         newEntry % v = vTmp
         newEntry % w = wTmp
         newEntry % s = sTmp
         DEALLOCATE(uTmp, vTmp, wTmp, sTmp)
       END IF
       newEntry % next => QuadCacheShards(tid) % face
       QuadCacheShards(tid) % face => newEntry
       QuadCacheShards(tid) % nFace = QuadCacheShards(tid) % nFace + 1
       entry => newEntry
       IF (QuadCacheShards(tid) % nFace > MaxQuadCacheEntries) THEN
         tail => QuadCacheShards(tid) % face
         prev => NULL()
         DO WHILE (ASSOCIATED(tail % next))
           prev => tail
           tail => tail % next
         END DO
         IF (ASSOCIATED(prev)) THEN
           prev % next => NULL()
           IF (ASSOCIATED(tail % u)) DEALLOCATE(tail % u)
           IF (ASSOCIATED(tail % v)) DEALLOCATE(tail % v)
           IF (ASSOCIATED(tail % w)) DEALLOCATE(tail % w)
           IF (ASSOCIATED(tail % s)) DEALLOCATE(tail % s)
           DEALLOCATE(tail)
           QuadCacheShards(tid) % nFace = QuadCacheShards(tid) % nFace - 1
         END IF
       END IF
     END IF

     hasRule = entry % hasRule
     IF (hasRule) THEN
       nPts = entry % nPts
       u => entry % u
       v => entry % v
       w => entry % w
       s => entry % s
     ELSE
       nPts = 0
       NULLIFY(u, v, w, s)
     END IF
   END SUBROUTINE GetSingularFaceQuadrature

!------------------------------------------------------------------------------
!> Release all cached singular quadrature rules.
!------------------------------------------------------------------------------
   SUBROUTINE ClearSingularQuadratures()
     TYPE(TetraQuadEntry_t), POINTER :: tq
     TYPE(SmoothstepQuadEntry_t), POINTER :: sq
     TYPE(FaceQuadEntry_t), POINTER :: fq
     TYPE(FeatureFaceEntry_t), POINTER :: ffq
     INTEGER :: shard

     DO shard = 1, MaxQuadCacheShards
       tq => QuadCacheShards(shard) % feature
       DO WHILE (ASSOCIATED(tq))
         QuadCacheShards(shard) % feature => tq % next
         IF (ASSOCIATED(tq % u)) DEALLOCATE(tq % u)
         IF (ASSOCIATED(tq % v)) DEALLOCATE(tq % v)
         IF (ASSOCIATED(tq % w)) DEALLOCATE(tq % w)
         IF (ASSOCIATED(tq % s)) DEALLOCATE(tq % s)
         IF (ASSOCIATED(tq % forceScale)) DEALLOCATE(tq % forceScale)
         IF (ASSOCIATED(tq % masks)) DEALLOCATE(tq % masks)
         DEALLOCATE(tq)
         tq => QuadCacheShards(shard) % feature
       END DO
       NULLIFY(QuadCacheShards(shard) % feature)
       QuadCacheShards(shard) % nFeature = 0

       sq => QuadCacheShards(shard) % smoothstep
       DO WHILE (ASSOCIATED(sq))
         QuadCacheShards(shard) % smoothstep => sq % next
         IF (ASSOCIATED(sq % u)) DEALLOCATE(sq % u)
         IF (ASSOCIATED(sq % v)) DEALLOCATE(sq % v)
         IF (ASSOCIATED(sq % w)) DEALLOCATE(sq % w)
         IF (ASSOCIATED(sq % s)) DEALLOCATE(sq % s)
         DEALLOCATE(sq)
         sq => QuadCacheShards(shard) % smoothstep
       END DO
       NULLIFY(QuadCacheShards(shard) % smoothstep)
       QuadCacheShards(shard) % nSmoothstep = 0

       fq => QuadCacheShards(shard) % face
       DO WHILE (ASSOCIATED(fq))
         QuadCacheShards(shard) % face => fq % next
         IF (ASSOCIATED(fq % u)) DEALLOCATE(fq % u)
         IF (ASSOCIATED(fq % v)) DEALLOCATE(fq % v)
         IF (ASSOCIATED(fq % w)) DEALLOCATE(fq % w)
         IF (ASSOCIATED(fq % s)) DEALLOCATE(fq % s)
         DEALLOCATE(fq)
         fq => QuadCacheShards(shard) % face
       END DO
       NULLIFY(QuadCacheShards(shard) % face)
       QuadCacheShards(shard) % nFace = 0

       ffq => QuadCacheShards(shard) % featureFace
       DO WHILE (ASSOCIATED(ffq))
         QuadCacheShards(shard) % featureFace => ffq % next
         IF (ASSOCIATED(ffq % u)) DEALLOCATE(ffq % u)
         IF (ASSOCIATED(ffq % v)) DEALLOCATE(ffq % v)
         IF (ASSOCIATED(ffq % w)) DEALLOCATE(ffq % w)
         IF (ASSOCIATED(ffq % s)) DEALLOCATE(ffq % s)
         IF (ASSOCIATED(ffq % forceScale)) DEALLOCATE(ffq % forceScale)
         IF (ASSOCIATED(ffq % masks)) DEALLOCATE(ffq % masks)
         DEALLOCATE(ffq)
         ffq => QuadCacheShards(shard) % featureFace
       END DO
       NULLIFY(QuadCacheShards(shard) % featureFace)
       QuadCacheShards(shard) % nFeatureFace = 0
     END DO
   END SUBROUTINE ClearSingularQuadratures

!------------------------------------------------------------------------------
!> Let the singular basis release these caches when features are cleared.
!------------------------------------------------------------------------------
   SUBROUTINE RegisterSingularQuadratureCleanup()
     CALL SB_SetQuadCleanup(ClearSingularQuadratures)
   END SUBROUTINE RegisterSingularQuadratureCleanup

END MODULE SingularQuadrature

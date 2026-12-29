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
! *****************************************************************************/
!--------------------------------------------------------------------------------
!> Additive singular tetrahedral H(curl) basis functions of Elkin et al.,
!> arXiv:2606.18140, together with a graded Duffy reference-element quadrature.
!> Vertex indices in this module are 0-based (0..3) to follow the paper.
!--------------------------------------------------------------------------------
MODULE SingularEdgeBasis

  USE, INTRINSIC :: iso_fortran_env, ONLY: dp => real64, int64 => int64
  USE Messages, ONLY : Fatal
  USE Integration, ONLY : GaussPointsTetra, GaussIntegrationPoints_t
  USE Types, ONLY : Mesh_t, Element_t
  IMPLICIT NONE
  PRIVATE

  INTEGER, PARAMETER, PUBLIC :: SB_NODE_GRAD = 1, SB_NODE_ROT = 2, &
      SB_EDGE_GRAD = 3, SB_EDGE_ROT = 4
  INTEGER, PARAMETER, PUBLIC :: SB_ORTH_EDGE_NODE = 1, &
      SB_ORTH_FACE_NODE = 2, SB_ORTH_FACE_EDGE = 3, &
      SB_ORTH_VOLUME_NODE = 4, SB_ORTH_VOLUME_EDGE = 5
  INTEGER, PARAMETER :: SB_ORTH_VERTEX_POINTS = 24
  INTEGER, PARAMETER :: SB_ORTH_EDGE_POINTS = 30
  INTEGER, PARAMETER :: SB_MAX_ENDPOINT_POWER = 8
  INTEGER, PARAMETER :: SB_MAX_GRADE_POWER = 8

  INTEGER, PARAMETER :: EDGE_ENDS(2,6) = RESHAPE( &
      [0,1, 0,2, 0,3, 1,2, 1,3, 2,3], [2,6])
  INTEGER, PARAMETER :: FACE_VERTS(3,4) = RESHAPE( &
      [0,1,2, 0,1,3, 0,2,3, 1,2,3], [3,4])
  INTEGER, PARAMETER :: ELMER_EDGE_ENDS(2,6) = RESHAPE( &
      [0,1, 1,2, 0,2, 0,3, 1,3, 2,3], [2,6])
  INTEGER, PARAMETER :: ELMER_FACE_VERTS(3,4) = RESHAPE( &
      [0,1,2, 0,1,3, 1,2,3, 0,2,3], [3,4])

  ! The squared edge trace has a logarithmic divergence at nu = 1/2.
  REAL(dp), PARAMETER, PUBLIC :: SB_FaceCutoffLimit = 0.5_dp + 0.5e-9_dp
  LOGICAL :: SB_Active = .FALSE.
  INTEGER :: SB_SolverId = -1
  INTEGER, PUBLIC :: SB_FeatureVersion = 0
  LOGICAL :: SB_PhiActive = .FALSE.
  LOGICAL :: SB_PhiBoundaryActive = .FALSE.
  LOGICAL :: SB_PhiCountsEnabled = .FALSE.
  INTEGER :: SB_PhiSolverId = -1
  INTEGER :: SB_Order = 0
  REAL(dp) :: SB_Nu = 0.0_dp
  INTEGER :: SB_NVert = 0, SB_NEdge = 0
  INTEGER, ALLOCATABLE :: SB_VertIds(:)
  REAL(dp), ALLOCATABLE :: SB_VertNu(:)
  INTEGER, ALLOCATABLE :: SB_EdgeIds(:,:)
  REAL(dp), ALLOCATABLE :: SB_EdgeNu(:)
  INTEGER :: SB_MixedGrade = 3

  TYPE :: SB_Config_t
    INTEGER :: solverId = -1
    LOGICAL :: active = .FALSE.
    INTEGER :: order = 0
    REAL(dp) :: nu = 0.0_dp
    INTEGER :: mixedGrade = 3
    INTEGER :: nVert = 0, nEdge = 0
    INTEGER, ALLOCATABLE :: vertIds(:)
    REAL(dp), ALLOCATABLE :: vertNu(:)
    INTEGER, ALLOCATABLE :: edgeIds(:,:)
    REAL(dp), ALLOCATABLE :: edgeNu(:)
    INTEGER :: version = 0
    LOGICAL :: orth = .FALSE.
    LOGICAL :: phiActive = .FALSE.
    LOGICAL :: phiCounts = .FALSE.
    LOGICAL :: phiOnly = .FALSE.
    LOGICAL :: phiBoundary = .FALSE.
    INTEGER :: nPhiLinks = 0
    INTEGER, ALLOCATABLE :: phiLinks(:)
    TYPE(Mesh_t), POINTER :: mesh => NULL()
    INTEGER :: nEdges = 0, nFaces = 0, nBulk = 0
    INTEGER, ALLOCATABLE :: edgeSB(:), faceSB(:), elemSB(:)
    INTEGER, ALLOCATABLE :: edgePhi(:), facePhi(:), elemPhi(:)
    INTEGER :: maxSBEdge = 0, maxSBFace = 0, maxSBBubble = 0
    INTEGER :: maxPhiEdge = 0, maxPhiFace = 0, maxPhiBubble = 0
  END TYPE SB_Config_t
  TYPE(SB_Config_t), ALLOCATABLE, TARGET :: SB_Configs(:)
  INTEGER :: SB_NConfigs = 0
  INTEGER :: SB_ActiveConfig = 0
  INTEGER :: SB_NextVersion = 0

  LOGICAL :: SB_OrthActive = .FALSE.
  TYPE :: SB_OrthEntry_t
    INTEGER :: order = -1
    INTEGER(int64) :: nuKey = 0_int64
    INTEGER :: QSize(5) = 0
    REAL(dp), ALLOCATABLE :: QMat(:,:,:)
  END TYPE SB_OrthEntry_t
  TYPE(SB_OrthEntry_t), TARGET, ALLOCATABLE :: SB_OrthCache(:)
  INTEGER :: SB_OrthCount = 0
  LOGICAL :: SB_OrthLocked = .FALSE.

  ABSTRACT INTERFACE
    SUBROUTINE SB_QuadCleanupProc()
    END SUBROUTINE SB_QuadCleanupProc
  END INTERFACE
  PROCEDURE(SB_QuadCleanupProc), POINTER :: SB_QuadCleanup => NULL()

  PUBLIC :: SingularDescriptor_t
  PUBLIC :: SingularTrianglePiece_t
  PUBLIC :: SingularBasisCount
  PUBLIC :: EnumerateSingularBasis
  PUBLIC :: EvaluateStandardBasis
  PUBLIC :: EvaluateSingularBasis
  PUBLIC :: GradedDuffyRule
  PUBLIC :: DuffyTriangleRule
  PUBLIC :: GradedTriangleRule
  PUBLIC :: SB_SetFeatures
  PUBLIC :: SB_SetPhiFeatures
  PUBLIC :: SB_ClearFeatures
  PUBLIC :: SB_RegisterSolver, SB_ActivateSolver, SB_UnregisterSolver
  PUBLIC :: SB_LinkPhiOnly, SB_IsPhiOnlyFor, SB_HasSolverConfig
  PUBLIC :: SB_IsActive, SB_IsActiveFor
  PUBLIC :: SB_SetSolverId
  PUBLIC :: SB_GetOrder
  PUBLIC :: SB_GetNu
  PUBLIC :: SB_VertexExponent, SB_EdgeExponent
  PUBLIC :: SB_ElementHasMixedNu, SB_GetMixedGrade
  PUBLIC :: SB_EntityCountsElmer
  PUBLIC :: SB_EnumerateElmerDescriptors
  PUBLIC :: SB_ElementMasksElmer
  PUBLIC :: SB_HasVertex
  PUBLIC :: SB_HasEdge
  PUBLIC :: SB_FaceExtraCount
  PUBLIC :: SB_EnumerateFaceDescriptors
  PUBLIC :: SB_PhiIsActive, SB_PhiIsActiveFor
  PUBLIC :: SB_SetPhiSolverId
  PUBLIC :: SB_SetPhiBoundary, SB_PhiBoundaryIsActiveFor
  PUBLIC :: SB_EnumerateFacePhiDescriptors
  PUBLIC :: SB_PhiEdgeCount
  PUBLIC :: SB_PhiFaceCount
  PUBLIC :: SB_PhiEntityCountsElmer
  PUBLIC :: SB_EnumerateElmerPhiDescriptors
  PUBLIC :: EvalPhi
  PUBLIC :: SB_EvaluatePhiBasis
  PUBLIC :: SB_SetOrthogonalize, SB_IsOrthogonalized
  PUBLIC :: SB_GetOrthogonalTransfer, SB_ApplyOrthogonalization
  PUBLIC :: SB_OrthBlockType, SB_OrthBlockSize
  PUBLIC :: SB_GetFaceFeatures, SB_TriangleFeaturePieces
  PUBLIC :: SB_FaceNeedsCutoff
  PUBLIC :: SB_ClassPairRule, GaussJacobi01Both
  PUBLIC :: SB_ClassPairPointCount
  PUBLIC :: SB_FaceClassPairRule, SB_FaceClassPairPointCount
  PUBLIC :: SB_PolyQuadrature, SB_PolyQuadraturePointCount
  PUBLIC :: SB_SetQuadCleanup
  PUBLIC :: SB_ElementFeatureClasses
  PUBLIC :: SB_EvaluateSingularBasisMasked
  PUBLIC :: SB_EvaluatePhiBasisMasked
  PUBLIC :: SB_PolyClassBit, SB_VertexClassBit, SB_EdgeClassBit
  PUBLIC :: SB_ParseFeatureLine

  INTEGER, PARAMETER, PUBLIC :: SB_CLASS_POLY = 0, &
      SB_CLASS_VERTEX = 1, SB_CLASS_EDGE = 2

  TYPE :: SingularDescriptor_t
    INTEGER :: family = 0
    INTEGER :: i = 0, j = 0, k = 0, l = 0
    INTEGER :: a = 0, b = 0, c = 0, d = 0
    INTEGER :: m = 0
    REAL(dp) :: nu = 0.0_dp
  END TYPE SingularDescriptor_t

  TYPE :: SingularTrianglePiece_t
    REAL(dp) :: map(3,3) = 0.0_dp
    REAL(dp) :: areaScale = 1.0_dp
    INTEGER :: kind = 0
    REAL(dp) :: nu = 0.0_dp
    LOGICAL :: endFeat(2) = .FALSE.
    REAL(dp) :: endNu(2) = 0.0_dp
  END TYPE SingularTrianglePiece_t

CONTAINS

  PURE INTEGER FUNCTION FactInt(n)
    INTEGER, INTENT(IN) :: n
    INTEGER :: q
    FactInt = 1
    DO q = 2, n
      FactInt = FactInt * q
    END DO
  END FUNCTION FactInt

!------------------------------------------------------------------------------
!> Radial grading power for an exponent nu. nu <= 1/2 needs no power grading.
!------------------------------------------------------------------------------
  PURE INTEGER FUNCTION SB_GradePower(nu)
    REAL(dp), INTENT(IN) :: nu
    REAL(dp) :: alpha
    alpha = 2.0_dp * nu - 1.0_dp
    IF (alpha <= 1.0e-12_dp) THEN
      SB_GradePower = 1
    ELSE
      SB_GradePower = MAX(1, CEILING(1.0_dp / alpha - 1.0e-12_dp))
    END IF
  END FUNCTION SB_GradePower

!------------------------------------------------------------------------------
!> Bounded radial grading power for the orthogonalization collapse rules.
!> It follows the singular exponent instead of a fixed nu = 2/3 value.
!------------------------------------------------------------------------------
  PURE INTEGER FUNCTION SB_OrthMapBeta(nu)
    REAL(dp), INTENT(IN) :: nu
    IF (nu > 0.0_dp .AND. nu < 1.0_dp) THEN
      SB_OrthMapBeta = MAX(2, MIN(SB_MAX_GRADE_POWER, SB_GradePower(nu)))
    ELSE
      SB_OrthMapBeta = 3
    END IF
  END FUNCTION SB_OrthMapBeta

!------------------------------------------------------------------------------
!> Generalized smoothstep and derivative with vanishing derivatives of order
!> p0-1 and p1-1 at 0 and 1. For p0=p1=2 this is 3t^2 - 2t^3.
!------------------------------------------------------------------------------
  PURE FUNCTION BetaStep(t, p0, p1) RESULT(v)
    REAL(dp), INTENT(IN) :: t
    INTEGER, INTENT(IN) :: p0, p1
    REAL(dp) :: v, c, b, term, tp
    INTEGER :: k
    IF (t <= 0.0_dp) THEN
      v = 0.0_dp
      RETURN
    ELSE IF (t >= 1.0_dp) THEN
      v = 1.0_dp
      RETURN
    ELSE IF (t > 0.5_dp) THEN
      v = 1.0_dp - BetaStep(1.0_dp - t, p1, p0)
      RETURN
    END IF
    c = REAL(p0, dp)
    DO k = 1, p1 - 1
      c = c * REAL(p0 + k, dp) / REAL(k, dp)
    END DO
    b = 1.0_dp
    tp = t ** p0
    v = 0.0_dp
    DO k = 0, p1 - 1
      term = b * tp / REAL(p0 + k, dp)
      IF (MOD(k, 2) == 0) THEN
        v = v + term
      ELSE
        v = v - term
      END IF
      b = b * REAL(p1 - 1 - k, dp) / REAL(k + 1, dp)
      tp = tp * t
    END DO
    v = c * v
  END FUNCTION BetaStep

  PURE FUNCTION BetaStepDeriv(t, p0, p1) RESULT(v)
    REAL(dp), INTENT(IN) :: t
    INTEGER, INTENT(IN) :: p0, p1
    REAL(dp) :: v, c
    INTEGER :: k
    IF (t <= 0.0_dp .OR. t >= 1.0_dp) THEN
      v = 0.0_dp
      RETURN
    END IF
    c = REAL(p0, dp)
    DO k = 1, p1 - 1
      c = c * REAL(p0 + k, dp) / REAL(k, dp)
    END DO
    v = c * t ** (p0 - 1) * (1.0_dp - t) ** (p1 - 1)
  END FUNCTION BetaStepDeriv

  PURE INTEGER FUNCTION SB_EndpointPower(nu)
    REAL(dp), INTENT(IN) :: nu
    IF (nu > 0.0_dp .AND. nu < 1.0_dp) THEN
      SB_EndpointPower = MIN(SB_MAX_ENDPOINT_POWER, &
          MAX(2, SB_GradePower(nu)))
    ELSE
      SB_EndpointPower = 2
    END IF
  END FUNCTION SB_EndpointPower

  PURE SUBROUTINE LagrR(x, a, m, val, der)
    REAL(dp), INTENT(IN) :: x
    INTEGER, INTENT(IN) :: a, m
    REAL(dp), INTENT(OUT) :: val, der
    INTEGER :: q
    REAL(dp) :: fac, inv
    val = 1.0_dp
    der = 0.0_dp
    DO q = 0, a - 1
      fac = m * x - REAL(q, dp)
      der = der * fac + val * m
      val = val * fac
    END DO
    inv = 1.0_dp / REAL(FactInt(a), dp)
    val = val * inv
    der = der * inv
  END SUBROUTINE LagrR

  PURE SUBROUTINE LagrRhat(x, a, m, val, der)
    REAL(dp), INTENT(IN) :: x
    INTEGER, INTENT(IN) :: a, m
    REAL(dp), INTENT(OUT) :: val, der
    INTEGER :: q
    REAL(dp) :: fac, inv
    IF (a <= 1) THEN
      val = 1.0_dp
      der = 0.0_dp
      RETURN
    END IF
    val = 1.0_dp
    der = 0.0_dp
    DO q = 1, a - 1
      fac = m * x - REAL(q, dp)
      der = der * fac + val * m
      val = val * fac
    END DO
    inv = 1.0_dp / REAL(FactInt(a - 1), dp)
    val = val * inv
    der = der * inv
  END SUBROUTINE LagrRhat

  PURE SUBROUTINE EvalPolyProduct(xi, nodes, indices, shifted, m, aval, da)
    REAL(dp), INTENT(IN) :: xi(0:3)
    INTEGER, INTENT(IN) :: nodes(4), indices(4)
    LOGICAL, INTENT(IN) :: shifted(4)
    INTEGER, INTENT(IN) :: m
    REAL(dp), INTENT(OUT) :: aval, da(0:3)
    REAL(dp) :: v(4), d(4), prod
    INTEGER :: q, r
    DO q = 1, 4
      IF (shifted(q)) THEN
        CALL LagrRhat(xi(nodes(q)), indices(q), m, v(q), d(q))
      ELSE
        CALL LagrR(xi(nodes(q)), indices(q), m, v(q), d(q))
      END IF
    END DO
    aval = v(1) * v(2) * v(3) * v(4)
    da = 0.0_dp
    DO q = 1, 4
      prod = d(q)
      DO r = 1, 4
        IF (r /= q) prod = prod * v(r)
      END DO
      da(nodes(q)) = prod
    END DO
  END SUBROUTINE EvalPolyProduct

  PURE FUNCTION CrossProd(a, b) RESULT(c)
    REAL(dp), INTENT(IN) :: a(3), b(3)
    REAL(dp) :: c(3)
    c(1) = a(2) * b(3) - a(3) * b(2)
    c(2) = a(3) * b(1) - a(1) * b(3)
    c(3) = a(1) * b(2) - a(2) * b(1)
  END FUNCTION CrossProd

  PURE SUBROUTINE EvalDesc(desc, xi, gxi, val, curl)
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc
    REAL(dp), INTENT(IN) :: xi(0:3), gxi(0:3,3)
    REAL(dp), INTENT(OUT) :: val(3), curl(3)
    REAL(dp) :: nu, aa, da(0:3), bval, db(0:3), dphi(0:3), base, wgt, pw
    REAL(dp) :: wi(3), curlw(3), grada(3), gradb(3), gradab(3), w(3)
    INTEGER :: i, j, k, l, nodes(4), q, r
    LOGICAL :: shifted(4)

    IF (desc%nu > 0.0_dp) THEN
      nu = desc%nu
    ELSE
      nu = SB_Nu
    END IF
    i = desc%i; j = desc%j; k = desc%k; l = desc%l
    nodes = [i, j, k, l]
    db = 0.0_dp
    val = 0.0_dp
    curl = 0.0_dp

    SELECT CASE (desc%family)
    CASE (SB_NODE_GRAD)
      shifted = [.TRUE., .TRUE., .FALSE., .FALSE.]
      CALL EvalPolyProduct(xi, nodes, [desc%a, desc%b, desc%c, desc%d], &
          shifted, desc%m, aa, da)
      base = MAX(1.0_dp - xi(i), 0.0_dp)
      IF (base > 0.0_dp) THEN
        pw = base**(nu - 1.0_dp)
        bval = xi(j) * (1.0_dp - pw)
        db(i) = xi(j) * (nu - 1.0_dp) * base**(nu - 2.0_dp)
        db(j) = 1.0_dp - pw
      ELSE
        bval = xi(j)
        db(j) = 1.0_dp
      END IF
      dphi = da * bval + aa * db
      DO q = 1, 3
        val(q) = SUM(dphi(0:3) * gxi(0:3, q))
      END DO
    CASE (SB_EDGE_GRAD)
      shifted = [.TRUE., .TRUE., .TRUE., .FALSE.]
      CALL EvalPolyProduct(xi, nodes, [desc%a, desc%b, desc%c, desc%d], &
          shifted, desc%m, aa, da)
      base = MAX(1.0_dp - xi(i) - xi(j), 0.0_dp)
      IF (base > 0.0_dp) THEN
        wgt = 1.0_dp - base**(nu - 1.0_dp)
        bval = xi(i) * xi(j) * xi(k) * wgt
        pw = xi(i) * xi(j) * xi(k) * (nu - 1.0_dp) * &
            base**(nu - 2.0_dp)
        db(i) = xi(j) * xi(k) * wgt + pw
        db(j) = xi(i) * xi(k) * wgt + pw
        db(k) = xi(i) * xi(j) * wgt
      ELSE
        bval = 0.0_dp
      END IF
      dphi = da * bval + aa * db
      DO q = 1, 3
        val(q) = SUM(dphi(0:3) * gxi(0:3, q))
      END DO
    CASE (SB_NODE_ROT)
      shifted = [.TRUE., .TRUE., .TRUE., .FALSE.]
      CALL EvalPolyProduct(xi, nodes, [desc%a, desc%b, desc%c, desc%d], &
          shifted, desc%m, aa, da)
      base = MAX(1.0_dp - xi(i), 0.0_dp)
      IF (base > 0.0_dp) THEN
        bval = base**nu - 1.0_dp
        db(i) = -nu * base**(nu - 1.0_dp)
      ELSE
        bval = -1.0_dp
      END IF
      wi = xi(k) * gxi(j,:) - xi(j) * gxi(k,:)
      curlw = 2.0_dp * CrossProd(gxi(k,:), gxi(j,:))
      DO r = 1, 3
        grada(r) = SUM(da(0:3) * gxi(0:3, r))
        gradb(r) = SUM(db(0:3) * gxi(0:3, r))
      END DO
      w = bval * grada + aa * gradb
      val = aa * bval * wi
      curl = aa * bval * curlw + CrossProd(w, wi)
    CASE (SB_EDGE_ROT)
      shifted = [.TRUE., .TRUE., .TRUE., .TRUE.]
      CALL EvalPolyProduct(xi, nodes, [desc%a, desc%b, desc%c, desc%d], &
          shifted, desc%m, aa, da)
      base = MAX(1.0_dp - xi(i) - xi(j), 0.0_dp)
      IF (base > 0.0_dp) THEN
        wgt = base**nu - 1.0_dp
        bval = xi(i) * xi(j) * wgt
        pw = xi(i) * xi(j) * (-nu) * base**(nu - 1.0_dp)
        db(i) = xi(j) * wgt + pw
        db(j) = xi(i) * wgt + pw
      ELSE
        bval = 0.0_dp
      END IF
      wi = xi(l) * gxi(k,:) - xi(k) * gxi(l,:)
      curlw = 2.0_dp * CrossProd(gxi(l,:), gxi(k,:))
      DO r = 1, 3
        grada(r) = SUM(da(0:3) * gxi(0:3, r))
        gradb(r) = SUM(db(0:3) * gxi(0:3, r))
      END DO
      w = bval * grada + aa * gradb
      val = aa * bval * wi
      curl = aa * bval * curlw + CrossProd(w, wi)
    END SELECT
  END SUBROUTINE EvalDesc

!------------------------------------------------------------------------------
!> Scalar H1 potential Phi whose gradient is the singular gradient descriptor.
!------------------------------------------------------------------------------
  PURE SUBROUTINE EvalPhi(desc, nu, xi, gxi, val, grad)
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc
    REAL(dp), INTENT(IN) :: nu, xi(0:3), gxi(0:3,3)
    REAL(dp), INTENT(OUT) :: val, grad(3)
    REAL(dp) :: nuUse, aa, da(0:3), bval, db(0:3), dphi(0:3), base, wgt, pw
    INTEGER :: i, j, k, l, nodes(4), q
    LOGICAL :: shifted(4)

    IF (desc%nu > 0.0_dp) THEN
      nuUse = desc%nu
    ELSE
      nuUse = nu
    END IF
    i = desc%i; j = desc%j; k = desc%k; l = desc%l
    nodes = [i, j, k, l]
    db = 0.0_dp
    val = 0.0_dp
    grad = 0.0_dp
    SELECT CASE (desc%family)
    CASE (SB_NODE_GRAD)
      shifted = [.TRUE., .TRUE., .FALSE., .FALSE.]
      CALL EvalPolyProduct(xi, nodes, [desc%a, desc%b, desc%c, desc%d], &
          shifted, desc%m, aa, da)
      base = MAX(1.0_dp - xi(i), 0.0_dp)
      IF (base > 0.0_dp) THEN
        pw = base**(nuUse - 1.0_dp)
        bval = xi(j) * (1.0_dp - pw)
        db(i) = xi(j) * (nuUse - 1.0_dp) * base**(nuUse - 2.0_dp)
        db(j) = 1.0_dp - pw
      ELSE
        bval = xi(j)
        db(j) = 1.0_dp
      END IF
    CASE (SB_EDGE_GRAD)
      shifted = [.TRUE., .TRUE., .TRUE., .FALSE.]
      CALL EvalPolyProduct(xi, nodes, [desc%a, desc%b, desc%c, desc%d], &
          shifted, desc%m, aa, da)
      base = MAX(1.0_dp - xi(i) - xi(j), 0.0_dp)
      IF (base > 0.0_dp) THEN
        wgt = 1.0_dp - base**(nuUse - 1.0_dp)
        bval = xi(i) * xi(j) * xi(k) * wgt
        pw = xi(i) * xi(j) * xi(k) * (nuUse - 1.0_dp) * &
            base**(nuUse - 2.0_dp)
        db(i) = xi(j) * xi(k) * wgt + pw
        db(j) = xi(i) * xi(k) * wgt + pw
        db(k) = xi(i) * xi(j) * wgt
      ELSE
        bval = 0.0_dp
      END IF
    CASE DEFAULT
      RETURN
    END SELECT
    val = aa * bval
    dphi = da * bval + aa * db
    DO q = 1, 3
      grad(q) = SUM(dphi(0:3) * gxi(0:3, q))
    END DO
  END SUBROUTINE EvalPhi

!------------------------------------------------------------------------------
!> Split a scalar potential Phi into its polynomial and singular components.
!------------------------------------------------------------------------------
  PURE SUBROUTINE EvalPhiSplit(desc, nu, xi, gxi, pval, pgrad, sval, sgrad)
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc
    REAL(dp), INTENT(IN) :: nu, xi(0:3), gxi(0:3,3)
    REAL(dp), INTENT(OUT) :: pval, pgrad(3), sval, sgrad(3)
    REAL(dp) :: val, grad(3), poly, grada(3), gprod(3), tmp
    INTEGER :: q, i

    CALL EvalPhi(desc, nu, xi, gxi, val, grad)
    SELECT CASE (desc%family)
    CASE (SB_NODE_GRAD)
      BLOCK
        REAL(dp) :: aa, da(0:3), dval(0:3)
        INTEGER :: j, k, l, nodes(4)
        LOGICAL :: shifted(4)
        i = desc%i; j = desc%j; k = desc%k; l = desc%l
        nodes = [i, j, k, l]
        shifted = [.TRUE., .TRUE., .FALSE., .FALSE.]
        CALL EvalPolyProduct(xi, nodes, [desc%a, desc%b, desc%c, desc%d], &
            shifted, desc%m, aa, da)
        poly = aa * xi(j)
        DO q = 1, 3
          grada(q) = SUM(da(0:3) * gxi(0:3, q))
          gprod(q) = grada(q) * xi(j) + aa * gxi(j, q)
        END DO
      END BLOCK
    CASE (SB_EDGE_GRAD)
      BLOCK
        REAL(dp) :: aa, da(0:3), prod
        INTEGER :: j, k, l, nodes(4)
        LOGICAL :: shifted(4)
        i = desc%i; j = desc%j; k = desc%k; l = desc%l
        nodes = [i, j, k, l]
        shifted = [.TRUE., .TRUE., .TRUE., .FALSE.]
        CALL EvalPolyProduct(xi, nodes, [desc%a, desc%b, desc%c, desc%d], &
            shifted, desc%m, aa, da)
        prod = xi(i) * xi(j) * xi(k)
        poly = aa * prod
        DO q = 1, 3
          grada(q) = SUM(da(0:3) * gxi(0:3, q))
          gprod(q) = grada(q) * prod + aa * (xi(j) * xi(k) * gxi(i, q) + &
              xi(i) * xi(k) * gxi(j, q) + xi(i) * xi(j) * gxi(k, q))
        END DO
      END BLOCK
    CASE DEFAULT
      pval = 0.0_dp; pgrad = 0.0_dp; sval = val; sgrad = grad
      RETURN
    END SELECT
    pval = poly
    pgrad = gprod
    sval = val - poly
    sgrad = grad - gprod
  END SUBROUTINE EvalPhiSplit
  SUBROUTINE SB_EvaluatePhiBasis(desc, nDesc, nu, xi, gxi, vals, grads)
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc(:)
    INTEGER, INTENT(IN) :: nDesc
    REAL(dp), INTENT(IN) :: nu, xi(0:3), gxi(0:3,3)
    REAL(dp), INTENT(OUT), OPTIONAL :: vals(nDesc)
    REAL(dp), INTENT(OUT) :: grads(3,nDesc)
    TYPE(SingularDescriptor_t) :: d
    INTEGER :: q
    REAL(dp) :: val
    DO q = 1, nDesc
      d = desc(q)
      IF (d%nu <= 0.0_dp) d%nu = nu
      CALL EvalPhi(d, nu, xi, gxi, val, grads(:, q))
      IF (PRESENT(vals)) vals(q) = val
    END DO
  END SUBROUTINE SB_EvaluatePhiBasis

  PURE INTEGER FUNCTION StandardBasisCount(p)
    INTEGER, INTENT(IN) :: p
    SELECT CASE (p)
    CASE (1)
      StandardBasisCount = 6
    CASE (2)
      StandardBasisCount = 20
    CASE DEFAULT
      StandardBasisCount = 0
    END SELECT
  END FUNCTION StandardBasisCount

  PURE INTEGER FUNCTION SingularBasisCount(orderS)
    INTEGER, INTENT(IN) :: orderS
    INTEGER :: s, nodeCount, edgeCount
    s = orderS
    IF (s < 1) THEN
      SingularBasisCount = 0
      RETURN
    END IF
    nodeCount = 3 * s + 3 * s * (s - 1) / 2 + s * (s - 1) * (s - 2) / 6 + &
        3 * s * (s + 1) / 2 + (s + 1) * s * (s - 1) / 3
    edgeCount = s * (s + 1) + (s + 1) * s * (s - 1) / 6 + &
        (s + 2) * (s + 1) * s / 6
    SingularBasisCount = 4 * nodeCount + 6 * edgeCount
  END FUNCTION SingularBasisCount

  SUBROUTINE SortIntByRank(n, items, rank, sorted)
    INTEGER, INTENT(IN) :: n, items(n), rank(0:3)
    INTEGER, INTENT(OUT) :: sorted(n)
    INTEGER :: q, r, key
    sorted = items
    DO q = 2, n
      key = sorted(q)
      r = q - 1
      DO WHILE (r >= 1)
        IF (rank(sorted(r)) <= rank(key)) EXIT
        sorted(r + 1) = sorted(r)
        r = r - 1
      END DO
      sorted(r + 1) = key
    END DO
  END SUBROUTINE SortIntByRank

  SUBROUTINE AddDescriptor(desc, n, family, i, j, k, l, a, b, c, d, m)
    TYPE(SingularDescriptor_t), ALLOCATABLE, INTENT(INOUT) :: desc(:)
    INTEGER, INTENT(INOUT) :: n
    INTEGER, INTENT(IN) :: family, i, j, k, l, a, b, c, d, m
    TYPE(SingularDescriptor_t), ALLOCATABLE :: tmp(:)
    IF (n >= SIZE(desc)) THEN
      ALLOCATE(tmp(2 * SIZE(desc)))
      tmp(1:n) = desc(1:n)
      CALL MOVE_ALLOC(tmp, desc)
    END IF
    n = n + 1
    desc(n) = SingularDescriptor_t(family, i, j, k, l, a, b, c, d, m)
  END SUBROUTINE AddDescriptor

  SUBROUTINE AddCompositions3(desc, n, family, i, j, k, l, m, total)
    TYPE(SingularDescriptor_t), ALLOCATABLE, INTENT(INOUT) :: desc(:)
    INTEGER, INTENT(INOUT) :: n
    INTEGER, INTENT(IN) :: family, i, j, k, l, m, total
    INTEGER :: a, b, c
    DO a = 1, total - 2
      DO b = 1, total - a - 1
        c = total - a - b
        CALL AddDescriptor(desc, n, family, i, j, k, l, a, b, c, 0, m)
      END DO
    END DO
  END SUBROUTINE AddCompositions3

  SUBROUTINE AddCompositions4(desc, n, family, i, j, k, l, m, total)
    TYPE(SingularDescriptor_t), ALLOCATABLE, INTENT(INOUT) :: desc(:)
    INTEGER, INTENT(INOUT) :: n
    INTEGER, INTENT(IN) :: family, i, j, k, l, m, total
    INTEGER :: a, b, c, d
    DO a = 1, total - 3
      DO b = 1, total - a - 2
        DO c = 1, total - a - b - 1
          d = total - a - b - c
          CALL AddDescriptor(desc, n, family, i, j, k, l, a, b, c, d, m)
        END DO
      END DO
    END DO
  END SUBROUTINE AddCompositions4

!------------------------------------------------------------------------------
!> Enumerate the singular descriptors of order s for selected vertices/edges.
!------------------------------------------------------------------------------
  SUBROUTINE EnumerateSingularBasis(orderS, singularVertices, singularEdges, &
      vertexOrder, desc, nDesc, vertexNu, edgeNu)
    INTEGER, INTENT(IN) :: orderS
    LOGICAL, INTENT(IN) :: singularVertices(0:3), singularEdges(0:5)
    INTEGER, INTENT(IN) :: vertexOrder(0:3)
    TYPE(SingularDescriptor_t), ALLOCATABLE, INTENT(OUT) :: desc(:)
    INTEGER, INTENT(OUT) :: nDesc
    REAL(dp), INTENT(IN), OPTIONAL :: vertexNu(0:3), edgeNu(0:5)

    INTEGER :: rank(0:3), s, maxDesc
    INTEGER :: i, j, k, l, q, r, other, nOthers, others(3), tmp(3)
    INTEGER :: fj(3), fk(3), fl(3), nf, orderFace(3), qsort, rsort, key
    INTEGER :: edgeI(6), edgeJ(6), nEdge, ei, ej, rem(2), k0, l0
    INTEGER :: third(2), opp(2), a, b, c, e

    nDesc = 0
    ALLOCATE(desc(1))
    desc(1) = SingularDescriptor_t()
    IF (orderS < 1) RETURN
    s = orderS
    maxDesc = MAX(1, SingularBasisCount(s))
    DEALLOCATE(desc)
    ALLOCATE(desc(maxDesc))

    DO q = 0, 3
      rank(vertexOrder(q)) = q
    END DO

    ! Node-singular sets.
    DO i = 0, 3
      IF (.NOT. singularVertices(i)) CYCLE

      nOthers = 0
      DO q = 0, 3
        IF (q /= i) THEN
          nOthers = nOthers + 1
          others(nOthers) = q
        END IF
      END DO
      tmp = others
      CALL SortIntByRank(3, tmp, rank, others)

      ! Gradient edge functions.
      DO q = 1, 3
        j = others(q)
        nOthers = 0
        DO r = 1, 3
          IF (others(r) /= j) THEN
            nOthers = nOthers + 1
            rem(nOthers) = others(r)
          END IF
        END DO
        k = rem(1); l = rem(2)
        DO a = 1, s
          b = s + 1 - a
          CALL AddDescriptor(desc, nDesc, SB_NODE_GRAD, i, j, k, l, &
              a, b, 0, 0, s + 1)
        END DO
      END DO

      ! Gradient face functions and face list.
      nf = 0
      DO q = 1, 4
        IF (ALL(FACE_VERTS(:, q) /= i)) CYCLE
        nOthers = 0
        DO r = 1, 3
          IF (FACE_VERTS(r, q) /= i) THEN
            nOthers = nOthers + 1
            tmp(nOthers) = FACE_VERTS(r, q)
          END IF
        END DO
        CALL SortIntByRank(2, tmp(1:2), rank, rem)
        j = rem(1); k = rem(2)
        l = -1
        DO r = 0, 3
          IF (ALL(FACE_VERTS(:, q) /= r)) THEN
            l = r
            EXIT
          END IF
        END DO
        nf = nf + 1
        fj(nf) = j; fk(nf) = k; fl(nf) = l
        DO a = 1, s
          DO b = 1, s + 1 - a - 1
            c = s + 1 - a - b
            IF (c < 1) CYCLE
            CALL AddDescriptor(desc, nDesc, SB_NODE_GRAD, i, j, k, l, &
                a, b, c, 0, s + 1)
          END DO
        END DO
      END DO

      ! Gradient volume functions.
      j = others(1)
      nOthers = 0
      DO r = 1, 3
        IF (others(r) /= j) THEN
          nOthers = nOthers + 1
          rem(nOthers) = others(r)
        END IF
      END DO
      k = rem(1); l = rem(2)
      IF (s >= 3) THEN
        CALL AddCompositions4(desc, nDesc, SB_NODE_GRAD, i, j, k, l, &
            s + 1, s + 1)
      END IF

      ! Rotational face functions.
      DO q = 1, nf
        j = fj(q); k = fk(q); l = fl(q)
        CALL AddCompositions3(desc, nDesc, SB_NODE_ROT, i, j, k, l, &
            s + 2, s + 2)
      END DO

      ! Rotational volume functions: two lowest-ranked faces at each point.
      orderFace = [1, 2, 3]
      DO q = 2, MIN(3, nf)
        key = orderFace(q)
        rsort = q - 1
        DO WHILE (rsort >= 1)
          qsort = orderFace(rsort)
          IF (rank(fj(qsort)) < rank(fj(key))) EXIT
          IF (rank(fj(qsort)) == rank(fj(key))) THEN
            IF (rank(fk(qsort)) < rank(fk(key))) EXIT
            IF (rank(fk(qsort)) == rank(fk(key)) .AND. &
                rank(fl(qsort)) <= rank(fl(key))) EXIT
          END IF
          orderFace(rsort + 1) = orderFace(rsort)
          rsort = rsort - 1
        END DO
        orderFace(rsort + 1) = key
      END DO
      DO q = 1, MIN(2, nf)
        r = orderFace(q)
        j = fj(r); k = fk(r); l = fl(r)
        CALL AddCompositions4(desc, nDesc, SB_NODE_ROT, i, j, k, l, &
            s + 2, s + 2)
      END DO
    END DO

    ! Edge-singular sets.
    nEdge = 0
    DO q = 0, 5
      IF (.NOT. singularEdges(q)) CYCLE
      i = EDGE_ENDS(1, q + 1); j = EDGE_ENDS(2, q + 1)
      IF (rank(i) > rank(j)) THEN
        k = i; i = j; j = k
      END IF
      ! Insertion sort by (rank(i), rank(j)).
      r = nEdge
      DO WHILE (r >= 1)
        IF (rank(edgeI(r)) < rank(i)) EXIT
        IF (rank(edgeI(r)) == rank(i) .AND. rank(edgeJ(r)) <= rank(j)) EXIT
        edgeI(r + 1) = edgeI(r); edgeJ(r + 1) = edgeJ(r)
        r = r - 1
      END DO
      edgeI(r + 1) = i; edgeJ(r + 1) = j
      nEdge = nEdge + 1
    END DO

    DO q = 1, nEdge
      i = edgeI(q); j = edgeJ(q)
      nOthers = 0
      DO r = 0, 3
        IF (r /= i .AND. r /= j) THEN
          nOthers = nOthers + 1
          tmp(nOthers) = r
        END IF
      END DO
      CALL SortIntByRank(2, tmp(1:2), rank, rem)
      k0 = rem(1); l0 = rem(2)
      third = [k0, l0]
      opp = [l0, k0]
      DO r = 1, 2
        CALL AddCompositions3(desc, nDesc, SB_EDGE_GRAD, i, j, &
            third(r), opp(r), s + 2, s + 2)
      END DO
      IF (s >= 2) THEN
        CALL AddCompositions4(desc, nDesc, SB_EDGE_GRAD, i, j, k0, l0, &
            s + 2, s + 2)
      END IF
      CALL AddCompositions4(desc, nDesc, SB_EDGE_ROT, i, j, k0, l0, &
          s + 3, s + 3)
    END DO

    DO q = 1, nDesc
      SELECT CASE (desc(q) % family)
      CASE (SB_NODE_GRAD, SB_NODE_ROT)
        IF (PRESENT(vertexNu)) THEN
          desc(q) % nu = vertexNu(desc(q) % i)
        ELSE
          desc(q) % nu = SB_Nu
        END IF
      CASE (SB_EDGE_GRAD, SB_EDGE_ROT)
        IF (PRESENT(edgeNu)) THEN
          e = -1
          DO r = 0, 5
            IF ((EDGE_ENDS(1, r + 1) == desc(q) % i .AND. &
                EDGE_ENDS(2, r + 1) == desc(q) % j) .OR. &
                (EDGE_ENDS(1, r + 1) == desc(q) % j .AND. &
                EDGE_ENDS(2, r + 1) == desc(q) % i)) THEN
              e = r
              EXIT
            END IF
          END DO
          IF (e < 0) CALL SB_Error('edge descriptor does not match any local edge')
          desc(q) % nu = edgeNu(e)
        ELSE
          desc(q) % nu = SB_Nu
        END IF
      END SELECT
    END DO
  END SUBROUTINE EnumerateSingularBasis

!------------------------------------------------------------------------------
!> Evaluate standard Nedi/elec first-family basis of order p=1 or p=2.
!------------------------------------------------------------------------------
  SUBROUTINE EvaluateStandardBasis(p, xi, gxi, vals, curls)
    INTEGER, INTENT(IN) :: p
    REAL(dp), INTENT(IN) :: xi(0:3), gxi(0:3,3)
    REAL(dp), INTENT(OUT) :: vals(:,:), curls(:,:)
    INTEGER, PARAMETER :: EDGE_SPEC(2,12) = RESHAPE( &
        [0,0, 0,1, 1,0, 1,2, 2,0, 2,3, 3,1, 3,2, 4,1, 4,3, 5,2, 5,3], [2,12])
    INTEGER, PARAMETER :: INT_SPEC(2,8) = RESHAPE( &
        [0,2, 3,0, 0,3, 4,0, 1,3, 5,0, 3,3, 5,1], [2,8])
    REAL(dp) :: wi(3,6), curlw(3,6), sc, tmp(3)
    INTEGER :: q, e, node, a, b, k

    vals(:, 1:MIN(SIZE(vals,2), 20)) = 0.0_dp
    curls(:, 1:MIN(SIZE(curls,2), 20)) = 0.0_dp
    DO e = 1, 6
      a = EDGE_ENDS(1, e); b = EDGE_ENDS(2, e)
      wi(:, e) = xi(b) * gxi(a,:) - xi(a) * gxi(b,:)
      curlw(:, e) = 2.0_dp * CrossProd(gxi(b,:), gxi(a,:))
    END DO
    IF (p == 1) THEN
      DO e = 1, 6
        vals(:, e) = wi(:, e)
        curls(:, e) = curlw(:, e)
      END DO
      RETURN
    END IF
    DO q = 1, 12
      e = EDGE_SPEC(1, q) + 1
      node = EDGE_SPEC(2, q)
      sc = 3.0_dp * xi(node) - 1.0_dp
      vals(:, q) = sc * wi(:, e)
      curls(:, q) = sc * curlw(:, e) + &
          3.0_dp * CrossProd(gxi(node,:), wi(:, e))
    END DO
    DO q = 1, 8
      e = INT_SPEC(1, q) + 1
      node = INT_SPEC(2, q)
      sc = 4.5_dp * xi(node)
      vals(:, 12 + q) = sc * wi(:, e)
      curls(:, 12 + q) = 4.5_dp * (xi(node) * curlw(:, e) + &
          CrossProd(gxi(node,:), wi(:, e)))
    END DO
  END SUBROUTINE EvaluateStandardBasis

  SUBROUTINE EvaluateSingularBasis(desc, nDesc, nu, xi, gxi, vals, curls)
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc(:)
    INTEGER, INTENT(IN) :: nDesc
    REAL(dp), INTENT(IN) :: nu, xi(0:3), gxi(0:3,3)
    REAL(dp), INTENT(OUT) :: vals(3,nDesc), curls(3,nDesc)
    TYPE(SingularDescriptor_t) :: d
    INTEGER :: q
    DO q = 1, nDesc
      d = desc(q)
      IF (d%nu <= 0.0_dp) d%nu = nu
      CALL EvalDesc(d, xi, gxi, vals(:, q), curls(:, q))
    END DO
  END SUBROUTINE EvaluateSingularBasis
  SUBROUTINE GaussLegendre01(n, x, w)
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(OUT) :: x(n), w(n)
    INTEGER :: i, it, j
    REAL(dp) :: z, z1, p1, p2, p3, pp, pi
    pi = ACOS(-1.0_dp)
    DO i = 1, n
      z = COS(pi * (REAL(i, dp) - 0.25_dp) / (REAL(n, dp) + 0.5_dp))
      DO it = 1, 50
        p1 = 1.0_dp; p2 = 0.0_dp
        DO j = 1, n
          p3 = p2; p2 = p1
          p1 = ((2.0_dp * j - 1.0_dp) * z * p2 - (j - 1.0_dp) * p3) / j
        END DO
        pp = n * (z * p1 - p2) / (z * z - 1.0_dp)
        z1 = z
        z = z1 - p1 / pp
        IF (ABS(z - z1) < 1.0e-15_dp) EXIT
      END DO
      x(i) = 0.5_dp * (1.0_dp - z)
      w(i) = 1.0_dp / ((1.0_dp - z * z) * pp * pp)
    END DO
  END SUBROUTINE GaussLegendre01

!------------------------------------------------------------------------------
!> Graded Duffy rule on the reference tetrahedron (volume 1/6). The optional
!> grade selects a symmetric higher-order smoothstep map for mixed-exponent
!> elements; grade 2 keeps the original cubic map.
!------------------------------------------------------------------------------
  SUBROUTINE GradedDuffyRule(n, xi, weights, nPts, grade)
    INTEGER, INTENT(IN) :: n
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: xi(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts
    INTEGER, INTENT(IN), OPTIONAL :: grade
    REAL(dp), ALLOCATABLE :: x(:), w(:), aa(:), daa(:)
    REAL(dp) :: a, b, c, jac
    INTEGER :: ia, ib, ic, idx, g

    nPts = n * n * n
    ALLOCATE(x(n), w(n), aa(n), daa(n))
    CALL GaussLegendre01(n, x, w)
    g = 2
    IF (PRESENT(grade)) g = MAX(2, MIN(SB_MAX_GRADE_POWER, grade))
    DO ia = 1, n
      IF (g == 2) THEN
        aa(ia) = 3.0_dp * x(ia)**2 - 2.0_dp * x(ia)**3
        daa(ia) = 6.0_dp * x(ia) * (1.0_dp - x(ia))
      ELSE
        aa(ia) = BetaStep(x(ia), g, g)
        daa(ia) = BetaStepDeriv(x(ia), g, g)
      END IF
    END DO
    ALLOCATE(xi(0:3, nPts), weights(nPts))
    idx = 0
    DO ia = 1, n
      DO ib = 1, n
        DO ic = 1, n
          idx = idx + 1
          a = aa(ia); b = aa(ib); c = aa(ic)
          jac = (1.0_dp - a)**2 * (1.0_dp - b)
          weights(idx) = w(ia) * daa(ia) * w(ib) * daa(ib) * w(ic) * daa(ic) * jac
          xi(0, idx) = a
          xi(1, idx) = (1.0_dp - a) * b
          xi(2, idx) = (1.0_dp - a) * (1.0_dp - b) * c
          xi(3, idx) = 1.0_dp - xi(0, idx) - xi(1, idx) - xi(2, idx)
        END DO
      END DO
    END DO
  END SUBROUTINE GradedDuffyRule

  PURE SUBROUTINE JacobiMonicEval(n, beta, x, val, der, prev)
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(IN) :: beta, x
    REAL(dp), INTENT(OUT) :: val, der, prev
    REAL(dp) :: pm1, p0, dm1, d0, p1, d1, a, b
    INTEGER :: k
    pm1 = 0.0_dp
    p0 = 1.0_dp
    dm1 = 0.0_dp
    d0 = 0.0_dp
    prev = 1.0_dp
    DO k = 0, n - 1
      IF (k == 0 .AND. ABS(beta) < 1.0e-14_dp) THEN
        a = 0.0_dp
      ELSE
        a = beta * beta / ((2.0_dp * k + beta) * (2.0_dp * k + beta + 2.0_dp))
      END IF
      IF (k == 0) THEN
        b = 0.0_dp
      ELSE
        b = 4.0_dp * k * k * (k + beta) ** 2 / &
            ((2.0_dp * k + beta) ** 2 * ((2.0_dp * k + beta) ** 2 - 1.0_dp))
      END IF
      p1 = (x - a) * p0 - b * pm1
      d1 = p0 + (x - a) * d0 - b * dm1
      pm1 = p0
      p0 = p1
      dm1 = d0
      d0 = d1
      IF (k == n - 2) prev = p1
    END DO
    val = p0
    der = d0
  END SUBROUTINE JacobiMonicEval

!------------------------------------------------------------------------------
!> Gauss-Jacobi nodes and weights on [0,1] for weight eta^beta.
!------------------------------------------------------------------------------
  SUBROUTINE GaussJacobi01(n, beta, x, w)
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(IN) :: beta
    REAL(dp), INTENT(OUT) :: x(n), w(n)
    INTEGER :: i, j, k, m, nroot
    REAL(dp) :: xa, xb, fa, fb, xm, fm, val, der, prev, h, bcoef
    REAL(dp), ALLOCATABLE :: xr(:)

    IF (ABS(beta) < 1.0e-14_dp) THEN
      CALL GaussLegendre01(n, x, w)
      RETURN
    END IF

    ALLOCATE(xr(n))
    m = MAX(256, 64 * n)
    nroot = 0
    xa = -1.0_dp
    CALL JacobiMonicEval(n, beta, xa, fa, der, prev)
    DO j = 1, m
      xb = -1.0_dp + 2.0_dp * REAL(j, dp) / REAL(m, dp)
      CALL JacobiMonicEval(n, beta, xb, fb, der, prev)
      IF (fa * fb < 0.0_dp) THEN
        DO k = 1, 80
          xm = 0.5_dp * (xa + xb)
          CALL JacobiMonicEval(n, beta, xm, fm, der, prev)
          IF (fa * fm <= 0.0_dp) THEN
            xb = xm
            fb = fm
          ELSE
            xa = xm
            fa = fm
          END IF
          IF (xb - xa <= 1.0e-15_dp) EXIT
        END DO
        nroot = nroot + 1
        xr(nroot) = 0.5_dp * (xa + xb)
        xa = xb
        fa = fb
      ELSE
        xa = xb
        fa = fb
      END IF
      IF (nroot == n) EXIT
    END DO
    IF (nroot < n) CALL SB_Error('GaussJacobi01 failed to find all nodes')

    h = 2.0_dp ** (beta + 1.0_dp) / (beta + 1.0_dp)
    DO k = 1, n - 1
      bcoef = 4.0_dp * k * k * (k + beta) ** 2 / &
          ((2.0_dp * k + beta) ** 2 * ((2.0_dp * k + beta) ** 2 - 1.0_dp))
      h = h * bcoef
    END DO
    DO i = 1, n
      CALL JacobiMonicEval(n, beta, xr(i), val, der, prev)
      x(i) = 0.5_dp * (xr(i) + 1.0_dp)
      w(i) = h / (der * prev) * 2.0_dp ** (-(beta + 1.0_dp))
    END DO
    DEALLOCATE(xr)
  END SUBROUTINE GaussJacobi01

!------------------------------------------------------------------------------
!> Graded Duffy rule on a reference triangle.
!> kind=0: plain, kind=1: collapse at edge (1,2), kind=2: collapse at vertex 1.
!> Optional endpoint exponents grade the collapsed edge coordinate at its two
!> endpoints. Weights sum to the reference triangle area 1/2.
!------------------------------------------------------------------------------
  SUBROUTINE DuffyTriangleRule(n, kind, nu, etaMin, lam, weights, nPts, &
      nuEnd1, nuEnd2)
    INTEGER, INTENT(IN) :: n, kind
    REAL(dp), INTENT(IN) :: nu, etaMin
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: lam(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts
    REAL(dp), INTENT(IN), OPTIONAL :: nuEnd1, nuEnd2
    REAL(dp), ALLOCATABLE :: sx(:), sw(:), eta(:), weta(:), vv(:), wv(:)
    REAL(dp) :: alpha, logMin, tau, v
    INTEGER :: i, j, idx, p0, p1
    LOGICAL :: useEnds

    nPts = n * n
    ALLOCATE(lam(3, nPts), weights(nPts), sx(n), sw(n), eta(n), weta(n), &
        vv(n), wv(n))
    CALL GaussLegendre01(n, sx, sw)
    useEnds = .FALSE.
    IF (PRESENT(nuEnd1) .OR. PRESENT(nuEnd2)) THEN
      ! BetaStep(t,p0,p1) is 0 at t=0 (the lam(2) endpoint) and 1 at
      ! t=1 (the lam(1) endpoint), so nuEnd1 grades the lam(1) endpoint.
      p0 = 2
      p1 = 2
      IF (PRESENT(nuEnd2)) p0 = SB_EndpointPower(nuEnd2)
      IF (PRESENT(nuEnd1)) p1 = SB_EndpointPower(nuEnd1)
      useEnds = (p0 /= 2) .OR. (p1 /= 2)
    END IF
    DO i = 1, n
      IF (useEnds) THEN
        vv(i) = BetaStep(sx(i), p0, p1)
        wv(i) = sw(i) * BetaStepDeriv(sx(i), p0, p1)
      ELSE
        v = 3.0_dp * sx(i) ** 2 - 2.0_dp * sx(i) ** 3
        vv(i) = v
        wv(i) = sw(i) * 6.0_dp * sx(i) * (1.0_dp - sx(i))
      END IF
    END DO

    SELECT CASE (kind)
    CASE (0)
      DO i = 1, n
        eta(i) = sx(i)
        weta(i) = sw(i)
      END DO
    CASE (1)
      alpha = 2.0_dp * nu - 2.0_dp
      IF (alpha <= -1.0_dp + 1.0e-9_dp) THEN
        logMin = LOG(1.0_dp / MAX(etaMin, 1.0e-30_dp))
        DO i = 1, n
          tau = sx(i)
          eta(i) = EXP(LOG(MAX(etaMin, 1.0e-30_dp)) * (1.0_dp - tau))
          weta(i) = sw(i) * logMin
        END DO
        alpha = -1.0_dp
      ELSE
        CALL GaussJacobi01(n, alpha, eta, weta)
      END IF
    CASE (2)
      alpha = 2.0_dp * nu - 1.0_dp
      CALL GaussJacobi01(n, alpha, eta, weta)
    END SELECT

    idx = 0
    DO i = 1, n
      DO j = 1, n
        idx = idx + 1
        SELECT CASE (kind)
        CASE (0)
          lam(1, idx) = 1.0_dp - eta(i)
          lam(2, idx) = eta(i) * vv(j)
          lam(3, idx) = eta(i) * (1.0_dp - vv(j))
          weights(idx) = weta(i) * wv(j) * eta(i)
        CASE (1)
          lam(1, idx) = (1.0_dp - eta(i)) * vv(j)
          lam(2, idx) = (1.0_dp - eta(i)) * (1.0_dp - vv(j))
          lam(3, idx) = eta(i)
          weights(idx) = weta(i) * wv(j) * (1.0_dp - eta(i)) * &
              eta(i) ** (-alpha)
        CASE (2)
          lam(1, idx) = 1.0_dp - eta(i)
          lam(2, idx) = eta(i) * vv(j)
          lam(3, idx) = eta(i) * (1.0_dp - vv(j))
          weights(idx) = weta(i) * wv(j) * eta(i) ** (1.0_dp - alpha)
        END SELECT
      END DO
    END DO
    DEALLOCATE(sx, sw, eta, weta, vv, wv)
  END SUBROUTINE DuffyTriangleRule

!------------------------------------------------------------------------------
!> Power-graded Duffy rule on a reference triangle for singular trace
!> integrands. kind=1 collapses to the edge (1,2), kind=2 to vertex 1. The
!> radial map eta = t^p turns the integrable endpoint powers absorbed by the
!> singular H(curl) traces into nonnegative integer powers of t. Weights sum to
!> the reference triangle area 1/2.
!------------------------------------------------------------------------------
  SUBROUTINE GradedTriangleRule(n, kind, nu, lam, weights, nPts, nuEnd1, &
      nuEnd2, etaMin)
    INTEGER, INTENT(IN) :: n, kind
    REAL(dp), INTENT(IN) :: nu
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: lam(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts
    REAL(dp), INTENT(IN), OPTIONAL :: nuEnd1, nuEnd2
    REAL(dp), INTENT(IN), OPTIONAL :: etaMin
    REAL(dp), ALLOCATABLE :: sx(:), sw(:), vv(:), wv(:)
    REAL(dp) :: p, eta, deta, v, cut
    INTEGER :: i, j, ip, p0, p1
    LOGICAL :: useEnds

    ! The edge trace behaves like eta^(nu-1), so its squared contribution is
    ! eta^(2nu-2). For nu <= 1/2 this is not integrable and the face integral
    ! needs the physical cutoff mapped to reference coordinates as etaMin.
    IF (kind == 1 .AND. 2.0_dp * nu - 2.0_dp <= -1.0_dp + 1.0e-9_dp) THEN
      IF (.NOT. PRESENT(etaMin)) CALL SB_Error( &
          'GradedTriangleRule kind=1 with nu <= 1/2 requires etaMin')
      cut = etaMin
      IF (.NOT. (cut > 0.0_dp .AND. cut < 1.0_dp)) CALL SB_Error( &
          'GradedTriangleRule etaMin must satisfy 0 < etaMin < 1')
      IF (PRESENT(nuEnd1)) THEN
        IF (PRESENT(nuEnd2)) THEN
          CALL DuffyTriangleRule(n, 1, nu, cut, lam, weights, nPts, &
              nuEnd1, nuEnd2)
        ELSE
          CALL DuffyTriangleRule(n, 1, nu, cut, lam, weights, nPts, &
              nuEnd1=nuEnd1)
        END IF
      ELSE IF (PRESENT(nuEnd2)) THEN
        CALL DuffyTriangleRule(n, 1, nu, cut, lam, weights, nPts, &
            nuEnd2=nuEnd2)
      ELSE
        CALL DuffyTriangleRule(n, 1, nu, cut, lam, weights, nPts)
      END IF
      RETURN
    END IF

    nPts = n * n
    ALLOCATE(lam(3, nPts), weights(nPts), sx(n), sw(n), vv(n), wv(n))
    CALL GaussLegendre01(n, sx, sw)
    useEnds = .FALSE.
    IF (PRESENT(nuEnd1) .OR. PRESENT(nuEnd2)) THEN
      ! BetaStep(t,p0,p1) is 0 at t=0 (the lam(2) endpoint) and 1 at
      ! t=1 (the lam(1) endpoint), so nuEnd1 grades the lam(1) endpoint.
      p0 = 2
      p1 = 2
      IF (PRESENT(nuEnd2)) p0 = SB_EndpointPower(nuEnd2)
      IF (PRESENT(nuEnd1)) p1 = SB_EndpointPower(nuEnd1)
      useEnds = (p0 /= 2) .OR. (p1 /= 2)
    END IF
    DO i = 1, n
      IF (useEnds) THEN
        vv(i) = BetaStep(sx(i), p0, p1)
        wv(i) = sw(i) * BetaStepDeriv(sx(i), p0, p1)
      ELSE
        v = 3.0_dp * sx(i) ** 2 - 2.0_dp * sx(i) ** 3
        vv(i) = v
        wv(i) = sw(i) * 6.0_dp * sx(i) * (1.0_dp - sx(i))
      END IF
    END DO
    p = REAL(MIN(64, SB_GradePower(nu)), dp)
    ip = 0
    DO i = 1, n
      eta = sx(i) ** p
      deta = p * sx(i) ** (p - 1.0_dp)
      DO j = 1, n
        ip = ip + 1
        SELECT CASE (kind)
        CASE (1)
          lam(1, ip) = (1.0_dp - eta) * vv(j)
          lam(2, ip) = (1.0_dp - eta) * (1.0_dp - vv(j))
          lam(3, ip) = eta
          weights(ip) = sw(i) * deta * wv(j) * (1.0_dp - eta)
        CASE (2)
          lam(1, ip) = 1.0_dp - eta
          lam(2, ip) = eta * vv(j)
          lam(3, ip) = eta * (1.0_dp - vv(j))
          weights(ip) = sw(i) * deta * wv(j) * eta
        CASE DEFAULT
          CALL SB_Error('invalid graded triangle rule kind')
        END SELECT
      END DO
    END DO
    DEALLOCATE(sx, sw, vv, wv)
  END SUBROUTINE GradedTriangleRule

!------------------------------------------------------------------------------
!> Fill one solver configuration with sorted singular vertex and edge tables.
!------------------------------------------------------------------------------
  SUBROUTINE SB_FillConfig(cfg, orderS, nu, nVert, vertIds, nEdge, edgeA, edgeB, &
      vertNu, edgeNu, phiCounts, phiActive, orth, phiOnly)
    TYPE(SB_Config_t), INTENT(INOUT) :: cfg
    INTEGER, INTENT(IN) :: orderS, nVert, nEdge
    REAL(dp), INTENT(IN) :: nu
    INTEGER, INTENT(IN) :: vertIds(:), edgeA(:), edgeB(:)
    REAL(dp), INTENT(IN), OPTIONAL :: vertNu(:), edgeNu(:)
    LOGICAL, INTENT(IN) :: phiCounts, phiActive, orth
    LOGICAL, INTENT(IN), OPTIONAL :: phiOnly
    INTEGER :: q, r, key, ea, eb, keya, keyb
    INTEGER(int64) :: keyNuA, keyNuB
    REAL(dp) :: keyNu, val, nuUse
    INTEGER :: maxPower
    LOGICAL :: doSwap, phiOnlyUse

    phiOnlyUse = .FALSE.
    IF (PRESENT(phiOnly)) phiOnlyUse = phiOnly
    nuUse = nu
    IF (orderS > 0) THEN
      IF (.NOT. (nuUse > 0.0_dp .AND. nuUse < 1.0_dp)) &
          CALL SB_Error('singularity exponent must satisfy 0 < nu < 1')
    ELSE
      IF (.NOT. (nuUse > 0.0_dp .AND. nuUse < 1.0_dp)) THEN
        nuUse = 2.0_dp / 3.0_dp
      END IF
    END IF
    cfg%order = orderS
    cfg%nu = nuUse
    cfg%active = (orderS >= 1) .AND. .NOT. phiOnlyUse
    cfg%phiOnly = phiOnlyUse
    cfg%phiBoundary = .FALSE.
    cfg%phiActive = phiActive
    cfg%phiCounts = phiCounts
    cfg%orth = orth
    cfg%version = SB_NextVersion + 1
    SB_NextVersion = cfg%version
    cfg%mesh => NULL()
    cfg%nEdges = 0; cfg%nFaces = 0; cfg%nBulk = 0
    maxPower = 1

    cfg%nVert = nVert
    IF (ALLOCATED(cfg%vertIds)) DEALLOCATE(cfg%vertIds)
    IF (ALLOCATED(cfg%vertNu)) DEALLOCATE(cfg%vertNu)
    ALLOCATE(cfg%vertIds(MAX(1, nVert)), cfg%vertNu(MAX(1, nVert)))
    cfg%vertIds = 0
    cfg%vertNu = nuUse
    IF (nVert > 0) THEN
      cfg%vertIds(1:nVert) = vertIds(1:nVert)
      cfg%vertNu(1:nVert) = nuUse
      IF (PRESENT(vertNu)) cfg%vertNu(1:nVert) = vertNu(1:nVert)
      DO q = 1, nVert
        val = cfg%vertNu(q)
        IF (.NOT. (val > 0.0_dp .AND. val < 1.0_dp)) CALL SB_Error( &
            'singular vertex exponent must satisfy 0 < nu < 1')
        maxPower = MAX(maxPower, SB_GradePower(val))
      END DO
    END IF
    DO q = 2, nVert
      key = cfg%vertIds(q)
      keyNu = cfg%vertNu(q)
      r = q - 1
      DO WHILE (r >= 1)
        IF (cfg%vertIds(r) <= key) EXIT
        cfg%vertIds(r + 1) = cfg%vertIds(r)
        cfg%vertNu(r + 1) = cfg%vertNu(r)
        r = r - 1
      END DO
      cfg%vertIds(r + 1) = key
      cfg%vertNu(r + 1) = keyNu
    END DO
    IF (nVert > 0) THEN
      r = 1
      DO q = 2, nVert
        IF (cfg%vertIds(q) == cfg%vertIds(r)) THEN
          keyNuA = NINT(cfg%vertNu(q) * 1.0e12_dp, int64)
          keyNuB = NINT(cfg%vertNu(r) * 1.0e12_dp, int64)
          IF (keyNuA /= keyNuB) CALL SB_Error( &
              'duplicate singular vertex feature with conflicting exponent')
          CYCLE
        END IF
        r = r + 1
        cfg%vertIds(r) = cfg%vertIds(q)
        cfg%vertNu(r) = cfg%vertNu(q)
      END DO
      cfg%nVert = r
    ELSE
      cfg%nVert = 0
    END IF

    cfg%nEdge = nEdge
    IF (ALLOCATED(cfg%edgeIds)) DEALLOCATE(cfg%edgeIds)
    IF (ALLOCATED(cfg%edgeNu)) DEALLOCATE(cfg%edgeNu)
    ALLOCATE(cfg%edgeIds(2, MAX(1, nEdge)), cfg%edgeNu(MAX(1, nEdge)))
    cfg%edgeIds = 0
    cfg%edgeNu = nuUse
    DO q = 1, nEdge
      ea = MIN(edgeA(q), edgeB(q))
      eb = MAX(edgeA(q), edgeB(q))
      cfg%edgeIds(1, q) = ea
      cfg%edgeIds(2, q) = eb
      cfg%edgeNu(q) = nuUse
      IF (PRESENT(edgeNu)) cfg%edgeNu(q) = edgeNu(q)
      val = cfg%edgeNu(q)
      IF (.NOT. (val > 0.0_dp .AND. val < 1.0_dp)) CALL SB_Error( &
          'singular edge exponent must satisfy 0 < nu < 1')
      maxPower = MAX(maxPower, SB_GradePower(val))
    END DO
    DO q = 2, nEdge
      keya = cfg%edgeIds(1, q); keyb = cfg%edgeIds(2, q)
      keyNu = cfg%edgeNu(q)
      r = q - 1
      DO WHILE (r >= 1)
        doSwap = .FALSE.
        IF (cfg%edgeIds(1, r) > keya) THEN
          doSwap = .TRUE.
        ELSE IF (cfg%edgeIds(1, r) == keya .AND. cfg%edgeIds(2, r) > keyb) THEN
          doSwap = .TRUE.
        END IF
        IF (.NOT. doSwap) EXIT
        cfg%edgeIds(:, r + 1) = cfg%edgeIds(:, r)
        cfg%edgeNu(r + 1) = cfg%edgeNu(r)
        r = r - 1
      END DO
      cfg%edgeIds(1, r + 1) = keya
      cfg%edgeIds(2, r + 1) = keyb
      cfg%edgeNu(r + 1) = keyNu
    END DO
    IF (nEdge > 0) THEN
      r = 1
      DO q = 2, nEdge
        IF (cfg%edgeIds(1, q) == cfg%edgeIds(1, r) .AND. &
            cfg%edgeIds(2, q) == cfg%edgeIds(2, r)) THEN
          keyNuA = NINT(cfg%edgeNu(q) * 1.0e12_dp, int64)
          keyNuB = NINT(cfg%edgeNu(r) * 1.0e12_dp, int64)
          IF (keyNuA /= keyNuB) CALL SB_Error( &
              'duplicate singular edge feature with conflicting exponent')
          CYCLE
        END IF
        r = r + 1
        cfg%edgeIds(:, r) = cfg%edgeIds(:, q)
        cfg%edgeNu(r) = cfg%edgeNu(q)
      END DO
      cfg%nEdge = r
    ELSE
      cfg%nEdge = 0
    END IF
    cfg%mixedGrade = MAX(3, MIN(SB_MAX_GRADE_POWER, maxPower))
  END SUBROUTINE SB_FillConfig

  INTEGER FUNCTION SB_NewConfigSlot(solverId) RESULT(idx)
    INTEGER, INTENT(IN) :: solverId
    TYPE(SB_Config_t), ALLOCATABLE :: tmp(:)
    INTEGER :: q
    IF (ALLOCATED(SB_Configs)) THEN
      DO q = 1, SB_NConfigs
        IF (SB_Configs(q) % solverId < 0) THEN
          idx = q
          SB_Configs(idx) % solverId = solverId
          SB_Configs(idx) % nPhiLinks = 0
          IF (ALLOCATED(SB_Configs(idx) % phiLinks)) &
              DEALLOCATE(SB_Configs(idx) % phiLinks)
          SB_Configs(idx) % mesh => NULL()
          RETURN
        END IF
      END DO
    END IF
    IF (.NOT. ALLOCATED(SB_Configs)) THEN
      ALLOCATE(SB_Configs(4))
      SB_NConfigs = 0
    ELSE IF (SB_NConfigs >= SIZE(SB_Configs)) THEN
      ALLOCATE(tmp(2 * SIZE(SB_Configs)))
      DO q = 1, SB_NConfigs
        tmp(q) = SB_Configs(q)
      END DO
      CALL MOVE_ALLOC(tmp, SB_Configs)
    END IF
    SB_NConfigs = SB_NConfigs + 1
    idx = SB_NConfigs
    SB_Configs(idx) % solverId = solverId
    SB_Configs(idx) % nPhiLinks = 0
    IF (ALLOCATED(SB_Configs(idx) % phiLinks)) DEALLOCATE(SB_Configs(idx) % phiLinks)
    SB_Configs(idx) % mesh => NULL()
  END FUNCTION SB_NewConfigSlot

  INTEGER FUNCTION SB_FindSolverConfig(solverId) RESULT(idx)
    INTEGER, INTENT(IN) :: solverId
    INTEGER :: q
    idx = 0
    DO q = 1, SB_NConfigs
      IF (SB_Configs(q) % solverId == solverId) THEN
        idx = q
        RETURN
      END IF
    END DO
  END FUNCTION SB_FindSolverConfig

  INTEGER FUNCTION SB_FindConfigForSolver(solverId) RESULT(idx)
    INTEGER, INTENT(IN) :: solverId
    INTEGER :: q, r
    idx = SB_FindSolverConfig(solverId)
    IF (idx > 0) RETURN
    DO q = 1, SB_NConfigs
      DO r = 1, SB_Configs(q) % nPhiLinks
        IF (SB_Configs(q) % phiLinks(r) == solverId) THEN
          idx = q
          RETURN
        END IF
      END DO
    END DO
  END FUNCTION SB_FindConfigForSolver

!------------------------------------------------------------------------------
!> Apply one configuration's entity DOF counts to the mesh.
!------------------------------------------------------------------------------
  SUBROUTINE SB_ApplyConfigToMesh(idx, Mesh)
    INTEGER, INTENT(IN) :: idx
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(SB_Config_t), POINTER :: cfg
    TYPE(Element_t), POINTER :: Element
    INTEGER :: i, j, k, g1, g2, g3
    INTEGER :: eCnt(0:5), fCnt(0:3), bCnt, eCntP(0:5), fCntP(0:3), bCntP
    INTEGER :: gids(0:3)
    INTEGER :: maxE, maxF, maxB, maxPE, maxPF, maxPB
    INTEGER :: kBuild

    IF (idx <= 0 .OR. .NOT. ASSOCIATED(Mesh)) RETURN
    cfg => SB_Configs(idx)
    cfg % mesh => Mesh
    cfg % nEdges = Mesh % NumberOfEdges
    cfg % nFaces = Mesh % NumberOfFaces
    cfg % nBulk = Mesh % NumberOfBulkElements
    IF (ALLOCATED(cfg % edgeSB)) DEALLOCATE(cfg % edgeSB)
    IF (ALLOCATED(cfg % faceSB)) DEALLOCATE(cfg % faceSB)
    IF (ALLOCATED(cfg % elemSB)) DEALLOCATE(cfg % elemSB)
    IF (ALLOCATED(cfg % edgePhi)) DEALLOCATE(cfg % edgePhi)
    IF (ALLOCATED(cfg % facePhi)) DEALLOCATE(cfg % facePhi)
    IF (ALLOCATED(cfg % elemPhi)) DEALLOCATE(cfg % elemPhi)
    ALLOCATE(cfg % edgeSB(MAX(1, cfg % nEdges)), &
        cfg % faceSB(MAX(1, cfg % nFaces)), &
        cfg % elemSB(MAX(1, cfg % nBulk)), &
        cfg % edgePhi(MAX(1, cfg % nEdges)), &
        cfg % facePhi(MAX(1, cfg % nFaces)), &
        cfg % elemPhi(MAX(1, cfg % nBulk)))
    cfg % edgeSB = 0; cfg % faceSB = 0; cfg % elemSB = 0
    cfg % edgePhi = 0; cfg % facePhi = 0; cfg % elemPhi = 0

    maxE = Mesh % MaxEdgeDOFs
    maxF = Mesh % MaxFaceDOFs
    maxB = Mesh % MaxBDOFs
    maxPE = 0; maxPF = 0; maxPB = 0

    IF (ASSOCIATED(Mesh % Edges)) THEN
    DO i = 1, Mesh % NumberOfEdges
      Element => Mesh % Edges(i)
      IF (.NOT. ASSOCIATED(Element)) CYCLE
      Element % SBDOFs = 0
      Element % SBPhiDOFs = 0
      IF (Element % TYPE % ElementCode /= 202) CYCLE
      g1 = Element % NodeIndexes(1); g2 = Element % NodeIndexes(2)
      IF (ASSOCIATED(Mesh % ParallelInfo % GlobalDOFs)) THEN
        g1 = Mesh % ParallelInfo % GlobalDOFs(g1)
        g2 = Mesh % ParallelInfo % GlobalDOFs(g2)
      END IF
      k = 0
      IF (SB_HasVertex(g1)) k = k + cfg % order
      IF (SB_HasVertex(g2)) k = k + cfg % order
      IF (cfg % active) THEN
        cfg % edgeSB(i) = k
        Element % SBDOFs = k
        maxE = MAX(maxE, 2 + k)
      END IF
      IF (cfg % phiCounts) THEN
        IF (cfg % phiOnly) THEN
          cfg % edgePhi(i) = k
        ELSE
          cfg % edgePhi(i) = 1 + k
        END IF
        Element % SBPhiDOFs = cfg % edgePhi(i)
        maxPE = MAX(maxPE, cfg % edgePhi(i))
      END IF
    END DO
    END IF

    IF (ASSOCIATED(Mesh % Faces)) THEN
    DO i = 1, Mesh % NumberOfFaces
      Element => Mesh % Faces(i)
      IF (.NOT. ASSOCIATED(Element)) CYCLE
      Element % SBDOFs = 0
      Element % SBPhiDOFs = 0
      IF (Element % TYPE % ElementCode /= 303) CYCLE
      g1 = Element % NodeIndexes(1); g2 = Element % NodeIndexes(2)
      g3 = Element % NodeIndexes(3)
      IF (ASSOCIATED(Mesh % ParallelInfo % GlobalDOFs)) THEN
        g1 = Mesh % ParallelInfo % GlobalDOFs(g1)
        g2 = Mesh % ParallelInfo % GlobalDOFs(g2)
        g3 = Mesh % ParallelInfo % GlobalDOFs(g3)
      END IF
      IF (cfg % active) THEN
        k = SB_FaceExtraCount(g1, g2, g3)
        cfg % faceSB(i) = k
        Element % SBDOFs = k
        maxF = MAX(maxF, 2 + k)
      END IF
      IF (cfg % phiCounts) THEN
        k = SB_PhiFaceCount(g1, g2, g3)
        cfg % facePhi(i) = k
        Element % SBPhiDOFs = k
        maxPF = MAX(maxPF, k)
      END IF
    END DO
    END IF

    DO i = 1, Mesh % NumberOfBulkElements
      Element => Mesh % Elements(i)
      IF (.NOT. ASSOCIATED(Element)) CYCLE
      Element % SBDOFs = 0
      Element % SBPhiDOFs = 0
      IF (Element % TYPE % ElementCode /= 504) CYCLE
      gids(0:3) = Element % NodeIndexes(1:4)
      IF (ASSOCIATED(Mesh % ParallelInfo % GlobalDOFs)) THEN
        DO j = 0, 3
          gids(j) = Mesh % ParallelInfo % GlobalDOFs(gids(j))
        END DO
      END IF
      IF (cfg % active) THEN
        CALL SB_EntityCountsElmer(gids, eCnt, fCnt, bCnt)
        cfg % elemSB(i) = bCnt
        Element % SBDOFs = bCnt
        maxB = MAX(maxB, bCnt)
      END IF
      IF (cfg % phiCounts) THEN
        CALL SB_PhiEntityCountsElmer(gids, eCntP, fCntP, bCntP)
        cfg % elemPhi(i) = bCntP
        Element % SBPhiDOFs = bCntP
        maxPB = MAX(maxPB, bCntP)
      END IF
    END DO

    cfg % maxSBEdge = maxE
    cfg % maxSBFace = maxF
    cfg % maxSBBubble = maxB
    cfg % maxPhiEdge = maxPE
    cfg % maxPhiFace = maxPF
    cfg % maxPhiBubble = maxPB

    Mesh % MaxSBEdgeDOFs = cfg % maxSBEdge
    Mesh % MaxSBFaceDOFs = cfg % maxSBFace
    Mesh % MaxSBBubbleDOFs = cfg % maxSBBubble
    Mesh % MaxPhiEdgeDOFs = cfg % maxPhiEdge
    Mesh % MaxPhiFaceDOFs = cfg % maxPhiFace
    Mesh % MaxPhiBubbleDOFs = cfg % maxPhiBubble
    kBuild = 6 * cfg % maxSBEdge + 4 * cfg % maxSBFace + &
        cfg % maxSBBubble + 20 + &
        6 * cfg % maxPhiEdge + 4 * cfg % maxPhiFace + cfg % maxPhiBubble
    Mesh % MaxElementDOFs = MAX(Mesh % MaxElementDOFs, kBuild)
  END SUBROUTINE SB_ApplyConfigToMesh

!------------------------------------------------------------------------------
!> Load one configuration into the active state and install its mesh counts.
!------------------------------------------------------------------------------
  SUBROUTINE SB_LoadConfig(idx, Mesh)
    INTEGER, INTENT(IN) :: idx
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(SB_Config_t), POINTER :: cfg

    IF (idx <= 0) THEN
      SB_ActiveConfig = 0
      SB_Active = .FALSE.
      SB_PhiActive = .FALSE.
      SB_PhiCountsEnabled = .FALSE.
      SB_PhiBoundaryActive = .FALSE.
      SB_SolverId = -1
      SB_PhiSolverId = -1
      SB_Order = 0
      SB_Nu = 0.0_dp
      SB_MixedGrade = 3
      SB_OrthActive = .FALSE.
      SB_NVert = 0
      SB_NEdge = 0
      IF (ALLOCATED(SB_VertIds)) DEALLOCATE(SB_VertIds)
      IF (ALLOCATED(SB_VertNu)) DEALLOCATE(SB_VertNu)
      IF (ALLOCATED(SB_EdgeIds)) DEALLOCATE(SB_EdgeIds)
      IF (ALLOCATED(SB_EdgeNu)) DEALLOCATE(SB_EdgeNu)
      SB_FeatureVersion = 0
      RETURN
    END IF

    cfg => SB_Configs(idx)
    SB_ActiveConfig = idx
    SB_Active = cfg % active
    SB_SolverId = cfg % solverId
    SB_PhiSolverId = cfg % solverId
    SB_PhiActive = cfg % phiActive
    SB_PhiCountsEnabled = cfg % phiCounts
    SB_PhiBoundaryActive = cfg % phiBoundary
    SB_Order = cfg % order
    SB_Nu = cfg % nu
    SB_MixedGrade = cfg % mixedGrade
    SB_FeatureVersion = cfg % version

    SB_NVert = cfg % nVert
    SB_NEdge = cfg % nEdge
    IF (ALLOCATED(SB_VertIds)) DEALLOCATE(SB_VertIds)
    IF (ALLOCATED(SB_VertNu)) DEALLOCATE(SB_VertNu)
    IF (ALLOCATED(SB_EdgeIds)) DEALLOCATE(SB_EdgeIds)
    IF (ALLOCATED(SB_EdgeNu)) DEALLOCATE(SB_EdgeNu)
    ALLOCATE(SB_VertIds(MAX(1, cfg % nVert)), SB_VertNu(MAX(1, cfg % nVert)))
    ALLOCATE(SB_EdgeIds(2, MAX(1, cfg % nEdge)), SB_EdgeNu(MAX(1, cfg % nEdge)))
    SB_VertIds = 0
    SB_VertNu = cfg % nu
    SB_EdgeIds = 0
    SB_EdgeNu = cfg % nu
    IF (cfg % nVert > 0) THEN
      SB_VertIds(1:cfg % nVert) = cfg % vertIds(1:cfg % nVert)
      SB_VertNu(1:cfg % nVert) = cfg % vertNu(1:cfg % nVert)
    END IF
    IF (cfg % nEdge > 0) THEN
      SB_EdgeIds(:, 1:cfg % nEdge) = cfg % edgeIds(:, 1:cfg % nEdge)
      SB_EdgeNu(1:cfg % nEdge) = cfg % edgeNu(1:cfg % nEdge)
    END IF
    SB_OrthActive = cfg % orth
    IF (SB_OrthActive .AND. SB_Order >= 1) THEN
      SB_OrthLocked = .FALSE.
      CALL SB_EnsureOrthCache(SB_Order, SB_Nu)
      BLOCK
        INTEGER :: q
        DO q = 1, SB_NVert
          CALL SB_EnsureOrthCache(SB_Order, SB_VertNu(q))
        END DO
        DO q = 1, SB_NEdge
          CALL SB_EnsureOrthCache(SB_Order, SB_EdgeNu(q))
        END DO
      END BLOCK
    END IF
    IF (ASSOCIATED(Mesh)) CALL SB_ApplyConfigToMesh(idx, Mesh)
  END SUBROUTINE SB_LoadConfig

!------------------------------------------------------------------------------
!> Register the singular vertices and edges as sorted global node id tables.
!> This legacy form keeps a default configuration that SB_SetSolverId may bind.
!------------------------------------------------------------------------------
  SUBROUTINE SB_SetFeatures(orderS, nu, nVert, vertIds, nEdge, edgeA, edgeB, &
      vertNu, edgeNu, PhiOnly)
    INTEGER, INTENT(IN) :: orderS, nVert, nEdge
    REAL(dp), INTENT(IN) :: nu
    INTEGER, INTENT(IN) :: vertIds(nVert), edgeA(nEdge), edgeB(nEdge)
    REAL(dp), INTENT(IN), OPTIONAL :: vertNu(:), edgeNu(:)
    LOGICAL, INTENT(IN), OPTIONAL :: PhiOnly
    INTEGER :: idx
    LOGICAL :: po
    REAL(dp) :: zNu(MAX(1,nVert))
    REAL(dp) :: zENu(MAX(1,nEdge))

    po = .FALSE.
    IF (PRESENT(PhiOnly)) po = PhiOnly
    zNu = nu; zENu = nu
    IF (PRESENT(vertNu)) THEN
      IF (nVert > 0) zNu(1:nVert) = vertNu(1:nVert)
    END IF
    IF (PRESENT(edgeNu)) THEN
      IF (nEdge > 0) zENu(1:nEdge) = edgeNu(1:nEdge)
    END IF
    IF (ASSOCIATED(SB_QuadCleanup)) CALL SB_QuadCleanup()
    SB_OrthLocked = .FALSE.
    idx = SB_FindSolverConfig(0)
    IF (idx == 0) THEN
      idx = SB_NewConfigSlot(0)
    END IF
    IF (PRESENT(vertNu) .AND. PRESENT(edgeNu)) THEN
      CALL SB_FillConfig(SB_Configs(idx), orderS, nu, nVert, vertIds, &
          nEdge, edgeA, edgeB, vertNu, edgeNu, .FALSE., .FALSE., .FALSE., po)
    ELSE IF (PRESENT(vertNu)) THEN
      CALL SB_FillConfig(SB_Configs(idx), orderS, nu, nVert, vertIds, &
          nEdge, edgeA, edgeB, vertNu, zENu, .FALSE., .FALSE., .FALSE., po)
    ELSE IF (PRESENT(edgeNu)) THEN
      CALL SB_FillConfig(SB_Configs(idx), orderS, nu, nVert, vertIds, &
          nEdge, edgeA, edgeB, zNu, edgeNu, .FALSE., .FALSE., .FALSE., po)
    ELSE
      CALL SB_FillConfig(SB_Configs(idx), orderS, nu, nVert, vertIds, &
          nEdge, edgeA, edgeB, zNu, zENu, .FALSE., .FALSE., .FALSE., po)
    END IF
    CALL SB_LoadConfig(idx, NULL())
  END SUBROUTINE SB_SetFeatures

!------------------------------------------------------------------------------
!> Register singular features for an H1 potential enrichment without activating
!> the H(curl) edge basis that shares the same feature tables.
!------------------------------------------------------------------------------
  SUBROUTINE SB_SetPhiFeatures(orderS, nu, nVert, vertIds, nEdge, edgeA, edgeB, &
      vertNu, edgeNu)
    INTEGER, INTENT(IN) :: orderS, nVert, nEdge
    REAL(dp), INTENT(IN) :: nu
    INTEGER, INTENT(IN) :: vertIds(nVert), edgeA(nEdge), edgeB(nEdge)
    REAL(dp), INTENT(IN), OPTIONAL :: vertNu(:), edgeNu(:)
    CALL SB_SetFeatures(orderS, nu, nVert, vertIds, nEdge, edgeA, edgeB, &
        vertNu, edgeNu, PhiOnly=.TRUE.)
  END SUBROUTINE SB_SetPhiFeatures

!------------------------------------------------------------------------------
!> Register one singular-enabled solver with its own feature configuration.
!------------------------------------------------------------------------------
  SUBROUTINE SB_RegisterSolver(solverId, Mesh, orderS, nu, nVert, vertIds, &
      nEdge, edgeA, edgeB, vertNu, edgeNu, phiCounts, phiActive, orth, phiOnly)
    INTEGER, INTENT(IN) :: solverId
    TYPE(Mesh_t), POINTER :: Mesh
    INTEGER, INTENT(IN) :: orderS, nVert, nEdge
    REAL(dp), INTENT(IN) :: nu
    INTEGER, INTENT(IN) :: vertIds(:), edgeA(:), edgeB(:)
    REAL(dp), INTENT(IN), OPTIONAL :: vertNu(:), edgeNu(:)
    LOGICAL, INTENT(IN), OPTIONAL :: phiCounts, phiActive, orth, phiOnly
    LOGICAL :: pc, pa, or, po
    INTEGER :: idx
    REAL(dp) :: zNu(MAX(1,nVert)), zENu(MAX(1,nEdge))

    pc = .FALSE.; pa = .FALSE.; or = .FALSE.; po = .FALSE.
    IF (PRESENT(phiCounts)) pc = phiCounts
    IF (PRESENT(phiActive)) pa = phiActive
    IF (PRESENT(orth)) or = orth
    IF (PRESENT(phiOnly)) po = phiOnly
    zNu = nu; zENu = nu
    IF (PRESENT(vertNu)) THEN
      IF (nVert > 0) zNu(1:nVert) = vertNu(1:nVert)
    END IF
    IF (PRESENT(edgeNu)) THEN
      IF (nEdge > 0) zENu(1:nEdge) = edgeNu(1:nEdge)
    END IF
    idx = SB_FindSolverConfig(solverId)
    IF (idx == 0) THEN
      idx = SB_NewConfigSlot(solverId)
    ELSE
      SB_Configs(idx) % nPhiLinks = 0
      IF (ALLOCATED(SB_Configs(idx) % phiLinks)) &
          DEALLOCATE(SB_Configs(idx) % phiLinks)
    END IF
    IF (PRESENT(vertNu) .AND. PRESENT(edgeNu)) THEN
      CALL SB_FillConfig(SB_Configs(idx), orderS, nu, nVert, vertIds, &
          nEdge, edgeA, edgeB, vertNu, edgeNu, pc, pa, or, po)
    ELSE IF (PRESENT(vertNu)) THEN
      CALL SB_FillConfig(SB_Configs(idx), orderS, nu, nVert, vertIds, &
          nEdge, edgeA, edgeB, vertNu, zENu, pc, pa, or, po)
    ELSE IF (PRESENT(edgeNu)) THEN
      CALL SB_FillConfig(SB_Configs(idx), orderS, nu, nVert, vertIds, &
          nEdge, edgeA, edgeB, zNu, edgeNu, pc, pa, or, po)
    ELSE
      CALL SB_FillConfig(SB_Configs(idx), orderS, nu, nVert, vertIds, &
          nEdge, edgeA, edgeB, zNu, zENu, pc, pa, or, po)
    END IF
    CALL SB_LoadConfig(idx, Mesh)
  END SUBROUTINE SB_RegisterSolver

!------------------------------------------------------------------------------
!> Activate the configuration that belongs to the solver about to run.
!> Unknown solvers leave the active configuration unchanged.
!------------------------------------------------------------------------------
  SUBROUTINE SB_ActivateSolver(solverId, Mesh)
    INTEGER, INTENT(IN) :: solverId
    TYPE(Mesh_t), POINTER :: Mesh
    INTEGER :: idx
    idx = SB_FindConfigForSolver(solverId)
    IF (idx <= 0) RETURN
    IF (SB_ActiveConfig /= idx) THEN
      CALL SB_LoadConfig(idx, Mesh)
    ELSE IF (ASSOCIATED(Mesh)) THEN
      IF (SB_Configs(idx) % nEdges /= Mesh % NumberOfEdges .OR. &
          SB_Configs(idx) % nFaces /= Mesh % NumberOfFaces .OR. &
          SB_Configs(idx) % nBulk /= Mesh % NumberOfBulkElements .OR. &
          .NOT. ALLOCATED(SB_Configs(idx) % edgeSB) .OR. &
          .NOT. ASSOCIATED(SB_Configs(idx) % mesh, Mesh)) THEN
        CALL SB_ApplyConfigToMesh(idx, Mesh)
      ELSE
        ! Re-install this configuration's counts in case another solver
        ! overwrote the shared mesh fields while this one was inactive.
        SB_Configs(idx) % mesh => Mesh
        CALL SB_InstallMeshCounts(idx)
      END IF
    END IF
  END SUBROUTINE SB_ActivateSolver

  SUBROUTINE SB_InstallMeshCounts(idx)
    INTEGER, INTENT(IN) :: idx
    TYPE(SB_Config_t), POINTER :: cfg
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Element_t), POINTER :: Element
    INTEGER :: i
    cfg => SB_Configs(idx)
    Mesh => cfg % mesh
    IF (.NOT. ASSOCIATED(Mesh)) RETURN
    IF (ASSOCIATED(Mesh % Edges)) THEN
      DO i = 1, Mesh % NumberOfEdges
        Element => Mesh % Edges(i)
        IF (.NOT. ASSOCIATED(Element)) CYCLE
        Element % SBDOFs = 0; Element % SBPhiDOFs = 0
        IF (i <= SIZE(cfg % edgeSB)) THEN
          Element % SBDOFs = cfg % edgeSB(i)
          Element % SBPhiDOFs = cfg % edgePhi(i)
        END IF
      END DO
    END IF
    IF (ASSOCIATED(Mesh % Faces)) THEN
      DO i = 1, Mesh % NumberOfFaces
        Element => Mesh % Faces(i)
        IF (.NOT. ASSOCIATED(Element)) CYCLE
        Element % SBDOFs = 0; Element % SBPhiDOFs = 0
        IF (i <= SIZE(cfg % faceSB)) THEN
          Element % SBDOFs = cfg % faceSB(i)
          Element % SBPhiDOFs = cfg % facePhi(i)
        END IF
      END DO
    END IF
    DO i = 1, Mesh % NumberOfBulkElements
      Element => Mesh % Elements(i)
      IF (.NOT. ASSOCIATED(Element)) CYCLE
      Element % SBDOFs = 0; Element % SBPhiDOFs = 0
      IF (i <= SIZE(cfg % elemSB)) THEN
        Element % SBDOFs = cfg % elemSB(i)
        Element % SBPhiDOFs = cfg % elemPhi(i)
      END IF
    END DO
    Mesh % MaxSBEdgeDOFs = cfg % maxSBEdge
    Mesh % MaxSBFaceDOFs = cfg % maxSBFace
    Mesh % MaxSBBubbleDOFs = cfg % maxSBBubble
    Mesh % MaxPhiEdgeDOFs = cfg % maxPhiEdge
    Mesh % MaxPhiFaceDOFs = cfg % maxPhiFace
    Mesh % MaxPhiBubbleDOFs = cfg % maxPhiBubble
  END SUBROUTINE SB_InstallMeshCounts

!------------------------------------------------------------------------------
!> Remove one solver's configuration and any auxiliary links to it.
!------------------------------------------------------------------------------
  SUBROUTINE SB_UnregisterSolver(solverId)
    INTEGER, INTENT(IN) :: solverId
    INTEGER :: q, r, idx
    LOGICAL :: wasActive
    idx = SB_FindSolverConfig(solverId)
    IF (idx <= 0) RETURN
    wasActive = (SB_ActiveConfig == idx)
    DO q = 1, SB_NConfigs
      DO r = SB_Configs(q) % nPhiLinks, 1, -1
        IF (SB_Configs(q) % phiLinks(r) == solverId) THEN
          SB_Configs(q) % phiLinks(r:SB_Configs(q) % nPhiLinks - 1) = &
              SB_Configs(q) % phiLinks(r + 1:SB_Configs(q) % nPhiLinks)
          SB_Configs(q) % nPhiLinks = SB_Configs(q) % nPhiLinks - 1
        END IF
      END DO
    END DO
    IF (ALLOCATED(SB_Configs(idx) % vertIds)) DEALLOCATE(SB_Configs(idx) % vertIds)
    IF (ALLOCATED(SB_Configs(idx) % vertNu)) DEALLOCATE(SB_Configs(idx) % vertNu)
    IF (ALLOCATED(SB_Configs(idx) % edgeIds)) DEALLOCATE(SB_Configs(idx) % edgeIds)
    IF (ALLOCATED(SB_Configs(idx) % edgeNu)) DEALLOCATE(SB_Configs(idx) % edgeNu)
    IF (ALLOCATED(SB_Configs(idx) % phiLinks)) DEALLOCATE(SB_Configs(idx) % phiLinks)
    IF (ALLOCATED(SB_Configs(idx) % edgeSB)) DEALLOCATE(SB_Configs(idx) % edgeSB)
    IF (ALLOCATED(SB_Configs(idx) % faceSB)) DEALLOCATE(SB_Configs(idx) % faceSB)
    IF (ALLOCATED(SB_Configs(idx) % elemSB)) DEALLOCATE(SB_Configs(idx) % elemSB)
    IF (ALLOCATED(SB_Configs(idx) % edgePhi)) DEALLOCATE(SB_Configs(idx) % edgePhi)
    IF (ALLOCATED(SB_Configs(idx) % facePhi)) DEALLOCATE(SB_Configs(idx) % facePhi)
    IF (ALLOCATED(SB_Configs(idx) % elemPhi)) DEALLOCATE(SB_Configs(idx) % elemPhi)
    SB_Configs(idx) % solverId = -1
    SB_Configs(idx) % active = .FALSE.
    SB_Configs(idx) % nPhiLinks = 0
    SB_Configs(idx) % mesh => NULL()
    IF (wasActive) THEN
      ! Keep the slot in the table; it is now unused and inactive.
      SB_Configs(idx) % solverId = -1
      CALL SB_LoadConfig(0, NULL())
    END IF
  END SUBROUTINE SB_UnregisterSolver

!------------------------------------------------------------------------------
!> Attach an auxiliary phi-enriched scalar solver to a primary solver's
!> singular configuration (used by the AMS scalar auxiliary space).
!------------------------------------------------------------------------------
  SUBROUTINE SB_LinkPhiOnly(primarySolverId, auxSolverId)
    INTEGER, INTENT(IN) :: primarySolverId, auxSolverId
    INTEGER :: idx, q, r
    LOGICAL :: present
    idx = SB_FindSolverConfig(primarySolverId)
    IF (idx <= 0) RETURN
    present = .FALSE.
    DO q = 1, SB_NConfigs
      DO r = 1, SB_Configs(q) % nPhiLinks
        IF (SB_Configs(q) % phiLinks(r) == auxSolverId) THEN
          present = .TRUE.
          EXIT
        END IF
      END DO
    END DO
    IF (present) RETURN
    IF (.NOT. ALLOCATED(SB_Configs(idx) % phiLinks)) THEN
      ALLOCATE(SB_Configs(idx) % phiLinks(4))
    ELSE IF (SB_Configs(idx) % nPhiLinks >= SIZE(SB_Configs(idx) % phiLinks)) THEN
      BLOCK
        INTEGER, ALLOCATABLE :: tmp(:)
        ALLOCATE(tmp(2 * SIZE(SB_Configs(idx) % phiLinks)))
        tmp(1:SB_Configs(idx) % nPhiLinks) = &
            SB_Configs(idx) % phiLinks(1:SB_Configs(idx) % nPhiLinks)
        CALL MOVE_ALLOC(tmp, SB_Configs(idx) % phiLinks)
      END BLOCK
    END IF
    SB_Configs(idx) % nPhiLinks = SB_Configs(idx) % nPhiLinks + 1
    SB_Configs(idx) % phiLinks(SB_Configs(idx) % nPhiLinks) = auxSolverId
    IF (.NOT. SB_Configs(idx) % phiCounts) THEN
      SB_Configs(idx) % phiCounts = .TRUE.
      IF (ASSOCIATED(SB_Configs(idx) % mesh)) THEN
        IF (SB_ActiveConfig == idx) THEN
          CALL SB_LoadConfig(idx, SB_Configs(idx) % mesh)
        ELSE
          BLOCK
            INTEGER :: saveIdx
            TYPE(Mesh_t), POINTER :: SaveMesh
            saveIdx = SB_ActiveConfig
            SaveMesh => NULL()
            IF (saveIdx > 0) SaveMesh => SB_Configs(saveIdx) % mesh
            CALL SB_LoadConfig(idx, SB_Configs(idx) % mesh)
            IF (saveIdx > 0) CALL SB_LoadConfig(saveIdx, SaveMesh)
          END BLOCK
        END IF
      END IF
    END IF
  END SUBROUTINE SB_LinkPhiOnly

  LOGICAL FUNCTION SB_HasSolverConfig(solverId)
    INTEGER, INTENT(IN) :: solverId
    SB_HasSolverConfig = SB_FindSolverConfig(solverId) > 0
  END FUNCTION SB_HasSolverConfig

  PURE LOGICAL FUNCTION SB_IsPhiOnlyFor(solverId)
    INTEGER, INTENT(IN) :: solverId
    INTEGER :: q, r
    SB_IsPhiOnlyFor = .FALSE.
    IF (SB_ActiveConfig <= 0) RETURN
    IF (.NOT. SB_Configs(SB_ActiveConfig) % phiCounts) RETURN
    IF (SB_Configs(SB_ActiveConfig) % solverId == solverId) RETURN
    DO r = 1, SB_Configs(SB_ActiveConfig) % nPhiLinks
      IF (SB_Configs(SB_ActiveConfig) % phiLinks(r) == solverId) THEN
        SB_IsPhiOnlyFor = .TRUE.
        RETURN
      END IF
    END DO
  END FUNCTION SB_IsPhiOnlyFor
  SUBROUTINE SB_ClearFeatures()
    INTEGER :: q
    SB_Active = .FALSE.
    SB_SolverId = -1
    SB_PhiActive = .FALSE.
    SB_PhiBoundaryActive = .FALSE.
    SB_PhiCountsEnabled = .FALSE.
    SB_PhiSolverId = -1
    SB_Order = 0
    SB_Nu = 0.0_dp
    SB_OrthActive = .FALSE.
    SB_OrthLocked = .FALSE.
    IF (ALLOCATED(SB_OrthCache)) DEALLOCATE(SB_OrthCache)
    SB_OrthCount = 0
    IF (ALLOCATED(SB_Configs)) THEN
      DO q = 1, SB_NConfigs
        IF (ALLOCATED(SB_Configs(q) % vertIds)) DEALLOCATE(SB_Configs(q) % vertIds)
        IF (ALLOCATED(SB_Configs(q) % vertNu)) DEALLOCATE(SB_Configs(q) % vertNu)
        IF (ALLOCATED(SB_Configs(q) % edgeIds)) DEALLOCATE(SB_Configs(q) % edgeIds)
        IF (ALLOCATED(SB_Configs(q) % edgeNu)) DEALLOCATE(SB_Configs(q) % edgeNu)
        IF (ALLOCATED(SB_Configs(q) % phiLinks)) DEALLOCATE(SB_Configs(q) % phiLinks)
        IF (ALLOCATED(SB_Configs(q) % edgeSB)) DEALLOCATE(SB_Configs(q) % edgeSB)
        IF (ALLOCATED(SB_Configs(q) % faceSB)) DEALLOCATE(SB_Configs(q) % faceSB)
        IF (ALLOCATED(SB_Configs(q) % elemSB)) DEALLOCATE(SB_Configs(q) % elemSB)
        IF (ALLOCATED(SB_Configs(q) % edgePhi)) DEALLOCATE(SB_Configs(q) % edgePhi)
        IF (ALLOCATED(SB_Configs(q) % facePhi)) DEALLOCATE(SB_Configs(q) % facePhi)
        IF (ALLOCATED(SB_Configs(q) % elemPhi)) DEALLOCATE(SB_Configs(q) % elemPhi)
      END DO
      DEALLOCATE(SB_Configs)
    END IF
    SB_NConfigs = 0
    SB_ActiveConfig = 0
    IF (ASSOCIATED(SB_QuadCleanup)) CALL SB_QuadCleanup()
    SB_NVert = 0
    SB_NEdge = 0
    SB_MixedGrade = 3
    IF (ALLOCATED(SB_VertIds)) DEALLOCATE(SB_VertIds)
    IF (ALLOCATED(SB_VertNu)) DEALLOCATE(SB_VertNu)
    IF (ALLOCATED(SB_EdgeIds)) DEALLOCATE(SB_EdgeIds)
    IF (ALLOCATED(SB_EdgeNu)) DEALLOCATE(SB_EdgeNu)
    SB_FeatureVersion = SB_NextVersion + 1
    SB_NextVersion = SB_FeatureVersion
  END SUBROUTINE SB_ClearFeatures

!------------------------------------------------------------------------------
!> Register a callback that releases solver-owned quadrature caches when the
!> singular features are cleared or replaced. Pass no argument to clear it.
!------------------------------------------------------------------------------
  SUBROUTINE SB_SetQuadCleanup(proc)
    PROCEDURE(SB_QuadCleanupProc), OPTIONAL :: proc
    IF (PRESENT(proc)) THEN
      SB_QuadCleanup => proc
    ELSE
      NULLIFY(SB_QuadCleanup)
    END IF
  END SUBROUTINE SB_SetQuadCleanup

  PURE LOGICAL FUNCTION SB_HasVertex(gid)
    INTEGER, INTENT(IN) :: gid
    INTEGER :: lo, hi, mid
    SB_HasVertex = .FALSE.
    lo = 1; hi = SB_NVert
    DO WHILE (lo <= hi)
      mid = (lo + hi) / 2
      IF (SB_VertIds(mid) == gid) THEN
        SB_HasVertex = .TRUE.
        RETURN
      ELSE IF (SB_VertIds(mid) < gid) THEN
        lo = mid + 1
      ELSE
        hi = mid - 1
      END IF
    END DO
  END FUNCTION SB_HasVertex

  PURE LOGICAL FUNCTION SB_HasEdge(g1, g2)
    INTEGER, INTENT(IN) :: g1, g2
    INTEGER :: lo, hi, mid, ea, eb
    SB_HasEdge = .FALSE.
    ea = MIN(g1, g2); eb = MAX(g1, g2)
    lo = 1; hi = SB_NEdge
    DO WHILE (lo <= hi)
      mid = (lo + hi) / 2
      IF (SB_EdgeIds(1, mid) == ea .AND. SB_EdgeIds(2, mid) == eb) THEN
        SB_HasEdge = .TRUE.
        RETURN
      ELSE IF (SB_EdgeIds(1, mid) < ea .OR. &
          (SB_EdgeIds(1, mid) == ea .AND. SB_EdgeIds(2, mid) < eb)) THEN
        lo = mid + 1
      ELSE
        hi = mid - 1
      END IF
    END DO
  END FUNCTION SB_HasEdge

  PURE REAL(dp) FUNCTION SB_VertexExponent(gid)
    INTEGER, INTENT(IN) :: gid
    INTEGER :: lo, hi, mid
    SB_VertexExponent = SB_Nu
    lo = 1; hi = SB_NVert
    DO WHILE (lo <= hi)
      mid = (lo + hi) / 2
      IF (SB_VertIds(mid) == gid) THEN
        SB_VertexExponent = SB_VertNu(mid)
        RETURN
      ELSE IF (SB_VertIds(mid) < gid) THEN
        lo = mid + 1
      ELSE
        hi = mid - 1
      END IF
    END DO
  END FUNCTION SB_VertexExponent

  PURE REAL(dp) FUNCTION SB_EdgeExponent(g1, g2)
    INTEGER, INTENT(IN) :: g1, g2
    INTEGER :: lo, hi, mid, ea, eb
    SB_EdgeExponent = SB_Nu
    ea = MIN(g1, g2); eb = MAX(g1, g2)
    lo = 1; hi = SB_NEdge
    DO WHILE (lo <= hi)
      mid = (lo + hi) / 2
      IF (SB_EdgeIds(1, mid) == ea .AND. SB_EdgeIds(2, mid) == eb) THEN
        SB_EdgeExponent = SB_EdgeNu(mid)
        RETURN
      ELSE IF (SB_EdgeIds(1, mid) < ea .OR. &
          (SB_EdgeIds(1, mid) == ea .AND. SB_EdgeIds(2, mid) < eb)) THEN
        lo = mid + 1
      ELSE
        hi = mid - 1
      END IF
    END DO
  END FUNCTION SB_EdgeExponent

  PURE INTEGER FUNCTION SB_GetMixedGrade()
    SB_GetMixedGrade = SB_MixedGrade
  END FUNCTION SB_GetMixedGrade

!------------------------------------------------------------------------------
!> True when an element touches singular features with different exponents.
!------------------------------------------------------------------------------
  PURE LOGICAL FUNCTION SB_ElementHasMixedNu(globalIds)
    INTEGER, INTENT(IN) :: globalIds(0:3)
    LOGICAL :: have, mixed
    INTEGER :: q, u, v
    INTEGER(int64) :: refKey, key
    REAL(dp) :: val

    have = .FALSE.
    mixed = .FALSE.
    refKey = 0_int64
    DO q = 0, 3
      IF (SB_HasVertex(globalIds(q))) THEN
        val = SB_VertexExponent(globalIds(q))
        key = NINT(val * 1.0e12_dp, int64)
        IF (have) THEN
          IF (key /= refKey) mixed = .TRUE.
        ELSE
          refKey = key
          have = .TRUE.
        END IF
      END IF
    END DO
    DO q = 0, 5
      u = ELMER_EDGE_ENDS(1, q + 1); v = ELMER_EDGE_ENDS(2, q + 1)
      IF (SB_HasEdge(globalIds(u), globalIds(v))) THEN
        val = SB_EdgeExponent(globalIds(u), globalIds(v))
        key = NINT(val * 1.0e12_dp, int64)
        IF (have) THEN
          IF (key /= refKey) mixed = .TRUE.
        ELSE
          refKey = key
          have = .TRUE.
        END IF
      END IF
    END DO
    SB_ElementHasMixedNu = mixed
  END FUNCTION SB_ElementHasMixedNu

  PURE INTEGER FUNCTION SB_Comb(n, k)
    INTEGER, INTENT(IN) :: n, k
    INTEGER :: q
    IF (k < 0 .OR. k > n .OR. n < 0) THEN
      SB_Comb = 0
      RETURN
    END IF
    SB_Comb = 1
    DO q = 1, k
      SB_Comb = SB_Comb * (n - k + q) / q
    END DO
  END FUNCTION SB_Comb

  SUBROUTINE SB_ElementMasksElmer(globalIds, vertexMask, edgeMask)
    INTEGER, INTENT(IN) :: globalIds(0:3)
    LOGICAL, INTENT(OUT) :: vertexMask(0:3), edgeMask(0:5)
    INTEGER :: q, u, v
    DO q = 0, 3
      vertexMask(q) = SB_HasVertex(globalIds(q))
    END DO
    DO q = 0, 5
      u = ELMER_EDGE_ENDS(1, q + 1); v = ELMER_EDGE_ENDS(2, q + 1)
      edgeMask(q) = SB_HasEdge(globalIds(u), globalIds(v))
    END DO
  END SUBROUTINE SB_ElementMasksElmer

  SUBROUTINE SB_EntityCountsElmer(globalIds, edgeCount, faceCount, bubbleCount)
    INTEGER, INTENT(IN) :: globalIds(0:3)
    INTEGER, INTENT(OUT) :: edgeCount(0:5), faceCount(0:3), bubbleCount
    LOGICAL :: vMask(0:3), eMask(0:5)
    INTEGER :: q, r, u, v, w, s, nf, fVerts(3)
    CALL SB_ElementMasksElmer(globalIds, vMask, eMask)
    s = SB_Order
    DO q = 0, 5
      u = ELMER_EDGE_ENDS(1, q + 1); v = ELMER_EDGE_ENDS(2, q + 1)
      edgeCount(q) = 0
      IF (vMask(u)) edgeCount(q) = edgeCount(q) + s
      IF (vMask(v)) edgeCount(q) = edgeCount(q) + s
    END DO
    DO q = 0, 3
      nf = 0
      DO r = 1, 3
        fVerts(r) = ELMER_FACE_VERTS(r, q + 1)
        IF (vMask(fVerts(r))) nf = nf + SB_Comb(s, 2) + SB_Comb(s + 1, 2)
      END DO
      DO r = 1, 3
        u = fVerts(MOD(r - 1, 3) + 1)
        v = fVerts(MOD(r, 3) + 1)
        IF (SB_HasEdge(globalIds(u), globalIds(v))) &
            nf = nf + SB_Comb(s + 1, 2)
      END DO
      faceCount(q) = nf
    END DO
    bubbleCount = 0
    DO q = 0, 3
      IF (vMask(q)) bubbleCount = bubbleCount + SB_Comb(s, 3) + &
          2 * SB_Comb(s + 1, 3)
    END DO
    DO q = 0, 5
      u = ELMER_EDGE_ENDS(1, q + 1); v = ELMER_EDGE_ENDS(2, q + 1)
      IF (SB_HasEdge(globalIds(u), globalIds(v))) &
          bubbleCount = bubbleCount + SB_Comb(s + 1, 3) + SB_Comb(s + 2, 3)
    END DO
  END SUBROUTINE SB_EntityCountsElmer

  SUBROUTINE SB_Add4(desc, n, family, i, j, k, l, m, total)
    TYPE(SingularDescriptor_t), ALLOCATABLE, INTENT(INOUT) :: desc(:)
    INTEGER, INTENT(INOUT) :: n
    INTEGER, INTENT(IN) :: family, i, j, k, l, m, total
    INTEGER :: a, b, c, d
    DO a = 1, total - 3
      DO b = 1, total - a - 2
        DO c = 1, total - a - b - 1
          d = total - a - b - c
          n = n + 1
          desc(n) = SingularDescriptor_t(family, i, j, k, l, a, b, c, d, m)
        END DO
      END DO
    END DO
  END SUBROUTINE SB_Add4

  SUBROUTINE SB_Add3(desc, n, family, i, j, k, l, m, total)
    TYPE(SingularDescriptor_t), ALLOCATABLE, INTENT(INOUT) :: desc(:)
    INTEGER, INTENT(INOUT) :: n
    INTEGER, INTENT(IN) :: family, i, j, k, l, m, total
    INTEGER :: a, b, c
    DO a = 1, total - 2
      DO b = 1, total - a - 1
        c = total - a - b
        n = n + 1
        desc(n) = SingularDescriptor_t(family, i, j, k, l, a, b, c, 0, m)
      END DO
    END DO
  END SUBROUTINE SB_Add3

  SUBROUTINE SB_SortFacesByRank(nf, fj, fk, fl, rank, orderFace)
    INTEGER, INTENT(IN) :: nf, fj(3), fk(3), fl(3), rank(0:3)
    INTEGER, INTENT(OUT) :: orderFace(3)
    INTEGER :: q, r, key, cmp
    DO q = 1, nf
      orderFace(q) = q
    END DO
    DO q = 2, nf
      key = orderFace(q)
      r = q - 1
      DO WHILE (r >= 1)
        cmp = 0
        IF (rank(fj(orderFace(r))) /= rank(fj(key))) THEN
          IF (rank(fj(orderFace(r))) < rank(fj(key))) cmp = -1
          IF (rank(fj(orderFace(r))) > rank(fj(key))) cmp = 1
        ELSE IF (rank(fk(orderFace(r))) /= rank(fk(key))) THEN
          IF (rank(fk(orderFace(r))) < rank(fk(key))) cmp = -1
          IF (rank(fk(orderFace(r))) > rank(fk(key))) cmp = 1
        ELSE
          IF (rank(fl(orderFace(r))) <= rank(fl(key))) cmp = -1
          IF (rank(fl(orderFace(r))) > rank(fl(key))) cmp = 1
        END IF
        IF (cmp <= 0) EXIT
        orderFace(r + 1) = orderFace(r)
        r = r - 1
      END DO
      orderFace(r + 1) = key
    END DO
  END SUBROUTINE SB_SortFacesByRank

!------------------------------------------------------------------------------
!> Enumerate singular descriptors in Elmer's local edge/face/bubble order.
!------------------------------------------------------------------------------
  SUBROUTINE SB_EnumerateElmerDescriptors(globalIds, vertexOrder, desc, nDesc, &
      edgeStart, edgeCount, faceStart, faceCount, bubbleStart, bubbleCount)
    INTEGER, INTENT(IN) :: globalIds(0:3), vertexOrder(0:3)
    TYPE(SingularDescriptor_t), ALLOCATABLE, INTENT(OUT) :: desc(:)
    INTEGER, INTENT(OUT) :: nDesc, edgeStart(0:5), edgeCount(0:5)
    INTEGER, INTENT(OUT) :: faceStart(0:3), faceCount(0:3)
    INTEGER, INTENT(OUT) :: bubbleStart, bubbleCount

    INTEGER :: rank(0:3), s, totalCount, q, r, e, f, u, v, w, i, j, k, l
    INTEGER :: ec(0:5), fc(0:3), bc
    LOGICAL :: vMask(0:3), eMask(0:5)
    INTEGER :: fv(3), tmp(3), fList(3,4), nfList, nfJ(3), nfK(3), nfL(3)
    INTEGER :: orderFace(3), faceCountI, t1, t2
    INTEGER :: k0, l0, third, opp, rem(3), nrem

    CALL SB_EntityCountsElmer(globalIds, ec, fc, bc)
    totalCount = SUM(ec) + SUM(fc) + bc
    nDesc = 0
    ALLOCATE(desc(MAX(1, totalCount)))
    IF (totalCount == 0) THEN
      edgeStart = 0; edgeCount = 0; faceStart = 0; faceCount = 0
      bubbleStart = 0; bubbleCount = 0
      RETURN
    END IF
    DO q = 0, 3
      rank(vertexOrder(q)) = q
    END DO
    s = SB_Order
    CALL SB_ElementMasksElmer(globalIds, vMask, eMask)

    ! Local edges.
    DO e = 0, 5
      edgeStart(e) = nDesc
      u = ELMER_EDGE_ENDS(1, e + 1); v = ELMER_EDGE_ENDS(2, e + 1)
      IF (rank(u) < rank(v)) THEN
        i = u; j = v
      ELSE
        i = v; j = u
      END IF
      nrem = 0
      DO q = 0, 3
        IF (q /= i .AND. q /= j) THEN
          nrem = nrem + 1
          rem(nrem) = q
        END IF
      END DO
      IF (rank(rem(1)) > rank(rem(2))) THEN
        k = rem(2); l = rem(1)
      ELSE
        k = rem(1); l = rem(2)
      END IF
      DO q = 1, 2
        IF (q == 1) THEN
          t1 = i; t2 = j
        ELSE
          t1 = j; t2 = i
        END IF
        IF (vMask(t1)) THEN
          DO r = 1, s
            nDesc = nDesc + 1
            desc(nDesc) = SingularDescriptor_t(SB_NODE_GRAD, t1, t2, k, l, &
                r, s + 1 - r, 0, 0, s + 1)
          END DO
        END IF
      END DO
      edgeCount(e) = nDesc - edgeStart(e)
    END DO

    ! Local faces.
    DO f = 0, 3
      faceStart(f) = nDesc
      DO r = 1, 3
        fv(r) = ELMER_FACE_VERTS(r, f + 1)
      END DO
      ! Sort face vertices by global rank.
      DO q = 2, 3
        w = fv(q)
        r = q - 1
        DO WHILE (r >= 1)
          IF (rank(fv(r)) <= rank(w)) EXIT
          fv(r + 1) = fv(r)
          r = r - 1
        END DO
        fv(r + 1) = w
      END DO
      l = -1
      DO q = 0, 3
        IF (ALL(ELMER_FACE_VERTS(:, f + 1) /= q)) l = q
      END DO
      ! Node-singular face modes, grouped by singular face vertex.
      DO q = 1, 3
        i = fv(q)
        IF (.NOT. vMask(i)) CYCLE
        IF (rank(fv(MOD(q, 3) + 1)) < rank(fv(MOD(q + 1, 3) + 1))) THEN
          j = fv(MOD(q, 3) + 1); k = fv(MOD(q + 1, 3) + 1)
        ELSE
          j = fv(MOD(q + 1, 3) + 1); k = fv(MOD(q, 3) + 1)
        END IF
        CALL SB_Add3(desc, nDesc, SB_NODE_GRAD, i, j, k, l, s + 1, s + 1)
        CALL SB_Add3(desc, nDesc, SB_NODE_ROT, i, j, k, l, s + 2, s + 2)
      END DO
      ! Edge-singular gradient face modes on singular face edges.
      DO q = 1, 3
        u = fv(MOD(q - 1, 3) + 1); v = fv(MOD(q, 3) + 1)
        IF (.NOT. SB_HasEdge(globalIds(u), globalIds(v))) CYCLE
        third = fv(MOD(q + 1, 3) + 1)
        CALL SB_Add3(desc, nDesc, SB_EDGE_GRAD, u, v, third, l, s + 2, s + 2)
      END DO
      faceCount(f) = nDesc - faceStart(f)
    END DO

    ! Element bubbles.
    bubbleStart = nDesc
    ! Node-singular volume modes.
    DO i = 0, 3
      IF (.NOT. vMask(i)) CYCLE
      nrem = 0
      DO q = 0, 3
        IF (q /= i) THEN
          nrem = nrem + 1
          rem(nrem) = q
        END IF
      END DO
      DO q = 2, 3
        w = rem(q)
        r = q - 1
        DO WHILE (r >= 1)
          IF (rank(rem(r)) <= rank(w)) EXIT
          rem(r + 1) = rem(r)
          r = r - 1
        END DO
        rem(r + 1) = w
      END DO
      j = rem(1)
      IF (rank(rem(2)) < rank(rem(3))) THEN
        k = rem(2); l = rem(3)
      ELSE
        k = rem(3); l = rem(2)
      END IF
      IF (s >= 3) CALL SB_Add4(desc, nDesc, SB_NODE_GRAD, i, j, k, l, &
          s + 1, s + 1)
      ! Rotational volume modes: two faces sharing node i.
      nfList = 0
      DO f = 0, 3
        IF (ALL(ELMER_FACE_VERTS(:, f + 1) /= i)) CYCLE
        nfList = nfList + 1
        ! sort face vertices by rank for canonical j,k
        DO r = 1, 3
          tmp(r) = ELMER_FACE_VERTS(r, f + 1)
        END DO
        DO q = 2, 3
          w = tmp(q)
          r = q - 1
          DO WHILE (r >= 1)
            IF (rank(tmp(r)) <= rank(w)) EXIT
            tmp(r + 1) = tmp(r)
            r = r - 1
          END DO
          tmp(r + 1) = w
        END DO
        ! tmp(1) is i (lowest or not? i is on face; sort all, then others)
        nrem = 0
        DO q = 1, 3
          IF (tmp(q) /= i) THEN
            nrem = nrem + 1
            rem(nrem) = tmp(q)
          END IF
        END DO
        nfJ(nfList) = rem(1); nfK(nfList) = rem(2)
        DO q = 0, 3
          IF (ALL(ELMER_FACE_VERTS(:, f + 1) /= q)) nfL(nfList) = q
        END DO
      END DO
      CALL SB_SortFacesByRank(nfList, nfJ, nfK, nfL, rank, orderFace)
      DO q = 1, MIN(2, nfList)
        r = orderFace(q)
        CALL SB_Add4(desc, nDesc, SB_NODE_ROT, i, nfJ(r), nfK(r), nfL(r), &
            s + 2, s + 2)
      END DO
    END DO
    ! Edge-singular volume modes.
    DO e = 0, 5
      u = ELMER_EDGE_ENDS(1, e + 1); v = ELMER_EDGE_ENDS(2, e + 1)
      IF (.NOT. SB_HasEdge(globalIds(u), globalIds(v))) CYCLE
      IF (rank(u) < rank(v)) THEN
        i = u; j = v
      ELSE
        i = v; j = u
      END IF
      nrem = 0
      DO q = 0, 3
        IF (q /= i .AND. q /= j) THEN
          nrem = nrem + 1
          rem(nrem) = q
        END IF
      END DO
      IF (rank(rem(1)) < rank(rem(2))) THEN
        k0 = rem(1); l0 = rem(2)
      ELSE
        k0 = rem(2); l0 = rem(1)
      END IF
      CALL SB_Add4(desc, nDesc, SB_EDGE_GRAD, i, j, k0, l0, s + 2, s + 2)
      CALL SB_Add4(desc, nDesc, SB_EDGE_ROT, i, j, k0, l0, s + 3, s + 3)
    END DO
    bubbleCount = nDesc - bubbleStart
    DO q = 1, nDesc
      SELECT CASE (desc(q) % family)
      CASE (SB_NODE_GRAD, SB_NODE_ROT)
        desc(q) % nu = SB_VertexExponent(globalIds(desc(q) % i))
      CASE (SB_EDGE_GRAD, SB_EDGE_ROT)
        desc(q) % nu = SB_EdgeExponent(globalIds(desc(q) % i), &
            globalIds(desc(q) % j))
      END SELECT
    END DO
  END SUBROUTINE SB_EnumerateElmerDescriptors

PURE INTEGER FUNCTION SB_FaceExtraCount(g1, g2, g3)
    INTEGER, INTENT(IN) :: g1, g2, g3
    INTEGER :: g(3), q, s
    g = [g1, g2, g3]
    s = SB_Order
    SB_FaceExtraCount = 0
    DO q = 1, 3
      IF (SB_HasVertex(g(q))) &
          SB_FaceExtraCount = SB_FaceExtraCount + SB_Comb(s, 2) + SB_Comb(s + 1, 2)
    END DO
    IF (SB_HasEdge(g(1), g(2))) SB_FaceExtraCount = SB_FaceExtraCount + SB_Comb(s + 1, 2)
    IF (SB_HasEdge(g(1), g(3))) SB_FaceExtraCount = SB_FaceExtraCount + SB_Comb(s + 1, 2)
    IF (SB_HasEdge(g(2), g(3))) SB_FaceExtraCount = SB_FaceExtraCount + SB_Comb(s + 1, 2)
  END FUNCTION SB_FaceExtraCount

!------------------------------------------------------------------------------
!> Enumerate singular trace descriptors on one triangular boundary face in the
!> local DOF order: edge blocks in face edge order, then face modes. Roles 0..2
!> are the face nodes in local order and role 3 is the opposite tetrahedron
!> vertex, whose barycentric coordinate and gradient are zero on the face.
!------------------------------------------------------------------------------
  SUBROUTINE SB_EnumerateFaceDescriptors(globalIds, desc, nDesc, &
      edgeStart, edgeCount, faceStart, faceCount)
    INTEGER, INTENT(IN) :: globalIds(0:2)
    TYPE(SingularDescriptor_t), ALLOCATABLE, INTENT(OUT) :: desc(:)
    INTEGER, INTENT(OUT) :: nDesc, edgeStart(0:2), edgeCount(0:2), &
        faceStart, faceCount
    INTEGER, PARAMETER :: FACE_EDGE_ENDS(2,3) = RESHAPE( &
        [0,1, 1,2, 2,0], [2,3])
    INTEGER :: fv(3), nFaceAlloc, total, s, q, r, e, u, v, w
    INTEGER :: i, j, k, t1, t2, third

    s = SB_Order
    nFaceAlloc = SB_FaceExtraCount(globalIds(0), globalIds(1), globalIds(2))
    edgeCount = 0
    DO e = 0, 2
      u = FACE_EDGE_ENDS(1, e + 1); v = FACE_EDGE_ENDS(2, e + 1)
      IF (SB_HasVertex(globalIds(u))) edgeCount(e) = edgeCount(e) + s
      IF (SB_HasVertex(globalIds(v))) edgeCount(e) = edgeCount(e) + s
    END DO
    total = SUM(edgeCount) + nFaceAlloc
    nDesc = 0
    ALLOCATE(desc(MAX(1, total)))
    IF (total == 0) THEN
      edgeStart = 0; faceStart = 0; faceCount = 0
      RETURN
    END IF

    DO e = 0, 2
      edgeStart(e) = nDesc
      u = FACE_EDGE_ENDS(1, e + 1); v = FACE_EDGE_ENDS(2, e + 1)
      IF (globalIds(u) < globalIds(v)) THEN
        i = u; j = v
      ELSE
        i = v; j = u
      END IF
      k = 0
      DO q = 0, 2
        IF (q /= i .AND. q /= j) k = q
      END DO
      DO q = 1, 2
        IF (q == 1) THEN
          t1 = i; t2 = j
        ELSE
          t1 = j; t2 = i
        END IF
        IF (SB_HasVertex(globalIds(t1))) THEN
          DO r = 1, s
            nDesc = nDesc + 1
            desc(nDesc) = SingularDescriptor_t(SB_NODE_GRAD, t1, t2, k, 3, &
                r, s + 1 - r, 0, 0, s + 1)
          END DO
        END IF
      END DO
    END DO

    faceStart = nDesc
    DO q = 1, 3
      fv(q) = q - 1
    END DO
    DO q = 2, 3
      w = fv(q)
      r = q - 1
      DO WHILE (r >= 1)
        IF (globalIds(fv(r)) <= globalIds(w)) EXIT
        fv(r + 1) = fv(r)
        r = r - 1
      END DO
      fv(r + 1) = w
    END DO
    DO q = 1, 3
      i = fv(q)
      IF (.NOT. SB_HasVertex(globalIds(i))) CYCLE
      j = -1; k = -1
      DO r = 1, 3
        IF (fv(r) == i) CYCLE
        IF (j < 0) THEN
          j = fv(r)
        ELSE IF (globalIds(fv(r)) < globalIds(j)) THEN
          k = j; j = fv(r)
        ELSE
          k = fv(r)
        END IF
      END DO
      CALL SB_Add3(desc, nDesc, SB_NODE_GRAD, i, j, k, 3, s + 1, s + 1)
      CALL SB_Add3(desc, nDesc, SB_NODE_ROT, i, j, k, 3, s + 2, s + 2)
    END DO
    DO q = 1, 3
      u = fv(MOD(q - 1, 3) + 1); v = fv(MOD(q, 3) + 1)
      IF (.NOT. SB_HasEdge(globalIds(u), globalIds(v))) CYCLE
      third = fv(MOD(q + 1, 3) + 1)
      CALL SB_Add3(desc, nDesc, SB_EDGE_GRAD, u, v, third, 3, s + 2, s + 2)
    END DO
    faceCount = nDesc - faceStart
    IF (faceCount /= nFaceAlloc) CALL SB_Error( &
        'face trace descriptor count mismatch')
    DO q = 1, nDesc
      SELECT CASE (desc(q) % family)
      CASE (SB_NODE_GRAD, SB_NODE_ROT)
        desc(q) % nu = SB_VertexExponent(globalIds(desc(q) % i))
      CASE (SB_EDGE_GRAD, SB_EDGE_ROT)
        desc(q) % nu = SB_EdgeExponent(globalIds(desc(q) % i), &
            globalIds(desc(q) % j))
      END SELECT
    END DO
  END SUBROUTINE SB_EnumerateFaceDescriptors

!------------------------------------------------------------------------------
!> Filtered gradient-family face descriptors in local face edge/face order,
!> matching SB_EnumerateFaceDescriptors ordering for potential traces.
!------------------------------------------------------------------------------
  SUBROUTINE SB_EnumerateFacePhiDescriptors(globalIds, desc, nDesc, &
      edgeStart, edgeCount, faceStart, faceCount)
    INTEGER, INTENT(IN) :: globalIds(0:2)
    TYPE(SingularDescriptor_t), ALLOCATABLE, INTENT(OUT) :: desc(:)
    INTEGER, INTENT(OUT) :: nDesc, edgeStart(0:2), edgeCount(0:2), &
        faceStart, faceCount
    TYPE(SingularDescriptor_t), ALLOCATABLE :: full(:)
    INTEGER :: nFull, eStartF(0:2), eCntF(0:2), fStartF, fCntF
    INTEGER :: q, r, src, total
    LOGICAL :: isPhi

    CALL SB_EnumerateFaceDescriptors(globalIds, full, nFull, eStartF, eCntF, &
        fStartF, fCntF)
    total = 0
    DO q = 0, 2
      DO r = 1, eCntF(q)
        src = eStartF(q) + r
        IF (full(src) % family == SB_NODE_GRAD .OR. &
            full(src) % family == SB_EDGE_GRAD) total = total + 1
      END DO
    END DO
    DO r = 1, fCntF
      src = fStartF + r
      IF (full(src) % family == SB_NODE_GRAD .OR. &
          full(src) % family == SB_EDGE_GRAD) total = total + 1
    END DO

    ALLOCATE(desc(MAX(1, total)))
    desc(1) = SingularDescriptor_t()
    nDesc = 0
    DO q = 0, 2
      edgeStart(q) = nDesc
      DO r = 1, eCntF(q)
        src = eStartF(q) + r
        isPhi = full(src) % family == SB_NODE_GRAD .OR. &
            full(src) % family == SB_EDGE_GRAD
        IF (isPhi) THEN
          nDesc = nDesc + 1
          desc(nDesc) = full(src)
        END IF
      END DO
      edgeCount(q) = nDesc - edgeStart(q)
    END DO
    faceStart = nDesc
    DO r = 1, fCntF
      src = fStartF + r
      isPhi = full(src) % family == SB_NODE_GRAD .OR. &
          full(src) % family == SB_EDGE_GRAD
      IF (isPhi) THEN
        nDesc = nDesc + 1
        desc(nDesc) = full(src)
      END IF
    END DO
    faceCount = nDesc - faceStart
    DEALLOCATE(full)
  END SUBROUTINE SB_EnumerateFacePhiDescriptors

!------------------------------------------------------------------------------
!> True when the phi enrichment solver is the one that registered the singular
!> features. A phi-only solver must not pick up another solver's features.
!------------------------------------------------------------------------------
  PURE LOGICAL FUNCTION SB_PhiHasFeatures()
    SB_PhiHasFeatures = SB_PhiCountsEnabled .AND. SB_Order > 0
  END FUNCTION SB_PhiHasFeatures

!------------------------------------------------------------------------------
!> Scalar multiplier DOFs on one mesh edge: standard P2 edge function plus
!> one singular node-gradient potential per incident singular vertex.
!------------------------------------------------------------------------------
  PURE INTEGER FUNCTION SB_PhiEdgeCount(g1, g2)
    INTEGER, INTENT(IN) :: g1, g2
    INTEGER :: s
    SB_PhiEdgeCount = 1
    IF (.NOT. SB_PhiHasFeatures()) RETURN
    s = SB_Order
    IF (SB_HasVertex(g1)) SB_PhiEdgeCount = SB_PhiEdgeCount + s
    IF (SB_HasVertex(g2)) SB_PhiEdgeCount = SB_PhiEdgeCount + s
  END FUNCTION SB_PhiEdgeCount

!------------------------------------------------------------------------------
!> Scalar multiplier DOFs localized on one mesh face (node- and edge-gradient).
!------------------------------------------------------------------------------
  PURE INTEGER FUNCTION SB_PhiFaceCount(g1, g2, g3)
    INTEGER, INTENT(IN) :: g1, g2, g3
    INTEGER :: g(3), q, s
    SB_PhiFaceCount = 0
    IF (.NOT. SB_PhiHasFeatures()) RETURN
    g = [g1, g2, g3]
    s = SB_Order
    DO q = 1, 3
      IF (SB_HasVertex(g(q))) SB_PhiFaceCount = SB_PhiFaceCount + SB_Comb(s, 2)
      IF (SB_HasEdge(g(q), g(MOD(q, 3) + 1))) &
          SB_PhiFaceCount = SB_PhiFaceCount + SB_Comb(s + 1, 2)
    END DO
  END FUNCTION SB_PhiFaceCount

!------------------------------------------------------------------------------
!> Per-element scalar multiplier counts in Elmer local edge/face order.
!> Edge counts exclude the standard P2 edge scalar function.
!------------------------------------------------------------------------------
  SUBROUTINE SB_PhiEntityCountsElmer(globalIds, edgeCount, faceCount, bubbleCount)
    INTEGER, INTENT(IN) :: globalIds(0:3)
    INTEGER, INTENT(OUT) :: edgeCount(0:5), faceCount(0:3), bubbleCount
    LOGICAL :: vMask(0:3), eMask(0:5)
    INTEGER :: q, r, u, v, fVerts(3), s
    edgeCount = 0
    faceCount = 0
    bubbleCount = 0
    IF (.NOT. SB_PhiHasFeatures()) RETURN
    CALL SB_ElementMasksElmer(globalIds, vMask, eMask)
    s = SB_Order
    DO q = 0, 5
      u = ELMER_EDGE_ENDS(1, q + 1); v = ELMER_EDGE_ENDS(2, q + 1)
      edgeCount(q) = s * (MERGE(1, 0, vMask(u)) + MERGE(1, 0, vMask(v)))
    END DO
    DO q = 0, 3
      DO r = 1, 3
        fVerts(r) = ELMER_FACE_VERTS(r, q + 1)
      END DO
      faceCount(q) = 0
      DO r = 1, 3
        IF (vMask(fVerts(r))) faceCount(q) = faceCount(q) + SB_Comb(s, 2)
        u = fVerts(MOD(r - 1, 3) + 1)
        v = fVerts(MOD(r, 3) + 1)
        IF (SB_HasEdge(globalIds(u), globalIds(v))) &
            faceCount(q) = faceCount(q) + SB_Comb(s + 1, 2)
      END DO
    END DO
    bubbleCount = 0
    DO q = 0, 3
      IF (vMask(q)) bubbleCount = bubbleCount + SB_Comb(s, 3)
    END DO
    DO q = 0, 5
      u = ELMER_EDGE_ENDS(1, q + 1); v = ELMER_EDGE_ENDS(2, q + 1)
      IF (SB_HasEdge(globalIds(u), globalIds(v))) &
          bubbleCount = bubbleCount + SB_Comb(s + 1, 3)
    END DO
  END SUBROUTINE SB_PhiEntityCountsElmer

!------------------------------------------------------------------------------
!> Filtered list of gradient-family descriptors in Elmer local entity order.
!> The tuples match the H(curl) descriptors so grad(Phi) maps to the same DOF.
!------------------------------------------------------------------------------
  SUBROUTINE SB_EnumerateElmerPhiDescriptors(globalIds, vertexOrder, desc, nDesc, &
      edgeStart, edgeCount, faceStart, faceCount, bubbleStart, bubbleCount)
    INTEGER, INTENT(IN) :: globalIds(0:3), vertexOrder(0:3)
    TYPE(SingularDescriptor_t), ALLOCATABLE, INTENT(OUT) :: desc(:)
    INTEGER, INTENT(OUT) :: nDesc, edgeStart(0:5), edgeCount(0:5)
    INTEGER, INTENT(OUT) :: faceStart(0:3), faceCount(0:3)
    INTEGER, INTENT(OUT) :: bubbleStart, bubbleCount

    TYPE(SingularDescriptor_t), ALLOCATABLE :: full(:)
    INTEGER :: nFull, eStartF(0:5), eCntF(0:5), fStartF(0:3), fCntF(0:3)
    INTEGER :: bStartF, bCntF, total, q, r, src
    LOGICAL :: isPhi

    IF (.NOT. SB_PhiHasFeatures()) THEN
      ALLOCATE(desc(1))
      desc(1) = SingularDescriptor_t()
      nDesc = 0
      edgeStart = 0
      edgeCount = 0
      faceStart = 0
      faceCount = 0
      bubbleStart = 0
      bubbleCount = 0
      RETURN
    END IF

    CALL SB_EnumerateElmerDescriptors(globalIds, vertexOrder, full, nFull, &
        eStartF, eCntF, fStartF, fCntF, bStartF, bCntF)
    total = 0
    DO q = 0, 5
      DO r = 1, eCntF(q)
        src = eStartF(q) + r
        IF (full(src) % family == SB_NODE_GRAD .OR. &
            full(src) % family == SB_EDGE_GRAD) total = total + 1
      END DO
    END DO
    DO q = 0, 3
      DO r = 1, fCntF(q)
        src = fStartF(q) + r
        IF (full(src) % family == SB_NODE_GRAD .OR. &
            full(src) % family == SB_EDGE_GRAD) total = total + 1
      END DO
    END DO
    DO r = 1, bCntF
      src = bStartF + r
      IF (full(src) % family == SB_NODE_GRAD .OR. &
          full(src) % family == SB_EDGE_GRAD) total = total + 1
    END DO

    ALLOCATE(desc(MAX(1, total)))
    desc(1) = SingularDescriptor_t()
    nDesc = 0
    DO q = 0, 5
      edgeStart(q) = nDesc
      DO r = 1, eCntF(q)
        src = eStartF(q) + r
        isPhi = full(src) % family == SB_NODE_GRAD .OR. &
            full(src) % family == SB_EDGE_GRAD
        IF (isPhi) THEN
          nDesc = nDesc + 1
          desc(nDesc) = full(src)
        END IF
      END DO
      edgeCount(q) = nDesc - edgeStart(q)
    END DO
    DO q = 0, 3
      faceStart(q) = nDesc
      DO r = 1, fCntF(q)
        src = fStartF(q) + r
        isPhi = full(src) % family == SB_NODE_GRAD .OR. &
            full(src) % family == SB_EDGE_GRAD
        IF (isPhi) THEN
          nDesc = nDesc + 1
          desc(nDesc) = full(src)
        END IF
      END DO
      faceCount(q) = nDesc - faceStart(q)
    END DO
    bubbleStart = nDesc
    DO r = 1, bCntF
      src = bStartF + r
      isPhi = full(src) % family == SB_NODE_GRAD .OR. &
          full(src) % family == SB_EDGE_GRAD
      IF (isPhi) THEN
        nDesc = nDesc + 1
        desc(nDesc) = full(src)
      END IF
    END DO
    bubbleCount = nDesc - bubbleStart
    DEALLOCATE(full)
  END SUBROUTINE SB_EnumerateElmerPhiDescriptors

  PURE LOGICAL FUNCTION SB_PhiIsActive()
    SB_PhiIsActive = SB_PhiActive
  END FUNCTION SB_PhiIsActive

  LOGICAL FUNCTION SB_PhiIsActiveFor(solverId)
    INTEGER, INTENT(IN) :: solverId
    INTEGER :: r
    SB_PhiIsActiveFor = .FALSE.
    IF (SB_ActiveConfig <= 0) RETURN
    IF (SB_Configs(SB_ActiveConfig) % phiActive .AND. &
        solverId == SB_Configs(SB_ActiveConfig) % solverId) THEN
      SB_PhiIsActiveFor = .TRUE.
      RETURN
    END IF
    DO r = 1, SB_Configs(SB_ActiveConfig) % nPhiLinks
      IF (SB_Configs(SB_ActiveConfig) % phiLinks(r) == solverId) THEN
        SB_PhiIsActiveFor = .TRUE.
        RETURN
      END IF
    END DO
  END FUNCTION SB_PhiIsActiveFor

  SUBROUTINE SB_SetPhiSolverId(solverId)
    INTEGER, INTENT(IN) :: solverId
    INTEGER :: idx
    IF (SB_ActiveConfig <= 0) THEN
      idx = SB_FindSolverConfig(solverId)
      IF (idx == 0) THEN
        idx = SB_NewConfigSlot(solverId)
        CALL SB_FillConfig(SB_Configs(idx), 0, 2.0_dp / 3.0_dp, 0, [0], &
            0, [0], [0], phiCounts=.TRUE., phiActive=.TRUE., orth=.FALSE.)
      END IF
      CALL SB_LoadConfig(idx, NULL())
    ELSE
      idx = SB_ActiveConfig
      SB_Configs(idx) % phiActive = .TRUE.
      SB_Configs(idx) % phiCounts = .TRUE.
      IF (SB_Configs(idx) % solverId < 0) SB_Configs(idx) % solverId = solverId
      SB_PhiActive = .TRUE.
      SB_PhiCountsEnabled = .TRUE.
    END IF
  END SUBROUTINE SB_SetPhiSolverId

  SUBROUTINE SB_SetPhiBoundary(enabled)
    LOGICAL, INTENT(IN) :: enabled
    SB_PhiBoundaryActive = enabled
    IF (SB_ActiveConfig > 0) &
        SB_Configs(SB_ActiveConfig) % phiBoundary = enabled
  END SUBROUTINE SB_SetPhiBoundary

  LOGICAL FUNCTION SB_PhiBoundaryIsActiveFor(solverId)
    INTEGER, INTENT(IN) :: solverId
    SB_PhiBoundaryIsActiveFor = SB_PhiBoundaryActive .AND. &
        SB_PhiIsActiveFor(solverId)
  END FUNCTION SB_PhiBoundaryIsActiveFor

  PURE LOGICAL FUNCTION SB_IsActive()
    SB_IsActive = SB_Active
  END FUNCTION SB_IsActive

  PURE INTEGER FUNCTION SB_GetOrder()
    SB_GetOrder = SB_Order
  END FUNCTION SB_GetOrder

  PURE REAL(dp) FUNCTION SB_GetNu()
    SB_GetNu = SB_Nu
  END FUNCTION SB_GetNu

  LOGICAL FUNCTION SB_IsActiveFor(solverId)
    INTEGER, INTENT(IN) :: solverId
    SB_IsActiveFor = .FALSE.
    IF (SB_ActiveConfig <= 0) RETURN
    SB_IsActiveFor = SB_Configs(SB_ActiveConfig) % active .AND. &
        solverId == SB_Configs(SB_ActiveConfig) % solverId
  END FUNCTION SB_IsActiveFor

  SUBROUTINE SB_SetSolverId(solverId)
    INTEGER, INTENT(IN) :: solverId
    IF (SB_ActiveConfig > 0) THEN
      IF (SB_Configs(SB_ActiveConfig) % solverId <= 0) &
          SB_Configs(SB_ActiveConfig) % solverId = solverId
    END IF
    SB_SolverId = solverId
  END SUBROUTINE SB_SetSolverId

!------------------------------------------------------------------------------
!> Report an unrecoverable error in the singular basis module.
!------------------------------------------------------------------------------
  SUBROUTINE SB_Error(message)
    CHARACTER(LEN=*), INTENT(IN) :: message
    CALL Fatal('SingularEdgeBasis', message)
  END SUBROUTINE SB_Error

!------------------------------------------------------------------------------
!> Parse one singular feature record: V <gid> [nu] or E <gid> <gid> [nu].
!> The optional third/fourth token overrides the global Singularity Exponent.
!> Shared by the solvers that read a Singular Features File.
!------------------------------------------------------------------------------
  SUBROUTINE SB_ParseFeatureLine(rawLine, tag, g1, g2, nuVal, hasNu)
    CHARACTER(LEN=*), INTENT(IN) :: rawLine
    CHARACTER(LEN=1), INTENT(OUT) :: tag
    INTEGER, INTENT(OUT) :: g1, g2
    REAL(dp), INTENT(OUT) :: nuVal
    LOGICAL, INTENT(OUT) :: hasNu
    CHARACTER(LEN=256) :: tok(8)
    CHARACTER(LEN=1) :: ch
    INTEGER :: nTok, p, n, s, ios
    LOGICAL :: delim

    n = LEN_TRIM(rawLine)
    nTok = 0
    p = 1
    DO WHILE (p <= n)
      DO WHILE (p <= n)
        delim = rawLine(p:p) == ' ' .OR. rawLine(p:p) == ACHAR(9) .OR. &
            rawLine(p:p) == ','
        IF (.NOT. delim) EXIT
        p = p + 1
      END DO
      IF (p > n) EXIT
      s = p
      DO WHILE (p <= n)
        delim = rawLine(p:p) == ' ' .OR. rawLine(p:p) == ACHAR(9) .OR. &
            rawLine(p:p) == ','
        IF (delim) EXIT
        p = p + 1
      END DO
      nTok = nTok + 1
      IF (nTok > SIZE(tok)) CALL SB_Error( &
          'Too many tokens in Singular Features File line: '//TRIM(rawLine))
      tok(nTok) = rawLine(s:p - 1)
    END DO
    IF (nTok == 0) CALL SB_Error('Empty record in Singular Features File')
    IF (LEN_TRIM(tok(1)) /= 1) CALL SB_Error( &
        'Unknown record in Singular Features File: '//TRIM(rawLine))
    ch = tok(1)(1:1)
    IF (ch == 'v') ch = 'V'
    IF (ch == 'e') ch = 'E'
    tag = ch
    g1 = 0; g2 = 0
    nuVal = 0.0_dp
    hasNu = .FALSE.
    IF (tag == 'V') THEN
      IF (nTok < 2 .OR. nTok > 3) CALL SB_Error( &
          'Malformed V line in Singular Features File: '//TRIM(rawLine))
      READ(tok(2), *, IOSTAT=ios) g1
      IF (ios /= 0) CALL SB_Error( &
          'Malformed V line in Singular Features File: '//TRIM(rawLine))
      IF (nTok == 3) THEN
        READ(tok(3), *, IOSTAT=ios) nuVal
        IF (ios /= 0) CALL SB_Error( &
            'Invalid exponent in Singular Features File: '//TRIM(rawLine))
        IF (.NOT. (nuVal > 0.0_dp .AND. nuVal < 1.0_dp)) CALL SB_Error( &
            'Singularity exponent must satisfy 0 < nu < 1: '//TRIM(rawLine))
        hasNu = .TRUE.
      END IF
    ELSE IF (tag == 'E') THEN
      IF (nTok < 3 .OR. nTok > 4) CALL SB_Error( &
          'Malformed E line in Singular Features File: '//TRIM(rawLine))
      READ(tok(2), *, IOSTAT=ios) g1
      IF (ios /= 0) CALL SB_Error( &
          'Malformed E line in Singular Features File: '//TRIM(rawLine))
      READ(tok(3), *, IOSTAT=ios) g2
      IF (ios /= 0) CALL SB_Error( &
          'Malformed E line in Singular Features File: '//TRIM(rawLine))
      IF (nTok == 4) THEN
        READ(tok(4), *, IOSTAT=ios) nuVal
        IF (ios /= 0) CALL SB_Error( &
            'Invalid exponent in Singular Features File: '//TRIM(rawLine))
        IF (.NOT. (nuVal > 0.0_dp .AND. nuVal < 1.0_dp)) CALL SB_Error( &
            'Singularity exponent must satisfy 0 < nu < 1: '//TRIM(rawLine))
        hasNu = .TRUE.
      END IF
    ELSE
      CALL SB_Error('Unknown record in Singular Features File: '//TRIM(rawLine))
    END IF
  END SUBROUTINE SB_ParseFeatureLine

!------------------------------------------------------------------------------
!> Strict-anchor block type of a singular descriptor.
!------------------------------------------------------------------------------
  PURE INTEGER FUNCTION SB_OrthBlockType(desc) RESULT(btype)
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc
    SELECT CASE (desc%family)
    CASE (SB_NODE_GRAD)
      IF (desc%d > 0) THEN
        btype = SB_ORTH_VOLUME_NODE
      ELSE IF (desc%c > 0) THEN
        btype = SB_ORTH_FACE_NODE
      ELSE
        btype = SB_ORTH_EDGE_NODE
      END IF
    CASE (SB_NODE_ROT)
      IF (desc%d > 0) THEN
        btype = SB_ORTH_VOLUME_NODE
      ELSE
        btype = SB_ORTH_FACE_NODE
      END IF
    CASE (SB_EDGE_GRAD)
      IF (desc%d > 0) THEN
        btype = SB_ORTH_VOLUME_EDGE
      ELSE
        btype = SB_ORTH_FACE_EDGE
      END IF
    CASE (SB_EDGE_ROT)
      btype = SB_ORTH_VOLUME_EDGE
    CASE DEFAULT
      btype = 0
    END SELECT
  END FUNCTION SB_OrthBlockType

!------------------------------------------------------------------------------
!> Number of modes in a strict-anchor block template of order s.
!------------------------------------------------------------------------------
  PURE INTEGER FUNCTION SB_OrthBlockSize(btype, orderS) RESULT(m)
    INTEGER, INTENT(IN) :: btype, orderS
    SELECT CASE (btype)
    CASE (SB_ORTH_EDGE_NODE)
      m = orderS
    CASE (SB_ORTH_FACE_NODE)
      m = SB_Comb(orderS, 2) + SB_Comb(orderS + 1, 2)
    CASE (SB_ORTH_FACE_EDGE)
      m = SB_Comb(orderS + 1, 2)
    CASE (SB_ORTH_VOLUME_NODE)
      m = SB_Comb(orderS, 3) + 2 * SB_Comb(orderS + 1, 3)
    CASE (SB_ORTH_VOLUME_EDGE)
      m = SB_Comb(orderS + 1, 3) + SB_Comb(orderS + 2, 3)
    CASE DEFAULT
      m = 0
    END SELECT
  END FUNCTION SB_OrthBlockSize

!------------------------------------------------------------------------------
!> Template descriptors of one strict-anchor block in canonical role order.
!> Role slots (0,1,2,3) assign the anchor roles; the Elmer reference
!> tetrahedron is regular, so the reference Gram is invariant under any
!> permutation of the vertex labels.
!------------------------------------------------------------------------------
  SUBROUTINE SB_BuildOrthTemplate(btype, orderS, desc, nDesc, nGrad)
    INTEGER, INTENT(IN) :: btype, orderS
    TYPE(SingularDescriptor_t), ALLOCATABLE, INTENT(OUT) :: desc(:)
    INTEGER, INTENT(OUT) :: nDesc, nGrad
    INTEGER :: m, q, a, b
    LOGICAL :: isGrad

    m = SB_OrthBlockSize(btype, orderS)
    nDesc = 0
    ALLOCATE(desc(MAX(1, m)))
    SELECT CASE (btype)
    CASE (SB_ORTH_EDGE_NODE)
      DO a = 1, orderS
        b = orderS + 1 - a
        nDesc = nDesc + 1
        desc(nDesc) = SingularDescriptor_t(SB_NODE_GRAD, 0, 1, 2, 3, &
            a, b, 0, 0, orderS + 1)
      END DO
    CASE (SB_ORTH_FACE_NODE)
      CALL SB_Add3(desc, nDesc, SB_NODE_GRAD, 0, 1, 2, 3, &
          orderS + 1, orderS + 1)
      CALL SB_Add3(desc, nDesc, SB_NODE_ROT, 0, 1, 2, 3, &
          orderS + 2, orderS + 2)
    CASE (SB_ORTH_FACE_EDGE)
      CALL SB_Add3(desc, nDesc, SB_EDGE_GRAD, 0, 1, 2, 3, &
          orderS + 2, orderS + 2)
    CASE (SB_ORTH_VOLUME_NODE)
      IF (orderS >= 3) CALL SB_Add4(desc, nDesc, SB_NODE_GRAD, &
          0, 1, 2, 3, orderS + 1, orderS + 1)
      CALL SB_Add4(desc, nDesc, SB_NODE_ROT, 0, 1, 2, 3, &
          orderS + 2, orderS + 2)
      CALL SB_Add4(desc, nDesc, SB_NODE_ROT, 0, 1, 3, 2, &
          orderS + 2, orderS + 2)
    CASE (SB_ORTH_VOLUME_EDGE)
      CALL SB_Add4(desc, nDesc, SB_EDGE_GRAD, 0, 1, 2, 3, &
          orderS + 2, orderS + 2)
      CALL SB_Add4(desc, nDesc, SB_EDGE_ROT, 0, 1, 2, 3, &
          orderS + 3, orderS + 3)
    CASE DEFAULT
      CALL SB_Error('invalid orthogonalization block type')
    END SELECT
    IF (nDesc /= m) CALL SB_Error('template descriptor count mismatch')

    nGrad = 0
    DO q = 1, nDesc
      isGrad = desc(q) % family == SB_NODE_GRAD .OR. &
          desc(q) % family == SB_EDGE_GRAD
      IF (isGrad) nGrad = nGrad + 1
    END DO
    DO q = 1, nGrad
      IF (.NOT. (desc(q) % family == SB_NODE_GRAD .OR. &
          desc(q) % family == SB_EDGE_GRAD)) &
          CALL SB_Error('gradient descriptors must precede rotational ones')
    END DO
    DO q = nGrad + 1, nDesc
      IF (desc(q) % family == SB_NODE_GRAD .OR. &
          desc(q) % family == SB_EDGE_GRAD) &
          CALL SB_Error('gradient descriptors must precede rotational ones')
    END DO
  END SUBROUTINE SB_BuildOrthTemplate

!------------------------------------------------------------------------------
!> Reduced QR by modified Gram-Schmidt with reorthogonalization.
!------------------------------------------------------------------------------
  SUBROUTINE SB_QrMgs(D, m, B, U, R)
    INTEGER, INTENT(IN) :: D, m
    REAL(dp), INTENT(IN) :: B(D, m)
    REAL(dp), INTENT(OUT) :: U(D, m), R(m, m)
    REAL(dp), ALLOCATABLE :: v(:)
    REAL(dp) :: proj, nrm
    INTEGER :: i, j, pass

    ALLOCATE(v(D))
    U = 0.0_dp
    R = 0.0_dp
    DO j = 1, m
      v = B(:, j)
      DO pass = 1, 2
        DO i = 1, j - 1
          proj = DOT_PRODUCT(U(:, i), v)
          R(i, j) = R(i, j) + proj
          v = v - proj * U(:, i)
        END DO
      END DO
      nrm = SQRT(DOT_PRODUCT(v, v))
      IF (.NOT. (nrm > TINY(1.0_dp)) .OR. nrm > HUGE(1.0_dp)) &
          CALL SB_Error('rank-deficient singular orthogonalization block')
      R(j, j) = nrm
      U(:, j) = v / nrm
    END DO
    DEALLOCATE(v)
  END SUBROUTINE SB_QrMgs

!------------------------------------------------------------------------------
!> Inverse of a small upper triangular matrix.
!------------------------------------------------------------------------------
  SUBROUTINE SB_InvertUpper(m, R, Q)
    INTEGER, INTENT(IN) :: m
    REAL(dp), INTENT(IN) :: R(m, m)
    REAL(dp), INTENT(OUT) :: Q(m, m)
    INTEGER :: i, j, col
    REAL(dp) :: s

    Q = 0.0_dp
    DO col = 1, m
      DO i = col, 1, -1
        s = 0.0_dp
        IF (i == col) s = 1.0_dp
        DO j = i + 1, col
          s = s - R(i, j) * Q(j, col)
        END DO
        Q(i, col) = s / R(i, i)
      END DO
    END DO
  END SUBROUTINE SB_InvertUpper

!------------------------------------------------------------------------------
!> Anchor-collapsed vertex rule with power map eta = t^beta around vertex 0.
!> The weights include the Jacobian of the regular Piola reference tetrahedron
!> mapping, so the rule integrates over the Elmer reference tetrahedron.
!------------------------------------------------------------------------------
  SUBROUTINE SB_VertexCollapseRule(n, beta, xi, weights, nPts)
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(IN) :: beta
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: xi(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts
    REAL(dp), ALLOCATABLE :: t(:), w(:), eta(:), weta(:), sm(:), dsm(:)
    REAL(dp) :: jac, etaV, uV, vV
    INTEGER :: ie, iu, iv, idx, q

    ALLOCATE(t(n), w(n))
    CALL GaussLegendre01(n, t, w)
    ALLOCATE(eta(n), weta(n), sm(n), dsm(n))
    DO q = 1, n
      eta(q) = t(q) ** beta
      weta(q) = w(q) * beta * t(q) ** (beta - 1.0_dp)
      sm(q) = 3.0_dp * t(q) ** 2 - 2.0_dp * t(q) ** 3
      dsm(q) = 6.0_dp * t(q) * (1.0_dp - t(q))
    END DO
    nPts = n * n * n
    ALLOCATE(xi(0:3, nPts), weights(nPts))
    jac = 2.0_dp * SQRT(8.0_dp)
    idx = 0
    DO ie = 1, n
      etaV = eta(ie)
      DO iu = 1, n
        uV = sm(iu)
        DO iv = 1, n
          vV = sm(iv)
          idx = idx + 1
          xi(:, idx) = 0.0_dp
          xi(0, idx) = 1.0_dp - etaV
          xi(1, idx) = etaV * uV
          xi(2, idx) = etaV * (1.0_dp - uV) * vV
          xi(3, idx) = etaV * (1.0_dp - uV) * (1.0_dp - vV)
          weights(idx) = weta(ie) * w(iu) * dsm(iu) * &
              w(iv) * dsm(iv) * etaV ** 2 * (1.0_dp - uV) * jac
        END DO
      END DO
    END DO
    DEALLOCATE(t, w, eta, weta, sm, dsm)
  END SUBROUTINE SB_VertexCollapseRule

!------------------------------------------------------------------------------
!> Anchor-collapsed edge rule with power map eta = t^beta around edge (0,1).
!------------------------------------------------------------------------------
  SUBROUTINE SB_EdgeCollapseRule(n, beta, xi, weights, nPts)
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(IN) :: beta
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: xi(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts
    REAL(dp), ALLOCATABLE :: t(:), w(:), eta(:), weta(:), sm(:), dsm(:)
    REAL(dp) :: jac, etaV, uV, vV
    INTEGER :: ie, iu, iv, idx, q

    ALLOCATE(t(n), w(n))
    CALL GaussLegendre01(n, t, w)
    ALLOCATE(eta(n), weta(n), sm(n), dsm(n))
    DO q = 1, n
      eta(q) = t(q) ** beta
      weta(q) = w(q) * beta * t(q) ** (beta - 1.0_dp)
      sm(q) = 3.0_dp * t(q) ** 2 - 2.0_dp * t(q) ** 3
      dsm(q) = 6.0_dp * t(q) * (1.0_dp - t(q))
    END DO
    nPts = n * n * n
    ALLOCATE(xi(0:3, nPts), weights(nPts))
    jac = 2.0_dp * SQRT(8.0_dp)
    idx = 0
    DO ie = 1, n
      etaV = eta(ie)
      DO iu = 1, n
        uV = sm(iu)
        DO iv = 1, n
          vV = sm(iv)
          idx = idx + 1
          xi(:, idx) = 0.0_dp
          xi(0, idx) = (1.0_dp - etaV) * vV
          xi(1, idx) = (1.0_dp - etaV) * (1.0_dp - vV)
          xi(2, idx) = etaV * uV
          xi(3, idx) = etaV * (1.0_dp - uV)
          weights(idx) = weta(ie) * w(iu) * dsm(iu) * &
              w(iv) * dsm(iv) * etaV * (1.0_dp - etaV) * jac
        END DO
      END DO
    END DO
    DEALLOCATE(t, w, eta, weta, sm, dsm)
  END SUBROUTINE SB_EdgeCollapseRule

!------------------------------------------------------------------------------
!> Build the gradient-first block-triangular transfer matrix of one template.
!------------------------------------------------------------------------------
  SUBROUTINE SB_BuildOrthBlockQ(orderS, nu, btype, Q)
    INTEGER, INTENT(IN) :: orderS, btype
    REAL(dp), INTENT(IN) :: nu
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: Q(:,:)
    TYPE(SingularDescriptor_t), ALLOCATABLE :: desc(:)
    REAL(dp), ALLOCATABLE :: xi(:,:), weights(:), B(:,:)
    REAL(dp), ALLOCATABLE :: U(:,:), R(:,:), Bg(:,:), Ug(:,:), Rg(:,:), Qgg(:,:)
    REAL(dp), ALLOCATABLE :: Br(:,:), Ur(:,:), Rr(:,:), Qrr(:,:)
    REAL(dp), ALLOCATABLE :: Cfull(:,:), Ct(:,:), X(:,:)
    REAL(dp) :: gxi(0:3, 3), vals(3), curls(3), sw, beta
    INTEGER :: nDesc, nGrad, nPts, m, D, ng, nr, ip, j, pass, a, nV, nE

    CALL SB_BuildOrthTemplate(btype, orderS, desc, nDesc, nGrad)
    m = nDesc
    IF (m <= 0) CALL SB_Error('empty orthogonalization block template')
    DO j = 1, nDesc
      desc(j) % nu = nu
    END DO

    ! Gradients of the barycentric coordinates on Elmer's regular Piola
    ! reference tetrahedron (TetraNodalPBasis in PElementBase.F90).
    gxi(0, 1) = -0.5_dp
    gxi(0, 2) = -SQRT(3.0_dp) / 6.0_dp
    gxi(0, 3) = -SQRT(6.0_dp) / 12.0_dp
    gxi(1, 1) = 0.5_dp
    gxi(1, 2) = -SQRT(3.0_dp) / 6.0_dp
    gxi(1, 3) = -SQRT(6.0_dp) / 12.0_dp
    gxi(2, 1) = 0.0_dp
    gxi(2, 2) = SQRT(3.0_dp) / 3.0_dp
    gxi(2, 3) = -SQRT(6.0_dp) / 12.0_dp
    gxi(3, 1) = 0.0_dp
    gxi(3, 2) = 0.0_dp
    gxi(3, 3) = SQRT(6.0_dp) / 4.0_dp

    beta = REAL(SB_OrthMapBeta(nu), dp)
    nV = SB_ORTH_VERTEX_POINTS + 4 * MAX(0, orderS - 1)
    nE = SB_ORTH_EDGE_POINTS + 4 * MAX(0, orderS - 1)
    IF (btype == SB_ORTH_FACE_EDGE .OR. btype == SB_ORTH_VOLUME_EDGE) THEN
      CALL SB_EdgeCollapseRule(nE, beta, xi, weights, nPts)
    ELSE
      CALL SB_VertexCollapseRule(nV, beta, xi, weights, nPts)
    END IF
    D = 3 * nPts
    ALLOCATE(B(D, m))
    DO ip = 1, nPts
      sw = SQRT(MAX(weights(ip), 0.0_dp))
      DO j = 1, m
        CALL EvalDesc(desc(j), xi(:, ip), gxi, vals, curls)
        B(3 * (ip - 1) + 1, j) = sw * vals(1)
        B(3 * (ip - 1) + 2, j) = sw * vals(2)
        B(3 * (ip - 1) + 3, j) = sw * vals(3)
      END DO
    END DO

    ALLOCATE(Q(m, m))
    Q = 0.0_dp
    IF (nGrad == 0 .OR. nGrad == m) THEN
      ALLOCATE(U(D, m), R(m, m))
      CALL SB_QrMgs(D, m, B, U, R)
      CALL SB_InvertUpper(m, R, Q)
      DEALLOCATE(U, R)
    ELSE
      ng = nGrad
      nr = m - ng
      ALLOCATE(Bg(D, ng), Ug(D, ng), Rg(ng, ng), Qgg(ng, ng))
      ALLOCATE(Br(D, nr), Ur(D, nr), Rr(nr, nr), Qrr(nr, nr))
      ALLOCATE(Cfull(ng, nr), Ct(ng, nr), X(ng, nr))
      Bg = B(:, 1:ng)
      CALL SB_QrMgs(D, ng, Bg, Ug, Rg)
      CALL SB_InvertUpper(ng, Rg, Qgg)
      Br = B(:, ng + 1:m)
      Cfull = MATMUL(TRANSPOSE(Ug), Br)
      DO pass = 1, 2
        Ct = MATMUL(TRANSPOSE(Ug), Br)
        Br = Br - MATMUL(Ug, Ct)
      END DO
      CALL SB_QrMgs(D, nr, Br, Ur, Rr)
      CALL SB_InvertUpper(nr, Rr, Qrr)
      X = MATMUL(Qgg, Cfull)
      Q(1:ng, 1:ng) = Qgg
      Q(1:ng, ng + 1:m) = -MATMUL(X, Qrr)
      Q(ng + 1:m, ng + 1:m) = Qrr
      DEALLOCATE(Bg, Ug, Rg, Qgg, Br, Ur, Rr, Qrr, Cfull, Ct, X)
    END IF
    DEALLOCATE(desc, xi, weights, B)
  END SUBROUTINE SB_BuildOrthBlockQ

!------------------------------------------------------------------------------
!> Find cached transfer matrices for (orderS, nuKey), or zero if missing.
!------------------------------------------------------------------------------
  FUNCTION SB_FindOrthEntry(orderS, nuKey) RESULT(idx)
    INTEGER, INTENT(IN) :: orderS
    INTEGER(int64), INTENT(IN) :: nuKey
    INTEGER :: idx, q
    idx = 0
    DO q = 1, SB_OrthCount
      IF (SB_OrthCache(q) % order == orderS .AND. &
          SB_OrthCache(q) % nuKey == nuKey) THEN
        idx = q
        RETURN
      END IF
    END DO
  END FUNCTION SB_FindOrthEntry

!------------------------------------------------------------------------------
!> Build and cache all strict-anchor transfer matrices for (orderS, nu).
!------------------------------------------------------------------------------
  SUBROUTINE SB_BuildOrthEntry(orderS, nu, nuKey)
    INTEGER, INTENT(IN) :: orderS
    REAL(dp), INTENT(IN) :: nu
    INTEGER(int64), INTENT(IN) :: nuKey
    INTEGER :: bt, m, maxM, idx, q
    REAL(dp), ALLOCATABLE :: Qmat(:,:)
    TYPE(SB_OrthEntry_t), ALLOCATABLE :: tmp(:)

    IF (orderS < 1) CALL SB_Error('invalid singular order for orthogonalization')
    maxM = 0
    DO bt = 1, 5
      m = SB_OrthBlockSize(bt, orderS)
      maxM = MAX(maxM, m)
    END DO
    IF (.NOT. ALLOCATED(SB_OrthCache)) THEN
      ALLOCATE(SB_OrthCache(4))
      SB_OrthCount = 0
    ELSE IF (SB_OrthCount >= SIZE(SB_OrthCache)) THEN
      ALLOCATE(tmp(2 * SIZE(SB_OrthCache)))
      DO q = 1, SB_OrthCount
        tmp(q) = SB_OrthCache(q)
      END DO
      CALL MOVE_ALLOC(tmp, SB_OrthCache)
    END IF
    SB_OrthCount = SB_OrthCount + 1
    idx = SB_OrthCount
    SB_OrthCache(idx) % order = orderS
    SB_OrthCache(idx) % nuKey = nuKey
    SB_OrthCache(idx) % QSize = 0
    ALLOCATE(SB_OrthCache(idx) % QMat(MAX(1, maxM), MAX(1, maxM), 5))
    SB_OrthCache(idx) % QMat = 0.0_dp
    DO bt = 1, 5
      m = SB_OrthBlockSize(bt, orderS)
      SB_OrthCache(idx) % QSize(bt) = m
      IF (m <= 0) CYCLE
      CALL SB_BuildOrthBlockQ(orderS, nu, bt, Qmat)
      IF (SIZE(Qmat, 1) /= m) CALL SB_Error('transfer matrix size mismatch')
      SB_OrthCache(idx) % QMat(1:m, 1:m, bt) = Qmat
      DEALLOCATE(Qmat)
    END DO
  END SUBROUTINE SB_BuildOrthEntry

!------------------------------------------------------------------------------
!> Ensure the reference transfer matrices for (orderS, nu) are cached.
!------------------------------------------------------------------------------
  SUBROUTINE SB_EnsureOrthCache(orderS, nu)
    INTEGER, INTENT(IN) :: orderS
    REAL(dp), INTENT(IN) :: nu
    INTEGER(int64) :: nuKey

    IF (orderS < 1) CALL SB_Error('invalid singular order for orthogonalization')
    nuKey = NINT(nu * 1.0e12_dp, int64)
    !$OMP CRITICAL(sb_orth_cache)
    IF (SB_FindOrthEntry(orderS, nuKey) == 0) &
        CALL SB_BuildOrthEntry(orderS, nu, nuKey)
    !$OMP END CRITICAL(sb_orth_cache)
  END SUBROUTINE SB_EnsureOrthCache

!------------------------------------------------------------------------------
!> Enable or disable strict-anchor block orthogonalization.
!------------------------------------------------------------------------------
  SUBROUTINE SB_SetOrthogonalize(enabled)
    LOGICAL, INTENT(IN) :: enabled
    INTEGER :: q, nExpected
    TYPE(SB_OrthEntry_t), ALLOCATABLE :: tmp(:)
    IF (enabled) THEN
      IF (.NOT. SB_Active .OR. SB_Order < 1) &
          CALL SB_Error('orthogonalization requires active singular features')
      ! Pre-size for every exponent so the pool never moves once assembly starts.
      nExpected = MAX(4, 1 + SB_NVert + SB_NEdge)
      IF (ALLOCATED(SB_OrthCache)) THEN
        IF (SIZE(SB_OrthCache) < nExpected) THEN
          ALLOCATE(tmp(nExpected))
          DO q = 1, SB_OrthCount
            tmp(q) = SB_OrthCache(q)
          END DO
          CALL MOVE_ALLOC(tmp, SB_OrthCache)
        END IF
      ELSE
        ALLOCATE(SB_OrthCache(nExpected))
      END IF
      CALL SB_EnsureOrthCache(SB_Order, SB_Nu)
      DO q = 1, SB_NVert
        CALL SB_EnsureOrthCache(SB_Order, SB_VertNu(q))
      END DO
      DO q = 1, SB_NEdge
        CALL SB_EnsureOrthCache(SB_Order, SB_EdgeNu(q))
      END DO
      SB_OrthLocked = .TRUE.
      SB_OrthActive = .TRUE.
      IF (SB_ActiveConfig > 0) SB_Configs(SB_ActiveConfig) % orth = .TRUE.
    ELSE
      SB_OrthActive = .FALSE.
      IF (SB_ActiveConfig > 0) SB_Configs(SB_ActiveConfig) % orth = .FALSE.
    END IF
  END SUBROUTINE SB_SetOrthogonalize

!------------------------------------------------------------------------------
!> True when strict-anchor block orthogonalization is enabled.
!------------------------------------------------------------------------------
  PURE LOGICAL FUNCTION SB_IsOrthogonalized()
    SB_IsOrthogonalized = SB_OrthActive
  END FUNCTION SB_IsOrthogonalized

!------------------------------------------------------------------------------
!> Return a copy of one cached strict-anchor transfer matrix.
!------------------------------------------------------------------------------
  SUBROUTINE SB_GetOrthogonalTransfer(btype, orderS, nu, Q, m)
    INTEGER, INTENT(IN) :: btype, orderS
    REAL(dp), INTENT(IN) :: nu
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: Q(:,:)
    INTEGER, INTENT(OUT) :: m
    INTEGER :: idx
    INTEGER(int64) :: nuKey

    IF (btype < 1 .OR. btype > 5) CALL SB_Error('invalid block type')
    CALL SB_EnsureOrthCache(orderS, nu)
    nuKey = NINT(nu * 1.0e12_dp, int64)
    idx = SB_FindOrthEntry(orderS, nuKey)
    IF (idx == 0) CALL SB_Error('orthogonalization cache entry missing')
    m = SB_OrthCache(idx) % QSize(btype)
    IF (m <= 0) THEN
      ALLOCATE(Q(0, 0))
      RETURN
    END IF
    ALLOCATE(Q(m, m))
    Q = SB_OrthCache(idx) % QMat(1:m, 1:m, btype)
  END SUBROUTINE SB_GetOrthogonalTransfer

!------------------------------------------------------------------------------
!> Apply the strict-anchor block transforms to raw singular basis values and
!> curls in Elmer local descriptor order.  Each entity block is transformed
!> independently, preserving the gradient subspace and tangential traces.
!------------------------------------------------------------------------------
  SUBROUTINE SB_ApplyOrthogonalization(desc, nDesc, orderS, nu, vals, curls)
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc(:)
    INTEGER, INTENT(IN) :: nDesc, orderS
    REAL(dp), INTENT(IN) :: nu
    REAL(dp), INTENT(INOUT) :: vals(:,:), curls(:,:)
    INTEGER :: pos, bt, m, i, j, maxM, idx, btCount
    INTEGER(int64) :: nuKey, blockKey
    REAL(dp) :: qji, blockNu, descNu

    IF (nDesc <= 0) RETURN
    IF (SIZE(vals, 1) < 3 .OR. SIZE(vals, 2) < nDesc .OR. &
        SIZE(curls, 1) < 3 .OR. SIZE(curls, 2) < nDesc) &
        CALL SB_Error('basis arrays too small for orthogonalization')
    IF (SB_OrthCount <= 0) &
        CALL SB_Error('orthogonalization cache is not initialized')
    maxM = 0
    DO btCount = 1, 5
      maxM = MAX(maxM, SB_OrthBlockSize(btCount, orderS))
    END DO
    maxM = MAX(1, maxM)
    BLOCK
      REAL(dp) :: tmpV(3, maxM), tmpC(3, maxM)
      pos = 1
      DO WHILE (pos <= nDesc)
        bt = SB_OrthBlockType(desc(pos))
        IF (bt < 1 .OR. bt > 5) &
            CALL SB_Error('unknown descriptor in orthogonalization')
        blockNu = desc(pos) % nu
        IF (blockNu <= 0.0_dp) blockNu = nu
        blockKey = NINT(blockNu * 1.0e12_dp, int64)
        idx = SB_FindOrthEntry(orderS, blockKey)
        IF (idx == 0) &
            CALL SB_Error('orthogonalization cache is not initialized')
        m = SB_OrthCache(idx) % QSize(bt)
        IF (m <= 0) CALL SB_Error('block has no cached transfer matrix')
        IF (pos + m - 1 > nDesc) &
            CALL SB_Error('descriptor block exceeds list size')
        DO j = 1, m
          IF (SB_OrthBlockType(desc(pos + j - 1)) /= bt) &
              CALL SB_Error('descriptor block does not match template type')
          descNu = desc(pos + j - 1) % nu
          IF (descNu <= 0.0_dp) THEN
            nuKey = NINT(nu * 1.0e12_dp, int64)
          ELSE
            nuKey = NINT(descNu * 1.0e12_dp, int64)
          END IF
          IF (nuKey /= blockKey) &
              CALL SB_Error('descriptor block has mixed exponents')
        END DO
        DO i = 1, m
          tmpV(:, i) = 0.0_dp
          tmpC(:, i) = 0.0_dp
          DO j = 1, m
            qji = SB_OrthCache(idx) % QMat(j, i, bt)
            IF (qji /= 0.0_dp) THEN
              tmpV(:, i) = tmpV(:, i) + qji * vals(:, pos + j - 1)
              tmpC(:, i) = tmpC(:, i) + qji * curls(:, pos + j - 1)
            END IF
          END DO
        END DO
        vals(:, pos:pos + m - 1) = tmpV(:, 1:m)
        curls(:, pos:pos + m - 1) = tmpC(:, 1:m)
        pos = pos + m
      END DO
    END BLOCK
  END SUBROUTINE SB_ApplyOrthogonalization

!------------------------------------------------------------------------------
!> Collect the singular vertices and edges of a triangular face, with their
!> per-feature exponents. Edge e connects local face vertices e and e+1 mod 3.
!------------------------------------------------------------------------------
  SUBROUTINE SB_GetFaceFeatures(globalIds, vMask, vNu, eMask, eNu)
    INTEGER, INTENT(IN) :: globalIds(0:2)
    LOGICAL, INTENT(OUT) :: vMask(0:2), eMask(0:2)
    REAL(dp), INTENT(OUT) :: vNu(0:2), eNu(0:2)
    INTEGER :: a, b, e

    DO a = 0, 2
      vMask(a) = SB_HasVertex(globalIds(a))
      vNu(a) = 0.0_dp
      IF (vMask(a)) vNu(a) = SB_VertexExponent(globalIds(a))
    END DO
    DO e = 0, 2
      a = e
      b = MOD(e + 1, 3)
      eMask(e) = SB_HasEdge(globalIds(a), globalIds(b))
      eNu(e) = 0.0_dp
      IF (eMask(e)) eNu(e) = SB_EdgeExponent(globalIds(a), globalIds(b))
    END DO
  END SUBROUTINE SB_GetFaceFeatures

!------------------------------------------------------------------------------
!> Whether a face carries an edge singular trace with nu <= 1/2. Its H(curl)
!> tangential trace products are not integrable on the face, so callers must
!> fall back to the cutoff-aware graded face rule instead of the exact
!> feature-class composite rule.
!------------------------------------------------------------------------------
  LOGICAL FUNCTION SB_FaceNeedsCutoff(globalIds) RESULT(needs)
    INTEGER, INTENT(IN) :: globalIds(0:2)
    LOGICAL :: vMask(0:2), eMask(0:2)
    REAL(dp) :: vNu(0:2), eNu(0:2)
    CALL SB_GetFaceFeatures(globalIds, vMask, vNu, eMask, eNu)
    needs = ANY(eMask .AND. (eNu <= SB_FaceCutoffLimit))
  END FUNCTION SB_FaceNeedsCutoff

  SUBROUTINE SB_AddTriPiece(pieces, n, P, kind, nu, endFeat, endNu)
    TYPE(SingularTrianglePiece_t), INTENT(INOUT) :: pieces(:)
    INTEGER, INTENT(INOUT) :: n
    REAL(dp), INTENT(IN) :: P(3,3), nu, endNu(2)
    INTEGER, INTENT(IN) :: kind
    LOGICAL, INTENT(IN) :: endFeat(2)
    REAL(dp) :: d11, d12, d21, d22

    IF (n >= SIZE(pieces)) CALL SB_Error('too many face quadrature pieces')
    n = n + 1
    pieces(n) % map = P
    d11 = P(1, 1) - P(1, 3)
    d12 = P(1, 2) - P(1, 3)
    d21 = P(2, 1) - P(2, 3)
    d22 = P(2, 2) - P(2, 3)
    pieces(n) % areaScale = ABS(d11 * d22 - d12 * d21)
    pieces(n) % kind = kind
    pieces(n) % nu = nu
    pieces(n) % endFeat = endFeat
    pieces(n) % endNu = endNu
  END SUBROUTINE SB_AddTriPiece

!------------------------------------------------------------------------------
!> Deterministic partition of the face reference triangle for boundary
!> quadrature. Faces with one grading feature keep a single rule; faces with
!> several features are split by medial subdivision into at most seven
!> sub-triangles, each carrying at most one singular vertex and one incident
!> singular edge with their own exponents.
!------------------------------------------------------------------------------
  SUBROUTINE SB_TriangleFeaturePieces(vMask, vNu, eMask, eNu, pieces, nPieces)
    LOGICAL, INTENT(IN) :: vMask(0:2), eMask(0:2)
    REAL(dp), INTENT(IN) :: vNu(0:2), eNu(0:2)
    TYPE(SingularTrianglePiece_t), ALLOCATABLE, INTENT(OUT) :: pieces(:)
    INTEGER, INTENT(OUT) :: nPieces

    REAL(dp) :: Vert(3,0:2), Mid(3,0:2), P(3,3)
    REAL(dp) :: V0(3), V1(3), V2(3), Qmid(3), M(3)
    LOGICAL :: endFeat(2), none(2)
    REAL(dp) :: endNu(2)
    INTEGER :: a, b, c, e, nV, nE, r, e1, e2, q
    LOGICAL :: found

    ALLOCATE(pieces(8))
    nPieces = 0
    none = .FALSE.
    endNu = 0.0_dp
    Vert = 0.0_dp
    DO a = 0, 2
      Vert(a + 1, a) = 1.0_dp
    END DO
    DO e = 0, 2
      a = e
      b = MOD(e + 1, 3)
      Mid(:, e) = 0.5_dp * (Vert(:, a) + Vert(:, b))
    END DO
    nV = COUNT(vMask)
    nE = COUNT(eMask)
    IF (nV == 0 .AND. nE == 0) RETURN

    IF (nV == 1 .AND. nE == 0) THEN
      DO a = 0, 2
        IF (vMask(a)) EXIT
      END DO
      b = MOD(a + 1, 3)
      c = MOD(a + 2, 3)
      P(:, 1) = Vert(:, a)
      P(:, 2) = Vert(:, b)
      P(:, 3) = Vert(:, c)
      CALL SB_AddTriPiece(pieces, nPieces, P, 2, vNu(a), none, endNu)
      RETURN
    END IF

    IF (nE == 1) THEN
      found = .FALSE.
      e = -1
      DO a = 0, 2
        DO b = a + 1, 2
          IF (a == 0 .AND. b == 1) e = 0
          IF (a == 1 .AND. b == 2) e = 1
          IF (a == 0 .AND. b == 2) e = 2
          IF (eMask(e)) THEN
            found = .TRUE.
            EXIT
          END IF
        END DO
        IF (found) EXIT
      END DO
      IF (.NOT. found) CALL SB_Error('face edge feature lookup failed')
      c = 3 - a - b
      IF (.NOT. vMask(c)) THEN
        P(:, 1) = Vert(:, a)
        P(:, 2) = Vert(:, b)
        P(:, 3) = Vert(:, c)
        endFeat = .FALSE.
        endNu = 0.0_dp
        IF (vMask(a)) THEN
          endFeat(1) = .TRUE.
          endNu(1) = vNu(a)
        END IF
        IF (vMask(b)) THEN
          endFeat(2) = .TRUE.
          endNu(2) = vNu(b)
        END IF
        CALL SB_AddTriPiece(pieces, nPieces, P, 1, eNu(e), endFeat, endNu)
        RETURN
      END IF
    END IF

    IF (nV == 2 .AND. nE == 0) THEN
      a = -1; b = -1; c = -1
      DO q = 0, 2
        IF (vMask(q)) THEN
          IF (a < 0) THEN
            a = q
          ELSE
            b = q
          END IF
        ELSE
          c = q
        END IF
      END DO
      M = 0.5_dp * (Vert(:, a) + Vert(:, b))
      P(:, 1) = Vert(:, a)
      P(:, 2) = Vert(:, c)
      P(:, 3) = M
      CALL SB_AddTriPiece(pieces, nPieces, P, 2, vNu(a), none, endNu)
      P(:, 1) = Vert(:, b)
      P(:, 2) = Vert(:, c)
      P(:, 3) = M
      CALL SB_AddTriPiece(pieces, nPieces, P, 2, vNu(b), none, endNu)
      RETURN
    END IF

    ! Central medial triangle carries no singular feature.
    P(:, 1) = Mid(:, 0)
    P(:, 2) = Mid(:, 1)
    P(:, 3) = Mid(:, 2)
    CALL SB_AddTriPiece(pieces, nPieces, P, 0, 1.0_dp, none, endNu)

    DO r = 0, 2
      V0 = Vert(:, r)
      e1 = r
      e2 = MOD(r + 2, 3)
      V1 = Mid(:, e1)
      V2 = Mid(:, e2)
      IF (eMask(e1) .AND. eMask(e2)) THEN
        Qmid = 0.5_dp * (V1 + V2)
        endFeat = .FALSE.
        endNu = 0.0_dp
        IF (vMask(r)) THEN
          endFeat(1) = .TRUE.
          endNu(1) = vNu(r)
        END IF
        P(:, 1) = V0
        P(:, 2) = V1
        P(:, 3) = Qmid
        CALL SB_AddTriPiece(pieces, nPieces, P, 1, eNu(e1), endFeat, endNu)
        P(:, 1) = V0
        P(:, 2) = V2
        P(:, 3) = Qmid
        CALL SB_AddTriPiece(pieces, nPieces, P, 1, eNu(e2), endFeat, endNu)
      ELSE IF (eMask(e1)) THEN
        endFeat = .FALSE.
        endNu = 0.0_dp
        IF (vMask(r)) THEN
          endFeat(1) = .TRUE.
          endNu(1) = vNu(r)
        END IF
        P(:, 1) = V0
        P(:, 2) = V1
        P(:, 3) = V2
        CALL SB_AddTriPiece(pieces, nPieces, P, 1, eNu(e1), endFeat, endNu)
      ELSE IF (eMask(e2)) THEN
        endFeat = .FALSE.
        endNu = 0.0_dp
        IF (vMask(r)) THEN
          endFeat(1) = .TRUE.
          endNu(1) = vNu(r)
        END IF
        P(:, 1) = V0
        P(:, 2) = V2
        P(:, 3) = V1
        CALL SB_AddTriPiece(pieces, nPieces, P, 1, eNu(e2), endFeat, endNu)
      ELSE IF (vMask(r)) THEN
        P(:, 1) = V0
        P(:, 2) = V1
        P(:, 3) = V2
        CALL SB_AddTriPiece(pieces, nPieces, P, 2, vNu(r), none, endNu)
      ELSE
        P(:, 1) = V0
        P(:, 2) = V1
        P(:, 3) = V2
        CALL SB_AddTriPiece(pieces, nPieces, P, 0, 1.0_dp, none, endNu)
      END IF
    END DO
  END SUBROUTINE SB_TriangleFeaturePieces


!------------------------------------------------------------------------------
!> Fractional Gauss-Jacobi weight exponent in (-1, 0] matching e modulo 1.
!------------------------------------------------------------------------------
  PURE REAL(dp) FUNCTION SB_FracExp(e)
    REAL(dp), INTENT(IN) :: e
    REAL(dp) :: f
    f = e - FLOOR(e)
    IF (f <= 1.0e-12_dp .OR. f >= 1.0_dp - 1.0e-12_dp) THEN
      SB_FracExp = 0.0_dp
    ELSE
      SB_FracExp = f - 1.0_dp
    END IF
  END FUNCTION SB_FracExp

!------------------------------------------------------------------------------
!> Log gamma for positive real arguments (Lanczos approximation).
!------------------------------------------------------------------------------
  PURE REAL(dp) FUNCTION SB_LogGamma(z) RESULT(res)
    REAL(dp), INTENT(IN) :: z
    REAL(dp) :: zz, x, tmp
    REAL(dp), PARAMETER :: C(0:8) = [0.99999999999980993_dp, &
        676.5203681218851_dp, -1259.1392167224028_dp, &
        771.32342877765313_dp, -176.61502916214059_dp, &
        12.507343278686905_dp, -0.13857109526572012_dp, &
        9.9843695780195716e-6_dp, 1.5056327351493116e-7_dp]
    INTEGER :: k
    IF (z < 0.5_dp) THEN
      res = LOG(ACOS(-1.0_dp) / SIN(ACOS(-1.0_dp) * z)) - &
          SB_LogGamma(1.0_dp - z)
      RETURN
    END IF
    zz = z - 1.0_dp
    x = C(0)
    DO k = 1, 8
      x = x + C(k) / (zz + REAL(k, dp))
    END DO
    tmp = zz + 7.5_dp
    res = 0.5_dp * LOG(2.0_dp * ACOS(-1.0_dp)) + &
        (zz + 0.5_dp) * LOG(tmp) - tmp + LOG(x)
  END FUNCTION SB_LogGamma

!> Beta function for positive real arguments.
  PURE REAL(dp) FUNCTION SB_Beta(a, b)
    REAL(dp), INTENT(IN) :: a, b
    SB_Beta = EXP(SB_LogGamma(a) + SB_LogGamma(b) - SB_LogGamma(a + b))
  END FUNCTION SB_Beta

!------------------------------------------------------------------------------
!> Monic Jacobi polynomial with weight (1-x)^A (1+x)^B on [-1,1].
!------------------------------------------------------------------------------
  PURE SUBROUTINE JacobiMonicEvalBoth(n, AJ, BJ, x, val, der, prev)
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(IN) :: AJ, BJ, x
    REAL(dp), INTENT(OUT) :: val, der, prev
    REAL(dp) :: pm1, p0, dm1, d0, p1, d1, ca, cb, LL, num, den
    INTEGER :: k
    pm1 = 0.0_dp
    p0 = 1.0_dp
    dm1 = 0.0_dp
    d0 = 0.0_dp
    prev = 1.0_dp
    DO k = 0, n - 1
      IF (k == 0) THEN
        ca = (BJ - AJ) / (AJ + BJ + 2.0_dp)
      ELSE
        ca = (BJ * BJ - AJ * AJ) / ((2.0_dp * k + AJ + BJ) * &
            (2.0_dp * k + AJ + BJ + 2.0_dp))
      END IF
      IF (k == 0) THEN
        cb = 0.0_dp
      ELSE
        LL = 2.0_dp * k + AJ + BJ
        num = 4.0_dp * k * (k + AJ) * (k + BJ) * (k + AJ + BJ)
        den = LL * LL * (LL + 1.0_dp) * (LL - 1.0_dp)
        IF (ABS(LL - 1.0_dp) < 1.0e-14_dp .AND. &
            ABS(k + AJ + BJ) < 1.0e-14_dp) THEN
          cb = 4.0_dp * k * (k + AJ) * (k + BJ) / (LL * LL * (LL + 1.0_dp))
        ELSE
          cb = num / den
        END IF
      END IF
      p1 = (x - ca) * p0 - cb * pm1
      d1 = p0 + (x - ca) * d0 - cb * dm1
      pm1 = p0
      p0 = p1
      dm1 = d0
      d0 = d1
      IF (k == n - 2) prev = p1
    END DO
    val = p0
    der = d0
  END SUBROUTINE JacobiMonicEvalBoth

!------------------------------------------------------------------------------
!> Gauss-Jacobi nodes and weights on [0,1] for weight t^alpha (1-t)^beta.
!------------------------------------------------------------------------------
  SUBROUTINE GaussJacobi01Both(n, alpha, beta, x, w)
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(IN) :: alpha, beta
    REAL(dp), INTENT(OUT) :: x(n), w(n)
    INTEGER :: i, j, k, m, nroot
    REAL(dp) :: xa, xb, fa, fb, xm, fm, val, der, prev, h, bcoef
    REAL(dp) :: A, B, L
    REAL(dp), ALLOCATABLE :: xr(:)

    IF (ABS(alpha) < 1.0e-14_dp .AND. ABS(beta) < 1.0e-14_dp) THEN
      CALL GaussLegendre01(n, x, w)
      RETURN
    END IF

    A = beta
    B = alpha
    ALLOCATE(xr(n))
    m = MAX(256, 64 * n)
    nroot = 0
    xa = -1.0_dp
    CALL JacobiMonicEvalBoth(n, A, B, xa, fa, der, prev)
    DO j = 1, m
      xb = -1.0_dp + 2.0_dp * REAL(j, dp) / REAL(m, dp)
      CALL JacobiMonicEvalBoth(n, A, B, xb, fb, der, prev)
      IF (fa * fb < 0.0_dp) THEN
        DO k = 1, 80
          xm = 0.5_dp * (xa + xb)
          CALL JacobiMonicEvalBoth(n, A, B, xm, fm, der, prev)
          IF (fa * fm <= 0.0_dp) THEN
            xb = xm
            fb = fm
          ELSE
            xa = xm
            fa = fm
          END IF
          IF (xb - xa <= 1.0e-15_dp) EXIT
        END DO
        nroot = nroot + 1
        xr(nroot) = 0.5_dp * (xa + xb)
        xa = xb
        fa = fb
      ELSE
        xa = xb
        fa = fb
      END IF
      IF (nroot == n) EXIT
    END DO
    IF (nroot < n) CALL SB_Error('GaussJacobi01Both failed to find all nodes')

    h = 2.0_dp ** (A + B + 1.0_dp) * SB_Beta(A + 1.0_dp, B + 1.0_dp)
    DO k = 1, n - 1
      L = 2.0_dp * k + A + B
      IF (ABS(L - 1.0_dp) < 1.0e-14_dp .AND. &
          ABS(k + A + B) < 1.0e-14_dp) THEN
        bcoef = 4.0_dp * k * (k + A) * (k + B) / (L * L * (L + 1.0_dp))
      ELSE
        bcoef = 4.0_dp * k * (k + A) * (k + B) * (k + A + B) / &
            (L * L * (L + 1.0_dp) * (L - 1.0_dp))
      END IF
      h = h * bcoef
    END DO
    DO i = 1, n
      CALL JacobiMonicEvalBoth(n, A, B, xr(i), val, der, prev)
      x(i) = 0.5_dp * (xr(i) + 1.0_dp)
      w(i) = h / (der * prev) * 2.0_dp ** (-(alpha + beta + 1.0_dp))
    END DO
    DEALLOCATE(xr)
  END SUBROUTINE GaussJacobi01Both

!------------------------------------------------------------------------------
!> Maximum polynomial degree of the singular basis components for SB_Order.
!------------------------------------------------------------------------------
  INTEGER FUNCTION SB_PolyDegree() RESULT(deg)
    deg = 2 * (SB_Order + 2)
  END FUNCTION SB_PolyDegree

!------------------------------------------------------------------------------
!> Point count of the polynomial-class quadrature rule.
!------------------------------------------------------------------------------
  INTEGER FUNCTION SB_PolyQuadraturePointCount() RESULT(nPts)
    INTEGER :: deg, n
    deg = SB_PolyDegree()
    SELECT CASE (deg)
    CASE (:1)
      nPts = 1
    CASE (2)
      nPts = 4
    CASE (3)
      nPts = 5
    CASE (4)
      nPts = 11
    CASE (5, 6)
      nPts = 24
    CASE DEFAULT
      n = (deg + 4) / 2
      nPts = n * n * n
    END SELECT
  END FUNCTION SB_PolyQuadraturePointCount

!------------------------------------------------------------------------------
!> Quadrature for polynomial basis components using Elmer's simplex rules.
!------------------------------------------------------------------------------
  SUBROUTINE SB_PolyQuadrature(xi, weights, nPts)
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: xi(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts
    TYPE(GaussIntegrationPoints_t) :: IP
    INTEGER :: i, deg, n, ntab

    deg = SB_PolyDegree()
    SELECT CASE (deg)
    CASE (:1)
      ntab = 1
    CASE (2)
      ntab = 4
    CASE (3)
      ntab = 5
    CASE (4)
      ntab = 11
    CASE (5, 6)
      ntab = 24
    CASE DEFAULT
      n = (deg + 4) / 2
      ntab = n * n * n
    END SELECT
    IP = GaussPointsTetra(ntab)
    nPts = IP % n
    ALLOCATE(xi(0:3, nPts), weights(nPts))
    DO i = 1, nPts
      xi(0, i) = 1.0_dp - IP % u(i) - IP % v(i) - IP % w(i)
      xi(1, i) = IP % u(i)
      xi(2, i) = IP % v(i)
      xi(3, i) = IP % w(i)
      weights(i) = IP % s(i)
    END DO
  END SUBROUTINE SB_PolyQuadrature

!> Class bit for polynomial basis components.
  PURE INTEGER(int64) FUNCTION SB_PolyClassBit()
    SB_PolyClassBit = 1_int64
  END FUNCTION SB_PolyClassBit

!> Class bit for a local vertex singular feature.
  PURE INTEGER(int64) FUNCTION SB_VertexClassBit(v)
    INTEGER, INTENT(IN) :: v
    SB_VertexClassBit = ISHFT(1_int64, v + 1)
  END FUNCTION SB_VertexClassBit

!> Local edge class index for an unordered vertex pair.
  PURE INTEGER FUNCTION SB_EdgeClassIndex(a, b)
    INTEGER, INTENT(IN) :: a, b
    INTEGER :: lo, hi
    lo = MIN(a, b)
    hi = MAX(a, b)
    IF (lo == 0 .AND. hi == 1) THEN
      SB_EdgeClassIndex = 0
    ELSE IF (lo == 0 .AND. hi == 2) THEN
      SB_EdgeClassIndex = 1
    ELSE IF (lo == 0 .AND. hi == 3) THEN
      SB_EdgeClassIndex = 2
    ELSE IF (lo == 1 .AND. hi == 2) THEN
      SB_EdgeClassIndex = 3
    ELSE IF (lo == 1 .AND. hi == 3) THEN
      SB_EdgeClassIndex = 4
    ELSE IF (lo == 2 .AND. hi == 3) THEN
      SB_EdgeClassIndex = 5
    ELSE
      SB_EdgeClassIndex = -1
    END IF
  END FUNCTION SB_EdgeClassIndex

!> Class bit for a local edge singular feature.
  PURE INTEGER(int64) FUNCTION SB_EdgeClassBit(a, b)
    INTEGER, INTENT(IN) :: a, b
    INTEGER :: e
    e = SB_EdgeClassIndex(a, b)
    IF (e < 0) THEN
      SB_EdgeClassBit = 0_int64
    ELSE
      SB_EdgeClassBit = ISHFT(1_int64, 5 + e)
    END IF
  END FUNCTION SB_EdgeClassBit

!> Determinant of a 3x3 matrix.
  PURE REAL(dp) FUNCTION SB_Det3(M)
    REAL(dp), INTENT(IN) :: M(3,3)
    SB_Det3 = M(1,1) * (M(2,2) * M(3,3) - M(2,3) * M(3,2)) - &
        M(1,2) * (M(2,1) * M(3,3) - M(2,3) * M(3,1)) + &
        M(1,3) * (M(2,1) * M(3,2) - M(2,2) * M(3,1))
  END FUNCTION SB_Det3

!------------------------------------------------------------------------------
!> Single feature quadrature: integrate r_f^pwr times smooth residual.
!------------------------------------------------------------------------------
  SUBROUTINE SB_SingleFeatureRule(ftype, a, b, pwr, n, xi, weights, nPts)
    INTEGER, INTENT(IN) :: ftype, a, b, n
    REAL(dp), INTENT(IN) :: pwr
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: xi(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts
    REAL(dp), ALLOCATABLE :: r(:), wr(:), s(:), ws(:), t(:), wt(:)
    REAL(dp) :: alpha, rv, sv, tv, xiElem(0:3)
    INTEGER :: ir, is, it, idx, v, aa, bb, cc, rest(4), nr

    nPts = n * n * n
    ALLOCATE(r(n), wr(n), s(n), ws(n), t(n), wt(n))
    ALLOCATE(xi(0:3, nPts), weights(nPts))
    CALL GaussLegendre01(n, s, ws)
    CALL GaussLegendre01(n, t, wt)
    IF (ftype == SB_CLASS_VERTEX) THEN
      alpha = SB_FracExp(pwr + 2.0_dp)
      CALL GaussJacobi01Both(n, alpha, 0.0_dp, r, wr)
      v = a
      nr = 0
      DO aa = 0, 3
        IF (aa /= v) THEN
          nr = nr + 1
          rest(nr) = aa
        END IF
      END DO
      aa = rest(1); bb = rest(2); cc = rest(3)
      idx = 0
      DO ir = 1, n
        DO is = 1, n
          DO it = 1, n
            idx = idx + 1
            rv = r(ir); sv = s(is); tv = t(it)
            xiElem = 0.0_dp
            xiElem(v) = 1.0_dp - rv
            xiElem(aa) = rv * sv
            xiElem(bb) = rv * (1.0_dp - sv) * tv
            xiElem(cc) = rv * (1.0_dp - sv) * (1.0_dp - tv)
            xi(:, idx) = xiElem
            weights(idx) = wr(ir) * ws(is) * wt(it) * &
                rv**(2.0_dp - alpha) * (1.0_dp - sv)
          END DO
        END DO
      END DO
    ELSE
      alpha = SB_FracExp(pwr + 1.0_dp)
      CALL GaussJacobi01Both(n, alpha, 0.0_dp, r, wr)
      aa = MIN(a, b); bb = MAX(a, b)
      nr = 0
      DO cc = 0, 3
        IF (cc /= aa .AND. cc /= bb) THEN
          nr = nr + 1
          rest(nr) = cc
        END IF
      END DO
      cc = rest(1); v = rest(2)
      idx = 0
      DO ir = 1, n
        DO is = 1, n
          DO it = 1, n
            idx = idx + 1
            rv = r(ir); sv = s(is); tv = t(it)
            xiElem = 0.0_dp
            xiElem(aa) = (1.0_dp - rv) * tv
            xiElem(bb) = (1.0_dp - rv) * (1.0_dp - tv)
            xiElem(cc) = rv * sv
            xiElem(v) = rv * (1.0_dp - sv)
            xi(:, idx) = xiElem
            weights(idx) = wr(ir) * ws(is) * wt(it) * &
                rv**(1.0_dp - alpha) * (1.0_dp - rv)
          END DO
        END DO
      END DO
    END IF
    DEALLOCATE(r, wr, s, ws, t, wt)
  END SUBROUTINE SB_SingleFeatureRule

!------------------------------------------------------------------------------
!> Affine sub-tetrahedron rule with singular feature at local vertex slot 0.
!> V(0:3,0:3) holds sub-tet vertex barycentric coordinates in columns.
!------------------------------------------------------------------------------
  SUBROUTINE SB_SubTetVertexRule(V, pwr, n, xi, weights, nPts)
    REAL(dp), INTENT(IN) :: V(0:3, 0:3), pwr
    INTEGER, INTENT(IN) :: n
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: xi(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts
    REAL(dp), ALLOCATABLE :: r(:), wr(:), s(:), ws(:), t(:), wt(:)
    REAL(dp) :: alpha, rv, sv, tv, det, M(3,3), y(0:3)
    INTEGER :: ir, is, it, idx, row

    nPts = n * n * n
    ALLOCATE(r(n), wr(n), s(n), ws(n), t(n), wt(n))
    ALLOCATE(xi(0:3, nPts), weights(nPts))
    alpha = SB_FracExp(pwr + 2.0_dp)
    CALL GaussJacobi01Both(n, alpha, 0.0_dp, r, wr)
    CALL GaussLegendre01(n, s, ws)
    CALL GaussLegendre01(n, t, wt)
    DO row = 1, 3
      M(row, 1) = V(row - 1, 1) - V(row - 1, 0)
      M(row, 2) = V(row - 1, 2) - V(row - 1, 0)
      M(row, 3) = V(row - 1, 3) - V(row - 1, 0)
    END DO
    det = ABS(SB_Det3(M))
    idx = 0
    DO ir = 1, n
      DO is = 1, n
        DO it = 1, n
          idx = idx + 1
          rv = r(ir); sv = s(is); tv = t(it)
          y(0) = 1.0_dp - rv
          y(1) = rv * sv
          y(2) = rv * (1.0_dp - sv) * tv
          y(3) = rv * (1.0_dp - sv) * (1.0_dp - tv)
          DO row = 0, 3
            xi(row, idx) = SUM(V(row, 0:3) * y(0:3))
          END DO
          weights(idx) = wr(ir) * ws(is) * wt(it) * &
              rv**(2.0_dp - alpha) * (1.0_dp - sv) * det
        END DO
      END DO
    END DO
    DEALLOCATE(r, wr, s, ws, t, wt)
  END SUBROUTINE SB_SubTetVertexRule

!------------------------------------------------------------------------------
!> Adjacent-edge sub-tet rule with radial collapse at slot 0.
!------------------------------------------------------------------------------
  SUBROUTINE SB_AdjacentSubTetRule(V, pwrAng, pwrRad, n, xi, weights, nPts)
    REAL(dp), INTENT(IN) :: V(0:3, 0:3), pwrAng, pwrRad
    INTEGER, INTENT(IN) :: n
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: xi(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts
    REAL(dp), ALLOCATABLE :: r(:), wr(:), s(:), ws(:), u(:), wu(:)
    REAL(dp) :: alphaR, alphaS, rv, sv, uv, y(0:3)
    INTEGER :: ir, is, it, idx, row

    nPts = n * n * n
    ALLOCATE(r(n), wr(n), s(n), ws(n), u(n), wu(n))
    ALLOCATE(xi(0:3, nPts), weights(nPts))
    alphaR = SB_FracExp(pwrRad + 2.0_dp)
    alphaS = SB_FracExp(pwrAng + 1.0_dp)
    CALL GaussJacobi01Both(n, alphaR, 0.0_dp, r, wr)
    CALL GaussJacobi01Both(n, alphaS, 0.0_dp, s, ws)
    CALL GaussLegendre01(n, u, wu)
    idx = 0
    DO ir = 1, n
      DO is = 1, n
        DO it = 1, n
          idx = idx + 1
          rv = r(ir); sv = s(is); uv = u(it)
          y(0) = 1.0_dp - rv
          y(1) = rv * (1.0_dp - sv)
          y(2) = rv * sv * uv
          y(3) = rv * sv * (1.0_dp - uv)
          DO row = 0, 3
            xi(row, idx) = SUM(V(row, 0:3) * y(0:3))
          END DO
          weights(idx) = wr(ir) * ws(is) * wu(it) * &
              rv**(2.0_dp - alphaR) * sv**(1.0_dp - alphaS) * 0.5_dp
        END DO
      END DO
    END DO
    DEALLOCATE(r, wr, s, ws, u, wu)
  END SUBROUTINE SB_AdjacentSubTetRule

!------------------------------------------------------------------------------
!> Number of points produced by SB_ClassPairRule for one class pair.
!------------------------------------------------------------------------------
  INTEGER FUNCTION SB_ClassPairPointCount(ftypeA, aA, bA, ftypeB, aB, bB, &
      n) RESULT(nPts)
    INTEGER, INTENT(IN) :: ftypeA, aA, bA, ftypeB, aB, bB, n

    INTEGER :: tA, xA, yA, tB, xB, yB, common, i, tmp
    tA = ftypeA; xA = aA; yA = bA
    tB = ftypeB; xB = aB; yB = bB
    IF (tA == SB_CLASS_EDGE .AND. xA > yA) THEN
      tmp = xA; xA = yA; yA = tmp
    END IF
    IF (tB == SB_CLASS_EDGE .AND. xB > yB) THEN
      tmp = xB; xB = yB; yB = tmp
    END IF
    IF (tA == SB_CLASS_POLY .AND. tB == SB_CLASS_POLY) THEN
      nPts = SB_PolyQuadraturePointCount()
      RETURN
    END IF
    IF (tA == SB_CLASS_POLY) THEN
      tA = tB; xA = xB; yA = yB
      tB = SB_CLASS_POLY; xB = 0; yB = 0
    END IF
    IF (tB == SB_CLASS_POLY) THEN
      nPts = n * n * n
      RETURN
    END IF
    IF (tA == tB .AND. xA == xB .AND. yA == yB) THEN
      nPts = n * n * n
      RETURN
    END IF
    IF (tA == SB_CLASS_EDGE .AND. tB == SB_CLASS_VERTEX) THEN
      tmp = tA; tA = tB; tB = tmp
      tmp = xA; xA = xB; xB = tmp
      tmp = yA; yA = yB; yB = tmp
    END IF
    IF (tA == SB_CLASS_VERTEX .AND. tB == SB_CLASS_VERTEX) THEN
      nPts = 2 * n * n * n
      RETURN
    END IF
    IF (tA == SB_CLASS_VERTEX .AND. tB == SB_CLASS_EDGE) THEN
      IF (xA == xB .OR. xA == yB) THEN
        nPts = n * n * n
      ELSE
        nPts = 3 * n * n * n
      END IF
      RETURN
    END IF

    common = -1
    DO i = 0, 3
      IF ((i == xA .OR. i == yA) .AND. (i == xB .OR. i == yB)) common = i
    END DO
    IF (common < 0) THEN
      nPts = n * n * n
    ELSE
      nPts = 2 * n * n * n
    END IF
  END FUNCTION SB_ClassPairPointCount

!------------------------------------------------------------------------------
!> Build the quadrature rule for one pair of feature classes.
!------------------------------------------------------------------------------
  SUBROUTINE SB_ClassPairRule(ftypeA, aA, bA, pwrA, ftypeB, aB, bB, pwrB, &
      n, xi, weights, nPts)
    INTEGER, INTENT(IN) :: ftypeA, aA, bA, ftypeB, aB, bB, n
    REAL(dp), INTENT(IN) :: pwrA, pwrB
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: xi(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts

    INTEGER :: tA, xA, yA, tB, xB, yB
    REAL(dp) :: pA, pB
    REAL(dp), ALLOCATABLE :: xi1(:,:), w1(:), xi2(:,:), w2(:), xi3(:,:), w3(:)
    INTEGER :: n1, n2, n3, idx, ir, is, it, cc, nr, i, j, k, l, common, row
    REAL(dp) :: alpha, beta, rv, sv, uv, tv, xv, tmp
    INTEGER :: a1, a2, c1, c2
    REAL(dp) :: V(0:3, 0:3), e(0:3, 0:3)
    INTEGER :: rest(4)
    REAL(dp) :: rp(n), wrp(n), sp(n), wsp(n), u(n), wu(n)
    REAL(dp) :: z(n), wz(n), tt(n), wt(n)

    tA = ftypeA; xA = aA; yA = bA; pA = pwrA
    tB = ftypeB; xB = aB; yB = bB; pB = pwrB
    IF (tA == SB_CLASS_EDGE .AND. xA > yA) THEN
      i = xA; xA = yA; yA = i
    END IF
    IF (tB == SB_CLASS_EDGE .AND. xB > yB) THEN
      i = xB; xB = yB; yB = i
    END IF

    IF (tA == SB_CLASS_POLY .AND. tB == SB_CLASS_POLY) THEN
      CALL SB_PolyQuadrature(xi, weights, nPts)
      RETURN
    END IF
    IF (tA == SB_CLASS_POLY) THEN
      tA = tB; xA = xB; yA = yB; pA = pB
      tB = SB_CLASS_POLY; xB = 0; yB = 0; pB = 0.0_dp
    END IF
    IF (tB == SB_CLASS_POLY) THEN
      CALL SB_SingleFeatureRule(tA, xA, yA, pA, n, xi, weights, nPts)
      RETURN
    END IF
    IF (tA == tB .AND. xA == xB .AND. yA == yB) THEN
      CALL SB_SingleFeatureRule(tA, xA, yA, pA + pB, n, xi, weights, nPts)
      RETURN
    END IF

    ! Put vertex first.
    IF (tA == SB_CLASS_EDGE .AND. tB == SB_CLASS_VERTEX) THEN
      i = tA; tA = tB; tB = i
      i = xA; xA = xB; xB = i
      i = yA; yA = yB; yB = i
      tmp = pA; pA = pB; pB = tmp
    END IF

    e = 0.0_dp
    e(0, 0) = 1.0_dp; e(1, 1) = 1.0_dp
    e(2, 2) = 1.0_dp; e(3, 3) = 1.0_dp

    IF (tA == SB_CLASS_VERTEX .AND. tB == SB_CLASS_VERTEX) THEN
      IF (xA == xB) CALL SB_Error('duplicate class in feature pair')
      i = xA; j = xB
      nr = 0
      DO k = 0, 3
        IF (k /= i .AND. k /= j) THEN
          nr = nr + 1
          rest(nr) = k
        END IF
      END DO
      k = rest(1); l = rest(2)
      V = 0.0_dp
      V(:, 0) = e(:, i)
      V(:, 1) = 0.5_dp * (e(:, i) + e(:, j))
      V(:, 2) = e(:, k)
      V(:, 3) = e(:, l)
      CALL SB_SubTetVertexRule(V, pA, n, xi1, w1, n1)
      V(:, 0) = e(:, j)
      CALL SB_SubTetVertexRule(V, pB, n, xi2, w2, n2)
      nPts = n1 + n2
      ALLOCATE(xi(0:3, nPts), weights(nPts))
      xi(:, 1:n1) = xi1; weights(1:n1) = w1
      xi(:, n1 + 1:nPts) = xi2; weights(n1 + 1:nPts) = w2
      DEALLOCATE(xi1, w1, xi2, w2)
      RETURN
    END IF

    IF (tA == SB_CLASS_VERTEX .AND. tB == SB_CLASS_EDGE) THEN
      i = xA
      IF (i == xB .OR. i == yB) THEN
        ! Incident vertex-edge.
        j = xB
        IF (j == i) j = yB
        nr = 0
        DO cc = 0, 3
          IF (cc /= i .AND. cc /= j) THEN
            nr = nr + 1
            rest(nr) = cc
          END IF
        END DO
        k = rest(1); l = rest(2)
        alpha = SB_FracExp(pA + pB + 2.0_dp)
        beta = SB_FracExp(pB + 1.0_dp)
        CALL GaussJacobi01Both(n, alpha, 0.0_dp, rp, wrp)
        CALL GaussJacobi01Both(n, beta, 0.0_dp, sp, wsp)
        CALL GaussLegendre01(n, u, wu)
        nPts = n * n * n
        ALLOCATE(xi(0:3, nPts), weights(nPts))
        idx = 0
        DO ir = 1, n
          DO is = 1, n
            DO it = 1, n
              idx = idx + 1
              rv = rp(ir); sv = sp(is); uv = u(it)
              xi(:, idx) = 0.0_dp
              xi(i, idx) = 1.0_dp - rv
              xi(j, idx) = rv * (1.0_dp - sv)
              xi(k, idx) = rv * sv * uv
              xi(l, idx) = rv * sv * (1.0_dp - uv)
              weights(idx) = wrp(ir) * wsp(is) * wu(it) * &
                  rv**(2.0_dp - alpha) * sv**(1.0_dp - beta)
            END DO
          END DO
        END DO
        RETURN
      END IF
      ! Disjoint vertex-edge.
      a1 = xB; a2 = yB
      cc = -1
      DO k = 0, 3
        IF (k /= i .AND. k /= a1 .AND. k /= a2) cc = k
      END DO
      V = 0.0_dp
      V(:, 0) = e(:, i)
      V(:, 1) = 0.5_dp * (e(:, i) + e(:, a1))
      V(:, 2) = 0.5_dp * (e(:, i) + e(:, a2))
      V(:, 3) = 0.5_dp * (e(:, i) + e(:, cc))
      CALL SB_SubTetVertexRule(V, pA, n, xi1, w1, n1)
      alpha = SB_FracExp(pB + 1.0_dp)
      CALL GaussJacobi01Both(n, alpha, 0.0_dp, rp, wrp)
      CALL GaussLegendre01(n, z, wz)
      CALL GaussLegendre01(n, tt, wt)
      n2 = n * n * n
      ALLOCATE(xi2(0:3, n2), w2(n2))
      idx = 0
      DO ir = 1, n
        DO is = 1, n
          DO it = 1, n
            idx = idx + 1
            uv = rp(ir); sv = z(is); tv = tt(it)
            rv = 0.5_dp * uv
            xi2(:, idx) = 0.0_dp
            xi2(i, idx) = rv * sv
            xi2(cc, idx) = rv * (1.0_dp - sv)
            xi2(a1, idx) = (1.0_dp - rv) * tv
            xi2(a2, idx) = (1.0_dp - rv) * (1.0_dp - tv)
            w2(idx) = wrp(ir) * wz(is) * wt(it) * &
                uv**(1.0_dp - alpha) * (1.0_dp - rv) / 4.0_dp
          END DO
        END DO
      END DO
      CALL GaussLegendre01(n, u, wu)
      CALL GaussLegendre01(n, z, wz)
      CALL GaussLegendre01(n, tt, wt)
      n3 = n * n * n
      ALLOCATE(xi3(0:3, n3), w3(n3))
      idx = 0
      DO ir = 1, n
        DO is = 1, n
          DO it = 1, n
            idx = idx + 1
            rv = 0.5_dp + 0.5_dp * u(ir)
            xv = 0.5_dp * z(is)
            tv = tt(it)
            xi3(:, idx) = 0.0_dp
            xi3(i, idx) = xv
            xi3(cc, idx) = rv - xv
            xi3(a1, idx) = (1.0_dp - rv) * tv
            xi3(a2, idx) = (1.0_dp - rv) * (1.0_dp - tv)
            w3(idx) = 0.25_dp * wu(ir) * wz(is) * wt(it) * &
                (1.0_dp - rv)
          END DO
        END DO
      END DO
      nPts = n1 + n2 + n3
      ALLOCATE(xi(0:3, nPts), weights(nPts))
      xi(:, 1:n1) = xi1; weights(1:n1) = w1
      xi(:, n1 + 1:n1 + n2) = xi2; weights(n1 + 1:n1 + n2) = w2
      xi(:, n1 + n2 + 1:nPts) = xi3
      weights(n1 + n2 + 1:nPts) = w3
      DEALLOCATE(xi1, w1, xi2, w2, xi3, w3)
      RETURN
    END IF

    ! Edge-edge pairs.
    common = -1
    DO i = 0, 3
      IF ((i == xA .OR. i == yA) .AND. (i == xB .OR. i == yB)) common = i
    END DO
    IF (common < 0) THEN
      ! Opposite edges.
      a1 = xA; a2 = yA; c1 = xB; c2 = yB
      ! c1, c2 kept below as edge B endpoints
      alpha = SB_FracExp(pA + 1.0_dp)
      beta = SB_FracExp(pB + 1.0_dp)
      CALL GaussJacobi01Both(n, alpha, beta, rp, wrp)
      CALL GaussLegendre01(n, z, wz)
      CALL GaussLegendre01(n, tt, wt)
      nPts = n * n * n
      ALLOCATE(xi(0:3, nPts), weights(nPts))
      idx = 0
      DO ir = 1, n
        DO is = 1, n
          DO it = 1, n
            idx = idx + 1
            rv = rp(ir); sv = z(is); tv = tt(it)
            xi(:, idx) = 0.0_dp
            xi(c1, idx) = rv * sv
            xi(c2, idx) = rv * (1.0_dp - sv)
            xi(a1, idx) = (1.0_dp - rv) * tv
            xi(a2, idx) = (1.0_dp - rv) * (1.0_dp - tv)
            weights(idx) = wrp(ir) * wz(is) * wt(it) * &
                rv**(1.0_dp - alpha) * (1.0_dp - rv)**(1.0_dp - beta)
          END DO
        END DO
      END DO
      RETURN
    END IF

    ! Adjacent edges sharing vertex common.
    i = common
    j = xA
    IF (j == i) j = yA
    k = xB
    IF (k == i) k = yB
    l = -1
    DO cc = 0, 3
      IF (cc /= i .AND. cc /= j .AND. cc /= k) l = cc
    END DO
    V(:, 0) = e(:, i)
    V(:, 1) = e(:, j)
    V(:, 2) = 0.5_dp * (e(:, j) + e(:, k))
    V(:, 3) = e(:, l)
    CALL SB_AdjacentSubTetRule(V, pA, pA + pB, n, xi1, w1, n1)
    V(:, 1) = e(:, k)
    CALL SB_AdjacentSubTetRule(V, pB, pA + pB, n, xi2, w2, n2)
    nPts = n1 + n2
    ALLOCATE(xi(0:3, nPts), weights(nPts))
    xi(:, 1:n1) = xi1; weights(1:n1) = w1
    xi(:, n1 + 1:nPts) = xi2; weights(n1 + 1:nPts) = w2
    DEALLOCATE(xi1, w1, xi2, w2)
  END SUBROUTINE SB_ClassPairRule


!------------------------------------------------------------------------------
!> Number of points produced by SB_FaceClassPairRule for one face class pair.
!------------------------------------------------------------------------------
  INTEGER FUNCTION SB_FaceClassPairPointCount(ftypeA, aA, bA, ftypeB, aB, bB, &
      n) RESULT(nPts)
    INTEGER, INTENT(IN) :: ftypeA, aA, bA, ftypeB, aB, bB, n
    INTEGER :: tA, xA, yA, tB, xB, yB, tmp

    tA = ftypeA; xA = aA; yA = bA
    tB = ftypeB; xB = aB; yB = bB
    IF (tA == SB_CLASS_EDGE .AND. xA > yA) THEN
      tmp = xA; xA = yA; yA = tmp
    END IF
    IF (tB == SB_CLASS_EDGE .AND. xB > yB) THEN
      tmp = xB; xB = yB; yB = tmp
    END IF
    IF (tA == SB_CLASS_POLY) THEN
      tA = tB; xA = xB; yA = yB
      tB = SB_CLASS_POLY; xB = 0; yB = 0
    END IF
    IF (tA == SB_CLASS_VERTEX .AND. tB == SB_CLASS_VERTEX .AND. xA /= xB) THEN
      nPts = 2 * n * n
    ELSE
      nPts = n * n
    END IF
  END FUNCTION SB_FaceClassPairPointCount

!------------------------------------------------------------------------------
!> Polynomial rule on the face reference triangle: lam(0:2) sum to one and
!> weights integrate over the reference triangle (total area 1/2).
!------------------------------------------------------------------------------
  SUBROUTINE SB_FaceTriPolyRule(n, lam, weights, nPts)
    INTEGER, INTENT(IN) :: n
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: lam(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts
    REAL(dp), ALLOCATABLE :: r(:), wr(:), s(:), ws(:)
    INTEGER :: ir, is, idx

    nPts = n * n
    ALLOCATE(lam(0:2, nPts), weights(nPts), r(n), wr(n), s(n), ws(n))
    CALL GaussLegendre01(n, r, wr)
    CALL GaussLegendre01(n, s, ws)
    idx = 0
    DO ir = 1, n
      DO is = 1, n
        idx = idx + 1
        lam(0, idx) = 1.0_dp - r(ir)
        lam(1, idx) = r(ir) * s(is)
        lam(2, idx) = r(ir) * (1.0_dp - s(is))
        weights(idx) = wr(ir) * ws(is) * r(ir)
      END DO
    END DO
    DEALLOCATE(r, wr, s, ws)
  END SUBROUTINE SB_FaceTriPolyRule

!------------------------------------------------------------------------------
!> Single face vertex feature at local vertex v with radial power pwr.
!------------------------------------------------------------------------------
  SUBROUTINE SB_FaceSingleVertexRule(v, pwr, n, lam, weights, nPts)
    INTEGER, INTENT(IN) :: v, n
    REAL(dp), INTENT(IN) :: pwr
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: lam(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts
    REAL(dp), ALLOCATABLE :: r(:), wr(:), s(:), ws(:)
    REAL(dp) :: alpha, rv, sv
    INTEGER :: ir, is, idx, q, rest(2)

    nPts = n * n
    ALLOCATE(lam(0:2, nPts), weights(nPts), r(n), wr(n), s(n), ws(n))
    alpha = SB_FracExp(pwr + 1.0_dp)
    CALL GaussJacobi01Both(n, alpha, 0.0_dp, r, wr)
    CALL GaussLegendre01(n, s, ws)
    idx = 0
    DO q = 0, 2
      IF (q /= v) THEN
        idx = idx + 1
        rest(idx) = q
      END IF
    END DO
    idx = 0
    DO ir = 1, n
      DO is = 1, n
        idx = idx + 1
        rv = r(ir); sv = s(is)
        lam(:, idx) = 0.0_dp
        lam(v, idx) = 1.0_dp - rv
        lam(rest(1), idx) = rv * sv
        lam(rest(2), idx) = rv * (1.0_dp - sv)
        weights(idx) = wr(ir) * ws(is) * rv**(1.0_dp - alpha)
      END DO
    END DO
    DEALLOCATE(r, wr, s, ws)
  END SUBROUTINE SB_FaceSingleVertexRule

!------------------------------------------------------------------------------
!> Single face edge feature on the edge between local vertices a and b,
!> with distance-to-edge power pwr.
!------------------------------------------------------------------------------
  SUBROUTINE SB_FaceSingleEdgeRule(a, b, pwr, n, lam, weights, nPts)
    INTEGER, INTENT(IN) :: a, b, n
    REAL(dp), INTENT(IN) :: pwr
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: lam(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts
    REAL(dp), ALLOCATABLE :: t(:), wt(:), u(:), wu(:)
    REAL(dp) :: alpha, tv, uv
    INTEGER :: k, it, iu, idx

    nPts = n * n
    ALLOCATE(lam(0:2, nPts), weights(nPts), t(n), wt(n), u(n), wu(n))
    k = 3 - a - b
    alpha = SB_FracExp(pwr)
    CALL GaussJacobi01Both(n, alpha, 0.0_dp, t, wt)
    CALL GaussLegendre01(n, u, wu)
    idx = 0
    DO it = 1, n
      DO iu = 1, n
        idx = idx + 1
        tv = t(it); uv = u(iu)
        lam(:, idx) = 0.0_dp
        lam(k, idx) = tv
        lam(a, idx) = (1.0_dp - tv) * uv
        lam(b, idx) = (1.0_dp - tv) * (1.0_dp - uv)
        weights(idx) = wt(it) * wu(iu) * tv**(-alpha) * (1.0_dp - tv)
      END DO
    END DO
    DEALLOCATE(t, wt, u, wu)
  END SUBROUTINE SB_FaceSingleEdgeRule

!------------------------------------------------------------------------------
!> Build the quadrature rule for one pair of feature classes on a triangular
!> face. Classes are the polynomial class, vertex classes and edge classes as
!> in the tetrahedral SR_ClassPairRule; pwr values follow the tetrahedral
!> convention (singular exponent minus two).
!------------------------------------------------------------------------------
  SUBROUTINE SB_FaceClassPairRule(ftypeA, aA, bA, pwrA, ftypeB, aB, bB, pwrB, &
      n, lam, weights, nPts)
    INTEGER, INTENT(IN) :: ftypeA, aA, bA, ftypeB, aB, bB, n
    REAL(dp), INTENT(IN) :: pwrA, pwrB
    REAL(dp), ALLOCATABLE, INTENT(OUT) :: lam(:,:), weights(:)
    INTEGER, INTENT(OUT) :: nPts

    INTEGER :: tA, xA, yA, tB, xB, yB, tmp, i, j, k, other, shared, o1, o2
    REAL(dp) :: pA, pB, alpha, beta, gamma, alphaR, rv, sv, uv, tv
    REAL(dp), ALLOCATABLE :: lam1(:,:), w1(:), lam2(:,:), w2(:)
    REAL(dp), ALLOCATABLE :: r(:), wr(:), s(:), ws(:)
    INTEGER :: n1, n2, nr, idx, ir, is

    tA = ftypeA; xA = aA; yA = bA; pA = pwrA
    tB = ftypeB; xB = aB; yB = bB; pB = pwrB
    IF (tA == SB_CLASS_EDGE .AND. xA > yA) THEN
      tmp = xA; xA = yA; yA = tmp
    END IF
    IF (tB == SB_CLASS_EDGE .AND. xB > yB) THEN
      tmp = xB; xB = yB; yB = tmp
    END IF
    IF (tA == SB_CLASS_POLY) THEN
      tA = tB; xA = xB; yA = yB; pA = pB
      tB = SB_CLASS_POLY; xB = 0; yB = 0; pB = 0.0_dp
    END IF

    IF (tA == SB_CLASS_POLY) THEN
      CALL SB_FaceTriPolyRule(n, lam, weights, nPts)
      RETURN
    END IF

    IF (tB == SB_CLASS_POLY) THEN
      IF (tA == SB_CLASS_VERTEX) THEN
        CALL SB_FaceSingleVertexRule(xA, pA, n, lam, weights, nPts)
      ELSE
        CALL SB_FaceSingleEdgeRule(xA, yA, pA, n, lam, weights, nPts)
      END IF
      RETURN
    END IF

    IF (tA == tB .AND. xA == xB .AND. yA == yB) THEN
      IF (tA == SB_CLASS_VERTEX) THEN
        CALL SB_FaceSingleVertexRule(xA, pA + pB, n, lam, weights, nPts)
      ELSE
        CALL SB_FaceSingleEdgeRule(xA, yA, pA + pB, n, lam, weights, nPts)
      END IF
      RETURN
    END IF

    IF (tA == SB_CLASS_VERTEX .AND. tB == SB_CLASS_VERTEX) THEN
      ! Two distinct face vertices: split along the median of their edge and
      ! apply a single-vertex rule on each half (the other vertex factor is
      ! smooth there).
      nPts = 2 * n * n
      ALLOCATE(lam(0:2, nPts), weights(nPts))
      DO i = 1, 2
        IF (i == 1) THEN
          k = xA; other = xB; alpha = pA
        ELSE
          k = xB; other = xA; alpha = pB
        END IF
        j = 3 - k - other
        CALL SB_FaceSingleVertexRule(0, alpha, n, lam1, w1, n1)
        idx = (i - 1) * n1
        DO nr = 1, n1
          lam(:, idx + nr) = 0.0_dp
          lam(k, idx + nr) = lam1(0, nr) + 0.5_dp * lam1(1, nr)
          lam(other, idx + nr) = 0.5_dp * lam1(1, nr)
          lam(j, idx + nr) = lam1(2, nr)
          weights(idx + nr) = 0.5_dp * w1(nr)
        END DO
        DEALLOCATE(lam1, w1)
      END DO
      RETURN
    END IF

    ! Put vertex first for the mixed vertex-edge cases.
    IF (tA == SB_CLASS_EDGE .AND. tB == SB_CLASS_VERTEX) THEN
      i = tA; tA = tB; tB = i
      i = xA; xA = xB; xB = i
      i = yA; yA = yB; yB = i
      tmp = pA; pA = pB; pB = tmp
    END IF

    IF (tA == SB_CLASS_VERTEX .AND. tB == SB_CLASS_EDGE) THEN
      nPts = n * n
      ALLOCATE(lam(0:2, nPts), weights(nPts), r(n), wr(n), s(n), ws(n))
      IF (xA == xB .OR. xA == yB) THEN
        ! Incident vertex-edge.
        other = xB
        IF (other == xA) other = yB
        k = 3 - xA - other
        alphaR = SB_FracExp(pA + pB + 1.0_dp)
        gamma = SB_FracExp(pB)
        CALL GaussJacobi01Both(n, alphaR, 0.0_dp, r, wr)
        CALL GaussJacobi01Both(n, gamma, 0.0_dp, s, ws)
        idx = 0
        DO ir = 1, n
          DO is = 1, n
            idx = idx + 1
            rv = r(ir); sv = s(is)
            lam(:, idx) = 0.0_dp
            lam(xA, idx) = 1.0_dp - rv
            lam(other, idx) = rv * (1.0_dp - sv)
            lam(k, idx) = rv * sv
            weights(idx) = wr(ir) * ws(is) * rv**(1.0_dp - alphaR) * &
                sv**(-gamma)
          END DO
        END DO
      ELSE
        ! Non-incident vertex-edge: the vertex is opposite the edge.
        k = 3 - xB - yB
        IF (k /= xA) CALL SB_Error('face vertex-edge class mismatch')
        alpha = SB_FracExp(pA + 1.0_dp)
        beta = SB_FracExp(pB)
        CALL GaussJacobi01Both(n, alpha, beta, r, wr)
        CALL GaussLegendre01(n, s, ws)
        idx = 0
        DO ir = 1, n
          DO is = 1, n
            idx = idx + 1
            rv = r(ir); sv = s(is)
            lam(:, idx) = 0.0_dp
            lam(xA, idx) = 1.0_dp - rv
            lam(xB, idx) = rv * sv
            lam(yB, idx) = rv * (1.0_dp - sv)
            weights(idx) = wr(ir) * ws(is) * rv**(1.0_dp - alpha) * &
                (1.0_dp - rv)**(-beta)
          END DO
        END DO
      END IF
      DEALLOCATE(r, wr, s, ws)
      RETURN
    END IF

    ! Edge-edge pair.
    shared = -1
    DO i = 0, 2
      IF ((i == xA .OR. i == yA) .AND. (i == xB .OR. i == yB)) shared = i
    END DO
    IF (shared < 0) CALL SB_Error('face edge pair must share a vertex')
    o1 = xA
    IF (o1 == shared) o1 = yA
    o2 = xB
    IF (o2 == shared) o2 = yB
    nPts = n * n
    ALLOCATE(lam(0:2, nPts), weights(nPts), r(n), wr(n), s(n), ws(n))
    alpha = SB_FracExp(pA)
    beta = SB_FracExp(pB + 1.0_dp)
    gamma = SB_FracExp(pB)
    CALL GaussJacobi01Both(n, alpha, beta, r, wr)
    CALL GaussJacobi01Both(n, gamma, 0.0_dp, s, ws)
    idx = 0
    DO ir = 1, n
      DO is = 1, n
        idx = idx + 1
        rv = r(ir); sv = s(is)
        lam(:, idx) = 0.0_dp
        lam(o2, idx) = rv
        lam(o1, idx) = (1.0_dp - rv) * sv
        lam(shared, idx) = (1.0_dp - rv) * (1.0_dp - sv)
        weights(idx) = wr(ir) * ws(is) * rv**(-alpha) * &
            (1.0_dp - rv)**(1.0_dp - beta) * sv**(-gamma)
      END DO
    END DO
    DEALLOCATE(r, wr, s, ws)
  END SUBROUTINE SB_FaceClassPairRule


!------------------------------------------------------------------------------
!> Feature class bit of a singular descriptor.
!------------------------------------------------------------------------------
  PURE INTEGER(int64) FUNCTION SB_DescriptorFeatureBit(desc)
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc
    SELECT CASE (desc%family)
    CASE (SB_NODE_GRAD, SB_NODE_ROT)
      SB_DescriptorFeatureBit = SB_VertexClassBit(desc%i)
    CASE (SB_EDGE_GRAD, SB_EDGE_ROT)
      SB_DescriptorFeatureBit = SB_EdgeClassBit(desc%i, desc%j)
    CASE DEFAULT
      SB_DescriptorFeatureBit = 0_int64
    END SELECT
  END FUNCTION SB_DescriptorFeatureBit

!------------------------------------------------------------------------------
!> Split a descriptor into polynomial and singular components. The singular
!> component includes the fractional base power.
!------------------------------------------------------------------------------
  PURE SUBROUTINE EvalDescSplit(desc, xi, gxi, pval, pcurl, sval, scur)
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc
    REAL(dp), INTENT(IN) :: xi(0:3), gxi(0:3, 3)
    REAL(dp), INTENT(OUT) :: pval(3), pcurl(3), sval(3), scur(3)
    REAL(dp) :: nu, aa, da(0:3), base, rpow
    REAL(dp) :: grada(3)
    REAL(dp) :: W(3), cW(3), gradAC(3), gradC(3), gradD(3), grad_r(3)
    REAL(dp) :: wtmp(3), wp(3), ws(3), tmp(3)
    INTEGER :: i, j, k, l, nodes(4), q, r
    LOGICAL :: shifted(4)

    IF (desc%nu > 0.0_dp) THEN
      nu = desc%nu
    ELSE
      nu = SB_Nu
    END IF
    i = desc%i; j = desc%j; k = desc%k; l = desc%l
    nodes = [i, j, k, l]
    pval = 0.0_dp; pcurl = 0.0_dp; sval = 0.0_dp; scur = 0.0_dp

    SELECT CASE (desc%family)
    CASE (SB_NODE_GRAD)
      shifted = [.TRUE., .TRUE., .FALSE., .FALSE.]
      CALL EvalPolyProduct(xi, nodes, [desc%a, desc%b, desc%c, desc%d], &
          shifted, desc%m, aa, da)
      DO r = 1, 3
        grada(r) = SUM(da(0:3) * gxi(0:3, r))
      END DO
      base = MAX(1.0_dp - xi(i), 0.0_dp)
      DO r = 1, 3
        pval(r) = grada(r) * xi(j) + aa * gxi(j, r)
        ws(r) = -base * xi(j) * grada(r) + aa * &
            (xi(j) * (nu - 1.0_dp) * gxi(i, r) - base * gxi(j, r))
      END DO
      IF (base > 0.0_dp) THEN
        rpow = base**(nu - 2.0_dp)
        sval = rpow * ws
      ELSE
        sval = 0.0_dp
      END IF

    CASE (SB_NODE_ROT)
      shifted = [.TRUE., .TRUE., .TRUE., .FALSE.]
      CALL EvalPolyProduct(xi, nodes, [desc%a, desc%b, desc%c, desc%d], &
          shifted, desc%m, aa, da)
      DO r = 1, 3
        grada(r) = SUM(da(0:3) * gxi(0:3, r))
      END DO
      base = MAX(1.0_dp - xi(i), 0.0_dp)
      DO r = 1, 3
        W(r) = xi(k) * gxi(j, r) - xi(j) * gxi(k, r)
      END DO
      cW = 2.0_dp * CrossProd(gxi(k, :), gxi(j, :))
      pval = -aa * W
      DO r = 1, 3
        pcurl(r) = -aa * cW(r) - CrossComp(grada, W, r)
        ws(r) = aa * base * base * W(r)
        wtmp(r) = base * base * grada(r) - &
            aa * nu * base * gxi(i, r)
      END DO
      DO r = 1, 3
        tmp(r) = CrossComp(wtmp, W, r)
        wp(r) = aa * base * base * cW(r) + tmp(r)
      END DO
      IF (base > 0.0_dp) THEN
        rpow = base**(nu - 2.0_dp)
        sval = rpow * ws
        scur = rpow * wp
      ELSE
        sval = 0.0_dp
        scur = 0.0_dp
      END IF

    CASE (SB_EDGE_GRAD)
      shifted = [.TRUE., .TRUE., .TRUE., .FALSE.]
      CALL EvalPolyProduct(xi, nodes, [desc%a, desc%b, desc%c, desc%d], &
          shifted, desc%m, aa, da)
      DO r = 1, 3
        grada(r) = SUM(da(0:3) * gxi(0:3, r))
      END DO
      DO r = 1, 3
        gradC(r) = xi(j) * xi(k) * gxi(i, r) + &
            xi(i) * xi(k) * gxi(j, r) + xi(i) * xi(j) * gxi(k, r)
        gradAC(r) = (xi(i) * xi(j) * xi(k)) * grada(r) + aa * gradC(r)
      END DO
      base = MAX(1.0_dp - xi(i) - xi(j), 0.0_dp)
      pval = gradAC
      DO r = 1, 3
        ws(r) = -base * gradAC(r) + aa * xi(i) * xi(j) * xi(k) * &
            (nu - 1.0_dp) * (gxi(i, r) + gxi(j, r))
      END DO
      IF (base > 0.0_dp) THEN
        rpow = base**(nu - 2.0_dp)
        sval = rpow * ws
      ELSE
        sval = 0.0_dp
      END IF

    CASE (SB_EDGE_ROT)
      shifted = [.TRUE., .TRUE., .TRUE., .TRUE.]
      CALL EvalPolyProduct(xi, nodes, [desc%a, desc%b, desc%c, desc%d], &
          shifted, desc%m, aa, da)
      DO r = 1, 3
        grada(r) = SUM(da(0:3) * gxi(0:3, r))
        gradD(r) = xi(j) * gxi(i, r) + xi(i) * gxi(j, r)
        grad_r(r) = -(gxi(i, r) + gxi(j, r))
        W(r) = xi(l) * gxi(k, r) - xi(k) * gxi(l, r)
      END DO
      cW = 2.0_dp * CrossProd(gxi(l, :), gxi(k, :))
      base = MAX(1.0_dp - xi(i) - xi(j), 0.0_dp)
      DO r = 1, 3
        pval(r) = -aa * xi(i) * xi(j) * W(r)
        ws(r) = aa * xi(i) * xi(j) * base * base * W(r)
        wtmp(r) = xi(i) * xi(j) * grada(r) + aa * gradD(r)
      END DO
      DO r = 1, 3
        pcurl(r) = -aa * xi(i) * xi(j) * cW(r) - CrossComp(wtmp, W, r)
      END DO
      DO r = 1, 3
        wtmp(r) = xi(i) * xi(j) * base * base * grada(r) + aa * &
            (base * base * gradD(r) + xi(i) * xi(j) * nu * base * grad_r(r))
      END DO
      DO r = 1, 3
        tmp(r) = CrossComp(wtmp, W, r)
        scur(r) = aa * xi(i) * xi(j) * base * base * cW(r) + tmp(r)
      END DO
      IF (base > 0.0_dp) THEN
        rpow = base**(nu - 2.0_dp)
        sval = rpow * ws
        scur = rpow * scur
      ELSE
        sval = 0.0_dp
        scur = 0.0_dp
      END IF

    CASE DEFAULT
      pval = 0.0_dp; pcurl = 0.0_dp; sval = 0.0_dp; scur = 0.0_dp
    END SELECT
  END SUBROUTINE EvalDescSplit

!> One component of the cross product a x b.
  PURE REAL(dp) FUNCTION CrossComp(a, b, r)
    REAL(dp), INTENT(IN) :: a(3), b(3)
    INTEGER, INTENT(IN) :: r
    SELECT CASE (r)
    CASE (1)
      CrossComp = a(2) * b(3) - a(3) * b(2)
    CASE (2)
      CrossComp = a(3) * b(1) - a(1) * b(3)
    CASE DEFAULT
      CrossComp = a(1) * b(2) - a(2) * b(1)
    END SELECT
  END FUNCTION CrossComp

!------------------------------------------------------------------------------
!> Evaluate singular basis restricted to a class bit mask.
!------------------------------------------------------------------------------
  SUBROUTINE SB_EvaluateSingularBasisMasked(desc, nDesc, nu, xi, gxi, &
      mask, vals, curls)
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc(:)
    INTEGER, INTENT(IN) :: nDesc
    REAL(dp), INTENT(IN) :: nu, xi(0:3), gxi(0:3, 3)
    INTEGER(int64), INTENT(IN) :: mask
    REAL(dp), INTENT(OUT) :: vals(3, nDesc), curls(3, nDesc)
    TYPE(SingularDescriptor_t) :: d
    REAL(dp) :: pv(3), pc(3), sv(3), sc(3)
    INTEGER :: q
    INTEGER(int64) :: bit
    DO q = 1, nDesc
      d = desc(q)
      IF (d%nu <= 0.0_dp) d%nu = nu
      CALL EvalDescSplit(d, xi, gxi, pv, pc, sv, sc)
      vals(:, q) = 0.0_dp
      curls(:, q) = 0.0_dp
      IF (IAND(mask, SB_PolyClassBit()) /= 0_int64) THEN
        vals(:, q) = vals(:, q) + pv
        curls(:, q) = curls(:, q) + pc
      END IF
      bit = SB_DescriptorFeatureBit(d)
      IF (bit /= 0_int64) THEN
        IF (IAND(mask, bit) /= 0_int64) THEN
          vals(:, q) = vals(:, q) + sv
          curls(:, q) = curls(:, q) + sc
        END IF
      END IF
    END DO
  END SUBROUTINE SB_EvaluateSingularBasisMasked

!------------------------------------------------------------------------------
!> Evaluate singular Phi gradients restricted to a class bit mask. The optional
!> vals returns the scalar potential values filtered by the same mask.
!------------------------------------------------------------------------------
  SUBROUTINE SB_EvaluatePhiBasisMasked(desc, nDesc, nu, xi, gxi, mask, grads, vals)
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc(:)
    INTEGER, INTENT(IN) :: nDesc
    REAL(dp), INTENT(IN) :: nu, xi(0:3), gxi(0:3, 3)
    INTEGER(int64), INTENT(IN) :: mask
    REAL(dp), INTENT(OUT) :: grads(3, nDesc)
    REAL(dp), INTENT(OUT), OPTIONAL :: vals(nDesc)
    TYPE(SingularDescriptor_t) :: d
    REAL(dp) :: pv, pgrad(3), sv, sgrad(3), vv
    INTEGER :: q
    INTEGER(int64) :: bit
    DO q = 1, nDesc
      d = desc(q)
      IF (d%nu <= 0.0_dp) d%nu = nu
      CALL EvalPhiSplit(d, nu, xi, gxi, pv, pgrad, sv, sgrad)
      grads(:, q) = 0.0_dp
      vv = 0.0_dp
      IF (IAND(mask, SB_PolyClassBit()) /= 0_int64) THEN
        grads(:, q) = grads(:, q) + pgrad
        vv = vv + pv
      END IF
      bit = SB_DescriptorFeatureBit(d)
      IF (bit /= 0_int64) THEN
        IF (IAND(mask, bit) /= 0_int64) THEN
          grads(:, q) = grads(:, q) + sgrad
          vv = vv + sv
        END IF
      END IF
      IF (PRESENT(vals)) vals(q) = vv
    END DO
  END SUBROUTINE SB_EvaluatePhiBasisMasked

!------------------------------------------------------------------------------
!> List singular feature classes of an element in Elmer local vertex order.
!------------------------------------------------------------------------------
  SUBROUTINE SB_ElementFeatureClasses(globalIds, nFeat, fType, fA, fB, fNu)
    INTEGER, INTENT(IN) :: globalIds(0:3)
    INTEGER, INTENT(OUT) :: nFeat, fType(10), fA(10), fB(10)
    REAL(dp), INTENT(OUT) :: fNu(10)
    INTEGER :: q, u, v
    nFeat = 0
    DO q = 0, 3
      IF (SB_HasVertex(globalIds(q))) THEN
        nFeat = nFeat + 1
        fType(nFeat) = SB_CLASS_VERTEX
        fA(nFeat) = q
        fB(nFeat) = -1
        fNu(nFeat) = SB_VertexExponent(globalIds(q))
      END IF
    END DO
    DO q = 0, 5
      u = EDGE_ENDS(1, q + 1)
      v = EDGE_ENDS(2, q + 1)
      IF (SB_HasEdge(globalIds(u), globalIds(v))) THEN
        nFeat = nFeat + 1
        fType(nFeat) = SB_CLASS_EDGE
        fA(nFeat) = MIN(u, v)
        fB(nFeat) = MAX(u, v)
        fNu(nFeat) = SB_EdgeExponent(globalIds(u), globalIds(v))
      END IF
    END DO
  END SUBROUTINE SB_ElementFeatureClasses

END MODULE SingularEdgeBasis

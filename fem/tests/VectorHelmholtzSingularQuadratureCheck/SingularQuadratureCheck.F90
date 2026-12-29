!------------------------------------------------------------------------------
!> Register the unit test solver variable.
!------------------------------------------------------------------------------
SUBROUTINE SingularQuadratureCheck_Init( Model, Solver, dt, Transient )
!------------------------------------------------------------------------------
  USE DefUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  IF ( .NOT. ListCheckPresent( Solver % Values,'Variable') ) THEN
    CALL ListAddString( Solver % Values,'Variable', &
        '-nooutput -global singular_quadrature_check_var' )
  END IF
  CALL ListAddNewLogical( Solver % Values,'No Matrix',.TRUE. )
!------------------------------------------------------------------------------
END SUBROUTINE SingularQuadratureCheck_Init


!------------------------------------------------------------------------------
!> Check the exact feature-class volume quadrature against high-precision
!> singular integrals, Meixner scaling and independent analytic moments, and
!> check face-edge, volume-edge and node orthogonalization blocks and the
!> application of the transfer matrices.
!------------------------------------------------------------------------------
SUBROUTINE SingularQuadratureCheck( Model, Solver, dt, Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  USE, INTRINSIC :: iso_fortran_env, ONLY : int64
  USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_finite
  USE SingularEdgeBasis
  USE SingularQuadrature, ONLY : GetFeatureTetraQuadrature, &
      GetSingularFaceQuadrature, GetFeatureFaceQuadrature, &
      RegisterSingularQuadratureCleanup
  USE Integration, ONLY : GaussIntegrationPoints_t

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  REAL(KIND=dp) :: maxErr
  REAL(KIND=dp) :: gxiStd(0:3,3), gxiPiola(0:3,3)
  CHARACTER(LEN=256) :: msg

  gxiStd = 0.0_dp
  gxiStd(0,1) = 1.0_dp
  gxiStd(1,2) = 1.0_dp
  gxiStd(2,3) = 1.0_dp
  gxiStd(3,1:3) = -1.0_dp

  gxiPiola = 0.0_dp
  gxiPiola(0,1) = -0.5_dp
  gxiPiola(0,2) = -SQRT(3.0_dp) / 6.0_dp
  gxiPiola(0,3) = -SQRT(6.0_dp) / 12.0_dp
  gxiPiola(1,1) = 0.5_dp
  gxiPiola(1,2) = -SQRT(3.0_dp) / 6.0_dp
  gxiPiola(1,3) = -SQRT(6.0_dp) / 12.0_dp
  gxiPiola(2,2) = SQRT(3.0_dp) / 3.0_dp
  gxiPiola(2,3) = -SQRT(6.0_dp) / 12.0_dp
  gxiPiola(3,3) = SQRT(6.0_dp) / 4.0_dp

  CALL RegisterSingularQuadratureCleanup()

  maxErr = 0.0_dp
  CALL ReportError('Vertex integral', CheckVertexIntegral(gxiStd))
  CALL ReportError('Edge integral', CheckEdgeIntegral(gxiStd))
  CALL ReportError('Jacobi moments', CheckJacobiMoments())
  CALL ReportError('Polynomial quadrature', CheckPolyQuadrature())
  CALL ReportError('Opposite edges', CheckOppositeEdgeMoment(0.55_dp, 0.80_dp, 12))
  ! Equal exponents and odd order put a Jacobi node exactly at the midpoint.
  CALL ReportError('Opposite edges, odd order', CheckOppositeEdgeMoment(0.5_dp, 0.5_dp, 5))
  CALL ReportError('Meixner scaling', CheckMeixnerScaling(gxiStd))
  CALL ReportError('Face orthogonality', CheckFaceEdgeOrthogonalization(gxiPiola))
  CALL ReportError('Volume orthogonality', CheckVolumeEdgeOrthogonalization(gxiPiola))
  CALL ReportError('Face cutoff and cache eviction', CheckBoundaryFaceRule())
  CALL ReportError('Face class pairs', CheckFaceClassRules())
  CALL ReportError('Endpoint grading', CheckFaceTraceEndpointGrading())
  CALL ReportError('Half-exponent limit', CheckFaceNuHalfLimit(gxiPiola))
  CALL ReportError('Volume class pairs', CheckClassPairBranches())
  CALL ReportError('Manufactured modes', CheckManufacturedSingularModes(gxiStd))
  CALL ReportError('Solver reset', CheckLifecycleReset())
  CALL ReportError('Duplicate features', CheckDuplicateFeatures())

  IF ( ASSOCIATED(Solver % Variable) ) THEN
    Solver % Variable % Norm = maxErr
    IF ( SIZE(Solver % Variable % Values) > 0 ) &
        Solver % Variable % Values(1) = maxErr
  END IF

  CALL SB_ClearFeatures()

CONTAINS

  !> For alpha + beta = -1 the first Jacobi recurrence coefficient has a removable singularity.
  FUNCTION CheckJacobiMoments() RESULT(err)
    REAL(dp) :: x(5), w(5), exact, err
    INTEGER :: k

    CALL GaussJacobi01Both(5, -0.75_dp, -0.25_dp, x, w)
    exact = ACOS(-1.0_dp) * SQRT(2.0_dp)
    err = 0.0_dp
    DO k = 0, 9
      IF (.NOT. ieee_is_finite(SUM(w*x**k))) CALL Fatal('SingularQuadratureCheck', 'Nonfinite Jacobi moment')
      err = MAX(err, ABS(SUM(w*x**k) - exact))
      exact = exact * (k + 0.25_dp) / (k + 1.0_dp)
    END DO
  END FUNCTION CheckJacobiMoments

  !> A nonfinite result can disappear in a MAX reduction.
  SUBROUTINE ReportError(label, err)
    CHARACTER(LEN=*), INTENT(IN) :: label
    REAL(dp), INTENT(IN) :: err

    IF (.NOT. ieee_is_finite(err)) CALL Fatal('SingularQuadratureCheck', label//' returned a nonfinite error')
    WRITE(msg,'(A,ES14.6)') label, err
    CALL Info('SingularQuadratureCheck', msg, Level=4)
    maxErr = MAX(maxErr, err)
  END SUBROUTINE ReportError

  ! Exact reference: 19/96, high precision mpmath evaluation of the squared
  ! singular part of descriptor (node_grad,3,0,1,2,1,1,0,0,2), nu=1/2.
  REAL(KIND=dp) FUNCTION CheckVertexIntegral(gxi)
    REAL(KIND=dp), INTENT(IN) :: gxi(0:3,3)
    INTEGER :: gids(0:3), vertIds(1), edgeA(1), edgeB(1)
    INTEGER :: ipt
    INTEGER(int64) :: featBit
    INTEGER(int64), POINTER :: PointMask(:)
    REAL(KIND=dp), POINTER :: PointForce(:)
    REAL(KIND=dp) :: xi(0:3), exact, total
    REAL(KIND=dp) :: vals(3,1), curls(3,1)
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(SingularDescriptor_t) :: desc(1)

    gids = [101, 102, 103, 104]
    vertIds(1) = 104
    edgeA(1) = 0; edgeB(1) = 0
    CALL SB_SetFeatures(1, 0.5_dp, 1, vertIds, 0, edgeA, edgeB)
    desc(1) = SingularDescriptor_t(SB_NODE_GRAD, 3, 0, 1, 2, 1, 1, 0, 0, 2)
    desc(1) % nu = 0.5_dp
    featBit = SB_VertexClassBit(3)

    CALL GetFeatureTetraQuadrature(gids, 12, .FALSE., IP, PointMask, PointForce)
    total = 0.0_dp
    DO ipt = 1, IP % n
      IF ( IAND(PointMask(ipt), featBit) == 0_int64 ) CYCLE
      xi(1) = IP % u(ipt)
      xi(2) = IP % v(ipt)
      xi(3) = IP % w(ipt)
      xi(0) = 1.0_dp - xi(1) - xi(2) - xi(3)
      CALL SB_EvaluateSingularBasisMasked(desc, 1, 0.5_dp, xi, gxi, &
          featBit, vals, curls)
      total = total + IP % s(ipt) * SUM(vals(:,1)**2)
    END DO
    exact = 19.0_dp / 96.0_dp
    CheckVertexIntegral = ABS(total - exact) / exact
  END FUNCTION CheckVertexIntegral

  ! Exact reference: 1/120, high precision mpmath evaluation of the squared
  ! singular part of descriptor (edge_grad,2,3,0,1,1,1,1,0,3), nu=1/2.
  REAL(KIND=dp) FUNCTION CheckEdgeIntegral(gxi)
    REAL(KIND=dp), INTENT(IN) :: gxi(0:3,3)
    INTEGER :: gids(0:3), vertIds(1), edgeA(1), edgeB(1)
    INTEGER :: ipt
    INTEGER(int64) :: featBit
    INTEGER(int64), POINTER :: PointMask(:)
    REAL(KIND=dp), POINTER :: PointForce(:)
    REAL(KIND=dp) :: xi(0:3), exact, total
    REAL(KIND=dp) :: vals(3,1), curls(3,1)
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(SingularDescriptor_t) :: desc(1)

    gids = [101, 102, 103, 104]
    vertIds(1) = 0
    edgeA(1) = 103; edgeB(1) = 104
    CALL SB_SetFeatures(1, 0.5_dp, 0, vertIds, 1, edgeA, edgeB)
    desc(1) = SingularDescriptor_t(SB_EDGE_GRAD, 2, 3, 0, 1, 1, 1, 1, 0, 3)
    desc(1) % nu = 0.5_dp
    featBit = SB_EdgeClassBit(2, 3)

    CALL GetFeatureTetraQuadrature(gids, 12, .FALSE., IP, PointMask, PointForce)
    total = 0.0_dp
    DO ipt = 1, IP % n
      IF ( IAND(PointMask(ipt), featBit) == 0_int64 ) CYCLE
      xi(1) = IP % u(ipt)
      xi(2) = IP % v(ipt)
      xi(3) = IP % w(ipt)
      xi(0) = 1.0_dp - xi(1) - xi(2) - xi(3)
      CALL SB_EvaluateSingularBasisMasked(desc, 1, 0.5_dp, xi, gxi, &
          featBit, vals, curls)
      total = total + IP % s(ipt) * SUM(vals(:,1)**2)
    END DO
    exact = 1.0_dp / 120.0_dp
    CheckEdgeIntegral = ABS(total - exact) / exact
  END FUNCTION CheckEdgeIntegral

  ! Exact polynomial moment on the reference tetrahedron:
  ! integral lambda0 lambda1^2 lambda2 lambda3 dV = 2! / 8!.
  REAL(KIND=dp) FUNCTION CheckPolyQuadrature()
    INTEGER :: vertIds(1), edgeA(1), edgeB(1), ipt, nPts, orderS
    REAL(KIND=dp), ALLOCATABLE :: xi(:,:), wt(:)
    REAL(KIND=dp) :: x0, x1, x2, x3, total, exact, err

    vertIds(1) = 0
    edgeA(1) = 0; edgeB(1) = 0
    exact = 2.0_dp / 40320.0_dp
    err = 0.0_dp
    DO orderS = 1, 3
      CALL SB_SetFeatures(orderS, 2.0_dp / 3.0_dp, 0, vertIds, 0, edgeA, &
          edgeB)
      CALL SB_PolyQuadrature(xi, wt, nPts)
      total = 0.0_dp
      DO ipt = 1, nPts
        x0 = xi(0,ipt); x1 = xi(1,ipt)
        x2 = xi(2,ipt); x3 = xi(3,ipt)
        total = total + wt(ipt) * x0 * x1 * x1 * x2 * x3
      END DO
      err = MAX(err, ABS(total - exact) / exact)
      IF (nPts /= SB_PolyQuadraturePointCount()) err = 1.0_dp
      DEALLOCATE(xi, wt)
    END DO
    CheckPolyQuadrature = err
  END FUNCTION CheckPolyQuadrature

  ! Independent opposite-edge moment: integral of baseA^pA baseB^pB over the
  ! reference tetrahedron equals Beta(nuA, nuB) with pA=nuA-2, pB=nuB-2.
  REAL(KIND=dp) FUNCTION CheckOppositeEdgeMoment(nuA, nuB, n)
    REAL(KIND=dp), INTENT(IN) :: nuA, nuB
    INTEGER, INTENT(IN) :: n
    INTEGER :: nPts, ipt
    REAL(KIND=dp), ALLOCATABLE :: xi(:,:), wt(:)
    REAL(KIND=dp) :: pA, pB, baseA, baseB, total, exact

    pA = nuA - 2.0_dp
    pB = nuB - 2.0_dp
    CALL SB_ClassPairRule(SB_CLASS_EDGE, 0, 1, pA, &
        SB_CLASS_EDGE, 2, 3, pB, n, xi, wt, nPts)
    total = 0.0_dp
    DO ipt = 1, nPts
      baseA = 1.0_dp - xi(0,ipt) - xi(1,ipt)
      baseB = 1.0_dp - xi(2,ipt) - xi(3,ipt)
      total = total + wt(ipt) * baseA**pA * baseB**pB
    END DO
    exact = EXP(LOG_GAMMA(nuA) + LOG_GAMMA(nuB) - LOG_GAMMA(nuA + nuB))
    CheckOppositeEdgeMoment = ABS(total - exact) / exact
  END FUNCTION CheckOppositeEdgeMoment

  ! The singular part of a node-gradient mode scales as r^(nu-1).
  REAL(KIND=dp) FUNCTION CheckMeixnerScaling(gxi)
    REAL(KIND=dp), INTENT(IN) :: gxi(0:3,3)
    INTEGER :: vertIds(1), edgeA(1), edgeB(1)
    REAL(KIND=dp) :: nu, r1, r2, n1, n2, slope
    TYPE(SingularDescriptor_t) :: desc(1)

    vertIds(1) = 104
    edgeA(1) = 0; edgeB(1) = 0
    nu = 2.0_dp / 3.0_dp
    CALL SB_SetFeatures(1, nu, 1, vertIds, 0, edgeA, edgeB)
    desc(1) = SingularDescriptor_t(SB_NODE_GRAD, 3, 0, 1, 2, 1, 1, 0, 0, 2)
    desc(1) % nu = nu
    r1 = 1.0e-3_dp
    r2 = 2.0e-3_dp
    n1 = SingularNormAtRadius(desc, gxi, nu, r1)
    n2 = SingularNormAtRadius(desc, gxi, nu, r2)
    slope = LOG(n1 / n2) / LOG(r1 / r2)
    CheckMeixnerScaling = ABS(slope - (nu - 1.0_dp)) / ABS(nu - 1.0_dp)
  END FUNCTION CheckMeixnerScaling

  REAL(KIND=dp) FUNCTION SingularNormAtRadius(desc, gxi, nu, r)
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc(1)
    REAL(KIND=dp), INTENT(IN) :: gxi(0:3,3), nu, r
    REAL(KIND=dp) :: xi(0:3), vals(3,1), curls(3,1)

    xi = 0.0_dp
    xi(3) = 1.0_dp - r
    xi(0) = r
    CALL SB_EvaluateSingularBasisMasked(desc, 1, nu, xi, gxi, &
        SB_VertexClassBit(3), vals, curls)
    SingularNormAtRadius = SQRT(SUM(vals(:,1)**2))
  END FUNCTION SingularNormAtRadius

  REAL(KIND=dp) FUNCTION CheckFaceEdgeOrthogonalization(gxiP)
    REAL(KIND=dp), INTENT(IN) :: gxiP(0:3,3)
    INTEGER :: faceIds(0:2), gids4(0:3)
    INTEGER :: edgeA(1), edgeB(1), vertIds(1)
    TYPE(SingularDescriptor_t), ALLOCATABLE :: desc(:)
    INTEGER :: nDesc, eStart(0:2), eCnt(0:2), fStart, fCnt, orderS, q
    LOGICAL :: seen(5)
    REAL(KIND=dp) :: nu, err, maxErr

    faceIds = [101, 102, 104]
    gids4 = [101, 102, 104, 103]
    vertIds(1) = 104
    edgeA(1) = 101; edgeB(1) = 102
    maxErr = 0.0_dp
    DO q = 1, 4
      IF (q == 1) THEN
        orderS = 2; nu = 2.0_dp / 3.0_dp
      ELSE IF (q == 2) THEN
        orderS = 2; nu = 0.5_dp
      ELSE IF (q == 3) THEN
        orderS = 2; nu = 0.9_dp
      ELSE
        orderS = 3; nu = 0.9_dp
      END IF
      CALL SB_SetFeatures(orderS, nu, 1, vertIds, 1, edgeA, edgeB)
      CALL SB_SetOrthogonalize(.TRUE.)
      CALL SB_EnumerateFaceDescriptors(faceIds, desc, nDesc, eStart, eCnt, &
          fStart, fCnt)
      seen = .FALSE.
      maxErr = MAX(maxErr, CheckBlocks(gids4, desc, nDesc, orderS, nu, &
          gxiP, seen))
      IF (.NOT. (seen(SB_ORTH_EDGE_NODE) .AND. seen(SB_ORTH_FACE_NODE) .AND. &
          seen(SB_ORTH_FACE_EDGE))) maxErr = MAX(maxErr, 1.0_dp)
      err = CheckApplyBlocks(desc, nDesc, orderS, nu, gxiP)
      maxErr = MAX(maxErr, err)
      DEALLOCATE(desc)
    END DO
    CheckFaceEdgeOrthogonalization = maxErr
  END FUNCTION CheckFaceEdgeOrthogonalization

  REAL(KIND=dp) FUNCTION CheckVolumeEdgeOrthogonalization(gxiP)
    REAL(KIND=dp), INTENT(IN) :: gxiP(0:3,3)
    INTEGER :: gids4(0:3), vorder(0:3)
    INTEGER :: vertIds(1), edgeA(1), edgeB(1)
    TYPE(SingularDescriptor_t), ALLOCATABLE :: desc(:)
    INTEGER :: nDesc, eStart(0:5), eCnt(0:5), fStart(0:3), fCnt(0:3)
    INTEGER :: bStart, bCnt, orderS, q
    LOGICAL :: seen(5)
    REAL(KIND=dp) :: nu, maxErr, err

    gids4 = [101, 102, 103, 104]
    vorder = [0, 1, 2, 3]
    vertIds(1) = 104
    edgeA(1) = 101; edgeB(1) = 102
    maxErr = 0.0_dp
    DO q = 1, 4
      IF (q == 1) THEN
        orderS = 2; nu = 2.0_dp / 3.0_dp
      ELSE IF (q == 2) THEN
        orderS = 2; nu = 0.5_dp
      ELSE IF (q == 3) THEN
        orderS = 2; nu = 0.9_dp
      ELSE
        orderS = 3; nu = 0.9_dp
      END IF
      CALL SB_SetFeatures(orderS, nu, 1, vertIds, 1, edgeA, edgeB)
      CALL SB_SetOrthogonalize(.TRUE.)
      CALL SB_EnumerateElmerDescriptors(gids4, vorder, desc, nDesc, eStart, &
          eCnt, fStart, fCnt, bStart, bCnt)
      seen = .FALSE.
      maxErr = MAX(maxErr, CheckBlocks(gids4, desc, nDesc, orderS, nu, &
          gxiP, seen))
      IF (.NOT. ALL(seen)) maxErr = MAX(maxErr, 1.0_dp)
      err = CheckApplyBlocks(desc, nDesc, orderS, nu, gxiP)
      maxErr = MAX(maxErr, err)
      DEALLOCATE(desc)
    END DO
    CheckVolumeEdgeOrthogonalization = maxErr
  END FUNCTION CheckVolumeEdgeOrthogonalization

  REAL(KIND=dp) FUNCTION CheckBlocks(gids4, desc, nDesc, orderS, nu, &
      gxiP, seen)
    INTEGER, INTENT(IN) :: gids4(0:3), nDesc, orderS
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc(nDesc)
    REAL(KIND=dp), INTENT(IN) :: nu, gxiP(0:3,3)
    LOGICAL, INTENT(INOUT) :: seen(5)
    INTEGER :: pos, bt, m, q
    REAL(KIND=dp) :: err, maxErr
    TYPE(SingularDescriptor_t), ALLOCATABLE :: block(:)

    maxErr = 0.0_dp
    pos = 1
    IF (nDesc <= 0) THEN
      CheckBlocks = 1.0_dp
      RETURN
    END IF
    DO WHILE (pos <= nDesc)
      bt = SB_OrthBlockType(desc(pos))
      IF (bt < 1 .OR. bt > 5) THEN
        CheckBlocks = 1.0_dp
        RETURN
      END IF
      m = SB_OrthBlockSize(bt, orderS)
      IF (m <= 0 .OR. pos + m - 1 > nDesc) THEN
        CheckBlocks = 1.0_dp
        RETURN
      END IF
      DO q = pos, pos + m - 1
        IF (SB_OrthBlockType(desc(q)) /= bt) THEN
          CheckBlocks = 1.0_dp
          RETURN
        END IF
      END DO
      ALLOCATE(block(m))
      block(1:m) = desc(pos:pos + m - 1)
      err = BlockOrthResidual(gids4, block, m, bt, orderS, nu, gxiP)
      maxErr = MAX(maxErr, err)
      seen(bt) = .TRUE.
      DEALLOCATE(block)
      pos = pos + m
    END DO
    CheckBlocks = maxErr
  END FUNCTION CheckBlocks

  REAL(KIND=dp) FUNCTION CheckApplyBlocks(desc, nDesc, orderS, nu, &
      gxiP)
    INTEGER, INTENT(IN) :: nDesc, orderS
    TYPE(SingularDescriptor_t), INTENT(IN) :: desc(nDesc)
    REAL(KIND=dp), INTENT(IN) :: nu, gxiP(0:3,3)
    INTEGER :: pos, bt, m, mOut, i, q
    REAL(KIND=dp), ALLOCATABLE :: Qmat(:,:), rawV(:,:), rawC(:,:)
    REAL(KIND=dp) :: xi(0:3), resid, scale
    REAL(KIND=dp) :: vals(3,nDesc), curls(3,nDesc)
    INTEGER(int64) :: allMask

    allMask = NOT(0_int64)
    xi = [0.4_dp, 0.2_dp, 0.15_dp, 0.25_dp]
    CALL SB_EvaluateSingularBasisMasked(desc, nDesc, nu, xi, gxiP, &
        allMask, vals, curls)
    ALLOCATE(rawV(3,nDesc), rawC(3,nDesc))
    rawV = vals
    rawC = curls
    CALL SB_ApplyOrthogonalization(desc, nDesc, orderS, nu, vals, curls)
    resid = 0.0_dp
    scale = MAX(1.0_dp, MAXVAL(ABS(rawV)), MAXVAL(ABS(rawC)))
    pos = 1
    DO WHILE (pos <= nDesc)
      bt = SB_OrthBlockType(desc(pos))
      m = SB_OrthBlockSize(bt, orderS)
      IF (bt < 1 .OR. bt > 5 .OR. m <= 0 .OR. pos + m - 1 > nDesc) THEN
        CheckApplyBlocks = 1.0_dp
        RETURN
      END IF
      CALL SB_GetOrthogonalTransfer(bt, orderS, nu, Qmat, mOut)
      IF (mOut /= m) THEN
        CheckApplyBlocks = 1.0_dp
        RETURN
      END IF
      DO i = 1, m
        DO q = 1, 3
          resid = MAX(resid, ABS(vals(q,pos + i - 1) - &
              SUM(Qmat(1:m,i) * rawV(q,pos:pos + m - 1))))
          resid = MAX(resid, ABS(curls(q,pos + i - 1) - &
              SUM(Qmat(1:m,i) * rawC(q,pos:pos + m - 1))))
        END DO
      END DO
      DEALLOCATE(Qmat)
      pos = pos + m
    END DO
    CheckApplyBlocks = resid / scale
  END FUNCTION CheckApplyBlocks

  REAL(KIND=dp) FUNCTION BlockOrthResidual(gids4, block, m, btype, orderS, &
      nu, gxiP)
    INTEGER, INTENT(IN) :: gids4(0:3), m, btype, orderS
    TYPE(SingularDescriptor_t), INTENT(IN) :: block(m)
    REAL(KIND=dp), INTENT(IN) :: nu, gxiP(0:3,3)
    INTEGER :: ipt, i, j, mOut
    INTEGER(int64), POINTER :: PointMask(:)
    REAL(KIND=dp), POINTER :: PointForce(:)
    REAL(KIND=dp) :: xi(0:3), wgt, resid, scale
    REAL(KIND=dp), ALLOCATABLE :: Gmat(:,:), Qmat(:,:), Mmat(:,:), &
        vals(:,:), curls(:,:)
    TYPE(GaussIntegrationPoints_t) :: IP

    CALL GetFeatureTetraQuadrature(gids4, 12, .FALSE., IP, PointMask, &
        PointForce)
    ALLOCATE(Gmat(m,m), vals(3,m), curls(3,m))
    Gmat = 0.0_dp
    scale = 2.0_dp * SQRT(8.0_dp)
    DO ipt = 1, IP % n
      xi(1) = IP % u(ipt)
      xi(2) = IP % v(ipt)
      xi(3) = IP % w(ipt)
      xi(0) = 1.0_dp - xi(1) - xi(2) - xi(3)
      CALL SB_EvaluateSingularBasisMasked(block, m, nu, xi, gxiP, &
          PointMask(ipt), vals, curls)
      wgt = IP % s(ipt) * scale
      DO i = 1, m
        DO j = 1, m
          Gmat(i,j) = Gmat(i,j) + wgt * DOT_PRODUCT(vals(:,i), vals(:,j))
        END DO
      END DO
    END DO
    CALL SB_GetOrthogonalTransfer(btype, orderS, nu, Qmat, mOut)
    IF (mOut /= m) THEN
      BlockOrthResidual = 1.0_dp
      RETURN
    END IF
    ALLOCATE(Mmat(m,m))
    Mmat = MATMUL(TRANSPOSE(Qmat), MATMUL(Gmat, Qmat))
    resid = 0.0_dp
    DO i = 1, m
      DO j = 1, m
        IF ( i == j ) THEN
          resid = MAX(resid, ABS(Mmat(i,j) - 1.0_dp))
        ELSE
          resid = MAX(resid, ABS(Mmat(i,j)))
        END IF
      END DO
    END DO
    DEALLOCATE(Gmat, Qmat, Mmat, vals, curls)
    BlockOrthResidual = resid
  END FUNCTION BlockOrthResidual


  ! Exact feature-class face pair rules against analytic powers and moments.
  REAL(KIND=dp) FUNCTION CheckFaceClassRules()
    INTEGER :: iOrder
    REAL(KIND=dp), ALLOCATABLE :: lam(:,:), w(:)
    REAL(KIND=dp) :: total, exact, maxErr
    INTEGER :: nPts, ipt

    maxErr = 0.0_dp
    CALL SB_FaceClassPairRule(SB_CLASS_POLY, 0, 0, 0.0_dp, &
        SB_CLASS_POLY, 0, 0, 0.0_dp, 12, lam, w, nPts)
    total = 0.0_dp
    DO ipt = 1, nPts
      total = total + w(ipt) * lam(0, ipt) * lam(1, ipt)
    END DO
    exact = 1.0_dp / 24.0_dp
    maxErr = MAX(maxErr, ABS(total - exact) / exact)
    DEALLOCATE(lam, w)

    CALL SB_FaceClassPairRule(SB_CLASS_VERTEX, 0, 0, -0.5_dp, &
        SB_CLASS_POLY, 0, 0, 0.0_dp, 16, lam, w, nPts)
    total = 0.0_dp
    DO ipt = 1, nPts
      total = total + w(ipt) * (1.0_dp - lam(0, ipt))**(-0.5_dp)
    END DO
    exact = 2.0_dp / 3.0_dp
    maxErr = MAX(maxErr, ABS(total - exact) / exact)
    DEALLOCATE(lam, w)

    CALL SB_FaceClassPairRule(SB_CLASS_EDGE, 1, 2, -0.5_dp, &
        SB_CLASS_POLY, 0, 0, 0.0_dp, 16, lam, w, nPts)
    total = 0.0_dp
    DO ipt = 1, nPts
      total = total + w(ipt) * lam(0, ipt)**(-0.5_dp)
    END DO
    exact = 4.0_dp / 3.0_dp
    maxErr = MAX(maxErr, ABS(total - exact) / exact)
    DEALLOCATE(lam, w)

    ! The incident vertex and edge give the same moment in either order.
    DO iOrder = 1, 2
      IF (iOrder == 1) THEN
        CALL SB_FaceClassPairRule(SB_CLASS_VERTEX, 0, 0, -0.5_dp, &
            SB_CLASS_EDGE, 0, 1, -0.5_dp, 16, lam, w, nPts)
      ELSE
        CALL SB_FaceClassPairRule(SB_CLASS_EDGE, 0, 1, -0.5_dp, &
            SB_CLASS_VERTEX, 0, 0, -0.5_dp, 16, lam, w, nPts)
      END IF
      total = SUM(w / SQRT((1.0_dp - lam(0,:)) * lam(2,:)))
      exact = 2.0_dp
      maxErr = MAX(maxErr, ABS(total - exact) / exact)
      DEALLOCATE(lam, w)
    END DO

    CALL SB_FaceClassPairRule(SB_CLASS_VERTEX, 2, 0, -0.5_dp, &
        SB_CLASS_EDGE, 0, 1, -0.5_dp, 16, lam, w, nPts)
    total = 0.0_dp
    DO ipt = 1, nPts
      total = total + w(ipt) * lam(2, ipt)**(-0.5_dp) * &
          (1.0_dp - lam(2, ipt))**(-0.5_dp)
    END DO
    exact = 0.5_dp * PI
    maxErr = MAX(maxErr, ABS(total - exact) / exact)
    DEALLOCATE(lam, w)

    CALL SB_FaceClassPairRule(SB_CLASS_EDGE, 0, 1, -0.5_dp, &
        SB_CLASS_EDGE, 1, 2, -0.5_dp, 16, lam, w, nPts)
    total = 0.0_dp
    DO ipt = 1, nPts
      total = total + w(ipt) * lam(2, ipt)**(-0.5_dp) * &
          lam(0, ipt)**(-0.5_dp)
    END DO
    exact = PI
    maxErr = MAX(maxErr, ABS(total - exact) / exact)
    DEALLOCATE(lam, w)

    CALL SB_FaceClassPairRule(SB_CLASS_VERTEX, 0, 0, 0.0_dp, &
        SB_CLASS_VERTEX, 1, 0, 0.0_dp, 12, lam, w, nPts)
    total = SUM(w)
    exact = 0.5_dp
    maxErr = MAX(maxErr, ABS(total - exact) / exact)
    DEALLOCATE(lam, w)

    ! Linear functional of one face Phi trace: integral of an order-1 edge
    ! descriptor over the reference face equals 1/120 - Gamma(nu+1)/Gamma(nu+5)
    ! for nu = 2/3.
    BLOCK
      INTEGER :: gids3(0:2), vertIds(1), edgeA(1), edgeB(1), nDesc
      INTEGER :: eStart(0:2), eCnt(0:2), fStart, fCnt, nPtsF
      INTEGER(int64), POINTER :: pMask(:)
      REAL(KIND=dp), POINTER :: pu(:), pv(:), pw(:), ps(:), pForce(:)
      REAL(KIND=dp) :: xi(0:3), gxi(0:3,3), nu, totalF, exactF, valF(1)
      REAL(KIND=dp) :: gradF(3,1)
      TYPE(SingularDescriptor_t), ALLOCATABLE :: fDesc(:)
      LOGICAL :: hasRule
      nu = 2.0_dp / 3.0_dp
      gids3 = [101, 102, 103]
      vertIds(1) = 0
      edgeA(1) = 101; edgeB(1) = 102
      CALL SB_SetFeatures(1, nu, 0, vertIds, 1, edgeA, edgeB)
      CALL SB_EnumerateFacePhiDescriptors(gids3, fDesc, nDesc, eStart, &
          eCnt, fStart, fCnt)
      IF (nDesc /= 1) THEN
        maxErr = 1.0_dp
      ELSE
        CALL GetFeatureFaceQuadrature(gids3, 12, pu, pv, pw, ps, nPtsF, &
            hasRule, pMask, pForce, Piola=.FALSE.)
        IF (.NOT. hasRule) THEN
          maxErr = 1.0_dp
        ELSE
          gxi = 0.0_dp
          totalF = 0.0_dp
          DO ipt = 1, nPtsF
            xi = 0.0_dp
            xi(0) = 1.0_dp - pu(ipt) - pv(ipt)
            xi(1) = pu(ipt); xi(2) = pv(ipt)
            CALL SB_EvaluatePhiBasisMasked(fDesc, nDesc, nu, xi, gxi, &
                pMask(ipt), gradF, vals=valF)
            totalF = totalF + ps(ipt) * pForce(ipt) * valF(1)
          END DO
          exactF = -0.00481601731601731_dp
          maxErr = MAX(maxErr, ABS(totalF - exactF) / ABS(exactF))
          ! Same integral with the singular edge at local face pair (2,0).
          edgeA(1) = 101; edgeB(1) = 103
          CALL SB_SetFeatures(1, nu, 0, vertIds, 1, edgeA, edgeB)
          CALL SB_EnumerateFacePhiDescriptors(gids3, fDesc, nDesc, eStart, &
              eCnt, fStart, fCnt)
          IF (nDesc /= 1) THEN
            maxErr = 1.0_dp
          ELSE
            CALL GetFeatureFaceQuadrature(gids3, 12, pu, pv, pw, ps, nPtsF, &
                hasRule, pMask, pForce, Piola=.FALSE.)
            totalF = 0.0_dp
            DO ipt = 1, nPtsF
              xi = 0.0_dp
              xi(0) = 1.0_dp - pu(ipt) - pv(ipt)
              xi(1) = pu(ipt); xi(2) = pv(ipt)
              CALL SB_EvaluatePhiBasisMasked(fDesc, nDesc, nu, xi, gxi, &
                  pMask(ipt), gradF, vals=valF)
              totalF = totalF + ps(ipt) * pForce(ipt) * valF(1)
            END DO
            maxErr = MAX(maxErr, ABS(totalF - exactF) / ABS(exactF))
          END IF
          edgeA(1) = 102; edgeB(1) = 103
          CALL SB_SetFeatures(1, nu, 0, vertIds, 1, edgeA, edgeB)
          CALL SB_EnumerateFacePhiDescriptors(gids3, fDesc, nDesc, eStart, &
              eCnt, fStart, fCnt)
          IF (nDesc /= 1) THEN
            maxErr = 1.0_dp
          ELSE
            CALL GetFeatureFaceQuadrature(gids3, 12, pu, pv, pw, ps, nPtsF, &
                hasRule, pMask, pForce, Piola=.FALSE.)
            totalF = 0.0_dp
            DO ipt = 1, nPtsF
              xi = 0.0_dp
              xi(0) = 1.0_dp - pu(ipt) - pv(ipt)
              xi(1) = pu(ipt); xi(2) = pv(ipt)
              CALL SB_EvaluatePhiBasisMasked(fDesc, nDesc, nu, xi, gxi, &
                  pMask(ipt), gradF, vals=valF)
              totalF = totalF + ps(ipt) * pForce(ipt) * valF(1)
            END DO
            maxErr = MAX(maxErr, ABS(totalF - exactF) / ABS(exactF))
          END IF
        END IF
      END IF
      CALL SB_ClearFeatures()
    END BLOCK

    ! Volume cross-class integral of one Phi gradient component against a
    ! constant vector equals its boundary trace integral by divergence.
    BLOCK
      INTEGER :: gids4(0:3), vertIds(1), edgeA(1), edgeB(1), ipt
      INTEGER(int64), POINTER :: pMask(:)
      REAL(KIND=dp), POINTER :: pForce(:)
      REAL(KIND=dp) :: xi(0:3), gxi(0:3,3), nu, totalV, exactV, valV(1)
      REAL(KIND=dp) :: gradV(3,1)
      TYPE(SingularDescriptor_t) :: desc(1)
      TYPE(GaussIntegrationPoints_t) :: IP
      nu = 2.0_dp / 3.0_dp
      gids4 = [101, 102, 103, 104]
      vertIds(1) = 0
      edgeA(1) = 101; edgeB(1) = 102
      CALL SB_SetFeatures(1, nu, 0, vertIds, 1, edgeA, edgeB)
      desc(1) = SingularDescriptor_t(SB_EDGE_GRAD, 0, 1, 2, 3, &
          1, 1, 1, 0, 3)
      desc(1) % nu = nu
      gxi = 0.0_dp
      gxi(0,1:3) = -1.0_dp
      gxi(1,1) = 1.0_dp
      gxi(2,2) = 1.0_dp
      gxi(3,3) = 1.0_dp
      CALL GetFeatureTetraQuadrature(gids4, 12, .FALSE., IP, pMask, pForce)
      totalV = 0.0_dp
      DO ipt = 1, IP % n
        xi(1) = IP % u(ipt); xi(2) = IP % v(ipt); xi(3) = IP % w(ipt)
        xi(0) = 1.0_dp - xi(1) - xi(2) - xi(3)
        CALL SB_EvaluatePhiBasisMasked(desc, 1, nu, xi, gxi, pMask(ipt), &
            gradV, vals=valV)
        IF (IAND(pMask(ipt), SB_PolyClassBit()) /= 0_int64) &
            totalV = totalV + IP % s(ipt) * gradV(3,1)
      END DO
      exactV = 0.00481601731601731_dp
      maxErr = MAX(maxErr, ABS(totalV - exactV) / ABS(exactV))
      ! The other face descriptor on the same edge (k=3, l=2).
      desc(1) = SingularDescriptor_t(SB_EDGE_GRAD, 0, 1, 3, 2, &
          1, 1, 1, 0, 3)
      desc(1) % nu = nu
      totalV = 0.0_dp
      DO ipt = 1, IP % n
        xi(1) = IP % u(ipt); xi(2) = IP % v(ipt); xi(3) = IP % w(ipt)
        xi(0) = 1.0_dp - xi(1) - xi(2) - xi(3)
        CALL SB_EvaluatePhiBasisMasked(desc, 1, nu, xi, gxi, pMask(ipt), &
            gradV, vals=valV)
        IF (IAND(pMask(ipt), SB_PolyClassBit()) /= 0_int64) &
            totalV = totalV + IP % s(ipt) * gradV(2,1)
      END DO
      maxErr = MAX(maxErr, ABS(totalV - exactV) / ABS(exactV))
      CALL SB_ClearFeatures()
    END BLOCK
    CheckFaceClassRules = maxErr
  END FUNCTION CheckFaceClassRules

  ! A singular edge trace with distinct vertex exponents at its two endpoints.
  ! The graded face rule must assign each endpoint grading power to the matching
  ! endpoint of the collapsed edge; integrate the enriched face trace against a
  ! high-order reference of the same rule.
  REAL(KIND=dp) FUNCTION CheckFaceTraceEndpointGrading()
    INTEGER :: faceIds(0:2), vertIds(2), edgeA(1), edgeB(1), nDesc
    INTEGER :: eStart(0:2), eCnt(0:2), fStart, fCnt, nPts, nOrder, ip, q
    REAL(KIND=dp) :: vertNu(2), edgeNu(1), gxi(0:3,3), xil(0:3)
    REAL(KIND=dp) :: total, refTotal, w
    REAL(KIND=dp), ALLOCATABLE :: lam(:,:), weights(:), vals(:,:), curls(:,:)
    TYPE(SingularDescriptor_t), ALLOCATABLE :: desc(:)

    faceIds = [101, 102, 103]
    vertIds = [101, 102]
    vertNu = [0.6_dp, 0.9_dp]
    edgeA(1) = 101; edgeB(1) = 102; edgeNu(1) = 0.6_dp
    CALL SB_SetFeatures(1, 0.6_dp, 2, vertIds, 1, edgeA, edgeB, vertNu, edgeNu)
    CALL SB_EnumerateFaceDescriptors(faceIds, desc, nDesc, eStart, eCnt, &
        fStart, fCnt)
    IF (nDesc <= 0) THEN
      CheckFaceTraceEndpointGrading = 1.0_dp
      RETURN
    END IF
    ALLOCATE(vals(3, nDesc), curls(3, nDesc))
    gxi = 0.0_dp
    gxi(0, 1) = 1.0_dp
    gxi(1, 2) = 1.0_dp
    gxi(2, 3) = 1.0_dp
    gxi(3, 1:3) = -1.0_dp

    total = 0.0_dp
    refTotal = 0.0_dp
    DO q = 1, 2
      IF (q == 1) THEN
        nOrder = 32
      ELSE
        nOrder = 40
      END IF
      CALL GradedTriangleRule(nOrder, 1, 0.6_dp, lam, weights, nPts, &
          0.6_dp, 0.9_dp)
      w = 0.0_dp
      DO ip = 1, nPts
        xil = 0.0_dp
        xil(0:2) = lam(:, ip)
        CALL EvaluateSingularBasis(desc, nDesc, 0.6_dp, xil, gxi, vals, curls)
        w = w + weights(ip) * (SUM(vals(:, 1)**2) + SUM(vals(:, 2)**2))
      END DO
      IF (q == 1) THEN
        total = w
      ELSE
        refTotal = w
      END IF
      DEALLOCATE(lam, weights)
    END DO
    CheckFaceTraceEndpointGrading = ABS(total - refTotal) / ABS(refTotal)
  END FUNCTION CheckFaceTraceEndpointGrading


  REAL(KIND=dp) FUNCTION PairIntegral(ftypeA, aA, bA, pA, ftypeB, aB, bB, &
      pB, n, mode)
    INTEGER, INTENT(IN) :: ftypeA, aA, bA, ftypeB, aB, bB, n, mode
    REAL(KIND=dp), INTENT(IN) :: pA, pB
    REAL(KIND=dp), ALLOCATABLE :: xi(:,:), wt(:)
    REAL(KIND=dp) :: baseA, baseB, val
    INTEGER :: nPts, ip, nCnt

    CALL SB_ClassPairRule(ftypeA, aA, bA, pA, ftypeB, aB, bB, pB, n, &
        xi, wt, nPts)
    nCnt = SB_ClassPairPointCount(ftypeA, aA, bA, ftypeB, aB, bB, n)
    IF (nPts /= nCnt .OR. SIZE(wt) /= nPts) THEN
      PairIntegral = 1.0e30_dp
      RETURN
    END IF
    val = 0.0_dp
    DO ip = 1, nPts
      IF (ftypeA == SB_CLASS_VERTEX) THEN
        baseA = MAX(1.0_dp - xi(aA, ip), 0.0_dp)
      ELSE
        baseA = MAX(1.0_dp - xi(aA, ip) - xi(bA, ip), 0.0_dp)
      END IF
      IF (ftypeB == SB_CLASS_VERTEX) THEN
        baseB = MAX(1.0_dp - xi(aB, ip), 0.0_dp)
      ELSE
        baseB = MAX(1.0_dp - xi(aB, ip) - xi(bB, ip), 0.0_dp)
      END IF
      SELECT CASE (mode)
      CASE (1)
        val = val + wt(ip) * baseA ** pA
      CASE (2)
        val = val + wt(ip) * baseB ** pB
      CASE (3)
        val = val + wt(ip) * baseA ** pA * baseB ** pB
      END SELECT
    END DO
    PairIntegral = val
    DEALLOCATE(xi, wt)
  END FUNCTION PairIntegral

  REAL(KIND=dp) FUNCTION CheckClassPairBranches()
    INTEGER, PARAMETER :: NP = 12
    REAL(KIND=dp), PARAMETER :: PA = -0.4_dp, PB = -0.3_dp
    INTEGER :: vertIds(2), edgeA(1), edgeB(1), nPts, ipt
    REAL(KIND=dp), ALLOCATABLE :: xi(:,:), wt(:)
    REAL(KIND=dp) :: err, val, exact, x0, x1, x2, x3, total
    REAL(KIND=dp) :: pSum

    vertIds = 0; edgeA(1) = 0; edgeB(1) = 0
    CALL SB_SetFeatures(3, 0.6_dp, 0, vertIds, 0, edgeA, edgeB)
    err = 0.0_dp

    val = PairIntegral(SB_CLASS_VERTEX, 0, 0, PA, SB_CLASS_POLY, 0, 0, &
        0.0_dp, NP, 1)
    exact = 1.0_dp / (2.0_dp * (PA + 3.0_dp))
    err = MAX(err, ABS(val - exact) / ABS(exact))

    val = PairIntegral(SB_CLASS_EDGE, 0, 1, PB, SB_CLASS_POLY, 0, 0, &
        0.0_dp, NP, 1)
    exact = 1.0_dp / ((PB + 2.0_dp) * (PB + 3.0_dp))
    err = MAX(err, ABS(val - exact) / ABS(exact))

    pSum = PA + PB
    val = PairIntegral(SB_CLASS_VERTEX, 0, 0, PA, SB_CLASS_VERTEX, 0, 0, &
        PB, NP, 3)
    exact = 1.0_dp / (2.0_dp * (pSum + 3.0_dp))
    err = MAX(err, ABS(val - exact) / ABS(exact))

    val = PairIntegral(SB_CLASS_EDGE, 0, 1, PA, SB_CLASS_EDGE, 0, 1, PB, &
        NP, 3)
    exact = 1.0_dp / ((pSum + 2.0_dp) * (pSum + 3.0_dp))
    err = MAX(err, ABS(val - exact) / ABS(exact))

    val = PairIntegral(SB_CLASS_VERTEX, 0, 0, PA, SB_CLASS_VERTEX, 1, 0, &
        0.0_dp, NP, 1)
    exact = 1.0_dp / (2.0_dp * (PA + 3.0_dp))
    err = MAX(err, ABS(val - exact) / ABS(exact))
    val = PairIntegral(SB_CLASS_VERTEX, 0, 0, 0.0_dp, SB_CLASS_VERTEX, 1, &
        0, PB, NP, 2)
    exact = 1.0_dp / (2.0_dp * (PB + 3.0_dp))
    err = MAX(err, ABS(val - exact) / ABS(exact))

    val = PairIntegral(SB_CLASS_VERTEX, 0, 0, PA, SB_CLASS_EDGE, 0, 1, PB, &
        NP, 3)
    exact = 1.0_dp / ((PB + 2.0_dp) * (PA + PB + 3.0_dp))
    err = MAX(err, ABS(val - exact) / ABS(exact))

    val = PairIntegral(SB_CLASS_VERTEX, 0, 0, PA, SB_CLASS_EDGE, 1, 2, &
        0.0_dp, NP, 1)
    exact = 1.0_dp / (2.0_dp * (PA + 3.0_dp))
    err = MAX(err, ABS(val - exact) / ABS(exact))
    val = PairIntegral(SB_CLASS_VERTEX, 0, 0, 0.0_dp, SB_CLASS_EDGE, 1, 2, &
        PB, NP, 2)
    exact = 1.0_dp / ((PB + 2.0_dp) * (PB + 3.0_dp))
    err = MAX(err, ABS(val - exact) / ABS(exact))

    val = PairIntegral(SB_CLASS_EDGE, 0, 1, PA, SB_CLASS_EDGE, 0, 2, &
        0.0_dp, NP, 1)
    exact = 1.0_dp / ((PA + 2.0_dp) * (PA + 3.0_dp))
    err = MAX(err, ABS(val - exact) / ABS(exact))
    val = PairIntegral(SB_CLASS_EDGE, 0, 1, 0.0_dp, SB_CLASS_EDGE, 0, 2, &
        PB, NP, 2)
    exact = 1.0_dp / ((PB + 2.0_dp) * (PB + 3.0_dp))
    err = MAX(err, ABS(val - exact) / ABS(exact))

    val = PairIntegral(SB_CLASS_EDGE, 0, 1, PA, SB_CLASS_EDGE, 2, 3, PB, &
        NP, 3)
    exact = EXP(LOG_GAMMA(PA + 2.0_dp) + LOG_GAMMA(PB + 2.0_dp) - &
        LOG_GAMMA(PA + PB + 4.0_dp))
    err = MAX(err, ABS(val - exact) / ABS(exact))

    ! Order-3 polynomial class pair uses the exact simplex rule.
    CALL SB_ClassPairRule(SB_CLASS_POLY, 0, 0, 0.0_dp, SB_CLASS_POLY, 0, &
        0, 0.0_dp, NP, xi, wt, nPts)
    total = 0.0_dp
    DO ipt = 1, nPts
      x0 = xi(0,ipt); x1 = xi(1,ipt)
      x2 = xi(2,ipt); x3 = xi(3,ipt)
      total = total + wt(ipt) * x0 * x1 * x1 * x2 * x3
    END DO
    exact = 2.0_dp / 40320.0_dp
    err = MAX(err, ABS(total - exact) / exact)
    IF (nPts /= SB_PolyQuadraturePointCount()) err = 1.0_dp
    DEALLOCATE(xi, wt)
    CheckClassPairBranches = err
  END FUNCTION CheckClassPairBranches

  ! Manufactured singular vertex and edge modes: a masked Meixner basis field
  ! with amplitude A. Check that projection recovers the analytic coefficient A
  ! and that the energy matches A^2 times the analytic squared norm.
  REAL(KIND=dp) FUNCTION CheckManufacturedSingularModes(gxi)
    REAL(KIND=dp), INTENT(IN) :: gxi(0:3,3)
    REAL(KIND=dp) :: amp(2), exactEnergy(2), err
    INTEGER :: q

    amp = [1.5_dp, 0.75_dp]
    exactEnergy = [19.0_dp / 96.0_dp, 1.0_dp / 120.0_dp]
    err = 0.0_dp
    DO q = 1, 2
      err = MAX(err, ManufacturedModeError(q, amp(q), exactEnergy(q), gxi))
    END DO
    CheckManufacturedSingularModes = err
  END FUNCTION CheckManufacturedSingularModes

  REAL(KIND=dp) FUNCTION ManufacturedModeError(mode, amp, exactEnergy, gxi)
    INTEGER, INTENT(IN) :: mode
    REAL(KIND=dp), INTENT(IN) :: amp, exactEnergy, gxi(0:3,3)
    INTEGER :: gids(0:3), vertIds(1), edgeA(1), edgeB(1), ipt
    INTEGER(int64) :: featBit
    INTEGER(int64), POINTER :: PointMask(:)
    REAL(KIND=dp), POINTER :: PointForce(:)
    REAL(KIND=dp) :: xi(0:3), vals(3,1), curls(3,1)
    REAL(KIND=dp) :: energy, num, den, coef, err
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(SingularDescriptor_t) :: desc(1)

    gids = [101, 102, 103, 104]
    IF (mode == 1) THEN
      vertIds(1) = 104
      edgeA(1) = 0; edgeB(1) = 0
      CALL SB_SetFeatures(1, 0.5_dp, 1, vertIds, 0, edgeA, edgeB)
      desc(1) = SingularDescriptor_t(SB_NODE_GRAD, 3, 0, 1, 2, 1, 1, 0, 0, 2)
      featBit = SB_VertexClassBit(3)
    ELSE
      vertIds(1) = 0
      edgeA(1) = 103; edgeB(1) = 104
      CALL SB_SetFeatures(1, 0.5_dp, 0, vertIds, 1, edgeA, edgeB)
      desc(1) = SingularDescriptor_t(SB_EDGE_GRAD, 2, 3, 0, 1, 1, 1, 1, 0, 3)
      featBit = SB_EdgeClassBit(2, 3)
    END IF

    CALL GetFeatureTetraQuadrature(gids, 12, .FALSE., IP, PointMask, &
        PointForce)
    energy = 0.0_dp
    num = 0.0_dp
    den = 0.0_dp
    DO ipt = 1, IP % n
      IF (IAND(PointMask(ipt), featBit) == 0_int64) CYCLE
      xi(1) = IP % u(ipt)
      xi(2) = IP % v(ipt)
      xi(3) = IP % w(ipt)
      xi(0) = 1.0_dp - xi(1) - xi(2) - xi(3)
      CALL SB_EvaluateSingularBasisMasked(desc, 1, 0.5_dp, xi, gxi, &
          featBit, vals, curls)
      energy = energy + IP % s(ipt) * amp * amp * SUM(vals(:,1)**2)
      num = num + IP % s(ipt) * amp * SUM(vals(:,1)**2)
      den = den + IP % s(ipt) * SUM(vals(:,1)**2)
    END DO
    IF (den <= 0.0_dp) THEN
      ManufacturedModeError = 1.0_dp
      RETURN
    END IF
    coef = num / den
    err = ABS(coef - amp) / amp
    err = MAX(err, ABS(energy - amp * amp * exactEnergy) / &
        (amp * amp * exactEnergy))
    ManufacturedModeError = err
  END FUNCTION ManufacturedModeError



  ! Identical duplicate feature records are dropped instead of inflating tables.
  REAL(KIND=dp) FUNCTION CheckDuplicateFeatures()
    INTEGER :: vertIds(2), edgeA(2), edgeB(2), faceIds(0:2), nPts
    REAL(KIND=dp) :: vertNu(2), edgeNu(2)
    REAL(KIND=dp), POINTER :: u(:), v(:), w(:), s(:)
    LOGICAL :: hasRule

    vertIds = [101, 101]
    vertNu = [0.6_dp, 0.6_dp]
    edgeA = [101, 101]
    edgeB = [102, 102]
    edgeNu = [0.6_dp, 0.6_dp]
    CALL SB_SetFeatures(1, 0.6_dp, 2, vertIds, 2, edgeA, edgeB, &
        vertNu, edgeNu)
    CheckDuplicateFeatures = 0.0_dp
    IF (.NOT. SB_HasVertex(101) .OR. .NOT. SB_HasEdge(101, 102)) &
        CheckDuplicateFeatures = 1.0_dp
    IF (ABS(SB_VertexExponent(101) - 0.6_dp) > 1.0e-12_dp .OR. &
        ABS(SB_EdgeExponent(101, 102) - 0.6_dp) > 1.0e-12_dp) &
        CheckDuplicateFeatures = 1.0_dp
    faceIds = [101, 102, 103]
    CALL GetSingularFaceQuadrature(faceIds, 8, u, v, w, s, nPts, hasRule)
    IF (.NOT. hasRule .OR. nPts <= 0) CheckDuplicateFeatures = 1.0_dp

    CALL SB_SetFeatures(1, 0.6_dp, 3, [108,101,104], 2, [108,103], [101,101], &
        [0.7_dp,0.8_dp,0.9_dp], [0.75_dp,0.65_dp])
    IF (SB_HasVertex(100) .OR. SB_HasVertex(103) .OR. SB_HasVertex(109) .OR. &
        SB_HasEdge(101,107)) CheckDuplicateFeatures = 1.0_dp
    IF (ABS(SB_VertexExponent(104) - 0.9_dp) > 1.0e-12_dp .OR. &
        ABS(SB_EdgeExponent(101,108) - 0.75_dp) > 1.0e-12_dp .OR. &
        ABS(SB_EdgeExponent(108,101) - 0.75_dp) > 1.0e-12_dp) &
        CheckDuplicateFeatures = 1.0_dp
  END FUNCTION CheckDuplicateFeatures

  ! Simulate two sequential solver lifetimes in one process: clearing the
  ! singular state must drop prior solver ids, order, orth cache and face cache.
  REAL(KIND=dp) FUNCTION CheckLifecycleReset()
    INTEGER :: vertIds(1), edgeA(1), edgeB(1), faceIds(0:2), nPts
    REAL(KIND=dp), POINTER :: u(:), v(:), w(:), s(:)
    REAL(KIND=dp) :: err
    LOGICAL :: hasRule

    faceIds = [101, 102, 103]
    vertIds(1) = 101
    edgeA(1) = 101; edgeB(1) = 102
    CALL RegisterSingularQuadratureCleanup()
    CALL SB_SetFeatures(2, 0.6_dp, 1, vertIds, 1, edgeA, edgeB)
    CALL SB_SetSolverId(101)
    CALL SB_SetOrthogonalize(.TRUE.)
    CALL GetSingularFaceQuadrature(faceIds, 8, u, v, w, s, nPts, hasRule)
    err = 0.0_dp
    IF (.NOT. hasRule .OR. nPts <= 0) err = 1.0_dp

    CALL SB_ClearFeatures()
    CALL SB_SetQuadCleanup()
    IF (SB_IsActive() .OR. SB_IsActiveFor(101) .OR. &
        SB_IsOrthogonalized()) err = 1.0_dp
    IF (SB_GetOrder() /= 0 .OR. SB_GetNu() /= 0.0_dp) err = 1.0_dp

    CALL RegisterSingularQuadratureCleanup()
    vertIds(1) = 102
    edgeA(1) = 102; edgeB(1) = 103
    CALL SB_SetFeatures(3, 0.7_dp, 1, vertIds, 1, edgeA, edgeB)
    CALL SB_SetSolverId(202)
    CALL SB_SetOrthogonalize(.TRUE.)
    IF (.NOT. SB_IsActiveFor(202) .OR. SB_IsActiveFor(101)) err = 1.0_dp
    IF (SB_GetOrder() /= 3 .OR. ABS(SB_GetNu() - 0.7_dp) > 1.0e-12_dp) err = 1.0_dp
    CALL GetSingularFaceQuadrature(faceIds, 8, u, v, w, s, nPts, hasRule)
    IF (.NOT. hasRule .OR. nPts <= 0) err = 1.0_dp
    IF (ANY(s(1:nPts) /= s(1:nPts)) .OR. ANY(s(1:nPts) <= 0.0_dp)) &
        err = 1.0_dp
    CheckLifecycleReset = err
  END FUNCTION CheckLifecycleReset

  ! Exact feature-class face quadrature around the nu = 1/2 threshold. For
  ! nu > 1/2 the H(curl) edge trace is L2 and the exact rule is stable; for
  ! nu <= 1/2 the trace product is not integrable, the exact rule changes with
  ! quadrature points, SB_FaceNeedsCutoff must report it, and the graded
  ! cutoff-aware fallback must converge to the cutoff-truncated area.
  REAL(KIND=dp) FUNCTION CheckFaceNuHalfLimit(gxi)
    REAL(KIND=dp), INTENT(IN) :: gxi(0:3,3)
    INTEGER :: faceIds(0:2), vertIds(1), edgeA(1), edgeB(1), nPts, n
    REAL(KIND=dp) :: nuLow, nuHigh, low4, low7, high4, high7, rel
    REAL(KIND=dp) :: faceCoords(3,3), cutoff, exact, sumw, prevRel, relErr
    REAL(KIND=dp), POINTER :: pu(:), pv(:), pw(:), ps(:)
    LOGICAL :: hasRule

    CheckFaceNuHalfLimit = 0.0_dp
    faceIds = [101, 102, 103]
    vertIds = 0
    edgeA(1) = faceIds(0); edgeB(1) = faceIds(1)
    nuLow = 0.4_dp
    nuHigh = 0.6_dp

    ! The required grading power exceeds a 32-bit integer near nu = 1/2.
    CALL SB_SetFeatures(1, 0.5_dp + 1.0e-11_dp, 1, [103], 1, edgeA, edgeB, vertNu=[nuHigh])
    IF (SB_GetMixedGrade() /= 8) CheckFaceNuHalfLimit = 1.0_dp

    CALL SB_SetFeatures(1, nuLow, 0, vertIds, 1, edgeA, edgeB)
    IF (.NOT. SB_FaceNeedsCutoff(faceIds)) THEN
      CheckFaceNuHalfLimit = 1.0_dp
      RETURN
    END IF
    low4 = FaceEdgeTraceIntegral(faceIds, nuLow, 4, gxi)
    low7 = FaceEdgeTraceIntegral(faceIds, nuLow, 7, gxi)
    rel = ABS(low7 - low4) / MAX(ABS(low7), 1.0e-30_dp)
    IF (rel < 0.1_dp) THEN
      CheckFaceNuHalfLimit = 1.0_dp
      RETURN
    END IF

    CALL SB_SetFeatures(1, nuHigh, 0, vertIds, 1, edgeA, edgeB)
    IF (SB_FaceNeedsCutoff(faceIds)) THEN
      CheckFaceNuHalfLimit = 1.0_dp
      RETURN
    END IF
    high4 = FaceEdgeTraceIntegral(faceIds, nuHigh, 4, gxi)
    high7 = FaceEdgeTraceIntegral(faceIds, nuHigh, 7, gxi)
    IF (ABS(high7 - high4) > 1.0e-10_dp * MAX(ABS(high7), 1.0_dp)) THEN
      CheckFaceNuHalfLimit = 1.0_dp
      RETURN
    END IF

    vertIds(1) = 101
    CALL SB_SetFeatures(1, nuLow, 1, vertIds, 0, edgeA, edgeB)
    IF (SB_FaceNeedsCutoff(faceIds)) THEN
      CheckFaceNuHalfLimit = 1.0_dp
      RETURN
    END IF

    vertIds = 0
    edgeA(1) = faceIds(0); edgeB(1) = faceIds(1)
    CALL SB_SetFeatures(1, nuLow, 0, vertIds, 1, edgeA, edgeB)
    faceCoords(:, 1) = [0.0_dp, 0.0_dp, 0.0_dp]
    faceCoords(:, 2) = [1.0_dp, 0.0_dp, 0.0_dp]
    faceCoords(:, 3) = [0.0_dp, 1.0_dp, 0.0_dp]
    cutoff = 1.0e-2_dp
    exact = SQRT(3.0_dp) * (1.0_dp - 2.0_dp * cutoff + cutoff * cutoff)
    prevRel = 0.0_dp
    relErr = 1.0_dp
    DO n = 4, 12, 4
      CALL GetSingularFaceQuadrature(faceIds, n, pu, pv, pw, ps, nPts, &
          hasRule, faceCoords=faceCoords, cutoff=cutoff)
      IF (.NOT. hasRule .OR. nPts <= 0) THEN
        CheckFaceNuHalfLimit = 1.0_dp
        RETURN
      END IF
      sumw = SUM(ps(1:nPts))
      relErr = ABS(sumw - exact) / exact
      IF (n > 4 .AND. relErr > MAX(0.25_dp * prevRel, 1.0e-14_dp)) &
          CheckFaceNuHalfLimit = 1.0_dp
      prevRel = relErr
    END DO
    IF (relErr > 1.0e-10_dp) CheckFaceNuHalfLimit = 1.0_dp
    CALL SB_ClearFeatures()
  END FUNCTION CheckFaceNuHalfLimit

  REAL(KIND=dp) FUNCTION FaceEdgeTraceIntegral(faceIds, nu, nPtsReq, gxi)
    INTEGER, INTENT(IN) :: faceIds(0:2), nPtsReq
    REAL(KIND=dp), INTENT(IN) :: nu, gxi(0:3,3)
    TYPE(SingularDescriptor_t), ALLOCATABLE :: desc(:)
    INTEGER(int64), POINTER :: pMask(:)
    REAL(KIND=dp), POINTER :: pu(:), pv(:), pw(:), ps(:), pForce(:)
    REAL(KIND=dp), ALLOCATABLE :: vals(:,:), curls(:,:)
    REAL(KIND=dp) :: xi(0:3), lam0, lam1, lam2, total
    INTEGER :: nDesc, eStart(0:2), eCnt(0:2), fStart, fCnt, nPts, ipt
    LOGICAL :: hasRule

    CALL SB_EnumerateFaceDescriptors(faceIds, desc, nDesc, eStart, eCnt, &
        fStart, fCnt)
    IF (nDesc <= 0) THEN
      FaceEdgeTraceIntegral = 0.0_dp
      RETURN
    END IF
    ALLOCATE(vals(3, nDesc), curls(3, nDesc))
    CALL GetFeatureFaceQuadrature(faceIds, nPtsReq, pu, pv, pw, ps, nPts, &
        hasRule, pMask, pForce, Piola=.TRUE.)
    total = 0.0_dp
    IF (hasRule .AND. nPts > 0) THEN
      DO ipt = 1, nPts
        lam2 = pv(ipt) / SQRT(3.0_dp)
        lam1 = (pu(ipt) + 1.0_dp - lam2) / 2.0_dp
        lam0 = 1.0_dp - lam1 - lam2
        xi = 0.0_dp
        xi(0) = lam0; xi(1) = lam1; xi(2) = lam2
        CALL SB_EvaluateSingularBasisMasked(desc, nDesc, nu, xi, gxi, &
            pMask(ipt), vals, curls)
        total = total + ps(ipt) * SUM(vals(:, 1)**2)
      END DO
    END IF
    DEALLOCATE(vals, curls)
    FaceEdgeTraceIntegral = total
  END FUNCTION FaceEdgeTraceIntegral

  ! The nu = 1/2 face rule is non-integrable at the edge; it must use the
  ! physical cutoff mapped through the face altitude and stay finite. For the
  ! unit right triangle the omitted reference layer is eta < cutoff.
  REAL(KIND=dp) FUNCTION CheckBoundaryFaceRule()
    INTEGER :: faceIds(0:2), vertIds(1), edgeA(1), edgeB(1), nPts, ip, q
    REAL(KIND=dp), POINTER :: u(:), v(:), w(:), s(:)
    REAL(KIND=dp) :: sumw, exact, cutoff, faceCoords(3,3)
    REAL(KIND=dp) :: err
    LOGICAL :: hasRule

    faceIds = [101, 102, 103]
    vertIds(1) = 0
    edgeA(1) = 101; edgeB(1) = 102
    faceCoords(:, 1) = [0.0_dp, 0.0_dp, 0.0_dp]
    faceCoords(:, 2) = [1.0_dp, 0.0_dp, 0.0_dp]
    faceCoords(:, 3) = [0.0_dp, 1.0_dp, 0.0_dp]
    CALL SB_SetFeatures(1, 0.5_dp, 0, vertIds, 1, edgeA, edgeB)
    err = 0.0_dp
    ! Exceed the 64 cached rules, then revisit the first face after eviction.
    DO q = 0, 65
      faceCoords(2,3) = 1.0_dp + REAL(MOD(q,65),dp) / 64.0_dp
      cutoff = MERGE(1.0e-6_dp, 1.0e-2_dp, q == 1)
      CALL GetSingularFaceQuadrature(faceIds, 32, u, v, w, s, nPts, &
          hasRule, faceCoords=faceCoords, cutoff=cutoff)
      IF (.NOT. hasRule .OR. nPts <= 0) THEN
        CheckBoundaryFaceRule = 1.0_dp
        RETURN
      END IF
      sumw = 0.0_dp
      DO ip = 1, nPts
        IF (s(ip) /= s(ip) .OR. s(ip) <= 0.0_dp .OR. &
            s(ip) > 1.0e30_dp) THEN
          CheckBoundaryFaceRule = 1.0_dp
          RETURN
        END IF
        sumw = sumw + s(ip)
      END DO
      exact = SQRT(3.0_dp) * (1.0_dp - cutoff / faceCoords(2,3))**2
      err = MAX(err, ABS(sumw - exact) / exact)
    END DO
    CheckBoundaryFaceRule = err
  END FUNCTION CheckBoundaryFaceRule

END SUBROUTINE SingularQuadratureCheck

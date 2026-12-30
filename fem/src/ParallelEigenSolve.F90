!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
! *
! * This library is free software; you can redistribute it and/or
! * modify it under the terms of the GNU Lesser General Public
! * License as published by the Free Software Foundation; either
! * version 2.1 of the License, or (at your option) any later version.
! *
! * This library is distributed in the hope that it will be useful,
! * but WITHOUT ANY WARRANTY; without even the implied warranty of
! * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
! * Lesser General Public License for more details.
! *
! * You should have received a copy of the GNU Lesser General Public
! * License along with this library (in file ../LGPL-2.1); if not, write
! * to the Free Software Foundation, Inc., 51 Franklin Street,
! * Fifth Floor, Boston, MA  02110-1301  USA
! *
! *****************************************************************************/
!
!/******************************************************************************
! *
! *  This routine is modified from the arpack examples driver dndrv3 to
! *  suit the needs of ELMER.
! *
! ******************************************************************************
! *
! * \Original Authors
! *     Richard Lehoucq
! *     Danny Sorensen
! *     Chao Yang
! *    Dept. of Computational &
! *    Applied Mathematics
! *    Rice University
! *    Houston, Texas
! *
! * FILE: ndrv3.F   SID: 2.4   DATE OF SID: 4/22/96   RELEASE: 2
! *
! *
! *  Authors: Juha Ruokolainen
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 08 Jun 1997
! *
! *****************************************************************************/

!> \ingroup ElmerLib
!> \{

!----------------------------------------------------------------------------
!> Parallel solver for eigenvalue problems.
!----------------------------------------------------------------------------


MODULE ParallelEigenSolve

  USE Messages
  USE Lists, ONLY : ListGetConstReal, ListGetInteger, ListGetLogical, ListGetString
  USE GeneralUtils, ONLY : seql, I2S
  USE SParIterGlobals
  USE CRSMatrix, ONLY : CRS_ILUT, CRS_IncompleteLU
  USE EigenSolve, ONLY : LinsysFlags_t, InitLinsysFlags, ReuseLinsysSetup, RestoreLinsysFlags, &
      ArpackSetWhich, ArpackParameters, ArpackTolerance, EigenScalingActive, ILULevel, &
      SolveEigenLinsys, ShiftComplexMatrix, GetRitzVector, StandardToOriginalEigenvalues, EigenSystemSorting, &
      ShowArpackProgress, CheckArpackStatus, CheckArpackExtraction, ShowArpackSummary, ShowEigenvalue
  USE MatrixScaling, ONLY : ScaleLinearSystem, BackScaleLinearSystem
  USE ParallelUtils, ONLY : ParallelVector, ParallelInitSolve, ParallelReduction, &
      ParallelMatrixVector, ParallelMatrix, PartitionVector, ParallelUpdateResult

  IMPLICIT NONE

  PRIVATE
  PUBLIC :: ParallelArpackEigenSolve, ParallelArpackEigenSolveComplex

  ! See the module EigenSolve for the general structure of the solvers. Here PARPACK
  ! works with the PN values owned by the partition, while the linear solvers use the
  ! vectors of the partition that include also the N-PN shared values owned by others.

CONTAINS

!------------------------------------------------------------------------------
!> Parallel solution of eigenvalue problems using PARPACK library.
!------------------------------------------------------------------------------
  SUBROUTINE ParallelArpackEigenSolve( Solver, A, N, NEIG, EigValues, EigVectors )
!------------------------------------------------------------------------------
    TYPE(Solver_t), TARGET :: Solver
    TYPE(Matrix_t), POINTER :: A
    INTEGER :: N, NEIG
    COMPLEX(KIND=dp) :: EigValues(:), EigVectors(:,:)
!------------------------------------------------------------------------------
    CHARACTER(*), PARAMETER :: Caller = 'ParallelEigenSolve'
#ifdef USE_ARPACK
    ! Variables of PARPACK
    CHARACTER(LEN=1) :: BMAT
    CHARACTER(LEN=2) :: Which
    INTEGER :: IDO, NEV, NCV, lWORKL, kinfo, IERR, Mode, IPARAM(11), IPNTR(14)
    REAL(KIND=dp) :: SigmaR, SigmaI, TOL
    REAL(KIND=dp), ALLOCATABLE, TARGET :: WORKD(:)
    REAL(KIND=dp), ALLOCATABLE :: RESID(:), WORKL(:), WORKEV(:), D(:,:), V(:,:)
    LOGICAL, ALLOCATABLE :: Choose(:)

    TYPE(ValueList_t), POINTER :: Params
    TYPE(LinsysFlags_t) :: Flags
    TYPE(Matrix_t), POINTER :: PMatrix
    CHARACTER(:), ALLOCATABLE :: Method, DirectMethod
    REAL(KIND=dp), POINTER CONTIG :: x(:), y(:), b(:)
    REAL(KIND=dp), ALLOCATABLE, TARGET :: Solution(:), SolutionIm(:), ForceVector(:), Residual(:)
    REAL(KIND=dp), ALLOCATABLE :: Vr(:), Vi(:), LumpedMass(:)
    INTEGER :: i, PN, iter, istat, Perm(NEIG)
    LOGICAL :: Found, NewSystem
!------------------------------------------------------------------------------
    Params => Solver % Values

    ALLOCATE( Solution(N), SolutionIm(N), ForceVector(N), Residual(N), STAT=istat )
    IF ( istat /= 0 ) CALL Fatal( Caller, 'Memory allocation error.' )
    Solution    = 0.0_dp
    ForceVector = 0.0_dp
    Residual    = 0.0_dp

    CALL ParallelInitSolve( A, Solution, ForceVector, Residual )

    PMatrix => ParallelMatrix(A)
    PN = PMatrix % NumberOfRows

    ! Set up PARPACK:
    ! ---------------
    NCV = ListGetInteger( Params, 'Eigen System Lanczos Vectors', Found )
    IF ( .NOT. Found ) NCV = 3*NEIG + 1

    IF ( NCV <= NEIG ) THEN
      CALL Fatal( Caller, 'Number of Lanczos vectors must exceed the number of eigenvalues.' )
    END IF

    lWORKL = 3*NCV**2 + 6*NCV
    TOL = ArpackTolerance( Params )
    CALL ArpackSetWhich( Params, A % Lumped, Mode, Which )
    IPARAM = ArpackParameters( Params, Mode )
    IPNTR = 0
    BMAT = 'G'
    ! ARPACK may increase NEV in order not to split a complex conjugate pair:
    NEV = NEIG

    ALLOCATE( WORKD(3*N), RESID(N), WORKL(lWORKL), D(NCV,2), &
        WORKEV(3*NCV), V(PN,NCV), Choose(NCV), Vr(PN), Vi(PN), STAT=istat )
    IF ( istat /= 0 ) CALL Fatal( Caller, 'Memory allocation error.' )
    V = 0.0_dp
    ! The first initial guess is read from WORKD before PARPACK has set it:
    WORKD = 0.0_dp

    ! Set up the linear system (A-sigma*M), not needed with a lumped mass matrix:
    ! ---------------------------------------------------------------------------
    CALL InitLinsysFlags( Params, Flags )

    Method = ListGetString( Params, 'Linear System Solver', Found )
    DirectMethod = ListGetString( Params, 'Linear System Direct Method', Found )

    SigmaR = 0.0_dp
    SigmaI = 0.0_dp
    IF ( .NOT. A % Lumped ) THEN
      SigmaR = ListGetConstReal( Params, 'Eigen System Shift', Found )
      IF ( SigmaR /= 0.0_dp ) A % Values = A % Values - SigmaR * A % MassValues

      IF ( Method == 'direct' .AND. DirectMethod /= 'mumps' ) Found = CRS_ILUT( A, 0.0_dp )
      IF ( Method /= 'direct' .OR. DirectMethod /= 'mumps' ) CALL CreatePreconditioner()
    ELSE
      ! The diagonal mass matrix is the product with a vector of ones, which sums
      ! also the contributions of the other partitions:
      ALLOCATE( LumpedMass(PN) )
      Vr = 1.0_dp
      CALL ParallelMatrixVector( A, Vr, LumpedMass, .FALSE., .TRUE. )
    END IF

    IF ( .NOT. ASSOCIATED( A % RHS ) ) THEN
      ALLOCATE( A % RHS(N) )
      A % RHS = 0.0_dp
    END IF

    ! Main loop (reverse communication):
    ! ----------------------------------
    IDO = 0
    kinfo = 0     ! start from a random vector
    iter = 0
    NewSystem = .TRUE.

    DO WHILE( ido /= 99 )

      IF ( A % Symmetric ) THEN
        CALL PDSAUPD( A % Comm, ido, BMAT, PN, Which, NEV, TOL, RESID, NCV, V, PN, &
            IPARAM, IPNTR, WORKD, WORKL, lWORKL, kinfo )
      ELSE
        CALL PDNAUPD( A % Comm, ido, BMAT, PN, Which, NEV, TOL, RESID, NCV, V, PN, &
            IPARAM, IPNTR, WORKD, WORKL, lWORKL, kinfo )
      END IF

      SELECT CASE( ido )
      CASE( -1, 1 )
        ! y = OP*x
        CALL ShowArpackProgress( Caller, iter, Level=5 )
        x => WORKD( IPNTR(1) : IPNTR(1)+PN-1 )
        y => WORKD( IPNTR(2) : IPNTR(2)+PN-1 )

        IF ( A % Lumped ) THEN
          CALL ParallelMatrixVector( A, x, y, .FALSE. )
          x = y       ! required by PDSAUPD in mode 2
          ! The rows of Dirichlet conditions have no mass, and the values are zero:
          y = 0.0_dp
          WHERE( LumpedMass /= 0.0_dp ) y = x / LumpedMass
        ELSE
          IF ( ido == -1 ) THEN
            CALL ParallelMatrixVector( A, x, y, .FALSE., .TRUE. )
            x = y
            b => x
          ELSE
            b => WORKD( IPNTR(3) : IPNTR(3)+PN-1 )
          END IF

          CALL PartitionVector( A, Solution, y )
          CALL PartitionVector( A, ForceVector, b )

          CALL SolveEigenLinsys( Method, A, Solution, ForceVector, Solver, &
              NewSystem, .TRUE., Caller )

          CALL ParallelInitSolve( A, Solution, ForceVector, Residual )
          CALL ParallelVector( A, y, Solution )
        END IF

      CASE( 2 )
        ! y = M*x
        x => WORKD( IPNTR(1) : IPNTR(1)+PN-1 )
        y => WORKD( IPNTR(2) : IPNTR(2)+PN-1 )
        IF ( A % Lumped ) THEN
          y = x * LumpedMass
        ELSE
          CALL ParallelMatrixVector( A, x, y, .FALSE., .TRUE. )
        END IF
      END SELECT

      IF ( NewSystem .AND. ido /= 2 ) THEN
        CALL ReuseLinsysSetup( Params )
        NewSystem = .FALSE.
      END IF
    END DO

    CALL RestoreLinsysFlags( Params, Flags )

    ! Extract the eigenvalues to D and the eigenvectors to V:
    ! -------------------------------------------------------
    D = 0.0_dp
    IF ( A % Symmetric ) THEN
      CALL CheckArpackStatus( Caller, 'PDSAUPD', kinfo )
      CALL PDSEUPD( A % Comm, .TRUE., 'A', Choose, D, V, PN, SigmaR, &
          BMAT, PN, Which, NEV, TOL, RESID, NCV, V, PN, &
          IPARAM, IPNTR, WORKD, WORKL, lWORKL, IERR )
      CALL CheckArpackExtraction( Caller, 'PDSEUPD', IERR )
    ELSE
      CALL CheckArpackStatus( Caller, 'PDNAUPD', kinfo )
      CALL PDNEUPD( A % Comm, .TRUE., 'A', Choose, D, D(1,2), V, PN, SigmaR, SigmaI, WORKEV, &
          BMAT, PN, Which, NEV, TOL, RESID, NCV, V, PN, &
          IPARAM, IPNTR, WORKD, WORKL, lWORKL, IERR )
      CALL CheckArpackExtraction( Caller, 'PDNEUPD', IERR )
    END IF

    CALL ShowArpackSummary( Caller, NEIG, TOL, iter, IPARAM )

    ! Return to the original matrix:
    ! ------------------------------
    IF ( SigmaR /= 0.0_dp ) A % Values = A % Values + SigmaR * A % MassValues

    ! Sort the eigenvalues, and copy the eigenpairs to Elmer structures:
    ! ------------------------------------------------------------------
    EigValues(1:NEIG) = CMPLX( D(1:NEIG,1), D(1:NEIG,2), KIND=dp )
    CALL EigenSystemSorting( Params, NEIG, Perm, EigValues )

    DO i=1,NEIG
      CALL ShowEigenvalue( Caller, i, EigValues(i) )

      CALL GetRitzVector( D, V, Perm(i), Vr, Vi )

      ! ParallelUpdateResult takes the owned values from TmpXVec
      Residual = 0.0_dp
      Solution = 0.0_dp
      A % ParMatrix % SplittedMatrix % TmpXVec(1:PN) = Vr
      CALL ParallelUpdateResult( A, Solution, Residual )

      SolutionIm = 0.0_dp
      A % ParMatrix % SplittedMatrix % TmpXVec(1:PN) = Vi
      CALL ParallelUpdateResult( A, SolutionIm, Residual )

      EigVectors(i,1:N) = CMPLX( Solution, SolutionIm, KIND=dp )
    END DO
    CALL Info( Caller, '--------------------------------', Level=4 )

  CONTAINS

    SUBROUTINE CreatePreconditioner()
      CHARACTER(:), ALLOCATABLE :: str
      LOGICAL :: Stat

      str = ListGetString( Params, 'Linear System Preconditioning', Stat )
      IF ( str == 'ilut' ) THEN
        Stat = CRS_ILUT( PMatrix, ListGetConstReal( Params, 'Linear System ILUT Tolerance' ) )
      ELSE IF ( SEQL( str, 'ilu' ) ) THEN
        PMatrix % Cholesky = ListGetLogical( Params, 'Linear System Symmetric ILU', Stat )
        Stat = CRS_IncompleteLU( PMatrix, ILULevel(str), Params )
      END IF
    END SUBROUTINE CreatePreconditioner
#else
    CALL Fatal( Caller, 'Arpack Eigen System Solver not available.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE ParallelArpackEigenSolve
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Parallel solution of eigenvalue problems using PARPACK library,
!> complex-valued version. The structure follows ArpackEigenSolveComplex.
!------------------------------------------------------------------------------
  SUBROUTINE ParallelArpackEigenSolveComplex( Solver, Matrix, N, NEIG, EigValues, EigVectors )
!------------------------------------------------------------------------------
    TYPE(Solver_t), TARGET :: Solver
    TYPE(Matrix_t), POINTER :: Matrix
    INTEGER :: N, NEIG                      !< N is the number of complex-valued unknowns
    COMPLEX(KIND=dp) :: EigValues(:), EigVectors(:,:)
!------------------------------------------------------------------------------
    CHARACTER(*), PARAMETER :: Caller = 'ParallelArpackEigenSolveComplex'
#ifdef USE_ARPACK
    ! Variables of PARPACK
    CHARACTER(LEN=1) :: BMAT
    CHARACTER(LEN=2) :: Which
    INTEGER :: IDO, NCV, lWORKL, kinfo, IERR, Mode, IPARAM(11), IPNTR(14)
    COMPLEX(KIND=dp) :: Sigma
    REAL(KIND=dp) :: TOL
    COMPLEX(KIND=dp), ALLOCATABLE, TARGET :: WORKD(:), Mx(:)
    COMPLEX(KIND=dp), ALLOCATABLE :: RESID(:), WORKL(:), WORKEV(:), D(:), V(:,:)
    REAL(KIND=dp), ALLOCATABLE :: RWORK(:)
    LOGICAL, ALLOCATABLE :: Choose(:)

    TYPE(ValueList_t), POINTER :: Params
    TYPE(LinsysFlags_t) :: Flags
    TYPE(Matrix_t), POINTER :: PMatrix
    CHARACTER(:), ALLOCATABLE :: Method
    COMPLEX(KIND=dp), POINTER CONTIG :: x(:), y(:), b(:)
    REAL(KIND=dp), ALLOCATABLE, TARGET :: Residual(:), Solution(:), ForceVector(:)
    INTEGER, ALLOCATABLE :: Owned(:)
    INTEGER :: i, j, p, PN, iter, istat, Perm(NEIG)
    LOGICAL :: Found, NewSystem, ScaleSystem, StandardForm, NullifyGuess
!------------------------------------------------------------------------------
    CALL Info( Caller, 'Parallel eigen system solution with complex matrices!', Level=6 )

    Params => Solver % Values

    IF ( Matrix % Lumped ) THEN
      CALL Warn( Caller, 'No implementation for a lumped matrix in Mode 2' )
    END IF

    ALLOCATE( Residual(2*N), Solution(2*N), ForceVector(2*N), STAT=istat )
    IF ( istat /= 0 ) CALL Fatal( Caller, 'Memory allocation error.' )
    Solution    = 0.0_dp
    ForceVector = 1.0_dp
    Residual    = 0.0_dp

    CALL ParallelInitSolve( Matrix, Solution, ForceVector, Residual )

    PMatrix => ParallelMatrix(Matrix)
    PN = PMatrix % NumberOfRows / 2

    ! Set up PARPACK:
    ! ---------------
    NCV = NumberOfLanczosVectors()
    lWORKL = 3*NCV**2 + 5*NCV
    TOL = ArpackTolerance( Params )
    CALL ArpackSetWhich( Params, .FALSE., Mode, Which )
    BMAT = 'G'

    ! The generalized mode of ARPACK uses the M-inner product and so needs M to be
    ! Hermitian positive semidefinite. If this cannot be guaranteed, use instead the
    ! Euclidean inner product and apply ARPACK to the standard eigenvalue problem
    ! for OP = inv(A-sigma*M)*M.
    StandardForm = ListGetLogical( Params, 'Eigen System Standard Form', Found )
    IF ( StandardForm ) THEN
      BMAT = 'I'
      Mode = 1
    END IF
    CALL Info( Caller, 'The ARPACK routine pznaupd will be called in mode '//I2S(Mode), Level=12 )
    IPARAM = ArpackParameters( Params, Mode )
    IPNTR = 0

    ! PZNEUPD can return more than NEIG values, if there is a tie in the selection criterion
    ! at the boundary (e.g. a split complex conjugate pair), so D must be larger than NEIG:
    ALLOCATE( WORKD(3*PN), RESID(PN), WORKL(lWORKL), WORKEV(2*NCV), D(NCV), V(PN,NCV), &
        RWORK(NCV), Choose(NCV), Mx(PN), STAT=istat )
    IF ( istat /= 0 ) CALL Fatal( Caller, 'Memory allocation error.' )
    WORKEV = 0.0_dp
    ! The first initial guess is read from WORKD before PARPACK has set it:
    WORKD = 0.0_dp

    ! Set up the linear system (A-sigma*M):
    ! -------------------------------------
    CALL InitLinsysFlags( Params, Flags )

    ScaleSystem = EigenScalingActive( Params, Caller )

    Method = ListGetString( Params, 'Linear System Solver', Found )
    IF ( .NOT. Found ) Method = 'direct'
    NullifyGuess = ListGetLogical( Params, 'Linear System Nullify Guess', Found )

    Sigma = CMPLX( ListGetConstReal( Params, 'Eigen System Shift', Found ), &
        ListGetConstReal( Params, 'Eigen System Shift Im', Found ), KIND=dp )
    IF ( ABS(Sigma) > AEPS ) CALL ShiftComplexMatrix( Matrix, -Sigma )

    IF ( ScaleSystem ) CALL ScaleLinearSystem( Solver, Matrix, Shift = Sigma )

    ! The parallel matrix holds a copy of the values. Update it so that the shifted
    ! and scaled matrices are used in the matrix-vector products:
    CALL ParallelInitSolve( Matrix, Solution, ForceVector, Residual )

    IF ( .NOT. ASSOCIATED( Matrix % RHS ) ) THEN
      ALLOCATE( Matrix % RHS(2*N) )
      Matrix % RHS = 0.0_dp
    END IF

    ! The complex-valued unknowns owned by this partition, in the order used by PARPACK:
    Owned = PACK( [ (i, i=1,N) ], [ (Matrix % ParallelInfo % NeighbourList(2*i-1) % &
        Neighbours(1) == ParEnv % MyPE, i=1,N) ] )

    ! Main loop (reverse communication):
    ! ----------------------------------
    IDO = 0
    kinfo = 0     ! start from a random vector
    iter = 0
    NewSystem = .TRUE.

    DO WHILE( ido /= 99 )

      CALL PZNAUPD( Matrix % Comm, ido, BMAT, PN, Which, NEIG, TOL, RESID, NCV, V, PN, &
          IPARAM, IPNTR, WORKD, WORKL, lWORKL, RWORK, kinfo )

      SELECT CASE( ido )
      CASE( -1, 1 )
        ! y = OP*x
        CALL ShowArpackProgress( Caller, iter, Level=5 )
        x => WORKD( IPNTR(1) : IPNTR(1)+PN-1 )
        y => WORKD( IPNTR(2) : IPNTR(2)+PN-1 )

        IF ( ido == -1 .OR. StandardForm ) THEN
          CALL ComplexParallelMassVector( Matrix, x, Mx )
          b => Mx
        ELSE
          b => WORKD( IPNTR(3) : IPNTR(3)+PN-1 )
        END IF

        ! Map the owned values to the local real-valued vectors of the partition
        ! (the right-hand side vanishes at the dofs owned by other partitions):
        ForceVector = 0.0_dp
        Solution    = 0.0_dp
        DO j=1,SIZE(Owned)
          i = Owned(j)
          ForceVector(2*i-1) = REAL( b(j) )
          ForceVector(2*i)   = AIMAG( b(j) )
          IF ( .NOT. NullifyGuess ) THEN
            Solution(2*i-1) = REAL( y(j) )
            Solution(2*i)   = AIMAG( y(j) )
          END IF
        END DO

        CALL SolveEigenLinsys( Method, Matrix, Solution, ForceVector, Solver, &
            NewSystem, .TRUE., Caller )

        DO j=1,SIZE(Owned)
          i = Owned(j)
          y(j) = CMPLX( Solution(2*i-1), Solution(2*i), KIND=dp )
        END DO

      CASE( 2 )
        ! y = M*x
        x => WORKD( IPNTR(1) : IPNTR(1)+PN-1 )
        y => WORKD( IPNTR(2) : IPNTR(2)+PN-1 )
        CALL ComplexParallelMassVector( Matrix, x, y )
      END SELECT

      IF ( NewSystem .AND. ido /= 2 ) THEN
        CALL ReuseLinsysSetup( Params )
        NewSystem = .FALSE.
      END IF
    END DO

    CALL RestoreLinsysFlags( Params, Flags )
    CALL CheckArpackStatus( Caller, 'PZNAUPD', kinfo )

    ! Extract the eigenvalues to D and the eigenvectors to V:
    ! -------------------------------------------------------
    CALL PZNEUPD( Matrix % Comm, .TRUE., 'A', Choose, D, V, PN, Sigma, WORKEV, &
        BMAT, PN, Which, NEIG, TOL, RESID, NCV, V, PN, &
        IPARAM, IPNTR, WORKD, WORKL, lWORKL, RWORK, IERR )
    CALL CheckArpackExtraction( Caller, 'PZNEUPD', IERR )

    IF ( StandardForm ) CALL StandardToOriginalEigenvalues( D(1:NEIG), Sigma )

    CALL ShowArpackSummary( Caller, NEIG, TOL, iter, IPARAM )

    ! Sort the eigenvalues, and copy the eigenpairs to Elmer structures:
    ! ------------------------------------------------------------------
    EigValues(1:NEIG) = D(1:NEIG)
    CALL EigenSystemSorting( Params, NEIG, Perm, EigValues )

    EigVectors = CMPLX( 0.0_dp, 0.0_dp, KIND=dp )
    DO i=1,NEIG
      CALL ShowEigenvalue( Caller, i, EigValues(i) )

      ! ParallelUpdateResult takes the owned values from TmpXVec
      p = Perm(i)
      DO j=1,PN
        Matrix % ParMatrix % SplittedMatrix % TmpXVec(2*j-1) = REAL( V(j,p) )
        Matrix % ParMatrix % SplittedMatrix % TmpXVec(2*j)   = AIMAG( V(j,p) )
      END DO
      CALL ParallelUpdateResult( Matrix, Solution, Residual )

      DO j=1,N
        EigVectors(i,j) = CMPLX( Solution(2*j-1), Solution(2*j), KIND=dp )
      END DO
    END DO

    ! Return to the original matrix. Note that EigVectors need not be the same
    ! array as Solver % Variable % EigenVectors:
    ! ------------------------------------------------------------------------
    IF ( ScaleSystem ) CALL BackScaleLinearSystem( Solver, Matrix, EigenVectors = EigVectors )

    IF ( ABS(Sigma) > AEPS ) CALL ShiftComplexMatrix( Matrix, Sigma )

    IF ( ListGetLogical( Params, 'Eigen System Compute Residuals', Found ) ) THEN
      CALL Warn( Caller, 'Eigen System Compute Residuals is not yet available in parallel' )
    END IF
    CALL Info( Caller, '--------------------------------', Level=4 )

    CALL Info( Caller, 'Finished eigen system solution!', Level=8 )

  CONTAINS

    !> PZNEUPD checks NCV against the local size PN (ncv > n gives ierr = -3), so NCV
    !> is limited by the smallest partition. It seems that this check should be
    !> corrected on PARPACK side, but now we just inform what can go wrong. PZNEUPD
    !> also requires NCV >= NEIG+2.
    FUNCTION NumberOfLanczosVectors() RESULT( NCV )
      INTEGER :: NCV
      INTEGER :: MinPN
      LOGICAL :: Given

      MinPN = ParallelReduction( PN, 1 )
      NCV = ListGetInteger( Params, 'Eigen System Lanczos Vectors', Given )

      IF ( Given ) THEN
        IF ( NCV > MinPN ) THEN
          CALL Fatal( Caller, 'Eigen System Lanczos Vectors ('//I2S(NCV)// &
              ') exceeds the size of the smallest partition ('//I2S(MinPN)// &
              '), which PARPACK (pzneupd) does not allow' )
        END IF
      ELSE
        NCV = MIN( 3*NEIG + 1, MinPN )
        IF ( NCV < 3*NEIG + 1 ) THEN
          CALL Warn( Caller, 'Default number of Lanczos vectors reduced from '// &
              I2S(3*NEIG+1)//' to '//I2S(NCV)//' by the size of the smallest partition' )
          CALL Warn( Caller, 'Convergence may suffer, consider fewer or better balanced partitions' )
        END IF
      END IF

      IF ( NCV <= NEIG + 1 ) THEN
        IF ( .NOT. Given .AND. NCV == MinPN ) THEN
          CALL Fatal( Caller, 'Smallest partition ('//I2S(MinPN)// &
              ' rows) is too small for '//I2S(NEIG)//' eigenvalues, NCV >= NEIG+2 is needed' )
        ELSE
          CALL Fatal( Caller, 'Number of Lanczos vectors must be at least '// &
              'the number of eigenvalues plus two.' )
        END IF
      END IF
    END FUNCTION NumberOfLanczosVectors
#else
    CALL Fatal( Caller, 'Arpack Eigen System Solver not available.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE ParallelArpackEigenSolveComplex
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Compute y = M x with the complex-valued mass matrix M of the matrix structure A,
!> for the vectors of the owned values.
!------------------------------------------------------------------------------
  SUBROUTINE ComplexParallelMassVector( A, x, y )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), POINTER :: A
    COMPLEX(KIND=dp) CONTIG :: x(:), y(:)
!------------------------------------------------------------------------------
    INTEGER :: i, n
    ! Real-valued work vectors kept between calls; reallocated only when
    ! the current size is not enough
    REAL(KIND=dp), ALLOCATABLE, SAVE :: xr(:), yr(:)
!------------------------------------------------------------------------------
    ! The (square) matrix maps vectors of the same size
    n = SIZE(x)
    IF ( SIZE(y) /= n ) THEN
      CALL Fatal( 'ComplexParallelMassVector', 'Vectors x and y must be of the same size' )
    END IF

    IF ( ALLOCATED(xr) ) THEN
      IF ( SIZE(xr) < 2*n ) DEALLOCATE( xr, yr )
    END IF
    IF ( .NOT. ALLOCATED(xr) ) ALLOCATE( xr(2*n), yr(2*n) )

    DO i=1,n
      xr(2*i-1) = REAL( x(i) )
      xr(2*i)   = AIMAG( x(i) )
    END DO

    yr(1:2*n) = 0.0_dp
    CALL ParallelMatrixVector( A, xr(1:2*n), yr(1:2*n), .FALSE., .TRUE. )

    DO i=1,n
      y(i) = CMPLX( yr(2*i-1), yr(2*i), KIND=dp )
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE ComplexParallelMassVector
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
END MODULE ParallelEigenSolve
!------------------------------------------------------------------------------


!> \}

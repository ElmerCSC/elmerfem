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
! *  Authors: Juha Ruokolainen
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 2001
! *
! *****************************************************************************/

!> \ingroup ElmerLib
!> \{

!-----------------------------------------------------------------------------
!> Module containing the smoothers used in multigrid solvers.
!-----------------------------------------------------------------------------

MODULE Smoothers

  IMPLICIT NONE

CONTAINS

!------------------------------------------------------------------------------
    FUNCTION MGSmooth( Solver, A, Mesh, x, b, r, Level, DOFs, &
        PreSmooth, LowestSmooth, CF, SkipMask ) RESULT(RNorm)
!------------------------------------------------------------------------------
      USE CRSMatrix
      USE Lists
      USE SParIterGlobals, ONLY : ParEnv
      USE SParIterComm, ONLY : SParIterActiveBarrier
      USE ParallelUtils, ONLY : ParallelReduction, ParallelVector, &
          ParallelNorm, ParallelMatrixVector, ParallelMatrixVectorC, &
          ParallelMatrix, ParallelSumVector, ParallelDot, ParallelCNorm, &
          ParallelCDotu, ParallelUpdateResult, ParallelUpdateSolve
      USE MatrixScaling, ONLY : RowwiseOneNorms
      !  USE GeneralUtils, ONLY : ComplexValues, GetVarName

      IMPLICIT NONE

      TYPE(Solver_t) :: Solver
      TYPE(Matrix_t), POINTER :: A
      TYPE(Mesh_t) :: Mesh
      INTEGER :: Level, DOFs
      REAL(KIND=dp), TARGET CONTIG :: x(:),b(:),r(:)
      REAL(KIND=dp) :: RNorm, rphi=5.0_dp
      LOGICAL, OPTIONAL :: PreSmooth, LowestSmooth
      INTEGER, OPTIONAL :: CF(:)
      LOGICAL, OPTIONAL :: SkipMask(:)
!------------------------------------------------------------------------------
      CHARACTER(:), ALLOCATABLE :: IterMethod
      LOGICAL :: Parallel, Found, Lowest, Pre, DoIt
      LOGICAL, SAVE :: ObsoleteWarned = .FALSE.
      TYPE(Matrix_t), POINTER :: M
      INTEGER :: i, j, k, n, Rounds, InvLevel, me
      INTEGER, POINTER :: Iters(:)
      REAL(KIND=dp), POINTER CONTIG :: Mx(:),Mb(:),Mr(:)
      REAL(KIND=dp) :: Omega, Bnorm, TOL
      REAL(KIND=dp), POINTER :: TmpArray(:,:)
      REAL(KIND=dp), ALLOCATABLE :: Q(:), Z(:), Ri(:), T(:), &
             T1(:), T2(:), S(:), V(:), Pr(:), dx(:),diag(:),invdiag(:), &
             L1InvDiag(:), L1Long(:)
!------------------------------------------------------------------------------
      TYPE( IfLColsT), POINTER :: IfL, IfO
      INTEGER :: row
      TYPE (BasicMatrix_t), POINTER :: CurrIf

      REAL(KIND=dp) :: l1,ln
      COMPLEX(KIND=dp) :: l1c,lnc
!      SAVE Z, Pr, Q, Ri, T, T1, T2, S, V
!------------------------------------------------------------------------------


      Parallel = ( ParEnv % PEs > 1 )

      IF ( .NOT. Parallel ) THEN
        M  => A
        Mx => x
        Mb => b
        Mr => r
        n = A % NumberOfRows
        ALLOCATE(Diag(n), InvDiag(n))
        Diag = A % Values(A % Diag)
      ELSE
        CALL ParallelUpdateSolve( A,x,r )
        M => ParallelMatrix( A, Mx, Mb, Mr )
        n = M % NumberOfRows
        ALLOCATE(Diag(n), InvDiag(n))

        Diag = M % Values(M % Diag)
        ! allocate & polulate M % rhs aka Mb if needed, instead of silent zero.
        IF(.NOT. ASSOCIATED(Mb)) THEN
          ALLOCATE(M % rhs(n))
          Mb => M % rhs
        END IF
        CALL ParallelVector( A, Mb, b )
      END IF

      WHERE (Diag /= 0.0_dp)
        InvDiag = 1.0_dp / Diag
      ELSEWHERE
        InvDiag = 0.0_dp
      END WHERE

#if 0
      ! Just for debugging...
      DO i=1,n
        j = A % Cols(A % Diag(i))
        IF(i/=j) THEN
          CALL Fatal('MGSmooth','Matrix Diag does not point to diag: '//I2S(i)//', '//I2S(j))
        END IF
      END DO
#endif

      ! If we have a MG algo then the Smoother count order is reversed.
      ! The other use case is, for example, "Prec Solvers" where the
      ! smoother count order is maintained.
      IF( Solver % MultiGridTotal > 0 ) THEN
        InvLevel = MAX(1,1 + Solver % MultiGridTotal - Level)
      ELSE
        InvLevel = Level
      END IF

      Lowest = .FALSE.
      IF( PRESENT( LowestSmooth ) ) Lowest = LowestSmooth

      Pre = .FALSE.
      IF( PRESENT( PreSmooth ) ) Pre = PreSmooth

      Rounds = 0
      IF(Lowest) THEN
        Rounds = ListGetInteger( Solver % Values,'MG Lowest Smoothing Iterations',Found)
      ELSE IF( Pre ) THEN
        Iters => ListGetIntegerArray( Solver % Values,'MG Pre Smoothing Iterations',Found)
        IF(Found) THEN
          Rounds = Iters(MIN(InvLevel,SIZE(Iters)))
        ELSE
          Rounds = 1
        END IF
      ELSE
        Iters => ListGetIntegerArray( Solver % Values,'MG Post Smoothing Iterations',Found)
        IF(Found) THEN
          Rounds = Iters(MIN(InvLevel,SIZE(Iters)))
        ELSE
          Rounds = 1
        END IF
      END IF

      IF( Rounds <= 0 ) THEN
        CALL Info('MGSmooth','Zero smoothing rounds given, doing nothing.')
        GOTO 10
      END IF

!      Smoothing iterative method:
!      ---------------------------
      IF( Lowest )THEN
        IterMethod = ListGetString( Solver % Values, 'MG Lowest Smoother', Found )
      ELSE
        Found = .FALSE.
      END IF
      IF(.NOT. Found) THEN
        IterMethod = ListGetString( Solver % Values, 'MG Smoother', Found )
      END IF
      IF ( .NOT. Found ) THEN
        IterMethod = ListGetString( Solver % Values, 'Linear System Iterative Method', Found )
      END IF

      IF ( .NOT. Found ) THEN
        IF( DOFs == 1) THEN
          IterMethod = 'sgs'
        ELSE
          IterMethod = 'bsgs'
        END IF
      END IF

      ! The damped versions have been merged into the basic ones. The damping parameter
      ! is given by "MG Smoother Relaxation Factor" for 'jacobi' and 'sgs' as well.
      ! The name may come from several keywords and namespaces, so it is not written back
      ! to the list. Warn only once instead.
      IF( IterMethod == 'wjacobi' .OR. IterMethod == 'wsgs' ) THEN
        IF( .NOT. ObsoleteWarned ) THEN
          CALL Warn('MGSmooth','Smoother option "'//TRIM(IterMethod)//'" is obsolete, dropping the "w"!')
          ObsoleteWarned = .TRUE.
        END IF
        IterMethod = IterMethod(2:)
      END IF
      
      ! The single precision copy of the matrix values exists, but not all smoothers can use it!
      IF( ASSOCIATED( M % Values4 ) ) THEN
        SELECT CASE( IterMethod )
        CASE( 'sgs', 'jacobi', 'csgs', 'cjacobi' )
          CONTINUE
        CASE DEFAULT
          CALL Warn('MGSmooth','Single precision matrix requested by "MG Smoother Single Precision" &
              &but smoother "'//TRIM(IterMethod)//'" has no single precision version, &
              &using double precision')
        END SELECT
      END IF

      IF( IterMethod == 'direct1d' .OR. IterMethod == 'psgs' ) THEN
        IF( .NOT. PRESENT( CF ) ) THEN
          CALL Fatal('MGSmooth','Smoother requires CF clustering info: '//TRIM(IterMethod))
        END IF
      END IF

      ! The internal smoothers skip the interface rows, which a Gauss-Seidel
      ! cannot update without communication, and never exchange them. On their
      ! own they therefore leave those rows untouched on every partition but the
      ! one that owns them, and the preconditioner stops reducing the residual.
      ! They are meant as the second half of the composite smoothers, whose
      ! Jacobi part sweeps the interface over the owned-rows matrix.
      IF( Parallel .AND. IterMethod == 'icsgs' ) THEN
        CALL Fatal('MGSmooth','Smoother "'//TRIM(IterMethod)//'" only smooths the &
            &rows owned by the partition, use "cjacobi+isgs" in parallel')
      END IF

      TOL = ListGetConstReal( Solver % Values, 'MG Smoother Reduction TOL',Found)

      TmpArray => ListGetConstRealArray(Solver % Values,'MG Smoother Relaxation Factor',Found)
      IF( ASSOCIATED(TmpArray)) THEN
        Omega = TmpArray(MIN(InvLevel,SIZE(TmpArray,1)),1)
      ELSE
        Omega = 1.0d0
      END IF

      IF( Pre ) THEN
        CALL Info('MGSmooth','Applying pre-smoother: '//TRIM(IterMethod), Level=10 )
      ELSE
        CALL Info('MGSmooth','Applying post-smoother: '//TRIM(IterMethod), Level=10 )
      END IF

      ! L1-Jacobi: scale by the row's L1-norm (sum of |A_ij|) instead of the
      ! plain diagonal.
      DoIt = ( INDEX(IterMethod,'l1jacobi') > 0 )
      IF( DoIt ) THEN
        ALLOCATE( L1Long(A % NumberOfRows), L1InvDiag(n) )
        CALL RowwiseOneNorms( A, L1Long, .FALSE., Parallel )
        IF( Parallel ) THEN
          CALL ParallelVector( A, L1InvDiag, L1Long )
        ELSE
          L1InvDiag = L1Long
        END IF
        DEALLOCATE( L1Long )
        WHERE( L1InvDiag /= 0.0_dp )
          L1InvDiag = 1.0_dp / L1InvDiag
        ELSEWHERE
          L1InvDiag = 0.0_dp
        END WHERE
      END IF

      IF( INDEX(IterMethod,'masked') > 0 ) THEN
        IF(.NOT. PRESENT(SkipMask)) THEN
          CALL Fatal('MGSmooth','"masked" smoother requires SkipMask to be present!')
        END IF
      END IF


      ! We may use the InvDiag to enforce a mask in all routines using InvDiag.
      ! This is more efficient than having extra IF statement and minimizes code.
      IF(PRESENT(SkipMask)) THEN
        j = 0
        DO i=1,A % NumberOfRows
          IF( Parallel ) THEN
            ! For parallel problems the size of InvDiag is short while SkipMask is always long
            IF ( A % ParallelInfo % Neighbourlist(i) % Neighbours(1) /= Parenv % Mype ) CYCLE
          END IF
          j=j+1
          IF(SkipMask(i)) THEN
            InvDiag(j) = 0.0_dp
            IF(DoIt) L1InvDiag(j) = 0.0_dp
          END IF
        END DO
      END IF


      SELECT CASE( IterMethod )
      CASE( 'jacobi' )
        ! Damped Jacobi. The damping parameter Omega is given by the keyword
        ! "MG Smoother Relaxation Factor" and is one by default, which is the
        ! plain Jacobi iteration.
        IF( ASSOCIATED( M % Values4 ) ) THEN
          CALL Jacobi4( n, A, M, Mx, Mb, Mr, Omega, Rounds )
        ELSE
          CALL Jacobi( n, A, M, Mx, Mb, Mr, Omega, Rounds )
        END IF

      CASE( 'gs' )
        CALL GS( n, A, M, Mx, Mb, Mr, Rounds )

      CASE( 'bgs' )
        CALL BGS( n, A, M, Mx, Mb, Mr, DOFs, Rounds )

      CASE( 'sgs' )
        ! Damped symmetric Gauss-Seidel. The damping parameter Omega is given by the
        ! keyword "MG Smoother Relaxation Factor" and is one by default, which is
        ! the plain symmetric Gauss-Seidel iteration.
        IF( ASSOCIATED( M % Values4 ) ) THEN
          CALL SGS4( n, A, M, Mx, Mb, Mr, Omega, Rounds )
        ELSE
          CALL SGS( n, A, M, Mx, Mb, Mr, Omega, Rounds )
        END IF

      CASE( 'isgs' )
        CALL InternalSGS( n, A, M, x, b, r, Rounds, SkipMask )

      CASE( 'icsgs' )
        CALL InternalComplexSGS( n, A, M, x, b, r, Omega, Rounds)

      CASE( 'jacobi+isgs' )
        CALL Jacobi( n, A, M, Mx, Mb, Mr, Omega, Rounds )
        IF(Parallel) CALL ParallelUpdateResult(A,x,r)

        CALL InternalSGS( n, A, M, x, b, r, Rounds)
        IF(Parallel) CALL ParallelUpdateSolve(A,x,r)

        CALL Jacobi( n, A, M, Mx, Mb, Mr, Omega, Rounds )

      CASE( 'l1jacobi' )
        CALL L1Jacobi( n, A, M, Mx, Mb, Mr, Omega, Rounds )

      CASE( 'l1jacobi+isgs' )
#if 0
        CALL L1Jacobi( n, A, M, Mx, Mb, Mr, Omega, Rounds )
        IF(Parallel) CALL ParallelUpdateResult(A,x,r)

        CALL InternalSGS( n, A, M, x, b, r, Rounds, SkipMask )
        IF(Parallel) CALL ParallelUpdateSolve(A,x,r)

        CALL L1Jacobi( n, A, M, Mx, Mb, Mr, Omega, Rounds )
#else
        DO i=1,Rounds
          IF(Parallel) THEN
            CALL L1Jacobi( n, A, M, Mx, Mb, Mr, Omega, 1 )
            CALL ParallelUpdateResult(A,x,r)
          END IF

          CALL InternalSGS( n, A, M, x, b, r, 1, SkipMask )

          IF(Parallel) CALL ParallelUpdateSolve(A,x,r)
        END DO
#endif

      CASE( 'el1jacobi+isgs' )
#if 0
        CALL ExternalL1Jacobi( n, A, M, Mx, Mb, Mr, Omega, Rounds )
        IF(Parallel) CALL ParallelUpdateResult(A,x,r)

        CALL InternalSGS( n, A, M, x, b, r, Rounds )
        IF(Parallel) CALL ParallelUpdateSolve(A,x,r)

        CALL ExternalL1Jacobi( n, A, M, Mx, Mb, Mr, Omega, Rounds )
#else
        DO i=1,Rounds
          CALL InternalSGS( n, A, M, x, b, r, 1, SkipMask )
          IF(Parallel) CALL ParallelUpdateSolve(A,x,r)

          IF( Parallel ) THEN
            CALL ExternalL1Jacobi( n, A, M, Mx, Mb, Mr, Omega, 1)
            CALL ParallelUpdateResult(A,x,r)
          END IF
        END DO
#endif
      CASE( 'cjacobi+isgs' )
        CALL ComplexJacobi( n, A, M, Mx, Mb, Mr, Omega, Rounds )
        IF(Parallel) CALL ParallelUpdateResult(A,x,r)

        ! The internal variant is the one that goes with the local vectors, as in
        ! 'jacobi+isgs' above. ComplexSGS reads the owned-rows matrix M and so
        ! would have to be given Mx/Mb/Mr; handed the local x/b/r it mixed M's
        ! numbering with the local ordering. The closing update has to push the
        ! local solution back into the split vectors, not pull it the other way.
        CALL InternalComplexSGS( n, A, M, x, b, r, Omega, Rounds)
        IF(Parallel) CALL ParallelUpdateSolve(A,x,r)

        ! Closing sweep, as in 'jacobi+isgs'. The Gauss-Seidel above leaves the
        ! interface rows exactly as the opening sweep set them, so without this
        ! they never see what the interior gained and are never exchanged again.
        CALL ComplexJacobi( n, A, M, Mx, Mb, Mr, Omega, Rounds )

      CASE( 'bsgs' )
        CALL BSGS( n, A, M, Mx, Mb, Mr, DOFs, Rounds)

      CASE( 'masked jacobi' )
        CALL Jacobi( n, A, M, Mx, Mb, Mr, Omega, Rounds )

      CASE( 'wgs' )
        CALL SmoothedGS( n, A, M, Mx, Mb, Mr, Omega, Rounds )

      CASE( 'csgs' )
        IF( ASSOCIATED( M % Values4 ) ) THEN
          CALL ComplexSGS4( n, A, M, Mx, Mb, Mr, Omega, Rounds)
        ELSE
          CALL ComplexSGS( n, A, M, Mx, Mb, Mr, Omega, Rounds)
        END IF

      CASE( 'cjacobi' )
        IF( ASSOCIATED( M % Values4 ) ) THEN
          CALL ComplexJacobi4( n, A, M, Mx, Mb, Mr, Omega, Rounds )
        ELSE
          CALL ComplexJacobi( n, A, M, Mx, Mb, Mr, Omega, Rounds )
        END IF

      CASE( 'psgs' )
        CALL PostSGS( n, A, M, Mx, Mb, Mr, CF, Rounds)

      CASE( 'masked sgs' )
        CALL SGS( n, A, M, Mx, Mb, Mr, Omega, Rounds )

      CASE( 'direct1d' )
        ALLOCATE( dx(n) )
        CALL Direct1dSmoother( n, A, M, Mx, Mb, Mr, CF, Rounds)
        DEALLOCATE(dx)

      CASE( 'cg' )
        ALLOCATE( Z(n), Pr(n), Q(n) )
        CALL CG( n, A, M, Mx, Mb, Mr, Rounds )
        DEALLOCATE( Z, Pr, Q)

      CASE( 'ccg' )
        CALL CCG( n, A, M, Mx, Mb, Mr, Rounds )

      CASE( 'bicgstab' )
        ALLOCATE( Pr(n), Ri(n), T(n), T1(n), T2(n), S(n), V(n) )
        CALL BiCG( n, A, M, Mx, Mb, Mr, Rounds )
        DEALLOCATE( Pr, Ri, T, T1, T2, S, V )

      CASE( 'uzawa' )
        CALL Uzawa( n, A, M, Mx, Mb, Mr, Rounds )

      CASE( 'vanka' )
        CALL Vanka( n, A, M, Mx, Mb, Mr, Rounds )

      CASE( 'test gs' )
        CALL TestGS( n, A, M, Mx, Mb, Mr, Rounds )

      CASE DEFAULT
        CALL Fatal('MGSmooth','Unknown "MG Smoother", cannot continue: '//TRIM(IterMethod))
      END SELECT

10    CONTINUE

      CALL MGmv( A, x, r, .TRUE. )
      r = b - r
      IF ( Parallel ) THEN
        DO i=1,SIZE(Mr)
          Mr(i) = Mb(i) - Mr(i)
        END DO
      END IF
      RNorm = MGnorm( n, Mr )

      CALL Info('MGSmooth','Smoothing finished',Level=12)

!------------------------------------------------------------------------------

    CONTAINS

!------------------------------------------------------------------------------
      FUNCTION MGnorm( n, x ) RESULT(s)
!------------------------------------------------------------------------------
        IMPLICIT NONE
        INTEGER :: n
        REAL(KIND=dp)  :: s
        REAL(KIND=dp) CONTIG :: x(:)
!------------------------------------------------------------------------------
        IF ( .NOT. Parallel ) THEN
          s = SQRT( DOT_PRODUCT( x(1:n), x(1:n) ) )
        ELSE
          s = ParallelNorm( n, x )
        END IF
!------------------------------------------------------------------------------
      END FUNCTION MGnorm
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
      FUNCTION MGCnorm( n, x ) RESULT(s)
!------------------------------------------------------------------------------
        IMPLICIT NONE
        INTEGER :: n
        REAL(KIND=dp)  :: s
        COMPLEX(KIND=dp) CONTIG :: x(:)
!------------------------------------------------------------------------------
        IF ( .NOT. Parallel ) THEN
          s = SQRT( DOT_PRODUCT( x(1:n), x(1:n) ) )
        ELSE
          s = ParallelCNorm( n, x )
        END IF
!------------------------------------------------------------------------------
      END FUNCTION MGCnorm
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      FUNCTION MGdot( n, x, y ) RESULT(s)
!------------------------------------------------------------------------------
        IMPLICIT NONE
        INTEGER :: n
        REAL(KIND=dp)  :: s
        REAL(KIND=dp) CONTIG :: x(:),y(:)
!------------------------------------------------------------------------------
        IF ( .NOT. Parallel ) THEN
          s = DOT_PRODUCT( x(1:n), y(1:n) )
        ELSE
          s = ParallelDot( n, x, y )
        END IF
!------------------------------------------------------------------------------
      END FUNCTION MGdot
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The bilinear form x^T y, deliberately WITHOUT conjugation. Its only user is
!> the CCG smoother, and the systems assembled here are complex symmetric
!> (A = A^T) rather than Hermitian: under the Hermitian product A is not
!> self-adjoint and the conjugate-direction recurrence of CG has no basis.
!> Note that Fortran DOT_PRODUCT on COMPLEX conjugates its first argument, so
!> it is not what is wanted here.
!------------------------------------------------------------------------------
    FUNCTION MGCdot( n, x, y ) RESULT(s)
!------------------------------------------------------------------------------
       IMPLICIT NONE
       INTEGER :: n
       COMPLEX(KIND=dp)  :: s
       COMPLEX(KIND=dp) CONTIG :: x(:),y(:)
!------------------------------------------------------------------------------
       IF ( .NOT. Parallel ) THEN
         s = SUM( x(1:n) * y(1:n) )
       ELSE
         s = ParallelCDotU( n, x, y )
       END IF
!------------------------------------------------------------------------------
    END FUNCTION MGCdot
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      SUBROUTINE MGmv( A, x, b, Update )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        REAL(KIND=dp) CONTIG :: x(:), b(:)
        TYPE(Matrix_t), POINTER :: A
        LOGICAL, OPTIONAL :: Update
!------------------------------------------------------------------------------
        LOGICAL :: L
!------------------------------------------------------------------------------
        IF ( .NOT. Parallel ) THEN
          CALL CRS_MatrixVectorMultiply( A, x, b )
        ELSE
          L = SIZE(b) == A % NumberOfRows
          IF ( PRESENT( Update ) ) THEN
            CALL ParallelMatrixVector( A,x,b,Update,ZeroNotOwned=L )
          ELSE
            CALL ParallelMatrixVector( A,x,b,ZeroNotOwned=L)
          END IF
          CALL SParIterActiveBarrier()
        END IF
!------------------------------------------------------------------------------
      END SUBROUTINE MGmv
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
      SUBROUTINE MGCmv( A, x, b, Update )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        COMPLEX(KIND=dp) CONTIG :: x(:), b(:)
        TYPE(Matrix_t), POINTER :: A
        LOGICAL, OPTIONAL :: Update
!------------------------------------------------------------------------------
        LOGICAL :: L
!------------------------------------------------------------------------------
        IF ( .NOT. Parallel ) THEN
          CALL CRS_ComplexMatrixVectorMultiply( A, x, b )
        ELSE
          L = SIZE(b) == A % NumberOfRows/2
          IF ( PRESENT( Update ) ) THEN
            CALL ParallelMatrixVectorC( A,x,b,Update,ZeroNotOwned=L )
          ELSE
            CALL ParallelMatrixVectorC( A,x,b,ZeroNotOwned=L)
          END IF
          CALL SParIterActiveBarrier()
        END IF
!------------------------------------------------------------------------------
      END SUBROUTINE MGCmv
!------------------------------------------------------------------------------




!------------------------------------------------------------------------------
      SUBROUTINE Jacobi( n, A, M, x, b, r, w, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER :: A
        TYPE(Matrix_t) :: M
        INTEGER :: Rounds
        REAL(KIND=dp) :: w
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,n
!------------------------------------------------------------------------------
        DO i=1,Rounds
          CALL MGmv( A, x, r )
          DO j=1,n
            r(j) = b(j) - r(j)
            x(j) = x(j) + w * r(j) * InvDiag(j)
          END DO
        END DO
!------------------------------------------------------------------------------
      END SUBROUTINE Jacobi
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!> Matrix-vector product b = A x that reads the single precision copy of the
!> matrix values, see 'MG Smoother Single Precision'. The vectors stay in double
!> precision. Used by the single precision Jacobi smoothers in serial runs.
!------------------------------------------------------------------------------
      SUBROUTINE MGmv4( A, x, b, Update )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        REAL(KIND=dp) CONTIG :: x(:), b(:)
        TYPE(Matrix_t), POINTER :: A
        LOGICAL, OPTIONAL :: Update
!------------------------------------------------------------------------------
        LOGICAL :: L, Single
        TYPE(Matrix_t), POINTER :: M
!------------------------------------------------------------------------------
        IF ( .NOT. Parallel ) THEN
          CALL CRS_MatrixVectorMultiply4( A, x, b )
        ELSE
          ! In parallel the local product is done with the inside matrix. Its single precision
          ! values are made when the multigrid levels are set up, see PMGSolve. If they do not
          ! exist use double precision.
          M => ParallelMatrix( A )
          Single = .FALSE.
          IF( ASSOCIATED( M ) ) Single = ASSOCIATED( M % Values4 )

          L = SIZE(b) == A % NumberOfRows
          IF ( PRESENT( Update ) ) THEN
            CALL ParallelMatrixVector( A,x,b,Update,ZeroNotOwned=L,SinglePrec=Single )
          ELSE
            CALL ParallelMatrixVector( A,x,b,ZeroNotOwned=L,SinglePrec=Single )
          END IF
          CALL SParIterActiveBarrier()
        END IF
!------------------------------------------------------------------------------
      END SUBROUTINE MGmv4
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      SUBROUTINE Jacobi4( n, A, M, x, b, r, w, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER :: A
        TYPE(Matrix_t) :: M
        INTEGER :: Rounds
        REAL(KIND=dp) :: w
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,n
!------------------------------------------------------------------------------
        DO i=1,Rounds
          CALL MGmv4( A, x, r )
          DO j=1,n
            r(j) = b(j) - r(j)
            x(j) = x(j) + w * r(j) * InvDiag(j)
          END DO
        END DO
!------------------------------------------------------------------------------
      END SUBROUTINE Jacobi4
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      SUBROUTINE L1Jacobi( n, A, M, x, b, r, w, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER :: A
        TYPE(Matrix_t) :: M
        INTEGER :: Rounds
        REAL(KIND=dp) :: w
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,n
!------------------------------------------------------------------------------
        DO i=1,Rounds
          CALL MGmv( A, x, r )
          DO j=1,n
            r(j) = b(j) - r(j)
            x(j) = x(j) + w * r(j) * L1InvDiag(j)
          END DO
        END DO
!------------------------------------------------------------------------------
      END SUBROUTINE L1Jacobi
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
! This smooher only affects the dofs that are on the interface between domains.
! This way it completes the smoothers that are only applied within the domain.
!------------------------------------------------------------------------------
      SUBROUTINE ExternalL1Jacobi( n, A, M, x, b, r, w, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER :: A
        TYPE(Matrix_t) :: M
        INTEGER :: Rounds
        REAL(KIND=dp) :: w
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,k,n
!------------------------------------------------------------------------------
        IF(.NOT. Parallel) RETURN

        DO i=1,Rounds
          CALL MGmv( A, x, r )

          k = 0
          DO j=1,A % NumberOFRows
            IF ( A % ParallelInfo % Neighbourlist(j) % &
                Neighbours(1) /= Parenv % Mype ) CYCLE
            k=k+1
            IF( .NOT. A % ParallelInfo % GInterface(j) ) CYCLE

            r(k) = b(k) - r(k)
            x(k) = x(k) + w * r(k) * L1InvDiag(k)
          END DO
        END DO
!------------------------------------------------------------------------------
      END SUBROUTINE ExternalL1Jacobi
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      SUBROUTINE ComplexJacobi( n, A, M, rx, rb, rr, w, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER, INTENT(IN) :: A
        TYPE(Matrix_t), INTENT(IN) :: M
        INTEGER, INTENT(IN) :: n, Rounds
        REAL(KIND=dp), TARGET, INTENT(INOUT) :: rx(:)
        REAL(KIND=dp), TARGET, INTENT(IN) :: rb(:)
        REAL(KIND=dp), TARGET, INTENT(OUT) :: rr(:)
        REAL(KIND=dp), INTENT(in) :: w
!------------------------------------------------------------------------------
        INTEGER :: i,j,k
        REAL(KIND=dp), POINTER :: Values(:)
        INTEGER, POINTER :: Diag(:)
        COMPLEX(KIND=dp) :: v
        ! rx, rb and rr already hold the complex vectors as consecutive (Re,Im)
        ! pairs, so alias them rather than copying to and from complex stack
        ! temporaries on every smoothing call.
        COMPLEX(KIND=dp), POINTER :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        x => ComplexValues( rx, n/2 )
        b => ComplexValues( rb, n/2 )
        r => ComplexValues( rr, n/2 )

        Diag   => M %  Diag
        Values => M %  Values

        DO i=1,Rounds
          CALL MGCmv(A, x, r)
!$OMP PARALLEL DO shared(n,x,b,r,Values,Diag) private(k,v)
          DO j=1,n/2
            k = Diag(2*j-1)
            v = CMPLX(Values(k), -Values(k+1), KIND=dp)
            ! A zero diagonal entry (as in saddle point problems) leaves the row
            ! unsmoothed, as InvDiag = 0 does in the real-valued smoothers.
            IF ( v /= 0.0_dp ) THEN
              r(j) = (b(j)-r(j)) / v
              x(j) = x(j) + w*r(j)
            ELSE
              r(j) = b(j)-r(j)
            END IF
          END DO
!$OMP END PARALLEL DO
        END DO
!-----------------------------------------------------------------------------
      END SUBROUTINE ComplexJacobi
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Complex matrix-vector product b = A x using the single precision copy of the
!> matrix values, see 'MG Smoother Single Precision'. A complex entry is stored
!> as two consecutive reals, the real part and the negated imaginary part, so the
!> single precision copy follows the layout of the real values. The vectors stay
!> in double precision.
!------------------------------------------------------------------------------
      SUBROUTINE MGCmv4( A, x, b )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER :: A
        COMPLEX(KIND=dp) CONTIG :: x(:), b(:)
!------------------------------------------------------------------------------
        LOGICAL :: L, Single
        TYPE(Matrix_t), POINTER :: M
!------------------------------------------------------------------------------
        IF ( .NOT. Parallel ) THEN
          CALL CRS_ComplexMatrixVectorMultiply4( A, x, b )
        ELSE
          ! In parallel the local product is done with the inside matrix. Its single precision
          ! values are made when the multigrid levels are set up, see PMGSolve. If they do not
          ! exist use double precision.
          M => ParallelMatrix( A )
          Single = .FALSE.
          IF( ASSOCIATED( M ) ) Single = ASSOCIATED( M % Values4 )
          L = SIZE(b) == A % NumberOfRows/2
          CALL ParallelMatrixVectorC( A,x,b,ZeroNotOwned=L,SinglePrec=Single )
          CALL SParIterActiveBarrier()
        END IF
!------------------------------------------------------------------------------
      END SUBROUTINE MGCmv4
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Damped complex Jacobi using the single precision copy of the matrix values.
!> The vectors and the diagonal division are in double precision.
!------------------------------------------------------------------------------
      SUBROUTINE ComplexJacobi4( n, A, M, rx, rb, rr, w, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER, INTENT(IN) :: A
        TYPE(Matrix_t), INTENT(IN) :: M
        INTEGER, INTENT(IN) :: n, Rounds
        REAL(KIND=dp), TARGET, INTENT(INOUT) :: rx(:)
        REAL(KIND=dp), TARGET, INTENT(IN) :: rb(:)
        REAL(KIND=dp), TARGET, INTENT(OUT) :: rr(:)
        REAL(KIND=dp), INTENT(in) :: w
!------------------------------------------------------------------------------
        INTEGER :: i,j,k
        REAL(KIND=4), POINTER :: Values4(:)
        INTEGER, POINTER :: Diag(:)
        COMPLEX(KIND=dp) :: v
        COMPLEX(KIND=dp), POINTER :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        x => ComplexValues( rx, n/2 )
        b => ComplexValues( rb, n/2 )
        r => ComplexValues( rr, n/2 )

        Diag    => M %  Diag
        Values4 => M %  Values4

        DO i=1,Rounds
          CALL MGCmv4(A, x, r)
!$OMP PARALLEL DO shared(n,x,b,r,Values4,Diag) private(k,v)
          DO j=1,n/2
            k = Diag(2*j-1)
            v = CMPLX( REAL(Values4(k),KIND=dp), -REAL(Values4(k+1),KIND=dp), KIND=dp )
            ! A zero diagonal entry (as in saddle point problems) leaves the row
            ! unsmoothed, as InvDiag = 0 does in the real-valued smoothers.
            IF ( v /= 0.0_dp ) THEN
              r(j) = (b(j)-r(j)) / v
              x(j) = x(j) + w*r(j)
            ELSE
              r(j) = b(j)-r(j)
            END IF
          END DO
!$OMP END PARALLEL DO
        END DO
!-----------------------------------------------------------------------------
      END SUBROUTINE ComplexJacobi4
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      SUBROUTINE GS( n, A, M, x, b, r, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t) :: A, M
        INTEGER :: Rounds
        REAL(KIND=dp) CONTIG  :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,k,n
        REAL(KIND=dp) :: s
        INTEGER, POINTER :: Cols(:),Rows(:)
        REAL(KIND=dp), POINTER :: Values(:)
!------------------------------------------------------------------------------

        Rows   => M % Rows
        Cols   => M % Cols
        Values => M % Values

        DO k=1,Rounds

          DO i=1,n
            s = 0.0_dp
            DO j=Rows(i),Rows(i+1)-1
              s = s + x(Cols(j)) * Values(j)
            END DO
            r(i) = (b(i)-s) * InvDiag(i)
            x(i) = x(i) + r(i)
          END DO
        END DO
!------------------------------------------------------------------------------
      END SUBROUTINE GS
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Richards iteration with preconditioning by lumped mass matrix.
!------------------------------------------------------------------------------
      SUBROUTINE Richards( n, A, M, x, b, r, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t) :: A, M
        INTEGER :: Rounds
        REAL(KIND=dp) CONTIG  :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,k,n
        REAL(KIND=dp) :: t, s, q
        INTEGER, POINTER :: Cols(:),Rows(:)
        REAL(KIND=dp), POINTER :: Values(:)
!------------------------------------------------------------------------------

        Rows   => M % Rows
        Cols   => M % Cols
        Values => M % Values

        DO k=1,Rounds

          DO i=1,n
            s = 0.0_dp
            q = 0.0_dp
            DO j=Rows(i),Rows(i+1)-1
              t = Values(j)
              s = s + t * x(Cols(j))
              q = q + t
            END DO

            r(i) = (b(i)-s) / q
            x(i) = x(i) + r(i)
          END DO
        END DO
!------------------------------------------------------------------------------
      END SUBROUTINE Richards
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      SUBROUTINE BGS( n, A, M, x, b, r, DOFs, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t) :: A, M
        INTEGER :: DOFs, Rounds
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,k,n,id,dof
        REAL(KIND=dp) :: s(DOFs)
        INTEGER, POINTER CONTIG :: Cols(:),Rows(:)
        REAL(KIND=dp), POINTER CONTIG :: Values(:)
!------------------------------------------------------------------------------

        Rows   => M % Rows
        Cols   => M % Cols
        Values => M % Values

        DO k=1,Rounds
          DO i=1,n / DOFs
            s = 0.0d0
            DO dof=1,DOFs
              id = (i-1)*DOFs + dof
              DO j=Rows(id),Rows(id+1)-1
                s(dof) = s(dof) + x(Cols(j)) * Values(j)
              END DO
            END DO
            DO dof=1,DOFs
              id = (i-1)*DOFs + dof
              r(id) = (b(id)-s(dof)) * InvDiag(id)
              x(id) = x(id) + r(id)
            END DO
          END DO
        END DO
!------------------------------------------------------------------------------
      END SUBROUTINE BGS
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
      SUBROUTINE SmoothedGS( n, A, M, x, b, r, w, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t) :: A, M
        INTEGER :: Rounds
        REAL(KIND=dp) :: w
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,k,n
        REAL(KIND=dp) :: s
        INTEGER, POINTER CONTIG :: Cols(:),Rows(:)
        REAL(KIND=dp), POINTER CONTIG :: Values(:)
!------------------------------------------------------------------------------

        Rows   => M % Rows
        Cols   => M % Cols
        Values => M % Values

        DO k=1,Rounds
          DO i=1,n
            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1
              s = s + x(Cols(j)) * Values(j)
            END DO

            r(i) = (b(i)-s) * InvDiag(i)
            x(i) = x(i) + w * r(i)
          END DO
        END DO
!------------------------------------------------------------------------------
      END SUBROUTINE SmoothedGS
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Damped symmetric Gauss-Seidel using the single precision copy of the matrix
!> values. The vectors are in double precision, only the matrix is read as float
!> to halve the memory traffic of the sweeps. The copy is made when the multigrid
!> level matrices are created (see 'MG Smoother Single Precision').
!------------------------------------------------------------------------------
      SUBROUTINE SGS4( n, A, M, x, b, r, w, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t) :: A, M
        INTEGER :: Rounds
        REAL(KIND=dp) :: w
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
        INTEGER :: i,j,k,n
        REAL(KIND=dp) :: s
        INTEGER, POINTER CONTIG :: Cols(:),Rows(:)
        REAL(KIND=4), POINTER CONTIG :: Values4(:)

        Rows    => M % Rows
        Cols    => M % Cols
        Values4 => M % Values4

        DO k=1,Rounds
          DO i=1,n
            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1
              s = s + x(Cols(j)) * REAL(Values4(j),KIND=dp)
            END DO
            r(i) = (b(i)-s) * InvDiag(i)
            x(i) = x(i) + w * r(i)
          END DO

          DO i=n,1,-1
            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1
              s = s + x(Cols(j)) * REAL(Values4(j),KIND=dp)
            END DO
            r(i) = (b(i)-s) * InvDiag(i)
            x(i) = x(i) + w * r(i)
          END DO
        END DO
      END SUBROUTINE SGS4
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!> Internal symmetric-gauss-seidel for parallel computations
!------------------------------------------------------------------------------
      SUBROUTINE InternalComplexSGS( n, A, M, rx, rb, rr, w, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE

        TYPE(Matrix_t) :: A, M
        INTEGER :: n,Rounds
        REAL(KIND=dp), TARGET :: rx(:),rb(:),rr(:)

        INTEGER :: i,j,k,l,na
        COMPLEX(KIND=dp) :: s, v
        REAL(KIND=dp) :: w
        INTEGER, POINTER CONTIG :: Cols(:),Rows(:)
        REAL(KIND=dp), POINTER CONTIG :: Values(:)
        ! Alias the interleaved (Re,Im) reals instead of copying to and from
        ! complex stack temporaries on every smoothing call.
        COMPLEX(KIND=dp), POINTER :: x(:),b(:),r(:)

        ! This smoother reads the local matrix A and the local vectors, so it is
        ! A that sets the range of rows and columns -- not the passed n, which in
        ! parallel counts the rows of the owned-rows matrix M only. Sizing the
        ! complex views from n while indexing them with the columns of A left the
        ! views shorter than the indices used, and the row loops silently skipped
        ! the rows A holds beyond M. Compare InternalSGS, which likewise ignores
        ! n in favour of A % NumberOfRows.
        na = A % NumberOfRows

        x => ComplexValues( rx, na/2 )
        b => ComplexValues( rb, na/2 )
        r => ComplexValues( rr, na/2 )

        Rows   => A % Rows
        Cols   => A % Cols
        Values => A % Values

        DO k=1,Rounds
          DO i=1,na,2
            l = (i+1)/2
            ! Skip the interface elements as the gauss-seidel cannot be used to update them
            IF( Parallel ) THEN
              IF( A % ParallelInfo % GInterface(i) ) CYCLE
            END IF

            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1,2
              v = CMPLX(Values(j), -Values(j+1), KIND=dp)
              s = s + x((Cols(j)+1)/2) * v
            END DO

            j = A % Diag(i)
            v = CMPLX(Values(j), -Values(j+1), KIND=dp)
            IF ( v /= 0.0_dp ) THEN
              r(l) = (b(l)-s) / v
              x(l) = x(l) + w*r(l)
            ELSE
              ! Zero diagonal entry: leave the row unsmoothed
              r(l) = b(l)-s
            END IF
          END DO

          DO i=na-1,1,-2
            l = (i+1)/2
            IF( Parallel ) THEN
              IF( A % ParallelInfo % GInterface(i) ) CYCLE
            END IF

            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1,2
              v = CMPLX(Values(j), -Values(j+1), KIND=dp)
              s = s + x((Cols(j)+1)/2) * v
            END DO

            j = A % Diag(i)
            v = CMPLX(Values(j), -Values(j+1), KIND=dp)
            IF ( v /= 0.0_dp ) THEN
              r(l) = (b(l)-s) / v
              x(l) = x(l) + w*r(l)
            ELSE
              ! Zero diagonal entry: leave the row unsmoothed
              r(l) = b(l)-s
            END IF
          END DO
        END DO

      END SUBROUTINE InternalComplexSGS
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Internal symmetric-gauss-seidel for parallel computations
!------------------------------------------------------------------------------
      SUBROUTINE InternalSGS( n, A, M, x, b, r, Rounds, SkipMask )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t) :: A, M
        INTEGER :: Rounds
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
        LOGICAL, OPTIONAL :: SkipMask(:)

        INTEGER :: i,j,k,n
        REAL(KIND=dp) :: s
        INTEGER, POINTER CONTIG :: Cols(:),Rows(:)
        REAL(KIND=dp), POINTER CONTIG :: Values(:)

        Rows   => A % Rows
        Cols   => A % Cols
        Values => A % Values

        DO k=1,Rounds
          DO i=1,A % NumberOFRows
            ! Skip the interface elements as the gauss-seidel cannot be used to update them
            IF( Parallel ) THEN
              IF( A % ParallelInfo % GInterface(i) ) CYCLE
            END IF
            ! Skip the elements that are on the mortar boundary
            IF(PRESENT(SkipMask)) THEN
              IF(SkipMask(i)) CYCLE
            END IF

            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1
              s = s + x(Cols(j)) * Values(j)
            END DO
            r(i) = (b(i)-s) / A % Values(A % Diag(i))
            x(i) = x(i) + r(i)
          END DO

          DO i=A % NumberOfRows,1,-1
            IF( Parallel ) THEN
              IF( A % ParallelInfo % GInterface(i) ) CYCLE
            END IF
            IF(PRESENT(SkipMask)) THEN
              IF(SkipMask(i)) CYCLE
            END IF

            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1
              s = s + x(Cols(j)) * Values(j)
            END DO
            r(i) = (b(i)-s) / A % Values(A % Diag(i))
            x(i) = x(i) + r(i)
          END DO
        END DO
      END SUBROUTINE InternalSGS
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
! Block Symmetric Gauss Seidel
!------------------------------------------------------------------------------
      SUBROUTINE BSGS( n, A, M, x, b, r, DOFs, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t) :: A, M
        INTEGER :: DOFs, Rounds
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
        INTEGER :: i,j,k,n,id,dof
        REAL(KIND=dp) :: s(DOFs)
        INTEGER, POINTER CONTIG  :: Cols(:),Rows(:)
        REAL(KIND=dp), POINTER CONTIG :: Values(:)

        Rows   => M % Rows
        Cols   => M % Cols
        Values => M % Values

        DO k=1,Rounds
          DO i=1,n/DOFs
            s = 0.0d0
            DO dof = 1,DOFs
              id = (i-1)*DOFs + dof
              DO j=Rows(id),Rows(id+1)-1
                s(dof) = s(dof) + x(Cols(j)) * Values(j)
              END DO
            END DO
            DO dof = 1,DOFs
              id = (i-1)*DOFs + dof
              r(id) = (b(id)-s(dof)) * InvDiag(id)
              x(id) = x(id) + r(id)
            END DO
          END DO

          DO i=n/DOFs,1,-1
            s = 0.0d0
            DO dof = 1,DOFs
              id = (i-1)*DOFs + dof
              DO j=Rows(id),Rows(id+1)-1
                s(dof) = s(dof) + x(Cols(j)) * Values(j)
              END DO
            END DO
            DO dof = 1,DOFs
              id = (i-1)*DOFs + dof
              r(id) = (b(id)-s(dof)) * InvDiag(id)
              x(id) = x(id) + r(id)
            END DO
          END DO
        END DO
      END SUBROUTINE BSGS
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      SUBROUTINE SGS( n, A, M, x, b, r, w, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t) :: A, M
        INTEGER :: Rounds
        REAL(KIND=dp) :: w
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
        INTEGER :: i,j,k,n
        REAL(KIND=dp) :: s
        INTEGER, POINTER CONTIG :: Cols(:),Rows(:)
        REAL(KIND=dp), POINTER CONTIG :: Values(:)

        Rows   => M % Rows
        Cols   => M % Cols
        Values => M % Values

        DO k=1,Rounds
          DO i=1,n
            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1
              s = s + x(Cols(j)) * Values(j)
            END DO
            r(i) = (b(i)-s) * InvDiag(i)
            x(i) = x(i) + w * r(i)
          END DO

          DO i=n,1,-1
            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1
              s = s + x(Cols(j)) * Values(j)
            END DO
            r(i) = (b(i)-s) * InvDiag(i)
            x(i) = x(i) + w * r(i)
          END DO
        END DO
      END SUBROUTINE SGS
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      SUBROUTINE ComplexSGS( n, A, M, rx, rb, rr, w, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER, INTENT(IN) :: A
        TYPE(Matrix_t), INTENT(IN) :: M
        INTEGER, INTENT(IN) :: Rounds
        REAL(KIND=dp), INTENT(IN) :: w
        REAL(KIND=dp), TARGET, INTENT(INOUT) :: rx(:)
        REAL(KIND=dp), TARGET, INTENT(IN) :: rb(:)
        REAL(KIND=dp), TARGET, INTENT(OUT) :: rr(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,k,n,l
        INTEGER, POINTER CONTIG :: Cols(:),Rows(:)
        REAL(KIND=dp), POINTER CONTIG :: Values(:)
        COMPLEX(KIND=dp) :: s, v
        ! Alias the interleaved (Re,Im) reals instead of copying to and from
        ! complex stack temporaries on every smoothing call.
        COMPLEX(KIND=dp), POINTER :: r(:),b(:),x(:)
!------------------------------------------------------------------------------
        x => ComplexValues( rx, n/2 )
        b => ComplexValues( rb, n/2 )
        r => ComplexValues( rr, n/2 )

        Rows   => M % Rows
        Cols   => M % Cols
        Values => M % Values

        DO k=1,Rounds
          DO i=1,n/2

            s = 0.0_dp
            DO j=Rows(2*i-1),Rows(2*i)-1,2
              v = CMPLX(Values(j), -Values(j+1),KIND=dp)
              s = s + v * x((Cols(j)+1)/2)
            END DO

            j = M % Diag(2*i-1)
            v = CMPLX(Values(j), -Values(j+1),KIND=dp)
            IF ( v /= 0.0_dp ) THEN
              r(i) = (b(i)-s) / v
              x(i) = x(i) + w * r(i)
            ELSE
              ! Zero diagonal entry: leave the row unsmoothed
              r(i) = b(i)-s
            END IF
          END DO

          DO i=n/2,1,-1
            s = 0.0_dp
            DO j=Rows(2*i-1),Rows(2*i)-1,2
              v = CMPLX(Values(j), -Values(j+1),KIND=dp)
              s = s + v * x((Cols(j)+1)/2)
            END DO

            j = M % Diag(2*i-1)
            v = CMPLX(Values(j), -Values(j+1),KIND=dp)
            IF ( v /= 0.0_dp ) THEN
              r(i) = (b(i)-s) / v
              x(i) = x(i) + w * r(i)
            ELSE
              ! Zero diagonal entry: leave the row unsmoothed
              r(i) = b(i)-s
            END IF
          END DO

        END DO
      END SUBROUTINE ComplexSGS
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Damped complex symmetric Gauss-Seidel using the single precision copy of the
!> matrix values, see 'MG Smoother Single Precision'. The vectors and the
!> diagonal division are in double precision.
!------------------------------------------------------------------------------
      SUBROUTINE ComplexSGS4( n, A, M, rx, rb, rr, w, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER, INTENT(IN) :: A
        TYPE(Matrix_t), INTENT(IN) :: M
        INTEGER, INTENT(IN) :: Rounds
        REAL(KIND=dp), INTENT(IN) :: w
        REAL(KIND=dp), TARGET, INTENT(INOUT) :: rx(:)
        REAL(KIND=dp), TARGET, INTENT(IN) :: rb(:)
        REAL(KIND=dp), TARGET, INTENT(OUT) :: rr(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,k,n
        INTEGER, POINTER CONTIG :: Cols(:),Rows(:)
        REAL(KIND=4), POINTER CONTIG :: Values4(:)
        COMPLEX(KIND=dp) :: s, v
        COMPLEX(KIND=dp), POINTER :: r(:),b(:),x(:)
!------------------------------------------------------------------------------
        x => ComplexValues( rx, n/2 )
        b => ComplexValues( rb, n/2 )
        r => ComplexValues( rr, n/2 )

        Rows    => M % Rows
        Cols    => M % Cols
        Values4 => M % Values4

        DO k=1,Rounds
          DO i=1,n/2

            s = 0.0_dp
            DO j=Rows(2*i-1),Rows(2*i)-1,2
              v = CMPLX( REAL(Values4(j),KIND=dp), -REAL(Values4(j+1),KIND=dp), KIND=dp )
              s = s + v * x((Cols(j)+1)/2)
            END DO

            j = M % Diag(2*i-1)
            v = CMPLX( REAL(Values4(j),KIND=dp), -REAL(Values4(j+1),KIND=dp), KIND=dp )
            IF ( v /= 0.0_dp ) THEN
              r(i) = (b(i)-s) / v
              x(i) = x(i) + w * r(i)
            ELSE
              ! Zero diagonal entry: leave the row unsmoothed
              r(i) = b(i)-s
            END IF
          END DO

          DO i=n/2,1,-1
            s = 0.0_dp
            DO j=Rows(2*i-1),Rows(2*i)-1,2
              v = CMPLX( REAL(Values4(j),KIND=dp), -REAL(Values4(j+1),KIND=dp), KIND=dp )
              s = s + v * x((Cols(j)+1)/2)
            END DO

            j = M % Diag(2*i-1)
            v = CMPLX( REAL(Values4(j),KIND=dp), -REAL(Values4(j+1),KIND=dp), KIND=dp )
            IF ( v /= 0.0_dp ) THEN
              r(i) = (b(i)-s) / v
              x(i) = x(i) + w * r(i)
            ELSE
              ! Zero diagonal entry: leave the row unsmoothed
              r(i) = b(i)-s
            END IF
          END DO

        END DO
      END SUBROUTINE ComplexSGS4
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      SUBROUTINE PostSGS( n, A, M, x, b, r, f, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t) :: A, M
        INTEGER :: Rounds
        INTEGER :: f(:)
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
        INTEGER :: i,j,k,n
        REAL(KIND=dp) :: s
        INTEGER, POINTER CONTIG :: Cols(:),Rows(:)
        REAL(KIND=dp), POINTER CONTIG :: Values(:)

        Rows   => M % Rows
        Cols   => M % Cols
        Values => M % Values

        DO k=1,Rounds

          DO i=1,n
            IF(f(i) /= 0) CYCLE
            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1
              s = s + x(Cols(j)) * Values(j)
            END DO
            r(i) = (b(i)-s) * InvDiag(i)
            x(i) = x(i) + r(i)
          END DO
          DO i=1,n
            IF(f(i) == 0) CYCLE
            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1
              s = s + x(Cols(j)) * Values(j)
            END DO
            r(i) = (b(i)-s) * InvDiag(i)
            x(i) = x(i) + r(i)
          END DO

          DO i=n,1,-1
            IF(f(i) /= 0) CYCLE
            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1
              s = s + x(Cols(j)) * Values(j)
            END DO
            r(i) = (b(i)-s) * InvDiag(i)
            x(i) = x(i) + r(i)
          END DO
          DO i=n,1,-1
            IF(f(i) == 0) CYCLE
            s = 0.0d0
            DO j=Rows(i),Rows(i+1)-1
              s = s + x(Cols(j)) * Values(j)
            END DO
            r(i) = (b(i)-s) * InvDiag(i)
            x(i) = x(i) + r(i)
          END DO

        END DO
      END SUBROUTINE PostSGS
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!> For some cases a smoother that only works with the local strong connections
!> might be ideal. Given the clustering "f" just picks the entries i and j
!> such that f(i)=f(j) and use the reduced matrix in a direct solver to smooth
!> the system. Note that the method guarantees that the linear system actually
!> consists of a number of local problems that are fairly small in size.
!------------------------------------------------------------------------------
      SUBROUTINE Direct1dSmoother( n, A, M, x, b, r, f, Rounds )
!------------------------------------------------------------------------------
        USE DirectSolve, ONLY : DirectSolver
        USE MeshTransform, ONLY : DetectExtrudedStructure
        IMPLICIT NONE
!------------------------------------------------------------------------------
        TYPE(Matrix_t), POINTER :: A
        TYPE(Matrix_t) :: M
        INTEGER :: Rounds
        INTEGER :: f(:)
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
        INTEGER :: i,j,k,kb,n
        REAL(KIND=dp) :: s,rowsum,frac
        INTEGER, POINTER CONTIG :: Cols(:),Rows(:),ColsB(:),RowsB(:),DiagB(:),&
            TopPointer(:),BotPointer(:)
        REAL(KIND=dp), POINTER CONTIG :: Values(:),ValuesB(:)
        TYPE(Matrix_t), POINTER :: Acluster => NULL()
        INTEGER, POINTER :: NodeLayer(:)
        INTEGER :: NoLayers,jc,kc,layer0,dlayer,klayer(-20:20),iter,NoBlocks,&
            ii,jj,mi,mj


        TYPE(Mesh_t), POINTER :: Mesh

        SAVE :: Acluster, NodeLayer, NoLayers

        n = A % NumberOfRows ! Why not M % NumberOfRows ?
        Rows   => A % Rows
        Cols   => A % Cols
        Values => A % Values

        Mesh => CurrentModel % Mesh
        NoBlocks = Dofs


        ! First time, compute the size of the reduced matrix
        !---------------------------------------------------
        IF(.NOT. ASSOCIATED( Acluster ) ) THEN
          ALLOCATE( Acluster )
          ALLOCATE( Acluster % Rows(n+1) )
          Acluster % NumberOfRows = n
          Acluster % Rows = 0
          RowsB => Acluster % Rows

          kb = 1
          RowsB(kb) = 1
          DO i=1,n
            IF( NoBlocks > 1 ) THEN
              ii = ( i - 1) / NoBlocks + 1
            ELSE
              ii = i
            END IF
            DO k=Rows(i),Rows(i+1)-1
              j = Cols(k)
              IF( NoBlocks > 1 ) THEN
                jj = ( j - 1) / NoBlocks + 1
              ELSE
                jj = j
              END IF
              IF( f(ii) == f(jj) ) THEN
                kb = kb + 1
              END IF
            END DO
            RowsB(i+1) = kb
          END DO

          ALLOCATE( Acluster % Cols(kb-1), Acluster % Values(kb-1), &
              Acluster % Diag(n) )

          WRITE(Message,'(A,F8.3,A)') '1D matrix size fraction: ',100.0_dp*kb/SIZE(Values),' %'
          CALL Info('Direct1dSmoother',Message)

          ! PRINT *,'making matrix structure'
          Acluster % Cols = 0
          ColsB => Acluster % Cols
          DiagB => Acluster % Diag
          ValuesB => Acluster % Values
          ValuesB = 0.0_dp

          kb = 1
          DO i=1,n
            IF( NoBlocks > 1 ) THEN
              ii = ( i - 1) / NoBlocks + 1
            ELSE
              ii = i
            END IF
            DO k=Rows(i),Rows(i+1)-1
              j = Cols(k)
              IF( NoBlocks > 1 ) THEN
                jj = ( j - 1) / NoBlocks + 1
              ELSE
                jj = j
              END IF
              IF( i == j ) DiagB(i) = kb
              IF( f(ii) == f(jj) ) THEN
                ValuesB(kb) = ValuesB(kb) + Values(k)
                ColsB(kb) = j
                kb = kb + 1
              END IF
            END DO
          END DO

          ! PRINT *,'finding top and bottom nodes'
          CALL DetectExtrudedStructure( Mesh, Solver, &
              NumberOfLayers = NoLayers, NodeLayer = NodeLayer )
        END IF


        ! Note: this assumes that the matrix is the same!!
        ! Make better if you start using it more
        !--------------------------------------------------
        ValuesB => Acluster % Values
        RowsB => Acluster % Rows
        ColsB => Acluster % Cols
        DiagB => Acluster % Diag
        ValuesB = 0.0_dp

        ! Now pick up the values for the reduced matrix.
        ! Initialization of ColsB could actually be done
        ! as a preprocessing step...
        !--------------------------------------------------
        ValuesB = 0.0_dp
        kb = 1
        klayer = 0

        DO i=1,n
          IF( NoBlocks > 1 ) THEN
            ii = ( i - 1) / NoBlocks + 1
            mi = MODULO( i-1, NoBlocks )
            layer0 = NoBlocks * NodeLayer(ii) + mi
          ELSE
            ii = i
            layer0 = NodeLayer(ii)
          END IF

          ! First find the dlayer->klayer mapping for the cluster
          !------------------------------------------------------
          DO k=Rows(i),Rows(i+1)-1
            j = Cols(k)

            IF( NoBlocks > 1 ) THEN
              jj = ( j - 1) / NoBlocks + 1
              mj = MODULO( j-1, NoBlocks )
            ELSE
              jj = j
            END IF

            IF( f(ii) == f(jj) ) THEN
              IF( NoBlocks > 1 ) THEN
                dlayer = NoBlocks * NodeLayer(jj) +  mj - layer0
              ELSE
                dlayer = NodeLayer(j) - layer0
              END IF
              IF( ABS( dlayer ) > 20 ) THEN
                PRINT *,'dlayer',dlayer
                CALL Fatal('Direct1dSmoother','Offset in indeces too big!')
              END IF
              klayer( dlayer ) = kb
              kb = kb + 1
            END IF
          END DO

          ! Using the mapping map values in all columns to the cluster one
          !----------------------------------------------------------------
          DO k=Rows(i),Rows(i+1)-1
            j = Cols(k)

            IF( NoBlocks > 1 ) THEN
              jj = ( j - 1) / NoBlocks + 1
              mj = MODULO( j-1, NoBlocks )
              dlayer = NoBlocks * NodeLayer(jj) + mj - layer0
            ELSE
              jj = j
              dlayer = NodeLayer(j) - layer0
            END IF

            IF( ABS( dlayer ) > 20 ) THEN
              PRINT *,'dlayer:',dlayer
              CALL Fatal('Direct1dSmoother','Offset in indeces too big2!')
            END IF
            kc = klayer( dlayer )
            ValuesB(kc) = ValuesB(kc) + Values(k)
          END DO
        END DO

        ! Perform given number of rounds
        ! For this smoother one is probably a good value most often
        !------------------------------------------------------------
        DO iter=1,Rounds
          ! PRINT *,'X init range:',MINVAL(x),MAXVAL(x),SUM(x)/SIZE(x)

          CALL MGmv( A, x, r )
          r(1:n) = b(1:n) - r(1:n)

          ! Make the correction that is caused when the matrix values are lumped on the
          ! vertical lines. The objective is that if x is solution of Ax=b then it will
          ! not be modified by this smoother.
          !----------------------------------------------------------------------------
          klayer = 0
          DO i=1,n

            IF( NoBlocks > 1 ) THEN
              ii = ( i - 1) / NoBlocks + 1
              mi = MODULO( i-1, NoBlocks )
              layer0 = NoBlocks * NodeLayer(ii) + mi
            ELSE
              ii = i
              layer0 = NodeLayer(i)
            END IF

            ! Get the numbers pointing to different layers [-1,0,1]
            DO k=Rows(i),Rows(i+1)-1
              j = Cols(k)

              IF( NoBlocks > 1 ) THEN
                jj = ( j - 1) / NoBlocks + 1
                mj = MODULO( j-1, NoBlocks )
              ELSE
                jj = j
              END IF

              IF( f(ii) == f(jj) ) THEN
                IF( NoBlocks > 1 ) THEN
                  dlayer = NoBlocks * NodeLayer(jj) + mj - layer0
                ELSE
                  dlayer = NodeLayer(j) - layer0
                END IF
                klayer( dlayer ) = j
              END IF
            END DO

            ! For the non-cluster entries perform the lumping to the 1d cluster
            DO k=Rows(i),Rows(i+1)-1
              j = Cols(k)

              IF( NoBlocks > 1 ) THEN
                jj = ( j - 1) / NoBlocks + 1
                mj = MODULO( j-1, NoBlocks )
              ELSE
                jj = j
              END IF

              IF( f(ii) /= f(jj) ) THEN
                IF( NoBlocks > 1 ) THEN
                  dlayer = NoBlocks * NodeLayer(jj) + mj - layer0
                ELSE
                  dlayer = NodeLayer(j) - layer0
                END IF
                jc = klayer( dlayer )
                r(i) = r(i) + Values(k) * (x(j) - x(jc))
              END IF
            END DO
          END DO

          ! Solve the system using direct solver (e.g. umfpack) and update the solution
          CALL DirectSolver( Acluster, dx, r, Solver )
          ! This would be full direct solve, and of course does not make sense except for testing
          ! CALL DirectSolver( A, dx, r, Solver )

          x(1:n) = x(1:n) + dx(1:n)
        END DO
        ! PRINT *,'X fin range:',MINVAL(x),MAXVAL(x),SUM(x)/SIZE(x)

      END SUBROUTINE Direct1dSmoother
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!> Conjugate gradient as a smoother.
!------------------------------------------------------------------------------
      SUBROUTINE CG( n, A, M, x, b, r, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER :: A,M
        INTEGER :: Rounds
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,n
        REAL(KIND=dp) :: alpha,rho,oldrho,residual0,residual
!------------------------------------------------------------------------------
        CALL MGmv( A, x, r )
        r(1:n) = b(1:n) - r(1:n)
        residual0 = MGnorm(n, r)

        DO i=1,Rounds
          Z(1:n) = r(1:n)
          CALL CRS_LUSolve( n, M, Z )
          rho = MGdot( n, r, Z )

          IF ( i == 1 ) THEN
            Pr(1:n) = Z(1:n)
          ELSE
            Pr(1:n) = Z(1:n) + rho * Pr(1:n) / oldrho
          END IF

          CALL MGmv( A, Pr, Q )
          alpha  = rho / MGdot( n, Pr, Q )
          oldrho = rho

          x(1:n) = x(1:n) + alpha * Pr(1:n)
          r(1:n) = r(1:n) - alpha * Q(1:n)

          residual = MGnorm(n, r)
          IF(residual<TOL*residual0) EXIT
        END DO
!------------------------------------------------------------------------------
      END SUBROUTINE CG
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Complex valued conjugate gradient as a smoother.
!------------------------------------------------------------------------------
      SUBROUTINE CCG( n, A, M, rx, rb, rr, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        INTEGER :: i,n, Rounds
        TYPE(Matrix_t), POINTER :: A,M
        REAL(KIND=dp), TARGET :: rx(:),rb(:),rr(:)
        COMPLEX(KIND=dp) :: alpha,rho,oldrho
        ! Alias the interleaved (Re,Im) reals instead of copying to and from
        ! complex stack temporaries on every smoothing call.
        COMPLEX(KIND=dp), POINTER :: r(:),b(:),x(:)
        ! n counts the rows of the real system, so the complex vectors it holds
        ! are half as long. Sizing these by n put twice the needed complex
        ! working set on the stack, three times over.
        COMPLEX(KIND=dp) :: Z(n/2), Pc(n/2), Q(n/2)
!------------------------------------------------------------------------------
        x => ComplexValues( rx, n/2 )
        b => ComplexValues( rb, n/2 )
        r => ComplexValues( rr, n/2 )

        CALL MGCmv( A, x, r )
        r(1:n/2) = b(1:n/2) - r(1:n/2)

        DO i=1,Rounds
          Z(1:n/2) = r(1:n/2)
          CALL CRS_ComplexLUSolve( n/2, M, Z )
          rho = MGCdot( n/2, r, Z )

          IF ( i == 1 ) THEN
            Pc(1:n/2) = Z(1:n/2)
          ELSE
            Pc(1:n/2) = Z(1:n/2) + rho * Pc(1:n/2) / oldrho
          END IF

          CALL MGCmv( A, Pc, Q )
          alpha  = rho / MGCdot( n/2, Pc, Q )
          oldrho = rho

          x(1:n/2) = x(1:n/2) + alpha * Pc(1:n/2)
          r(1:n/2) = r(1:n/2) - alpha * Q(1:n/2)
        END DO
!------------------------------------------------------------------------------
      END SUBROUTINE CCG
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Uzawa algorithm as a smoother.
!------------------------------------------------------------------------------
      SUBROUTINE Uzawa( n, A, M, x, b, r, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER :: A,M
        INTEGER :: Rounds, n
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,k,l,t,k0,k1,dofs,nn,elem,it
        INTEGER, POINTER :: ind(:)
        TYPE(Variable_t), POINTER :: Var
        REAL(KIND=dp) :: st_norm
        REAL(KIND=dp), ALLOCATABLE :: px(:), pb(:), pr(:)
!------------------------------------------------------------------------------

         Var => VariableGet( Mesh % Variables,  &
               CurrentModel % Solver % Variable % Name, ThisOnly=.TRUE. )

         dofs = Var % DOFs

         ALLOCATE( px(n), pr(n), pb(n) )

         CALL MGMv( A,x,r )
         r(1:n) = b(1:n) - r(1:n)
         st_norm = SQRT(SUM(r**2))

IF ( Rounds == 0 ) RETURN

DO it=1,200
         k = 0
         DO i=dofs,n,dofs
           k = k + 1
           px(k) = x(i)
           pb(k) = b(i)
           pr(k) = r(i)
         END DO

         k = 0
         r = b
         DO i=1,n
           IF ( MOD(i,dofs)==0 ) CYCLE
           DO j=A % Rows(i),A % Rows(i+1)-1
             IF ( MOD(A % Cols(j),dofs)==0 ) CYCLE
             r(i) = r(i) - A % Values(j)*x(A % Cols(j))
           END DO
         END DO

         DO i=1,n
           IF ( MOD(i,dofs)==0 ) CYCLE
           r(i) = r(i)/(rphi*A % Values(A % Diag(i)))
         END DO


         k = 0
         DO i=dofs,n,dofs
           k = k+1
           DO j=A % Rows(i),A % Rows(i+1)-1
             IF ( MOD(A % Cols(j),dofs)==0 ) CYCLE
             pb(k) = pb(k) - A % Values(j)*x(A % Cols(j))
             pb(k) = pb(k) - A % Values(j)*r(A % Cols(j))
           END DO
         END DO

         CALL BiCGUzawa( k,A,M,px,pb,pr,Rounds, st_norm*1.d-2 )
         k = 0
         DO i=dofs,n,dofs
           k = k + 1
           x(i) = px(k)
         END DO

         px = x(1:n)
         k = 0
         DO i=1,n
           IF ( MOD(i,dofs)==0 ) CYCLE
           k = k+1
           px(i) = px(i) + r(i)
         END DO

         k = 0
         DO i=1,n
           IF ( MOD(i,dofs)==0 ) CYCLE
           k = k+1
           DO j=A % Rows(i)+dofs-1,A % Rows(i+1)-1,dofs
             px(i) = px(i) - A % Values(j)*x(A % Cols(j)) / &
                   (rphi*A % Values(A % Diag(i)))
           END DO
         END DO
         x(1:n) = px

         CALL MGMv( A,x,r )
         r(1:n) = b(1:n) - r(1:n)

         IF ( it > Rounds ) THEN
           IF ( SQRT(SUM(r**2)) < 0.5_dp*st_norm ) EXIT
         END IF
END DO
!------------------------------------------------------------------------------
      END SUBROUTINE Uzawa
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
     SUBROUTINE UzawaMv( A, x, b )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t) :: A
        INTEGER :: i,j,k,n,q,dofs=3
        REAL(KIND=dp) CONTIG :: x(:),b(:)
        REAL(KIND=dp), ALLOCATABLE :: temp(:)
!------------------------------------------------------------------------------
         n = A % NumberOfRows
         ALLOCATE(temp(n))

         b = 0._dp
         temp = 0._dp

         DO i=1,n
           IF ( MOD(i,dofs)==0 ) CYCLE
           DO j=A % Rows(i)+dofs-1,A % Rows(i+1)-1,dofs
             q = A % Cols(j)/dofs
             temp(i) = temp(i) + A % Values(j)*x(q)
           END DO
         END DO

         DO i=1,n
           IF ( MOD(i,dofs)==0 ) CYCLE
           temp(i) = temp(i)/(rphi*A % Values(A % Diag(i)))
         END DO

         k = 0
         DO i=dofs,n,dofs
           k = k + 1
           DO j=A % Rows(i),A % Rows(i+1)-1
             IF ( MOD(A % Cols(j),dofs)==0 ) CYCLE
             b(k) = b(k) - A % Values(j)*temp(A % Cols(j))
           END DO
         END DO

         k = 0
         DO i=dofs,n,dofs
           k = k + 1
           DO j=A % Rows(i)+dofs-1,A % Rows(i+1)-1,dofs
             q = A % Cols(j)/dofs
             b(k) = b(k) + A % Values(j)*x(q)
           END DO
         END DO
!------------------------------------------------------------------------------
     END SUBROUTINE UzawaMv
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
     SUBROUTINE UzawaPcond( A, b )
!------------------------------------------------------------------------------
        TYPE(Matrix_t) :: A
        REAL(KIND=dp) CONTIG :: b(:)
!------------------------------------------------------------------------------
       REAL(KIND=dp) :: s
       INTEGER :: i,k,dofs=3,n

        n = A % NumberOfRows
        k = 0
        DO i=dofs,n,dofs
          k = k + 1
          s = A % Values(A % Diag(i))
          IF ( ABS(s) > 100*AEPS ) b(k) = b(k) / s
        END DO
!------------------------------------------------------------------------------
     END SUBROUTINE UzawaPcond
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      SUBROUTINE BiCGUzawa( n, A, M, x, b, r, Rounds, reps )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER :: A,M
        INTEGER :: Rounds
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,n
        REAL(KIND=dp) :: alpha,beta,omega,rho,oldrho, reps
        REAL(KIND=dp), ALLOCATABLE :: Pr(:), Ri(:), V(:), S(:), T(:), T1(:), T2(:)
!------------------------------------------------------------------------------
        ALLOCATE( Pr(n), Ri(n), T(n), T1(n), T2(n), S(n), V(n) )
        PR = 0; Ri=0; T=0; T1=0; T2=0; S=0; V=0

        CALL UzawaMv( A, x, r )
        r(1:n) = b(1:n) - r(1:n)

        Ri(1:n) = r(1:n)
        Pr(1:n) = 0
        V(1:n) = 0
        omega  = 1
        alpha  = 0
        oldrho = 1

        DO i=1,200
          rho = MGdot( n, r, Ri )

          beta = alpha * rho / ( oldrho * omega )
          Pr(1:n) = r(1:n) + beta * (Pr(1:n) - omega*V(1:n))

          V(1:n) = Pr(1:n)
          CALL UzawaPcond( A,V )
          T1(1:n) = V(1:n)
          CALL UzawaMv( A, T1, V )

          alpha = rho / MGdot( n, Ri, V )
          S(1:n) = r(1:n) - alpha * V(1:n)

          T(1:n) = S(1:n)
          CALL UzawaPcond( A,T )
          T2(1:n) = T(1:n)
          CALL UzawaMv( A, T2, T )

          omega = MGdot( n,T,S ) / MGdot( n,T,T )
          oldrho = rho
          r(1:n) = S(1:n) - omega*T(1:n)
          x(1:n) = x(1:n) + alpha*T1(1:n) + omega*T2(1:n)

          CALL UzawaMv( A, x, t1 )
          t1(1:n) = b(1:n) - t1(1:n)
          IF ( SQRT(SUM(t1**2)) < reps ) EXIT
        END DO
!------------------------------------------------------------------------------
      END SUBROUTINE BiCGUzawa
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      SUBROUTINE BiCG( n, A, M, x, b, r, Rounds )
!------------------------------------------------------------------------------
        TYPE(Matrix_t), POINTER :: A,M
        INTEGER :: Rounds
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,n
        REAL(KIND=dp) :: alpha,beta,omega,rho,oldrho
!------------------------------------------------------------------------------

        IF ( Rounds <= 0 ) RETURN

        CALL MGmv( A, x, r )
        r(1:n) = b(1:n) - r(1:n)

        Ri(1:n) = r(1:n)
        Pr(1:n) = 0
        V(1:n) = 0
        omega  = 1
        alpha  = 0
        oldrho = 1

        DO i=1,Rounds
          rho = MGdot( n, r, Ri )

          beta = alpha * rho / ( oldrho * omega )
          Pr(1:n) = r(1:n) + beta * (Pr(1:n) - omega*V(1:n))

          V(1:n) = Pr(1:n)
          CALL CRS_LUSolve( n, M, V )
          T1(1:n) = V(1:n)
          CALL MGmv( A, T1, V )

          alpha = rho / MGdot( n, Ri, V )

          S(1:n) = r(1:n) - alpha * V(1:n)

          T(1:n) = S(1:n)
          CALL CRS_LUSolve( n, M, T )
          T2(1:n) = T(1:n)
          CALL MGmv( A, T2, T )
          omega = MGdot( n,T,S ) / MGdot( n,T,T )

          oldrho = rho
          r(1:n) = S(1:n) - omega*T(1:n)
          x(1:n) = x(1:n) + alpha*T1(1:n) + omega*T2(1:n)
        END DO
!------------------------------------------------------------------------------
      END SUBROUTINE BiCG
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
      SUBROUTINE Vanka( n, A, M, x, b, r, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER :: A,M
        INTEGER :: Rounds
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,k,l,n,t,nn,k1,k2,elem,nsize,it
        REAL(KIND=dp) :: s

        LOGICAL :: NS

        TYPE(Variable_t), POINTER :: Var
        TYPE(Element_t), POINTER :: element

        INTEGER, ALLOCATABLE :: ind(:)
        REAL(KIND=dp), ALLOCATABLE :: AL(:,:), h(:)
!------------------------------------------------------------------------------
        Var => VariableGet( Mesh % Variables, &
                 CurrentModel % Solver % Variable % Name, ThisOnly=.TRUE. )

        NS = ( GetVarName( Var ) == 'flow solution' )

        elem = Mesh % NumberOfBulkElements
        nsize = Mesh % MaxElementDOFs*DOFs
        ALLOCATE( AL(nsize,nsize), ind(nsize), h(nsize) )
        AL = 0._dp

        DO it=1,Rounds
          DO t=1,elem
            element => Mesh % Elements(t)
            IF ( ANY(Var % Perm(Element % NodeIndexes)<=0) ) CYCLE

            nn = Element % TYPE % NumberOfnodes
            nsize = nn*DOFs

            k = 0
            DO i=1,nn
              l = Element % Nodeindexes(i)
              DO j=1,DOFs
                k = k +1
                ind(k) = DOFs*(Var % Perm(l)-1)+j
              END DO
            END DO

            DO i=1,nsize
              j = ind(i)
              s = 0._dp
              DO k=A % Rows(j),A % Rows(j+1)-1
                s = s + A % Values(k)*x(A % Cols(k))
              END DO
              h(i) = b(j)-s
            END DO

            IF (NS) THEN
              DO i=1,nsize
                DO j=1,nsize
                  AL(i,j) = CRS_GetMatrixElement( A,ind(i),ind(j) )
                END DO
              END DO
              CALL SolveLinSysInt( nsize,SIZE(AL,1),AL,h )
            ELSE
              h(1:nsize)=h(1:nsize)/A % Values(A % Diag(ind(1:nsize)))
            END IF

            x(ind(1:nsize))=x(ind(1:nsize))+h(1:nsize)
          END DO
        END DO

        DEALLOCATE( AL, h, ind )
!------------------------------------------------------------------------------
      END SUBROUTINE Vanka
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
      SUBROUTINE SolveLinSysInt( N,LDa,A,x )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        INTEGER  N,IPIV(N),LDa,info
        REAL(KIND=dp)  A(LDa,*),x(n)

        IF ( N <= 0 ) RETURN
        CALL DGETRF( N,N,A,LDa,IPIV,INFO )
        CALL DGETRS( 'N',N,1,A,LDa,IPIV,X,N,INFO )
!------------------------------------------------------------------------------
      END SUBROUTINE SolveLinSysInt
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Gauss-Seidel smoother with plenty of comments for testing purposes.
!------------------------------------------------------------------------------
      SUBROUTINE TestGS( n, A, M, x, b, r, Rounds )
!------------------------------------------------------------------------------
        IMPLICIT NONE
        TYPE(Matrix_t), POINTER :: A, M
        INTEGER :: Rounds
        REAL(KIND=dp) CONTIG :: x(:),b(:),r(:)
!------------------------------------------------------------------------------
        INTEGER :: i,j,k,l,n,o,nsize
        REAL(KIND=dp) :: s
        INTEGER, POINTER CONTIG :: Cols(:),Rows(:)
        REAL(KIND=dp), POINTER CONTIG :: Values(:)
!------------------------------------------------------------------------------

        Rows   => A % Rows
        Cols   => A % Cols
        Values => A % Values

        PRINT *,'TestGS: Starting',&
            ASSOCIATED(Rows),ASSOCIATED(Cols),ASSOCIATED(Values),ASSOCIATED(M % diag)
        PRINT *,'TestGS: Sizes',&
            SIZE(Cols),SIZE(Values),SIZE(Rows)-1,SIZE(M % diag),SIZE(b),SIZE(r)
        PRINT *,'TestGS: MinVal',&
            MINVAL(Rows),MINVAL(Cols),MINVAL(Values),MINVAL(M % diag)
        PRINT *,'TestGS: MaxVal',&
            MAXVAL(Rows),MAXVAL(Cols),MAXVAL(Values),MAXVAL(M % diag)

        nsize = SIZE(Cols)


        DO k=1,Rounds

          DO i=1,n
            s = 0.0d0

            DO j=Rows(i),Rows(i+1)-1
              IF(j<1 .OR. j>nsize) THEN
                PRINT *,'TestGs A:',i,j
              END IF
              o = Cols(j)
              IF(o<1 .OR. o>n) THEN
                PRINT *,'TestGs B:',i,j,o
              END IF
              s = s + x(o) * Values(j)
            END DO

            l = M % diag(i)
            IF(l<1 .OR. l>nsize) THEN
              PRINT *,'TestGs C:',i,j,o,l
            END IF
            r(i) = (b(i)-s) / M % Values(l)
            x(i) = x(i) + r(i)
          END DO
        END DO

        PRINT *,'TestGS: Finished'
!------------------------------------------------------------------------------
      END SUBROUTINE TestGS
!------------------------------------------------------------------------------

    END FUNCTION MGSmooth

END MODULE Smoothers

!> \}

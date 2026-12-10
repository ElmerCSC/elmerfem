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
! *  Authors: Juha Ruokolainen, Daniel Reeves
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

!------------------------------------------------------------------------------
!>  Module containing the direct solvers for linear systems given in CRS format.
!> Included are Lapack band matrix solver, multifrontal Umfpack, MUMPS, SuperLU,
!> Pardiso, and NVIDIA's GPU-based cuDSS. Note that many of these are linked in with ElmerSolver only
!> if they are made available at the compilation time.
!------------------------------------------------------------------------------

#include "../config.h"

MODULE DirectSolve

   USE CRSMatrix
   USE SParIterSolve
   USE ParallelUtils, ONLY : ParallelSumVector

   IMPLICIT NONE

   ! How hard MumpsLocal_Factorize tries to grow ICNTL(14), the percentage of
   ! extra working space, when Mumps reports the analysis estimate was too
   ! small. Doubling from 20 five times reaches 640, which is far past what a
   ! merely badly estimated case needs.
   INTEGER, PARAMETER :: MumpsWorkspaceRetries = 5
   INTEGER, PARAMETER :: MumpsWorkspaceMin = 20

CONTAINS

!------------------------------------------------------------------------------
!> Complex coefficient of the 2x2 block at position j (odd column) of the odd row i of
!> the real representation of a complex matrix. A truly complex matrix stores [x -y; y x],
!> read from the odd row only. A real matrix with (re,im) pairs (A % RealComplex) has a
!> general block [A11 A12; A21 A22]; its complex-linear part x = (A11+A22)/2,
!> y = (A21-A12)/2 is returned, the conjugate part (A11-A22)/2, (A12+A21)/2 is dropped.
!> This needs the same sparsity pattern in both rows of a pair, see CheckPairPattern.
!------------------------------------------------------------------------------
  FUNCTION MatrixComplexEntry( A, i, j ) RESULT( z )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A
    INTEGER :: i, j
    COMPLEX(KIND=dp) :: z
    INTEGER :: k

    IF( A % RealComplex .AND. .NOT. A % COMPLEX ) THEN
      k = A % Rows(i+1) + j - A % Rows(i)
      z = CMPLX( 0.5_dp * ( A % Values(j) + A % Values(k+1) ), &
                 0.5_dp * ( A % Values(k) - A % Values(j+1) ), KIND=dp )
    ELSE
      z = CMPLX( A % Values(j), -A % Values(j+1), KIND=dp )
    END IF
!------------------------------------------------------------------------------
  END FUNCTION MatrixComplexEntry
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> A real matrix with (re,im) pairs can be factorized as a complex matrix only if
!> both rows of each pair have the same columns, and the columns come in pairs.
!------------------------------------------------------------------------------
  SUBROUTINE CheckPairPattern( A, Caller )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A
    CHARACTER(*) :: Caller
    INTEGER :: i, j, k, n
    LOGICAL :: Ok

    IF( .NOT. A % RealComplex .OR. A % COMPLEX ) RETURN
    n = A % NumberOfRows
    Ok = ( MOD(n,2) == 0 )
    DO i=1,n-1,2
      IF( .NOT. Ok ) EXIT
      IF( A % Rows(i+1)-A % Rows(i) /= A % Rows(i+2)-A % Rows(i+1) .OR. &
          MOD( A % Rows(i+1)-A % Rows(i), 2 ) /= 0 ) THEN
        Ok = .FALSE.; EXIT
      END IF
      k = A % Rows(i+1)
      DO j=A % Rows(i), A % Rows(i+1)-1, 2
        IF( MOD( A % Cols(j), 2 ) /= 1 .OR. A % Cols(j+1) /= A % Cols(j)+1 .OR. &
            A % Cols(k) /= A % Cols(j) .OR. A % Cols(k+1) /= A % Cols(j+1) ) THEN
          Ok = .FALSE.; EXIT
        END IF
        k = k + 2
      END DO
    END DO
    IF( .NOT. Ok ) CALL Fatal( Caller, 'Real matrix with (re,im) pairs has an incomplete '//&
        '2x2 pair structure, cannot form its complex-linear part!' )
!------------------------------------------------------------------------------
  END SUBROUTINE CheckPairPattern
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solver the complex linear system using direct band matrix solver from of Lapack.
!------------------------------------------------------------------------------
   SUBROUTINE ComplexBandSolver( A,x,b, Free_fact )
!------------------------------------------------------------------------------

     LOGICAL, OPTIONAL :: Free_Fact
     TYPE(Matrix_t) :: A
     REAL(KIND=dp) :: x(*),b(*)
!------------------------------------------------------------------------------


     INTEGER :: i,j,k,istat,Subband,N
     COMPLEX(KIND=dp), ALLOCATABLE :: BA(:,:)

     REAL(KIND=dp), POINTER CONTIG :: Values(:)
     INTEGER, POINTER CONTIG :: Rows(:), Cols(:), Diag(:)

     SAVE BA
!------------------------------------------------------------------------------

     IF ( PRESENT(Free_Fact) ) THEN
       IF ( Free_Fact ) THEN
         IF ( ALLOCATED(BA) ) DEALLOCATE(BA)
         RETURN
       END IF
     END IF

     Rows => A % Rows
     Cols => A % Cols
     Diag => A % Diag
     Values => A % Values

     n = A % NumberOfRows
     x(1:n) = b(1:n)
     n = n / 2

     IF ( A % Format == MATRIX_CRS .AND. .NOT. A % Symmetric ) THEN
       Subband = 0
       DO i=1,N
         DO j=Rows(2*i-1),Rows(2*i)-1,2
           Subband = MAX(Subband,ABS((Cols(j)+1)/2-i))
         END DO
       END DO

       IF ( .NOT.ALLOCATED( BA ) ) THEN

         ALLOCATE( BA(3*SubBand+1,N),stat=istat )

         IF ( istat /= 0 ) THEN
           CALL Fatal( 'ComplexBandSolver', 'Memory allocation error.' )
         END IF

       ELSE IF ( SIZE(BA,1) /= 3*Subband+1 .OR. SIZE(BA,2) /= N ) THEN

         DEALLOCATE( BA )
         ALLOCATE( BA(3*SubBand+1,N),stat=istat )

         IF ( istat /= 0 ) THEN
           CALL Fatal( 'ComplexBandSolver', 'Memory allocation error.' )
         END IF

       END IF

       BA = 0.0D0
       DO i=1,N
         DO j=Rows(2*i-1),Rows(2*i)-1,2
           k = i - (Cols(j)+1)/2 + 2*Subband + 1
           BA(k,(Cols(j)+1)/2) = CMPLX(Values(j), -Values(j+1), KIND=dp )
         END DO
       END DO

       CALL SolveComplexBandLapack( N,1,BA,x,Subband,3*Subband+1 )

     ELSE IF ( A % Format == MATRIX_CRS ) THEN

       Subband = 0
       DO i=1,N
         DO j=Rows(2*i-1),Diag(2*i-1)
           Subband = MAX(Subband,ABS((Cols(j)+1)/2-i))
         END DO
       END DO

       IF ( .NOT.ALLOCATED( BA ) ) THEN

         ALLOCATE( BA(SubBand+1,N),stat=istat )

         IF ( istat /= 0 ) THEN
           CALL Fatal( 'ComplexBandSolver', 'Memory allocation error.' )
         END IF

       ELSE IF ( SIZE(BA,1) /= Subband+1 .OR. SIZE(BA,2) /= N ) THEN

         DEALLOCATE( BA )
         ALLOCATE( BA(SubBand+1,N),stat=istat )

         IF ( istat /= 0 ) THEN
           CALL Fatal( 'ComplexBandSolver', 'Direct solver memory allocation error.' )
         END IF

       END IF

       BA = 0.0D0
       DO i=1,N
         DO j=Rows(2*i-1),Diag(2*i-1)
           k = i - (Cols(j)+1)/2 + 1
           BA(k,(Cols(j)+1)/2) = CMPLX(Values(j), -Values(j+1), KIND=dp )
         END DO
       END DO

       CALL SolveComplexSBandLapack( N,1,BA,x,Subband,Subband+1 )

     END IF
!------------------------------------------------------------------------------
  END SUBROUTINE ComplexBandSolver
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solver the real linear system using direct band matrix solver from of Lapack.
!------------------------------------------------------------------------------
   SUBROUTINE BandSolver( A,x,b,Free_Fact )
!------------------------------------------------------------------------------
     LOGICAL, OPTIONAL :: Free_Fact
     TYPE(Matrix_t) :: A
     REAL(KIND=dp) :: x(*),b(*)
!------------------------------------------------------------------------------

     INTEGER :: i,j,k,istat,Subband,N
     REAL(KIND=dp), ALLOCATABLE :: BA(:,:)

     REAL(KIND=dp), POINTER CONTIG :: Values(:)
     INTEGER, POINTER CONTIG :: Rows(:), Cols(:), Diag(:)

     SAVE BA
!------------------------------------------------------------------------------
     IF ( PRESENT(Free_Fact) ) THEN
       IF ( Free_Fact ) THEN
         IF ( ALLOCATED(BA) ) DEALLOCATE(BA)
         RETURN
       END IF
     END IF

     N = A % NumberOfRows

     x(1:n) = b(1:n)

     Rows => A % Rows
     Cols => A % Cols
     Diag => A % Diag
     Values => A % Values

     IF ( A % Format == MATRIX_CRS ) THEN ! .AND. .NOT. A % Symmetric ) THEN
        Subband = 0
        DO i=1,N
          DO j=Rows(i),Rows(i+1)-1
            Subband = MAX(Subband,ABS(Cols(j)-i))
          END DO
        END DO

        IF ( .NOT.ALLOCATED( BA ) ) THEN

          ALLOCATE( BA(3*SubBand+1,N),stat=istat )

          IF ( istat /= 0 ) THEN
            CALL Fatal( 'BandSolver', 'Memory allocation error.' )
          END IF

        ELSE IF ( SIZE(BA,1) /= 3*Subband+1 .OR. SIZE(BA,2) /= N ) THEN

          DEALLOCATE( BA )
          ALLOCATE( BA(3*SubBand+1,N),stat=istat )

          IF ( istat /= 0 ) THEN
            CALL Fatal( 'BandSolver', 'Memory allocation error.' )
          END IF

       END IF

       BA = 0.0D0
       DO i=1,N
         DO j=Rows(i),Rows(i+1)-1
           k = i - Cols(j) + 2*Subband + 1
           BA(k,Cols(j)) = Values(j)
         END DO
       END DO

       CALL SolveBandLapack( N,1,BA,x,Subband,3*Subband+1 )

     ELSE IF ( A % Format == MATRIX_CRS ) THEN

       Subband = 0
       DO i=1,N
         DO j=Rows(i),Diag(i)
           Subband = MAX(Subband,ABS(Cols(j)-i))
         END DO
       END DO

       IF ( .NOT.ALLOCATED( BA ) ) THEN

         ALLOCATE( BA(SubBand+1,N),stat=istat )

         IF ( istat /= 0 ) THEN
           CALL Fatal( 'BandSolver', 'Memory allocation error.' )
         END IF

       ELSE IF ( SIZE(BA,1) /= Subband+1 .OR. SIZE(BA,2) /= N ) THEN

         DEALLOCATE( BA )
         ALLOCATE( BA(SubBand+1,N),stat=istat )

         IF ( istat /= 0 ) THEN
           CALL Fatal( 'BandSolver', 'Memory allocation error.' )
         END IF

       END IF

       BA = 0.0D0
       DO i=1,N
         DO j=Rows(i),Diag(i)
           k = i - Cols(j) + 1
           BA(k,Cols(j)) = Values(j)
         END DO
       END DO

       CALL SolveSBandLapack( N,1,BA,x,Subband,Subband+1 )

     ELSE IF ( A % Format == MATRIX_BAND ) THEN
       CALL SolveBandLapack( N,1,Values,x,Subband,3*Subband+1 )
     ELSE IF ( A % Format == MATRIX_SBAND ) THEN
       CALL SolveSBandLapack( N,1,Values,x,Subband,Subband+1 )
     END IF

!------------------------------------------------------------------------------
  END SUBROUTINE BandSolver
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solves a linear system using Umfpack multifrontal direct solver courtesy
!> of University of Florida.
!------------------------------------------------------------------------------
  SUBROUTINE UMFPack_SolveSystem( Solver,A,x,b,Free_Fact )
!------------------------------------------------------------------------------
    LOGICAL, OPTIONAL :: Free_Fact
    TYPE(Matrix_t) :: A
    TYPE(Solver_t) :: Solver
    REAL(KIND=dp), TARGET :: x(*), b(*)

    REAL(KIND=dp), POINTER CONTIG :: Values(:)
    INTEGER, POINTER CONTIG :: Rows(:), Cols(:), Diag(:)

#include "../config.h"
#ifdef HAVE_UMFPACK

#ifdef ARCH_32_BITS
#define CAddrInt c_int32_t
#else
#define CAddrInt c_int64_t
#endif
  ! Standard int version
  INTERFACE
    SUBROUTINE umf4def( control ) &
       BIND(C,name='umf4def')
       USE, INTRINSIC :: ISO_C_BINDING
       REAL(C_DOUBLE) :: control(*)
    END SUBROUTINE umf4def

    SUBROUTINE umf4sym( m,n,rows,cols,values,symbolic,control,iinfo ) &
       BIND(C,name='umf4sym')
       USE, INTRINSIC :: ISO_C_BINDING
       INTEGER(C_INT) :: m,n,rows(*),cols(*)
       INTEGER(CAddrInt) ::  symbolic
       REAL(C_DOUBLE) :: Values(*), control(*),iinfo(*)
    END SUBROUTINE umf4sym

    SUBROUTINE umf4num( rows,cols,values,symbolic,numeric, control,iinfo ) &
       BIND(C,name='umf4num')
       USE, INTRINSIC :: ISO_C_BINDING
       INTEGER(C_INT) :: rows(*),cols(*)
       INTEGER(CAddrInt) ::  numeric, symbolic
       REAL(C_DOUBLE) :: Values(*), control(*),iinfo(*)
    END SUBROUTINE umf4num

    SUBROUTINE umf4sol( sys, x, b, numeric, control, iinfo ) &
       BIND(C,name='umf4sol')
       USE, INTRINSIC :: ISO_C_BINDING
       INTEGER(C_INT) :: sys
       INTEGER(CAddrInt) :: numeric
       REAL(C_DOUBLE) :: x(*), b(*), control(*), iinfo(*)
    END SUBROUTINE umf4sol

    SUBROUTINE umf4fsym(symbolic) &
        BIND(C,name='umf4fsym')
        USE, INTRINSIC :: ISO_C_BINDING
        INTEGER(CAddrInt) :: symbolic
    END SUBROUTINE umf4fsym

    SUBROUTINE umf4fnum(numeric) &
        BIND(C,name='umf4fnum')
        USE, INTRINSIC :: ISO_C_BINDING
        INTEGER(CAddrInt) :: numeric
    END SUBROUTINE umf4fnum

  END INTERFACE

  ! Long int version
  INTERFACE
    SUBROUTINE umf4_l_def( control ) &
       BIND(C,name='umf4_l_def')
       USE, INTRINSIC :: ISO_C_BINDING
       REAL(C_DOUBLE) :: control(*)
    END SUBROUTINE umf4_l_def

    SUBROUTINE umf4_l_sym( m,n,rows,cols,values,symbolic,control,iinfo ) &
       BIND(C,name='umf4_l_sym')
       USE, INTRINSIC :: ISO_C_BINDING
       INTEGER(UMFPACK_LONG_FORTRAN_TYPE) :: m,n,rows(*),cols(*)
       INTEGER(CAddrInt) ::  symbolic
       REAL(C_DOUBLE) :: Values(*), control(*),iinfo(*)
    END SUBROUTINE umf4_l_sym

    SUBROUTINE umf4_l_num( rows,cols,values,symbolic,numeric, control,iinfo ) &
       BIND(C,name='umf4_l_num')
       USE, INTRINSIC :: ISO_C_BINDING
       INTEGER(UMFPACK_LONG_FORTRAN_TYPE) :: rows(*),cols(*)
       INTEGER(CAddrInt) ::  numeric, symbolic
       REAL(C_DOUBLE) :: Values(*), control(*),iinfo(*)
    END SUBROUTINE umf4_l_num

    SUBROUTINE umf4_l_sol( sys, x, b, numeric, control, iinfo ) &
       BIND(C,name='umf4_l_sol')
       USE, INTRINSIC :: ISO_C_BINDING
       INTEGER(UMFPACK_LONG_FORTRAN_TYPE) :: sys
       INTEGER(CAddrInt) :: numeric
       REAL(C_DOUBLE) :: x(*), b(*), control(*), iinfo(*)
    END SUBROUTINE umf4_l_sol

    SUBROUTINE umf4_l_fnum(numeric) &
        BIND(C,name='umf4_l_fnum')
        USE, INTRINSIC :: ISO_C_BINDING
        INTEGER(CAddrInt) :: numeric
    END SUBROUTINE umf4_l_fnum

    SUBROUTINE umf4_l_fsym(symbolic) &
        BIND(C,name='umf4_l_fsym')
        USE, INTRINSIC :: ISO_C_BINDING
        INTEGER(CAddrInt) :: symbolic
    END SUBROUTINE umf4_l_fsym
  END INTERFACE

  INTEGER :: i, n, status, sys
  REAL(KIND=dp) :: iInfo(90), Control(20)
  INTEGER(KIND=AddrInt) :: symbolic, zero=0
  INTEGER(KIND=UMFPACK_LONG_FORTRAN_TYPE) :: ln, lsys
  INTEGER(KIND=UMFPACK_LONG_FORTRAN_TYPE), ALLOCATABLE :: LRows(:), LCols(:)

  SAVE iInfo, Control

  LOGICAL :: Factorize, FreeFactorize, stat, BigMode

  IF ( PRESENT(Free_Fact) ) THEN
    IF ( Free_Fact ) THEN
      IF ( A % UMFPack_Numeric/=0 ) THEN
        CALL umf4fnum(A % UMFPack_Numeric)
        A % UMFPack_Numeric = 0
      END IF
      RETURN
    END IF
  END IF

  BigMode = ListGetString( Solver % Values, &
      'Linear System Direct Method' ) == 'big umfpack'

  Factorize = ListGetLogical( Solver % Values, &
     'Linear System Refactorize', stat )
  IF ( .NOT. stat ) Factorize = .TRUE.

  n = A % NumberofRows
  Rows => A % Rows
  Cols => A % Cols
  Diag => A % Diag
  Values => A % Values

  IF ( Factorize .OR. A% UmfPack_Numeric==0 ) THEN
    IF ( A % UMFPack_Numeric /= 0 ) THEN
      IF( BigMode ) THEN
        CALL umf4_l_fnum( A % UMFPack_Numeric )
      ELSE
        CALL umf4fnum( A % UMFPack_Numeric )
      END IF
      A % UMFPack_Numeric = 0
    END IF

    IF ( BigMode ) THEN
      ALLOCATE( LRows(SIZE(Rows)), LCols(SIZE(Cols)) )

      DO i=1,n+1
        LRows(i) = Rows(i)-1
      END DO

      DO i=1,SIZE(Cols)
        LCols(i) = Cols(i)-1
      END DO

      ln = n
      CALL umf4_l_def( Control )
      CALL umf4_l_sym( ln,ln, LRows, LCols, Values, Symbolic, Control, iInfo )
    ELSE
      Rows = Rows-1
      Cols = Cols-1
      CALL umf4def( Control )
      CALL umf4sym( n,n, Rows, Cols, Values, Symbolic, Control, iInfo )
    END IF

    IF (iInfo(1)<0) THEN
      PRINT *, 'Error occurred in umf4sym: ', iInfo(1)
#ifdef __NVCOMPILER
      ERROR STOP 1
#else
      ERROR STOP EXIT_ERROR
#endif
    END IF

    IF ( BigMode ) THEN
      CALL umf4_l_num(LRows, LCols, Values, Symbolic, A % UMFPack_Numeric, Control, iInfo )
    ELSE
      CALL umf4num( Rows, Cols, Values, Symbolic, A % UMFPack_Numeric, Control, iInfo )
    END IF

    IF (iinfo(1)<0) THEN
      PRINT*, 'Error occurred in umf4num: ', iinfo(1)
#ifdef __NVCOMPILER
      ERROR STOP 1
#else
      ERROR STOP EXIT_ERROR
#endif
    ENDIF

    IF ( BigMode ) THEN
      DEALLOCATE( LRows, LCols )
      CALL umf4_l_fsym( Symbolic )
    ELSE
      A % Rows = A % Rows+1
      A % Cols = A % Cols+1
      CALL umf4fsym( Symbolic )
    END IF
  END IF

  IF ( BigMode ) THEN
    lsys = 2
    CALL umf4_l_sol( lsys, x, b, A % UMFPack_Numeric, Control, iInfo )
  ELSE
    sys = 2
    CALL umf4sol( sys, x, b, A % UMFPack_Numeric, Control, iInfo )
  END IF

  IF (iinfo(1)<0) THEN
    PRINT*, 'Error occurred in umf4sol: ', iinfo(1)
#ifdef __NVCOMPILER
    ERROR STOP 1
#else
    ERROR STOP EXIT_ERROR
#endif
  END IF

  FreeFactorize = ListGetLogical( Solver % Values, &
      'Linear System Free Factorization', stat )
  IF ( .NOT. stat ) FreeFactorize = .TRUE.

  IF ( Factorize .AND. FreeFactorize ) THEN
    IF ( BigMode ) THEN
      CALL umf4_l_fnum(A % UMFPack_Numeric)
    ELSE
      CALL umf4fnum(A % UMFPack_Numeric)
    END IF
    A % UMFPack_Numeric = 0
  END IF
#else
   CALL Fatal( 'UMFPack_SolveSystem', 'UMFPACK Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE UMFPack_SolveSystem
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solves a linear system using Cholmod multifrontal direct solver courtesy
!> of University of Florida.
!------------------------------------------------------------------------------
  SUBROUTINE Cholmod_SolveSystem( Solver,A,x,b,Free_fact)
!------------------------------------------------------------------------------
  LOGICAL, OPTIONAL :: Free_Fact
  TYPE(Matrix_t) :: A
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: x(*), b(*)

  INTERFACE
     SUBROUTINE cholmod_ffree(chol) BIND(c,NAME="cholmod_ffree")
       USE Types
       INTEGER(KIND=AddrInt) :: chol
     END SUBROUTINE cholmod_ffree

     FUNCTION cholmod_ffactorize(n,rows,cols,vals,cmplx) RESULT(chol) BIND(c,NAME="cholmod_ffactorize")
        USE Types
        INTEGER :: n, cmplx, Rows(*), Cols(*)
        REAL(KIND=dp) :: Vals(*)
        INTEGER(KIND=AddrInt) :: chol
     END FUNCTION cholmod_ffactorize

     SUBROUTINE cholmod_fsolve(chol, n, x,b) BIND(c,NAME="cholmod_fsolve")
        USE Types
        REAL(KIND=dp) :: x(*), b(*)
        INTEGER :: n
        INTEGER(KIND=AddrInt) :: chol
     END SUBROUTINE cholmod_fsolve
  END INTERFACE

  LOGICAL :: Factorize, FreeFactorize, Found
  INTEGER :: i
  REAL(KIND=dp), POINTER CONTIG :: Vals(:)
  INTEGER, POINTER CONTIG :: Rows(:), Cols(:), Diag(:)

#ifdef HAVE_CHOLMOD
  IF ( PRESENT(Free_Fact) ) THEN
    IF ( Free_Fact ) THEN
      IF ( A % Cholmod/=0 ) THEN
        CALL cholmod_ffree(A % cholmod)
        A % cholmod = 0
      END IF
      RETURN
    END IF
  END IF

  Factorize = ListGetLogical( Solver % Values, &
     'Linear System Refactorize', Found )
  IF ( .NOT. Found ) Factorize = .TRUE.

  IF ( Factorize .OR. A% cholmod==0 ) THEN
    IF ( A % cholmod/=0 ) THEN
      CALL cholmod_ffree(A % cholmod)
      A % cholmod = 0
    END IF

    Rows => A % Rows
    Cols => A % Cols
    Vals => A % Values

    Rows=Rows-1; Cols=Cols-1 ! c numbering
    i=0
    IF(A % Complex) i=1
    A % Cholmod=cholmod_ffactorize(A % NumberOfRows, Rows, Cols, Vals, i)
    Rows=Rows+1; Cols=Cols+1 ! fortran numbering
  END IF

  CALL cholmod_fsolve(A % cholmod, A % NumberOfRows, x, b);

  FreeFactorize = ListGetLogical( Solver % Values, &
      'Linear System Free Factorization', Found )
  IF ( .NOT. Found ) FreeFactorize = .TRUE.

  IF ( Factorize .AND. FreeFactorize ) THEN
    CALL cholmod_ffree(A % cholmod)
    A % cholmod = 0
  END IF
#else
   CALL Fatal( 'Cholmod_SolveSystem', 'Cholmod Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE Cholmod_SolveSystem
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solves a linear system using NVIDIA's GPU cuDSS (CUDA direct sparse solver).
!> Single-GPU only, single MPI. Upper-triangle extraction only for SPD systems.
!> Complex systems always use the general matrix type for factorization (LU).
!> CUDSS_SolveSystem subroutine was written by D. Reeves.
!------------------------------------------------------------------------------
  SUBROUTINE CUDSS_SolveSystem( Solver,A,x,b,Free_fact )
!------------------------------------------------------------------------------
  LOGICAL, OPTIONAL :: Free_Fact
  TYPE(Matrix_t) :: A
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: x(*), b(*)

#ifdef HAVE_CUDSS
  INTERFACE
     FUNCTION cudss_ffactorize(n,nnz,rows,cols,vals,mtype) RESULT(cudss) &
         BIND(c,NAME="cudss_ffactorize")
        USE Types
        INTEGER :: n, nnz, mtype, Rows(*), Cols(*)
        REAL(KIND=dp) :: Vals(*)
        INTEGER(KIND=AddrInt) :: cudss
     END FUNCTION cudss_ffactorize

     SUBROUTINE cudss_fsolve(cudss, n, x, b, status) BIND(c,NAME="cudss_fsolve")
        USE Types
        REAL(KIND=dp) :: x(*), b(*)
        INTEGER :: n, status
        INTEGER(KIND=AddrInt) :: cudss
     END SUBROUTINE cudss_fsolve

     ! Complex counterparts. These take the system in *complex* CSR of order
     ! n = A % NumberOfRows/2, not Elmer's real 2n storage.
     FUNCTION cudss_zfactorize(n,nnz,rows,cols,vals,mtype) RESULT(cudss) &
         BIND(c,NAME="cudss_zfactorize")
        USE Types
        INTEGER :: n, nnz, mtype, Rows(*), Cols(*)
        COMPLEX(KIND=dp) :: Vals(*)
        INTEGER(KIND=AddrInt) :: cudss
     END FUNCTION cudss_zfactorize

     SUBROUTINE cudss_zsolve(cudss, n, x, b, status) BIND(c,NAME="cudss_zsolve")
        USE Types
        COMPLEX(KIND=dp) :: x(*), b(*)
        INTEGER :: n, status
        INTEGER(KIND=AddrInt) :: cudss
     END SUBROUTINE cudss_zsolve

     SUBROUTINE cudss_ffree(cudss) BIND(c,NAME="cudss_ffree")
        USE Types
        INTEGER(KIND=AddrInt) :: cudss
     END SUBROUTINE cudss_ffree
  END INTERFACE

  LOGICAL :: Factorize, FreeFactorize, Found, MatSym, MatPD, Scaled
  INTEGER :: i, j, k, n, ip, nzutd, mtype, allocstat, nnz, SolveOk
  CHARACTER(:), ALLOCATABLE :: mat_type
  INTEGER, POINTER CONTIG :: Rows(:), Cols(:)
  REAL(KIND=dp), POINTER CONTIG :: Vals(:)
  INTEGER, ALLOCATABLE, TARGET :: TRows(:), TCols(:)
  REAL(KIND=dp), ALLOCATABLE, TARGET :: TVals(:)
  INTEGER, ALLOCATABLE :: ZRows(:), ZCols(:)
  COMPLEX(KIND=dp), ALLOCATABLE :: ZVals(:), zb(:), zx(:)

  IF ( PRESENT(Free_Fact) ) THEN
    IF ( Free_Fact ) THEN
      IF ( A % Cudss % Handle/=0 ) THEN
        CALL cudss_ffree(A % Cudss % Handle)
        A % Cudss % Handle = 0
      END IF
      RETURN
    END IF
  END IF

  IF ( ParEnv % PEs > 1 ) THEN
#ifdef HAVE_MPI
    IF ( ASSOCIATED(A % ParallelInfo) ) THEN
      IF ( A % Complex ) THEN
        CALL CUDSS_DistSolveComplex( Solver, A, x, b, Free_Fact )
      ELSE
        CALL CUDSS_DistSolveReal( Solver, A, x, b, Free_Fact )
      END IF
      RETURN
    END IF
#endif
    CALL Fatal('CUDSS_SolveSystem', &
        'cuDSS parallel mode requires ParallelInfo (built by ParallelInitMatrix); '// &
        'the no-ParallelInfo parallel case is not implemented.')
  END IF

  ! A complex system is stored by Elmer as a real one of twice the order,
  ! each complex entry occupying a 2x2 block. n is the complex order; it is
  ! needed on every solve, not just on the ones that refactorize.
  n = A % NumberOfRows
  IF ( A % Complex ) n = A % NumberOfRows / 2

  Factorize = ListGetLogical( Solver % Values, &
     'Linear System Refactorize', Found )
  IF ( .NOT. Found ) Factorize = .TRUE.

  IF ( Factorize .OR. A % Cudss % Handle==0 ) THEN
    IF ( A % Cudss % Handle/=0 ) THEN
      CALL cudss_ffree(A % Cudss % Handle)
      A % Cudss % Handle = 0
    END IF

    ! Linear System Matrix Type Positive Definite keyword (as Pardiso_SolveSystem),
    ! mapped to cuDSS's own matrix types. cuDSS also supports Hermitian matrices,
    ! HPD and Real Symmetric factorization, not implemented, check docs
    mat_type = ListGetString(Solver % Values,'Linear System Matrix Type',Found)
    IF ( Found ) THEN
      SELECT CASE(mat_type)
      CASE('positive definite')
        mtype = 2
      CASE DEFAULT
        mtype = 0
      END SELECT
    ELSE
      MatSym = ListGetLogical(Solver % Values,'Linear System Symmetric', Found)
      MatPD  = ListGetLogical(Solver % Values,'Linear System Positive Definite', Found)

      ! Force unsymmetric mode when "row equilibration" is used.
      Scaled = ListGetLogical(Solver % Values,'Linear System Scaling', Found)
      IF ( .NOT. Found ) Scaled = .TRUE.
      IF ( Scaled .AND. MatSym ) THEN
        IF ( ListGetLogical(Solver % Values,'Linear System Row Equilibration',Found) ) THEN
          CALL Info('CUDSS_SolveSystem', &
              'Row equilibration is on: treating the system as general, as '// &
              'the scaling does not preserve numeric symmetry.', Level=6)
          MatSym = .FALSE.
        END IF
      END IF

      IF ( MatSym .AND. MatPD ) THEN
        mtype = 2
      ELSE
        mtype = 0
      END IF
    END IF

    ! Complex systems always use the general matrix type (same as MUMPS).
    ! Factorization for Hermitian matrices could be implemented. Complex
    ! symmetric systems would be more complicated. Check cuDSS data types.
    IF ( A % Complex .AND. mtype /= 0 ) THEN
      CALL Info('CUDSS_SolveSystem', &
          'Complex system: using the general cuDSS matrix type, the only one '// &
          'cuDSS documents for complex values other than the Hermitian ones.', &
          Level=6)
      mtype = 0
    END IF

    IF ( A % Complex ) THEN
      ! Pack the real 2n x 2n storage into complex CSR of order n. The
      ! conventions are those of ZMumps_SolveSystem: complex row i/2+1 is
      ! taken from real row i (odd), its entries stride by two, the complex
      ! column is Cols(j)/2+1 and the value is CMPLX(Values(j),-Values(j+1)).
      nnz = (A % Rows(A % NumberOfRows+1)-1) / 4

      ALLOCATE( ZRows(n+1), ZCols(nnz), ZVals(nnz), STAT=allocstat )
      IF ( allocstat /= 0 ) THEN
        CALL Fatal('CUDSS_SolveSystem', &
            'Memory allocation for the complex matrix failed')
      END IF

      k = 0
      ZRows(1) = 1
      DO i=1,A % NumberOfRows,2
        ip = i/2 + 1
        DO j=A % Rows(i),A % Rows(i+1)-1,2
          k = k + 1
          ZCols(k) = A % Cols(j)/2 + 1
          ZVals(k) = MatrixComplexEntry( A, i, j )
        END DO
        ZRows(ip+1) = k + 1
      END DO

      A % Cudss % Handle = cudss_zfactorize( n, nnz, ZRows, ZCols, ZVals, mtype )
      DEALLOCATE( ZRows, ZCols, ZVals )

      IF ( A % Cudss % Handle == 0 ) THEN
        CALL Fatal('CUDSS_SolveSystem','cuDSS analysis/factorization failed.')
      END IF
    ! real general system,
    ELSE IF ( mtype == 0 ) THEN
      Rows => A % Rows
      Cols => A % Cols
      Vals => A % Values
    ELSE
      ! mtype is 2 here: copy upper triangular part of symmetric positive definite system
      nzutd = 0
      DO i=1,A % NumberOfRows
        nzutd = nzutd + A % Rows(i+1)-A % Diag(i)
      END DO

      ALLOCATE( TVals(nzutd), TCols(nzutd), TRows(A % NumberOfRows+1), STAT=allocstat )
      IF ( allocstat /= 0 ) THEN
        CALL Fatal('CUDSS_SolveSystem', &
            'Memory allocation for row and column indices failed')
      END IF

      TRows(1) = 1
      DO i=1,A % NumberOfRows
        nzutd = A % Rows(i+1)-A % Diag(i)
        TRows(i+1) = TRows(i)+nzutd
        DO j=0,nzutd-1
          TCols(TRows(i)+j) = A % Cols(A % Diag(i)+j)
          TVals(TRows(i)+j) = A % Values(A % Diag(i)+j)
        END DO
      END DO

      Rows => TRows
      Cols => TCols
      Vals => TVals
    END IF

    IF ( .NOT. A % Complex ) THEN
      nnz = Rows(A % NumberOfRows+1)-1
      A % Cudss % Handle = cudss_ffactorize( A % NumberOfRows, nnz, Rows, Cols, Vals, mtype )

      IF ( mtype /= 0 ) DEALLOCATE( TRows, TCols, TVals )

      IF ( A % Cudss % Handle == 0 ) THEN
        CALL Fatal('CUDSS_SolveSystem','cuDSS analysis/factorization failed.')
      END IF
    END IF
  END IF

  IF ( A % Complex ) THEN
    ALLOCATE( zb(n), zx(n), STAT=allocstat )
    IF ( allocstat /= 0 ) THEN
      CALL Fatal('CUDSS_SolveSystem', &
          'Memory allocation for the complex right-hand side failed')
    END IF

    DO i=1,A % NumberOfRows,2
      zb(i/2+1) = CMPLX( b(i), b(i+1), KIND=dp )
    END DO

    CALL cudss_zsolve( A % Cudss % Handle, n, zx, zb, SolveOk )
    IF ( SolveOk == 0 ) THEN
      DEALLOCATE( zb, zx )
      CALL Fatal('CUDSS_SolveSystem','cuDSS solve failed.')
    END IF

    DO i=1,A % NumberOfRows,2
      x(i)   = REAL( zx(i/2+1), KIND=dp )
      x(i+1) = AIMAG( zx(i/2+1) )
    END DO

    DEALLOCATE( zb, zx )
  ELSE
    CALL cudss_fsolve( A % Cudss % Handle, A % NumberOfRows, x, b, SolveOk )
    IF ( SolveOk == 0 ) CALL Fatal('CUDSS_SolveSystem','cuDSS solve failed.')
  END IF

  FreeFactorize = ListGetLogical( Solver % Values, &
      'Linear System Free Factorization', Found )
  IF ( .NOT. Found ) FreeFactorize = .TRUE.

  IF ( Factorize .AND. FreeFactorize ) THEN
    CALL cudss_ffree(A % Cudss % Handle)
    A % Cudss % Handle = 0
  END IF
#else
   CALL Fatal( 'CUDSS_SolveSystem', 'cuDSS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE CUDSS_SolveSystem
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Distributed (MGMN) cuDSS solve for a general real system
!> Ranks are assigned contiguous range of global indices with ContinuousNumbering 
!> for the rows they own. Then cuDSS receives non-overlapping block-row partition.
!------------------------------------------------------------------------------
  SUBROUTINE CUDSS_DistSolveReal( Solver, A, x, b, Free_Fact )
!------------------------------------------------------------------------------
#ifdef HAVE_CUDSS
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
#endif
    LOGICAL, OPTIONAL :: Free_Fact
    LOGICAL :: FreeFactorize
    TYPE(Solver_t) :: Solver
    TYPE(Matrix_t) :: A
    REAL(KIND=dp) :: x(*), b(*)

#ifdef HAVE_CUDSS
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif
    INTERFACE
      ! cudss is in/out: 0 on the first factorization (a context is created),
      ! the live context thereafter (reused handle, factors rebuilt), 0 on failure.
      ! reuse_pivoting (0/1): on a value-only refactorization, run
      ! CUDSS_PHASE_REFACTORIZATION (reuse the pivot pattern) instead of
      ! CUDSS_PHASE_FACTORIZATION. Ignored on the first build / a rebuild.
      SUBROUTINE cudss_dfactorize_par(cudss,nglob,nnz_glob,nloc,nnzloc,first_row,last_row, &
          rows,cols,vals,mtype,reuse_pivoting,fcomm) BIND(c,NAME="cudss_dfactorize_par")
        USE Types
        INTEGER(KIND=AddrInt) :: cudss
        INTEGER :: nglob,nnz_glob,nloc,nnzloc,first_row,last_row,mtype,reuse_pivoting,fcomm
        INTEGER :: rows(*), cols(*)
        REAL(KIND=dp) :: vals(*)
      END SUBROUTINE cudss_dfactorize_par

      SUBROUTINE cudss_fsolve(cudss, n, x, b, status) BIND(c,NAME="cudss_fsolve")
        USE Types
        REAL(KIND=dp) :: x(*), b(*)
        INTEGER :: n, status
        INTEGER(KIND=AddrInt) :: cudss
      END SUBROUTINE cudss_fsolve
    END INTERFACE

    LOGICAL :: Factorize, Found
    INTEGER :: n, i, nOwnLoc, gStartLoc, nGlob, nnzLoc, nnzGlob
    INTEGER :: first_row, last_row, mtype, SolveOk, ierr, reuse_piv
    INTEGER, ALLOCATABLE :: Owner(:), Rloc(:), Cloc(:)
    REAL(KIND=dp), ALLOCATABLE :: Vloc(:), bsum(:), bloc(:), xloc(:)

    ! Free-only entry (matches the serial path's Free_Fact handling).
    IF ( PRESENT(Free_Fact) ) THEN
      IF ( Free_Fact ) THEN
        CALL CUDSS_FreeHandle( A )
        RETURN
      END IF
    END IF

    n = A % NumberOfRows

    ! Global continuous numbering. Caching is checked in CUDSS_GRenumberAndCount 
    CALL CUDSS_GRenumberAndCount( A )
    nOwnLoc   = A % Cudss % nOwnLoc
    gStartLoc = A % Cudss % gStartLoc
    nGlob     = A % Cudss % nGlob

    ALLOCATE( Owner(n) )
    Owner = MERGE( 1, 0, A % Gorder > gStartLoc .AND. A % Gorder <= gStartLoc + nOwnLoc )

    first_row = gStartLoc                 ! 0-based, inclusive
    last_row  = gStartLoc + nOwnLoc - 1   ! empty rank: last_row = first_row-1

    mtype = 0   ! real general only in this draft

    Factorize = ListGetLogical( Solver % Values, 'Linear System Refactorize', Found )
    IF ( .NOT. Found ) Factorize = .TRUE.

    IF ( Factorize .OR. A % Cudss % Handle==0 ) THEN
      ! No full free here: cudss_dfactorize_par reuses the live handle/comm layer
      ! when A % Cudss % Handle is set and only rebuilds the factors, which avoids the
      ! per-timestep comm-layer leak in the distributed path.

      ! Reuse the pivot pattern on a value-only refactorization
      ! when the user asks for it; the first build always full-factorizes.
      reuse_piv = 0
      IF ( ListGetLogical( Solver % Values, 'Linear System Reuse Pivoting', Found ) ) &
          reuse_piv = 1

      ! Assemble the owned rows into one fully summed CSR with global column
      ! indices. This is where the shared interface rows are summed into their
      ! owner -- the clean partition does not overlap, so cuDSS does not sum.
      CALL CUDSS_AssembleOwnedRowsR( A, Owner, nOwnLoc, gStartLoc, &
              Rloc, Cloc, Vloc, nnzLoc )
      CALL MPI_ALLREDUCE( nnzLoc, nnzGlob, 1, MPI_INTEGER, MPI_SUM, A % Comm, ierr )

      CALL cudss_dfactorize_par( A % Cudss % Handle, nGlob, nnzGlob, nOwnLoc, nnzLoc, &
              first_row, last_row, Rloc, Cloc, Vloc, mtype, reuse_piv, A % Comm )
      DEALLOCATE( Rloc, Cloc, Vloc )

      IF ( A % Cudss % Handle == 0 ) &
          CALL Fatal('CUDSS_SolveSystem','distributed cuDSS factorization failed.')
    END IF

    ! Right-hand side: ParallelSumVector makes every shared row hold the full,
    ! summed value on all sharers; we then take the owned rows into the local
    ! block. b itself is left untouched (work on a copy).
    ALLOCATE( bsum(n), bloc(MAX(nOwnLoc,1)), xloc(MAX(nOwnLoc,1)) )
    bsum(1:n) = b(1:n)
    CALL ParallelSumVector( A, bsum )
    DO i=1,n
      IF ( Owner(i)==1 ) bloc(A % Gorder(i)-gStartLoc) = bsum(i)
    END DO
    DEALLOCATE( bsum )

    CALL cudss_fsolve( A % Cudss % Handle, nOwnLoc, xloc, bloc, SolveOk )
    IF ( SolveOk == 0 ) &
        CALL Fatal('CUDSS_SolveSystem','distributed cuDSS solve failed.')

    ! Scatter the owned solution onto our rows, then let the shared rows pick up
    ! their owner's value (the non-owned rows are zero going into the sum, and
    ! adding zero is exact), exactly as MumpsScatterSolutionR does.
    x(1:n) = 0.0_dp
    DO i=1,n
      IF ( Owner(i)==1 ) x(i) = xloc(A % Gorder(i)-gStartLoc)
    END DO
    CALL ParallelSumVector( A, x(1:n) )

    DEALLOCATE( bloc, xloc, Owner )

    FreeFactorize = ListGetLogical( Solver % Values, &
        'Linear System Free Factorization', Found )
    IF( Found .and. FreeFactorize ) then
      Call Warn('CUDSS_DistSolveReal','Freeing factorization of distributed cuDSS solver is not available.')
    END IF
#else
    CALL Fatal( 'CUDSS_DistSolveReal', 'cuDSS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE CUDSS_DistSolveReal
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Distributed (MGMN) cuDSS solve for a complex system.
!> Renumbers/reassembles in real 2x2-block representation of complex system and then
!> uses that to factorize in complex arithmetic (CUDSS_C_64F) in cuDSS. 
!> If the renumbering/reassembling of consecutive rows is not unanimous across ranks,
!> then falls back to real factorization of the original 2x2-block matrix.
!------------------------------------------------------------------------------
  SUBROUTINE CUDSS_DistSolveComplex( Solver, A, x, b, Free_Fact )
!------------------------------------------------------------------------------
#ifdef HAVE_CUDSS
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
#endif
    LOGICAL, OPTIONAL :: Free_Fact
    LOGICAL :: FreeFactorize
    TYPE(Solver_t) :: Solver
    TYPE(Matrix_t) :: A
    REAL(KIND=dp) :: x(*), b(*)

#ifdef HAVE_CUDSS
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif
    INTERFACE
      ! cudss is in/out: 0 on the first factorization (a context is created),
      ! the live context thereafter (reused handle, factors rebuilt), 0 on failure.
      ! reuse_pivoting (0/1): on a value-only refactorization, run
      ! CUDSS_PHASE_REFACTORIZATION (reuse the pivot pattern) instead of
      ! CUDSS_PHASE_FACTORIZATION. Ignored on the first build / a rebuild.
      SUBROUTINE cudss_zdfactorize_par(cudss,nglob,nnz_glob,nloc,nnzloc,first_row,last_row, &
          rows,cols,vals,mtype,reuse_pivoting,fcomm) BIND(c,NAME="cudss_zdfactorize_par")
        USE Types
        INTEGER(KIND=AddrInt) :: cudss
        INTEGER :: nglob,nnz_glob,nloc,nnzloc,first_row,last_row,mtype,reuse_pivoting,fcomm
        INTEGER :: rows(*), cols(*)
        COMPLEX(KIND=dp) :: vals(*)
      END SUBROUTINE cudss_zdfactorize_par

      SUBROUTINE cudss_zsolve(cudss, n, x, b, status) BIND(c,NAME="cudss_zsolve")
        USE Types
        COMPLEX(KIND=dp) :: x(*), b(*)
        INTEGER :: n, status
        INTEGER(KIND=AddrInt) :: cudss
      END SUBROUTINE cudss_zsolve
    END INTERFACE

    LOGICAL :: Factorize, Found
    INTEGER :: n, i, lc, nOwnLoc, gStartLoc, nOwnC, gStartC, nGlob, nGlobC
    INTEGER :: nnzLoc, nnzLocC, nnzGlobC, first_row, last_row, mtype, SolveOk, ierr
    INTEGER :: evenLoc, evenAll, reuse_piv
    INTEGER, ALLOCATABLE :: Owner(:), Rloc(:), Cloc(:), ZRloc(:), ZCloc(:)
    REAL(KIND=dp), ALLOCATABLE :: Vloc(:), bsum(:)
    COMPLEX(KIND=dp), ALLOCATABLE :: ZVloc(:), zbloc(:), zxloc(:)

    ! Free-only entry.
    IF ( PRESENT(Free_Fact) ) THEN
      IF ( Free_Fact ) THEN
        CALL CUDSS_FreeHandle( A )
        RETURN
      END IF
    END IF

    n = A % NumberOfRows

    ! Global continuous numbering. Caching is checked in CUDSS_GRenumberAndCount.
    CALL CUDSS_GRenumberAndCount( A )
    nOwnLoc   = A % Cudss % nOwnLoc
    gStartLoc = A % Cudss % gStartLoc
    nGlob     = A % Cudss % nGlob

    ALLOCATE( Owner(n) )
    Owner = MERGE( 1, 0, A % Gorder > gStartLoc .AND. A % Gorder <= gStartLoc + nOwnLoc )

    ! Complex blocks need an even owned base and count on every rank; the choice
    ! must be unanimous or the collective factorize would diverge. If it does not
    ! hold everywhere, fall back to the real-ERF driver (which redoes the
    ! numbering, harmlessly, since it is deterministic).
    evenLoc = 0
    IF ( MODULO(gStartLoc,2)==0 .AND. MODULO(nOwnLoc,2)==0 ) evenLoc = 1
    CALL MPI_ALLREDUCE( evenLoc, evenAll, 1, MPI_INTEGER, MPI_MIN, A % Comm, ierr )
    IF ( evenAll == 0 ) THEN
      DEALLOCATE( Owner )
      CALL Info('CUDSS_SolveSystem', &
          'Complex blocks do not number cleanly; using the real 2x2-block form.', Level=6)
      CALL CUDSS_DistSolveReal( Solver, A, x, b, Free_Fact )
      RETURN
    END IF

    nOwnC   = nOwnLoc / 2
    gStartC = gStartLoc / 2
    nGlobC  = nGlob / 2

    first_row = gStartC                 ! 0-based complex, inclusive
    last_row  = gStartC + nOwnC - 1

    mtype = 0   ! general (the complex systems Elmer sends here are not Hermitian)

    Factorize = ListGetLogical( Solver % Values, 'Linear System Refactorize', Found )
    IF ( .NOT. Found ) Factorize = .TRUE.

    IF ( Factorize .OR. A % Cudss % Handle==0 ) THEN
      ! No full free here: cudss_zdfactorize_par reuses the live handle/comm layer
      ! when A % Cudss % Handle is set and only rebuilds the factors, which avoids the
      ! per-timestep comm-layer leak in the distributed path.

      ! Reuse the pivot pattern on a value-only refactorization
      ! when the user asks for it; the first build always full-factorizes.
      reuse_piv = 0
      IF ( ListGetLogical( Solver % Values, 'Linear System Reuse Pivoting', Found ) ) &
          reuse_piv = 1

      ! Assemble the owned scalar rows (real, summed), then pack the 2x2 blocks
      ! into a complex CSR of order nOwnC.
      CALL CUDSS_AssembleOwnedRowsR( A, Owner, nOwnLoc, gStartLoc, &
              Rloc, Cloc, Vloc, nnzLoc )
      CALL CUDSS_PackOwnedComplex( Rloc, Cloc, Vloc, nOwnC, &
              ZRloc, ZCloc, ZVloc, nnzLocC )
      DEALLOCATE( Rloc, Cloc, Vloc )

      CALL MPI_ALLREDUCE( nnzLocC, nnzGlobC, 1, MPI_INTEGER, MPI_SUM, A % Comm, ierr )

      CALL cudss_zdfactorize_par( A % Cudss % Handle, nGlobC, nnzGlobC, nOwnC, nnzLocC, &
              first_row, last_row, ZRloc, ZCloc, ZVloc, mtype, reuse_piv, A % Comm )
      DEALLOCATE( ZRloc, ZCloc, ZVloc )

      IF ( A % Cudss % Handle == 0 ) &
          CALL Fatal('CUDSS_SolveSystem','distributed complex cuDSS factorization failed.')
    END IF

    ! Right-hand side: sum shared contributions in the real 2n vector, then pack
    ! each owned block's (Re,Im) scalar pair into one complex entry.
    ALLOCATE( bsum(n), zbloc(MAX(nOwnC,1)), zxloc(MAX(nOwnC,1)) )
    bsum(1:n) = b(1:n)
    CALL ParallelSumVector( A, bsum )
    DO i=1,n,2                                  ! odd scalar rows = block first rows
      IF ( Owner(i)==1 ) THEN
        lc = (A % Gorder(i)+1)/2 - gStartC      ! local complex row
        zbloc(lc) = CMPLX( bsum(i), bsum(i+1), KIND=dp )
      END IF
    END DO
    DEALLOCATE( bsum )

    CALL cudss_zsolve( A % Cudss % Handle, nOwnC, zxloc, zbloc, SolveOk )
    IF ( SolveOk == 0 ) &
        CALL Fatal('CUDSS_SolveSystem','distributed complex cuDSS solve failed.')

    ! Scatter the owned solution back into the real 2n vector (Re,Im per block),
    ! then let the shared rows pick up their owner's value.
    x(1:n) = 0.0_dp
    DO i=1,n,2
      IF ( Owner(i)==1 ) THEN
        lc = (A % Gorder(i)+1)/2 - gStartC
        x(i)   = REAL( zxloc(lc), KIND=dp )
        x(i+1) = AIMAG( zxloc(lc) )
      END IF
    END DO
    CALL ParallelSumVector( A, x(1:n) )

    DEALLOCATE( zbloc, zxloc, Owner )

    FreeFactorize = ListGetLogical( Solver % Values, &
        'Linear System Free Factorization', Found )
    IF( Found .AND. FreeFactorize ) THEN
      Call Warn('CUDSS_DistSolveComplex','Freeing factorization of distributed cuDSS solver is not available.')
    END IF
#else
    CALL Fatal( 'CUDSS_DistSolveComplex', 'cuDSS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE CUDSS_DistSolveComplex
!------------------------------------------------------------------------------


#ifdef HAVE_CUDSS
!------------------------------------------------------------------------------
!> Global contiguous renumbering of dofs with ContinuousNumbering and counting
!> global dofs with MPI_ALLREDUCE for CUDSS MGMN. This rank is assigned to rows
!> [gStartLoc+1, gStartLoc+nOwnLoc] in the global system.
!> Cached numbering is used if A % cudss % nOwnLoc >= 0 and A % Gorder is associated.
!------------------------------------------------------------------------------
  SUBROUTINE CUDSS_GRenumberAndCount( A )
!------------------------------------------------------------------------------
#ifdef ELMER_HAVE_MPI_MODULE
    USE mpi
#endif
    TYPE(Matrix_t) :: A
#ifdef ELMER_HAVE_MPIF_HEADER
    INCLUDE 'mpif.h'
#endif
    INTEGER, ALLOCATABLE :: Owner(:)
    INTEGER :: n, ierr
!------------------------------------------------------------------------------
    n = A % NumberOfRows

    ! Cache hit
    IF ( A % Cudss % nOwnLoc >= 0 .AND. ASSOCIATED(A % Gorder) ) THEN
      IF ( SIZE(A % Gorder) == n ) RETURN
    END IF

    IF ( ASSOCIATED(A % Gorder) ) DEALLOCATE(A % Gorder)
    ALLOCATE( A % Gorder(n), Owner(n) )
    CALL ContinuousNumbering( A % ParallelInfo, A % Perm, A % Gorder, Owner, &
            nOwn=A % Cudss % nOwnLoc, gStart=A % Cudss % gStartLoc )
    CALL MPI_ALLREDUCE( SUM(Owner), A % Cudss % nGlob, 1, MPI_INTEGER, MPI_SUM, &
            A % Comm, ierr )
    DEALLOCATE( Owner )
!------------------------------------------------------------------------------
  END SUBROUTINE CUDSS_GRenumberAndCount
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Free the stored cuDSS factorization handle if one is held, then clear it.
!> Shared by the distributed drivers for the free-only entry, the refactor
!> teardown, and the post-solve free.
!------------------------------------------------------------------------------
  SUBROUTINE CUDSS_FreeHandle( A )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A
    INTERFACE
      SUBROUTINE cudss_ffree(cudss) BIND(c,NAME="cudss_ffree")
        USE Types
        INTEGER(KIND=AddrInt) :: cudss
      END SUBROUTINE cudss_ffree
    END INTERFACE
    IF ( A % Cudss % Handle /= 0 ) THEN
      CALL cudss_ffree( A % Cudss % Handle )
      A % Cudss % Handle = 0
    END IF
    ! Invalidate the cached MGMN renumbering; the next factorization recomputes
    ! it. A % Gorder is left for FreeMatrix to release (it is shared storage).
    A % Cudss % nOwnLoc = -1
!------------------------------------------------------------------------------
  END SUBROUTINE CUDSS_FreeHandle
!------------------------------------------------------------------------------
#endif


!------------------------------------------------------------------------------
!> Pack an owned-block real 2x2 CSR (scalar-row space, as produced by
!> CUDSS_AssembleOwnedRowsR) into a complex CSR of order nOwnC. 
!> The complex CSR values are collected from the odd rows of the real 
!> 2x2-block matrix.
!------------------------------------------------------------------------------
  SUBROUTINE CUDSS_PackOwnedComplex( Rloc, Cloc, Vloc, nOwnC, &
             ZRloc, ZCloc, ZVloc, nnzLocC )
!------------------------------------------------------------------------------
    INTEGER :: Rloc(:), Cloc(:), nOwnC, nnzLocC
    INTEGER, ALLOCATABLE :: ZRloc(:), ZCloc(:)
    REAL(KIND=dp) :: Vloc(:)
    COMPLEX(KIND=dp), ALLOCATABLE :: ZVloc(:)
    INTEGER :: kc, p, hi, q, nnzR
!------------------------------------------------------------------------------
    ! Complex nnz = half the real nnz of the odd rows. The odd scalar row of
    ! block kc is local row 2*kc-1.
    nnzR = 0
    DO kc=1,nOwnC
      nnzR = nnzR + ( Rloc(2*kc) - Rloc(2*kc-1) )
    END DO
    nnzLocC = nnzR / 2

    ALLOCATE( ZRloc(nOwnC+1), ZCloc(MAX(nnzLocC,1)), ZVloc(MAX(nnzLocC,1)) )
    ZRloc(1) = 1
    q = 0
    DO kc=1,nOwnC
      p  = Rloc(2*kc-1)
      hi = Rloc(2*kc) - 1
      DO WHILE ( p < hi )
        ! Expect the ERF pair: col 2m-1 (a) immediately followed by col 2m (-b).
        IF ( Cloc(p+1) /= Cloc(p)+1 .OR. MODULO(Cloc(p),2)/=1 ) &
            CALL Fatal('CUDSS_PackOwnedComplex', &
                'Owned real block is not in 2x2 ERF pairing; cannot pack to complex.')
        q = q + 1
        ZCloc(q) = (Cloc(p)+1)/2                         ! global complex column (1-based)
        ZVloc(q) = CMPLX( Vloc(p), -Vloc(p+1), KIND=dp ) ! a + b i
        p = p + 2
      END DO
      ZRloc(kc+1) = q + 1
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CUDSS_PackOwnedComplex
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Build the fully assembled CSR of this rank's owned rows for the distributed
!> cuDSS solve. Every local row is sent to the rank that owns it (owned rows go
!> to self), tagged with global row and column indices; the owner accumulates
!> all contributions, summing the partial interface rows that several
!> partitions hold. Duplicate columns within a row are merged so the result is
!> a clean CSR (global 1-based column indices, owned rows in global order).
!------------------------------------------------------------------------------
  SUBROUTINE CUDSS_AssembleOwnedRowsR( A, Owner, nOwnLoc, gStartLoc, &
             Rloc, Cloc, Vloc, nnzLoc )
!------------------------------------------------------------------------------
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
    TYPE(Matrix_t) :: A
    INTEGER :: Owner(:), nOwnLoc, gStartLoc, nnzLoc
    INTEGER, ALLOCATABLE :: Rloc(:), Cloc(:)
    REAL(KIND=dp), ALLOCATABLE :: Vloc(:)
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif
    INTEGER, POINTER :: nb(:)
    INTEGER :: PEs, me, n, i, j, k, tgt, ierr, nsend, nrecv, lr, p, q, lo, hi, col, ndist
    INTEGER, ALLOCATABLE :: scnt(:), sdsp(:), rcnt(:), rdsp(:), pos(:)
    INTEGER, ALLOCATABLE :: sGrow(:), sGcol(:), rGrow(:), rGcol(:)
    REAL(KIND=dp), ALLOCATABLE :: sVal(:), rVal(:)
    INTEGER, ALLOCATABLE :: cnt(:), stageRow(:), stageCol(:)
    REAL(KIND=dp), ALLOCATABLE :: stageVal(:)
    REAL(KIND=dp) :: v
!------------------------------------------------------------------------------
    n   = A % NumberOfRows
    PEs = ParEnv % PEs
    me  = ParEnv % MyPE

    ALLOCATE( scnt(PEs), sdsp(PEs), rcnt(PEs), rdsp(PEs), pos(PEs) )

    ! Count entries bound for each row's owner (owned rows -> self).
    scnt = 0
    DO i=1,n
      IF ( Owner(i)==1 ) THEN
        tgt = me
      ELSE
        nb => A % ParallelInfo % NeighbourList(i) % Neighbours
        tgt = nb(1)
      END IF
      scnt(tgt+1) = scnt(tgt+1) + ( A % Rows(i+1) - A % Rows(i) )
    END DO

    sdsp(1) = 0
    DO i=2,PEs
      sdsp(i) = sdsp(i-1) + scnt(i-1)
    END DO
    nsend = sdsp(PEs) + scnt(PEs)
    ALLOCATE( sGrow(MAX(nsend,1)), sGcol(MAX(nsend,1)), sVal(MAX(nsend,1)) )

    ! Pack (global row, global column, value) grouped by target rank.
    pos = sdsp
    DO i=1,n
      IF ( Owner(i)==1 ) THEN
        tgt = me
      ELSE
        nb => A % ParallelInfo % NeighbourList(i) % Neighbours
        tgt = nb(1)
      END IF
      DO j=A % Rows(i), A % Rows(i+1)-1
        pos(tgt+1) = pos(tgt+1) + 1
        sGrow(pos(tgt+1)) = A % Gorder(i)
        sGcol(pos(tgt+1)) = A % Gorder(A % Cols(j))
        sVal (pos(tgt+1)) = A % Values(j)
      END DO
    END DO

    CALL MPI_ALLTOALL( scnt, 1, MPI_INTEGER, rcnt, 1, MPI_INTEGER, A % Comm, ierr )
    rdsp(1) = 0
    DO i=2,PEs
      rdsp(i) = rdsp(i-1) + rcnt(i-1)
    END DO
    nrecv = rdsp(PEs) + rcnt(PEs)

    ALLOCATE( rGrow(MAX(nrecv,1)), rGcol(MAX(nrecv,1)), rVal(MAX(nrecv,1)) )
    CALL MPI_ALLTOALLV( sGrow, scnt, sdsp, MPI_INTEGER, &
                        rGrow, rcnt, rdsp, MPI_INTEGER, A % Comm, ierr )
    CALL MPI_ALLTOALLV( sGcol, scnt, sdsp, MPI_INTEGER, &
                        rGcol, rcnt, rdsp, MPI_INTEGER, A % Comm, ierr )
    CALL MPI_ALLTOALLV( sVal, scnt, sdsp, MPI_DOUBLE_PRECISION, &
                        rVal, rcnt, rdsp, MPI_DOUBLE_PRECISION, A % Comm, ierr )
    DEALLOCATE( sGrow, sGcol, sVal )

    ! Bin received entries by owned local row (global row - gStartLoc).
    ALLOCATE( cnt(MAX(nOwnLoc,1)) )
    cnt = 0
    DO k=1,nrecv
      lr = rGrow(k) - gStartLoc
      IF ( lr < 1 .OR. lr > nOwnLoc ) &
          CALL Fatal('CUDSS_AssembleOwnedRowsR', &
              'Received a row this rank does not own; numbering is inconsistent.')
      cnt(lr) = cnt(lr) + 1
    END DO

    ALLOCATE( stageRow(nOwnLoc+1) )
    stageRow(1) = 1
    DO lr=1,nOwnLoc
      stageRow(lr+1) = stageRow(lr) + cnt(lr)
    END DO

    ALLOCATE( stageCol(MAX(nrecv,1)), stageVal(MAX(nrecv,1)) )
    cnt = stageRow(1:nOwnLoc)          ! running insertion position per row
    DO k=1,nrecv
      lr = rGrow(k) - gStartLoc
      stageCol(cnt(lr)) = rGcol(k)
      stageVal(cnt(lr)) = rVal(k)
      cnt(lr) = cnt(lr) + 1
    END DO
    DEALLOCATE( rGrow, rGcol, rVal )

    ! Sort each row segment by column and count the distinct columns, so the
    ! merged CSR can be sized exactly. Segments are small (partitions/elements
    ! touching the dof), so an insertion sort is fine.
    ALLOCATE( Rloc(nOwnLoc+1) )
    nnzLoc = 0
    DO lr=1,nOwnLoc
      lo = stageRow(lr); hi = stageRow(lr+1)-1
      CALL CUDSS_SortRowSegment( stageCol, stageVal, lo, hi )
      IF ( hi >= lo ) THEN
        ndist = 1
        DO p=lo+1,hi
          IF ( stageCol(p) /= stageCol(p-1) ) ndist = ndist + 1
        END DO
        nnzLoc = nnzLoc + ndist
      END IF
    END DO

    ! Emit the merged CSR, summing duplicate columns.
    ALLOCATE( Cloc(MAX(nnzLoc,1)), Vloc(MAX(nnzLoc,1)) )
    Rloc(1) = 1
    q = 0
    DO lr=1,nOwnLoc
      lo = stageRow(lr); hi = stageRow(lr+1)-1
      p = lo
      DO WHILE ( p <= hi )
        col = stageCol(p); v = stageVal(p); p = p + 1
        DO WHILE ( p <= hi .AND. stageCol(p) == col )
          v = v + stageVal(p); p = p + 1
        END DO
        q = q + 1
        Cloc(q) = col      ! global 1-based column (C side rebases to 0)
        Vloc(q) = v
      END DO
      Rloc(lr+1) = q + 1
    END DO

    DEALLOCATE( stageCol, stageVal, stageRow, cnt, scnt, sdsp, rcnt, rdsp, pos )
!------------------------------------------------------------------------------
  END SUBROUTINE CUDSS_AssembleOwnedRowsR
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Insertion sort of one CSR row segment [lo,hi] ascending by column index,
!> carrying the matching values. Used by CUDSS_AssembleOwnedRowsR to merge
!> duplicate columns; row segments are short, so insertion sort suffices.
!------------------------------------------------------------------------------
  SUBROUTINE CUDSS_SortRowSegment( col, val, lo, hi )
!------------------------------------------------------------------------------
    INTEGER :: col(:), lo, hi
    REAL(KIND=dp) :: val(:)
    INTEGER :: p, q, ckey
    REAL(KIND=dp) :: vkey
!------------------------------------------------------------------------------
    DO p=lo+1,hi
      ckey = col(p); vkey = val(p); q = p - 1
      DO WHILE ( q >= lo .AND. col(q) > ckey )
        col(q+1) = col(q); val(q+1) = val(q); q = q - 1
      END DO
      col(q+1) = ckey; val(q+1) = vkey
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CUDSS_SortRowSegment
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solves a linear system using SuiteSparseQR multifrontal direct solver courtesy
!> of University of Florida.
!------------------------------------------------------------------------------
  SUBROUTINE SPQR_SolveSystem( Solver,A,x,b,Free_fact)
!------------------------------------------------------------------------------
  LOGICAL, OPTIONAL :: Free_Fact
  TYPE(Matrix_t) :: A
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: x(*), b(*)

  INTEGER :: i
  LOGICAL :: Factorize, FreeFactorize, Found

  REAL(KIND=dp), POINTER CONTIG :: Vals(:)
  INTEGER, POINTER CONTIG :: Rows(:), Cols(:), Diag(:)

  INTERFACE
     FUNCTION spqr_ffree(chol) RESULT(stat) BIND(c,NAME="spqr_ffree")
       USE Types
       INTEGER :: stat
       INTEGER(KIND=AddrInt) :: chol
     END FUNCTION spqr_ffree

     FUNCTION spqr_ffactorize(n,rows,cols,vals) RESULT(chol) BIND(c,NAME="spqr_ffactorize")
       USE Types
       INTEGER :: n, rows(*), cols(*)
       REAL(KIND=dp) :: vals(*)
       INTEGER(KIND=AddrInt) :: chol
     END FUNCTION spqr_ffactorize

     SUBROUTINE spqr_fsolve(chol, n, x,b) BIND(c,NAME="spqr_fsolve")
       USE Types
       REAL(KIND=dp) :: x(*), b(*)
       INTEGER :: n
       INTEGER(KIND=AddrInt) :: chol
     END SUBROUTINE spqr_fsolve
  END INTERFACE

#ifdef HAVE_CHOLMOD
  IF ( PRESENT(Free_Fact) ) THEN
    IF ( Free_Fact ) THEN
      IF ( A % Cholmod/=0 ) THEN
        IF(spqr_ffree(A % cholmod)==0) A % Cholmod=0
      END IF
      RETURN
    END IF
  END IF

  Factorize = ListGetLogical( Solver % Values, &
     'Linear System Refactorize', Found )
  IF ( .NOT. Found ) Factorize = .TRUE.

  IF ( Factorize .OR. A% cholmod==0 ) THEN
    IF ( A % cholmod/=0 ) THEN
      i=spqr_ffree(A % cholmod)
      A % cholmod = 0
    END IF

    Rows => A % Rows
    Cols => A % Cols
    Vals => A % Values

    Rows=Rows-1; Cols=Cols-1 ! c numbering
    A % Cholmod=spqr_ffactorize(A % NumberOfRows, Rows, Cols, Vals)
    Rows=Rows+1; Cols=Cols+1 ! fortran numbering
  END IF

  CALL spqr_fsolve(A % cholmod, A % NumberOfRows, x, b);

  FreeFactorize = ListGetLogical( Solver % Values, &
      'Linear System Free Factorization', Found )
  IF ( .NOT. Found ) FreeFactorize = .TRUE.

  IF ( Factorize .AND. FreeFactorize ) THEN
    i=spqr_ffree(A % cholmod)
    A % cholmod = 0
  END IF
#else
   CALL Fatal( 'SPQR_SolveSystem', 'SPQR Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE SPQR_SolveSystem
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
#ifdef HAVE_MUMPS
!------------------------------------------------------------------------------
!> The in-place reductions of the MUMPS paths, in one place. MPI_IN_PLACE is not
!> usable with every MPI and compiler combination -- MS-MPI with gfortran on
!> Windows is the one the build probes for, ELMER_BROKEN_MPI_IN_PLACE -- and
!> there it does not merely fail to reduce, it faults inside MPI. Where the probe
!> says so these fall back to the scratch copy the code used before, which is the
!> same arithmetic on the same data in the same order. Wrapping them keeps that to
!> one #ifdef per type instead of one at every call site.
!------------------------------------------------------------------------------
  SUBROUTINE MumpsAndAll( val, Comm )
!------------------------------------------------------------------------------
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
    LOGICAL :: val
    INTEGER :: Comm
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif
    INTEGER :: ierr
#  ifdef ELMER_BROKEN_MPI_IN_PLACE
    LOGICAL :: buf
    buf = val
    CALL MPI_ALLREDUCE( buf, val, 1, MPI_LOGICAL, MPI_LAND, Comm, ierr )
#  else
    CALL MPI_ALLREDUCE( MPI_IN_PLACE, val, 1, MPI_LOGICAL, MPI_LAND, Comm, ierr )
#  endif
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsAndAll
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE MumpsSumAllS( x, n, Comm )
!------------------------------------------------------------------------------
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
    INTEGER :: n, Comm
    REAL :: x(n)
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif
    INTEGER :: ierr
#  ifdef ELMER_BROKEN_MPI_IN_PLACE
    REAL, ALLOCATABLE :: buf(:)
    ALLOCATE( buf(n) )
    buf = x
    CALL MPI_ALLREDUCE( buf, x, n, MPI_REAL, MPI_SUM, Comm, ierr )
    DEALLOCATE( buf )
#  else
    CALL MPI_ALLREDUCE( MPI_IN_PLACE, x, n, MPI_REAL, MPI_SUM, Comm, ierr )
#  endif
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsSumAllS
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE MumpsSumAllC( x, n, Comm )
!------------------------------------------------------------------------------
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
    INTEGER :: n, Comm
    COMPLEX :: x(n)
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif
    INTEGER :: ierr
#  ifdef ELMER_BROKEN_MPI_IN_PLACE
    COMPLEX, ALLOCATABLE :: buf(:)
    ALLOCATE( buf(n) )
    buf = x
    CALL MPI_ALLREDUCE( buf, x, n, MPI_COMPLEX, MPI_SUM, Comm, ierr )
    DEALLOCATE( buf )
#  else
    CALL MPI_ALLREDUCE( MPI_IN_PLACE, x, n, MPI_COMPLEX, MPI_SUM, Comm, ierr )
#  endif
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsSumAllC
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE MumpsSumAllD( x, n, Comm )
!------------------------------------------------------------------------------
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
    INTEGER :: n, Comm
    REAL(KIND=dp) :: x(n)
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif
    INTEGER :: ierr
#  ifdef ELMER_BROKEN_MPI_IN_PLACE
    REAL(KIND=dp), ALLOCATABLE :: buf(:)
    ALLOCATE( buf(n) )
    buf = x
    CALL MPI_ALLREDUCE( buf, x, n, MPI_DOUBLE_PRECISION, MPI_SUM, Comm, ierr )
    DEALLOCATE( buf )
#  else
    CALL MPI_ALLREDUCE( MPI_IN_PLACE, x, n, MPI_DOUBLE_PRECISION, MPI_SUM, &
        Comm, ierr )
#  endif
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsSumAllD
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE MumpsSumAllZ( x, n, Comm )
!------------------------------------------------------------------------------
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
    INTEGER :: n, Comm
    COMPLEX(KIND=dp) :: x(n)
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif
    INTEGER :: ierr
#  ifdef ELMER_BROKEN_MPI_IN_PLACE
    COMPLEX(KIND=dp), ALLOCATABLE :: buf(:)
    ALLOCATE( buf(n) )
    buf = x
    CALL MPI_ALLREDUCE( buf, x, n, MPI_DOUBLE_COMPLEX, MPI_SUM, Comm, ierr )
    DEALLOCATE( buf )
#  else
    CALL MPI_ALLREDUCE( MPI_IN_PLACE, x, n, MPI_DOUBLE_COMPLEX, MPI_SUM, &
        Comm, ierr )
#  endif
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsSumAllZ
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Begin a redistribution plan for MUMPS's distributed solution: the half of it
!> that is known as soon as the global numbering is, namely which contiguous
!> range of global indices each rank owns. ContinuousNumbering already produced
!> those ranges -- it hands each rank a base index from its predecessor and
!> numbers the rows it owns consecutively from there -- so only the lengths need
!> collecting. That is what makes "who owns this index" a search in a table of
!> P+1 bounds rather than something that has to be looked up over the network.
!------------------------------------------------------------------------------
  SUBROUTINE MumpsSolPlanInit( A, gStart, nOwn, nGlob, Comm )
!------------------------------------------------------------------------------
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
    TYPE(Matrix_t) :: A
    INTEGER :: gStart, nOwn, nGlob, Comm
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif
    INTEGER :: i, PEs, me, ierr
    LOGICAL :: Usable
    INTEGER, ALLOCATABLE :: cnt(:), gb(:)
!------------------------------------------------------------------------------
    CALL MumpsFreeSolPlan( A )

    CALL MPI_COMM_SIZE( Comm, PEs, ierr )
    CALL MPI_COMM_RANK( Comm, me, ierr )

    ALLOCATE( cnt(PEs), gb(0:PEs) )
    CALL MPI_ALLGATHER( nOwn, 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, Comm, ierr )
    gb(0) = 0
    DO i=1,PEs
      gb(i) = gb(i-1) + cnt(i)
    END DO
    DEALLOCATE( cnt )

    ! Three things have to hold. The plan leaves the shared rows to
    ! ParallelSumVector, which reaches into the matrix's parallel structures; a
    ! parallel solve always has them by the time it gets here, since
    ! SolveLinearSystem takes the serial branch when ParallelInitMatrix could
    ! not build them, but the plan is optional so declining beats depending on
    ! it. And the bounds only mean what the plan assumes if the ranks are
    ! ordered here the way ContinuousNumbering ordered them and their ranges
    ! tile the whole system. All three are one comparison each.
    Usable = ASSOCIATED( A % ParMatrix ) .AND. &
             gb(me) == gStart .AND. gb(PEs) == nGlob

    ! The decision has to be unanimous. The two redistribution routes make
    ! different collective calls, so a rank quietly opting out while the others
    ! carried on would hang rather than fall back.
    CALL MumpsAndAll( Usable, Comm )

    IF( .NOT. Usable ) THEN
      CALL Info('MumpsSolPlanInit','Cannot map the distributed solution '// &
          'directly; keeping the gathered redistribution',Level=6)
      DEALLOCATE( gb )
      RETURN
    END IF

    ALLOCATE( A % MumpsSolPlan )
    ALLOCATE( A % MumpsSolPlan % gBound(0:PEs) )
    A % MumpsSolPlan % gBound = gb
    A % MumpsSolPlan % gStart = gStart
    A % MumpsSolPlan % nOwn   = nOwn
    A % MumpsSolPlan % nGlob  = nGlob
    DEALLOCATE( gb )
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsSolPlanInit
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Finish the plan, or confirm the one already built still applies. MUMPS only
!> reports its solution distribution in ISOL_loc on exit from a solve, so the
!> rest of the plan cannot be built until after the first one. It is stable for
!> the life of the factorization in practice, but nothing in the user guide says
!> it must be, so the ISOL_loc it was built for is kept and compared -- a local
!> O(lsol_loc) test -- and the plan is rebuilt if it ever differs.
!> nblk is 1 for a real system and 2 for a complex one, i.e. the number of
!> scalar matrix rows per index MUMPS is working with.
!------------------------------------------------------------------------------
  FUNCTION MumpsSolPlanReady( A, isol, nsol, nblk, Comm ) RESULT( Ready )
!------------------------------------------------------------------------------
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
    TYPE(Matrix_t) :: A
    INTEGER :: isol(:), nsol, nblk, Comm
    LOGICAL :: Ready
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif
    TYPE(MumpsSolPlan_t), POINTER :: P
    INTEGER :: i,j,k,lo,hi,mid,PEs,ierr,g,nrecv
    LOGICAL :: Ok
    INTEGER, ALLOCATABLE :: own2row(:), sIdx(:), rIdx(:), pos(:)
!------------------------------------------------------------------------------
    Ready = .FALSE.

    ! MumpsSolPlanInit made its decision collectively, so either every rank has
    ! a plan under construction or none has.
    IF( .NOT. ASSOCIATED( A % MumpsSolPlan ) ) RETURN
    P => A % MumpsSolPlan
    CALL MPI_COMM_SIZE( Comm, PEs, ierr )

    ! Is the plan we already hold still the right one? MUMPS reports its
    ! solution distribution only on exit from a solve, so the plan cannot be
    ! built before the first one. It is a property of the factorization and does
    ! not change in practice, but the user guide does not promise that, so the
    ! ISOL_loc it was built for is kept and compared. The comparison is local
    ! and the answer must be unanimous, hence the one word reduction.
    Ok = .FALSE.
    IF( P % Built ) THEN
      IF( P % nSend == nsol ) Ok = ALL( P % isol == isol(1:nsol) )
    END IF
    CALL MumpsAndAll( Ok, Comm )
    IF( Ok ) THEN
      Ready = .TRUE.
      RETURN
    END IF
    IF( P % Built ) THEN
      CALL Info('MumpsSolPlanReady','MUMPS returned a different solution '// &
          'distribution; rebuilding the redistribution plan',Level=6)
      P % Built = .FALSE.
    END IF

    ! Global index -> our local row, for the rows we own. The owned indices are
    ! contiguous, so this is an offset into an array of nOwn rather than a search.
    ALLOCATE( own2row(MAX(P % nOwn,1)) )
    own2row = 0
    DO i=1,A % NumberOfRows,nblk
      g = (A % Gorder(i)-1)/nblk + 1
      IF( g > P % gStart .AND. g <= P % gStart + P % nOwn ) &
          own2row(g - P % gStart) = i
    END DO

    IF( ALLOCATED(P % sCnt) ) DEALLOCATE(P % sCnt,P % sDsp,P % rCnt,P % rDsp)
    ALLOCATE( P % sCnt(PEs), P % sDsp(PEs), P % rCnt(PEs), P % rDsp(PEs) )
    IF( ALLOCATED(P % sPerm) ) DEALLOCATE(P % sPerm)
    ALLOCATE( P % sPerm(MAX(nsol,1)), sIdx(MAX(nsol,1)), pos(PEs) )
    P % nSend = nsol

    ! Bin our share of the solution by the rank owning each index. Two passes,
    ! counting then placing, so the send buffer comes out grouped by rank.
    Ok = .TRUE.
    P % sCnt = 0
    DO k=1,nsol
      g = isol(k)
      IF( g < 1 .OR. g > P % nGlob ) THEN
        Ok = .FALSE.
        EXIT
      END IF
      lo = 0; hi = PEs
      DO WHILE( hi - lo > 1 )
        mid = (lo + hi)/2
        IF( g > P % gBound(mid) ) THEN
          lo = mid
        ELSE
          hi = mid
        END IF
      END DO
      P % sCnt(lo+1) = P % sCnt(lo+1) + 1
    END DO

    IF( Ok ) THEN
      P % sDsp(1) = 0
      DO i=2,PEs
        P % sDsp(i) = P % sDsp(i-1) + P % sCnt(i-1)
      END DO
      pos = P % sDsp
      DO k=1,nsol
        g = isol(k)
        lo = 0; hi = PEs
        DO WHILE( hi - lo > 1 )
          mid = (lo + hi)/2
          IF( g > P % gBound(mid) ) THEN
            lo = mid
          ELSE
            hi = mid
          END IF
        END DO
        pos(lo+1) = pos(lo+1) + 1
        P % sPerm(pos(lo+1)) = k
        sIdx(pos(lo+1)) = g
      END DO

      CALL MPI_ALLTOALL( P % sCnt, 1, MPI_INTEGER, &
                         P % rCnt, 1, MPI_INTEGER, Comm, ierr )
      P % rDsp(1) = 0
      DO i=2,PEs
        P % rDsp(i) = P % rDsp(i-1) + P % rCnt(i-1)
      END DO
      nrecv = SUM( P % rCnt )

      ! Every index we own should arrive exactly once, MUMPS's distribution
      ! being a partition of the system. If it is not, the premise of the plan
      ! is wrong and the gathered route is the honest fallback.
      IF( nrecv /= P % nOwn ) Ok = .FALSE.
      P % nRecv = nrecv
    END IF

    IF( Ok ) THEN
      IF( ALLOCATED(P % rRow) ) DEALLOCATE(P % rRow)
      ALLOCATE( rIdx(MAX(nrecv,1)), P % rRow(MAX(nrecv,1)) )
      CALL MPI_ALLTOALLV( sIdx, P % sCnt, P % sDsp, MPI_INTEGER, &
                          rIdx, P % rCnt, P % rDsp, MPI_INTEGER, Comm, ierr )
      DO j=1,nrecv
        g = rIdx(j) - P % gStart
        IF( g < 1 .OR. g > P % nOwn ) THEN
          Ok = .FALSE.
          EXIT
        END IF
        P % rRow(j) = own2row(g)
        IF( P % rRow(j) == 0 ) THEN
          Ok = .FALSE.
          EXIT
        END IF
      END DO
    END IF

    ! Unanimous again: every rank runs the same collectives from here on, so
    ! they must agree on which route the solves will take.
    CALL MumpsAndAll( Ok, Comm )

    IF( .NOT. Ok ) THEN
      CALL Info('MumpsSolPlanReady','Could not map the distributed solution '// &
          'onto the owned rows; keeping the gathered redistribution',Level=6)
      CALL MumpsFreeSolPlan( A )
      RETURN
    END IF

    IF( ALLOCATED(P % isol) ) DEALLOCATE(P % isol)
    ALLOCATE( P % isol(nsol) )
    P % isol = isol(1:nsol)

    P % Built = .TRUE.
    Ready = .TRUE.
    CALL Info('MumpsSolPlanReady','Solution redistribution plan built',Level=8)
!------------------------------------------------------------------------------
  END FUNCTION MumpsSolPlanReady
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Move MUMPS's distributed solution onto our own rows: one MPI_ALLTOALLV that
!> carries each value straight to the rank owning that row, then Elmer's own
!> parallel sum to hand the shared rows their owner's value. The rows we do not
!> own are zero going into that sum and adding zero is exact, so the result is
!> the same bits the global gather produced.
!------------------------------------------------------------------------------
  SUBROUTINE MumpsScatterSolutionR( A, sol, x, Comm )
!------------------------------------------------------------------------------
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
    TYPE(Matrix_t) :: A
    REAL(KIND=dp) :: sol(:)
    REAL(KIND=dp) :: x(*)
    INTEGER :: Comm
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif
    TYPE(MumpsSolPlan_t), POINTER :: P
    REAL(KIND=dp), ALLOCATABLE :: sBuf(:), rBuf(:)
    INTEGER :: k, n, ns, nr, ierr
!------------------------------------------------------------------------------
    P => A % MumpsSolPlan
    n = A % NumberOfRows
    ns = P % nSend; nr = P % nRecv
    ALLOCATE( sBuf(MAX(ns,1)), rBuf(MAX(nr,1)) )

    DO k=1,ns
      sBuf(k) = sol(P % sPerm(k))
    END DO

    CALL MPI_ALLTOALLV( sBuf, P % sCnt, P % sDsp, MPI_DOUBLE_PRECISION, &
                        rBuf, P % rCnt, P % rDsp, MPI_DOUBLE_PRECISION, Comm, ierr )

    x(1:n) = 0.0_dp
    DO k=1,nr
      x(P % rRow(k)) = rBuf(k)
    END DO
    DEALLOCATE( sBuf, rBuf )

    CALL ParallelSumVector( A, x(1:n) )
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsScatterSolutionR
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The complex counterpart. The plan is in block indices, so a received entry
!> fills the two consecutive scalar rows of its block.
!------------------------------------------------------------------------------
  SUBROUTINE MumpsScatterSolutionZ( A, sol, x, Comm )
!------------------------------------------------------------------------------
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
    TYPE(Matrix_t) :: A
    COMPLEX(KIND=dp) :: sol(:)
    REAL(KIND=dp) :: x(*)
    INTEGER :: Comm
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif
    TYPE(MumpsSolPlan_t), POINTER :: P
    COMPLEX(KIND=dp), ALLOCATABLE :: sBuf(:), rBuf(:)
    INTEGER :: k, n, ns, nr, ierr
!------------------------------------------------------------------------------
    P => A % MumpsSolPlan
    n = A % NumberOfRows
    ns = P % nSend; nr = P % nRecv
    ALLOCATE( sBuf(MAX(ns,1)), rBuf(MAX(nr,1)) )

    DO k=1,ns
      sBuf(k) = sol(P % sPerm(k))
    END DO

    CALL MPI_ALLTOALLV( sBuf, P % sCnt, P % sDsp, MPI_DOUBLE_COMPLEX, &
                        rBuf, P % rCnt, P % rDsp, MPI_DOUBLE_COMPLEX, Comm, ierr )

    x(1:n) = 0.0_dp
    DO k=1,nr
      x(P % rRow(k))   =  REAL( rBuf(k), KIND=dp )
      x(P % rRow(k)+1) = AIMAG( rBuf(k) )
    END DO
    DEALLOCATE( sBuf, rBuf )

    CALL ParallelSumVector( A, x(1:n) )
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsScatterSolutionZ
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE MumpsFreeSolPlan( A )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A
!------------------------------------------------------------------------------
    IF( ASSOCIATED( A % MumpsSolPlan ) ) THEN
      DEALLOCATE( A % MumpsSolPlan )
      A % MumpsSolPlan => NULL()
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsFreeSolPlan
!------------------------------------------------------------------------------
#endif

 SUBROUTINE FreeMumpsFactorizations(A)
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A

!------------------------------------------------------------------------------
#ifdef HAVE_MUMPS
    CALL MumpsFreeSolPlan( A )

    IF(ASSOCIATED(A % SMumpsID)) THEN
      IF(ASSOCIATED(A % SMumpsID % irn_loc)) THEN
        DEALLOCATE( A % SMumpsID % irn_loc, &
           A % SMumpsID % jcn_loc, A % SMumpsID % Rhs,  &
             A % SMumpsID % isol_loc, A % SMumpsID % sol_loc)
        DEALLOCATE( A % SMumpsID % A_loc )
      ELSE
        DEALLOCATE( A % SMumpsID % irn, A % SMumpsID % jcn, &
                    A % SMumpsID % A, A % SMumpsID % Rhs )
      END IF
      IF (ASSOCIATED(A % Gorder)) DEALLOCATE(A % Gorder)
      A % Gorder=>Null()

      A % SMumpsID % job = -2
      CALL SMumps(A % SMumpsID)
      DEALLOCATE(A % SMumpsID)
      A % SMumpsId => NULL()
    END IF

    IF(ASSOCIATED(A % CMumpsID)) THEN
      IF(ASSOCIATED(A % CMumpsID % irn_loc)) THEN
        DEALLOCATE( A % CMumpsID % irn_loc, &
           A % CMumpsID % jcn_loc, A % CMumpsID % Rhs,  &
             A % CMumpsID % isol_loc, A % CMumpsID % sol_loc)
        DEALLOCATE( A % CMumpsID % A_loc )
      ELSE
        DEALLOCATE( A % CMumpsID % irn, A % CMumpsID % jcn, &
                    A % CMumpsID % A, A % CMumpsID % Rhs )
      END IF
      IF (ASSOCIATED(A % Gorder)) DEALLOCATE(A % Gorder)
      A % Gorder=>Null()

      A % CMumpsID % job = -2
      CALL CMumps(A % CMumpsID)
      DEALLOCATE(A % CMumpsID)
      A % CMumpsId => NULL()
    END IF

    IF(ASSOCIATED(A % MumpsID)) THEN
#ifdef HAVE_MUMPS_DIST_RHS
      IF(ASSOCIATED(A % MumpsID % irhs_loc)) THEN
        DEALLOCATE( A % MumpsID % irhs_loc, A % MumpsID % rhs_loc )
      END IF
#endif
      IF(ASSOCIATED(A % MumpsID % irn_loc)) THEN
        DEALLOCATE( A % MumpsID % irn_loc, &
           A % MumpsID % jcn_loc, &
             A % MumpsID % isol_loc, A % MumpsID % sol_loc)
        IF(ASSOCIATED(A % MumpsID % Rhs)) DEALLOCATE( A % MumpsID % Rhs )
        IF(.NOT.ASSOCIATED(A % MumpsID % A_loc, A % Values)) DEALLOCATE( A % MumpsID % A_loc )
      ELSE
        DEALLOCATE( A % MumpsID % irn, A % MumpsID % jcn, &
                    A % MumpsID % A, A % MumpsID % Rhs )
      END IF
      IF (ASSOCIATED(A % Gorder)) DEALLOCATE(A % Gorder)
      A % Gorder=>Null()

      A % MumpsID % job = -2
      CALL DMumps(A % MumpsID)
      DEALLOCATE(A % MumpsID)
      A % MumpsId => NULL()
    END IF

    IF(ASSOCIATED(A % ZMumpsID)) THEN
#ifdef HAVE_MUMPS_DIST_RHS
      IF(ASSOCIATED(A % ZMumpsID % irhs_loc)) THEN
        DEALLOCATE( A % ZMumpsID % irhs_loc, A % ZMumpsID % rhs_loc )
      END IF
#endif
      IF(ASSOCIATED(A % ZMumpsID % irn_loc)) THEN
        DEALLOCATE( A % ZMumpsID % irn_loc, &
           A % ZMumpsID % jcn_loc, &
             A % ZMumpsID % isol_loc, A % ZMumpsID % sol_loc)
        IF(ASSOCIATED(A % ZMumpsID % Rhs)) DEALLOCATE( A % ZMumpsID % Rhs )
        DEALLOCATE( A % ZMumpsID % A_loc )
      ELSE
        DEALLOCATE( A % ZMumpsID % irn, A % ZMumpsID % jcn, &
                    A % ZMumpsID % A, A % ZMumpsID % Rhs )
      END IF
      IF (ASSOCIATED(A % Gorder)) DEALLOCATE(A % Gorder)
      A % Gorder=>Null()

      A % ZMumpsID % job = -2
      CALL ZMumps(A % ZMumpsID)
      DEALLOCATE(A % ZMumpsID)
      A % ZMumpsId => NULL()
    END IF
#endif
!------------------------------------------------------------------------------
 END SUBROUTINE FreeMumpsFactorizations
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solves a linear system using MUMPS direct solver. This is a legacy solver
!> with complicated dependencies. Single precision version. Supports both serial and parallel.
!------------------------------------------------------------------------------
  SUBROUTINE SMumps_SolveSystem( Solver,A,x,b )
!------------------------------------------------------------------------------
#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPI_MODULE)
  USE mpi
#  endif
#endif

  TYPE(Matrix_t) :: A
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp), TARGET :: x(*), b(*)

#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPIF_HEADER)
  INCLUDE 'mpif.h'
#  endif

  INTEGER, ALLOCATABLE :: Owner(:)
  INTEGER :: i,j,n,ip,ierr,icntlft,nzloc
  LOGICAL :: Factorize, FreeFactorize, stat, matsym, matspd, scaled, SerialMode

  INTEGER, ALLOCATABLE :: memb(:)
  INTEGER :: Comm_active, Group_active, Group_world


  Factorize = ListGetLogical( Solver % Values, 'Linear System Refactorize', stat )
  IF ( .NOT. stat ) Factorize = .TRUE.

  SerialMode = (ParEnv % PEs <= 1)

  IF ( Factorize .OR. .NOT.ASSOCIATED(A % SMumpsID) ) THEN
    CALL FreeMumpsFactorizations(A)
    ALLOCATE(A % SMumpsID)

    IF(SerialMode) THEN
      A % SMumpsID % Comm = MPI_COMM_SELF
    ELSE
      A % SMumpsID % Comm = A % Comm
    END IF
    A % SMumpsID % par  =  1
    A % SMumpsID % job  = -1
    A % SMumpsID % Keep =  0

    matsym = ListGetLogical( Solver % Values, 'Linear System Symmetric', stat)
    matspd = ListGetLogical( Solver % Values, 'Linear System Positive Definite', stat)

    ! force unsymmetric mode when "row equilibration" is used
    scaled = ListGetLogical( Solver % Values, 'Linear System Scaling', stat)
    IF(.NOT.stat) scaled = .TRUE.
    IF(scaled) THEN
      IF(ListGetLogical( Solver % Values, 'Linear System Row Equilibration',stat)) matsym=.FALSE.
    END IF

    IF(matsym) THEN
      IF ( matspd) THEN
        A % SMumpsID % sym = 1
      ELSE
        A % SMumpsID % sym = 0
      END IF
    ELSE
      A % SMumpsID % sym = 0
    END IF

    CALL SMumps(A % SMumpsID)

    IF(ASSOCIATED(A % Gorder)) DEALLOCATE(A % Gorder)

    IF(SerialMode) THEN
      n = A % NumberOfRows
      A % SMumpsID % n = n
      ALLOCATE(A % Gorder(n))
      DO i=1,n
        A % Gorder(i) = i
      END DO
    ELSE IF(ASSOCIATED(A % ParallelInfo)) THEN
      n = SIZE(A % ParallelInfo % GlobalDOFs)

      ALLOCATE( A % Gorder(n), Owner(n) )
      CALL ContinuousNumbering( A % ParallelInfo, A % Perm, A % Gorder, Owner )

      CALL MPI_ALLREDUCE( SUM(Owner), A % SMumpsID % n, &
         1, MPI_INTEGER, MPI_SUM, A % SMumpsID % Comm, ierr )
      DEALLOCATE(Owner)
    ELSE
      CALL MPI_ALLREDUCE( A % NumberOfRows, A % SMumpsId % n, &
            1, MPI_INTEGER, MPI_MAX, A % Comm, ierr )

      ALLOCATE(A % Gorder(A % NumberOFrows))
      DO i=1,A % NumberOFRows
        A % Gorder(i) = i
      END DO
    END IF

    ! Tune verbosity of MUMPS.
    i = 0
    IF(InfoActive(20)) i = 1
    A % SMumpsID % icntl(2) = i
    A % SMumpsID % icntl(3) = i
    A % SMumpsID % icntl(4) = 1
    A % SMumpsID % icntl(5) = 0 ! assembled format

    icntlft = ListGetInteger(Solver % Values, &
          'mumps percentage increase working space', stat)
    IF (stat) A % SMumpsID % icntl(14) = icntlft
    icntlft = ListGetInteger(Solver % Values, 'mumps gpus per rank', stat)
    IF (stat) A % SMumpsID % icntl(51) = icntlft

    IF(SerialMode) THEN
      ! Centralized matrix and solution
      A % SMumpsID % icntl(18) = 0
      A % SMumpsID % icntl(21) = 0

      n = A % SMumpsID % n
      IF (A % SMumpsID % sym == 0) THEN
        nzloc = A % Rows(A % NumberOfRows+1)-1
        A % SMumpsID % nz = nzloc
        ALLOCATE( A % SMumpsID % irn(nzloc) )
        ALLOCATE( A % SMumpsID % jcn(nzloc) )
        ALLOCATE( A % SMumpsID % A(nzloc) )
        DO i=1,A % NumberOfRows
          DO j=A % Rows(i),A % Rows(i+1)-1
            A % SMumpsID % irn(j) = i
            A % SMumpsID % jcn(j) = A % Cols(j)
            A % SMumpsID % A(j)   = A % Values(j)
          END DO
        END DO
      ELSE
        nzloc = 0
        DO i=1,A % NumberOfRows
          DO j=A % Rows(i),A % Diag(i)
            nzloc = nzloc + 1
          END DO
        END DO
        A % SMumpsID % nz = nzloc
        ALLOCATE( A % SMumpsID % irn(nzloc) )
        ALLOCATE( A % SMumpsID % jcn(nzloc) )
        ALLOCATE( A % SMumpsID % A(nzloc) )
        nzloc = 0
        DO i=1,A % NumberOfRows
          DO j=A % Rows(i),A % Diag(i)
            nzloc = nzloc + 1
            A % SMumpsID % irn(nzloc) = i
            A % SMumpsID % jcn(nzloc) = A % Cols(j)
            A % SMumpsID % A(nzloc)   = A % Values(j)
          END DO
        END DO
      END IF

      ALLOCATE(A % SMumpsID % rhs(n))
    ELSE
      ! Distributed matrix and solution
      A % SMumpsID % icntl(18) = 3
      A % SMumpsID % icntl(21) = 1

      IF (A % SMumpsID % sym == 0) THEN
        A % SMumpsID % nz_loc = A % Rows(A % NumberOfRows+1)-1
        ALLOCATE( A % SMumpsID % irn_loc(A % SMumpsID % nz_loc) )
        ALLOCATE( A % SMumpsID % a_loc(A % SMumpsId % nz_loc) )
        ALLOCATE( A % SMumpsID % jcn_loc(A % SMumpsId % nz_loc) )
        nzloc = 0
        DO i=1,A % NumberOfRows
          ip = A % Gorder(i)
          DO j=A % Rows(i),A % Rows(i+1)-1
            nzloc = nzloc + 1
            A % SMumpsID % irn_loc(nzloc) = ip
            A % SMumpsID % a_loc(nzloc)   = A % Values(j)
            A % SMumpsID % jcn_loc(nzloc) = A % Gorder(A % Cols(j))
          END DO
        END DO
      ELSE
        nzloc = 0
        DO i=1,A % NumberOfRows
          DO j=A % Rows(i),A % Diag(i)
            nzloc = nzloc + 1
          END DO
        END DO
        A % SMumpsID % nz_loc = nzloc
        ALLOCATE( A % SMumpsID % irn_loc(A % SMumpsID % nz_loc) )
        ALLOCATE( A % SMumpsID % jcn_loc(A % SMumpsId % nz_loc) )
        ALLOCATE( A % SMumpsID % A_loc(A % SMumpsId % nz_loc) )
        nzloc = 0
        DO i=1,A % NumberOfRows
          ip = A % Gorder(i)
          DO j=A % Rows(i),A % Diag(i)
            nzloc = nzloc + 1
            A % SmumpsID % IRN_loc(nzloc) = ip
            A % SmumpsID % A_loc(nzloc) = A % Values(j)
            A % SmumpsID % JCN_loc(nzloc) = A % Gorder(A % Cols(j))
          END DO
        END DO
      END IF

      ALLOCATE(A % SMumpsID % rhs(A % SMumpsId % n))
    END IF

    A % SMumpsID % job = 4
    CALL SMumps(A % SMumpsID)
    CALL Flush(6)

    ! JOB=4 was analysis plus factorization, and its outcome was never looked
    ! at: on failure info(23) below is meaningless and gets used as an
    ! allocation size. INFOG is the globally reduced status, so every rank
    ! reaches the same verdict and the retry stays collective. -8 and -9 are
    ! just a working space estimate that fell short, so grow ICNTL(14) and redo
    ! the factorization; the analysis JOB=4 already did remains valid.
    DO i = 1, MumpsWorkspaceRetries
      IF (A % SMumpsID % INFOG(1) /= -8 .AND. A % SMumpsID % INFOG(1) /= -9) EXIT
      icntlft = MAX(A % SMumpsID % ICNTL(14), MumpsWorkspaceMin)
      A % SMumpsID % ICNTL(14) = 2*icntlft
      CALL Info('SMumps_SolveSystem','Mumps ran out of working space (INFOG(1)='// &
          I2S(A % SMumpsID % INFOG(1))//'), retrying with ICNTL(14)='// &
          I2S(A % SMumpsID % ICNTL(14)),Level=5)
      A % SMumpsID % job = 2
      CALL SMumps(A % SMumpsID)
      CALL Flush(6)
    END DO

    IF (A % SMumpsID % INFOG(1) < 0) THEN
      IF (A % SMumpsID % INFOG(1) == -8 .OR. A % SMumpsID % INFOG(1) == -9) &
          CALL Warn('SMumps_SolveSystem','Still out of working space at ICNTL(14)='// &
              I2S(A % SMumpsID % ICNTL(14))//'; raise > mumps percentage increase '// &
              'working space < to start higher.')
      CALL Fatal('SMumps_SolveSystem','Mumps factorization failed, INFOG(1)='// &
          I2S(A % SMumpsID % INFOG(1))//' INFOG(2)='//I2S(A % SMumpsID % INFOG(2)))
    END IF

    IF(.NOT.SerialMode) THEN
      A % SMumpsID % lsol_loc = A % Smumpsid % info(23)
      ALLOCATE(A % SMumpsID % sol_loc(A % SMumpsId % lsol_loc))
      ALLOCATE(A % SMumpsID % isol_loc(A % SMumpsId % lsol_loc))
    END IF
  END IF

  IF(SerialMode) THEN
    n = A % SMumpsID % n
    A % SMumpsID % NRHS = 1
    A % SMumpsID % LRHS = n
    DO i=1,n
      A % SMumpsID % RHS(i) = b(i)
    END DO

    A % SMumpsID % job = 3
    CALL SMumps(A % SMumpsID)

    DO i=1,n
      x(i) = A % SMumpsID % RHS(i)
    END DO
  ELSE
 ! sum the rhs from all procs. Could be done for neighbours only (i guess):
 ! ------------------------------------------------------------------------
    A % SMumpsID % RHS = 0
    DO i=1,A % NumberOfRows
      ip = A % Gorder(i)
      A % SMumpsId % RHS(ip) = b(i)
    END DO

    CALL MumpsSumAllS( A % SMumpsID % RHS, A % SMumpsID % n, &
      A % SMumpsID % Comm )

 ! Solution:
    A % SMumpsID % job = 3
    CALL SMumps(A % SMumpsID)

 ! Distribute the solution to all:
    A % SMumpsId % Rhs = 0
    DO i=1,A % SMumpsID % lsol_loc
      A % SMumpsID % RHS(A % SMumpsID % isol_loc(i)) = A % SMumpsID % sol_loc(i)
    END DO
    CALL MumpsSumAllS( A % SMumpsID % RHS, A % SMumpsID % n, &
      A % SMumpsID % Comm )

 ! Select the values which belong to us:
    DO i=1,A % NumberOfRows
      ip = A % Gorder(i)
      x(i) = A % SMumpsId % RHS(ip)
    END DO
  END IF

  FreeFactorize = ListGetLogical( Solver % Values, 'Linear System Free Factorization', stat )
  IF ( .NOT. stat ) FreeFactorize = .TRUE.

  IF ( Factorize .AND. FreeFactorize ) CALL FreeMumpsFactorizations(A)
#else
   CALL Fatal( 'Mumps_SolveSystem', 'MUMPS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE SMumps_SolveSystem
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solves a linear system using MUMPS direct solver. This is a legacy solver
!> with complicated dependencies. Single precision complex version. Supports both serial and parallel.
!------------------------------------------------------------------------------
  SUBROUTINE CMumps_SolveSystem( Solver,A,x,b )
!------------------------------------------------------------------------------
#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPI_MODULE)
  USE mpi
#  endif
#endif

  TYPE(Matrix_t) :: A
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp), TARGET :: x(*), b(*)

#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPIF_HEADER)
  INCLUDE 'mpif.h'
#  endif

  INTEGER, ALLOCATABLE :: Owner(:)
  INTEGER :: i,j,n,ip,ierr,icntlft,nzloc
  LOGICAL :: Factorize, FreeFactorize, stat, matsym, matspd, scaled

  INTEGER, ALLOCATABLE :: memb(:)
  INTEGER :: Comm_active, Group_active, Group_world


  LOGICAL :: SerialMode

  Factorize = ListGetLogical( Solver % Values, 'Linear System Refactorize', stat )
  IF ( .NOT. stat ) Factorize = .TRUE.

  SerialMode = (ParEnv % PEs <= 1)

  IF ( Factorize .OR. .NOT.ASSOCIATED(A % CMumpsID) ) THEN
    CALL FreeMumpsFactorizations(A)
    ALLOCATE(A % CMumpsID)

    IF(SerialMode) THEN
      A % CMumpsID % Comm = MPI_COMM_SELF
    ELSE
      A % CMumpsID % Comm = A % Comm
    END IF
    A % CMumpsID % par  =  1
    A % CMumpsID % job  = -1
    A % CMumpsID % Keep =  0

    A % CMumpsID % sym = 0

    CALL CMumps(A % CMumpsID)

    IF(ASSOCIATED(A % Gorder)) DEALLOCATE(A % Gorder)

    IF(SerialMode) THEN
      n = A % NumberOfRows / 2
      A % CMumpsID % n = n
      ALLOCATE(A % Gorder(A % NumberOfRows))
      DO i=1,A % NumberOfRows
        A % Gorder(i) = i
      END DO
    ELSE IF(ASSOCIATED(A % ParallelInfo)) THEN
      n = SIZE(A % ParallelInfo % GlobalDOFs)
      ALLOCATE( A % Gorder(n), Owner(n) )
      CALL ContinuousNumbering( A % ParallelInfo, A % Perm, A % Gorder, Owner )

      CALL MPI_ALLREDUCE( SUM(Owner)/2, A % CMumpsID % n, &
        1, MPI_INTEGER, MPI_SUM, A % CMumpsID % Comm, ierr )
      DEALLOCATE(Owner)
    ELSE
      CALL MPI_ALLREDUCE( A % NumberOfRows/2, A % CMumpsId % n, &
            1, MPI_INTEGER, MPI_MAX, A % Comm, ierr )

      ALLOCATE(A % Gorder(A % NumberOFrows))
      DO i=1,A % NumberOFRows
        A % Gorder(i) = i
      END DO
    END IF

    ! Tune verbosity of MUMPS.
    i = 0
    IF(InfoActive(20)) i = 1
    A % CMumpsID % icntl(2) = i
    A % CMumpsID % icntl(3) = i
    A % CMumpsID % icntl(4) = 1
    A % CMumpsID % icntl(5) = 0 ! assembled format

    icntlft = ListGetInteger(Solver % Values, &
          'mumps percentage increase working space', stat)
    IF (stat) A % CMumpsID % icntl(14) = icntlft
    icntlft = ListGetInteger(Solver % Values, 'mumps gpus per rank', stat)
    IF (stat) A % CMumpsID % icntl(51) = icntlft

    IF(SerialMode) THEN
      A % CMumpsID % icntl(18) = 0
      A % CMumpsID % icntl(21) = 0

      n = A % CMumpsID % n
      nzloc = (A % Rows(A % NumberOfRows+1)-1) / 4
      A % CMumpsID % nz = nzloc
      ALLOCATE( A % CMumpsID % irn(nzloc) )
      ALLOCATE( A % CMumpsID % jcn(nzloc) )
      ALLOCATE( A % CMumpsID % A(nzloc) )
      nzloc = 0
      DO i=1,A % NumberOfRows,2
        ip = i/2 + 1
        DO j=A % Rows(i),A % Rows(i+1)-1,2
          nzloc = nzloc + 1
          A % CMumpsID % irn(nzloc) = ip
          A % CMumpsID % jcn(nzloc) = A % Cols(j)/2 + 1
          A % CMumpsID % A(nzloc)   = MatrixComplexEntry( A, i, j )
        END DO
      END DO

      ALLOCATE(A % CMumpsID % rhs(n))
    ELSE
      A % CMumpsID % icntl(18) = 3
      A % CMumpsID % icntl(21) = 1

      IF (A % CmumpsID % sym == 0) THEN
        A % CMumpsID % nz_loc = (A % Rows(A % NumberOfRows+1)-1)/4
        ALLOCATE( A % CMumpsID % irn_loc(A % CMumpsID % nz_loc) )
        ALLOCATE( A % CMumpsID % a_loc(A % CMumpsId % nz_loc) )
        ALLOCATE( A % CMumpsID % jcn_loc(A % CMumpsId % nz_loc) )
        nzloc = 0
        DO i=1,A % NumberOfRows,2
          ip = (A % Gorder(i)-1)/2+1
          DO j=A % Rows(i),A % Rows(i+1)-1,2
            nzloc = nzloc + 1
            A % CMumpsID % irn_loc(nzloc) = ip
            A % CMumpsID % jcn_loc(nzloc) = (A % Gorder(A % Cols(j))-1)/2+1
            A % CMumpsID % a_loc(nzloc)   = MatrixComplexEntry( A, i, j )
          END DO
        END DO
      ELSE
        nzloc = 0
        DO i=1,A % NumberOfRows,2
          DO j=A % Rows(i),A % Diag(i),2
            nzloc = nzloc + 1
          END DO
        END DO
        A % CMumpsID % nz_loc = nzloc
        ALLOCATE( A % CMumpsID % irn_loc(A % CMumpsID % nz_loc) )
        ALLOCATE( A % CMumpsID % jcn_loc(A % CMumpsId % nz_loc) )
        ALLOCATE( A % CMumpsID % A_loc(A % CMumpsId % nz_loc) )
        nzloc = 0
        DO i=1,A % NumberOfRows,2
          ip = A % Gorder(i)
          DO j=A % Rows(i),A % Diag(i),2
            nzloc = nzloc + 1
            A % CmumpsID % IRN_loc(nzloc) = ip
            A % CmumpsID % A_loc(nzloc) = A % Values(j)
            A % CmumpsID % JCN_loc(nzloc) = A % Gorder(A % Cols(j))
          END DO
        END DO
      END IF

      ALLOCATE(A % CMumpsID % rhs(A % CMumpsId % n))
    END IF

    A % CMumpsID % job = 4
    CALL CMumps(A % CMumpsID)
    CALL Flush(6)

    ! JOB=4 was analysis plus factorization, and its outcome was never looked
    ! at: on failure info(23) below is meaningless and gets used as an
    ! allocation size. INFOG is the globally reduced status, so every rank
    ! reaches the same verdict and the retry stays collective. -8 and -9 are
    ! just a working space estimate that fell short, so grow ICNTL(14) and redo
    ! the factorization; the analysis JOB=4 already did remains valid.
    DO i = 1, MumpsWorkspaceRetries
      IF (A % CMumpsID % INFOG(1) /= -8 .AND. A % CMumpsID % INFOG(1) /= -9) EXIT
      icntlft = MAX(A % CMumpsID % ICNTL(14), MumpsWorkspaceMin)
      A % CMumpsID % ICNTL(14) = 2*icntlft
      CALL Info('CMumps_SolveSystem','Mumps ran out of working space (INFOG(1)='// &
          I2S(A % CMumpsID % INFOG(1))//'), retrying with ICNTL(14)='// &
          I2S(A % CMumpsID % ICNTL(14)),Level=5)
      A % CMumpsID % job = 2
      CALL CMumps(A % CMumpsID)
      CALL Flush(6)
    END DO

    IF (A % CMumpsID % INFOG(1) < 0) THEN
      IF (A % CMumpsID % INFOG(1) == -8 .OR. A % CMumpsID % INFOG(1) == -9) &
          CALL Warn('CMumps_SolveSystem','Still out of working space at ICNTL(14)='// &
              I2S(A % CMumpsID % ICNTL(14))//'; raise > mumps percentage increase '// &
              'working space < to start higher.')
      CALL Fatal('CMumps_SolveSystem','Mumps factorization failed, INFOG(1)='// &
          I2S(A % CMumpsID % INFOG(1))//' INFOG(2)='//I2S(A % CMumpsID % INFOG(2)))
    END IF

    IF(.NOT.SerialMode) THEN
      A % CMumpsID % lsol_loc = A % CMumpsid % info(23)
      ALLOCATE(A % CMumpsID % sol_loc(A % CMumpsId % lsol_loc))
      ALLOCATE(A % CMumpsID % isol_loc(A % CMumpsId % lsol_loc))
    END IF
  END IF

  IF(SerialMode) THEN
    n = A % CMumpsID % n
    A % CMumpsID % NRHS = 1
    A % CMumpsID % LRHS = n
    A % CMumpsID % RHS = 0
    DO i=1,A % NumberOfRows,2
      ip = i/2 + 1
      A % CMumpsID % RHS(ip) = CMPLX( b(i), b(i+1) )
    END DO

    A % CMumpsID % job = 3
    CALL CMumps(A % CMumpsID)

    DO i=1,A % NumberOfRows,2
      ip = i/2 + 1
      x(i)   = REAL( A % CMumpsID % RHS(ip) )
      x(i+1) = AIMAG( A % CMumpsID % RHS(ip) )
    END DO
  ELSE
 ! sum the rhs from all procs:
    A % CMumpsID % RHS = 0
    DO i=1,A % NumberOfRows,2
      ip = (A % Gorder(i)-1)/2+1
      A % CMumpsId % RHS(ip) = CMPLX( b(i), b(i+1) )
    END DO

    CALL MumpsSumAllC( A % CMumpsID % RHS, A % CMumpsID % n, &
      A % CMumpsID % Comm )

    A % CMumpsID % job = 3
    CALL CMumps(A % CMumpsID)

 ! Distribute the solution to all:
    A % CMumpsId % Rhs = 0
    DO i=1,A % CMumpsID % lsol_loc
      A % CMumpsID % RHS(A % CMumpsID % isol_loc(i)) = A % CMumpsID % sol_loc(i)
    END DO
    CALL MumpsSumAllC( A % CMumpsID % RHS, A % CMumpsID % N, &
      A % CMumpsID % Comm )

 ! Select the values which belong to us:
    DO i=1,A % NumberOfRows,2
      ip = (A % Gorder(i)-1)/2+1
      x(i)   = REAL( A % CMumpsId % RHS(ip) )
      x(i+1) = AIMAG( A % CMumpsId % RHS(ip) )
    END DO
  END IF

  FreeFactorize = ListGetLogical( Solver % Values, 'Linear System Free Factorization', stat )
  IF ( .NOT. stat ) FreeFactorize = .TRUE.
  IF ( Factorize .AND. FreeFactorize ) CALL FreeMumpsFactorizations(A)

#else
   CALL Fatal( 'Mumps_SolveSystem', 'MUMPS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE CMumps_SolveSystem
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Solves a linear system using MUMPS direct solver. This is a legacy solver
!> with complicated dependencies. Supports both serial and parallel execution.
!------------------------------------------------------------------------------
  SUBROUTINE Mumps_SolveSystem( Solver,A,x,b )
!------------------------------------------------------------------------------
#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPI_MODULE)
  USE mpi
#  endif
#endif

  TYPE(Matrix_t) :: A
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp), TARGET :: x(*), b(*)

#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPIF_HEADER)
  INCLUDE 'mpif.h'
#  endif

  INTEGER, ALLOCATABLE :: Owner(:)
  INTEGER :: i,j,n,ip,ierr,icntlft,nzloc,nOwnLoc,gStartLoc
  LOGICAL :: Factorize, FreeFactorize, stat, matsym, matspd, scaled, SerialMode
  LOGICAL :: UseGathered, PlanOk

  INTEGER, ALLOCATABLE :: memb(:)
  INTEGER :: Comm_active, Group_active, Group_world

  Factorize = ListGetLogical( Solver % Values, 'Linear System Refactorize', stat )
  IF ( .NOT. stat ) Factorize = .TRUE.

  SerialMode = (ParEnv % PEs <= 1)

  ! Escape hatch, and the way the two redistribution routes get compared: with
  ! this set the solution comes back through the global gather even when the
  ! direct mapping is available. One binary, one keyword, everything else equal.
  UseGathered = ListGetLogical( Solver % Values, &
          'Linear System Mumps Gathered Solution', stat )

  IF ( Factorize .OR. .NOT.ASSOCIATED(A % MumpsID) ) THEN
    CALL FreeMumpsFactorizations(A)
    ALLOCATE(A % MumpsID)

    IF(SerialMode) THEN
      A % MumpsID % Comm = MPI_COMM_SELF
    ELSE
      A % MumpsID % Comm = A % Comm
    END IF
    A % MumpsID % par  =  1
    A % MumpsID % job  = -1
    A % MumpsID % Keep =  0

    matsym = ListGetLogical( Solver % Values, 'Linear System Symmetric', stat)
    matspd = ListGetLogical( Solver % Values, 'Linear System Positive Definite', stat)

    ! force unsymmetric mode when "row equilibration" is used
    scaled = ListGetLogical( Solver % Values, 'Linear System Scaling', stat)
    IF(.NOT.stat) scaled = .TRUE.
    IF(scaled) THEN
      IF(ListGetLogical( Solver % Values, 'Linear System Row Equilibration',stat)) matsym=.FALSE.
    END IF

    IF(matsym) THEN
      IF ( matspd) THEN
        A % MumpsID % sym = 1
      ELSE
        A % MumpsID % sym = 0
      END IF
    ELSE
      A % MumpsID % sym = 0
    END IF

    CALL DMumps(A % MumpsID)

    IF(ASSOCIATED(A % Gorder)) DEALLOCATE(A % Gorder)

    IF(SerialMode) THEN
      n = A % NumberOfRows
      A % MumpsID % n = n
      ALLOCATE(A % Gorder(n))
      DO i=1,n
        A % Gorder(i) = i
      END DO
    ELSE IF(ASSOCIATED(A % ParallelInfo)) THEN
      n = SIZE(A % ParallelInfo % GlobalDOFs)

      ALLOCATE( A % Gorder(n), Owner(n) )
      CALL ContinuousNumbering( A % ParallelInfo, A % Perm, A % Gorder, Owner, &
              nOwn=nOwnLoc, gStart=gStartLoc )

      CALL MPI_ALLREDUCE( SUM(Owner), A % MumpsID % n, &
         1, MPI_INTEGER, MPI_SUM, A % MumpsID % Comm, ierr )
      DEALLOCATE(Owner)

      CALL MumpsSolPlanInit( A, gStartLoc, nOwnLoc, A % MumpsID % n, &
              A % MumpsID % Comm )
    ELSE
      CALL MPI_ALLREDUCE( A % NumberOfRows, A % MumpsId % n, &
            1, MPI_INTEGER, MPI_MAX, A % Comm, ierr )

      ALLOCATE(A % Gorder(A % NumberOFrows))
      DO i=1,A % NumberOFRows
        A % Gorder(i) = i
      END DO
    END IF

    ! Tune verbosity of MUMPS.
    i = 0
    IF(InfoActive(20)) i = 1
    A % MumpsID % icntl(2) = i
    A % MumpsID % icntl(3) = i
    A % MumpsID % icntl(4) = 1
    A % MumpsID % icntl(5) = 0 ! assembled format

    icntlft = ListGetInteger(Solver % Values, &
          'mumps percentage increase working space', stat)
    IF (stat) A % MumpsID % icntl(14) = icntlft
    icntlft = ListGetInteger(Solver % Values, 'mumps gpus per rank', stat)
    IF (stat) A % MumpsID % icntl(51) = icntlft

    IF(SerialMode) THEN
      A % MumpsID % icntl(18) = 0 ! centralized matrix
      A % MumpsID % icntl(21) = 0 ! centralized solution

      n = A % MumpsID % n
      IF (A % MumpsID % sym == 0) THEN
        nzloc = A % Rows(n+1) - 1
        A % MumpsID % nz = nzloc
        ALLOCATE( A % MumpsID % irn(nzloc) )
        ALLOCATE( A % MumpsID % jcn(nzloc) )
        ALLOCATE( A % MumpsID % A(nzloc) )
        DO i=1,n
          DO j=A % Rows(i),A % Rows(i+1)-1
            A % MumpsID % irn(j) = i
            A % MumpsID % jcn(j) = A % Cols(j)
            A % MumpsID % A(j)   = A % Values(j)
          END DO
        END DO
      ELSE
        nzloc = 0
        DO i=1,n
          DO j=A % Rows(i),A % Diag(i)
            nzloc = nzloc + 1
          END DO
        END DO
        A % MumpsID % nz = nzloc
        ALLOCATE( A % MumpsID % irn(nzloc) )
        ALLOCATE( A % MumpsID % jcn(nzloc) )
        ALLOCATE( A % MumpsID % A(nzloc) )
        nzloc = 0
        DO i=1,n
          DO j=A % Rows(i),A % Diag(i)
            nzloc = nzloc + 1
            A % MumpsID % irn(nzloc) = i
            A % MumpsID % jcn(nzloc) = A % Cols(j)
            A % MumpsID % A(nzloc)   = A % Values(j)
          END DO
        END DO
      END IF

      ALLOCATE(A % MumpsID % rhs(n))
    ELSE
      A % MumpsID % icntl(18) = 3 ! distributed matrix
      A % MumpsID % icntl(21) = 1 ! distributed solution

      IF (A % mumpsID % sym == 0) THEN
        A % MumpsID % nz_loc = A % Rows(A % NumberOfRows+1)-1

        ALLOCATE( A % MumpsID % irn_loc(A % MumpsID % nz_loc) )
        DO i=1,A % NumberOfRows
          ip = A % Gorder(i)
          DO j=A % Rows(i),A % Rows(i+1)-1
            A % MumpsID % irn_loc(j) = ip
          END DO
        END DO

        ALLOCATE( A % MumpsID % jcn_loc(A % MumpsId % nz_loc) )
        DO i=1,A % MumpsID % nz_loc
          A % MumpsID % jcn_loc(i) = A % Gorder(A % Cols(i))
        END DO
        A % MumpsID % a_loc   => A % values
      ELSE
        nzloc = 0
        DO i=1,A % NumberOfRows
          DO j=A % Rows(i),A % Diag(i)
            nzloc = nzloc + 1
          END DO
        END DO
        A % MumpsID % nz_loc = nzloc
        ALLOCATE( A % MumpsID % irn_loc(A % MumpsID % nz_loc) )
        ALLOCATE( A % MumpsID % jcn_loc(A % MumpsId % nz_loc) )
        ALLOCATE( A % MumpsID % A_loc(A % MumpsId % nz_loc) )
        nzloc = 0
        DO i=1,A % NumberOfRows
          DO j=A % Rows(i),A % Diag(i)
            nzloc = nzloc + 1
            A % mumpsID % IRN_loc(nzloc) = A % Gorder(i)
            A % mumpsID % A_loc(nzloc) = A % Values(j)
            A % mumpsID % JCN_loc(nzloc) = A % Gorder(A % Cols(j))
          END DO
        END DO
      END IF

      ! Distributed right-hand side. Every rank offers only its own rows, each
      ! tagged with its global index in IRHS_loc, and MUMPS sums the rows whose
      ! index turns up on more than one rank. That summation is exactly how the
      ! local contributions on a shared row have to be combined, and it is the
      ! same property ICNTL(18)=3 above already relies on for the coefficients,
      ! so the global sized gather that used to precede every solve is not
      ! needed at all. Rows nobody offers would be taken as zero; here every
      ! local row is offered, as before.
#ifdef HAVE_MUMPS_DIST_RHS
      A % MumpsID % icntl(20) = 10 ! distributed rhs
      A % MumpsID % NRHS = 1
      A % MumpsID % Nloc_RHS = A % NumberOfRows
      A % MumpsID % LRHS_loc = A % NumberOfRows
      ALLOCATE( A % MumpsID % irhs_loc(A % NumberOfRows), &
                A % MumpsID % rhs_loc(A % NumberOfRows) )
      DO i=1,A % NumberOfRows
        A % MumpsID % irhs_loc(i) = A % Gorder(i)
      END DO
#endif

      ! No global sized buffer is reserved here. MUMPS does not read RHS while
      ! ICNTL(21)=1, and the redistribution below only needs one if it has to
      ! fall back to the gathered route, so it is allocated where that happens.
      ! Reserving it anyway would give back the per-rank global vector that the
      ! whole exercise was about removing.
      A % MumpsID % rhs => NULL()
    END IF

    A % MumpsID % job = 4
    CALL DMumps(A % MumpsID)
    CALL Flush(6)

    ! JOB=4 was analysis plus factorization, and its outcome was never looked
    ! at: on failure info(23) below is meaningless and gets used as an
    ! allocation size. INFOG is the globally reduced status, so every rank
    ! reaches the same verdict and the retry stays collective. -8 and -9 are
    ! just a working space estimate that fell short, so grow ICNTL(14) and redo
    ! the factorization; the analysis JOB=4 already did remains valid.
    DO i = 1, MumpsWorkspaceRetries
      IF (A % MumpsID % INFOG(1) /= -8 .AND. A % MumpsID % INFOG(1) /= -9) EXIT
      icntlft = MAX(A % MumpsID % ICNTL(14), MumpsWorkspaceMin)
      A % MumpsID % ICNTL(14) = 2*icntlft
      CALL Info('Mumps_SolveSystem','Mumps ran out of working space (INFOG(1)='// &
          I2S(A % MumpsID % INFOG(1))//'), retrying with ICNTL(14)='// &
          I2S(A % MumpsID % ICNTL(14)),Level=5)
      A % MumpsID % job = 2
      CALL DMumps(A % MumpsID)
      CALL Flush(6)
    END DO

    IF (A % MumpsID % INFOG(1) < 0) THEN
      IF (A % MumpsID % INFOG(1) == -8 .OR. A % MumpsID % INFOG(1) == -9) &
          CALL Warn('Mumps_SolveSystem','Still out of working space at ICNTL(14)='// &
              I2S(A % MumpsID % ICNTL(14))//'; raise > mumps percentage increase '// &
              'working space < to start higher.')
      CALL Fatal('Mumps_SolveSystem','Mumps factorization failed, INFOG(1)='// &
          I2S(A % MumpsID % INFOG(1))//' INFOG(2)='//I2S(A % MumpsID % INFOG(2)))
    END IF

    IF(.NOT.SerialMode) THEN
      A % MumpsID % lsol_loc = A % mumpsid % info(23)
      ALLOCATE(A % MumpsID % sol_loc(A % MumpsId % lsol_loc))
      ALLOCATE(A % MumpsID % isol_loc(A % MumpsId % lsol_loc))
    END IF
  END IF

  IF(SerialMode) THEN
    n = A % MumpsID % n
    A % MumpsID % NRHS = 1
    A % MumpsID % LRHS = n
    DO i=1,n
      A % MumpsID % RHS(i) = b(i)
    END DO

    A % MumpsID % job = 3
    CALL DMumps(A % MumpsID)

    DO i=1,n
      x(i) = A % MumpsID % RHS(i)
    END DO
  ELSE
 ! Hand over our own rows only; MUMPS sums the shared ones (see ICNTL(20)
 ! above), which is what the global allreduce used to do here.
 ! ------------------------------------------------------------------------
#ifdef HAVE_MUMPS_DIST_RHS
    DO i=1,A % NumberOfRows
      A % MumpsID % rhs_loc(i) = b(i)
    END DO
#else
    IF(.NOT.ASSOCIATED(A % MumpsID % rhs)) &
        ALLOCATE(A % MumpsID % rhs(A % MumpsId % n))
    A % MumpsID % RHS = 0
    DO i=1,A % NumberOfRows
      ip = A % Gorder(i)
      A % MumpsId % RHS(ip) = b(i)
    END DO
    CALL MumpsSumAllD( A % MumpsID % RHS, A % MumpsID % n, &
      A % MumpsID % Comm )
#endif

 ! Solution:
    A % MumpsID % job = 3
    CALL DMumps(A % MumpsID)

 ! Distribute the solution onto our own rows. One all-to-all carrying just the
 ! values that have to move, when the plan could be built; otherwise the old
 ! route through a vector of global length.
    PlanOk = .FALSE.
    IF( .NOT. UseGathered ) &
        PlanOk = MumpsSolPlanReady( A, A % MumpsID % isol_loc, &
            A % MumpsID % lsol_loc, 1, A % MumpsID % Comm )
    IF( PlanOk ) THEN
      CALL MumpsScatterSolutionR( A, A % MumpsID % sol_loc, x, A % MumpsID % Comm )
    ELSE
      IF(.NOT.ASSOCIATED(A % MumpsID % rhs)) &
          ALLOCATE(A % MumpsID % rhs(A % MumpsId % n))
      A % MumpsId % Rhs = 0
      DO i=1,A % MumpsID % lsol_loc
        A % MumpsID % RHS(A % MumpsID % isol_loc(i)) = A % MumpsID % sol_loc(i)
      END DO
      CALL MumpsSumAllD( A % MumpsID % RHS, A % MumpsID % N, &
        A % MumpsID % Comm )

      DO i=1,A % NumberOfRows
        ip = A % Gorder(i)
        x(i) = A % MumpsId % RHS(ip)
      END DO
    END IF
  END IF

  FreeFactorize = ListGetLogical( Solver % Values, 'Linear System Free Factorization', stat )
  IF ( .NOT. stat ) FreeFactorize = .TRUE.
  IF ( Factorize .AND. FreeFactorize ) CALL FreeMumpsFactorizations(A)

#else
   CALL Fatal( 'Mumps_SolveSystem', 'MUMPS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE Mumps_SolveSystem
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Solves a complex linear system using MUMPS direct solver. This is a legacy solver
!> with complicated dependencies. Supports both serial and parallel execution.
!------------------------------------------------------------------------------
  SUBROUTINE ZMumps_SolveSystem( Solver,A,x,b )
!------------------------------------------------------------------------------
#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPI_MODULE)
  USE mpi
#  endif
#endif

  TYPE(Matrix_t) :: A
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp), TARGET :: x(*), b(*)

#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPIF_HEADER)
  INCLUDE 'mpif.h'
#  endif

  INTEGER, ALLOCATABLE :: Owner(:)
  INTEGER :: i,j,k,l,n,ip,ierr,icntlft,nzloc,nOwnLoc,gStartLoc
  LOGICAL :: Factorize, FreeFactorize, stat, matsym, matspd, scaled, SerialMode
  LOGICAL :: UseGathered, PlanOk

  INTEGER, ALLOCATABLE :: memb(:)
  INTEGER :: Comm_active, Group_active, Group_world

  Factorize = ListGetLogical( Solver % Values, 'Linear System Refactorize', stat )
  IF ( .NOT. stat ) Factorize = .TRUE.

  SerialMode = (ParEnv % PEs <= 1)

  ! Escape hatch, and the way the two redistribution routes get compared: with
  ! this set the solution comes back through the global gather even when the
  ! direct mapping is available. One binary, one keyword, everything else equal.
  UseGathered = ListGetLogical( Solver % Values, &
          'Linear System Mumps Gathered Solution', stat )

  IF ( Factorize .OR. .NOT.ASSOCIATED(A % ZMumpsID) ) THEN
    CALL FreeMumpsFactorizations(A)
    ALLOCATE(A % ZMumpsID)

    IF(SerialMode) THEN
      A % ZMumpsID % Comm = MPI_COMM_SELF
    ELSE
      A % ZMumpsID % Comm = A % Comm
    END IF
    A % ZMumpsID % par  =  1
    A % ZMumpsID % job  = -1
    A % ZMumpsID % Keep =  0

    A % ZMumpsID % sym = 0

    CALL ZMumps(A % ZMumpsID)

    IF(ASSOCIATED(A % Gorder)) DEALLOCATE(A % Gorder)

    IF(SerialMode) THEN
      n = A % NumberOfRows / 2
      A % ZMumpsID % n = n
      ALLOCATE(A % Gorder(A % NumberOfRows))
      DO i=1,A % NumberOfRows
        A % Gorder(i) = i
      END DO
    ELSE IF(ASSOCIATED(A % ParallelInfo)) THEN
      n = SIZE(A % ParallelInfo % GlobalDOFs)
      ALLOCATE( A % Gorder(n), Owner(n) )
      CALL ContinuousNumbering( A % ParallelInfo, A % Perm, A % Gorder, Owner, &
              nOwn=nOwnLoc, gStart=gStartLoc )
      CALL MPI_ALLREDUCE( SUM(Owner)/2,A % ZMumpsID % n,1,MPI_INTEGER, MPI_SUM,A % ZMumpsID % Comm,ierr )
      DEALLOCATE(Owner)

      ! The plan works in complex block indices. A block owns two consecutive
      ! scalar rows, so both a rank's owned scalar row count and the base it
      ! starts numbering from are even; if they are not, the pairing assumption
      ! does not hold and no plan is offered.
      IF( MODULO(gStartLoc,2) == 0 .AND. MODULO(nOwnLoc,2) == 0 ) THEN
        CALL MumpsSolPlanInit( A, gStartLoc/2, nOwnLoc/2, A % ZMumpsID % n, &
                A % ZMumpsID % Comm )
      END IF
    ELSE
      CALL MPI_ALLREDUCE( A % NumberOfRows/2, A % ZMumpsId % n, 1, MPI_INTEGER, MPI_MAX, A % Comm, ierr )

      ALLOCATE(A % Gorder(A % NumberOFrows))
      DO i=1,A % NumberOFRows
        A % Gorder(i) = i
      END DO
    END IF

    ! Tune verbosity of MUMPS.
    i = 0
    IF(InfoActive(20)) i = 1
    A % ZMumpsID % icntl(2) = i
    A % ZMumpsID % icntl(3) = i
    A % ZMumpsID % icntl(4) = 1
    A % ZMumpsID % icntl(5) = 0 ! assembled format

    icntlft = ListGetInteger(Solver % Values, 'mumps percentage increase working space', stat)
    IF (stat) A % ZMumpsID % icntl(14) = icntlft
    icntlft = ListGetInteger(Solver % Values, 'mumps gpus per rank', stat)
    IF (stat) A % ZMumpsID % icntl(51) = icntlft

    IF(SerialMode) THEN
      A % ZMumpsID % icntl(18) = 0 ! centralized matrix
      A % ZMumpsID % icntl(21) = 0 ! centralized solution

      n = A % ZMumpsID % n
      nzloc = (A % Rows(A % NumberOfRows+1)-1) / 4
      A % ZMumpsID % nz = nzloc
      ALLOCATE( A % ZMumpsID % irn(nzloc) )
      ALLOCATE( A % ZMumpsID % jcn(nzloc) )
      ALLOCATE( A % ZMumpsID % A(nzloc) )
      nzloc = 0
      DO i=1,A % NumberOfRows,2
        ip = i/2 + 1
        DO j=A % Rows(i), A % Rows(i+1)-1, 2
          nzloc = nzloc + 1
          A % ZMumpsID % irn(nzloc) = ip
          A % ZMumpsID % jcn(nzloc) = A % Cols(j)/2 + 1
          A % ZMumpsID % A(nzloc)   = MatrixComplexEntry( A, i, j )
        END DO
      END DO

      ALLOCATE(A % ZMumpsID % rhs(n))
    ELSE
      A % ZMumpsID % icntl(18) = 3 ! distributed matrix
      A % ZMumpsID % icntl(21) = 1 ! distributed solution

      IF (A % ZmumpsID % sym == 0) THEN
        A % ZMumpsID % nz_loc = (A % Rows(A % NumberOfRows+1)-1)/4
        ALLOCATE( A % ZMumpsID % irn_loc(A % ZMumpsID % nz_loc) )
        ALLOCATE( A % ZMumpsID % jcn_loc(A % ZMumpsId % nz_loc) )
        ALLOCATE( A % ZMumpsID % a_loc(A % ZMumpsId % nz_loc) )
        nzloc = 0
        DO i=1,A % NumberOfRows,2
          ip = (A % Gorder(i)-1)/2 + 1
          DO j=A % Rows(i), A % Rows(i+1)-1, 2
            nzloc = nzloc + 1
            A % ZMumpsID % irn_loc(nzloc) = ip
            A % ZMumpsID % jcn_loc(nzloc) = (A % Gorder(A % Cols(j))-1)/2+1
            A % ZMumpsID % a_loc(nzloc)   = MatrixComplexEntry( A, i, j )
          END DO
        END DO
      ELSE
        nzloc = 0
        DO i=1,A % NumberOfRows,2
          DO j=A % Rows(i),A % Diag(i),2
            nzloc = nzloc + 1
          END DO
        END DO
        A % ZMumpsID % nz_loc = nzloc
        ALLOCATE( A % ZMumpsID % irn_loc(A % ZMumpsID % nz_loc) )
        ALLOCATE( A % ZMumpsID % jcn_loc(A % ZMumpsId % nz_loc) )
        ALLOCATE( A % ZMumpsID % A_loc(A % ZMumpsId % nz_loc) )
        nzloc = 0
        DO i=1,A % NumberOfRows,2
          DO j=A % Rows(i),A % Diag(i),2
            nzloc = nzloc + 1
            A % ZmumpsID % IRN_loc(nzloc) = (A % Gorder(i)-1)/2+1
            A % ZmumpsID % JCN_loc(nzloc) = (A % Gorder(A % Cols(j))-1)/2+1
            A % ZmumpsID % A_loc(nzloc) = MatrixComplexEntry( A, i, j )
          END DO
        END DO
      END IF

      ! Distributed right-hand side, as in the real path above: our own block
      ! rows only, tagged with their global block index, and MUMPS sums the
      ! ones that several ranks offer.
#ifdef HAVE_MUMPS_DIST_RHS
      A % ZMumpsID % icntl(20) = 10 ! distributed rhs
      A % ZMumpsID % NRHS = 1
      A % ZMumpsID % Nloc_RHS = A % NumberOfRows / 2
      A % ZMumpsID % LRHS_loc = A % NumberOfRows / 2
      ALLOCATE( A % ZMumpsID % irhs_loc(A % NumberOfRows/2), &
                A % ZMumpsID % rhs_loc(A % NumberOfRows/2) )
      DO i=1,A % NumberOfRows,2
        A % ZMumpsID % irhs_loc(i/2+1) = (A % Gorder(i)-1)/2 + 1
      END DO
#endif

      ! No global sized buffer is reserved here. MUMPS does not read RHS while
      ! ICNTL(21)=1, and the redistribution below only needs one if it has to
      ! fall back to the gathered route, so it is allocated where that happens.
      ! Reserving it anyway would give back the per-rank global vector that the
      ! whole exercise was about removing.
      A % ZMumpsID % rhs => NULL()
    END IF

    A % ZMumpsID % job = 4
    CALL ZMumps(A % ZMumpsID)
    CALL Flush(6)

    ! JOB=4 was analysis plus factorization, and its outcome was never looked
    ! at: on failure info(23) below is meaningless and gets used as an
    ! allocation size. INFOG is the globally reduced status, so every rank
    ! reaches the same verdict and the retry stays collective. -8 and -9 are
    ! just a working space estimate that fell short, so grow ICNTL(14) and redo
    ! the factorization; the analysis JOB=4 already did remains valid.
    DO i = 1, MumpsWorkspaceRetries
      IF (A % ZMumpsID % INFOG(1) /= -8 .AND. A % ZMumpsID % INFOG(1) /= -9) EXIT
      icntlft = MAX(A % ZMumpsID % ICNTL(14), MumpsWorkspaceMin)
      A % ZMumpsID % ICNTL(14) = 2*icntlft
      CALL Info('ZMumps_SolveSystem','Mumps ran out of working space (INFOG(1)='// &
          I2S(A % ZMumpsID % INFOG(1))//'), retrying with ICNTL(14)='// &
          I2S(A % ZMumpsID % ICNTL(14)),Level=5)
      A % ZMumpsID % job = 2
      CALL ZMumps(A % ZMumpsID)
      CALL Flush(6)
    END DO

    IF (A % ZMumpsID % INFOG(1) < 0) THEN
      IF (A % ZMumpsID % INFOG(1) == -8 .OR. A % ZMumpsID % INFOG(1) == -9) &
          CALL Warn('ZMumps_SolveSystem','Still out of working space at ICNTL(14)='// &
              I2S(A % ZMumpsID % ICNTL(14))//'; raise > mumps percentage increase '// &
              'working space < to start higher.')
      CALL Fatal('ZMumps_SolveSystem','Mumps factorization failed, INFOG(1)='// &
          I2S(A % ZMumpsID % INFOG(1))//' INFOG(2)='//I2S(A % ZMumpsID % INFOG(2)))
    END IF

    IF(.NOT.SerialMode) THEN
      A % ZMumpsID % lsol_loc = A % Zmumpsid % info(23)
      ALLOCATE(A % ZMumpsID % sol_loc(A % ZMumpsId % lsol_loc))
      ALLOCATE(A % ZMumpsID % isol_loc(A % ZMumpsId % lsol_loc))
    END IF
  END IF

  IF(SerialMode) THEN
    n = A % ZMumpsID % n
    A % ZMumpsID % NRHS = 1
    A % ZMumpsID % LRHS = n
    A % ZMumpsID % RHS = 0
    DO i=1,A % NumberOfRows,2
      ip = i/2 + 1
      A % ZMumpsID % RHS(ip) = CMPLX(b(i), b(i+1), KIND=dp)
    END DO

    A % ZMumpsID % job = 3
    CALL ZMumps(A % ZMumpsID)

    DO i=1,A % NumberOfRows,2
      ip = i/2 + 1
      x(i)   = REAL( A % ZMumpsID % RHS(ip), KIND=dp )
      x(i+1) = AIMAG( A % ZMumpsID % RHS(ip) )
    END DO
  ELSE
 ! Our own block rows only; MUMPS sums the shared ones.
#ifdef HAVE_MUMPS_DIST_RHS
    DO i=1,A % NumberOfRows,2
      A % ZMumpsID % rhs_loc(i/2+1) = CMPLX(b(i), b(i+1), KIND=dp)
    END DO
#else
    IF(.NOT.ASSOCIATED(A % ZMumpsID % rhs)) &
        ALLOCATE(A % ZMumpsID % rhs(A % ZMumpsId % n))
    A % ZMumpsID % RHS = 0
    DO i=1,A % NumberOfRows,2
      ip = (A % Gorder(i)-1)/2+1
      A % ZMumpsId % RHS(ip) = CMPLX(b(i), b(i+1), KIND=dp)
    END DO
    CALL MumpsSumAllZ( A % ZMumpsID % RHS, A % ZMumpsID % n, &
      A % ZMumpsID % Comm )
#endif

    A % ZMumpsID % job = 3
    CALL ZMumps(A % ZMumpsID)

 ! Distribute the solution onto our own rows; see the real path for the two
 ! routes.
    PlanOk = .FALSE.
    IF( .NOT. UseGathered ) &
        PlanOk = MumpsSolPlanReady( A, A % ZMumpsID % isol_loc, &
            A % ZMumpsID % lsol_loc, 2, A % ZMumpsID % Comm )
    IF( PlanOk ) THEN
      CALL MumpsScatterSolutionZ( A, A % ZMumpsID % sol_loc, x, A % ZMumpsID % Comm )
    ELSE
      IF(.NOT.ASSOCIATED(A % ZMumpsID % rhs)) &
          ALLOCATE(A % ZMumpsID % rhs(A % ZMumpsId % n))
      A % ZMumpsId % Rhs = 0
      DO i=1,A % ZMumpsID % lsol_loc
        A % ZMumpsID % RHS(A % ZMumpsID % isol_loc(i)) = A % ZMumpsID % sol_loc(i)
      END DO
      CALL MumpsSumAllZ( A % ZMumpsID % RHS, A % ZMumpsID % N, &
        A % ZMumpsID % Comm )

      DO i=1,A % NumberOfRows,2
        ip = (A % Gorder(i)-1)/2+1
        x(i)   = REAL( A % ZMumpsId % RHS(ip), KIND=dp )
        x(i+1) = AIMAG( A % ZMumpsId % RHS(ip) )
      END DO
    END IF
  END IF

  FreeFactorize = ListGetLogical( Solver % Values, 'Linear System Free Factorization', stat )
  IF ( .NOT. stat ) FreeFactorize = .TRUE.
  IF ( Factorize .AND. FreeFactorize ) CALL FreeMumpsFactorizations(A)
#else
   CALL Fatal( 'ZMumps_SolveSystem', 'MUMPS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE ZMumps_SolveSystem
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solves local linear system using MUMPS direct solver. If the solved system
!> is singular, optionally one possible solution is returned.
!------------------------------------------------------------------------------
  SUBROUTINE MumpsLocal_SolveSystem( Solver, A, x, b, Free_Fact )
!------------------------------------------------------------------------------
     IMPLICIT NONE

     TYPE(Matrix_t) :: A
     TYPE(Solver_t) :: Solver
     REAL(KIND=dp), TARGET :: x(*), b(*)
     LOGICAL, OPTIONAL :: Free_Fact

     INTEGER :: i
     LOGICAL :: Factorize, FreeFactorize, stat

#ifdef HAVE_MUMPS
     ! Free local Mumps instance if requested
     IF (PRESENT(Free_Fact)) THEN
       IF (Free_Fact) THEN
         CALL MumpsLocal_Free(A)
         RETURN
       END IF
     END IF

     ! Refactorize local matrix if needed
     Factorize = ListGetLogical( Solver % Values, &
         'Linear System Refactorize', stat )
     IF (.NOT. stat) Factorize = .TRUE.

     IF (Factorize .OR. .NOT. ASSOCIATED(A % mumpsIDL)) THEN
       CALL MumpsLocal_Factorize(Solver, A)
     END IF

     ! Set RHS
     A % mumpsIDL % NRHS = 1
     A % mumpsIDL % LRHS = A % mumpsIDL % n
     DO i=1,A % NumberOfRows
       A % mumpsIDL % RHS(i) = b(i)
     END DO

     ! SOLUTION PHASE
     A % mumpsIDL % job = 3
     CALL DMumps(A % mumpsIDL)

     ! Set local solution
     DO i=1,A % NumberOfRows
       x(i) = A % mumpsIDL % RHS(i)
     END DO

     FreeFactorize = ListGetLogical( Solver % Values, &
         'Linear System Free Factorization', stat )
     IF (.NOT. stat) FreeFactorize = .TRUE.

     IF (Factorize .AND. FreeFactorize) CALL MumpsLocal_Free(A)
#else
     CALL Fatal( 'MumpsLocal_SolveSystem', 'MUMPS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsLocal_SolveSystem
!------------------------------------------------------------------------------

  !------------------------------------------------------------------------------
!> Solves local linear system using MUMPS direct solver. If the solved system
!> is singular, optionally one possible solution is returned.
!------------------------------------------------------------------------------
  SUBROUTINE ZMumpsLocal_SolveSystem( Solver, A, x, b, Free_Fact )
!------------------------------------------------------------------------------
     IMPLICIT NONE

     TYPE(Matrix_t) :: A
     TYPE(Solver_t) :: Solver
     REAL(KIND=dp), TARGET :: x(*), b(*)
     LOGICAL, OPTIONAL :: Free_Fact

     INTEGER :: i,j
     LOGICAL :: Factorize, FreeFactorize, stat

#ifdef HAVE_MUMPS
     ! Free local Mumps instance if requested
     IF (PRESENT(Free_Fact)) THEN
       IF (Free_Fact) THEN
         CALL MumpsLocal_Free(A)
         RETURN
       END IF
     END IF

     ! Refactorize local matrix if needed
     Factorize = ListGetLogical( Solver % Values,'Linear System Refactorize', stat )
     IF (.NOT. stat) Factorize = .TRUE.

     IF (Factorize .OR. .NOT. ASSOCIATED(A % ZmumpsIDL)) THEN
       CALL ZMumpsLocal_Factorize(Solver, A)
     END IF

     ! Set RHS
     A % ZmumpsIDL % NRHS = 1
     A % ZmumpsIDL % LRHS = A % ZmumpsIDL % n
     j = 0
     DO i=1,A % NumberOfRows,2
       j = j + 1
       A % ZmumpsIDL % RHS(j) = CMPLX(b(i), b(i+1), KIND=dp)
     END DO

     ! SOLUTION PHASE
     A % ZmumpsIDL % job = 3
     CALL ZMumps(A % ZmumpsIDL)

     ! Set local solution
     j = 0
     DO i=1,A % NumberOfRows,2
       j = j + 1
       x(i) = REAL(A % ZmumpsIDL % RHS(j) )
       x(i+1) = AIMAG(A % ZmumpsIDL % RHS(j) )
     END DO

     FreeFactorize = ListGetLogical( Solver % Values, 'Linear System Free Factorization', stat )
     IF (.NOT. stat) FreeFactorize = .TRUE.

     IF (Factorize .AND. FreeFactorize) CALL MumpsLocal_Free(A)
#else
     CALL Fatal( 'ZMumpsLocal_SolveSystem', 'MUMPS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
   END SUBROUTINE ZMumpsLocal_SolveSystem
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Factorize local matrix with Mumps
!------------------------------------------------------------------------------
  SUBROUTINE MumpsLocal_Factorize(Solver, A)
!------------------------------------------------------------------------------
#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
#endif
    IMPLICIT NONE

    TYPE(Solver_t) :: Solver
    TYPE(Matrix_t) :: A

#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif

    INTEGER :: i, j, n, nz, allocstat, icntlft, ptype, nzloc
    LOGICAL :: matspd, matsym, nullpiv, stat

    ! INTEGER :: myrank, ierr
    ! CHARACTER(len=32) :: buf

    IF ( ASSOCIATED(A % mumpsIDL) ) CALL MumpsLocal_Free(A)
    ALLOCATE(A % mumpsIDL)

    ! INITIALIZATION PHASE

    ! Initialize local instance of Mumps
    ! TODO (Hybridization): change this if local system needs to be solved
    ! with several cores
    A % mumpsIDL % COMM = MPI_COMM_SELF
    A % mumpsIDL % PAR = 1 ! Host (=self) takes part in factorization

    ! Check if matrix is symmetric or spd
    matsym = ListGetLogical(Solver % Values,'Linear System Symmetric',stat)
    matspd = ListGetLogical(Solver % Values, &
                                   'Linear System Positive Definite', stat)

    A % mumpsIDL % SYM = 0
    IF (matsym) THEN
      IF (matspd) THEN
        ! Matrix is symmetric positive definite
        A % mumpsIDL % SYM = 1
      ELSE
        ! Matrix is symmetric
        A % mumpsIDL % SYM = 2
     END IF
    ELSE
      ! Matrix is unsymmetric
      A % mumpsIDL % SYM = 0
    END IF
    A % mumpsIDL % JOB  = -1 ! Initialize
    CALL DMumps(A % mumpsIDL)

    ! FACTORIZE PHASE

    ! Set stdio parameters

    A % mumpsIDL % ICNTL(1)  =  6  ! Error messages to stdout
    A % mumpsIDL % ICNTL(2)  = -1 ! No diagnostic and warning messages
    A % mumpsIDL % ICNTL(3)  = -1 ! No statistic messages
    A % mumpsIDL % ICNTL(4)  =  1  ! Print only error messages

    ! Set matrix format
    A % mumpsIDL % ICNTL(5)  = 0  ! Assembled matrix format
    A % mumpsIDL % ICNTL(18) = 0 ! Centralized matrix
    A % mumpsIDL % ICNTL(21) = 0 ! Centralized dense solution phase

    ! Check if solution of singular systems is ok
    A % mumpsIDL % ICNTL(24) = 0
    nullpiv = ListGetLogical(Solver % Values, 'Mumps Solve Singular', stat)
    IF (nullpiv) THEN
      A % mumpsIDL % ICNTL(24) = 1
      A % mumpsIDL % CNTL(1) = 1D-2     ! Pivoting threshold

      ! Null pivot detection threshold. Positive values are relative to the
      ! norm of the preprocessed matrix, so this is scale invariant, but the
      ! value still decides the numerical rank on its own. Too large and a
      ! genuine (stiff) mode is declared to be in the kernel; too small and a
      ! nearly floating subdomain -- one attached to the rest by a single node
      ! or edge, which graph partitioners produce readily -- is not detected
      ! and the local solve stays singular. Both failures are silent, so make
      ! it tunable instead of a hardwired guess.
      A % mumpsIDL % CNTL(3) = ListGetConstReal(Solver % Values, &
          'Mumps Null Pivot Threshold', stat)
      IF (.NOT. stat) A % mumpsIDL % CNTL(3) = 1D-9

      ! Value placed on the diagonal in place of a detected null pivot.
      A % mumpsIDL % CNTL(5) = ListGetConstReal(Solver % Values, &
          'Mumps Null Pivot Fixation', stat)
      IF (.NOT. stat) A % mumpsIDL % CNTL(5) = 1D6

      A % mumpsIDL % CNTL(13) = 1       ! Do not use ScaLAPACK on the root node
    END IF

    ! Set permutation strategy for Mumps
    ptype = ListGetInteger(Solver % Values, 'Mumps Permutation Type', stat)
    IF (stat) THEN
      A % mumpsIDL % ICNTL(6) = ptype
    END IF

    n = A % NumberofRows
    nz = A % Rows(A % NumberOfRows+1)-1
    A % mumpsIDL % N  = n
    A % mumpsIDL % NZ = nz

    ! Allocate rows and columns for MUMPS
    ALLOCATE( A % mumpsIDL % IRN(nz), &
          A % mumpsIDL % JCN(nz), &
          A % mumpsIDL % A(nz), STAT=allocstat)
    IF (allocstat /= 0) THEN
      CALL Fatal('MumpsLocal_Factorize', &
            'Memory allocation for MUMPS row and column indices failed.')
    END IF

    ! Set matrix for Mumps (unsymmetric case)
    IF (A % mumpsIDL % sym == 0) THEN
      DO i=1,A % NumberOfRows
         DO j=A % Rows(i),A % Rows(i+1)-1
            A % mumpsIDL % IRN(j) = i
         END DO
       END DO

       ! Set columns and values
       DO i=1,A % mumpsIDL % nz
         A % mumpsIDL % JCN(i) = A % Cols(i)
       END DO
       DO i=1,A % mumpsIDL % nz
         A % mumpsIDL % A(i) = A % Values(i)
       END DO
    ELSE
      ! Set matrix for Mumps (symmetric case)
      nzloc = 0
      DO i=1,n
        DO j=A % Rows(i),A % Rows(i+1)-1
          ! Only output lower triangular part to Mumps
          IF (i<=A % Cols(j)) THEN
            nzloc = nzloc + 1
            A % mumpsIDL % IRN(nzloc) = i
            A % mumpsIDL % JCN(nzloc) = A % Cols(j)
            A % mumpsIDL % A(nzloc) = A % Values(j)
          END IF
        END DO
      END DO

      ! Only the triangle was written, so that is how many triplets there are.
      ! NZ was set from the full entry count above, which left Mumps reading the
      ! remaining half of IRN, JCN and A uninitialised. It reports them as
      ! "index out of range" and discards them -- INFO(1)=1 with a count in
      ! INFO(2) -- which is luck rather than safety: an uninitialised index that
      ! happens to land inside the matrix is accepted as a real entry carrying
      ! an uninitialised value.
      A % mumpsIDL % NZ = nzloc
    END IF

    icntlft = ListGetInteger(Solver % Values, 'mumps percentage increase working space', stat)
    IF (stat) THEN
       A % mumpsIDL % ICNTL(14) = icntlft
    END IF

    A % mumpsIDL % JOB = 1 ! Perform analysis
    CALL DMumps(A % mumpsIDL)
    CALL Flush(6)

    ! Check return status
    IF (A % mumpsIDL % INFO(1)<0) THEN
      CALL Fatal('MumpsLocal_Factorize','Mumps analysis phase failed')
    END IF

    A % mumpsIDL % JOB = 2 ! Perform factorization
    CALL DMumps(A % mumpsIDL)
    CALL Flush(6)

    ! INFO(1) = -8 or -9 only means the working space guessed at analysis time
    ! was too small, which ICNTL(14) exists to enlarge. Retry the factorization
    ! rather than dying: the analysis is still valid, so JOB=2 can simply be
    ! repeated. Without this a case that UMFPACK factorizes happily is fatal as
    ! soon as UMFPACK is not the one doing it.
    DO i = 1, MumpsWorkspaceRetries
      IF (A % mumpsIDL % INFO(1) /= -8 .AND. A % mumpsIDL % INFO(1) /= -9) EXIT
      icntlft = MAX(A % mumpsIDL % ICNTL(14), MumpsWorkspaceMin)
      A % mumpsIDL % ICNTL(14) = 2*icntlft
      CALL Info('MumpsLocal_Factorize','Mumps ran out of working space (INFO(1)='// &
          I2S(A % mumpsIDL % INFO(1))//'), retrying with '// &
          'ICNTL(14)='//I2S(A % mumpsIDL % ICNTL(14)),Level=5)
      A % mumpsIDL % JOB = 2
      CALL DMumps(A % mumpsIDL)
      CALL Flush(6)
    END DO

    ! Check return status
    IF (A % mumpsIDL % INFO(1)<0) THEN
      IF (A % mumpsIDL % INFO(1) == -8 .OR. A % mumpsIDL % INFO(1) == -9) &
          CALL Warn('MumpsLocal_Factorize','Still out of working space at ICNTL(14)='// &
              I2S(A % mumpsIDL % ICNTL(14))//'; raise > mumps percentage increase '// &
              'working space < to start higher.')
      CALL Fatal('MumpsLocal_Factorize','Mumps factorize phase failed')
    END IF

    ! Allocate RHS
    ALLOCATE(A % mumpsIDL % RHS(A % mumpsIDL % N), STAT=allocstat)
    IF (allocstat /= 0) THEN
         CALL Fatal('MumpsLocal_Factorize', &
                 'Memory allocation for MUMPS solution vector and RHS failed.' )
    END IF
#else
   CALL Fatal( 'MumpsLocal_Factorize', 'MUMPS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsLocal_Factorize
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Factorize local matrix with Mumps
!------------------------------------------------------------------------------
  SUBROUTINE ZMumpsLocal_Factorize(Solver, A)
!------------------------------------------------------------------------------
#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPI_MODULE)
    USE mpi
#  endif
#endif
    IMPLICIT NONE

    TYPE(Solver_t) :: Solver
    TYPE(Matrix_t) :: A

#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPIF_HEADER)
    INCLUDE 'mpif.h'
#  endif

    INTEGER :: i, j, k, n, nz, allocstat, icntlft, ptype, nzloc
    LOGICAL :: matspd, matsym, nullpiv, stat

    ! INTEGER :: myrank, ierr
    ! CHARACTER(len=32) :: buf

    IF ( ASSOCIATED(A % ZmumpsIDL) ) CALL MumpsLocal_Free(A)

    ! INITIALIZATION PHASE
    ALLOCATE(A % ZmumpsIDL)

    ! Initialize local instance of Mumps
    ! TODO (Hybridization): change this if local system needs to be solved
    ! with several cores
    A % ZmumpsIDL % COMM = MPI_COMM_SELF
    A % ZmumpsIDL % PAR = 1 ! Host (=self) takes part in factorization

    ! Check if matrix is symmetric or spd
    matsym = ListGetLogical(Solver % Values, &
        'Linear System Symmetric', stat)

    matspd = ListGetLogical(Solver % Values, &
        'Linear System Positive Definite', stat)

    A % ZmumpsIDL % SYM = 0
!   IF (matsym) THEN
!     IF (matspd) THEN
!       ! Matrix is symmetric positive definite
!       A % ZmumpsIDL % SYM = 1
!     ELSE
!       ! Matrix is symmetric
!       A % ZmumpsIDL % SYM = 2
!    END IF
!   ELSE
!     ! Matrix is unsymmetric
!     A % ZmumpsIDL % SYM = 0
!   END IF

    A % ZmumpsIDL % JOB  = -1 ! Initialize
    CALL ZMumps(A % ZmumpsIDL)

    ! FACTORIZE PHASE

    ! Set stdio parameters
    A % ZmumpsIDL % ICNTL(1)  = 6  ! Error messages to stdout
    A % ZmumpsIDL % ICNTL(2)  = -1 ! No diagnostic and warning messages
    A % ZmumpsIDL % ICNTL(3)  = -1 ! No statistic messages
    A % ZmumpsIDL % ICNTL(4)  = 1  ! Print only error messages

    ! Set matrix format
    A % ZmumpsIDL % ICNTL(5)  = 0  ! Assembled matrix format
    A % ZmumpsIDL % ICNTL(18) = 0 ! Centralized matrix
    A % ZmumpsIDL % ICNTL(21) = 0 ! Centralized dense solution phase

    ! Check if solution of singular systems is ok
    A % ZmumpsIDL % ICNTL(24) = 0
    nullpiv = ListGetLogical(Solver % Values, 'Mumps Solve Singular', stat)
    IF (nullpiv) THEN
      A % ZmumpsIDL % ICNTL(24) = 1
      A % ZmumpsIDL % CNTL(1) = 1D-2     ! Pivoting threshold

      ! See the real valued counterpart above for what these control and why
      ! the null pivot threshold is worth being able to set from the sif.
      A % ZmumpsIDL % CNTL(3) = ListGetConstReal(Solver % Values, &
          'Mumps Null Pivot Threshold', stat)
      IF (.NOT. stat) A % ZmumpsIDL % CNTL(3) = 1D-9

      A % ZmumpsIDL % CNTL(5) = ListGetConstReal(Solver % Values, &
          'Mumps Null Pivot Fixation', stat)
      IF (.NOT. stat) A % ZmumpsIDL % CNTL(5) = 1D6

      A % ZmumpsIDL % CNTL(13) = 1       ! Do not use ScaLAPACK on the root node
    END IF

    ! Set permutation strategy for Mumps
    ptype = ListGetInteger(Solver % Values, 'Mumps Permutation Type', stat)
    IF (stat) A % ZmumpsIDL % ICNTL(6) = ptype

    n = A % NumberofRows / 2
    nz = (A % Rows(A % NumberOfRows+1)-1) / 4
    A % ZmumpsIDL % N  = n
    A % ZmumpsIDL % nz = nz

    ! Allocate rows and columns for MUMPS
    ALLOCATE( A % ZmumpsIDL % IRN(nz), &
              A % ZmumpsIDL % JCN(nz), &
              A % ZmumpsIDL % A(nz), STAT=allocstat)
    IF (allocstat /= 0) THEN
      CALL Fatal('MumpsLocal_Factorize', &
            'Memory allocation for MUMPS row and column indices failed.')
    END IF

    ! Set matrix for Mumps (unsymmetric case)
    IF (A % ZmumpsIDL % sym == 0) THEN
      nzloc = 0
      DO i=1,A % NumberOfRows,2
         DO j=A % Rows(i),A % Rows(i+1)-1,2
            nzloc = nzloc + 1
            A % ZmumpsIDL % IRN(nzloc) = i/2+1
         END DO
       END DO

       ! Set columns and values
       nzloc = 0
       DO i=1,A % NumberOfRows,2
         DO j=A % Rows(i),A % Rows(i+1)-1,2
           nzloc = nzloc + 1
           A % ZmumpsIDL % JCN(nzloc) = A % Cols(j)/2+1
           A % ZmumpsIDL % A(nzloc) = MatrixComplexEntry( A, i, j )
         END DO
       END DO
    ELSE
      ! Set matrix for Mumps (symmetric case)
      nzloc = 0
      DO i=1,A % NumberOfRows,2
        DO j=A % Rows(i),A % Rows(i+1)-1,2
          ! Only output lower triangular part to Mumps
          IF (i<=A % Cols(j)) THEN
            nzloc = nzloc + 1
            A % ZmumpsIDL % IRN(nzloc) = i/2+1
            A % ZmumpsIDL % JCN(nzloc) = A % Cols(j)/2+1
            A % ZmumpsIDL % A(nzloc) = MatrixComplexEntry( A, i, j )
          END IF
        END DO
      END DO

      ! See the real valued counterpart: only the triangle is written, so NZ has
      ! to say so rather than count the whole matrix.
      A % ZmumpsIDL % NZ = nzloc
    END IF

    icntlft = ListGetInteger(Solver % Values, 'mumps percentage increase working space', stat)
    IF (stat) THEN
       A % ZmumpsIDL % ICNTL(14) = icntlft
    END IF

    A % ZmumpsIDL % JOB = 1 ! Perform analysis
    CALL ZMumps(A % ZmumpsIDL)
    CALL Flush(6)

    ! Check return status
    IF (A % ZmumpsIDL % INFO(1)<0) THEN
      CALL Fatal('MumpsLocal_Factorize','Mumps analysis phase failed')
    END IF

    A % ZmumpsIDL % JOB = 2 ! Perform factorization
    CALL ZMumps(A % ZmumpsIDL)
    CALL Flush(6)

    ! See the real valued counterpart: -8 and -9 are a working space guess that
    ! was too small, not a failed factorization.
    DO i = 1, MumpsWorkspaceRetries
      IF (A % ZmumpsIDL % INFO(1) /= -8 .AND. A % ZmumpsIDL % INFO(1) /= -9) EXIT
      icntlft = MAX(A % ZmumpsIDL % ICNTL(14), MumpsWorkspaceMin)
      A % ZmumpsIDL % ICNTL(14) = 2*icntlft
      CALL Info('ZMumpsLocal_Factorize','Mumps ran out of working space (INFO(1)='// &
          I2S(A % ZmumpsIDL % INFO(1))//'), retrying with '// &
          'ICNTL(14)='//I2S(A % ZmumpsIDL % ICNTL(14)),Level=5)
      A % ZmumpsIDL % JOB = 2
      CALL ZMumps(A % ZmumpsIDL)
      CALL Flush(6)
    END DO

    ! Check return status
    IF (A % ZmumpsIDL % INFO(1)<0) THEN
      IF (A % ZmumpsIDL % INFO(1) == -8 .OR. A % ZmumpsIDL % INFO(1) == -9) &
          CALL Warn('ZMumpsLocal_Factorize','Still out of working space at ICNTL(14)='// &
              I2S(A % ZmumpsIDL % ICNTL(14))//'; raise > mumps percentage increase '// &
              'working space < to start higher.')
      CALL Fatal('ZMumpsLocal_Factorize','Mumps factorize phase failed')
    END IF

    ! Allocate RHS
    ALLOCATE(A % ZmumpsIDL % RHS(A % ZmumpsIDL % N), STAT=allocstat)
    IF (allocstat /= 0) THEN
         CALL Fatal('ZMumpsLocal_Factorize', &
                 'Memory allocation for MUMPS solution vector and RHS failed.' )
    END IF
#else
   CALL Fatal( 'ZMumpsLocal_Factorize', 'MUMPS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
 END SUBROUTINE ZMumpsLocal_Factorize
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Solve local nullspace using MUMPS direct solver. On exit, z will be
!> allocated and will hold the jth local nullspace vectors as z(j,:).
!------------------------------------------------------------------------------
  SUBROUTINE MumpsLocal_SolveNullSpace(Solver, A, z, nz)
!------------------------------------------------------------------------------
#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPI_MODULE)
      USE mpi
#  endif
#endif
      IMPLICIT NONE

      TYPE(Solver_t) :: Solver
      TYPE(Matrix_t) :: A
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:,:), TARGET :: z
      INTEGER :: nz, nrhs

#ifdef HAVE_MUMPS
#  if defined(ELMER_HAVE_MPIF_HEADER)
      INCLUDE 'mpif.h'
#  endif

      INTEGER :: j,k,n, allocstat
      LOGICAL :: Factorize, FreeFactorize, stat

      REAL(KIND=dp), DIMENSION(:), POINTER :: rhs_tmp, nspace

      Factorize = ListGetLogical( Solver % Values,&
                                  'Linear System Refactorize', stat )
      IF (.NOT. stat) Factorize = .TRUE.

      ! Refactorize local matrix if needed
      IF ( Factorize .OR. (.NOT. ASSOCIATED(A % mumpsIDL)) ) THEN
            CALL MumpsLocal_Factorize(Solver, A)
      END IF

      ! Check symmetry condition
      IF (.NOT. (A % mumpsIDL % sym == 1 .OR. A % mumpsIDL % sym == 2)) THEN
         CALL Fatal( 'MumpsLocal_SolveNullSpace', &
           'Mumps null space computation not supported for unsymmetric matrices.')
      END IF

      ! Get the size of the local nullspace and allocate memory
      ! TODO: this is incorrect, should be number of columns
      n = A % NumberOfRows
      nz = A % mumpsIDL % INFOG(28)

      IF (nz == 0) THEN
            ALLOCATE(z(nz,n))
          RETURN
      END IF

      ALLOCATE(nspace(n*nz), STAT=allocstat)
      IF (allocstat /= 0) THEN
         CALL Fatal( 'MumpsLocal_SolveNullSpace', &
               'Storage allocation for local nullspace failed.')
      END IF

      rhs_tmp => A % mumpsIDL % RHS
      nrhs = A % mumpsIDL % NRHS
      A % mumpsIDL % RHS => nspace
      A % mumpsIDL % NRHS = nz

      ! Solve for the complete local nullspace
      A % mumpsIDL % JOB = 3
      A % mumpsIDL % ICNTL(25) = -1
      CALL DMumps(A % mumpsIDL)
      ! Check return status
      IF (A % mumpsIDL % INFO(1)<0) THEN
          CALL Fatal('MumpsLocal_SolveNullSpace','Mumps nullspace solution failed')
      END IF

      ! Restore pointer to local solution vector
      A % mumpsIDL % ICNTL(25) = 0
      A % mumpsIDL % RHS => rhs_tmp
      A % mumpsIDL % NRHS = nrhs

      FreeFactorize = ListGetLogical( Solver % Values, &
            'Linear System Free Factorization', stat )
      IF (.NOT. stat) FreeFactorize = .TRUE.

      IF (Factorize .AND. FreeFactorize) THEN
          CALL MumpsLocal_Free(A)
       END IF

      ALLOCATE(z(nz,n), STAT=allocstat)
      IF (allocstat /= 0) THEN
          CALL Fatal( 'MumpsLocal_SolveNullSpace', &
                           'Storage allocation for local nullspace failed.')
      END IF

      ! Copy computed nullspace to z and deallocate nspace
      DO j=1,nz
            ! z is row major, cannot use DCOPY here
        DO k=1,n
              z(j,k)=nspace(n*(j-1)+k)
        END DO
      END DO
      DEALLOCATE(nspace)
#else
   CALL Fatal( 'MumpsLocal_SolveNullSpace', 'MUMPS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsLocal_SolveNullSpace
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Free local Mumps variables and solver internal allocations
!------------------------------------------------------------------------------
  SUBROUTINE MumpsLocal_Free(A)
!------------------------------------------------------------------------------
        IMPLICIT NONE

        TYPE(Matrix_t) :: A

#ifdef HAVE_MUMPS
        IF (ASSOCIATED(A % mumpsIDL)) THEN
          ! Deallocate Mumps structures
          DEALLOCATE( A % mumpsIDL % irn, A % mumpsIDL % jcn, &
              A % mumpsIDL % a, A % mumpsIDL % rhs)

          ! Free Mumps internal allocations
          A % mumpsIDL % job = -2
          CALL DMumps(A % mumpsIDL)
          DEALLOCATE(A % mumpsIDL)

          A % mumpsIDL => NULL()
        END IF
        IF (ASSOCIATED(A % ZmumpsIDL)) THEN
          ! Deallocate Mumps structures
          DEALLOCATE( A % ZmumpsIDL % irn, A % ZmumpsIDL % jcn, &
              A % ZmumpsIDL % a, A % ZmumpsIDL % rhs)

          ! Free Mumps internal allocations
          A % ZmumpsIDL % job = -2
          CALL ZMumps(A % ZmumpsIDL)
          DEALLOCATE(A % ZmumpsIDL)

          A % ZmumpsIDL => NULL()
        END IF
#else
     CALL Fatal( 'MumpsLocal_Free', 'MUMPS Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE MumpsLocal_Free
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!> Solves a linear system using SuperLU direct solver.
!------------------------------------------------------------------------------
  SUBROUTINE SuperLU_SolveSystem( Solver,A,x,b,Free_Fact )
!------------------------------------------------------------------------------
  LOGICAL, OPTIONAL :: Free_fact
  TYPE(Matrix_t) :: A
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp), TARGET :: x(*), b(*)

#ifdef HAVE_SUPERLU
      LOGICAL :: stat, Factorize, FreeFactorize
      integer :: n, nnz, nrhs, iinfo, iopt, nprocs

      interface
        subroutine solve_superlu( iopt, nprocs, n, nnz, nrhs, values, cols, &
                     rows, b, ldb, factors, iinfo )
            use types
            integer :: iopt, nprocs, n, nnz, nrhs, cols(*), rows(*), ldb, iinfo
            real(kind=dp) :: values(*), b(*)
            integer(kind=addrint) :: factors
        end subroutine solve_superlu
      end interface

      IF ( PRESENT(Free_Fact) ) THEN
        IF ( Free_Fact ) THEN
          IF ( A % SuperLU_Factors/= 0 ) THEN
            iopt = 3
            CALL Solve_SuperLU( iopt, nprocs, n, nnz, nrhs, A % Values, &
               A % Cols, A % Rows, x, n, A % SuperLU_Factors, iinfo )
            A % SuperLU_Factors = 0
          END IF
          RETURN
        END IF
      END IF

      n = A % NumberOfRows
      nrhs = 1
      x(1:n) = b(1:n)
      nnz = A % Rows(n+1)-1

      nprocs = ListGetInteger( Solver % Values, &
              'Linear System Number of Threads', stat )
      IF ( .NOT. stat ) nprocs = 1
!
      Factorize = ListGetLogical( Solver % Values, &
         'Linear System Refactorize', stat )
      IF ( .NOT. stat ) Factorize = .TRUE.

      IF ( Factorize .OR. A % SuperLU_Factors==0 ) THEN

        IF ( A % SuperLU_Factors/= 0 ) THEN
          iopt = 3
          call Solve_SuperLU( iopt, nprocs, n, nnz, nrhs, A % Values, A % Cols, &
                     A % Rows, x, n, A % SuperLU_Factors, iinfo )
          A % SuperLU_Factors=0
        END IF

        ! First, factorize the matrix. The factors are stored in *factors* handle.
        iopt = 1
        call Solve_SuperLU( iopt, nprocs, n, nnz, nrhs, A % Values, A % Cols, &
              A % Rows, x, n, A % SuperLU_Factors, iinfo )

        if (iinfo .eq. 0) then
           write (*,*) 'Factorization succeeded'
        else
           write(*,*) 'INFO from factorization = ', iinfo
        endif
      END IF

      !
      ! Second, solve the system using the existing factors.
      iopt = 2
      call Solve_SuperLU( iopt, nprocs, n, nnz, nrhs, A % Values, A % Cols, &
           A % Rows,  x, n, A % SuperLU_Factors, iinfo )
!
      if (iinfo .eq. 0) then
         write (*,*) 'Solve succeeded'
      else
         write(*,*) 'INFO from triangular solve = ', iinfo
      endif

! Last, free the storage allocated inside SuperLU
      FreeFactorize = ListGetLogical( Solver % Values, &
          'Linear System Free Factorization', stat )
      IF ( .NOT. stat ) FreeFactorize = .TRUE.

      IF ( Factorize .AND. FreeFactorize ) THEN
        iopt = 3
        call Solve_SuperLU( iopt, nprocs, n, nnz, nrhs, A % Values, A % Cols, &
                    A % Rows, x, n, A % SuperLU_Factors, iinfo )
        A % SuperLU_Factors = 0
      END IF
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE SuperLU_SolveSystem
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Permon solver
!------------------------------------------------------------------------------
  SUBROUTINE Permon_SolveSystem( Solver,A,x,b,Free_Fact )
!------------------------------------------------------------------------------
#ifdef HAVE_FETI4I
  USE feti4i
#  if defined(ELMER_HAVE_MPI_MODULE)
  USE mpi
#  endif
#endif

  LOGICAL, OPTIONAL :: Free_Fact
  TYPE(Matrix_t) :: A
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp), TARGET :: x(*), b(*)

#ifdef HAVE_FETI4I
#  if defined(ELMER_HAVE_MPIF_HEADER)
  INCLUDE 'mpif.h'
#  endif

  INTEGER, ALLOCATABLE :: Owner(:)
  INTEGER :: i,j,n,nd,ip,ierr,icntlft,nzloc
  LOGICAL :: Factorize, FreeFactorize, stat, matsym, matspd, scaled

  INTEGER :: n_dof_partition

  INTEGER, ALLOCATABLE :: memb(:), DirichletInds(:), Neighbours(:), IntOptions(:)
  REAL(KIND=dp), ALLOCATABLE :: DirichletVals(:), RealOptions(:)
  INTEGER :: Comm_active, Group_active, Group_world

  REAL(KIND=dp), ALLOCATABLE :: dbuf(:)


  n_dof_partition = A % NumberOfRows

!  INTERFACE
!     FUNCTION Permon_InitSolve(n, gnum, nd, dinds, dvals, n_n, n_ranks) RESULT(handle) BIND(c,name='permon_initsolve')
!        USE, INTRINSIC :: ISO_C_BINDING
!        TYPE(C_PTR) :: handle
!        INTEGER(C_INT), VALUE :: n, nd, n_n
!        REAL(C_DOUBLE) :: dvals(*)
!        INTEGER(C_INT) :: gnum(*), dinds(*), n_ranks(*)
!     END FUNCTION Permon_Initsolve
!
!     SUBROUTINE Permon_Solve( handle, x, b ) BIND(c,name='permon_solve')
!        USE, INTRINSIC :: ISO_C_BINDING
!        REAL(C_DOUBLE) :: x(*), b(*)
!        TYPE(C_PTR), VALUE :: handle
!     END SUBROUTINE Permon_solve
!  END INTERFACE

  IF ( PRESENT(Free_Fact) ) THEN
    IF ( Free_Fact ) THEN
      RETURN
    END IF
  END IF

  Factorize = ListGetLogical( Solver % Values, 'Linear System Refactorize', stat )
  IF ( .NOT. stat ) Factorize = .TRUE.

  IF ( Factorize .OR. .NOT.C_ASSOCIATED(A % PermonSolverInstance) ) THEN
    IF ( C_ASSOCIATED(A % PermonSolverInstance) ) THEN
       CALL Fatal( 'Permon', 're-entry not implemented' )
    END IF

    nd = COUNT(A % ConstrainedDOF)
    ALLOCATE(DirichletInds(nd), DirichletVals(nd))
    j = 0
    DO i=1,A % NumberOfRows
      IF(A % ConstrainedDOF(i)) THEN
        j = j + 1
        DirichletInds(j) = i; DirichletVals(j) = A % Dvalues(i)
      END IF
    END DO

    !TODO sequential case not working
    n = 0
    ALLOCATE(neighbours(Parenv % PEs))
    DO i=1,ParEnv % PEs
      IF( ParEnv % IsNeighbour(i) .AND. i-1/=ParEnv % myPE) THEN
        n = n + 1
        neighbours(n) = i-1
      END IF
    END DO

    !A % PermonSolverInstance = Permon_InitSolve( SIZE(A % ParallelInfo % GlobalDOFs), &
    !     A % ParallelInfo % GlobalDOFs, nd,  DirichletInds, DirichletVals, n, neighbours )

    IF( n_dof_partition /=  SIZE(A % ParallelInfo % GlobalDOFs) ) THEN
      CALL Fatal( 'Permon', &
        'inconsistency: A % NumberOfRows /=  SIZE(A % ParallelInfo % GlobalDOFs' )
    END IF

    ALLOCATE(IntOptions(10))
    ALLOCATE(RealOptions(1))

    CALL FETI4ISetDefaultIntegerOptions(IntOptions)
    CALL FETI4ISetDefaultRealOptions(RealOptions)

    CALL FETI4ICreateInstance(A % PermonSolverInstance, A % PermonMatrix, &
      A % NumberOfRows, b, A % ParallelInfo % GlobalDOFs, &
      n, neighbours, &
      nd, DirichletInds, DirichletVals, &
      IntOptions, RealOptions)
  END IF

  !CALL Permon_Solve( A % PermonSolverInstance, x, b )
  CALL FETI4ISolve(A % PermonSolverInstance, n_dof_partition, x)
#else
   CALL Fatal( 'Permon_SolveSystem', 'Permon Solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE Permon_SolveSystem
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!> Solves a linear system using Pardiso direct solver (from either MKL or
!> official Pardiso distribution. If possible, MKL-version is used).
!------------------------------------------------------------------------------
  SUBROUTINE Pardiso_SolveSystem( Solver,A,x,b,Free_fact )
!------------------------------------------------------------------------------
    IMPLICIT NONE

    TYPE(Solver_t) :: Solver
    TYPE(Matrix_t) :: A
    REAL(KIND=dp), TARGET :: x(*), b(*)
    LOGICAL, OPTIONAL :: Free_fact

! MKL version of Pardiso (interface is different)
#if defined(HAVE_MKL)
    INTERFACE
      SUBROUTINE pardiso(pt, maxfct, mnum, mtype, phase, n, &
                           values, rows, cols, perm, nrhs, iparm, msglvl, b, x, ierror)
        USE Types
        IMPLICIT NONE
        REAL(KIND=dp) :: values(*), b(*), x(*)
        INTEGER(KIND=AddrInt) :: pt(*)
        INTEGER :: perm(*), nrhs, iparm(*), msglvl, ierror
        INTEGER :: maxfct, mnum, mtype, phase, n, rows(*), cols(*)
      END SUBROUTINE pardiso

      SUBROUTINE pardisoinit(pt, mtype, iparm)
        USE Types
        IMPLICIT NONE
        INTEGER(KIND=AddrInt) :: pt(*)
        INTEGER :: mtype
        INTEGER :: iparm(*)
      END SUBROUTINE pardisoinit
    END INTERFACE

    INTEGER maxfct, mnum, mtype, phase, n, nrhs, ierror, msglvl
    INTEGER, POINTER :: Iparm(:)
    INTEGER i, j, k, nz, idum(1), nzutd
    LOGICAL :: Found, matsym, matpd
    REAL(KIND=dp)  :: ddum(1)

    LOGICAL :: Factorize, FreeFactorize
    INTEGER :: tlen, allocstat
    CHARACTER(:), ALLOCATABLE :: mat_type

    REAL(KIND=dp), POINTER :: values(:)
    INTEGER, POINTER  :: rows(:), cols(:)

    ! Check if system needs to be refactorized
    Factorize = ListGetLogical( Solver % Values, &
                  'Linear System Refactorize', Found )
    IF ( .NOT. Found ) Factorize = .TRUE.

    ! Set matrix type for Pardiso
    mat_type = ListGetString(Solver % Values,'Linear System Matrix Type',Found)

    IF (Found) THEN
      SELECT CASE(mat_type)
      CASE('positive definite')
        mtype = 2
      CASE('symmetric indefinite')
        mtype = -2
      CASE('structurally symmetric')
        mtype = 1
      CASE('nonsymmetric', 'general')
        mtype = 11
      CASE DEFAULT
        mtype = 11
      END SELECT
    ELSE
      ! Check if matrix is symmetric or spd
      matsym = ListGetLogical(Solver % Values, &
                            'Linear System Symmetric', Found)

      matpd = ListGetLogical(Solver % Values, &
                    'Linear System Positive Definite', Found)

      IF (matsym) THEN
        IF (matpd) THEN
          ! Matrix is symmetric positive definite
           mtype = 2
         ELSE
          ! Matrix is structurally symmetric (can't handle indefinite systems!!!!)
          mtype = 1
        END IF
      ELSE
        ! Matrix is unsymmetric
        mtype = 11
      END IF
    END IF

    ! Free factorization if requested
    IF ( PRESENT(Free_Fact) ) THEN
      IF ( Free_Fact ) THEN
        IF(ASSOCIATED(A % PardisoId)) THEN
          phase     = -1           ! release internal memory
          n = A % NumberOfRows
          maxfct = 1
          mnum   = 1
          nrhs   = 1
          msglvl = 0
          CALL pardiso(A % PardisoId, maxfct, mnum, mtype, phase, n, &
              ddum, idum, idum, idum, nrhs, A % PardisoParam, msglvl, ddum, ddum, ierror)
          DEALLOCATE(A % PardisoId, A % PardisoParam)
          A % PardisoId => NULL()
          A % PardisoParam => NULL()
        END IF
        RETURN
      END IF
    END IF

    ! Get number of rows and number of nonzero elements
    n = A % Numberofrows
    nz = A % Rows(n+1)-1

    ! Copy upper triangular part of symmetric positive definite system
    IF ( ABS(mtype) == 2 ) THEN
      nzutd = 0
      DO i=1,n
        nzutd = nzutd + A % Rows(i+1)-A % Diag(i)
      END DO

      ALLOCATE( values(nzutd), cols(nzutd), rows(n+1), STAT=allocstat)
      IF (allocstat /= 0) THEN
        CALL Fatal('Pardiso_SolveSystem', &
           'Memory allocation for row and column indices failed')
      END IF

      ! Copy upper triangular part of A to Pardiso structure
      Rows(1)=1
      DO i=1,n
        ! Set up row pointers and copy values
        nzutd = A % Rows(i+1)-A % Diag(i)
        Rows(i+1) = Rows(i)+nzutd
        DO j=0,nzutd-1
          Cols(Rows(i)+j)=A % Cols(A%Diag(i)+j)
          Values(Rows(i)+j)=A % Values(A%Diag(i)+j)
        END DO
      END DO

    ELSE
      Cols => A % Cols
      Rows => A % Rows
      Values => A % Values
    END IF

    ! Set up parameters
    msglvl    = 0 ! Do not write out any info
    maxfct    = 1 ! Set up space for 1 matrix at most
    mnum      = 1 ! Matrix to use in the solution phase (1st and only one)
    nrhs      = 1 ! Use only one RHS
    iparm => A % PardisoParam

    ! Compute factorization if necessary
    IF ( Factorize .OR. .NOT.ASSOCIATED(A % PardisoID) ) THEN
      ! Free factorization
      IF (ASSOCIATED(A % PardisoId)) THEN
        phase = -1 ! release internal memory
        CALL pardiso (A % PardisoId, maxfct, mnum, mtype, phase, n, &
                    ddum, idum, idum, idum, nrhs, iparm, msglvl, ddum, ddum, ierror)
        DEALLOCATE(A % PardisoId, A % PardisoParam)
        A % PardisoId => NULL()
        A % PardisoParam => NULL()
      END IF

      ! Allocate pardiso internal structures
      ALLOCATE(A % PardisoId(64), A % PardisoParam(64), STAT=allocstat)
      IF (allocstat /= 0) THEN
        CALL Fatal('Pardiso_SolveSystem', &
                     'Memory allocation for Pardiso failed')
      END IF
      iparm => A % PardisoParam
      iparm = 0
      A % PardisoId = 0

      ! Set up scaling values for solver based on matrix type
      CALL pardisoinit(A % PardisoId, mtype, iparm)

      ! Set up rest of parameters explicitly
      iparm(1)=1      ! Do not use solver default parameters
      iparm(2)=2      ! Minimize fill-in with nested dissection from Metis
      iparm(3)=0      ! Reserved
      iparm(4)=0      ! Always compute factorization
      iparm(5)=0      ! No user input permutation
      iparm(6)=0      ! Write solution vector to x
      iparm(8)=5      ! Number of iterative refinement steps
      iparm(18)=-1    ! Report nnz(L) and nnz(U)
      iparm(19)=0     ! Do not report Mflops
      iparm(27)=0     ! Do not check sparse matrix representation
      iparm(35)=0     ! Use Fortran style indexing
      iparm(60)=0     ! Use in-core version of Pardiso

      ! Perform analysis
      phase = 11            ! Analysis
      CALL pardiso(A % PardisoId, maxfct, mnum, mtype, phase, n, &
            values, rows, cols, idum, nrhs, iparm, msglvl, ddum, ddum, ierror)

      IF (ierror /= 0) THEN
        WRITE(*,'(A,I0)') 'MKL Pardiso: ERROR=', ierror
        CALL Fatal('Pardiso_SolveSystem','Error during analysis phase')
      END IF

      ! Perform factorization
      phase = 22            ! Factorization
      CALL pardiso (A % pardisoId, maxfct, mnum, mtype, phase, n, &
           values, rows, cols, idum, nrhs, iparm, msglvl, ddum, ddum, ierror)

      IF (ierror /= 0) THEN
        WRITE(*,'(A,I0)') 'MKL Pardiso: ERROR=', ierror
        CALL Fatal('Pardiso_SolveSystem','Error during factorization phase')
      END IF
    END IF ! Compute factorization

    ! Perform solve
    phase = 33            ! Solve, iterative refinement
    CALL pardiso(A % PardisoId, maxfct, mnum, mtype, phase, n, &
                values, rows, cols, idum, nrhs, iparm, msglvl, b, x, ierror)

    IF (ierror /= 0) THEN
      WRITE(*,'(A,I0)') 'MKL Pardiso: ERROR=', ierror
      CALL Fatal('Pardiso_SolveSystem','Error during solve phase')
    END IF

    ! Release memory if needed
    FreeFactorize = ListGetLogical( Solver % Values, &
                       'Linear System Free Factorization', Found )
    IF ( .NOT. Found ) FreeFactorize = .TRUE.

    IF ( Factorize .AND. FreeFactorize ) THEN
      phase     = -1           ! release internal memory
      CALL pardiso (A % PardisoId, maxfct, mnum, mtype, phase, n, &
            ddum, idum, idum, idum, nrhs, iparm, msglvl, ddum, ddum, ierror)

      DEALLOCATE(A % PardisoId, A % PardisoParam)
      A % PardisoId => NULL()
      A % PardisoParam => NULL()
    END IF
    IF (ABS(mtype) == 2) DEALLOCATE(Values, Rows, Cols)

! Distribution version of Pardiso
#elif defined(HAVE_PARDISO)
!..   All other variables

      INTERFACE
        SUBROUTINE pardiso(pt, maxfct, mnum, mtype, phase, n, &
          values, rows, cols, idum, nrhs, iparm, msglvl, b, x, ierror, dparm)
          USE Types
          REAL(KIND=dp) :: values(*), b(*), x(*), dparm(*)
          INTEGER(KIND=AddrInt) :: pt(*)
          INTEGER :: idum(*), nrhs, iparm(*), msglvl, ierror
          INTEGER :: maxfct, mnum, mtype, phase, n, rows(*), cols(*)
        END SUBROUTINE pardiso

        SUBROUTINE pardisoinit(pt,mtype,solver,iparm,dparm,ierror)
          USE Types
          INTEGER :: mtype, iparm(*),ierror,solver
          REAL(KIND=dp) :: dparm(*)
          INTEGER(KIND=AddrInt) :: pt(*)
        END SUBROUTINE pardisoinit
      END INTERFACE

      INTEGER maxfct, mnum, mtype, phase, n, nrhs, ierror, msglvl
      INTEGER, POINTER :: Iparm(:)
      INTEGER i, j, k, nz, idum(1)
      LOGICAL :: Found, Symm, Posdef
      REAL(KIND=dp)  waltime1, waltime2, ddum(1), dparm(64)

      LOGICAL :: Factorize, FreeFactorize
      INTEGER :: tlen
      CHARACTER(LEN=16) :: threads

      REAL(KIND=dp), POINTER :: values(:)
      INTEGER, POINTER  :: rows(:), cols(:)

      IF ( PRESENT(Free_Fact) ) THEN
        IF ( Free_Fact ) THEN
          IF(ASSOCIATED(A % PardisoId)) THEN
            phase     = -1           ! release internal memory
            n = A % NumberOfRows
            mtype  = 11
            maxfct = 1
            mnum   = 1
            nrhs   = 1
            msglvl = 0
            CALL pardiso(A % PardisoId, maxfct, mnum, mtype, phase, n, &
             ddum, idum, idum, idum, nrhs, A % PardisoParam, msglvl, ddum, ddum, ierror,dparm)
            DEALLOCATE(A % PardisoId, A % PardisoParam)
            A % PardisoId => NULL()
            A % PardisoParam => NULL()
          END IF
          RETURN
        END IF
      END IF

!  .. Setup Pardiso control parameters und initialize the solvers
!     internal address pointers. This is only necessary for the FIRST
!     call of the PARDISO solver.
!
      Factorize = ListGetLogical( Solver % Values, &
         'Linear System Refactorize', Found )
      IF ( .NOT. Found ) Factorize = .TRUE.

      symm = ListGetLogical( Solver % Values, &
         'Linear System Symmetric', Found )

      posdef = ListGetLogical( Solver % Values, &
         'Linear System Positive Definite', Found )

      mtype = 11

      cols => a % cols
      rows => a % rows
      values => a % values
      n = A % Numberofrows

      IF ( posdef ) THEN
        nz = A % rows(n+1)-1
        allocate( values(nz), cols(nz), rows(n+1) )
        k = 1
        do i=1,n
         rows(i)=k
         do j=a % rows(i), a % rows(i+1)-1
           if ( a % cols(j)>=i .and. a % values(j) /= 0._dp ) then
             cols(k) = a % cols(j)
             values(k) = a % values(j)
             k = k + 1
           end if
         end do
        end do
        rows(n+1)=k
        mtype     = 2
      ELSE IF ( symm ) THEN
        mtype = 1
      END IF

      msglvl    = 0       ! with statistical information
      maxfct    = 1
      mnum      = 1
      nrhs      = 1
      iparm => A % PardisoParam


      IF ( Factorize .OR. .NOT.ASSOCIATED(A % PardisoID) ) THEN
        IF(ASSOCIATED(A % PardisoId)) THEN
          phase     = -1           ! release internal memory
          CALL pardiso (A % PardisoId, maxfct, mnum, mtype, phase, n, &
           ddum, idum, idum, idum, nrhs, iparm, msglvl, ddum, ddum, ierror,dparm)
          DEALLOCATE(A % PardisoId, A % PardisoParam)
          A % PardisoId => NULL()
          A % PardisoParam => NULL()
        END IF

        ALLOCATE(A % PardisoId(64), A % PardisoParam(64))
        iparm => A % PardisoParam
        CALL pardisoinit(A % PardisoId, mtype, 0, iparm, dparm, ierror )

!..     Reordering and Symbolic Factorization, This step also allocates
!       all memory that is necessary for the factorization
!
        phase     = 11      ! only reordering and symbolic factorization
        msglvl    = 0       ! with statistical information
        maxfct    = 1
        mnum      = 1
        nrhs      = 1

!  ..   Numbers of Processors ( value of OMP_NUM_THREADS )
        CALL envir( 'OMP_NUM_THREADS', threads, tlen )

        iparm(3) = 1
        IF ( tlen>0 ) &
          READ(threads(1:tlen),*) iparm(3)
        IF (iparm(3)<=0) Iparm(3) = 1

        CALL pardiso(A % PardisoId, maxfct, mnum, mtype, phase, n, &
          values, rows, cols, idum, nrhs, iparm, msglvl, ddum, ddum, ierror, dparm)

        IF (ierror /= 0) THEN
          WRITE(*,*) 'The following ERROR was detected: ', ierror
#ifdef __NVCOMPILER
          ERROR STOP 1
#else
          ERROR STOP EXIT_ERROR
#endif
        END IF

!..     Factorization.
        phase     = 22  ! only factorization
        CALL pardiso (A % pardisoId, maxfct, mnum, mtype, phase, n, &
         values, rows, cols, idum, nrhs, iparm, msglvl, ddum, ddum, ierror, dparm)

        IF (ierror /= 0) THEN
           WRITE(*,*) 'The following ERROR was detected: ', ierror
#ifdef __NVCOMPILER
          ERROR STOP 1
#else
          ERROR STOP EXIT_ERROR
#endif
        ENDIF
      END IF

!..   Back substitution and iterative refinement
      phase     = 33  ! only factorization
      iparm(8)  = 0   ! max number of iterative refinement steps
                      ! (if perturbations occur in the factorization
                      ! phase, two refinement steps are taken)

      CALL pardiso(A % PardisoId, maxfct, mnum, mtype, phase, n, &
       values, rows, cols, idum, nrhs, iparm, msglvl, b, x, ierror, dparm)

!..   Termination and release of memory
      FreeFactorize = ListGetLogical( Solver % Values, &
          'Linear System Free Factorization', Found )
      IF ( .NOT. Found ) FreeFactorize = .TRUE.

      IF ( Factorize .AND. FreeFactorize ) THEN
        phase     = -1           ! release internal memory
        CALL pardiso (A % PardisoId, maxfct, mnum, mtype, phase, n, &
          ddum, idum, idum, idum, nrhs, iparm, msglvl, ddum, ddum, ierror, dparm)

        DEALLOCATE(A % PardisoId, A % PardisoParam)
        A % PardisoId => NULL()
        A % PardisoParam => NULL()
      END IF

      IF(posdef) DEALLOCATE( values, rows, cols )
#else
      CALL Fatal( 'Parsido_SolveSystem', 'Pardiso solver has not been installed.' )
#endif

!------------------------------------------------------------------------------
  END SUBROUTINE Pardiso_SolveSystem
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Solves a linear system using Cluster Pardiso direct solver from MKL
!------------------------------------------------------------------------------
  SUBROUTINE CPardiso_SolveSystem( Solver,A,x,b,Free_fact )
!------------------------------------------------------------------------------
    IMPLICIT NONE

    TYPE(Solver_t) :: Solver
    TYPE(Matrix_t) :: A
    REAL(KIND=dp), TARGET :: x(*), b(*)
    LOGICAL, OPTIONAL :: Free_fact

! Cluster Pardiso
#if defined(HAVE_MKL) && defined(HAVE_CPARDISO)
    INTERFACE
        SUBROUTINE cluster_sparse_solver(pt, maxfct, mnum, mtype, phase, n, &
              values, rows, cols, perm, nrhs, iparm, msglvl, b, x, comm, ierror)
            USE Types
            REAL(KIND=dp) :: values(*), b(*), x(*)
            INTEGER(KIND=AddrInt) :: pt(*)
            INTEGER :: perm(*), nrhs, iparm(*), msglvl, ierror
            INTEGER :: maxfct, mnum, mtype, phase, n, rows(*), cols(*), comm
        END SUBROUTINE cluster_sparse_solver
    END INTERFACE

    INTEGER :: phase, n, ierror
    INTEGER, POINTER :: Iparm(:)
    INTEGER i, j, k, nz, nzutd, idum(1), nl, nt
    LOGICAL :: Found, matsym, matpd
    REAL(kind=dp) :: ddum(1)
    REAL(kind=dp), POINTER, DIMENSION(:) :: dbuf

    LOGICAL :: Factorize, FreeFactorize
    INTEGER :: tlen, allocstat

    REAL(KIND=dp), POINTER CONTIG :: values(:)
    INTEGER, POINTER CONTIG :: rows(:), cols(:)

    ! Free factorization if requested
    IF ( PRESENT(Free_Fact) ) THEN
        IF ( Free_Fact ) THEN
            CALL CPardiso_Free(A)
        END IF

        RETURN
    END IF

    ! Check if system needs to be refactorized
    Factorize = ListGetLogical( Solver % Values, &
                                'Linear System Refactorize', Found )
    IF ( .NOT. Found ) Factorize = .TRUE.

    ! Compute factorization if necessary
    IF ( Factorize .OR. .NOT.ASSOCIATED(A % CPardisoID) ) THEN
        CALL CPardiso_Factorize(Solver, A)
    END IF

    ! Get global start and end of domain
    nl = A % CPardisoId % iparm(41)
    nt = A % CPardisoId % iparm(42)

    ! Gather RHS
    A % CPardisoId % rhs = 0D0
    DO i=1,A % NumberOfRows
        A % CPardisoId % rhs(A % Gorder(i)-nl+1) = b(i)
    END DO

    ! Perform solve
    phase = 33      ! Solve, iterative refinement
    CALL cluster_sparse_solver(A % CPardisoId % ID, &
          A % CPardisoId % maxfct, A % CPardisoId % mnum, &
          A % CPardisoId % mtype,  phase, A % CPardisoId % n, &
          A % CPardisoID % aa, A % CPardisoID % ia, A % CPardisoID % ja, idum, &
          A % CPardisoId % nrhs, A % CPardisoID % iparm, &
          A % CPardisoId % msglvl, A % CPardisoId % rhs, &
          A % CPardisoId % x,  A % Comm, ierror)

    IF (ierror /= 0) THEN
        WRITE(*,'(A,I0)') 'MKL CPardiso: ERROR=', ierror
        CALL Fatal('CPardiso_SolveSystem','Error during solve phase')
    END IF

    ! Distribute solution
    DO i=1,A % NumberOfRows
        x(i)=A % CPardisoId % x(A % Gorder(i)-nl+1)
    END DO

    ! Release memory if needed
    FreeFactorize = ListGetLogical( Solver % Values, &
                                    'Linear System Free Factorization', Found )
    IF ( .NOT. Found ) FreeFactorize = .TRUE.

    IF ( Factorize .AND. FreeFactorize ) THEN
        CALL CPardiso_Free(A)
    END IF

#else
    CALL Fatal( 'CParsido_SolveSystem', 'Cluster Pardiso solver has not been installed.' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE CPardiso_SolveSystem
!------------------------------------------------------------------------------

#if defined(HAVE_MKL) && defined(HAVE_CPARDISO)
  SUBROUTINE CPardiso_Factorize(Solver, A)
    IMPLICIT NONE
    TYPE(Solver_t) :: Solver
    TYPE(Matrix_t) :: A

    INTERFACE
        SUBROUTINE cluster_sparse_solver(pt, maxfct, mnum, mtype, phase, n, &
              values, rows, cols, perm, nrhs, iparm, msglvl, b, x, comm, ierror)
            USE Types
            REAL(KIND=dp) :: values(*), b(*), x(*)
            INTEGER(KIND=AddrInt) :: pt(*)
            INTEGER :: perm(*), nrhs, iparm(*), msglvl, ierror
            INTEGER :: maxfct, mnum, mtype, phase, n, rows(*), cols(*), comm
        END SUBROUTINE cluster_sparse_solver
    END INTERFACE

    LOGICAL :: matsym, matpd, Found
    INTEGER :: i, j, k, rind, lrow, rptr, rsize, lind, tind
    INTEGER :: allocstat, n, nz, nzutd, nl, nt, nOwned, nhalo, ierror
    INTEGER :: phase, idum(1)
    REAL(kind=dp) :: ddum(1)
    REAL(kind=dp), DIMENSION(:), POINTER :: aa
    INTEGER, DIMENSION(:), POINTER CONTIG :: iparm, ia, ja, owner, dsize, iperm, Order

    INTEGER :: fid
    CHARACTER(:), ALLOCATABLE :: mat_type

    ! Free old factorization if necessary
    IF (ASSOCIATED(A % CPardisoId)) THEN
        CALL CPardiso_Free(A)
    END IF

    ! Allocate Pardiso structure
    ALLOCATE(A % CPardisoId, STAT=allocstat)
    IF (allocstat /= 0) THEN
    CALL Fatal('CPardiso_Factorize', &
                   'Memory allocation for CPardiso failed')
    END IF
    ! Allocate control structures
    ALLOCATE(A % CPardisoId% ID(64), A % CPardisoId % IParm(64), STAT=allocstat)
    IF (allocstat /= 0) THEN
        CALL Fatal('CPardiso_Factorize', &
                   'Memory allocation for CPardiso failed')
    END IF

    iparm => A % CPardisoId % IParm
    ! Initialize control parameters and solver Id's
    DO i=1,64
        iparm(i)=0
    END DO
    DO i=1,64
        A % CPardisoId % ID(i)=0
    END DO

    ! Set matrix type for CPardiso
    mat_type = ListGetString(Solver % Values,'Linear System Matrix Type',Found)
    IF (Found) THEN
      SELECT CASE(mat_type)
      CASE('positive definite')
        A % CPardisoID % mtype = 2
      CASE('symmetric indefinite')
        A % CPardisoID % mtype = -2
      CASE('structurally symmetric')
        A % CPardisoID % mtype = 1
      CASE('nonsymmetric', 'general')
        A % CPardisoID % mtype = 11
      CASE DEFAULT
        A % CPardisoID % mtype = 11
      END SELECT
    ELSE
      ! Check if matrix is symmetric or spd
      matsym = ListGetLogical(Solver % Values, &
                            'Linear System Symmetric', Found)

      matpd = ListGetLogical(Solver % Values, &
                    'Linear System Positive Definite', Found)

      IF (matsym) THEN
        IF (matpd) THEN
          ! Matrix is symmetric positive definite
          A % CPardisoID % mtype = 2
        ELSE
          ! Matrix is structurally symmetric
          A % CPardisoID % mtype = 1
        END IF
      ELSE
        ! Matrix is nonsymmetric
        A % CPardisoID % mtype = 11
      END IF
    END IF

    ! Set up continuous numbering for the whole computation domain
    n = SIZE(A % ParallelInfo % GlobalDOFs)
    ALLOCATE(A % Gorder(n), Owner(n), STAT=allocstat)
    IF (allocstat /= 0) THEN
         CALL Fatal('CPardiso_Factorize', &
                    'Memory allocation for CPardiso global numbering failed')
    END IF
    CALL ContinuousNumbering(A % ParallelInfo, A % Perm, A % Gorder, Owner, nOwn=nOwned)

    ! Compute the number of global dofs
    CALL MPI_ALLREDUCE(nOwned, A % CPardisoId % n, &
                       1, MPI_INTEGER, MPI_SUM, A % Comm, ierror)
    DEALLOCATE(Owner)

    ! Find bounds of domain
    nl = A % Gorder(1)
    nt = A % Gorder(1)
    DO i=2,n
        ! NOTE: Matrix is structurally symmetric
        rind = A % Gorder(i)
        nl = MIN(rind, nl)
        nt = MAX(rind, nt)
    END DO

    ! Allocate temp storage for global numbering
    ALLOCATE(Order(n), iperm(n), STAT=allocstat)
    IF (allocstat /= 0) THEN
        CALL Fatal('CPardiso_Factorize', &
                    'Memory allocation for CPardiso global numbering failed')
    END IF

    ! Sort global numbering to build matrix
    Order(1:n) = A % Gorder(1:n)
    DO i=1,n
        iperm(i)=i
    END DO
    CALL SortI(n, Order, iperm)

    ! Allocate storage for CPardiso matrix
    nhalo = (nt-nl+1)-n
    nz = A % Rows(A % NumberOfRows+1)-1
    IF (ABS(A % CPardisoID % mtype) == 2) THEN
        nzutd = ((nz-n)/2)+1 + n
        ALLOCATE(A % CPardisoID % ia(nt-nl+2), &
                 A % CPardisoId % ja(nzutd+nhalo), &
                 A % CPardisoId % aa(nzutd+nhalo), &
                 STAT=allocstat)
    ELSE
        ALLOCATE(A % CPardisoID % ia(nt-nl+2), &
                 A % CPardisoId % ja(nz+nhalo), &
                 A % CPardisoId % aa(nz+nhalo), &
                STAT=allocstat)
    END IF
    IF (allocstat /= 0) THEN
        CALL Fatal('CPardiso_Factorize', &
                   'Memory allocation for CPardiso matrix failed')
    END IF
    ia => A % CPardisoId % ia
    ja => A % CPardisoId % ja
    aa => A % CPardisoId % aa

    ! Build distributed CRS matrix
    ia(1) = 1
    lrow = 1      ! Next row to add
    rptr = 1      ! Pointer to next row to add, equals ia(lrow)
    lind = Order(1)-1 ! Row pointer for the first round

    ! Add rows of matrix
    DO i=1,n
      ! Add empty rows until the beginning of the row to add
      ! (first round adds nothing due to choice of lind)
      tind = Order(i)
      rsize = (tind-lind)-1

      ! Put zeroes to the diagonal
      DO j=1,rsize
        ia(lrow+j)=rptr+j
        ja(rptr+(j-1))=lind+j
        aa(rptr+(j-1))=0D0
      END DO
      ! Set up row pointers
      rptr = rptr + rsize
      lrow = lrow + rsize

      ! Add next row
      rind = iperm(i)
      lind = A % rows(rind)
      tind = A % rows(rind+1)
      IF (ABS(A % CPardisoId % mtype) == 2) THEN
        ! Add only upper triangular elements for symmetric matrices
        rsize = 0
        DO j=lind, tind-1
          IF (A % Gorder(A % Cols(j)) >= Order(i)) THEN
            ja(rptr+rsize)=A % Gorder(A % Cols(j))
            aa(rptr+rsize)=A % values(j)
            rsize = rsize + 1
          END IF
        END DO

      ELSE
        rsize = tind-lind
        DO j=lind, tind-1
          ja(rptr+(j-lind))=A % Gorder(A % Cols(j))
          aa(rptr+(j-lind))=A % values(j)
        END DO
      END IF

      ! Sort column indices
      CALL SortF(rsize, ja(rptr:rptr+rsize), aa(rptr:rptr+rsize))

      ! Set up row pointers
      rptr = rptr + rsize
      lrow = lrow + 1
      ia(lrow) = rptr

      lind = Order(i) ! Store row index for next round
    END DO

    ! Deallocate temp storage
    DEALLOCATE(Order, iperm)

    ! Set up parameters
    A % CPardisoId % msglvl    = 0 ! Do not write out = 0 / write out = 1 info
    A % CPardisoId % maxfct    = 1 ! Set up space for 1 matrix at most
    A % CPardisoId % mnum      = 1 ! Matrix to use in the solution phase (1st and only one)
    A % CPardisoId % nrhs      = 1 ! Use only one RHS
    ALLOCATE(A % CPardisoId % rhs(nt-nl+1), &
             A % CPardisoId % x(nt-nl+1), STAT=allocstat)
    IF (allocstat /= 0) THEN
        CALL Fatal('CPardiso_Factorize', &
                   'Memory allocation for CPardiso rhs and solution vector x failed')
    END IF

    ! Set up parameters explicitly
    iparm(1)=1          ! Do not use = 1 / use = 0 solver default parameters
    iparm(2)=2          ! Minimize fill-in with OpenMP nested dissection
    iparm(5)=0          ! No user input permutation
    iparm(6)=0          ! Write solution vector to x
    iparm(8)=0          ! Number of iterative refinement steps
    IF (A % CPardisoID % mtype ==11 .OR. &
        A % CPardisoID % mtype == 13) THEN
      iparm(10)=13      ! Perturbation value 10^-iparm(10) in case of small pivots
      iparm(11)=1       ! Use scalings from symmetric weighted matching
      iparm(13)=1       ! Use permutations from nonsymmetric weighted matching
    ELSE
      iparm(10)=8       ! Perturbation value 10^-iparm(10) in case of small pivots
      iparm(11)=0       ! Do not use scalings from symmetric weighted matching
      iparm(13)=0       ! Do not use permutations from symmetric weighted matching
    END IF

    iparm(21)=1         ! Do not use Bunch Kaufman pivoting
    iparm(27)=0         ! Do not check sparse matrix representation
    iparm(28)=0         ! Use double precision
    iparm(35)=0         ! Use Fortran indexing

    ! CPardiso matrix input format
    iparm(40) = 2       ! Distributed solution phase, distributed solution vector
    iparm(41) = nl      ! Beginning of solution domain
    iparm(42) = nt      ! End of solution domain

    ! Perform analysis
    phase = 11      ! Analysis
    CALL cluster_sparse_solver(A % CPardisoId % ID, &
          A % CPardisoId % maxfct, A % CPardisoId % mnum, &
          A % CPardisoId % mtype, phase, A % CPardisoId % n, &
          aa, ia, ja, idum, A % CPardisoId % nrhs, iparm, &
          A % CPardisoId % msglvl, &
          ddum, ddum, A % Comm, ierror)
    IF (ierror /= 0) THEN
        WRITE(*,'(A,I0)') 'MKL CPardiso: ERROR=', ierror
        CALL Fatal('CPardiso_SolveSystem','Error during analysis phase')
    END IF

    ! Perform factorization
    phase = 22      ! Factorization
    CALL cluster_sparse_solver(A % CPardisoId % ID, &
          A % CPardisoId % maxfct, A % CPardisoId % mnum, &
          A % CPardisoId % mtype, phase, A % CPardisoId % n, &
          aa, ia, ja, idum, A % CPardisoId % nrhs, iparm, &
          A % CPardisoId % msglvl, &
          ddum, ddum,  A % Comm, ierror)
    IF (ierror /= 0) THEN
        WRITE(*,'(A,I0)') 'MKL CPardiso: ERROR=', ierror
        CALL Fatal('CPardiso_SolveSystem','Error during factorization phase')
    END IF
  END SUBROUTINE CPardiso_Factorize


  SUBROUTINE CPardiso_Free(A)
    IMPLICIT NONE

    TYPE(Matrix_t) :: A
    INTERFACE
        SUBROUTINE cluster_sparse_solver(pt, maxfct, mnum, mtype, phase, n, &
                           values, rows, cols, perm, nrhs, iparm, &
                           msglvl, b, x, comm, ierror)
            USE Types
            REAL(KIND=dp) :: values(*), b(*), x(*)
            INTEGER(KIND=AddrInt) :: pt(*)
            INTEGER :: perm(*), nrhs, iparm(*), msglvl, ierror
            INTEGER :: maxfct, mnum, mtype, phase, n, rows(*), cols(*), comm
        END SUBROUTINE cluster_sparse_solver
    END INTERFACE

    INTEGER :: ierror, phase, idum(1)
    REAL(kind=dp) :: ddum(1)

    IF(ASSOCIATED(A % CPardisoId)) THEN
        phase     = -1           ! release internal memory
        CALL cluster_sparse_solver(A % CPardisoId % ID, &
              A % CPardisoID % maxfct, A % CPardisoID % mnum, &
              A % CPardisoID % mtype, phase, A % CPardisoID % n, &
              A % CPardisoId % aa, A % CPardisoId % ia, A % CPardisoId % ja, &
              idum, A % CPardisoID % nrhs, A % CPardisoID % IParm, &
              A % CPardisoID % msglvl, ddum, ddum, A % Comm, ierror)

        ! Deallocate global ordering
        DEALLOCATE(A % Gorder)

        ! Deallocate control structures
        DEALLOCATE(A % CPardisoId % ID)
        DEALLOCATE(A % CPardisoID % IParm)
        ! Deallocate matrix and permutation
        DEALLOCATE(A % CPardisoId % ia, A % CPardisoId % ja, &
                   A % CPardisoId % aa, A % CPardisoID % rhs, &
                   A % CPardisoID % x)
        ! Deallocate CPardiso structure
        DEALLOCATE(A % CPardisoID)
    END IF
  END SUBROUTINE CPardiso_Free
#endif


!------------------------------------------------------------------------------
  SUBROUTINE DirectSolver( A,x,b,Solver,Free_Fact )
!------------------------------------------------------------------------------

    TYPE(Solver_t) :: Solver
    REAL(KIND=dp) :: x(*),b(*)
    TYPE(Matrix_t) :: A
    LOGICAL, OPTIONAL :: Free_Fact
!------------------------------------------------------------------------------

    LOGICAL :: GotIt
    CHARACTER(:), ALLOCATABLE :: Method
!------------------------------------------------------------------------------

    IF ( PRESENT(Free_Fact) ) THEN
      IF ( Free_Fact ) THEN
        CALL BandSolver( A, x, b, Free_Fact )
        CALL ComplexBandSolver( A, x, b, Free_Fact )
#ifdef HAVE_MUMPS
        CALL FreeMumpsFactorizations(A)
        CALL MumpsLocal_SolveSystem( Solver, A, x, b, Free_Fact )
#endif
#if defined(HAVE_MKL) || defined(HAVE_PARDISO)
        CALL Pardiso_SolveSystem( Solver, A, x, b, Free_Fact )
#endif
#if defined(HAVE_MKL) && defined(HAVE_CPARDISO)
        CALL CPardiso_SolveSystem( Solver, A, x, b, Free_Fact )
#endif
#ifdef HAVE_SUPERLU
        CALL SuperLU_SolveSystem( Solver, A, x, b, Free_Fact )
#endif
#ifdef HAVE_UMFPACK
        CALL Umfpack_SolveSystem( Solver, A, x, b, Free_Fact )
#endif
#ifdef HAVE_CHOLMOD
        CALL SPQR_SolveSystem( Solver, A, x, b, Free_Fact )
        CALL Cholmod_SolveSystem( Solver, A, x, b, Free_Fact )
#endif
#ifdef HAVE_CUDSS
        CALL CUDSS_SolveSystem( Solver, A, x, b, Free_Fact )
#endif
#ifdef HAVE_FETI4I
        CALL Permon_SolveSystem( Solver, A, x, b, Free_Fact )
#endif
        RETURN
      END IF
    END IF

    Method=ListGetString(Solver % Values,'Linear System Direct Method',GotIt)
    IF ( .NOT. GotIt ) Method = 'banded'


    CALL Info('DirectSolver','Using direct method: '//Method,Level=9)

#if !defined (HAVE_UMFPACK) && defined (HAVE_MUMPS)
    IF ( Method == 'umfpack' .OR. Method == 'big umfpack' ) THEN
      CALL Warn( 'CheckLinearSolverOptions', 'UMFPACK solver not installed, using MUMPS instead!' )
      Method = 'mumpslocal'
    END IF
#endif

    ! A real matrix with (re,im) pairs, factorized as complex: only its complex-linear part is
    ! taken, which makes sense as a preconditioner (see DirectPrecCreate), not as a solver.
    IF( A % RealComplex .AND. .NOT. A % Complex ) THEN
      IF( Method == 'cmumps' .OR. Method == 'zmumps' .OR. Method == 'zmumpslocal' ) THEN
        ! Only the "direct" preconditioner may do this. As a solver the conjugate part would be
        ! dropped silently and the nonlinear iteration would converge to a wrong solution.
        IF( .NOT. ListCheckPresent( Solver % Values,'Direct Prec Alias' ) ) THEN
          CALL Fatal('DirectSolver','Method "'//TRIM(Method)//'" cannot solve a real system with '//&
              '(re,im) pairs ("Linear System Real Complex"), use e.g. "mumps" instead!')
        END IF
        CALL CheckPairPattern( A, 'DirectSolver' )
        CALL Info('DirectSolver','Factorizing the complex-linear part of a real system',Level=10)
      END IF
    END IF

    SELECT CASE(Method)
      CASE( 'banded', 'symmetric banded' )
        IF ( .NOT. A % Complex ) THEN
           CALL BandSolver( A, x, b )
        ELSE
           CALL ComplexBandSolver( A, x, b )
        END IF

      CASE( 'umfpack', 'big umfpack' )
        CALL Umfpack_SolveSystem( Solver, A, x, b )

      CASE( 'cholmod' )
        CALL Cholmod_SolveSystem( Solver, A, x, b )

      CASE( 'spqr' )
        CALL SPQR_SolveSystem( Solver, A, x, b )

      CASE( 'smumps', 'cmumps' )
        IF( A % Complex .OR. ( A % RealComplex .AND. Method == 'cmumps' ) ) THEN
          CALL CMumps_SolveSystem( Solver, A, x, b )
        ELSE
          CALL SMumps_SolveSystem( Solver, A, x, b )
        END IF

      CASE( 'mumps', 'dmumps', 'zmumps' )
        IF( A % Complex .OR. ( A % RealComplex .AND. Method == 'zmumps' ) ) THEN
          CALL ZMumps_SolveSystem( Solver, A, x, b )
        ELSE
          CALL Mumps_SolveSystem( Solver, A, x, b )
        END IF

      CASE( 'mumpslocal', 'zmumpslocal' )
        IF( A % Complex .OR. ( A % RealComplex .AND. Method == 'zmumpslocal' ) ) THEN
          CALL ZMumpsLocal_SolveSystem( Solver, A, x, b )
        ELSE
          CALL MumpsLocal_SolveSystem( Solver, A, x, b )
        END IF

      CASE( 'superlu' )
        CALL SuperLU_SolveSystem( Solver, A, x, b )

      CASE( 'permon' )
        CALL Permon_SolveSystem( Solver, A, x, b )

      CASE( 'pardiso' )
        CALL Pardiso_SolveSystem( Solver, A, x, b )

      CASE( 'cpardiso' )
        CALL CPardiso_SolveSystem( Solver, A, x, b )

      CASE( 'cudss' )
        CALL CUDSS_SolveSystem( Solver, A, x, b )

      CASE DEFAULT
        CALL Fatal( 'DirectSolver', 'Unknown direct solver method.' )
    END SELECT

    ! We should be able to trust that a direct strategy will return a converged
    ! linear system.
    IF( ASSOCIATED( Solver % Variable ) ) THEN
      Solver % Variable % LinConverged = 1
    END IF

!------------------------------------------------------------------------------
  END SUBROUTINE DirectSolver
!------------------------------------------------------------------------------

END MODULE DirectSolve

!> \} ElmerLib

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
! *  Original Date: 01 Oct 1996
! *
! *****************************************************************************/

!> \ingroup ElmerLib
!> \{

!------------------------------------------------------------------------------
!> Linear Algebra: LU-decomposition & matrix inverse & nonsymmetric full
!>  matrix eigenvalues  (don't use this for anything big, use for example
!>  LAPACK routines instead...)
!------------------------------------------------------------------------------

#include "../config.h"

MODULE LinearAlgebra

  USE Types
  USE Messages
  IMPLICIT NONE

 CONTAINS

  SUBROUTINE InvertMatrix( A,n )

    INTEGER :: n
    REAL(KIND=dp) :: A(:,:)

    REAL(KIND=dp) :: s
    INTEGER :: i,j,k
    INTEGER :: pivot(n)
    LOGICAL :: erroneous

   ! /*
   !  *  AP = LU
   !  */
   CALL LUDecomp( a,n,pivot,erroneous  )

   IF (erroneous) CALL Fatal('InvertMatrix', 'inversion needs successful LU-decomposition')

   ! /*
   !  *  INV(U)
   !  */
   DO i=N-1,1,-1
     DO j=N,i+1,-1
       s = -A(i,j)
       DO k=i+1,j-1
         s = s - A(i,k)*A(k,j)
       END DO
       A(i,j) = s
     END DO
   END DO

   ! /*
   !  * INV(L)
   !  */
   DO i=n-1,1,-1
     DO j=n,i+1,-1
       s = 0.D00
       DO k=i+1,j
         s = s - A(j,k)*A(k,i)
       END DO
       A(j,i) = A(i,i)*s
     END DO
   END DO

   ! /*
   !  * A  = INV(AP)
   !  */
   DO i=1,n
     DO j=1,n
       s = 0.0D0
       DO k=MAX(i,j),n
         IF ( k /= i ) THEN
           s = s + A(i,k)*A(k,j)
         ELSE
           s = s + A(k,j)
         END IF
       END DO
       A(i,j) = s
     END DO
   END DO

   ! /*
   !  * A = INV(A) (at last)
   !  */
   DO i=n,1,-1
     IF ( pivot(i) /= i ) THEN
       DO j = 1,n
         s = A(i,j)
         A(i,j) = A(pivot(i),j)
         A(pivot(i),j) = s
       END DO
     END IF
   END DO

 END SUBROUTINE InvertMatrix


 SUBROUTINE LUSolve( n,A,x,pivot_in )
   REAL(KIND=dp) :: A(:,:)
   REAL(KIND=dp) :: x(n)
   INTEGER :: n
   INTEGER, OPTIONAL :: pivot_in(:)

   REAL(KIND=dp) :: s
   INTEGER :: i,j
   INTEGER :: pivot(n)
   LOGICAL :: erroneous

   ! /*
   !  *  AP = LU
   !  */
   IF(PRESENT(pivot_in)) THEN
     Pivot(1:n) = Pivot_in(1:n)
   ELSE
     CALL LUDecomp( A,n,pivot,erroneous )
     IF (erroneous) CALL Fatal('LUSolve', 'LU-decomposition fails')
   END IF

   ! Forward substitute
   DO i=1,n
      s = x(i)
      DO j=1,i-1
         s = s - A(i,j) * x(j)
      END DO
      x(i) = A(i,i) * s
   END DO

   !
   ! Backward substitute (solve x from Ux = z)
   DO i=n,1,-1
      s = x(i)
      DO j=i+1,n
         s = s - A(i,j) * x(j)
      END DO
      x(i) = s
   END DO

   DO i=n,1,-1
      IF ( pivot(i) /= i ) THEN
         s = x(i)
         x(i) = x(pivot(i))
         x(pivot(i)) = s
      END IF
   END DO

  END SUBROUTINE LUSolve


!----------------------------------------------------------------------
!> LU- decomposition by gaussian elimination. Row pivoting is used.
!
!> result : AP = L'U ; L' = LD; pivot[i] is the swapped column number
!> for column i.
!
!> Result is stored in place of original matrix.
!----------------------------------------------------------------------
  SUBROUTINE LUDecomp( a,n,pivot,erroneous )

    REAL(KIND=dp), DIMENSION (:,:) :: a
    INTEGER :: n
    INTEGER, DIMENSION (:) :: pivot
    LOGICAL, OPTIONAL :: erroneous

    INTEGER :: i,j,k,l
    REAL(KIND=dp) :: swap

    IF (PRESENT(erroneous)) erroneous = .FALSE.

    DO i=1,n
      j = i
      DO k=i+1,n
        IF ( ABS(A(i,k)) > ABS(A(i,j)) ) j = k
      END DO

      IF ( ABS(A(i,j)) == 0.0d0) THEN
        CALL Error( 'LUDecomp', 'Matrix is singular.' )
        IF (PRESENT(erroneous)) erroneous = .TRUE.
        RETURN
      END IF

      pivot(i) = j

      IF ( j /= i ) THEN
        DO k=1,i
          swap = A(k,j)
          A(k,j) = A(k,i)
          A(k,i) = swap
        END DO
      END IF

      DO k=i+1,n
        A(i,k) = A(i,k) / A(i,i)
      END DO

      DO k=i+1,n
        IF ( j /= i ) THEN
          swap = A(k,i)
          A(k,i) = A(k,j)
          A(k,j) = swap
        END IF

        DO  l=i+1,n
          A(k,l) = A(k,l) - A(k,i) * A(i,l)
        END DO
      END DO
    END DO

    pivot(n) = n
    IF ( ABS(A(n,n)) == 0.0d0 ) THEN
      CALL Error( 'LUDecomp',  'Matrix is (at least almost) singular.' )
    END IF

    DO i=1,n
      IF ( ABS(A(i,i)) == 0.0d0 ) THEN
        CALL Error( 'LUSolve', 'Matrix is singular.' )
        IF (PRESENT(erroneous)) erroneous = .TRUE.
        RETURN
      END IF
      A(i,i) = 1.0_dp / A(i,i)
    END DO

  END SUBROUTINE LUDecomp



  SUBROUTINE ComplexInvertMatrix( A,n )

    COMPLEX(KIND=dp), DIMENSION(:,:) :: A
    INTEGER :: n

    COMPLEX(KIND=dp) :: s
    INTEGER :: i,j,k
    INTEGER :: pivot(n)
    LOGICAL :: erroneous

   ! /*
   !  *  AP = LU
   !  */
   CALL ComplexLUDecomp( a,n,pivot,erroneous )

   IF (erroneous) CALL Fatal('ComplexInvertMatrix', 'inversion needs successful LU-decomposition')

   DO i=1,n
     IF ( ABS(A(i,i))==0.0d0 ) THEN
       CALL Error( 'ComplexInvertMatrix', 'Matrix is singular.' )
       RETURN
     END IF
     A(i,i) = 1.0D0/A(i,i)
   END DO

   ! /*
   !  *  INV(U)
   !  */
   DO i=N-1,1,-1
     DO j=N,i+1,-1
       s = -A(i,j)
       DO k=i+1,j-1
         s = s - A(i,k)*A(k,j)
       END DO
       A(i,j) = s
     END DO
   END DO

   ! /*
   !  * INV(L)
   !  */
   DO i=n-1,1,-1
     DO j=n,i+1,-1
       s = 0.D00
       DO k=i+1,j
         s = s - A(j,k)*A(k,i)
       END DO
       A(j,i) = A(i,i)*s
     END DO
   END DO

   ! /*
   !  * A  = INV(AP)
   !  */
   DO i=1,n
     DO j=1,n
       s = 0.0D0
       DO k=MAX(i,j),n
         IF ( k /= i ) THEN
           s = s + A(i,k)*A(k,j)
         ELSE
           s = s + A(k,j)
         END IF
       END DO
       A(i,j) = s
     END DO
   END DO

   ! /*
   !  * A = INV(A) (at last)
   !  */
   DO i=n,1,-1
     IF ( pivot(i) /= i ) THEN
       DO j = 1,n
         s = A(i,j)
         A(i,j) = A(pivot(i),j)
         A(pivot(i),j) = s
       END DO
     END IF
   END DO

 END SUBROUTINE ComplexInvertMatrix

!-------------------------------------------------------------------------
!> LU- decomposition by gaussian elimination for complex valued linear system.
!> Row pivoting is used.
!
!> result : AP = L'U ; L' = LD; pivot[i] is the swapped column number
!> for column i.
!
!> Result is stored in place of original matrix.
!-------------------------------------------------------------------------

  SUBROUTINE ComplexLUDecomp( a,n,pivot,erroneous )

    COMPLEX(KIND=dp), DIMENSION (:,:) :: a
    INTEGER :: n
    INTEGER, DIMENSION (:) :: pivot
    LOGICAL, OPTIONAL :: erroneous

    INTEGER :: i,j,k,l
    COMPLEX(KIND=dp) :: swap

    IF (PRESENT(erroneous)) erroneous = .FALSE.

    DO i=1,n
      j = i
      DO k=i+1,n
        IF ( ABS(A(i,k)) > ABS(A(i,j)) ) j = k
      END DO

      IF ( ABS(A(i,j))==0.0d0 ) THEN
        CALL Error( 'ComplexLUDecomp', 'Matrix is singular.' )
        IF (PRESENT(erroneous)) erroneous = .TRUE.
        RETURN
      END IF

      pivot(i) = j

      IF ( j /= i ) THEN
        DO k=1,i
          swap = A(k,j)
          A(k,j) = A(k,i)
          A(k,i) = swap
        END DO
      END IF

      DO k=i+1,n
        A(i,k) = A(i,k) / A(i,i)
      END DO

      DO k=i+1,n
        IF ( j /= i ) THEN
          swap = A(k,i)
          A(k,i) = A(k,j)
          A(k,j) = swap
        END IF

        DO  l=i+1,n
          A(k,l) = A(k,l) - A(k,i) * A(i,l)
        END DO
      END DO
    END DO

    pivot(n) = n
    IF ( ABS(A(n,n))==0.0d0 ) THEN
      CALL Error( 'ComplexLUDecomp', 'Matrix is (at least almost) singular.' )
    END IF
  END SUBROUTINE ComplexLUDecomp


!----------------------------------------------------------------------
!> Cholesky decomposition of a real symmetric positive definite matrix.
!> No pivoting is needed (or possible) since positive definiteness
!> guarantees the pivots stay away from zero.
!
!> Result : A = L L^T ; only the lower triangle of A is referenced and
!> is overwritten by L. The upper triangle is left untouched.
!----------------------------------------------------------------------
  SUBROUTINE CholeskyDecomp( A,n,erroneous )

    REAL(KIND=dp), DIMENSION(:,:) :: A
    INTEGER :: n
    LOGICAL, OPTIONAL :: erroneous

    INTEGER :: i,j
    REAL(KIND=dp) :: s

    IF (PRESENT(erroneous)) erroneous = .FALSE.

    DO j=1,n
      s = A(j,j) - SUM( A(j,1:j-1)**2 )
      IF ( s <= 0.0d0 ) THEN
        CALL Error( 'CholeskyDecomp', 'Matrix is not positive definite.' )
        IF (PRESENT(erroneous)) erroneous = .TRUE.
        RETURN
      END IF
      A(j,j) = SQRT(s)

      DO i=j+1,n
        A(i,j) = ( A(i,j) - SUM( A(i,1:j-1)*A(j,1:j-1) ) ) / A(j,j)
      END DO
    END DO

  END SUBROUTINE CholeskyDecomp


!----------------------------------------------------------------------
!> Solves A x = b given the Cholesky factor L (in the lower triangle of
!> A, as produced by CholeskyDecomp) via forward/backward substitution.
!> Set Factorized=.TRUE. to skip the decomposition when A already holds
!> L from a previous call (e.g. to re-solve for several right sides).
!----------------------------------------------------------------------
  SUBROUTINE CholeskySolve( n,A,x,Factorized )
    REAL(KIND=dp) :: A(:,:)
    REAL(KIND=dp) :: x(n)
    INTEGER :: n
    LOGICAL, OPTIONAL :: Factorized

    REAL(KIND=dp) :: s
    INTEGER :: i,j
    LOGICAL :: erroneous

    IF ( .NOT. ( PRESENT(Factorized) .AND. Factorized ) ) THEN
      CALL CholeskyDecomp( A,n,erroneous )
      IF (erroneous) CALL Fatal('CholeskySolve', 'Cholesky decomposition fails')
    END IF

    ! Forward substitute: solve L y = b
    DO i=1,n
      s = x(i)
      DO j=1,i-1
        s = s - A(i,j) * x(j)
      END DO
      x(i) = s / A(i,i)
    END DO

    ! Backward substitute: solve L^T z = y
    DO i=n,1,-1
      s = x(i)
      DO j=i+1,n
        s = s - A(j,i) * x(j)
      END DO
      x(i) = s / A(i,i)
    END DO

  END SUBROUTINE CholeskySolve


!----------------------------------------------------------------------
!> Inverts a real symmetric positive definite matrix via its Cholesky
!> factor: A = L L^T  =>  INV(A) = INV(L)^T INV(L). Result is symmetric
!> and stored fully (both triangles).
!----------------------------------------------------------------------
  SUBROUTINE CholeskyInvertMatrix( A,n )

    REAL(KIND=dp), DIMENSION(:,:) :: A
    INTEGER :: n

    REAL(KIND=dp) :: Linv(n,n), s
    INTEGER :: i,j
    LOGICAL :: erroneous

    CALL CholeskyDecomp( A,n,erroneous )
    IF (erroneous) CALL Fatal('CholeskyInvertMatrix', 'inversion needs a positive definite matrix')

    ! INV(L), lower triangular, computed column-by-column via forward
    ! substitution against unit vectors (L is left untouched in A).
    Linv = 0.0d0
    DO j=1,n
      Linv(j,j) = 1.0d0 / A(j,j)
      DO i=j+1,n
        s = SUM( A(i,j:i-1)*Linv(j:i-1,j) )
        Linv(i,j) = -s / A(i,i)
      END DO
    END DO

    ! A = INV(L)^T INV(L)
    DO i=1,n
      DO j=i,n
        s = SUM( Linv(MAX(i,j):n,i)*Linv(MAX(i,j):n,j) )
        A(i,j) = s
        A(j,i) = s
      END DO
    END DO

  END SUBROUTINE CholeskyInvertMatrix


!----------------------------------------------------------------------
!> Cholesky decomposition of a complex SYMMETRIC (not Hermitian) matrix,
!> i.e. A = A^T as produced by Elmer's own complex FE assembly (no
!> conjugation of test functions). No pivoting; can fail if a diagonal
!> pivot lands at exactly zero, same caveat as ComplexLUDecomp.
!
!> Result : A = L L^T ; only the lower triangle of A is referenced and
!> is overwritten by L. The upper triangle is left untouched.
!----------------------------------------------------------------------
  SUBROUTINE ComplexCholeskyDecomp( A,n,erroneous )

    COMPLEX(KIND=dp), DIMENSION(:,:) :: A
    INTEGER :: n
    LOGICAL, OPTIONAL :: erroneous

    INTEGER :: i,j
    COMPLEX(KIND=dp) :: s

    IF (PRESENT(erroneous)) erroneous = .FALSE.

    DO j=1,n
      s = A(j,j) - SUM( A(j,1:j-1)**2 )
      IF ( ABS(s) == 0.0d0 ) THEN
        CALL Error( 'ComplexCholeskyDecomp', 'Matrix is singular.' )
        IF (PRESENT(erroneous)) erroneous = .TRUE.
        RETURN
      END IF
      A(j,j) = SQRT(s)   ! principal branch; sign choice is immaterial

      DO i=j+1,n
        A(i,j) = ( A(i,j) - SUM( A(i,1:j-1)*A(j,1:j-1) ) ) / A(j,j)
      END DO
    END DO

  END SUBROUTINE ComplexCholeskyDecomp


!----------------------------------------------------------------------
!> Solves A x = b given the complex-symmetric Cholesky factor L (in the
!> lower triangle of A, as produced by ComplexCholeskyDecomp). No
!> conjugation, consistent with ComplexCholeskyDecomp's A = L L^T.
!> Set Factorized=.TRUE. to skip the decomposition when A already holds
!> L from a previous call.
!----------------------------------------------------------------------
  SUBROUTINE ComplexCholeskySolve( n,A,x,Factorized )
    COMPLEX(KIND=dp) :: A(:,:)
    COMPLEX(KIND=dp) :: x(n)
    INTEGER :: n
    LOGICAL, OPTIONAL :: Factorized

    COMPLEX(KIND=dp) :: s
    INTEGER :: i,j
    LOGICAL :: erroneous

    IF ( .NOT. ( PRESENT(Factorized) .AND. Factorized ) ) THEN
      CALL ComplexCholeskyDecomp( A,n,erroneous )
      IF (erroneous) CALL Fatal('ComplexCholeskySolve', 'Cholesky decomposition fails')
    END IF

    ! Forward substitute: solve L y = b
    DO i=1,n
      s = x(i)
      DO j=1,i-1
        s = s - A(i,j) * x(j)
      END DO
      x(i) = s / A(i,i)
    END DO

    ! Backward substitute: solve L^T z = y (no conjugation)
    DO i=n,1,-1
      s = x(i)
      DO j=i+1,n
        s = s - A(j,i) * x(j)
      END DO
      x(i) = s / A(i,i)
    END DO

  END SUBROUTINE ComplexCholeskySolve


!----------------------------------------------------------------------
!> Inverts a complex SYMMETRIC (not Hermitian) matrix via its complex
!> Cholesky factor: A = L L^T  =>  INV(A) = INV(L)^T INV(L) (no
!> conjugation). Result is symmetric and stored fully (both triangles).
!----------------------------------------------------------------------
  SUBROUTINE ComplexCholeskyInvertMatrix( A,n )

    COMPLEX(KIND=dp), DIMENSION(:,:) :: A
    INTEGER :: n

    COMPLEX(KIND=dp) :: Linv(n,n), s
    INTEGER :: i,j
    LOGICAL :: erroneous

    CALL ComplexCholeskyDecomp( A,n,erroneous )
    IF (erroneous) CALL Fatal('ComplexCholeskyInvertMatrix', 'inversion needs successful Cholesky decomposition')

    ! INV(L), lower triangular, computed column-by-column via forward
    ! substitution against unit vectors (L is left untouched in A).
    Linv = 0.0d0
    DO j=1,n
      Linv(j,j) = 1.0d0 / A(j,j)
      DO i=j+1,n
        s = SUM( A(i,j:i-1)*Linv(j:i-1,j) )
        Linv(i,j) = -s / A(i,i)
      END DO
    END DO

    ! A = INV(L)^T INV(L)  (no conjugation)
    DO i=1,n
      DO j=i,n
        s = SUM( Linv(MAX(i,j):n,i)*Linv(MAX(i,j):n,j) )
        A(i,j) = s
        A(j,i) = s
      END DO
    END DO

  END SUBROUTINE ComplexCholeskyInvertMatrix


!------------------------------------------------------------------------------
!> Solves a 2 x 2 linear system.
!------------------------------------------------------------------------------
   SUBROUTINE SolveLinSys2x2( A, x, b )
!------------------------------------------------------------------------------
     REAL(KIND=dp), INTENT(out) :: x(:)
     REAL(KIND=dp), INTENT(in)  :: A(:,:),b(:)
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: detA
!------------------------------------------------------------------------------
     detA = A(1,1) * A(2,2) - A(1,2) * A(2,1)

     IF ( detA == 0.0d0 ) THEN
       WRITE( Message, * ) 'Singular matrix, sorry!'
       CALL Error( 'SolveLinSys2x2', Message )
       RETURN
     END IF

     detA = 1.0d0 / detA
     x(1) = detA * (A(2,2) * b(1) - A(1,2) * b(2))
     x(2) = detA * (A(1,1) * b(2) - A(2,1) * b(1))
!------------------------------------------------------------------------------
   END SUBROUTINE SolveLinSys2x2
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solves a 3 x 3 linear system.
!------------------------------------------------------------------------------
   SUBROUTINE SolveLinSys3x3( A, x, b )
!------------------------------------------------------------------------------
     REAL(KIND=dp), INTENT(out) :: x(:)
     REAL(KIND=dp), INTENT(in)  :: A(:,:),b(:)
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: C(2,2),y(2),g(2),s,t,q
!------------------------------------------------------------------------------

     IF ( ABS(A(1,1))>ABS(A(1,2)) .AND. ABS(A(1,1))>ABS(A(1,3)) ) THEN
       q = 1.0d0 / A(1,1)
       s = q * A(2,1)
       t = q * A(3,1)
       C(1,1) = A(2,2) - s * A(1,2)
       C(1,2) = A(2,3) - s * A(1,3)
       C(2,1) = A(3,2) - t * A(1,2)
       C(2,2) = A(3,3) - t * A(1,3)

       g(1) = b(2) - s * b(1)
       g(2) = b(3) - t * b(1)
       CALL SolveLinSys2x2( C,y,g )

       x(2) = y(1)
       x(3) = y(2)
       x(1) = q * ( b(1) - A(1,2) * x(2) - A(1,3) * x(3) )
     ELSE IF ( ABS(A(1,2)) > ABS(A(1,3)) ) THEN
       q = 1.0d0 / A(1,2)
       s = q * A(2,2)
       t = q * A(3,2)
       C(1,1) = A(2,1) - s * A(1,1)
       C(1,2) = A(2,3) - s * A(1,3)
       C(2,1) = A(3,1) - t * A(1,1)
       C(2,2) = A(3,3) - t * A(1,3)

       g(1) = b(2) - s * b(1)
       g(2) = b(3) - t * b(1)
       CALL SolveLinSys2x2( C,y,g )

       x(1) = y(1)
       x(3) = y(2)
       x(2) = q * ( b(1) - A(1,1) * x(1) - A(1,3) * x(3) )
     ELSE
       q = 1.0d0 / A(1,3)
       s = q * A(2,3)
       t = q * A(3,3)
       C(1,1) = A(2,1) - s * A(1,1)
       C(1,2) = A(2,2) - s * A(1,2)
       C(2,1) = A(3,1) - t * A(1,1)
       C(2,2) = A(3,2) - t * A(1,2)

       g(1) = b(2) - s * b(1)
       g(2) = b(3) - t * b(1)
       CALL SolveLinSys2x2( C,y,g )

       x(1) = y(1)
       x(2) = y(2)
       x(3) = q * ( b(1) - A(1,1) * x(1) - A(1,2) * x(2) )
     END IF
!------------------------------------------------------------------------------
   END SUBROUTINE SolveLinSys3x3
!------------------------------------------------------------------------------


!> Solves a small dense linear system, dispatching to Lapack only once the
!> system is large enough for its blocked routines to pay off.
!------------------------------------------------------------------------------
  SUBROUTINE SolveLinSys( A, x, n )
!------------------------------------------------------------------------------
     INTEGER :: n
     REAL(KIND=dp) :: A(n,n), x(n), b(n)

     INTEGER :: pivot(n)
     LOGICAL :: erroneous

     INTERFACE
       SUBROUTINE SolveLapack( N,A,x )
         USE Types, ONLY : dp
         INTEGER  N
         REAL(KIND=dp)  A(n*n),x(n)
       END SUBROUTINE
     END INTERFACE

     ! Threshold measured against LAPACK's DGETRF+DGETRS (OpenBLAS-backed):
     ! plain LUDecomp+LUSolve wins below n~25, loses beyond it.
     INTEGER, PARAMETER :: LapackThreshold = 25

!------------------------------------------------------------------------------
     SELECT CASE(n)
     CASE(1)
       x(1) = x(1) / A(1,1)
     CASE(2)
       b = x
       CALL SolveLinSys2x2(A,x,b)
     CASE(3)
       b = x
       CALL SolveLinSys3x3(A,x,b)
     CASE(4:LapackThreshold)
       CALL LUDecomp(A,n,pivot,erroneous)
       IF (erroneous) CALL Fatal('SolveLinSys', 'LU-decomposition fails')
       CALL LUSolve(n,A,x,pivot)
     CASE DEFAULT
       CALL SolveLapack(n,A,x)
     END SELECT
!------------------------------------------------------------------------------
  END SUBROUTINE SolveLinSys
!------------------------------------------------------------------------------


!> Solves a small dense SYMMETRIC POSITIVE DEFINITE linear system,
!> dispatching to Lapack's Cholesky only once the system is large enough
!> for its blocked routines to pay off. A holds only the lower triangle
!> on entry (as CholeskyDecomp expects); the upper triangle is ignored.
!------------------------------------------------------------------------------
  SUBROUTINE SymmetricSolveLinSys( A, x, n )
!------------------------------------------------------------------------------
     INTEGER :: n
     REAL(KIND=dp) :: A(n,n), x(n), b(n)

     LOGICAL :: erroneous

     INTERFACE
       SUBROUTINE SolveLapackSym( N,A,x )
         USE Types, ONLY : dp
         INTEGER  N
         REAL(KIND=dp)  A(n*n),x(n)
       END SUBROUTINE
     END INTERFACE

     ! Threshold measured against LAPACK's DPOTRF+DPOTRS (OpenBLAS-backed):
     ! plain CholeskyDecomp+CholeskySolve wins below n~20, loses beyond it.
     INTEGER, PARAMETER :: LapackThreshold = 20

!------------------------------------------------------------------------------
     SELECT CASE(n)
     CASE(1)
       x(1) = x(1) / A(1,1)
     CASE(2)
       b = x
       CALL SolveLinSys2x2(A,x,b)
     CASE(3)
       b = x
       CALL SolveLinSys3x3(A,x,b)
     CASE(4:LapackThreshold)
       CALL CholeskyDecomp(A,n,erroneous)
       IF (erroneous) CALL Fatal('SymmetricSolveLinSys', 'matrix is not positive definite')
       CALL CholeskySolve(n,A,x,Factorized=.TRUE.)
     CASE DEFAULT
       CALL SolveLapackSym(n,A,x)
     END SELECT
!------------------------------------------------------------------------------
  END SUBROUTINE SymmetricSolveLinSys
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE InvertMatrix3x3( G,GI,detG )
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: G(3,3),GI(3,3)
    REAL(KIND=dp) :: detG, s
!------------------------------------------------------------------------------
    s = 1.0 / DetG

    GI(1,1) =  s * (G(2,2)*G(3,3) - G(3,2)*G(2,3));
    GI(2,1) = -s * (G(2,1)*G(3,3) - G(3,1)*G(2,3));
    GI(3,1) =  s * (G(2,1)*G(3,2) - G(3,1)*G(2,2));

    GI(1,2) = -s * (G(1,2)*G(3,3) - G(3,2)*G(1,3));
    GI(2,2) =  s * (G(1,1)*G(3,3) - G(3,1)*G(1,3));
    GI(3,2) = -s * (G(1,1)*G(3,2) - G(3,1)*G(1,2));

    GI(1,3) =  s * (G(1,2)*G(2,3) - G(2,2)*G(1,3));
    GI(2,3) = -s * (G(1,1)*G(2,3) - G(2,1)*G(1,3));
    GI(3,3) =  s * (G(1,1)*G(2,2) - G(2,1)*G(1,2));
!------------------------------------------------------------------------------
  END SUBROUTINE InvertMatrix3x3
!------------------------------------------------------------------------------

#ifdef HAVE_QP
!------------------------------------------------------------------------------
! Quadratic precision version of the previous routine!
!------------------------------------------------------------------------------
  SUBROUTINE InvertMatrix3x3QP( G,GI,detG )
!------------------------------------------------------------------------------
    INTEGER, PARAMETER :: qp = SELECTED_REAL_KIND(24)
    REAL(KIND=qp) :: G(3,3),GI(3,3)
    REAL(KIND=qp) :: detG, s
!------------------------------------------------------------------------------
    s = 1.0 / DetG

    GI(1,1) =  s * (G(2,2)*G(3,3) - G(3,2)*G(2,3));
    GI(2,1) = -s * (G(2,1)*G(3,3) - G(3,1)*G(2,3));
    GI(3,1) =  s * (G(2,1)*G(3,2) - G(3,1)*G(2,2));

    GI(1,2) = -s * (G(1,2)*G(3,3) - G(3,2)*G(1,3));
    GI(2,2) =  s * (G(1,1)*G(3,3) - G(3,1)*G(1,3));
    GI(3,2) = -s * (G(1,1)*G(3,2) - G(3,1)*G(1,2));

    GI(1,3) =  s * (G(1,2)*G(2,3) - G(2,2)*G(1,3));
    GI(2,3) = -s * (G(1,1)*G(2,3) - G(2,1)*G(1,3));
    GI(3,3) =  s * (G(1,1)*G(2,2) - G(2,1)*G(1,2));
!------------------------------------------------------------------------------
  END SUBROUTINE InvertMatrix3x3QP
!------------------------------------------------------------------------------
#endif

!------------------------------------------------------------------------------
!> Compute the value of 3x3 determinant
!------------------------------------------------------------------------------
  FUNCTION Det3x3( A ) RESULT ( val )
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: A(3,3)
    REAL(KIND=dp) :: val

    val = A(1,1) * ( A(2,2) * A(3,3) - A(2,3) * A(3,2) ) &
        - A(1,2) * ( A(2,1) * A(3,3) - A(2,3) * A(3,1) ) &
        + A(1,3) * ( A(2,1) * A(3,2) - A(2,2) * A(3,1) )
!------------------------------------------------------------------------------
  END FUNCTION Det3x3
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> G(p,j) = sum_i dB(p,i) C(i,j) for p=1..n, i.e. the gradients of n basis
!> functions contracted with a dim x dim tensor.
!------------------------------------------------------------------------------
  SUBROUTINE GradDotTensor( n, dim, dB, C, G )
!------------------------------------------------------------------------------
    INTEGER :: n, dim
    REAL(KIND=dp), CONTIGUOUS :: dB(:,:), C(:,:), G(:,:)
    INTEGER :: p, i, j
!------------------------------------------------------------------------------
    ! Written out for dim 2 and 3 because a run-time trip count keeps the
    ! compiler from vectorising over p.
    SELECT CASE( dim )
    CASE( 3 )
      DO p=1,n
        G(p,1) = C(1,1)*dB(p,1) + C(2,1)*dB(p,2) + C(3,1)*dB(p,3)
        G(p,2) = C(1,2)*dB(p,1) + C(2,2)*dB(p,2) + C(3,2)*dB(p,3)
        G(p,3) = C(1,3)*dB(p,1) + C(2,3)*dB(p,2) + C(3,3)*dB(p,3)
      END DO
    CASE( 2 )
      DO p=1,n
        G(p,1) = C(1,1)*dB(p,1) + C(2,1)*dB(p,2)
        G(p,2) = C(1,2)*dB(p,1) + C(2,2)*dB(p,2)
      END DO
    CASE DEFAULT
      DO j=1,dim
        DO p=1,n
          G(p,j) = 0.0_dp
          DO i=1,dim
            G(p,j) = G(p,j) + C(i,j)*dB(p,i)
          END DO
        END DO
      END DO
    END SELECT
!------------------------------------------------------------------------------
  END SUBROUTINE GradDotTensor
!------------------------------------------------------------------------------

  ! --------------------------------------------------
  !> Solve eigenvalues of a nonsymmetric matrix A(n,n)
  !> The matrix is modified in the process.
  ! --------------------------------------------------
  SUBROUTINE EigenValues( A, n, Vals )
    IMPLICIT NONE
    REAL(KIND=dp) :: A(:,:)
    INTEGER :: n
    COMPLEX(KIND=dp) :: Vals(:)

    INTEGER :: iter, i, j, k
    REAL(KIND=dp) :: b, s, t

    IF (n==1 ) THEN
      Vals(1) = A(1,1)
      RETURN
    END IF

    CALL Hesse(A, n)

    DO iter=1,1000
      DO i=1,n-1
        s = AEPS * ( ABS(A(i,i))+ABS(A(i+1,i+1)) )
        IF ( ABS(A(i+1,i)) < s ) A(i+1,i) = 0.0
      END DO

      i = 1
      DO WHILE( .TRUE. )
        DO j=i,n-1
          IF (A(j+1,j) /= 0 ) EXIT
        END DO

        DO k=j,n-1
          IF (A(k+1,k) == 0 ) EXIT
        END DO
        i = k;
        IF ( i >= n .OR. k-j+1 >= 3 ) EXIT
      END DO

      IF (k-j+1 < 3) EXIT
      CALL Francis(A(j:,j:), k-j+1);
    END DO

    j = 0
    i = 1
    DO WHILE( i<n )
      IF (A(i+1,i) == 0) THEN
        j = j + 1
        Vals(j) = A(i,i)
      ELSE
        b = ( A(i,i)+A(i+1,i+1) ); s=b*b
        t = A(i,i)*A(i+1,i+1) - A(i,i+1)*A(i+1,i)
        s = s - 4*t
        IF  (s >= 0) THEN
          s = SQRT(s)
          j = j + 1
          IF ( b>0 ) THEN
            Vals(j) = (b+s)/2
          ELSE
            Vals(j) = 2*t/(b-s)
          END IF
          j = j + 1
          IF ( b > 0 ) THEN
            Vals(j) = 2*t/(b+s)
          ELSE
            Vals(j) = (b-s)/2
          END IF
        ELSE
          j = j + 1
          Vals(j)  = CMPLX(b, SQRT(-s),KIND=dp)/2
          j = j + 1
          Vals(j)  = CMPLX(b,-SQRT(-s),KIND=dp)/2
        END IF
        i = i + 1
      END IF
      i = i + 1
    END DO

    IF (A(n, n-1) == 0) THEN
      j = j + 1
      Vals(j) = A(n,n)
    END IF

CONTAINS

    SUBROUTINE vbcalc( x,v,b,beg,end )
      IMPLICIT NONE
      REAL(KIND=dp) ::  x(:),v(:),b
      INTEGER ::  beg, end

      REAL(KIND=dp) :: alpha,m
      INTEGER :: i

      m = MAXVAL( ABS(x(beg:end)) )

      IF ( m == 0 ) THEN
        v(beg:end) = 0
      ELSE
        alpha = 0
        m = 1 / m
        DO i=beg,end
          v(i) = m*x(i)
          alpha = alpha+v(i)*v(i)
        END DO
        alpha = SQRT(alpha)
        b = 1/(alpha*(alpha+ABS(v(beg))))
        IF ( v(beg) < 0 ) THEN
          v(beg) = v(beg) - alpha
        ELSE
          v(beg) = v(beg) + alpha
        END IF
      END IF
    END SUBROUTINE vbcalc


    SUBROUTINE Hesse(H, dim)
      IMPLICIT NONE
      INTEGER ::  dim
      REAL(KIND=dp) :: H(:,:)

      REAL(KIND=dp) :: b, s
      INTEGER ::  i, j, k;
      REAL(KIND=dp), ALLOCATABLE ::  v(:), x(:)

      ALLOCATE( x(dim), v(dim) )

      DO i=1,dim-1
        DO j=i+1,dim
          x(j) = H(j,i)
        END DO

        CALL vbcalc(x, v, b, i+1, dim )

        IF (v(i+1) == 0) EXIT

        DO j=i+2, dim
          x(j) = v(j)/v(i+1)
          v(j) = b*v(i+1)*v(j)
        END DO
        v(i+1) = b*v(i+1)*v(i+1)

        DO j=1,dim
          s = 0.0
          DO k=i+1,dim
            s = s + H(j,k)*v(k)
          END DO
          H(j,i+1) = H(j,i+1) - s
          DO k=i+2,dim
            H(j,k) = H(j,k) - s*x(k)
          END DO
        END DO

        DO j=1,dim
          s = H(i+1,j)
          DO k=i+2,dim
            s = s + H(k,j)*x(k)
          END DO
          DO k=i+1,dim
            H(k,j) = H(k,j) - s*v(k)
          END DO
        END DO
        H(i+2:dim,i) = 0
      END DO

      DEALLOCATE( x, v )
    END SUBROUTINE Hesse


    SUBROUTINE Francis( H, dim )
      IMPLICIT NONE
      INTEGER :: dim
      REAL(KIND=dp) :: H(:,:)

      INTEGER ::  i, i1, j, k, m, n, end
      REAL(KIND=dp) :: x(3), v(3), b, s, t, v0i

      n = dim; m = n-1

      t = H(m,m)*H(n,n) - H(m,n)*H(n,m)
      s = H(m,m)+H(n,n)

      x(1) = H(1,1)*H(1,1)+H(1,2)*H(2,1)-s*H(1,1)+t
      x(2) = H(2,1)*(H(1,1)+H(2,2)-s)
      x(3) = H(2,1)*H(3,2);

      CALL vbcalc(x, v, b, 1, 3)

      IF (v(1) == 0) RETURN

      ! DO i=2,3
      !   x(i) = v(i)/v(1);
      !   v(i) = b * v(1) * v(i);
      ! END DO
      x(2) = v(2)/v(1)
      v(2) = b*v(1)*v(2)
      x(3) = v(3)/v(1)
      v(3) = b*v(1)*v(3)
      x(1) = 1; v(1) = b*v(1)*v(1)

      DO i=1,dim
        ! DO j=1,3
        !   s = s + H(i,j) * v(j)
        ! END DO
        s = H(i,1)*v(1) + H(i,2)*v(2) + H(i,3)*v(3)

        ! DO j=1,3
        !   H(i,j) = H(i,j) - s * x(j)
        ! END DO
        H(i,1) = H(i,1) - s
        H(i,2) = H(i,2) - s*x(2)
        H(i,3) = H(i,3) - s*x(3)
      END DO

      DO i=1,dim
        ! s = 0.0d0
        ! DO j=1,3
        !   s = s + H(j,i) * x(j)
        ! END DO
        s = h(1,i) + H(2,i)*x(2) + H(3,i)*x(3)

        ! DO j=1,3
        !   H(j,i) = H(j,i) - s * v(j)
        ! END DO
        H(1,i) = H(1,i) - s*v(1)
        H(2,i) = H(2,i) - s*v(2)
        H(3,i) = H(3,i) - s*v(3)
      END DO

      DO i=1,dim-1
        end = MIN(2, dim-i-1)
        DO j=1,end+1
          x(j) = H(i+j,i)
        END DO

        CALL vbcalc(x, v, b, 1, end+1)

        IF (v(1) == 0) EXIT

        DO j=2,end+1
          x(j) = v(j)/v(1);
          v(j) = b*v(1)*v(j)
        END DO
        x(1) = 1; v(1) = b*v(1)*v(1)

        DO j=1,dim
          s = 0.0
          DO k=1,end+1
            s = s + H(j,i+k)*v(k)
          END DO
          DO k=1,end+1
            H(j,i+k) = H(j,i+k) - s*x(k)
          END DO
        END DO

        DO j=1,dim
          s = H(i+1,j)
          DO k=2,end+1
            s = s + H(i+k,j)*x(k)
          END DO
          DO k=1,end+1
            H(i+k,j) = H(i+k,j) - s*v(k)
          END DO
        END DO
        H(i+2:dim,i) = 0
      END DO
    END SUBROUTINE Francis
  END SUBROUTINE EigenValues

END MODULE LinearAlgebra

!> \} ElmerLib

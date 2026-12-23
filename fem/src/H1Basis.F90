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
! *  Authors: Mikko Byckling, Juha Ruokolainen
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 31 May 2017
! *
! *****************************************************************************/

!> \ingroup ElmerLib
!> \{

!-----------------------------------------------------------------------------
!>  Module defining vectorized p element basis functions and mappings.
!-----------------------------------------------------------------------------

#include "../config.h"

MODULE H1Basis
  USE Messages
  USE Types, ONLY : dp, VECTOR_BLOCK_LENGTH

  ! Module contains vectorized version of FE basis
  ! functions for selected elements

  INTEGER, PARAMETER :: H1Basis_MaxPElementEdgeNodes=2, &
          H1Basis_MaxPElementEdges = 12, &
          H1Basis_MaxPElementFaceNodes = 4, &
          H1Basis_MaxPElementFaces = 6

  ! Maximum polynomial degree
  INTEGER, PARAMETER :: H1Basis_MaxP = 20
CONTAINS

  SUBROUTINE H1Basis_GetEdgeDirection(ecode, nedges, globalind, direction)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ecode, nedges
    INTEGER, INTENT(IN) :: globalind(:)
    INTEGER, DIMENSION(H1Basis_MaxPElementEdgeNodes, &
                       H1Basis_MaxPElementEdges), INTENT(INOUT) :: direction
    INTEGER :: i, tmp

    CALL H1Basis_GetEdgeMap(ecode, direction)

!DIR$ LOOP COUNT MAX=12
    DO i=1,nedges
      ! Swap local indices if needed to set the global direction (increasing)
      IF (globalind(direction(2,i))<globalind(direction(1,i))) THEN
        tmp = direction(1,i)
        direction(1,i)=direction(2,i)
        direction(2,i)=tmp
      END IF
    END DO
  END SUBROUTINE H1Basis_GetEdgeDirection

  SUBROUTINE H1Basis_GetTetraEdgeDirection(ttype, direction)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ttype
    INTEGER, DIMENSION(H1Basis_MaxPElementEdgeNodes, &
                       H1Basis_MaxPElementEdges), TARGET, INTENT(INOUT) :: direction
    ! Local variables
    INTEGER, DIMENSION(:), POINTER CONTIG :: flatdir

    ! Remap array bounds
    flatdir(1:H1Basis_MaxPElementEdgeNodes*H1Basis_MaxPElementEdges) => direction
    SELECT CASE (ttype)
    CASE (1)
      flatdir(1:12) = [ 1,2, &
                        2,3, &
                        1,3, &
                        1,4, &
                        2,4, &
                        3,4 ]
    CASE (2)
      flatdir(1:12) = [ 1,2, &
                        3,2, &
                        1,3, &
                        1,4, &
                        2,4, &
                        3,4 ]
    CASE DEFAULT
      CALL Fatal('H1Basis_GetTetraEdgeDirection','Unknown tetra type')
    END SELECT
  END SUBROUTINE H1Basis_GetTetraEdgeDirection

  SUBROUTINE H1Basis_GetFaceDirection(ecode, nfaces, globalind, direction)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ecode, nfaces
    INTEGER, INTENT(IN) :: globalind(:)
    INTEGER, DIMENSION(H1Basis_MaxPElementFaceNodes, &
                       H1Basis_MaxPElementFaces), INTENT(INOUT) :: direction
    INTEGER :: face, tmp, tmp1, tmp2, i, minI

    CALL H1Basis_GetFaceMap(ecode, direction)

!DIR$ LOOP COUNT MAX=6
    DO face=1,nfaces
      IF (direction(H1Basis_MaxPElementFaceNodes, face) == 0) THEN
        ! Triangle face (last local index 0)

        ! Global face direction is consistent when the local indices are chosen such
        ! that the global index is sorted

        ! Sort globalind(direction(:,face))
        ! (1,2) -> (1,2) or (2,1)
        IF (globalind(direction(1,face))>globalind(direction(2,face))) THEN
          tmp = direction(1,face)
          direction(1,face)=direction(2,face)
          direction(2,face)=tmp
        END IF
        ! (1,3) -> (1,3) or (3,1)
        IF (globalind(direction(1,face))>globalind(direction(3,face))) THEN
          tmp = direction(1,face)
          direction(1,face)=direction(3,face)
          direction(3,face)=tmp
        END IF
        ! (2,3) -> (2,3) or (3,2)
        IF (globalind(direction(2,face))>globalind(direction(3,face))) THEN
          tmp = direction(2,face)
          direction(2,face)=direction(3,face)
          direction(3,face)=tmp
        END IF
      ELSE
        ! Square face
        ! Find index of minimum global index (A)
        minI = 1
        DO i=2,4
          IF (globalind(direction(i,face))<globalind(direction(minI,face))) minI=i
        END DO

        ! In place rotate face to left or right cyclically to move minI as first element
        ! sqface(1:4)=cshift(direction(1:4,face),minI-1)
        SELECT CASE(minI-1)
        CASE(0)
          ! Nothing to do!
        CASE(1)
          tmp = direction(1,face)
          ! arr(i) -> arr(i+1)
          DO i=1,3
            direction(i,face)=direction(i+1,face)
          END DO
          direction(4,face)=tmp
        CASE(2)
          ! (1,3)->(3,1)
          tmp1 = direction(1,face)
          direction(1,face)=direction(3,face)
          direction(3,face)=tmp1
          ! (2,4)->(4,2)
          tmp2 = direction(2,face)
          direction(2,face)=direction(4,face)
          direction(4,face)=tmp2
        CASE(3)
          tmp = direction(4,face)
          ! arr(i+1) -> arr(i)
          DO i=3,1,-1
            direction(i+1,face)=direction(i,face)
          END DO
          direction(1,face)=tmp
        END SELECT

        ! Find second smallest index B next to global minimum (either 2 or 4)
        IF (globalind(direction(2,face))>globalind(direction(4,face))) THEN
          tmp=direction(2,face)
          direction(2,face)=direction(4,face)
          direction(4,face)=tmp
        END IF

        ! Let C be the remaining index next to the global minimum A and
        ! D the index opposite of A -> [A,B,D,C] forms a globally consistent ordering
      END IF
    END DO
  END SUBROUTINE H1Basis_GetFaceDirection

  SUBROUTINE H1Basis_GetTetraFaceDirection(ttype, direction)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ttype
    INTEGER, DIMENSION(H1Basis_MaxPElementFaceNodes, &
                       H1Basis_MaxPElementFaces), TARGET, INTENT(INOUT) :: direction
    ! Local variables
    INTEGER, DIMENSION(:), POINTER CONTIG :: flatdir

    ! Remap array bounds
    flatdir(1:H1Basis_MaxPElementFaceNodes*H1Basis_MaxPElementFaces) => direction
    SELECT CASE (ttype)
    CASE (1)
      flatdir(1:16) = [ 1,2,3,0, &
                        1,2,4,0, &
                        2,3,4,0, &
                        1,3,4,0 ]
    CASE (2)
      flatdir(1:16) = [ 1,3,2,0, &
                        1,2,4,0, &
                        3,2,4,0, &
                        1,3,4,0 ]
    CASE DEFAULT
      CALL Fatal('H1Basis_GetTetraFaceDirection','Unknown tetra type')
    END SELECT
  END SUBROUTINE H1Basis_GetTetraFaceDirection

  SUBROUTINE H1Basis_GetEdgeMap(ecode, map)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: ecode
    INTEGER, DIMENSION(H1Basis_MaxPElementEdgeNodes, &
                       H1Basis_MaxPElementEdges), TARGET, INTENT(OUT) :: map
    ! Local variables
    INTEGER, DIMENSION(:), POINTER CONTIG :: flatmap

    ! Remap array bounds
    flatmap(1:H1Basis_MaxPElementEdgeNodes*H1Basis_MaxPElementEdges) => map

    SELECT CASE (ecode)
    CASE(202)
      ! Line edge mappings
      flatmap(1:2) = [ 1,2 ]
    CASE(303)
      ! Triangle edge mappings
      flatmap(1:6) = [ 1,2, &
                       2,3, &
                       3,1 ]
    CASE(404)
      ! Quad edge mappings
      flatmap(1:8) = [ 1,2,&
                       2,3,&
                       4,3,&
                       1,4 ]
    CASE(504)
      ! Tetra edge mapping (for completeness, not needed for enforcing parity)
      CALL H1Basis_GetTetraEdgeDirection(1, map)

    CASE(605)
      flatmap(1:16) = [ 1,2,&
                        2,3,&
                        4,3,&
                        1,4,&
                        1,5,&
                        2,5,&
                        3,5,&
                        4,5 ]

    CASE(706)
      flatmap(1:18) = [ 1,2,&
                        2,3,&
                        3,1,&
                        4,5,&
                        5,6,&
                        6,4,&
                        1,4,&
                        2,5,&
                        3,6 ]
    CASE(808)
      flatmap(1:24) = [ 1,2,&
                        2,3,&
                        4,3,&
                        1,4,&
                        5,6,&
                        6,7,&
                        8,7,&
                        5,8,&
                        1,5,&
                        2,6,&
                        3,7,&
                        4,8 ]

    CASE DEFAULT
      CALL Fatal('H1Basis_GetEdgeMap','Not fully implemented yet!')
    END SELECT
  END SUBROUTINE H1Basis_GetEdgeMap

  SUBROUTINE H1Basis_GetFaceMap(ecode, map)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: ecode
    INTEGER, DIMENSION(H1Basis_MaxPElementFaceNodes, &
                       H1Basis_MaxPElementFaces), TARGET, INTENT(OUT) :: map
    ! Local variables
    INTEGER, DIMENSION(:), POINTER CONTIG :: flatmap

    ! Remap array bounds
    flatmap(1:H1Basis_MaxPElementFaceNodes*H1Basis_MaxPElementFaces) => map

    SELECT CASE (ecode)
    CASE(303)
      ! 2D boundary element in a 3D mesh
      flatmap(1:4) = [ 1,2,3,0 ]
    CASE(404)
      ! 2D boundary element in a 3D mesh
      flatmap(1:4) = [ 1,2,3,4 ]
    CASE(504)
      ! Tetra face mapping (for completeness, not needed for enforcing parity)
      CALL H1Basis_GetTetraFaceDirection(1, map)

    CASE(605)
      ! Pyramid face mappings
      flatmap(1:20) = [ 1,2,3,4, &
                        1,2,5,0, &
                        2,3,5,0, &
                        3,4,5,0, &
                        4,1,5,0 ]

    CASE(706)
      flatmap(1:20) = [ 1,2,3,0, &
                        4,5,6,0, &
                        1,2,5,4, &
                        2,3,6,5, &
                        3,1,4,6 ]
    CASE(808)
      flatmap(1:24) = [ 1,2,3,4, &
                        5,6,7,8, &
                        1,2,6,5, &
                        2,3,7,6, &
                        4,3,7,8, &
                        1,4,8,5 ]
    CASE DEFAULT
      CALL Fatal('H1Basis_GetFaceMap','Not fully implemented yet!')
    END SELECT
  END SUBROUTINE H1Basis_GetFaceMap

!------------------------------------------------------------------------------
!  Building blocks of the p-basis. Every edge, face and bubble function is a
!  product of
!
!    - a blending function G, which is a product of affine or nodal functions
!    - one to three polynomials A(s), B(t), C(r) with affine arguments
!
!  An affine function is given by its coefficients L(0:3), i.e.
!  L(0) + L(1)*u + L(2)*v + L(3)*w. The polynomials of all degrees are first
!  tabulated at all points, after which the functions are plain products.
!  The first column of a table is the lowest degree, 0 for the Legendre
!  polynomials and powers, 2 for Phi and VarPhi. The tables have a fixed size
!  to keep them off the heap.
!------------------------------------------------------------------------------

  !> Stop if the tables are not large enough
  SUBROUTINE H1Basis_CheckDegree(p)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: p

    IF (p > H1Basis_MaxP) CALL Fatal('H1Basis','The maximum degree of the p-basis is 20')
  END SUBROUTINE H1Basis_CheckDegree

  !> Values of an affine function
  SUBROUTINE H1Basis_EvalL(nvec, L, u, v, x, w)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), INTENT(IN) :: L(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(OUT) :: x
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN), OPTIONAL :: w
    INTEGER :: i

    IF (PRESENT(w)) THEN
      ELMER_OMP_SIMD
      DO i=1,nvec
        x(i) = L(0) + L(1)*u(i) + L(2)*v(i) + L(3)*w(i)
      END DO
    ELSE
      ELMER_OMP_SIMD
      DO i=1,nvec
        x(i) = L(0) + L(1)*u(i) + L(2)*v(i)
      END DO
    END IF
  END SUBROUTINE H1Basis_EvalL

  !> Gegenbauer polynomials C^(m+1/2) of degrees 0..n from the three term
  !> recurrence, times the given constant. m=0 gives the Legendre polynomials
  !> and P_k' = C^(3/2)_(k-1), P_k'' = 3*C^(5/2)_(k-2).
  SUBROUTINE H1Basis_Gegenbauer(nvec, n, m, scale, x, C)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, n, m
    REAL(KIND=dp), INTENT(IN) :: scale
    REAL(KIND=dp), INTENT(IN) :: x(VECTOR_BLOCK_LENGTH)
    REAL(KIND=dp), INTENT(INOUT) :: C(VECTOR_BLOCK_LENGTH,0:*)
    REAL(KIND=dp) :: a, b
    INTEGER :: i, k

    IF (n >= 0) C(1:nvec,0) = scale
    IF (n >= 1) THEN
      ELMER_OMP_SIMD
      DO i=1,nvec
        C(i,1) = scale*(2*m+1)*x(i)
      END DO
    END IF
    DO k=2,n
      a = REAL(2*(k+m)-1,dp)/k
      b = REAL(k+2*m-1,dp)/k
      ELMER_OMP_SIMD
      DO i=1,nvec
        C(i,k) = a*x(i)*C(i,k-1) - b*C(i,k-2)
      END DO
    END DO
  END SUBROUTINE H1Basis_Gegenbauer

  !> Legendre polynomials of degrees 0..n, and derivatives
  SUBROUTINE H1Basis_LegendreTable(nvec, n, x, T, dT)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, n
    REAL(KIND=dp), INTENT(IN) :: x(VECTOR_BLOCK_LENGTH)
    REAL(KIND=dp), INTENT(INOUT) :: T(VECTOR_BLOCK_LENGTH,0:*)
    REAL(KIND=dp), INTENT(INOUT), OPTIONAL :: dT(VECTOR_BLOCK_LENGTH,0:*)

    CALL H1Basis_CheckDegree(n)
    CALL H1Basis_Gegenbauer(nvec, n, 0, 1._dp, x, T)
    IF (PRESENT(dT)) THEN
      IF (n >= 0) dT(1:nvec,0) = 0
      IF (n >= 1) CALL H1Basis_Gegenbauer(nvec, n-1, 1, 1._dp, x, dT(1,1))
    END IF
  END SUBROUTINE H1Basis_LegendreTable

  !> Powers of degrees 0..n, and derivatives
  SUBROUTINE H1Basis_PowerTable(nvec, n, x, T, dT)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, n
    REAL(KIND=dp), INTENT(IN) :: x(VECTOR_BLOCK_LENGTH)
    REAL(KIND=dp), INTENT(INOUT) :: T(VECTOR_BLOCK_LENGTH,0:*)
    REAL(KIND=dp), INTENT(INOUT), OPTIONAL :: dT(VECTOR_BLOCK_LENGTH,0:*)
    INTEGER :: i, k

    CALL H1Basis_CheckDegree(n)
    IF (n >= 0) T(1:nvec,0) = 1
    DO k=1,n
      ELMER_OMP_SIMD
      DO i=1,nvec
        T(i,k) = T(i,k-1)*x(i)
      END DO
    END DO
    IF (PRESENT(dT)) THEN
      IF (n >= 0) dT(1:nvec,0) = 0
      DO k=1,n
        ELMER_OMP_SIMD
        DO i=1,nvec
          dT(i,k) = k*T(i,k-1)
        END DO
      END DO
    END IF
  END SUBROUTINE H1Basis_PowerTable

  !> VarPhi_k(x) = 4*Phi_k(x)/(1-x**2) for k=2..n, and derivatives
  SUBROUTINE H1Basis_VarPhiTable(nvec, n, x, T, dT)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, n
    REAL(KIND=dp), INTENT(IN) :: x(VECTOR_BLOCK_LENGTH)
    REAL(KIND=dp), INTENT(INOUT) :: T(VECTOR_BLOCK_LENGTH,2:*)
    REAL(KIND=dp), INTENT(INOUT), OPTIONAL :: dT(VECTOR_BLOCK_LENGTH,2:*)
    REAL(KIND=dp) :: c
    INTEGER :: i, k

    CALL H1Basis_CheckDegree(n)
    CALL H1Basis_Gegenbauer(nvec, n-2, 1, 1._dp, x, T)
    IF (PRESENT(dT)) THEN
      IF (n >= 2) dT(1:nvec,2) = 0
      IF (n >= 3) CALL H1Basis_Gegenbauer(nvec, n-3, 2, 3._dp, x, dT(1,3))
    END IF

    DO k=2,n
      c = -4*SQRT((2*k-1)/2._dp)/(k*(k-1))
      ELMER_OMP_SIMD
      DO i=1,nvec
        T(i,k) = c*T(i,k)
      END DO
      IF (PRESENT(dT)) THEN
        ELMER_OMP_SIMD
        DO i=1,nvec
          dT(i,k) = c*dT(i,k)
        END DO
      END IF
    END DO
  END SUBROUTINE H1Basis_VarPhiTable

  !> Integrated Legendre polynomials Phi_k for k=2..n, and derivatives
  SUBROUTINE H1Basis_PhiTable(nvec, n, x, T, dT)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, n
    REAL(KIND=dp), INTENT(IN) :: x(VECTOR_BLOCK_LENGTH)
    REAL(KIND=dp), INTENT(INOUT) :: T(VECTOR_BLOCK_LENGTH,2:*)
    REAL(KIND=dp), INTENT(INOUT), OPTIONAL :: dT(VECTOR_BLOCK_LENGTH,2:*)
    REAL(KIND=dp) :: c
    INTEGER :: i, k

    CALL H1Basis_CheckDegree(n)
    CALL H1Basis_Gegenbauer(nvec, n-2, 1, 1._dp, x, T)
    DO k=2,n
      c = -SQRT((2*k-1)/2._dp)/(k*(k-1))
      ELMER_OMP_SIMD
      DO i=1,nvec
        T(i,k) = c*(1-x(i))*(1+x(i))*T(i,k)
      END DO
    END DO
    IF (PRESENT(dT)) CALL H1Basis_dPhiTable(nvec, n, x, dT)
  END SUBROUTINE H1Basis_PhiTable

  !> Derivatives Phi_k'(x) = SQRT((2*k-1)/2)*P_(k-1)(x) for k=2..n
  SUBROUTINE H1Basis_dPhiTable(nvec, n, x, dT)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, n
    REAL(KIND=dp), INTENT(IN) :: x(VECTOR_BLOCK_LENGTH)
    REAL(KIND=dp), INTENT(INOUT) :: dT(VECTOR_BLOCK_LENGTH,2:*)
    REAL(KIND=dp) :: c, Leg(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP)
    INTEGER :: i, k

    CALL H1Basis_CheckDegree(n)
    CALL H1Basis_Gegenbauer(nvec, n-1, 0, 1._dp, x, Leg)
    DO k=2,n
      c = SQRT((2*k-1)/2._dp)
      ELMER_OMP_SIMD
      DO i=1,nvec
        dT(i,k) = c*Leg(i,k-1)
      END DO
    END DO
  END SUBROUTINE H1Basis_dPhiTable

  !> Multiply blending function by a polynomial, H = G*A
  SUBROUTINE H1Basis_Factor(nvec, G, A, H)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: G, A
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(INOUT) :: H
    INTEGER :: i

    ELMER_OMP_SIMD
    DO i=1,nvec
      H(i) = G(i)*A(i)
    END DO
  END SUBROUTINE H1Basis_Factor

  !> Multiply blending function by a polynomial A(s), H = G*A and
  !> dH = dG*A + G*A'*ds
  SUBROUTINE H1Basis_dFactor(nvec, dim, G, dG, A, dA, s, H, dH)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, dim
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: G, A, dA
    REAL(KIND=dp), INTENT(IN) :: dG(VECTOR_BLOCK_LENGTH,3), s(0:3)
    REAL(KIND=dp), INTENT(INOUT) :: H(VECTOR_BLOCK_LENGTH), dH(VECTOR_BLOCK_LENGTH,3)
    INTEGER :: i, k

    ELMER_OMP_SIMD
    DO i=1,nvec
      H(i) = G(i)*A(i)
    END DO
    DO k=1,dim
      ELMER_OMP_SIMD
      DO i=1,nvec
        dH(i,k) = dG(i,k)*A(i) + s(k)*G(i)*dA(i)
      END DO
    END DO
  END SUBROUTINE H1Basis_dFactor

  !> Add the basis functions G*A_k, k=1..n
  SUBROUTINE H1Basis_Expand(nvec, n, G, A, nbasismax, fval, nbasis)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, n, nbasismax
    REAL(KIND=dp), INTENT(IN) :: G(VECTOR_BLOCK_LENGTH), A(VECTOR_BLOCK_LENGTH,*)
    REAL(KIND=dp), INTENT(INOUT) :: fval(VECTOR_BLOCK_LENGTH,nbasismax)
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER :: i, k

    DO k=1,n
      ELMER_OMP_SIMD
      DO i=1,nvec
        fval(i,nbasis+k) = G(i)*A(i,k)
      END DO
    END DO
    nbasis = nbasis + MAX(n,0)
  END SUBROUTINE H1Basis_Expand

  !> Add the gradients of the basis functions G*A_k(s), k=1..n
  SUBROUTINE H1Basis_dExpand(nvec, dim, n, G, dG, A, dA, s, nbasismax, grad, nbasis)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, dim, n, nbasismax
    REAL(KIND=dp), INTENT(IN) :: G(VECTOR_BLOCK_LENGTH), dG(VECTOR_BLOCK_LENGTH,3)
    REAL(KIND=dp), INTENT(IN) :: A(VECTOR_BLOCK_LENGTH,*), dA(VECTOR_BLOCK_LENGTH,*)
    REAL(KIND=dp), INTENT(IN) :: s(0:3)
    REAL(KIND=dp), INTENT(INOUT) :: grad(VECTOR_BLOCK_LENGTH,nbasismax,3)
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER :: i, k, l

    DO k=1,n
      DO l=1,dim
        ELMER_OMP_SIMD
        DO i=1,nvec
          grad(i,nbasis+k,l) = dG(i,l)*A(i,k) + s(l)*G(i)*dA(i,k)
        END DO
      END DO
    END DO
    nbasis = nbasis + MAX(n,0)
  END SUBROUTINE H1Basis_dExpand

  !> Add the basis functions G*A_j*B_k for j=1..na and k=1..nb, or, if tri is
  !> set, k=1..nb-j+1. The latter index changes fastest.
  SUBROUTINE H1Basis_Expand2(nvec, na, nb, tri, G, A, B, nbasismax, fval, nbasis)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, na, nb, nbasismax
    LOGICAL, INTENT(IN) :: tri
    REAL(KIND=dp), INTENT(IN) :: G(VECTOR_BLOCK_LENGTH)
    REAL(KIND=dp), INTENT(IN) :: A(VECTOR_BLOCK_LENGTH,*), B(VECTOR_BLOCK_LENGTH,*)
    REAL(KIND=dp), INTENT(INOUT) :: fval(VECTOR_BLOCK_LENGTH,nbasismax)
    INTEGER, INTENT(INOUT) :: nbasis
    REAL(KIND=dp) :: H(VECTOR_BLOCK_LENGTH)
    INTEGER :: j

    DO j=1,na
      CALL H1Basis_Factor(nvec, G, A(1,j), H)
      CALL H1Basis_Expand(nvec, MERGE(nb-j+1, nb, tri), H, B, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_Expand2

  !> Add the gradients of the basis functions G*A_j(s)*B_k(t), see H1Basis_Expand2
  SUBROUTINE H1Basis_dExpand2(nvec, dim, na, nb, tri, G, dG, A, dA, s, B, dB, t, &
      nbasismax, grad, nbasis)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, dim, na, nb, nbasismax
    LOGICAL, INTENT(IN) :: tri
    REAL(KIND=dp), INTENT(IN) :: G(VECTOR_BLOCK_LENGTH), dG(VECTOR_BLOCK_LENGTH,3)
    REAL(KIND=dp), INTENT(IN) :: A(VECTOR_BLOCK_LENGTH,*), dA(VECTOR_BLOCK_LENGTH,*)
    REAL(KIND=dp), INTENT(IN) :: B(VECTOR_BLOCK_LENGTH,*), dB(VECTOR_BLOCK_LENGTH,*)
    REAL(KIND=dp), INTENT(IN) :: s(0:3), t(0:3)
    REAL(KIND=dp), INTENT(INOUT) :: grad(VECTOR_BLOCK_LENGTH,nbasismax,3)
    INTEGER, INTENT(INOUT) :: nbasis
    REAL(KIND=dp) :: H(VECTOR_BLOCK_LENGTH), dH(VECTOR_BLOCK_LENGTH,3)
    INTEGER :: j

    DO j=1,na
      CALL H1Basis_dFactor(nvec, dim, G, dG, A(1,j), dA(1,j), s, H, dH)
      CALL H1Basis_dExpand(nvec, dim, MERGE(nb-j+1, nb, tri), H, dH, B, dB, t, &
          nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dExpand2

  !> Blending function as a product of n affine functions
  SUBROUTINE H1Basis_BlendL(nvec, n, L, G, u, v, w)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, n
    REAL(KIND=dp), INTENT(IN) :: L(0:3,n)
    REAL(KIND=dp), INTENT(INOUT) :: G(VECTOR_BLOCK_LENGTH)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN), OPTIONAL :: w
    REAL(KIND=dp) :: x(VECTOR_BLOCK_LENGTH)
    INTEGER :: i, k

    CALL H1Basis_EvalL(nvec, L(:,1), u, v, G, w)
    DO k=2,n
      CALL H1Basis_EvalL(nvec, L(:,k), u, v, x, w)
      ELMER_OMP_SIMD
      DO i=1,nvec
        G(i) = G(i)*x(i)
      END DO
    END DO
  END SUBROUTINE H1Basis_BlendL

  !> Blending function as a product of n affine functions, and gradient
  SUBROUTINE H1Basis_dBlendL(nvec, dim, n, L, G, dG, u, v, w)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, dim, n
    REAL(KIND=dp), INTENT(IN) :: L(0:3,n)
    REAL(KIND=dp), INTENT(INOUT) :: G(VECTOR_BLOCK_LENGTH), dG(VECTOR_BLOCK_LENGTH,3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN), OPTIONAL :: w
    REAL(KIND=dp) :: x(VECTOR_BLOCK_LENGTH)
    INTEGER :: i, j, k

    CALL H1Basis_EvalL(nvec, L(:,1), u, v, G, w)
    DO j=1,dim
      dG(1:nvec,j) = L(j,1)
    END DO
    DO k=2,n
      CALL H1Basis_EvalL(nvec, L(:,k), u, v, x, w)
      DO j=1,dim
        ELMER_OMP_SIMD
        DO i=1,nvec
          dG(i,j) = dG(i,j)*x(i) + L(j,k)*G(i)
        END DO
      END DO
      ELMER_OMP_SIMD
      DO i=1,nvec
        G(i) = G(i)*x(i)
      END DO
    END DO
  END SUBROUTINE H1Basis_dBlendL

  !> Blending function as a product of the nodal functions of the given nodes
  SUBROUTINE H1Basis_BlendN(nvec, n, nodes, fval, G)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, n, nodes(n)
    REAL(KIND=dp), INTENT(IN) :: fval(VECTOR_BLOCK_LENGTH,*)
    REAL(KIND=dp), INTENT(INOUT) :: G(VECTOR_BLOCK_LENGTH)
    INTEGER :: i, k

    G(1:nvec) = fval(1:nvec,nodes(1))
    DO k=2,n
      ELMER_OMP_SIMD
      DO i=1,nvec
        G(i) = G(i)*fval(i,nodes(k))
      END DO
    END DO
  END SUBROUTINE H1Basis_BlendN

  !> Blending function as a product of the nodal functions of the given nodes,
  !> and gradient. The gradients of the nodal functions are in the array grad.
  SUBROUTINE H1Basis_dBlendN(nvec, dim, n, nodes, fval, nbasismax, grad, G, dG)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec, dim, n, nodes(n), nbasismax
    REAL(KIND=dp), INTENT(IN) :: fval(VECTOR_BLOCK_LENGTH,*)
    REAL(KIND=dp), INTENT(IN) :: grad(VECTOR_BLOCK_LENGTH,nbasismax,3)
    REAL(KIND=dp), INTENT(INOUT) :: G(VECTOR_BLOCK_LENGTH), dG(VECTOR_BLOCK_LENGTH,3)
    INTEGER :: i, j, k

    G(1:nvec) = fval(1:nvec,nodes(1))
    dG(1:nvec,1:dim) = grad(1:nvec,nodes(1),1:dim)
    DO k=2,n
      DO j=1,dim
        ELMER_OMP_SIMD
        DO i=1,nvec
          dG(i,j) = dG(i,j)*fval(i,nodes(k)) + G(i)*grad(i,nodes(k),j)
        END DO
      END DO
      ELMER_OMP_SIMD
      DO i=1,nvec
        G(i) = G(i)*fval(i,nodes(k))
      END DO
    END DO
  END SUBROUTINE H1Basis_dBlendN

  SUBROUTINE H1Basis_LineNodal(nvec, u, nbasismax, fval, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u
    ! Variables
    INTEGER, INTENT(IN) :: nbasismax
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    REAL(Kind=dp), PARAMETER :: c = 1D0/2D0
    INTEGER :: j
!DIR$ ASSUME_ALIGNED u:64, fval:64

    ELMER_OMP_SIMD
    DO j=1,nvec
      ! Node 1
      fval(j,nbasis+1) = c*(1-u(j))
      ! Node 2
      fval(j,nbasis+2) = c*(1+u(j))
    END DO
    nbasis = nbasis + 2
  END SUBROUTINE H1Basis_LineNodal

  SUBROUTINE H1Basis_dLineNodal(nvec, u, nbasismax, grad, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u
    ! Variables
    INTEGER, INTENT(IN) :: nbasismax
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    REAL(Kind=dp), PARAMETER :: c = 1D0/2D0
    INTEGER :: j
!DIR$ ASSUME_ALIGNED u:64, grad:64

    ! First coordinate (xi)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,1) = -c
      grad(j,nbasis+2,1) =  c
    END DO
    nbasis = nbasis + 2
  END SUBROUTINE H1Basis_dLineNodal

  SUBROUTINE H1Basis_LineBubbleP(nvec, u, pmax, nbasismax, fval, nbasis, invertEdge)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    LOGICAL, OPTIONAL :: invertEdge

    REAL(KIND=dp) :: c, x(VECTOR_BLOCK_LENGTH)
!DIR$ ASSUME_ALIGNED u:64, fval:64

    ! Reversing the direction (not by default) changes the sign of the argument
    c = 1
    IF (PRESENT( invertEdge )) THEN
      IF (invertEdge) c = -1
    END IF
    x(1:nvec) = c*u(1:nvec)

    ! The functions go to the columns nbasis+1..nbasis+pmax-1
    IF (pmax < 2) RETURN
    CALL H1Basis_PhiTable(nvec, pmax, x, fval(1,nbasis+1))
    nbasis = nbasis+pmax-1
  END SUBROUTINE H1Basis_LineBubbleP

  SUBROUTINE H1Basis_dLineBubbleP(nvec, u, pmax, nbasismax, grad, nbasis, invertEdge)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    LOGICAL, OPTIONAL :: invertEdge

    REAL(KIND=dp) :: c, x(VECTOR_BLOCK_LENGTH)
    INTEGER :: k
!DIR$ ASSUME_ALIGNED u:64, grad:64

    ! Reversing the direction (not by default) changes the sign of the argument
    c = 1
    IF (PRESENT( invertEdge )) THEN
      IF (invertEdge) c = -1
    END IF
    x(1:nvec) = c*u(1:nvec)

    ! The functions go to the columns nbasis+1..nbasis+pmax-1
    IF (pmax < 2) RETURN
    CALL H1Basis_dPhiTable(nvec, pmax, x, grad(1,nbasis+1,1))
    IF (c < 0) THEN
      DO k=nbasis+1,nbasis+pmax-1
        grad(1:nvec,k,1) = -grad(1:nvec,k,1)
      END DO
    END IF
    nbasis = nbasis+pmax-1
  END SUBROUTINE H1Basis_dLineBubbleP

  SUBROUTINE H1Basis_TriangleNodalP(nvec, u, v, nbasismax, fval, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v
    ! Variables
    INTEGER, INTENT(IN) :: nbasismax
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis

    INTEGER :: j
    REAL(KIND=dp), PARAMETER :: c = 1D0/2D0, d = 1D0/SQRT(3D0)
!DIR$ ASSUME_ALIGNED u:64, v:64, fval:64

    ELMER_OMP_SIMD
    DO j=1,nvec
      fval(j,nbasis+1) = c*(1-u(j)-d*v(j))
      fval(j,nbasis+2) = c*(1+u(j)-d*v(j))
      fval(j,nbasis+3) = d*v(j)
    END DO
    nbasis = nbasis + 3
  END SUBROUTINE H1Basis_TriangleNodalP

  !> Barycentric coordinates of the p-triangle
  PURE FUNCTION H1Basis_TriangleL(node) RESULT(L)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: node
    REAL(KIND=dp) :: L(0:3)
    REAL(KIND=dp), PARAMETER :: h = 0.5_dp, d = 1/SQRT(3._dp), z = 0._dp, o = 1._dp

    SELECT CASE(node)
    CASE(1)
      L = h*[o,-o,-d,z]
    CASE(2)
      L = h*[o,o,-d,z]
    CASE(3)
      L = [z,z,d,z]
    CASE DEFAULT
      L = 0
    END SELECT
  END FUNCTION H1Basis_TriangleL

  SUBROUTINE H1Basis_dTriangleNodalP(nvec, u, v, nbasismax, grad, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v
    ! Variables
    INTEGER, INTENT(IN) :: nbasismax
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER :: j
    REAL(KIND=dp), PARAMETER :: half=1._dp/2, a=1/SQRT(3._dp), b=-a/2
!DIR$ ASSUME_ALIGNED u:64, v:64, grad:64

    ! First coordinate (xi)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,1) = -half
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+2,1) =  half
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+3,1) = 0
    END DO
    ! Second coordinate (eta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,2) = b
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+2,2) = b
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+3,2) = a
    END DO
    nbasis = nbasis + 3
  END SUBROUTINE H1Basis_dTriangleNodalP

  SUBROUTINE H1Basis_TriangleEdgeP(nvec, u, v, pmax, nbasismax, fval, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, fval:64

    DO i=1,3
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_TriangleL(edgedir(1,i))
      Lb = H1Basis_TriangleL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_BlendL(nvec, 2, [La, Lb], G, u, v)
      CALL H1Basis_EvalL(nvec, s, u, v, x)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi)
      CALL H1Basis_Expand(nvec, pmax(i)-1, G, Phi, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_TriangleEdgeP

  SUBROUTINE H1Basis_dTriangleEdgeP(nvec, u, v, pmax, nbasismax, grad, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi, dPhi
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, grad:64

    DO i=1,3
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_TriangleL(edgedir(1,i))
      Lb = H1Basis_TriangleL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_dBlendL(nvec, 2, 2, [La, Lb], G, dG, u, v)
      CALL H1Basis_EvalL(nvec, s, u, v, x)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi, dPhi)
      CALL H1Basis_dExpand(nvec, 2, pmax(i)-1, G, dG, Phi, dPhi, s, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dTriangleEdgeP

  SUBROUTINE H1Basis_TriangleBubbleP(nvec, u, v, pmax, nbasismax, fval, nbasis, localnumbers)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, INTENT(IN), DIMENSION(3), OPTIONAL :: localnumbers

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B
    LOGICAL :: oriented
!DIR$ ASSUME_ALIGNED u:64, v:64, fval:64

    IF (pmax < 3) RETURN

    oriented = PRESENT(localnumbers)
    IF (oriented) THEN
      ! Triangular face basis
      La = H1Basis_TriangleL(localnumbers(1))
      Lb = H1Basis_TriangleL(localnumbers(2))
      Lc = H1Basis_TriangleL(localnumbers(3))
    ELSE
      ! Triangle bubble basis
      La = H1Basis_TriangleL(1)
      Lb = H1Basis_TriangleL(2)
      Lc = H1Basis_TriangleL(3)
    END IF
    s = Lb-La
    t = 2*Lc
    t(0) = t(0)-1
    CALL H1Basis_BlendL(nvec, 3, [La, Lb, Lc], G, u, v)
    CALL H1Basis_EvalL(nvec, s, u, v, x)
    CALL H1Basis_EvalL(nvec, t, u, v, y)
    IF (oriented) THEN
      CALL H1Basis_LegendreTable(nvec, pmax-3, x, A)
      CALL H1Basis_LegendreTable(nvec, pmax-3, y, B)
    ELSE
      CALL H1Basis_PowerTable(nvec, pmax-3, x, A)
      CALL H1Basis_PowerTable(nvec, pmax-3, y, B)
    END IF
    CALL H1Basis_Expand2(nvec, pmax-2, pmax-2, .TRUE., G, A, B, nbasismax, fval, nbasis)
  END SUBROUTINE H1Basis_TriangleBubbleP

  SUBROUTINE H1Basis_dTriangleBubbleP(nvec, u, v, pmax, nbasismax, grad, nbasis, localnumbers)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, INTENT(IN), DIMENSION(3), OPTIONAL :: localnumbers

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, dA, dB
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    LOGICAL :: oriented
!DIR$ ASSUME_ALIGNED u:64, v:64, grad:64

    IF (pmax < 3) RETURN

    oriented = PRESENT(localnumbers)
    IF (oriented) THEN
      ! Triangular face basis
      La = H1Basis_TriangleL(localnumbers(1))
      Lb = H1Basis_TriangleL(localnumbers(2))
      Lc = H1Basis_TriangleL(localnumbers(3))
    ELSE
      ! Triangle bubble basis
      La = H1Basis_TriangleL(1)
      Lb = H1Basis_TriangleL(2)
      Lc = H1Basis_TriangleL(3)
    END IF
    s = Lb-La
    t = 2*Lc
    t(0) = t(0)-1
    CALL H1Basis_dBlendL(nvec, 2, 3, [La, Lb, Lc], G, dG, u, v)
    CALL H1Basis_EvalL(nvec, s, u, v, x)
    CALL H1Basis_EvalL(nvec, t, u, v, y)
    IF (oriented) THEN
      CALL H1Basis_LegendreTable(nvec, pmax-3, x, A, dA)
      CALL H1Basis_LegendreTable(nvec, pmax-3, y, B, dB)
    ELSE
      CALL H1Basis_PowerTable(nvec, pmax-3, x, A, dA)
      CALL H1Basis_PowerTable(nvec, pmax-3, y, B, dB)
    END IF
    CALL H1Basis_dExpand2(nvec, 2, pmax-2, pmax-2, .TRUE., G, dG, A, dA, s, B, dB, t, &
        nbasismax, grad, nbasis)
  END SUBROUTINE H1Basis_dTriangleBubbleP

  SUBROUTINE H1Basis_QuadNodal(nvec, u, v, nbasismax, fval, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v
    ! Variables
    INTEGER, INTENT(IN) :: nbasismax
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    REAL(Kind=dp), PARAMETER :: c = 1D0/4D0
    INTEGER :: j
!DIR$ ASSUME_ALIGNED u:64, v:64, fval:64

    ELMER_OMP_SIMD
    DO j=1,nvec
      ! Node 1
      fval(j,1) = c*(1-u(j))*(1-v(j))
      ! Node 2
      fval(j,2) = c*(1+u(j))*(1-v(j))
      ! Node 3
      fval(j,3) = c*(1+u(j))*(1+v(j))
      ! Node 4
      fval(j,4) = c*(1-u(j))*(1+v(j))
    END DO
    nbasis = nbasis + 4
  END SUBROUTINE H1Basis_QuadNodal

  SUBROUTINE H1Basis_dQuadNodal(nvec, u, v, nbasismax, grad, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v
    ! Variables
    INTEGER, INTENT(IN) :: nbasismax
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    REAL(Kind=dp), PARAMETER :: c = 1D0/4D0
    INTEGER :: j
!DIR$ ASSUME_ALIGNED u:64, v:64, grad:64

    ! First coordinate (xi)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,1) = -c*(1-v(j))
      grad(j,nbasis+2,1) =  c*(1-v(j))
      grad(j,nbasis+3,1) =  c*(1+v(j))
      grad(j,nbasis+4,1) = -c*(1+v(j))
    END DO

    ! Second coordinate (eta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,2) = -c*(1-u(j))
      grad(j,nbasis+2,2) = -c*(1+u(j))
      grad(j,nbasis+3,2) =  c*(1+u(j))
      grad(j,nbasis+4,2) =  c*(1-u(j))
    END DO

    nbasis = nbasis + 4
  END SUBROUTINE H1Basis_dQuadNodal

! --- start serendipity quad

  SUBROUTINE H1Basis_SD_QuadEdgeP(nvec, u, v, pmax, nbasismax, fval, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, fval:64

    DO i=1,4
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_QuadL(edgedir(1,i))
      Lb = H1Basis_QuadL(edgedir(2,i))
      s = Lb-La
      ! Linear blending function (La+Lb-1)/2
      Lc = (La+Lb)/2
      Lc(0) = Lc(0)-0.5_dp
      CALL H1Basis_BlendL(nvec, 1, [Lc], G, u, v)
      CALL H1Basis_EvalL(nvec, s, u, v, x)
      CALL H1Basis_PhiTable(nvec, pmax(i), x, Phi)
      CALL H1Basis_Expand(nvec, pmax(i)-1, G, Phi, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_QuadEdgeP

  SUBROUTINE H1Basis_SD_dQuadEdgeP(nvec, u, v, pmax, nbasismax, grad, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi, dPhi
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, grad:64

    DO i=1,4
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_QuadL(edgedir(1,i))
      Lb = H1Basis_QuadL(edgedir(2,i))
      s = Lb-La
      ! Linear blending function (La+Lb-1)/2
      Lc = (La+Lb)/2
      Lc(0) = Lc(0)-0.5_dp
      CALL H1Basis_dBlendL(nvec, 2, 1, [Lc], G, dG, u, v)
      CALL H1Basis_EvalL(nvec, s, u, v, x)
      CALL H1Basis_PhiTable(nvec, pmax(i), x, Phi, dPhi)
      CALL H1Basis_dExpand(nvec, 2, pmax(i)-1, G, dG, Phi, dPhi, s, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_dQuadEdgeP

  SUBROUTINE H1Basis_SD_QuadBubbleP(nvec, u, v, pmax, nbasismax, fval, nbasis, localNumbers)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, INTENT(IN), OPTIONAL :: localNumbers(4)

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,H1Basis_MaxP) :: A, B
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, fval:64

    IF (pmax < 4) RETURN

    s = [0,1,0,0]
    t = [0,0,1,0]
    IF (PRESENT(localNumbers)) THEN
      La = H1Basis_QuadL(localNumbers(1))
      Lb = H1Basis_QuadL(localNumbers(2))
      Lc = H1Basis_QuadL(localNumbers(4))
      s = Lb-La
      t = Lc-La
    END IF
    CALL H1Basis_EvalL(nvec, s, u, v, x)
    CALL H1Basis_EvalL(nvec, t, u, v, y)
    CALL H1Basis_PhiTable(nvec, pmax-2, x, A)
    CALL H1Basis_PhiTable(nvec, pmax-2, y, B)
    DO i=1,pmax-3
      CALL H1Basis_Expand(nvec, pmax-2-i, A(1,i), B, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_QuadBubbleP

  SUBROUTINE H1Basis_SD_dQuadBubbleP(nvec, u, v, pmax, nbasismax, grad, nbasis, localNumbers)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, INTENT(IN), OPTIONAL :: localNumbers(4)

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,H1Basis_MaxP) :: A, B, dA, dB
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    INTEGER :: i, k
!DIR$ ASSUME_ALIGNED u:64, v:64, grad:64

    IF (pmax < 4) RETURN

    s = [0,1,0,0]
    t = [0,0,1,0]
    IF (PRESENT(localNumbers)) THEN
      La = H1Basis_QuadL(localNumbers(1))
      Lb = H1Basis_QuadL(localNumbers(2))
      Lc = H1Basis_QuadL(localNumbers(4))
      s = Lb-La
      t = Lc-La
    END IF
    CALL H1Basis_EvalL(nvec, s, u, v, x)
    CALL H1Basis_EvalL(nvec, t, u, v, y)
    CALL H1Basis_PhiTable(nvec, pmax-2, x, A, dA)
    CALL H1Basis_PhiTable(nvec, pmax-2, y, B, dB)
    DO i=1,pmax-3
      DO k=1,2
        dG(1:nvec,k) = s(k)*dA(1:nvec,i)
      END DO
      CALL H1Basis_dExpand(nvec, 2, pmax-2-i, A(1,i), dG, B, dB, t, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_dQuadBubbleP

! --- end serendipity quad

  SUBROUTINE H1Basis_QuadEdgeP(nvec, u, v, pmax, nbasismax, fval, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, fval:64

    DO i=1,4
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_QuadL(edgedir(1,i))
      Lb = H1Basis_QuadL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_BlendN(nvec, 2, edgedir(:,i), fval, G)
      CALL H1Basis_EvalL(nvec, s, u, v, x)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi)
      CALL H1Basis_Expand(nvec, pmax(i)-1, G, Phi, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_QuadEdgeP

  SUBROUTINE H1Basis_dQuadEdgeP(nvec, u, v, pmax, nbasismax, grad, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi, dPhi
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,4) :: N
    INTEGER :: i, nnb
!DIR$ ASSUME_ALIGNED u:64, v:64, grad:64

    nnb = 0; CALL H1Basis_QuadNodal(nvec, u, v, 4, N, nnb)

    DO i=1,4
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_QuadL(edgedir(1,i))
      Lb = H1Basis_QuadL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_dBlendN(nvec, 2, 2, edgedir(:,i), N, nbasismax, grad, G, dG)
      CALL H1Basis_EvalL(nvec, s, u, v, x)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi, dPhi)
      CALL H1Basis_dExpand(nvec, 2, pmax(i)-1, G, dG, Phi, dPhi, s, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dQuadEdgeP

  SUBROUTINE H1Basis_QuadBubbleP(nvec, u, v, pmax, nbasismax, fval, nbasis, localNumbers)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, INTENT(IN), OPTIONAL :: localNumbers(4)

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,H1Basis_MaxP) :: A, B
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, fval:64

    IF (pmax < 2) RETURN

    IF (.NOT. PRESENT(localNumbers)) THEN
      s = [0,1,0,0]
      t = [0,0,1,0]
      CALL H1Basis_PhiTable(nvec, pmax, u, A)
      CALL H1Basis_PhiTable(nvec, pmax, v, B)
      DO i=1,pmax-1
        CALL H1Basis_Expand(nvec, pmax-1, A(1,i), B, nbasismax, fval, nbasis)
      END DO
    ELSE
      La = H1Basis_QuadL(localNumbers(1))
      Lb = H1Basis_QuadL(localNumbers(2))
      Lc = H1Basis_QuadL(localNumbers(4))
      s = Lb-La
      t = Lc-La
      CALL H1Basis_EvalL(nvec, s, u, v, x)
      CALL H1Basis_EvalL(nvec, t, u, v, y)
      CALL H1Basis_LegendreTable(nvec, pmax-2, x, A)
      CALL H1Basis_LegendreTable(nvec, pmax-2, y, B)
      CALL H1Basis_BlendN(nvec, 2, localNumbers([1,3]), fval, G)
      CALL H1Basis_Expand2(nvec, pmax-1, pmax-1, .FALSE., G, A, B, nbasismax, fval, nbasis)
    END IF
  END SUBROUTINE H1Basis_QuadBubbleP

  SUBROUTINE H1Basis_dQuadBubbleP(nvec, u, v, pmax, nbasismax, grad, nbasis, localNumbers)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, INTENT(IN), OPTIONAL :: localNumbers(4)

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,H1Basis_MaxP) :: A, B, dA, dB
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    INTEGER :: i, k
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,4) :: N
    INTEGER :: nnb
!DIR$ ASSUME_ALIGNED u:64, v:64, grad:64

    IF (pmax < 2) RETURN

    IF (.NOT. PRESENT(localNumbers)) THEN
      s = [0,1,0,0]
      t = [0,0,1,0]
      CALL H1Basis_PhiTable(nvec, pmax, u, A, dA)
      CALL H1Basis_PhiTable(nvec, pmax, v, B, dB)
      DO i=1,pmax-1
        DO k=1,2
          dG(1:nvec,k) = s(k)*dA(1:nvec,i)
        END DO
        CALL H1Basis_dExpand(nvec, 2, pmax-1, A(1,i), dG, B, dB, t, nbasismax, grad, nbasis)
      END DO
    ELSE
      nnb = 0; CALL H1Basis_QuadNodal(nvec, u, v, 4, N, nnb)
      La = H1Basis_QuadL(localNumbers(1))
      Lb = H1Basis_QuadL(localNumbers(2))
      Lc = H1Basis_QuadL(localNumbers(4))
      s = Lb-La
      t = Lc-La
      CALL H1Basis_EvalL(nvec, s, u, v, x)
      CALL H1Basis_EvalL(nvec, t, u, v, y)
      CALL H1Basis_LegendreTable(nvec, pmax-2, x, A, dA)
      CALL H1Basis_LegendreTable(nvec, pmax-2, y, B, dB)
      CALL H1Basis_dBlendN(nvec, 2, 2, localNumbers([1,3]), N, nbasismax, grad, G, dG)
      CALL H1Basis_dExpand2(nvec, 2, pmax-1, pmax-1, .FALSE., G, dG, A, dA, s, B, dB, t, &
          nbasismax, grad, nbasis)
    END IF
  END SUBROUTINE H1Basis_dQuadBubbleP

  !> Affine coordinates of the quadrilateral
  PURE FUNCTION H1Basis_QuadL(node) RESULT(L)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: node
    REAL(KIND=dp) :: L(0:3)
    REAL(KIND=dp), PARAMETER :: h = 0.5_dp, z = 0._dp, o = 1._dp

    SELECT CASE(node)
    CASE(1)
      L = [o,-h,-h,z]
    CASE(2)
      L = [o,h,-h,z]
    CASE(3)
      L = [o,h,h,z]
    CASE(4)
      L = [o,-h,h,z]
    CASE DEFAULT
      L = 0
    END SELECT
  END FUNCTION H1Basis_QuadL

  SUBROUTINE H1Basis_TetraNodalP(nvec, u, v, w, nbasismax, fval, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v,w
    ! Variables
    INTEGER, INTENT(IN) :: nbasismax
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER :: j

    REAL(KIND=dp), PARAMETER :: c = 1D0/2D0, d = 1D0/SQRT(3D0), &
            e = 1D0/SQRT(6D0), f = 1D0/SQRT(8D0), g = SQRT(3D0)*f
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    ELMER_OMP_SIMD
    DO j=1,nvec
      ! Node 1
      fval(j,nbasis+1) = c*(1-u(j)-d*v(j)-e*w(j))
      ! Node 2
      fval(j,nbasis+2) = c*(1+u(j)-d*v(j)-e*w(j))
      ! Node 3
      fval(j,nbasis+3) = d*(v(j)-f*w(j))
      ! Node 4
      fval(j,nbasis+4) = g*w(j)
    END DO
    nbasis = nbasis + 4
  END SUBROUTINE H1Basis_TetraNodalP

  !> Barycentric coordinates of the p-tetrahedron
  PURE FUNCTION H1Basis_TetraL(node) RESULT(L)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: node
    REAL(KIND=dp) :: L(0:3)
    REAL(KIND=dp), PARAMETER :: h = 0.5_dp, d = 1/SQRT(3._dp), &
        e = 1/SQRT(6._dp), f = 1/SQRT(8._dp), z = 0._dp, o = 1._dp

    SELECT CASE(node)
    CASE(1)
      L = h*[o,-o,-d,-e]
    CASE(2)
      L = h*[o,o,-d,-e]
    CASE(3)
      L = d*[z,z,o,-f]
    CASE(4)
      L = [z,z,z,3*d*f]
    CASE DEFAULT
      L = 0
    END SELECT
  END FUNCTION H1Basis_TetraL

  SUBROUTINE H1Basis_dTetraNodalP(nvec, u, v, w, nbasismax, grad, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v,w
    ! Variables
    INTEGER, INTENT(IN) :: nbasismax
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER :: j
    REAL(KIND=dp), PARAMETER :: half=1d0/2, a = 1/SQRT(3._dp), b=-a/2, c = -SQRT(6._dp)/12, &
                  d = -3*c
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    ! First coordinate (xi)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,1) =-half
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+2,1) = half
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+3,1) = 0
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+4,1) = 0
    END DO

    ! Second coordinate (eta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,2) = b
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+2,2) = b
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+3,2) = a
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+4,2) = 0
    END DO

    ! Third coordinate (zeta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,3) = c
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+2,3) = c
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+3,3) = c
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+4,3) = d
    END DO
    nbasis = nbasis + 4
  END SUBROUTINE H1Basis_dTetraNodalP

  SUBROUTINE H1Basis_TetraEdgeP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    DO i=1,6
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_TetraL(edgedir(1,i))
      Lb = H1Basis_TetraL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_BlendL(nvec, 2, [La, Lb], G, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi)
      CALL H1Basis_Expand(nvec, pmax(i)-1, G, Phi, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_TetraEdgeP

  SUBROUTINE H1Basis_dTetraEdgeP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi, dPhi
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    DO i=1,6
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_TetraL(edgedir(1,i))
      Lb = H1Basis_TetraL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_dBlendL(nvec, 3, 2, [La, Lb], G, dG, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi, dPhi)
      CALL H1Basis_dExpand(nvec, 3, pmax(i)-1, G, dG, Phi, dPhi, s, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dTetraEdgeP

  SUBROUTINE H1Basis_TetraFaceP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, facedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: facedir

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    DO i=1,4
      IF (pmax(i) < 3) CYCLE
      La = H1Basis_TetraL(facedir(1,i))
      Lb = H1Basis_TetraL(facedir(2,i))
      Lc = H1Basis_TetraL(facedir(3,i))
      s = Lb-La
      t = 2*Lc
      t(0) = t(0)-1
      CALL H1Basis_BlendL(nvec, 3, [La, Lb, Lc], G, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, x, A)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, y, B)
      CALL H1Basis_Expand2(nvec, pmax(i)-2, pmax(i)-2, .TRUE., G, A, B, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_TetraFaceP

  SUBROUTINE H1Basis_dTetraFaceP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, facedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: facedir

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, dA, dB
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    DO i=1,4
      IF (pmax(i) < 3) CYCLE
      La = H1Basis_TetraL(facedir(1,i))
      Lb = H1Basis_TetraL(facedir(2,i))
      Lc = H1Basis_TetraL(facedir(3,i))
      s = Lb-La
      t = 2*Lc
      t(0) = t(0)-1
      CALL H1Basis_dBlendL(nvec, 3, 3, [La, Lb, Lc], G, dG, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, x, A, dA)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, y, B, dB)
      CALL H1Basis_dExpand2(nvec, 3, pmax(i)-2, pmax(i)-2, .TRUE., G, dG, A, dA, s, B, dB, &
          t, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dTetraFaceP

  SUBROUTINE H1Basis_TetraBubbleP(nvec, u, v, w, pmax, nbasismax, fval, nbasis)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis

    REAL(KIND=dp) :: s(0:3), t(0:3), r(0:3), L1(0:3), L2(0:3), L3(0:3), L4(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, z, G, H
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, C
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    IF (pmax < 4) RETURN

    L1 = H1Basis_TetraL(1)
    L2 = H1Basis_TetraL(2)
    L3 = H1Basis_TetraL(3)
    L4 = H1Basis_TetraL(4)
    s = L2-L1
    t = 2*L3
    t(0) = t(0)-1
    r = 2*L4
    r(0) = r(0)-1
    CALL H1Basis_BlendL(nvec, 4, [L1, L2, L3, L4], G, u, v, w)
    CALL H1Basis_EvalL(nvec, s, u, v, x, w)
    CALL H1Basis_EvalL(nvec, t, u, v, y, w)
    CALL H1Basis_EvalL(nvec, r, u, v, z, w)
    CALL H1Basis_LegendreTable(nvec, pmax-4, x, A)
    CALL H1Basis_LegendreTable(nvec, pmax-4, y, B)
    CALL H1Basis_LegendreTable(nvec, pmax-4, z, C)

    DO i=0,pmax-4
      CALL H1Basis_Factor(nvec, G, A(1,i), H)
      CALL H1Basis_Expand2(nvec, pmax-3-i, pmax-3-i, .TRUE., H, B, C, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_TetraBubbleP

  SUBROUTINE H1Basis_dTetraBubbleP(nvec, u, v, w, pmax, nbasismax, grad, nbasis)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis

    REAL(KIND=dp) :: s(0:3), t(0:3), r(0:3), L1(0:3), L2(0:3), L3(0:3), L4(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, z, G, H
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, C, dA, dB, dC
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG, dH
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    IF (pmax < 4) RETURN

    L1 = H1Basis_TetraL(1)
    L2 = H1Basis_TetraL(2)
    L3 = H1Basis_TetraL(3)
    L4 = H1Basis_TetraL(4)
    s = L2-L1
    t = 2*L3
    t(0) = t(0)-1
    r = 2*L4
    r(0) = r(0)-1
    CALL H1Basis_dBlendL(nvec, 3, 4, [L1, L2, L3, L4], G, dG, u, v, w)
    CALL H1Basis_EvalL(nvec, s, u, v, x, w)
    CALL H1Basis_EvalL(nvec, t, u, v, y, w)
    CALL H1Basis_EvalL(nvec, r, u, v, z, w)
    CALL H1Basis_LegendreTable(nvec, pmax-4, x, A, dA)
    CALL H1Basis_LegendreTable(nvec, pmax-4, y, B, dB)
    CALL H1Basis_LegendreTable(nvec, pmax-4, z, C, dC)

    DO i=0,pmax-4
      CALL H1Basis_dFactor(nvec, 3, G, dG, A(1,i), dA(1,i), s, H, dH)
      CALL H1Basis_dExpand2(nvec, 3, pmax-3-i, pmax-3-i, .TRUE., H, dH, B, dB, t, C, dC, &
          r, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dTetraBubbleP

! --- start serendipity wedge

  SUBROUTINE H1Basis_SD_WedgeEdgeP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    DO i=1,6  ! Triangle edges
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_WedgeL(edgedir(1,i))
      Lb = H1Basis_WedgeL(edgedir(2,i))
      s = Lb-La
      ! Linear blending function (1+Na+Nb)/2
      Lc = (H1Basis_WedgeH(edgedir(1,i)) + H1Basis_WedgeH(edgedir(2,i)))/2
      Lc(0) = Lc(0)+0.5_dp
      CALL H1Basis_BlendL(nvec, 3, [La, Lb, Lc], G, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi)
      CALL H1Basis_Expand(nvec, pmax(i)-1, G, Phi, nbasismax, fval, nbasis)
    END DO

    DO i=7,9  ! Vertical edges
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_WedgeL(edgedir(1,i))
      s = H1Basis_WedgeH(edgedir(2,i)) - H1Basis_WedgeH(edgedir(1,i))
      CALL H1Basis_BlendL(nvec, 1, [La], G, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_PhiTable(nvec, pmax(i), x, Phi)
      CALL H1Basis_Expand(nvec, pmax(i)-1, G, Phi, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_WedgeEdgeP

  SUBROUTINE H1Basis_SD_dWedgeEdgeP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi, dPhi
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    DO i=1,6  ! Triangle edges
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_WedgeL(edgedir(1,i))
      Lb = H1Basis_WedgeL(edgedir(2,i))
      s = Lb-La
      ! Linear blending function (1+Na+Nb)/2
      Lc = (H1Basis_WedgeH(edgedir(1,i)) + H1Basis_WedgeH(edgedir(2,i)))/2
      Lc(0) = Lc(0)+0.5_dp
      CALL H1Basis_dBlendL(nvec, 3, 3, [La, Lb, Lc], G, dG, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi, dPhi)
      CALL H1Basis_dExpand(nvec, 3, pmax(i)-1, G, dG, Phi, dPhi, s, nbasismax, grad, nbasis)
    END DO

    DO i=7,9  ! Vertical edges
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_WedgeL(edgedir(1,i))
      s = H1Basis_WedgeH(edgedir(2,i)) - H1Basis_WedgeH(edgedir(1,i))
      CALL H1Basis_dBlendL(nvec, 3, 1, [La], G, dG, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_PhiTable(nvec, pmax(i), x, Phi, dPhi)
      CALL H1Basis_dExpand(nvec, 3, pmax(i)-1, G, dG, Phi, dPhi, s, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_dWedgeEdgeP

  SUBROUTINE H1Basis_SD_WedgeFaceP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, facedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: facedir

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3), Ld(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,H1Basis_MaxP) :: A, B
    INTEGER :: i
    LOGICAL :: nonpermuted
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    DO i=1,2  ! Triangle faces
      IF (pmax(i) < 3) CYCLE
      La = H1Basis_WedgeL(facedir(1,i))
      Lb = H1Basis_WedgeL(facedir(2,i))
      Lc = H1Basis_WedgeL(facedir(3,i))
      s = Lb-La
      t = 2*Lc
      t(0) = t(0)-1
      ! Linear blending function (1+2*Na)/2
      Ld = H1Basis_WedgeH(facedir(1,i))
      Ld(0) = Ld(0)+0.5_dp
      CALL H1Basis_BlendL(nvec, 4, [La, Lb, Lc, Ld], G, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, x, A)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, y, B)
      CALL H1Basis_Expand2(nvec, pmax(i)-2, pmax(i)-2, .TRUE., G, A, B, nbasismax, fval, nbasis)
    END DO

    DO i=3,5  ! Quadrilateral faces
      IF (pmax(i) < 4) CYCLE
      ! Is the edge from the first to the second node of the face on a triangle?
      nonpermuted = (facedir(1,i) <= 3) .EQV. (facedir(2,i) <= 3)
      La = H1Basis_WedgeL(facedir(1,i))
      IF (nonpermuted) THEN
        Lb = H1Basis_WedgeL(facedir(2,i))
        s = Lb-La
        t = H1Basis_WedgeH(facedir(4,i)) - H1Basis_WedgeH(facedir(1,i))
      ELSE
        Lb = H1Basis_WedgeL(facedir(4,i))
        s = H1Basis_WedgeH(facedir(2,i)) - H1Basis_WedgeH(facedir(1,i))
        t = Lb-La
      END IF
      CALL H1Basis_BlendL(nvec, 2, [La, Lb], G, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      IF (nonpermuted) THEN
        CALL H1Basis_VarPhiTable(nvec, pmax(i)-2, x, A)
        CALL H1Basis_PhiTable(nvec, pmax(i)-2, y, B)
      ELSE
        CALL H1Basis_PhiTable(nvec, pmax(i)-2, x, A)
        CALL H1Basis_VarPhiTable(nvec, pmax(i)-2, y, B)
      END IF
      CALL H1Basis_Expand2(nvec, pmax(i)-3, pmax(i)-3, .TRUE., G, A, B, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_WedgeFaceP

  SUBROUTINE H1Basis_SD_dWedgeFaceP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, facedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: facedir

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3), Ld(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,H1Basis_MaxP) :: A, B, dA, dB
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    INTEGER :: i
    LOGICAL :: nonpermuted
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    DO i=1,2  ! Triangle faces
      IF (pmax(i) < 3) CYCLE
      La = H1Basis_WedgeL(facedir(1,i))
      Lb = H1Basis_WedgeL(facedir(2,i))
      Lc = H1Basis_WedgeL(facedir(3,i))
      s = Lb-La
      t = 2*Lc
      t(0) = t(0)-1
      ! Linear blending function (1+2*Na)/2
      Ld = H1Basis_WedgeH(facedir(1,i))
      Ld(0) = Ld(0)+0.5_dp
      CALL H1Basis_dBlendL(nvec, 3, 4, [La, Lb, Lc, Ld], G, dG, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, x, A, dA)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, y, B, dB)
      CALL H1Basis_dExpand2(nvec, 3, pmax(i)-2, pmax(i)-2, .TRUE., G, dG, A, dA, s, B, dB, &
          t, nbasismax, grad, nbasis)
    END DO

    DO i=3,5  ! Quadrilateral faces
      IF (pmax(i) < 4) CYCLE
      ! Is the edge from the first to the second node of the face on a triangle?
      nonpermuted = (facedir(1,i) <= 3) .EQV. (facedir(2,i) <= 3)
      La = H1Basis_WedgeL(facedir(1,i))
      IF (nonpermuted) THEN
        Lb = H1Basis_WedgeL(facedir(2,i))
        s = Lb-La
        t = H1Basis_WedgeH(facedir(4,i)) - H1Basis_WedgeH(facedir(1,i))
      ELSE
        Lb = H1Basis_WedgeL(facedir(4,i))
        s = H1Basis_WedgeH(facedir(2,i)) - H1Basis_WedgeH(facedir(1,i))
        t = Lb-La
      END IF
      CALL H1Basis_dBlendL(nvec, 3, 2, [La, Lb], G, dG, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      IF (nonpermuted) THEN
        CALL H1Basis_VarPhiTable(nvec, pmax(i)-2, x, A, dA)
        CALL H1Basis_PhiTable(nvec, pmax(i)-2, y, B, dB)
      ELSE
        CALL H1Basis_PhiTable(nvec, pmax(i)-2, x, A, dA)
        CALL H1Basis_VarPhiTable(nvec, pmax(i)-2, y, B, dB)
      END IF
      CALL H1Basis_dExpand2(nvec, 3, pmax(i)-3, pmax(i)-3, .TRUE., G, dG, A, dA, s, B, dB, &
          t, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_dWedgeFaceP

  SUBROUTINE H1Basis_SD_WedgeBubbleP(nvec, u, v, w, pmax, nbasismax, fval, nbasis)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis

    REAL(KIND=dp) :: s(0:3), t(0:3), r(0:3), L1(0:3), L2(0:3), L3(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, z, G, H
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, C
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    IF (pmax < 5) RETURN

    L1 = H1Basis_WedgeL(1)
    L2 = H1Basis_WedgeL(2)
    L3 = H1Basis_WedgeL(3)
    s = L2-L1
    t = 2*L3
    t(0) = t(0)-1
    r = [0,0,0,1]
    CALL H1Basis_BlendL(nvec, 3, [L1, L2, L3], G, u, v, w)
    CALL H1Basis_EvalL(nvec, s, u, v, x, w)
    CALL H1Basis_EvalL(nvec, t, u, v, y, w)
    CALL H1Basis_EvalL(nvec, r, u, v, z, w)
    CALL H1Basis_LegendreTable(nvec, pmax-5, x, A)
    CALL H1Basis_LegendreTable(nvec, pmax-5, y, B)
    CALL H1Basis_PhiTable(nvec, pmax-3, z, C)

    DO i=0,pmax-5
      CALL H1Basis_Factor(nvec, G, A(1,i), H)
      CALL H1Basis_Expand2(nvec, pmax-4-i, pmax-4-i, .TRUE., H, B, C, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_WedgeBubbleP

  SUBROUTINE H1Basis_SD_dWedgeBubbleP(nvec, u, v, w, pmax, nbasismax, grad, nbasis)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis

    REAL(KIND=dp) :: s(0:3), t(0:3), r(0:3), L1(0:3), L2(0:3), L3(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, z, G, H
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, C, dA, dB, dC
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG, dH
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    IF (pmax < 5) RETURN

    L1 = H1Basis_WedgeL(1)
    L2 = H1Basis_WedgeL(2)
    L3 = H1Basis_WedgeL(3)
    s = L2-L1
    t = 2*L3
    t(0) = t(0)-1
    r = [0,0,0,1]
    CALL H1Basis_dBlendL(nvec, 3, 3, [L1, L2, L3], G, dG, u, v, w)
    CALL H1Basis_EvalL(nvec, s, u, v, x, w)
    CALL H1Basis_EvalL(nvec, t, u, v, y, w)
    CALL H1Basis_EvalL(nvec, r, u, v, z, w)
    CALL H1Basis_LegendreTable(nvec, pmax-5, x, A, dA)
    CALL H1Basis_LegendreTable(nvec, pmax-5, y, B, dB)
    CALL H1Basis_PhiTable(nvec, pmax-3, z, C, dC)

    DO i=0,pmax-5
      CALL H1Basis_dFactor(nvec, 3, G, dG, A(1,i), dA(1,i), s, H, dH)
      CALL H1Basis_dExpand2(nvec, 3, pmax-4-i, pmax-4-i, .TRUE., H, dH, B, dB, t, C, dC, &
          r, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_dWedgeBubbleP

! --- end serendipity wedge

  SUBROUTINE H1Basis_WedgeNodalP(nvec, u, v, w, nbasismax, fval, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v,w
    ! Result
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER :: j

    REAL(KIND=dp), PARAMETER :: c = 1D0/4D0, d = 1D0/SQRT(3D0), &
            e = SQRT(3d0)/6D0
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    ELMER_OMP_SIMD
    DO j=1,nvec
      ! Node 1
      fval(j,nbasis+1) = c*(1-u(j)-d*v(j))*(1-w(j))
      ! Node 2
      fval(j,nbasis+2) = c*(1+u(j)-d*v(j))*(1-w(j))
      ! Node 3
      fval(j,nbasis+3) = e*v(j)*(1-w(j))
      ! Node 4
      fval(j,nbasis+4) = c*(1-u(j)-d*v(j))*(1+w(j))
      ! Node 5
      fval(j,nbasis+5) = c*(1+u(j)-d*v(j))*(1+w(j))
      ! Node 6
      fval(j,nbasis+6) = e*v(j)*(1+w(j))
    END DO
    nbasis = nbasis + 6
  END SUBROUTINE H1Basis_WedgeNodalP

  SUBROUTINE H1Basis_dWedgeNodalP(nvec, u, v, w, nbasismax, grad, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v,w
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis

    ! Variables
    INTEGER :: j
    REAL(KIND=dp), PARAMETER :: c = 1D0/4D0, d = 1D0/SQRT(3D0), &
            e = SQRT(3d0)/6D0, f = SQRT(3d0)/12D0
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    ! First coordinate (xi)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,1) = -c*(1-w(j))
      grad(j,nbasis+2,1) =  c*(1-w(j))
      grad(j,nbasis+3,1) =  0
      grad(j,nbasis+4,1) = -c*(1+w(j))
      grad(j,nbasis+5,1) =  c*(1+w(j))
      grad(j,nbasis+6,1) =  0
    END DO

    ! Second coordinate (eta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,2)=  -f*(1-w(j))
      grad(j,nbasis+2,2) = -f*(1-w(j))
      grad(j,nbasis+3,2) =  e*(1-w(j))
      grad(j,nbasis+4,2) = -f*(1+w(j))
      grad(j,nbasis+5,2) = -f*(1+w(j))
      grad(j,nbasis+6,2) =  e*(1+w(j))
    END DO

    ! Third coordinate (zeta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,3) = -c*(1-u(j)-d*v(j))
      grad(j,nbasis+2,3) = -c*(1+u(j)-d*v(j))
      grad(j,nbasis+3,3) = -e*v(j)
      grad(j,nbasis+4,3) =  c*(1-u(j)-d*v(j))
      grad(j,nbasis+5,3) =  c*(1+u(j)-d*v(j))
      grad(j,nbasis+6,3) =  e*v(j)
    END DO
        nbasis = nbasis + 6
  END SUBROUTINE H1Basis_dWedgeNodalP

  !> Barycentric coordinates of the triangles of the wedge
  PURE FUNCTION H1Basis_WedgeL(node) RESULT(L)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: node
    REAL(KIND=dp) :: L(0:3)
    REAL(KIND=dp), PARAMETER :: h = 0.5_dp, d = 1/SQRT(3._dp), z = 0._dp, o = 1._dp

    SELECT CASE(node)
    CASE(1,4)
      L = h*[o,-o,-d,z]
    CASE(2,5)
      L = h*[o,o,-d,z]
    CASE(3,6)
      L = [z,z,d,z]
    CASE DEFAULT
      L = 0
    END SELECT
  END FUNCTION H1Basis_WedgeL

  !> Vertical coordinate of the wedge
  PURE FUNCTION H1Basis_WedgeH(node) RESULT(L)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: node
    REAL(KIND=dp) :: L(0:3)
    REAL(KIND=dp), PARAMETER :: h = 0.5_dp, z = 0._dp

    SELECT CASE(node)
    CASE(1:3)
      L = [z,z,z,-h]
    CASE(4:6)
      L = [z,z,z,h]
    CASE DEFAULT
      L = 0
    END SELECT
  END FUNCTION H1Basis_WedgeH

  SUBROUTINE H1Basis_WedgeEdgeP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    DO i=1,6  ! Triangle edges
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_WedgeL(edgedir(1,i))
      Lb = H1Basis_WedgeL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_BlendN(nvec, 2, edgedir(:,i), fval, G)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi)
      CALL H1Basis_Expand(nvec, pmax(i)-1, G, Phi, nbasismax, fval, nbasis)
    END DO

    DO i=7,9  ! Vertical edges
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_WedgeH(edgedir(1,i))
      Lb = H1Basis_WedgeH(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_BlendN(nvec, 2, edgedir(:,i), fval, G)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi)
      CALL H1Basis_Expand(nvec, pmax(i)-1, G, Phi, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_WedgeEdgeP

  SUBROUTINE H1Basis_dWedgeEdgeP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi, dPhi
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,6) :: N
    INTEGER :: i, nnb
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    nnb = 0; CALL H1Basis_WedgeNodalP(nvec, u, v, w, 6, N, nnb)

    DO i=1,6  ! Triangle edges
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_WedgeL(edgedir(1,i))
      Lb = H1Basis_WedgeL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_dBlendN(nvec, 3, 2, edgedir(:,i), N, nbasismax, grad, G, dG)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi, dPhi)
      CALL H1Basis_dExpand(nvec, 3, pmax(i)-1, G, dG, Phi, dPhi, s, nbasismax, grad, nbasis)
    END DO

    DO i=7,9  ! Vertical edges
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_WedgeH(edgedir(1,i))
      Lb = H1Basis_WedgeH(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_dBlendN(nvec, 3, 2, edgedir(:,i), N, nbasismax, grad, G, dG)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi, dPhi)
      CALL H1Basis_dExpand(nvec, 3, pmax(i)-1, G, dG, Phi, dPhi, s, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dWedgeEdgeP

  SUBROUTINE H1Basis_WedgeFaceP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, facedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: facedir

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3), Ld(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B
    INTEGER :: i
    LOGICAL :: nonpermuted
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    DO i=1,2  ! Triangle faces
      IF (pmax(i) < 3) CYCLE
      La = H1Basis_WedgeL(facedir(1,i))
      Lb = H1Basis_WedgeL(facedir(2,i))
      Lc = H1Basis_WedgeL(facedir(3,i))
      s = Lb-La
      t = 2*Lc
      t(0) = t(0)-1
      ! Linear blending function (1+2*Na)/2
      Ld = H1Basis_WedgeH(facedir(1,i))
      Ld(0) = Ld(0)+0.5_dp
      CALL H1Basis_BlendL(nvec, 4, [La, Lb, Lc, Ld], G, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, x, A)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, y, B)
      CALL H1Basis_Expand2(nvec, pmax(i)-2, pmax(i)-2, .TRUE., G, A, B, nbasismax, fval, nbasis)
    END DO

    DO i=3,5  ! Quadrilateral faces
      IF (pmax(i) < 2) CYCLE
      ! Is the edge from the first to the second node of the face on a triangle?
      nonpermuted = (facedir(1,i) <= 3) .EQV. (facedir(2,i) <= 3)
      La = H1Basis_WedgeL(facedir(1,i))
      IF (nonpermuted) THEN
        Lb = H1Basis_WedgeL(facedir(2,i))
        s = Lb-La
        t = H1Basis_WedgeH(facedir(4,i)) - H1Basis_WedgeH(facedir(1,i))
      ELSE
        Lb = H1Basis_WedgeL(facedir(4,i))
        s = H1Basis_WedgeH(facedir(2,i)) - H1Basis_WedgeH(facedir(1,i))
        t = Lb-La
      END IF
      CALL H1Basis_BlendN(nvec, 2, facedir([1,3],i), fval, G)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-2, x, A)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-2, y, B)
      CALL H1Basis_Expand2(nvec, pmax(i)-1, pmax(i)-1, .FALSE., G, A, B, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_WedgeFaceP

  SUBROUTINE H1Basis_dWedgeFaceP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, facedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: facedir

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3), Ld(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, dA, dB
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,6) :: N
    INTEGER :: i, nnb
    LOGICAL :: nonpermuted
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    nnb = 0; CALL H1Basis_WedgeNodalP(nvec, u, v, w, 6, N, nnb)

    DO i=1,2  ! Triangle faces
      IF (pmax(i) < 3) CYCLE
      La = H1Basis_WedgeL(facedir(1,i))
      Lb = H1Basis_WedgeL(facedir(2,i))
      Lc = H1Basis_WedgeL(facedir(3,i))
      s = Lb-La
      t = 2*Lc
      t(0) = t(0)-1
      ! Linear blending function (1+2*Na)/2
      Ld = H1Basis_WedgeH(facedir(1,i))
      Ld(0) = Ld(0)+0.5_dp
      CALL H1Basis_dBlendL(nvec, 3, 4, [La, Lb, Lc, Ld], G, dG, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, x, A, dA)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, y, B, dB)
      CALL H1Basis_dExpand2(nvec, 3, pmax(i)-2, pmax(i)-2, .TRUE., G, dG, A, dA, s, B, dB, &
          t, nbasismax, grad, nbasis)
    END DO

    DO i=3,5  ! Quadrilateral faces
      IF (pmax(i) < 2) CYCLE
      ! Is the edge from the first to the second node of the face on a triangle?
      nonpermuted = (facedir(1,i) <= 3) .EQV. (facedir(2,i) <= 3)
      La = H1Basis_WedgeL(facedir(1,i))
      IF (nonpermuted) THEN
        Lb = H1Basis_WedgeL(facedir(2,i))
        s = Lb-La
        t = H1Basis_WedgeH(facedir(4,i)) - H1Basis_WedgeH(facedir(1,i))
      ELSE
        Lb = H1Basis_WedgeL(facedir(4,i))
        s = H1Basis_WedgeH(facedir(2,i)) - H1Basis_WedgeH(facedir(1,i))
        t = Lb-La
      END IF
      CALL H1Basis_dBlendN(nvec, 3, 2, facedir([1,3],i), N, nbasismax, grad, G, dG)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-2, x, A, dA)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-2, y, B, dB)
      CALL H1Basis_dExpand2(nvec, 3, pmax(i)-1, pmax(i)-1, .FALSE., G, dG, A, dA, s, B, dB, &
          t, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dWedgeFaceP

  SUBROUTINE H1Basis_WedgeBubbleP(nvec, u, v, w, pmax, nbasismax, fval, nbasis)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis

    REAL(KIND=dp) :: s(0:3), t(0:3), r(0:3), L1(0:3), L2(0:3), L3(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, z, G, H, F
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, C
    INTEGER :: i, j
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    IF (pmax < 3) RETURN

    L1 = H1Basis_WedgeL(1)
    L2 = H1Basis_WedgeL(2)
    L3 = H1Basis_WedgeL(3)
    s = L2-L1
    t = 2*L3
    t(0) = t(0)-1
    r = [0,0,0,1]
    CALL H1Basis_BlendL(nvec, 3, [L1, L2, L3], G, u, v, w)
    CALL H1Basis_EvalL(nvec, s, u, v, x, w)
    CALL H1Basis_EvalL(nvec, t, u, v, y, w)
    CALL H1Basis_EvalL(nvec, r, u, v, z, w)
    CALL H1Basis_LegendreTable(nvec, pmax-3, x, A)
    CALL H1Basis_LegendreTable(nvec, pmax-3, y, B)
    CALL H1Basis_PhiTable(nvec, pmax, z, C)

    DO i=0,pmax-3
      CALL H1Basis_Factor(nvec, G, A(1,i), H)
      DO j=0,pmax-3-i
        CALL H1Basis_Factor(nvec, H, B(1,j), F)
        CALL H1Basis_Expand(nvec, pmax-1, F, C, nbasismax, fval, nbasis)
      END DO
    END DO
  END SUBROUTINE H1Basis_WedgeBubbleP

  SUBROUTINE H1Basis_dWedgeBubbleP(nvec, u, v, w, pmax, nbasismax, grad, nbasis)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis

    REAL(KIND=dp) :: s(0:3), t(0:3), r(0:3), L1(0:3), L2(0:3), L3(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, z, G, H, F
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, C, dA, dB, dC
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG, dH, dF
    INTEGER :: i, j
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    IF (pmax < 3) RETURN

    L1 = H1Basis_WedgeL(1)
    L2 = H1Basis_WedgeL(2)
    L3 = H1Basis_WedgeL(3)
    s = L2-L1
    t = 2*L3
    t(0) = t(0)-1
    r = [0,0,0,1]
    CALL H1Basis_dBlendL(nvec, 3, 3, [L1, L2, L3], G, dG, u, v, w)
    CALL H1Basis_EvalL(nvec, s, u, v, x, w)
    CALL H1Basis_EvalL(nvec, t, u, v, y, w)
    CALL H1Basis_EvalL(nvec, r, u, v, z, w)
    CALL H1Basis_LegendreTable(nvec, pmax-3, x, A, dA)
    CALL H1Basis_LegendreTable(nvec, pmax-3, y, B, dB)
    CALL H1Basis_PhiTable(nvec, pmax, z, C, dC)

    DO i=0,pmax-3
      CALL H1Basis_dFactor(nvec, 3, G, dG, A(1,i), dA(1,i), s, H, dH)
      DO j=0,pmax-3-i
        CALL H1Basis_dFactor(nvec, 3, H, dH, B(1,j), dB(1,j), t, F, dF)
        CALL H1Basis_dExpand(nvec, 3, pmax-1, F, dF, C, dC, r, nbasismax, grad, nbasis)
      END DO
    END DO
  END SUBROUTINE H1Basis_dWedgeBubbleP

!------------------------------------------------------------------------------
!>     Pyramid nodal basis at points (u,v,w)
!------------------------------------------------------------------------------
  SUBROUTINE H1Basis_PyramidNodalP(nvec, u, v, w, nbasismax, fval, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v,w
    ! Result
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER :: j
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: s, sq2 = SQRT(2.0_dp)
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

      ELMER_OMP_SIMD
      DO j=1,nvec
        s = w(j) / sq2
        fval(j,nbasis+1) = (1-u(j)-v(j)-s+u(j)*v(j)/(1-s))/4
        fval(j,nbasis+2) = (1+u(j)-v(j)-s-u(j)*v(j)/(1-s))/4
        fval(j,nbasis+3) = (1+u(j)+v(j)-s+u(j)*v(j)/(1-s))/4
        fval(j,nbasis+4) = (1-u(j)+v(j)-s-u(j)*v(j)/(1-s))/4
        fval(j,nbasis+5) =  s
      END DO
      nbasis = nbasis + 5
    END SUBROUTINE H1Basis_PyramidNodalP

!------------------------------------------------------------------------------
!>     Gradient of pyramids nodal basis at point (u,v,w)
!------------------------------------------------------------------------------
  SUBROUTINE H1Basis_dPyramidNodalP(nvec, u, v, w, nbasismax, grad, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v,w
    ! Result
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER :: j
    REAL(KIND=dp) :: s, sq2=SQRT(2.0_dp), sq42=4*SQRT(2._dp)
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64

      ELMER_OMP_SIMD
      DO j=1,nvec
        s = v(j)/(1-w(j)/sq2)
        grad(j,nbasis+1,1) = (-1 + s)/4
        grad(j,nbasis+2,1) = ( 1 - s)/4
        grad(j,nbasis+3,1) = ( 1 + s)/4
        grad(j,nbasis+4,1) = (-1 - s)/4
        grad(j,nbasis+5,1) = 0
      END DO

      ELMER_OMP_SIMD
      DO j=1,nvec
        s = u(j)/(1-w(j)/sq2)
        grad(j,nbasis+1,2) = (-1 + s)/4
        grad(j,nbasis+2,2) = (-1 - s)/4
        grad(j,nbasis+3,2) = ( 1 + s)/4
        grad(j,nbasis+4,2) = ( 1 - s)/4
        grad(j,nbasis+5,2) = 0
      END DO

      ELMER_OMP_SIMD
      DO j=1,nvec
        s = u(j)*v(j)/(1-w(j)/sq2)**2
        grad(j,nbasis+1,3) = (-1 + s)/sq42
        grad(j,nbasis+2,3) = (-1 - s)/sq42
        grad(j,nbasis+3,3) = (-1 + s)/sq42
        grad(j,nbasis+4,3) = (-1 - s)/sq42
        grad(j,nbasis+5,3) = 1/sq2
      END DO
      nbasis = nbasis + 5
  END SUBROUTINE H1Basis_dPyramidnodalP

    ! Define affine coordinates for pyramid square face
  !> Affine coordinates of the square face of the pyramid
  PURE FUNCTION H1Basis_PyramidL(node) RESULT(L)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: node
    REAL(KIND=dp) :: L(0:3)
    REAL(KIND=dp), PARAMETER :: h = 0.5_dp, z = 0._dp, o = 1._dp

    SELECT CASE(node)
    CASE(1)
      L = [o,-h,-h,z]
    CASE(2)
      L = [o,h,-h,z]
    CASE(3)
      L = [o,h,h,z]
    CASE(4)
      L = [o,-h,h,z]
    CASE DEFAULT
      L = 0
    END SELECT
  END FUNCTION H1Basis_PyramidL

  !> Affine coordinates of the triangle faces of the pyramid
  PURE FUNCTION H1Basis_PyramidTL(node) RESULT(L)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: node
    REAL(KIND=dp) :: L(0:3)
    REAL(KIND=dp), PARAMETER :: h = 0.5_dp, a = 1/SQRT(2._dp), z = 0._dp, o = 1._dp

    SELECT CASE(node)
    CASE(1)
      L = [o,-h,-h,-h*a]
    CASE(2)
      L = [o,h,-h,-h*a]
    CASE(3)
      L = [o,h,h,-h*a]
    CASE(4)
      L = [o,-h,h,-h*a]
    CASE(5)
      L = [z,z,z,a]
    CASE DEFAULT
      L = 0
    END SELECT
  END FUNCTION H1Basis_PyramidTL

  SUBROUTINE H1Basis_PyramidEdgeP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    DO i=1,4  ! Edges of the square face
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_PyramidL(edgedir(1,i))
      Lb = H1Basis_PyramidL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_BlendN(nvec, 2, edgedir(:,i), fval, G)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi)
      CALL H1Basis_Expand(nvec, pmax(i)-1, G, Phi, nbasismax, fval, nbasis)
    END DO

    DO i=5,8  ! Edges to the apex
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_PyramidTL(edgedir(1,i))
      Lb = H1Basis_PyramidTL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_BlendN(nvec, 2, edgedir(:,i), fval, G)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi)
      CALL H1Basis_Expand(nvec, pmax(i)-1, G, Phi, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_PyramidEdgeP

  SUBROUTINE H1Basis_dPyramidEdgeP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi, dPhi
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,5) :: N
    INTEGER :: i, nnb
!!!!DIR$ ASSUME_ALIGNED u:64, v:64, w:64

    nnb = 0; CALL H1Basis_PyramidNodalP(nvec, u, v, w, 5, N, nnb)

    DO i=1,4  ! Edges of the square face
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_PyramidL(edgedir(1,i))
      Lb = H1Basis_PyramidL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_dBlendN(nvec, 3, 2, edgedir(:,i), N, nbasismax, grad, G, dG)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi, dPhi)
      CALL H1Basis_dExpand(nvec, 3, pmax(i)-1, G, dG, Phi, dPhi, s, nbasismax, grad, nbasis)
    END DO

    DO i=5,8  ! Edges to the apex
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_PyramidTL(edgedir(1,i))
      Lb = H1Basis_PyramidTL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_dBlendN(nvec, 3, 2, edgedir(:,i), N, nbasismax, grad, G, dG)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi, dPhi)
      CALL H1Basis_dExpand(nvec, 3, pmax(i)-1, G, dG, Phi, dPhi, s, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dPyramidEdgeP

  SUBROUTINE H1Basis_PyramidFaceP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, facedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: facedir

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    ! Square face
    i = 1
    La = H1Basis_PyramidL(facedir(1,i))
    Lb = H1Basis_PyramidL(facedir(2,i))
    Lc = H1Basis_PyramidL(facedir(4,i))
    s = Lb-La
    t = Lc-La
    CALL H1Basis_BlendN(nvec, 2, facedir([1,3],i), fval, G)
    CALL H1Basis_EvalL(nvec, s, u, v, x, w)
    CALL H1Basis_EvalL(nvec, t, u, v, y, w)
    CALL H1Basis_LegendreTable(nvec, pmax(i)-2, x, A)
    CALL H1Basis_LegendreTable(nvec, pmax(i)-2, y, B)
    CALL H1Basis_Expand2(nvec, pmax(i)-1, pmax(i)-1, .FALSE., G, A, B, nbasismax, fval, nbasis)

    DO i=2,5  ! Triangle faces
      IF (pmax(i) < 3) CYCLE
      La = H1Basis_PyramidTL(facedir(1,i))
      Lb = H1Basis_PyramidTL(facedir(2,i))
      Lc = H1Basis_PyramidTL(facedir(3,i))
      s = Lb-La
      t = 2*Lc
      t(0) = t(0)-1
      CALL H1Basis_BlendN(nvec, 3, facedir(1:3,i), fval, G)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, x, A)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, y, B)
      CALL H1Basis_Expand2(nvec, pmax(i)-2, pmax(i)-2, .TRUE., G, A, B, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_PyramidFaceP

  SUBROUTINE H1Basis_dPyramidFaceP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, facedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: facedir

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, dA, dB
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,5) :: N
    INTEGER :: i, nnb
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64

    nnb = 0; CALL H1Basis_PyramidNodalP(nvec, u, v, w, 5, N, nnb)

    ! Square face
    i = 1
    La = H1Basis_PyramidL(facedir(1,i))
    Lb = H1Basis_PyramidL(facedir(2,i))
    Lc = H1Basis_PyramidL(facedir(4,i))
    s = Lb-La
    t = Lc-La
    CALL H1Basis_dBlendN(nvec, 3, 2, facedir([1,3],i), N, nbasismax, grad, G, dG)
    CALL H1Basis_EvalL(nvec, s, u, v, x, w)
    CALL H1Basis_EvalL(nvec, t, u, v, y, w)
    CALL H1Basis_LegendreTable(nvec, pmax(i)-2, x, A, dA)
    CALL H1Basis_LegendreTable(nvec, pmax(i)-2, y, B, dB)
    CALL H1Basis_dExpand2(nvec, 3, pmax(i)-1, pmax(i)-1, .FALSE., G, dG, A, dA, s, B, dB, t, &
        nbasismax, grad, nbasis)

    DO i=2,5  ! Triangle faces
      IF (pmax(i) < 3) CYCLE
      La = H1Basis_PyramidTL(facedir(1,i))
      Lb = H1Basis_PyramidTL(facedir(2,i))
      Lc = H1Basis_PyramidTL(facedir(3,i))
      s = Lb-La
      t = 2*Lc
      t(0) = t(0)-1
      CALL H1Basis_dBlendN(nvec, 3, 3, facedir(1:3,i), N, nbasismax, grad, G, dG)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, x, A, dA)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-3, y, B, dB)
      CALL H1Basis_dExpand2(nvec, 3, pmax(i)-2, pmax(i)-2, .TRUE., G, dG, A, dA, s, B, dB, &
          t, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dPyramidFaceP

  SUBROUTINE H1Basis_PyramidBubbleP(nvec, u, v, w, pmax, nbasismax, fval, nbasis)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis

    REAL(KIND=dp) :: s(0:3), t(0:3), r(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, z, G, H
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, C
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    IF (pmax < 3) RETURN

    s = [0,1,0,0]
    t = [0,0,1,0]
    r = [-1._dp, 0._dp, 0._dp, SQRT(2._dp)]
    CALL H1Basis_BlendN(nvec, 3, [1,3,5], fval, G)
    CALL H1Basis_EvalL(nvec, s, u, v, x, w)
    CALL H1Basis_EvalL(nvec, t, u, v, y, w)
    CALL H1Basis_EvalL(nvec, r, u, v, z, w)
    CALL H1Basis_LegendreTable(nvec, pmax-3, x, A)
    CALL H1Basis_LegendreTable(nvec, pmax-3, y, B)
    CALL H1Basis_LegendreTable(nvec, pmax-3, z, C)

    DO i=0,pmax-3
      CALL H1Basis_Factor(nvec, G, A(1,i), H)
      CALL H1Basis_Expand2(nvec, pmax-2-i, pmax-2-i, .TRUE., H, B, C, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_PyramidBubbleP

  SUBROUTINE H1Basis_dPyramidBubbleP(nvec, u, v, w, pmax, nbasismax, grad, nbasis)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis

    REAL(KIND=dp) :: s(0:3), t(0:3), r(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, z, G, H
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, C, dA, dB, dC
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG, dH
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,5) :: N
    INTEGER :: i, nnb
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64

    IF (pmax < 3) RETURN

    nnb = 0; CALL H1Basis_PyramidNodalP(nvec, u, v, w, 5, N, nnb)
    s = [0,1,0,0]
    t = [0,0,1,0]
    r = [-1._dp, 0._dp, 0._dp, SQRT(2._dp)]
    CALL H1Basis_dBlendN(nvec, 3, 3, [1,3,5], N, nbasismax, grad, G, dG)
    CALL H1Basis_EvalL(nvec, s, u, v, x, w)
    CALL H1Basis_EvalL(nvec, t, u, v, y, w)
    CALL H1Basis_EvalL(nvec, r, u, v, z, w)
    CALL H1Basis_LegendreTable(nvec, pmax-3, x, A, dA)
    CALL H1Basis_LegendreTable(nvec, pmax-3, y, B, dB)
    CALL H1Basis_LegendreTable(nvec, pmax-3, z, C, dC)

    DO i=0,pmax-3
      CALL H1Basis_dFactor(nvec, 3, G, dG, A(1,i), dA(1,i), s, H, dH)
      CALL H1Basis_dExpand2(nvec, 3, pmax-2-i, pmax-2-i, .TRUE., H, dH, B, dB, t, C, dC, &
          r, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dPyramidBubbleP

  SUBROUTINE H1Basis_BrickNodal(nvec, u, v, w, nbasismax, fval, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v,w
    INTEGER, INTENT(IN) :: nbasismax
    ! Variables
    REAL(KIND=dp) :: fval(VECTOR_BLOCK_LENGTH,nbasismax)
    INTEGER, INTENT(INOUT) :: nbasis

    REAL(Kind=dp), PARAMETER :: c = 1D0/8D0
    INTEGER :: j
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    ELMER_OMP_SIMD
    DO j=1,nvec
      ! Node 1
      fval(j,nbasis+1) = c*(1-u(j))*(1-v(j))*(1-w(j))
      ! Node 2
      fval(j,nbasis+2) = c*(1+u(j))*(1-v(j))*(1-w(j))
      ! Node 3
      fval(j,nbasis+3) = c*(1+u(j))*(1+v(j))*(1-w(j))
      ! Node 4
      fval(j,nbasis+4) = c*(1-u(j))*(1+v(j))*(1-w(j))
      ! Node 5
      fval(j,nbasis+5) = c*(1-u(j))*(1-v(j))*(1+w(j))
      ! Node 6
      fval(j,nbasis+6) = c*(1+u(j))*(1-v(j))*(1+w(j))
      ! Node 7
      fval(j,nbasis+7) = c*(1+u(j))*(1+v(j))*(1+w(j))
      ! Node 8
      fval(j,nbasis+8) = c*(1-u(j))*(1+v(j))*(1+w(j))
    END DO
    nbasis = nbasis + 8
  END SUBROUTINE H1Basis_BrickNodal

  SUBROUTINE H1Basis_dBrickNodal(nvec, u, v, w, nbasismax, grad, nbasis)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v,w
    INTEGER, INTENT(IN) :: nbasismax
    ! Variables
    REAL(Kind=dp) :: grad(VECTOR_BLOCK_LENGTH,nbasismax,3)
    INTEGER, INTENT(INOUT) :: nbasis
    REAL(Kind=dp), PARAMETER :: c = 1D0/8D0
    INTEGER :: j
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    ! First coordinate (xi)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,1) = -c*(1-v(j))*(1-w(j))
      grad(j,nbasis+2,1) =  c*(1-v(j))*(1-w(j))
      grad(j,nbasis+3,1) =  c*(1+v(j))*(1-w(j))
      grad(j,nbasis+4,1) = -c*(1+v(j))*(1-w(j))
      grad(j,nbasis+5,1) = -c*(1-v(j))*(1+w(j))
      grad(j,nbasis+6,1) =  c*(1-v(j))*(1+w(j))
      grad(j,nbasis+7,1) =  c*(1+v(j))*(1+w(j))
      grad(j,nbasis+8,1) = -c*(1+v(j))*(1+w(j))
    END DO

    ! Second coordinate (eta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,2) = -c*(1-u(j))*(1-w(j))
      grad(j,nbasis+2,2) = -c*(1+u(j))*(1-w(j))
      grad(j,nbasis+3,2) =  c*(1+u(j))*(1-w(j))
      grad(j,nbasis+4,2) =  c*(1-u(j))*(1-w(j))
      grad(j,nbasis+5,2) = -c*(1-u(j))*(1+w(j))
      grad(j,nbasis+6,2) = -c*(1+u(j))*(1+w(j))
      grad(j,nbasis+7,2) =  c*(1+u(j))*(1+w(j))
      grad(j,nbasis+8,2) =  c*(1-u(j))*(1+w(j))
    END DO

    ! Third coordinate (zeta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,nbasis+1,3) = -c*(1-u(j))*(1-v(j))
      grad(j,nbasis+2,3) = -c*(1+u(j))*(1-v(j))
      grad(j,nbasis+3,3) = -c*(1+u(j))*(1+v(j))
      grad(j,nbasis+4,3) = -c*(1-u(j))*(1+v(j))
      grad(j,nbasis+5,3) =  c*(1-u(j))*(1-v(j))
      grad(j,nbasis+6,3) =  c*(1+u(j))*(1-v(j))
      grad(j,nbasis+7,3) =  c*(1+u(j))*(1+v(j))
      grad(j,nbasis+8,3) =  c*(1-u(j))*(1+v(j))
    END DO
        nbasis = nbasis + 8
  END SUBROUTINE H1Basis_dBrickNodal

  !> Affine coordinates of the brick
  PURE FUNCTION H1Basis_BrickL(node) RESULT(L)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: node
    REAL(KIND=dp) :: L(0:3)
    REAL(KIND=dp), PARAMETER :: h = 0.5_dp, o = 1._dp

    SELECT CASE(node)
    CASE(1)
      L = h*[3*o,-o,-o,-o]
    CASE(2)
      L = h*[3*o,o,-o,-o]
    CASE(3)
      L = h*[3*o,o,o,-o]
    CASE(4)
      L = h*[3*o,-o,o,-o]
    CASE(5)
      L = h*[3*o,-o,-o,o]
    CASE(6)
      L = h*[3*o,o,-o,o]
    CASE(7)
      L = h*[3*o,o,o,o]
    CASE(8)
      L = h*[3*o,-o,o,o]
    CASE DEFAULT
      L = 0
    END SELECT
  END FUNCTION H1Basis_BrickL

  !> Affine functions, the product of which is the bilinear blending function
  !> (times four) of the given edge of the brick
  PURE SUBROUTINE H1Basis_BrickEdgeL(edge, La, Lb)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: edge
    REAL(KIND=dp), INTENT(OUT) :: La(0:3), Lb(0:3)

    La = [1,0,0,0]
    Lb = [1,0,0,0]
    SELECT CASE(edge)
    CASE(1,3,5,7)
      La(2) = MERGE(-1, 1, edge==1 .OR. edge==5)
    CASE(2,4,6,8)
      La(1) = MERGE(-1, 1, edge==4 .OR. edge==8)
    CASE(9:12)
      La(1) = MERGE(-1, 1, edge==9 .OR. edge==12)
      Lb(2) = MERGE(-1, 1, edge<=10)
    END SELECT
    IF (edge <= 8) Lb(3) = MERGE(-1, 1, edge<=4)
  END SUBROUTINE H1Basis_BrickEdgeL

! --- start serendipity brick

  SUBROUTINE H1Basis_SD_BrickEdgeP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    DO i=1,12
      IF (pmax(i) < 2) CYCLE
      s = H1Basis_BrickL(edgedir(2,i)) - H1Basis_BrickL(edgedir(1,i))
      CALL H1Basis_BrickEdgeL(i, La, Lb)
      La = La/4
      CALL H1Basis_BlendL(nvec, 2, [La, Lb], G, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_PhiTable(nvec, pmax(i), x, Phi)
      CALL H1Basis_Expand(nvec, pmax(i)-1, G, Phi, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_BrickEdgeP

  SUBROUTINE H1Basis_SD_dBrickEdgeP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi, dPhi
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    DO i=1,12
      IF (pmax(i) < 2) CYCLE
      s = H1Basis_BrickL(edgedir(2,i)) - H1Basis_BrickL(edgedir(1,i))
      CALL H1Basis_BrickEdgeL(i, La, Lb)
      La = La/4
      CALL H1Basis_dBlendL(nvec, 3, 2, [La, Lb], G, dG, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_PhiTable(nvec, pmax(i), x, Phi, dPhi)
      CALL H1Basis_dExpand(nvec, 3, pmax(i)-1, G, dG, Phi, dPhi, s, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_dBrickEdgeP

  SUBROUTINE H1Basis_SD_BrickFaceP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, facedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: facedir

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3), Ld(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: A, B
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    DO i=1,6
      IF (pmax(i) < 4) CYCLE
      La = H1Basis_BrickL(facedir(1,i))
      Lb = H1Basis_BrickL(facedir(2,i))
      Lc = H1Basis_BrickL(facedir(3,i))
      Ld = H1Basis_BrickL(facedir(4,i))
      s = Lb-La
      t = Ld-La
      ! Linear blending function (La+Lb+Lc+Ld)/4-1
      Lc = (La+Lb+Lc+Ld)/4
      Lc(0) = Lc(0)-1
      CALL H1Basis_BlendL(nvec, 1, [Lc], G, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_PhiTable(nvec, pmax(i)-2, x, A)
      CALL H1Basis_PhiTable(nvec, pmax(i)-2, y, B)
      CALL H1Basis_Expand2(nvec, pmax(i)-3, pmax(i)-3, .TRUE., G, A, B, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_BrickFaceP

  SUBROUTINE H1Basis_SD_dBrickFaceP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, facedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: facedir

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3), Lb(0:3), Lc(0:3), Ld(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: A, B, dA, dB
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    DO i=1,6
      IF (pmax(i) < 4) CYCLE
      La = H1Basis_BrickL(facedir(1,i))
      Lb = H1Basis_BrickL(facedir(2,i))
      Lc = H1Basis_BrickL(facedir(3,i))
      Ld = H1Basis_BrickL(facedir(4,i))
      s = Lb-La
      t = Ld-La
      ! Linear blending function (La+Lb+Lc+Ld)/4-1
      Lc = (La+Lb+Lc+Ld)/4
      Lc(0) = Lc(0)-1
      CALL H1Basis_dBlendL(nvec, 3, 1, [Lc], G, dG, u, v, w)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_PhiTable(nvec, pmax(i)-2, x, A, dA)
      CALL H1Basis_PhiTable(nvec, pmax(i)-2, y, B, dB)
      CALL H1Basis_dExpand2(nvec, 3, pmax(i)-3, pmax(i)-3, .TRUE., G, dG, A, dA, s, B, dB, &
          t, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_SD_dBrickFaceP

  !> Ordering of the serendipity brick bubbles Phi(i)*Phi(j)*Phi(k), i,j,k >= 2,
  !> i+j+k <= pmax. They are listed by total degree s = i+j+k, so that every
  !> complete set (1,4,10,20,... functions = getBubbleDOFs) is the same as
  !> before. Within one total degree the most balanced ones (smallest
  !> max(i,j,k)) come first and then lexicographically in (i,j).
  !>
  !> The order within a total degree matters only when the bubble set is
  !> truncated ("b:N" with N not one of the full counts). Balanced-first makes
  !> "b:7" = Phi{2,3}^3 minus Phi3*Phi3*Phi3 = bubble*{1,x,y,z,xy,xz,yz}, which
  !> spans the gradient of any trilinear function; the bubble-condensation of
  !> an equal-order Q1/Q1 flow element then controls the elementwise pressure
  !> gradient fully and the 3D checkerboard pressure mode (gradient odd in two
  !> coordinates) can not survive, unlike with "b:4".
  !>
  !> NOTE: getBubbleDOFs is the count of the complete set and
  !> getBubbleMaxDegree1D its extent along one axis (both in PElementMaps).
  PURE SUBROUTINE H1Basis_SD_BrickBubbleIndices(pmax, nmax, ind, n)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: pmax   !< Total degree of the complete set
    INTEGER, INTENT(IN) :: nmax   !< Maximum number of indices to return
    INTEGER, INTENT(OUT) :: ind(3,nmax)
    INTEGER, INTENT(OUT) :: n

    INTEGER :: s, m, i, j, k

    n = 0
    DO s=6,pmax
      DO m=(s+2)/3,s-4
        DO i=2,m
          DO j=2,m
            k = s-i-j
            IF (k < 2 .OR. k > m) CYCLE
            IF (MAX(i,j,k) /= m) CYCLE
            IF (n >= nmax) RETURN
            n = n + 1
            ind(1,n) = i
            ind(2,n) = j
            ind(3,n) = k
          END DO
        END DO
      END DO
    END DO
  END SUBROUTINE H1Basis_SD_BrickBubbleIndices

  !> Number of brick bubbles to evaluate: the complete set of total degree pmax
  !> unless nbubmax (if given) or the space left in the work array is smaller.
  PURE FUNCTION H1Basis_BubbleCount(nfull, nbasis, nbasismax, nbubmax) RESULT(nb)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nfull, nbasis, nbasismax
    INTEGER, INTENT(IN), OPTIONAL :: nbubmax
    INTEGER :: nb

    nb = MAX(0, MIN(nfull, nbasismax-nbasis))
    IF (PRESENT(nbubmax)) nb = MIN(nb, nbubmax)
  END FUNCTION H1Basis_BubbleCount

  SUBROUTINE H1Basis_SD_BrickBubbleP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, nbubmax)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, INTENT(IN), OPTIONAL :: nbubmax  !< Evaluate at most this many bubbles

    INTEGER :: ind(3,(H1Basis_MaxP-3)*(H1Basis_MaxP-4)*(H1Basis_MaxP-5)/6)
    INTEGER :: i, j, k, l, m, q, nb, nmax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: A, B, C
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    IF (pmax < 6) RETURN

    ! Bubbles in the order of H1Basis_SD_BrickBubbleIndices
    CALL H1Basis_CheckDegree(pmax)
    nmax = H1Basis_BubbleCount((pmax-3)*(pmax-4)*(pmax-5)/6, nbasis, nbasismax, nbubmax)
    CALL H1Basis_SD_BrickBubbleIndices(pmax, nmax, ind, nb)
    IF (nb <= 0) RETURN

    ! Tabulate only the degrees needed
    m = MAXVAL(ind(:,1:nb))
    CALL H1Basis_PhiTable(nvec, m, u, A)
    CALL H1Basis_PhiTable(nvec, m, v, B)
    CALL H1Basis_PhiTable(nvec, m, w, C)
    DO q=1,nb
      i = ind(1,q); j = ind(2,q); k = ind(3,q)
      ELMER_OMP_SIMD
      DO l=1,nvec
        fval(l,nbasis+q) = A(l,i)*B(l,j)*C(l,k)
      END DO
    END DO
    nbasis = nbasis+nb
  END SUBROUTINE H1Basis_SD_BrickBubbleP

  SUBROUTINE H1Basis_SD_dBrickBubbleP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, nbubmax)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, INTENT(IN), OPTIONAL :: nbubmax  !< Evaluate at most this many bubbles

    INTEGER :: ind(3,(H1Basis_MaxP-3)*(H1Basis_MaxP-4)*(H1Basis_MaxP-5)/6)
    INTEGER :: i, j, k, l, m, q, nb, nmax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: A, B, C, dA, dB, dC
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    IF (pmax < 6) RETURN

    ! Bubbles in the order of H1Basis_SD_BrickBubbleIndices
    CALL H1Basis_CheckDegree(pmax)
    nmax = H1Basis_BubbleCount((pmax-3)*(pmax-4)*(pmax-5)/6, nbasis, nbasismax, nbubmax)
    CALL H1Basis_SD_BrickBubbleIndices(pmax, nmax, ind, nb)
    IF (nb <= 0) RETURN

    ! Tabulate only the degrees needed
    m = MAXVAL(ind(:,1:nb))
    CALL H1Basis_PhiTable(nvec, m, u, A, dA)
    CALL H1Basis_PhiTable(nvec, m, v, B, dB)
    CALL H1Basis_PhiTable(nvec, m, w, C, dC)
    DO q=1,nb
      i = ind(1,q); j = ind(2,q); k = ind(3,q)
      ELMER_OMP_SIMD
      DO l=1,nvec
        grad(l,nbasis+q,1) = dA(l,i)*B(l,j)*C(l,k)
        grad(l,nbasis+q,2) = A(l,i)*dB(l,j)*C(l,k)
        grad(l,nbasis+q,3) = A(l,i)*B(l,j)*dC(l,k)
      END DO
    END DO
    nbasis = nbasis+nb
  END SUBROUTINE H1Basis_SD_dBrickBubbleP

! --- end serendipity brick

  SUBROUTINE H1Basis_BrickEdgeP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    DO i=1,12
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_BrickL(edgedir(1,i))
      Lb = H1Basis_BrickL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_BlendN(nvec, 2, edgedir(:,i), fval, G)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi)
      CALL H1Basis_Expand(nvec, pmax(i)-1, G, Phi, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_BrickEdgeP

  SUBROUTINE H1Basis_dBrickEdgeP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, edgedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: edgedir

    REAL(KIND=dp) :: La(0:3), Lb(0:3), s(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: Phi, dPhi
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,8) :: N
    INTEGER :: i, nnb
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    nnb = 0; CALL H1Basis_BrickNodal(nvec, u, v, w, 8, N, nnb)

    DO i=1,12
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_BrickL(edgedir(1,i))
      Lb = H1Basis_BrickL(edgedir(2,i))
      s = Lb-La
      CALL H1Basis_dBlendN(nvec, 3, 2, edgedir(:,i), N, nbasismax, grad, G, dG)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_VarPhiTable(nvec, pmax(i), x, Phi, dPhi)
      CALL H1Basis_dExpand(nvec, 3, pmax(i)-1, G, dG, Phi, dPhi, s, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dBrickEdgeP

  SUBROUTINE H1Basis_BrickFaceP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, facedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: facedir

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B
    INTEGER :: i
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    DO i=1,6
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_BrickL(facedir(1,i))
      s = H1Basis_BrickL(facedir(2,i)) - La
      t = H1Basis_BrickL(facedir(4,i)) - La
      CALL H1Basis_BlendN(nvec, 2, facedir([1,3],i), fval, G)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-2, x, A)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-2, y, B)
      CALL H1Basis_Expand2(nvec, pmax(i)-1, pmax(i)-1, .FALSE., G, A, B, nbasismax, fval, nbasis)
    END DO
  END SUBROUTINE H1Basis_BrickFaceP

  SUBROUTINE H1Basis_dBrickFaceP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, facedir)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, DIMENSION(:) CONTIG, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, DIMENSION(:,:) CONTIG, INTENT(IN) :: facedir

    REAL(KIND=dp) :: s(0:3), t(0:3), La(0:3)
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH) :: x, y, G
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,0:H1Basis_MaxP) :: A, B, dA, dB
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,3) :: dG
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,8) :: N
    INTEGER :: i, nnb
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    nnb = 0; CALL H1Basis_BrickNodal(nvec, u, v, w, 8, N, nnb)

    DO i=1,6
      IF (pmax(i) < 2) CYCLE
      La = H1Basis_BrickL(facedir(1,i))
      s = H1Basis_BrickL(facedir(2,i)) - La
      t = H1Basis_BrickL(facedir(4,i)) - La
      CALL H1Basis_dBlendN(nvec, 3, 2, facedir([1,3],i), N, nbasismax, grad, G, dG)
      CALL H1Basis_EvalL(nvec, s, u, v, x, w)
      CALL H1Basis_EvalL(nvec, t, u, v, y, w)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-2, x, A, dA)
      CALL H1Basis_LegendreTable(nvec, pmax(i)-2, y, B, dB)
      CALL H1Basis_dExpand2(nvec, 3, pmax(i)-1, pmax(i)-1, .FALSE., G, dG, A, dA, s, B, dB, &
          t, nbasismax, grad, nbasis)
    END DO
  END SUBROUTINE H1Basis_dBrickFaceP

  SUBROUTINE H1Basis_BrickBubbleP(nvec, u, v, w, pmax, nbasismax, fval, nbasis, nbubmax)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, INTENT(IN), OPTIONAL :: nbubmax  !< Evaluate at most this many bubbles

    INTEGER :: i, j, k, l, mi, mj, mk, nb, nlast
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: A, B, C
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, fval:64

    nb = H1Basis_BubbleCount(MAX(0,pmax-1)**3, nbasis, nbasismax, nbubmax)
    nlast = nbasis+nb
    IF (nb <= 0) RETURN

    ! Tabulate only the degrees needed
    mk = MIN(pmax, nb+1)
    mj = MIN(pmax, 2+(nb-1)/(pmax-1))
    mi = MIN(pmax, 2+(nb-1)/(pmax-1)**2)
    CALL H1Basis_PhiTable(nvec, mi, u, A)
    CALL H1Basis_PhiTable(nvec, mj, v, B)
    CALL H1Basis_PhiTable(nvec, mk, w, C)
    DO i=2,pmax
      DO j=2,pmax
        DO k=2,pmax
          IF (nbasis >= nlast) RETURN
          nbasis = nbasis+1
          ELMER_OMP_SIMD
          DO l=1,nvec
            fval(l,nbasis) = A(l,i)*B(l,j)*C(l,k)
          END DO
        END DO
      END DO
    END DO
  END SUBROUTINE H1Basis_BrickBubbleP

  SUBROUTINE H1Basis_dBrickBubbleP(nvec, u, v, w, pmax, nbasismax, grad, nbasis, nbubmax)
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nvec
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u, v, w
    INTEGER, INTENT(IN) :: pmax
    INTEGER, INTENT(IN) :: nbasismax
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER, INTENT(INOUT) :: nbasis
    INTEGER, INTENT(IN), OPTIONAL :: nbubmax  !< Evaluate at most this many bubbles

    INTEGER :: i, j, k, l, mi, mj, mk, nb, nlast
    REAL(KIND=dp), DIMENSION(VECTOR_BLOCK_LENGTH,2:H1Basis_MaxP) :: A, B, C, dA, dB, dC
!DIR$ ASSUME_ALIGNED u:64, v:64, w:64, grad:64

    nb = H1Basis_BubbleCount(MAX(0,pmax-1)**3, nbasis, nbasismax, nbubmax)
    nlast = nbasis+nb
    IF (nb <= 0) RETURN

    ! Tabulate only the degrees needed
    mk = MIN(pmax, nb+1)
    mj = MIN(pmax, 2+(nb-1)/(pmax-1))
    mi = MIN(pmax, 2+(nb-1)/(pmax-1)**2)
    CALL H1Basis_PhiTable(nvec, mi, u, A, dA)
    CALL H1Basis_PhiTable(nvec, mj, v, B, dB)
    CALL H1Basis_PhiTable(nvec, mk, w, C, dC)
    DO i=2,pmax
      DO j=2,pmax
        DO k=2,pmax
          IF (nbasis >= nlast) RETURN
          nbasis = nbasis+1
          ELMER_OMP_SIMD
          DO l=1,nvec
            grad(l,nbasis,1) = dA(l,i)*B(l,j)*C(l,k)
            grad(l,nbasis,2) = A(l,i)*dB(l,j)*C(l,k)
            grad(l,nbasis,3) = A(l,i)*B(l,j)*dC(l,k)
          END DO
        END DO
      END DO
    END DO
  END SUBROUTINE H1Basis_dBrickBubbleP

  ! To be deprecated

  ! WARNING: this is not a barycentric triangle
  SUBROUTINE H1Basis_TriangleNodal(nvec, u, v, nbasismax, fval)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v
    INTEGER, INTENT(IN) :: nbasismax
    ! Variables
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER :: j

    ELMER_OMP_SIMD
    DO j=1,nvec
      ! Node 1
      fval(j,1) = 1-u(j)-v(j)
      ! Node 2
      fval(j,2) = u(j)
      ! Node 3
      fval(j,3) = v(j)
    END DO
  END SUBROUTINE H1Basis_TriangleNodal

  ! WARNING: this is not a barycentric triangle
  SUBROUTINE H1Basis_dTriangleNodal(nvec, u, v, nbasismax, grad)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v
    INTEGER, INTENT(IN) :: nbasismax
    ! Variables
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER :: j

    ! First coordinate (xi)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,1,1) = -1
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,2,1) =  1
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,3,1) =  0
    END DO

    ! Second coordinate (eta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,1,2) = -1
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,2,2) =  0
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,3,2) =  1
    END DO
  END SUBROUTINE H1Basis_dTriangleNodal

  ! WARNING: this is not a barycentric tetra
  SUBROUTINE H1Basis_TetraNodal(nvec, u, v, w, nbasismax, fval)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v,w
    INTEGER, INTENT(IN) :: nbasismax
    ! Variables
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    INTEGER :: j

    ELMER_OMP_SIMD
    DO j=1,nvec
      ! Node 1
      fval(j,1) = 1-u(j)-v(j)-w(j)
      ! Node 2
      fval(j,2) = u(j)
      ! Node 3
      fval(j,3) = v(j)
      ! Node 4
      fval(j,4) = w(j)
    END DO
  END SUBROUTINE H1Basis_TetraNodal

  ! WARNING: this is not a barycentric tetra
  SUBROUTINE H1Basis_dTetraNodal(nvec, u, v, w, nbasismax, grad)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v,w
    INTEGER, INTENT(IN) :: nbasismax
    ! Variables
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    INTEGER :: j

    ! First coordinate (xi)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,1,1) = -1
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,2,1) =  1
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,3,1) =  0
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,4,1) =  0
    END DO

    ! Second coordinate (eta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,1,2) = -1
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,2,2) =  0
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,3,2) =  1
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,4,2) =  0
    END DO

    ! Third coordinate (zeta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,1,3) = -1
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,2,3) =  0
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,3,3) =  0
    END DO
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,4,3) =  1
    END DO
  END SUBROUTINE H1Basis_dTetraNodal

  ! WARNING: this is not a barycentric wedge
  SUBROUTINE H1Basis_WedgeNodal(nvec, u, v, w, nbasismax, fval)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v,w
    INTEGER, INTENT(IN) :: nbasismax
    ! Variables
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax), INTENT(INOUT) :: fval
    REAL(Kind=dp), PARAMETER :: c = 1D0/2
    INTEGER :: j

    ELMER_OMP_SIMD
    DO j=1,nvec
      ! Node 1
      fval(j,1) = c*(1-u(j)-v(j))*(1-w(j))
      ! Node 2
      fval(j,2) = c*u(j)*(1-w(j))
      ! Node 3
      fval(j,3) = c*v(j)*(1-w(j))
      ! Node 4
      fval(j,4) = c*(1-u(j)-v(j))*(1+w(j))
      ! Node 5
      fval(j,5) = c*u(j)*(1+w(j))
      ! Node 6
      fval(j,6) = c*v(j)*(1+w(j))
    END DO
  END SUBROUTINE H1Basis_WedgeNodal

  ! WARNING: this is not a barycentric wedge
  SUBROUTINE H1Basis_dWedgeNodal(nvec, u, v, w, nbasismax, grad)
    IMPLICIT NONE

    ! Parameters
    INTEGER, INTENT(IN) :: nvec
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH), INTENT(IN) :: u,v,w
    INTEGER, INTENT(IN) :: nbasismax
    ! Variables
    REAL(Kind=dp), DIMENSION(VECTOR_BLOCK_LENGTH,nbasismax,3), INTENT(INOUT) :: grad
    REAL(Kind=dp), PARAMETER :: c = 1D0/2
    INTEGER :: j

    ! First coordinate (xi)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,1,1) = -c*(1-w(j))
      grad(j,2,1) =  c*(1-w(j))
      grad(j,3,1) =  0
      grad(j,4,1) = -c*(1+w(j))
      grad(j,5,1) =  c*(1+w(j))
      grad(j,6,1) =  0
    END DO

    ! Second coordinate (eta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,1,2) = -c*(1-w(j))
      grad(j,2,2) =  0
      grad(j,3,2) =  c*(1-w(j))
      grad(j,4,2) = -c*(1+w(j))
      grad(j,5,2) =  0
      grad(j,6,2) =  c*(1+w(j))
    END DO

    ! Third coordinate (zeta)
    ELMER_OMP_SIMD
    DO j=1,nvec
      grad(j,1,3) = -c*(1-u(j)-v(j))
      grad(j,2,3) = -c*u(j)
      grad(j,3,3) = -c*v(j)
      grad(j,4,3) =  c*(1-u(j)-v(j))
      grad(j,5,3) =  c*u(j)
      grad(j,6,3) =  c*v(j)
    END DO
  END SUBROUTINE H1Basis_dWedgeNodal

END MODULE H1Basis

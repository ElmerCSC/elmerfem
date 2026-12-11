!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  SPDX-FileCopyrightText: 1995- CSC - IT Center for Science Ltd.
! *
! * SPDX-License-Identifier: LGPL-2.1-or-later
! *
! *****************************************************************************/

       SUBROUTINE SolveLapack( N,A,x )
       USE Types, ONLY : dp
       IMPLICIT NONE

       INTEGER  N,IPIV(N),INFO
       REAL(KIND=dp)  A(n*n),x(n)

       IF ( N <= 0 ) RETURN
       CALL DGETRF( N,N,A,N,IPIV,INFO )
       IF ( info /= 0 ) PRINT*,'DGETRF: ', info

       CALL DGETRS( 'N',N,1,A,N,IPIV,X,N,INFO )
       IF ( info /= 0 ) PRINT*,'DGETRS: ', info

       END

! ******************************************************************************

       SUBROUTINE SolveLapackSym( N,A,x )
       USE Types, ONLY : dp
       IMPLICIT NONE

       INTEGER  N,INFO
       REAL(KIND=dp)  A(n*n),x(n)

       IF ( N <= 0 ) RETURN
       CALL DPOTRF( 'L',N,A,N,INFO )
       IF ( info /= 0 ) PRINT*,'DPOTRF: ', info

       CALL DPOTRS( 'L',N,1,A,N,X,N,INFO )
       IF ( info /= 0 ) PRINT*,'DPOTRS: ', info

       END

! ******************************************************************************

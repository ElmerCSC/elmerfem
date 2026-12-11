!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  SPDX-FileCopyrightText: 1995- CSC - IT Center for Science Ltd.
! *
! * SPDX-License-Identifier: LGPL-2.1-or-later
! *
! *****************************************************************************/

       SUBROUTINE SolveLapack_cmplx( N,A,x )

        USE Types
        IMPLICIT NONE

       INTEGER  N, IPIV(N), iinfo
       COMPLEX(KIND=dp) A(n*n), x(n)

       IF ( N <= 0 ) RETURN
       CALL ZGETRF( N,N,A,N,IPIV,iINFO )
       IF ( iinfo /= 0 ) PRINT*,'ZGETRF: ', iinfo

       CALL ZGETRS( 'N',N,1,A,N,IPIV,X,N,iINFO )
       IF ( iinfo /= 0 ) PRINT*,'ZGETRS: ', iinfo

       END

! ******************************************************************************

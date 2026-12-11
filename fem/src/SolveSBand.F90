!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  SPDX-FileCopyrightText: 1995- CSC - IT Center for Science Ltd.
! *
! * SPDX-License-Identifier: LGPL-2.1-or-later
! *
! *****************************************************************************/
!
!/******************************************************************************
! *
! *  Authors: Juha Ruokolainen
! *
! *  Original Date: 08 Jun 1997
! *
! *****************************************************************************/

!> \ingroup ElmerLib
!> \{

!-------------------------------------------------------------------------------
!> Calls LAPACK symmetric band matrix solvers.
!-------------------------------------------------------------------------------
       SUBROUTINE SolveSBandLapack( N,M,A,X,Subband,Band )

       USE Types

       IMPLICIT NONE

       INTEGER :: N,M,Subband,Band
       REAL(KIND=dp) :: A(Band,N),X(N,M)

       INTEGER :: IPIV(N),iINFO

       IF ( N <= 0 ) RETURN

       iINFO = 0
       CALL DPBTRF( 'L',N,Subband,A,Band,iINFO )
        IF ( iinfo /= 0 ) THEN
         PRINT*,'ERROR: SolveSymmetricBand: singular matrix. LAPACK DPBTRF iinfo: ',iinfo
          ERROR STOP 1
        END IF

       iINFO = 0
       CALL DPBTRS( 'L',N,Subband,M,A,Band,X,N,iINFO )
        IF ( iinfo /= 0 ) THEN
         PRINT*,'ERROR: SolveSymmetricBand: singular matrix. LAPACK DPBTRS iinfo: ',iinfo
          ERROR STOP 1
        END IF

       END


!-------------------------------------------------------------------------------
!> Calls LAPACK complex symmetric band matrix solvers.
!-------------------------------------------------------------------------------
       SUBROUTINE SolveComplexSBandLapack( N,M,A,X,Subband,Band )

       USE Types

       IMPLICIT NONE

       INTEGER :: N,M,Subband,Band
       COMPLEX(KIND=dp) :: A(Band,N),X(N,M)

       INTEGER :: IPIV(N),iINFO

       IF ( N <= 0 ) RETURN

       iINFO = 0
       CALL ZPBTRF( 'L',N,Subband,A,Band,iINFO )
        IF ( iinfo /= 0 ) THEN
         PRINT*,'ERROR: SolveSymmetricBand: singular matrix. LAPACK ZPBTRF iinfo: ',iinfo
          ERROR STOP 1
        END IF

       iINFO = 0
       CALL ZPBTRS( 'L',N,Subband,M,A,Band,X,N,iINFO )
        IF ( iinfo /= 0 ) THEN
         PRINT*,'ERROR: SolveSymmetricBand: singular matrix. LAPACK ZPBTRS iinfo: ',iinfo
          ERROR STOP 1
        END IF

       END


!> \}

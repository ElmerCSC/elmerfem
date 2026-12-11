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

!----------------------------------------------------------------------------
!>  Call LAPACK band matrix solvers.
!----------------------------------------------------------------------------


      SUBROUTINE SolveBandLapack( N,M,A,X,Subband,Band )

      USE Types
      IMPLICIT NONE


      INTEGER :: N,M,Subband,Band
      REAL(KIND=dp) :: A(Band,N),X(M,N)

      INTEGER :: IPIV(N),iINFO

      IF ( N <= 0 ) RETURN

      iINFO = 0
      CALL DGBTRF( N,N,Subband,Subband,A,Band,IPIV,iINFO )
      IF ( iinfo /= 0 ) THEN
         PRINT*,'ERROR: SolveBand: singular matrix. LAPACK DGBTRF info: ',iinfo
         ERROR STOP 1
      END IF

      iINFO = 0
      CALL DGBTRS( 'N',N,Subband,Subband,M,A,Band,IPIV,X,N,iINFO )
        IF ( iinfo /= 0 ) THEN
        PRINT*,'ERROR: SolveBand: singular matrix. LAPACK DGBTRS info: ',iinfo
          ERROR STOP 1
        END IF

      END


      SUBROUTINE SolveComplexBandLapack( N,M,A,X,Subband,Band )

      USE Types
      IMPLICIT NONE

      INTEGER :: N,M,Subband,Band
      COMPLEX(KIND=dp) :: A(Band,N),X(M,N)

      INTEGER :: IPIV(N),iINFO

      IF ( N <= 0 ) RETURN

      iINFO = 0
      CALL ZGBTRF( N,N,Subband,Subband,A,Band,IPIV,iINFO )
        IF ( iinfo /= 0 ) THEN
        PRINT*,'ERROR: SolveBand: singular matrix. LAPACK ZGBTRF info: ',iinfo
          ERROR STOP 1
        END IF

      iINFO = 0
      CALL ZGBTRS( 'N',N,Subband,Subband,M,A,Band,IPIV,X,N,iINFO )
        IF ( iinfo /= 0 ) THEN
        PRINT*,'ERROR: SolveBand: singular matrix. LAPACK ZGBTRS info: ',iinfo
          ERROR STOP 1
        END IF

      END

!> \}



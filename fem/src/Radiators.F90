!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  SPDX-FileCopyrightText: 1995- CSC - IT Center for Science Ltd.
! *
! *  SPDX-License-Identifier: GPL-2.0-or-later
! *
! *****************************************************************************/
!
!/******************************************************************************
! *
! * ELMER/FEM Viewfactor computation
! *
! ******************************************************************************
! *
! *  Authors: Juha Ruokolainen
! *
! *  Original Date: 02 Jun 1997
! *
! *****************************************************************************/

!> \ingroup Programs
!> \{

!> \defgroup ViewFactors Program RadiatorFactors
!> \{

!------------------------------------------------------------------------------
!> A separate program that computes the radiatiave source coefficients to an
!> external file.
!>
!> This file is later used within the ElmerSolver. If the radiative files
!> do not exist, a system call for this program is performed.
!------------------------------------------------------------------------------

  PROGRAM RadiatorFactors
    IMPLICIT NONE
    INTEGER :: i,j,k
    CHARACTER(LEN=256) :: s, t

     CALL GET_COMMAND_ARGUMENT(0,t)
     i = COMMAND_ARGUMENT_COUNT()
     s = ''
     IF (i>0) CALL GET_COMMAND_ARGUMENT(i,s)

     i = LEN_TRIM(t)
     j = LEN_TRIM(s)
     DO k=i,1,-1
       IF ( t(k:k) == '/' .OR. t(k:k) == '\' .OR. t(k:k) == ':' ) EXIT
     END DO
     k = k + 1
     t(k:k+10) = 'ViewFactors'
     t(k+11:) = ''

     i = LEN_TRIM(t)
     t = t(1:i)//' -radiators '//s(1:j)
     print*,t

     CALL EXECUTE_COMMAND_LINE(t)
  END PROGRAM RadiatorFactors


!> \}

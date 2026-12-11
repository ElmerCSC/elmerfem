!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  SPDX-FileCopyrightText: 1995- CSC - IT Center for Science Ltd.
! *
! *  SPDX-License-Identifier: LGPL-2.1-or-later
! *
! *****************************************************************************/
!/******************************************************************************
! *
! *  Authors: Juha Ruokolainen
! *
! *  Original Date: 07 Oct 2002
! *
! *****************************************************************************/

!------------------------------------------------------------------------------
!>  Reaload input file from disk to get some dynamic control over solver
!>  parameters. This should be used carefully since not all information may
!> be read without introducing problems.
!> \ingroup Solvers
!------------------------------------------------------------------------------
SUBROUTINE ReloadInput( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
  USE Types
  USE Lists
  USE ModelDescription

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t), TARGET :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
! Local variables
!------------------------------------------------------------------------------

   CHARACTER(LEN=MAX_NAME_LEN) :: ModelName, MeshDir, MeshName
   INTEGER :: IOUnit

!------------------------------------------------------------------------------

   OPEN(NEWUNIT=IOUnit,file='ELMERSOLVER_REREADINFO', STATUS='OLD', ERR=10 )
   READ(IOUnit,'(a)') ModelName
   CLOSE(IOUnit)

   OPEN( InFileUnit, File=ModelName )
   CALL LoadInputFile( Model, InFileUnit, ModelName, MeshDir, MeshName, .FALSE.,.FALSE. )
   CLOSE( InFileUnit )

   RETURN

10 CONTINUE

   OPEN(NEWUNIT=IOUnit,file='ELMERSOLVER_REREADINFO', STATUS='OLD', ERR=20 )
   READ(IOUnit,'(a)') ModelName
   CLOSE(IOUnit)

20 CONTINUE

   RETURN

!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
END SUBROUTINE ReloadInput
!------------------------------------------------------------------------------

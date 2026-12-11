!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  SPDX-FileCopyrightText: 1995- CSC - IT Center for Science Ltd.
! *
! *  SPDX-License-Identifier: LGPL-2.1-or-later
! *
! *****************************************************************************/
!

SUBROUTINE SolverActivate_x(Model,Solver,dt,Transient)
  USE Types
  USE MainUtils, ONLY : SolverActivate
  IMPLICIT NONE
  TYPE(Model_t)::Model
  TYPE(Solver_t),POINTER::Solver
  REAL(KIND=dp)::dt
  LOGICAL::Transient
  CALL SolverActivate(Model,Solver,dt,Transient)
END SUBROUTINE SolverActivate_x

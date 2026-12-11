!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  SPDX-FileCopyrightText: 1995- CSC - IT Center for Science Ltd.
! *
! *  SPDX-License-Identifier: LGPL-2.1-or-later
! *
! *****************************************************************************/
! * A dummy solver to generate a velocity preconditioning matrix for block
! * preconditioning. Some default initializations for using this especially in
! * connection with the ParStokes solver are introduced to simplify the writing
! * of sif files.
! *
! ******************************************************************************
! *
! *  Authors: Mika Malinen & Juha Ruokolainen
! *
! *  Original Date: 2009-06-24
! *
! *****************************************************************************/


!------------------------------------------------------------------------------
SUBROUTINE VelocityPrecond_Init0(Model, Solver, dt, Transient)
!------------------------------------------------------------------------------
  USE DefUtils
  USE SolverBasics
  USE ElementUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: SolverParams
!------------------------------------------------------------------------------
  SolverParams => GetSolverParams()

  CALL ListAddString(SolverParams, 'Exec Solver', 'before simulation' )
  CALL ListAddNewLogical(SolverParams, 'Variable Output', .FALSE.)
  CALL ListAddNewLogical(SolverParams, 'Bubbles in Global System', .FALSE.)
  CALL ListAddLogical(SolverParams, 'Skip Compute Nonlinear Change', .TRUE.)
  CALL ListAddLogical(SolverParams, 'Back Rotate N-T Solution', .FALSE.)

  CALL ListAddNewString(SolverParams, 'Variable', 'V')

  CALL ListAddNewString(SolverParams, 'Linear System Solver', 'Iterative')
  CALL ListAddNewString(SolverParams, 'Linear System Iterative Method', 'BiCGStabL')
  CALL ListAddNewInteger(SolverParams, 'Linear System Max Iterations', 1000)
  CALL ListAddNewString(SolverParams, 'Linear System Preconditioning', 'ILU0')
  CALL ListAddNewConstReal(SolverParams, 'Linear System Convergence Tolerance', 1.0d-4)
  CALL ListAddNewLogical(SolverParams, 'Linear System Abort Not Converged', .FALSE.)

!------------------------------------------------------------------------------
END SUBROUTINE VelocityPrecond_Init0
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
SUBROUTINE VelocityPrecond(Model, Solver, dt, TransientSimulation)
!------------------------------------------------------------------------------
  USE DefUtils
  USE SolverBasics
  USE ElementUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
! Local variables
!------------------------------------------------------------------------------

!  print *, 'A dummy solver subroutine for generating velocity preconditioning matrix'

!------------------------------------------------------------------------------
END SUBROUTINE VelocityPrecond
!------------------------------------------------------------------------------

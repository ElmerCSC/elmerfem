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
! *  THE FRONT.
! *
! *  This solver's code moved into HydrostaticNS.F90, under that plain name --
! *  there never was a non-vectorized "HydrostaticNS" to distinguish it from,
! *  so unlike StatCurrentSolve/StatElecSolve there is no "Legacy Assembly"
! *  here, only a straight rename. What is left in this file is a front, kept
! *  only so that a sif naming "HydrostaticNSVec" "HydrostaticNSSolver" -- as
! *  existing tests do -- keeps working unchanged.
! *
! *  The delegation goes through GetProcAddr and ExecSolver, which is how the
! *  core itself invokes a solver, so nothing links this file against
! *  HydrostaticNS.so, and either can be rebuilt alone.
! *
! *****************************************************************************/
MODULE HydrostaticNSVecFront
  USE DefUtils
  USE LoadMod, ONLY: ExecSolver
  IMPLICIT NONE

CONTAINS

!------------------------------------------------------------------------------
!> Call one entry point of HydrostaticNS.so with this solver. The name is
!> resolved at run time, as the core resolves any solver, so this file stays
!> independent of it.
!------------------------------------------------------------------------------
  SUBROUTINE DelegateTo( Entry, Model, Solver, dt, Transient )
    CHARACTER(LEN=*) :: Entry
    TYPE(Model_t) :: Model
    TYPE(Solver_t) :: Solver
    REAL(KIND=dp) :: dt
    LOGICAL :: Transient

    TYPE(C_FUNPTR) :: Proc

    Proc = GetProcAddr( 'HydrostaticNS '//TRIM(Entry), abort = .FALSE. )
    IF ( .NOT. C_ASSOCIATED( Proc ) ) CALL Fatal( 'HydrostaticNSSolver', &
        'This solver is a front for HydrostaticNS and "'//TRIM(Entry)// &
        '" could not be found. Is HydrostaticNS.so installed beside '// &
        'HydrostaticNSVec.so?' )

    CALL ExecSolver( Proc, Model, Solver, dt, Transient )
  END SUBROUTINE DelegateTo

END MODULE HydrostaticNSVecFront


!------------------------------------------------------------------------------
SUBROUTINE HydrostaticNSSolver_Init0( Model,Solver,dt,Transient )
  USE HydrostaticNSVecFront
  IMPLICIT NONE
  TYPE(Model_t)  :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  CALL DelegateTo( 'HydrostaticNSSolver_Init0', Model, Solver, dt, Transient )
END SUBROUTINE HydrostaticNSSolver_Init0


!------------------------------------------------------------------------------
SUBROUTINE HydrostaticNSSolver_init( Model,Solver,dt,Transient )
  USE HydrostaticNSVecFront
  IMPLICIT NONE
  TYPE(Model_t)  :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  CALL DelegateTo( 'HydrostaticNSSolver_Init', Model, Solver, dt, Transient )
END SUBROUTINE HydrostaticNSSolver_init


!------------------------------------------------------------------------------
SUBROUTINE HydrostaticNSSolver( Model,Solver,dt,Transient )
  USE HydrostaticNSVecFront
  IMPLICIT NONE
  TYPE(Model_t)  :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  CALL DelegateTo( 'HydrostaticNSSolver', Model, Solver, dt, Transient )
END SUBROUTINE HydrostaticNSSolver

!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
! *
! *  This library is free software; you can redistribute it and/or
! *  modify it under the terms of the GNU Lesser General Public
! *  License as published by the Free Software Foundation; either
! *  version 2.1 of the License, or (at your option) any later version.
! *
! *  This library is distributed in the hope that it will be useful,
! *  but WITHOUT ANY WARRANTY; without even the implied warranty of
! *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
! *  Lesser General Public License for more details.
! *
! *  You should have received a copy of the GNU Lesser General Public
! *  License along with this library (in file ../LGPL-2.1); if not, write
! *  to the Free Software Foundation, Inc., 51 Franklin Street,
! *  Fifth Floor, Boston, MA  02110-1301  USA
! *
! *****************************************************************************/
! ******************************************************************************
! *
! *  This solver is now part of LagrangianPhaseChange, which has both the isotherm
! *  update and the other one. What is left here is a front, so that the old name
! *  still works. It is the same as LagrangianPhaseChange with
! *
! *    Interface Update = Isotherm
! *
! *  LagrangianPhaseChange is called as the core calls any solver, so this file is
! *  not linked against it.
! *
! *****************************************************************************/

!------------------------------------------------------------------------------
SUBROUTINE SteadyPhaseChange_Init( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  USE LoadMod, ONLY : ExecSolver
  IMPLICIT NONE
  TYPE(Model_t)  :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  CALL ListAddString( Solver % Values,'Interface Update','isotherm' )
  ! Here the latent heat has always been only that of the pulling, also in transient simulation
  CALL ListAddNewLogical( Solver % Values,'Moving Interface Latent Heat',.FALSE. )
  CALL ExecSolver( GetProcAddr('LagrangianPhaseChange LagrangianPhaseChange_Init'), &
      Model, Solver, dt, Transient )
END SUBROUTINE SteadyPhaseChange_Init


!------------------------------------------------------------------------------
SUBROUTINE SteadyPhaseChange( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  USE LoadMod, ONLY : ExecSolver
  IMPLICIT NONE
  TYPE(Model_t)  :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  CALL ExecSolver( GetProcAddr('LagrangianPhaseChange LagrangianPhaseChange'), &
      Model, Solver, dt, Transient )
END SUBROUTINE SteadyPhaseChange


!------------------------------------------------------------------------------
!> The heat flux of the interface, see PhaseChangePullFlux.
!------------------------------------------------------------------------------
FUNCTION MeltingHeat( Model, Node, t ) RESULT( Flux )
!------------------------------------------------------------------------------
  USE DefUtils
  USE PhaseChangeUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  INTEGER :: Node
  REAL(KIND=dp) :: Flux, t

  Flux = PhaseChangePullFlux( Model, Node )
END FUNCTION MeltingHeat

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
!/******************************************************************************
! *
! *  Backward-compatibility facade: re-exports SolverBasics and all modules
! *  split from it, so that existing "USE SolverUtils" continues to work.
! *
! *****************************************************************************/

MODULE SolverUtils
  USE SolverBasics
  USE MatrixScaling
  USE BoundaryConditionUtils
  USE SolveCore
  USE ContactUtils
  USE ProjectorUtils
  IMPLICIT NONE
END MODULE SolverUtils

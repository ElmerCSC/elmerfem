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
! *  Backward-compatibility facade: re-exports MeshBasics and all modules
! *  split from it, so that existing "USE MeshUtils" continues to work.
! *
! *****************************************************************************/

MODULE MeshUtils
  USE MeshBasics
  USE MeshGraph
  USE MeshTransform
  USE MeshSplit
  USE MeshTagging
  USE MeshLoad
  USE MeshExtrusion
  IMPLICIT NONE
END MODULE MeshUtils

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
! *  Authors: Juha Ruokolainen
! *
! *  Original Date: 01 Oct 1996
! *
! ******************************************************************************/

!--------------------------------------------------------------------------------
!>  Module defining element type and operations. The most basic FEM routines
!>  are here, handling the basis functions, global derivatives, etc...
!--------------------------------------------------------------------------------
!> \ingroup ElmerLib
!> \{

#include "../config.h"

!--------------------------------------------------------------------------------
!>  Facade module: re-exports ElementBasis, ElemInfo, and ElementGeometry so
!>  that existing 'USE ElementDescription' continues to work unchanged.
!--------------------------------------------------------------------------------
!> \ingroup ElmerLib
!> \{
MODULE ElementDescription
   USE ElementBasis
   USE ElemInfo
   USE ElementGeometry
   IMPLICIT NONE
END MODULE ElementDescription
!> \}

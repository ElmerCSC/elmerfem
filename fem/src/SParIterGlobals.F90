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
! *  Authors: Jouni Malinen, Juha Ruokolainen
! *
! *  Original Date: 2000
! *
! *****************************************************************************/

!------------------------------------------------------------------------------
!>  This module contains global variables (or pointers to them)
!>  needed by the parallel version of the ELMER iterative solver.
!------------------------------------------------------------------------------
!> \ingroup ElmerLib
!> \{


MODULE SParIterGlobals

  USE Types

  IMPLICIT NONE

real(kind=dp):: xxx, yyy

  TYPE HUTICtlT
     INTEGER :: Method
     INTEGER :: Precond
     REAL(KIND=dp) :: Tolerance
     INTEGER :: MaxIter
     INTEGER :: DebugLevel
  END TYPE HUTICtlT


  TYPE ErrInfoT
     INTEGER :: HUTIStatus
  END TYPE ErrInfoT

  ! Following is in correct place

  TYPE (ParEnv_t), SAVE, TARGET :: ParEnv_Common
  TYPE (ParEnv_t), POINTER, SAVE :: ParEnv => ParEnv_Common
  TYPE (SParIterSolverGlobalD_t), POINTER :: PIGpntr
  TYPE (SParIterSolverGlobalD_t), POINTER :: GlobalData

CONTAINS

!------------------------------------------------------------------------------
!> Aim the global > ParEnv < at the parallel environment of the given matrix.
!> The active partitions and the neighbours describe a matrix, not a solver: a
!> single solver may own several matrices with a differing parallel structure,
!> for example the levels of a p/algebraic multigrid preconditioner, the blocks
!> of a block system, or a collection matrix. The per matrix environment is
!> therefore owned by > Matrix % ParMatrix % ParEnv <, and > Solver % ParEnv <
!> holds a mirror of the matrix that is currently being worked on. The mirror is
!> what > ParEnv < is aimed at, so that the target stays valid also when the
!> matrix of a solver is replaced or freed.
!------------------------------------------------------------------------------
!> Number of neighbouring partitions of a parallel environment, derived from the
!> > IsNeighbour < mask rather than read from the cached > NumOfNeighbours <.
!> The mask is a pointer that is deliberately shared between the environments of
!> several matrices (see FreeMatrix, which clears the aliases before freeing the
!> owner), while the counter is a plain scalar copied by value. Neighbour
!> discovery updates the mask in place but writes the count into whichever
!> environment > ParEnv < aimed at, so the two halves can end up describing
!> different matrices. Anything that sizes an array or bounds a message loop
!> must therefore use this and not the counter.
!------------------------------------------------------------------------------
  FUNCTION ParEnvNeighbourCount( PEnv ) RESULT( n )
!------------------------------------------------------------------------------
    TYPE(ParEnv_t) :: PEnv
    INTEGER :: n
!------------------------------------------------------------------------------
    n = 0
    IF( ASSOCIATED( PEnv % IsNeighbour ) ) n = COUNT( PEnv % IsNeighbour )
!------------------------------------------------------------------------------
  END FUNCTION ParEnvNeighbourCount
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE SetMatrixParEnv( Matrix, ParMatrix )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: Matrix
    TYPE(SParIterSolverGlobalD_t), OPTIONAL, POINTER :: ParMatrix
!------------------------------------------------------------------------------
    TYPE(SParIterSolverGlobalD_t), POINTER :: p
!------------------------------------------------------------------------------
    p => Matrix % ParMatrix
    IF( PRESENT( ParMatrix ) ) p => ParMatrix

    IF( ASSOCIATED( p ) ) THEN
      ParEnv => p % ParEnv
      IF( ASSOCIATED( Matrix % Solver ) ) THEN
        Matrix % Solver % ParEnv = p % ParEnv
        ParEnv => Matrix % Solver % ParEnv
      END IF
    ELSE IF( ASSOCIATED( Matrix % Solver ) ) THEN
      ParEnv => Matrix % Solver % ParEnv
    END IF

    ! Keep the cached counter in step with the mask it now sits beside, and
    ! repair the owner so the next refresh of the mirror is right too.
    IF( ASSOCIATED( ParEnv % IsNeighbour ) ) THEN
      ParEnv % NumOfNeighbours = ParEnvNeighbourCount( ParEnv )
      IF( ASSOCIATED( p ) ) p % ParEnv % NumOfNeighbours = ParEnv % NumOfNeighbours
    END IF

    ParEnv % ActiveComm = Matrix % Comm
!------------------------------------------------------------------------------
  END SUBROUTINE SetMatrixParEnv
!------------------------------------------------------------------------------

END MODULE SParIterGlobals

!> \}

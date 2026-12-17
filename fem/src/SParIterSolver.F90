!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
! *
! * This library is free software; you can redistribute it and/or
! * modify it under the terms of the GNU Lesser General Public
! * License as published by the Free Software Foundation; either
! * version 2.1 of the License, or (at your option) any later version.
! *
! * This library is distributed in the hope that it will be useful,
! * but WITHOUT ANY WARRANTY; without even the implied warranty of
! * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
! * Lesser General Public License for more details.
! *
! * You should have received a copy of the GNU Lesser General Public
! * License along with this library (in file ../LGPL-2.1); if not, write
! * to the Free Software Foundation, Inc., 51 Franklin Street,
! * Fifth Floor, Boston, MA  02110-1301  USA
! *
! *****************************************************************************/
!
!/******************************************************************************
! *
! *  Authors: Jouni Malinen, Juha Ruokolainen
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 2000
! *
! *****************************************************************************/

!> \ingroup ElmerLib
!> \{

!------------------------------------------------------------------------------
!> Module for the parallel iterative solution in Elmer.
!-------------------------------------------------------------------------------


#include "huti_fdefs.h"
#include "../config.h"

MODULE SParIterSolve
  USE Lists
  USE ListMatrix
  USE SParIterComm
  USE SParIterPrecond
  USE IterSolve, ONLY : NumericalError, ParHookPrecBase, ParHookSkipFactor

  IMPLICIT NONE

  TYPE OrderList_t
    INTEGER, ALLOCATABLE :: NbsGorder(:), NbsGrows(:), IfGorder(:), IfGrows(:)
  END TYPE
  TYPE(OrderList_t), ALLOCATABLE :: OrderList(:)

  ! Coarse correction of the partitionwise preconditioner, see SParBJSetup.
  TYPE SParCoarse_t
    ! n owned rows, nm coarse unknowns per partition, nc = PEs*nm in all.
    ! Coarse unknown m of partition p is p*nm+m, its basis vector is ZV(:,m)
    ! on p's owned rows (zero elsewhere).
    ! Mode 0: no coarse correction (nc = 0), 1: additive, 2: deflated.
    ! Steps: local (block-Jacobi) preconditioner steps per application.
    INTEGER :: n = 0, nc = 0, nm = 1, Off = 0, Mode = 1, Steps = 1
    INTEGER, ALLOCATABLE :: Piv(:)
    REAL(KIND=dp), ALLOCATABLE :: ZV(:,:), E(:,:), y(:), t(:), w(:)
    ! For the deflated variant, W = Z^T A restricted to the owned columns,
    ! stored transposed: CSR over the owned dofs, columns are coarse
    ! unknowns. Z^T A u is then the allreduce of the local W u.
    LOGICAL :: UseAZ = .FALSE.
    INTEGER, ALLOCATABLE :: AZRows(:), AZCols(:)
    REAL(KIND=dp), ALLOCATABLE :: AZVals(:)
    ! Overlapping Schwarz in place of the block-Jacobi ILU, see SParRASSetup.
    ! Schwarz: 0 none, 1 restricted (RAS), 2 additive (ASM). AL is the local
    ! matrix on all nl dofs of the partition, LocOwn(i) the owned index of
    ! its row i (0 if owned elsewhere). Halo exchange with partners Part(:):
    ! send the owned SIdx(SPtr(p):SPtr(p+1)-1), receive the local rows
    ! RIdx(RPtr(p):RPtr(p+1)-1), both in increasing global dof order.
    INTEGER :: Schwarz = 0, nl = 0, np = 0
    TYPE(Matrix_t), POINTER :: AL => NULL()
    INTEGER, ALLOCATABLE :: LocOwn(:), Part(:), SPtr(:), SIdx(:), RPtr(:), RIdx(:), Req(:)
    REAL(KIND=dp), ALLOCATABLE :: bl(:), SBuf(:), RBuf(:)
    ! Complex systems: n, the coarse numbering and ZV count complex dofs, and
    ! Z stays real, so Z^T = Z^H and neither restriction nor E conjugates
    ! anything. E, W and the work vectors then live in the C* arrays below.
    ! The Schwarz halo exchange keeps working on the interleaved real layout.
    LOGICAL :: Cplx = .FALSE.
    COMPLEX(KIND=dp), ALLOCATABLE :: CE(:,:), cy(:), ct(:), cw(:), AZCVals(:)
  END TYPE SParCoarse_t
  TYPE(SParCoarse_t), POINTER :: CurrCoarse => NULL()


CONTAINS


  SUBROUTINE DPCond( u,v,ipar )
    REAL(KIND=dp) :: u(*),v(*)
    INTEGER :: ipar(*)

    u(1:HUTI_NDIM) = v(1:HUTI_NDIM)
  END SUBROUTINE DPCond


  SUBROUTINE CPCond( u,v,ipar )
    COMPLEX(KIND=dp) :: u(*),v(*)
    INTEGER :: ipar(*)

    u(1:HUTI_NDIM) = v(1:HUTI_NDIM)
  END SUBROUTINE CPCond

  !********************************************************************
  !
  ! Initialize the Matrix structures for parallel environment
  !
  FUNCTION ParInitMatrix(SourceMatrix, ParallelInfo, SkipActiveCheck) RESULT (SParMatrixDesc)
    TYPE (Matrix_t),TARGET :: SourceMatrix
    TYPE (ParallelInfo_t), TARGET :: ParallelInfo
    TYPE (SParIterSolverGlobalD_t), POINTER :: SParMatrixDesc
    LOGICAL, OPTIONAL :: SkipActiveCheck

    TYPE (ParEnv_t), POINTER :: ParallelEnv
    INTEGER :: pes
    LOGICAL :: assoc
    !******************************************************************


    pes = ParEnv % PEs
    ALLOCATE( SParMatrixDesc )

    IF ( .NOT. ASSOCIATED(ParEnv % active) ) THEN
      ALLOCATE(ParEnv % Active(Parenv % PEs))
      ParEnv % Active = .TRUE.
    END IF

    ! The environment is built for this matrix and owned by it. Aim > ParEnv <
    ! at it while ParEnvInit determines the active partitions and the
    ! neighbours, see SetMatrixParEnv().
    ! nvhpc ICE workaround: structure assignment of a derived type with
    ! pointer array components triggers "Lowering Error" in the compiler backend.
    ! Copy scalar fields explicitly; Active and IsNeighbour are handled below.
    SParMatrixDesc % ParEnv % PEs             = ParEnv % PEs
    SParMatrixDesc % ParEnv % MyPE            = ParEnv % MyPE
    SParMatrixDesc % ParEnv % Initialized     = ParEnv % Initialized
    SParMatrixDesc % ParEnv % ActiveComm      = ParEnv % ActiveComm
    SParMatrixDesc % ParEnv % NumOfNeighbours = ParEnv % NumOfNeighbours
    SParMatrixDesc % ParEnv % NumberOfThreads = ParEnv % NumberOfThreads
    SParMatrixDesc % ParEnv % ExternalInit    = ParEnv % ExternalInit

    ALLOCATE(SParMatrixDesc % ParEnv % Active(ParEnv % PEs))
    ! nvhpc ICE workaround: whole-array assignment of a DIMENSION(:),POINTER
    ! component triggers "array upper bound is not a symbol" Lowering Error.
    ! SIZE() produces a concrete integer symbol the compiler backend can handle.
    BLOCK
      INTEGER :: npes
      INTEGER :: i
      npes = SIZE(ParEnv % Active)
      DO i = 1, npes
        SParMatrixDesc % ParEnv % Active(i) = ParEnv % Active(i)
      END DO
    END BLOCK
    SParMatrixDesc % ParEnv % IsNeighbour => Null()
    ParEnv => SParMatrixDesc % ParEnv

    IF( ParEnv % PEs /= pes ) THEN
      WRITE(Message,'(A,I0,A,I0)') '#np changed during simulation from ',pes,' to ',ParEnv % PEs
      CALL Fatal('ParInitMatrix',Message)
    END IF

    CALL ParEnvInit(SParMatrixDesc, ParallelInfo, SourceMatrix,  SkipActiveCheck)

    SParMatrixDesc % Matrix => SourceMatrix
    SParMatrixDesc % DOFs = 1
    SParMatrixDesc % ParallelInfo => ParallelInfo

    ParEnv % ActiveComm = SourceMatrix % Comm

    ! Mirror into the solver. Cannot use SetMatrixParEnv() yet as the caller
    ! only now attaches this descriptor to > SourceMatrix % ParMatrix <.
    CALL SetMatrixParEnv( SourceMatrix, SParMatrixDesc )

    SParMatrixDesc % SplittedMatrix => SplitMatrix( SourceMatrix, ParallelInfo )


  END FUNCTION ParInitMatrix


!********************************************************************
!********************************************************************
!
! Split the given matrix (SourceMatrix) to InsideMatrix part (elements
! inside a partition) and InterfaceMatrix table (interface blocks).
!
  FUNCTION SplitMatrix( SourceMatrix, ParallelInfo ) &
       RESULT ( SplittedMatrix )

    IMPLICIT NONE

    TYPE (Matrix_t) :: SourceMatrix       ! Original matrix in this partition
    TYPE (ParallelInfo_t) :: ParallelInfo
    TYPE (SplittedMatrixT), POINTER :: SplittedMatrix

  ! External routines

! EXTERNAL SearchNode
! INTEGER :: SearchNode

  ! Local variables

    INTEGER :: i, j, k, l, m, n, sz, dd, RowInd, ColInd, RowStart, RowEnd, Gcol
    INTEGER :: InsideMRows, InsideMCols, Row, Col, currifi, RowOwner
    INTEGER, DIMENSION(:), ALLOCATABLE :: OwnIfMRows, OwnIfMCols, OwnOCOR
    INTEGER, DIMENSION(:), ALLOCATABLE :: NbsIfMRows, NbsIfMCols, NbsOCOR
    INTEGER, DIMENSION(:), ALLOCATABLE :: OwnOldCols, NbsOldCols, Perm(:)
    INTEGER :: FoundIndex, AtLeastOneCol, OldCols, NewCol, iii
    INTEGER, POINTER :: ColBuffer(:), RowBuffer(:), IndBuffer(:), Ncol(:)

    TYPE (NeighbourList_t), POINTER :: CurrNbsL

    TYPE(Matrix_t), POINTER :: A
    TYPE (BasicMatrix_t), DIMENSION(:), ALLOCATABLE :: OwnIfMatrix
    TYPE (BasicMatrix_t), POINTER :: NbsIfMatrix(:), CurrIf
    TYPE (BasicMatrix_t), DIMENSION(:), ALLOCATABLE :: RecvdIfMatrix

    LOGICAL, ALLOCATABLE :: isNeighbour(:)
    LOGICAL :: NeedMass, NeedDamp, NeedPrec, NeedILU, GotNewCol, Found
    CHARACTER(:), ALLOCATABLE :: Prec
    REAL(kind=dp) :: st
  !******************************************************************

    CALL Info('SplitMatrix','Splitting parallel matrix',Level=15)

    st = realtime()
    ALLOCATE( SplittedMatrix )
    SplittedMatrix % InsideMatrix => AllocateMatrix()

    ALLOCATE( SplittedMatrix % GlueTable )

    NULLIFY( SplittedMatrix % IfMatrix )
    NULLIFY( SplittedMatrix % NbsIfMatrix )
    NULLIFY( SplittedMatrix % Vecindices )
    NULLIFY( SplittedMatrix % IfVecs )
    NULLIFY( SplittedMatrix % RHS )
    NULLIFY( SplittedMatrix % Work )
    NULLIFY( SplittedMatrix % ResBuf )
    NULLIFY( SplittedMatrix % TmpXVec )
    NULLIFY( SplittedMatrix % TmpRVec )

  !----------------------------------------------------------------------
  !
  ! Copy the glueing table row and column indices
  !
  !----------------------------------------------------------------------

    ALLOCATE(SplittedMatrix % GlueTable % Inds(SIZE(SourceMatrix % Cols)))
    ALLOCATE( SplittedMatrix % VecIndices(ParEnv % PEs) )
    CALL CountNeighbourConns( SourceMatrix, SplittedMatrix, ParallelInfo )

#ifdef HAVE_HYPRE
! the blocksolver needs the parallel structures for matrix-vector prod.,
! even if using HYPRE
!   IF (ListGetLogical(CurrentModel % Solver % Values, &
!      'Linear System Use HYPRE', Found )) RETURN
#endif

  !----------------------------------------------------------------------
  !
  ! Allocate some temporary work space
  !
  !----------------------------------------------------------------------

    CALL Info('SplitMatrix','Allocating split stuff for '//I2S(ParEnv % PEs)//' partitions!',Level=12)

    ALLOCATE( OwnIfMRows(ParEnv % PEs) )
    ALLOCATE( OwnIfMCols(ParEnv % PEs) )
    ALLOCATE( NbsIfMRows(ParEnv % PEs) )
    ALLOCATE( NbsIfMCols(ParEnv % PEs) )
    ALLOCATE( OwnOCOR(ParEnv % PEs) )
    ALLOCATE( NbsOCOR(ParEnv % PEs) )
    ALLOCATE( OwnOldCols(ParEnv % PEs) )
    ALLOCATE( NbsOldCols(ParEnv % PEs) )
    OwnIfMRows(:) = 0; OwnIfMCols(:) = 0; NbsIfMRows(:) = 0; NbsIfMCols(:) = 0

    j = 0
    k = SIZE(ParallelInfo % NeighbourList)
    DO i=1,k
      IF(.NOT. ASSOCIATED( ParallelInfo % NeighbourList(i) % Neighbours ) ) THEN
        ALLOCATE(ParallelInfo % NeighbourList(i) % Neighbours(1))
        ParallelInfo % NeighbourList(i) % Neighbours(1) = ParEnv % MyPe
        j = j+1
      END IF
    END DO
    IF(j>0) CALL Info('SplitMatrix','Added mention to self in '//I2S(j)//' neighbours ouf of '//TRIM(I2S(k)))

  !----------------------------------------------------------------------
  !
  ! Compute the memory allocations for split matrix blocks
  !
  !----------------------------------------------------------------------
    InsideMRows = 0; InsideMCols = 0
    DO i = 1, SourceMatrix % NumberOfRows

       AtLeastOneCol = 0; OwnOCOR(:) = 0; NbsOCOR(:) = 0
       RowInd = i
       RowOwner = ParallelInfo % NeighbourList(RowInd) % Neighbours(1)

       IF ( RowOwner == ParEnv % MyPE ) THEN
!
!         Connection is local-local or local-if:
!         --------------------------------------
          DO j = SourceMatrix % Rows(i), SourceMatrix % Rows(i+1) - 1

             ColInd = SourceMatrix % Cols(j)
             IF ( ParallelInfo % NeighbourList(ColInd) % Neighbours(1) == &
                                ParEnv % MyPE ) THEN

              !----------------------------------------------------------
              !
              ! Connection is local-local
              !
              !----------------------------------------------------------

                InsideMCols = InsideMCols + 1
                AtLeastOneCol = 1
             ELSE

              !----------------------------------------------------------
              !
              ! Connection is local-if
              !
              !----------------------------------------------------------

                CurrNbsL => ParallelInfo % NeighbourList( ColInd )
                NbsIfMCols( CurrNbsL % Neighbours(1) + 1 ) = &
                     NbsIfMCols( CurrNbsL % Neighbours(1) + 1 ) + 1
                NbsOCOR( CurrNbsL % Neighbours(1) + 1 ) = 1
          END IF
        END DO

     ELSE

        !----------------------------------------------------------------
        !
        ! Connection is if-local or if-if
        !
        !----------------------------------------------------------------

        DO j = SourceMatrix % Rows(i), SourceMatrix % Rows(i+1) - 1

           ColInd = SourceMatrix % Cols(j)

           IF ( ParallelInfo % NeighbourList(ColInd) % Neighbours(1) == &
                            ParEnv % MyPE ) THEN

              !----------------------------------------------------------
              !
              ! Connection is if-local
              !
              !----------------------------------------------------------

              CurrNbsL => ParallelInfo % NeighbourList(RowInd)
              OwnIfMCols( CurrNbsL % Neighbours(1) + 1) = &
                   OwnIfMCols( CurrNbsL % Neighbours(1) + 1) + 1
              OwnOCOR( CurrNbsL % Neighbours(1) + 1) = 1

           ELSE

              !----------------------------------------------------------
              !
              ! Connection is if-if
              !
              !----------------------------------------------------------
              CurrNbsL => ParallelInfo % NeighbourList(ColInd)
              NbsIfMCols( CurrNbsL % Neighbours(1) + 1) = &
                   NbsIfMCols( CurrNbsL % Neighbours(1) + 1) + 1
              NbsOCOR( CurrNbsL % Neighbours(1) + 1) = 1
           END IF
        END DO

     END IF

     InsideMRows = InsideMRows + AtLeastOneCol
     NbsIfMRows(:) = NbsIfMRows(:) + NbsOCOR(:)
     OwnIfMRows(:) = OwnIfMRows(:) + OwnOCOR(:)
  END DO

  !----------------------------------------------------------------------
  !
  ! Allocate the block inside this partition
  !
  !----------------------------------------------------------------------
  ALLOCATE( SplittedMatrix % InsideMatrix % Rows( InsideMRows + 1 ) )
  ALLOCATE( SplittedMatrix % InsideMatrix % Cols( InsideMCols ) )
  ALLOCATE( SplittedMatrix % InsideMatrix % GRows( InsideMRows ) )
  ALLOCATE( SplittedMatrix % InsideMatrix % Gorder( InsideMRows ) )
  ALLOCATE( SplittedMatrix % InsideMatrix % Diag( InsideMRows ) )
  SplittedMatrix % InsideMatrix % Diag=0

  NULLIFY( SplittedMatrix % InsideMatrix % Values )
  NeedPrec = .FALSE.
  IF (  ASSOCIATED( SourceMatrix % PrecValues ) ) THEN
     IF ( SIZE(SourceMatrix % Values) == &
           SIZE(SourceMatrix % PrecValues) ) NeedPrec = .TRUE.
  END IF
  NULLIFY( SplittedMatrix % InsideMatrix % PrecValues )

  NeedMass = .FALSE.
  IF (  ASSOCIATED( SourceMatrix % MassValues ) ) THEN
     IF ( SIZE(SourceMatrix % Values) == &
           SIZE(SourceMatrix % MassValues) ) NeedMass = .TRUE.
  END IF
  NULLIFY( SplittedMatrix % InsideMatrix % MassValues )

  NeedDamp = .FALSE.
  IF (  ASSOCIATED( SourceMatrix % DampValues ) ) THEN
     IF ( SIZE(SourceMatrix % Values) == &
          SIZE( SourceMatrix % DampValues) ) NeedDamp = .TRUE.
  END IF
  NULLIFY( SplittedMatrix % InsideMatrix % DampValues )

  NeedIlu = .FALSE.
  IF( ListGetString(CurrentModel % Solver % Values, &
      'Linear System Solver', Found ) == 'iterative' ) THEN
    Prec = ListGetString(CurrentModel % Solver % Values, &
        'Linear System Preconditioning', Found )
    IF(Found) NeedILU = SEQL(Prec,'vanka')
  END IF

  SplittedMatrix % InsideMatrix % Ordered = .FALSE.
  NULLIFY( SplittedMatrix % InsideMatrix % ILUValues )

  !----------------------------------------------------------------------
  !
  ! Allocate the interface blocks (both the own parts and the ones to be
  ! sent to the neighbours)
  !
  !----------------------------------------------------------------------

  ALLOCATE( SplittedMatrix % IfMatrix(ParEnv % PEs) )
  ALLOCATE( SplittedMatrix % IfVecs(ParEnv % PEs) )
  ALLOCATE( SplittedMatrix % NbsIfMatrix(ParEnv % PEs) )
  ALLOCATE( OwnIfMatrix(ParEnv % PEs) )
  ALLOCATE( RecvdIfMatrix(ParEnv % PEs) )

  NbsIfMatrix => SplittedMatrix  % NbsIfMatrix

  SplittedMatrix % InsideMatrix % NumberOfRows = InsideMRows

  DO i = 1, ParEnv % PEs

     RecvdIfMatrix(i) % NumberOfRows = 0

     NbsIfMatrix(i) % NumberOfRows = NbsIfMRows(i)
     IF ( NbsIfMRows(i) /= 0 ) THEN
        ALLOCATE( NbsIfMatrix(i) % Rows(NbsIfMRows(i)+1) )
        ALLOCATE( NbsIfMatrix(i) % Cols(NbsIfMCols(i)) )
        ALLOCATE( NbsIfMatrix(i) % Diag(NbsIfMRows(i)) )
        ALLOCATE( NbsIfMatrix(i) % GRows(NbsIfMRows(i)) )
        ALLOCATE( NbsIfMatrix(i) % Values(NbsIfMCols(i)) )
        ALLOCATE( NbsIfMatrix(i) % RowOwner(NbsIfMRows(i)) )

        IF ( NeedPrec ) ALLOCATE( NbsIfMatrix(i) % PrecValues( NbsIfMCols(i) ) )

!       NULLIFY( NbsIfMatrix(i) % MassValues )
        IF ( NeedMass ) ALLOCATE( NbsIfMatrix(i) % MassValues( NbsIfMCols(i) ) )

!       NULLIFY( NbsIfMatrix(i) % DampValues )
        IF ( NeedDamp ) ALLOCATE( NbsIfMatrix(i) % DampValues( NbsIfMCols(i) ) )

!       NULLIFY( NbsIfMatrix(i) % ILUValues )
        IF ( NeedILU ) ALLOCATE( NbsIfMatrix(i) % ILUValues( NbsIfMCols(i) ) )
     END IF

     OwnIfMatrix(i) % NumberOfRows = OwnIfMRows(i)
     IF ( OwnIfMRows(i) /= 0 ) THEN
        ALLOCATE( OwnIfMatrix(i) % Rows(OwnIfMRows(i)+1) )
        ALLOCATE( OwnIfMatrix(i) % Cols(OwnIfMCols(i)) )
        ALLOCATE( OwnIfMatrix(i) % Diag(OwnIfMRows(i)) )
        ALLOCATE( OwnIfMatrix(i) % GRows(OwnIfMRows(i)) )
        ALLOCATE( OwnIfMatrix(i) % Values(OwnIfMCols(i)) )
        ALLOCATE( OwnIfMatrix(i) % RowOwner(OwnIfMRows(i)) )

        IF ( NeedPrec ) ALLOCATE( OwnIfMatrix(i) % PrecValues(OwnIfMCols(i)) )
        IF ( NeedMass ) ALLOCATE( OwnIfMatrix(i) % MassValues(OwnIfMCols(i)) )
        IF ( NeedDamp ) ALLOCATE( OwnIfMatrix(i) % DampValues(OwnIfMCols(i)) )
        IF ( NeedILU  ) ALLOCATE( OwnIfMatrix(i) % ILUValues(OwnIfMCols(i)) )
     END IF
  END DO

  !----------------------------------------------------------------------
  !
  ! Copy the actual indices into correct blocks
  !
  !----------------------------------------------------------------------

  InsideMRows = 1; InsideMCols = 1; OldCols = 1
  NbsIfMRows(:) = 1; NbsIfMCols(:) = 1; NbsOldCols(:) = 1
  OwnIfMRows(:) = 1; OwnIfMCols(:) = 1; OwnOldCols(:) = 1
  DO i = 1, SourceMatrix % NumberOfRows
     AtLeastOneCol = 0; NbsOCOR(:) = 0; OwnOCOR(:) = 0

     RowInd   = i
     RowOwner = ParallelInfo % NeighbourList(RowInd) % Neighbours(1)

     IF ( RowOwner == ParEnv % MyPE ) THEN
        !----------------------------------------------------------------
        !
        ! Connection is local-local or local-if
        !
        !----------------------------------------------------------------

        DO j = SourceMatrix % Rows(i), SourceMatrix % Rows(i+1) - 1

           ColInd = SourceMatrix % Cols(j)

           IF ( ParallelInfo % NeighbourList(ColInd) % Neighbours(1) == &
                ParEnv % MyPE ) THEN

              !----------------------------------------------------------
              !
              ! Connection is local-local
              !
              !----------------------------------------------------------

              SplittedMatrix % InsideMatrix % Cols( InsideMCols ) = &
                             SourceMatrix % Cols(j)
              SplittedMatrix % GlueTable % Inds(j) = InsideMCols
              AtLeastOneCol = 1
              InsideMCols = InsideMCols + 1
           ELSE

              !----------------------------------------------------------
              !
              ! Connection is local-if
              !
              !----------------------------------------------------------
              currifi = ParallelInfo % NeighbourList(Colind) % Neighbours(1) + 1

              NbsIfMatrix(currifi) % Cols(NbsIfMcols(currifi)) =  &
                  ParallelInfo  % GlobalDOFs(ColInd)
              NbsIfMcols(currifi) = NbsIfMcols(currifi) + 1
              NbsOCOR(currifi) = 1
              SplittedMatrix % GlueTable % Inds(j) = -(ParEnv % PEs + currifi)

           END IF
        END DO

     ELSE

        !----------------------------------------------------------------
        !
        ! Connection is if-local or if-if
        !
        !----------------------------------------------------------------

        DO j = SourceMatrix % Rows(i), SourceMatrix % Rows(i+1) - 1

           ColInd = SourceMatrix % Cols(j)

           IF ( ParallelInfo % NeighbourList(ColInd) % Neighbours(1) == &
              ParEnv % MyPE ) THEN

              !----------------------------------------------------------
              !
              ! Connection is if-local
              !
              !----------------------------------------------------------

              currifi = ParallelInfo % NeighbourList(RowInd) % Neighbours(1) + 1
              OwnIfMatrix(currifi) % Cols(OwnIfMcols(currifi)) =  &
                  ParallelInfo  % GlobalDOFs(ColInd)
              SplittedMatrix % GlueTable % Inds(j) = -currifi
              OwnOCOR(currifi) = 1
              OwnIfMcols(currifi) = OwnIfMcols(currifi) + 1

           ELSE

              !----------------------------------------------------------
              !
              ! Connection is if-if
              !
              !----------------------------------------------------------
              currifi = ParallelInfo % NeighbourList(ColInd) % Neighbours(1) + 1
              NbsIfMatrix(currifi) % Cols(NbsIfMcols(currifi)) =  &
                ParallelInfo  % GlobalDOFs(ColInd)
              SplittedMatrix % GlueTable % Inds(j) = -(ParEnv % PEs + currifi)
              NbsOCOR(currifi) = 1
              NbsIfMcols(currifi) = NbsIfMcols(currifi) + 1
           END IF
        END DO

     END IF

     !-------------------------------------------------------------------
     !
     ! Update the row indices to keep the CRS structures valid
     !
     !-------------------------------------------------------------------

     RowInd = ParallelInfo % GlobalDOFs(RowInd)

     IF ( AtLeastOneCol /= 0 ) THEN
        SplittedMatrix % InsideMatrix % GRows( InsideMRows ) = RowInd
        SplittedMatrix % InsideMatrix % Rows(  InsideMRows ) = OldCols
     END IF

     DO j = 1, ParEnv % PEs
        IF ( OwnOCOR(j) /= 0 ) THEN
           OwnIfMatrix(j) % Rows(OwnIfMRows(j))  = OwnOldCols(j)
           OwnIfMatrix(j) % GRows(OwnIfMRows(j)) = RowInd
           OwnIfMatrix(j) % RowOwner(OwnIfMRows(j)) = RowOwner
        END IF

        IF ( NbsOCOR(j) /= 0 ) THEN
           NbsIfMatrix(j) % Rows(NbsIfMRows(j))  = NbsOldCols(j)
           NbsIfMatrix(j) % GRows(NbsIfMRows(j)) = RowInd
           NbsIfMatrix(j) % RowOwner(NbsIfMRows(j)) = RowOwner
        END IF
     END DO

     InsideMRows = InsideMRows + AtLeastOneCol
     NbsIfMRows(:) = NbsIfMRows(:) + NbsOCOR(:)
     OwnIfMRows(:) = OwnIfMRows(:) + OwnOCOR(:)

     OldCols = InsideMCols
     OwnOldCols(:) = OwnIfMCols(:)
     NbsOldCols(:) = NbsIfMCols(:)
  END DO

  SplittedMatrix % InsideMatrix % Rows( InsideMRows ) = InsideMCols
  DO j = 1, ParEnv % PEs
     IF ( OwnIfMatrix(j) % NumberOfRows /= 0 ) &
          OwnIfMatrix(j) % Rows(OwnIfMRows(j)) = OwnIfMCols(j)

     IF ( NbsIfMatrix(j) % NumberOfRows /= 0 ) &
          NbsIfMatrix(j) % Rows(NbsIfMRows(j)) = NbsIfMCols(j)
  END DO

  DO j = 1, ParEnv % PEs
     IF ( OwnIfMatrix(j) % NumberOfRows /= (OwnIfMRows(j) - 1) .OR. &
          NbsIfMatrix(j) % NumberOfRows /= (NbsIfMRows(j) - 1) ) THEN
        WRITE( Message, * ) OwnIfMRows, NbsIfMRows, OwnIfMCols, NbsIfMCols
        CALL Error( 'SplitMatrix', Message )
     END IF
  END DO

  !----------------------------------------------------------------------
  !
  ! Exchange the interface blocks and glue received interface parts into
  ! the interface blocks already at this processor.
  !
  !----------------------------------------------------------------------
!if ( parenv % mype==0 ) print*,'SPLIT INIT TIME: ', realtime()-st; st = realtime()
  CALL ExchangeInterfaces( NbsIfMatrix, RecvdIfMatrix )
!if ( parenv % mype==0 ) print*, 'EXCHANGE INTERF TIME: ', realtime()-st; st=realtime()

  !----------------------------------------------------------------------
  !
  ! sort inside matrix global tags to speed lookup
  !
  !----------------------------------------------------------------------
  A=>SplittedMatrix % InsideMatrix
  n = A % NumberOFRows
  DO i=1,n
    A % Gorder(i) = i
  END DO
  CALL SortI( n, A % GRows, A % GOrder )


  !----------------------------------------------------------------------
  !
  ! allocate stuff
  !
  !----------------------------------------------------------------------
  ! NOTE: > A % Values < is deliberately NOT allocated here. Nothing in the
  ! split needs the values, only the structure, and the array is a full
  ! nnz-sized double per partition. Solvers that consume the glued matrix
  ! (SParInitSolve, SParIterSolver, SolveHutiter) get it from
  ! ZeroSplittedMatrix(); solvers that gather the matrix themselves, AMGX and
  ! Hypre, never touch it and now do not pay for it. The one place inside this
  ! routine that does need it is the GotNewCol branch below, since
  ! List_ToListMatrix() reads the values while converting.
!-----------------------------------------------------------------------------

  SplittedMatrix % IfMatrix(:) % NumberOfRows = 0
  DO i = 1, ParEnv % PEs
     IF ( ( OwnIfMatrix(i) % NumberOfRows   /= 0 ) .OR. &
          ( RecvdIfMatrix(i) % NumberOfRows /= 0 ) ) THEN
        CALL CombineCRSMatIndices( OwnIfMatrix(i), RecvdIfMatrix(i), &
                 SplittedMatrix % IfMatrix(i) )
     END IF
  END DO

  DO i=1,ParEnv % PEs
    IF ( i-1==Parenv % MyPE ) CYCLE
    Currif => SplittedMatrix % IfMatrix(i)
    DO j=1,Currif % NumberOfRows
      IF ( CurrIf % RowOwner(j)==Parenv % MyPE ) CYCLE
      IF( .NOT. ParEnv % IsNeighbour(Currif % RowOwner(j)+1) ) THEN
         ParEnv % NumOfNeighbours = ParEnv % NumOfNeighbours+1
         ParEnv % isNeighbour(CurrIf % RowOwner(j)+1) = .TRUE.
      END IF
    END DO
  END DO

  ! Sync neighbour information, if changed by the above ^:
  ! ------------------------------------------------------
! ALLOCATE(isNeighbour(ParEnv % PEs))
! isNeighbour = Parenv % IsNeighbour
! CALL MPI_ALLREDUCE( isNeighbour, Parenv % IsNeighbour, Parenv % Pes, &
!     MPI_LOGICAL, MPI_LOR, SourceMatrix % Comm, i )
! Parenv % IsNeighbour(Parenv % myPE+1) = .FALSE.
! Parenv % NumOfNeighbours = COUNT(Parenv % IsNeighbour)
  CALL SyncNeighbours(ParEnv)

  ! -
  ALLOCATE(SplittedMatrix % IfLCols(ParEnv % PEs))
  ALLOCATE(SplittedMatrix % IfORows(ParEnv % PEs))
  DO i = 1, ParEnv % PEs
     IF ( SplittedMatrix % IfMatrix(i) % NumberOfRows /= 0 ) THEN
        ALLOCATE( SplittedMatrix % IfVecs(i) % IfVec( &
             SplittedMatrix % IfMatrix(i) % NumberOfRows ), &
             SplittedMatrix % IfMatrix(i) % Values( SIZE(  &
             SplittedMatrix % IfMatrix(i) % Cols)), &
             SplittedMatrix % IfLCols(i) % IfVec( SIZE( &
             SplittedMatrix % IfMatrix(i) % Cols ) ), &
             SplittedMatrix % IfORows(i) % IfVec( &
             SplittedMatrix % IfMatrix(i) % NumberOfRows))
        SplittedMatrix % IfORows(i) % IfVec   = 0
        SplittedMatrix % IfLCols(i) % IfVec   = 0
        SplittedMatrix % IfVecs(i) % IfVec    = 0
        SplittedMatrix % IfMatrix(i) % Values = 0._dp

        IF ( NeedPrec ) THEN
           ALLOCATE( SplittedMatrix % IfMatrix(i) % PrecValues(  &
              SIZE(SplittedMatrix % IfMatrix(i) % Cols) ) )
           SplittedMatrix % IfMatrix(i) % PrecValues = 0._dp
        END IF

        IF ( NeedMass ) THEN
           ALLOCATE( SplittedMatrix % IfMatrix(i) % MassValues(  &
              SIZE(SplittedMatrix % IfMatrix(i) % Cols) ) )
           SplittedMatrix % IfMatrix(i) % MassValues = 0._dp
        END IF

        IF ( NeedDamp ) THEN
           ALLOCATE( SplittedMatrix % IfMatrix(i) % DampValues(  &
              SIZE(SplittedMatrix % IfMatrix(i) % Cols) ) )
           SplittedMatrix % IfMatrix(i) % DampValues = 0._dp
        END IF

        IF ( NeedILU ) THEN
           ALLOCATE( SplittedMatrix % IfMatrix(i) % ILUValues(  &
              SIZE(SplittedMatrix % IfMatrix(i) % Cols) ) )
           SplittedMatrix % IfMatrix(i) % ILUValues = 0._dp
        END IF
     END IF
  END DO
!if ( parenv % mype==0 ) print*, 'COMBINE AND STUFF TIME: ', realtime()-st; st=realtime()

  !----------------------------------------------------------------------
  !
  ! Renumber the Degrees of Freedom in SplittedMatrix % InsideMatrix
  !
  !----------------------------------------------------------------------
  CALL RenumberDOFs( SourceMatrix, SplittedMatrix, ParallelInfo )
!if ( parenv % mype==0 ) print*, 'RENUMBER TIME: ', realtime()-st; st=realtime()

  !----------------------------------------------------------------------
  !
  ! Build indirect indexing for vectors to speed up mat-vec multiply
  !
  !----------------------------------------------------------------------
  CALL BuildRevVecIndices( SplittedMatrix )
!if ( parenv % mype==0 ) print*, 'BUILD REV TIME: ', realtime()-st; st=realtime()

  !----------------------------------------------------------------------
  !
  ! Add incoming parts to insidematrix. Use ListMatrix as not all
  ! connections might be known in advance...
  !
  !----------------------------------------------------------------------
  sz = A % Rows(A % NumberOfRows+1)-1

  ! Check whether we need to create List matrix and add new column entries.
  GotNewCol = .FALSE.
  DO i=1,Parenv % PEs
    CurrIF => SplittedMatrix % IfMatrix(i)
    DO j = 1, CurrIf % NumberOfRows
      IF ( Currif % RowOwner(j) /= ParEnv % MyPE ) CYCLE
      RowInd = SplittedMatrix % IfORows(i) % IfVec(j)
      IF ( rowind<=0 ) CYCLE
      DO k = CurrIf % Rows(j), CurrIf % Rows(j+1) - 1
        ColInd = SplittedMatrix % IfLCols(i) % IfVec(k)
        IF ( colind<=0 ) CYCLE
        IF( .NOT. CRS_CheckMatrixElement(A,RowInd,ColInd) ) THEN
          GotNewCol = .TRUE.
          GOTO 1
        END IF
      END DO
    END DO
  END DO

1 IF(GotNewCol) THEN
    IF( .NOT. ASSOCIATED(A % Values) ) THEN
      ALLOCATE(A % Values(A % Rows(A % NumberOfRows+1)-1))
      A % Values = 0._dp
    END IF
    CALL List_toListMatrix(A)
    DO i=1,Parenv % PEs
      CurrIF => SplittedMatrix % IfMatrix(i)
      DO j = 1, CurrIf % NumberOfRows
        IF ( Currif % RowOwner(j) /= ParEnv % MyPE ) CYCLE
        RowInd = SplittedMatrix % IfORows(i) % IfVec(j)
        IF ( rowind<=0 ) CYCLE
        DO k = CurrIf % Rows(j), CurrIf % Rows(j+1) - 1
          ColInd = SplittedMatrix % IfLCols(i) % IfVec(k)
          IF ( colind<=0 ) CYCLE
          l = l+1
          CALL List_AddMatrixIndex(A % ListMatrix,RowInd,ColInd)
        END DO
      END DO
    END DO
    CALL List_toCRSMatrix(A)
  END IF

  !----------------------------------------------------------------------
  !
  ! If need be, rebuild the inside part of GlueTable (place in the parallel
  ! 'insidematrix' where the 'partition' matrix entry is to be added).
  !
  !----------------------------------------------------------------------
  IF(sz /= A % Rows(A % NumberOfRows+1)-1) THEN
    ALLOCATE(Perm(A % NumberOfRows))
    j = 0;
    DO i=1,SourceMatrix % NumberOfRows
      IF (ParallelInfo % NeighbourList(i) % Neighbours(1)==ParEnv % MyPE) THEN
        j=j+1
        Perm(j)=i
      END IF
    END DO

    DO i=1,A % NumberOfRows
      RowInd = Perm(i)
      K = SourceMatrix % Rows(RowInd)
      DO j=A % Rows(i),A % Rows(i+1)-1
        ColInd = Perm(A % Cols(j))
        DO WHILE(K<SourceMatrix % Rows(RowInd+1))
          IF(SourceMatrix % Cols(K)>=ColInd) THEN
            IF(SourceMatrix % Cols(K)==ColInd) &
              SplittedMatrix % GlueTable % Inds(K)=J
            EXIT
          END IF
          K=K+1
        END DO
      END DO
    END DO
    DEALLOCATE(Perm)
  END IF
!if ( parenv % mype==0 ) print*, 'REBUILD GLUETABLE: ', realtime()-st; st=realtime()

  ! Allocate more insidematrix stuff
  ! ---------------------------------
  sz = A % Rows(A % NumberOfRows+1)-1
  NULLIFY( A % PrecValues )
  IF ( NeedPrec ) ALLOCATE(A % PrecValues(sz))

  NULLIFY( A % MassValues )
  IF ( NeedMass ) ALLOCATE(A % MassValues(sz))

  NULLIFY( A % DampValues )
  IF ( NeedDamp ) ALLOCATE(A % DampValues(sz))

  A % ILUValues => NULL()
  IF ( NeedILU ) ALLOCATE(A % ILUValues(sz))


  !----------------------------------------------------------------------
  !
  ! Clean up temporary work space
  !
  !----------------------------------------------------------------------

  DEALLOCATE( OwnIfMRows, OwnIfMCols, OwnOCOR, OwnOldCols, &
       NbsIfMRows, NbsIfMCols, NbsOCOR, NbsOldCols )

  DO i= 1,ParEnv % PEs
     IF ( OwnIfMatrix(i) % NumberOfRows > 0 ) THEN
        DEALLOCATE( OwnIfMatrix(i) % Rows )
        DEALLOCATE( OwnIfMatrix(i) % Diag )
        DEALLOCATE( OwnIfMatrix(i) % Cols )
        DEALLOCATE( OwnIfMatrix(i) % GRows )
        DEALLOCATE( OwnIfMatrix(i) % RowOwner )
     END IF

     IF ( RecvdIfMatrix(i) % NumberOfRows > 0 ) THEN
        DEALLOCATE( RecvdIfMatrix(i) % Rows )
        DEALLOCATE( RecvdIfMatrix(i) % Diag )
        DEALLOCATE( RecvdIfMatrix(i) % Cols )
        DEALLOCATE( RecvdIfMatrix(i) % GRows )
        DEALLOCATE( RecvdIfMatrix(i) % RowOwner )
     END IF
  END DO

  DEALLOCATE( OwnIfMatrix, RecvdIfMatrix )
!if ( parenv % mype==0 ) print*, 'REST TIME: ', realtime()-st; st=realtime()

  SplittedMatrix % InsideMatrix % Ndeg = SourceMatrix % Ndeg

!********************************************************************
END FUNCTION SplitMatrix
!********************************************************************



!----------------------------------------------------------------------
!> SplitMatrix() deliberately does not allocate > InsideMatrix % Values <, see
!> the note there. This allocates it on first use and is cheap enough to call
!> unconditionally: solvers that gather the matrix themselves (AMGX, Hypre)
!> never reach it and never pay for the array.
!>
!> Do NOT be tempted to add a "not allocated" assertion to the parallel
!> matrix-vector products on the strength of this. An unassociated
!> > Values < is a legitimate state there: IterSolver() releases the array for
!> the duration of the iteration whenever the product asserts
!> MatvecReadsNoValues, as SParCMatrixVector does, and works off the block
!> view (BRows/BCols/CValues) instead. Such an assertion fails
!> HelmholtzFEM_np2/4 and VectorHelmholtzWaveguidePar_np2/4.
!----------------------------------------------------------------------
SUBROUTINE EnsureInsideMatrixValues( SplittedMatrix )
!----------------------------------------------------------------------
  IMPLICIT NONE
  TYPE (SplittedMatrixT), POINTER :: SplittedMatrix
!----------------------------------------------------------------------
  TYPE(Matrix_t), POINTER :: Am
!----------------------------------------------------------------------
  Am => SplittedMatrix % InsideMatrix
  IF( .NOT. ASSOCIATED( Am % Values ) ) THEN
    ALLOCATE( Am % Values( Am % Rows(Am % NumberOfRows+1)-1 ) )
    Am % Values = 0._dp
  END IF
!----------------------------------------------------------------------
END SUBROUTINE EnsureInsideMatrixValues
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> Zero the splitted matrix (for new non-linear iteration)
!----------------------------------------------------------------------
SUBROUTINE ZeroSplittedMatrix( SplittedMatrix )
!----------------------------------------------------------------------
  IMPLICIT NONE
!----------------------------------------------------------------------
  TYPE (SplittedMatrixT), POINTER :: SplittedMatrix
!----------------------------------------------------------------------

  ! Local variables

  INTEGER :: i

  LOGICAL :: NeedMass, NeedDamp, NeedPrec, NeedILU

  !*******************************************************************

  NeedMass = ASSOCIATED(SplittedMatrix % InsideMatrix % MassValues)
  NeedDamp = ASSOCIATED(SplittedMatrix % InsideMatrix % DampValues)
  NeedPrec = ASSOCIATED(SplittedMatrix % InsideMatrix % PrecValues)

  CALL EnsureInsideMatrixValues( SplittedMatrix )

  SplittedMatrix % InsideMatrix % Values = 0._dp
  IF ( NeedMass ) SplittedMatrix % InsideMatrix % MassValues = 0._dp
  IF ( NeedDamp ) SplittedMatrix % InsideMatrix % DampValues = 0._dp
  IF ( NeedPrec ) SplittedMatrix % InsideMatrix % PrecValues = 0._dp

  NeedILU = .FALSE.
  DO i = 1, ParEnv % PEs
     IF ( SplittedMatrix % IfMatrix(i) % NumberOfRows /= 0 ) THEN
       NeedILU = ALLOCATED(SplittedMatrix % IfMatrix(i) % ILUValues)
       SplittedMatrix % IfMatrix(i) % Values = 0._dp
       IF ( NeedILU ) SplittedMatrix % IfMatrix(i) % ILUValues  = 0._dp
       IF ( NeedMass.AND.ALLOCATED(SplittedMatrix % IfMatrix(i) % MassValues) ) &
         SplittedMatrix % IfMatrix(i) % MassValues = 0._dp
       IF ( NeedPrec.AND.ALLOCATED(SplittedMatrix % IfMatrix(i) % PrecValues) ) &
         SplittedMatrix % IfMatrix(i) % PrecValues = 0._dp
       IF ( NeedDamp.AND.ALLOCATED(SplittedMatrix % IfMatrix(i) % DampValues) ) &
         SplittedMatrix % IfMatrix(i) % DampValues = 0._dp
     END IF

     IF ( SplittedMatrix % NbsIfMatrix(i) % NumberOfRows /= 0 ) THEN
       IF(ALLOCATED(SplittedMatrix % NbsIfMatrix(i) % Values)) &
         SplittedMatrix % NbsIfMatrix(i) % Values = 0._dp

       IF ( NeedILU.AND.ALLOCATED(SplittedMatrix % NbsIfMatrix(i) % ILUvalues) ) &
         SplittedMatrix % NbsIfMatrix(i) % ILUValues  = 0._dp
       IF ( NeedPrec.AND.ALLOCATED(SplittedMatrix % NbsIfMatrix(i) % Precvalues) ) &
         SplittedMatrix % NbsIfMatrix(i) % PrecValues  = 0._dp
       IF ( NeedMass.AND.ALLOCATED(SplittedMatrix % NbsIfMatrix(i) % MassValues) ) &
         SplittedMatrix % NbsIfMatrix(i) % MassValues = 0._dp
       IF ( NeedDamp.AND.ALLOCATED(SplittedMatrix % NbsIfMatrix(i) % DampValues) ) &
         SplittedMatrix % NbsIfMatrix(i) % DampValues = 0._dp
     END IF
  END DO
  IF(NeedILU) SplittedMatrix % InsideMatrix % ILUValues = 0._dp
!----------------------------------------------------------------------
END SUBROUTINE ZeroSplittedMatrix
!----------------------------------------------------------------------

!----------------------------------------------------------------------
!> Pre-compute and store persistent MPI communication context for
!> SParMatrixVector. Called once after matrix structure is finalised.
!----------------------------------------------------------------------
  SUBROUTINE SParMatVecCommSetup( SplittedMatrix )
    TYPE(SplittedMatrixT), POINTER :: SplittedMatrix

    INTEGER :: i, j, k, l, first, ni, nj, nneigh, ierr
    TYPE(BasicMatrix_t), POINTER :: IfM
    TYPE(MVPackT), POINTER :: P
    INTEGER, ALLOCATABLE :: reqs(:)

    nneigh = ParEnvNeighbourCount( ParEnv )
    ALLOCATE( SplittedMatrix % MVNeigh(nneigh) )
    ALLOCATE( SplittedMatrix % MVSendSize(nneigh) )
    ALLOCATE( SplittedMatrix % MVRecvSize(nneigh) )
    ALLOCATE( reqs(nneigh) )

    ! Build compact neighbour list directly into persistent storage
    j = 0
    DO i = 1, ParEnv % PEs
      IF ( ParEnv % IsNeighbour(i) ) THEN
        j = j + 1
        SplittedMatrix % MVNeigh(j) = i - 1
      END IF
    END DO

    ! Count send sizes directly into MVSendSize
    SplittedMatrix % MVSendSize = 0
    DO ni = 1, nneigh
      i = SplittedMatrix % MVNeigh(ni) + 1
      IfM => SplittedMatrix % IfMatrix(i)
      DO nj = 1, nneigh
        j = SplittedMatrix % MVNeigh(nj)
        DO k = 1, IfM % NumberOfRows
          IF ( IfM % RowOwner(k) == j ) &
            SplittedMatrix % MVSendSize(nj) = SplittedMatrix % MVSendSize(nj) + 1
        END DO
      END DO
    END DO

    ! Exchange: each PE learns how many values it will receive from each neighbour
    DO nj = 1, nneigh
      CALL MPI_ISEND( SplittedMatrix % MVSendSize(nj), 1, MPI_INTEGER, &
                      SplittedMatrix % MVNeigh(nj), 6007, ELMER_COMM_WORLD, reqs(nj), ierr )
    END DO
    DO nj = 1, nneigh
      CALL MPI_RECV( SplittedMatrix % MVRecvSize(nj), 1, MPI_INTEGER, &
                     SplittedMatrix % MVNeigh(nj), 6007, ELMER_COMM_WORLD, MPI_STATUS_IGNORE, ierr )
    END DO
    CALL MPI_Waitall( nneigh, reqs, MPI_STATUSES_IGNORE, ierr )

    ALLOCATE( SplittedMatrix % MVSendBuf(nneigh) )
    ALLOCATE( SplittedMatrix % MVRecvBuf(nneigh) )
    DO i = 1, nneigh
      ALLOCATE( SplittedMatrix % MVSendBuf(i) % rbuf( MAX(1, SplittedMatrix % MVSendSize(i)) ) )
      ALLOCATE( SplittedMatrix % MVRecvBuf(i) % rbuf( MAX(1, SplittedMatrix % MVRecvSize(i)) ) )
    END DO
    ALLOCATE( SplittedMatrix % MVRequests(nneigh) )
    ALLOCATE( SplittedMatrix % MVSendRequests(nneigh) )
    SplittedMatrix % MVRequests = MPI_REQUEST_NULL
    SplittedMatrix % MVSendRequests = MPI_REQUEST_NULL

    ! Work out the gather that fills each send buffer. The loop nesting must
    ! stay the one that counted MVSendSize above: the receiving side picks the
    ! values apart by position through VecIndices % RevInd, so the order the
    ! slots are filled in is part of the protocol. Each interface block yields
    ! at most one segment and there is one block per neighbour, so nneigh
    ! segments is always enough. More than one arises from nodes that are
    ! shared by three or more partitions.
    ALLOCATE( SplittedMatrix % MVPack(nneigh) )
    DO nj = 1, nneigh
      P => SplittedMatrix % MVPack(nj)
      ALLOCATE( P % SegIf(nneigh), P % SegStart(nneigh+1), &
                P % Row( MAX(1, SplittedMatrix % MVSendSize(nj)) ) )
      j = SplittedMatrix % MVNeigh(nj)
      l = 0
      P % nseg = 0
      DO ni = 1, nneigh
        i = SplittedMatrix % MVNeigh(ni) + 1
        IfM => SplittedMatrix % IfMatrix(i)
        first = l + 1
        DO k = 1, IfM % NumberOfRows
          IF ( IfM % RowOwner(k) == j ) THEN
            l = l + 1
            P % Row(l) = k
          END IF
        END DO
        IF ( l >= first ) THEN
          P % nseg = P % nseg + 1
          P % SegIf( P % nseg ) = i
          P % SegStart( P % nseg ) = first
        END IF
      END DO
      P % SegStart( P % nseg + 1 ) = l + 1
    END DO
  END SUBROUTINE SParMatVecCommSetup
!----------------------------------------------------------------------


!----------------------------------------------------------------------
! Get Hypre parameters in one central place.
!----------------------------------------------------------------------
  SUBROUTINE SetHypreParameters(Params, hypremethod, Ilun, hypre_dppara, hypre_intpara )
    TYPE(ValueList_t), POINTER :: Params
    INTEGER :: hypremethod
    INTEGER :: ilun
    REAL(KIND=dp) :: hypre_dppara(10), r
    INTEGER :: hypre_intpara(20)

    CHARACTER(:), ALLOCATABLE, TARGET :: PrecMethod, IterativeMethod
    CHARACTER(:), POINTER :: Method
    INTEGER :: hypre_sol, hypre_pre, i, j, k
    LOGICAL :: BPC, Found, GotIt
    CHARACTER(*), PARAMETER :: Caller = 'HypreParameters'

    CALL Info(Caller,'Setting parameters for Hypre solvers',Level=12)

    hypremethod = 0
    ilun = 0
    hypre_dppara = 0.0_dp
    hypre_intpara = 0

    hypre_sol = 0
    hypre_pre = 0

    !---------------------------------------
    !              No  Prec
    ! none         0    x   -
    ! BoomerAMG    1    x   x
    ! AMS          2    x   x
    ! ILU          3    x   x
    ! Parasails    4    x   -
    ! FSAI         5    x   -
    ! PCG          6    -   x
    ! BiCGStab     7    -   x
    ! GMRes        8    -   x
    ! FlexGMRes    9    -   x
    ! LGMRes       10   -   x
    ! COGMRes      11   -   x
    !---------------------------------------

    ! 1st round set the method
    ! 2nd round set the preconditioner!
    ! Many hypre methods can be both preconditioners and solvers.
    DO i=0,1
      j = 0

      IF(i==0) THEN
        hypre_sol = ListGetInteger( Params,'Linear System Method Hypre Index',Found )
        IF(Found ) CYCLE
        IterativeMethod = ListGetString( Params,'Linear System Iterative Method' )
        Method => IterativeMethod
      ELSE
        hypre_pre = ListGetInteger( Params,'Linear System Preconditioning Hypre Index',Found )

        IF(Found ) CYCLE
        PrecMethod = ListGetString(Params,'Linear System Preconditioning',Found)

        IF(.NOT. Found) THEN
          CALL Info(Caller,'"Linear System Preconditioning" not given, assuming "none"')
          PrecMethod = "none"
        END IF
        Method => PrecMethod
      END IF

      IF( Method == 'none' ) THEN
        j = 0
      ELSE IF( Method == 'boomeramg' ) THEN
        j = 1
      ELSE IF( Method == 'ams' ) THEN
        j = 2
      ELSE IF ( SEQL(Method,'ilu') ) THEN
        Ilun = 0
        IF(LEN(Method)>=4) READ( Method(4:), *, END=10 ) ILUn
10      CONTINUE
        j = 3
      ELSE IF( Method == 'parasails' ) THEN
        j = 4
      ELSE IF( Method == 'fsai' ) THEN
        j = 5
      ELSE IF( Method == 'cg' .OR. Method == 'pcg' ) THEN
        j = 6
      ELSE IF( Method == 'bicgstab' ) THEN
        j = 7
      ELSE IF( Method == 'gmres' ) THEN
        j = 8
      ELSE IF( Method == 'flexgmres' ) THEN
        j = 9
      ELSE IF( Method == 'lgmres' ) THEN
        j = 10
      ELSE IF( Method == 'cogmres' ) THEN
        j = 11
      ELSE
        CALL Fatal(Caller,'Invalid method for Hypre: '//TRIM(Method))
      END IF

      IF(i==0) THEN
        CALL Info(Caller,'Using HYPRE iterative method: '//TRIM(IterativeMethod),Level=7)
        hypre_sol = j
      ELSE
        CALL Info(Caller,'Using HYPRE preconditioning method: '//TRIM(PrecMethod),Level=7)
        hypre_pre = j
      END IF
    END DO

    ! Some methods (Krylov methods) can not act as preconditioners!
    IF( ANY( hypre_pre == [6,7,8,9,10,11] ) ) THEN
      CALL Fatal(Caller,'Invalid preconditioner for Hypre: '//TRIM(PrecMethod))
    END IF

    ! Some methods cannot act as solvers!
    IF( ANY( hypre_sol == [0,4,5] ) ) THEN
      CALL Fatal(Caller,'Invalid solver for Hypre: '//TRIM(IterativeMethod))
    END IF

    ! We map the preconditioner + solver to one figure.
    hypremethod = 100 * hypre_sol + hypre_pre
    CALL Info(Caller,'Hypre method index: '//I2S(hypremethod),Level=6)

    DO i=0,1
      IF(i==0) THEN
        j = hypre_pre
      ELSE
        j = hypre_sol
      END IF

      SELECT CASE(j)
      CASE(1) ! BoomerAMG
        hypre_intpara(1) = ListGetInteger( Params,&
            'BoomerAMG Relax Type', Found, DefValue = 3 )

        hypre_intpara(2) = ListGetInteger( Params,&
            'BoomerAMG Coarsen Type', Found, DefValue = 0)

        hypre_intpara(3) = ListGetInteger( Params,&
            'BoomerAMG Num Sweeps', Found, DefValue = 1 )

        hypre_intpara(4) = ListGetInteger( Params,&
            'Boomeramg Max Levels', Found, DefValue = 25 )

        hypre_intpara(5) = ListGetInteger( Params,&
            'BoomerAMG Interpolation Type', Found, DefValue = 0 )

        hypre_intpara(6) = ListGetInteger( Params,&
            'BoomerAMG Smooth Type', Found, DefValue = 6 )

        hypre_intpara(7) = ListGetInteger( Params,&
            'BoomerAMG Cycle Type', Found, DefValue = 1)

        BPC = ListGetLogical( Params, 'Block Preconditioner', Found )

        hypre_intpara(8) = ListGetInteger( Params, 'BoomerAMG Num Functions', Found )
        k = CurrentModel % Solver % Variable % DOFs
        IF (.NOT.Found)  THEN
          IF (BPC) THEN
            hypre_intpara(8) = 1
          ELSE
            hypre_intpara(8) = k
          END IF
        ELSE IF ( .NOT.BPC .AND. (hypre_intpara(8) /= k) ) THEN
          WRITE(Message,'(A,I0,A,I0)') 'Read > BoomerAMG Num Functions < value ',&
              hypre_intpara(8), ', not equal to DOFs of solver variable ',k
          CALL Warn(Caller,Message)
        END IF

        hypre_dppara(1) = ListGetCReal( Params,&
            'BoomerAMG Strong Threshold', Found, DefValue = 0.25_dp)

      CASE(2) ! AMS
        ! The numbering follows the old convention.
        hypre_intpara(1) = ListGetInteger( Params,&
            'AMS Max Iterations', Found, DefValue = 1 )

        hypre_dppara(1) = ListGetCReal( Params,&
            'AMS Tolerance', Found, DefValue = 1.0d-6 )

        hypre_intpara(2) = ListGetInteger( Params,&
            'AMS Cycle Type', Found, DefValue = 1)  ! 1-14

        hypre_intpara(3) = ListGetInteger( Params,&
            'AMS Relax Type', Found, DefValue = 2 )
        hypre_intpara(4) = ListGetInteger( Params,&
            'AMS Relax Times', Found, DefValue = 1 )

        hypre_dppara(2) = ListGetCReal( Params,&
            'AMS Relax Weight', Found, DefValue = 1.0_dp )
        hypre_dppara(3) = ListGetCReal( Params,&
            'AMS Relax Omega', Found, DefValue = 1.0_dp )
        hypre_dppara(4) = ListGetCReal( Params,&
            'AMS Alpha Threshold', Found, DefValue = 0.25_dp )
        hypre_dppara(5) = ListGetCReal( Params,&
            'AMS Beta Threshold', Found, DefValue = 0.25_dp )

        IF( ListGetLogical( Params,&
            'AMS Singular Matrix', Found ) ) hypre_intpara(5) = 1

      CASE(3) ! ILU
        hypre_intpara(1) = ListGetInteger( Params,&
            'ILU Max Iterations', Found, DefValue = 1 )

        hypre_intpara(2) = ListGetInteger( Params,&
            'ILU Reordering', Found, DefValue = 0 )

        hypre_intpara(3) = ListGetInteger( Params,&
            'ILU Max Nonzeros Per Row', Found, DefValue = 0 )

        hypre_intpara(4) = ListGetInteger( Params,&
            'ILU Schur Max Iterations', Found, DefValue = 0 )

        hypre_intpara(5) = ListGetInteger( Params,&
            'ILU Trisolve Direct', Found, DefValue = 0 )

        hypre_dppara(1) = ListGetCReal( Params,&
            'ILU Tolerance', Found, DefValue = 0.0_dp)

        hypre_dppara(2) = ListGetCReal( Params,&
            'ILU Drop Threshold', Found, DefValue = 0.0_dp)

        hypre_dppara(3) = ListGetCReal( Params,&
            'ILU NSH Drop Threshold', Found, DefValue = 0.0_dp)

      CASE(4) ! Parasails
        hypre_intpara(1) = ListGetInteger( Params,&
            'ParaSails Symmetry', Found, DefValue = 0 )

        hypre_intpara(2) = ListGetInteger( Params,&
            'ParaSails Maxlevel', Found, DefValue = 1)

        hypre_dppara(1) = ListGetCReal( Params,&
            'ParaSails Threshold', Found, DefValue = -0.95_dp)

        hypre_dppara(2) = ListGetCReal( Params,&
            'ParaSails Filter', Found, DefValue = -0.95_dp)

      CASE(5) ! FSAI
        hypre_intpara(1) = ListGetInteger( Params,&
            'FSAI Max Steps', Found, DefValue = 5 )
        hypre_intpara(2) = ListGetInteger( Params,&
            'FSAI Max Step Size', Found, DefValue = 3 )

        hypre_dppara(1) = ListGetCReal( Params,&
            'FSAI Kap Tolerance', Found, DefValue = 1.0d-3 )


      CASE(6) ! PCG
        IF( ListGetLogical(Params,'PCG Two Norm',Found ) ) THEN
          hypre_intpara(11) = 1
        END IF
        ! Same true residual control as for the native Krylov methods. With it
        ! the stopping test is ||b-Ax||/||b|| as in the native solvers, and the
        ! true residual is recomputed to confirm convergence. Any nonzero value
        ! maps to this: Hypre's periodic check (RecomputeResidualP) replaces r
        ! by b-Ax, which restarts CG and multiplied the iterations by ~10.
        k = ListGetInteger( Params,'Linear System Residual Check Interval',GotIt, DefValue = -1 )
        IF( k /= 0 ) THEN
          IF(.NOT. Found) hypre_intpara(11) = 1
          hypre_intpara(14) = 1
        END IF
        !IF( ListGetLogical(Params,'PCG Set Flex',Found ) ) THEN
        !  hypre_intpara(12) = 1
        !END IF

      CASE(7) ! BiCGStab

      CASE(8) ! GMRes

      CASE(9) ! FlexGMRes

      CASE(10) ! LGMRes
        hypre_intpara(11) = ListGetInteger( Params,&
            'HYPRE LGmRes Aug Dim', Found, DefValue = 2 )

      CASE(11) ! COGGMRes
        hypre_intpara(11) = ListGetInteger( Params,&
            'HYPRE COGMRes Unroll', Found, DefValue = 0 )
        hypre_intpara(12) = ListGetInteger( Params,&
            'HYPRE COGMRes CGS', Found, DefValue = 0 )

      END SELECT

      ! These are used by many
      IF(j>5) THEN
        hypre_dppara(6) = ListGetCReal( Params,&
            'HYPRE Absolute Tolerance', Found, DefValue = 0.0_dp )
      END IF

      IF(j>7) THEN
        hypre_intpara(10) = ListGetInteger( Params,&
            'HYPRE GmRes Dimension', Found, DefValue = 100 )
      END IF

    END DO

    ! Toggle between the row by row HYPRE_IJMatrixAddToValues assembly (one Hypre
    ! call per row) and the bulk assembly (one call for the whole local block).
    ! Bulk assembly is default, use row-by-row if bulk is too large and overflows.
    IF ( ListGetLogical( Params, 'Hypre Assemble Row By Row', Found ) ) hypre_intpara(20) = 1


  END SUBROUTINE SetHypreParameters



!----------------------------------------------------------------------
  SUBROUTINE SParInitSolve( SourceMatrix,XVec,RHSVec,RVec, &
          ParallelInfo, UpdateMatrix )
!----------------------------------------------------------------------
! Initialize Parallel Solve
!----------------------------------------------------------------------

    TYPE (Matrix_t) :: SourceMatrix
    LOGICAL :: UpdateMatrix
    TYPE (ParallelInfo_t), TARGET :: ParallelInfo
    REAL(KIND=dp), DIMENSION(:) :: XVec, RHSVec,RVec

!----------------------------------------------------------------------

    ! Local variables

    REAL(KIND=dp), POINTER :: TmpRHSVec(:)
    INTEGER :: i, j, k, l, n, grow, gcol
    INTEGER :: nodeind, ifind, dd, rowind, ierr
    TYPE (BasicMatrix_t), POINTER :: CurrIf
    TYPE (GlueTableT), POINTER :: GT
    TYPE (SplittedMatrixT), POINTER :: SplittedMatrix

    LOGICAL :: NeedMass, NeedDamp, NeedPrec, NeedILU, found
!----------------------------------------------------------------------

    GlobalData     => SourceMatrix % ParMatrix
    CALL SetMatrixParEnv( SourceMatrix )
    SplittedMatrix => Globaldata % SplittedMatrix

    GlobalData % DOFs  = 1
    GlobalData % ParallelInfo => ParallelInfo

    ! Not inside the IF below on purpose: Multigrid and ParStokes call in with
    ! > UpdateMatrix < false, and the matrix-vector products that follow read
    ! these values either way.
    CALL EnsureInsideMatrixValues( SplittedMatrix )

    IF ( UpdateMatrix ) THEN
      ! The source matrix may have lost some of the arrays after the splitted matrix
      ! was created, e.g. FCT detaches the mass matrix temporarily. Glue only what exists.
      NeedMass = ASSOCIATED(SplittedMatrix % InsideMatrix % MassValues) .AND. &
          ASSOCIATED(SourceMatrix % MassValues)
      NeedDamp = ASSOCIATED(SplittedMatrix % InsideMatrix % DampValues) .AND. &
          ASSOCIATED(SourceMatrix % DampValues)
      NeedPrec = ASSOCIATED(SplittedMatrix % InsideMatrix % PrecValues) .AND. &
          ASSOCIATED(SourceMatrix % PrecValues)

      NeedILU = .FALSE.
      DO i=1,ParEnv % PEs
        IF (SplittedMatrix % IfMatrix(i) % NumberOfRows>0) THEN
          NeedILU = ALLOCATED(SplittedMatrix % IfMatrix(i) % ILUValues)
          EXIT
        END IF
      END DO

      CALL ZeroSplittedMatrix( SplittedMatrix )
      !------------------------------------------------------------------
      !
      ! Copy the Matrix % Values into SplittedMatrix
      !
      !------------------------------------------------------------------

      ! Speed up interface lookup by sorting indeces in advance
      ! -------------------------------------------------------
      ALLOCATE(OrderList(ParEnv % PEs))

      DO i=1,ParEnv % PEs
        CurrIf => SplittedMatrix % NbsIfMatrix(i)
        n = CurrIf % NumberOfRows
        IF ( n>0 ) THEN
          ALLOCATE(OrderList(i) % NbsGorder(n), OrderList(i) % NbsGrows(n))
          DO j=1,n
            OrderList(i) % NbsGorder(j) = j
          END DO
          OrderList(i) % NbsGrows = CurrIf % GRows
          CALL SortI(n, OrderList(i) % NbsGRows, OrderList(i) % NbsGorder)
        END IF

        CurrIf => SplittedMatrix % IfMatrix(i)
        n = CurrIf % NumberOfRows
        IF ( n > 0 )THEN
          ALLOCATE(OrderList(i) % IfGorder(n), OrderList(i) % IfGrows(n))
          DO j=1,n
            OrderList(i) % IfGorder(j) = j
          END DO
          OrderList(i) % IfGrows = CurrIf % GRows
          CALL SortI(n, OrderList(i) % IfGRows, OrderList(i) % IfGorder)
        END IF
      END DO

      GT => SplittedMatrix % GlueTable
      DO i = 1, SourceMatrix % NumberOfRows

         GRow = ParallelInfo % GlobalDOFs(i)
         DO j = SourceMatrix % Rows(i),SourceMatrix % Rows(i+1) - 1

            GCol = ParallelInfo % GlobalDOFs(SourceMatrix % Cols(j))

            IF ( GT % Inds(j)>0 ) THEN
               SplittedMatrix % InsideMatrix % Values( GT % Inds(j) ) = &
                    SplittedMatrix % InsideMatrix % Values( &
                       GT % Inds(j) ) + SourceMatrix % Values(j)

               IF ( NeedPrec ) &
                  SplittedMatrix % InsideMatrix % PrecValues( GT % Inds(j) ) = &
                       SplittedMatrix % InsideMatrix % PrecValues( &
                        GT % Inds(j) ) + SourceMatrix % PrecValues(j)
               IF ( NeedMass ) &
                  SplittedMatrix % InsideMatrix % MassValues( GT % Inds(j) ) = &
                       SplittedMatrix % InsideMatrix % MassValues( &
                        GT % Inds(j) ) + SourceMatrix % MassValues(j)
               IF ( NeedDamp ) &
                  SplittedMatrix % InsideMatrix % DampValues( GT % Inds(j) ) = &
                       SplittedMatrix % InsideMatrix % DampValues( &
                          GT % Inds(j) ) + SourceMatrix % DampValues(j)
               IF ( NeedILU ) &
                  SplittedMatrix % InsideMatrix % ILUValues( GT % Inds(j) ) = &
                       SplittedMatrix % InsideMatrix % ILUValues( &
                          GT % Inds(j) ) + SourceMatrix % ILUValues(j)

            ELSE IF ( (GT % Inds(j) + ParEnv % PEs) >= 0 ) THEN

               ifind = ABS(GT % Inds(j))
               CurrIf => SplittedMatrix % IfMatrix(ifind)

               RowInd = -1
               IF ( CurrIf % NumberOfRows > 0 ) THEN
                  RowInd = SearchIAItem( CurrIf % NumberOfRows, OrderList(ifind) % IfGRows, &
                             GRow, OrderList(ifind) % IfGorder )
!                 RowInd = SearchIAItem( CurrIf % NumberOfRows, CurrIf % GRows, GRow )
               END IF

               IF ( RowInd /= -1 ) THEN
                  DO l = CurrIf % Rows(rowind), CurrIf % Rows(rowind+1)-1

                     IF ( GCol == CurrIf % Cols(l) ) THEN
                        CurrIf % Values(l) = CurrIf % Values(l) + SourceMatrix % Values(j)
                        IF ( NeedPrec ) &
                          CurrIf % PrecValues(l) = CurrIf % PrecValues(l) + &
                               SourceMatrix % PrecValues(j)
                        IF ( NeedMass ) &
                          CurrIf % MassValues(l) = CurrIf % MassValues(l) + &
                               SourceMatrix % MassValues(j)
                        IF ( NeedDamp ) &
                          CurrIf % DampValues(l) = CurrIf % DampValues(l) + &
                               SourceMatrix % DampValues(j)
                        IF ( NeedILU ) &
                          CurrIf % ILUValues(l) = CurrIf % ILUValues(l) + &
                               SourceMatrix % ILUValues(j)
                        EXIT
                     END IF

                  END DO
               END IF

            ELSE IF ((GT % Inds(j) + (2*ParEnv % PEs)) >= 0) THEN

               ifind = -ParEnv % PEs + ABS(GT % Inds(j))
               CurrIf => SplittedMatrix % NbsIfMatrix(ifind)

               RowInd = -1
               IF ( CurrIf % NumberOfRows > 0 ) THEN
                  RowInd = SearchIAItem( CurrIf % NumberOfRows, OrderList(ifind) % NbsGRows, &
                               GRow, OrderList(ifind) % NbsGorder )
!                 RowInd = SearchIAItem( CurrIf % NumberOfRows, CurrIf % GRows, GRow )
               END IF

               IF ( RowInd /= -1 ) THEN
                  DO l = CurrIf % Rows(RowInd), CurrIf % Rows(RowInd+1)-1
                     IF ( GCol == CurrIf % Cols(l) ) THEN
                        CurrIf % Values(l) = CurrIf % Values(l) + SourceMatrix % Values(j)
                        IF ( NeedPrec ) &
                           CurrIf % PrecValues(l) = CurrIf % PrecValues(l) + &
                                SourceMatrix % PrecValues(j)
                        IF ( NeedMass ) &
                           CurrIf % MassValues(l) = CurrIf % MassValues(l) + &
                                SourceMatrix % MassValues(j)
                        IF ( NeedDamp ) &
                           CurrIf % DampValues(l) = CurrIf % DampValues(l) + &
                                SourceMatrix % DampValues(j)
                        IF ( NeedILU ) &
                           CurrIf % ILUValues(l) = CurrIf % ILUValues(l) + &
                                SourceMatrix % ILUValues(j)
                        EXIT
                     END IF
                  END DO
               END IF
            END IF
         END DO
      END DO

      CALL GlueFinalize( SourceMatrix, SplittedMatrix, ParallelInfo )

      !
      ! Initialize Right-Hand-Side:
      ! ---------------------------
      IF ( .NOT. ASSOCIATED( SplittedMatrix % TmpXVec ) ) THEN
         ALLOCATE( SplittedMatrix % InsideMatrix % RHS(  &
           SplittedMatrix % InsideMatrix % NumberOfRows ) )
         SPlittedMatrix % InsideMatrix % RHS = 0

         ALLOCATE( SplittedMatrix % TmpXVec( SplittedMatrix %  &
                    InsideMatrix % NumberOfRows ) )
         SplittedMatrix % TmpXVec = 0

         ALLOCATE( SplittedMatrix % TmpRVec( SplittedMatrix %  &
                    InsideMatrix % NumberOfRows ) )
         SplittedMAtrix % TmpRVec = 0
      END IF

      IF ( .NOT. ALLOCATED( SplittedMatrix % MVNeigh ) ) THEN
        CALL SParMatVecCommSetup( SplittedMatrix )
      END IF

      DEALLOCATE(OrderList)
    END IF

    CALL SParUpdateRHS( SourceMatrix, RHSVec, ParallelInfo )

    !
    ! Initialize temporary XVec and RVec for iterator. The
    ! originals contain also the items on interfaces.
    ! -------------------------------------------------------------
    CALL SParUpdateSolve( SourceMatrix, XVec, RVec )
    !
    ! Set up the preconditioner:
    ! --------------------------
    IF ( .NOT.SPlittedMatrix % InsideMatrix % Ordered ) &
       CALL CRS_SortMatrix( SplittedMatrix % InsideMatrix )
!----------------------------------------------------------------------
  END SUBROUTINE SParInitSolve
!----------------------------------------------------------------------


!----------------------------------------------------------------------
  SUBROUTINE SParUpdateRHS( SourceMatrix, RHSVec, ParallelInfo )
!----------------------------------------------------------------------
    TYPE (Matrix_t) :: SourceMatrix
    TYPE(ParallelInfo_t) :: ParallelInfo
    REAL(KIND=dp) :: RHSVec(:)
!----------------------------------------------------------------------
    ! Local variables

    REAL(KIND=dp), POINTER :: TmpRHSVec(:)
    TYPE (SplittedMatrixT), POINTER :: SplittedMatrix

!----------------------------------------------------------------------
    SplittedMatrix => SourceMatrix % ParMatrix % SplittedMatrix

    IF (.NOT. ASSOCIATED(SplittedMatrix % InsideMatrix % RHS)) &
         ALLOCATE(SplittedMatrix % InsideMatrix % RHS(SplittedMatrix % InsideMatrix % NumberOfRows))
    TmpRHSVec => SplittedMatrix % InsideMatrix % RHS

    CALL ExchangeRHSIf( SourceMatrix, SplittedMatrix, &
            ParallelInfo, RHSVec, TmpRHSVec )
!----------------------------------------------------------------------
  END SUBROUTINE SParUpdateRHS
!----------------------------------------------------------------------


!----------------------------------------------------------------------
  SUBROUTINE SParUpdateSolve( SourceMatrix, x, r )
!----------------------------------------------------------------------
    REAL(KIND=dp) :: x(:),r(:)
    TYPE(Matrix_t) :: SourceMatrix
!----------------------------------------------------------------------
    TYPE(ParallelInfo_t), POINTER :: ParallelInfo
    INTEGER :: i,j,k
    REAL(KIND=dp), POINTER :: TmpXVec(:),TmpRVec(:)
!----------------------------------------------------------------------
    ParallelInfo => SourceMatrix % ParMatrix % ParallelInfo
    IF (.NOT. ASSOCIATED(SourceMatrix % ParMatrix % SplittedMatrix % TmpXVec)) &
         ALLOCATE(SourceMatrix % ParMatrix % SplittedMatrix % TmpXVec( &
          SourceMatrix % ParMatrix % SplittedMatrix % InsideMatrix % NumberOfRows))
    TmpXVec => SourceMatrix % ParMatrix % SplittedMatrix % TmpXVec
    IF (.NOT. ASSOCIATED(SourceMatrix % ParMatrix % SplittedMatrix % TmpRVec)) &
         ALLOCATE(SourceMatrix % ParMatrix % SplittedMatrix % TmpRVec( &
          SourceMatrix % ParMatrix % SplittedMatrix % InsideMatrix % NumberOfRows))
    TmpRVec => SourceMatrix % ParMatrix % SplittedMatrix % TmpRVec

    j = 0
    DO i = 1, SourceMatrix % NumberOfRows
       IF ( ParallelInfo % NeighbourList(i) % Neighbours(1) == ParEnv % MyPE ) THEN
          j = j + 1
          TmpXVec(j) = x(i)
          TmpRVec(j) = r(i)
       END IF
    END DO
!----------------------------------------------------------------------
  END SUBROUTINE SParUpdateSolve
!----------------------------------------------------------------------


!----------------------------------------------------------------------
  SUBROUTINE SParUpdateResult( SourceMatrix, XVec, RVec, GlobalUpdate )
!----------------------------------------------------------------------
    TYPE (Matrix_t) :: SourceMatrix
    LOGICAL :: GlobalUpdate
    REAL(KIND=dp) :: XVec(:), RVec(:)
!----------------------------------------------------------------------
    ! Local variables

    REAL(KIND=dp), POINTER :: TmpXVec(:), TmpRVec(:)
    INTEGER, ALLOCATABLE :: VecEPerNB(:)
    TYPE(ParallelInfo_t), POINTER :: ParallelInfo
    INTEGER :: i, j, k, nbind
    TYPE (SplittedMatrixT), POINTER :: SplittedMatrix

!----------------------------------------------------------------------

    ! Collect the result:
    ! -------------------
    SplittedMatrix => SourceMatrix % ParMatrix % SplittedMatrix
    ParallelInfo => SourceMatrix % ParMatrix % ParallelInfo

    TmpXVec => SplittedMatrix % TmpXVec
    TmpRVec => SplittedMatrix % TmpRVec

    IF(.NOT. ASSOCIATED(SourceMatrix % Rhs) ) THEN
      CALL Info('SParUpdateResult','Rhs is not yet associated!?',Level=20)
      ALLOCATE( SourceMatrix % Rhs(SourceMatrix % NumberOfRows) )
      SourceMatrix % Rhs = 0.0_dp
    END IF

    j = 0
    DO i = 1, SourceMatrix % NumberOfRows
       IF ( ParallelInfo % NeighbourList(i) % Neighbours(1) == ParEnv % MyPE ) THEN
         j = j + 1
         XVec(i) = TmpXVec(j)
         RVec(i) = TmpRVec(j)
       ELSE
         Rvec(i) = SourceMatrix % RHS(i)
       END IF
    END DO

    IF ( .NOT. GlobalUpdate ) RETURN

    ALLOCATE( VecEPerNB( ParEnv % PEs ) )
    VecEPerNB = 0
    DO i = 1, SourceMatrix % NumberOfRows
       IF ( SIZE(ParallelInfo % NeighbourList(i) % Neighbours) > 1 ) THEN
          IF ( ParallelInfo % NeighbourList(i) % Neighbours(1) == ParEnv % MyPE ) THEN
             DO j = 1, SIZE(ParallelInfo % NeighbourList(i) % Neighbours)
               IF (ParallelInfo % NeighbourList(i) % Neighbours(j)/=ParEnv % MyPE) THEN
                 nbind = ParallelInfo % NeighbourList(i) % Neighbours(j) + 1
                 VecEPerNB(nbind) = VecEPerNB(nbind) + 1

                 SplittedMatrix % ResBuf(nbind) % ResVal(VecEPerNB(nbind)) = &
                      XVec(i)
                 SplittedMatrix % ResBuf(nbind) % ResInd(VecEPerNB(nbind)) = &
                   ParallelInfo % GlobalDOFs(i)
               END IF
             END DO
          END IF
       END IF
    END DO

    CALL ExchangeResult( SourceMatrix, SplittedMatrix, ParallelInfo, XVec )

#if 0
    VecEPerNB = 0
    DO i = 1, SourceMatrix % NumberOfRows
       k = (SourceMatrix % INVPerm(i) + DOFs-1) / DOFs
       IF ( SIZE(ParallelInfo % NeighbourList(k) % Neighbours) > 1 ) THEN
          IF ( ParallelInfo % NeighbourList(k) % Neighbours(1) == ParEnv % MyPE ) THEN
             DO j = 1, SIZE(ParallelInfo % NeighbourList(k) % Neighbours)
               IF (ParallelInfo % NeighbourList(k) % Neighbours(j)/=ParEnv % MyPE) THEN
                 nbind = ParallelInfo % NeighbourList(k) % Neighbours(j) + 1
                 VecEPerNB(nbind) = VecEPerNB(nbind) + 1

                 SplittedMatrix % ResBuf(nbind) % ResVal(VecEPerNB(nbind)) = &
                      RVec(i)
                 SplittedMatrix % ResBuf(nbind) % ResInd(VecEPerNB(nbind)) = &
                   ParallelInfo % GlobalDOFs(k)*DOFs - (DOFs-1-MOD( i-1, DOFs))
               END IF
             END DO
          END IF
       END IF
     END DO

     CALL ExchangeResult( SourceMatrix, SplittedMatrix, ParallelInfo, RVec, DOFs )
#endif
     !
     ! Clean the work space:
     !----------------------
     DEALLOCATE( VecEPerNB )
!----------------------------------------------------------------------
  END SUBROUTINE SParUpdateResult
!----------------------------------------------------------------------



!----------------------------------------------------------------------
!> Create continuous numbering for the dofs expected by some linear solvers.
!----------------------------------------------------------------------
  SUBROUTINE ContinuousNumbering(ParallelInfo, Mperm, Aperm, Owner, &
              nin, Mesh, nOwn, gStart )
!--------------------------------------------------------------------
     INTEGER :: Mperm(:), Aperm(:), Owner(:)
     TYPE(Mesh_t), OPTIONAL :: Mesh
     INTEGER, OPTIONAL :: nin
     TYPE(ParallelInfo_t) :: ParallelInfo
     INTEGER, OPTIONAL :: nOwn, gStart

     INTEGER, ALLOCATABLE :: neigh(:), sz(:),buf_a(:,:),buf_g(:,:), &
                  buf_aa(:), buf_gg(:)
     INTEGER, ALLOCATABLE :: n_nownbuf(:),g_nownbuf(:),i_nownbuf(:)
     INTEGER, POINTER :: nb(:)
     LOGICAL, POINTER :: isNeighbour(:)
     INTEGER :: min_id,max_id,my_id,next_id,prev_id, active_neighbours
     INTEGER :: i,j,k,src,n,nob,gind,gindp,ssz,status(MPI_STATUS_SIZE),ierr,nneigh

     Owner = 0; Aperm = 0;
     IF(PRESENT(nin)) THEN
       n=nin
     ELSE
       n = SIZE(ParallelInfo % GlobalDOFs)
     END IF

     IF(PRESENT(Mesh)) THEN
       ALLOCATE(isNeighbour(ParEnv % PEs))
       nneigh = MeshNeighbours(Mesh,isNeighbour)
     ELSE
       nneigh = ParEnvNeighbourCount( ParEnv )
       isNeighbour => ParEnv % IsNeighbour
     ENDIF

     DO min_id=0,Parenv % PEs-1
       IF ( ParEnv % Active(min_id+1) ) EXIT
     END DO

     DO max_id=Parenv % PEs-1,0,-1
       IF ( ParEnv % Active(max_id+1) ) EXIT
     END DO

     my_id = ParEnv % MyPE

     ! receive our lowest index:
     ! -------------------------
     gind = 0
     IF ( my_id /= min_id ) THEN
       DO prev_id=my_id-1,0,-1
         IF ( ParEnv % Active(prev_id+1) ) EXIT
       END DO
       CALL MPI_RECV( gind, 1, MPI_INTEGER, &
           prev_id, 801, ELMER_COMM_WORLD, status, ierr )
     END IF

     IF(PRESENT(gStart)) gStart = gind

     ! give a number to dofs owned by us:
     ! -----------------------------------
     gindp = gind
     DO i=1,n
       nb => ParallelInfo % NeighbourList(i) % Neighbours
       IF ( nb(1)==my_id .OR. ALL(nb/=my_id) ) THEN
         Owner(i) = 1
         gind = gind + 1
         Aperm(i) = gind
       END IF
     END DO


     ! Compute the number of dofs owned
     IF (PRESENT(nOwn)) nOwn = gind - gindp

     ! next pe in line needs it's base:
     ! --------------------------------
     IF ( ParEnv % MyPE < max_id ) THEN
       DO next_id=my_id+1,ParEnv % PEs-1
         IF ( ParEnv % Active(next_id+1) ) EXIT
       END DO
       CALL MPI_BSEND( gind, 1, MPI_INTEGER, &
          next_id, 801, ELMER_COMM_WORLD, ierr )
     END IF

     ! the rest is to communicate the numbering of shared dofs
     ! from owners to others that share the dofs:
     ! --------------------------------------------------------
     ALLOCATE(neigh(Parenv % PEs),sz(nneigh))
     neigh=-1
     k = 0
     DO i=1,ParEnv % PEs
       IF ( .NOT. ParEnv % Active(i) ) CYCLE

       IF( IsNeighbour(i) ) THEN
         k = k + 1
         neigh(i) = k
       END IF
     END DO

     sz = 0
     DO i=1,n
       IF ( Owner(i)==1 ) THEN
         nb => ParallelInfo % NeighbourList(i) % Neighbours
         IF(nb(1) == my_id) THEN
           DO j=2,SIZE(nb)
             k = neigh(nb(j)+1)
             IF(k<=0) CYCLE
             sz(k) = sz(k) + 1
           END DO
         END IF
       END IF
     END DO


     ALLOCATE( buf_a(MAXVAL(sz),nneigh), &
               buf_g(MAXVAL(sz),nneigh))

     nob = COUNT(owner==0)
     DO i=1,n
       nb => ParallelInfo % NeighbourList(i) % Neighbours
       IF(Owner(i)==1.AND. nb(1)/=my_id) nob=nob+1
     END DO
     ALLOCATE( n_nownbuf(nob), g_nownbuf(nob), i_nownbuf(nob) )

     sz  = 0
     nob = 0
     DO i=1,n
       IF ( Owner(i)==1 ) THEN
         nb => ParallelInfo % NeighbourList(i) % Neighbours
         IF(nb(1)==my_id) THEN
           DO j=2,SIZE(nb)
             k = neigh(nb(j)+1)
             IF(k<=0) CYCLE
             sz(k) = sz(k) + 1
             buf_a(sz(k),k) = Aperm(i)
             buf_g(sz(k),k) = ParallelInfo % GlobalDOFs(i)
           END DO
         END IF
       ELSE
         nob = nob + 1
         i_nownbuf(nob) = nob
         n_nownbuf(nob) = i
         g_nownbuf(nob) = ParallelInfo % GlobalDOFs(i)
       END IF
     END DO
     IF ( nob>0 ) CALL SortI( nob,g_nownbuf,n_nownbuf )

     active_neighbours = 0
     DO i=1,ParEnv % PEs
       IF ( .NOT. ParEnv % Active(i) ) CYCLE

       IF ( isNeighbour(i) ) THEN
         active_neighbours = active_neighbours+1
         k = neigh(i)
         ssz = sz(k)
         CALL MPI_BSEND( ssz,1,MPI_INTEGER,i-1,802,ELMER_COMM_WORLD,ierr )
         IF ( ssz>0 ) THEN
           CALL MPI_BSEND( buf_a(1:ssz,k),ssz,MPI_INTEGER,i-1,803,ELMER_COMM_WORLD,ierr )
           CALL MPI_BSEND( buf_g(1:ssz,k),ssz,MPI_INTEGER,i-1,804,ELMER_COMM_WORLD,ierr )
         END IF
       END IF
     END DO

     DEALLOCATE( buf_a, buf_g, neigh, sz )

     DO i=1,active_neighbours
       CALL MPI_RECV( ssz,1,MPI_INTEGER,MPI_ANY_SOURCE,802,ELMER_COMM_WORLD,status,ierr )
       IF ( ssz>0 ) THEN
         src = status(MPI_SOURCE)
         ALLOCATE( buf_aa(ssz), buf_gg(ssz) )

         CALL MPI_RECV( buf_aa,ssz,MPI_INTEGER,src,803,ELMER_COMM_WORLD,status,ierr )
         CALL MPI_RECV( buf_gg,ssz,MPI_INTEGER,src,804,ELMER_COMM_WORLD,status,ierr )

         DO j=1,ssz
           k = SearchIAItem( nob, g_nownbuf, buf_gg(j), i_nownbuf )
           IF ( k>0 ) Aperm(n_nownbuf(k)) = buf_aa(j)
         END DO

         DEALLOCATE( buf_aa, buf_gg )
       END IF
     END DO

     IF(PRESENT(Mesh)) DEALLOCATE(isNeighbour)
     DEALLOCATE( n_nownbuf, g_nownbuf, i_nownbuf )

     CALL SParIterActiveBarrier()
!--------------------------------------------------------------------
   END SUBROUTINE ContinuousNumbering
!--------------------------------------------------------------------




!--------------------------------------------------------------------
!> Call the parallel iterative solver
!--------------------------------------------------------------------
RECURSIVE SUBROUTINE SParIterSolver( SourceMatrix, ParallelInfo, XVec, &
    RHSVec, Solver, SParMatrixDesc )

  USE, INTRINSIC :: iso_c_binding

  TYPE (ParallelInfo_t) :: ParallelInfo
  TYPE (Matrix_t) :: SourceMatrix
  REAL(KIND=dp), DIMENSION(:) :: XVec, RHSVec
  TYPE (Solver_t) :: Solver
  TYPE (SParIterSolverGlobalD_t), POINTER :: SParMatrixDesc,SaveGlobalData

  ! Local variables

  TYPE (ErrInfoT) :: ErrInfo
  INTEGER :: i, j, n,grow,gcol, nbind
  TYPE (SplittedMatrixT), POINTER :: SplittedMatrix
  INTEGER :: k, l, nodeind, ifind, dd, rowind, ierr
  TYPE (BasicMatrix_t), POINTER :: CurrIf
  TYPE (GlueTableT), POINTER :: GT

  CHARACTER(:), ALLOCATABLE :: XmlFile
  REAL(KIND=dp) :: hypre_dppara(10) = 0, TOL
  INTEGER :: ILUn, BILU, Rounds, buf(2), src, status(MPI_STATUS_SIZE), ssz,nob, &
      hypremethod,  gind, hypre_intpara(20) = 0

  INTEGER, DIMENSION(:), ALLOCATABLE :: VecEPerNB
  INTEGER, ALLOCATABLE :: Owner(:), Aperm(:)

  REAL(KIND=dp), TARGET :: DummyPrecVals(1)

  REAL(KIND=dp), POINTER :: Vals(:)
  INTEGER, POINTER :: nb(:), Rows(:), Cols(:)

  LOGICAL :: NeedMass, NeedDamp, NeedPrec, NeedILU, Found
  LOGICAL :: NewSetup, UpdateTolerance
  INTEGER :: verbosity

  INTEGER :: nrows, ncols, nnz
  TYPE(ValueList_t), POINTER :: Params
  CHARACTER(LEN=MAX_NAME_LEN) :: PermonOptionsFile
  CHARACTER(KIND=C_CHAR), ALLOCATABLE, TARGET :: PermonOptionsFileC(:)
  INTEGER :: OptLen
  INTEGER,ALLOCATABLE::revdoflist(:)
  INTEGER::inside
  CHARACTER(*), PARAMETER :: Caller = 'SParIterSolver'

  !******************************************************************
  SaveGlobalData => GlobalData
  GlobalData     => SParMatrixDesc
  CALL SetMatrixParEnv( SourceMatrix, SParMatrixDesc )
  SplittedMatrix => SParMatrixDesc % SplittedMatrix

  Rows => SourceMatrix % Rows
  Cols => SourceMatrix % Cols
  Vals => SourceMatrix % Values

  !******************************************************************

  CALL Info(Caller,'Solving linear in parallel with iterative methods',Level=8)

  Params => Solver % Values

  IF (ListGetLogical(Params,'Linear System Use HYPRE', Found )) THEN
#ifdef HAVE_HYPRE
    CALL SolveHypre(SourceMatrix,XVec,RHSVec,Solver,&
        ParallelInfo,SplittedMatrix)
    GlobalData => SaveGlobalData
    RETURN
#else
    CALL Fatal(Caller,'This version has been compiled without HYPRE!')
#endif
  END IF


  IF (ListGetLogical(Params,'Linear System Use Permon', Found )) THEN
#ifdef HAVE_PERMON
    CALL INFO(Caller,'Using permon from sparitersolver',Level=5)
    CALL SolvePermon(SourceMatrix,XVec,RHSVec,Solver,&
        ParallelInfo,SplittedMatrix)
    GlobalData => SaveGlobalData
    RETURN
#else
    CALL Fatal(Caller,'This version has been compiled without Permon!')
#endif
  END IF

  NeedILU = .FALSE.
  DO i=1,ParEnv % PEs
    IF ( SplittedMatrix % IfMatrix(i) % NumberOFRows>0 ) THEN
      NeedILU = ALLOCATED( SplittedMatrix % IfMatrix(i) % ILUValues )
      EXIT
    END IF
  END DO
  ! The source matrix may have lost some of the arrays after the splitted matrix
  ! was created, e.g. FCT detaches the mass matrix temporarily. Glue only what exists.
  NeedMass = ASSOCIATED( SplittedMatrix % InsideMatrix % MassValues ) .AND. &
      ASSOCIATED( SourceMatrix % MassValues )
  NeedDamp = ASSOCIATED( SplittedMatrix % InsideMatrix % DampValues ) .AND. &
      ASSOCIATED( SourceMatrix % DampValues )
  NeedPrec = ASSOCIATED( SplittedMatrix % InsideMatrix % PrecValues ) .AND. &
      ASSOCIATED( SourceMatrix % PrecValues )

  CALL ZeroSplittedMatrix( SplittedMatrix )

  !------------------------------------------------------------------
  !
  ! Copy the Matrix % Values into SplittedMatrix
  !
  !------------------------------------------------------------------

  CALL Info(Caller,'Copying Matrix values into SplittedMatrix',Level=20)
  CALL ResetTimer('SplittedMatrix')


  ! Speed up interface lookup by sorting indeces in advance
  ! -------------------------------------------------------
  ALLOCATE(OrderList(ParEnv % PEs))

  DO i=1,ParEnv % PEs
    CurrIf => SplittedMatrix % NbsIfMatrix(i)
    n = CurrIf % NumberOfRows
    IF ( n>0 ) THEN
      ALLOCATE(OrderList(i) % NbsGorder(n), OrderList(i) % NbsGrows(n))
      DO j=1,n
        OrderList(i) % NbsGorder(j) = j
      END DO
      OrderList(i) % NbsGrows = CurrIf % GRows
      CALL SortI(n, OrderList(i) % NbsGRows, OrderList(i) % NbsGorder)
    END IF

    CurrIf => SplittedMatrix % IfMatrix(i)
    n = CurrIf % NumberOfRows
    IF ( n > 0 )THEN
      ALLOCATE(OrderList(i) % IfGorder(n), OrderList(i) % IfGrows(n))
      DO j=1,n
        OrderList(i) % IfGorder(j) = j
      END DO
      OrderList(i) % IfGrows = CurrIf % GRows
      CALL SortI(n, OrderList(i) % IfGRows, OrderList(i) % IfGorder)
    END IF
  END DO


  GT => SplittedMatrix % GlueTable
  DO i = 1, SourceMatrix % NumberOfRows
     GRow = ParallelInfo % GlobalDOFs(i)

     DO j = SourceMatrix % Rows(i),SourceMatrix % Rows(i+1) - 1

        GCol = ParallelInfo % GlobalDOFs(SourceMatrix % Cols(j))

        IF ( GT % Inds(j) > 0 ) THEN
           SplittedMatrix % InsideMatrix % Values( GT % Inds(j) ) = &
                SplittedMatrix % InsideMatrix % Values( &
                   GT % Inds(j) ) + SourceMatrix % Values(j)

           IF ( NeedPrec ) &
              SplittedMatrix % InsideMatrix % PrecValues( GT % Inds(j) ) = &
                   SplittedMatrix % InsideMatrix % PrecValues( &
                      GT % Inds(j) ) + SourceMatrix % PrecValues(j)
           IF ( NeedMass ) &
              SplittedMatrix % InsideMatrix % MassValues( GT % Inds(j) ) = &
                   SplittedMatrix % InsideMatrix % MassValues( &
                      GT % Inds(j) ) + SourceMatrix % MassValues(j)
           IF ( NeedDamp ) &
              SplittedMatrix % InsideMatrix % DampValues( GT % Inds(j) ) = &
                   SplittedMatrix % InsideMatrix % DampValues( &
                      GT % Inds(j) ) + SourceMatrix % DampValues(j)
           IF ( NeedILU ) &
              SplittedMatrix % InsideMatrix % ILUValues( GT % Inds(j) ) = &
                   SplittedMatrix % InsideMatrix % ILUValues( &
                      GT % Inds(j) ) + SourceMatrix % ILUValues(j)

        ELSE IF ( (GT % Inds(j) + ParEnv % PEs) >= 0 ) THEN

           ifind = ABS(GT % Inds(j))
           CurrIf => SplittedMatrix % IfMatrix(ifind)

           RowInd = -1

           IF ( CurrIf % NumberOfRows > 0 ) THEN
              RowInd = SearchIAItem( CurrIf % NumberOfRows, OrderList(ifind) % IfGRows, &
                            GRow, OrderList(ifind) % IfgOrder )
!             RowInd = SearchIAItem( CurrIf % NumberOfRows, CurrIf % GRows, GRow )
           END IF
           IF ( RowInd /= -1 ) THEN
              DO l = CurrIf % Rows(rowind), CurrIf % Rows(rowind+1)-1

                 IF ( GCol == CurrIf % Cols(l) ) THEN
                    CurrIf % Values(l) = CurrIf % Values(l) + &
                         SourceMatrix % Values(j)
                    IF ( NeedPrec ) &
                       CurrIf % PrecValues(l) = CurrIf % PrecValues(l) + &
                            SourceMatrix % PrecValues(j)
                    IF ( NeedMass ) &
                       CurrIf % MassValues(l) = CurrIf % MassValues(l) + &
                            SourceMatrix % MassValues(j)
                    IF ( NeedDamp ) &
                       CurrIf % DampValues(l) = CurrIf % DampValues(l) + &
                            SourceMatrix % DampValues(j)
                    IF ( NeedILU ) &
                       CurrIf % ILUValues(l) = CurrIf % ILUValues(l) + &
                            SourceMatrix % ILUValues(j)
                    EXIT
                 END IF
              END DO
           END IF

        ELSE IF ((GT % Inds(j) + (2*ParEnv % PEs)) >= 0) THEN


  ! Sync neighbour information, if changed by the above ^:
  ! ------------------------------------------------------
           ifind = -ParEnv % PEs + ABS(GT % Inds(j))
           CurrIf => SplittedMatrix % NbsIfMatrix(ifind)

           RowInd = -1
           IF ( CurrIf % NumberOfRows > 0 ) THEN
              RowInd = SearchIAItem( CurrIf % NumberOfRows, OrderList(ifind) % NbsGRows, &
                          GRow, OrderList(ifind) % NbsgOrder )
!             RowInd = SearchIAItem( CurrIf % NumberOfRows, CurrIf % GRows, GRow )
           END IF

           IF ( RowInd /= -1 ) THEN
              DO l = CurrIf % Rows(RowInd), CurrIf % Rows(RowInd+1)-1
                 IF ( GCol == CurrIf % Cols(l) ) THEN
                    CurrIf % Values(l) = CurrIf % Values(l) + SourceMatrix % Values(j)
                    IF ( NeedPrec ) &
                       CurrIf % PrecValues(l) = CurrIf % PrecValues(l) + SourceMatrix % PrecValues(j)
                    IF ( NeedMass ) &
                       CurrIf % MassValues(l) = CurrIf % MassValues(l) + SourceMatrix % MassValues(j)
                    IF ( NeedDamp ) &
                       CurrIf % DampValues(l) = CurrIf % DampValues(l) + SourceMatrix % DampValues(j)
                    IF ( NeedILU ) &
                       CurrIf % ILUValues(l) = CurrIf % ILUValues(l) + SourceMatrix % ILUValues(j)
                    EXIT
                 END IF
              END DO
           END IF
        END IF
     END DO
  END DO

  CALL GlueFinalize( SourceMatrix, SplittedMatrix, ParallelInfo )
  CALL CheckTimer('SplittedMatrix',Level=7,Delete=.TRUE.)

  DEALLOCATE(OrderList)

  !------------------------------------------------------------------
  ! Call the actual solver routine (based on older design)
  !------------------------------------------------------------------
  CALL Info(Caller,'Going into actual parallel solution',Level=20)

  CALL SolveHutiter( SourceMatrix, SParMatrixDesc % SplittedMatrix, &
      ParallelInfo, RHSVec, XVec, Solver, Errinfo )

  GlobalData => SaveGlobalData


CONTAINS


!*********************************************************************
END SUBROUTINE SParIterSolver
!*********************************************************************



SUBROUTINE SolveHypre(Matrix, XVec, RHSVec, Solver, ParallelInfo, SplittedMatrix )

  USE, INTRINSIC :: iso_c_binding

  TYPE (Matrix_t) :: Matrix
  REAL(KIND=dp), DIMENSION(:) :: XVec, RHSVec
  TYPE (Solver_t) :: Solver
  TYPE (ParallelInfo_t), OPTIONAL :: ParallelInfo
  TYPE (SplittedMatrixT), POINTER, OPTIONAL :: SplittedMatrix


  CHARACTER(*), PARAMETER :: Caller = 'HypreSolver'

#ifndef HAVE_HYPRE
  CALL Fatal(Caller,'Serial Hypre requested but the library is not linked in!')
#else

  ! Local variables
  LOGICAL :: Parallel
  INTEGER :: i, j, k, l, n
  REAL(KIND=dp) :: TOL, hypre_dppara(10) = 0
  INTEGER :: ILUn, BILU, Rounds, buf(2), src, status(MPI_STATUS_SIZE), ssz,nob, &
      hypremethod,  hypre_intpara(20) = 0
  INTEGER, DIMENSION(:), ALLOCATABLE :: VecEPerNB

  INTEGER, ALLOCATABLE :: Owner(:), Aperm(:)
  REAL(KIND=dp), TARGET :: DummyPrecVals(1)
  REAL(KIND=dp), POINTER :: Vals(:)
  INTEGER, POINTER :: Rows(:), Cols(:)

  LOGICAL :: Found, NewSetup, UpdateTolerance, DoAMS
  INTEGER :: verbosity, myverb
  INTEGER :: nrows, ncols, nnz
  TYPE(ValueList_t), POINTER :: Params

  TYPE(Matrix_t), POINTER :: GM, PiM
  INTEGER:: nnd,ind(2), precond
  REAL(KIND=dp), POINTER :: PrecVals(:)
  REAL(KIND=dp), ALLOCATABLE :: xx_d(:),yy_d(:),zz_d(:)
  INTEGER, ALLOCATABLE :: nodeowner(:),nodeperm(:),bperm(:), bowner(:)


  INTERFACE
    !! create HYPRE matrix and setup solver/preconditioner
    SUBROUTINE SolveHYPRE1( n, Rows, Cols, Vals, Precond, PrecVals, GDOFs, &
        Owner, ILUn, BILU, hypremethod, hypre_intpara, hypre_dppara, rounds, &
        TOL, verbosity, hypreContainer, fcomm ) BIND(C,name="solvehypre1")
      USE, INTRINSIC :: iso_c_binding
      INTEGER(KIND=c_int) :: n, Rows(n), Cols(n), GDOFs(n), &
          PE, Owner(n), ILUn, BILU, hypremethod, precond, &
          symmetry, maxlevel, hypre_intpara(20), verbosity,fcomm,rounds
      REAL(KIND=c_double) :: Vals(n),Xvec(n),RHSvec(n),TOL,threshold,filter, &
          hypre_dppara(10), PrecVals(*)
      INTEGER(KIND=C_INTPTR_T) :: hypreContainer
    END SUBROUTINE SolveHYPRE1

    !! solve linear system with same matrix as in SolveHYPRE1
    SUBROUTINE SolveHYPRE2( n, GDOFs, &
        Owner, Xvec, RHSVec, Rounds, TOL, verbosity, hypreContainer, fcomm) BIND(C,name="solvehypre2")
      USE, INTRINSIC :: iso_c_binding
      INTEGER(KIND=c_int) :: n, GDOFs(n), Owner(n), Rounds, verbosity, fcomm
      REAL(KIND=c_double) :: Xvec(n),RHSvec(n),TOL
      INTEGER(KIND=C_INTPTR_T) :: hypreContainer
    END SUBROUTINE SolveHYPRE2

    !! note: SolveHYPRE3 does not yet exist, it would update the matrix
    !!       but not the preconditioner.

    !! destroy the data structures (should be called when the matrix has
    !! to be updated and SolveHYPRE1 has to be called again).
    SUBROUTINE SolveHYPRE4(hypreContainer, verbosity ) BIND(C,name="solvehypre4")
      USE, INTRINSIC :: iso_c_binding
      INTEGER(KIND=C_INTPTR_T) :: hypreContainer
      INTEGER(KIND=c_int) :: verbosity
    END SUBROUTINE SolveHYPRE4

    SUBROUTINE CreateHypreAMS(nrows,rows,cols,vals,n,grows,gcols,gvals, pirows, picols, pivals, &
        perm, invperm, globaldofs, owner, Bperm,nodeowner,xvec, rhsvec, pe, ILUn, rounds, &
        TOL, xx_d, yy_d, zz_d, hypremethod, hypre_intpara, hypre_dppara,verbosity,hyprecontainer,fcomm ) &
        BIND(C,name="createhypreams")

      USE, INTRINSIC :: iso_c_binding
      INTEGER(KIND=c_int) :: nrows, n, Rows(*), Cols(*), Perm(*), INVPerm(*), &
          Grows(*), gcols(*), PE, Owner(*), Rounds, ILUn, hypremethod, fcomm, pirows(*), picols(*), &
          symmetry, maxlevel, hypre_intpara(20),bperm(*),nodeOwner(*),globaldofs(*),verbosity
      REAL(KIND=c_double) :: Vals(*),Xvec(*),RHSvec(*),TOL,threshold,filter, &
          hypre_dppara(10), Gvals(*), xx_d(*), yy_d(*), zz_d(*), pivals(*)
      INTEGER(KIND=C_INTPTR_T) :: hypreContainer
    END SUBROUTINE CreateHypreAMS

    SUBROUTINE UpdateHypre(TOL, hypremethod, hypreContainer, verbosity, fcomm ) BIND(C,name="updatehypre")
      USE, INTRINSIC :: iso_c_binding
      REAL(KIND=c_double) :: TOL
      INTEGER(KIND=c_int) :: hypremethod
      INTEGER(KIND=C_INTPTR_T) :: hypreContainer
      INTEGER(KIND=c_int) :: verbosity, fcomm
    END SUBROUTINE UpdateHypre

  END INTERFACE


  CALL Info(Caller,'Solving linear system using HYPRE library',Level=6)

  Rows => Matrix % Rows
  Cols => Matrix % Cols
  Vals => Matrix % Values
  Params => Solver % Values

  CALL SetHypreParameters(Params, hypremethod, ilun, hypre_dppara, hypre_intpara )

  TOL = ListGetCReal( Params,'Linear System Convergence Tolerance', Found )
  IF ( .NOT. Found ) TOL = 1.0d-6

  Rounds = ListGetInteger( Params,'Linear System Max Iterations', Found )
  IF ( .NOT. Found ) Rounds = 1000

  ! Hypre wants to have a continuous ascending numbering across
  ! partitions, try creating such a beast:
  ! ------------------------------------------------------------
  Parallel = PRESENT(ParallelInfo)
  IF( Parallel ) THEN
    n = SIZE(ParallelInfo % GlobalDOFs)
    ALLOCATE( Owner(n), Aperm(n) )
    CALL ContinuousNumbering(ParallelInfo,Matrix % Perm,APerm,Owner)
    ! Newer hypre libraries require zero based indexing
    Aperm = Aperm-1
  ELSE
    n = Matrix % NumberOfRows
    ALLOCATE( Owner(n), Aperm(n) )
    DO i=1,n
      Aperm(i) = i-1
    END DO
    Owner = 1
  END IF

  CALL SParIterActiveBarrier()


  !------------------------------------------------------------
  verbosity = ListGetInteger( CurrentModel % Simulation,'Max Output Level',Found )
  IF( .NOT. Found ) verbosity = 10

  NewSetup = ListGetLogical( Params, 'Linear System Refactorize',Found )
  IF(.NOT.Found) NewSetup = .TRUE.

  IF (ListGetLogical(Params, 'HYPRE Block Diagonal', Found)) THEN
    bilu = Solver % Variable % Dofs
  ELSE
    bilu = 1
  END IF

  ! AMS requites additional information and is therefore treated separately.
  DoAMS = ( ( MODULO(hypremethod,100) == 2 ) .OR. (hypremethod/100 == 2) )

  IF (NewSetup) THEN
    IF (Matrix % Hypre /= 0) THEN
      CALL Info(Caller,'Destroy old Hypre solver structures',Level=10)
      myverb = verbosity
      IF(ParEnv % MyPe /= 0) myverb = 0
      CALL SolveHYPRE4(Matrix % Hypre, myverb )
      Matrix % Hypre = 0
    END IF
  END IF

  IF (Matrix % Hypre == 0) THEN
    CALL Info(Caller,'Setting up Hypre solver structures',Level=10)
    PrecVals => Matrix % PrecValues
    IF(ASSOCIATED(PrecVals)) THEN
      precond=1
    ELSE
      precond=0
      PrecVals => DummyPrecVals
    END IF

    IF( DoAMS ) THEN
      IF(Matrix % NumberOfRows > Solver % Mesh % NumberOfEdges ) THEN
!       CALL Fatal(Caller,'More unknowns that edges, current Hypre AMS can not be used!')
      END IF

      CALL PrepareHypreAMS()
      nnd = Solver % Mesh % NumberOfNodes
      CALL CreateHYPREAMS( Matrix % NumberOfRows, Rows, Cols, Vals, &
          nnd,GM % Rows,GM % Cols,GM % Values,PiM % Rows, PiM % Cols, PiM % Values, &
           Aperm,Aperm,Aperm,Owner, Bperm,NodeOwner,Xvec,RHSvec,ParEnv % myPE, ILUn, Rounds,TOL,  &
            xx_d,yy_d,zz_d,hypremethod,hypre_intpara, hypre_dppara,verbosity, &
             Matrix % Hypre, Matrix % Comm)
      CALL CleanHypreAMS()
    END IF
    CALL SolveHYPRE1( Matrix % NumberOfRows, Rows, Cols, Vals, Precond, &
        PrecVals, Aperm, Owner,  ILUn, BILU, hypremethod, hypre_intpara, hypre_dppara,&
        rounds, TOL, verbosity, Matrix % Hypre, Matrix % Comm)
  END IF


  ! In some cases the stopping tolerance is adapted during the solution procedure.
  ! Make an update if needed:
  UpdateTolerance = ListGetLogical( Params, 'Linear System Adaptive Tolerance', Found )
  IF (UpdateTolerance) THEN
    WRITE(Message,'(A,ES12.3)') 'Updating Hypre tolerances to:',TOL
    CALL Info(Caller,Message,Level=10)
    CALL UpdateHypre( TOL, hypremethod, Matrix % Hypre, verbosity, Matrix % Comm )
  END IF

  ! solve using previously computed HYPRE data structures.
  ! NOTE: this is only correct if the matrix has not changed,
  ! otherwise we should use the SolveHYPRE3 function, which is
  ! not implemented, yet. This function will not update the matrix
  ! in the solver and thus solve an old system if A has changed.
  !-----------------------------------------------------------------------
  CALL Info(Caller,'Solving previously created Hypre setup',Level=10)
  CALL SolveHYPRE2( Matrix % NumberOfRows, Aperm, Owner, Xvec, RHSvec, &
      Rounds, TOL, verbosity, Matrix % Hypre, Matrix % Comm )

  IF(Parallel) CALL ExchangeHypreResults()

  CALL SParIterActiveBarrier()
  DEALLOCATE( Owner, Aperm )

  CALL Info(Caller,'Finished solving linear system with HYPRE',Level=12)


CONTAINS

  SUBROUTINE PrepareHypreAMS()

    TYPE(Mesh_t), POINTER :: Mesh

    Mesh => Solver % Mesh

    nnd = Mesh % NumberOfNodes
    ALLOCATE( NodeOwner(nnd), NodePerm(nnd), Bperm(nnd))

    DO i=1,nnd
      NodePerm(i)=i
    END DO

    IF( Parallel ) THEN
      NodeOwner = 0
      CALL ContinuousNumbering( Mesh % ParallelInfo, NodePerm, BPerm, NodeOwner, nnd, Mesh)
      bPerm = bPerm
    ELSE
      NodeOwner = 1
      DO i=1,nnd
        bperm(i) = i
      END DO
    END IF

BLOCK
    USE Interpolation
    TYPE(Variable_t), POINTER :: Nvar

    Nvar => VariableGet( Solver % Mesh % Variables, 'ams nodal var' )
    IF(.NOT. ASSOCIATED(NVar)) CALL Fatal(Caller,'Variable "ams nodal var" does not exist!')

    PiM => Null()
    CALL NodalToNedelecInterpolation_GlobalMatrix(Mesh, Nvar, Solver % Variable, PiM, &
             cdim=CurrentModel % Dimension, UseNodalPermArg=.FALSE. )

    GM => Null()
    CALL NodalGradientToNedelecInterpolation_GlobalMatrix(Mesh, Nvar, Solver % Variable, GM, &
             cdim=CurrentModel % Dimension, UseNodalPermArg=.FALSE. )

    Bperm = Bperm - 1
    nnd = Mesh % NumberOfNodes
END BLOCK
  END SUBROUTINE PrepareHypreAMS


  SUBROUTINE CleanHypreAMS()

    IF(.NOT. ASSOCIATED(GM) .OR. .NOT. ASSOCIATED(PiM)) THEN
      CALL Fatal(Caller,'Matrices "GM" and "PiM" should be allocated!')
    END IF

    DEALLOCATE(GM % Rows)
    DEALLOCATE(GM % Cols)
    DEALLOCATE(GM % Diag)
    DEALLOCATE(GM % Values)
    DEALLOCATE(GM)

    DEALLOCATE(PiM % Rows)
    DEALLOCATE(PiM % Cols)
    DEALLOCATE(PiM % Diag)
    DEALLOCATE(PiM % Values)
    DEALLOCATE(PiM)

  END SUBROUTINE CleanHypreAMS


  SUBROUTINE ExchangeHypreResults()
    INTEGER :: nbind

    ALLOCATE( VecEPerNB( ParEnv % PEs ) )
    VecEPerNB = 0
    DO i = 1, Matrix % NumberOfRows
      IF ( SIZE(ParallelInfo % NeighbourList(i) % Neighbours) > 1 ) THEN
        IF ( ParallelInfo % NeighbourList(i) % Neighbours(1) == ParEnv % MyPE ) THEN
          DO j = 1, SIZE(ParallelInfo % NeighbourList(i) % Neighbours)
            IF (ParallelInfo % NeighbourList(i) % Neighbours(j)/=ParEnv % MyPE) THEN
              nbind = ParallelInfo % NeighbourList(i) % Neighbours(j) + 1
              VecEPerNB(nbind) = VecEPerNB(nbind) + 1

              SplittedMatrix % ResBuf(nbind) % ResVal(VecEPerNB(nbind)) = XVec(i)
              SplittedMatrix % ResBuf(nbind) % ResInd(VecEPerNB(nbind)) = &
                  ParallelInfo % GlobalDOFs(i)
            END IF
          END DO
        END IF
      END IF
    END DO

    CALL ExchangeResult( Matrix, SplittedMatrix, ParallelInfo, XVec )
    DEALLOCATE( VecEPerNB )

  END SUBROUTINE ExchangeHypreResults


#endif

END SUBROUTINE SolveHypre




!-------------------------------------------------------------------------
!
!-------------------------------------------------------------------------
RECURSIVE SUBROUTINE SolveHutiter( SourceMatrix, SplittedMatrix, ParallelInfo, &
    RHSVec, XVec, Solver, ErrInfo )

  USE IterSolve

  TYPE (SplittedMatrixT), POINTER :: SplittedMatrix
  TYPE(Matrix_t), TARGET :: SourceMatrix
  TYPE (ParallelInfo_t) :: ParallelInfo
  TYPE (Solver_t) :: Solver
  TYPE (ErrInfoT) :: ErrInfo
  REAL(KIND=dp), DIMENSION(:) :: RHSVec, XVec

  ! Local variables

  LOGICAL :: stat, EdgeBasis = .FALSE.
  LOGICAL :: GotIt
  INTEGER :: i, j, k, l, nbind, dof
  INTEGER, DIMENSION(:), ALLOCATABLE :: VecEPerNB
  REAL(KIND=dp) :: dpar(HUTI_DPAR_DFLTSIZE)
  INTEGER :: ipar(HUTI_IPAR_DFLTSIZE)
  REAL(KIND=dp), DIMENSION(:,:), POINTER :: Work
  REAL(KIND=dp), DIMENSION(:), ALLOCATABLE :: TmpXVec, TmpRHSVec, r
  INTEGER(KIND=AddrInt) :: AddrFunc
  EXTERNAL :: AddrFunc
  REAL(KIND=dp) :: ILUT_TOL
  INTEGER :: ILUn

  TYPE(Matrix_t), POINTER :: CM,SaveMatrix
  TYPE(Matrix_t), POINTER :: SaveHookMatrix
  TYPE(SParCoarse_t), POINTER :: Coarse, SaveCoarse
  INTEGER(KIND=AddrInt) :: SaveHookWrap
  INTEGER :: SaveHookBase
  LOGICAL :: SaveHookSkip
  INTEGER, POINTER :: SPerm(:)
  INTEGER, POINTER CONTIG :: SCols(:)
  REAL(kind=dp)::tt,rt

  !*******************************************************************

  PIGpntr => GlobalData

  !----------------------------------------------------------------------
  ! Initialize Right-Hand-Side
  !----------------------------------------------------------------------
  ALLOCATE(TmpRHSVec(SplittedMatrix % InsideMatrix % NumberOfRows))
  TmpRHSVec = 0

  ALLOCATE(r(SIZE(rhsvec)))
  r = RHSvec
  CALL ExchangeRHSIf( SourceMatrix, SplittedMatrix, &
         ParallelInfo, r, TmpRHSVec )
  DEALLOCATE(r)

  !----------------------------------------------------------------------
  ! Initialize temporary xvec for iterator. The original XVec contains
  ! also the items on interfaces. Initialize also global pointer.
  !----------------------------------------------------------------------

  ALLOCATE( TmpXVec(SplittedMatrix % InsideMatrix % NumberOfRows) )
  j = 0
  SplittedMatrix % InsideMatrix % ExtraDOFs=0
  DO i = 1, SourceMatrix % NumberOfRows
    IF ( ParallelInfo % NeighbourList(i) % Neighbours(1)==ParEnv % MyPE ) THEN
      j = j + 1
      TmpXVec(j) = XVec(i)

      IF(i>SourceMatrix % NumberOfRows-SourceMatrix % ExtraDOFs) THEN
        SplittedMatrix % InsideMatrix % ExtraDOFs = &
           SplittedMatrix % InsideMatrix % ExtraDOFs+1
      END IF

      IF( EdgeBasis) THEN
        k = SourceMatrix % InvPerm(i)
        IF( k>Solver % Variable % DOFs*Solver % Mesh % NumberOfNodes ) &
             SplittedMatrix % InsideMatrix % EPerm(j)=1
      END IF
    END IF
  END DO

  SaveMatrix => GlobalMatrix
  GlobalMatrix => SplittedMatrix % InsideMatrix
  GlobalData % SplittedMatrix => SplittedMatrix
  GlobalMatrix % MatVecSubr = SourceMatrix % MatVecSubr

  GlobalMatrix % Ematrix => SourceMatrix
  GlobalMatrix % COMPLEX = SourceMatrix % COMPLEX
  GlobalMatrix % RealComplex = SourceMatrix % RealComplex

 !----------------------------------------------------------------------
 ! Set up the preconditioner
 !----------------------------------------------------------------------
  IF (SplittedMatrix % InsideMatrix % NumberOFRows>0) THEN
    DO i = 1, SplittedMatrix % InsideMatrix % NumberOfRows
      DO j = SplittedMatrix % InsideMatrix % Rows(i), &
          SplittedMatrix % InsideMatrix % Rows(i+1) - 1
        IF ( SplittedMatrix % InsideMatrix % Cols(j) == i ) THEN
          SplittedMatrix % InsideMatrix % Diag(i) = j
          EXIT
        END IF
      END DO
    END DO
  END IF

#if 0
  DO i = 1, SplittedMatrix % InsideMatrix % NumberOfRows
    j = SplittedMatrix % InsideMatrix % Diag(i)
    IF ( SplittedMatrix % InsideMatrix % Values(j)==0 ) THEN
      l=0
      DO k=SplittedMatrix % InsideMatrix % Rows(i),SplittedMatrix % InsideMatrix % Rows(i+1)-1
        IF ( SplittedMatrix % InsideMatrix % Values(k) /= 0 ) l = 1
      END DO
      IF ( l == 0 ) THEN
         SplittedMatrix % InsideMatrix % Values(j) = 1
         TmpRHSVec(i) = 0; TMPXVec(i) = 0
      END IF
    END IF
  END DO
#endif


 !----------------------------------------------------------------------
 ! Call the main iterator routine
 !----------------------------------------------------------------------
  CM => SourceMatrix % ConstraintMatrix
  IF (ASSOCIATED(CM)) THEN
    ALLOCATE(SPerm(SourceMatrix % NumberOfRows)); SPerm=0
    j = 0
    DO i = 1, SourceMatrix % NumberOfRows
      IF (ParallelInfo % NeighbourList(i) % Neighbours(1)==ParEnv % MyPE) THEN
         j = j + 1
         SPerm(i)=j
      END IF
    END DO
    SCols => CM % Cols
    ALLOCATE(CM % Cols(SIZE(SCols)))
    CM % Cols = SPerm(SCols)
    SplittedMatrix % InsideMatrix % Perm => SPerm
    SplittedMatrix % InsideMatrix % ConstraintMatrix => CM
  END IF

  IF ( .NOT. ALLOCATED( SplittedMatrix % MVNeigh ) ) THEN
    CALL SParMatVecCommSetup( SplittedMatrix )
  END IF

  ! Coarse correction of the partitionwise preconditioner, handed to
  ! IterSolver through its hooks. The previous
  ! hooks are put back after, for the solves this one may be nested in.
  SaveHookMatrix => ParHookMatrix
  SaveHookWrap   =  ParHookPrecWrap
  SaveHookBase   =  ParHookPrecBase
  SaveHookSkip   =  ParHookSkipFactor
  SaveCoarse     => CurrCoarse

  Coarse => NULL()
  CALL SParBJSetup( SourceMatrix, SplittedMatrix, ParallelInfo, Solver, Coarse )

  ParHookMatrix   => SplittedMatrix % InsideMatrix
  ParHookPrecWrap =  0
  ParHookSkipFactor = .FALSE.
  IF ( ASSOCIATED( Coarse ) ) THEN
    CurrCoarse => Coarse
    IF ( Coarse % Cplx ) THEN
      ParHookPrecWrap = AddrFunc( SParCoarsePrecondC )
    ELSE
      ParHookPrecWrap = AddrFunc( SParCoarsePrecond )
    END IF
    ParHookSkipFactor = ( Coarse % Schwarz > 0 )
    ! A-DEF2 is not a symmetric preconditioner. CG is still fine with it when
    ! the initial residual is orthogonal to the coarse space, Z^T r0 = 0.
    ! Complex: below, once the block views are current.
    IF ( Coarse % Mode == 2 .AND. .NOT. Coarse % Cplx ) &
        CALL SParCoarseInitialGuess( Coarse, TmpXVec, TmpRHSVec )
  END IF

  IF ( .NOT. SourceMatrix % COMPLEX ) THEN
    IF( ListGetLogical( Solver % Values,'Linear System Skip Mask', GotIt ) ) THEN
      CALL IterSolver( SplittedMatrix % InsideMatrix, TmpXVec, &
          TmpRHSVec, Solver, DotF=AddrFunc(MaskedSParDotProd), NormF=AddrFunc(MaskedSParNorm), &
          matVecF=AddrFunc(SParMatrixVector) )
    ELSE
      CALL IterSolver( SplittedMatrix % InsideMatrix, TmpXVec, &
          TmpRHSVec, Solver, DotF=AddrFunc(SParDotProd), NormF=AddrFunc(SParNorm), &
          matVecF=AddrFunc(SParMatrixVector) )
    END IF
  ELSE
     ! Same keyword as the local block view built inside IterSolver, so the two
     ! halves of the product are always in the same form.
     IF ( ListGetLogical( Solver % Values,'Linear System Block CRS', GotIt, &
         DefValue = .TRUE. ) ) CALL SParCBuildIfBlocks( SplittedMatrix )

     ! The complex deflated initial guess takes a product, and with it the
     ! block views: refresh the local one too (IterSolver does it again).
     IF ( ASSOCIATED( Coarse ) ) THEN
       IF ( Coarse % Mode == 2 ) THEN
         IF ( ASSOCIATED( SplittedMatrix % InsideMatrix % BCols ) ) &
             CALL CRS_BuildBlockCRS( SplittedMatrix % InsideMatrix )
         CALL SParCoarseInitialGuessC( Coarse, TmpXVec, TmpRHSVec )
       END IF
     END IF

     ! SParCMatrixVector takes the local half against the block view and the
     ! interface half against the interface blocks' own arrays, so it never
     ! reads InsideMatrix % Values. Verified by poisoning that array across the
     ! iteration at np4 and getting bit-identical norms, not by reading the
     ! code. That lets IterSolver release it here as it does in serial.
     ! Both complex inner products go in: IterSolver picks the unconjugated one
     ! for CG and the Hermitian one for everything else, since it is the place
     ! that parses the method keyword. Passing only SParCDotProd left parallel
     ! complex CG running the Hermitian product on a complex symmetric operator,
     ! which diverges.
     CALL IterSolver( SplittedMatrix % InsideMatrix, TmpXVec, &
         TmpRHSVec, Solver, DotF=AddrFunc(SParCDotProd), NormF=AddrFunc(SParCNorm), &
         MatVecF=AddrFunc(SParCMatrixVector), MatvecReadsNoValues = .TRUE., &
         DotFU=AddrFunc(SParCDotProdU) )
  END IF

  ParHookMatrix   => SaveHookMatrix
  ParHookPrecWrap =  SaveHookWrap
  ParHookPrecBase =  SaveHookBase
  ParHookSkipFactor = SaveHookSkip
  CurrCoarse      => SaveCoarse
  CALL SParCoarseFree( Coarse )

  IF (ASSOCIATED(CM)) THEN
    DEALLOCATE(CM % Cols)
    CM % Cols => SCols
    DEALLOCATE(SPerm)
    SplittedMatrix % InsideMatrix % Perm => NULL()
    SplittedMatrix % InsideMatrix % ConstraintMatrix => NULL()
  END IF

  GlobalMatrix => SaveMatrix

  !----------------------------------------------------------------------
  ! Collect the result
  !----------------------------------------------------------------------
  ALLOCATE( VecEPerNB( ParEnv % PEs ) )
  VecEPerNB = 0

  j = 0
  DO i = 1, SourceMatrix % NumberOfRows
     IF ( ParallelInfo % NeighbourList(i) % Neighbours(1)==ParEnv % MyPE ) THEN
        j = j + 1
        XVec(i) = TmpXVec(j)
     END IF
  END DO

  DO i = 1, SourceMatrix % NumberOfRows
     IF ( SIZE(ParallelInfo % NeighbourList(i) % Neighbours) > 1 ) THEN
        IF ( ParallelInfo % NeighbourList(i) % Neighbours(1) == ParEnv % MyPE ) THEN
           DO j = 1, SIZE(ParallelInfo % NeighbourList(i) % Neighbours)
              IF (ParallelInfo % NeighbourList(i) % Neighbours(j)/=ParEnv % MyPE) THEN
                 nbind = ParallelInfo % NeighbourList(i) % Neighbours(j) + 1
                 VecEPerNB(nbind) = VecEPerNB(nbind) + 1
                 SplittedMatrix % ResBuf(nbind) % ResVal(VecEPerNB(nbind)) = XVec(i)
                 SplittedMatrix % ResBuf(nbind) % ResInd(VecEPerNB(nbind)) = ParallelInfo % GlobalDOFs(i)
              END IF
           END DO
        END IF
     END IF
  END DO

  CALL ExchangeResult( SourceMatrix,SplittedMatrix,ParallelInfo,XVec )

  !----------------------------------------------------------------------
  ! Clean the work space
  !----------------------------------------------------------------------
  DEALLOCATE( TmpXVec, TmpRHSVec, VecEPerNB )
!----------------------------------------------------------------------
END SUBROUTINE SolveHutiter
!----------------------------------------------------------------------

SUBROUTINE SolvePermon(Matrix, XVec, RHSVec, Solver, ParallelInfo, SplittedMatrix )

  USE, INTRINSIC :: iso_c_binding  
  USE PermonInterface

  TYPE (Matrix_t) :: Matrix
  REAL(KIND=dp), TARGET, DIMENSION(:) :: XVec, RHSVec
  TYPE (Solver_t) :: Solver
  TYPE (ParallelInfo_t), OPTIONAL :: ParallelInfo
  TYPE (SplittedMatrixT), POINTER, OPTIONAL :: SplittedMatrix


  CHARACTER(*), PARAMETER :: Caller = 'PermonSolver' 

#ifndef HAVE_PERMON
  CALL Fatal(Caller,'Permon requested but the library is not linked in!')
#else
    
  ! Local variables
  LOGICAL :: Parallel
  INTEGER :: i, j, k, l, n
  REAL(KIND=dp) :: TOL, hypre_dppara(10) = 0
  INTEGER :: ILUn, BILU, Rounds, buf(2), src, status(MPI_STATUS_SIZE), ssz,nob, &
      hypremethod,  hypre_intpara(20) = 0
  INTEGER, DIMENSION(:), ALLOCATABLE :: VecEPerNB

  INTEGER, ALLOCATABLE, TARGET :: Owner(:), Aperm(:)
  REAL(KIND=dp), TARGET :: DummyPrecVals(1)
  REAL(KIND=dp), POINTER :: Vals(:), c(:), cser(:)
  INTEGER, POINTER :: Rows(:), Cols(:)

  LOGICAL :: Found, NewSetup, UpdateTolerance, DoAMS
  INTEGER :: verbosity, myverb
  INTEGER :: nrows, ncols, nnz
  TYPE(ValueList_t), POINTER :: Params
  CHARACTER(LEN=MAX_STRING_LEN) :: PermonOptionsFile
  CHARACTER(KIND=C_CHAR), ALLOCATABLE, TARGET :: PermonOptionsFileC(:)
  INTEGER :: OptLen

  TYPE(Matrix_t), POINTER :: GM, PiM, Aser
  INTEGER:: nnd,ind(2), precond
  REAL(KIND=dp), POINTER :: PrecVals(:)
  REAL(KIND=dp), ALLOCATABLE :: xx_d(:),yy_d(:),zz_d(:)  
  INTEGER, ALLOCATABLE :: nodeowner(:),nodeperm(:),bperm(:), bowner(:)
  INTEGER :: bound
  INTEGER :: ndim


  CALL Info(Caller,'Solving linear system using Permon library',Level=6)

  Rows => Matrix % Rows
  Cols => Matrix % Cols
  Vals => Matrix % Values
  Params => Solver % Values

  ! HUTI_NDIM expands to ipar(3) (macro in huti_fdefs.h).  In this
  ! routine `ipar` is not available, so compute the dimensionality
  ! from the Solver object instead (number of DOFs times nodes).
  ndim = Solver % Variable % DOFs * Solver % Mesh % NumberOfNodes
  
  PermonOptionsFile = ListGetString( Params,'Permon Options File', Found )
  IF (.NOT. Found .OR. LEN_TRIM(PermonOptionsFile) == 0) PermonOptionsFile = 'permonrc'

  OptLen = LEN_TRIM(PermonOptionsFile)
  ALLOCATE(PermonOptionsFileC(OptLen+1))
  DO i = 1, OptLen
    PermonOptionsFileC(i) = CHAR(ICHAR(PermonOptionsFile(i:i)), KIND=C_CHAR)
  END DO
  PermonOptionsFileC(OptLen+1) = C_NULL_CHAR
  CALL permon_set_options_file(C_LOC(PermonOptionsFileC(1)), INT(Matrix % Comm, KIND=C_INT))
  CALL Info(Caller,'Loaded PERMON options from file: '//TRIM(PermonOptionsFile),Level=5)
  DEALLOCATE(PermonOptionsFileC)

  TOL = ListGetCReal( Params,'Linear System Convergence Tolerance', Found )
  IF ( .NOT. Found ) TOL = 1.0d-6
  
  Rounds = ListGetInteger( Params,'Linear System Max Iterations', Found )
  IF ( .NOT. Found ) Rounds = 1000  
  
  ! Permon wants to have a continuous ascending numbering across
  ! partitions, try creating such a beast:
  ! ------------------------------------------------------------
  Parallel = PRESENT(ParallelInfo)

  ! Log the Parallel flag so users can verify at runtime whether
  ! the optional ParallelInfo argument was passed.
  IF (Parallel) THEN
    CALL Info(Caller,'Parallel = TRUE (ParallelInfo present)',Level=5)
  ELSE
    CALL Info(Caller,'Parallel = FALSE (ParallelInfo absent)',Level=5)
  END IF

  IF( Parallel ) THEN
    CALL Info(Caller,'USING PARALLEL PERMON',Level=5)
    n = SIZE(ParallelInfo % GlobalDOFs)
    ALLOCATE( Owner(n), Aperm(n) )
    CALL ContinuousNumbering(ParallelInfo,Matrix % Perm,APerm,Owner)
    ! Permon/Petsc indexes from 0
    Aperm = Aperm-1
  ELSE
    CALL Info(Caller,'USING SERIAL PERMON',Level=1)
    n = Matrix % NumberOfRows
    ALLOCATE( Owner(n), Aperm(n) )
    DO i=1,n
      Aperm(i) = i-1
    END DO
    Owner = 1
  END IF

  IF (ASSOCIATED(Solver % Variable % LowerLimit)) THEN
    bound = 0
    cser => Solver % Variable % LowerLimit
  ELSE IF (ASSOCIATED(Solver % Variable % UpperLimit)) THEN
    bound = 1
    cser => Solver % Variable % UpperLimit
  ELSE
    CALL Fatal('itermethod_mprgp','No limits found')
  END IF

  ! The serial matrix and limiter have different size than the parallel ones.
  ! TODO: For future development, this **might** be causing issues in some cases
  ! (see how scaling is done for native fortran MPRGP).
  Aser => Solver % Matrix
  IF( ASSOCIATED(Aser % DiagScaling ) ) THEN
    cser(1:ndim) = cser(1:ndim) / (Aser % DiagScaling * Aser % RhsScaling) 
  END IF
  IF( ParEnv % PEs == 1) THEN
    c => cser
  ELSE
    ALLOCATE(c(ndim))
    DO i=1, Aser % NumberOfRows
      ! Matrix % Perm(i) gives the local DOF index for the i-th mesh node. 
      ! This is because ContinuousNumbering was used
      j = Aser % Perm(i) 
      IF (j > 0) THEN
         c(j) = cser(j) 
      END IF
    END DO
  END IF

  CALL SParIterActiveBarrier()
    ! Pass the live Fortran arrays to the C binding.
    CALL permon_solve( C_LOC(Rows(1)), C_LOC(Cols(1)),C_LOC(Vals(1)), &
      INT(Matrix % NumberOfRows, KIND=C_INT), &
      C_LOC(RHSVec(1)), C_LOC(c(1)), C_LOC(XVec(1)), &
      INT(bound, KIND=C_INT), &
      C_LOC(Aperm(1)), C_LOC(Owner(1)), INT(Matrix % Comm, KIND=C_INT) )   

    IF( ASSOCIATED(Aser % DiagScaling ) ) THEN
      cser(1:ndim) = cser(1:ndim) * (Aser % DiagScaling * Aser % RhsScaling) 
    END IF
    IF( ParEnv % PEs > 1) DEALLOCATE(c)

  CALL SParIterActiveBarrier()
  DEALLOCATE( Owner, Aperm )

  CALL Info(Caller,'Finished solving linear system with PERMON',Level=12)

#endif
  
END SUBROUTINE SolvePermon


!---------------------------------------------------------------------
!> External Matrix - Vector operations (Parallel real, version)
!> Multiply vector u with the global matrix,  return the result in v
!> Called from HUTIter library
!----------------------------------------------------------------------
  SUBROUTINE SParMatrixVector( u,v,ipar )
!----------------------------------------------------------------------

  IMPLICIT NONE

  INTEGER, DIMENSION(*) :: ipar
  REAL(KIND=dp), DIMENSION(*) :: u, v

  ! ipar is a vestige of the HUTI callback signature and is not read; the
  ! matrix comes from GlobalData.
  CALL SParMatrixVectorVals( u, v, .FALSE. )

END SUBROUTINE SParMatrixVector
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> The parallel product, against either the stiffness or the mass coefficients.
!>
!> UseMass selects which sibling array the coefficients come from. It used to be
!> expressed by the caller writing MassValues over Values -- a deep copy for
!> each interface block and a pointer swap for the inside matrix -- and putting
!> it all back afterwards. Selecting here costs nothing and leaves the matrix
!> alone, which also means A % Values is never pointer-assigned to a sibling and
!> so is always owned by the matrix.
!----------------------------------------------------------------------
SUBROUTINE SParMatrixVectorVals( u,v,UseMass )
!----------------------------------------------------------------------

  IMPLICIT NONE

  REAL(KIND=dp), DIMENSION(*) :: u, v
  LOGICAL :: UseMass
  REAL(KIND=dp), POINTER :: IfVals(:)

  INTEGER :: i, j, k, l, n, ni, nj, iseg, nneigh, ColInd, ierr
  TYPE(IfVecT),       POINTER :: IfV
  TYPE(IfLColsT),     POINTER :: IfL
  TYPE(BasicMatrix_t),POINTER :: CurrIf
  TYPE(Matrix_t),     POINTER :: InsideMatrix
  TYPE(SplittedMatrixT), POINTER :: SP
  TYPE(MVPackT),      POINTER :: P

  InsideMatrix => GlobalData % SplittedMatrix % InsideMatrix
  SP           => GlobalData % SplittedMatrix
  n            =  InsideMatrix % NumberOfRows
  nneigh       =  SIZE(SP % MVNeigh)

  ! Post non-blocking receives into persistent buffers
  DO ni = 1, nneigh
    SP % MVRequests(ni) = MPI_REQUEST_NULL
    SP % MVSendRequests(ni) = MPI_REQUEST_NULL
    IF ( SP % MVRecvSize(ni) > 0 ) THEN
      CALL MPI_IRECV( SP % MVRecvBuf(ni) % rbuf, SP % MVRecvSize(ni), &
          MPI_DOUBLE_PRECISION, SP % MVNeigh(ni), 6001, &
          ELMER_COMM_WORLD, SP % MVRequests(ni), ierr )
    END IF
  END DO

  ! v is not zeroed here: the interface contributions are accumulated into the
  ! IfVec arrays, and the local product below defines v in full before anything
  ! is added to it.

  ! Compute interface contributions into IfVec arrays
  DO ni = 1, nneigh
    i      = SP % MVNeigh(ni) + 1
    CurrIf => SP % IfMatrix(i)
    IF ( CurrIf % NumberOfRows == 0 ) CYCLE
    IfV    => SP % IfVecs(i)
    IfL    => SP % IfLCols(i)
    IF ( UseMass ) THEN
      IfVals => CurrIf % MassValues
    ELSE
      IfVals => CurrIf % Values
    END IF

    !$OMP PARALLEL PRIVATE(ColInd,j,k)
    !$OMP DO
    DO j = 1, CurrIf % NumberOfRows
      IfV % IfVec(j) = 0.0_dp
    END DO
    !$OMP END DO
    !$OMP DO
    DO j = 1, CurrIf % NumberOfRows
      IF ( CurrIf % RowOwner(j) /= ParEnv % MyPE ) THEN
        DO k = CurrIf % Rows(j), CurrIf % Rows(j+1) - 1
          ColInd = IfL % IfVec(k)
          IF ( ColInd > 0 ) &
            IfV % IfVec(j) = IfV % IfVec(j) + IfVals(k) * u(ColInd)
        END DO
      END IF
    END DO
    !$OMP END DO
    !$OMP END PARALLEL
  END DO

  ! Pack persistent send buffers along the precomputed gather and dispatch.
  ! The buffers are ours until the waitall at the end of the routine, so the
  ! sends go straight out of them rather than through the attached buffer.
  DO nj = 1, nneigh
    IF ( SP % MVSendSize(nj) > 0 ) THEN
      P => SP % MVPack(nj)
      DO iseg = 1, P % nseg
        IfV => SP % IfVecs( P % SegIf(iseg) )
        DO l = P % SegStart(iseg), P % SegStart(iseg+1) - 1
          SP % MVSendBuf(nj) % rbuf(l) = IfV % IfVec( P % Row(l) )
        END DO
      END DO
      CALL MPI_ISEND( SP % MVSendBuf(nj) % rbuf, SP % MVSendSize(nj), &
          MPI_DOUBLE_PRECISION, SP % MVNeigh(nj), 6001, ELMER_COMM_WORLD, &
          SP % MVSendRequests(nj), ierr )
    END IF
  END DO

  ! Local SpMV (overlaps with MPI). This defines v, it does not add to it.
  IF ( UseMass ) THEN
    CALL CRS_MatrixVectorMultiply( InsideMatrix, u, v, &
        UseValues = InsideMatrix % MassValues )
  ELSE
    CALL CRS_MatrixVectorMultiply( InsideMatrix, u, v )
  END IF

  ! Wait for receives and accumulate into v
  CALL Recv_LocIf_Wait( SP, n, v, nneigh, SP % MVNeigh, &
       SP % MVRecvSize, SP % MVRequests, SP % MVRecvBuf )

  ! Release the send buffers for the next product
  CALL MPI_Waitall( nneigh, SP % MVSendRequests, MPI_STATUSES_IGNORE, ierr )

END SUBROUTINE SParMatrixVectorVals
!----------------------------------------------------------------------


!---------------------------------------------------------------------
!> External Matrix - Vector operations (Parallel real, version)
!> Multiply vector u with the matrix which has as entries the absolute
!> values of the global matrix entries, return the result in v.
!> (HUTIter library convention)
!----------------------------------------------------------------------
  SUBROUTINE SParABSMatrixVector( u,v,ipar )
!----------------------------------------------------------------------

  IMPLICIT NONE

  INTEGER, DIMENSION(*) :: ipar
  REAL(KIND=dp), DIMENSION(*) :: u, v

  ! ipar is not read; see SParMatrixVector.
  CALL SParABSMatrixVectorVals( u, v, .FALSE. )

END SUBROUTINE SParABSMatrixVector
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> The parallel absolute-value product, against stiffness or mass
!> coefficients; see SParMatrixVectorVals.
!----------------------------------------------------------------------
SUBROUTINE SParABSMatrixVectorVals( u,v,UseMass )
!----------------------------------------------------------------------

  IMPLICIT NONE

  REAL(KIND=dp), DIMENSION(*) :: u, v
  LOGICAL :: UseMass
  REAL(KIND=dp), POINTER :: IfVals(:)

  INTEGER :: i, j, k, l, n, ni, nj, iseg, ColInd, nneigh, ierr
  TYPE(IfVecT),        POINTER :: IfV
  TYPE(IfLColsT),      POINTER :: IfL
  TYPE(BasicMatrix_t), POINTER :: CurrIf
  TYPE(Matrix_t),      POINTER :: InsideMatrix
  TYPE(SplittedMatrixT), POINTER :: SP
  TYPE(MVPackT),       POINTER :: P

  REAL(KIND=dp) :: rsum
  REAL(KIND=dp), POINTER CONTIG :: Vals(:), Abs_Vals(:)
  INTEGER, POINTER CONTIG :: Cols(:), Rows(:)

  InsideMatrix => GlobalData % SplittedMatrix % InsideMatrix
  SP           => GlobalData % SplittedMatrix
  n            =  InsideMatrix % NumberOfRows
  nneigh       =  SIZE(SP % MVNeigh)

  DO ni = 1, nneigh
    SP % MVRequests(ni) = MPI_REQUEST_NULL
    SP % MVSendRequests(ni) = MPI_REQUEST_NULL
    IF ( SP % MVRecvSize(ni) > 0 ) THEN
      CALL MPI_IRECV( SP % MVRecvBuf(ni) % rbuf, SP % MVRecvSize(ni), &
          MPI_DOUBLE_PRECISION, SP % MVNeigh(ni), 6001, &
          ELMER_COMM_WORLD, SP % MVRequests(ni), ierr )
    END IF
  END DO

  !$OMP PARALLEL DO
  DO i = 1, n; v(i) = 0.0_dp; END DO
  !$OMP END PARALLEL DO

  DO ni = 1, nneigh
    i = SP % MVNeigh(ni) + 1; CurrIf => SP % IfMatrix(i)
    IF ( CurrIf % NumberOfRows == 0 ) CYCLE
    IfV => SP % IfVecs(i); IfL => SP % IfLCols(i)
    IF ( UseMass ) THEN
      IfVals => CurrIf % MassValues
    ELSE
      IfVals => CurrIf % Values
    END IF
    !$OMP PARALLEL PRIVATE(ColInd,j,k)
    !$OMP DO
    DO j = 1, CurrIf % NumberOfRows; IfV % IfVec(j) = 0.0_dp; END DO
    !$OMP END DO
    !$OMP DO
    DO j = 1, CurrIf % NumberOfRows
      IF ( CurrIf % RowOwner(j) /= ParEnv % MyPE ) THEN
        DO k = CurrIf % Rows(j), CurrIf % Rows(j+1) - 1
          ColInd = IfL % IfVec(k)
          IF ( ColInd > 0 ) IfV % IfVec(j) = IfV % IfVec(j) + ABS(IfVals(k)) * u(ColInd)
        END DO
      END IF
    END DO
    !$OMP END DO
    !$OMP END PARALLEL
  END DO

  DO nj = 1, nneigh
    IF ( SP % MVSendSize(nj) > 0 ) THEN
      P => SP % MVPack(nj)
      DO iseg = 1, P % nseg
        IfV => SP % IfVecs( P % SegIf(iseg) )
        DO l = P % SegStart(iseg), P % SegStart(iseg+1) - 1
          SP % MVSendBuf(nj) % rbuf(l) = IfV % IfVec( P % Row(l) )
        END DO
      END DO
      CALL MPI_ISEND( SP % MVSendBuf(nj) % rbuf, SP % MVSendSize(nj), &
          MPI_DOUBLE_PRECISION, SP % MVNeigh(nj), 6001, ELMER_COMM_WORLD, &
          SP % MVSendRequests(nj), ierr )
    END IF
  END DO

  Rows => InsideMatrix % Rows
  Cols => InsideMatrix % Cols
  IF ( UseMass ) THEN
    Vals => InsideMatrix % MassValues
  ELSE
    Vals => InsideMatrix % Values
  END IF

  IF ( C_ASSOCIATED(GlobalMatrix % MatvecSubr) ) THEN
    ALLOCATE(Abs_Vals(SIZE(Vals)))
    Abs_Vals = ABS(Vals)
    CALL MatVecSubrExt(GlobalMatrix % MatVecSubr, &
        GlobalMatrix % SpMV, n,Rows,Cols,Abs_Vals,u,v,0)
    DEALLOCATE(Abs_Vals)
  ELSE
    !$OMP PARALLEL DO PRIVATE(j,rsum)
    DO i = 1, n
      rsum = 0._dp
      DO j = Rows(i), Rows(i+1) - 1
        rsum = rsum + ABS(Vals(j)) * u(Cols(j))
      END DO
      v(i) = v(i) + rsum
    END DO
    !$OMP END PARALLEL DO
  END IF

  CALL Recv_LocIf_Wait( SP, n, v, nneigh, SP % MVNeigh, &
       SP % MVRecvSize, SP % MVRequests, SP % MVRecvBuf )

  ! Release the send buffers for the next product
  CALL MPI_Waitall( nneigh, SP % MVSendRequests, MPI_STATUSES_IGNORE, ierr )

!----------------------------------------------------------------------
END SUBROUTINE SParABSMatrixVectorVals
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> Build a block view of the complex interface matrices, the counterpart of
!> CRS_BuildBlockCRS for the off-diagonal blocks that SParCMatrixVector walks.
!>
!> Two things are folded in that the scalar walk has to test for on every
!> entry: rows owned by this rank contribute nothing, and entries whose local
!> column index is not positive are skipped. Dropping both here leaves an inner
!> product with no branch in it, and leaves every row defined, so the separate
!> pass that zeroed IfVec is no longer needed either.
!>
!> The structure is built once; the values are refreshed on every call, since
!> the interface values are rezeroed and reglued for each solve.
!----------------------------------------------------------------------
SUBROUTINE SParCBuildIfBlocks( SP )

  IMPLICIT NONE
  TYPE(SplittedMatrixT), POINTER :: SP

  TYPE(BasicMatrix_t), POINTER :: CurrIf
  TYPE(IfLColsT), POINTER :: IfL
  INTEGER :: i, j, k, kb, nb

  DO i = 1, ParEnv % PEs
    CurrIf => SP % IfMatrix(i)
    IF ( CurrIf % NumberOfRows == 0 ) CYCLE
    IfL => SP % IfLCols(i)
    nb = CurrIf % NumberOfRows / 2

    IF ( .NOT. ALLOCATED( CurrIf % BRows ) ) THEN
      ALLOCATE( CurrIf % BRows(nb+1) )
      kb = 1
      DO j = 1, nb
        CurrIf % BRows(j) = kb
        IF ( CurrIf % RowOwner(2*j-1) /= ParEnv % MyPE ) THEN
          DO k = CurrIf % Rows(2*j-1), CurrIf % Rows(2*j)-1, 2
            IF ( IfL % IfVec(k) > 0 ) kb = kb + 1
          END DO
        END IF
      END DO
      CurrIf % BRows(nb+1) = kb
      ALLOCATE( CurrIf % BCols(kb-1), CurrIf % CValues(kb-1) )

      kb = 1
      DO j = 1, nb
        IF ( CurrIf % RowOwner(2*j-1) /= ParEnv % MyPE ) THEN
          DO k = CurrIf % Rows(2*j-1), CurrIf % Rows(2*j)-1, 2
            IF ( IfL % IfVec(k) > 0 ) THEN
              CurrIf % BCols(kb) = ( IfL % IfVec(k) + 1 ) / 2
              kb = kb + 1
            END IF
          END DO
        END IF
      END DO
    END IF

    kb = 1
    DO j = 1, nb
      IF ( CurrIf % RowOwner(2*j-1) /= ParEnv % MyPE ) THEN
        DO k = CurrIf % Rows(2*j-1), CurrIf % Rows(2*j)-1, 2
          IF ( IfL % IfVec(k) > 0 ) THEN
            CurrIf % CValues(kb) = CMPLX( CurrIf % Values(k), &
                -CurrIf % Values(k+1), KIND=dp )
            kb = kb + 1
          END IF
        END DO
      END IF
    END DO

    ! Both filters are structural, so the refresh above must visit exactly the
    ! entries the structure was built from. If it ever does not, the values are
    ! silently misaligned with the columns, which is worth a Fatal rather than
    ! a wrong answer.
    IF ( kb-1 /= SIZE(CurrIf % CValues) ) THEN
      CALL Fatal('SParCBuildIfBlocks','Interface block structure no longer matches: '// &
          I2S(kb-1)//' entries against '//I2S(SIZE(CurrIf % CValues)))
    END IF
  END DO

!----------------------------------------------------------------------
END SUBROUTINE SParCBuildIfBlocks
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> External Matrix - Vector operations (Parallel, complex version).
!> Multiply vector u with the matrix in A_val return the result in v
!> Called from HUTIter library
!----------------------------------------------------------------------
SUBROUTINE SParCMatrixVector( u, v, ipar )

  IMPLICIT NONE

  INTEGER, DIMENSION(*) :: ipar
  COMPLEX(KIND=dp), DIMENSION(*) :: u
  COMPLEX(KIND=dp), DIMENSION(*), TARGET :: v

  INTEGER :: i, j, k, l, n, ni, nj, iseg, ColInd, nneigh, ierr
  TYPE(IfVecT),        POINTER :: IfV
  TYPE(IfLColsT),      POINTER :: IfL
  TYPE(BasicMatrix_t), POINTER :: CurrIf
  TYPE(Matrix_t),      POINTER :: InsideMatrix
  TYPE(SplittedMatrixT), POINTER :: SP
  TYPE(MVPackT),       POINTER :: P

  COMPLEX(KIND=dp) :: A

  ! A real view of the complex result vector. The received interface data is
  ! real and interleaved, and RevInd indexes the 2n real layout directly, so
  ! through this view the receive and scatter is the same as in the real case.
  REAL(KIND=dp), POINTER CONTIG :: vr(:)

  InsideMatrix => GlobalData % SplittedMatrix % InsideMatrix
  SP           => GlobalData % SplittedMatrix
  n            =  InsideMatrix % NumberOfRows / 2
  nneigh       =  SIZE(SP % MVNeigh)

  DO ni = 1, nneigh
    SP % MVRequests(ni) = MPI_REQUEST_NULL
    SP % MVSendRequests(ni) = MPI_REQUEST_NULL
    IF ( SP % MVRecvSize(ni) > 0 ) THEN
      CALL MPI_IRECV( SP % MVRecvBuf(ni) % rbuf, SP % MVRecvSize(ni), &
          MPI_DOUBLE_PRECISION, SP % MVNeigh(ni), 6001, &
          ELMER_COMM_WORLD, SP % MVRequests(ni), ierr )
    END IF
  END DO

  ! v is not zeroed here: the interface contributions are accumulated into the
  ! IfVec arrays, and the local product below defines v in full before anything
  ! is added to it.

  ! Compute interface contributions into IfVec arrays. Only the odd rows of the
  ! interface block are traversed, the even ones carry no information of their
  ! own, and one complex row of the product fills the pair IfVec(2j-1),IfVec(2j).
  DO ni = 1, nneigh
    i = SP % MVNeigh(ni) + 1; CurrIf => SP % IfMatrix(i)
    IF ( CurrIf % NumberOfRows == 0 ) CYCLE
    IfV => SP % IfVecs(i); IfL => SP % IfLCols(i)

    IF ( ALLOCATED( CurrIf % BRows ) ) THEN
      ! Every block row is assigned here, the empty ones to zero, so IfVec needs
      ! no separate clearing pass. The row and column tests the scalar walk
      ! below makes were folded into the structure by SParCBuildIfBlocks.
      !$OMP PARALLEL DO PRIVATE(j,k,A)
      DO j = 1, CurrIf % NumberOfRows / 2
        A = CMPLX( 0.0_dp, 0.0_dp, KIND=dp )
        DO k = CurrIf % BRows(j), CurrIf % BRows(j+1)-1
          A = A + CurrIf % CValues(k) * u( CurrIf % BCols(k) )
        END DO
        IfV % IfVec(2*j-1) = REAL(A, KIND=dp)
        IfV % IfVec(2*j  ) = AIMAG(A)
      END DO
      !$OMP END PARALLEL DO
    ELSE
      !$OMP PARALLEL PRIVATE(ColInd,j,k,A)
      !$OMP DO
      DO j = 1, CurrIf % NumberOfRows
        IfV % IfVec(j) = 0.0_dp
      END DO
      !$OMP END DO
      !$OMP DO
      DO j = 1, CurrIf % NumberOfRows / 2
        IF ( CurrIf % RowOwner(2*j-1) /= ParEnv % MyPE ) THEN
          DO k = CurrIf % Rows(2*j-1), CurrIf % Rows(2*j)-1, 2
            IF ( IfL % IfVec(k) > 0 ) THEN
              ColInd = (IfL % IfVec(k)+1) / 2
              A = CMPLX( CurrIf % Values(k), -CurrIf % Values(k+1), KIND=dp ) * u(ColInd)
              IfV % IfVec(2*j-1) = IfV % IfVec(2*j-1) + REAL(A, KIND=dp)
              IfV % IfVec(2*j  ) = IfV % IfVec(2*j  ) + AIMAG(A)
            END IF
          END DO
        END IF
      END DO
      !$OMP END DO
      !$OMP END PARALLEL
    END IF
  END DO

  DO nj = 1, nneigh
    IF ( SP % MVSendSize(nj) > 0 ) THEN
      P => SP % MVPack(nj)
      DO iseg = 1, P % nseg
        IfV => SP % IfVecs( P % SegIf(iseg) )
        DO l = P % SegStart(iseg), P % SegStart(iseg+1) - 1
          SP % MVSendBuf(nj) % rbuf(l) = IfV % IfVec( P % Row(l) )
        END DO
      END DO
      CALL MPI_ISEND( SP % MVSendBuf(nj) % rbuf, SP % MVSendSize(nj), &
          MPI_DOUBLE_PRECISION, SP % MVNeigh(nj), 6001, ELMER_COMM_WORLD, &
          SP % MVSendRequests(nj), ierr )
    END IF
  END DO

  ! Local SpMV (overlaps with MPI). This defines v, it does not add to it.
  ! Where a block view of the local matrix has been built, take the product
  ! against that instead: one contiguous COMPLEX per block rather than two
  ! reals strided out of the fourfold redundant real form. The interface blocks
  ! above are on a block view of their own, built by SParCBuildIfBlocks; only a
  ! block that never got one falls back to the strided walk.
  IF ( ASSOCIATED( InsideMatrix % BCols ) ) THEN
    CALL CRS_BlockComplexMatrixVectorMultiply( InsideMatrix, u, v )
  ELSE
    CALL CRS_ComplexMatrixVectorMultiply( InsideMatrix, u, v )
  END IF

  ! Wait for receives and accumulate into v through its real view
  CALL C_F_POINTER( C_LOC(v(1)), vr, [2*n] )
  CALL Recv_LocIf_Wait( SP, 2*n, vr, nneigh, SP % MVNeigh, &
       SP % MVRecvSize, SP % MVRequests, SP % MVRecvBuf )

  ! Release the send buffers for the next product
  CALL MPI_Waitall( nneigh, SP % MVSendRequests, MPI_STATUSES_IGNORE, ierr )

!*********************************************************************
END SUBROUTINE SParCMatrixVector
!*********************************************************************




!--------------------------------------------------------------------------
!> This routine is used to count the nodes which have connections to
!> neighbours the count of connections for neighbour. Then this information
!> is used to allocate some communication buffers.
!--------------------------------------------------------------------------
SUBROUTINE CountNeighbourConns( SourceMatrix, SplittedMatrix, ParallelInfo )
!--------------------------------------------------------------------------
  IMPLICIT NONE

  TYPE (SplittedMatrixT) :: SplittedMatrix
  TYPE (ParallelInfo_t) :: ParallelInfo
  TYPE (Matrix_t) :: SourceMatrix

  ! Local variables

  INTEGER :: i, j, k
  INTEGER, DIMENSION(:), ALLOCATABLE :: ResEPerNB, RHSEPerNB

  !*******************************************************************

  IF ( .NOT. ASSOCIATED( SplittedMatrix % ResBuf ) ) THEN
     ALLOCATE( SplittedMatrix % ResBuf(ParEnv % PEs) )
  END IF
  IF ( .NOT. ASSOCIATED( SplittedMatrix % RHS ) ) THEN
     ALLOCATE( SplittedMatrix % RHS(ParEnv % PEs) )
  END IF

  !----------------------------------------------------------------------
  !
  ! Count the nodes per neighbour which are shared between neighbours
  !
  !----------------------------------------------------------------------

  ALLOCATE( ResEPerNB( ParEnv % PEs ) )
  ALLOCATE( RHSEPerNB( ParEnv % PEs ) )
  ResEPerNB = 0; RHSEPerNB = 0

  DO i = 1, SourceMatrix % NumberOfRows
    IF(.NOT. ASSOCIATED(ParallelInfo % NeighbourList(i) % Neighbours)) THEN
      ! It seems that there can be a legit reason for this...
      CYCLE
      !CALL Fatal('CountNeighbourConns','Neighbours not associated: '//I2S(i))
    END IF

    !    IF ( ParallelInfo % GInterface(i) ) THEN
        IF ( ParallelInfo % NeighbourList(i) % Neighbours(1) == ParEnv % MyPE ) THEN
           DO j = 1, SIZE( ParallelInfo % NeighbourList(i) % Neighbours )
               IF ( ParallelInfo % NeighbourList(i) % Neighbours(j)/=ParEnv % MyPE ) THEN
                ResEPerNB(ParallelInfo % NeighbourList(i) % Neighbours(j)+1) = &
                ResEPerNB(ParallelInfo % NeighbourList(i) % Neighbours(j)+1) + 1
             END IF
            END DO
        ELSE
          RHSEPerNB(ParallelInfo % NeighbourList(i) % Neighbours(1)+1) = &
             RHSEPerNB(ParallelInfo % NeighbourList(i) % Neighbours(1)+1) + 1
        END IF
!    END IF
  END DO

  !----------------------------------------------------------------------
  !
  ! Allocate some buffers for communication
  !
  !----------------------------------------------------------------------

  RHSEperNB = RHSEperNB
  ResEPerNB = ResEPerNB

  DO i = 1, ParEnv % PEs
     NULLIFY( SplittedMatrix % RHS(i) % RHSVec )
     NULLIFY( SplittedMatrix % RHS(i) % RHSInd )
     IF ( RHSEPerNB(i) /= 0 ) THEN
        ALLOCATE( SplittedMatrix % RHS(i) % RHSVec( RHSEperNB(i) ) )
        ALLOCATE( SplittedMatrix % RHS(i) % RHSind( RHSEperNB(i) ) )
     END IF

!    NULLIFY( SplittedMatrix % ResBuf(i) % ResVal )
!    NULLIFY( SplittedMatrix % ResBuf(i) % ResInd )
     IF ( ResEPerNB(i) /= 0 ) THEN
        ALLOCATE( SplittedMatrix % ResBuf(i) % ResVal( ResEPerNB(i) ) )
        ALLOCATE( SplittedMatrix % ResBuf(i) % ResInd( ResEPerNB(i) ) )
     END IF

  END DO

  DEALLOCATE( ResEPerNB, RHSEPerNB )
!*********************************************************************
END SUBROUTINE CountNeighbourConns
!*********************************************************************


!-----------------------------------------------------------------------
!> This subroutine combines indices of two matrices in CRS format.
!> Row and column indices are assumed to be in sorted order.
!-----------------------------------------------------------------------
SUBROUTINE CombineCRSMatIndices ( SMat1, SMat2, DMat )
!-----------------------------------------------------------------------
  IMPLICIT NONE

  TYPE (BasicMatrix_t), TARGET :: SMat1, SMat2, DMat
! External routines

! EXTERNAL SearchIAItem
! INTEGER :: SearchIAItem

  ! Local variables

  ! nvhpc ICE workaround: nrows2 is a plain local scalar used instead
  ! of Smat2 % NumberOfRows as an array bound; derived-type component accesses
  ! as bounds trigger "array numelm is not a symbol" Lowering Error.
  INTEGER :: i, j, k, i1, i2, j1, j2, ind, ind1, ind2, DRows, DCols, row, col, nrows2

  ! nvhpc ICE workaround: ALLOCATE of a POINTER(:) with a non-trivial
  ! extent expression triggers "array numelm is not a symbol" Lowering Error.
  ! ALLOCATABLE has the same semantics here and avoids the compiler bug.
  INTEGER, ALLOCATABLE :: cols(:)
  LOGICAL, ALLOCATABLE :: done(:)

  !*******************************************************************

  IF ( SMat1 % NumberOfRows == 0 .AND. SMat2 % NumberOfRows == 0 ) THEN

     RETURN

  ELSE IF ( SMat1 % NumberOfRows == 0 ) THEN

     ! nvhpc ICE workaround: whole-array assignments to derived-type
     ! POINTER array components trigger "array numelm" Lowering Error.
     ! Use local scalars and element-wise loops instead.
     nrows2 = SMat2 % NumberOfRows
     ALLOCATE( DMat % Rows(  nrows2 + 1) )
     ALLOCATE( DMat % GRows( nrows2 ) )
     ALLOCATE( DMat % RowOwner( nrows2 ) )
     ALLOCATE( DMat % Cols( SMat2 % Rows(nrows2 + 1)-1 ) )
     DMat % NumberOfRows = nrows2
     DO i = 1, nrows2+1
       DMat % Rows(i) = SMat2 % Rows(i)
     END DO
     DO i = 1, nrows2
       DMat % GRows(i)    = SMat2 % GRows(i)
       DMat % RowOwner(i) = SMat2 % RowOwner(i)
     END DO
     DO i = 1, SIZE(DMat % Cols)
       DMat % Cols(i) = SMat2 % Cols(i)
     END DO

     RETURN

  ELSE IF ( SMat2 % NumberOfRows == 0 ) THEN

     ! nvhpc ICE workaround: same as above for SMat1 branch.
     nrows2 = SMat1 % NumberOfRows
     ALLOCATE( DMat % Rows( nrows2 + 1) )
     ALLOCATE( DMat % GRows( nrows2 ) )
     ALLOCATE( DMat % RowOwner( nrows2 ) )
     ALLOCATE( DMat % Cols( SMat1 % Rows(nrows2 + 1)-1 ) )
     DMat % NumberOfRows = nrows2
     DO i = 1, nrows2+1
       DMat % Rows(i) = SMat1 % Rows(i)
     END DO
     DO i = 1, nrows2
       DMat % GRows(i)    = SMat1 % GRows(i)
       DMat % RowOwner(i) = SMat1 % RowOwner(i)
     END DO
     DO i = 1, SIZE(DMat % Cols)
       DMat % Cols(i) = SMat1 % Cols(i)
     END DO
     RETURN

  END IF

  !----------------------------------------------------------------------
  !
  ! First we have to compute the storage allocations
  !
  !----------------------------------------------------------------------
  CALL CRS_SortBasicMatrix( SMat1 )
  CALL CRS_SortBasicMatrix( SMat2 )

  DRows = SMat2 % NumberOfRows;
  DO i = 1, SMat1 % NumberOfRows
     ind1 = SearchIAItem( SMat2 % NumberOfRows, &
          SMat2 % GRows, SMat1 % GRows(i) )
     IF ( Ind1 == -1 ) DRows = DRows + 1
  END DO

  DCols = SIZE(SMat1 % Cols) + SIZE(SMat2 % Cols)
  DMat % NumberOfRows = DRows
  ALLOCATE( DMat % Rows(DRows + 1) )
  ALLOCATE( DMat % Cols(DCols) )
  ALLOCATE( DMat % GRows(DRows) )
  ALLOCATE( DMat % RowOwner( DRows ) )

  !----------------------------------------------------------------------
  !
  ! Then we combine the index structures of the two CRS matrices
  !
  !----------------------------------------------------------------------

  row = 1; col = 1; i1 = 1; i2 = 1
  ! nvhpc ICE workaround: any whole-array assignment to an ALLOCATABLE
  ! triggers "array numelm is not a symbol" Lowering Error. Use a scalar loop.
  nrows2 = Smat2 % NumberOfRows
  ALLOCATE( Done( nrows2 ) )
  DO i = 1, nrows2
    Done(i) = .FALSE.
  END DO

  DO WHILE ( i1 <= SMat1 % NumberOfRows .OR. &
             i2 <= SMat2 % NumberOfRows )

     ind = -1
     IF ( i1 <= SMat1 % NumberOfRows ) THEN
        ind = SearchIAItem( SMat2 % NumberOfRows, &
          SMat2 % GRows, SMat1 % GRows(i1) )
     END IF

     IF ( i1 > SMat1 % NumberOfRows ) THEN

        DO i=1,Smat2 % NumberOfRows
           IF ( .NOT.done(i) ) THEN
              DMat % Rows(row) = Col
              DMat % GRows(row)    = SMat2 % GRows(i)
              DMat % RowOwner(row) = SMat2 % RowOwner(i)
              Row = Row + 1
              DO k = SMat2 % Rows(i), SMat2 % Rows(i+1) - 1
                 DMat % Cols(col) = SMat2 % Cols(k)
                 Col = Col + 1
              END DO
              i2 = i2 + 1
           END IF
        END DO

     ELSE IF ( i2 > SMat2 % NumberOfRows .OR. Ind == -1 ) THEN

        DMat % Rows(Row)     = Col
        DMat % GRows(Row)    = SMat1 % GRows(i1)
        DMat % RowOwner(Row) = SMat1 % RowOwner(i1)
        Row = Row + 1
        DO k = SMat1 % Rows(i1), SMat1 % Rows(i1+1) - 1
           DMat % Cols(Col) = SMat1 % Cols(k)
           Col = Col + 1
        END DO
        i1 = i1 + 1

     ELSE IF ( Ind /= -1 ) THEN

        DMat % Rows(Row)  = Col
        DMat % GRows(Row) = SMat1 % GRows(i1)
        DMat % RowOwner(Row) = SMat1 % RowOwner(i1)
        Row = Row + 1
        j1 = SMat1 % Rows(i1)
        j2 = SMat2 % Rows(Ind)

        DO WHILE ( j1 < SMat1 % Rows(i1+1) .OR.  j2 < SMat2 % Rows(Ind+1) )
          IF ( j1 <  SMat1 % Rows(i1+1)) THEN
            IF (j2 >= SMat2 % Rows(Ind+1) ) THEN

              DMat % Cols(col) = SMat1 % Cols(j1)
              Col = Col + 1
              j1 = j1 + 1
              CYCLE
            ELSE IF ( SMat1 % Cols(j1) < SMat2 % Cols(j2) ) THEN

              DMat % Cols(col) = SMat1 % Cols(j1)
              Col = Col + 1
              j1 = j1 + 1
              CYCLE
            ELSE IF (j2 >= SMat2 % Rows(Ind+1) ) THEN

              DMat % Cols(col) = SMat1 % Cols(j1)
              Col = Col + 1
              j1 = j1 + 1
              CYCLE
            ELSE IF ( SMat1 % Cols(j1) < SMat2 % Cols(j2) ) THEN

              DMat % Cols(col) = SMat1 % Cols(j1)
              Col = Col + 1
              j1 = j1 + 1
              CYCLE
            END IF
          END IF
          IF ( j2 <  SMat2 % Rows(Ind+1) ) THEN
            IF ( j1 >= SMat1 % Rows(i1+1) ) THEN

              DMat % Cols(col) = SMat2 % Cols(j2)
              Col = Col + 1
              j2 = j2 + 1
              CYCLE
            ELSE IF ( SMat2 % Cols(j2) < SMat1 % Cols(j1) ) THEN

              DMat % Cols(col) = SMat2 % Cols(j2)
              Col = Col + 1
              j2 = j2 + 1
              CYCLE
            END IF
          END IF
          IF ( SMat1 % Cols(j1) == SMat2 % Cols(j2) ) THEN

            DMat % Cols(col) = SMat1 % Cols(j1)
            Col = Col + 1
            j1 = j1 + 1
            j2 = j2 + 1
            CYCLE
          END IF

          ! Should not happen
          CALL Fatal('CombineCRSMatIndices','Internal error while merging matrix rows')
        END DO

        Done(Ind) = .TRUE.
        i1 = i1 + 1
        i2 = i2 + 1
     END IF
  END DO
  DMat % Rows(Row) = Col

  ALLOCATE(Cols(col-1))
  Cols(1:col-1) = DMat % Cols(1:col-1)
  DEALLOCATE(DMAT % Cols)
  ALLOCATE(DMAT % Cols(col-1))
  DMAT % Cols = Cols
  DEALLOCATE( Done, Cols )
!*********************************************************************
END SUBROUTINE CombineCRSMatIndices
!*********************************************************************



!----------------------------------------------------------------------
!> Update all necessary global structures after the local matrix has
!> been built.
!----------------------------------------------------------------------
SUBROUTINE GlueFinalize( SourceMatrix, SplittedMatrix, ParallelInfo )
  IMPLICIT NONE

  TYPE (ParallelInfo_t) :: ParallelInfo
  TYPE(Matrix_t) :: SourceMatrix
  TYPE (SplittedMatrixT) :: SplittedMatrix

  ! External routines

! EXTERNAL SearchIAItem
! INTEGER :: SearchIAItem

  ! Local variables

  INTEGER, ALLOCATABLE :: RevDOFList(:)

  TYPE (BasicMatrix_t), POINTER :: CurrIf
  TYPE (Matrix_t), POINTER :: InsideMatrix
  INTEGER :: i, j, k, l, RowInd, Rows, ColInd, ColIndA, lstart, lstop
  TYPE (BasicMatrix_t), DIMENSION(:), ALLOCATABLE :: RecvdIfMatrix

  LOGICAL :: Found, NeedMass, NeedDamp, NeedPrec, NeedILU, Cplx

  !*******************************************************************

  !----------------------------------------------------------------------
  !
  ! Exchange interface block values stored in GlueLocalMatrix routine
  !
  !----------------------------------------------------------------------
  InsideMatrix => SplittedMatrix % InsideMatrix

  NeedILU = .FALSE.
  DO i=1,Parenv % PEs
    IF ( SplittedMatrix % IfMatrix(i) % NumberOfRows>0 ) THEN
      NeedILU = ALLOCATED(SplittedMatrix % IfMatrix(i) % ILUValues)
      EXIT
    END IF
  END DO

  NeedMass = ASSOCIATED(InsideMatrix % MassValues)
  NeedDamp = ASSOCIATED(InsideMatrix % DampValues)
  NeedPrec = ASSOCIATED(InsideMatrix % PrecValues)

  ALLOCATE( RecvdIfMatrix(ParEnv % PEs) )
  RecvdIfMatrix(:) % NumberOfRows = 0

  ! Half of a complex interface block is derivable from the other half, so
  ! offer the exchange the chance to send odd rows only. This is a hint and not
  ! an assertion: ExchangeIfValues checks the form of each block itself and
  ! falls back to the whole one per neighbour. The keyword exists to measure
  ! against, the saving being once per solve rather than per iteration.
  Cplx = SourceMatrix % COMPLEX
  IF ( Cplx .AND. ASSOCIATED(SourceMatrix % Solver) ) THEN
    Cplx = ListGetLogical( SourceMatrix % Solver % Values, &
        'Linear System Halve Interface Exchange', Found, DefValue = .TRUE. )
  END IF

  CALL ExchangeIfValues(SplittedMatrix % NbsIfMatrix, &
     RecvdIfMatrix, NeedMass, NeedDamp, NeedPrec, NeedILU, Cplx )

  !----------------------------------------------------------------------
  !
  ! Add received interface block values into our own interface blocks or
  ! into InsideMatrix.
  !
  !----------------------------------------------------------------------
  ALLOCATE(RevDofList(SourceMatrix % NumberOfRows))
  RevDOFList = 0
  j = 0
  DO i = 1, SourceMatrix % NumberOfRows
     IF (ParallelInfo % NeighbourList(i) % Neighbours(1)==ParEnv % MyPE) THEN
       j = j + 1
       RevDofList(i) = j
     END IF
  END DO

  DO i = 1, ParEnv % PEs
     IF ( RecvdIfMatrix(i) % NumberOfRows == 0 ) CYCLE

     CurrIf => SplittedMatrix % IfMatrix(i)
     DO j = 1, RecvdIfMatrix(i) % NumberOfRows

!       RowInd = SearchIAItem( CurrIf % NumberOfRows, CurrIf % GRows, RecvdIfMatrix(i) % GRows(j) )
        RowInd = SearchIAItem( CurrIf % NumberOfRows, OrderList(i) % IfGRows, &
               RecvdIfMatrix(i) % GRows(j), OrderList(i) % IfGorder )

        Found=.FALSE.
        IF ( RowInd>0 ) THEN
           ! Value to be added to IfMatrix

           IF (CurrIf % RowOwner(RowInd)/=ParEnv % MyPE) THEN
             DO  k=RecvdIfMatrix(i) % Rows(j),RecvdIfMatrix(i) % Rows(j+1)-1
               DO l = CurrIf % Rows(RowInd), CurrIf % Rows(RowInd+1)-1
                  IF ( RecvdIfMatrix(i) % Cols(k) == CurrIf % Cols(l) ) THEN
                     CurrIf % Values(l) = CurrIf % Values(l) + &
                           RecvdIfMatrix(i) % Values(k)
                     IF ( NeedPrec ) &
                        CurrIf % PrecValues(l) = CurrIf % PrecValues(l) + &
                               RecvdIfMatrix(i) % PrecValues(k)
                     IF ( NeedMass ) &
                        CurrIf % MassValues(l) = CurrIf % MassValues(l) + &
                               RecvdIfMatrix(i) % MassValues(k)
                     IF ( NeedDamp ) &
                        CurrIf % DampValues(l) = CurrIf % DampValues(l) + &
                                 RecvdIfMatrix(i) % DampValues(k)
                     IF ( NeedILU) &
                        CurrIf % ILUValues(l) = CurrIf % ILUValues(l) + &
                               RecvdIfMatrix(i) % ILUValues(k)
                      EXIT
                   END IF
               END DO
             END DO
             Found=.TRUE.
           END IF
        END IF

        IF (.NOT.Found) THEN
           ! Value to be added to InsideMatrix
           RowInd = SearchIAItem( InsideMatrix % NumberOfRows, &
               InsideMatrix % GRows, RecvdIfMatrix(i) % GRows(j), &
                   InsideMatrix % Gorder )

           IF ( RowInd > 0 ) THEN
              DO k = RecvdIfMatrix(i) % Rows(j), RecvdIfMatrix(i) % Rows(j+1) - 1
                 l = RecvdIfMatrix(i) % Cols(k)

!                ColIndA = SearchNode(ParallelInfo,l,Order=SourceMatrix % Perm)
!XYXY
                 ColIndA =  SearchNode(ParallelInfo,l, Order=ParallelInfo % Gorder )
                 IF (ColIndA>0) ColIndA = RevDOFList(ColIndA)

                 IF ( ColIndA  <= 0 ) CYCLE

                 Found = .FALSE.
                 DO l = InsideMatrix % Rows(RowInd), InsideMatrix % Rows(RowInd+1)-1
                     IF ( ColIndA == InsideMatrix % Cols(l) ) THEN
                        InsideMatrix % Values(l) = InsideMatrix % Values(l) + RecvdIfMatrix(i) % Values(k)

                       IF ( NeedPrec ) &
                          InsideMatrix % PrecValues(l) = InsideMatrix % PrecValues(l) + RecvdIfMatrix(i) % PrecValues(k)

                       IF ( NeedMass ) &
                          InsideMatrix % MassValues(l) = InsideMatrix % MassValues(l) + RecvdIfMatrix(i) % MassValues(k)

                       IF ( NeedDamp ) &
                          InsideMatrix % DampValues(l) = InsideMatrix % DampValues(l) + RecvdIfMatrix(i) % DampValues(k)

                       IF ( NeedILU ) &
                          InsideMatrix % ILUValues(l) = InsideMatrix % ILUValues(l) + RecvdIfMatrix(i) % ILUValues(k)

                       Found = .TRUE.
                       EXIT
                     END IF
                 END DO

                 IF ( .NOT. Found ) THEN
                   IF(RecvdIfMatrix(i) % Values(k) /= 0._dp ) THEN
                     WRITE(Message,'(A,I0,4(A,I0))') 'PE ',ParEnv % MyPE, &
                         ' pe/row/col: ',i-1,' ',RecvdIfMatrix(i) % GRows(j),' ',ColIndA
                     CALL Warn('GlueFinalize','Interface entry not found: '//TRIM(Message))
                   END IF
                 END IF
              END DO
           ELSE
              WRITE(Message,'(A,I0,A,I0)') 'PE ',ParEnv % MyPE,': row index not found: ',RowInd
              CALL Warn('GlueFinalize', Message)
           END IF
        END IF
     END DO
  END DO

  DEALLOCATE( RevDOFList )
  DO i=1,ParEnv % PEs
     IF ( RecvdIfMatrix(i) % NumberOfRows > 0 ) THEN
       DEALLOCATE( RecvdIfMatrix(i) % Rows,  RecvdIfMatrix(i) % Cols,  &
            RecvdIfMatrix(i) % GRows, RecvdIfMatrix(i) % Values )

       IF (ALLOCATED(RecvdIfMatrix(i) % ILUValues)) &
         DEALLOCATE(RecvdIfMatrix(i) % ILUValues)

       IF (ALLOCATED(RecvdIfMatrix(i) % MassValues)) &
         DEALLOCATE(RecvdIfMatrix(i) % MassValues)

       IF (ALLOCATED(RecvdIfMatrix(i) % DampValues)) &
         DEALLOCATE(RecvdIfMatrix(i) % DampValues)

       IF (ALLOCATED(RecvdIfMatrix(i) % PrecValues)) &
         DEALLOCATE(RecvdIfMatrix(i) % PrecValues)
     END IF
  END DO
  DEALLOCATE( RecvdIfMatrix )
END SUBROUTINE GlueFinalize
!---------------------------------------------------------------------


!---------------------------------------------------------------------
!> Compress the given interface matrix deleting the inside connections.
!> Note: modifies the structure of the input matrix RecvdIfMatrix.
!----------------------------------------------------------------------
SUBROUTINE ClearInsideC( SourceMatrix, InsideMatrix, &
            RecvdIfMatrix, ParallelInfo )

  IMPLICIT NONE

  ! Parameters

  TYPE (Matrix_t) :: SourceMatrix, InsideMatrix
  TYPE (ParallelInfo_t) :: ParallelInfo
  TYPE (BasicMatrix_t), DIMENSION(:) :: RecvdIfMatrix

  ! External routines

! EXTERNAL SearchIAItem
! INTEGER :: SearchIAItem

  ! Local variables

  INTEGER :: NewRow, NewCol,old_nv,nc
  INTEGER :: p,i,j,k,l,RowInd,ColInd,GCol

  !*********************************************************************
  !
  ! Compression of the matrix is done in place and lengths are
  ! stored in New* variables
  !
  DO p = 1, ParEnv % PEs
     IF ( RecvdIfMatrix(p) % NumberOfRows <= 0 ) CYCLE

     NewRow = 1; NewCol = 1; old_nv = 1
     DO i = 1, RecvdIfMatrix(p) % NumberOfRows

        NC = 0
        RowInd = SearchIAItem( InsideMatrix % NumberOfRows,  &
          InsideMatrix % GRows, RecvdIfMatrix(p) % GRows(i), &
              InsideMatrix % Gorder )

        IF ( RowInd /= -1 ) THEN
           DO j = RecvdIfMatrix(p) % Rows(i),RecvdIfMatrix(p) % Rows(i+1) - 1

!             GCol = SearchNode( ParallelInfo,  RecvdIfMatrix(p) % Cols(j),&
!                       Order = SourceMatrix % Perm )
!XYXY
              GCol = SearchNode( ParallelInfo,  RecvdIfMatrix(p) % Cols(j), Order=ParallelInfo % Gorder )

!             GCol = SourceMatrix % Perm( Gcol )

              ColInd = -1
              IF ( Gcol  > 0 ) THEN
                DO k = InsideMatrix % Rows(RowInd), &
                       InsideMatrix % Rows(RowInd+1) - 1
                    IF ( GCol == InsideMatrix % Cols(k) ) THEN
                       ColInd = GCol
                       EXIT
                    END IF
                END DO
              END IF

              IF ( ColInd == -1 ) THEN
                 RecvdIfMatrix(p) % Cols(NewCol) = RecvdIfMatrix(p) % Cols(j)
                 NewCol = NewCol + 1
                 NC = 1
              END IF
           END DO
        ELSE
           DO j = RecvdIfMatrix(p) % Rows(i), RecvdIfMatrix(p) % Rows(i+1)-1
              RecvdIfMatrix(p) % Cols(NewCol) = RecvdIfMatrix(p) % Cols(j)
              NewCol = NewCol + 1
              NC = 1
           END DO

        END IF

        IF ( NC /= 0 ) THEN
           RecvdIfMatrix(p) % GRows(NewRow)    = RecvdIfMatrix(p) % GRows(i)
           RecvdIfMatrix(p) % RowOwner(NewRow) = RecvdIfMatrix(p) % RowOwner(i)
           RecvdIfMatrix(p) % Rows(NewRow)  = old_nv
           NewRow = NewRow + 1
        END IF
        old_nv = NewCol

     END DO
     RecvdIfMatrix(p) % Rows(NewRow) = NewCol
     RecvdIfMatrix(p) % NumberOfRows  = NewRow - 1
  END DO
END SUBROUTINE ClearInsideC
!-----------------------------------------------------------------------


!-----------------------------------------------------------------------
!> Convert the original local DoF numbering to a compressed one to
!> enable direct use of column indices in matrix operations.
!-----------------------------------------------------------------------
SUBROUTINE RenumberDOFs( SourceMatrix, SplittedMatrix, ParallelInfo )


  IMPLICIT NONE

  TYPE (SplittedMatrixT) :: SplittedMatrix
  TYPE (ParallelInfo_t) :: ParallelInfo
  TYPE( Matrix_t) :: SourceMatrix

  ! Local variables

  INTEGER, DIMENSION(:), ALLOCATABLE :: RevDofList
  INTEGER :: i, j, k, Inside
  TYPE (Matrix_t), POINTER :: InsideMatrix

  !*******************************************************************

  ! Construct a list to convert original DOF (Degrees of Freedom)
  ! numbering to truncated one (for InsideMatrix).

  ALLOCATE( RevDofList( SourceMatrix % NumberOfRows ) )

  Inside = 0
  DO i = 1, SourceMatrix % NumberOfRows
     IF ( ParallelInfo % NeighbourList(i) % Neighbours(1) == ParEnv % MyPE ) THEN
        Inside = Inside + 1
        RevDofList(i) = Inside
     ELSE
        RevDofList(i) = -1
     END IF
  END DO

  ! Scan the InsideMatrix and change the numbering

  InsideMatrix => SplittedMatrix % InsideMatrix
  DO i = 1, InsideMatrix % NumberOfRows
     DO j = InsideMatrix % Rows(i), InsideMatrix % Rows(i+1)-1
        InsideMatrix % Cols(j) = RevDofList( InsideMatrix % Cols(j) )
     END DO
  END DO

  DEALLOCATE( RevDofList )
!********************************************************************
END SUBROUTINE RenumberDOFs
!********************************************************************

!----------------------------------------------------------------------
!> Coarse correction of the partitionwise (block-Jacobi) preconditioning
!> of the parallel Krylov path:
!>    'Linear System Coarse Correction = additive | deflated'
!>    Coarse basis vectors per partition, supported on its owned nodal
!>    unconstrained dofs:
!>      - one constant per dof component (translations, for elasticity),
!>        'Linear System Coarse Components = n' overrides their number
!>        (default: the dofs of the variable; 1 = one constant for all)
!>      - 'Linear System Coarse Rigid Body Modes = True' adds the rigid body
!>        rotations of the first dim components about the partition's
!>        centroid: 1 in 2D, 3 in 3D. The elasticity solvers (ElasticSolve,
!>        StressSolve) make this their default.
!>    E = Z^T A Z is small, replicated and factorized densely on every rank.
!>      additive:  z = M^-1 r + Z E^-1 Z^T r                  (symmetric)
!>      deflated:  y = M^-1 r, z = y + Z E^-1 Z^T (r - A y)   (A-DEF2)
!>    'Linear System Block Jacobi Steps = k' (default 1) repeats the local
!>    step, z += M^-1 (r - A z), k-1 times: each costs a parallel product.
!>    With deflation they come after the coarse correction (pre-smoothing,
!>    coarse, post-smoothing), additively they are taken before it is added.
!>    Without a coarse correction, they are the only addition.
!>    'Linear System Schwarz = restricted | additive' replaces the local ILU
!>    of the owned rows by one of all the partition's dofs, the interface
!>    dofs owned by the neighbours included, see SParRASSetup.
!>    Each costs one allreduce of size nc per application. Deflated needs
!>    Z^T A y too, from a sparse Z^T A stored at setup (from A Z when
!>    'Linear System Symmetric' is set): no parallel product.
!>    Complex systems: the same on the complex dofs (pairs of real rows),
!>    with a real Z. Then Z^T = Z^H, so the coarse space is the same for the
!>    Hermitian and the unconjugated inner product, and the complex CG of a
!>    complex symmetric system keeps a complex symmetric preconditioner.
!>    'Linear System Symmetric' means complex symmetric (A^T = A) there.
!----------------------------------------------------------------------
SUBROUTINE SParBJSetup( SourceMatrix, SplittedMatrix, ParallelInfo, Solver, Coarse )
!----------------------------------------------------------------------
  TYPE(Matrix_t) :: SourceMatrix
  TYPE(SplittedMatrixT), POINTER :: SplittedMatrix
  TYPE(ParallelInfo_t) :: ParallelInfo
  TYPE(Solver_t) :: Solver
  TYPE(SParCoarse_t), POINTER :: Coarse

  TYPE(Matrix_t), POINTER :: A
  TYPE(ValueList_t), POINTER :: Params
  REAL(KIND=dp) :: emax
  REAL(KIND=dp), ALLOCATABLE :: t(:), u(:)
  INTEGER, ALLOCATABLE :: CompOf(:), NodeOf(:)
  INTEGER :: i, j, k, l, m, n, nc, nm, nrot, dim, ncomp, vdofs, nnodal, comp, me, ni, q, lstat, ierr, comm
  REAL(KIND=dp) :: xc(3), dx(3), Lsc, val
  REAL(KIND=dp), POINTER :: Crd(:,:)
  LOGICAL :: DoRBM
  INTEGER :: ntr, nsteps
  INTEGER, ALLOCATABLE :: TrI(:), TrK(:), Cnt(:), Pos(:)
  REAL(KIND=dp), ALLOCATABLE :: TrV(:)
  INTEGER, POINTER :: RevInd(:)
  LOGICAL :: Found, DoCoarse, Excl, SymmAZ
  CHARACTER(:), ALLOCATABLE :: str, str2
  REAL(KIND=dp) :: tt
  INTEGER :: schw
  ! Complex: s = 2 real rows per dof, else 1. n counts dofs (complex ones).
  LOGICAL :: Cplx
  INTEGER :: s, vdofsR, jr
  COMPLEX(KIND=dp), ALLOCATABLE :: TrCV(:)
  INTEGER, ALLOCATABLE :: Dst(:), Ord(:)

  Params => Solver % Values
  Coarse => NULL()
  Cplx = SourceMatrix % COMPLEX
  s = 1
  IF( Cplx ) s = 2

  str = ListGetString( Params, 'Linear System Coarse Correction', DoCoarse )
  IF( DoCoarse ) DoCoarse = ( str /= 'none' )

  nsteps = ListGetInteger( Params, 'Linear System Block Jacobi Steps', Found )
  IF( .NOT. Found ) nsteps = 1
  nsteps = MAX( 1, nsteps )

  schw = 0
  str2 = ListGetString( Params, 'Linear System Schwarz', Found )
  IF( Found ) THEN
    SELECT CASE( str2 )
    CASE( 'none' )
      schw = 0
    CASE( 'restricted', 'ras' )
      schw = 1
    CASE( 'additive', 'asm' )
      schw = 2
    CASE DEFAULT
      CALL Fatal( 'SParBJSetup', 'Unknown "Linear System Schwarz": '//TRIM(str2) )
    END SELECT
  END IF

  IF( .NOT. DoCoarse ) THEN
    IF( nsteps <= 1 .AND. schw == 0 ) RETURN
    ! Only the repeated local steps and/or Schwarz, no coarse space.
    ALLOCATE( Coarse )
    Coarse % Cplx = Cplx
    Coarse % n = SplittedMatrix % InsideMatrix % NumberOfRows / s
    Coarse % nc = 0; Coarse % nm = 0; Coarse % Mode = 0
    Coarse % Steps = nsteps
    IF( Cplx ) THEN
      ALLOCATE( Coarse % ct( Coarse % n ), Coarse % cw( Coarse % n ) )
    ELSE
      ALLOCATE( Coarse % t( Coarse % n ), Coarse % w( Coarse % n ) )
    END IF
    CALL Info( 'SParBJSetup', 'Block Jacobi steps: '//I2S(nsteps), Level=6 )
    IF( schw > 0 ) CALL SParRASSetup( SourceMatrix, ParallelInfo, Solver, Coarse, schw )
    RETURN
  END IF

  tt = RealTime()
  A => SplittedMatrix % InsideMatrix
  n = A % NumberOfRows / s
  me = ParEnv % MyPE

  ! vdofsR real components per node, vdofs (complex) ones.
  vdofsR = 1
  IF( ASSOCIATED( Solver % Variable ) ) vdofsR = MAX( 1, Solver % Variable % DOFs )
  vdofs = MAX( 1, vdofsR / s )
  ncomp = ListGetInteger( Params, 'Linear System Coarse Components', Found )
  IF( .NOT. Found ) ncomp = vdofs
  IF( ncomp /= vdofs ) ncomp = 1   ! one per component, or one for all

  nnodal = HUGE(nnodal)
  IF( ASSOCIATED( Solver % Mesh ) ) nnodal = vdofsR * Solver % Mesh % NumberOfNodes

  !----------------------------------------------------------------------
  ! The coarse numbering: owned rows that are nodal, not Dirichlet
  ! constrained and not extra dofs (constraints, circuits).
  !----------------------------------------------------------------------
  ! Complex: the real rows of a dof come in pairs, owned alike; the odd
  ! one stands for the dof.
  ALLOCATE( CompOf(n), NodeOf(n), t(n), u(n) )
  CompOf = 0; NodeOf = 0
  jr = 0
  DO i = 1, SourceMatrix % NumberOfRows
    IF ( ParallelInfo % NeighbourList(i) % Neighbours(1) /= me ) CYCLE
    jr = jr + 1
    IF( MOD( jr-1, s ) /= 0 ) CYCLE
    j = ( jr - 1 ) / s + 1
    IF( j > n ) EXIT

    Excl = ( i > SourceMatrix % NumberOfRows - SourceMatrix % ExtraDOFs )
    IF( ALLOCATED( SourceMatrix % ConstrainedDOF ) ) THEN
      IF( SourceMatrix % ConstrainedDOF(i) ) Excl = .TRUE.
    END IF

    k = i
    IF( ASSOCIATED( SourceMatrix % InvPerm ) ) k = SourceMatrix % InvPerm(i)
    IF( k <= 0 .OR. k > nnodal ) Excl = .TRUE.

    ! A row with no off-diagonal entries is a Dirichlet row in effect.
    ! Complex: no entries outside the diagonal 2x2 block.
    IF( .NOT. Excl ) THEN
      Excl = .TRUE.
      DO l = A % Rows(jr), A % Rows(jr+1)-1
        IF( (A % Cols(l)+s-1)/s /= j .AND. A % Values(l) /= 0.0_dp ) THEN
          Excl = .FALSE.; EXIT
        END IF
      END DO
    END IF
    IF( Excl ) CYCLE

    comp = 1
    IF( ncomp == vdofs ) comp = MOD( k-1, vdofsR ) / s + 1
    CompOf(j) = comp
    NodeOf(j) = (k-1) / vdofsR + 1
  END DO

  !----------------------------------------------------------------------
  ! The coarse system E = Z^T A Z
  !----------------------------------------------------------------------
  IF( DoCoarse ) THEN
    ALLOCATE( Coarse )

    ! Rigid body rotations. The number of modes has to agree on all
    ! partitions, so it depends on the keywords and the dimension only.
    DoRBM = ListGetLogical( Params, 'Linear System Coarse Rigid Body Modes', Found )
    dim = 3
    IF( ASSOCIATED( Solver % Mesh ) ) dim = Solver % Mesh % MeshDim
    nrot = 0
    IF( DoRBM ) THEN
      IF( ncomp /= vdofs .OR. vdofs < dim .OR. .NOT. ASSOCIATED( Solver % Mesh ) ) THEN
        CALL Warn( 'SParBJSetup', 'Rigid body modes need a variable with at least '//&
            I2S(dim)//' components, one coarse unknown each: ignoring them.' )
      ELSE IF( dim == 3 ) THEN
        nrot = 3
      ELSE IF( dim == 2 ) THEN
        nrot = 1
      END IF
    END IF
    nm = ncomp + nrot
    nc = ParEnv % PEs * nm
    Coarse % n = n
    Coarse % nc = nc
    Coarse % nm = nm
    Coarse % Off = me * nm

    ALLOCATE( Coarse % ZV(n,nm) )
    Coarse % ZV = 0.0_dp
    DO i = 1, n
      IF( CompOf(i) > 0 ) Coarse % ZV(i, CompOf(i)) = 1.0_dp
    END DO

    IF( nrot > 0 ) THEN
      ! About the centroid of the partition and scaled by its size, to keep
      ! the coarse matrix reasonably conditioned. Neither changes the span.
      ALLOCATE( Crd(3,n) )
      Crd = 0.0_dp
      xc = 0.0_dp; k = 0
      DO i = 1, n
        IF( CompOf(i) <= 0 ) CYCLE
        j = NodeOf(i)
        Crd(1,i) = Solver % Mesh % Nodes % x(j)
        Crd(2,i) = Solver % Mesh % Nodes % y(j)
        Crd(3,i) = Solver % Mesh % Nodes % z(j)
        xc = xc + Crd(:,i); k = k + 1
      END DO
      IF( k > 0 ) xc = xc / k
      Lsc = 0.0_dp
      DO i = 1, n
        IF( CompOf(i) > 0 ) Lsc = MAX( Lsc, SQRT( SUM( (Crd(:,i)-xc)**2 ) ) )
      END DO
      IF( Lsc <= 0.0_dp ) Lsc = 1.0_dp

      DO i = 1, n
        IF( CompOf(i) <= 0 .OR. CompOf(i) > dim ) CYCLE
        dx = ( Crd(:,i) - xc ) / Lsc
        m = ncomp
        IF( dim == 2 ) THEN
          ! about z: (-y, x)
          SELECT CASE( CompOf(i) )
          CASE(1); Coarse % ZV(i,m+1) = -dx(2)
          CASE(2); Coarse % ZV(i,m+1) =  dx(1)
          END SELECT
        ELSE
          ! about z: (-y, x, 0), about x: (0, -z, y), about y: (z, 0, -x)
          SELECT CASE( CompOf(i) )
          CASE(1); Coarse % ZV(i,m+1) = -dx(2); Coarse % ZV(i,m+3) =  dx(3)
          CASE(2); Coarse % ZV(i,m+1) =  dx(1); Coarse % ZV(i,m+2) = -dx(3)
          CASE(3); Coarse % ZV(i,m+2) =  dx(2); Coarse % ZV(i,m+3) = -dx(1)
          END SELECT
        END IF
      END DO
      DEALLOCATE( Crd )
    END IF
    SELECT CASE( str )
    CASE( 'additive' )
      Coarse % Mode = 1
    CASE( 'deflated', 'adef2' )
      Coarse % Mode = 2
    CASE DEFAULT
      CALL Fatal( 'SParBJSetup', 'Unknown "Linear System Coarse Correction": '//TRIM(str) )
    END SELECT

    Coarse % Steps = nsteps
    Coarse % Cplx = Cplx
    ALLOCATE( Coarse % Piv(nc) )
    IF( Cplx ) THEN
      ALLOCATE( Coarse % CE(nc,nc), Coarse % cy(nc), Coarse % ct(n), Coarse % cw(n) )
      Coarse % CE = 0.0_dp
    ELSE
      ALLOCATE( Coarse % E(nc,nc), Coarse % y(nc), Coarse % t(n), Coarse % w(n) )
      Coarse % E = 0.0_dp
    END IF

    ! Deflation needs Z^T A u for each application. It is kept as a sparse
    ! map from this partition's dofs to the coarse unknowns, W = (Z^T A)
    ! restricted to the owned columns, so that the allreduce of the
    ! restriction sums it up without a parallel product. A symmetric system
    ! has W = (A Z)^T, which comes with the assembly of E below.
    Coarse % UseAZ = ( Coarse % Mode == 2 )
    SymmAZ = Coarse % UseAZ .AND. ListGetLogical( Params, 'Linear System Symmetric', Found )
    IF( SymmAZ ) THEN
      ntr = nm * ( n + SUM( SplittedMatrix % MVRecvSize ) )
      ALLOCATE( TrI(ntr), TrK(ntr) )
      IF( Cplx ) THEN
        ALLOCATE( TrCV(ntr) )
      ELSE
        ALLOCATE( TrV(ntr) )
      END IF
      ntr = 0
    END IF

    IF( Cplx ) THEN
      CALL SParCoarseEC( SplittedMatrix, Coarse, SymmAZ, TrI, TrK, TrCV, ntr )
    ELSE
    DO m = 1, nm
      ! The m'th basis vector of this partition. Every partition does the
      ! same, so that what comes in from neighbour q is A times q's vector.
      u = Coarse % ZV(:,m)

      CALL CRS_MatrixVectorMultiply( A, u, t )
      DO i = 1, n
        IF( t(i) == 0.0_dp ) CYCLE
        DO k = 1, nm
          Coarse % E( me*nm+k, me*nm+m ) = Coarse % E( me*nm+k, me*nm+m ) + &
              Coarse % ZV(i,k) * t(i)
        END DO
        IF( SymmAZ ) THEN
          ntr = ntr + 1
          TrI(ntr) = i; TrK(ntr) = me*nm+m; TrV(ntr) = t(i)
        END IF
      END DO

      CALL SParIfExchange( SplittedMatrix, u )
      DO ni = 1, SIZE( SplittedMatrix % MVNeigh )
        q = SplittedMatrix % MVNeigh(ni)
        RevInd => SplittedMatrix % VecIndices(q+1) % RevInd
        DO l = 1, SplittedMatrix % MVRecvSize(ni)
          i = RevInd(l)
          IF( i <= 0 ) CYCLE
          val = SplittedMatrix % MVRecvBuf(ni) % rbuf(l)
          IF( val == 0.0_dp ) CYCLE
          DO k = 1, nm
            Coarse % E( me*nm+k, q*nm+m ) = Coarse % E( me*nm+k, q*nm+m ) + &
                Coarse % ZV(i,k) * val
          END DO
          IF( SymmAZ ) THEN
            ntr = ntr + 1
            TrI(ntr) = i; TrK(ntr) = q*nm+m; TrV(ntr) = val
          END IF
        END DO
      END DO
    END DO
    END IF

    ! Not symmetric: W from the rows of A. The owned rows are in A itself,
    ! the rows owned by neighbour q and coupled to the owned columns are in
    ! the interface blocks, and need q's basis on them, sent back by q.
    IF( Coarse % UseAZ .AND. .NOT. SymmAZ ) THEN
      CALL SParCoarseZtA( SplittedMatrix, Coarse, TrI, TrK, TrV, TrCV, ntr )
    END IF

    ! The triplets to CSR, duplicates summed: Dst(l) is the entry of
    ! triplet l, found row by row through Pos.
    IF( Coarse % UseAZ ) THEN
      ALLOCATE( Coarse % AZRows(n+1), Cnt(n+1), Pos(nc), Ord(MAX(ntr,1)), Dst(MAX(ntr,1)) )
      Cnt = 0
      DO l = 1, ntr
        Cnt(TrI(l)+1) = Cnt(TrI(l)+1) + 1
      END DO
      Cnt(1) = 1
      DO i = 1, n
        Cnt(i+1) = Cnt(i+1) + Cnt(i)
      END DO
      DO l = 1, ntr
        i = TrI(l)
        Ord( Cnt(i) ) = l
        Cnt(i) = Cnt(i) + 1
      END DO
      ALLOCATE( Coarse % AZCols(MAX(ntr,1)) )
      Pos = 0
      j = 0
      k = 1
      Coarse % AZRows(1) = 1
      DO i = 1, n
        DO l = k, Cnt(i) - 1
          IF( Pos( TrK(Ord(l)) ) == 0 ) THEN
            j = j + 1
            Coarse % AZCols(j) = TrK(Ord(l))
            Pos( TrK(Ord(l)) ) = j
          END IF
          Dst( Ord(l) ) = Pos( TrK(Ord(l)) )
        END DO
        k = Cnt(i)
        Coarse % AZRows(i+1) = j + 1
        DO l = Coarse % AZRows(i), j
          Pos( Coarse % AZCols(l) ) = 0
        END DO
      END DO
      IF( Cplx ) THEN
        ALLOCATE( Coarse % AZCVals(MAX(j,1)) )
        Coarse % AZCVals = 0.0_dp
        DO l = 1, ntr
          Coarse % AZCVals( Dst(l) ) = Coarse % AZCVals( Dst(l) ) + TrCV(l)
        END DO
        DEALLOCATE( TrCV )
      ELSE
        ALLOCATE( Coarse % AZVals(MAX(j,1)) )
        Coarse % AZVals = 0.0_dp
        DO l = 1, ntr
          Coarse % AZVals( Dst(l) ) = Coarse % AZVals( Dst(l) ) + TrV(l)
        END DO
        DEALLOCATE( TrV )
      END IF
      DEALLOCATE( TrI, TrK, Cnt, Pos, Ord, Dst )
      CALL Info( 'SParBJSetup', 'Deflation through stored Z^T A, entries: '//I2S(j), Level=7 )
    END IF

    comm = SParCoarseComm()
    IF( Cplx ) THEN
      CALL MPI_ALLREDUCE( MPI_IN_PLACE, Coarse % CE, nc*nc, MPI_DOUBLE_COMPLEX, &
          MPI_SUM, comm, ierr )
    ELSE
      CALL MPI_ALLREDUCE( MPI_IN_PLACE, Coarse % E, nc*nc, MPI_DOUBLE_PRECISION, &
          MPI_SUM, comm, ierr )
    END IF

    ! Coarse unknowns no partition has any dofs for.
    emax = 0.0_dp
    j = 0
    IF( Cplx ) THEN
      DO k = 1, nc
        emax = MAX( emax, ABS( Coarse % CE(k,k) ) )
      END DO
      DO k = 1, nc
        IF( ALL( Coarse % CE(:,k) == 0.0_dp ) .AND. ALL( Coarse % CE(k,:) == 0.0_dp ) ) THEN
          Coarse % CE(k,k) = MAX( emax, 1.0_dp )
          j = j + 1
        END IF
      END DO
    ELSE
      DO k = 1, nc
        emax = MAX( emax, ABS( Coarse % E(k,k) ) )
      END DO
      DO k = 1, nc
        IF( ALL( Coarse % E(:,k) == 0.0_dp ) .AND. ALL( Coarse % E(k,:) == 0.0_dp ) ) THEN
          Coarse % E(k,k) = MAX( emax, 1.0_dp )
          j = j + 1
        END IF
      END DO
    END IF

    IF( Cplx ) THEN
      BLOCK
        COMPLEX(KIND=dp), ALLOCATABLE :: Esave(:,:)
        ALLOCATE( Esave(nc,nc) )
        Esave = Coarse % CE
        CALL ZGETRF( nc, nc, Coarse % CE, nc, Coarse % Piv, lstat )
        IF( lstat > 0 ) THEN
          CALL Warn( 'SParBJSetup', 'Coarse matrix singular, regularizing it.' )
          Coarse % CE = Esave
          DO k = 1, nc
            Coarse % CE(k,k) = Coarse % CE(k,k) + 1.0e-10_dp * emax
          END DO
          CALL ZGETRF( nc, nc, Coarse % CE, nc, Coarse % Piv, lstat )
        END IF
        IF( lstat /= 0 ) CALL Fatal( 'SParBJSetup', 'Coarse matrix factorization failed: '//I2S(lstat) )
      END BLOCK
    ELSE
    BLOCK
      REAL(KIND=dp), ALLOCATABLE :: Esave(:,:)
      ALLOCATE( Esave(nc,nc) )
      Esave = Coarse % E
      CALL DGETRF( nc, nc, Coarse % E, nc, Coarse % Piv, lstat )
      IF( lstat > 0 ) THEN
        ! Singular, e.g. no Dirichlet conditions at all: shift a little.
        CALL Warn( 'SParBJSetup', 'Coarse matrix singular, regularizing it.' )
        Coarse % E = Esave
        DO k = 1, nc
          Coarse % E(k,k) = Coarse % E(k,k) + 1.0e-10_dp * emax
        END DO
        CALL DGETRF( nc, nc, Coarse % E, nc, Coarse % Piv, lstat )
      END IF
      IF( lstat /= 0 ) CALL Fatal( 'SParBJSetup', 'Coarse matrix factorization failed: '//I2S(lstat) )
    END BLOCK
    END IF

    WRITE( Message,'(A,I0,A,I0,A,I0,A,I0)') 'Coarse correction (', Coarse % Mode, &
        '), coarse unknowns: ', nc, ' (', j, ' empty), block Jacobi steps: ', nsteps
    CALL Info( 'SParBJSetup', Message, Level=6 )
    IF( schw > 0 ) CALL SParRASSetup( SourceMatrix, ParallelInfo, Solver, Coarse, schw )
  END IF

  WRITE( Message,'(A,ES12.4)') 'Setup time (s): ', RealTime() - tt
  CALL Info( 'SParBJSetup', Message, Level=7 )
!----------------------------------------------------------------------
END SUBROUTINE SParBJSetup
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> The complex E = Z^T A Z of SParBJSetup, and with SymmAZ the triplets of
!> W = (A Z)^T (complex symmetric A). Z real on the complex dofs. As in the
!> real case, column m of every partition's basis goes in at once, so that
!> what comes back from neighbour q is A times q's vector.
!----------------------------------------------------------------------
SUBROUTINE SParCoarseEC( SP, C, SymmAZ, TrI, TrK, TrCV, ntr )
!----------------------------------------------------------------------
  TYPE(SplittedMatrixT), POINTER :: SP
  TYPE(SParCoarse_t), POINTER :: C
  LOGICAL :: SymmAZ
  INTEGER, ALLOCATABLE :: TrI(:), TrK(:)
  COMPLEX(KIND=dp), ALLOCATABLE :: TrCV(:)
  INTEGER :: ntr

  COMPLEX(KIND=dp), ALLOCATABLE :: u(:), t(:)
  COMPLEX(KIND=dp) :: cval
  INTEGER, POINTER :: RevInd(:)
  INTEGER :: i, k, l, m, n, nm, me, ni, q
  REAL(KIND=dp) :: val

  n = C % n; nm = C % nm; me = ParEnv % MyPE
  ALLOCATE( u(n), t(n) )

  DO m = 1, nm
    u = CMPLX( C % ZV(:,m), 0.0_dp, KIND=dp )

    CALL CRS_ComplexMatrixVectorMultiply( SP % InsideMatrix, u, t )
    DO i = 1, n
      IF( t(i) == 0.0_dp ) CYCLE
      DO k = 1, nm
        C % CE( me*nm+k, me*nm+m ) = C % CE( me*nm+k, me*nm+m ) + C % ZV(i,k) * t(i)
      END DO
      IF( SymmAZ ) THEN
        ntr = ntr + 1
        TrI(ntr) = i; TrK(ntr) = me*nm+m; TrCV(ntr) = t(i)
      END IF
    END DO

    ! The neighbours' products arrive as interleaved reals indexed by the
    ! real rows: an odd one is the real part of the dof, an even one its
    ! imaginary part. Z being real, each counts on its own.
    CALL SParIfExchangeC( SP, u )
    DO ni = 1, SIZE( SP % MVNeigh )
      q = SP % MVNeigh(ni)
      RevInd => SP % VecIndices(q+1) % RevInd
      DO l = 1, SP % MVRecvSize(ni)
        i = RevInd(l)
        IF( i <= 0 ) CYCLE
        val = SP % MVRecvBuf(ni) % rbuf(l)
        IF( val == 0.0_dp ) CYCLE
        IF( MOD( i, 2 ) == 1 ) THEN
          cval = CMPLX( val, 0.0_dp, KIND=dp )
        ELSE
          cval = CMPLX( 0.0_dp, val, KIND=dp )
        END IF
        i = ( i + 1 ) / 2
        DO k = 1, nm
          C % CE( me*nm+k, q*nm+m ) = C % CE( me*nm+k, q*nm+m ) + C % ZV(i,k) * cval
        END DO
        IF( SymmAZ ) THEN
          ntr = ntr + 1
          TrI(ntr) = i; TrK(ntr) = q*nm+m; TrCV(ntr) = cval
        END IF
      END DO
    END DO
  END DO
!----------------------------------------------------------------------
END SUBROUTINE SParCoarseEC
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> The triplets (owned column, coarse unknown, value) of W = Z^T A for a
!> nonsymmetric A, this partition's columns only. Rows owned here come
!> from the InsideMatrix. A row owned by neighbour q appears in the
!> interface blocks wherever it couples to the owned columns, in the order
!> of the matrix-vector send buffer to q; q returns its basis vectors on
!> those rows in the same order.
!----------------------------------------------------------------------
SUBROUTINE SParCoarseZtA( SP, C, TrI, TrK, TrV, TrCV, ntr )
!----------------------------------------------------------------------
  TYPE(SplittedMatrixT), POINTER :: SP
  TYPE(SParCoarse_t), POINTER :: C
  INTEGER, ALLOCATABLE :: TrI(:), TrK(:)
  REAL(KIND=dp), ALLOCATABLE :: TrV(:)
  COMPLEX(KIND=dp), ALLOCATABLE :: TrCV(:)   ! complex systems, in place of TrV
  INTEGER :: ntr

  TYPE(Matrix_t), POINTER :: A
  TYPE(BasicMatrix_t), POINTER :: CurrIf
  TYPE(IfLColsT), POINTER :: IfL
  TYPE(MVPackT), POINTER :: P
  TYPE Buf_t
    REAL(KIND=dp), ALLOCATABLE :: v(:)
  END TYPE Buf_t
  TYPE(Buf_t), ALLOCATABLE :: SBuf(:), RBuf(:)
  INTEGER, ALLOCATABLE :: SReq(:), RReq(:)
  INTEGER, POINTER :: RevInd(:)
  INTEGER :: i, j, k, l, m, n, nm, me, ni, nneigh, q, iseg, ns, ColInd, ierr, s
  REAL(KIND=dp) :: z, val
  COMPLEX(KIND=dp) :: cval

  ! Complex: the rows and columns walked are the real ones, s apart; an
  ! odd row and column (2i-1,2j-1) with the next column hold the entry
  ! a_ij = Values(k) - i Values(k+1) of the complex dofs i,j, as in
  ! SParCMatrixVector. The basis goes out on the odd rows only.
  A => SP % InsideMatrix
  n = C % n; nm = C % nm; me = ParEnv % MyPE
  nneigh = SIZE( SP % MVNeigh )
  s = 1
  IF( C % Cplx ) s = 2

  ! Return each neighbour its basis on the rows it sends products for.
  ALLOCATE( SBuf(nneigh), RBuf(nneigh), SReq(nneigh), RReq(nneigh) )
  DO ni = 1, nneigh
    RReq(ni) = MPI_REQUEST_NULL; SReq(ni) = MPI_REQUEST_NULL
    ALLOCATE( RBuf(ni) % v( nm * SP % MVSendSize(ni) ) )
    IF( SP % MVSendSize(ni) > 0 ) &
      CALL MPI_IRECV( RBuf(ni) % v, nm * SP % MVSendSize(ni), MPI_DOUBLE_PRECISION, &
          SP % MVNeigh(ni), 6012, ELMER_COMM_WORLD, RReq(ni), ierr )
  END DO
  DO ni = 1, nneigh
    q = SP % MVNeigh(ni)
    ns = SP % MVRecvSize(ni)
    ALLOCATE( SBuf(ni) % v( nm * ns ) )
    SBuf(ni) % v = 0.0_dp
    IF( ns <= 0 ) CYCLE
    RevInd => SP % VecIndices(q+1) % RevInd
    DO l = 1, ns
      i = RevInd(l)
      IF( i <= 0 ) CYCLE
      IF( MOD( i-1, s ) /= 0 ) CYCLE
      i = ( i - 1 ) / s + 1
      DO m = 1, nm
        SBuf(ni) % v( (m-1)*ns + l ) = C % ZV(i,m)
      END DO
    END DO
    CALL MPI_ISEND( SBuf(ni) % v, nm * ns, MPI_DOUBLE_PRECISION, &
        q, 6012, ELMER_COMM_WORLD, SReq(ni), ierr )
  END DO
  CALL MPI_Waitall( nneigh, RReq, MPI_STATUSES_IGNORE, ierr )
  CALL MPI_Waitall( nneigh, SReq, MPI_STATUSES_IGNORE, ierr )

  ! Count, then fill.
  ntr = 0
  DO i = 1, n
    ntr = ntr + COUNT( C % ZV(i,:) /= 0.0_dp ) * ( A % Rows(s*i+1) - A % Rows(s*i-s+1) )
  END DO
  DO ni = 1, nneigh
    P => SP % MVPack(ni)
    IF( SP % MVSendSize(ni) <= 0 ) CYCLE
    DO iseg = 1, P % nseg
      CurrIf => SP % IfMatrix( P % SegIf(iseg) )
      DO l = P % SegStart(iseg), P % SegStart(iseg+1) - 1
        j = P % Row(l)
        ntr = ntr + nm * ( CurrIf % Rows(j+1) - CurrIf % Rows(j) )
      END DO
    END DO
  END DO
  ALLOCATE( TrI(MAX(ntr,1)), TrK(MAX(ntr,1)) )
  IF( C % Cplx ) THEN
    ALLOCATE( TrCV(MAX(ntr,1)) )
  ELSE
    ALLOCATE( TrV(MAX(ntr,1)) )
  END IF

  ntr = 0
  DO i = 1, n
    DO m = 1, nm
      z = C % ZV(i,m)
      IF( z == 0.0_dp ) CYCLE
      IF( C % Cplx ) THEN
        DO l = A % Rows(2*i-1), A % Rows(2*i) - 1, 2
          cval = CMPLX( A % Values(l), -A % Values(l+1), KIND=dp )
          IF( cval == 0.0_dp ) CYCLE
          ntr = ntr + 1
          TrI(ntr) = ( A % Cols(l) + 1 ) / 2; TrK(ntr) = me*nm + m; TrCV(ntr) = z * cval
        END DO
      ELSE
        DO l = A % Rows(i), A % Rows(i+1) - 1
          val = A % Values(l)
          IF( val == 0.0_dp ) CYCLE
          ntr = ntr + 1
          TrI(ntr) = A % Cols(l); TrK(ntr) = me*nm + m; TrV(ntr) = z * val
        END DO
      END IF
    END DO
  END DO

  DO ni = 1, nneigh
    ns = SP % MVSendSize(ni)
    IF( ns <= 0 ) CYCLE
    q = SP % MVNeigh(ni)
    P => SP % MVPack(ni)
    DO iseg = 1, P % nseg
      CurrIf => SP % IfMatrix( P % SegIf(iseg) )
      IfL => SP % IfLCols( P % SegIf(iseg) )
      DO l = P % SegStart(iseg), P % SegStart(iseg+1) - 1
        j = P % Row(l)
        IF( CurrIf % RowOwner(j) == me ) CYCLE   ! as in the product
        IF( MOD( j-1, s ) /= 0 ) CYCLE
        DO m = 1, nm
          z = RBuf(ni) % v( (m-1)*ns + l )
          IF( z == 0.0_dp ) CYCLE
          DO k = CurrIf % Rows(j), CurrIf % Rows(j+1) - 1, s
            ColInd = IfL % IfVec(k)
            IF( ColInd <= 0 ) CYCLE
            IF( C % Cplx ) THEN
              cval = CMPLX( CurrIf % Values(k), -CurrIf % Values(k+1), KIND=dp )
              IF( cval == 0.0_dp ) CYCLE
              ntr = ntr + 1
              TrI(ntr) = ( ColInd + 1 ) / 2; TrK(ntr) = q*nm + m; TrCV(ntr) = z * cval
            ELSE
              val = CurrIf % Values(k)
              IF( val == 0.0_dp ) CYCLE
              ntr = ntr + 1
              TrI(ntr) = ColInd; TrK(ntr) = q*nm + m; TrV(ntr) = z * val
            END IF
          END DO
        END DO
      END DO
    END DO
  END DO
!----------------------------------------------------------------------
END SUBROUTINE SParCoarseZtA
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> Overlapping Schwarz with the local ILU: the subdomain is every dof of
!> the partition, the interface dofs owned by its neighbours included
!> (one more layer if the mesh was partitioned with a halo). Its matrix
!> holds the fully assembled entries between these dofs: the partition's
!> own contributions plus those the neighbours assembled, which they send
!> here for each entry whose row and column both belong to this partition.
!> Application: the owned residual is extended to the subdomain with one
!> halo exchange, the local ILU is solved, and either only the owned part
!> is kept (restricted, RAS) or the parts owned elsewhere are sent back
!> and summed at their owners (additive, ASM: symmetric with IC).
!----------------------------------------------------------------------
SUBROUTINE SParRASSetup( SourceMatrix, ParallelInfo, Solver, C, schw )
!----------------------------------------------------------------------
  TYPE(Matrix_t) :: SourceMatrix
  TYPE(ParallelInfo_t) :: ParallelInfo
  TYPE(Solver_t) :: Solver
  TYPE(SParCoarse_t), POINTER :: C
  INTEGER :: schw

  TYPE IBuf_t
    INTEGER, ALLOCATABLE :: v(:)
  END TYPE IBuf_t
  TYPE RBuf_t
    REAL(KIND=dp), ALLOCATABLE :: v(:)
  END TYPE RBuf_t
  TYPE(IBuf_t), ALLOCATABLE :: SI(:), RI(:)
  TYPE(RBuf_t), ALLOCATABLE :: SV(:), RV(:)
  TYPE(Matrix_t), POINTER :: AL
  TYPE(ValueList_t), POINTER :: Params
  INTEGER, POINTER :: NLi(:), NLj(:)
  INTEGER, ALLOCATABLE :: PIdx(:), GSorted(:), GPerm(:), SCnt(:), RCnt(:), Req(:)
  INTEGER :: nl, me, np, i, j, k, l, q, p, ii, jj, ierr, ILUn, ndrop, nnz, nown, nadd
  INTEGER, ALLOCATABLE :: RowCnt(:)
  REAL(KIND=dp) :: tol, tt, val
  CHARACTER(:), ALLOCATABLE :: str
  LOGICAL :: Found, UseILUT, Stat

  tt = RealTime()
  Params => Solver % Values
  me = ParEnv % MyPE
  nl = SourceMatrix % NumberOfRows

  ! The same local factorization as the block-Jacobi one would use.
  str = ListGetString( Params, 'Linear System Preconditioning', Found )
  UseILUT = .FALSE.; ILUn = 0; tol = 0.0_dp
  IF( str == 'ilut' ) THEN
    UseILUT = .TRUE.
    tol = ListGetCReal( Params, 'Linear System ILUT Tolerance', Found )
  ELSE IF( SEQL( str, 'ilu' ) ) THEN
    ILUn = ListGetInteger( Params, 'Linear System ILU Order', Found )
    IF( .NOT. Found .AND. LEN(str) >= 4 ) ILUn = ICHAR(str(4:4)) - ICHAR('0')
    IF( ILUn < 0 .OR. ILUn > 9 ) ILUn = 0
  ELSE
    CALL Warn( 'SParRASSetup', 'Schwarz needs ILU(n) or ILUT preconditioning, ignoring it.' )
    RETURN
  END IF

  ! Partners: every partition sharing a dof with this one.
  ALLOCATE( PIdx(0:ParEnv % PEs-1) )
  PIdx = 0; np = 0
  DO i = 1, nl
    NLi => ParallelInfo % NeighbourList(i) % Neighbours
    DO k = 1, SIZE( NLi )
      q = NLi(k)
      IF( q /= me .AND. PIdx(q) == 0 ) THEN
        np = np + 1; PIdx(q) = np
      END IF
    END DO
  END DO
  C % np = np
  ALLOCATE( C % Part(np), C % Req(2*np), Req(2*np) )
  DO q = 0, ParEnv % PEs-1
    IF( PIdx(q) > 0 ) C % Part( PIdx(q) ) = q
  END DO

  ! This partition's contributions to the entries the partners hold too.
  ALLOCATE( SCnt(np), RCnt(np), SI(np), RI(np), SV(np), RV(np) )
  SCnt = 0
  DO k = 1, 2
    IF( k == 2 ) THEN
      DO p = 1, np
        ALLOCATE( SI(p) % v( MAX(1,2*SCnt(p)) ), SV(p) % v( MAX(1,SCnt(p)) ) )
      END DO
      SCnt = 0
    END IF
    DO i = 1, nl
      NLi => ParallelInfo % NeighbourList(i) % Neighbours
      IF( SIZE(NLi) <= 1 ) CYCLE
      DO l = SourceMatrix % Rows(i), SourceMatrix % Rows(i+1)-1
        val = SourceMatrix % Values(l)
        ! Complex: the zeros too, so that the union keeps whole 2x2 blocks,
        ! which the complex ILU reads in pairs.
        IF( val == 0.0_dp .AND. .NOT. C % Cplx ) CYCLE
        j = SourceMatrix % Cols(l)
        NLj => ParallelInfo % NeighbourList(j) % Neighbours
        IF( SIZE(NLj) <= 1 ) CYCLE
        DO ii = 1, SIZE(NLi)
          q = NLi(ii)
          IF( q == me ) CYCLE
          IF( .NOT. ANY( NLj == q ) ) CYCLE
          p = PIdx(q)
          SCnt(p) = SCnt(p) + 1
          IF( k == 2 ) THEN
            SI(p) % v( 2*SCnt(p)-1 ) = ParallelInfo % GlobalDOFs(i)
            SI(p) % v( 2*SCnt(p)   ) = ParallelInfo % GlobalDOFs(j)
            SV(p) % v( SCnt(p) ) = val
          END IF
        END DO
      END DO
    END DO
  END DO

  DO p = 1, np
    CALL MPI_IRECV( RCnt(p), 1, MPI_INTEGER, C % Part(p), 6013, ELMER_COMM_WORLD, Req(p), ierr )
    CALL MPI_ISEND( SCnt(p), 1, MPI_INTEGER, C % Part(p), 6013, ELMER_COMM_WORLD, Req(np+p), ierr )
  END DO
  CALL MPI_Waitall( 2*np, Req, MPI_STATUSES_IGNORE, ierr )
  DO p = 1, np
    ALLOCATE( RI(p) % v( MAX(1,2*RCnt(p)) ), RV(p) % v( MAX(1,RCnt(p)) ) )
  END DO
  DO p = 1, np
    CALL MPI_IRECV( RI(p) % v, 2*RCnt(p), MPI_INTEGER, C % Part(p), 6014, ELMER_COMM_WORLD, Req(p), ierr )
    CALL MPI_ISEND( SI(p) % v, 2*SCnt(p), MPI_INTEGER, C % Part(p), 6014, ELMER_COMM_WORLD, Req(np+p), ierr )
  END DO
  CALL MPI_Waitall( 2*np, Req, MPI_STATUSES_IGNORE, ierr )
  DO p = 1, np
    CALL MPI_IRECV( RV(p) % v, RCnt(p), MPI_DOUBLE_PRECISION, C % Part(p), 6015, ELMER_COMM_WORLD, Req(p), ierr )
    CALL MPI_ISEND( SV(p) % v, SCnt(p), MPI_DOUBLE_PRECISION, C % Part(p), 6015, ELMER_COMM_WORLD, Req(np+p), ierr )
  END DO
  CALL MPI_Waitall( 2*np, Req, MPI_STATUSES_IGNORE, ierr )

  ! The local matrix: own contributions plus the received ones, on the
  ! union of the two patterns (the neighbours may couple two dofs of this
  ! partition that none of its own elements does).
  ALLOCATE( GSorted(nl), GPerm(nl) )
  GSorted = ParallelInfo % GlobalDOFs(1:nl)
  DO i = 1, nl
    GPerm(i) = i
  END DO
  CALL SortI( nl, GSorted, GPerm )

  ! Received entries to local (row, col), -1 if not local here.
  ndrop = 0
  ALLOCATE( RowCnt(nl) )
  RowCnt = SourceMatrix % Rows(2:nl+1) - SourceMatrix % Rows(1:nl)
  DO p = 1, np
    DO k = 1, RCnt(p)
      ii = SearchI( nl, GSorted, RI(p) % v(2*k-1) )
      jj = SearchI( nl, GSorted, RI(p) % v(2*k) )
      IF( ii <= 0 .OR. jj <= 0 ) THEN
        ndrop = ndrop + 1
        RI(p) % v(2*k-1) = -1
        CYCLE
      END IF
      RI(p) % v(2*k-1) = GPerm(ii); RI(p) % v(2*k) = GPerm(jj)
      RowCnt( GPerm(ii) ) = RowCnt( GPerm(ii) ) + 1
    END DO
  END DO

  AL => AllocateMatrix()
  C % AL => AL
  AL % FORMAT = MATRIX_CRS
  AL % NumberOfRows = nl
  ALLOCATE( AL % Rows(nl+1), AL % Diag(nl) )
  AL % Rows(1) = 1
  DO i = 1, nl
    AL % Rows(i+1) = AL % Rows(i) + RowCnt(i)
  END DO
  nnz = AL % Rows(nl+1) - 1
  ALLOCATE( AL % Cols(nnz), AL % Values(nnz) )
  RowCnt = 0
  DO i = 1, nl
    DO l = SourceMatrix % Rows(i), SourceMatrix % Rows(i+1)-1
      k = AL % Rows(i) + RowCnt(i)
      AL % Cols(k) = SourceMatrix % Cols(l); AL % Values(k) = SourceMatrix % Values(l)
      RowCnt(i) = RowCnt(i) + 1
    END DO
  END DO
  DO p = 1, np
    DO k = 1, RCnt(p)
      i = RI(p) % v(2*k-1)
      IF( i <= 0 ) CYCLE
      l = AL % Rows(i) + RowCnt(i)
      AL % Cols(l) = RI(p) % v(2*k); AL % Values(l) = RV(p) % v(k)
      RowCnt(i) = RowCnt(i) + 1
    END DO
  END DO

  ! Sort each row by column, sum the duplicates, compress.
  nnz = 0
  DO i = 1, nl
    l = AL % Rows(i)
    k = AL % Rows(i+1) - 1
    AL % Rows(i) = nnz + 1
    DO ii = l+1, k
      jj = AL % Cols(ii); val = AL % Values(ii)
      q = ii - 1
      DO WHILE( q >= l )
        IF( AL % Cols(q) <= jj ) EXIT
        AL % Cols(q+1) = AL % Cols(q); AL % Values(q+1) = AL % Values(q)
        q = q - 1
      END DO
      AL % Cols(q+1) = jj; AL % Values(q+1) = val
    END DO
    DO ii = l, k
      IF( nnz >= AL % Rows(i) ) THEN
        IF( AL % Cols(nnz) == AL % Cols(ii) ) THEN
          AL % Values(nnz) = AL % Values(nnz) + AL % Values(ii)
          CYCLE
        END IF
      END IF
      nnz = nnz + 1
      AL % Cols(nnz) = AL % Cols(ii); AL % Values(nnz) = AL % Values(ii)
    END DO
  END DO
  AL % Rows(nl+1) = nnz + 1
  DO i = 1, nl
    AL % Diag(i) = 0
    DO l = AL % Rows(i), AL % Rows(i+1)-1
      IF( AL % Cols(l) == i ) AL % Diag(i) = l
    END DO
    IF( AL % Diag(i) == 0 ) CALL Fatal( 'SParRASSetup', 'No diagonal entry in row '//I2S(i) )
  END DO
  AL % Ordered = .TRUE.
  AL % Cholesky = ListGetLogical( Params, 'Linear System Symmetric ILU', Found )
  nadd = nnz - SIZE( SourceMatrix % Values )

  ! A row nobody assembled anything to.
  DO i = 1, nl
    IF( ALL( AL % Values( AL % Rows(i):AL % Rows(i+1)-1 ) == 0.0_dp ) ) &
        AL % Values( AL % Diag(i) ) = 1.0_dp
  END DO

  ! Owned numbering and the halo exchange lists, in global dof order.
  ALLOCATE( C % LocOwn(nl) )
  nown = 0
  DO i = 1, nl
    IF( ParallelInfo % NeighbourList(i) % Neighbours(1) == me ) THEN
      nown = nown + 1; C % LocOwn(i) = nown
    ELSE
      C % LocOwn(i) = 0
    END IF
  END DO

  ALLOCATE( C % SPtr(np+1), C % RPtr(np+1) )
  SCnt = 0; RCnt = 0
  DO k = 1, 2
    IF( k == 2 ) THEN
      C % SPtr(1) = 1; C % RPtr(1) = 1
      DO p = 1, np
        C % SPtr(p+1) = C % SPtr(p) + SCnt(p)
        C % RPtr(p+1) = C % RPtr(p) + RCnt(p)
      END DO
      ALLOCATE( C % SIdx( MAX(1,C % SPtr(np+1)-1) ), C % RIdx( MAX(1,C % RPtr(np+1)-1) ) )
      ALLOCATE( C % SBuf( MAX(1,C % SPtr(np+1)-1) ), C % RBuf( MAX(1,C % RPtr(np+1)-1) ) )
      SCnt = 0; RCnt = 0
    END IF
    DO ii = 1, nl
      i = GPerm(ii)
      NLi => ParallelInfo % NeighbourList(i) % Neighbours
      IF( NLi(1) == me ) THEN
        DO jj = 2, SIZE(NLi)
          p = PIdx( NLi(jj) )
          IF( k == 2 ) C % SIdx( C % SPtr(p) + SCnt(p) ) = C % LocOwn(i)
          SCnt(p) = SCnt(p) + 1
        END DO
      ELSE
        p = PIdx( NLi(1) )
        IF( k == 2 ) C % RIdx( C % RPtr(p) + RCnt(p) ) = i
        RCnt(p) = RCnt(p) + 1
      END IF
    END DO
  END DO

  C % nl = nl
  ALLOCATE( C % bl(nl) )

  IF( C % Cplx ) THEN
    IF( UseILUT ) THEN
      Stat = CRS_ComplexILUT( AL, tol )
    ELSE
      Stat = CRS_ComplexIncompleteLU( AL, ILUn, Params )
    END IF
  ELSE IF( UseILUT ) THEN
    Stat = CRS_ILUT( AL, tol )
  ELSE
    Stat = CRS_IncompleteLU( AL, ILUn, Params )
  END IF
  C % Schwarz = schw

  CALL MPI_ALLREDUCE( MPI_IN_PLACE, ndrop, 1, MPI_INTEGER, MPI_SUM, SParCoarseComm(), ierr )
  CALL MPI_ALLREDUCE( MPI_IN_PLACE, nadd, 1, MPI_INTEGER, MPI_SUM, SParCoarseComm(), ierr )
  WRITE( Message,'(A,I0,A,I0,A,I0,A,ES10.3,A)') 'Schwarz (', schw, '), local dofs: ', nl, &
      ' (owned ', nown, '), setup (s): ', RealTime() - tt, ''
  CALL Info( 'SParRASSetup', Message, Level=6 )
  CALL Info( 'SParRASSetup', 'Entries added to the local pattern: '//I2S(nadd), Level=7 )
  IF( ndrop > 0 ) CALL Warn( 'SParRASSetup', 'Entries dropped, not local: '//I2S(ndrop) )
!----------------------------------------------------------------------
END SUBROUTINE SParRASSetup
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> x = M^-1 b with the overlapping Schwarz of SParRASSetup. Complex systems
!> come in as their interleaved real view: the exchange is the same, only
!> the local solve is complex.
!----------------------------------------------------------------------
SUBROUTINE SParRASApply( C, x, b )
!----------------------------------------------------------------------
  TYPE(SParCoarse_t), POINTER :: C
  REAL(KIND=dp) :: x(*), b(*)
  INTEGER :: i, k, p, np, ns, nr, ierr
  COMPLEX(KIND=dp), POINTER CONTIG :: blc(:)

  np = C % np
  DO i = 1, C % nl
    IF( C % LocOwn(i) > 0 ) C % bl(i) = b( C % LocOwn(i) )
  END DO

  ! Owned values out to the sharers, the rest in from their owners.
  DO p = 1, np
    C % Req(p) = MPI_REQUEST_NULL; C % Req(np+p) = MPI_REQUEST_NULL
    nr = C % RPtr(p+1) - C % RPtr(p)
    IF( nr > 0 ) CALL MPI_IRECV( C % RBuf( C % RPtr(p) ), nr, MPI_DOUBLE_PRECISION, &
        C % Part(p), 6016, ELMER_COMM_WORLD, C % Req(p), ierr )
  END DO
  DO p = 1, np
    ns = C % SPtr(p+1) - C % SPtr(p)
    IF( ns <= 0 ) CYCLE
    DO k = C % SPtr(p), C % SPtr(p+1)-1
      C % SBuf(k) = b( C % SIdx(k) )
    END DO
    CALL MPI_ISEND( C % SBuf( C % SPtr(p) ), ns, MPI_DOUBLE_PRECISION, &
        C % Part(p), 6016, ELMER_COMM_WORLD, C % Req(np+p), ierr )
  END DO
  CALL MPI_Waitall( 2*np, C % Req, MPI_STATUSES_IGNORE, ierr )
  DO k = 1, C % RPtr(np+1)-1
    C % bl( C % RIdx(k) ) = C % RBuf(k)
  END DO

  IF( C % Cplx ) THEN
    CALL C_F_POINTER( C_LOC( C % bl(1) ), blc, [C % nl/2] )
    CALL CRS_ComplexLUSolve( C % nl/2, C % AL, blc )
  ELSE
    CALL CRS_LUSolve( C % nl, C % AL, C % bl )
  END IF

  DO i = 1, C % nl
    IF( C % LocOwn(i) > 0 ) x( C % LocOwn(i) ) = C % bl(i)
  END DO
  IF( C % Schwarz /= 2 ) RETURN

  ! Additive: the parts solved for dofs owned elsewhere go to their owners.
  DO p = 1, np
    C % Req(p) = MPI_REQUEST_NULL; C % Req(np+p) = MPI_REQUEST_NULL
    ns = C % SPtr(p+1) - C % SPtr(p)
    IF( ns > 0 ) CALL MPI_IRECV( C % SBuf( C % SPtr(p) ), ns, MPI_DOUBLE_PRECISION, &
        C % Part(p), 6017, ELMER_COMM_WORLD, C % Req(p), ierr )
  END DO
  DO p = 1, np
    nr = C % RPtr(p+1) - C % RPtr(p)
    IF( nr <= 0 ) CYCLE
    DO k = C % RPtr(p), C % RPtr(p+1)-1
      C % RBuf(k) = C % bl( C % RIdx(k) )
    END DO
    CALL MPI_ISEND( C % RBuf( C % RPtr(p) ), nr, MPI_DOUBLE_PRECISION, &
        C % Part(p), 6017, ELMER_COMM_WORLD, C % Req(np+p), ierr )
  END DO
  CALL MPI_Waitall( 2*np, C % Req, MPI_STATUSES_IGNORE, ierr )
  DO k = 1, C % SPtr(np+1)-1
    x( C % SIdx(k) ) = x( C % SIdx(k) ) + C % SBuf(k)
  END DO
!----------------------------------------------------------------------
END SUBROUTINE SParRASApply
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> The communicator of the inner products.
!----------------------------------------------------------------------
FUNCTION SParCoarseComm() RESULT( comm )
  INTEGER :: comm
  comm = ParEnv % ActiveComm
  IF( COUNT( ParEnv % Active ) <= 0 ) comm = ELMER_COMM_WORLD
END FUNCTION SParCoarseComm


!----------------------------------------------------------------------
!> The interface half of SParMatrixVectorVals: the neighbours' partial
!> products against u are left in SP % MVRecvBuf, one buffer per neighbour,
!> instead of being summed into a vector.
!----------------------------------------------------------------------
SUBROUTINE SParIfExchange( SP, u )
!----------------------------------------------------------------------
  TYPE(SplittedMatrixT), POINTER :: SP
  REAL(KIND=dp) :: u(:)

  INTEGER :: j, k, l, ni, nj, i, iseg, nneigh, ColInd, ierr
  TYPE(IfVecT),       POINTER :: IfV
  TYPE(IfLColsT),     POINTER :: IfL
  TYPE(BasicMatrix_t),POINTER :: CurrIf
  TYPE(MVPackT),      POINTER :: P

  nneigh = SIZE(SP % MVNeigh)

  DO ni = 1, nneigh
    SP % MVRequests(ni) = MPI_REQUEST_NULL
    SP % MVSendRequests(ni) = MPI_REQUEST_NULL
    IF ( SP % MVRecvSize(ni) > 0 ) THEN
      CALL MPI_IRECV( SP % MVRecvBuf(ni) % rbuf, SP % MVRecvSize(ni), &
          MPI_DOUBLE_PRECISION, SP % MVNeigh(ni), 6011, &
          ELMER_COMM_WORLD, SP % MVRequests(ni), ierr )
    END IF
  END DO

  DO ni = 1, nneigh
    i      = SP % MVNeigh(ni) + 1
    CurrIf => SP % IfMatrix(i)
    IF ( CurrIf % NumberOfRows == 0 ) CYCLE
    IfV    => SP % IfVecs(i)
    IfL    => SP % IfLCols(i)
    DO j = 1, CurrIf % NumberOfRows
      IfV % IfVec(j) = 0.0_dp
      IF ( CurrIf % RowOwner(j) /= ParEnv % MyPE ) THEN
        DO k = CurrIf % Rows(j), CurrIf % Rows(j+1) - 1
          ColInd = IfL % IfVec(k)
          IF ( ColInd > 0 ) IfV % IfVec(j) = IfV % IfVec(j) + CurrIf % Values(k) * u(ColInd)
        END DO
      END IF
    END DO
  END DO

  DO nj = 1, nneigh
    IF ( SP % MVSendSize(nj) > 0 ) THEN
      P => SP % MVPack(nj)
      DO iseg = 1, P % nseg
        IfV => SP % IfVecs( P % SegIf(iseg) )
        DO l = P % SegStart(iseg), P % SegStart(iseg+1) - 1
          SP % MVSendBuf(nj) % rbuf(l) = IfV % IfVec( P % Row(l) )
        END DO
      END DO
      CALL MPI_ISEND( SP % MVSendBuf(nj) % rbuf, SP % MVSendSize(nj), &
          MPI_DOUBLE_PRECISION, SP % MVNeigh(nj), 6011, ELMER_COMM_WORLD, &
          SP % MVSendRequests(nj), ierr )
    END IF
  END DO

  CALL MPI_Waitall( nneigh, SP % MVRequests, MPI_STATUSES_IGNORE, ierr )
  CALL MPI_Waitall( nneigh, SP % MVSendRequests, MPI_STATUSES_IGNORE, ierr )
!----------------------------------------------------------------------
END SUBROUTINE SParIfExchange
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> SParIfExchange for a complex u: the scalar walk of SParCMatrixVector
!> over the odd interface rows, the products left in SP % MVRecvBuf as
!> interleaved reals. Reads the scalar values, not the block view, which
!> may be stale at setup.
!----------------------------------------------------------------------
SUBROUTINE SParIfExchangeC( SP, u )
!----------------------------------------------------------------------
  TYPE(SplittedMatrixT), POINTER :: SP
  COMPLEX(KIND=dp) :: u(:)

  INTEGER :: j, k, l, ni, nj, i, iseg, nneigh, ColInd, ierr
  COMPLEX(KIND=dp) :: a
  TYPE(IfVecT),       POINTER :: IfV
  TYPE(IfLColsT),     POINTER :: IfL
  TYPE(BasicMatrix_t),POINTER :: CurrIf
  TYPE(MVPackT),      POINTER :: P

  nneigh = SIZE(SP % MVNeigh)

  DO ni = 1, nneigh
    SP % MVRequests(ni) = MPI_REQUEST_NULL
    SP % MVSendRequests(ni) = MPI_REQUEST_NULL
    IF ( SP % MVRecvSize(ni) > 0 ) THEN
      CALL MPI_IRECV( SP % MVRecvBuf(ni) % rbuf, SP % MVRecvSize(ni), &
          MPI_DOUBLE_PRECISION, SP % MVNeigh(ni), 6011, &
          ELMER_COMM_WORLD, SP % MVRequests(ni), ierr )
    END IF
  END DO

  DO ni = 1, nneigh
    i      = SP % MVNeigh(ni) + 1
    CurrIf => SP % IfMatrix(i)
    IF ( CurrIf % NumberOfRows == 0 ) CYCLE
    IfV    => SP % IfVecs(i)
    IfL    => SP % IfLCols(i)
    DO j = 1, CurrIf % NumberOfRows / 2
      a = CMPLX( 0.0_dp, 0.0_dp, KIND=dp )
      IF ( CurrIf % RowOwner(2*j-1) /= ParEnv % MyPE ) THEN
        DO k = CurrIf % Rows(2*j-1), CurrIf % Rows(2*j)-1, 2
          ColInd = IfL % IfVec(k)
          IF ( ColInd > 0 ) a = a + CMPLX( CurrIf % Values(k), &
              -CurrIf % Values(k+1), KIND=dp ) * u( (ColInd+1)/2 )
        END DO
      END IF
      IfV % IfVec(2*j-1) = REAL( a, KIND=dp )
      IfV % IfVec(2*j  ) = AIMAG( a )
    END DO
  END DO

  DO nj = 1, nneigh
    IF ( SP % MVSendSize(nj) > 0 ) THEN
      P => SP % MVPack(nj)
      DO iseg = 1, P % nseg
        IfV => SP % IfVecs( P % SegIf(iseg) )
        DO l = P % SegStart(iseg), P % SegStart(iseg+1) - 1
          SP % MVSendBuf(nj) % rbuf(l) = IfV % IfVec( P % Row(l) )
        END DO
      END DO
      CALL MPI_ISEND( SP % MVSendBuf(nj) % rbuf, SP % MVSendSize(nj), &
          MPI_DOUBLE_PRECISION, SP % MVNeigh(nj), 6011, ELMER_COMM_WORLD, &
          SP % MVSendRequests(nj), ierr )
    END IF
  END DO

  CALL MPI_Waitall( nneigh, SP % MVRequests, MPI_STATUSES_IGNORE, ierr )
  CALL MPI_Waitall( nneigh, SP % MVSendRequests, MPI_STATUSES_IGNORE, ierr )
!----------------------------------------------------------------------
END SUBROUTINE SParIfExchangeC
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> Two-level preconditioner: the local one (none/diagonal/ILU) plus the
!> coarse correction set up by SParBJSetup. u = M^-1 v.
!----------------------------------------------------------------------
SUBROUTINE SParCoarsePrecond( u, v, ipar )
!----------------------------------------------------------------------
  REAL(KIND=dp), DIMENSION(*) :: u, v
  INTEGER, DIMENSION(*) :: ipar

  TYPE(SParCoarse_t), POINTER :: C
  INTEGER :: i, l, n, lstat, ierr

  C => CurrCoarse
  n = C % n

  CALL LocalPrec( u, v )

  IF( C % Mode == 1 ) CALL MoreSteps()

  IF( C % nc > 0 ) THEN
    C % y = 0.0_dp
    CALL SParCoarseRestrict( C, v )
    IF( C % Mode == 2 ) THEN
      ! A-DEF2 with Z^T (v - A u) = Z^T v - W u: no parallel product.
      DO i = 1, n
        DO l = C % AZRows(i), C % AZRows(i+1) - 1
          C % y( C % AZCols(l) ) = C % y( C % AZCols(l) ) - C % AZVals(l) * u(i)
        END DO
      END DO
    END IF
    CALL MPI_ALLREDUCE( MPI_IN_PLACE, C % y, C % nc, MPI_DOUBLE_PRECISION, &
        MPI_SUM, SParCoarseComm(), ierr )
    CALL DGETRS( 'N', C % nc, 1, C % E, C % nc, C % Piv, C % y, C % nc, lstat )
    CALL SParCoarseProlong( C, u )
  END IF

  IF( C % Mode /= 1 ) CALL MoreSteps()

CONTAINS

  ! The local preconditioner the coarse correction wraps: x = M^-1 b.
  SUBROUTINE LocalPrec( x, b )
    REAL(KIND=dp), DIMENSION(*) :: x, b
    IF( C % Schwarz > 0 ) THEN
      CALL SParRASApply( C, x, b )
      RETURN
    END IF
    SELECT CASE( ParHookPrecBase )
    CASE( 1 )
      CALL CRS_DiagPrecondition( x, b, ipar )
    CASE( 2 )
      CALL CRS_LUPrecondition( x, b, ipar )
    CASE DEFAULT
      x(1:n) = b(1:n)
    END SELECT
  END SUBROUTINE LocalPrec

  ! u += M^-1 (v - A u), Steps-1 times.
  SUBROUTINE MoreSteps()
    INTEGER :: k
    DO k = 2, C % Steps
      CALL SParMatrixVector( u, C % t, ipar )
      C % t(1:n) = v(1:n) - C % t(1:n)
      CALL LocalPrec( C % w, C % t )
      u(1:n) = u(1:n) + C % w(1:n)
    END DO
  END SUBROUTINE MoreSteps

!----------------------------------------------------------------------
END SUBROUTINE SParCoarsePrecond
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> x := x + Z E^-1 Z^T (b - A x), after which Z^T (b - A x) = 0.
!----------------------------------------------------------------------
SUBROUTINE SParCoarseInitialGuess( C, x, b )
!----------------------------------------------------------------------
  TYPE(SParCoarse_t), POINTER :: C
  REAL(KIND=dp) :: x(:), b(:)
  INTEGER :: i, k, n, lstat, ierr, ipar(1)

  n = C % n
  CALL SParMatrixVector( x, C % t, ipar )
  DO i = 1, n
    C % t(i) = b(i) - C % t(i)
  END DO
  C % y = 0.0_dp
  CALL SParCoarseRestrict( C, C % t )
  CALL MPI_ALLREDUCE( MPI_IN_PLACE, C % y, C % nc, MPI_DOUBLE_PRECISION, &
      MPI_SUM, SParCoarseComm(), ierr )
  CALL DGETRS( 'N', C % nc, 1, C % E, C % nc, C % Piv, C % y, C % nc, lstat )
  CALL SParCoarseProlong( C, x )
!----------------------------------------------------------------------
END SUBROUTINE SParCoarseInitialGuess
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> C % y += Z^T r, this partition's part of it.
!----------------------------------------------------------------------
SUBROUTINE SParCoarseRestrict( C, r )
  TYPE(SParCoarse_t), POINTER :: C
  REAL(KIND=dp) :: r(*)
  INTEGER :: m
  DO m = 1, C % nm
    C % y( C % Off + m ) = C % y( C % Off + m ) + SUM( C % ZV(:,m) * r(1:C % n) )
  END DO
END SUBROUTINE SParCoarseRestrict


!----------------------------------------------------------------------
!> u += Z C % y, on this partition's rows.
!----------------------------------------------------------------------
SUBROUTINE SParCoarseProlong( C, u )
  TYPE(SParCoarse_t), POINTER :: C
  REAL(KIND=dp) :: u(*)
  INTEGER :: m
  DO m = 1, C % nm
    u(1:C % n) = u(1:C % n) + C % y( C % Off + m ) * C % ZV(:,m)
  END DO
END SUBROUTINE SParCoarseProlong


!----------------------------------------------------------------------
!> SParCoarsePrecond for complex systems. Z is real, so restriction and
!> prolongation take no conjugate whichever inner product the Krylov
!> method uses.
!----------------------------------------------------------------------
SUBROUTINE SParCoarsePrecondC( u, v, ipar )
!----------------------------------------------------------------------
  COMPLEX(KIND=dp), DIMENSION(*), TARGET :: u, v
  INTEGER, DIMENSION(*) :: ipar

  TYPE(SParCoarse_t), POINTER :: C
  INTEGER :: i, l, n, lstat, ierr

  C => CurrCoarse
  n = C % n

  CALL LocalPrec( u, v )

  IF( C % Mode == 1 ) CALL MoreSteps()

  IF( C % nc > 0 ) THEN
    C % cy = 0.0_dp
    CALL SParCoarseRestrictC( C, v )
    IF( C % Mode == 2 ) THEN
      DO i = 1, n
        DO l = C % AZRows(i), C % AZRows(i+1) - 1
          C % cy( C % AZCols(l) ) = C % cy( C % AZCols(l) ) - C % AZCVals(l) * u(i)
        END DO
      END DO
    END IF
    CALL MPI_ALLREDUCE( MPI_IN_PLACE, C % cy, C % nc, MPI_DOUBLE_COMPLEX, &
        MPI_SUM, SParCoarseComm(), ierr )
    CALL ZGETRS( 'N', C % nc, 1, C % CE, C % nc, C % Piv, C % cy, C % nc, lstat )
    CALL SParCoarseProlongC( C, u )
  END IF

  IF( C % Mode /= 1 ) CALL MoreSteps()

CONTAINS

  SUBROUTINE LocalPrec( x, b )
    COMPLEX(KIND=dp), DIMENSION(*), TARGET :: x, b
    REAL(KIND=dp), POINTER CONTIG :: xr(:), br(:)
    IF( C % Schwarz > 0 ) THEN
      CALL C_F_POINTER( C_LOC( x(1) ), xr, [2*n] )
      CALL C_F_POINTER( C_LOC( b(1) ), br, [2*n] )
      CALL SParRASApply( C, xr, br )
      RETURN
    END IF
    SELECT CASE( ParHookPrecBase )
    CASE( 1 )
      CALL CRS_ComplexDiagPrecondition( x, b, ipar )
    CASE( 2 )
      CALL CRS_ComplexLUPrecondition( x, b, ipar )
    CASE DEFAULT
      x(1:n) = b(1:n)
    END SELECT
  END SUBROUTINE LocalPrec

  SUBROUTINE MoreSteps()
    INTEGER :: k
    DO k = 2, C % Steps
      CALL SParCMatrixVector( u, C % ct, ipar )
      C % ct(1:n) = v(1:n) - C % ct(1:n)
      CALL LocalPrec( C % cw, C % ct )
      u(1:n) = u(1:n) + C % cw(1:n)
    END DO
  END SUBROUTINE MoreSteps

!----------------------------------------------------------------------
END SUBROUTINE SParCoarsePrecondC
!----------------------------------------------------------------------


!----------------------------------------------------------------------
!> SParCoarseInitialGuess for complex systems, x and b in their
!> interleaved real form. The block views the product reads must be
!> current: IterSolver refreshes them only after this.
!----------------------------------------------------------------------
SUBROUTINE SParCoarseInitialGuessC( C, x, b )
!----------------------------------------------------------------------
  TYPE(SParCoarse_t), POINTER :: C
  REAL(KIND=dp), TARGET :: x(:), b(:)
  COMPLEX(KIND=dp), POINTER CONTIG :: xc(:), bc(:)
  INTEGER :: n, lstat, ierr, ipar(1)

  n = C % n
  CALL C_F_POINTER( C_LOC( x(1) ), xc, [n] )
  CALL C_F_POINTER( C_LOC( b(1) ), bc, [n] )
  CALL SParCMatrixVector( xc, C % ct, ipar )
  C % ct(1:n) = bc(1:n) - C % ct(1:n)
  C % cy = 0.0_dp
  CALL SParCoarseRestrictC( C, C % ct )
  CALL MPI_ALLREDUCE( MPI_IN_PLACE, C % cy, C % nc, MPI_DOUBLE_COMPLEX, &
      MPI_SUM, SParCoarseComm(), ierr )
  CALL ZGETRS( 'N', C % nc, 1, C % CE, C % nc, C % Piv, C % cy, C % nc, lstat )
  CALL SParCoarseProlongC( C, xc )
!----------------------------------------------------------------------
END SUBROUTINE SParCoarseInitialGuessC
!----------------------------------------------------------------------


SUBROUTINE SParCoarseRestrictC( C, r )
  TYPE(SParCoarse_t), POINTER :: C
  COMPLEX(KIND=dp) :: r(*)
  INTEGER :: m
  DO m = 1, C % nm
    C % cy( C % Off + m ) = C % cy( C % Off + m ) + SUM( C % ZV(:,m) * r(1:C % n) )
  END DO
END SUBROUTINE SParCoarseRestrictC


SUBROUTINE SParCoarseProlongC( C, u )
  TYPE(SParCoarse_t), POINTER :: C
  COMPLEX(KIND=dp) :: u(*)
  INTEGER :: m
  DO m = 1, C % nm
    u(1:C % n) = u(1:C % n) + C % cy( C % Off + m ) * C % ZV(:,m)
  END DO
END SUBROUTINE SParCoarseProlongC


!----------------------------------------------------------------------
SUBROUTINE SParCoarseFree( Coarse )
!----------------------------------------------------------------------
  TYPE(SParCoarse_t), POINTER :: Coarse
  IF( .NOT. ASSOCIATED( Coarse ) ) RETURN
  IF( ASSOCIATED( Coarse % AL ) ) THEN
    ASSOCIATE( AL => Coarse % AL )
      IF( ASSOCIATED( AL % ILUValues ) ) DEALLOCATE( AL % ILUValues )
      IF( ASSOCIATED( AL % ILUValues4 ) ) DEALLOCATE( AL % ILUValues4 )
      IF( ALLOCATED(AL % ILUSplit) ) DEALLOCATE(AL % ILUSplit)
      IF( ALLOCATED( AL % ILUBlocks ) ) DEALLOCATE( AL % ILUBlocks )
      IF( ASSOCIATED( AL % CILUValues ) ) DEALLOCATE( AL % CILUValues )
      IF( ASSOCIATED( AL % CILUValues4 ) ) DEALLOCATE( AL % CILUValues4 )
      IF( ASSOCIATED( AL % ILURows ) .AND. .NOT. ASSOCIATED( AL % ILURows, AL % Rows ) ) &
          DEALLOCATE( AL % ILURows )
      IF( ASSOCIATED( AL % ILUCols ) .AND. .NOT. ASSOCIATED( AL % ILUCols, AL % Cols ) ) &
          DEALLOCATE( AL % ILUCols )
      IF( ASSOCIATED( AL % ILUDiag ) .AND. .NOT. ASSOCIATED( AL % ILUDiag, AL % Diag ) ) &
          DEALLOCATE( AL % ILUDiag )
      DEALLOCATE( AL % Rows, AL % Cols, AL % Diag, AL % Values )
    END ASSOCIATE
    DEALLOCATE( Coarse % AL )
  END IF
  DEALLOCATE( Coarse )   ! allocatable components go with it
  Coarse => NULL()
END SUBROUTINE SParCoarseFree
!----------------------------------------------------------------------


END MODULE SParIterSolve

!> \}

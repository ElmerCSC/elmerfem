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

!------------------------------------------------------------------------------
!> Buffered sends without the MPI attached buffer.
!>
!> ElmerBsend takes the arguments of MPI_BSEND and has its semantics: it
!> returns as soon as the message is copied, and messages keep their order.
!> The copy goes to a block of its own, sent with MPI_ISEND and freed once
!> the send has completed, instead of to the single buffer of
!> MPI_BUFFER_ATTACH. So there is no buffer size to guess (callers had to,
!> and those that did not lived off whatever others had attached), no
!> integer overflow of that size at large rank counts, and no wait for all
!> pending sends whenever the buffer is resized.
!>
!> Completed sends are reaped on each call, and ElmerBsendFlush completes
!> the rest; ParEnvFinalize calls it before MPI_FINALIZE.
!>
!> ElmerBsend is an external procedure on purpose: like MPI_BSEND through
!> mpif.h it takes a buffer of any type, which a module procedure could not.
!------------------------------------------------------------------------------
MODULE ElmerBsendPool

#if defined(ELMER_HAVE_MPI_MODULE)
  USE mpi
#endif
  IMPLICIT NONE
#if defined(ELMER_HAVE_MPIF_HEADER)
  INCLUDE "mpif.h"
#endif

  TYPE BsendBlock_t
    INTEGER(KIND=1), ALLOCATABLE :: b(:)
  END TYPE BsendBlock_t

  ! Pending sends 1..nPend: their requests and copies.
  INTEGER, SAVE :: nPend = 0
  INTEGER, ALLOCATABLE, SAVE :: PendReq(:)
  TYPE(BsendBlock_t), ALLOCATABLE, SAVE :: PendBuf(:)

CONTAINS

  !> Drop the sends that have completed, keeping the rest in order.
  SUBROUTINE BsendReap()
    INTEGER :: i, j, outcount, ierr
    INTEGER, ALLOCATABLE :: idx(:)

    IF( nPend == 0 ) RETURN
    ALLOCATE( idx(nPend) )
    CALL MPI_TESTSOME( nPend, PendReq, outcount, idx, MPI_STATUSES_IGNORE, ierr )
    IF( outcount <= 0 .OR. outcount == MPI_UNDEFINED ) RETURN
    ! MPI_TESTSOME has set the completed requests to MPI_REQUEST_NULL.
    j = 0
    DO i = 1, nPend
      IF( PendReq(i) == MPI_REQUEST_NULL ) THEN
        IF( ALLOCATED( PendBuf(i) % b ) ) DEALLOCATE( PendBuf(i) % b )
      ELSE
        j = j + 1
        IF( j < i ) THEN
          PendReq(j) = PendReq(i)
          CALL MOVE_ALLOC( PendBuf(i) % b, PendBuf(j) % b )
        END IF
      END IF
    END DO
    nPend = j
  END SUBROUTINE BsendReap


  !> Room for one more pending send.
  SUBROUTINE BsendGrow()
    INTEGER, ALLOCATABLE :: r(:)
    TYPE(BsendBlock_t), ALLOCATABLE :: b(:)
    INTEGER :: i, n

    IF( .NOT. ALLOCATED( PendReq ) ) THEN
      ALLOCATE( PendReq(64), PendBuf(64) )
      RETURN
    END IF
    IF( nPend < SIZE( PendReq ) ) RETURN
    n = 2 * SIZE( PendReq )
    ALLOCATE( r(n), b(n) )
    r(1:nPend) = PendReq(1:nPend)
    DO i = 1, nPend
      CALL MOVE_ALLOC( PendBuf(i) % b, b(i) % b )
    END DO
    CALL MOVE_ALLOC( r, PendReq )
    CALL MOVE_ALLOC( b, PendBuf )
  END SUBROUTINE BsendGrow


  !> Complete the pending sends before MPI_FINALIZE. A message nobody receives
  !> stayed in the attached buffer of MPI_BSEND unnoticed, but would keep
  !> MPI_WAITALL here waiting for ever: so wait a while only, then let MPI
  !> finish such sends on its own (keeping their copies) and say so.
  SUBROUTINE ElmerBsendFlush()
    INTEGER :: i, ierr
    INTEGER(KIND=8) :: c0, c, rate
    INTEGER, PARAMETER :: MaxWait = 10 ! seconds

    IF( nPend == 0 ) RETURN
    CALL SYSTEM_CLOCK( c0, rate )
    DO WHILE( nPend > 0 )
      CALL BsendReap()
      CALL SYSTEM_CLOCK( c )
      IF( c - c0 > MaxWait * rate ) EXIT
    END DO
    IF( nPend == 0 ) RETURN

    WRITE(*,'(A,I0,A)') 'WARNING:: ElmerBsendFlush: ', nPend, &
        ' sent messages were never received'
    DO i = 1, nPend
      CALL MPI_REQUEST_FREE( PendReq(i), ierr )
      ! PendBuf(i) % b is left allocated: MPI may still read it.
    END DO
    nPend = 0
  END SUBROUTINE ElmerBsendFlush

END MODULE ElmerBsendPool


!------------------------------------------------------------------------------
!> MPI_BSEND, but buffered in a block of its own: see ElmerBsendPool.
!------------------------------------------------------------------------------
SUBROUTINE ElmerBsend( buf, count, datatype, dest, tag, comm, ierr )
  USE ElmerBsendPool
  IMPLICIT NONE
  INTEGER(KIND=1) :: buf(*)
  INTEGER :: count, datatype, dest, tag, comm, ierr

  INTEGER(KIND=MPI_ADDRESS_KIND) :: lb, extent, nbytes

  CALL BsendReap()

  CALL MPI_TYPE_GET_EXTENT( datatype, lb, extent, ierr )
  nbytes = MAX( INT(count,MPI_ADDRESS_KIND) * extent, 0_MPI_ADDRESS_KIND )

  CALL BsendGrow()
  nPend = nPend + 1
  ALLOCATE( PendBuf(nPend) % b( MAX(nbytes,1_MPI_ADDRESS_KIND) ) )
  IF( nbytes > 0 ) PendBuf(nPend) % b(1:nbytes) = buf(1:nbytes)

  CALL MPI_ISEND( PendBuf(nPend) % b, count, datatype, dest, tag, comm, &
      PendReq(nPend), ierr )
!------------------------------------------------------------------------------
END SUBROUTINE ElmerBsend
!------------------------------------------------------------------------------

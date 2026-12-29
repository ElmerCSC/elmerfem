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
! *  Authors: Juha Ruokolainen
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland 
! *
! *  Original Date: 29 Dec 2026
! *
! ****************************************************************************/


!> \ingroup ElmerLib
!> \{

!------------------------------------------------------------------------------
!>  Search for the closest line segment in the xy-plane. Used to compute distances
!>  from zero levelsets. The segments are stored in a binary tree of bounding boxes.
!>  The search itself does not modify anything and hence may be called from threads.
!------------------------------------------------------------------------------
MODULE SegmentSearch

  USE Types
  USE GeneralUtils, ONLY : SortR
  USE ParallelUtils

  IMPLICIT NONE

  PRIVATE

  INTEGER, PARAMETER :: LeafSize = 4, MaxStack = 128

  TYPE SegmentTree_t
    INTEGER :: n = 0, nBoxes = 0
    REAL(KIND=dp), ALLOCATABLE :: Seg(:,:)     !< x0,y0,x1,y1 for each segment, in the given order
    INTEGER, ALLOCATABLE :: Order(:)           !< Segments in the order of the leaves
    REAL(KIND=dp), ALLOCATABLE :: Box(:,:)     !< xmin,ymin,xmax,ymax for each box
    INTEGER, ALLOCATABLE :: First(:), Last(:)  !< Range of the box in Order
    INTEGER, ALLOCATABLE :: Child(:)           !< The 1st child, the 2nd is the next one. Zero for leaves.
  END TYPE SegmentTree_t

  PUBLIC :: SegmentTree_t, BuildSegmentTree, NearestSegment, GatherSegmentData

CONTAINS

  !> Create the search tree from the segments (x0,y0,x1,y1).
  !------------------------------------------------------------------------------
  SUBROUTINE BuildSegmentTree(Tree,n,Seg)
    TYPE(SegmentTree_t) :: Tree
    INTEGER :: n
    REAL(KIND=dp) :: Seg(:,:)

    INTEGER :: i,m,ibox,i1,i2,imid
    REAL(KIND=dp), ALLOCATABLE :: Key(:)

    IF(ALLOCATED(Tree % Seg)) DEALLOCATE(Tree % Seg, Tree % Order, Tree % Box, &
        Tree % First, Tree % Last, Tree % Child)
    Tree % n = n
    Tree % nBoxes = 0

    m = MAX(1,2*n)
    ALLOCATE(Tree % Seg(4,n), Tree % Order(n), Tree % Box(4,m), &
        Tree % First(m), Tree % Last(m), Tree % Child(m), Key(n))
    IF(n==0) RETURN

    Tree % Seg(1:4,1:n) = Seg(1:4,1:n)
    DO i=1,n
      Tree % Order(i) = i
    END DO

    Tree % nBoxes = 1
    Tree % First(1) = 1
    Tree % Last(1) = n

    ! The children are always added to the end, so this goes through all the boxes.
    ibox = 0
    DO WHILE( ibox < Tree % nBoxes )
      ibox = ibox + 1
      i1 = Tree % First(ibox)
      i2 = Tree % Last(ibox)

      ASSOCIATE( S => Tree % Seg, Inds => Tree % Order(i1:i2), Box => Tree % Box(:,ibox) )
        Box(1) = MIN( MINVAL(S(1,Inds)), MINVAL(S(3,Inds)) )
        Box(2) = MIN( MINVAL(S(2,Inds)), MINVAL(S(4,Inds)) )
        Box(3) = MAX( MAXVAL(S(1,Inds)), MAXVAL(S(3,Inds)) )
        Box(4) = MAX( MAXVAL(S(2,Inds)), MAXVAL(S(4,Inds)) )
      END ASSOCIATE

      Tree % Child(ibox) = 0
      m = i2-i1+1
      IF( m <= LeafSize ) CYCLE

      ! Split to two halves in the longer direction of the box.
      i = 1
      IF( Tree % Box(4,ibox)-Tree % Box(2,ibox) > Tree % Box(3,ibox)-Tree % Box(1,ibox) ) i = 2
      Key(1:m) = Tree % Seg(i,Tree % Order(i1:i2)) + Tree % Seg(i+2,Tree % Order(i1:i2))
      CALL SortR(m,Tree % Order(i1:i2),Key)

      imid = i1 + m/2 - 1
      i = Tree % nBoxes + 1
      Tree % Child(ibox) = i
      Tree % First(i) = i1
      Tree % Last(i) = imid
      Tree % First(i+1) = imid+1
      Tree % Last(i+1) = i2
      Tree % nBoxes = i+1
    END DO

  END SUBROUTINE BuildSegmentTree


  !> Find the segment closest to the given point. If several segments are equally close
  !> (typically when the closest point is their common end) the last one of them is chosen.
  !> If TieTol is given then among the segments that are within that distance from the
  !> closest one we choose the one from which the point is seen with the clearest angle.
  !> The index is zero only if there are no segments. 
  !------------------------------------------------------------------------------
  SUBROUTINE NearestSegment(Tree,xp,yp,ind,dist2,s,TieTol)
    TYPE(SegmentTree_t), INTENT(IN) :: Tree
    REAL(KIND=dp), INTENT(IN) :: xp,yp
    INTEGER, INTENT(OUT) :: ind
    REAL(KIND=dp), INTENT(OUT) :: dist2  !< distance squared
    REAL(KIND=dp), INTENT(OUT) :: s      !< the closest point is (1-s)*p0+s*p1
    REAL(KIND=dp), INTENT(IN), OPTIONAL :: TieTol

    ! Allow for roundoff such that the boxes with equally close segments are not skipped.
    REAL(KIND=dp), PARAMETER :: Shrink = 1.0_dp - 1.0e-12_dp

    INTEGER :: Stack(MaxStack), nStack, ibox, i, j, Pass
    REAL(KIND=dp) :: d2, sj, Limit2, angle, angle0, dc(2)

    ind = 0
    s = 0.0_dp
    dist2 = HUGE(dist2)
    IF( Tree % n == 0 ) RETURN

    Limit2 = HUGE(Limit2)
    angle0 = -1.0_dp

    DO Pass=1,2
      IF(Pass == 2) THEN
        IF(.NOT. PRESENT(TieTol)) EXIT
        Limit2 = ( SQRT(dist2) + TieTol )**2
      END IF

      nStack = 1
      Stack(1) = 1
      DO WHILE( nStack > 0 )
        ibox = Stack(nStack)
        nStack = nStack - 1
        IF( Shrink * BoxDist2(ibox) > Limit2 ) CYCLE

        i = Tree % Child(ibox)
        IF( i > 0 ) THEN
          ! Put the closer one to the top of the stack
          dc(1) = BoxDist2(i)
          dc(2) = BoxDist2(i+1)
          IF( dc(1) < dc(2) ) THEN
            Stack(nStack+1) = i+1
            Stack(nStack+2) = i
          ELSE
            Stack(nStack+1) = i
            Stack(nStack+2) = i+1
          END IF
          nStack = nStack + 2
          CYCLE
        END IF

        DO i=Tree % First(ibox), Tree % Last(ibox)
          j = Tree % Order(i)
          CALL SegmentDist2(j,d2,sj)
          IF( d2 > Limit2 ) CYCLE
          IF( Pass == 1 ) THEN
            IF( d2 == dist2 .AND. j < ind ) CYCLE
            Limit2 = d2
            dist2 = d2
          ELSE
            angle = ABS( (Tree % Seg(3,j)-Tree % Seg(1,j)) * (yp-Tree % Seg(2,j)) - &
                (xp-Tree % Seg(1,j)) * (Tree % Seg(4,j)-Tree % Seg(2,j)) )
            IF( angle < angle0 .OR. ( angle == angle0 .AND. j > ind ) ) CYCLE
            angle0 = angle
          END IF
          ind = j
          s = sj
        END DO
      END DO
    END DO

  CONTAINS

    PURE FUNCTION BoxDist2(k) RESULT(d)
      INTEGER, INTENT(IN) :: k
      REAL(KIND=dp) :: d
      d = MAX( Tree % Box(1,k)-xp, 0.0_dp, xp-Tree % Box(3,k) )**2 + &
          MAX( Tree % Box(2,k)-yp, 0.0_dp, yp-Tree % Box(4,k) )**2
    END FUNCTION BoxDist2

    PURE SUBROUTINE SegmentDist2(k,d,t)
      INTEGER, INTENT(IN) :: k
      REAL(KIND=dp), INTENT(OUT) :: d,t
      REAL(KIND=dp) :: x0,y0,x1,y1,b,c,l2

      x0 = Tree % Seg(1,k)
      y0 = Tree % Seg(2,k)
      x1 = Tree % Seg(3,k)
      y1 = Tree % Seg(4,k)
      b = x0 - x1
      c = y0 - y1
      l2 = b**2 + c**2
      t = 0.0_dp
      IF( l2 > 0.0_dp ) t = MIN( MAX( -((xp-x0)*b + (yp-y0)*c) / l2, 0.0_dp ), 1.0_dp )
      d = ( xp - ((1-t)*x0 + t*x1) )**2 + ( yp - ((1-t)*y0 + t*y1) )**2
    END SUBROUTINE SegmentDist2

  END SUBROUTINE NearestSegment


  !> Gather the columns of a table from all active partitions to all of them. The order
  !> is the same everywhere, hence also the shared nodes get the same distances.
  !------------------------------------------------------------------------------
  SUBROUTINE GatherSegmentData(n,Vals)
    INTEGER :: n                               !< number of columns, local -> global
    REAL(KIND=dp), ALLOCATABLE :: Vals(:,:)

    INTEGER :: i,m,nPEs,comm,ierr
    INTEGER, ALLOCATABLE :: Cnt(:), Displ(:)
    REAL(KIND=dp), ALLOCATABLE :: AllVals(:,:)

    IF( ParEnv % PEs <= 1 ) RETURN

    comm = ParEnv % ActiveComm
    CALL MPI_COMM_SIZE(comm,nPEs,ierr)
    ALLOCATE(Cnt(nPEs),Displ(nPEs))
    CALL MPI_ALLGATHER(n,1,MPI_INTEGER,Cnt,1,MPI_INTEGER,comm,ierr)

    m = SIZE(Vals,1)
    ALLOCATE(AllVals(m,SUM(Cnt)))
    Cnt = m * Cnt
    Displ(1) = 0
    DO i=2,nPEs
      Displ(i) = Displ(i-1) + Cnt(i-1)
    END DO
    CALL MPI_ALLGATHERV(Vals,m*n,MPI_DOUBLE_PRECISION,AllVals,Cnt,Displ,&
        MPI_DOUBLE_PRECISION,comm,ierr)

    n = SUM(Cnt) / m
    CALL MOVE_ALLOC(AllVals,Vals)
  END SUBROUTINE GatherSegmentData

END MODULE SegmentSearch

!> \} ElmerLib

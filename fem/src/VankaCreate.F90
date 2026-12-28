!/*****************************************************************************/
! *
! * Elmer, A Finite Element Software for Multiphysical Problems
! *
! * Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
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
! *****************************************************************************/

!> \ingroup ElmerLib
!> \{

#include "../config.h"

!-------------------------------------------------------------------------------
!> Vanka preconditioning for iterative methods.
!-------------------------------------------------------------------------------
    SUBROUTINE VankaPrec(u,v,ipar)
!-------------------------------------------------------------------------------
      USE DefUtils
      IMPLICIT NONE

      INTEGER :: ipar(*)
      REAL(KIND=dp) u(*), v(*)
!-------------------------------------------------------------------------------
      TYPE(SplittedMatrixT), POINTER :: SP
      TYPE(Matrix_t), POINTER :: A
      INTEGER :: i
      LOGICAL :: Parallel
      INTEGER, POINTER :: pCols(:), pRows(:)
      REAL(KIND=dp), POINTER CONTIG :: SaveValues(:)
      TYPE(BasicMatrix_t), POINTER :: SaveIF(:)
!-------------------------------------------------------------------------------
      A => GlobalMatrix
      SaveValues => A % Values
      A % Values => A % ILUValues

      Parallel = ParEnv % Pes > 1
      ! In a parallel solve A is the inside part of the splitted matrix, which
      ! has no ParallelInfo of its own (and is never made for a system that
      ! shares nothing).
      IF ( Parallel ) THEN
        IF ( ASSOCIATED( A % ParallelInfo ) ) &
            Parallel = .NOT. A % ParallelInfo % NothingShared
      END IF

      IF (.NOT. Parallel ) THEN
        IF( ASSOCIATED( A % ILUCols ) ) THEN
          pCols => A % Cols
          pRows => A % Rows
          A % Cols => A % ILUCols
          A % Rows => A % ILURows
        END IF
        CALL CRS_MatrixVectorProd(v,u,ipar)
        IF( ASSOCIATED( A % ILUCols ) ) THEN
          A % Cols => pCols
          A % Rows => pRows
        END IF
      ELSE
        SP => GlobalData % SplittedMatrix
        ALLOCATE( SaveIF(ParEnv % PEs) )

        DO i=1,ParEnv % PEs
          IF ( SP % IfMatrix(i) % NumberOfRows /= 0 ) THEN
            ALLOCATE(SaveIF(i) % Values(SIZE(SP % IfMatrix(i) % Values)))
            SaveIF(i) % Values = SP % IfMatrix(i) % Values
            SP % IfMatrix(i) % Values = SP % IfMatrix(i) % ILUValues
          END IF
        END DO

        CALL SParMatrixVector(v,u,ipar)

        DO i=1,ParEnv % PEs
          IF ( SP % IfMatrix(i) % NumberOfRows /= 0 ) THEN
            SP % IfMatrix(i) % Values = SaveIF(i) % Values
            DEALLOCATE(SaveIf(i) % Values)
          END IF
        END DO

        DEALLOCATE(SaveIF)
      END IF

      A % Values => SaveValues
!-------------------------------------------------------------------------------
    END SUBROUTINE VankaPrec
!-------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Create the Vanka preconditioning.
!------------------------------------------------------------------------------
  SUBROUTINE VankaCreate(A,Solver)
    USE DefUtils
    IMPLICIT NONE
!------------------------------------------------------------------------------
     TYPE(Matrix_t) :: A
     TYPE(Solver_t), TARGET :: Solver
!------------------------------------------------------------------------------
     INTEGER, POINTER :: Diag(:), Rows(:), Cols(:), Perm(:), Indexes(:), Ind(:)
     REAL(KIND=dp), POINTER CONTIG :: ILUValues(:), SValues(:), TotValues(:)
     REAL(KIND=dp), ALLOCATABLE :: al(:,:)
     LOGICAL ::  found, Parallel
     TYPE(Element_t), POINTER :: Element
     INTEGER :: status(MPI_STATUS_SIZE)
     INTEGER :: i,j,i2,j2,ierr,k,l,m,proc,rcnt,nn, dof, dofs, Active, Totcnt
     REAL(KIND=dp), ALLOCATABLE, TARGET :: rval(:)
     INTEGER, ALLOCATABLE :: cnt(:), rrow(:),rcol(:)
     REAL(KIND=dp) :: veps

     TYPE Buf_t
        REAL(KIND=dp), ALLOCATABLE :: gval(:)
        INTEGER, ALLOCATABLE :: grow(:),gcol(:)
     END TYPE Buf_t
     TYPE(Buf_t), POINTER :: buf(:)

     TYPE(Matrix_t), POINTER :: B
     INTEGER :: VankaMode

     Diag => A % Diag
     Rows => A % Rows
     Cols => A % Cols

     Dofs  = Solver % Variable % DOFs
     Perm => Solver % Variable % Perm

     Svalues => A % Values

     ! If we have a block solver then we may be coming here with another dof count!
     dofs = dofs * A % NumberOfRows / SIZE(Solver % Variable % Values)

     ALLOCATE(TotValues(SIZE(A % Values)))
     IF(ASSOCIATED(A % PrecValues)) THEN
       TotValues = A % PrecValues
     ELSE
       TotValues = A % Values
     END IF

     Parallel =  ParEnv % PEs > 1
     IF ( Parallel ) Parallel = Parallel .AND. .NOT. A % ParallelInfo % NothingShared

     IF ( Parallel ) THEN
       ALLOCATE(cnt(0:ParEnv % PEs))
       cnt = 0
       DO i=1,A % NumberOfRows
         DO j=Rows(i),Rows(i+1)-1
           IF ( A % ParallelInfo % GInterface(Cols(j)) ) THEN
              DO l=1,SIZE(A % ParallelInfo % NeighbourList(Cols(j)) % Neighbours)
                m = A % ParallelInfo % NeighbourList(Cols(j)) % Neighbours(l)
               IF ( m==ParEnv % myPE ) CYCLE
               cnt(m) = cnt(m)+1
             END DO
           END IF
         END DO
       END DO

       ALLOCATE( buf(0:ParEnv % PEs-1) )
       DO i=0,ParEnv % PEs-1
         IF ( cnt(i) > 0 ) &
           ALLOCATE( Buf(i) % gval(cnt(i)), Buf(i) % grow(cnt(i)), Buf(i) % gcol(cnt(i)) )
       END DO

       cnt = 0
       DO i=1,A % NumberOfRows
         DO j=Rows(i),Rows(i+1)-1
           DO l=1,SIZE(A % ParallelInfo % NeighbourList(Cols(j)) % Neighbours)
             m = A % ParallelInfo % NeighbourList(Cols(j)) % Neighbours(l)
             IF ( m==ParEnv % myPE ) CYCLE
             cnt(m) = cnt(m)+1
             Buf(m) % gcol(cnt(m)) = A % ParallelInfo % GlobalDOFs(Cols(j))
             Buf(m) % gval(cnt(m)) = TotValues(j)
             Buf(m) % grow(cnt(m)) = A % ParallelInfo % GlobalDOFs(i)
           END DO
         END DO
       END DO

       totcnt = SUM(cnt)

       DO i=0,ParEnv % PEs-1
         IF ( ParEnv % IsNeighbour(i+1) ) THEN
           CALL ElmerBsend( cnt(i), 1, MPI_INTEGER, &
               i, 7001, ELMER_COMM_WORLD, ierr )
           IF ( cnt(i)>0 ) THEN
             CALL ElmerBsend( Buf(i) % grow, cnt(i), MPI_INTEGER, &
                 i, 7002, ELMER_COMM_WORLD, ierr )

             CALL ElmerBsend( Buf(i) % gcol, cnt(i), MPI_INTEGER, &
                 i, 7003, ELMER_COMM_WORLD, ierr )

             CALL ElmerBsend( Buf(i) % gval, cnt(i), MPI_DOUBLE_PRECISION, &
                 i, 7004, ELMER_COMM_WORLD, ierr )
           END IF
         END IF
       END DO

       DO i=0,ParEnv % PEs-1
         IF ( cnt(i)>0 ) &
           DEALLOCATE( Buf(i) % gval, Buf(i) % grow, Buf(i) % gcol )
       END DO
       DEALLOCATE( cnt,Buf )

       k = SIZE(A % Values)
       ALLOCATE( rrow(k), rcol(k), rval(k) )

       DO i=1,ParEnv % NumOfNeighbours
         CALL MPI_RECV( rcnt, 1, MPI_INTEGER, &
           MPI_ANY_SOURCE, 7001, ELMER_COMM_WORLD, status, ierr )

         IF ( rcnt>0 ) THEN
           proc = status(MPI_SOURCE)
           CALL MPI_RECV( rrow, rcnt, MPI_INTEGER, &
              proc, 7002, ELMER_COMM_WORLD, status, ierr )

           CALL MPI_RECV( rcol, rcnt, MPI_INTEGER, &
              proc, 7003, ELMER_COMM_WORLD, status, ierr )

           CALL MPI_RECV( rval, rcnt, MPI_DOUBLE_PRECISION, &
              proc, 7004, ELMER_COMM_WORLD, status, ierr )

           DO j=1,rcnt
             l = SearchNode(A % ParallelInfo,rcol(j),Order=A % ParallelInfo % Gorder )
             IF ( l>0 ) THEN
               k = SearchNode(A % ParallelInfo,rrow(j),Order=A % ParallelInfo % Gorder )
               IF ( k>0 ) THEN
                 IF ( l>=k ) THEN
                   DO m=Diag(k),Rows(k+1)-1
                     IF ( Cols(m)==l ) THEN
                       TotValues(m)=TotValues(m)+rval(j)
                       EXIT
                     END IF
                   END DO
                 ELSE
                   DO m=Rows(k),Diag(k)
                     IF ( Cols(m)==l ) THEN
                       TotValues(m)=TotValues(m)+rval(j)
                       EXIT
                     END IF
                   END DO
                 END IF
               END IF
             END IF
           END DO
         END IF
       END DO
       DEALLOCATE(rrow,rcol,rval)
     END IF

     nn = 10*Solver % Mesh % MaxElementDOFs
     ALLOCATE( Indexes(nn), AL(nn*dofs,nn*dofs), ind(nn*dofs) )

     VankaMode = ListGetInteger(Solver % Values,'Vanka Mode',Found)
     veps = ListGetCReal( Solver % Values,'Vanka epsilon',Found)
     IF(.NOT. Found) veps = 1.0d-6

     IF( VankaMode == 0 ) THEN
       ! For the basic mode the filling is exactly the same as for the primary matrix
       IF ( .NOT. ASSOCIATED(A % ILUValues) ) THEN
         ALLOCATE( A % ILUvalues(SIZE(A % Values)) )
       END IF
       ILUValues => A % ILUValues
       ILUValues = 0.0_dp
     ELSE
       ! For the other modes we don't know the fill pattern and hence use a list matrix for assembly
       B => AllocateMatrix()
       B % FORMAT = MATRIX_LIST
       A % Values => TotValues
     END IF


     ! In parallel the filled factors of modes > 0 are cut back to the pattern
     ! of A. Mode 1 survives that, the larger blocks of modes 2 and up do not.
     IF( Parallel .AND. VankaMode >= 2 ) THEN
       CALL Warn('VankaCreate','Vanka mode '//I2S(VankaMode)//&
           ' loses most of its fill in parallel and may not converge, consider mode 0 or 1!')
     END IF

     SELECT CASE(VankaMode)

     CASE(0)

       ! Pick entries related to a single element and inverse the matrix.
       ! Add the inverse to the preconditioning matrix.
       !-------------------------------------------------------------------
       Active = GetNOFActive(Solver)
       DO i=1,Active
         element => GetActiveElement(i)
         nn = GetElementDOFs(Indexes)

         l = 0
         DO j=1,nn
           k =  Indexes(j)
           IF(perm(k)==0) CYCLE
           DO dof=1,dofs
             l = l + 1
             ind(l) = DOFs*(perm(k)-1)+dof
           END DO
         END DO
         IF(l==0) CYCLE

         A % Values => TotValues
         DO j=1,l
           DO k=1,l
             al(j,k) = CRS_GetMatrixElement( A, ind(j), ind(k) )
           END DO
         END DO
         CALL InvertMatrix(al,l)
         A % Values => ILUValues
         DO j=1,l
           DO k=1,l
             CALL CRS_AddToMatrixElement( A,ind(j),ind(k),AL(j,k) )
           END DO
         END DO
       END DO

     CASE(1)
       CALL Info('VankaCreate','Using block created from connections in matrix row')

       ! Add the max index first because list matrix likes this
       i = A % NumberOfRows
       CALL List_AddToMatrixElement( B % ListMatrix,i,i,0.0_dp )

       DO i=1,A % NumberOfRows / dofs
         j = dofs*(i-1)+1

         nn = A % Rows(j+1)-A % Rows(j)
         IF(nn > SIZE(ind)) CALL Fatal('VankaCreate','Index too large for "ind" table!')
         Ind(1:nn) = A % Cols(A % Rows(j):A % Rows(j+1)-1)

         CALL AssembleVankaBlock()
       END DO

     CASE(2)

       BLOCK
         TYPE(Matrix_t), POINTER :: NodeGraph, EdgeGraph
         TYPE(Element_t), POINTER :: Edge
         TYPE(Mesh_t), POINTER :: Mesh
         INTEGER :: n0

         CALL Info('VankaCreate','Using aggressive block created around edge')

         Mesh => Solver % Mesh
         IF(.NOT. ASSOCIATED(Mesh % Edges)) THEN
           CALL Fatal('VankaCreate','This version requires Edges!')
         END IF

         ! Create a graph for node-to-edge connectivity
         !----------------------------------------------
         NodeGraph => AllocateMatrix()
         NodeGraph % FORMAT = MATRIX_LIST
         DO i = Mesh % NumberOfEdges, 1, -1
           Edge => Mesh % Edges(i)
           DO j=1, Edge % TYPE % NumberOfNodes
             CALL List_AddToMatrixElement( NodeGraph % ListMatrix,Edge % NodeIndexes(j),i,1.0_dp )
           END DO
         END DO
         CALL List_ToCRSMatrix(NodeGraph)
         PRINT *,'Nonzeros per row NodeGraph:',1.0_dp * SIZE(NodeGraph % Values) / NodeGraph % NumberOfRows

         ! Create a graph for edge-to-edge connectivity
         !----------------------------------------------
         EdgeGraph => AllocateMatrix()
         EdgeGraph % FORMAT = MATRIX_LIST
         DO i = Mesh % NumberOfEdges, 1, -1
           Edge => Mesh % Edges(i)
           DO j=1, Edge % TYPE % NumberOfNodes
             k = Edge % NodeIndexes(j)
             DO l = NodeGraph % Rows(k),NodeGraph % Rows(k+1)-1
               CALL List_AddToMatrixElement( EdgeGraph % ListMatrix,i,NodeGraph % Cols(l),1.0_dp )
             END DO
           END DO
         END DO
         CALL FreeMatrix( NodeGraph)

         CALL List_ToCRSMatrix(EdgeGraph)
         PRINT *,'Nonzeros per row EdgeGraph:',1.0_dp * SIZE(EdgeGraph % Values) / EdgeGraph % NumberOfRows

         ! Create the preconditioning matrix
         !-----------------------------------
         i = A % NumberOfRows
         CALL List_AddToMatrixElement( B % ListMatrix,i,i,0.0_dp )

         n0 = Mesh % NumberOfNodes

         DO i=1, Mesh % NumberOfEdges
           l = 0

           ! First add the nodes
           DO k=EdgeGraph % Rows(i), EdgeGraph % Rows(i+1)-1
             j = EdgeGraph % Cols(k)
             Edge => Mesh % Edges(j)
             DO i2=1,2
               j2 = Edge % NodeIndexes(i2)
               IF( ALL( Indexes(1:l) /= j2 ) )  THEN
                 IF( l+1 > SIZE(Indexes) ) CALL GrowBuffers()
                 l = l+1
                 Indexes(l) = j2
               END IF
             END DO
           END DO

           ! Then add the edges
           DO k=EdgeGraph % Rows(i), EdgeGraph % Rows(i+1)-1
             j = EdgeGraph % Cols(k)
             IF( l+1 > SIZE(Indexes) ) CALL GrowBuffers()
             l = l+1
             indexes(l) = j + n0
           END DO

           nn=l
           l=0
           DO j=1,nn
             k = Indexes(j)
             IF(perm(k)==0) CYCLE
             DO dof=1,dofs
               l = l + 1
               IF(l > SIZE(ind)) CALL Fatal('VankaCreate','Index too large for "ind" table!')
               ind(l) = dofs*(perm(k)-1)+dof
             END DO
           END DO
           IF(l==0) CYCLE

           nn = l
           CALL AssembleVankaBlock()
         END DO
         CALL FreeMatrix( EdgeGraph )

       END BLOCK


     CASE(3)
       BLOCK
         TYPE(Mesh_t), POINTER :: Mesh
         TYPE(Element_t), POINTER :: Face
         INTEGER :: nn2, NoElems
         INTEGER, POINTER :: Indexes2(:)

         CALL Info('VankaCreate','Using block created around each face')

         Mesh => Solver % Mesh
         IF( Mesh % MeshDim == 3 ) THEN
           IF(.NOT. ASSOCIATED(Mesh % Faces)) THEN
             CALL Warn('VankaCreate','This mode requires existence of Faces in 3D!')
             CALL FindMeshFaces3D(Mesh)
           END IF
           NoElems = Mesh % NumberOfFaces
         ELSE
           IF(.NOT. ASSOCIATED(Mesh % Edges)) THEN
             CALL Warn('VankaCreate','This mode requires existence of Edges in 2D!')
             CALL FindMeshEdges2D(Mesh)
           END IF

           NoElems = Mesh % NumberOfEdges
         END IF

         ALLOCATE(Indexes2(SIZE(Indexes)))

         ! Add the max index first because list matrix likes this
         i = A % NumberOfRows
         CALL List_AddToMatrixElement( B % ListMatrix,i,i,0.0_dp )

         DO i=1, NoElems
           IF( Mesh % MeshDim == 3 ) THEN
             Face => Mesh % Faces(i)
           ELSE
             Face => Mesh % Edges(i)
           END IF

           nn = 0
           nn2 = 0
           DO j=1,2
             IF(j==1) THEN
               Element => Face % BoundaryInfo % Left
             ELSE
               Element => Face % BoundaryInfo % Right
             END IF
             IF(.NOT. ASSOCIATED(Element) ) CYCLE

             IF(j==1) THEN
               nn = GetElementDOFs(Indexes,Element)
             ELSE
               nn2 = GetElementDOFs(Indexes2,Element)
             END IF
           END DO

           IF(nn2 > 0 .AND. nn > 0 ) THEN
             DO j=1,nn2
               IF( ALL(Indexes(1:nn) /= Indexes2(j) ) ) THEN
                 nn = nn+1
                 Indexes(nn) = Indexes2(j)
               END IF
             END DO
           ELSE IF(nn2 == 0 .AND. nn == 0 ) THEN
             CALL Fatal('VankaCreate','No dofs in parents?')
           ELSE IF( nn2 == 0 ) THEN
             CONTINUE
           ELSE IF( nn == 0 ) THEN
             nn = nn2
             Indexes(1:nn) = Indexes2(1:nn2)
           END IF

           l = 0
           DO j=1,nn
             k = Indexes(j)
             IF(perm(k)==0) CYCLE
             DO dof=1,dofs
               l = l + 1
               ind(l) = dofs*(perm(k)-1)+dof
             END DO
           END DO
           IF(l==0) CYCLE

           nn = l
           CALL AssembleVankaBlock()
         END DO

       END BLOCK

#if 0
     CASE(4)
       ! This does not really work for the problems tested
       BLOCK
         TYPE(Mesh_t), POINTER :: Mesh
         INTEGER :: NoLayers = 0
         INTEGER, POINTER :: DownPointer(:), TopPointer(:)
         TYPE(Variable_t), POINTER :: ExtVar
         TYPE(Solver_t), POINTER :: pSolver

         SAVE ExtVar, DownPointer, TopPointer, NoLayers

         CALL Info('VankaCreate','Using block created by inverse extrusion')

         pSolver => Solver
         Mesh => Solver % Mesh

         ! Find the extruded structure
         IF( NoLayers == 0 ) THEN
           CALL DetectExtrudedStructure( Mesh, pSolver, ExtVar, &
               TopNodePointer = TopPointer, DownNodePointer = DownPointer, &
               NumberOfLayers = NoLayers )
         END IF

         i = (NoLayers+1)*dofs
         IF( SIZE(Ind) < i ) THEN
           DEALLOCATE( Ind, al)
           ALLOCATE(Ind(i),al(i,i))
         END IF

         DO i=1,Mesh % NumberOfNodes
           IF( TopPointer(i) == i ) THEN
             l = 1
             k = i
             Indexes(1) = k
             DO j = 1,NoLayers
               k = DownPointer(k)
               l = l+1
               Indexes(l) = k
             END DO

             nn = l
             l = 0
             DO j=1,nn
               k = Indexes(j)
               IF(perm(k)==0) CYCLE
               DO dof=1,dofs
                 l = l + 1
                 IF(l > SIZE(ind)) THEN
                   PRINT *,'l:',l,size(ind)
                   CALL Fatal('VankaCreate','Index too large for "ind" table!')
                 END IF
                 ind(l) = dofs*(perm(k)-1)+dof
               END DO
             END DO
             IF(l==0) CYCLE

             nn = l
             CALL AssembleVankaBlock()
           END IF
         END DO
       END BLOCK
#endif

     CASE DEFAULT

       CALL Fatal('VankaCreate','Unknown vanka mode: '//I2S(VankaMode))

     END SELECT

     ! This is common to all other vanka modes except the basic elemental one.
     IF( VankaMode > 0 ) THEN
       CALL List_ToCRSMatrix(B)
       PRINT *,'Nonzeros per row Vanka:',1.0_dp * SIZE(B % Values) / B % NumberOfRows
       PRINT *,'Fill ratio for Vanka:',1.0_dp * SIZE(B % Values) / SIZE(A % Values)

       IF(ASSOCIATED(A % ILUValues)) DEALLOCATE(A % ILUValues)
       IF(ASSOCIATED(A % ILUValues4)) DEALLOCATE(A % ILUValues4)
       IF( ALLOCATED(A % ILUSplit) ) DEALLOCATE(A % ILUSplit)
       IF(ALLOCATED(A % ILUBlocks)) DEALLOCATE(A % ILUBlocks)
       IF(ASSOCIATED(A % ILUCols)) DEALLOCATE(A % ILUCols)
       IF(ASSOCIATED(A % ILURows)) DEALLOCATE(A % ILURows)

       IF( Parallel ) THEN
         ! The parallel glue and VankaPrec read ILUValues in the pattern of A
         ! (the splitted matrices have no room for fill), so keep only the
         ! entries of B that fall into it.
         ALLOCATE( A % ILUValues(SIZE(A % Values)) )
         A % ILUValues = 0.0_dp
         DO i=1,B % NumberOfRows
           DO j=B % Rows(i),B % Rows(i+1)-1
             k = CRS_Search( Rows(i+1)-Rows(i), Cols(Rows(i):Rows(i+1)-1), B % Cols(j) )
             IF( k > 0 ) A % ILUValues(Rows(i)+k-1) = B % Values(j)
           END DO
         END DO
       ELSE
         A % ILUValues => B % Values
         A % ILUCols => B % Cols
         A % ILURows => B % Rows

         ! Nullify these so that they won't be destroyed
         NULLIFY( B % Values, B % Cols, B % Rows)
       END IF
       CALL FreeMatrix( B )
     END IF

     A % Values => Svalues
     DEALLOCATE(AL, Indexes, Ind, TotValues)


   CONTAINS

     ! Double the capacity of Indexes, ind, and al when the current size is exhausted.
     SUBROUTINE GrowBuffers()
       INTEGER, POINTER :: tmpI(:)
       INTEGER :: newsz
       newsz = 2*SIZE(Indexes)
       ALLOCATE(tmpI(newsz))
       tmpI(1:SIZE(Indexes)) = Indexes
       DEALLOCATE(Indexes); Indexes => tmpI
       DEALLOCATE(ind); ALLOCATE(ind(newsz*dofs))
       DEALLOCATE(al); ALLOCATE(al(newsz*dofs, newsz*dofs))
     END SUBROUTINE GrowBuffers

     SUBROUTINE AssembleVankaBlock()

       INTEGER :: jj, kk
       REAL(KIND=dp) :: asum, ab


       al(1:nn,1:nn) = 0.0_dp
       DO j=1,nn
         DO k=1,nn
           IF( CRS_CheckMatrixElement( A,Ind(j), Ind(k) ) ) THEN
             al(j,k) = CRS_GetMatrixElement( A, ind(j), ind(k) )
           END IF
         END DO
       END DO

       CALL InvertMatrix(al,nn)
       asum = SUM(ABS(al(1:nn,1:nn)))

       ! For complex problems we need to have all matrix entries related to same complex number present
       IF( A % COMPLEX ) THEN
         DO j=1,nn/2
           DO k=1,nn/2
             ab = SUM( ABS(AL(2*j-1:2*j,2*k-1:2*k)) )
             IF(ab < veps * asum ) CYCLE
             DO jj=-1,0
               DO kk=-1,0
                 CALL List_AddToMatrixElement( B % ListMatrix,ind(2*j+jj),ind(2*k+kk),AL(2*j+jj,2*k+kk) )
               END DO
             END DO
           END DO
         END DO
       ELSE
         DO j=1,nn
           DO k=1,nn
             ab = ABS(AL(j,k))
             IF(ab < veps * asum ) CYCLE
             CALL List_AddToMatrixElement( B % ListMatrix,ind(j),ind(k),AL(j,k) )
           END DO
         END DO
       END IF

     END SUBROUTINE AssembleVankaBlock

!------------------------------------------------------------------------------
  END SUBROUTINE VankaCreate
!------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
!> Assumes partitionwise smallish invertible "addmatrix"
!-------------------------------------------------------------------------------
    SUBROUTINE CircuitPrec(u,v,ipar)
!-------------------------------------------------------------------------------
      USE DefUtils
      !USE DirectSolve, ONLY: MumpsLocal_SolveSystem, Umfpack_SolveSystem
      IMPLICIT NONE

      INTEGER :: ipar(*)
      REAL(KIND=dp) u(*), v(*)
!-------------------------------------------------------------------------------
      TYPE(Matrix_t), POINTER :: A
      INTEGER :: i,j,k
      LOGICAL :: stat
      INTEGER :: ndim, n
      CHARACTER(:), ALLOCATABLE, SAVE :: str
      TYPE(Solver_t), POINTER, SAVE :: sv => Null()
!-------------------------------------------------------------------------------
      A => GlobalMatrix
      n = A % CircuitMatrix % NumberOfRows

      ndim = ipar(3)

      CALL CRS_LUPrecondition(u,v, ipar)

      IF(n>0) THEN
        IF ( .NOT.ASSOCIATED(sv) ) THEN
          ALLOCATE(sv)
          str = ListGetString( CurrentModel % Solver % Values, &
              'Linear System Direct Method', Stat )
          IF(.NOT. Stat ) str = "umfpack"
#if !defined (HAVE_UMFPACK) && defined (HAVE_MUMPS)
          IF( str == "umfpack" ) THEN
            CALL Warn( 'CircuitPrec', 'Umfpack solver not installed, using MUMPS instead!' )
            str = "mumps"
          END IF
#elif !defined (HAVE_MUMPS) && defined(HAVE_UMFPACK)
          IF( str == "mumps" ) THEN
            CALL Warn( 'CircuitPrec', 'MUMPS solver not installed, using Umfpack instead!' )
            str = "umfpack"
          END IF
#elif !defined (HAVE_MUMPS) && !defined(HAVE_UMFPACK)
          CALL Fatal( 'CircuitPrec', 'Preconditioner "circuit" needs either Umfpack or MUMPS!')
#endif
          CALL ListAddString( sv % Values, 'Linear System Direct Method', TRIM(str) )
          CALL ListAddLogical( sv % Values, 'Linear System Refactorize', .FALSE.)
          CALL ListAddLogical( sv % Values, 'Linear System Free Factorization', .FALSE.)

          CALL Info('CircuitPrec','Using direct solver '&
              //TRIM(str)//' of size '//I2S(A % ExtraDofs),Level=10)
        END IF
        i = ndim - A % ExtraDOFs + 1
        j = ndim - A % ExtraDOFs + n

        IF(ANY(ABS(A % CircuitMatrix % Values)>0)) THEN
          SELECT CASE( str )
          CASE('umfpack')
            CALL Umfpack_SolveSystem( sv, A % CircuitMatrix, u(i:j), v(i:j) )
          CASE('mumps')
            CALL MumpsLocal_SolveSystem( sv, A % CircuitMatrix, u(i:j), v(i:j) )
          CASE DEFAULT
            CALL Fatal('CircuitPrec','Impossible direct method: '//TRIM(str))
          END SELECT
        END IF
      END IF

!-------------------------------------------------------------------------------
    END SUBROUTINE CircuitPrec
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
    SUBROUTINE CircuitPrecComplex(u,v,ipar)
!-------------------------------------------------------------------------------
      USE DefUtils
      IMPLICIT NONE

      INTEGER :: ipar(*)
      COMPLEX(KIND=dp) u(*), v(*)
!-------------------------------------------------------------------------------
      TYPE(Matrix_t), POINTER :: A
      LOGICAL :: stat
      INTEGER :: i,j,k,l
      CHARACTER(:), ALLOCATABLE, SAVE :: str
      REAL(KIND=dp), ALLOCATABLE, SAVE :: ru(:), rv(:)
      INTEGER :: ndim, n
      TYPE(Solver_t), POINTER :: sv => Null()
!-------------------------------------------------------------------------------
      A => GlobalMatrix

      ndim = ipar(3)*2
      u(1:ipar(3)) = v(1:ipar(3))
      CALL CRS_ComplexLUPrecondition( u,v, ipar)

      n = A % CircuitMatrix % NumberOfRows
      IF(n>0) THEN
        IF ( .NOT.ASSOCIATED(sv) ) THEN
          ALLOCATE(sv)
          str = ListGetString( CurrentModel % Solver % Values, &
              'Linear System Direct Method', Stat )
          IF(.NOT. Stat ) str = "umfpack"
#if !defined (HAVE_UMFPACK) && defined (HAVE_MUMPS)
          IF( str == "umfpack" ) THEN
            CALL Warn( 'CircuitPrecComplex', 'Umfpack solver not installed, using MUMPS instead!' )
            str = "mumps"
          END IF
#elif !defined (HAVE_MUMPS) && defined(HAVE_UMFPACK)
          IF( str == "mumps" ) THEN
            CALL Warn( 'CircuitPrecComplex', 'MUMPS solver not installed, using Umfpack instead!' )
            str = "umfpack"
          END IF
#elif !defined (HAVE_MUMPS) && !defined(HAVE_UMFPACK)
          CALL Fatal( 'CircuitPrecComplex', 'Preconditioner "circuit" needs either Umfpack or MUMPS!')
#endif
          CALL ListAddString( sv % Values, 'Linear System Direct Method', TRIM(str) )
          CALL ListAddLogical( sv % Values, 'Linear System Refactorize', .FALSE.)
          CALL ListAddLogical( sv % Values, 'Linear System Free Factorization', .FALSE.)

          CALL Info('CircuitPrecComplex','Using direct solver '&
              //TRIM(str)//' of size '//I2S(A % ExtraDofs/2),Level=10)
        END IF

        IF(.NOT.ALLOCATED(ru)) THEN
          ALLOCATE(ru(n), rv(n))
        ELSE IF(SIZE(ru)<n) THEN
          DEALLOCATE(ru, rv)
          ALLOCATE(ru(n), rv(n))
        END IF

        i = (ndim  - A % ExtraDOFs)/2
        j = 0
        DO k=1,n,2
          j = j + 1
          rv(k)   =  REAL(v(i+j)); rv(k+1) = AIMAG(v(i+j))
        END DO

        SELECT CASE( str )
        CASE('umfpack')
          CALL Umfpack_SolveSystem( sv, A % CircuitMatrix, ru, rv )
        CASE('mumps')
          CALL MumpsLocal_SolveSystem( sv, A % CircuitMatrix, ru, rv )
        CASE DEFAULT
          CALL Fatal('CircuitPrecComplex','Impossible direct method: '//TRIM(str))
        END SELECT

        j = 0
        DO k=1,n,2
          j = j + 1
          u(i+j) =  CMPLX( ru(k), ru(k+1), KIND=dp )
        END DO
      END IF
!-------------------------------------------------------------------------------
    END SUBROUTINE CircuitPrecComplex
!-------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Create the Vanka preconditioning.
!------------------------------------------------------------------------------
  SUBROUTINE CircuitPrecCreate(A,Solver)
     USE DefUtils
     IMPLICIT NONE
!------------------------------------------------------------------------------
     TYPE(Matrix_t), TARGET :: A
     TYPE(Solver_t) :: Solver
!------------------------------------------------------------------------------
     INTEGER, POINTER :: Diag(:), Rows(:), Cols(:)
     REAL(KIND=dp), ALLOCATABLE :: TotValues(:)
     LOGICAL ::  found
     INTEGER :: status(MPI_STATUS_SIZE)
     REAL(KIND=dp), ALLOCATABLE, TARGET :: rval(:)
     INTEGER, ALLOCATABLE :: cnt(:), rrow(:),rcol(:), perm(:)
     INTEGER :: i,j,k,l,m,ii,jj,proc,rcnt,nn, dof, dofs, Active, n, nm, ierr,totcnt

     TYPE Buf_t
        REAL(KIND=dp), ALLOCATABLE :: gval(:)
        INTEGER, ALLOCATABLE :: grow(:),gcol(:)
     END TYPE Buf_t
     TYPE(Buf_t), POINTER :: buf(:)

     COMPLEX(KIND=dp) :: c

     TYPE(Matrix_t), POINTER :: tm


     Diag => A % Diag
     Rows => A % Rows
     Cols => A % Cols

     nm = A % NumberOfRows - A % ExtraDOFs
     n  = A % ParallelDOFs

     m = SIZE(A % Values)
     ALLOCATE(TotValues(m))

     DO i=1,m
       TotValues(i)=A % Values(i)
     END DO
     IF (ParEnv  % PEs>1 ) THEN
       ALLOCATE(cnt(0:ParEnv % PEs-1))
       cnt = 0
       DO i=nm+1,nm+n
         DO j=Rows(i),Rows(i+1)-1
           IF(Cols(j)<=nm .OR. Cols(j)>nm+n) CYCLE
           IF(TotValues(j)==0) CYCLE

           IF ( A % ParallelInfo % GInterface(Cols(j)) ) THEN
             m = A % ParallelInfo % NeighbourList(Cols(j)) % Neighbours(1)
             IF ( m==ParEnv % myPE ) CYCLE
             cnt(m) = cnt(m)+1
           END IF
         END DO
       END DO

       ALLOCATE( buf(0:ParEnv % PEs-1) )
       DO i=0,ParEnv % PEs-1
         IF ( cnt(i) > 0 ) &
           ALLOCATE( Buf(i) % gval(cnt(i)), Buf(i) % grow(cnt(i)), Buf(i) % gcol(cnt(i)) )
       END DO

       cnt = 0
       DO i=nm+1,nm+n
         DO j=Rows(i),Rows(i+1)-1
           IF(Cols(j)<=nm .OR. Cols(j)>nm+n) CYCLE
           IF(TotValues(j)==0) CYCLE

           IF ( A % ParallelInfo % GInterface(Cols(j)) ) THEN
             m = A % ParallelInfo % NeighbourList(Cols(j)) % Neighbours(1)
             IF ( m==ParEnv % myPE ) CYCLE
             cnt(m) = cnt(m)+1
             Buf(m) % gcol(cnt(m)) = A % ParallelInfo % GlobalDOFs(Cols(j))
             Buf(m) % gval(cnt(m)) = TotValues(j)
             Buf(m) % grow(cnt(m)) = A % ParallelInfo % GlobalDOFs(i)
           END IF
         END DO
       END DO

       totcnt = SUM(cnt)

       DO i=0,ParEnv % PEs-1
         IF ( ParEnv % IsNeighbour(i+1) ) THEN
           CALL ElmerBsend( cnt(i), 1, MPI_INTEGER, i, 7001, ELMER_COMM_WORLD, ierr )
           IF ( cnt(i)>0 ) THEN
             CALL ElmerBsend( Buf(i) % grow, cnt(i), MPI_INTEGER, &
                 i, 7002, ELMER_COMM_WORLD, ierr )

             CALL ElmerBsend( Buf(i) % gcol, cnt(i), MPI_INTEGER, &
                 i, 7003, ELMER_COMM_WORLD, ierr )

             CALL ElmerBsend( Buf(i) % gval, cnt(i), MPI_DOUBLE_PRECISION, &
                 i, 7004, ELMER_COMM_WORLD, ierr )
           END IF
         END IF
       END DO

       DO i=0,ParEnv % PEs-1
         IF ( cnt(i)>0 ) &
           DEALLOCATE( Buf(i) % gval, Buf(i) % grow, Buf(i) % gcol )
       END DO
       DEALLOCATE( cnt,Buf )

       DO i=1,ParEnv % NumOfNeighbours
         CALL MPI_RECV( rcnt, 1, MPI_INTEGER, &
           MPI_ANY_SOURCE, 7001, ELMER_COMM_WORLD, status, ierr )

         IF ( rcnt>0 ) THEN
           IF(.NOT.ALLOCATED(rrow)) THEN
             ALLOCATE( rrow(rcnt), rcol(rcnt), rval(rcnt) )
           ELSE IF(SIZE(rrow)<rcnt) THEN
             DEALLOCATE(rrow,rcol,rval)
             ALLOCATE( rrow(rcnt), rcol(rcnt), rval(rcnt) )
           ENDIF

           proc = status(MPI_SOURCE)
           CALL MPI_RECV( rrow, rcnt, MPI_INTEGER, &
              proc, 7002, ELMER_COMM_WORLD, status, ierr )

           CALL MPI_RECV( rcol, rcnt, MPI_INTEGER, &
              proc, 7003, ELMER_COMM_WORLD, status, ierr )

           CALL MPI_RECV( rval, rcnt, MPI_DOUBLE_PRECISION, &
              proc, 7004, ELMER_COMM_WORLD, status, ierr )

           DO j=1,rcnt
             l = SearchNode(A % ParallelInfo,rcol(j),Order=A % ParallelInfo % Gorder )
             IF ( l>0 ) THEN
               k = SearchNode(A % ParallelInfo,rrow(j),Order=A % ParallelInfo % Gorder )
               IF ( k>0 ) THEN
                 IF ( l>=k ) THEN
                   DO m=Diag(k),Rows(k+1)-1
                     IF ( Cols(m) == l ) THEN
                       TotValues(m) = TotValues(m) + rval(j)
                       EXIT
                     ELSE IF( Cols(m)>l) THEN
                       EXIT
                     END IF
                   END DO
                 ELSE
                   DO m=Rows(k),Diag(k)-1
                     IF ( Cols(m)==l ) THEN
                       TotValues(m) = TotValues(m) + rval(j)
                       EXIT
                     ELSE IF( Cols(m)>l) THEN
                       EXIT
                     END IF
                   END DO
                 END IF
               END IF
             END IF
           END DO
         END IF
       END DO
     END IF

     IF(ParEnv % PEs<=1) THEN
       tm => A % CircuitMatrix
     ELSE
       tm => A % ParMatrix % SplittedMatrix % InsideMatrix % CircuitMatrix
     END IF

     IF(ASSOCIATED(tm)) CALL FreeMatrix(tm)

     tm => AllocateMatrix()
     tm % Format = MATRIX_LIST

     IF(ParEnv % PEs<=1) THEN
       A % CircuitMatrix => tm
     ELSE
       A % ParMatrix % SplittedMatrix % InsideMatrix % CircuitMatrix => tm
     END IF

     ALLOCATE(Perm(n)); Perm=0

     IF ( A % Complex ) THEN
       j = 0; k = 0
       DO i=nm+1,nm+n,2
         j = j + 1
         IF ( ParEnv % PEs > 1) THEN
           IF ( A % ParallelInfo % NeighbourList(i) % Neighbours(1) /= ParEnv % MyPE ) CYCLE
         END IF
         k = k + 1
         Perm(j) = k
       END DO

       DO i=nm+1,nm+n,2
         IF ( ParEnv % PEs > 1) THEN
           IF ( A % ParallelInfo % NeighbourList(i) % Neighbours(1) /= ParEnv % MyPE ) CYCLE
         END IF
         ii = 2*(Perm((i-nm-1)/2 + 1) - 1)

         DO j=A % Rows(i+1)-2,A % Rows(i),-2
           k = A % Cols(j) - nm
           IF(k <= 0)  EXIT
           IF(k >  n) CYCLE
           ! Rows owned by another partition are not part of the local block.
           IF(Perm((k-1) / 2 + 1) == 0) CYCLE
           jj = 2*(Perm((k-1) / 2 + 1) - 1)
           c = CMPLX( TotValues(j), -TotValues(j+1), KIND=dp )

           IF(ABS(c)>AEPS) THEN
             CALL AddToMatrixElement( tm, ii+1, jj+1,  TotValues(j))
             CALL AddToMatrixElement( tm, ii+1, jj+2, -TotValues(j+1))
             CALL AddToMatrixElement( tm, ii+2, jj+1,  TotValues(j+1))
             CALL AddToMatrixElement( tm, ii+2, jj+2,  TotValues(j))
           END IF
         END DO
       END DO
     ELSE
       j = 0; k = 0
       DO i=nm+1,nm+n
         j = j + 1
         IF ( ParEnv % PEs > 1) THEN
           IF ( A % ParallelInfo % NeighbourList(i) % Neighbours(1) /= ParEnv % MyPE ) CYCLE
         END IF
         k = k + 1
         Perm(j) = k
       END DO

       DO i=nm+1,nm+n
         IF ( ParEnv % PEs > 1) THEN
           IF ( A % ParallelInfo % NeighbourList(i) % Neighbours(1) /= ParEnv % MyPE ) CYCLE
         END IF
         ii = Perm(i-nm)
         DO j=A % Rows(i+1)-1,A % Rows(i),-1
           k = A % Cols(j) - nm
           IF(k <= 0) EXIT
           IF(k  > n) CYCLE
           ! Rows owned by another partition are not part of the local block.
           IF(Perm(k) == 0) CYCLE
           jj = Perm(k)
           CALL AddToMatrixElement(tm, ii, jj,  TotValues(j))
         END DO
       END DO
     END IF

     CALL List_ToCRSMatrix(tm)
!------------------------------------------------------------------------------
  END SUBROUTINE CircuitPrecCreate
!------------------------------------------------------------------------------




!-------------------------------------------------------------------------------
!> This assumes that another solver is used for the preconditioning.
!> Given a residual "v" this solves Au=v (usually in an approximate manner),
!> where A is the matrix of the solver specified by using the keyword
!> "Prec Solvers". The preconditioning solver must be able to read as input
!> the residual variable (whose name is here specified with the keyword
!> "Preconditioning Residual") and produce the correction variable (whose name
!> is here specified as the value of the keyword "Preconditioning Update").
!> If the discretizations are incompatible, a transformation of the equations
!> must also be made outside this subroutine so that the equation "Au=v" can
!> be thought.
!-------------------------------------------------------------------------------
  SUBROUTINE SlavePrec(u,v,ipar)
!-------------------------------------------------------------------------------
    USE DefUtils
    USE Smoothers, ONLY : MGSmooth
    IMPLICIT NONE
    REAL(KIND=dp) u(*)  !< the correction returned to create a new solution
    REAL(KIND=dp) v(*)  !< right-hand side (the current residual)
    INTEGER :: ipar(*)  !< parameters for HutIter
!-------------------------------------------------------------------------------
    TYPE(Solver_t), POINTER :: Solver
    TYPE(ValueList_t), POINTER :: Params
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Variable_t), POINTER :: pVar
    TYPE(Matrix_t), POINTER :: Amat
    REAL(KIND=dp), POINTER :: res(:), dx(:), r(:), z(:)
    REAL(KIND=dp), ALLOCATABLE :: zshort(:), rshort(:)
    REAL(KIND=dp) :: rnorm
    INTEGER, POINTER :: PrecSolvers(:), TmpArray(:)
    INTEGER, ALLOCATABLE :: AmsCycle(:)
    LOGICAL :: Found, ScaleRHS, DoMask, Additive
    CHARACTER(MAX_NAME_LEN) :: str
    INTEGER :: SlaveInd, SlaveMaxCnt, AmsCycleType, PrecIndMax, PrecInd, SmoothCnt 
    INTEGER :: n, m, i, j, DOFs
    INTEGER, SAVE :: SlaveCnt = 0
    
!-------------------------------------------------------------------------------

    Solver => CurrentModel % Solver
    Params => Solver % Values
    Mesh => Solver % Mesh
    Amat => Solver % Matrix
    n = SIZE(Solver % Variable % Values)
    DOFs = Solver % Variable % dofs
    NULLIFY(r)
    
    str = ListGetString( Params,'Preconditioning Residual',UnfoundFatal=.TRUE.)
    pVar => VariableGet( Mesh % Variables, str, ThisOnly = .TRUE., UnfoundFatal=.TRUE. )

    PrecSolvers => ListGetIntegerArray( Params,'Prec Solvers', UnfoundFatal=.TRUE.)
    SlaveMaxCnt = SIZE(PrecSolvers)

    ! Note: cycles 4 and 6 are quite not the same as in Hypre AMS!
    ! The residual gets updated after the first smoother step.
    AmsCycleType = ListGetInteger( Params,'Ams Cycle Type', Found )
    IF( Found ) THEN
      SELECT CASE ( AmsCycleType )
      CASE (1)
        AmsCycle = [0,1,2,1,0]
      CASE (2) 
        AmsCycle = [10,11,2]
      CASE (3)
        AmsCycle = [0,2,1,2,0]
      CASE (4)
        AmsCycle = [12,0,1,0]
      CASE (5)
        AmsCycle = [0,1,0,2,0,1,0]
      CASE (6) 
        AmsCycle = [11,0,2,0]
      CASE (7)
        AmsCycle = [0,2,0,1,0,2,0]
      CASE (8) 
        AmsCycle = [0,11,2,0]
      CASE (11) 
        AmsCycle = [0,1,3,4,5,4,3,1,0]
      CASE (12) 
        AmsCycle = [10,11,13,14,15]
      CASE (13) 
        AmsCycle = [0,3,4,5,1,5,4,3,0]
      CASE DEFAULT
        CALL Fatal('SlavePrecComplex','Unknown "Ams Cycle Type": '//I2S(AmsCycleType))
      END SELECT
    ELSE    
      TmpArray => ListGetIntegerArray( Params,'Ams Cycle', Found)
      IF( Found ) THEN
        AmsCycle = TmpArray
      ELSE       
        ! If not given initialize to simple multiplicative scheme: 0120
        ALLOCATE(AmsCycle(SlaveMaxCnt+2))
        AmsCycle = 0
        DO i=1,SlaveMaxCnt 
          AmsCycle(1+i) = i
        END DO
      END IF
    END IF
    PrecIndMax = SIZE(AmsCycle)
    
    IF(pVar % Dofs /= dofs ) THEN
      CALL Fatal('SlavePrec','Residual should have the same count of DOFs as primary variable!')
    END IF
    IF(n /= SIZE(pVar % Values) ) THEN
      CALL Fatal('SlavePrec','Residual should have same size as primary variable!')
    END IF
    res => pVar % Values

    CALL ShortRealToLongReal(v,res,m)

    str = ListGetString( Params,'Preconditioning Update',UnfoundFatal=.TRUE.)
    pVar => VariableGet( Mesh % Variables, str, ThisOnly = .TRUE., UnfoundFatal=.TRUE. )
    IF(pVar % Dofs /= dofs ) THEN
      CALL Fatal('SlavePrec','Update should have the same count of DOFs as primary variable!')
    END IF
    IF(n /= SIZE(pVar % Values) ) THEN
      CALL Fatal('SlavePrec','Update should have same size as primary variable!')
    END IF
    dx => pVar % Values

    ! Check whether the residual corresponds to a scaled linear system
    ScaleRHS = ListGetLogical(Params, 'Linear System Scaling', Found, DefValue = .TRUE.)

    ! This is a counter such that we have have different parameters for different cycles.
    SmoothCnt = 0
    
    ALLOCATE(r(n))
    IF( ParEnv % PEs > 1 ) ALLOCATE(zshort(m), rshort(m))
    NULLIFY(z)
    
    ! If we have more than one precondioning solvers assume that they are additive.
    !------------------------------------------------------------------------------
    DO PrecInd = 1, PrecIndMax

      SlaveInd = AmsCycle(PrecInd)
      
      ! If the value of operator is >=10 then we assume the operator to be additive i.e.
      ! residual is not updated after the phase.
      Additive = ( SlaveInd/10 > 0)
      SlaveInd = MODULO(SlaveInd,10)

      ! This is a rather dirty way to solve just one component at a time
      IF(SlaveInd > SlaveMaxCnt ) THEN
        i = SlaveInd - SlaveMaxCnt
        CALL ListAddInteger(CurrentModel % Simulation,'Ams Active Component',i)
        SlaveInd = SlaveMaxCnt         
      END IF
      
      dx(1:n) = 0.0_dp
      
      IF( SlaveInd == 0 ) THEN
        CALL TailoredSmooth(dx,res)
      ELSE
        IF (ScaleRHS) THEN
          ! Perform back-scaling since Amat may be a scaled creature, and preconditioner solvers want unscaled stuff.
          CALL ScaleLinearSystemVectors(AMat, res, n, BackScaling = .TRUE.)
        END IF
        
        ! (dx,res) are the vectors that should go in here by their name
        CALL DefaultSlaveSolvers( Solver, 'Prec Solvers', SlaveInd = SlaveInd )
        
        IF (ScaleRHS) THEN
          ! Transform the search direction so that it corresponds to the scaled linear system
          CALL ScaleLinearSystemVectors(AMat, res, n, dx)
        END IF
      END IF
      
      ! If we just have one step in the cycle
      IF( PrecIndMax == 1) EXIT
      
      ! This is just to test that the suggested search direction is a good one.
      ! Ideally we need to multiply by "1" to get minimum norm.
      !CALL ExperimentalStuff()

      ! Sum up cumulative solution
      IF(PrecInd == 1) THEN
        ALLOCATE(z(n))
        z(1:n) = dx(1:n)
      ELSE
        z(1:n) = z(1:n) + dx(1:n)
      END IF
      
      ! If the solution is multiplicative we need to modify the residual
      IF(.NOT. Additive .AND. PrecInd < PrecIndMax ) THEN 
        ! Calculate remaining residual by using the cumulative solution
        r(1:n) = 0.0_dp
        IF( ParEnv % PEs > 1 ) THEN
          ! The serial matvec, mimicked with its parallel equivalent: the local
          ! matrix only carries this partition's share of a split row, so a
          ! plain local product is incomplete at the interface. SParMatrixVectorVals
          ! is the routine HUTIter itself uses for the same product: local SpMV
          ! plus an MPI exchange that sums in the neighbours' interface contribution.
          ! It works on the short (owned-dofs-only) vector convention.
          CALL ParallelVector( Amat, zshort, z )
          CALL SParMatrixVectorVals( zshort, rshort, .FALSE. )
          CALL PartitionVector( Amat, r, rshort )
          ! "v" is short (owned dofs only); rebuild the long vector before combining.
          CALL PartitionVector( Amat, res, v(1:m) )
          res(1:n) = res(1:n) - r(1:n)
        ELSE
          CALL MatrixVectorMultiply(Amat, z, r)
          res(1:n) = v(1:n) - r(1:n)
        END IF
      END IF
    END DO
    !--------------------------------------------------------------------------

    DEALLOCATE(r)

    ! At final solver revert the cumulative solution back to origonal vectors.
    IF(PrecIndMax > 1) THEN
      dx(1:n) = z(1:n)
      CALL ShortRealToLongReal(v,res)
      DEALLOCATE(z)
    END IF

#if 1
    CALL LongRealToShortReal(dx,u)
#else
    IF( ParEnv % PEs > 1 ) THEN
      DEALLOCATE(zshort, rshort)
      CALL ParallelVector( Amat, u(1:m), dx )
    ELSE
      u(1:n) = dx(1:n)
    END IF
#endif
    
  CONTAINS

    SUBROUTINE ShortRealToLongReal(v,res,m)
      REAL(KIND=dp) v(*)
      REAL(KIND=dp) :: res(:)
      INTEGER, OPTIONAL :: m

      INTEGER :: i,j,n
      
      n = Amat % NumberOfRows
      
      IF( ParEnv % PEs > 1 ) THEN
        ! In parallel "v" is short (only owned dofs), and "res" is long (also shared dofs).
        !res(1:n) = v(1:n)
        j = 0
        DO i=1,n
          IF( Amat % ParallelInfo % Neighbourlist(i) % Neighbours(1) == Parenv % Mype ) THEN
            j=j+1
            res(i) = v(j)
          ELSE
            res(i) = 0.0_dp
          END IF
        END DO        
        IF(PRESENT(m)) m = j
      ELSE
        res(1:n) = v(1:n)
        IF(PRESENT(m)) m = n
      END IF
      
    END SUBROUTINE ShortRealToLongReal


    SUBROUTINE LongRealToShortReal(res,v)
      REAL(KIND=dp) v(*)
      REAL(KIND=dp) :: res(:)

      INTEGER :: i,j,n
      
      n = Amat % NumberOfRows
      
      IF( ParEnv % PEs > 1 ) THEN
        j = 0
        DO i=1,n
          IF( Amat % ParallelInfo % Neighbourlist(i) % Neighbours(1) == Parenv % Mype ) THEN
            j=j+1
            v(j) = res(i)
          END IF
        END DO
      ELSE
        v(1:n) = res(1:n) 
      END IF
      
    END SUBROUTINE LongRealToShortReal
      
    
    SUBROUTINE ExperimentalStuff(dx,res)
      REAL(KIND=dp) :: dx(:), res(:)
      REAL(KIND=dp) :: rn, bn

      IF( ListGetLogical( Params,'MG Smoother Normalize Guess',Found) )  THEN
        CALL MatrixVectorMultiply( Amat, dx, r)
        rn = SUM( r(1:n)**2 )
        bn = SUM( r(1:n) * res(1:n) )
        IF( rn > TINY( rn ) ) THEN
          bn = bn / rn
          dx(1:n) = dx(1:n) * bn
          WRITE( Message,'(A,ES12.3)') 'Preconditioning Normalizing Factor: ',bn
          CALL Info('SlavePrec',Message,Level=6)
        END IF

      END IF
    END SUBROUTINE ExperimentalStuff

    
    SUBROUTINE TailoredSmooth(dx,res)
      REAL(KIND=dp) :: dx(:), res(:)
      LOGICAL :: DoMask

      SmoothCnt = SmoothCnt + 1
      
      DoMask = .FALSE.
      str = ListGetString(Params,'MG Smoother')
      IF(len_TRIM(str) >= 6 ) THEN
        DoMask = (str(1:6) == 'masked')
      END IF
      IF(.NOT. DoMask) THEN
        DoMask = ListGetLogical(Params,'Linear System Skip Mask', Found )
      END IF

      r(1:n) = 0.0_dp
      IF(DoMask) THEN
        BLOCK
          IF(.NOT. ASSOCIATED(Amat % SkipMask)) THEN
            CALL Fatal('TailoredSmooth','SkipMask not associated but here we are!?')
          END IF
          RNorm = MGSmooth( Solver, Amat, Mesh, dx, res, r, &
              SmoothCnt, dofs, SkipMask = Amat % SkipMask )
        END BLOCK
      ELSE
        RNorm = MGSmooth( Solver, Amat, Mesh, dx, res, r, SmoothCnt, dofs )
      END IF

      ! MGSmooth only updates dx at owned rows; broadcast the fresh value to
      ! every partition holding a non-owned copy, or it stays frozen at
      ! whatever it was before this sweep.
      IF( ParEnv % PEs > 1 ) THEN
#if 0 
        CALL ParallelVector( Amat, zshort, dx )
        CALL PartitionVector( Amat, dx, zshort )
        CALL ParallelSumVector( Amat, dx )
#endif
      END IF
      
    END SUBROUTINE TailoredSmooth


!-------------------------------------------------------------------------------
  END SUBROUTINE SlavePrec
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
!> The complex version corresponding to the subroutine SlavePrec
!-------------------------------------------------------------------------------
  SUBROUTINE SlavePrecComplex(u,v,ipar)
!-------------------------------------------------------------------------------
    USE DefUtils
    USE Smoothers, ONLY : MGSmooth
    USE GeneralUtils, ONLY : ComplexVariableValues
    IMPLICIT NONE
    COMPLEX(KIND=dp) u(*)  !< the correction returned to create a new solution
    COMPLEX(KIND=dp) v(*)  !< right-hand side (the current residual)
    INTEGER :: ipar(*)  !< parameters for HutIter
!-------------------------------------------------------------------------------
    TYPE(Solver_t), POINTER :: Solver
    TYPE(ValueList_t), POINTER :: Params
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Variable_t), POINTER :: pVar
    TYPE(Matrix_t), POINTER :: Amat
    REAL(KIND=dp), POINTER :: res(:), dx(:), r(:), z(:)
    ! Complex views of the interleaved (Re,Im) reals behind res and dx, so that
    ! the transfers to and from the complex vectors v and u are contiguous
    ! copies rather than pairs of stride-2 gathers and scatters.
    REAL(KIND=dp), ALLOCATABLE :: zshort(:), rshort(:)
    INTEGER, POINTER :: PrecSolvers(:), TmpArray(:) 
    INTEGER, ALLOCATABLE :: AmsCycle(:)
    REAL(KIND=dp) :: rnorm
    LOGICAL :: Found, ScaleRHS, Additive
    CHARACTER(MAX_NAME_LEN) :: str
    INTEGER :: SlaveInd, SlaveMaxCnt, PrecInd, PrecIndMax, AmsCycleType, SmoothCnt
    INTEGER :: i, n, m, DOFs
!-------------------------------------------------------------------------------

    Solver => CurrentModel % Solver
    Params => Solver % Values
    Mesh => Solver % Mesh
    Amat => Solver % Matrix
    n = SIZE(Solver % Variable % Values)
    DOFs = Solver % Variable % dofs
    NULLIFY(r)
    
    str = ListGetString( Params,'Preconditioning Residual', UnfoundFatal=.TRUE.)
    pVar => VariableGet( Mesh % Variables, str, ThisOnly = .TRUE., UnfoundFatal=.TRUE. )

    PrecSolvers => ListGetIntegerArray( Params,'Prec Solvers', UnfoundFatal=.TRUE.)
    SlaveMaxCnt = SIZE(PrecSolvers)

    ! Note: cycles 4 and 6 are quite not the same as in Hypre AMS!
    ! The residual gets updated after the first smoother step.
    AmsCycleType = ListGetInteger( Params,'Ams Cycle Type', Found )
    IF( Found ) THEN
      SELECT CASE ( AmsCycleType )
      CASE (1)
        AmsCycle = [0,1,2,1,0]
      CASE (2) 
        AmsCycle = [10,11,2]
      CASE (3)
        AmsCycle = [0,2,1,2,0]
      CASE (4)
        AmsCycle = [12,0,1,0]
      CASE (5)
        AmsCycle = [0,1,0,2,0,1,0]
      CASE (6) 
        AmsCycle = [11,0,2,0]
      CASE (7)
        AmsCycle = [0,2,0,1,0,2,0]
      CASE (8) 
        AmsCycle = [0,11,2,0]
      CASE (11) 
        AmsCycle = [0,1,3,4,5,4,3,1,0]
      CASE (12) 
        AmsCycle = [10,11,13,14,15]
      CASE (13) 
        AmsCycle = [0,3,4,5,1,5,4,3,0]
      CASE DEFAULT
        CALL Fatal('SlavePrecComplex','Unknown "Ams Cycle Type": '//I2S(AmsCycleType))
      END SELECT
    ELSE    
      TmpArray => ListGetIntegerArray( Params,'Ams Cycle', Found)
      IF( Found ) THEN
        AmsCycle = TmpArray
      ELSE       
        ! If not given initialize to simple multiplicative scheme: 0120
        ALLOCATE(AmsCycle(SlaveMaxCnt+2))
        AmsCycle = 0
        DO i=1,SlaveMaxCnt 
          AmsCycle(1+i) = i
        END DO
      END IF
    END IF
    PrecIndMax = SIZE(AmsCycle)
    
    IF(pVar % Dofs /= dofs ) THEN
      CALL Fatal('SlavePrecComplex','Residual should have the same count of DOFs as primary variable!')
    END IF
    IF(n /= SIZE(pVar % Values) ) THEN
      CALL Fatal('SlavePrecComplex','Residual should have same size as primary variable!')
    END IF
    res => pVar % Values

    CALL CmplxShortToRealLong(v,res,m)

    str = ListGetString( Params,'Preconditioning Update', UnfoundFatal=.TRUE.)
    pVar => VariableGet( Mesh % Variables, str, ThisOnly = .TRUE., UnfoundFatal=.TRUE. )

    IF(pVar % Dofs /= dofs ) THEN
      CALL Fatal('SlavePrecComplex','Update should have the same count of DOFs as primary variable!')
    END IF
    IF(n /= SIZE(pVar % Values) ) THEN
      CALL Fatal('SlavePrecComplex','Update should have same size as primary variable!')
    END IF
    dx => pVar % Values

    ! Check whether the residual corresponds to a scaled linear system
    ScaleRHS = ListGetLogical(Params, 'Linear System Scaling', Found, DefValue = .TRUE.)

    ! This is a counter such that we have have different parameters for different cycles.
    SmoothCnt = 0
     
    ALLOCATE(r(n))
    IF( ParEnv % PEs > 1 ) ALLOCATE(zshort(m), rshort(m))
    NULLIFY(z)
    
    ! If we have more than one precondioning solvers assume that they are additive.
    !------------------------------------------------------------------------------
    DO PrecInd = 1, PrecIndMax

      SlaveInd = AmsCycle(PrecInd)
      
      ! If the value of operator is >=10 then we assume the operator to be additive i.e.
      ! residual is not updated after the phase.
      Additive = ( SlaveInd/10 > 0)
      SlaveInd = MODULO(SlaveInd,10)

      ! This is a rather dirty way to solve just one component at a time
      IF(SlaveInd > SlaveMaxCnt ) THEN
        i = SlaveInd - SlaveMaxCnt
        CALL ListAddInteger(CurrentModel % Simulation,'Ams Active Component',i)
        SlaveInd = SlaveMaxCnt         
      END IF

      dx(1:n) = 0.0_dp

      IF( SlaveInd == 0 ) THEN
        CALL TailoredSmoothZ(dx,res)   
      ELSE
        IF (ScaleRHS) THEN
          ! Perform back-scaling since Amat may be a scaled creature, and preconditioner solvers want unscaled stuff.
          CALL ScaleLinearSystemVectors(AMat, res, n, BackScaling = .TRUE.)
        END IF

        ! (dx,res) are the vectors that should go in here by their name
        CALL DefaultSlaveSolvers( Solver, 'Prec Solvers', SlaveInd = SlaveInd )

        IF (ScaleRHS) THEN
          ! Transform the search direction so that it corresponds to the scaled linear system
          CALL ScaleLinearSystemVectors(AMat, res, n, dx)
        END IF
      END IF
        
      ! If we just have one step in the cycle
      IF( PrecIndMax == 1) EXIT

      ! Sum up cumulative solution
      IF(PrecInd == 1) THEN
        ALLOCATE(z(n))
        z(1:n) = dx(1:n)
      ELSE
        z(1:n) = z(1:n) + dx(1:n)
      END IF

      ! If the solution is multiplicative we need to modify the residual
      IF(.NOT. Additive .AND. PrecInd < PrecIndMax ) THEN 
        ! Calculate remaining residual by using the cumulative solution
        r(1:n) = 0.0_dp        
        IF( ParEnv % PEs > 1 ) THEN
          CALL ParallelVector( Amat, zshort, z )
          CALL SParMatrixVectorVals( zshort, rshort, .FALSE. )
          CALL PartitionVector( Amat, r, rshort )
        ELSE
          CALL MatrixVectorMultiply(Amat, z, r)
        END IF
        CALL CmplxShortToRealLong(v,res)
        res(1:n) = res(1:n) - r(1:n)      
      END IF
    END DO
    !--------------------------------------------------------------------------
    DEALLOCATE(r)

    ! At final solver revert the cumulative solution back to origonal vectors.
    IF(PrecIndMax > 1) THEN
      dx(1:n) = z(1:n)
      DEALLOCATE(z)
      CALL CmplxShortToRealLong(v,res)
    END IF    

    IF( ParEnv % PEs > 1 ) THEN
      DEALLOCATE(zshort, rshort)
    END IF    
    CALL RealLongToCmplxShort(dx,u)

    
  CONTAINS

    ! Copy incoming complex vector to real valued serial or parallel vector
    ! since the data going to auxiliary spaces is presented as real vector. 
    SUBROUTINE CmplxShortToRealLong(v,res,m)
      COMPLEX(KIND=dp) v(*)
      REAL(KIND=dp) :: res(:)
      INTEGER, OPTIONAL :: m
      
      INTEGER :: i,j,n

      n = Amat % NumberOfRows
      
      IF( ParEnv % PEs > 1 ) THEN
        ! In parallel "v" is short (only owned dofs), and "res" is long (also shared dofs).
        j = 0
        DO i=1,n/2
          IF( Amat % ParallelInfo % Neighbourlist(2*i-1) % Neighbours(1) == Parenv % Mype ) THEN
            j=j+1            
            res(2*i-1) = REAL(v(j))
            res(2*i) = AIMAG(v(j))
          ELSE
            res(2*i-1:2*i) = 0.0_dp
          END IF
        END DO
        IF(PRESENT(m)) m = 2*j
      ELSE
        DO i=1,n/2
          res(2*i-1) = REAL(v(i))
          res(2*i) = AIMAG(v(i))
        END DO
        IF(PRESENT(m)) m = n
      END IF
           
    END SUBROUTINE CmplxShortToRealLong

    ! Does the opposite to previous   
    SUBROUTINE RealLongToCmplxShort(res,v)
      REAL(KIND=dp) :: res(:)
      COMPLEX(KIND=dp) v(*)
      
      INTEGER :: i,j,n

      n = Amat % NumberOfRows
      
      IF( ParEnv % PEs > 1 ) THEN
        ! In parallel "v" is short (only owned dofs), and "res" is long (also shared dofs).
        j = 0
        DO i=1,n/2
          ! We assume same neighbours for "2*i-1" and "2*i" dofs.
          IF( Amat % ParallelInfo % Neighbourlist(2*i-1) % Neighbours(1) == Parenv % Mype ) THEN
            j=j+1
            v(j)=CMPLX(res(2*i-1),res(2*i))

            IF( Amat % ParallelInfo % Neighbourlist(2*i) % Neighbours(1) /= Parenv % Mype ) THEN
              CALL Fatal('RealToLongComplexShort','Inconsistent!')
            END IF
          END IF
        END DO
      ELSE
        DO i=1,n/2
          v(i) = CMPLX(res(2*i-1),res(2*i))
        END DO
      END IF

    END SUBROUTINE RealLongToCmplxShort

    
    SUBROUTINE ExperimentalStuffZ(dx,res)
      REAL(KIND=dp) :: dx(:), res(:)
      REAL(KIND=dp) :: rn, bnre, bnim

      IF( ListGetLogical( Params,'MG Smoother Normalize Guess',Found) )  THEN

        CALL MatrixVectorMultiply( Amat, dx, r)
        rn = SUM( r(1:n)**2 )
        bnre = SUM( r(1:n) * res(1:n) )
        bnim = SUM( r(1:n:2) * res(2:n:2) - r(2:n:2) * res(1:n:2) )

        IF( rn > TINY( rn ) ) THEN
          bnre = bnre / rn
          bnim = bnim / rn 
#if 0
          ! This does not seem to help ...
          res(1:n) = dx(1:n)
          dx(1:n:2) = bnre * r(1:n:2) - bnim * r(2:n:2)
          dx(2:n:2) = bnim * r(1:n:2) + bnre * r(2:n:2)
#else
          dx(1:n) = dx(1:n) * bnre
#endif
          WRITE( Message,'(A,2ES12.3)') 'Preconditioning Normalizing Factor: ',bnre,bnim
          CALL Info('SlavePrecComplex',Message,Level=6)
        END IF
      END IF

    END SUBROUTINE ExperimentalStuffZ


    ! This is just to test that the suggested search direction is a good one.
    ! Ideally we need to multiply by "1" to get minimum norm.
    SUBROUTINE TailoredSmoothZ(dx,res)
      REAL(KIND=dp) :: dx(:), res(:)
      LOGICAL :: DoMask
      
      SmoothCnt = SmoothCnt + 1
      
      DoMask = .FALSE.
      str = ListGetString(Params,'MG Smoother')
      IF(len_TRIM(str) >= 6 ) THEN
        DoMask = (str(1:6) == 'masked')
      END IF
      IF(.NOT. DoMask) THEN
        DoMask = ListGetLogical(Params,'Linear System Skip Mask', Found )
      END IF

      r(1:n) = 0.0_dp
      IF(DoMask) THEN
        BLOCK
          IF(.NOT. ASSOCIATED(Amat % SkipMask)) THEN
            CALL Fatal('TailoredSmoothZ','SkipMask not associated but here we are!?')
          END IF
          RNorm = MGSmooth( Solver, Amat, Mesh, dx, res, r, &
              SmoothCnt, dofs, SkipMask = Amat % SkipMask )
        END BLOCK
      ELSE
        RNorm = MGSmooth( Solver, Amat, Mesh, dx, res, r, SmoothCnt, dofs )
      END IF

      ! For jacobi this is not needed!
#if 0
      ! MGSmooth only updates dx at owned rows; broadcast the fresh value to
      ! every partition holding a non-owned copy, or it stays frozen at
      ! whatever it was before this sweep.
      IF( ParEnv % PEs > 1 ) THEN
        CALL ParallelVector( Amat, zshort, dx )
        CALL PartitionVector( Amat, dx, zshort )
        CALL ParallelSumVector( Amat, dx )
      END IF
#endif
      
    END SUBROUTINE TailoredSmoothZ

    

!-------------------------------------------------------------------------------
  END SUBROUTINE SlavePrecComplex
!-------------------------------------------------------------------------------



!> \}

!> \}


!------------------------------------------------------------------------------
!> Set up (or refresh) the "direct" preconditioner: a direct factorization of a
!> related matrix, used as preconditioner for a Krylov method on the full system.
!>
!> This makes sense when the preconditioning matrix differs from the system:
!> - a real system with (re,im) pairs of unknowns (A % RealComplex, 'Linear System Real
!>   Complex'), e.g. the exact Newton Jacobian of a time-harmonic problem with its conjugate
!>   part. A complex method (zmumps, cmumps, zmumpslocal) factorizes the complex-linear part,
!>   x = (A11+A22)/2, y = (A21-A12)/2 for each block [A11 A12; A21 A22]; the MUMPS interfaces
!>   form it directly from the real matrix (MatrixComplexEntry in DirectSolve).
!> - the same matrix in lower precision (smumps for real, cmumps for complex systems).
!> - a factorization that is kept over several solves while the matrix changes slowly
!>   ('Linear System Preconditioning Refactorize Interval / Tolerance').
!>
!> Keywords (solver section):
!>   Linear System Preconditioning = "direct"
!>   Linear System Direct Method = zmumps | cmumps | smumps | dmumps | mumps | mumpslocal |
!>     zmumpslocal | umfpack ...
!>   Linear System Preconditioning Refactorize Interval = Integer  (default 1: every solve)
!>   Linear System Preconditioning Refactorize Tolerance = Real  (refactorize only while the
!>     nonlinear change is at least this; the first nonlinear iteration always refactorizes)
!>   Linear System Preconditioning Refactorize Growth = Real  (default 2: refactorize anyway when a
!>     solve with a reused factorization needed more than this times the iterations of the last
!>     solve with a fresh one)
!>   Linear System Preconditioning Regularization = Real eps  (default 0). A real shift of the
!>     diagonal of the factorized matrix only; the Krylov method still solves the system. For a
!>     singular system, e.g. an ungauged A-formulation with nonconducting regions, the factorization
!>     would otherwise put a huge gradient part into the correction. For (re,im) pairs, with the
!>     complex coefficient x+iy of the diagonal 2x2 block (x: e.g. curl-curl, y: conductivity term),
!>     the shift is eps*|x| where there is no conductivity term, and eps*min(|x|,|y|) where there is
!>     one: the shift stays well below the conductivity term also where that is small (e.g. a weakly
!>     conducting air), which then keeps fixing the gradient part. Otherwise the shift is eps*|a_ii|.
!>     With a single precision method (smumps, cmumps) eps must be well above its precision
!>     (e.g. 1e-5), otherwise the shift is lost in the rounding; a warning is given then.
!> Keywords starting with "mumps" are passed on to the direct solver.
!> In parallel a distributed method (mumps, zmumps, cmumps, smumps) factorizes the whole system,
!> as in serial. A local one (mumpslocal, zmumpslocal, umfpack) factorizes only the block of the
!> rows and columns owned by each partition: block Jacobi.
!------------------------------------------------------------------------------
  SUBROUTINE DirectPrecCreate( A, Solver )
!------------------------------------------------------------------------------
    USE DefUtils
    IMPLICIT NONE
    TYPE(Matrix_t), TARGET :: A
    TYPE(Solver_t) :: Solver
!------------------------------------------------------------------------------
    TYPE(Matrix_t), POINTER :: P, Owner, S
    TYPE(Solver_t), POINTER :: sv
    TYPE(ValueList_t), POINTER :: Params
    TYPE(Variable_t), POINTER :: iterV
    CHARACTER(:), ALLOCATABLE :: Method
    LOGICAL :: Found, PrecComplex, Alias, Refact, NewMatrix, LastFresh, Distributed
    INTEGER :: Interval, Cnt, i, j, n, nnz, NonlinIter, Apps, FreshApps
    INTEGER(KIND=8) :: Hash
    REAL(KIND=dp) :: Tol, Growth, Regul
    CHARACTER(*), PARAMETER :: Caller = 'DirectPrecCreate'
!------------------------------------------------------------------------------
    Params => Solver % Values

    IF( A % FORMAT /= MATRIX_CRS ) THEN
      CALL Fatal(Caller,'The "direct" preconditioner needs a CRS matrix!')
    END IF

    Method = ListGetString( Params,'Linear System Direct Method', Found )
    IF(.NOT. Found ) Method = 'mumps'

    ! In parallel the method decides what is factorized:
    ! - a local method (mumpslocal, zmumpslocal, umfpack): each partition factorizes the block of
    !   its own rows and columns, A here (see SParIterSolver). This is block Jacobi: the couplings
    !   between the partitions are left to the Krylov method.
    ! - a distributed method (mumps, dmumps, zmumps, cmumps, smumps): the whole system, i.e. the
    !   same preconditioner as in serial. It is factorized from the full local matrix of the
    !   partition (A % EMatrix, with its ParallelInfo), all partitions together.
    Distributed = .FALSE.
    S => A
    IF( ParEnv % PEs > 1 ) THEN
      SELECT CASE( Method )
      CASE( 'mumps', 'dmumps', 'zmumps', 'cmumps', 'smumps' )
        Distributed = .TRUE.
        S => A % EMatrix
        IF( .NOT. ASSOCIATED( S ) ) CALL Fatal(Caller,'Full local matrix not available!')
        IF( .NOT. ASSOCIATED( S % ParallelInfo ) ) CALL Fatal(Caller,'Full local matrix without ParallelInfo!')
      CASE( 'mumpslocal', 'zmumpslocal', 'umfpack', 'big umfpack' )
        CONTINUE
      CASE DEFAULT
        CALL Fatal(Caller,'Method "'//TRIM(Method)//'" not available in parallel, use a distributed '//&
            'one (e.g. "zmumps") or a local one for block Jacobi (e.g. "zmumpslocal")')
      END SELECT
      IF( S % FORMAT /= MATRIX_CRS ) CALL Fatal(Caller,'The "direct" preconditioner needs a CRS matrix!')
    END IF

    ! A real system with (re,im) pairs (S % RealComplex) factorized by a complex method: the
    ! factorization takes the complex-linear part of each 2x2 block (see MatrixComplexEntry).
    PrecComplex = S % COMPLEX
    IF( S % RealComplex ) PrecComplex = ( Method == 'zmumps' .OR. Method == 'cmumps' .OR. &
        Method == 'zmumpslocal' )

    n = S % NumberOfRows
    nnz = S % Rows(n+1) - 1

    ! Fingerprint of the structure of A, to see whether it changed since the factorization
    Hash = 0
    DO i=1,n
      DO j=S % Rows(i), S % Rows(i+1)-1
        Hash = MOD( Hash * 31_8 + INT(S % Cols(j),8) * INT(i,8), 2305843009213693951_8 )
      END DO
    END DO

    ! The preconditioner is kept with the solver's own matrix. If A is that matrix, the
    ! preconditioning matrix shares its structure and values (the factorization is made from
    ! the values at that time, MUMPS keeps its own copy). If A is a temporary one built for
    ! each solve (e.g. with circuits or constraints added), the preconditioning matrix owns
    ! copies, so that the factorization survives.
    IF( ASSOCIATED( Solver % Matrix ) ) THEN
      Owner => Solver % Matrix
    ELSE
      Owner => S
    END IF
    Alias = ASSOCIATED( Owner, S )

    ! A regularized preconditioning matrix needs values of its own
    Regul = ListGetCReal( Params,'Linear System Preconditioning Regularization', Found )
    IF( Regul < 0.0_dp ) CALL Fatal(Caller,'Negative "Linear System Preconditioning Regularization"!')
    IF( Regul > 0.0_dp ) Alias = .FALSE.

    ! Do we need a new preconditioning matrix (first call or changed structure)?
    P => Owner % PrecMatrix
    NewMatrix = .NOT. ASSOCIATED( P )
    IF( .NOT. NewMatrix ) THEN
      NewMatrix = P % NumberOfRows /= n .OR. ( P % COMPLEX .NEQV. S % COMPLEX ) .OR. &
          ( P % RealComplex .NEQV. S % RealComplex ) .OR. &
          ( Alias .NEQV. ListGetLogical( P % Solver % Values,'Direct Prec Alias', Found ) )
      IF( .NOT. NewMatrix .AND. Alias ) NewMatrix = .NOT. ASSOCIATED( P % Values, S % Values )
      IF( .NOT. NewMatrix ) NewMatrix = ( ListGetInteger( P % Solver % Values,'Direct Prec Nnz', Found ) /= nnz )
      IF( .NOT. NewMatrix ) NewMatrix = ( NINT( ListGetConstReal( P % Solver % Values,'Direct Prec Hash', Found ) ) &
          /= INT( MOD( Hash, 1000000007_8 ) ) )
      IF( .NOT. NewMatrix ) NewMatrix = ( Distributed .NEQV. &
          ListGetLogical( P % Solver % Values,'Direct Prec Distributed', Found ) )
    END IF
    ! The factorization of a distributed matrix is collective: start over everywhere or nowhere
    IF( Distributed ) NewMatrix = ( ParallelReduction( MERGE(1,0,NewMatrix), 2 ) > 0 )
    IF( NewMatrix .AND. ASSOCIATED( P ) ) THEN
      CALL Info(Caller,'Matrix structure changed, starting over',Level=6)
      CALL DirectPrecFree( Owner )
      P => NULL()
    END IF

    IF( NewMatrix ) THEN
      P => AllocateMatrix()
      P % FORMAT = MATRIX_CRS
      P % NumberOfRows = n
      IF( Alias ) THEN
        P % Rows => S % Rows
        P % Cols => S % Cols
        P % Diag => S % Diag
        P % Values => S % Values
      ELSE
        ALLOCATE( P % Rows(n+1), P % Cols(nnz), P % Diag(n), P % Values(nnz) )
        P % Rows = S % Rows(1:n+1)
        P % Cols = S % Cols(1:nnz)
        P % Diag = S % Diag(1:n)
      END IF
      P % ExtraDOFs = S % ExtraDOFs
      P % Comm = S % Comm
      P % COMPLEX = S % COMPLEX
      P % RealComplex = S % RealComplex
      P % Symmetric = .FALSE.

      ALLOCATE( sv )
      CALL ListAddString( sv % Values,'Linear System Direct Method', Method )
      CALL ListAddLogical( sv % Values,'Linear System Free Factorization', .FALSE. )
      CALL ListCopyPrefixedKeywords( Params, sv % Values, 'linear system preconditioning direct' )
      BLOCK
        TYPE(ValueListEntry_t), POINTER :: ptr
        ptr => Params % Head
        DO WHILE( ASSOCIATED( ptr ) )
          IF( ptr % NameLen > 5 ) THEN
            IF( ptr % Name(1:5) == 'mumps' ) CALL ListCopyItem( ptr, sv % Values, ptr % Name(1:ptr % NameLen) )
          END IF
          ptr => ptr % Next
        END DO
      END BLOCK
      P % Solver => sv
      Owner % PrecMatrix => P
      CALL ListAddInteger( sv % Values,'Direct Prec Nnz', nnz )
      CALL ListAddLogical( sv % Values,'Direct Prec Alias', Alias )
      CALL ListAddLogical( sv % Values,'Direct Prec Distributed', Distributed )
      CALL ListAddConstReal( sv % Values,'Direct Prec Hash', REAL( MOD( Hash, 1000000007_8 ), dp ) )
      Cnt = 0

      IF( S % RealComplex .AND. PrecComplex .AND. .NOT. S % COMPLEX ) THEN
        CALL Info(Caller,'Preconditioning with the complex-linear part, method: '//Method,Level=5)
      ELSE
        CALL Info(Caller,'Preconditioning with the system matrix, method: '//Method,Level=5)
      END IF

      ! A single precision factorization does not see a shift below its precision: the values are
      ! rounded to single precision, and the shifted pivots would be dominated by roundoff anyway.
      IF( Regul > 0.0_dp .AND. Regul < 10 * EPSILON(1.0) .AND. &
          ( Method == 'smumps' .OR. Method == 'cmumps' ) ) THEN
        WRITE( Message,'(A,ES9.2,A,ES9.2,A)') 'Regularization', Regul, ' is lost in single precision '//&
            '"'//Method//'", use at least ~', 10 * EPSILON(1.0), ' (e.g. 1e-5)'
        CALL Warn(Caller,Message)
      END IF
    ELSE
      sv => P % Solver
      Cnt = ListGetInteger( sv % Values,'Direct Prec Count', Found )
    END IF

    ! The parallel structures of the full local matrix are borrowed, not copied. They are
    ! refreshed for every solve, since the matrix may be rebuilt for each one (e.g. the collection
    ! matrix with circuits). The MUMPS interfaces read them only when factorizing; the solves
    ! use what the factorization stored in P. DirectPrecFree does not release them.
    IF( Distributed ) THEN
      P % ParallelInfo => S % ParallelInfo
      P % Perm => S % Perm
      P % Comm = S % Comm
    END IF

    ! Applications (= Krylov iterations) of the previous solve
    Apps = ListGetInteger( sv % Values,'Direct Prec Applications', Found )
    FreshApps = ListGetInteger( sv % Values,'Direct Prec Fresh Applications', Found )
    LastFresh = ListGetLogical( sv % Values,'Direct Prec Last Fresh', Found )
    IF( LastFresh ) FreshApps = Apps
    CALL ListAddInteger( sv % Values,'Direct Prec Fresh Applications', FreshApps )
    CALL ListAddInteger( sv % Values,'Direct Prec Applications', 0 )

    ! Refactorize now?
    Refact = NewMatrix
    IF( .NOT. Refact ) THEN
      Interval = ListGetInteger( Params,'Linear System Preconditioning Refactorize Interval', Found )
      IF( .NOT. Found .OR. Interval < 1 ) Interval = 1
      Refact = ( MOD( Cnt, Interval ) == 0 )

      Tol = ListGetCReal( Params,'Linear System Preconditioning Refactorize Tolerance', Found )
      IF( Found .AND. Refact ) THEN
        NonlinIter = 0
        iterV => VariableGet( Solver % Mesh % Variables, 'nonlin iter' )
        IF( ASSOCIATED( iterV ) ) NonlinIter = NINT( iterV % Values(1) )
        IF( NonlinIter > 1 .AND. ASSOCIATED( Solver % Variable ) ) THEN
          IF( Solver % Variable % NonlinChange < Tol ) Refact = .FALSE.
        END IF
      END IF

      ! The reused factorization did not do well enough last time
      IF( .NOT. Refact .AND. .NOT. LastFresh ) THEN
        Growth = ListGetCReal( Params,'Linear System Preconditioning Refactorize Growth', Found )
        IF( .NOT. Found ) Growth = 2.0_dp
        IF( Apps > Growth * MAX( FreshApps, 5 ) ) THEN
          CALL Info(Caller,'Iterations grew from '//I2S(FreshApps)//' to '//I2S(Apps)//&
              ', refactorizing',Level=6)
          Refact = .TRUE.
        END IF
      END IF
    END IF
    IF( Distributed ) Refact = ( ParallelReduction( MERGE(1,0,Refact), 2 ) > 0 )
    CALL ListAddLogical( sv % Values,'Direct Prec Last Fresh', Refact )
    Cnt = Cnt + 1
    CALL ListAddInteger( sv % Values,'Direct Prec Count', Cnt )

    IF( .NOT. Refact ) THEN
      CALL Info(Caller,'Reusing the factorization',Level=6)
      CALL ListAddLogical( sv % Values,'Linear System Refactorize', .FALSE. )
      RETURN
    END IF

    IF( .NOT. Alias ) P % Values = S % Values(1:nnz)

    ! Regularization, see the keywords above. In parallel the diagonal of a shared dof is a partial
    ! sum in each partition, the shifts are summed alike by the distributed factorization.
    IF( Regul > 0.0_dp ) THEN
      IF( ( P % COMPLEX .OR. P % RealComplex ) .AND. MODULO(n,2) == 0 ) THEN
        BLOCK
          INTEGER :: k, j11, j12, j21, j22
          REAL(KIND=dp) :: x, y, shift
          DO k=1,n/2
            j11 = PrecEntry( 2*k-1, 2*k-1 ); j12 = PrecEntry( 2*k-1, 2*k )
            j21 = PrecEntry( 2*k, 2*k-1 );   j22 = PrecEntry( 2*k, 2*k )
            IF( j11 == 0 .OR. j22 == 0 ) CYCLE
            x = ( P % Values(j11) + P % Values(j22) ) / 2
            y = 0.0_dp
            IF( j12 > 0 .AND. j21 > 0 ) y = ( P % Values(j21) - P % Values(j12) ) / 2
            IF( ABS(y) <= EPSILON(x) * ABS(x) ) THEN
              shift = Regul * ABS(x)
            ELSE
              shift = Regul * MIN( ABS(x), ABS(y) )
            END IF
            shift = SIGN( shift, x )
            P % Values(j11) = P % Values(j11) + shift
            P % Values(j22) = P % Values(j22) + shift
          END DO
        END BLOCK
      ELSE
        DO i=1,n
          j = PrecEntry( i, i )
          IF( j > 0 ) P % Values(j) = P % Values(j) * ( 1.0_dp + Regul )
        END DO
      END IF
      WRITE( Message,'(A,ES10.3)') 'Regularized the diagonal, factor: ', Regul
      CALL Info(Caller,Message,Level=6)
    END IF

    CALL Info(Caller,'Factorization at next application',Level=6)
    CALL ListAddLogical( sv % Values,'Linear System Refactorize', .TRUE. )

  CONTAINS

    !> Position of entry (row,col) of the preconditioning matrix, 0 if not in its structure
    FUNCTION PrecEntry( row, col ) RESULT( pos )
      INTEGER :: row, col, pos
      INTEGER :: l
      pos = 0
      DO l=P % Rows(row), P % Rows(row+1)-1
        IF( P % Cols(l) == col ) THEN
          pos = l; RETURN
        END IF
      END DO
    END FUNCTION PrecEntry
!------------------------------------------------------------------------------
  END SUBROUTINE DirectPrecCreate
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Release the "direct" preconditioner of matrix A.
!------------------------------------------------------------------------------
  SUBROUTINE DirectPrecFree( A )
!------------------------------------------------------------------------------
    USE DefUtils
    IMPLICIT NONE
    TYPE(Matrix_t) :: A
    TYPE(Matrix_t), POINTER :: P
    TYPE(Solver_t), POINTER :: sv
    LOGICAL :: Found

    P => A % PrecMatrix
    IF( .NOT. ASSOCIATED( P ) ) RETURN
    A % PrecMatrix => NULL()
    ! borrowed from the full local matrix in parallel, see DirectPrecCreate
    P % ParallelInfo => NULL(); P % Perm => NULL()
    sv => P % Solver
    IF( ASSOCIATED( sv ) ) THEN
      IF( ListGetLogical( sv % Values,'Direct Prec Alias', Found ) ) THEN
        ! structure and values belong to the system matrix
        P % Rows => NULL(); P % Cols => NULL(); P % Diag => NULL(); P % Values => NULL()
      END IF
    END IF
    CALL FreeMatrix( P )
    IF( ASSOCIATED( sv ) ) DEALLOCATE( sv )
!------------------------------------------------------------------------------
  END SUBROUTINE DirectPrecFree
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Apply the "direct" preconditioner, real system: u = P^-1 v.
!------------------------------------------------------------------------------
  SUBROUTINE DirectPrec( u, v, ipar )
!------------------------------------------------------------------------------
    USE DefUtils
    IMPLICIT NONE
    INTEGER :: ipar(*)
    REAL(KIND=dp) :: u(*), v(*)
!------------------------------------------------------------------------------
    INTEGER :: n

    n = ipar(3)
    CALL DirectPrecSolve( u, v, n, 'DirectPrec' )
!------------------------------------------------------------------------------
  END SUBROUTINE DirectPrec
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Apply the "direct" preconditioner, complex system: u = P^-1 v.
!------------------------------------------------------------------------------
  SUBROUTINE DirectPrecComplex( u, v, ipar )
!------------------------------------------------------------------------------
    USE DefUtils
    IMPLICIT NONE
    INTEGER :: ipar(*)
    COMPLEX(KIND=dp) :: u(*), v(*)
!------------------------------------------------------------------------------
    REAL(KIND=dp), ALLOCATABLE :: ru(:), rv(:)
    INTEGER :: i, n

    n = ipar(3)
    ALLOCATE( ru(2*n), rv(2*n) )
    DO i=1,n
      rv(2*i-1) = REAL( v(i) )
      rv(2*i)   = AIMAG( v(i) )
    END DO
    CALL DirectPrecSolve( ru, rv, 2*n, 'DirectPrecComplex' )
    DO i=1,n
      u(i) = CMPLX( ru(2*i-1), ru(2*i), KIND=dp )
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE DirectPrecComplex
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> u = P^-1 v for the "direct" preconditioner, u and v real, of the n rows the Krylov method
!> works with. In parallel these are the rows owned by this partition: for a distributed
!> factorization they are placed in the full local vector, and MUMPS sums the r.h.s. of the
!> partitions, so the other rows are zero. All partitions call this together.
!------------------------------------------------------------------------------
  SUBROUTINE DirectPrecSolve( u, v, n, Caller )
!------------------------------------------------------------------------------
    USE DefUtils
    IMPLICIT NONE
    INTEGER :: n
    REAL(KIND=dp) :: u(*), v(*)
    CHARACTER(*) :: Caller
!------------------------------------------------------------------------------
    TYPE(Matrix_t), POINTER :: A, P
    TYPE(Solver_t), POINTER :: sv
    REAL(KIND=dp), ALLOCATABLE :: x(:), b(:)
    LOGICAL :: Found
    INTEGER :: i, j, m

    A => GlobalMatrix
    P => A % PrecMatrix
    IF( .NOT. ASSOCIATED( P ) .AND. ASSOCIATED( CurrentModel % Solver % Matrix ) ) &
        P => CurrentModel % Solver % Matrix % PrecMatrix
    IF( .NOT. ASSOCIATED( P ) ) CALL Fatal(Caller,'Preconditioner not created!')
    sv => P % Solver

    IF( ListGetLogical( sv % Values,'Direct Prec Distributed', Found ) ) THEN
      m = P % NumberOfRows
      ALLOCATE( x(m), b(m) )
      b = 0.0_dp
      x = 0.0_dp
      j = 0
      DO i=1,m
        IF( P % ParallelInfo % NeighbourList(i) % Neighbours(1) == ParEnv % MyPE ) THEN
          j = j + 1
          IF( j <= n ) b(i) = v(j)
        END IF
      END DO
      IF( j /= n ) CALL Fatal(Caller,'Size mismatch: '//I2S(n)//' vs '//I2S(j)//' own rows')
      CALL DirectSolver( P, x, b, sv )
      j = 0
      DO i=1,m
        IF( P % ParallelInfo % NeighbourList(i) % Neighbours(1) == ParEnv % MyPE ) THEN
          j = j + 1
          u(j) = x(i)
        END IF
      END DO
    ELSE
      IF( n /= P % NumberOfRows ) CALL Fatal(Caller,'Size mismatch: '//I2S(n)//' vs '//I2S(P % NumberOfRows))
      ! a partition without own rows has nothing to factorize (block Jacobi)
      IF( n > 0 ) CALL DirectSolver( P, u(1:n), v(1:n), sv )
    END IF

    CALL ListAddInteger( sv % Values,'Direct Prec Applications', &
        ListGetInteger( sv % Values,'Direct Prec Applications', Found ) + 1 )
    ! factorized once, the following applications only solve
    IF( ListGetLogical( sv % Values,'Linear System Refactorize', Found ) ) &
        CALL ListAddLogical( sv % Values,'Linear System Refactorize', .FALSE. )
!------------------------------------------------------------------------------
  END SUBROUTINE DirectPrecSolve
!------------------------------------------------------------------------------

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
! *  Authors: Juha Ruokolainen, Peter Råback
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland 
! *
! *  Original Date: 01 Oct 1996
! *
! ****************************************************************************/

!> \ingroup ElmerLib 
!> \{

!------------------------------------------------------------------------------
!>  Module containing utilities for SplitFEM style of strategies.
!------------------------------------------------------------------------------

MODULE SplitFemUtils
  USE Types
  USE Lists
  USE ElementUtils, ONLY : FreeMatrix
  USE Interpolation, ONLY : CopyElementNodesFromMesh
  USE ElementDescription
  USE MatrixAssembly
  USE MeshBasics, ONLY : AllocateMesh, FindMeshEdges, MeshStabParams, SetCurrentMesh
  USE ModelDescription, ONLY : FreeMesh
  USE SolverBasics, ONLY : GaussPointsAdapt, VectorValuesRange
  USE SParIterComm, ONLY : CheckBuffer
  USE SolveCore, ONLY : SolveLinearSystem
  USE ParallelUtils
  USE MeshBasics, ONLY : PointInMesh, TransferCoordAndTime
  USE MeshTransform, ONLY : DetectExtrudedStructure
  USE MeshIO, ONLY : WriteMeshToDisk2
  
  IMPLICIT NONE

  PRIVATE
  
  LOGICAL, ALLOCATABLE :: CutDof(:)
  INTEGER, POINTER :: ExtendPerm(:) => NULL(), CutPerm(:) => NULL(), PhiPerm(:) => NULL(), XiPerm(:) => NULL()
  REAL(KIND=dp), POINTER :: ExtendValues(:) => NULL(), PhiValues(:) => NULL()
  INTEGER, POINTER :: AddActiveElements(:) => NULL(), UnsplitActiveElements(:) => NULL()
  ! For each element of the AddMesh the index of the original bulk element it was created from.
  INTEGER, POINTER :: AddMeshOrigElement(:) => NULL()
  REAL(KIND=dp), ALLOCATABLE, TARGET :: CutInterp(:)
  INTEGER, POINTER :: TopPointer(:) => NULL(), BotPointer(:) => NULL()
  TYPE(Matrix_t), POINTER :: NodeMatrix => NULL()
  INTEGER :: SplitFemBody = -1
  ! Are the SplitFEM inside/outside/interface body ids currently applied to the original mesh?
  LOGICAL :: SplitFEMBodiesSet = .FALSE.
  ! Are the SplitFEM field variables currently swapped to their original nodal storage?
  LOGICAL :: SplitFEMVarsSwapped = .FALSE.
  LOGICAL :: SplitFEMExtruded = .FALSE., SplitFEM3D = .FALSE.
  CHARACTER(:), ALLOCATABLE :: CutStr
  INTEGER :: CutDofs = 0
  INTEGER :: nCase(20)
  TYPE PrevPolylineVals_t
    REAL(KIND=dp), ALLOCATABLE :: Vals(:)
  END TYPE PrevPolylineVals_t
  REAL(KIND=dp), ALLOCATABLE :: PrevPolyline(:,:), PrevPolylineInterp(:)
  LOGICAL, ALLOCATABLE :: PrevPolylineInside(:)
  TYPE(PrevPolylineVals_t), ALLOCATABLE :: PrevPolylineVals(:)
  TYPE SplitFEMExported_t
    TYPE(Variable_t), POINTER :: Var => NULL()
    INTEGER, POINTER :: OrigPerm(:) => NULL()
    REAL(KIND=dp), POINTER :: OrigValues(:) => NULL(), OrigPrevValues(:,:) => NULL()
  END TYPE SplitFEMExported_t
  TYPE(SplitFEMExported_t), ALLOCATABLE :: SplitExp(:)
  INTEGER :: nSplitExp = 0
  REAL(KIND=dp), PARAMETER :: FrontTol = 1.0e6_dp * AEPS
  REAL(KIND=dp), PARAMETER :: FrontInsideOffset = 1.0e-3_dp, FrontFoldCos = -0.9_dp, FrontNormalMin = 0.1_dp

#define DEBUG_ORIENT 0
#if DEBUG_ORIENT
  REAL(KIND=dp) :: SplitFEMCenter(3)
#endif

    
  PUBLIC :: CreateSplitFEMMatrix, CreateSplitFEMMesh, CreateSplitFEMPerm, CreateSplitFEMAddMesh, &
      SplitFEMVariableExtrapolate, SplitFEMSetOrigMesh, SplitFEMSetAddMesh, SplitFEMLevelSetUpdate, &
      CutInterfaceBC, CutInterfaceBulk, CutInterfaceCheck, CreateSplitFEMVariable, &
      SplitFEMRevert, SetSplitFEMBodies, SplitFEMOutput, SplitFEMEnrichVariable, &
      SplitFEMSetBodies, SplitFEMRevertBodies, SplitFEMSwapVariables, SplitFEMNewlyCovered

  PUBLIC :: CutInterp, AddMeshOrigElement
  
  TYPE(Mesh_t), POINTER :: SplitFEMOrigMesh => NULL(), SplitFEMAddMesh => NULL()
  
    
CONTAINS

  
  ! Given a levelset function create a permutation that tells which
  ! edges and which nodes are being cut by the zero levelset.
  ! Optionally also create a permutation for the outside mesh. 
  !------------------------------------------------------------------
  SUBROUTINE CreateSplitFEMPerm(Model,Solver,UpdateCoords)
    TYPE(Model_t)  :: Model
    TYPE(Solver_t) :: Solver
    LOGICAL :: UpdateCoords

    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(ValueList_t), POINTER :: Params

    INTEGER :: i,i1,i2,j,j1,j2,k,nn,ne,body_in,body_out,body_cut,InsideCnt(3)
    REAL(KIND=dp) :: h1,h2,hprod,NodeEps,EdgeEps,r
    INTEGER, POINTER :: NodeIndexes(:)
    TYPE(Variable_t), POINTER :: Var, PhiVar
    TYPE(Element_t), POINTER :: Element
    LOGICAL :: Found, PassiveInside, PassiveOutside, UseAbsEps, Hit
    REAL(KIND=dp), POINTER :: xtmp(:)    
    LOGICAL :: UpdateOrigCoords
    CHARACTER(*), PARAMETER :: Caller = 'CreateSplitFEMPerm'

    CALL Info(Caller,'Creating permutation for SplitFEM',Level=20)
    
    Params => CurrentModel % Simulation
    Mesh => Solver % Mesh
    
    ! Memorize original nodal matrix and mesh
    NodeMatrix => Solver % Matrix
    SplitFEMOrigMesh => Solver % Mesh 
    
    UpdateOrigCoords = ListGetLogical( Params,'SplitFEM bodyfitted',Found )

    ! We always need mesh edges since the new dofs are created in intersections of levelset and edge. 
    IF(ASSOCIATED(Mesh % edges)) THEN
      CALL Info(Caller,'Mesh edges already created!',Level=12)
    ELSE
      CALL Info(Caller,'Create element edges',Level=10)
      CALL FindMeshEdges( Mesh )
      
      ! We need global numbering for the edges that we use for the unique numbering of new nodes
      IF( ParEnv % PEs > 1 ) THEN
        CALL Info(Caller,'Numbering Mesh edges in parallel')
        CALL SParEdgeNumbering(Mesh)
      END IF
    END IF

    nn = Mesh % NumberOfNodes
    ne = Mesh % NumberOfEdges

    IF( UpdateCoords ) THEN
      i = SIZE(Mesh % Nodes % x)
      IF(i < nn + ne ) THEN
        CALL Info(Caller,'Enlarging node coordinates for edge cuts from '&
            //I2S(i)//' to '//I2S(nn+ne),Level=7)
        ALLOCATE(xtmp(nn))
        xtmp = Mesh % Nodes % x(1:nn)
        DEALLOCATE(Mesh % Nodes % x)
        ALLOCATE(Mesh % Nodes % x(nn+ne))
        Mesh % Nodes % x(1:nn) = xtmp

        xtmp = Mesh % Nodes % y(1:nn)
        DEALLOCATE(Mesh % Nodes % y)
        ALLOCATE(Mesh % Nodes % y(nn+ne))
        Mesh % Nodes % y(1:nn) = xtmp

        xtmp = Mesh % Nodes % z(1:nn)
        DEALLOCATE(Mesh % Nodes % z)
        ALLOCATE(Mesh % Nodes % z(nn+ne))
        Mesh % Nodes % z(1:nn) = xtmp
        DEALLOCATE(xtmp)

        ! Reset Coordinate variable to point to the right values
        Var => VariableGet(CurrentModel % Mesh % Variables,"Coordinate 1")
        Var % Values => Mesh % Nodes % x
        Var => VariableGet(CurrentModel % Mesh % Variables,"Coordinate 2")
        Var % Values => Mesh % Nodes % y
        Var => VariableGet(CurrentModel % Mesh % Variables,"Coordinate 3")
        Var % Values => Mesh % Nodes % z
      END IF
    END IF

    IF(.NOT. ALLOCATED(CutDof) ) THEN
      CALL Info(Caller,'Allocating "CutDof" field to indicate levelset cuts!',Level=20)
      ALLOCATE( CutDof(nn+ne) ) 
    END IF      
    CutDof = .FALSE.  

    ! We store the cut for future interpolation. 
    IF(.NOT. ALLOCATED(CutInterp)) THEN
      CALL Info(Caller,'Allocating "CutInterp" for edge related interpolation!',Level=20)
      ALLOCATE(CutInterp(ne))
    END IF
    CutInterp = 0.0_dp
          
    CutStr = ListGetString( Params,'Levelset Variable', Found)
    IF( .NOT. Found ) CutStr = "surface"

    PhiVar => VariableGet(Mesh % Variables, CutStr, ThisOnly=.TRUE.)
    IF(.NOT. ASSOCIATED(PhiVar) ) THEN
      CALL Fatal(Caller,'"Levelset Variable" not available: '//TRIM(CutStr))
    END IF
    PhiValues => PhiVar % Values
    PhiPerm => PhiVar % Perm
    IF( MAXVAL(PhiPerm) == 0 ) THEN
      CALL Fatal(Caller,'Variable not present anywhere: '//TRIM(PhiVar % Name))
    END IF
    
    body_in = ListGetInteger( Params,'SplitFEM Inside Body',Found )
    IF(.NOT. Found) body_in = CurrentModel % NumberOfBodies
    body_out = ListGetInteger( Params,'SplitFem Outside Body',Found )
    IF(.NOT. Found) body_out = body_in+1
    body_cut = MAX(body_in,body_out)

    NodeEps = ListGetCReal(Params,'SplitFem Epsilon',Found )
    IF(.NOT. Found) NodeEps = 1.0e-3

    UseAbsEps = ListGetLogical(Params,'SplitFEM Epsilon Absolute',Found ) 
   
    ! First mark the cut nodes.
    ! These could maybe be part of the same loop as well but I separated when testing something.
    DO i=1, ne
      NodeIndexes => Mesh % Edges(i) % NodeIndexes
      IF(ANY(PhiPerm(NodeIndexes) == 0)) CYCLE
      i1 = NodeIndexes(1)
      i2 = NodeIndexes(2)
      h1 = PhiValues(PhiPerm(i1))
      h2 = PhiValues(PhiPerm(i2))
      hprod = h1*h2            
      IF( hprod < 0.0_dp ) THEN
        Hit = .FALSE.
        IF( UseAbsEps ) THEN
          IF(ABS(h2) < NodeEps ) THEN
            CutDof(i2) = .TRUE.
            Hit = .TRUE.
          END IF
          IF(ABS(h1) < NodeEps ) THEN
            CutDof(i1) = .TRUE.
            Hit = .TRUE.
          END IF
        ELSE
          r = ABS(h2)/(ABS(h1)+ABS(h2))        
          IF( r <= NodeEps ) THEN
            CutDof(i2) = .TRUE.
            Hit = .TRUE.
          END IF
          IF((1.0-r < NodeEps) ) THEN
            CutDof(i1) = .TRUE.
            Hit = .TRUE.
          END IF
        END IF
      ELSE IF( ABS(hprod) < 1.0d-20 ) THEN
        ! Very fine hit, allthough the sign does not change on this edge.
        IF(ABS(h1) < 1.0e-10 ) CutDof(i1) = .TRUE. 
        IF(ABS(h2) < 1.0e-10 ) CutDof(i2) = .TRUE. 
      END IF
    END DO

    
    IF(ParEnv % PEs > 1 ) THEN
      BLOCK 
        INTEGER, POINTER :: Perm(:)
        INTEGER :: ni
        REAL(KIND=dp), POINTER :: CutDofR(:)

        ni = COUNT( CutDof(1:nn) .AND. Mesh % ParallelInfo % GInterface(1:nn) )
        ni = ParallelReduction( ni ) 

        IF( ni > 0 ) THEN
          ALLOCATE(CutDofR(nn),Perm(nn))
          CutDofR = 0.0_dp
          DO i=1,nn
            Perm(i) = i
          END DO

          WHERE( CutDof(1:nn) )
            CutDofR = 1.0_dp
          END WHERE
          CALL ExchangeNodalVec( Mesh % ParallelInfo, Perm, CutDofR, op = 2)
          DO i=1,nn
            IF(CutDofR(i) > 0.5_dp ) CutDof(i) = .TRUE.
          END DO
          DEALLOCATE(CutDofR, Perm )
        END IF
      END BLOCK
    END IF
    
    
    ! Then mark the edges trying to avoid nearby cuts.  
    InsideCnt = 0
    j = 0

    EdgeEps = ListGetCReal(Params,'SplitFem Edge Epsilon',Found )
    IF(.NOT. Found) EdgeEps = 10 * NodeEps 
    
    ! Create CutDof and CutInterp tables.
    ! For 2D these are final ones, for extruded 3D we will extend the values to 3D for
    ! XiPerm, CutDof and CutInterp. 
    DO i=1, ne
      NodeIndexes => Mesh % Edges(i) % NodeIndexes
      IF(ANY(PhiPerm(NodeIndexes)==0)) CYCLE
      i1 = NodeIndexes(1)
      i2 = NodeIndexes(2)
      h1 = PhiValues(PhiPerm(i1))
      h2 = PhiValues(PhiPerm(i2))
      hprod = h1*h2            
      IF( hprod < 0.0_dp ) THEN
        r = ABS(h2)/(ABS(h1)+ABS(h2))        
        Hit = .FALSE.

#if  0
        ! We may have a sloppier rule if the dof is already cut?
        ! If the rule is exactly the same then no need for separate loop.
        ! The idea is that we don't want to have edge being cut very close to node being cut.
        IF( r <= EdgeEps ) THEN
          IF(CutDof(i2)) CYCLE
        ELSE IF((1.0-r < EdgeEps) ) THEN
          IF(CutDof(i1)) CYCLE
        END IF
#else
        ! Do not cut an edge with a snapped end node: the snapped node already represents
        ! the edge's only zero. The EdgeEps test above misses edges nearly parallel to the
        ! interface, giving a hanging node and an interface element without a parent.
        IF( CutDof(i1) .OR. CutDof(i2) ) CYCLE
#endif
        j = j+1 
        CutDof(nn+i) = .TRUE.

        ! The interpolation weight should always be [0,1]
        CutInterp(i) = r

        ! We update nodes so that the element on-the-fly can point to then using NodeIndexes. 
        IF( UpdateCoords ) THEN
          Mesh % Nodes % x(nn+i) = (1-r) * Mesh % Nodes % x(i2) + r * Mesh % Nodes % x(i1)
          Mesh % Nodes % y(nn+i) = (1-r) * Mesh % Nodes % y(i2) + r * Mesh % Nodes % y(i1)
          Mesh % Nodes % z(nn+i) = (1-r) * Mesh % Nodes % z(i2) + r * Mesh % Nodes % z(i1)
        END IF
      END IF
    END DO

    i = COUNT(CutDof(1:nn))
    CALL Info(Caller,'Number of split nodes: '//I2S(i),Level=7)
    i = COUNT(CutDof(nn+1:nn+ne))
    CALL Info(Caller,'Number of cut edges: '//I2S(i),Level=7)   

    
    ! For extruded 3D meshes the levelset is given at the surface. Then inherit the
    ! interpolation from the top edges to other edges as well. 
    ! Other 3D meshes (e.g. tetrahedra) are cut directly as in 2D. 
    SplitFEMExtruded = .FALSE.
    SplitFEM3D = .FALSE.
    IF( Mesh % MeshDim == 3 ) THEN
      SplitFEMExtruded = ListGetLogical( Params,'SplitFEM Extruded Mesh',Found )
      IF(.NOT. Found) THEN
        ! Extruded meshes consist of wedges and bricks only.
        SplitFEMExtruded = .TRUE.
        DO i=1,Mesh % NumberOfBulkElements
          j = Mesh % Elements(i) % TYPE % ElementCode / 100
          IF( j /= 7 .AND. j /= 8 ) THEN
            SplitFEMExtruded = .FALSE.
            EXIT
          END IF
        END DO
      END IF
      IF( SplitFEMExtruded ) THEN
        CALL Info(Caller,'Assuming extruded 3D mesh with levelset given at the top',Level=7)
      ELSE
        CALL Info(Caller,'Cutting 3D mesh directly with the levelset',Level=7)
      END IF
      SplitFEM3D = .NOT. SplitFEMExtruded 
    END IF
    
    IF( SplitFEMExtruded ) THEN
      CALL Info(Caller,'Inherint surface cuts and interpolation to 3D mesh!',Level=7)
      ALLOCATE(XiPerm(SIZE(PhiPerm)))
      XiPerm = PhiPerm

      ! The extruded structure of the (original) mesh does not change between calls, so
      ! TopPointer and BotPointer are kept. Detect again only if the mesh size differs.
      IF( ASSOCIATED(TopPointer) ) THEN
        IF( SIZE(TopPointer) /= nn + ne ) THEN
          DEALLOCATE(TopPointer,BotPointer)
          TopPointer => NULL(); BotPointer => NULL()
        END IF
      END IF
      IF(.NOT. ASSOCIATED(TopPointer) ) THEN
        CALL ListAddNewInteger( Solver % Values,'Active Coordinate',3)
        CALL DetectExtrudedStructure( Mesh, Solver, &
            TopNodePointer = TopPointer, BotNodePointer = BotPointer, DoEdges = .TRUE. )
      END IF
      k = 0
      DO i=1,nn + ne
        j = TopPointer(i)
        IF(j>0 .AND. j /= i) THEN
          IF(i<=nn) THEN
            XiPerm(i) = PhiPerm(j)
          ELSE              
            CutInterp(i-nn) = CutInterp(j-nn)
          END IF
          CutDof(i) = CutDof(j)              
          k = k+1
        END IF
      END DO
      
      CALL Info(Caller,'Number of new entries in CutDof: '//I2S(k),Level=12)        
      i = COUNT(CutDof(1:nn))
      CALL Info(Caller,'Number of split nodes in 3D: '//I2S(i),Level=7)
      i = COUNT(CutDof(nn+1:nn+ne))
      CALL Info(Caller,'Number of cut edges in 3D: '//I2S(i),Level=7)

      ! Also set coordinates and CutInterp field for all extruded nodes and edges.
      ! Note that we may not directly inherit CutInterp field since there is a risk
      ! that ordering of nodes in Edges is not consistent!
      DO i=1, ne
        IF(.NOT. CutDof(nn+i)) CYCLE

        NodeIndexes => Mesh % Edges(i) % NodeIndexes
        i1 = NodeIndexes(1)
        i2 = NodeIndexes(2)
        
        j1 = TopPointer(i1)
        j2 = TopPointer(i2)
        IF(j1==i1) CYCLE

        h1 = PhiValues(PhiPerm(j1)) 
        h2 = PhiValues(PhiPerm(j2))
        hprod = h1*h2            
        IF( hprod < 0.0_dp ) THEN
          r = ABS(h2)/(ABS(h1)+ABS(h2))        
          CutInterp(i) = r
          ! We update nodes so that the element on-the-fly can point to then using NodeIndexes. 
          IF( UpdateCoords ) THEN
            Mesh % Nodes % x(nn+i) = (1-r) * Mesh % Nodes % x(i2) + r * Mesh % Nodes % x(i1)
            Mesh % Nodes % y(nn+i) = (1-r) * Mesh % Nodes % y(i2) + r * Mesh % Nodes % y(i1)
            Mesh % Nodes % z(nn+i) = (1-r) * Mesh % Nodes % z(i2) + r * Mesh % Nodes % z(i1)
          END IF
        END IF
      END DO
    ELSE
      XiPerm => PhiPerm      
    END IF

    
    ! Should we update the original coords for nodes which closely match the levelset but not exactly.
    ! This would be the case if we want to follow the body fitted shape of a object as closely as possible. 
    ! We would not want to do in transient cases where we need to use the same mesh again and again.
    IF(UpdateOrigCoords) THEN
      BLOCK 
        LOGICAL, ALLOCATABLE :: MovedNode(:)
        REAL(KIND=dp), ALLOCATABLE :: TmpCoords(:,:)
        ALLOCATE(MovedNode(nn), TmpCoords(nn,3))  
        MovedNode = .FALSE.
        TmpCoords = 0.0_dp
        DO i=1, Mesh % NumberOfEdges
          NodeIndexes => Mesh % Edges(i) % NodeIndexes
          IF(.NOT. ANY(CutDOF(NodeIndexes))) CYCLE
          i1 = NodeIndexes(1)
          i2 = NodeIndexes(2)
          h1 = PhiValues(XiPerm(i1))
          h2 = PhiValues(XiPerm(i2))
          hprod = h1*h2                    
          IF( hprod >= 0.0_dp ) CYCLE

          r = ABS(h2)/(ABS(h1)+ABS(h2))                        
          IF( r <= NodeEps ) THEN
            j = 2
          ELSE IF((1.0-r < NodeEps) ) THEN
            j = 1
          ELSE
            CYCLE
          END IF

          k = NodeIndexes(j)
          IF(.NOT. CutDof(k)) CYCLE
          IF(MovedNode(k)) CYCLE

          ! Move the node along the edge where we pass very close to the node.
          ! After we have moved, mark it as moved since we don't want to move it
          ! in several directions. 
          TmpCoords(k,1) = (1-r) * Mesh % Nodes % x(i2) + r * Mesh % Nodes % x(i1)
          TmpCoords(k,2) = (1-r) * Mesh % Nodes % y(i2) + r * Mesh % Nodes % y(i1)
          TmpCoords(k,3) = (1-r) * Mesh % Nodes % z(i2) + r * Mesh % Nodes % z(i1)
          MovedNode(k) = .TRUE.
        END DO
        k = COUNT(MovedNode)
        CALL Info(Caller,'Moved cut nodes to be exactly at zero levelset!')

        WHERE(MovedNode(1:nn))
          Mesh % Nodes % x(1:nn) = TmpCoords(1:nn,1)
          Mesh % Nodes % y(1:nn) = TmpCoords(1:nn,2)
          Mesh % Nodes % z(1:nn) = TmpCoords(1:nn,3)        
        END WHERE
        DEALLOCATE(MovedNode, TmpCoords)
      END BLOCK
    END IF

    
    IF(InfoActive(25)) THEN
      PRINT *,'CutInterp interval:',MINVAL(CutInterp),MAXVAL(CutInterp)    
      PRINT *,'Nodes split',COUNT(CutDof(1:nn))
      PRINT *,'Edges cut',COUNT(CutDof(nn+1:nn+ne))
    END IF

    CALL SetSplitFEMBodies(Model, Mesh, .FALSE.) 
    
    ! CutPerm is the reordered dofs for the SplitFEM mesh. 
    IF(.NOT. ASSOCIATED(CutPerm)) THEN
      ALLOCATE(CutPerm(nn+ne))
      CALL info(Caller,'Allocated CutPerm of size: '//I2S(nn+ne),Level=20)
    END IF
    CutPerm = 0

    PassiveOutside = ListGetLogical( Params,'SplitFEM Passive Outside',Found ) 
    IF(.NOT. Found ) PassiveOutside = (body_out == 0)
    PassiveInside = ListGetLogical( Params,'SplitFEM Passive Inside',Found ) 
    IF(.NOT. Found) PassiveInside = (body_in == 0)

    ! Set all cut dofs to exist.
    WHERE(CutDof)
      CutPerm = 1
    END WHERE
    IF( PassiveOutside ) THEN
      DO i=1,nn
        j = XiPerm(i)
        IF(j==0) CYCLE
        IF(PhiValues(j) < 0) CutPerm(i) = 1
      END DO
    ELSE IF( PassiveInside ) THEN
      DO i=1,nn
        j = XiPerm(i)
        IF(j==0) CYCLE
        IF(PhiValues(j) > 0) CutPerm(i) = 1
      END DO
    ELSE
      ! We both inside and outside exist. 
      CutPerm(1:nn) = 1
    END IF
    
    ! Number the dofs in the bandwidth optimized order of the nodal field, each cut dof next to its edge.
    BLOCK
      INTEGER, ALLOCATABLE :: SortKey(:), SortInd(:)
      INTEGER, POINTER :: OptPerm(:)
      INTEGER :: m, p1, p2
      OptPerm => NULL()
      IF( ASSOCIATED(Solver % Variable) ) THEN
        IF( ASSOCIATED(Solver % Variable % Perm) ) THEN
          IF( SIZE(Solver % Variable % Perm) >= nn ) OptPerm => Solver % Variable % Perm
        END IF
      END IF
      m = COUNT(CutPerm > 0)
      ALLOCATE(SortKey(m), SortInd(m))
      j = 0
      DO i=1,nn+ne
        IF(CutPerm(i) == 0) CYCLE
        j = j+1
        SortInd(j) = i
        IF(.NOT. ASSOCIATED(OptPerm)) THEN
          SortKey(j) = i
        ELSE IF(i <= nn) THEN
          p1 = OptPerm(i)
          IF(p1 == 0) p1 = nn + i
          SortKey(j) = 2*p1
        ELSE
          p1 = OptPerm(Mesh % Edges(i-nn) % NodeIndexes(1))
          IF(p1 == 0) p1 = 2*nn
          p2 = OptPerm(Mesh % Edges(i-nn) % NodeIndexes(2))
          IF(p2 == 0) p2 = 2*nn
          SortKey(j) = 2*MIN(p1,p2) + 1
        END IF
      END DO
      CALL SortI(m, SortKey, SortInd)
      DO j=1,m
        CutPerm(SortInd(j)) = j
      END DO
      j = m
      DEALLOCATE(SortKey, SortInd)
    END BLOCK
    k = COUNT(CutPerm(1:nn)>0) 
    CALL Info(Caller,'SplitFEM number of nodes: '//I2S(j)//' (original '//I2S(k)//')',Level=7)

    
    ! This is a dirty way to halt the progress when levelset goes beyond the planned
    ! outer boundaries.
    BLOCK
      TYPE(ValueList_t), POINTER :: BC    
      INTEGER :: bc_id
      k = Mesh % NumberOfBulkElements
      DO i=1,Mesh % NumberOfBoundaryElements
        Element => Mesh % Elements(k+i)
        NodeIndexes => Element % NodeIndexes      

        DO bc_id=1,CurrentModel % NumberOfBCs
          IF ( Element % BoundaryInfo % Constraint == CurrentModel % BCs(bc_id) % Tag ) EXIT
        END DO
        IF ( bc_id > CurrentModel % NumberOfBCs ) CYCLE     

        BC => CurrentModel % BCs(bc_id) % Values        
        IF(ListGetLogical(BC,'SplitFem Forbidden Boundary',Found ) ) THEN
          IF(ANY(CutPerm(nn+Element % EdgeIndexes)>0)) THEN
            CALL Fatal(Caller,'SplitFEM extends beyond forbidden boundaries!')
          END IF
        END IF
      END DO
    END BLOCK

#if DEBUG_ORIENT 
    r = HUGE(r)
    DO i=1,Mesh % NumberOfNodes
      j = XiPerm(i)
      IF(j==0) CYCLE
      IF(PhiValues(j) < r) THEN
        r = PhiValues(j)
        SplitFEMCenter(1) = Mesh % Nodes % x(i)
        SplitFEMCenter(2) = Mesh % Nodes % y(i)
        SplitFEMCenter(3) = Mesh % Nodes % z(i)
      END IF
    END DO
    PRINT *,'SplitFEMCenter:',SplitFEMCenter
#endif
    
    ! This is just counter for different split cases while developing the code. 
    nCase = 0
    Model % CutInterp => CutInterp
    
  END SUBROUTINE CreateSplitFEMPerm



  ! Enrich a nodal field by values at the zero levelset vs. edge crossings.
  ! This is meant for fields that are not actually solved by a PDE that would
  ! also contain a matrix. Hence we can leave the increased size to be, and
  ! do not have to shrink the size of the vector. Permutation and values
  ! need to be updated to correspond for the new split. 
  !------------------------------------------------------------------------
  SUBROUTINE SplitFEMEnrichVariable(Solver,Var)
    TYPE(Solver_t) :: Solver
    TYPE(Variable_t) :: Var

    TYPE(Mesh_t), POINTER :: Mesh
    INTEGER :: i,i1,i2,j,k,nn,ne,dofs,m
    REAL(KIND=dp) :: r
    INTEGER, POINTER :: Indexes(:), TmpPerm(:)
    REAL(KIND=dp), POINTER :: TmpValues(:)
    CHARACTER(*), PARAMETER :: Caller = 'SplitFEMPermEnrichVariable'


    Mesh => Solver % Mesh    
    nn = Mesh % NumberOfNodes   
    ne = Mesh % NumberOfEdges

    IF(ne == 0) THEN
      CALL Info(Caller,'No enriching of SplitFEM dofs possible without edges!',Level=20)
      RETURN
    END IF
    IF(.NOT. ALLOCATED(CutInterp)) THEN
      CALL Info(Caller,'No enriching of SplitFEM dofs possible without CutInterp!',Level=20)
      RETURN
    END IF

    CALL Info(Caller,'Enriching variable with SplitFEM dofs: '//TRIM(Var % Name),Level=12)

    dofs = Var % dofs
    IF( dofs > 1 ) THEN
      CALL Fatal(Caller,'Implemented so far only for 1 dofs!')
    END IF

    IF( SIZE( Var % Perm ) < nn + ne ) THEN
      NULLIFY( TmpPerm ) 
      ALLOCATE( TmpPerm(nn+ne) )
      TmpPerm(1:nn) = Var % Perm(1:nn)
      DEALLOCATE( Var % Perm ) 
      Var % Perm => TmpPerm 
    END IF

    Var % Perm(nn+1:nn+ne) = 0          
    m = MAXVAL(Var % Perm(1:nn))
    j = m
    DO i=1,Mesh % NumberOfEdges
      Indexes => Mesh % Edges(i) % NodeIndexes
      IF(ANY(Var % Perm(Indexes) == 0)) CYCLE
      IF(ANY(CutPerm(Indexes) == 0 )) CYCLE
      j = j+1
      Var % Perm(nn+i) = j
    END DO

    IF( SIZE( Var % Values ) < j )  THEN
      NULLIFY( TmpValues )
      ALLOCATE( TmpValues(j) )
      TmpValues(1:m) = Var % Values(1:m)
      DEALLOCATE(Var % Values)
      Var % Values => TmpValues      
    END IF
    k = SIZE(Var % Values)

    Var % Values(m+1:k) = 0.0_dp
    DO i=1,Mesh % NumberOfEdges
      j = Var % Perm(nn+i) 
      IF(j > 0) THEN
        i1 = Mesh % Edges(i) % NodeIndexes(1)
        i2 = Mesh % Edges(i) % NodeIndexes(2)
        r = cutInterp(i) 
        Var % Values(j) = (1-r) * Var % Values(Var % Perm(i2)) + r * Var % Values(Var % Perm(i1))
      END IF
    END DO

    Var % Type = Variable_on_splitfem

  END SUBROUTINE SplitFEMEnrichVariable
  

  
  ! Either set the material for SplitFEM usage or revert to the original.
  ! When we visit a new non-splitfem solver we need to set the Body Id's as they were.
  !-----------------------------------------------------------------------------------  
  SUBROUTINE SetSplitFEMBodies(Model,Mesh,Revert)

    TYPE(Model_t) :: Model
    TYPE(Mesh_t) :: Mesh
    LOGICAL :: Revert

    INTEGER :: body_in, body_out, body_cut
    TYPE(Element_t), POINTER :: Element
    INTEGER :: i,j,ne,nn,t
    INTEGER :: InsideCnt(3)
    INTEGER, POINTER :: NodeIndexes(:)
    LOGICAL :: Found
    REAL(KIND=dp) :: h1,h2
    TYPE(ValueList_t), POINTER :: Params
    CHARACTER(*), PARAMETER :: Caller = 'SetSplitFEMBodies'
        
    Params => Model % Simulation

    IF(Revert) THEN
      ! Nothing to do if the original body id's are already in place.
      IF(.NOT. SplitFEMBodiesSet) RETURN
      ! Revert to original body id's.
      ! If we don't do this then ActiveElements is spoiled.
      DO t=1,Mesh % NumberOfBulkElements
        Element => Mesh % Elements(t)
        IF(ALL(XiPerm(Element % NodeIndexes)>0)) THEN
          Element % BodyId = SplitFemBody
        END IF
      END DO
      SplitFEMBodiesSet = .FALSE.
      RETURN
    END IF

    ! Already applied: setting again would read the modified id's as the original ones.
    IF(SplitFEMBodiesSet) RETURN

    body_in = ListGetInteger( Params,'SplitFEM Inside Body',Found )
    IF(.NOT. Found) body_in = Model % NumberOfBodies
    body_out = ListGetInteger( Params,'SplitFem Outside Body',Found )
    IF(.NOT. Found) body_out = body_in+1
    body_cut = MAX(body_in,body_out)
    
    nn = Mesh % NumberOfNodes
    ne = Mesh % NumberOfEdges
    InsideCnt = 0

    ! Set the material for inside/outside or interface material.
    ! This way we do not need to have too complicated material sections.
    SplitFEMBody = 0
    DO i=1,Mesh % NumberOfBulkElements
      Element => Mesh % Elements(i)

      NodeIndexes => Element % NodeIndexes
      IF(ANY(XiPerm(NodeIndexes) == 0)) CYCLE

      ! So far we assume that there is only one body index used to define the SplitFEM region.
      ! We are tampering with the index, so we need to store it. 
      IF(SplitFEMBody == 0) THEN
        SplitFEMBody = Element % BodyId
      ELSE
        IF(SplitFemBody /= Element % BodyId ) THEN
          CALL Fatal(Caller,'Modify code to deal with several bodies!')
        END IF
      END IF

      j = -1
      IF(ANY(CutDof(nn + Element % EdgeIndexes)) ) THEN
        ! Some edge is split => interface element
        j = body_cut        
        InsideCnt(3) = InsideCnt(3)+1
      ELSE
        ! Also at interface element if we have diagonal split in a quad. 
        IF(Element % TYPE % ElementCode / 100 == 4 ) THEN
          IF(ALL(CutDof(NodeIndexes([1,3])))) THEN
            j = body_cut            
          ELSE IF(ALL(CutDof(NodeIndexes([2,4])))) THEN
            j = body_cut
          END IF
        END IF

        ! Ok, no interface. Use the min/max value to indicate whether this is inside/outside. 
        IF(j<0) THEN
          h1 = MAXVAL(PhiValues(XiPerm(NodeIndexes)))
          h2 = MINVAL(PhiValues(XiPerm(NodeIndexes)))
          IF(h1 > -h2) THEN
            InsideCnt(2) = InsideCnt(2)+1
            j = body_out
          ELSE
            InsideCnt(1) = InsideCnt(1)+1
            j = body_in
          END IF
        ELSE
          InsideCnt(3) = InsideCnt(3)+1
        END IF
      END IF

      Element % BodyId = j
    END DO

    SplitFEMBodiesSet = .TRUE.

    WRITE(Message,'(A,3I9)') 'Inside/outside element counts: ',InsideCnt
    CALL Info('SetSplitFEMBodies',Message,Level=25)

  END SUBROUTINE SetSplitFEMBodies


  !> Apply the SplitFEM inside/outside/interface body id's on the original mesh.
  !> Used around SplitFEM solvers so that other solvers always see the original bodies.
  SUBROUTINE SplitFEMSetBodies(Model)
    TYPE(Model_t) :: Model
    IF(.NOT. ASSOCIATED(SplitFEMOrigMesh)) RETURN
    IF(.NOT. ANY(Model % Solvers(1:Model % NumberOfSolvers) % SplitFEMActive)) RETURN
    IF(.NOT. ASSOCIATED(XiPerm) .OR. .NOT. ALLOCATED(CutDof)) RETURN
    IF(.NOT. ASSOCIATED(PhiValues)) RETURN
    CALL SetSplitFEMBodies(Model, SplitFEMOrigMesh, .FALSE.)
  END SUBROUTINE SplitFEMSetBodies


  !> Restore the original body id's on the original mesh.
  SUBROUTINE SplitFEMRevertBodies(Model)
    TYPE(Model_t) :: Model
    IF(.NOT. ASSOCIATED(SplitFEMOrigMesh)) RETURN
    IF(.NOT. ASSOCIATED(XiPerm)) RETURN
    CALL SetSplitFEMBodies(Model, SplitFEMOrigMesh, .TRUE.)
  END SUBROUTINE SplitFEMRevertBodies


  !> Swap the field variables of the SplitFEM solvers between the SplitFEM
  !> storage (Perm => CutPerm) and the original nodal storage kept in Solver % Orig*.
  !> ToOrig = .TRUE.  : make the original nodal fields visible, e.g. for non-SplitFEM solvers.
  !>                    The original values are kept up-to-date by SplitFEMVariableExtrapolate
  !>                    ("Copy Back Values", default True) after each SplitFEM solve.
  !> ToOrig = .FALSE. : restore the SplitFEM fields.
  SUBROUTINE SplitFEMSwapVariables(Model, ToOrig)
    TYPE(Model_t) :: Model
    LOGICAL :: ToOrig

    INTEGER :: k
    TYPE(Solver_t), POINTER :: pSolver
    TYPE(Variable_t), POINTER :: Var
    INTEGER, POINTER :: tPerm(:)
    REAL(KIND=dp), POINTER :: tValues(:), tPrevValues(:,:)

    IF( ToOrig .EQV. SplitFEMVarsSwapped ) RETURN

    DO k=1,Model % NumberOfSolvers
      pSolver => Model % Solvers(k)
      IF(.NOT. pSolver % SplitFEM ) CYCLE
      Var => pSolver % Variable
      IF(.NOT. ASSOCIATED(Var) ) CYCLE
      IF(.NOT. ASSOCIATED(pSolver % OrigValues) ) CYCLE

      IF( ToOrig ) THEN
        IF( Var % TYPE /= Variable_on_splitfem ) CYCLE
      ELSE
        IF( Var % TYPE /= Variable_on_nodes ) CYCLE
      END IF

      tPerm => Var % Perm
      tValues => Var % Values
      tPrevValues => Var % PrevValues

      Var % Perm => pSolver % OrigPerm
      Var % Values => pSolver % OrigValues
      Var % PrevValues => pSolver % OrigPrevValues

      pSolver % OrigPerm => tPerm
      pSolver % OrigValues => tValues
      pSolver % OrigPrevValues => tPrevValues

      IF( ToOrig ) THEN
        Var % TYPE = Variable_on_nodes
      ELSE
        Var % TYPE = Variable_on_splitfem
      END IF
    END DO

    DO k=1,nSplitExp
      IF(.NOT. ASSOCIATED(SplitExp(k) % OrigValues) ) CYCLE
      Var => SplitExp(k) % Var
      IF( ToOrig ) THEN
        IF( Var % TYPE /= Variable_on_splitfem ) CYCLE
        ! Exported fields are not copied back by DefaultFinish, so do it here
        CALL SplitFEMExportedCopyBack(k)
      ELSE
        IF( Var % TYPE /= Variable_on_nodes ) CYCLE
      END IF

      tPerm => Var % Perm
      tValues => Var % Values
      tPrevValues => Var % PrevValues

      Var % Perm => SplitExp(k) % OrigPerm
      Var % Values => SplitExp(k) % OrigValues
      Var % PrevValues => SplitExp(k) % OrigPrevValues

      SplitExp(k) % OrigPerm => tPerm
      SplitExp(k) % OrigValues => tValues
      SplitExp(k) % OrigPrevValues => tPrevValues

      IF( ToOrig ) THEN
        Var % TYPE = Variable_on_nodes
      ELSE
        Var % TYPE = Variable_on_splitfem
      END IF
    END DO

    SplitFEMVarsSwapped = ToOrig

  END SUBROUTINE SplitFEMSwapVariables


  !---------------------------------------------------------------------------------
  !> Give the exported variables named by "SplitFEM Exported Variable i" values at
  !> the cut points, like the primary variable.
  !---------------------------------------------------------------------------------
  SUBROUTINE CreateSplitFEMExported(Solver)
    TYPE(Solver_t) :: Solver

    TYPE(Variable_t), POINTER :: Var
    TYPE(SplitFEMExported_t), ALLOCATABLE :: Tmp(:)
    CHARACTER(:), ALLOCATABLE :: VarName
    INTEGER :: i,j,j1,j2,k,l,m,dofs,nn,ne,nsize
    INTEGER, POINTER :: NodeIndexes(:)
    REAL(KIND=dp) :: r
    REAL(KIND=dp), POINTER :: Vals(:), PrevVals(:,:)
    LOGICAL :: Found
    CHARACTER(*), PARAMETER :: Caller = 'CreateSplitFEMExported'

    nn = Solver % Mesh % NumberOfNodes
    ne = Solver % Mesh % NumberOfEdges

    DO i=1,100
      VarName = ListGetString(Solver % Values,'SplitFEM Exported Variable '//I2S(i),Found)
      IF(.NOT. Found) EXIT

      Var => VariableGet(Solver % Mesh % Variables, VarName, ThisOnly=.TRUE.)
      IF(.NOT. ASSOCIATED(Var)) CALL Fatal(Caller,'Variable not found: '//TRIM(VarName))

      l = 0
      DO k=1,nSplitExp
        IF(ASSOCIATED(SplitExp(k) % Var, Var)) l = k
      END DO
      IF(l == 0) THEN
        IF(.NOT. ALLOCATED(SplitExp)) ALLOCATE(SplitExp(4))
        IF(nSplitExp == SIZE(SplitExp)) THEN
          ALLOCATE(Tmp(2*nSplitExp))
          Tmp(1:nSplitExp) = SplitExp(1:nSplitExp)
          CALL MOVE_ALLOC(Tmp, SplitExp)
        END IF
        nSplitExp = nSplitExp + 1
        l = nSplitExp
        SplitExp(l) % Var => Var
      END IF

      ! If the field was prepared earlier start again from the nodal values.
      CALL SplitFEMExportedRestore(l)

      IF( Var % TYPE /= Variable_on_nodes ) THEN
        CALL Fatal(Caller,'Only nodal variables supported: '//TRIM(VarName))
      END IF
      CALL Info(Caller,'Creating SplitFEM storage for exported variable: '//TRIM(VarName),Level=10)

      dofs = Var % Dofs
      nsize = MAXVAL(CutPerm)
      SplitExp(l) % OrigPerm => Var % Perm
      SplitExp(l) % OrigValues => Var % Values
      SplitExp(l) % OrigPrevValues => Var % PrevValues

      ALLOCATE(Vals(dofs*nsize))
      Vals = 0.0_dp
      m = 0
      NULLIFY(PrevVals)
      IF(ASSOCIATED(Var % PrevValues)) THEN
        m = SIZE(Var % PrevValues,2)
        ALLOCATE(PrevVals(dofs*nsize,m))
        PrevVals = 0.0_dp
      END IF

      ! Initial values: nodal values, and at cut points interpolated along the edge
      DO j=1,nn+ne
        k = CutPerm(j)
        IF(k == 0) CYCLE
        IF(j <= nn) THEN
          j1 = SplitExp(l) % OrigPerm(j)
          IF(j1 == 0) CYCLE
          Vals(dofs*(k-1)+1:dofs*k) = SplitExp(l) % OrigValues(dofs*(j1-1)+1:dofs*j1)
          IF(m > 0) PrevVals(dofs*(k-1)+1:dofs*k,:) = SplitExp(l) % OrigPrevValues(dofs*(j1-1)+1:dofs*j1,:)
        ELSE
          r = CutInterp(j-nn)
          NodeIndexes => Solver % Mesh % Edges(j-nn) % NodeIndexes
          j1 = SplitExp(l) % OrigPerm(NodeIndexes(1))
          j2 = SplitExp(l) % OrigPerm(NodeIndexes(2))
          IF(j1 == 0 .OR. j2 == 0) CYCLE
          Vals(dofs*(k-1)+1:dofs*k) = r * SplitExp(l) % OrigValues(dofs*(j1-1)+1:dofs*j1) + &
              (1-r) * SplitExp(l) % OrigValues(dofs*(j2-1)+1:dofs*j2)
          IF(m > 0) PrevVals(dofs*(k-1)+1:dofs*k,:) = r * SplitExp(l) % OrigPrevValues(dofs*(j1-1)+1:dofs*j1,:) + &
              (1-r) * SplitExp(l) % OrigPrevValues(dofs*(j2-1)+1:dofs*j2,:)
        END IF
      END DO

      Var % Perm => CutPerm
      Var % Values => Vals
      IF(m > 0) Var % PrevValues => PrevVals
      Var % TYPE = Variable_on_splitfem
    END DO

  END SUBROUTINE CreateSplitFEMExported


  !---------------------------------------------------------------------------------
  !> Copy the values of a SplitFEM exported variable to its nodal storage.
  !---------------------------------------------------------------------------------
  SUBROUTINE SplitFEMExportedCopyBack(l)
    INTEGER :: l

    TYPE(Variable_t), POINTER :: Var
    INTEGER :: i,j,k,dofs

    Var => SplitExp(l) % Var
    dofs = Var % Dofs
    DO i=1,SIZE(SplitExp(l) % OrigPerm)
      IF(i > SIZE(Var % Perm)) EXIT
      j = Var % Perm(i)
      k = SplitExp(l) % OrigPerm(i)
      IF(j == 0 .OR. k == 0) CYCLE
      SplitExp(l) % OrigValues(dofs*(k-1)+1:dofs*k) = Var % Values(dofs*(j-1)+1:dofs*j)
    END DO

  END SUBROUTINE SplitFEMExportedCopyBack


  !---------------------------------------------------------------------------------
  !> Return a SplitFEM exported variable to its nodal storage, copying the values back.
  !---------------------------------------------------------------------------------
  SUBROUTINE SplitFEMExportedRestore(l)
    INTEGER :: l

    TYPE(Variable_t), POINTER :: Var

    IF(.NOT. ASSOCIATED(SplitExp(l) % OrigValues)) RETURN
    Var => SplitExp(l) % Var

    IF(Var % TYPE == Variable_on_splitfem) THEN
      CALL SplitFEMExportedCopyBack(l)
      DEALLOCATE(Var % Values)
      IF(ASSOCIATED(SplitExp(l) % OrigPrevValues)) DEALLOCATE(Var % PrevValues)
      Var % Perm => SplitExp(l) % OrigPerm
      Var % Values => SplitExp(l) % OrigValues
      Var % PrevValues => SplitExp(l) % OrigPrevValues
      Var % TYPE = Variable_on_nodes
    ELSE
      ! Swapped to the nodal storage: the split storage is held here
      DEALLOCATE(SplitExp(l) % OrigValues)
      IF(ASSOCIATED(Var % PrevValues)) DEALLOCATE(SplitExp(l) % OrigPrevValues)
    END IF
    NULLIFY(SplitExp(l) % OrigPerm, SplitExp(l) % OrigValues, SplitExp(l) % OrigPrevValues)

  END SUBROUTINE SplitFEMExportedRestore

  
  
  ! Given permutation make additional vector for containing the values of the splitfem
  ! field of the solver in question. Memorize the original nodal values.
  ! It is assumed that the splitfem field is "Solver % Variable" and the orginal
  ! values are contained within the Solver structure. 
  !---------------------------------------------------------------------------------
  SUBROUTINE CreateSplitFEMVariable(Solver)

    TYPE(Solver_t) :: Solver
    INTEGER :: i,j,j1,j2,k,m,dofs,nn,ne,nsize,PolylineCol,jinside
    REAL(KIND=dp), POINTER :: CutValues(:), PrevCutValues(:,:)
    REAL(KIND=dp) :: r, xc, yc, s, s0
    INTEGER, POINTER :: NodeIndexes(:)
    TYPE(Variable_t), POINTER :: Variable
    CHARACTER(*), PARAMETER :: Caller = 'CreateSplitFEMVariable'

    IF(.NOT. ASSOCIATED(Solver % Variable)) THEN
      CALL Info(Caller,'Solver % Variable not associated, doing nothing!')
      RETURN
    END IF

    Variable => Solver % Variable

    ! If the field was prepared earlier start again from the nodal values, as they may have changed.
    IF( Variable % TYPE == Variable_on_splitfem .AND. ASSOCIATED(Solver % OrigValues) ) THEN
      DEALLOCATE(Variable % Values)
      IF(ASSOCIATED(Variable % PrevValues)) DEALLOCATE(Variable % PrevValues)
      Variable % Perm => Solver % OrigPerm
      Variable % Values => Solver % OrigValues
      Variable % PrevValues => Solver % OrigPrevValues
      Variable % TYPE = Variable_on_nodes
    END IF

    IF( Variable % TYPE /= Variable_on_nodes ) THEN
      CALL Fatal(Caller,'Only nodal Variables supported, not: '//I2S(Variable % Type))
    END IF
    
    CALL Info(Caller,'Creating storage for the SplitFEM field variable: '//TRIM(Variable % Name),Level=10)
    
    nsize = MAXVAL(CutPerm)
    nn = Solver % Mesh % NumberOfNodes
    ne = Solver % Mesh % NumberOfEdges

    Solver % OrigPerm => Solver % Variable % Perm
    Solver % OrigValues => Solver % Variable % Values
    Solver % OrigPrevValues => Solver % Variable % PrevValues
    NULLIFY(Variable % Perm)
    NULLIFY(Variable % Values)
    NULLIFY(Variable % PrevValues)
    dofs = Solver % Variable % Dofs

    NULLIFY(CutValues)
    ALLOCATE(CutValues(dofs*nsize))
    CutValues = 0.0_dp
    ! Point the permutation and values to the newly allocated vectors.
    Variable % Perm => CutPerm
    Variable % Values => CutValues
    
    ! For transient problems do the same for PrevValues
    m = 0
    IF(ASSOCIATED(Solver % OrigPrevValues)) THEN
      NULLIFY(PrevCutValues)      
      m = SIZE(Solver % OrigPrevValues,2)
      ALLOCATE(PrevCutValues(dofs*nsize,m))
      PrevCutValues = 0.0_dp
      Variable % PrevValues => PrevCutValues
    END IF

    ! Is this field available on the front of the previous timestep?
    PolylineCol = 0
    IF(m > 0) PolylineCol = GetPolylineColumn(Solver, Variable)

    ! Copy nodal values as initial guess to split fem values. 
    DO i=1, nn + ne
      j = CutPerm(i)
      IF(j==0) CYCLE

      IF(i<=nn) THEN
        j1 = Solver % OrigPerm(i)
        DO k=1,dofs
          CutValues(dofs*(j-1)+k) = Solver % OrigValues(dofs*(j1-1)+k)
          IF(m>0) PrevCutValues(dofs*(j-1)+k,1:m) = Solver % OrigPrevValues(dofs*(j1-1)+k,1:m)
        END DO
      ELSE
        r = CutInterp(i-nn)
        NodeIndexes => Solver % Mesh % Edges(i-nn) % NodeIndexes
        j1 = Solver % OrigPerm(NodeIndexes(1))
        j2 = Solver % OrigPerm(NodeIndexes(2))
        
        DO k=1,dofs
          CutValues(dofs*(j-1)+k) = r * Solver % OrigValues(dofs*(j1-1)+k) + &
              (1-r) * Solver % OrigValues(dofs*(j2-1)+k)
          IF(m>0) PrevCutValues(dofs*(j-1)+k,1:m) = r * Solver % OrigPrevValues(dofs*(j1-1)+k,1:m) + &
              (1-r) * Solver % OrigPrevValues(dofs*(j2-1)+k,1:m)          
        END DO                

        ! The value above is only good if both ends of the edge were in the ice.
        IF(PolylineCol > 0) THEN
          IF(.NOT. ALL(PrevPolylineInside(NodeIndexes(1:2)))) THEN
            ! Distance of the new (s) and old (s0) front from the ice node, relative to the edge length.
            s = 1.0_dp
            s0 = 0.0_dp
            IF(PrevPolylineInterp(i-nn) >= 0.0_dp) THEN
              IF(PrevPolylineInside(NodeIndexes(1))) THEN
                jinside = j1
                s = 1-r
                s0 = 1-PrevPolylineInterp(i-nn)
              ELSE
                jinside = j2
                s = r
                s0 = PrevPolylineInterp(i-nn)
              END IF
            END IF

            IF(s0 > 0.0_dp .AND. s <= s0 * (1.0_dp + 1.0e-6_dp)) THEN
              ! Retreated within the edge, or not moved: the new cut node was in the ice, between the
              ! ice node and the old front.
              s = MIN(s / s0, 1.0_dp)
              DO k=1,dofs
                PrevCutValues(dofs*(j-1)+k,1) = (1-s) * Solver % OrigPrevValues(dofs*(jinside-1)+k,1) + &
                    s * PrevPolylineVals(Solver % SolverId) % Vals(dofs*(i-nn-1)+k)
              END DO
            ELSE
              ! Advanced: there was no ice here, so carry the value with the front.
              xc = r * Solver % Mesh % Nodes % x(NodeIndexes(1)) + (1-r) * Solver % Mesh % Nodes % x(NodeIndexes(2))
              yc = r * Solver % Mesh % Nodes % y(NodeIndexes(1)) + (1-r) * Solver % Mesh % Nodes % y(NodeIndexes(2))
              CALL GetPolylineValue(xc, yc, PolylineCol, PrevCutValues(dofs*(j-1)+1:dofs*j,1))
            END IF

            ! Use it as the initial guess too
            CutValues(dofs*(j-1)+1:dofs*j) = PrevCutValues(dofs*(j-1)+1:dofs*j,1)
          END IF
        END IF
      END IF        
    END DO

    Variable % Type = Variable_on_splitfem

    CALL CreateSplitFEMExported(Solver)
    
  END SUBROUTINE CreateSplitFEMVariable


  ! First column of the variable in PrevPolyline, or zero if the front of the previous timestep
  ! cannot be used. The variable must be listed as "Isoline Variable i".
  !---------------------------------------------------------------------------------
  FUNCTION GetPolylineColumn(Solver, Variable) RESULT(Col)
    TYPE(Solver_t) :: Solver
    TYPE(Variable_t) :: Variable
    INTEGER :: Col

    TYPE(Variable_t), POINTER :: Var
    CHARACTER(:), ALLOCATABLE :: str
    INTEGER :: i
    LOGICAL :: Found

    Col = 0
    IF(.NOT. ALLOCATED(PrevPolyline)) RETURN
    IF(SIZE(PrevPolylineInside) /= Solver % Mesh % NumberOfNodes) RETURN
    IF(SIZE(PrevPolylineInterp) /= Solver % Mesh % NumberOfEdges .OR. Solver % Mesh % MeshDim /= 2) RETURN
    IF(.NOT. ALLOCATED(PrevPolylineVals(Solver % SolverId) % Vals)) RETURN

    ! Columns 1-6 are the coordinates and levelset, then two columns for each dof.
    Col = 7
    DO i=1,100
      str = ListGetString(CurrentModel % Simulation,'isoline variable '//I2S(i), Found)
      IF(.NOT. Found) EXIT
      IF(str == CutStr) CYCLE
      IF(str == Variable % Name) RETURN
      Var => VariableGet(Solver % Mesh % Variables, str, ThisOnly=.TRUE.)
      IF(.NOT. ASSOCIATED(Var)) EXIT
      Col = Col + 2 * Var % Dofs
    END DO
    Col = 0

  END FUNCTION GetPolylineColumn


  ! Was this node (i <= nn) or cut point (i = nn + edge) outside the ice of the previous timestep?
  ! Same test as in CreateSplitFEMVariable. False when the previous front is not known.
  !---------------------------------------------------------------------------------
  FUNCTION SplitFEMNewlyCovered(Mesh, nn, i) RESULT(New)
    TYPE(Mesh_t) :: Mesh
    INTEGER :: nn, i
    LOGICAL :: New

    INTEGER :: e, n1, n2
    REAL(KIND=dp) :: r, s, s0

    New = .FALSE.
    IF(.NOT. ALLOCATED(PrevPolylineInside) .OR. .NOT. ALLOCATED(PrevPolylineInterp)) RETURN
    IF(SIZE(PrevPolylineInside) /= nn) RETURN

    IF(i <= nn) THEN
      New = .NOT. PrevPolylineInside(i)
      RETURN
    END IF

    e = i - nn
    IF(e > SIZE(PrevPolylineInterp)) RETURN
    n1 = Mesh % Edges(e) % NodeIndexes(1)
    n2 = Mesh % Edges(e) % NodeIndexes(2)
    IF(PrevPolylineInside(n1) .AND. PrevPolylineInside(n2)) RETURN

    ! Distance of the new (s) and old (s0) front from the ice node, relative to the edge length.
    r = CutInterp(e)
    s = 1.0_dp
    s0 = 0.0_dp
    IF(PrevPolylineInterp(e) >= 0.0_dp) THEN
      IF(PrevPolylineInside(n1)) THEN
        s = 1-r
        s0 = 1-PrevPolylineInterp(e)
      ELSE
        s = r
        s0 = PrevPolylineInterp(e)
      END IF
    END IF
    New = .NOT. (s0 > 0.0_dp .AND. s <= s0 * (1.0_dp + 1.0e-6_dp))

  END FUNCTION SplitFEMNewlyCovered


  ! Value at the point of the previous front that is closest to (xp,yp).
  !---------------------------------------------------------------------------------
  SUBROUTINE GetPolylineValue(xp, yp, Col, Vals)
    REAL(KIND=dp) :: xp, yp, Vals(:)
    INTEGER :: Col

    REAL(KIND=dp) :: dx, dy, s, smin, dist2, mindist2
    INTEGER :: i, k, imin

    mindist2 = HUGE(mindist2)
    DO i=1,SIZE(PrevPolyline,1)
      dx = PrevPolyline(i,2) - PrevPolyline(i,1)
      dy = PrevPolyline(i,4) - PrevPolyline(i,3)
      s = ( (xp-PrevPolyline(i,1))*dx + (yp-PrevPolyline(i,3))*dy ) / (dx**2 + dy**2)
      s = MIN( MAX( s, 0.0_dp), 1.0_dp )
      dist2 = (xp-PrevPolyline(i,1)-s*dx)**2 + (yp-PrevPolyline(i,3)-s*dy)**2
      IF(dist2 < mindist2) THEN
        mindist2 = dist2
        smin = s
        imin = i
      END IF
    END DO

    DO k=1,SIZE(Vals)
      i = Col + 2*(k-1)
      Vals(k) = (1-smin) * PrevPolyline(imin,i) + smin * PrevPolyline(imin,i+1)
    END DO

  END SUBROUTINE GetPolylineValue
      

  ! Given a permutation, create a matrix. We assume simple nodal elements.
  ! Some extra dofs are created since at the interface we assume that
  ! there can be all possible connections. 
  !-----------------------------------------------------------------------
  FUNCTION CreateSplitFemMatrix(Solver,Perm,MimicMat) RESULT ( A ) 
    TYPE(Solver_t),TARGET :: Solver
    INTEGER :: Perm(:)
    TYPE(Matrix_t), POINTER :: A
    TYPE(Matrix_t), POINTER, OPTIONAL :: MimicMat

    TYPE(Mesh_t), POINTER :: Mesh
    INTEGER :: i,j,t,m,n,dofs,nn
    INTEGER, ALLOCATABLE :: BlockInds(:),DofInds(:)
    TYPE(Element_t), POINTER :: Element
    INTEGER, SAVE :: AllocVecs(3)
    CHARACTER(*), PARAMETER :: Caller = 'CreateSplitFemMatrix'

    Mesh => Solver % Mesh
    CutDofs = Solver % Variable % Dofs
    dofs = CutDofs

    ! Create new matrix
    A => AllocateMatrix()
    A % FORMAT = MATRIX_LIST

    A % Solver => Solver

    ! Add extreme entry since list matrix likes to be allocated at once. 
    n = dofs * MAXVAL(Perm)
    IF(n==0) THEN
      IF(ParEnv % PEs == 1 ) THEN
        CALL Fatal(Caller,'SplitFEM matrix size is zero?')
      END IF
      A % NumberOfRows = 0
      RETURN
    END IF
      
    CALL Info(Caller,'Size of SplitFEM matrix with '//I2S(dofs)//' dofs is: '//I2S(n),Level=10)
    
    CALL List_AddToMatrixElement(A % ListMatrix, n, n, 0.0_dp ) 

    n = 2 * Mesh % MaxElementNodes 
    ALLOCATE(BlockInds(n),DofInds(n*dofs))
    BlockInds = 0

    nn = Mesh % NumberOfNodes

    DO t=1,Mesh % NumberOfBulkElements
      Element => Mesh % Elements(t)
      IF(ANY(XiPerm(Element % NodeIndexes) == 0)) CYCLE

      ! Add active node indexes.
      m = 0
      n = Element % TYPE % NumberOfNodes
      DO i=1,n
        j = Perm(Element % NodeIndexes(i))
        IF(j==0) CYCLE
        m = m+1
        BlockInds(m) = j
      END DO

      ! Add active edge indexes after node indexes.  
      n = Element % TYPE % NumberOfEdges
      DO i=1,n
        j = Perm(nn + Element % EdgeIndexes(i))
        IF(j==0) CYCLE
        m = m+1
        BlockInds(m) = j
      END DO

      ! For vector valued problems add the number of dof indeces.
      IF( dofs == 1 ) THEN
        DofInds(1:m) = BlockInds(1:m)
      ELSE
        DO i=0,dofs-1
          DofInds(m*i+1:m*(i+1)) = dofs*(BlockInds(1:m)-1)+(i+1)
        END DO
        m = m*dofs
      END IF

      ! Add locations to matrix. We add zeros since we are only creating the topology, not assembling. 
      DO i=1,m
        DO j=1,m
          CALL List_AddToMatrixElement(A % ListMatrix,DofInds(i),DofInds(j),0.0_dp)
        END DO
      END DO
    END DO

    ! Make a CRS matrix that has now a topology to account for all entries coming from splitfem. 
    CALL List_toCRSMatrix(A)
    CALL CRS_SortMatrix(A,.FALSE.)

    IF(.NOT. ASSOCIATED(A % rhs)) THEN
      ALLOCATE(A % rhs(A % NumberOfRows))
    END IF
    A % rhs = 0.0_dp


    ! MimicMat is the matrix which we should replace. So if it is transient, it will have MassValues etc. 
    IF(PRESENT(MimicMat)) THEN
      ! If the matrix does not exist, do not update.
      IF(ASSOCIATED(MimicMat)) THEN 
        AllocVecs = 0
        IF(ASSOCIATED(MimicMat % MassValues)) AllocVecs(1) = 1
        IF(ASSOCIATED(MimicMat % DampValues)) AllocVecs(2) = 1
        IF(ASSOCIATED(MimicMat % Force)) AllocVecs(3) = SIZE(MimicMat % Force,2)
      END IF

      m = SIZE(A % Values)
      
      IF(AllocVecs(1) > 0 ) THEN
        ALLOCATE(A % MassValues(m))
        A % MassValues = 0.0_dp
      END IF
      IF(AllocVecs(2) > 0) THEN
        ALLOCATE(A % DampValues(m))
        A % DampValues = 0.0_dp
      END IF
      n = AllocVecs(3) 
      IF(n > 0 ) THEN
        ALLOCATE(A % Force(A % NumberOfRows,n))
        A % Force = 0.0_dp
      END IF
    END IF
    
  END FUNCTION CreateSplitFemMatrix


  ! This is a routine that just checks whether an element is cut.
  !----------------------------------------------------------------
  SUBROUTINE CutInterfaceCheck( Element, IsCut, IsActive, ExtPerm )
    TYPE(Element_t), TARGET :: Element
    LOGICAL :: IsCut, IsActive
    INTEGER, POINTER, OPTIONAL :: ExtPerm(:)

    INTEGER, SAVE :: n_split, n_cut, n_act
    INTEGER :: nn
    LOGICAL :: Visited = .FALSE.
    INTEGER, POINTER :: Perm(:)
    TYPE(Mesh_t), POINTER :: Mesh
    CHARACTER(*), PARAMETER :: Caller = 'CutInterfaceCheck'

    SAVE Visited, Mesh, nn

    IF(.NOT. Visited) THEN
      Mesh => CurrentModel % Solver % Mesh
      nn = Mesh % NumberOfNodes
      Visited = .TRUE.
    END IF

    IF( PRESENT(ExtPerm) ) THEN
      Perm => ExtPerm
    ELSE      
      Perm => CurrentModel % Solver % Variable % Perm     
    END IF
      
    n_split = COUNT( CutDof(nn + Element % EdgeIndexes) )
    n_cut = COUNT( CutDof(Element % NodeIndexes) )

    n_act = COUNT( Perm(Element % NodeIndexes) > 0 )

    IsCut = ( n_split > 0 .OR. n_cut > 1 )
    IsActive = (n_act == Element % TYPE % numberOfNodes ) .OR. IsCut

  END SUBROUTINE CutInterfaceCheck
      
  
  ! Given Element, levelset function and the CutDof field return information whether the element
  ! is cut and if it, should we call the routine again for the next split. 
  !----------------------------------------------------------------------------------------------
  FUNCTION CutInterfaceBulk( Element, IsCut, IsMore, Sweep ) RESULT ( pElement )
    TYPE(Element_t), POINTER :: pElement
    TYPE(Element_t), TARGET :: Element
    LOGICAL :: IsCut
    LOGICAL :: IsMore
    INTEGER, OPTIONAL :: Sweep

    TYPE(Element_t), TARGET :: Elem303, Elem404, Elem504, Elem706, Elem808
    TYPE(Element_t), POINTER :: prevElement
    INTEGER :: SgnNode, i, n, m, nn, ElemType, body_out, body_in, CutCnt, PSweep
    LOGICAL :: Found
    REAL(KIND=dp), POINTER :: x(:), y(:), z(:)
    TYPE(Variable_t), POINTER :: PhiVar !Var
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Solver_t), POINTER :: Solver => NULL()
    TYPE(Nodes_t) :: ElemNodes
    INTEGER, ALLOCATABLE :: LocalInds(:), ElemInds(:)
    LOGICAL, ALLOCATABLE :: ElemCut(:)
    TYPE(ValueList_t), POINTER :: Params
    CHARACTER(*), PARAMETER :: Caller = 'CutInterfaceBulk'
    
        
    SAVE Mesh, Solver, x, y, z, Elem303, Elem404, Elem504, Elem706, Elem808, body_in, body_out, &
        nn, CutCnt, PhiVar, ElemNodes, ElemInds, ElemCut, ElemType, LocalInds, &
        prevElement, PSweep
    
    IF(.NOT. ASSOCIATED( Solver, CurrentModel % Solver ) ) THEN
      Mesh => CurrentModel % Solver % Mesh
      Solver => CurrentModel % Solver

      IF(.NOT. ASSOCIATED(ElemNodes % x)) THEN
        n = 8+12 ! max for hexahedron
        ALLOCATE( ElemNodes % x(n), ElemNodes % y(n), ElemNodes % z(n), ElemInds(n), &
            ElemCut(n), LocalInds(8))        
      END IF
              
      nn = Mesh % NumberOfNodes
      x => Mesh % Nodes % x
      y => Mesh % Nodes % y
      z => Mesh % Nodes % z

      ! Create empty element skeletons that are filled when splitting elements. 
      ! These are saved, so allocate the node indexes only once.
      IF(.NOT. ASSOCIATED(Elem303 % NodeIndexes)) THEN
        Elem303 % TYPE => GetElementType(303)
        ALLOCATE(Elem303 % NodeIndexes(3))      
      
        Elem404 % TYPE => GetElementType(404)
        ALLOCATE(Elem404 % NodeIndexes(4))      

        Elem504 % TYPE => GetElementType(504)
        ALLOCATE(Elem504 % NodeIndexes(4))      

        Elem706 % TYPE => GetElementType(706)
        ALLOCATE(Elem706 % NodeIndexes(6))      
      
        Elem808 % TYPE => GetElementType(808)
        ALLOCATE(Elem808 % NodeIndexes(8))      
      END IF
      Elem303 % NodeIndexes = 0
      Elem404 % NodeIndexes = 0
      Elem504 % NodeIndexes = 0
      Elem706 % NodeIndexes = 0
      Elem808 % NodeIndexes = 0

      PhiVar => VariableGet(Mesh % Variables, CutStr, ThisOnly=.TRUE.)
      IF(.NOT. ASSOCIATED(PhiVar) ) THEN
        CALL Fatal(Caller,'"Levelset Variable" not available: '//TRIM(CutStr))
      END IF

      Params => CurrentModel % Simulation
      body_in = ListGetInteger( Params,'SplitFEM Inside Body',Found )
      IF(.NOT. Found) body_in = CurrentModel % NumberOfBodies
      body_out = ListGetInteger( Params,'SplitFem Outside Body',Found )
      IF(.NOT. Found) body_out = body_in+1
      prevElement => NULL()
      PSweep = -1
    END IF

    IF(PRESENT(Sweep)) THEN
      IF(PSweep /= Sweep) THEN
        PSweep = Sweep
        prevElement => NULL()
      END IF
    END IF
    
    ! This is the counter for splitting.
    IF(.NOT. ASSOCIATED(prevElement,Element)) THEN
      CutCnt = 1
      prevElement => Element
      ElemType = Element % Type % ElementCode
      n = Element % Type % NumberOfNodes
      m = Element % TYPE % NumberOfEdges
      
      ! For triangles & quads these are true, not for others...
      !PRINT *,'Element:',Element % ElementIndex, n, m, SIZE(ElemInds), SIZE(CutDof)
      !PRINT *,'inds nodes:',Element % NodeIndexes
      !PRINT *,'inds edges:',Element % EdgeIndexes
      
      ElemInds(1:n) = Element % NodeIndexes(1:n)
      ElemInds(n+1:n+m) = nn + Element % EdgeIndexes(1:m)

      ElemCut(1:n+m) = CutDof(ElemInds(1:n+m))

      ElemNodes % x(1:n+m) = x(ElemInds(1:n+m))
      ElemNodes % y(1:n+m) = y(ElemInds(1:n+m))
      ElemNodes % z(1:n+m) = z(ElemInds(1:n+m))      
    ELSE
      CutCnt = CutCnt+1
    END IF

    pElement => Element
    LocalInds = 0
    CALL SplitSingleElement(Element, ElemCut, ElemNodes, CutCnt, &
        IsCut, IsMore, LocalInds, SgnNode )
    IF(.NOT. IsCut) RETURN
    
    i = COUNT(LocalInds > 0)

    SELECT CASE(i)
    CASE(3) 
      pElement => Elem303
    CASE(4)
      ! Pieces of a tetrahedron may be tetrahedra, pieces of 2D elements quads.
      IF( Element % TYPE % DIMENSION == 3 ) THEN
        pElement => Elem504
      ELSE
        pElement => Elem404
      END IF
    CASE(6) 
      pElement => Elem706
    CASE(8)
      pElement => Elem808
    CASE DEFAULT      
      CALL Warn('CutInterfaceBulk','Impossible number of nodes: '//I2S(i))

      isCut = .FALSE.
      RETURN
    END SELECT

    pElement % NodeIndexes(1:i) = ElemInds(LocalInds(1:i)) 
          
    ! This circumwents some rare case when node is cut.
    IF( body_out == 0 ) THEN
      IF( ALL( CutPerm(pElement % NodeIndexes) > 0) ) THEN
        pElement % BodyId = body_in
      ELSE
        pElement % BodyId = body_out
      END IF
    ELSE
      i = XiPerm(pElement % NodeIndexes(sgnNode))
      IF( PhiVar % Values(i) > 0.0_dp ) THEN
        pElement % BodyId = body_out      
      ELSE
        pElement % BodyId = body_in
      END IF
    END IF
      
  END FUNCTION CutInterfaceBulk
    


  ! Given Element, levelset function and the CutDof field return the elements created at the interface.
  ! In 2D and also for straight cuts in 3D we should expect to have just one element but it could
  ! be changed. This includes also wedges even if the above does not just to model how they could
  ! work in 3D. 
  !----------------------------------------------------------------------------------------------
  FUNCTION CutInterfaceBC( Element, IsCut, IsMore, Sweep ) RESULT ( pElement )
    TYPE(Element_t), POINTER :: Element, pElement
    LOGICAL :: IsCut, IsMore
    INTEGER, OPTIONAL :: Sweep

    TYPE(Element_t), TARGET :: Elem202, Elem303, Elem404
    TYPE(Element_t), POINTER, SAVE :: prevElement
    INTEGER :: m, n, n_split, n_cut, n_cut_min, i, j, j2, k, nn, SplitCase, PSweep, LocalInds(8)
    INTEGER, POINTER :: nIndexes(:), eIndexes(:)
    TYPE(Mesh_t), POINTER :: Mesh
    LOGICAL :: Visited = .FALSE., Found, VerticalCut, Failed
    REAL(KIND=dp), POINTER :: x(:), y(:), z(:)
    TYPE(Solver_t), POINTER :: Solver
    CHARACTER(*), PARAMETER :: Caller = 'CutInterfaceBC'

    SAVE Visited, Mesh, Solver, nn, x, y, z, n_split, n_cut, n_cut_min, &
        Elem202, Elem303, Elem404, VerticalCut, m, PSweep


    IF(.NOT. Visited) THEN      
      Solver => CurrentModel % Solver
      Mesh => Solver % Mesh
      nn = Mesh % NumberOfNodes
      x => Mesh % Nodes % x
      y => Mesh % Nodes % y
      z => Mesh % Nodes % z                 

      Elem303 % TYPE => GetElementType(303)
      ALLOCATE(Elem303 % NodeIndexes(3))      
      Elem303 % NodeIndexes = 0

      Elem404 % TYPE => GetElementType(404)
      ALLOCATE(Elem404 % NodeIndexes(4))      
      Elem404 % NodeIndexes = 0

      Elem202 % TYPE => GetElementType(202)
      ALLOCATE(Elem202 % NodeIndexes(2))      
      Elem202 % NodeIndexes = 0
      
      PSweep=0
      Visited = .TRUE.
    END IF

    IF(PRESENT(Sweep)) THEN
      IF(PSweep /=Sweep) THEN
        PSWeep = Sweep
        prevElement => NULL()
      END IF
    END IF


    n = Element % Type % NumberOfNodes
    nIndexes => Element % NodeIndexes
    eIndexes => Element % EdgeIndexes

    ! This is the counter for splitting.
    IF(.NOT. ASSOCIATED(prevElement,Element)) THEN
      m = 1
      prevElement => Element
      n_split = COUNT( CutDof(nn + eIndexes) )
      n_cut = COUNT( CutDof(nIndexes) )
    ELSE
      m = m+1
    END IF

    IsMore = .FALSE.

    IF( Element % TYPE % ElementCode > 500 ) THEN
      n_cut_min = 2
    ELSE
      n_cut_min = 1
    END IF
         
    IF( n_split == 0 .AND. n_cut <= n_cut_min ) THEN
      isCut = .FALSE.
      pElement => NULL()
      RETURN
    END IF
    
    IsCut = .TRUE.

    ! This allows use case to deal edge splits and node splits at the same time. 
    SplitCase = 10 * n_split + n_cut
    Failed = .FALSE.
    
    ! The split routines set the node indexes, so they must be cleared before
    ! and not after the calls. SplitTetraBC may also switch pElement to Elem404.
    Elem202 % NodeIndexes = 0
    Elem303 % NodeIndexes = 0
    Elem404 % NodeIndexes = 0
    LocalInds = 0
    VerticalCut = .FALSE.
    
    ! For prisms and hexas we currently assume that the field is cut vertically such that
    ! we can split the bottom/top triangle and copy the same split in 3D.
    !-------------------------------------------------------------------------------- 
    SELECT CASE( Element % TYPE % ElementCode )
    CASE( 303 ) 
      pElement => Elem202
      CALL SplitTriangleBC()
    CASE( 404 ) 
      pElement => Elem202
      CALL SplitQuadBC()
    CASE( 504 )
      pElement => Elem303
      CALL SplitTetraBC()
    CASE( 706 )      
      pElement => Elem404            
      VerticalCut = .TRUE.      
      SplitCase = SplitCase / 2      
      CALL SplitTriangleBC()      
    CASE( 808 ) 
      pElement => Elem404
      VerticalCut = .TRUE.      
      SplitCase = SplitCase / 2
      CALL SplitQuadBC()      
    CASE DEFAULT
      CALL Fatal(Caller,'Unknown element type to split: '//I2S(Element % TYPE % ElementCode)//'!')
    END SELECT   

    ! The split routine may conclude that there is no interface after all.
    IF(.NOT. IsCut) THEN
      pElement => NULL()
      IsMore = .FALSE.
      RETURN
    END IF

    ! A segment between two cut nodes lies on an element edge and is found by both
    ! elements sharing it. Now the element on the negative side keeps it.
    IF(.NOT. Failed .AND. pElement % TYPE % ElementCode == 202) THEN
      IF(LocalInds(1) > 0 .AND. LocalInds(1) <= n .AND. LocalInds(2) > 0 .AND. LocalInds(2) <= n) THEN
        BLOCK
          REAL(KIND=dp) :: hsum
          INTEGER :: i, j
          hsum = 0.0_dp
          DO i=1,n
            IF(i == LocalInds(1) .OR. i == LocalInds(2)) CYCLE
            j = XiPerm(nIndexes(i))
            IF(j > 0) hsum = hsum + PhiValues(j)
          END DO
          IF(hsum > 0.0_dp) THEN
            IsCut = .FALSE.
            pElement => NULL()
            IsMore = .FALSE.
            RETURN
          END IF
        END BLOCK
      END IF
    END IF

    IF(.NOT. Failed ) THEN      
      IF( Element % TYPE % ElementCode /= 504 ) THEN
        k = COUNT(LocalInds>0)     
        IF( VerticalCut ) THEN
          IF(k==2) THEN
            LocalInds(3) = LocalInds(2) + n / 2
            LocalInds(4) = LocalInds(1) + n / 2
            k = 4
          ELSE
            CALL Warn(Caller,'Vertical cut should  always have two nodes: '//I2S(k))
          END IF
        END IF
        
        DO i = 1,k
          IF(LocalInds(i) <= n ) THEN
            pElement % NodeIndexes(i) = nIndexes(LocalInds(i))
          ELSE
            pElement % NodeIndexes(i) = nn + eIndexes(LocalInds(i)-n)
          END IF
        END DO
      END IF        
    ELSE
      PRINT *,'Unknown SplitCase for element:',SplitCase, Element % Type  % ElementCode
      PRINT *,'EdgeCut:',CutDof(nn + Element % EdgeIndexes) 
      PRINT *,'NodeCut:',CutDof(Element % NodeIndexes)
      PRINT *,'Phi:',PhiValues(XiPerm(Element % NodeIndexes))
      PRINT *,'CutInterp:',CutInterp(Element % EdgeIndexes)
      CALL Fatal(Caller,'Unknown split case in bc element divisions: '//I2S(SplitCase))
    END IF
 

    ! This is just a tentative routine where we orient the nodes of the segment such that
    ! inside/outside is always consistently on left/right.
    !-------------------------------------------------------------------------------------
    IF(pElement % TYPE % ElementCode == 202 ) THEN
      BLOCK
        REAL(KIND=dp) :: pmax, p, x0, x1, xp, y0, y1, yp, dir1, dir2
        INTEGER :: i,j,imax

        ! The most trustworthy point to define the sign of the levelset is the one with extreme value. 
        pmax = 0.0_dp
        imax = 0
        DO i=1,Element % TYPE % NumberOfNodes
          j = XiPerm(Element % NodeIndexes(i))
          IF(j==0) CYCLE
          p = PhiValues(j)
          IF(ABS(p) > ABS(pmax)) THEN
            pmax = p
            imax = Element % NodeIndexes(i)
          END IF
        END DO
          
        ! Dir is an indicator one which side of the line segment the point lies. 
        x0 = Mesh % Nodes % x(pElement % NodeIndexes(1))
        y0 = Mesh % Nodes % y(pElement % NodeIndexes(1))
        x1 = Mesh % Nodes % x(pElement % NodeIndexes(2))
        y1 = Mesh % Nodes % y(pElement % NodeIndexes(2))
        xp = Mesh % Nodes % x(imax)
        yp = Mesh % Nodes % y(imax)

        dir1 = (x1 - x0) * (yp - y0) - (y1 - y0) * (xp - x0)

        ! Switch the signs so that if the point was found from left/right side of the
        ! line segment the sign stays the same as previously.
        IF(dir1 * pmax < 0.0_dp) THEN
          j = pElement % NodeIndexes(1)
          pElement % NodeIndexes(1) = pElement % NodeIndexes(2)
          pElement % NodeIndexes(2) = j
        END IF

#if DEBUG_ORIENT
        ! Here we can check that the orientation of the edges is consistent.
        ! This check only applies to convex geometries where the centermost node
        ! can be used to check the orientation. 
        x0 = Mesh % Nodes % x(pElement % NodeIndexes(1))
        y0 = Mesh % Nodes % y(pElement % NodeIndexes(1))
        x1 = Mesh % Nodes % x(pElement % NodeIndexes(2))
        y1 = Mesh % Nodes % y(pElement % NodeIndexes(2))
        dir2 = (x1 - x0) * (SplitFEMCenter(2) - y0) - (y1 - y0) * (SplitFEMCenter(1) - x0)

        IF( dir2 > 0.0 ) THEN
          PRINT *,'WrongDirection:',SplitCase,m,x0,x1,y0,y1
          PRINT *,'WrongDirIndexes:',CutDof(nIndexes),'e',CutDof(nn+eIndexes)
          PRINT *,'WrongDirPhi:',PhiValues(XiPerm(nIndexes))
          PRINT *,'WrongDirX:',Mesh % Nodes % x(nIndexes)
          PRINT *,'WrongDirY:',Mesh % Nodes % y(nIndexes)
          PRINT *,'WrongDirImax:',imax,pmax

          STOP
          j = pElement % NodeIndexes(1)
          pElement % NodeIndexes(1) = pElement % NodeIndexes(2)
          pElement % NodeIndexes(2) = j
        END IF
#endif
        
      END BLOCK
    END IF
    

  CONTAINS


    SUBROUTINE SplitTriangleBC()
      SELECT CASE( SplitCase ) 

      CASE( 20 )    
        ! Find the both cut edges
        DO j=1,3
          IF( CutDof( nn + eIndexes(j) ) ) EXIT
        END DO
        DO j2=1,3
          IF(j2==j) CYCLE
          IF( CutDof( nn + eIndexes(j2) ) ) EXIT
        END DO
        LocalInds(1) = n + j
        LocalInds(2) = n + j2

      CASE( 21 )      
        IF(m==1) THEN
          DO j=1,3
            IF( CutDof( nn + eIndexes(j) ) ) EXIT
          END DO
          DO j2=1,3
            IF(j2==j) CYCLE
            IF( CutDof( nn + eIndexes(j2) ) ) EXIT
          END DO
          LocalInds(1) = n + j
          LocalInds(2) = n + j2
          IsMore = .TRUE.          
        ELSE
          DO j=1,3
            IF(CutDof(nIndexes(j))) EXIT
          END DO
          j2 = j
          IF( .NOT. CutDof(nn + eIndexes(j2) ) ) THEN
            j2 = MODULO(j-2,3)+1          
            IF(.NOT. CutDof(nn + eIndexes(j2))) THEN
              CALL Fatal('Caller','Could not imagine this 303 case!')
            END IF
          END IF
          LocalInds(1) = j
          LocalInds(2) = n + j2
          IsMore = .FALSE.        
        END IF

      CASE( 11 ) 
        ! Find the edge and node that is cut
        DO j=1,3
          IF( CutDof( nn + eIndexes(j) ) ) EXIT
        END DO
        DO j2=1,3
          IF( CutDof( nIndexes(j2) ) ) EXIT
        END DO
        LocalInds(1) = n + j
        LocalInds(2) = j2

      CASE( 02, 12 )       
        ! Find the two nodes that are cut.
        DO j=1,3
          IF( CutDof( nIndexes(j) ) ) EXIT
        END DO
        DO j2=1,3
          IF(j2==j) CYCLE
          IF( CutDof( nIndexes(j2) ) ) EXIT
        END DO        
        LocalInds(1) = j
        LocalInds(2) = j2

      CASE DEFAULT
        Failed = .TRUE.

      END SELECT

    END SUBROUTINE SplitTriangleBC


    SUBROUTINE SplitQuadBC()
      SELECT CASE( SplitCase ) 

      CASE( 20 )      
        DO j=1,4
          IF(CutDof( nn + eIndexes(j))) EXIT
        END DO
        DO j2=1,4
          IF(j2==j) CYCLE
          IF(CutDof( nn + eIndexes(j2))) EXIT
        END DO
        LocalInds(1) = n + j
        LocalInds(2) = n + j2

      CASE( 21 )      

        IF(m==1) THEN      
          DO j=1,4
            IF(CutDof( nn + eIndexes(j))) EXIT
          END DO
          DO j2=1,4
            IF(j2==j) CYCLE
            IF(CutDof( nn + eIndexes(j2))) EXIT
          END DO
          LocalInds(1) = n + j
          LocalInds(2) = n + j2
          IsMore = .TRUE.

        ELSE
          DO j=1,4
            IF(CutDof(nIndexes(j))) EXIT
          END DO
          j2 = j
          IF( .NOT. CutDof(nn + eIndexes(j2) ) ) THEN
            j2 = MODULO(j-2,4)+1          
            IF(.NOT. CutDof(nn + eIndexes(j2))) THEN
              CALL Fatal('Caller','Could not imagine this 404 case!')
            END IF
          END IF
          LocalInds(1) = j
          LocalInds(2) = n + j2
          IsMore = .FALSE.
        END IF

      CASE( 11 )      
        DO j=1,4
          IF(CutDof( nn + eIndexes(j))) EXIT
        END DO
        DO j2=1,4
          IF(CutDof( nIndexes(j2))) EXIT
        END DO
        LocalInds(1) = n + j
        LocalInds(2) = j2

      CASE( 02, 12 )      
        DO j=1,4
          IF(CutDof( nIndexes(j))) EXIT
        END DO
        DO j2=1,4
          IF(j2==j) CYCLE
          IF(CutDof( nIndexes(j2))) EXIT
        END DO
        LocalInds(1) = j
        LocalInds(2) = j2

      CASE DEFAULT
        Failed = .TRUE.
        
      END SELECT

    END SUBROUTINE SplitQuadBC
    

    ! Interface elements of a tetrahedron. The boundary elements must be faces of the
    ! bulk pieces, otherwise their parents cannot be found. Therefore the interface
    ! triangles are not constructed here independently but taken from the tetrahedra
    ! that SplitSingleElement creates. A face of a piece is on the interface if all its
    ! points are cut points of edges or vertices lying on the levelset. The latter are
    ! vertices that are cut while none of their edges are cut, as in SplitSingleElement.
    ! Each interface triangle is a face of a piece on both sides, so duplicates are dropped.
    ! In the case with two vertices on each side the interface quad is thus returned as
    ! the two triangles using the same diagonal as the bulk tetrahedra.
    !---------------------------------------------------------------------------------
    SUBROUTINE SplitTetraBC()
      INTEGER, PARAMETER :: TetEdge(4,4) = RESHAPE( [0,1,3,4, 1,0,2,5, 3,2,0,6, 4,5,6,0], [4,4] )
      INTEGER :: FaceInds(3,8), nFaces, ElemInds(10), Tri(3), SgnNode, cnt, k, f, l
      LOGICAL :: ElemCut(10), OnLevel(10), PieceCut, PieceMore, Dupl
      TYPE(Nodes_t) :: ElemNodes
      SAVE FaceInds, nFaces

      IF( n_split == 0 ) THEN
        ! The levelset passes through vertices only. The bulk element is not split.
        IF( n_cut == 3 ) THEN
          ! A face of the tetrahedron lies on the levelset: the three cut nodes.
          i = 0
          DO j=1,4
            IF(.NOT. CutDof( nIndexes(j))) CYCLE
            i = i+1
            pElement % NodeIndexes(i) = nIndexes(j)
          END DO
        ELSE
          Failed = .TRUE.
        END IF
        RETURN
      END IF

      ElemInds(1:4) = nIndexes(1:4)
      ElemInds(5:10) = nn + eIndexes(1:6)

      IF( m == 1 ) THEN
        ElemCut = CutDof( ElemInds )

        ! Points lying on the levelset.
        OnLevel = ElemCut
        DO j=1,4
          DO k=1,4
            IF( j /= k ) THEN
              IF( ElemCut( 4 + TetEdge(j,k) ) ) OnLevel(j) = .FALSE.
            END IF
          END DO
        END DO

        ALLOCATE( ElemNodes % x(10), ElemNodes % y(10), ElemNodes % z(10) )
        ElemNodes % x = x(ElemInds)
        ElemNodes % y = y(ElemInds)
        ElemNodes % z = z(ElemInds)

        nFaces = 0
        DO cnt = 1, 10
          LocalInds = 0
          CALL SplitSingleElement(Element, ElemCut, ElemNodes, cnt, &
              PieceCut, PieceMore, LocalInds, SgnNode )
          IF(.NOT. PieceCut) EXIT
          IF( COUNT( LocalInds > 0 ) /= 4 ) THEN
            CALL Fatal(Caller,'Expected tetrahedra only from the split of a tetrahedron!')
          END IF

          ! Faces of the piece opposite to each of its vertices.
          DO f=1,4
            Tri = PACK( LocalInds(1:4), [ (l /= f, l=1,4) ] )
            IF( .NOT. ALL( OnLevel(Tri) ) ) CYCLE
            Tri = SortTri( Tri )
            Dupl = .FALSE.
            DO l=1,nFaces
              IF( ALL( FaceInds(:,l) == Tri ) ) Dupl = .TRUE.
            END DO
            IF( Dupl ) CYCLE
            nFaces = nFaces + 1
            FaceInds(:,nFaces) = Tri
          END DO
          IF(.NOT. PieceMore) EXIT
        END DO

        DEALLOCATE( ElemNodes % x, ElemNodes % y, ElemNodes % z )
      END IF

      IF( m > nFaces ) THEN
        ! Bulk element was not split (inconsistent cuts) so there is no interface either.
        IsCut = .FALSE.
        RETURN
      END IF

      pElement % NodeIndexes(1:3) = ElemInds( FaceInds(:,m) )
      IsMore = ( m < nFaces )

    END SUBROUTINE SplitTetraBC

    FUNCTION SortTri(a) RESULT(b)
      INTEGER :: a(3), b(3), t
      b = a
      IF(b(1)>b(2)) THEN; t=b(1); b(1)=b(2); b(2)=t; END IF
      IF(b(2)>b(3)) THEN; t=b(2); b(2)=b(3); b(3)=t; END IF
      IF(b(1)>b(2)) THEN; t=b(1); b(1)=b(2); b(2)=t; END IF
    END FUNCTION SortTri
            
  END FUNCTION CutInterfaceBC


  ! This is currently not used. 
  !-------------------------------------------------------
  SUBROUTINE SplitFEMElementCount(Solver, Perm, nBulk, nBC ) 
    TYPE(Solver_t) :: Solver
    INTEGER, POINTER :: Perm(:)
    INTEGER :: nBulk, nBC
    
    TYPE(Mesh_t), POINTER :: Mesh
    INTEGER :: t, nBulk0, nBC0, t0
    TYPE(Element_t), POINTER :: Element, pElement
    LOGICAL :: isCut, isMore, isActive
    
    nBulk = 0
    nBulk0 = 0
    nBC = 0
    nBC0 = 0
    Mesh => Solver % Mesh
    
    DO t=1,Mesh % NumberOfBulkElements
      Element => Mesh % Elements(t)
      IF(ANY(XiPerm(Element % NodeIndexes)==0)) CYCLE
      CALL CutInterfaceCheck( Element, IsCut, IsActive, Perm )
      IF(.NOT. IsActive) CYCLE      
      IF(IsCut) THEN
10      pElement => CutInterfaceBulk(Element,isCut,isMore)        
        IF(ALL(Perm(pElement % NodeIndexes) > 0) ) nBulk = nBulk + 1
        IF(IsMore) GOTO 10
      ELSE        
        nBulk0 = nBulk0 + 1
      END IF
    END DO
    

    ! Additional BC elements created on the interface. 
    DO t=1,Mesh % NumberOfBulkElements
      Element => Mesh % Elements(t)
      Element % ElementIndex = t
      IF(ANY(XiPerm(Element % NodeIndexes)==0)) CYCLE            
      CALL CutInterfaceCheck( Element, IsCut, IsActive, Perm )
      IF(.NOT. IsActive) CYCLE
20    pElement => CutInterfaceBC(Element,isCut,isMore)        
      IF(isCut) THEN          
        IF(ALL(Perm(pElement % NodeIndexes) > 0) ) nBC = nBC + 1
        IF(IsMore) GOTO 20
      END IF
    END DO

    ! Remaining original boundary element.
    t0 = Mesh % NumberOfBulkElements
    DO t=1,Mesh % NumberOfBoundaryElements
      Element => Mesh % Elements(t0+t)
      IF(ANY(XiPerm(Element % NodeIndexes)==0)) CYCLE
      IF(ALL(Perm(Element % NodeIndexes) > 0) ) nBC0 = nBC0 + 1
    END DO
        
    CALL Info('SplitFEMElementCount','Bulk elements remaining '//I2S(nBulk0)//' & splitted '//I2S(nBulk),Level=7)
    CALL Info('SplitFEMElementCount','BC elements remaining '//I2S(nBC0)//' & splitted '//I2S(nBC),Level=7)
    
    nBC = nBC0 + nBC
    nBulk = nBulk0 + nBulk
    
  END SUBROUTINE SplitFEMElementCount
    

  ! This creates the additional mesh consisting of sliptted elements around the interface.
  ! Going through these elements is done always as the 2nd phase of system assembly.
  !--------------------------------------------------------------------------------------
  SUBROUTINE CreateSplitFEMAddMesh(Solver,UseExisting) 
    TYPE(Solver_t) :: Solver
    LOGICAL :: UseExisting
    
    INTEGER :: Sweep, t, n, i
    LOGICAL :: IsActive, IsCut
    TYPE(Element_t), POINTER :: Element

    IF( UseExisting ) THEN
      CALL Info('CreateSplitFEMAddMesh','Using previously created split elements',Level=10)
      GOTO 100 
    ELSE
      CALL Info('CreateSplitFEMAddMesh','Creating interface mesh from split elements',Level=10)
    END IF
      
    DO Sweep = 0,1 
      n = 0      
      DO t=1,SplitFEMOrigMesh % NumberOfBulkElements
        Element => SplitFEMOrigMesh % Elements(t)
        IF(ANY(XiPerm(Element % NodeIndexes)==0)) CYCLE
        CALL CutInterfaceCheck( Element, IsCut, IsActive, CutPerm )
        IF(IsActive .AND. .NOT. IsCut) THEN
          n = n+1
          IF(Sweep==1) UnsplitActiveElements(n) = t
        END IF
      END DO
      IF(Sweep == 0) THEN
        IF(ASSOCIATED(UnsplitActiveElements)) THEN
          DEALLOCATE(UnsplitActiveElements)
        END IF
        ALLOCATE(UnsplitActiveElements(n))
        UnsplitActiveElements = 0
      END IF
    END DO
    
    IF(ASSOCIATED(SplitFEMAddMesh)) THEN
      NULLIFY(SplitFEMAddMesh % Nodes % x)
      NULLIFY(SplitFEMAddMesh % Nodes % y)
      NULLIFY(SplitFEMAddMesh % Nodes % z)
      CALL FreeMesh(SplitFEMAddMesh)
    END IF
    SplitFEMAddMesh => CreateSplitFEMMesh(Solver,SplitFEMOrigMesh,CutPerm,&
        .TRUE.,.TRUE.,.TRUE.,CurrentModel % Simulation,'dummy variable') 
    
    CALL MeshStabParams( SplitFEMAddMesh )
    !* We need the timestepsize prevValues if using bdf order > 1
    !* transfer from OrigMesh
    CALL TransferCoordAndTime(SplitFEMOrigMesh,SplitFEMAddMesh)

    ! In the AddMesh all elements are active by construction.
    n = SplitFEMAddMesh % NumberOfBulkElements
    IF(ASSOCIATED(AddActiveElements)) DEALLOCATE(AddActiveElements)
    ALLOCATE(AddActiveElements(n))
    DO i=1,n
      AddActiveElements(i) = i
    END DO

    IF(.NOT. ASSOCIATED(UnsplitActiveElements)) THEN
      CALL Fatal('CreateSplitFEMAddMesh','UnsplitActiveElements not associated!')
    END IF

    CALL Info('CreateSplitFEMAddMesh','Add mesh created with '//I2S(i)//' active elements!',Level=10)
    
100 Solver % ActiveElements => UnsplitActiveElements
    Solver % NumberOfActiveElements = SIZE(UnsplitActiveElements)
    
  END SUBROUTINE CreateSplitFEMAddMesh
    
  SUBROUTINE SplitFEMSetAddMesh(Solver)
    TYPE(Solver_t) :: Solver

    Solver % Mesh => SplitFEMAddMesh
    CurrentModel % Mesh => SplitFEMAddMesh

    IF(.NOT. ASSOCIATED(AddActiveElements)) THEN
      CALL Fatal('SplitFEMSetAddMesh','AddActiveElements not associated!')
    END IF
    
    Solver % ActiveElements => AddActiveElements
    Solver % NumberOfActiveElements = SIZE(Solver % ActiveElements)
    Solver % Mesh % Edges => SplitFemOrigMesh % Edges

    CALL Info('SplitFEMSetAddMesh','Swapping SplitFEM original mesh to interface mesh!',Level=10)
    
  END SUBROUTINE SplitFEMSetAddMesh

  ! Set mesh back into the origonal mesh with original list of active elements.  
  SUBROUTINE SplitFEMSetOrigMesh(Solver)
    TYPE(Solver_t) :: Solver
    
    Solver % Mesh => SplitFEMOrigMesh
    CurrentModel % Mesh => SplitFEMOrigMesh 

    IF(.NOT. ASSOCIATED(UnsplitActiveElements)) THEN
      CALL Fatal('SplitFEMSetOrigMesh','AddActiveElements not associated!')
    END IF
      
    Solver % ActiveElements => UnsplitActiveElements
    Solver % NumberOfActiveElements = SIZE(Solver % ActiveElements)

    NULLIFY(SplitFEMAddMesh % Edges) 

    CALL Info('SplitFEMSetOrigMesh','Swapping SplitFEM interface mesh to original mesh!',Level=10)
    
  END SUBROUTINE SplitFEMSetOrigMesh
    
  
  ! Assembly a matrix for extrapolating values outside the active domain.
  ! Currently this is just diffusion matrix. We could perhaps use convection also. 
  !------------------------------------------------------------------------------
  SUBROUTINE LocalFitMatrix( Element, n )
    !------------------------------------------------------------------------------
    INTEGER :: n
    TYPE(Element_t) :: Element
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: weight, dcoeff 
    REAL(KIND=dp) :: Basis(n),dBasisdx(n,3),DetJ
    REAL(KIND=dp) :: STIFF(n,n), FORCE(n), LOAD(n)
    LOGICAL :: Stat,CutElem
    INTEGER :: t
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes

    SAVE Nodes
    !------------------------------------------------------------------------------

!    CALL GetElementNodes( Nodes, Element )
    CALL CopyElementNodesFromMesh( Nodes, CurrentModel % Solver % Mesh, n, Element % NodeIndexes)

    STIFF = 0._dp
    FORCE = 0._dp
    LOAD = 0.0_dp

    dcoeff = 1.0_dp

    ! Numerical integration:
    !-----------------------
    IP = GaussPointsAdapt( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
          IP % W(t), detJ, Basis, dBasisdx )      
      IF(.NOT. Stat) CYCLE
      Weight = IP % s(t) * DetJ

      STIFF(1:n,1:n) = STIFF(1:n,1:n) + dcoeff * Weight * &
          MATMUL( dBasisdx, TRANSPOSE( dBasisdx ) )      
    END DO
    
    CutElem = .TRUE.
!    CALL DefaultUpdateEquations(STIFF,FORCE,CutElem,Element)

    !------------------------------------------------------------------------------
  END SUBROUTINE LocalFitMatrix
  !------------------------------------------------------------------------------



  ! This takes a SplitFEM variable and either extrapolates it using a FE equation
  ! (for many element layers) or just extends it by extrapolating on the cut edges.  
  !---------------------------------------------------------------------------------  
  SUBROUTINE SplitFEMVariableExtrapolate( Solver ) 
    TYPE(Solver_t) :: Solver
    
    TYPE(Matrix_t), POINTER :: B
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Element_t), POINTER :: pElement, Element
    INTEGER :: i,j,k,l,n,t,nn,ne,i1,i2,dofs
    LOGICAL :: IsCut, IsMore, Found, CopyBack
    REAL(KIND=dp) :: s, r, dval, norm, norm0
    REAL(KIND=dp), ALLOCATABLE :: NodeWeigth(:)
    REAL(KIND=dp), POINTER :: CutValues(:)
    LOGICAL :: CutExtend, CutExtrapolate
    CHARACTER(*), PARAMETER :: Caller = 'SplitFEMVariableExtrapolate'

    
    CutExtend = ListGetLogical( Solver % Values,'SplitFEM extend',Found )
    CutExtrapolate = ListGetLogical( Solver% Values,'SplitFEM extrapolate',Found )

    Mesh => Solver % Mesh
    nn = Mesh % NumberOfNodes
    ne = Mesh % NumberOfEdges
    dofs = Solver % Variable % Dofs 
    
    ! If we solve some other equation in between store the original norm.
    CutValues => Solver % Variable % Values
     
    ! Set values at shared nodes that have been computed. 
    CopyBack = ListGetLogical( Solver % Values,'Copy Back Values', Found ) 
    IF(.NOT. Found) CopyBack = .TRUE.

    IF( CopyBack ) THEN
      CALL Info(Caller,'Copying values at original mesh nodes for: '//TRIM(Solver % Variable % Name),Level=10)
      DO l=1,dofs
        DO i=1,nn
          j = CutPerm(i)
          k = Solver % OrigPerm(i)
          IF(j==0 .OR. k==0) CYCLE
          Solver % OrigValues(dofs*(k-1)+l) = CutValues(dofs*(j-1)+l)
        END DO
      END DO
    END IF

    
    ! We can only extrapolate using the edges that are cut since they have also one
    ! known nodal value. 
    IF(CutExtrapolate) THEN
      CALL Info(Caller,'Extrapolating values with split elements!',Level=10)
      
      ! Extrapolated nodes may have more than one hit. Hence use weigted average.
      ! This is the weight.
      ALLOCATE(NodeWeigth(nn))
      NodeWeigth = 0.0_dp

      k = 0
      DO i=1,Solver % Mesh % NumberOfEdges
        j = CutPerm(nn+i)      
        IF(j==0) CYCLE
        r = CutInterp(i)
        
        i1 = Mesh % Edges(i) % NodeIndexes(1)
        i2 = Mesh % Edges(i) % NodeIndexes(2)

        IF(CutPerm(i1) > 0 .AND. CutPerm(i2) == 0 ) THEN
          s = (1-r)
          DO k=1,dofs
            Solver % OrigValues(dofs*(Solver % OrigPerm(i2)-1)+k) = Solver % OrigValues(dofs*(Solver % OrigPerm(i2)-1)+k) + &
                s*CutValues(dofs*(CutPerm(i1)-1)+k) + (CutValues(dofs*(j-1)+k)-CutValues(dofs*(CutPerm(i1)-1)+k))
          END DO
          NodeWeigth(Solver % OrigPerm(i2)) = NodeWeigth(Solver % OrigPerm(i2)) + s
        ELSE IF(CutPerm(i1) == 0 .AND. CutPerm(i2) > 0) THEN
          s = r
          DO k=1,dofs
            Solver % OrigValues(dofs*(Solver % OrigPerm(i1)-1)+k) = Solver % OrigValues(dofs*(Solver % OrigPerm(i1)-1)+k) + &
                s*CutValues(dofs*(CutPerm(i2)-1)+k) + (CutValues(dofs*(j-1)+k)-CutValues(dofs*(CutPerm(i2)-1)+k))
          END DO
          NodeWeigth(Solver % OrigPerm(i1)) = NodeWeigth(Solver % OrigPerm(i1)) + s
        END IF
      END DO
      
      DO k=1,dofs
        WHERE( NodeWeigth(1:nn) > EPSILON(s)) 
          Solver % OrigValues(k::dofs) = Solver % OrigValues(k::dofs) / NodeWeigth(1:nn)
        END WHERE
      END DO
    END IF

    ! Extend values using FEM strategies beyond value set above. 
    ! We can extrapolate much but the extrapolation method is nonphysical.
    IF( CutExtend ) THEN
      CALL Info(Caller,'Extending values from inside to outside using FEM!',Level=10)
      IF(dofs > 1) THEN
        CALL Fatal(Caller,'Extending values only coded for one dofs!')        
      END IF      
      Norm0 = Solver % Variable % Norm

      B => CreateSplitFEMMatrix(Solver,ExtendPerm)      
      ALLOCATE(ExtendValues(B % NumberOfRows))
      ExtendValues = 0.0_dp
      Solver % Matrix => B
      Solver % Variable % Values => ExtendValues
      Solver % Variable % Perm => ExtendPerm

      DO t=1,Mesh % NumberOfBulkElements
        Element => Mesh % Elements(t)
        IF(ANY(XiPerm(Element % NodeIndexes)==0)) CYCLE
        
        n  = Element % Type % NumberOfNodes

30      pElement => CutInterfaceBulk(Element,isCut,isMore)        
        IF(isCut) THEN          
          n  = pElement % Type % NumberOfNodes
          IF(ALL(ExtendPerm(pElement % NodeIndexes) > 0) ) THEN
            CALL LocalFitMatrix( pElement, n )
          END IF
          IF(IsMore) GOTO 30
        ELSE
          IF(ALL(ExtendPerm(Element % NodeIndexes) > 0) ) THEN
            CALL LocalFitMatrix( Element, n )
          END IF
        END IF
      END DO


      ! On the shared nodes of the "inside" and "outside" regions. 
      ! Set Dirichlet conditions in somewhat dirty way for now. 
      DO i=1,Mesh % NumberOfNodes + Mesh % NumberOfEdges
        j = CutPerm(i)
        k = ExtendPerm(i)
        IF(j==0 .OR. k==0) CYCLE
        
        dval = CutValues(j)
        s = B % Values(B % diag(k))
        CALL ZeroRow(B, k)
        CALL SetMatrixElement(B,k,k,s)
        B % rhs(k) = s * dval
      END DO
      
      CALL SolveLinearSystem( B, B % rhs, ExtendValues, norm, Solver % Variable % dofs, Solver ) 
      
      CALL FreeMatrix(B)
      Solver % Matrix => NULL()
      
      DO i=1,nn
        j = ExtendPerm(i)
        k = Solver % OrigPerm(i)
        IF(j==0 .OR. k==0) CYCLE
        Solver % OrigValues(k) = ExtendValues(j)
      END DO
      Solver % Variable % Norm = Norm0
    END IF

  END SUBROUTINE SplitFEMVariableExtrapolate



  SUBROUTINE SplitFEMRevert(Model)
    TYPE(Model_t) :: Model
    
    INTEGER :: k,l
    TYPE(Solver_t), POINTER :: Solver
    TYPE(Mesh_t), POINTER :: Mesh
    
    DO k=1,nSplitExp
      CALL SplitFEMExportedRestore(k)
    END DO

    l = 0 ! Remember some solver with the primary mesh 
    DO k=1,Model % NumberOfSolvers
      Solver => Model % Solvers(k)          
      IF( Solver % SplitFEM ) THEN
        CALL SplitFEMVariableRevert(Model,Solver)
        Solver % SplitFEMActive = .FALSE.
        l = k
      END IF
    END DO

    CALL Info('SolverActive','Destroing SplitFEM additional meshes!',Level=10)
    Solver => Model % Solvers(l)
    Mesh => Solver % Mesh         

    ! When we leave the splitted mesh we need to go back to the original mesh also.
    !------------------------------------------------------------------------------
    CALL SetSplitFEMBodies(Model,Mesh,Revert=.TRUE.)

    IF(ASSOCIATED(Solver % Mesh % Next ) ) THEN
      ! Output routines (ResultOutputSolver, SaveToPost) loop over all meshes and may
      ! leave Model % Mesh pointing to one of the SplitFEM meshes freed below.
      IF( ASSOCIATED(Model % Mesh, Solver % Mesh % Next) ) THEN
        CALL SetCurrentMesh(Model, Mesh)
      ELSE IF( ASSOCIATED(Solver % Mesh % Next % Next ) ) THEN
        IF( ASSOCIATED(Model % Mesh, Solver % Mesh % Next % Next) ) &
            CALL SetCurrentMesh(Model, Mesh)
      END IF
      ! The 1D isoline mesh keeps its elements as bulk elements with BoundaryInfo,
      ! which ReleaseMesh only frees for boundary elements.
      IF(ASSOCIATED(Solver % Mesh % Next % Next ) ) THEN
        CALL FreeBulkBoundaryInfo(Solver % Mesh % Next % Next )
        CALL FreeMesh(Solver % Mesh % Next % Next )
      END IF
      CALL FreeBulkBoundaryInfo(Solver % Mesh % Next)
      CALL FreeMesh(Solver % Mesh % Next)
    END IF
    Model % CutInterp => NULL()

    ! XiPerm owns its storage only for extruded meshes (otherwise it just points to PhiPerm).
    IF( SplitFEMExtruded ) THEN
      IF( ASSOCIATED(XiPerm) ) DEALLOCATE(XiPerm)
    END IF

  CONTAINS

    !> Free BoundaryInfo structures that hang on bulk elements of a SplitFEM mesh.
    SUBROUTINE FreeBulkBoundaryInfo(pMesh)
      TYPE(Mesh_t), POINTER :: pMesh
      INTEGER :: i

      IF(.NOT. ASSOCIATED(pMesh % Elements)) RETURN
      DO i=1,pMesh % NumberOfBulkElements
        IF(pMesh % Elements(i) % Copy) CYCLE
        IF(ASSOCIATED(pMesh % Elements(i) % BoundaryInfo)) THEN
          DEALLOCATE(pMesh % Elements(i) % BoundaryInfo)
          pMesh % Elements(i) % BoundaryInfo => NULL()
        END IF
      END DO
    END SUBROUTINE FreeBulkBoundaryInfo

    ! When we leave the splitted mesh we need to go back to the original mesh also.
    !------------------------------------------------------------------------------
    SUBROUTINE SplitFEMVariableRevert(Model,Solver)
      TYPE(Model_t) :: Model
      TYPE(Solver_t) :: Solver

      TYPE(Variable_t), POINTER :: Variable

      IF( .NOT. Solver % SplitFEM ) RETURN

      Variable => Solver % Variable
      CALL Info('SplitFEMVariableFinalize','Reverting cut field back to original: '&
          //TRIM(Variable % Name),Level=20)

      IF(InfoActive(25)) THEN
        PRINT *,'Range SplitMesh:',MINVAL(Variable % Values),MAXVAL(Variable % Values)
      END IF

      IF(Variable % TYPE /= Variable_on_splitfem) THEN
        CALL Fatal('SplitFEMVarioableRevert','Inconsistent variable type: '//I2S(Solver % Variable % Type))
      END IF

      IF(ASSOCIATED(Variable % Values)) DEALLOCATE(Variable % Values)
      IF(ASSOCIATED(Variable % PrevValues)) DEALLOCATE(Variable % PrevValues)

      Variable % Perm => Solver % OrigPerm
      Variable % Values => Solver % OrigValues
      Solver % OrigValues => NULL()
      IF(ASSOCIATED(Solver % OrigPrevValues)) THEN
        Variable % PrevValues => Solver % OrigPrevValues
        Solver % OrigPrevValues => NULL()
      END IF
      Variable % Type = Variable_on_nodes

      IF(InfoActive(25)) THEN
        PRINT *,'Range OrigMesh:',MINVAL(Variable % Values),MAXVAL(Variable % Values)
      END IF

      ! We should not have vanilla ActiveElements available!
      Solver % ActiveElements => NULL()
      Solver % NumberOfActiveElements = 0
      
    END SUBROUTINE SplitFEMVariableRevert

  END SUBROUTINE SplitFEMRevert
    

!------------------------------------------------------------------------------
!> Split a mesh at zero levelset by adding new nodes at the interface.
!> The idea is to be able to better represent shapes that are not initially
!> presented by body fitted finite element mesh. This is a modifieid version
!> of similar routine in MeshUtils that utilizes the CutInterface* routines.
!------------------------------------------------------------------------------
  FUNCTION CreateSplitFEMMesh(Solver,Mesh,Perm,CreateBC,CreateBulk,&
      AddMeshMode, Vlist,ProjectPrefix) RESULT( NewMesh )
!------------------------------------------------------------------------------
    TYPE(Solver_t) :: Solver
    TYPE(Mesh_t) :: Mesh
    INTEGER, POINTER :: Perm(:)
    LOGICAL :: CreateBC, CreateBulk, AddMeshMode
    TYPE(ValueList_t), POINTER :: Vlist
    CHARACTER(*), OPTIONAL :: ProjectPrefix
    TYPE(Mesh_t), POINTER :: NewMesh
!------------------------------------------------------------------------------
    INTEGER :: i, j, k, t1, t2 
    INTEGER :: NodeCnt
    INTEGER :: nn, ne, nBC, nBulk, t, ntot, Sweep, InterfaceBC
    LOGICAL :: Found, isActive, isMore, isCut, Create1D, KeepBC
    TYPE(Element_t), POINTER :: pElement,Element,Edge
    REAL(KIND=dp) :: r
    INTEGER, POINTER :: MeshPerm(:) => NULL()
    CHARACTER(:), ALLOCATABLE :: VarName
    TYPE(ValueList_t), POINTER :: Params
    INTEGER, ALLOCATABLE :: BulkMap(:), BulkCnt(:)
    CHARACTER(*), PARAMETER :: Caller = 'CreateSplitFEMMesh'

    SAVE MeshPerm

    
!------------------------------------------------------------------------------
    IF(.NOT. (CreateBC .OR. CreateBulk)) THEN
      CALL Info(Caller,'Nothing to do!?')
      RETURN
    END IF

    IF( AddMeshMode ) THEN
      CALL Info( Caller, 'Creating mesh including splitted elements only!')
    ELSE IF(.NOT. CreateBulk ) THEN
      CALL Info( Caller, 'Creating mesh including isoline boundary elements only!')
    ELSE 
      CALL Info( Caller, 'Creating actual mesh splitted by zero levelset!')
    END IF
      
    CALL ResetTimer(Caller)

    ! Define the nodes to be included in the new mesh.
    !----------------------------------
    nn = Mesh % NumberOfNodes
    ne = Mesh % NumberOfEdges

    
    IF(.NOT. ( CreateBulk .OR. AddMeshMode ) ) THEN
      Create1D =  ( Mesh % MeshDim == 3) 
      IF( Create1D ) CALL Info(Caller,'Enforcing mesh to be 1D line mesh!')

      ALLOCATE(MeshPerm(nn+ne))      
      MeshPerm = 0    
      j = 0
      DO i=1,nn+ne
        
        ! We are not creating bulk and not add mesh, this is 1D mesh which follows the initial levelset!        
        IF( Create1D ) THEN 
          IF(i<=nn) THEN
            IF(PhiPerm(i) == 0) CYCLE
          ELSE
            Edge => Mesh % Edges(i-nn)
            IF(ANY(PhiPerm(Edge % NodeIndexes) == 0)) CYCLE            
          END IF
        END IF
          
        IF(CutDof(i)) THEN
          IF(AddMeshMode) THEN
            MeshPerm(i) = i
          ELSE
            j=j+1
            MeshPerm(i) = j
          END IF
        END IF
      END DO
    ELSE
      Create1D = .FALSE.
      MeshPerm => Perm      
    END IF
    
    NewMesh => AllocateMesh()    
    NewMesh % SingleMesh = Mesh % SingleMesh
    NewMesh % MaxNDofs = Mesh % MaxNDofs
    NewMesh % MeshDim = Mesh % MeshDim
    NewMesh % MaxElementNodes = Mesh % MaxElementNodes
    
    IF( AddMeshMode ) THEN
      ! In add mesh mode we retain the nodes and coordinates of the original mesh
      ! and just create the elements and their topologies.
      ! This saves work and memory. 
      NewMesh % Name = TRIM(Mesh % Name)//'-addmesh'
      NodeCnt = Mesh % NumberOfNodes
      NewMesh % Nodes % x => Mesh % Nodes % x
      NewMesh % Nodes % y => Mesh % Nodes % y
      NewMesh % Nodes % z => Mesh % Nodes % z
    ELSE
      ! This mode is intended for the isoline that is created at the levelset.
      NewMesh % Name = TRIM(Mesh % Name)//'-splitfem'
      NodeCnt = MAXVAL(MeshPerm)
      NewMesh % OutputActive = .TRUE.
      
      CALL AllocateVector( NewMesh % Nodes % x, NodeCnt ) 
      CALL AllocateVector( NewMesh % Nodes % y, NodeCnt ) 
      CALL AllocateVector( NewMesh % Nodes % z, NodeCnt ) 
      
      IF(nn+ne > SIZE(MeshPerm)) THEN
        CALL Fatal(Caller,'Size of MeshPerm is too small!')
      END IF
      
      ! This includes already the nodes created at the intersections. 
      DO i=1,nn+ne
        j = MeshPerm(i)
        IF(j==0) CYCLE      
        NewMesh % Nodes % x(j) = Mesh % Nodes % x(i)
        NewMesh % Nodes % y(j) = Mesh % Nodes % y(i)
        NewMesh % Nodes % z(j) = Mesh % Nodes % z(i)
      END DO
    END IF
      
    CALL Info(Caller,'Number of nodes in SplitFEM mesh: '//I2S(NodeCnt),Level=6)

    NewMesh % NumberOfNodes = NodeCnt
    NewMesh % Nodes % NumberOfNodes = NodeCnt

    Params => CurrentModel % Simulation 
    InterfaceBC = ListGetInteger( Params,'SplitFEM Interface BC',Found )    

    ! In order to create parents we need a mapping from old to new bulk elements
    IF(CreateBC .AND. CreateBulk ) THEN
      ALLOCATE(BulkMap(Mesh % NumberOfBulkElements),BulkCnt(Mesh % NumberOfBulkElements))
      BulkMap = 0
      BulkCnt = 0
    END IF
    
    ! The 1st cycle just compute the number of elements.
    ! In between allocate the mesh elements.
    ! The 2nd cycle add the detected elements to the list.
    !------------------------------------------------------
    DO Sweep=0,1
      nBulk = 0
      nBC = 0
      
      IF(CreateBulk) THEN
        
        DO t=1, Mesh % NumberOfBulkElements       
          Element => Mesh % Elements(t)      
          CALL CutInterfaceCheck( Element, IsCut, IsActive, Perm )          
          !IF(.NOT. IsActive) CYCLE      
          IF(IsCut) THEN
            
            IF(CreateBC .AND. Sweep == 0 ) BulkMap(t) = nBulk
10          pElement => CutInterfaceBulk(Element,isCut,isMore,Sweep)        
            !IF(.NOT. IsCut) CYCLE

            IF(ALL(Perm(pElement % NodeIndexes) > 0) ) THEN
              nBulk = nBulk + 1
              IF(CreateBC .AND. Sweep == 0) BulkCnt(t) = BulkCnt(t)+1
              IF(Sweep==1) THEN
                CALL AddElementData(pElement,nBulk)
                IF(AddMeshMode) AddMeshOrigElement(nBulk) = t
              END IF
            END IF
            IF(IsMore) GOTO 10
          ELSE IF(.NOT. AddMeshMode ) THEN       
            ! We we create only interface then the standard bulk elements are not included!
            IF(ANY(Perm(Element % NodeIndexes) == 0) ) CYCLE
            nBulk = nBulk + 1
            IF(Sweep==1) CALL AddElementData(Element,nBulk)
          END IF
        END DO
      END IF

      IF(CreateBC) THEN
        IF( Create1D ) THEN
          t1 = Mesh % NumberOfBulkElements+1
          t2 = Mesh % NumberOfBulkElements+Mesh % NumberOfBoundaryElements
        ELSE
          t1 = 1
          t2 = Mesh % NumberOfBulkElements
        END IF
          
        DO t=t1,t2 
          Element => Mesh % Elements(t)
          !CALL CutInterfaceCheck( Element, IsCut, IsActive, Perm )
          !IF(.NOT. IsActive) CYCLE
20        pElement => CutInterfaceBC(Element,isCut,isMore,Sweep)        
          IF(isCut) THEN
            IF(ASSOCIATED(pElement)) THEN          
              IF(ASSOCIATED(Perm)) THEN
                IF(Create1D) THEN
                  IF( ANY( MeshPerm( pElement % NodeIndexes) == 0 ) ) CYCLE
                END IF
                ! prevent duplicate interface elements
                KeepBC = .TRUE.
                IF(CreateBulk .AND. .NOT. Create1D) KeepBC = ( BulkCnt(t) > 0 )
                IF(KeepBC .AND. ALL(Perm(pElement % NodeIndexes) > 0) ) THEN
                  nBC = nBC + 1
                  IF(Sweep==1) THEN
                    IF(CreateBulk) THEN 
                      CALL AddElementData(pElement,nBulk+nBC,InterfaceBC,BulkMap(t),BulkCnt(t))
                    ELSE
                      CALL AddElementData(pElement,nBulk+nBC,InterfaceBC)
                    END IF
                    IF(AddMeshMode) AddMeshOrigElement(nBulk+nBC) = t
                  END IF
                END IF
              END IF
              IF(IsMore) GOTO 20
            END IF
          END IF
        END DO
      END IF

      
      IF( Sweep == 0 ) THEN
        IF( CreateBulk ) THEN
          NewMesh % NumberOfBulkElements = nBulk
          NewMesh % NumberOfBoundaryElements = nBC
        ELSE
          NewMesh % NumberOfBulkElements = nBC
          NewMesh % NumberOfBoundaryElements = 0
        END IF
          
        IF( ParEnv % PEs == 1 ) THEN
          IF( nBulk + nBC == 0) CALL Fatal(Caller,'Zero elements in mesh!')
        END IF

        CALL Info(Caller,'Number of bulk elements SplitFEM mesh: '//I2S(nBulk),Level=10)
        CALL Info(Caller,'Number of boundary elements SplitFEM mesh: '//I2S(nBC),Level=10)
        
        CALL AllocateVector( NewMesh % Elements, nBulk+nBC )

        IF( AddMeshMode ) THEN
          IF(ASSOCIATED(AddMeshOrigElement)) DEALLOCATE(AddMeshOrigElement)
          ALLOCATE(AddMeshOrigElement(nBulk+nBC))
          AddMeshOrigElement = 0
        END IF
      END IF
    END DO

    IF(.NOT. AddMeshMode ) THEN
      ! if add mesh mode we can just use oldparallel structures
      IF( ParEnv % PEs > 1 ) CALL SplitFEMParallelMesh()

      ! If we create interface only then we have original numbering and may use 
      IF(PRESENT(ProjectPrefix)) THEN
        CALL InterpolateLevelsetVariables()
      END IF
    END IF
    
    IF(.NOT. ( CreateBulk .OR. AddMeshMode) ) DEALLOCATE(MeshPerm)

    CALL CheckTimer(Caller,Delete=.TRUE.)     
    CALL Info(Caller,'Zero levelset mesh was created',Level=8)

  CONTAINS

#if 1
    ! We do not need to update the Mesh % ParallelInfo, only Matrix % ParallelInfo!
    
    SUBROUTINE SplitFEMParallelMesh()

      INTEGER :: istat,n0,n
          
      CALL Info(Caller,'Creating ParallelInfo for SplitFEM mesh structures!',Level=10)      
      IF(.NOT. ASSOCIATED(Mesh % ParallelInfo % GlobalDOFS) ) THEN
        CALL Fatal(Caller,'Original mesh has no GlobalDOFs numbering!')
      END IF
      IF(.NOT. ASSOCIATED(Mesh % Edges) ) THEN
        CALL Fatal(Caller,'Original mesh requires edges!')
      END IF
      
      ! Use maximum nodal index as the offset for nodes defined on cut edges.
      n0 = MAXVAL( Mesh % ParallelInfo % GlobalDOFs )
      n0 = ParallelReduction(n0,2)

      n = NewMesh % NumberOfNodes
      CALL Info(Caller,'Allocating parallel structures for '//I2S(n)//' nodes',Level=10)

      ALLOCATE(NewMesh % ParallelInfo % GlobalDOFs(n), STAT=istat )
      IF ( istat /= 0 ) &
          CALL Fatal( Caller, 'Unable to allocate NewMesh % ParallelInfo % NeighbourList' )
      NewMesh % ParallelInfo % GlobalDOFs = 0
      ALLOCATE(NewMesh % ParallelInfo % GInterface(n), STAT=istat )
      IF ( istat /= 0 ) &
          CALL Fatal( Caller, 'Unable to allocate NewMesh % ParallelInfo % NeighbourList' )
      NewMesh % ParallelInfo % GInterface = .FALSE.

      ALLOCATE(NewMesh % ParallelInfo % NeighbourList(n), STAT=istat )
      IF ( istat /= 0 ) &
          CALL Fatal( Caller, 'Unable to allocate NewMesh % ParallelInfo % NeighbourList' )
      DO i=1,n
        NULLIFY(NewMesh % ParallelInfo % NeighbourList(i) % Neighbours)
      END DO      
      
      DO i=1,nn+ne
        j = MeshPerm(i)
        IF(j<=0) CYCLE
        
        IF(i<=nn) THEN
          NewMesh % ParallelInfo % GInterface(j) = Mesh % ParallelInfo % GInterface(i)
          NewMesh % ParallelInfo % GlobalDOFs(j) = Mesh % ParallelInfo % GlobalDOFs(i)
          k = SIZE(Mesh % ParallelInfo % NeighbourList(i) % Neighbours)
          ALLOCATE(NewMesh % ParallelInfo % NeighbourList(j) % Neighbours(k))
          NewMesh % ParallelInfo % NeighbourList(j) % Neighbours = &
              Mesh % ParallelInfo % NeighbourList(i) % Neighbours            
        ELSE
          NewMesh % ParallelInfo % GInterface(j) = Mesh % ParallelInfo % EdgeInterface(i-nn)
          NewMesh % ParallelInfo % GlobalDOFs(j) = n0 + Mesh % Edges(i-nn) % GElementIndex         

          k = SIZE(Mesh % ParallelInfo % EdgeNeighbourList(i-nn) % Neighbours)
          !PRINT *,'ass1 vals:',ParEnv % MyPe, k,j,Mesh % ParallelInfo % EdgeNeighbourList(i-nn) % Neighbours
          ALLOCATE(NewMesh % ParallelInfo % NeighbourList(j) % Neighbours(k))
          NewMesh % ParallelInfo % NeighbourList(j) % Neighbours = &
              Mesh % ParallelInfo % EdgeNeighbourList(i-nn) % Neighbours                                
        END IF
      END DO


      DO i = 1, NewMesh % NumberOfNodes
        IF(.NOT. ASSOCIATED(NewMesh % ParallelInfo % NeighbourList(i) % Neighbours)) THEN
          !PRINT *,ParEnv % MYPE, 'nn:',nn,ne, MAXVAL(MeshPerm), NewMesh % NumberOfNodes, &
          !    SIZE(MeshPerm)
          CALL Fatal('SplitFEMParallelMesh','Neighbours not associated: '//I2S(i))
        END IF
      END DO
      
    END SUBROUTINE SplitFEMParallelMesh

#endif        

    
    ! We can easily interpolate any variable on the new nodes created on the edge. 
    ! if we know values on both nodes. 
    !-----------------------------------------------------------------------------
    SUBROUTINE InterpolateLevelsetVariables()

      INTEGER :: iVar, dofs, l, j, kExp
      INTEGER, POINTER :: sPerm(:)
      REAL(KIND=dp), POINTER :: sVals(:)
      TYPE(Variable_t), POINTER :: Var
      REAL(KIND=dp), POINTER :: Values(:)
      INTEGER, POINTER :: Perm(:)
      LOGICAL :: IsCutVar

      DO iVar = -CurrentModel % NumberOfSolvers,100            
        !PRINT *,'InterpolateVariables:',iVar

        IF(iVar < 0) THEN
          ! We want to always interpolate the primary variables!
          ! These are the only variables living in the "SplitFEM" universe.
          IF(.NOT. CurrentModel % Solvers(ABS(iVar)) % SplitFEM) CYCLE
          Var => CurrentModel % Solvers(ABS(iVar)) % Variable
          VarName = Var % name
          IsCutVar = .TRUE.
        ELSE
          IF(iVar == 0) THEN
            ! We also want to interpolate the levelset variable. 
            VarName = CutStr
          ELSE                       
            VarName = ListGetString( Vlist,TRIM(ProjectPrefix)//' '//I2S(iVar), Found )
            IF(.NOT. Found ) EXIT    
            IF(VarName == CutStr ) CYCLE
          END IF
          
          Var => VariableGet( Mesh % Variables, VarName, ThisOnly = .TRUE. )
          IF(.NOT. ASSOCIATED(Var)) THEN
            CALL Fatal('InterpolateLevelsetVariable','Could not find variable in 2D mesh: '//TRIM(VarName))
          END IF

          ! These are the CutFEM primary fields that are always done! Do not redo them. 
          IF(iVar > 0 ) THEN
            Found = .FALSE.
            DO j = 1,CurrentModel % NumberOfSolvers
              IF(CurrentModel % Solvers(j) % SplitFEM) THEN
                Found = ASSOCIATED( Var, CurrentModel % Solvers(j) % Variable )
                IF(Found) EXIT
              END IF
            END DO
            IF(Found) CYCLE
          END IF
            
          IsCutVar = .FALSE.
        END IF
          
        CALL Info('InterpolateLevelsetVariable','Doing field: '//TRIM(Var % Name))

        dofs = Var % dofs
        NULLIFY(Values)        
        ALLOCATE(Values(dofs*NodeCnt))
        Values = 0.0_dp

        ! Create unity permutation vector. 
        NULLIFY(Perm)
        ALLOCATE(Perm(NodeCnt))
        DO i=1,NodeCnt
          Perm(i) = i
        END DO
          
        ! If the size of permutation is nn+ne it is a sign that the field is associated
        ! to the SplitFEM field.
        IF(IsCutVar) THEN
          ntot = nn + ne
        ELSE
          ntot = nn 
        END IF
        
        DO i=1,ntot
          j = Var % Perm(i)
          k = MeshPerm(i)
          IF(j==0 .OR. k==0) CYCLE
          DO l=1,dofs
            Values(dofs*(k-1)+l) = Var % Values(dofs*(j-1)+l)
          END DO
        END DO

        ! We do not want to interpolate the cut var that has been computed exactly to the new virtual nodes.
        ! The interpolated values would be worse than the computed ones. 
        IF(.NOT. IsCutVar ) THEN
          CALL Info(Caller,'Interpolating values: '//TRIM(VarName),Level=10)
          DO i=1,ne
            k = MeshPerm(nn+i)
            IF(k==0) CYCLE
            r = CutInterp(i)

            Values(k) = 0.0_dp

            j = Var % Perm(Mesh % Edges(i) % NodeIndexes(1))
            IF(j>0) THEN
              DO l=1,dofs
                Values(dofs*(k-1)+l) = r*Var % Values(dofs*(j-1)+l)
              END DO
            END IF
              
            j = Var % Perm(Mesh % Edges(i) % NodeIndexes(2))
            IF(j>0) THEN
              DO l=1,dofs
                Values(dofs*(k-1)+l) = Values(dofs*(k-1)+l) + (1-r)*Var % Values(dofs*(j-1)+l)
              END DO
            END IF
          END DO
        END IF

        CALL Info(Caller,'Projected variable: '//TRIM(VarName),Level=10)
        CALL VariableAddVector( NewMesh % Variables, NewMesh, Solver, VarName, Var % Dofs, Values, Perm )
        
        IF(InfoActive(25)) THEN
          PRINT *,'Range:',MINVAL(Values),MAXVAL(Values),SIZE(Values), Var % Dofs, SIZE(Values)
        END IF
      END DO

      ! Exported variables with SplitFEM storage so these can be saved to mesh
      DO kExp = 1,nSplitExp
        IF(.NOT. ASSOCIATED(SplitExp(kExp) % OrigValues) ) CYCLE
        Var => SplitExp(kExp) % Var
        IF( ASSOCIATED( VariableGet( NewMesh % Variables, Var % Name, ThisOnly = .TRUE. ) ) ) CYCLE

        IF( Var % TYPE == Variable_on_splitfem ) THEN
          sPerm => Var % Perm
          sVals => Var % Values
        ELSE
          sPerm => SplitExp(kExp) % OrigPerm
          sVals => SplitExp(kExp) % OrigValues
        END IF

        dofs = Var % dofs
        ALLOCATE(Values(dofs*NodeCnt), Perm(NodeCnt))
        Values = 0.0_dp
        DO i=1,NodeCnt
          Perm(i) = i
        END DO

        DO i=1,nn+ne
          j = sPerm(i)
          k = MeshPerm(i)
          IF(j==0 .OR. k==0) CYCLE
          Values(dofs*(k-1)+1:dofs*k) = sVals(dofs*(j-1)+1:dofs*j)
        END DO

        CALL Info(Caller,'Projected exported variable: '//TRIM(Var % Name),Level=10)
        CALL VariableAddVector( NewMesh % Variables, NewMesh, Solver, Var % Name, dofs, Values, Perm )
      END DO

    END SUBROUTINE InterpolateLevelsetVariables


    ! Here we just add some element data to the new mesh.
    ! This can add both bulk and boundary elements. If both are set then
    ! the parents of the boundary elements are found from the short list
    ! of splitted elements. 
    !----------------------------------------------------------------------
    SUBROUTINE AddelementData(pElement,ElemInd,BCtag,NewBulkInd,NewBulkCnt)
      TYPE(Element_t), POINTER :: pElement
      INTEGER :: ElemInd
      INTEGER, OPTIONAL :: BCTag
      INTEGER, OPTIONAL :: NewBulkInd
      INTEGER, OPTIONAL :: NewBulkCnt
      
      TYPE(Element_t), POINTER :: Enew
      INTEGER :: i,n,m,hits

      Enew => NewMesh % Elements(ElemInd)        
      Enew % PartIndex = pElement % PartIndex
      Enew % BodyId = pElement % BodyId
      Enew % ElementIndex = ElemInd

      n = pElement % TYPE % NumberOfNodes
      Enew % TYPE => GetElementType(pElement % TYPE % ElementCode)
      
      CALL AllocateVector( ENew % NodeIndexes, n)
      IF( AddMeshMode ) THEN
        Enew % NodeIndexes(1:n) = pElement % NodeIndexes(1:n)
      ELSE
        Enew % NodeIndexes(1:n) = MeshPerm(pElement % NodeIndexes(1:n))
      END IF
      Enew % NDOFs = n
      Enew % EdgeIndexes => NULL()
      Enew % FaceIndexes => NULL()

      IF(PRESENT(BCTag)) THEN
        ALLOCATE(Enew % BoundaryInfo)
        Enew % BoundaryInfo % Constraint = BCTag
        Enew % BoundaryInfo % Left => NULL()
        Enew % BoundaryInfo % Right => NULL()
      END IF

      ! We know for each original bulk element the 1st splitted bulk element.
      ! The parent should be that or some of the following ones. 
      IF(PRESENT(NewBulkInd)) THEN

        m = 0
        DO k=NewBulkInd+1,NewBulkInd+NewBulkCnt
          hits = 0
          DO i=1,n
            IF(ANY(Enew % NodeIndexes(i) == NewMesh % Elements(k) % NodeIndexes)) hits = hits+1
          END DO

          IF(hits==n) THEN
            IF( ASSOCIATED( Enew % BoundaryInfo % Left ) ) THEN
              Enew % BoundaryInfo % Right => NewMesh % Elements(k)              
              EXIT
            ELSE
              Enew % BoundaryInfo % Left => NewMesh % Elements(k)
            END IF
          END IF
          m = MAX(m, hits)
        END DO
        IF( .NOT. ASSOCIATED( Enew % BoundaryInfo % Left ) ) THEN
          CALL Warn('AddElementData','Could not find parent for boundary element!')
        END IF
      END IF
      
      ! This effects only parallel runs, but testing parallel costs more...      
      Enew % PartIndex = ParEnv % MyPe
      
    END SUBROUTINE AddelementData

  END FUNCTION CreateSplitFEMMesh
!------------------------------------------------------------------------------



  ! Here we create a 1D mesh on the zero level-set and convent it to new location,
  ! and compute new signed distance. Extrapolating field data at the same time when
  ! when finding the shortest distance makes sense. This is meant mainly intended
  ! for data that continues from the boundary. 
  !-------------------------------------------------------------------------------  
  SUBROUTINE SplitFEMLevelsetUpdate(Solver,Mesh)

    TYPE(Solver_t) :: Solver
    TYPE(Mesh_t) :: Mesh

    TYPE(Variable_t), POINTER :: PhiVar1D, PhiVar2D, pVar
    TYPE(Mesh_t), POINTER :: IsoMesh => NULL()
    REAL(KIND=dp), POINTER :: x(:), y(:)
    REAL(KIND=dp) :: val, Vx, Vy, dt, VPhi, PhiMax, BW, cosphi0, FrontMove
    REAL(KIND=dp), ALLOCATABLE :: xOld(:), yOld(:)
    REAL(KIND=dp), ALLOCATABLE :: NodeDiff(:), LSOld(:), BayPts(:,:), DistOld(:)
    INTEGER, ALLOCATABLE :: BayOff(:)
    INTEGER :: nBays, nKeepSign
    CHARACTER(:), ALLOCATABLE :: str       
    LOGICAL :: Found, Nonzero, MovingLevelset, NormalMove, NodeHistory, Positive, Huygens, TrustH, SpeedMove
    REAL(KIND=dp) :: valH
    LOGICAL, ALLOCATABLE :: Trust(:)
    INTEGER :: nVar,i,j,l,iAvoid,NNeighbours
    INTEGER, ALLOCATABLE :: Neighbours(:),nSend(:),nRecv(:)
    INTEGER, POINTER :: NodeIndexes(:)
    TYPE(ValueList_t), POINTER :: Params
    
    TYPE PolylineData_t
      INTEGER :: nLines = 0, nNodes = 0
      REAL(KIND=dp), ALLOCATABLE :: Vals(:,:)
      INTEGER, ALLOCATABLE :: Prev(:,:), Next(:,:)
      REAL(KIND=dp) :: MeshBB(4)
    END TYPE PolylineData_t
    TYPE(PolylineData_t),  ALLOCATABLE, TARGET, SAVE :: PolylineData(:), HuyData(:)
    REAL(KIND=dp), ALLOCATABLE, SAVE :: BndEdges(:,:)
    INTEGER :: SDkmin = 0, SDimin = 0
    LOGICAL, ALLOCATABLE :: BaySeg(:,:)



    ! The isoline mesh and the polyline based levelset update work in the xy-plane.
    ! They apply to 2D meshes and to extruded 3D meshes where the levelset is given
    ! at the top surface. For other 3D meshes the levelset is kept fixed.
    IF( SplitFEM3D ) THEN
      IF( ListCheckPrefix( CurrentModel % Simulation,'Levelset Velocity') .OR. &
          ListGetLogical( CurrentModel % Simulation,'SplitFEM normal move',Found ) ) THEN
        CALL Warn('LevelSetUpdate','Moving levelset not available for non-extruded 3D meshes!')
      END IF
      CALL Info('LevelSetUpdate','Levelset is not updated for non-extruded 3D mesh',Level=10)
      RETURN
    END IF

    IsoMesh => CreateSplitFEMMesh(Solver,Mesh,CutPerm,&
        .TRUE.,.FALSE.,.FALSE.,CurrentModel % Simulation,'isoline variable')
    IsoMesh % Name = TRIM(Mesh % Name)//'-isomesh'
    Solver % Mesh % Next => IsoMesh
    
    pVar => VariableGet( Mesh % Variables,'timestep size', &
        ThisOnly = .TRUE., UnfoundFatal=.TRUE.)
    dt = pVar % Values(1)

    phiVar1D => VariableGet( IsoMesh % Variables, CutStr, ThisOnly = .TRUE.)
    IF(.NOT. ASSOCIATED(PhiVar1D)) THEN
      CALL Fatal('LevelSetUpdate','Levelset function ("'//TRIM(CutStr)//'") needed in 1D mesh!')
    END IF

    ! This should be ok by construction but some testing does not hurt...
    DO i=1,SIZE(phiVar1D % Perm)
      IF(i /= PhiVar1D % Perm(i) ) THEN
        CALL Fatal('LevelSetUpdate','PhiVar1D permutation not unity map')
      END IF
    END DO
    
    phiVar2D => VariableGet( Mesh % Variables, CutStr, ThisOnly = .TRUE.)
    IF(.NOT. ASSOCIATED(PhiVar2D)) THEN
      CALL Fatal('LevelSetUpdate','Levelset function needed in 2D mesh!')
    END IF

    ! We can move the levelset either by moving its coordinates, or
    ! by adding values to the levelset function. The first should be used if we
    ! know the direction of the movement and the latter if we know the normal movement.
    x => Isomesh % Nodes % x    
    y => Isomesh % Nodes % y
    
    MovingLevelset = .FALSE.

    Params => CurrentModel % Simulation
    
    ! It turns out that if the polyline is not a zero levelset but something else
    ! we need to try to ensure that the direction is almost normal to the element segment.
    VPhi = ListGetCReal( Params,'SplitFEM critical angle',Found )
    IF(.NOT. Found) Vphi = 60.0_dp
    cosphi0 = COS(Vphi*PI/180.0_dp)
    
    Nonzero = ListGetLogical( Params,'SplitFEM signed distance nonzero',Found )
    NormalMove = ListGetLogical( Params,'SplitFEM normal move',Found )
    ! Huygens applies to a normal move only. The speed keywords that give one are read below,
    ! after the pre-move block that already needs this flag, so they are checked here as well.
    Huygens = ListGetLogical( Params,'SplitFEM Huygens',Found )
    IF(Huygens) THEN
      VPhi = ListGetCReal( Params,'Levelset Speed',Found )
      SpeedMove = Found .AND. ABS(VPhi) > EPSILON(VPhi)
      Huygens = NormalMove .OR. NonZero .OR. SpeedMove .OR. ListCheckPresent( Params,'Levelset Speed Variable' )
    END IF
    NodeHistory = ListGetLogical( Params,'SplitFEM node history',Found )
    
    ALLOCATE(NodeDiff(Mesh % NumberOfNodes), Trust(Mesh % NumberOfNodes))
    NodeDiff = 0.0_dp; Trust = .FALSE.
    ALLOCATE(DistOld(Mesh % NumberOfNodes))
    DistOld = -1.0_dp
    IF(Mesh % MeshDim == 3 .AND. ListGetLogical( Params,'SplitFEM Huygens',Found )) THEN
      CALL Fatal('SplitFEMLevelsetUpdate','"SplitFEM Huygens" has not been tested in 3D')
    END IF
    ! Huygens: collective (all partitions), build the boundary edges before the node loop uses them
    IF(Mesh % MeshDim == 2 .AND. .NOT. ALLOCATED(BndEdges) .AND. Huygens) CALL GetBoundaryEdges()
    IF(NodeHistory) THEN
      IF(.NOT. ALLOCATED(PolylineData)) THEN
        ALLOCATE(PolylineData(ParEnv % PEs))
      END IF
      ! The front before the move is only used for the signed distance: its cleanup
      ! must not change the isoline mesh, whose nodes are moved next
      CALL PopulatePolyline(.FALSE.)

      DO i=1, Mesh % NumberOfNodes
        j = PhiVar2D % Perm(i)
        IF(j==0 .AND. .NOT. NonZero) CYCLE

        val = SignedDistance(i, Trust(i))
        DistOld(i) = ABS(val)
        ! Huygens: an open end on the domain boundary has no outside within the domain
        IF(.NOT. Trust(i) .AND. Huygens) Trust(i) = OpenEndsOnBoundary(SDkmin, SDimin)

        IF(Trust(i)) THEN
          NodeDiff(i) = PhiVar2D % Values(j) - val
        ELSE
          NodeDiff(i) = 0.0_dp
        END IF
      END DO

      ! Deallocate data, next time this will be different.
      DO i=1,ParEnv % PEs
        IF(ALLOCATED(PolylineData(i) % Vals)) DEALLOCATE(PolylineData(i) % Vals)
        IF(ALLOCATED(PolylineData(i) % Prev)) DEALLOCATE(PolylineData(i) % Prev)
        IF(ALLOCATED(PolylineData(i) % Next)) DEALLOCATE(PolylineData(i) % Next)
      END DO
    END IF

    ! calculate max displacement to restrict the FrontToBoundary search
    xOld = x; yOld = y

    ! This assumes constant levelset convection. Mainly for testing.
    Vx = ListGetCReal( Params,'Levelset Velocity 1',Found )
    IF(Found) THEN
      IF(ABS(Vx) > EPSILON(Vx)) THEN
        MovingLevelset = .TRUE.
        x = x + Vx * dt
      END IF
    END IF      
    Vy = ListGetCReal( Params,'Levelset Velocity 2',Found )
    IF(Found) THEN
      IF(ABS(Vy) > EPSILON(Vy)) THEN
        MovingLevelset = .TRUE.
        y = y + Vy * dt
      END IF
    END IF
    
    ! This assumes constant calving speed. Mainly for testing.
    VPhi = ListGetCReal( Params,'Levelset Speed',Found )
    IF(Found) THEN
      IF(ABS(VPhi) > EPSILON(VPhi)) THEN
        PhiVar1D % Values = PhiVar1D % Values + VPhi * dt 
        MovingLevelset = .TRUE.
        NonZero = .TRUE.
      END IF
    END IF
    
    ! Position dependent levelset velocity & calving speed.
    str = ListGetString( Params,'Levelset Velocity Variable',Found )
    IF(Found) THEN
      pVar => VariableGet( IsoMesh % Variables,TRIM(str)//' 1',UnfoundFatal=.TRUE.) 
      x = x + pVar % Values * dt
      pVar => VariableGet( IsoMesh % Variables,TRIM(str)//' 2',UnfoundFatal=.TRUE.) 
      y = y + pVar % Values * dt
      MovingLevelset = .TRUE.      
    END IF
      
    str = ListGetString( Params,'Levelset Speed Variable',Found )
    IF(Found) THEN
      VPhi = ListGetCReal( Params,'Levelset Speed Multiplier',Found )
      IF(.NOT. Found) VPhi = 1.0_dp
      pVar => VariableGet( IsoMesh % Variables,TRIM(str),UnfoundFatal=.TRUE.) 
      !PRINT *,'Levelset Speed range:',MINVAL(pVar % Values), MAXVAL(pVar % Values)
      PhiVar1D % Values = PhiVar1D % Values - pVar % Values * Vphi * dt
      !PRINT *,'Levelset range:',MINVAL(PhiVar1D % Values), MAXVAL(PhiVar1D % Values)
      MovingLevelset = .TRUE.
      Nonzero = .TRUE.
    END IF
    
    PhiMax = MAXVAL(ABS(PhiVar1D % Values)) 
    PhiMax = 1.01 * ( PhiMax + SQRT(Vx**2+Vy**2)*dt )
    
    ! Huygens: keep the advected front and the normal move phi, the levelset is
    ! then the envelope of circles of radius phi from it (see HuygensLevelset)
    IF(Huygens) THEN
      IF(.NOT. ALLOCATED(PolylineData)) ALLOCATE(PolylineData(ParEnv % PEs))
      IF(.NOT. ALLOCATED(HuyData)) ALLOCATE(HuyData(ParEnv % PEs))
      CALL PopulatePolyline(.FALSE.)
      CALL SwapHuygensFront()
    END IF

    IF(NormalMove .OR. NonZero) THEN
      CALL LevelsetNormalMove()
      NonZero = .FALSE.
    END IF

    FrontMove = 0.0_dp
    IF(SIZE(x) > 0) FrontMove = MAXVAL(SQRT((x-xOld)**2 + (y-yOld)**2))
    IF(ParEnv % PEs > 1) THEN
      BLOCK
        INTEGER :: ierr
        CALL MPI_ALLREDUCE(MPI_IN_PLACE, FrontMove, 1, MPI_DOUBLE_PRECISION, MPI_MAX, Solver % Matrix % Comm, ierr)
      END BLOCK
    END IF

    IF(.NOT. ALLOCATED(PolylineData)) THEN
      ALLOCATE(PolylineData(ParEnv % PEs))
    END IF
    nBays = 0
    CALL PopulatePolyline(.TRUE.)

    LSOld = PhiVar2D % Values
    Trust = .FALSE.
    DO i=1, Mesh % NumberOfNodes
      j = PhiVar2D % Perm(i)
      IF(j==0 .AND. .NOT. NonZero) CYCLE
      IF(j==0) STOP
#if 0      
      val = PhiVar2D % Values(j)
      IF(val > BW ) THEN
        val = val - BW
      ELSE IF(val < -BW ) THEN
        val = val + BW
      ELSE        
        val = SignedDistance(i)
      END IF
#else
      val = SignedDistance(i, Trust(i))
#endif

      ! Huygens levelset from the advected front, except next to open ends
      ! (wall ends), where the moved front is used
      IF(Huygens) THEN
        CALL SwapHuygensFront()
        valH = HuygensLevelset(i, TrustH)
        CALL SwapHuygensFront()
        ! inside a filled bay: the moved front, where the bay is already ice
        IF(TrustH .AND. nBays > 0) TrustH = .NOT. InFilledBay(Mesh % Nodes % x(i), Mesh % Nodes % y(i))
        IF(TrustH) val = valH
      END IF

      IF(MovingLevelset) THEN
        PhiVar2D % Values(j) = val
      END IF
    END DO

    IF(NodeHistory .AND. MovingLevelset) THEN
      PhiVar2D % Values(PhiVar2D % Perm) = PhiVar2D % Values(PhiVar2D % Perm) + NodeDiff
    END IF

    ! A node farther from the old front than the front moved cannot change side: keep
    ! its old sign, unless it is in an enclosed bay that was filled with ice. 
    ! Both the old levelset and NodeDiff must be larger than the move.
    nKeepSign = 0
    IF(MovingLevelset) THEN
      DO i=1, Mesh % NumberOfNodes
        j = PhiVar2D % Perm(i)
        IF(j==0) CYCLE
        val = ABS(LSOld(j))
        IF(DistOld(i) >= 0.0_dp) val = MIN(val, DistOld(i))
        IF(val <= FrontMove + FrontTol * MAX(1.0_dp, val)) CYCLE
        IF((LSOld(j) < 0.0_dp) .EQV. (PhiVar2D % Values(j) < 0.0_dp)) CYCLE
        IF(LSOld(j) > 0.0_dp .AND. nBays > 0) THEN
          IF(InFilledBay(Mesh % Nodes % x(i), Mesh % Nodes % y(i))) CYCLE
        END IF
        PhiVar2D % Values(j) = SIGN(ABS(PhiVar2D % Values(j)), LSOld(j))
        nKeepSign = nKeepSign + 1
      END DO
      CALL Info('LevelSetUpdate','Nodes far from the front that kept their sign: '//I2S(nKeepSign),Level=18)
    END IF

    ! Keep the front for the next timestep, see CreateSplitFEMVariable.
    IF(ALLOCATED(PrevPolyline)) DEALLOCATE(PrevPolyline, PrevPolylineInside, PrevPolylineInterp, PrevPolylineVals)
    j = 0
    l = 0
    DO i=1,ParEnv % PEs
      IF(.NOT. ALLOCATED(PolylineData(i) % Vals)) CYCLE
      j = j + PolylineData(i) % nLines
      l = SIZE(PolylineData(i) % Vals,2)
    END DO
    IF(j > 0 .AND. ListGetLogical( Params,'SplitFEM polyline history',Found ) ) THEN
      ALLOCATE(PrevPolyline(j,l), PrevPolylineInside(Mesh % NumberOfNodes))
      PrevPolylineInside = ( CutPerm(1:Mesh % NumberOfNodes) > 0 )
      j = 0
      DO i=1,ParEnv % PEs
        IF(.NOT. ALLOCATED(PolylineData(i) % Vals)) CYCLE
        l = PolylineData(i) % nLines
        PrevPolyline(j+1:j+l,:) = PolylineData(i) % Vals(1:l,:)
        j = j + l
      END DO

      ! The polyline may already have moved, so also keep where the edges were cut and the values there.
      ALLOCATE(PrevPolylineInterp(Mesh % NumberOfEdges), PrevPolylineVals(CurrentModel % NumberOfSolvers))
      PrevPolylineInterp = -1.0_dp
      DO i=1,Mesh % NumberOfEdges
        IF(CutPerm(Mesh % NumberOfNodes + i) > 0) PrevPolylineInterp(i) = CutInterp(i)
      END DO
      DO i=1,CurrentModel % NumberOfSolvers
        IF(.NOT. CurrentModel % Solvers(i) % SplitFEMActive) CYCLE
        pVar => CurrentModel % Solvers(i) % Variable
        IF(pVar % TYPE /= Variable_on_splitfem) CYCLE
        ALLOCATE(PrevPolylineVals(i) % Vals(pVar % Dofs * Mesh % NumberOfEdges))
        PrevPolylineVals(i) % Vals = 0.0_dp
        DO j=1,Mesh % NumberOfEdges
          l = CutPerm(Mesh % NumberOfNodes + j)
          IF(l == 0) CYCLE
          PrevPolylineVals(i) % Vals(pVar % Dofs*(j-1)+1:pVar % Dofs*j) = &
              pVar % Values(pVar % Dofs*(l-1)+1:pVar % Dofs*l)
        END DO
      END DO
    END IF

    ! Huygens: the front kept for the initial guesses is the LS = 0 line of the new
    ! levelset, not the moved polyline, so that both agree at corners
    IF(Huygens .AND. ALLOCATED(PrevPolyline)) CALL HuygensPrevFront()

    ! Deallocate data, next time this will be different.
    DO i=1,ParEnv % PEs 
      IF(ALLOCATED(PolylineData(i) % Vals)) DEALLOCATE(PolylineData(i) % Vals)
      IF(ALLOCATED(PolylineData(i) % Prev)) DEALLOCATE(PolylineData(i) % Prev)
      IF(ALLOCATED(PolylineData(i) % Next)) DEALLOCATE(PolylineData(i) % Next)
    END DO
    IF(ALLOCATED(HuyData)) THEN
      DO i=1,ParEnv % PEs
        IF(ALLOCATED(HuyData(i) % Vals)) DEALLOCATE(HuyData(i) % Vals)
        IF(ALLOCATED(HuyData(i) % Prev)) DEALLOCATE(HuyData(i) % Prev)
        IF(ALLOCATED(HuyData(i) % Next)) DEALLOCATE(HuyData(i) % Next)
        HuyData(i) % nLines = 0
      END DO
    END IF
    
  CONTAINS

    !------------------------------------------------------------------------------
    !> Moves levelset coordinates in normal direction.
    !> This eliminates the need to compute distance relative to non-zero levelset.
    !------------------------------------------------------------------------------
    SUBROUTINE LevelsetNormalMove()
      !------------------------------------------------------------------------------      
      REAL(KIND=dp) :: x0,y0,x1,y1,ss,phi0,phi1,Normal(2),wei,c
      INTEGER :: i,n,i0,i1
      
      REAL(KIND=dp), ALLOCATABLE :: dx(:), dy(:), NodeWeight(:), nx(:), ny(:)
      
      n = SIZE(PhiVar1D % Values)
      ALLOCATE(dx(n),dy(n),NodeWeight(n),nx(n),ny(n))

      ! Allocate temporal space since we cannot make the computation in-place since the
      ! coordinates and levelset will be needed more than one times. 
      dx = 0.0_dp
      dy = 0.0_dp
      NodeWeight = 0.0_dp
      nx = 0.0_dp
      ny = 0.0_dp
            
      DO i=1,IsoMesh % NumberOfBulkElements        
        i0 = IsoMesh % Elements(i) % NodeIndexes(1)
        i1 = IsoMesh % Elements(i) % NodeIndexes(2)

        x0 = x(i0); y0 = y(i0)
        x1 = x(i1); y1 = y(i1)

        ss = (x0-x1)**2 + (y0-y1)**2
        IF(ss < EPSILON(ss) ) CYCLE        

        ss = SQRT(ss)
        Normal(1) = (y1-y0)
        Normal(2) = -(x1-x0)
        Normal = Normal / ss

        wei = 1.0_dp
        ! wei = ss

        phi0 = PhiVar1D % Values(i0)
        phi1 = PhiVar1D % Values(i1)

        dx(i0) = dx(i0) + Normal(1) * phi0          
        dy(i0) = dy(i0) + Normal(2) * phi0          
        NodeWeight(i0) = NodeWeight(i0) + wei

        dx(i1) = dx(i1) + Normal(1) * phi1          
        dy(i1) = dy(i1) + Normal(2) * phi1          
        NodeWeight(i1) = NodeWeight(i1) + wei

        nx(i0) = nx(i0) + Normal(1); ny(i0) = ny(i0) + Normal(2)
        nx(i1) = nx(i1) + Normal(1); ny(i1) = ny(i1) + Normal(2)
      END DO

      ! A node shared by partitions gets contributions from each: add them up so
      ! that all copies move the same way.
      IF(ParEnv % PEs > 1) THEN
        IF(ASSOCIATED(IsoMesh % ParallelInfo % GInterface)) THEN
          BLOCK
            INTEGER, POINTER :: IdPerm(:)
            ALLOCATE(IdPerm(n))
            IdPerm = [(i, i=1,n)]
            CALL ParallelSumNodalVector(IsoMesh, dx, IdPerm)
            CALL ParallelSumNodalVector(IsoMesh, dy, IdPerm)
            CALL ParallelSumNodalVector(IsoMesh, NodeWeight, IdPerm)
            CALL ParallelSumNodalVector(IsoMesh, nx, IdPerm)
            CALL ParallelSumNodalVector(IsoMesh, ny, IdPerm)
            DEALLOCATE(IdPerm)
          END BLOCK
        END IF
      END IF

      ! Finally move the coordinates to the direction of the averaged normal.
      ! Where the segments nearly reverse (c < FrontNormalMin) the direction is unreliable.
      DO i=1,n
        IF(NodeWeight(i) <= EPSILON(wei)) CYCLE
        c = SQRT(nx(i)**2 + ny(i)**2) / NodeWeight(i)
        IF(c < FrontNormalMin) c = 1.0_dp
        x(i) = x(i) + dx(i) / (NodeWeight(i) * c)
        y(i) = y(i) + dy(i) / (NodeWeight(i) * c)
      END DO
      PhiVar1D % Values = 0.0_dp
      
      DEALLOCATE(dx,dy,NodeWeight,nx,ny)

    END SUBROUTINE LevelsetNormalMove


    !> Swap the front in PolylineData with the advected front kept in HuyData.
    SUBROUTINE SwapHuygensFront()
      INTEGER :: k, n
      REAL(KIND=dp), ALLOCATABLE :: rTmp(:,:)
      INTEGER, ALLOCATABLE :: iTmp(:,:)
      REAL(KIND=dp) :: bb(4)
      DO k=1,ParEnv % PEs
        CALL MOVE_ALLOC(PolylineData(k) % Vals, rTmp)
        CALL MOVE_ALLOC(HuyData(k) % Vals, PolylineData(k) % Vals)
        CALL MOVE_ALLOC(rTmp, HuyData(k) % Vals)
        CALL MOVE_ALLOC(PolylineData(k) % Prev, iTmp)
        CALL MOVE_ALLOC(HuyData(k) % Prev, PolylineData(k) % Prev)
        CALL MOVE_ALLOC(iTmp, HuyData(k) % Prev)
        CALL MOVE_ALLOC(PolylineData(k) % Next, iTmp)
        CALL MOVE_ALLOC(HuyData(k) % Next, PolylineData(k) % Next)
        CALL MOVE_ALLOC(iTmp, HuyData(k) % Next)
        n = PolylineData(k) % nLines; PolylineData(k) % nLines = HuyData(k) % nLines; HuyData(k) % nLines = n
        n = PolylineData(k) % nNodes; PolylineData(k) % nNodes = HuyData(k) % nNodes; HuyData(k) % nNodes = n
        bb = PolylineData(k) % MeshBB; PolylineData(k) % MeshBB = HuyData(k) % MeshBB; HuyData(k) % MeshBB = bb
      END DO
    END SUBROUTINE SwapHuygensFront


    !> Huygens levelset at a node from the front in PolylineData (the advected front, with
    !> the normal move phi in columns 5-6, positive into the ice). The new front is the
    !> envelope of circles of radius |phi| from the old one: on the water side
    !> LS = min (|p-s| + phi(s)), on the ice side LS = -min (|p-s| - phi(s)), over all front
    !> points s. The side and the open-end flag come from SignedDistance, which also
    !> extrapolates the isoline variables from this front.
    FUNCTION HuygensLevelset(node, trusted) RESULT(phip)
      INTEGER :: node
      LOGICAL :: trusted
      REAL(KIND=dp) :: phip
      REAL(KIND=dp) :: xp, yp, sd, sig, best, qx, qy, ux, uy, L, along, perp, kk, s0, g, f0, f1, ph0, ph1
      INTEGER :: k, i
      REAL(KIND=dp) :: best0
      LOGICAL :: BayBest

      sd = SignedDistance(node, trusted)
      ! the circles around an open end on the domain boundary give the front at the wall

      IF(.NOT. trusted) trusted = OpenEndsOnBoundary(SDkmin, SDimin)
      sig = 1.0_dp
      IF(sd < 0.0_dp) sig = -1.0_dp

      xp = Mesh % Nodes % x(node)
      yp = Mesh % Nodes % y(node)
      best = HUGE(best)
      BayBest = .FALSE.
      DO k = 1, ParEnv % PEs
        DO i = 1, PolylineData(k) % nLines

          best0 = best
          ph0 = sig * PolylineData(k) % Vals(i,5)
          ph1 = sig * PolylineData(k) % Vals(i,6)
          qx = xp - PolylineData(k) % Vals(i,1)
          qy = yp - PolylineData(k) % Vals(i,3)
          ux = PolylineData(k) % Vals(i,2) - PolylineData(k) % Vals(i,1)
          uy = PolylineData(k) % Vals(i,4) - PolylineData(k) % Vals(i,3)
          L = SQRT(ux**2 + uy**2)
          f0 = SQRT(qx**2 + qy**2) + ph0

          IF(L < EPSILON(L)) THEN
            best = MIN(best, f0)
            CYCLE
          END IF

          ux = ux / L; uy = uy / L
          along = qx*ux + qy*uy
          perp = ABS(qx*uy - qy*ux)
          f1 = SQRT((L-along)**2 + perp**2) + ph1
          best = MIN(best, f0, f1)

          ! interior minimum of |p-s| + phi(s), phi linear along the segment
          kk = (ph1 - ph0) / L
          IF(ABS(kk) < 1.0_dp) THEN
            s0 = along - kk * perp / SQRT(1.0_dp - kk**2)
            IF(s0 > 0.0_dp .AND. s0 < L) THEN
              g = SQRT((s0-along)**2 + perp**2) + ph0 + kk * s0
              best = MIN(best, g)
            END IF
          END IF

          ! the front of an enclosed bay filled with ice in this update
          IF(best < best0 .AND. nBays > 0 .AND. ALLOCATED(BaySeg)) THEN
            BayBest = .FALSE.
            IF(k <= SIZE(BaySeg,1) .AND. i <= SIZE(BaySeg,2)) BayBest = BaySeg(k,i)
          END IF
        END DO
      END DO

      phip = sig * best

      ! nearest to a filled bay: the moved front, where the bay is already ice
      IF(BayBest) trusted = .FALSE.
    END FUNCTION HuygensLevelset


    !> Replace PrevPolyline by the LS = 0 line of the new levelset: one segment per element
    !> cut on two of its edges, gathered from all partitions. The isoline variables at the
    !> segment ends are taken from the nearest point of the advected front (HuyData), which
    !> carried them; the levelset columns are zero.
    SUBROUTINE HuygensPrevFront()
      INTEGER :: e, n, a, b, c, k, nc, nl, nSeg, ierr
      INTEGER, POINTER :: Ind(:)
      INTEGER, ALLOCATABLE :: cnt(:), disp(:)
      REAL(KIND=dp) :: ls(4), px(2), py(2), r
      REAL(KIND=dp), ALLOCATABLE :: Seg(:,:), Buf(:), AllBuf(:)

      nc = SIZE(PrevPolyline,2)
      DO k=1,ParEnv % PEs
        IF(HuyData(k) % nLines == 0) CYCLE
        IF(SIZE(HuyData(k) % Vals,2) /= nc) RETURN
      END DO

      ALLOCATE(Seg(MAX(1,Mesh % NumberOfBulkElements), nc))
      Seg = 0.0_dp
      nl = 0
      DO e=1,Mesh % NumberOfBulkElements
        Ind => Mesh % Elements(e) % NodeIndexes
        n = Mesh % Elements(e) % TYPE % ElementCode / 100
        IF(n < 3 .OR. n > 4) CYCLE
        IF(ANY(PhiVar2D % Perm(Ind(1:n)) == 0)) CYCLE
        ls(1:n) = PhiVar2D % Values(PhiVar2D % Perm(Ind(1:n)))

        c = 0
        DO a=1,n
          b = MOD(a,n) + 1
          IF((ls(a) < 0.0_dp) .NEQV. (ls(b) < 0.0_dp)) THEN
            c = c + 1
            IF(c > 2) EXIT
            r = ls(a) / (ls(a) - ls(b))
            px(c) = (1-r) * Mesh % Nodes % x(Ind(a)) + r * Mesh % Nodes % x(Ind(b))
            py(c) = (1-r) * Mesh % Nodes % y(Ind(a)) + r * Mesh % Nodes % y(Ind(b))
          END IF
        END DO

        IF(c /= 2) CYCLE
        nl = nl + 1
        Seg(nl,1) = px(1); Seg(nl,2) = px(2); Seg(nl,3) = py(1); Seg(nl,4) = py(2)
        DO k=1,2
          CALL NearestHuygensValues(px(k), py(k), k, Seg(nl,:))
        END DO
      END DO

      nSeg = nl
      IF(ParEnv % PEs > 1) THEN
        ALLOCATE(cnt(ParEnv % PEs), disp(ParEnv % PEs), Buf(MAX(1,nl*nc)))
        CALL MPI_ALLGATHER(nl, 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, Solver % Matrix % Comm, ierr)
        nSeg = SUM(cnt)
        cnt = cnt * nc
        disp(1) = 0

        DO k=2,ParEnv % PEs
          disp(k) = disp(k-1) + cnt(k-1)
        END DO
        DO k=1,nl
          Buf((k-1)*nc+1:k*nc) = Seg(k,:)
        END DO

        ALLOCATE(AllBuf(MAX(1,nSeg*nc)))
        CALL MPI_ALLGATHERV(Buf, nl*nc, MPI_DOUBLE_PRECISION, AllBuf, cnt, disp, &
            MPI_DOUBLE_PRECISION, Solver % Matrix % Comm, ierr)
      END IF
      IF(nSeg == 0) RETURN

      DEALLOCATE(PrevPolyline)
      ALLOCATE(PrevPolyline(nSeg,nc))
      IF(ParEnv % PEs > 1) THEN
        DO k=1,nSeg
          PrevPolyline(k,:) = AllBuf((k-1)*nc+1:k*nc)
        END DO
      ELSE
        PrevPolyline(1:nSeg,:) = Seg(1:nSeg,:)
      END IF
    END SUBROUTINE HuygensPrevFront


    !> Isoline variables at (xq,yq) from the nearest point of the advected front, stored
    !> in the columns of segment end e (1 or 2) of Row.
    SUBROUTINE NearestHuygensValues(xq, yq, e, Row)
      REAL(KIND=dp) :: xq, yq, Row(:)
      INTEGER :: e
      INTEGER :: k, i, j, kmin, imin
      REAL(KIND=dp) :: dx, dy, s, d2, dmin, smin

      dmin = HUGE(dmin); kmin = 0; imin = 0; smin = 0.0_dp
      DO k=1,ParEnv % PEs
        DO i=1,HuyData(k) % nLines
          dx = HuyData(k) % Vals(i,2) - HuyData(k) % Vals(i,1)
          dy = HuyData(k) % Vals(i,4) - HuyData(k) % Vals(i,3)
          s = 0.0_dp
          IF(dx**2 + dy**2 > TINY(dx)) s = ((xq-HuyData(k) % Vals(i,1))*dx + (yq-HuyData(k) % Vals(i,3))*dy) / (dx**2 + dy**2)
          s = MIN(MAX(s, 0.0_dp), 1.0_dp)
          d2 = (xq-HuyData(k) % Vals(i,1)-s*dx)**2 + (yq-HuyData(k) % Vals(i,3)-s*dy)**2
          IF(d2 < dmin) THEN
            dmin = d2; kmin = k; imin = i; smin = s
          END IF
        END DO
      END DO

      IF(kmin == 0) RETURN
      DO j=7,SIZE(Row)-1,2
        Row(j+e-1) = (1-smin) * HuyData(kmin) % Vals(imin,j) + smin * HuyData(kmin) % Vals(imin,j+1)
      END DO
    END SUBROUTINE NearestHuygensValues


    !------------------------------------------------------------------------------
    !> Computes the signed distance to zero levelset. 
    !------------------------------------------------------------------------------
    SUBROUTINE PopulatePolyline(EditMesh)
      !------------------------------------------------------------------------------      
      LOGICAL :: EditMesh
      REAL(KIND=dp) :: x0,y0,x1,y1,ss,TotLineLen,phi0,phi1
      INTEGER :: i,j,k,m,i0,i1,nCol,dofs,k2
      INTEGER, ALLOCATABLE :: PL_local(:,:),NodeToElem(:,:),NodeElemCount(:),RecvElems(:,:),&
        rdisps(:),RecvFrom(:)
      TYPE(Variable_t), POINTER :: Var1D => NULL()
      INTEGER :: MyPe,PEs,Phase,counter,SharedCount,nMax
      LOGICAL, ALLOCATABLE :: Skip(:),RemoveLines(:,:),RemoveElems(:,:)
      INTEGER, ALLOCATABLE :: ElemOfLine(:)
      REAL(KIND=dp), ALLOCATABLE :: OldArea(:,:)
      TYPE(ValueList_t), POINTER :: Params
      !------------------------------------------------------------------------------

      nCol = 6

      nVar = 0
      iAvoid = 0
      TotLineLen = 0.0_dp

      Params => CurrentModel % Simulation
      
      DO k = 1,100    
        str = ListGetString( Params,'isoline variable '//I2S(k), Found )
        IF(.NOT. Found ) EXIT            

        ! The levelset is really computed, do not interpolate it. 
        IF(str == CutStr) iAvoid = k 

        Found = .FALSE.
        DO j=1, CurrentModel % NumberOfSolvers
          IF( CurrentModel % Solvers(j) % Variable % Name == str ) THEN
            IF( CurrentModel % Solvers(j) % SplitFEM ) THEN
              CALL Info('PopulatePolyline','SplitFEM field '//TRIM(str)//' of solver '//I2S(j),Level=15)
              EXIT
            END IF
          END IF
        END DO
        
        Var1D => VariableGet( IsoMesh % Variables, str, ThisOnly = .TRUE. )
        IF(.NOT. ASSOCIATED(Var1D)) EXIT
        nVar = k
        nCol = nCol + 2 * Var1D % Dofs
        
        IF(InfoActive(25)) THEN
          PRINT *,'Mesh1D Range for '//TRIM(Var1D % Name)//': ',&
              MINVAL(Var1D % Values), MAXVAL(Var1D % Values) 
        END IF
      END DO
      
      m = Isomesh % NumberOfBulkElements
      MyPe = ParEnv % MyPe + 1
      PEs = ParEnv % PEs

      IF(PEs > 1) THEN
        BLOCK
          INTEGER, ALLOCATABLE :: SendCount(:),SendElems(:,:),RecvCount(:),sdisps(:)
          INTEGER :: comm, ierr

          comm = Solver % Matrix % Comm

          ALLOCATE(SendCount(PEs))

          ! if a node is at an intersect can be shared with 3+ parts
          SendCount = 0
          DO k=1, PEs
            IF(k==MyPE) CYCLE
            DO i=1, IsoMesh % NumberOfBulkElements
              i0 = IsoMesh % Elements(i) % NodeIndexes(1)
              i1 = IsoMesh % Elements(i) % NodeIndexes(2)
              IF(.NOT. (IsoMesh % ParallelInfo % GInterface(i0) .OR. &
                IsoMesh % ParallelInfo % GInterface(i1)) ) CYCLE
              IF(IsoMesh % ParallelInfo % GInterface(i0)) THEN
                IF(ANY(IsoMesh % ParallelInfo % NeighbourList(i0) % Neighbours == k-1)) THEN
                  SendCount(k) = SendCount(k) + 1
                END IF
              END IF
              IF(IsoMesh % ParallelInfo % GInterface(i1)) THEN
                IF(ANY(IsoMesh % ParallelInfo % NeighbourList(i1) % Neighbours == k-1)) THEN
                  SendCount(k) = SendCount(k) + 1
                END IF
              END IF
            END DO
          END DO

          ALLOCATE(SendElems(SUM(SendCount),2))

          counter = 0
          DO k=1, PEs
            IF(k==MyPE) CYCLE
            DO i=1, IsoMesh % NumberOfBulkElements
              i0 = IsoMesh % Elements(i) % NodeIndexes(1)
              i1 = IsoMesh % Elements(i) % NodeIndexes(2)
              IF(.NOT. (IsoMesh % ParallelInfo % GInterface(i0) .OR. &
                IsoMesh % ParallelInfo % GInterface(i1)) ) CYCLE
              IF(IsoMesh % ParallelInfo % GInterface(i0)) THEN
                IF(ANY(IsoMesh % ParallelInfo % NeighbourList(i0) % Neighbours == k-1)) THEN
                  counter = counter + 1
                  SendElems(counter,1) = i
                  SendElems(counter,2) = IsoMesh % ParallelInfo % GlobalDOFS(i0)
                END IF
              END IF
              IF(IsoMesh % ParallelInfo % GInterface(i1)) THEN
                IF(ANY(IsoMesh % ParallelInfo % NeighbourList(i1) % Neighbours == k-1)) THEN
                  counter = counter + 1
                  SendElems(counter,1) = i
                  SendElems(counter,2) = IsoMesh % ParallelInfo % GlobalDOFS(i1)
                END IF
              END IF
            END DO
          END DO

          ALLOCATE(rdisps(PEs))

          CALL MPI_ALLREDUCE(MPI_IN_PLACE, nCol, 1, MPI_INTEGER, MPI_MAX, comm, ierr)

          ALLOCATE(RecvCount(PEs), sdisps(PEs))
          CALL MPI_ALLTOALL(SendCount, 1, MPI_INTEGER, RecvCount, 1, MPI_INTEGER, comm, ierr)

          sdisps(1) = 0
          rdisps(1) = 0
          DO i=2, PEs
            sdisps(i) = sdisps(i-1) + SendCount(i-1)
            rdisps(i) = rdisps(i-1) + RecvCount(i-1)
          END DO

          SharedCount = SUM(RecvCount)
          ALLOCATE(RecvElems(SharedCount,2))

          CALL MPI_Alltoallv(SendElems(:,1), SendCount, sdisps, MPI_INTEGER, &
                            RecvElems(:,1), RecvCount, rdisps, MPI_INTEGER, &
                            comm, ierr)
          CALL MPI_Alltoallv(SendElems(:,2), SendCount, sdisps, MPI_INTEGER, &
                            RecvElems(:,2), RecvCount, rdisps, MPI_INTEGER, &
                            comm, ierr)

          ALLOCATE(RecvFrom(SharedCount))
          counter = 0
          DO i=1,PEs
            RecvFrom(counter+1:counter+RecvCount(i)) = i
            counter = counter + RecvCount(i)
          END DO

        END BLOCK
      END IF

#if 0
      PolylineData(MyPe) % MeshBB(1) = MINVAL(Mesh % Nodes % x)
      PolylineData(MyPe) % MeshBB(2) = MAXVAL(Mesh % Nodes % x)
      PolylineData(MyPe) % MeshBB(3) = MINVAL(Mesh % Nodes % y)
      PolylineData(MyPe) % MeshBB(4) = MAXVAL(Mesh % Nodes % y)
#endif

      ALLOCATE(Skip(IsoMesh % NumberOfBulkElements), &
        NodeToElem(IsoMesh % NumberOfNodes,2), NodeElemCount(IsoMesh % NumberOfNodes))

      Skip = .FALSE.
      NodeToElem = 0; NodeElemCount = 0
      DO Phase=0,1
        m = 0
        DO i=1,IsoMesh % NumberOfBulkElements        
          i0 = IsoMesh % Elements(i) % NodeIndexes(1)
          i1 = IsoMesh % Elements(i) % NodeIndexes(2)

          x0 = x(i0); y0 = y(i0)
          x1 = x(i1); y1 = y(i1)
          
          ss = (x0-x1)**2 + (y0-y1)**2
          
          ! This is too short for anything useful...
          ! Particularly difficult it is to decide on left/right if the segment is a stub.
          IF(ss < EPSILON(ss) ) THEN
            Skip(i) = .TRUE.
            CYCLE
          END IF
                    
          m = m+1

          ! assumption here is there are no divides or intersections at nodes
          ! should be fine sine this is only used for arbitray intersections
          ! shared node intersections dealt with later
          IF(Phase == 0) THEN
            NodeElemCount(i0) = NodeElemCount(i0) + 1
            NodeElemCount(i1) = NodeElemCount(i1) + 1

            IF(PEs > 1) THEN
            ! can't use SIZE(Mesh % ParallelInfo % NeighbourList(i0) % Neighbours)-1
            ! as this includes all neighbours to the bulk element from Mesh not the ones to SplitFEM
            ! so we have to check against shared globaldofs
              IF(IsoMesh % ParallelInfo % GInterface(i0) .OR. &
                  IsoMesh % ParallelInfo % GInterface(i1)) THEN
                DO j=1, SharedCount
                  IF(IsoMesh % ParallelInfo % GlobalDOFs(i0) == RecvElems(j,2)) THEN
                    NodeElemCount(i0) = NodeElemCount(i0) + 1
                  END IF
                  IF(IsoMesh % ParallelInfo % GlobalDOFs(i1) == RecvElems(j,2)) THEN
                    NodeElemCount(i1) = NodeElemCount(i1) + 1
                  END IF
                END DO
              END IF
            END IF

            IF(NodeToElem(i0,1) == 0) THEN
              NodeToElem(i0,1) = m
            ELSE
              NodeToElem(i0,2) = m
            END IF

            IF(NodeToElem(i1,1) == 0) THEN
              NodeToElem(i1,1) = m
            ELSE
              NodeToElem(i1,2) = m
            END IF
          END IF


          IF(Phase==0) CYCLE

          !assign neigbours
          IF(NodeToElem(i0,1) == m) THEN
            PolylineData(MyPe) % Prev(m,1) = NodeToElem(i0,2)
          ELSE
            PolylineData(MyPe) % Prev(m,1) = NodeToElem(i0,1)
          END IF

          IF(NodeToElem(i1,1) == m) THEN
            PolylineData(MyPe) % Next(m,1) = NodeToElem(i1,2)
          ELSE
            PolylineData(MyPe) % Next(m,1) = NodeToElem(i1,1)
          END IF

          IF(PEs > 1) THEN
            IF(IsoMesh % ParallelInfo % GInterface(i0) .OR. &
                  IsoMesh % ParallelInfo % GInterface(i1)) THEN
              DO j=1, SharedCount
                IF(IsoMesh % ParallelInfo % GlobalDOFs(i0) == RecvElems(j,2)) THEN
                  PolylineData(MyPe) % Prev(m,1) = RecvElems(j,1)
                  PolylineData(MyPe) % Prev(m,2) = RecvFrom(j)
                END IF
                IF(IsoMesh % ParallelInfo % GlobalDOFs(i1) == RecvElems(j,2)) THEN
                  PolylineData(MyPe) % Next(m,1) = RecvElems(j,1)
                  PolylineData(MyPe) % Next(m,2) = RecvFrom(j)
                END IF
              END DO
            END IF
          END IF

          ! node on intersection so mark with negative
          IF(NodeElemCount(i0) > 2) PolylineData(MyPe) % Prev(m,1) = -1
          IF(NodeElemCount(i1) > 2) PolylineData(MyPe) % Next(m,1) = -1
          !IF(NodeElemCount(i0) > 2 .OR. NodeElemCount(i1) > 2) &
          !  PRINT*, ParEnv % MyPE, 'nodeelemcount', NodeElemCount(i0), NodeElemCount(i1), &
          !    'indices', i0, i1

          PL_local(m,1) = i0
          ElemOfLine(m) = i
          PL_local(m,2) = i1

          TotLineLen = TotLineLen + SQRT(ss)

          phi0 = PhiVar1D % Values(i0)
          phi1 = PhiVar1D % Values(i1)
          
          ! Coordinates for the polyline. 
          PolylineData(MyPe) % Vals(m,1) = x0
          PolylineData(MyPe) % Vals(m,2) = x1
          PolylineData(MyPe) % Vals(m,3) = y0
          PolylineData(MyPe) % Vals(m,4) = y1

          ! Levelset values for the polyline. 
          PolylineData(MyPe) % Vals(m,5) = phi0
          PolylineData(MyPe) % Vals(m,6) = phi1

          j = 7

          DO k = 1,nVar
            IF(k==iAvoid) CYCLE

            str = ListGetString( Params,'isoline variable '//I2S(k), Found )
            Var1D => VariableGet( IsoMesh % Variables, str, ThisOnly = .TRUE. )

            dofs = Var1D % Dofs
            DO k2=1,dofs              
              PolylineData(MyPe) % Vals(m,j)   = Var1D % Values(dofs*(Var1D % Perm(i0)-1)+k2)
              PolylineData(MyPe) % Vals(m,j+1) = Var1D % Values(dofs*(Var1D % Perm(i1)-1)+k2)
              j = j+2
            END DO
          END DO
        END DO

        
        IF(Phase==0) THEN
          CALL Info('LevelsetUpdate','Allocating PolylineData of size '//I2S(m)//' x '//I2S(nCol),Level=8)
          PolylineData(MyPe) % nLines = m
          PolylineData(MyPe) % nNodes = Mesh % NumberOfNodes
          ALLOCATE(PolylineData(MyPe) % Vals(m,nCol), PolylineData(MyPe) % Next(m,2),&
              PolylineData(MyPE) % Prev(m,2), PL_local(m,2), ElemOfLine(MAX(1,m)))
          PolylineData(MyPe) % Vals = 0.0_dp
          PolylineData(MyPe) % Next(:,1) = 0
          PolylineData(MyPe) % Prev(:,1) = 0
          PolylineData(MyPe) % Prev(:,2) = MyPE
          PolylineData(MyPe) % Next(:,2) = MyPE
        END IF
        
      END DO

      !need to get share local intersects
      IF(PEs > 1 ) THEN        
        BLOCK
          INTEGER, ALLOCATABLE :: nPar(:)
          INTEGER :: comm, ierr, status(MPI_STATUS_SIZE)
          
          ALLOCATE(nPar(PEs))
          comm = Solver % Matrix % Comm

          nPar = 0
          nPar(MyPe) = PolylineData(MyPe) % nLines
          CALL MPI_ALLREDUCE(MPI_IN_PLACE, nPar, PEs, MPI_INTEGER, MPI_MAX, comm, ierr)
          DO i=1,PEs
            PolylineData(i) % nLines = nPar(i)
          END DO
          
          nPar = 0
          nPar(MyPe) = Mesh % NumberOfNodes
          CALL MPI_ALLREDUCE(MPI_IN_PLACE, nPar, PEs, MPI_INTEGER, MPI_MAX, comm, ierr)
          DO i=1,PEs
            PolylineData(i) % nNodes = nPar(i)
          END DO
          CALL MPI_BARRIER( comm, ierr )
          
          IF( PolylineData(MyPe) % nNodes > 1) THEN
            DO i=1,PEs            
              IF(i==MyPe) CYCLE
              m = PolylineData(i) % nLines
              IF(m>0) ALLOCATE(PolylineData(i) % Vals(m,nCol), &
                  PolylineData(i) % Next(m,2), PolylineData(i) % Prev(m,2))
            END DO
          END IF

          ! The whole polyline goes to every partition: make sure the send buffer is big enough
          CALL CheckBuffer(PEs*(PolylineData(MyPe) % nLines*(2*nCol+4) + 3*MPI_BSEND_OVERHEAD))

          DO i=1,PEs
            IF(i==MyPe) CYCLE              
            IF(PolylineData(MyPe) % nLines == 0 .OR. PolylineData(i) % nNodes == 0 ) CYCLE

            ! Sent data from partition MyPe to i           
            k = PolylineData(MyPe) % nLines * nCol
            CALL MPI_BSEND( PolylineData(MyPe) % Vals, k, MPI_DOUBLE_PRECISION,i-1, &
                1001, comm, ierr )
            k = PolylineData(MyPe) % nLines * 2
            CALL MPI_BSEND( PolylineData(MyPe) % Next, k, MPI_INTEGER,i-1, &
                1002, comm, ierr )
            CALL MPI_BSEND( PolylineData(MyPe) % Prev, k, MPI_INTEGER,i-1, &
                1003, comm, ierr )
          END DO
            
          DO i=1,PEs
            IF(i==MyPe) CYCLE              
            IF(PolylineData(i) % nLines == 0 .OR. PolylineData(MyPe) % nNodes == 0 ) CYCLE
            
            ! Receive data from partition i to MyPe
            k = PolylineData(i) % nLines * nCol
            CALL MPI_RECV( PolylineData(i) % Vals, k, MPI_DOUBLE_PRECISION,i-1, &
                1001, comm, status, ierr )
            k = PolylineData(i) % nLines * 2
            CALL MPI_RECV( PolylineData(i) % Next, k, MPI_INTEGER,i-1, &
                1002, comm, status, ierr )
            CALL MPI_RECV( PolylineData(i) % Prev, k, MPI_INTEGER,i-1, &
                1003, comm, status, ierr )
          END DO

          CALL MPI_BARRIER( comm, ierr )

          k = SUM( PolylineData(1:PEs) % nLines ) 
          CALL Info('LevelSetUpdate','Number of line segments in parallel system: '//I2S(k),Level=7)
          
          CALL MPI_ALLREDUCE(MPI_IN_PLACE, TotLineLen, 1, MPI_DOUBLE_PRECISION, MPI_SUM, comm, ierr)
        END BLOCK
      END IF


      nMax = 0
      DO i=1,PEs
        nMax = MAX(nMax, PolylineData(i) % nLines)
      END DO

      ALLOCATE(RemoveLines(PEs, nMax))
      RemoveLines = .FALSE.
      IF(EditMesh) THEN
        IF(ALLOCATED(BaySeg)) DEALLOCATE(BaySeg)
        ALLOCATE(BaySeg(PEs, nMax))
        BaySeg = .FALSE.
      END IF

      ! only clean up the polyline if we are moving it
      IF(EditMesh) THEN
        CALL FrontOldArea(PL_local, OldArea)
        CALL RemoveFrontLoops(RemoveLines, OldArea)
      END IF

      ! The isoline mesh follows the cleaned front: moved ends and removed segments
      IF(EditMesh) THEN
        DO m=1,PolylineData(MyPe) % nLines
          IF(RemoveLines(MyPe,m)) CYCLE
          IsoMesh % Nodes % x(PL_local(m,1)) = PolylineData(MyPe) % Vals(m,1)
          IsoMesh % Nodes % y(PL_local(m,1)) = PolylineData(MyPe) % Vals(m,3)
          IsoMesh % Nodes % x(PL_local(m,2)) = PolylineData(MyPe) % Vals(m,2)
          IsoMesh % Nodes % y(PL_local(m,2)) = PolylineData(MyPe) % Vals(m,4)
        END DO

        ! RemoveLines is per polyline line; skipped (zero-length) elements have no line
        ALLOCATE(RemoveElems(PEs, MAX(1,IsoMesh % NumberOfBulkElements)))
        RemoveElems = .FALSE.
        DO m=1,PolylineData(MyPe) % nLines
          RemoveElems(MyPe, ElemOfLine(m)) = RemoveLines(MyPe, m)
        END DO
        CALL DeallocateMeshLines(IsoMesh, RemoveElems)
        DEALLOCATE(RemoveElems)

      END IF
      CALL DeallocatePolyLines(RemoveLines, nCol)

      WRITE(Message,'(A,ES12.3)') 'SplitFEM isoline length:',TotLineLen
      CALL Info('LevelSetUpdate',Message,Level=6)

      CALL ListAddConstReal(CurrentModel % Simulation,'res: splitfem isoline length',TotLineLen )
      
      IF(InfoActive(25)) THEN
        CALL Info('LevelSetUpdate','Polyline interval for Isoline variables')

        j = SIZE(PolylineData(MyPe) % Vals(:,1))
        CALL VectorValuesRange(PolylineData(MyPe) % Vals(:,1),j,'x')
        CALL VectorValuesRange(PolylineData(MyPe) % Vals(:,3),j,'y')
        CALL VectorValuesRange(PolylineData(MyPe) % Vals(:,5),j,'phi')
        i = 7
        DO k = 1,nVar
          str = ListGetString( Params,'isoline variable '//I2S(k), Found )          
          CALL VectorValuesRange(PolylineData(MyPe) % Vals(:,i),j,TRIM(str))
          i = i+2
        END DO
      END IF
      
    END SUBROUTINE PopulatePolyline
    !------------------------------------------------------------------------------


    SUBROUTINE DeallocateMeshLines(Mesh, RemoveLines)
      TYPE(Mesh_t), TARGET :: Mesh
      LOGICAL :: RemoveLines(:,:)
      !------------------------------
      TYPE(Element_t), POINTER :: Element,WorkElements(:)
      INTEGER :: i,MyPE,n

      MyPE = ParEnv % MyPE + 1

      
      n = Mesh % NumberOfBulkElements
      IF( ALL(.NOT. RemoveLines(MyPe, :n)) ) RETURN ! no change

      ALLOCATE(WorkElements(COUNT(.NOT. RemoveLines(MyPe, :n))))
      WorkElements = PACK(Mesh % Elements, (.NOT. RemoveLines(MyPe,:n)))

      DO i=1, Mesh % NumberOfBulkElements
        IF(RemoveLines(MyPE, i)) THEN
          Element => Mesh % Elements(i)
          IF ( ASSOCIATED( Element % NodeIndexes ) ) &
            DEALLOCATE( Element % NodeIndexes )
          Element % NodeIndexes => NULL()
          IF ( ASSOCIATED( Element % BoundaryInfo ) ) &
            DEALLOCATE( Element % BoundaryInfo )
        END IF
      END DO

      IF(ASSOCIATED(Mesh % Elements)) DEALLOCATE(Mesh % Elements)
      Mesh % Elements => WorkElements
      Mesh % NumberOfBulkElements = SIZE(WorkElements)
      NULLIFY(WorkElements)

    END SUBROUTINE DeallocateMeshLines

    SUBROUTINE DeallocatePolyLines(RemoveLines, nCol)
      LOGICAL :: RemoveLines(:,:)
      INTEGER :: nCol
      !------------------------------
      INTEGER :: i,j,k,n,PEs,nMax,counter,nLines,MyPE
      REAL(KIND=dp), ALLOCATABLE :: Vals(:,:)
      INTEGER, ALLOCATABLE :: WorkInt(:,:), WorkInt2(:,:),ns(:)
      LOGICAL, ALLOCATABLE :: WorkLogical(:)

      PEs = ParEnv % PEs
      MyPE = ParEnv % MyPE + 1

      ALLOCATE(Ns(PEs))

      nMax = 0
      DO i=1, PEs
        IF(nMax < PolylineData(i) % nLines) nMax = PolylineData(i) % nLines
        ns(i) = COUNT(.NOT. RemoveLines(i, :PolylineData(i) % nLines))
      END DO

      ALLOCATE(Vals(nMax,nCol), WorkInt(nMax,2), WorkLogical(nMax), &
        WorkInt2(PEs,nMax))

      ! New numbering of the remaining lines of every partition: the links of a line may point to any of them.
      WorkInt2 = 0
      DO i=1, PEs
        k = i
        counter = 0
        DO j=1, PolylineData(k) % nLines
          IF(RemoveLines(k,j)) CYCLE
          counter = counter + 1
          WorkInt2(i,j) = counter
        END DO
      END DO

      DO i=1, PEs
        nLines = PolylineData(i) % nLines

        n = Ns(i)

        IF(ALL(.NOT. RemoveLines(i,:nLines))) THEN
          ! Nothing removed here, but links may point to partitions where lines were removed
          DO j=1, n
            IF(PolylineData(i) % Prev(j,1) > 0) PolylineData(i) % Prev(j,1) = &
                WorkInt2(PolylineData(i) % Prev(j,2), PolylineData(i) % Prev(j,1))
            IF(PolylineData(i) % Next(j,1) > 0) PolylineData(i) % Next(j,1) = &
                WorkInt2(PolylineData(i) % Next(j,2), PolylineData(i) % Next(j,1))
          END DO
          CYCLE
        END IF

        counter = 0
        IF(n > 0) THEN
          IF(PolylineData(i) % nLines > 0) THEN

            DO j=1, nCol
              Vals(1:n,j) = PACK(PolylineData(i) % Vals(:,j), .NOT. RemoveLines(i,:nLines))
            END DO

            DEALLOCATE(PolylineData(i) % Vals)
            ALLOCATE(PolylineData(i) % Vals(n,nCol))
            PolylineData(i) % Vals = Vals(1:n,:)

            WorkInt(1:n,1) = PACK(PolylineData(i) % Prev(:,1), .NOT. RemoveLines(i,:nLines))
            WorkInt(1:n,2) = PACK(PolylineData(i) % Prev(:,2), .NOT. RemoveLines(i,:nLines))
            DEALLOCATE(PolylineData(i) % Prev)
            ALLOCATE(PolylineData(i) % Prev(n,2))
            PolylineData(i) % Prev(:,1) = WorkInt(1:n,1)
            PolylineData(i) % Prev(:,2) = WorkInt(1:n,2)

            WorkInt(1:n,1) = PACK(PolylineData(i) % Next(:,1), .NOT. RemoveLines(i,:nLines))
            WorkInt(1:n,2) = PACK(PolylineData(i) % Next(:,2), .NOT. RemoveLines(i,:nLines))
            DEALLOCATE(PolylineData(i) % Next)
            ALLOCATE(PolylineData(i) % Next(n,2))
            PolylineData(i) % Next(:,1) = WorkInt(1:n,1)
            PolylineData(i) % Next(:,2) = WorkInt(1:n,2)

            ! update next and prev
            DO j=1, n
              ! -1 marks a shared node and 0 no link: only renumber real links
              IF(PolylineData(i) % Prev(j,1) > 0) THEN
                k = PolylineData(i) % Prev(j,2)
                PolylineData(i) % Prev(j,1) = WorkInt2(k, PolylineData(i) % Prev(j,1))
                IF (PolylineData(i) % Prev(j,1) > ns(PolylineData(i) % Prev(j,2)) ) &
                  PolylineData(i) % Prev(j,1) = 0
                !PolylineData(i) % Prev(j,2) = WorkInt2(PolylineData(i) % Prev(j,2))
              END IF
              IF(PolylineData(i) % Next(j,1) > 0) THEN
                k = PolylineData(i) % Next(j,2)
                PolylineData(i) % Next(j,1) = WorkInt2(k, PolylineData(i) % Next(j,1))
                IF (PolylineData(i) % Next(j,1) > ns(PolylineData(i) % Next(j,2)) ) &
                  PolylineData(i) % Next(j,1) = 0
                !PolylineData(i) % Next(j,2) = WorkInt2(PolylineData(i) % Next(j,2))
              END IF
            END DO

            PolylineData(i) % nLines = n
          END IF
        ELSE
          ! Every line of this partition was removed
          PolylineData(i) % nLines = 0
        END IF
      END DO

    END SUBROUTINE DeallocatePolyLines


    !------------------------------------------------------------------------------
    !> Keep the outline of an enclosed bay filled with ice in this update.
    SUBROUTINE AddFilledBay(Q, m)
      INTEGER :: m
      REAL(KIND=dp) :: Q(:,:)

      REAL(KIND=dp), ALLOCATABLE :: WP(:,:)
      INTEGER, ALLOCATABLE :: WO(:)
      INTEGER :: n

      IF(nBays == 0) THEN
        IF(ALLOCATED(BayPts)) DEALLOCATE(BayPts)
        IF(ALLOCATED(BayOff)) DEALLOCATE(BayOff)
        ALLOCATE(BayPts(0,2), BayOff(1))
        BayOff(1) = 0
      END IF
      n = BayOff(nBays+1)
      ALLOCATE(WP(n+m,2), WO(nBays+2))
      IF(n > 0) WP(1:n,:) = BayPts(1:n,:)
      WP(n+1:n+m,:) = Q(1:m,1:2)
      WO(1:nBays+1) = BayOff(1:nBays+1)
      WO(nBays+2) = n + m
      CALL MOVE_ALLOC(WP, BayPts)
      CALL MOVE_ALLOC(WO, BayOff)
      nBays = nBays + 1
    END SUBROUTINE AddFilledBay

    !> Is the point inside one of the bays filled in this update (even-odd rule)?
    FUNCTION InFilledBay(xq, yq) RESULT(Inside)
      REAL(KIND=dp) :: xq, yq
      LOGICAL :: Inside

      INTEGER :: b, i, j
      REAL(KIND=dp) :: xi, yi, xj, yj

      Inside = .FALSE.
      DO b=1,nBays
        j = BayOff(b+1)
        DO i=BayOff(b)+1,BayOff(b+1)
          xi = BayPts(i,1); yi = BayPts(i,2)
          xj = BayPts(j,1); yj = BayPts(j,2)
          IF((yi > yq) .NEQV. (yj > yq)) THEN
            IF(xq < xi + (yq - yi) * (xj - xi) / (yj - yi)) Inside = .NOT. Inside
          END IF
          j = i
        END DO
        IF(Inside) RETURN
      END DO
    END FUNCTION InFilledBay


    !------------------------------------------------------------------------------
    !> Signed area term (x0 y1 - x1 y0)/2 of every segment before the move, from the
    !> isoline mesh coordinates kept in xOld, yOld, in the global segment order.
    SUBROUTINE FrontOldArea(PL_local, OldArea)
      INTEGER :: PL_local(:,:)
      REAL(KIND=dp), ALLOCATABLE :: OldArea(:,:)

      INTEGER :: k, m, n, PEs, MyPe, ierr
      INTEGER, ALLOCATABLE :: Cnt(:), Dsp(:)
      REAL(KIND=dp), ALLOCATABLE :: Loc(:,:)

      PEs = ParEnv % PEs
      MyPe = ParEnv % MyPe + 1
      ALLOCATE(Cnt(PEs), Dsp(PEs))
      DO k=1,PEs
        Cnt(k) = 3 * PolylineData(k) % nLines
      END DO
      Dsp(1) = 0
      DO k=2,PEs
        Dsp(k) = Dsp(k-1) + Cnt(k-1)
      END DO
      ALLOCATE(OldArea(3, MAX(1,SUM(Cnt)/3)))
      OldArea = 0.0_dp

      n = PolylineData(MyPe) % nLines
      ALLOCATE(Loc(3, MAX(1,n)))
      Loc = 0.0_dp
      IF(ALLOCATED(xOld)) THEN
        IF(SIZE(xOld) == SIZE(x)) THEN
          DO m=1,n
            Loc(1,m) = 0.5_dp * (xOld(PL_local(m,1)) * yOld(PL_local(m,2)) - &
                xOld(PL_local(m,2)) * yOld(PL_local(m,1)))
            Loc(2,m) = xOld(PL_local(m,2)) - xOld(PL_local(m,1))
            Loc(3,m) = yOld(PL_local(m,2)) - yOld(PL_local(m,1))
          END DO
        END IF
      END IF

      IF(PEs > 1) THEN
        CALL MPI_ALLGATHERV(Loc, 3*n, MPI_DOUBLE_PRECISION, OldArea, Cnt, Dsp, &
            MPI_DOUBLE_PRECISION, Solver % Matrix % Comm, ierr)
      ELSE
        OldArea(:,1:n) = Loc(:,1:n)
      END IF

    END SUBROUTINE FrontOldArea


    !------------------------------------------------------------------------------
    !> Remove the loops that form where the moved front crosses itself.
    !> At a crossing of segments A and B the line splits into the part outside the
    !> crossing and a closed loop: the segments between A and B along the line.
    !> The loop is removed unless what its orientation encloses
    !> (ice is on the right of the line) is what its inside was before the move;
    !> then it is kept as a closed line of its own. An enclosed bay (a kept loop of
    !> water) is deleted if "SplitFEM Remove Enclosed Bays" is True.
    !> Crossings are found on the whole front (FrontCrossings) and done innermost
    !> first. Every partition holds the whole polyline, so all do the same.
    !------------------------------------------------------------------------------
    SUBROUTINE RemoveFrontLoops(RemoveLines, OldArea)
      LOGICAL :: RemoveLines(:,:)
      REAL(KIND=dp) :: OldArea(:,:)

      INTEGER :: PEs, MyPe, nTot, nCross, c, k, i, j, g, gA, gB, lp, m, nDel, nBay, nKept, nSkip, nUnknown
      INTEGER :: Drop, Keep, nP(2), gS(2), nFold, pass, nPass, nAgain, nFirst, nCut, nExt, nFlip, g0, nCancel, nMerge, nMergeT
      LOGICAL, ALLOCATABLE :: Done(:)
      INTEGER, ALLOCATABLE :: Off(:), PartOf(:), IdxOf(:), GNext(:), GPrev(:), CrossA(:), CrossB(:), &
          Key(:), Order(:), Path(:,:)
      REAL(KIND=dp), ALLOCATABLE :: CrossX(:,:), P(:,:), Seg(:,:)
      LOGICAL, ALLOCATABLE :: OnFront(:), Visited(:)
      LOGICAL :: Closed
      REAL(KIND=dp) :: A0, A1, P1, Lo, v(4)
      LOGICAL :: ok(2), IsReal(2), IsBay(2), Stays(2), FillBays, Found, Inside
      REAL(KIND=dp) :: Xp(2), Len(2), Area, Q(2), val, Buf(2)
      LOGICAL, SAVE :: Warned3D = .FALSE.

      PEs = ParEnv % PEs
      MyPe = ParEnv % MyPe + 1

      FillBays = ListGetLogical(CurrentModel % Simulation,'SplitFEM Remove Enclosed Bays',Found)

      ! Global numbering of the segments of all partitions
      ALLOCATE(Off(PEs))
      nTot = 0
      DO k=1,PEs
        Off(k) = nTot
        nTot = nTot + PolylineData(k) % nLines
      END DO
      IF(nTot == 0) RETURN
      ALLOCATE(PartOf(nTot), IdxOf(nTot), GNext(nTot), GPrev(nTot), OnFront(nTot), Path(nTot,2), P(nTot+2,2), Seg(nTot,4))
      DO k=1,PEs
        DO i=1,PolylineData(k) % nLines
          g = Off(k) + i
          PartOf(g) = k
          IdxOf(g) = i
          GNext(g) = 0
          GPrev(g) = 0
          IF(PolylineData(k) % Next(i,1) > 0) GNext(g) = Off(PolylineData(k) % Next(i,2)) + PolylineData(k) % Next(i,1)
          IF(PolylineData(k) % Prev(i,1) > 0) GPrev(g) = Off(PolylineData(k) % Prev(i,2)) + PolylineData(k) % Prev(i,1)
        END DO
      END DO
      OnFront = .TRUE.

      ! A closed line whose orientation reversed in the move has shrunk through itself
      ! (a hole or island narrower than the move): remove it. Orientation is checked
      ! globally (signed area) and locally (signed perimeter: the new segments projected on
      ! the old directions), as a line moved through its own centre keeps its area sign.
      nFlip = 0
      ALLOCATE(Visited(nTot))
      Visited = .FALSE.
      DO g0=1,nTot
        IF(Visited(g0)) CYCLE
        g = g0; m = 0; A0 = 0.0_dp; A1 = 0.0_dp; P1 = 0.0_dp; Closed = .FALSE.
        DO
          Visited(g) = .TRUE.
          m = m + 1
          v = PolylineData(PartOf(g)) % Vals(IdxOf(g),1:4)
          A0 = A0 + OldArea(1,g)
          A1 = A1 + 0.5_dp * (v(1)*v(4) - v(2)*v(3))
          Lo = SQRT(OldArea(2,g)**2 + OldArea(3,g)**2)
          IF(Lo > TINY(Lo)) P1 = P1 + ((v(2)-v(1)) * OldArea(2,g) + (v(4)-v(3)) * OldArea(3,g)) / Lo
          g = GNext(g)
          IF(g <= 0) EXIT
          IF(g == g0) THEN
            Closed = .TRUE.
            EXIT
          END IF
          IF(Visited(g) .OR. m > nTot) EXIT
        END DO
        IF(.NOT. Closed) CYCLE
        IF(A0 * A1 >= 0.0_dp .AND. P1 >= 0.0_dp) CYCLE
        g = g0
        DO
          OnFront(g) = .FALSE.
          RemoveLines(PartOf(g), IdxOf(g)) = .TRUE.
          g = GNext(g)
          IF(g == g0) EXIT
        END DO
        nFlip = nFlip + 1
      END DO
      DEALLOCATE(Visited)

      ! Coincident segments of opposite direction (two sides of the front met exactly, e.g. a
      ! neck that closes in this step) enclose nothing: remove them and join the ends
      CALL RemoveCoincident(nTot, PartOf, IdxOf, GNext, GPrev, OnFront, RemoveLines, nCancel)

      ! Open ends must stay on the domain boundary: cut where the moved front leaves
      ! through it, or extend an end that stops short of it
      nCut = 0; nExt = 0
      IF(Mesh % MeshDim == 2) THEN
        CALL FrontToBoundary(nTot, PartOf, IdxOf, GNext, GPrev, OnFront, RemoveLines, nCut, nExt)
      ELSE IF(.NOT. Warned3D) THEN
        CALL Warn('RemoveFrontLoops','Front ends are not kept on the domain boundary in 3D: '// &
            'boundary edges are not checked')
        Warned3D = .TRUE.
      END IF

      nMergeT = 0
      nDel = 0; nBay = 0; nKept = 0; nSkip = 0; nUnknown = 0; nFold = 0; nAgain = 0; nFirst = 0; nPass = 0

      ! Rounds: search the whole front for crossings and remove their loops and the folds,
      ! then search again, since removing loops and folds can leave or make crossings.
      DO pass=1,20
      DO g=1,nTot
        Seg(g,:) = PolylineData(PartOf(g)) % Vals(IdxOf(g),1:4)
      END DO
      CALL FrontCrossings(Seg, OnFront, GNext, GPrev, nCross, CrossA, CrossB, CrossX)
      IF(pass == 1) THEN
        nFirst = nCross
      ELSE
        IF(nCross == 0) EXIT
        nAgain = nAgain + nCross
      END IF
      nPass = pass
      ALLOCATE(Key(nCross), Order(nCross), Done(nCross))
      Done = .FALSE.

      ! Crossings between two different lines (e.g. a hole or an island reaching the front)
      CALL MergeCrossingLines(nTot, PartOf, IdxOf, GNext, GPrev, OnFront, RemoveLines, nCross, &
          CrossA, CrossB, CrossX, Done, nMerge)
      nMergeT = nMergeT + nMerge

      ! Innermost first: order by the number of segments between the two
      DO c=1,nCross
        CALL FrontWalk(GNext, CrossA(c), CrossB(c), Path(:,1), nP(1), ok(1))
        CALL FrontWalk(GNext, CrossB(c), CrossA(c), Path(:,2), nP(2), ok(2))
        Key(c) = nTot + 1
        IF(ok(1)) Key(c) = nP(1)
        IF(ok(2)) Key(c) = MIN(Key(c), nP(2))
        Order(c) = c
      END DO
      CALL SortI(nCross, Key, Order)

      DO k=1,nCross
        c = Order(k)
        IF(Done(c)) CYCLE
        gA = CrossA(c); gB = CrossB(c); Xp = CrossX(c,:)
        IF(.NOT. (OnFront(gA) .AND. OnFront(gB))) THEN
          nSkip = nSkip + 1
          CYCLE
        END IF
        gS = (/ gA, gB /)
        CALL FrontWalk(GNext, gA, gB, Path(:,1), nP(1), ok(1))
        CALL FrontWalk(GNext, gB, gA, Path(:,2), nP(2), ok(2))
        IF(.NOT. ANY(ok)) THEN
          nSkip = nSkip + 1
          CYCLE
        END IF

        ! Judge each loop: X -> end of the crossing segment -> ends of the path -> X
        IsReal = .FALSE.; IsBay = .FALSE.; Len = HUGE(val)
        DO lp=1,2
          IF(.NOT. ok(lp)) CYCLE
          m = nP(lp) + 2
          P(1,:) = Xp
          P(2,1) = PolylineData(PartOf(gS(lp))) % Vals(IdxOf(gS(lp)),2)
          P(2,2) = PolylineData(PartOf(gS(lp))) % Vals(IdxOf(gS(lp)),4)
          DO j=1,nP(lp)
            g = Path(j,lp)
            P(j+2,1) = PolylineData(PartOf(g)) % Vals(IdxOf(g),2)
            P(j+2,2) = PolylineData(PartOf(g)) % Vals(IdxOf(g),4)
          END DO
          CALL FrontLoopShape(P(1:m,:), m, Area, Q, Inside, Len(lp))
          IF(Area == 0.0_dp) CYCLE

          ! Old levelset inside the loop; the point may be on another partition
          Buf = 0.0_dp
          IF(Inside) THEN
            IF(GetPointLevelset((/Q(1),Q(2),0.0_dp/), val)) Buf = (/ val, 1.0_dp /)
          END IF
          IF(PEs > 1) CALL MPI_ALLREDUCE(MPI_IN_PLACE, Buf, 2, MPI_DOUBLE_PRECISION, MPI_SUM, &
              Solver % Matrix % Comm, i)
          IF(Buf(2) < 0.5_dp) THEN
            nUnknown = nUnknown + 1
            CYCLE
          END IF
          IsReal(lp) = ( (Area < 0.0_dp) .EQV. (Buf(1)/Buf(2) < 0.0_dp) )
          IsBay(lp) = IsReal(lp) .AND. Area > 0.0_dp
        END DO
        IF(ANY(IsBay) .AND. .NOT. Found) CALL Fatal('RemoveFrontLoops', &
            'An enclosed bay has formed: set "SplitFEM Remove Enclosed Bays" in Simulation to True '// &
            '(fill it with ice) or False (keep it as a closed water line)')
        Stays = IsReal .AND. .NOT. (IsBay .AND. FillBays)

        ! Decide which loop goes and whether the other one stays as a closed line
        Drop = 0; Keep = 0
        IF(ok(1) .AND. ok(2)) THEN
          IF(Stays(1) .AND. Stays(2)) THEN
            Keep = 1
          ELSE IF(Stays(2)) THEN
            Drop = 1
          ELSE IF(Stays(1)) THEN
            Drop = 2
          ELSE IF(Len(1) <= Len(2)) THEN
            Drop = 1
          ELSE
            Drop = 2
          END IF
        ELSE
          lp = 1
          IF(ok(2)) lp = 2
          IF(Stays(lp) .AND. nP(lp) > 2) THEN
            Keep = lp
          ELSE
            Drop = lp
          END IF
        END IF

        IF(Drop > 0) THEN
          DO j=1,nP(Drop)
            g = Path(j,Drop)
            OnFront(g) = .FALSE.
            RemoveLines(PartOf(g), IdxOf(g)) = .TRUE.
          END DO
          nDel = nDel + 1
          IF(IsBay(Drop)) THEN
            nBay = nBay + 1
            m = nP(Drop) + 2
            P(1,:) = Xp
            P(2,1) = PolylineData(PartOf(gS(Drop))) % Vals(IdxOf(gS(Drop)),2)
            P(2,2) = PolylineData(PartOf(gS(Drop))) % Vals(IdxOf(gS(Drop)),4)
            DO j=1,nP(Drop)
              g = Path(j,Drop)
              P(j+2,1) = PolylineData(PartOf(g)) % Vals(IdxOf(g),2)
              P(j+2,2) = PolylineData(PartOf(g)) % Vals(IdxOf(g),4)
              BaySeg(PartOf(g), IdxOf(g)) = .TRUE.
            END DO
            CALL AddFilledBay(P(1:m,:), m)
          END IF
          lp = Drop
        ELSE
          ! The kept loop becomes a closed line of its own, closed at X
          g = Path(1,Keep)
          CALL SetFrontPoint(PartOf(g), IdxOf(g), 1, Xp)
          j = Path(nP(Keep),Keep)
          CALL SetFrontPoint(PartOf(j), IdxOf(j), 2, Xp)
          GNext(j) = g
          GPrev(g) = j
          nKept = nKept + 1
          lp = Keep
        END IF

        ! The crossing segment the loop started from now ends at X and goes on to the other one
        g = gS(lp); j = gS(3-lp)
        CALL SetFrontPoint(PartOf(g), IdxOf(g), 2, Xp)
        CALL SetFrontPoint(PartOf(j), IdxOf(j), 1, Xp)
        GNext(g) = j
        GPrev(j) = g
      END DO

      ! Folds: where the line turns back on itself (consecutive segments reversing) it
      ! folds without a proper crossing, which loop detection misses. Remove the shorter
      ! of the two segments and join the ends; repeat until no fold is left.
      DO lp=1,1000
        m = 0
        DO g=1,nTot
          IF(.NOT. OnFront(g)) CYCLE
          j = GNext(g)
          IF(j <= 0 .OR. j == g) CYCLE
          IF(.NOT. OnFront(j)) CYCLE
          IF(FrontTurn(PartOf(g),IdxOf(g),PartOf(j),IdxOf(j)) > FrontFoldCos) CYCLE
          IF(FrontSegLen(PartOf(g),IdxOf(g)) <= FrontSegLen(PartOf(j),IdxOf(j))) THEN
            ! drop g: its predecessor now ends where j starts
            i = GPrev(g)
            OnFront(g) = .FALSE.
            RemoveLines(PartOf(g), IdxOf(g)) = .TRUE.
            IF(i > 0 .AND. i /= j) THEN
              Xp(1) = PolylineData(PartOf(j)) % Vals(IdxOf(j),1)
              Xp(2) = PolylineData(PartOf(j)) % Vals(IdxOf(j),3)
              CALL SetFrontPoint(PartOf(i), IdxOf(i), 2, Xp)
              GNext(i) = j
              GPrev(j) = i
            ELSE
              GPrev(j) = 0
            END IF
          ELSE
            ! drop j: g now ends where j ended
            i = GNext(j)
            OnFront(j) = .FALSE.
            RemoveLines(PartOf(j), IdxOf(j)) = .TRUE.
            Xp(1) = PolylineData(PartOf(j)) % Vals(IdxOf(j),2)
            Xp(2) = PolylineData(PartOf(j)) % Vals(IdxOf(j),4)
            CALL SetFrontPoint(PartOf(g), IdxOf(g), 2, Xp)
            IF(i > 0 .AND. i /= g) THEN
              GNext(g) = i
              GPrev(i) = g
            ELSE
              GNext(g) = 0
            END IF
          END IF
          m = m + 1
        END DO
        nFold = nFold + m
        IF(m == 0) EXIT
      END DO

      DEALLOCATE(CrossA, CrossB, CrossX, Key, Order, Done)
      END DO

      ! Write the new links back
      DO g=1,nTot
        IF(.NOT. OnFront(g)) CYCLE
        i = IdxOf(g); k = PartOf(g)
        IF(GNext(g) > 0) THEN
          PolylineData(k) % Next(i,1) = IdxOf(GNext(g))
          PolylineData(k) % Next(i,2) = PartOf(GNext(g))
        ELSE IF(PolylineData(k) % Next(i,1) > 0) THEN
          PolylineData(k) % Next(i,1) = 0
        END IF
        IF(GPrev(g) > 0) THEN
          PolylineData(k) % Prev(i,1) = IdxOf(GPrev(g))
          PolylineData(k) % Prev(i,2) = PartOf(GPrev(g))
        ELSE IF(PolylineData(k) % Prev(i,1) > 0) THEN
          PolylineData(k) % Prev(i,1) = 0
        END IF
      END DO

      WRITE(Message,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') 'Front crossings: ',nFirst,', loops deleted: ',nDel, &
          ' (enclosed bays ',nBay,'), loops kept: ',nKept,', skipped: ',nSkip,', inside unknown: ',nUnknown, &
          ', folds removed: ',nFold,', reversed closed lines removed: ',nFlip
      CALL Info('RemoveFrontLoops','Coincident opposite segments removed: '//I2S(nCancel),Level=8)
      CALL Info('RemoveFrontLoops','Crossing lines merged (crossing pairs): '//I2S(nMergeT),Level=8)
      CALL Info('RemoveFrontLoops',Message,Level=8)
      WRITE(Message,'(A,I0,A,I0,A,I0,A,I0)') 'Rounds: ',nPass,', crossings found again after removal: ',nAgain, &
          ', ends cut at the boundary: ',nCut,', ends extended to it: ',nExt
      CALL Info('RemoveFrontLoops',Message,Level=8)

    END SUBROUTINE RemoveFrontLoops


    !> Cosine of the angle between the directions of segment i1 of partition k1 and i2 of k2.
    FUNCTION FrontTurn(k1, i1, k2, i2) RESULT(c)
      INTEGER :: k1, i1, k2, i2
      REAL(KIND=dp) :: c, a(2), b(2)
      a(1) = PolylineData(k1) % Vals(i1,2) - PolylineData(k1) % Vals(i1,1)
      a(2) = PolylineData(k1) % Vals(i1,4) - PolylineData(k1) % Vals(i1,3)
      b(1) = PolylineData(k2) % Vals(i2,2) - PolylineData(k2) % Vals(i2,1)
      b(2) = PolylineData(k2) % Vals(i2,4) - PolylineData(k2) % Vals(i2,3)
      c = SQRT(SUM(a**2)*SUM(b**2))
      IF(c < TINY(c)) THEN
        c = 1.0_dp
      ELSE
        c = SUM(a*b) / c
      END IF
    END FUNCTION FrontTurn


    !> Length of segment i of partition k.
    FUNCTION FrontSegLen(k, i) RESULT(l)
      INTEGER :: k, i
      REAL(KIND=dp) :: l
      l = SQRT((PolylineData(k) % Vals(i,2)-PolylineData(k) % Vals(i,1))**2 + &
          (PolylineData(k) % Vals(i,4)-PolylineData(k) % Vals(i,3))**2)
    END FUNCTION FrontSegLen


    !> Move the start (e=1) or end (e=2) of segment i of partition k to p.
    SUBROUTINE SetFrontPoint(k, i, e, p)
      INTEGER :: k, i, e
      REAL(KIND=dp) :: p(2)
      PolylineData(k) % Vals(i,e) = p(1)
      PolylineData(k) % Vals(i,e+2) = p(2)
    END SUBROUTINE SetFrontPoint

    !------------------------------------------------------------------------------
    !> Are all open ends of polyline segment (k,i) on the domain boundary? A shared-node
    !> link (-1) is not an open end and makes the answer false.
    !------------------------------------------------------------------------------
    FUNCTION OpenEndsOnBoundary(k, i) RESULT(OnB)
      INTEGER :: k, i
      LOGICAL :: OnB
      INTEGER :: e, b
      REAL(KIND=dp) :: p(2), q0(2), w(2), u, tol

      OnB = .FALSE.
      IF(k <= 0 .OR. i <= 0 .OR. Mesh % MeshDim /= 2) RETURN
      IF(PolylineData(k) % Prev(i,1) < 0 .OR. PolylineData(k) % Next(i,1) < 0) RETURN
      IF(.NOT. ALLOCATED(BndEdges)) CALL GetBoundaryEdges()
      DO e=1,2

        IF(e == 1) THEN
          IF(PolylineData(k) % Prev(i,1) > 0) CYCLE
          p = (/ PolylineData(k) % Vals(i,1), PolylineData(k) % Vals(i,3) /)
        ELSE
          IF(PolylineData(k) % Next(i,1) > 0) CYCLE
          p = (/ PolylineData(k) % Vals(i,2), PolylineData(k) % Vals(i,4) /)
        END IF

        tol = 10.0_dp * FrontTol * MAX(1.0_dp, ABS(p(1)), ABS(p(2)))
        OnB = .FALSE.
        DO b=1,SIZE(BndEdges,1)
          q0 = BndEdges(b,1:2); w = BndEdges(b,3:4) - q0
          IF(SUM(w**2) < TINY(u)) CYCLE
          u = MIN(1.0_dp, MAX(0.0_dp, SUM((p-q0)*w) / SUM(w**2)))
          IF(SQRT(SUM((p-q0-u*w)**2)) <= tol) THEN
            OnB = .TRUE.
            EXIT
          END IF
        END DO

        IF(.NOT. OnB) RETURN
      END DO
    END FUNCTION OpenEndsOnBoundary

    !------------------------------------------------------------------------------
    !> Domain boundary edges (2D boundary elements, not internal boundaries) of all
    !> partitions, gathered to every partition once: every partition holds the
    !> whole front and needs the boundary near its ends.
    !------------------------------------------------------------------------------
    SUBROUTINE GetBoundaryEdges()
      INTEGER :: t, n, nLoc, k, ierr
      INTEGER, ALLOCATABLE :: Cnt(:), Disp(:)
      REAL(KIND=dp), ALLOCATABLE :: Loc(:), All(:)
      TYPE(Element_t), POINTER :: Ele

      ALLOCATE(Loc(4*MAX(1,Mesh % NumberOfBoundaryElements)))
      nLoc = 0
      DO t = Mesh % NumberOfBulkElements + 1, Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements
        Ele => Mesh % Elements(t)
        IF(Ele % TYPE % ElementCode / 100 /= 2) CYCLE
        IF(ASSOCIATED(Ele % BoundaryInfo)) THEN
          IF(ASSOCIATED(Ele % BoundaryInfo % Left) .AND. ASSOCIATED(Ele % BoundaryInfo % Right)) CYCLE
        END IF
        Loc(4*nLoc+1) = Mesh % Nodes % x(Ele % NodeIndexes(1))
        Loc(4*nLoc+2) = Mesh % Nodes % y(Ele % NodeIndexes(1))
        Loc(4*nLoc+3) = Mesh % Nodes % x(Ele % NodeIndexes(2))
        Loc(4*nLoc+4) = Mesh % Nodes % y(Ele % NodeIndexes(2))
        nLoc = nLoc + 1
      END DO

      IF(ParEnv % PEs > 1) THEN
        ALLOCATE(Cnt(ParEnv % PEs), Disp(ParEnv % PEs))
        CALL MPI_ALLGATHER(4*nLoc, 1, MPI_INTEGER, Cnt, 1, MPI_INTEGER, Solver % Matrix % Comm, ierr)
        Disp(1) = 0
        DO k=2,ParEnv % PEs
          Disp(k) = Disp(k-1) + Cnt(k-1)
        END DO
        ALLOCATE(All(MAX(1,SUM(Cnt))))
        CALL MPI_ALLGATHERV(Loc, 4*nLoc, MPI_DOUBLE_PRECISION, All, Cnt, Disp, MPI_DOUBLE_PRECISION, &
            Solver % Matrix % Comm, ierr)
        n = SUM(Cnt) / 4
      ELSE
        ALLOCATE(All(4*MAX(1,nLoc)))
        All(1:4*nLoc) = Loc(1:4*nLoc)
        n = nLoc
      END IF

      ALLOCATE(BndEdges(n,4))
      DO k=1,n
        BndEdges(k,:) = All(4*k-3:4*k)
      END DO
      CALL Info('FrontToBoundary','Domain boundary edges: '//I2S(n),Level=8)
    END SUBROUTINE GetBoundaryEdges

    !------------------------------------------------------------------------------
    !> Merge an open line A (front) crossing a closed line B (hole or island): for each
    !> pair of crossings X1, X2 along A, follow A to X1, B to X2, then A. The overlap
    !> between the crossings is removed.
    !------------------------------------------------------------------------------
    SUBROUTINE MergeCrossingLines(nTot, PartOf, IdxOf, GNext, GPrev, OnFront, RemoveLines, nCross, &
        CrossA, CrossB, CrossX, Done, nMerge)
      INTEGER :: nTot, PartOf(:), IdxOf(:), GNext(:), GPrev(:), nCross, CrossA(:), CrossB(:), nMerge
      LOGICAL :: OnFront(:), RemoveLines(:,:), Done(:)
      REAL(KIND=dp) :: CrossX(:,:)
      INTEGER, ALLOCATABLE :: LineOf(:), PosOnLine(:), LineStart(:), LineEnd(:), Order(:), CrossId(:), SegA(:), SegB(:)
      REAL(KIND=dp), ALLOCATABLE :: PosA(:)
      LOGICAL, ALLOCATABLE :: LineClosed(:)
      INTEGER :: g, j, m, nFrontLines, c, k, n, LineA, LineB, a1, a2, b1, b2
      REAL(KIND=dp) :: v(4), L
      LOGICAL :: ok

      nMerge = 0
      IF(nCross < 2) RETURN
      ALLOCATE(LineOf(nTot), PosOnLine(nTot), LineStart(nTot), LineEnd(nTot), LineClosed(nTot), &
          Order(nCross), CrossId(nCross), SegA(nCross), SegB(nCross), PosA(nCross))

      ! 1. Label the lines: line number and position along it of every segment
      LineOf = 0; PosOnLine = 0; nFrontLines = 0
      DO g=1,nTot
        IF(.NOT. OnFront(g) .OR. LineOf(g) > 0) CYCLE
        nFrontLines = nFrontLines + 1
        ! back to the start of an open line (a closed one is entered anywhere)
        j = g; m = 0
        DO WHILE(GPrev(j) > 0 .AND. m < nTot)
          IF(GPrev(j) == g .OR. .NOT. OnFront(GPrev(j))) EXIT
          j = GPrev(j); m = m + 1
        END DO
        LineStart(nFrontLines) = j; m = 0
        DO WHILE(j > 0 .AND. m < nTot)
          IF(.NOT. OnFront(j) .OR. LineOf(j) > 0) EXIT
          m = m + 1
          LineOf(j) = nFrontLines; PosOnLine(j) = m; LineEnd(nFrontLines) = j
          j = GNext(j)
        END DO
        LineClosed(nFrontLines) = (GNext(LineEnd(nFrontLines)) == LineStart(nFrontLines))
      END DO

      DO c=1,nCross
        IF(Done(c)) CYCLE
        IF(.NOT. (OnFront(CrossA(c)) .AND. OnFront(CrossB(c)))) CYCLE
        LineA = LineOf(CrossA(c)); LineB = LineOf(CrossB(c))
        IF(LineA == LineB .OR. LineA == 0 .OR. LineB == 0) CYCLE
        IF(LineClosed(LineA) .EQV. LineClosed(LineB)) CYCLE
        IF(LineClosed(LineA)) THEN
          k = LineA; LineA = LineB; LineB = k
        END IF

        ! 2. All crossings between A and B: their segment on A and on B, and position along A
        n = 0
        DO k=1,nCross
          IF(Done(k)) CYCLE
          IF(LineOf(CrossA(k)) == LineA .AND. LineOf(CrossB(k)) == LineB) THEN
            n = n + 1; SegA(n) = CrossA(k); SegB(n) = CrossB(k)
          ELSE IF(LineOf(CrossA(k)) == LineB .AND. LineOf(CrossB(k)) == LineA) THEN
            n = n + 1; SegA(n) = CrossB(k); SegB(n) = CrossA(k)
          ELSE
            CYCLE
          END IF
          CrossId(n) = k; Order(n) = n
          v = PolylineData(PartOf(SegA(n))) % Vals(IdxOf(SegA(n)),1:4)
          L = MAX(SQRT((v(2)-v(1))**2 + (v(4)-v(3))**2), TINY(L))
          PosA(n) = PosOnLine(SegA(n)) + SQRT((CrossX(k,1)-v(1))**2 + (CrossX(k,2)-v(3))**2) / L
        END DO
        IF(MOD(n,2) /= 0) CYCLE
        CALL SortD(n, PosA(1:n), Order(1:n))

        ! a pair with both crossings on one segment would need a new segment: leave A and B
        ok = .TRUE.
        DO k=1,n-1,2
          IF(SegA(Order(k)) == SegA(Order(k+1)) .OR. SegB(Order(k)) == SegB(Order(k+1))) ok = .FALSE.
        END DO
        IF(.NOT. ok) CYCLE

        ! 3. Merge each pair: A to X1, B from X1 to X2, A from X2
        DO k=1,n-1,2
          a1 = SegA(Order(k)); b1 = SegB(Order(k))
          a2 = SegA(Order(k+1)); b2 = SegB(Order(k+1))
          CALL RemoveRun(GNext(a1), a2, nTot, PartOf, IdxOf, GNext, OnFront, RemoveLines)
          CALL RemoveRun(GNext(b2), b1, nTot, PartOf, IdxOf, GNext, OnFront, RemoveLines)
          CALL SetFrontPoint(PartOf(a1), IdxOf(a1), 2, CrossX(CrossId(Order(k)),:))
          CALL SetFrontPoint(PartOf(b1), IdxOf(b1), 1, CrossX(CrossId(Order(k)),:))
          GNext(a1) = b1; GPrev(b1) = a1
          CALL SetFrontPoint(PartOf(b2), IdxOf(b2), 2, CrossX(CrossId(Order(k+1)),:))
          CALL SetFrontPoint(PartOf(a2), IdxOf(a2), 1, CrossX(CrossId(Order(k+1)),:))
          GNext(b2) = a2; GPrev(a2) = b2
          Done(CrossId(Order(k))) = .TRUE.; Done(CrossId(Order(k+1))) = .TRUE.
          nMerge = nMerge + 1
        END DO

        ! the line labels of A and B are now stale: their other crossings wait for the next round
        DO k=1,nCross
          IF(ANY(LineOf((/CrossA(k), CrossB(k)/)) == LineA) .OR. &
              ANY(LineOf((/CrossA(k), CrossB(k)/)) == LineB)) Done(k) = .TRUE.
        END DO
      END DO

    END SUBROUTINE MergeCrossingLines

    !> Remove the front segments from j0 along the line up to (not including) jStop
    SUBROUTINE RemoveRun(j0, jStop, nTot, PartOf, IdxOf, GNext, OnFront, RemoveLines)
      INTEGER :: j0, jStop, nTot, PartOf(:), IdxOf(:), GNext(:)
      LOGICAL :: OnFront(:), RemoveLines(:,:)
      INTEGER :: j, cnt
      j = j0; cnt = 0
      DO WHILE(j > 0 .AND. j /= jStop .AND. cnt < nTot)
        OnFront(j) = .FALSE.
        RemoveLines(PartOf(j), IdxOf(j)) = .TRUE.
        j = GNext(j); cnt = cnt + 1
      END DO
    END SUBROUTINE RemoveRun

    !------------------------------------------------------------------------------
    !> Remove front segments that lie on another segment of opposite direction (a zero-width
    !> part of the front) and rejoin neighbouring segments
    !------------------------------------------------------------------------------
    SUBROUTINE RemoveCoincident(nTot, PartOf, IdxOf, GNext, GPrev, OnFront, RemoveLines, nCancel)
      INTEGER :: nTot, PartOf(:), IdxOf(:), GNext(:), GPrev(:), nCancel
      LOGICAL :: OnFront(:), RemoveLines(:,:)
      INTEGER :: a, b, g, w, wb
      REAL(KIND=dp) :: pa(4), pb(4), ua(2), ub(2), La, Lb, tol, m(2), t, d0, d1, best, pe(2), Lg
      LOGICAL, ALLOCATABLE :: Gone(:), Used(:)
      LOGICAL :: InEnd, OutStart

      nCancel = 0
      ALLOCATE(Gone(nTot), Used(nTot))
      Gone = .FALSE.; Used = .FALSE.
      DO a=1,nTot
        IF(.NOT. OnFront(a)) CYCLE
        CALL CCSeg(a, PartOf, IdxOf, pa, ua, La)
        IF(La < TINY(La)) CYCLE
        m = 0.5_dp * (/ pa(1)+pa(2), pa(3)+pa(4) /)

        DO b=1,nTot
          IF(b == a .OR. .NOT. OnFront(b)) CYCLE
          CALL CCSeg(b, PartOf, IdxOf, pb, ub, Lb)
          IF(Lb < TINY(Lb)) CYCLE

          ! numerical coincidence: a small fraction of the segment length
          tol = 1.0e-3_dp * MIN(La, Lb) + FrontTol * MAX(1.0_dp, MAXVAL(ABS(pa)))
          IF(MIN(pa(1),pa(2)) > MAX(pb(1),pb(2)) + tol .OR. MAX(pa(1),pa(2)) < MIN(pb(1),pb(2)) - tol) CYCLE
          IF(MIN(pa(3),pa(4)) > MAX(pb(3),pb(4)) + tol .OR. MAX(pa(3),pa(4)) < MIN(pb(3),pb(4)) - tol) CYCLE
          IF(SUM(ua*ub) > -1.0_dp + 1.0e-6_dp) CYCLE

          ! both ends of a on the line of b, and the midpoint of a inside b
          d0 = ABS((pa(1)-pb(1))*ub(2) - (pa(3)-pb(3))*ub(1))
          d1 = ABS((pa(2)-pb(1))*ub(2) - (pa(4)-pb(3))*ub(1))
          IF(MAX(d0,d1) > tol) CYCLE
          t = (m(1)-pb(1))*ub(1) + (m(2)-pb(3))*ub(2)
          IF(t < -tol .OR. t > Lb + tol) CYCLE

          Gone(a) = .TRUE.
          EXIT
        END DO
      END DO
      IF(.NOT. ANY(Gone)) RETURN

      ! Join: a kept segment ending at a removed stretch (link to a removed segment, or an
      ! open end at one, e.g. a link broken at a node shared by more segments) to the nearest
      ! kept segment starting at one
      DO g=1,nTot
        IF(.NOT. OnFront(g) .OR. Gone(g)) CYCLE
        InEnd = .FALSE.

        IF(GNext(g) > 0) THEN
          InEnd = Gone(GNext(g))
        ELSE IF(GNext(g) == 0) THEN
          pe = (/ PolylineData(PartOf(g)) % Vals(IdxOf(g),2), PolylineData(PartOf(g)) % Vals(IdxOf(g),4) /)
          InEnd = CCNear(pe, Gone, nTot, PartOf, IdxOf, Lg)
        END IF

        IF(.NOT. InEnd) CYCLE
        pe = (/ PolylineData(PartOf(g)) % Vals(IdxOf(g),2), PolylineData(PartOf(g)) % Vals(IdxOf(g),4) /)
        IF(.NOT. CCNear(pe, Gone, nTot, PartOf, IdxOf, Lg)) Lg = 0.0_dp

        best = HUGE(best); wb = 0
        DO w=1,nTot
          IF(.NOT. OnFront(w) .OR. Gone(w) .OR. Used(w) .OR. w == g) CYCLE
          OutStart = .FALSE.
          pb(1:2) = (/ PolylineData(PartOf(w)) % Vals(IdxOf(w),1), PolylineData(PartOf(w)) % Vals(IdxOf(w),3) /)
          IF(GPrev(w) > 0) THEN
            OutStart = Gone(GPrev(w))
          ELSE IF(GPrev(w) == 0) THEN
            OutStart = CCNear(pb(1:2), Gone, nTot, PartOf, IdxOf, d1)
          END IF
          IF(.NOT. OutStart) CYCLE
          d0 = SQRT(SUM((pb(1:2)-pe)**2))
          IF(d0 < best) THEN
            best = d0; wb = w
          END IF
        END DO

        IF(wb == 0) CYCLE
        IF(best > 2.0_dp * MAX(Lg, 1.0e-3_dp) + FrontTol * MAX(1.0_dp, MAXVAL(ABS(pe)))) CYCLE

        CALL SetFrontPoint(PartOf(wb), IdxOf(wb), 1, pe)
        GNext(g) = wb; GPrev(wb) = g; Used(wb) = .TRUE.
      END DO

      DO g=1,nTot
        IF(.NOT. Gone(g)) CYCLE
        OnFront(g) = .FALSE.
        RemoveLines(PartOf(g), IdxOf(g)) = .TRUE.
        nCancel = nCancel + 1
      END DO

      ! kept segments still pointing at removed ones become open ends
      DO g=1,nTot
        IF(.NOT. OnFront(g)) CYCLE
        IF(GNext(g) > 0) THEN
          IF(Gone(GNext(g))) GNext(g) = 0
        END IF
        IF(GPrev(g) > 0) THEN
          IF(Gone(GPrev(g))) GPrev(g) = 0
        END IF
      END DO

    END SUBROUTINE RemoveCoincident

    SUBROUTINE CCSeg(k, PartOf, IdxOf, p, u, L)
      INTEGER :: k, PartOf(:), IdxOf(:)
      REAL(KIND=dp) :: p(4), u(2), L

      p = PolylineData(PartOf(k)) % Vals(IdxOf(k),1:4)
      u = (/ p(2)-p(1), p(4)-p(3) /); L = SQRT(SUM(u**2))
      IF(L > TINY(L)) u = u / L
    END SUBROUTINE CCSeg

    !> Is q at an end point of a removed segment (Gone)? Lr: the longest such segment
    FUNCTION CCNear(q, Gone, nTot, PartOf, IdxOf, Lr) RESULT(Near)
      REAL(KIND=dp) :: q(2), Lr
      LOGICAL :: Gone(:)
      INTEGER :: nTot, PartOf(:), IdxOf(:)
      LOGICAL :: Near
      INTEGER :: k
      REAL(KIND=dp) :: p(4), u(2), L, tolE

      Near = .FALSE.; Lr = 0.0_dp
      DO k=1,nTot
        IF(.NOT. Gone(k)) CYCLE
        CALL CCSeg(k, PartOf, IdxOf, p, u, L)
        tolE = 1.0e-3_dp * L + FrontTol * MAX(1.0_dp, MAXVAL(ABS(q)))
        IF(SQRT((p(1)-q(1))**2 + (p(3)-q(2))**2) <= tolE .OR. SQRT((p(2)-q(1))**2 + (p(4)-q(2))**2) <= tolE) THEN
          Near = .TRUE.; Lr = MAX(Lr, L)
        END IF
      END DO
    END FUNCTION CCNear

    !------------------------------------------------------------------------------
    !> Keep the open ends of the moved front on the domain boundary. Near each end
    !> (within about this step's move) the front is cut where it last crosses the
    !> boundary and the part beyond is removed; an end short of the boundary is
    !> extended along its last segment. Lines split by the boundary away from their
    !> ends are not handled.
    !------------------------------------------------------------------------------
    SUBROUTINE FrontToBoundary(nTot, PartOf, IdxOf, GNext, GPrev, OnFront, RemoveLines, nCut, nExt)
      INTEGER :: nTot, PartOf(:), IdxOf(:), GNext(:), GPrev(:), nCut, nExt
      LOGICAL :: OnFront(:), RemoveLines(:,:)
      INTEGER :: g, e, k, j, b, nW, kc, nB, Walk(20)
      REAL(KIND=dp) :: pe(2), pin(2), q0(2), q1(2), r(2), w(2), den, s, u, sc, Xc(2), dir(2), &
          lam, best, Lmean, tol, dmin

      IF(.NOT. ALLOCATED(BndEdges)) CALL GetBoundaryEdges()
      nB = SIZE(BndEdges,1)
      IF(nB == 0) RETURN

      DO g=1,nTot
        IF(.NOT. OnFront(g)) CYCLE
        DO e=1,2
          ! e = 1: g starts an open line, walk along GNext; e = 2: g ends one, walk along GPrev
          IF(e == 1 .AND. GPrev(g) /= 0) CYCLE
          IF(e == 2 .AND. GNext(g) /= 0) CYCLE
          IF(.NOT. OnFront(g)) CYCLE

          nW = 0; j = g
          DO WHILE(j > 0 .AND. nW < SIZE(Walk))
            IF(.NOT. OnFront(j)) EXIT
            nW = nW + 1; Walk(nW) = j
            IF(e == 1) THEN
              j = GNext(j)
            ELSE
              j = GPrev(j)
            END IF
            IF(j == g) EXIT
          END DO

          ! Only ends near the boundary: a link broken inside the front (e.g. at a node
          ! shared by more than two segments) also looks like an open end
          Lmean = 0.0_dp
          DO k=1,nW
            CALL EndSidePoints(PartOf(Walk(k)), IdxOf(Walk(k)), e, pe, pin)
            Lmean = Lmean + SQRT(SUM((pin-pe)**2))
          END DO
          Lmean = Lmean / MAX(1,nW)
          CALL EndSidePoints(PartOf(g), IdxOf(g), e, pe, pin)
          dmin = HUGE(dmin)
          DO b=1,nB
            q0 = BndEdges(b,1:2); w = BndEdges(b,3:4) - q0
            u = MIN(1.0_dp, MAX(0.0_dp, SUM((pe-q0)*w) / MAX(SUM(w**2), TINY(u))))
            dmin = MIN(dmin, SQRT(SUM((pe - q0 - u*w)**2)))
          END DO
          IF(dmin > 2.0_dp * FrontMove + 3.0_dp * Lmean) CYCLE

          ! Crossings with the boundary, walking inwards over about the size of the move;
          ! keep the one farthest from the end
          kc = 0; sc = 0.0_dp; lam = 0.0_dp
          DO k=1,nW
            CALL EndSidePoints(PartOf(Walk(k)), IdxOf(Walk(k)), e, pe, pin)
            r = pin - pe
            IF(lam > 4.0_dp * FrontMove + 3.0_dp * Lmean) EXIT
            lam = lam + SQRT(SUM(r**2))
            tol = FrontTol * MAX(1.0_dp, ABS(pe(1)), ABS(pe(2)))
            DO b=1,nB
              q0 = BndEdges(b,1:2); q1 = BndEdges(b,3:4); w = q1 - q0
              den = r(1)*w(2) - r(2)*w(1)
              IF(ABS(den) < TINY(den)) CYCLE
              s = ((q0(1)-pe(1))*w(2) - (q0(2)-pe(2))*w(1)) / den
              u = ((q0(1)-pe(1))*r(2) - (q0(2)-pe(2))*r(1)) / den
              IF(s < -FrontTol .OR. s > 1.0_dp + FrontTol .OR. u < -FrontTol .OR. u > 1.0_dp + FrontTol) CYCLE
              ! the open end itself lying on the boundary is not a crossing
              IF(k == 1 .AND. s * SQRT(SUM(r**2)) < tol) CYCLE
              IF(k > kc .OR. (k == kc .AND. s > sc)) THEN
                kc = k; sc = s; Xc = pe + s * r
              END IF
            END DO
          END DO

          IF(kc > 0) THEN
            ! Remove the part beyond the crossing; a crossing at the inner end of its
            ! segment removes that segment too
            IF(sc >= 1.0_dp - FrontTol .AND. kc < nW) kc = kc + 1
            DO k=1,kc-1
              OnFront(Walk(k)) = .FALSE.
              RemoveLines(PartOf(Walk(k)), IdxOf(Walk(k))) = .TRUE.
            END DO
            j = Walk(kc)
            CALL SetFrontPoint(PartOf(j), IdxOf(j), e, Xc)
            IF(e == 1) THEN
              GPrev(j) = 0
            ELSE
              GNext(j) = 0
            END IF
            nCut = nCut + 1
          ELSE
            ! No crossing: extend an end that is not on the boundary along its last segment
            CALL EndSidePoints(PartOf(g), IdxOf(g), e, pe, pin)
            tol = FrontTol * MAX(1.0_dp, ABS(pe(1)), ABS(pe(2)))
            IF(dmin <= tol) CYCLE
            dir = pe - pin
            IF(SUM(dir**2) < TINY(lam)) CYCLE
            dir = dir / SQRT(SUM(dir**2))
            best = HUGE(best)
            DO b=1,nB
              q0 = BndEdges(b,1:2); w = BndEdges(b,3:4) - q0
              den = dir(1)*w(2) - dir(2)*w(1)
              IF(ABS(den) < TINY(den)) CYCLE
              lam = ((q0(1)-pe(1))*w(2) - (q0(2)-pe(2))*w(1)) / den
              u = ((q0(1)-pe(1))*dir(2) - (q0(2)-pe(2))*dir(1)) / den
              IF(lam <= 0.0_dp .OR. u < -FrontTol .OR. u > 1.0_dp + FrontTol) CYCLE
              best = MIN(best, lam)
            END DO
            IF(best <= 3.0_dp * Lmean) THEN
              Xc = pe + best * dir
              CALL SetFrontPoint(PartOf(g), IdxOf(g), e, Xc)
              nExt = nExt + 1
            END IF
          END IF
        END DO
      END DO

    END SUBROUTINE FrontToBoundary


    !> Point of segment i of partition k at the open-end side e (pe) and at the other side (pin)
    SUBROUTINE EndSidePoints(k, i, e, pe, pin)
      INTEGER :: k, i, e
      REAL(KIND=dp) :: pe(2), pin(2)
      pe(1) = PolylineData(k) % Vals(i,e)
      pe(2) = PolylineData(k) % Vals(i,e+2)
      pin(1) = PolylineData(k) % Vals(i,3-e)
      pin(2) = PolylineData(k) % Vals(i,5-e)
    END SUBROUTINE EndSidePoints


    ! use old ls field to determine which direction to remove
    ! positive a1 is +ve compared to a2 on old ls field
    !-------------------------------------------------------------
    FUNCTION GetPointLevelset(Point, val) RESULT(Found)
      !----------------------------------------
      REAL(KIND=dp) :: Point(3),val
      LOGICAL :: Found
      !----------------------------------------
      REAL(KIND=dp) :: LocalCoords(3),ElementValues(4)
      TYPE(Element_t), POINTER :: HitElement
      INTEGER :: n
      LOGICAL :: FirstTime=.TRUE.

      SAVE :: FirstTime

      Found = PointInMesh(Solver, Point, LocalCoords, HitElement, ExtInitialize=FirstTime)
      IF(.NOT. Found) RETURN

      n = HitElement % TYPE % NumberOfNodes
      ElementValues(1:n) = PhiVar2D % Values(PhiVar2D % Perm(HitElement % NodeIndexes(1:n)))

      val = InterpolateInElement( HitElement, ElementValues(1:n), &
                          LocalCoords(1), LocalCoords(2), LocalCoords(3) )

      FirstTime = .FALSE.

    END FUNCTION GetPointLevelset

    !------------------------------------------------------------------------------
    !> Computes the signed distance to zero levelset. 
    !------------------------------------------------------------------------------
    FUNCTION SignedDistance(node, trusted) RESULT(phip)
      !------------------------------------------------------------------------------
      INTEGER :: node
      REAL(KIND=dp) :: phip
      LOGICAL, INTENT(out) :: trusted
      !-----------------------------------------------------------------------------
      REAL(KIND=dp) :: xp,yp,x0,y0,x1,y1,xm,ym,a,b,c,d,s,dir1,&
          dist2,mindist2,dist,mindist,smin,phim,cosphi,&
          dir_final,dir0
      INTEGER :: i,j,k,sgn,m,imin,kmin,dofs,k2,next,nextp
      TYPE(Variable_t), POINTER :: Var2D
      INTEGER :: nCol, nLines
      REAL(KIND=dp), POINTER :: pValues(:)
      TYPE(ValueList_t), POINTER :: Params
      !------------------------------------------------------------------------------
      mindist2 = HUGE(mindist2)
      mindist = HUGE(mindist)
      sgn = 1
      
      xp = Mesh % Nodes % x(node)
      yp = Mesh % Nodes % y(node)
      
      m = 0
      nCol = 7

      Params => CurrentModel % Simulation

      DO k = 1, ParEnv % PEs
        nLines = PolylineData(k) % nLines
        IF(nLines == 0) CYCLE

        DO i=1,nLines
          x0 = PolylineData(k) % Vals(i,1)
          x1 = PolylineData(k) % Vals(i,2)
          y0 = PolylineData(k) % Vals(i,3)
          y1 = PolylineData(k) % Vals(i,4)

          a = xp - x0
          b = x0 - x1
          d = y0 - y1
          c = yp - y0

          ! Find the closest distance with the line segment.
          s = -(a*b + c*d) / (b**2 + d**2)
          ! Intersection can not be beyond the element segment.
          s = MIN( MAX( s, 0.0d0), 1.0d0 )
          xm = (1-s) * x0 + s * x1
          ym = (1-s) * y0 + s * y1
          dist2 = (xp - xm)**2 + (yp - ym)**2

          IF(nonzero) THEN
            a = xp - xm
            c = yp - ym            
            ! The signed distance should in a nonzero levelset be computed rather
            ! perpendicular from the line segment.
            cosphi = ABS(a*b + c*d)/SQRT((a**2+c**2)*(b**2+d**2))
            IF(cosphi > cosphi0 ) CYCLE

            ! We need true distances since the offset cannot be added otherwise.
            dist2 = SQRT(dist2)

            ! The line segment including the zero levelset might not be exactly zero...
            ! By definition we don't have permutation here!
            phim = (1-s) * PolylineData(k) % Vals(i,5) + s * PolylineData(k) % Vals(i,6)

            ! In order to test when need to be close enough.
            IF(dist2 > ABS(mindist) + ABS(phim) ) CYCLE

            ! Dir is an indicator one which side of the line segment the point lies. 
            ! We have ordered the edges so that "dir1" should be consistent.
            dir1 = (x1 - x0) * (yp - y0) - (y1 - y0) * (xp - x0)

            ! If the control point and found point lie on the same side they are inside. 
            IF(dir1 < 0.0_dp ) THEN
              sgn = -1
            ELSE
              sgn = 1
            END IF

            dist = sgn * dist2 + phim
            ! Ok, close but no honey. 
            IF( ABS(dist) > ABS(mindist) ) CYCLE

            mindist = dist
          ELSE
            ! Here we can compare the squares saving one expensive operation.
            IF(dist2 > mindist2 ) CYCLE

            ! Dir is an indicator one which side of the line segment the point lies. 
            ! We have ordered the edges soe that "dir1" should be consistent.
            dir1 = (x1 - x0) * (yp - y0) - (y1 - y0) * (xp - x0)

            ! If the control point and found point lie on the same side they are inside. 
            IF(dir1 < 0.0_dp ) THEN
              sgn = -1
            ELSE
              sgn = 1
            END IF
          END IF
          
          ! Save these values for interpolation.
          m = m+1
          mindist2 = dist2          
          smin = s
          imin = i
          kmin = k
          dir_final = dir1
        END DO
      END DO
        
      ! Nearest point at a corner: the two segments there may disagree on the side (LS sign).
      ! Then the side follows the turn of the line (ice is on the right): a left turn
      ! has ice on its outside, a right turn water. The other segment at the corner is
      ! found by its coordinates, as links between partitions are not reliable.
      IF(m > 0 .AND. (smin <= 0.0_dp .OR. smin >= 1.0_dp)) THEN
        IF(smin <= 0.0_dp) THEN
          xm = PolylineData(kmin) % Vals(imin,1); ym = PolylineData(kmin) % Vals(imin,3)
        ELSE
          xm = PolylineData(kmin) % Vals(imin,2); ym = PolylineData(kmin) % Vals(imin,4)
        END IF
        a = FrontTol * MAX(1.0_dp, ABS(xm), ABS(ym))
        next = 0
        DO k = 1, ParEnv % PEs
          DO i = 1, PolylineData(k) % nLines
            IF(k == kmin .AND. i == imin) CYCLE
            IF(smin <= 0.0_dp) THEN
              ! the segment ending at the corner
              IF(ABS(PolylineData(k) % Vals(i,2)-xm) < a .AND. ABS(PolylineData(k) % Vals(i,4)-ym) < a) THEN
                next = i; nextp = k
              END IF
            ELSE
              ! the segment starting at the corner
              IF(ABS(PolylineData(k) % Vals(i,1)-xm) < a .AND. ABS(PolylineData(k) % Vals(i,3)-ym) < a) THEN
                next = i; nextp = k
              END IF
            END IF
            IF(next > 0) EXIT
          END DO
          IF(next > 0) EXIT
        END DO
        IF(next > 0) THEN
          x0 = PolylineData(nextp) % Vals(next,1); x1 = PolylineData(nextp) % Vals(next,2)
          y0 = PolylineData(nextp) % Vals(next,3); y1 = PolylineData(nextp) % Vals(next,4)
          dir0 = (x1 - x0) * (yp - y0) - (y1 - y0) * (xp - x0)
          IF(SIGN(1.0_dp, dir0) /= SIGN(1.0_dp, dir_final)) THEN
            a = PolylineData(kmin) % Vals(imin,2) - PolylineData(kmin) % Vals(imin,1)
            c = PolylineData(kmin) % Vals(imin,4) - PolylineData(kmin) % Vals(imin,3)
            ! d > 0: the line turns left at the corner
            d = a * (y1-y0) - c * (x1-x0)
            IF(smin <= 0.0_dp) d = -d
            IF(d > 0.0_dp) THEN
              sgn = -1
            ELSE
              sgn = 1
            END IF
            IF(nonzero) mindist = sgn * ABS(mindist)
          END IF
        END IF
      END IF

      IF(nonzero) THEN
        phip = mindist        
      ELSE
        phip = sgn * SQRT(mindist2)
      END IF

      ! only nodes nearest to a segment at an open end are not trusted.
      trusted = PolylineData(kmin) % Prev(imin,1) > 0 .AND. PolylineData(kmin) % Next(imin,1) > 0
      SDkmin = kmin; SDimin = imin

      ! We can carry the fields with the zero levelset. This is like pure advection.
      ! We should make this less laborious my fetching the pointers first...
      ! Also, do not reinterpolate the nodes that are already ok!
      ! The values are taken from the global polyline data that every partition holds,
      ! so all copies of a shared node get the same value, whichever partition owns the
      ! closest segment.
      IF( nVar > 0 .AND. CutPerm(node) == 0 ) THEN

        DO i = 1,nVar
          IF(i==iAvoid) CYCLE
          str = ListGetString( Params,'isoline variable '//I2S(i), Found )

          Var2D => VariableGet( Mesh % Variables, str, ThisOnly = .TRUE. )
          
          IF(Var2D % TYPE == Variable_on_splitfem) THEN
            j = Var2D % Solver % OrigPerm(node)
            dofs = Var2D % Dofs
            pValues => Var2D % Solver % OrigValues
          ELSE
            Var2D => VariableGet( Mesh % Variables, str, ThisOnly = .TRUE. )
            j = Var2D % Perm(node)
            dofs = Var2D % dofs
            pValues => Var2D % Values
          END IF
          
          IF(j==0) THEN
            nCol = nCol+2*dofs
            PRINT *,'We should maybe not be here?:',TRIM(str)
            STOP
          END IF
          
          ! Interpolate from the closest distance.
          ! This is done similarly as the interpolation of coordinates. 
          DO k2 = 1,dofs          
            pValues(dofs*(j-1)+k2) = &
                (1-smin) * PolylineData(kmin) % Vals(imin,nCol) + &
                smin * PolylineData(kmin) % Vals(imin,nCol+1)             
            nCol = nCol+2
          END DO
        END DO
      END IF

      !PRINT *,'phip:',phip, m      

    END FUNCTION SignedDistance
    !------------------------------------------------------------------------------

    SUBROUTINE LineSegmentsIntersect ( a1, a2, b1, b2, intersect_point, does_intersect, buffer)
      ! Find if two 2D line segments intersect
      ! Line segment 'a' runs from point a1 => a2, same for b

      IMPLICIT NONE

      REAL(KIND=dp) :: a1(2), a2(2), b1(2), b2(2), intersect_point(2)
      LOGICAL :: does_intersect
      REAL(KIND=dp), OPTIONAL :: buffer
      !-----------------------
      REAL(KIND=dp) :: r(2), s(2), rxs, bma(2), t, u, err_buffer

      does_intersect = .FALSE.
      intersect_point = 0.0_dp

      r = a2 - a1
      s = b2 - b1

      rxs = VecCross2D(r,s)

      IF(rxs == 0.0_dp) RETURN

      bma = b1 - a1

      t = VecCross2D(bma,s) / rxs
      u = VecCross2D(bma,r) / rxs

      IF(PRESENT(Buffer)) THEN
        err_buffer = Buffer/rxs
      ELSE
        err_buffer = AEPS
      END IF
      IF(t < 0.0_dp-err_buffer .OR. t > 1.0_dp+err_buffer .OR. &
          u < 0.0_dp-err_buffer .OR. u > 1.0_dp+err_buffer) RETURN

      intersect_point = a1 + (t * r)
      does_intersect = .TRUE.

    END SUBROUTINE LineSegmentsIntersect

    FUNCTION VecCross2D(a, b) RESULT (c)
      REAL(KIND=dp) :: a(2), b(2), c

      c = a(1)*b(2) - a(2)*b(1)

    END FUNCTION VecCross2D

  END SUBROUTINE SplitFEMLevelsetUpdate


  !------------------------------------------------------------------------------
  !> Segments strictly between gFrom and gTo following the Next links;
  !> ok if gTo is reached.
  !------------------------------------------------------------------------------
  SUBROUTINE FrontWalk(GNext, gFrom, gTo, Path, n, ok)
    INTEGER :: GNext(:), gFrom, gTo, Path(:), n
    LOGICAL :: ok
    INTEGER :: h
    n = 0
    ok = .FALSE.
    h = GNext(gFrom)
    DO WHILE(h > 0 .AND. n < SIZE(GNext))
      IF(h == gTo) THEN
        ok = .TRUE.
        RETURN
      END IF
      IF(h == gFrom) RETURN
      n = n + 1
      Path(n) = h
      h = GNext(h)
    END DO
  END SUBROUTINE FrontWalk


  !------------------------------------------------------------------------------
  !> Proper crossings between the live segments Seg(g,:) = (x0,x1,y0,y1), skipping
  !> linked neighbours and segments sharing an end. Sort by x and sweep.
  !------------------------------------------------------------------------------
  SUBROUTINE FrontCrossings(Seg, OnFront, GNext, GPrev, n, CA, CB, CX)
    REAL(KIND=dp) :: Seg(:,:)
    LOGICAL :: OnFront(:)
    INTEGER :: GNext(:), GPrev(:), n
    INTEGER, ALLOCATABLE :: CA(:), CB(:)
    REAL(KIND=dp), ALLOCATABLE :: CX(:,:)
    INTEGER :: nTot, m, a, b, i, j
    INTEGER, ALLOCATABLE :: Ord(:), TA(:), TB(:)
    REAL(KIND=dp), ALLOCATABLE :: Xmin(:), TX(:,:)
    REAL(KIND=dp) :: p(2), r(2), q(2), w(2), den, t, u, tol

    nTot = SIZE(Seg,1)
    m = COUNT(OnFront)
    ALLOCATE(Ord(m), Xmin(m))
    m = 0
    DO i=1,nTot
      IF(.NOT. OnFront(i)) CYCLE
      m = m + 1
      Ord(m) = i
      Xmin(m) = MIN(Seg(i,1), Seg(i,2))
    END DO
    CALL SortD(m, Xmin, Ord)

    n = 0
    ALLOCATE(CA(16), CB(16), CX(16,2))
    DO a=1,m
      i = Ord(a)
      DO b=a+1,m
        j = Ord(b)
        IF(Xmin(b) > MAX(Seg(i,1), Seg(i,2))) EXIT
        IF(MAX(Seg(j,3), Seg(j,4)) < MIN(Seg(i,3), Seg(i,4))) CYCLE
        IF(MIN(Seg(j,3), Seg(j,4)) > MAX(Seg(i,3), Seg(i,4))) CYCLE
        IF(GNext(i) == j .OR. GPrev(i) == j) CYCLE
        tol = FrontTol * MAX(1.0_dp, ABS(Seg(i,1)), ABS(Seg(i,3)))
        IF(ABS(Seg(i,1)-Seg(j,1)) < tol .AND. ABS(Seg(i,3)-Seg(j,3)) < tol) CYCLE
        IF(ABS(Seg(i,1)-Seg(j,2)) < tol .AND. ABS(Seg(i,3)-Seg(j,4)) < tol) CYCLE
        IF(ABS(Seg(i,2)-Seg(j,1)) < tol .AND. ABS(Seg(i,4)-Seg(j,3)) < tol) CYCLE
        IF(ABS(Seg(i,2)-Seg(j,2)) < tol .AND. ABS(Seg(i,4)-Seg(j,4)) < tol) CYCLE
        p = (/ Seg(i,1), Seg(i,3) /); r = (/ Seg(i,2)-Seg(i,1), Seg(i,4)-Seg(i,3) /)
        q = (/ Seg(j,1), Seg(j,3) /); w = (/ Seg(j,2)-Seg(j,1), Seg(j,4)-Seg(j,3) /)
        den = r(1)*w(2) - r(2)*w(1)
        IF(ABS(den) < TINY(den)) CYCLE
        t = ((q(1)-p(1))*w(2) - (q(2)-p(2))*w(1)) / den
        u = ((q(1)-p(1))*r(2) - (q(2)-p(2))*r(1)) / den
        IF(t <= FrontTol .OR. t >= 1.0_dp-FrontTol) CYCLE
        IF(u <= FrontTol .OR. u >= 1.0_dp-FrontTol) CYCLE
        n = n + 1
        IF(n > SIZE(CA)) THEN
          ALLOCATE(TA(2*n), TB(2*n), TX(2*n,2))
          TA(1:n-1) = CA(1:n-1); TB(1:n-1) = CB(1:n-1); TX(1:n-1,:) = CX(1:n-1,:)
          CALL MOVE_ALLOC(TA, CA); CALL MOVE_ALLOC(TB, CB); CALL MOVE_ALLOC(TX, CX)
        END IF
        CA(n) = i; CB(n) = j
        CX(n,:) = p + t*r
      END DO
    END DO
  END SUBROUTINE FrontCrossings


  !------------------------------------------------------------------------------
  !> Signed area, length and a point inside the closed polygon P(1:m,:).
  !> Area and centroid are summed relative to P(1,:), so rounding scales with the
  !> size of the loop, not with the coordinates. Area is zero for a degenerate loop.
  !------------------------------------------------------------------------------
  SUBROUTINE FrontLoopShape(P, m, Area, Q, Inside, LoopLen)
    INTEGER :: m
    REAL(KIND=dp) :: P(:,:), Area, Q(2), LoopLen
    LOGICAL :: Inside
    REAL(KIND=dp) :: C(2), t(2), d, O(2), p0(2), p1(2)
    INTEGER :: j

    Area = 0.0_dp; C = 0.0_dp; LoopLen = 0.0_dp
    O = P(1,:)
    DO j=1,m
      p0 = P(j,:) - O
      p1 = P(MOD(j,m)+1,:) - O
      d = p0(1)*p1(2) - p1(1)*p0(2)
      Area = Area + d
      C = C + (p0 + p1) * d
      LoopLen = LoopLen + SQRT(SUM((p1-p0)**2))
    END DO
    Area = 0.5_dp * Area
    Inside = .FALSE.
    Q = 0.0_dp
    ! Zero area: below the rounding of the sum (FrontTol is relative)
    IF(ABS(Area) <= FrontTol * LoopLen**2) THEN
      Area = 0.0_dp
      RETURN
    END IF

    ! The centroid, else a point just inside one of the segments
    ! (offset FrontInsideOffset times the segment length)
    Q = O + C / (6.0_dp * Area)
    Inside = InPolygon(Q)
    j = 0
    DO WHILE(.NOT. Inside .AND. j < m)
      j = j + 1
      t = P(MOD(j,m)+1,:) - P(j,:)
      d = SQRT(SUM(t**2))
      IF(d < TINY(d)) CYCLE
      Q = 0.5_dp*(P(j,:) + P(MOD(j,m)+1,:)) + SIGN(FrontInsideOffset, Area) * (/ -t(2), t(1) /)
      Inside = InPolygon(Q)
    END DO

  CONTAINS

    LOGICAL FUNCTION InPolygon(R)
      REAL(KIND=dp) :: R(2)
      INTEGER :: a, b
      InPolygon = .FALSE.
      DO a=1,m
        b = MOD(a,m)+1
        IF((P(a,2) > R(2)) .NEQV. (P(b,2) > R(2))) THEN
          IF(R(1) < P(a,1) + (R(2)-P(a,2))*(P(b,1)-P(a,1))/(P(b,2)-P(a,2))) InPolygon = .NOT. InPolygon
        END IF
      END DO
    END FUNCTION InPolygon

  END SUBROUTINE FrontLoopShape


  ! This either saves the SplitFEM result in a visualization mesh, or
  ! saves the actural mesh coming from the SplitFEM process.
  !------------------------------------------------------------------------------
  SUBROUTINE SplitFEMOutput(Model,Solver)

    TYPE(Model_t) :: Model
    TYPE(Solver_t) :: Solver

    TYPE(Mesh_t), POINTER :: sMesh
    LOGICAL :: Found, DoIt(2)
    CHARACTER(LEN=MAX_PATH_LEN) :: MeshDir

    DoIt(1) = ListGetLogical( Model % Simulation,'SplitFEM Mesh Save', Found )
    DoIt(2) = ListGetLogical( CurrentModel % Simulation,'SplitFEM Mesh Output', Found )
    
    ! We do not need to create the actual SplitFEM Mesh, but we might want to have it
    ! for visualization purposes. 
    NULLIFY(sMesh)
    IF( ANY( DoIt ) ) THEN
      ! This 2D mesh becomes Mesh % Next % Next
      sMesh => CreateSplitFEMMesh(Solver,Solver % Mesh,CutPerm,&
          .TRUE.,.TRUE.,.FALSE.,Solver % Values,'project variable') 
      IF( DoIt(1) ) THEN
        ! Without an isoline mesh (non-extruded 3D) this becomes Mesh % Next.
        IF( ASSOCIATED( Solver % Mesh % Next ) ) THEN
          Solver % Mesh % Next % Next => sMesh
        ELSE
          Solver % Mesh % Next => sMesh
        END IF
      END IF
      IF(DoIt(2) ) THEN
        MeshDir = TRIM(Solver % Mesh % Name)//'-split'           
        CALL MakeDirectory(TRIM(MeshDir) // CHAR(0))
        CALL WriteMeshToDisk2(Model, sMesh, MeshDir)
      END IF
      ! If the mesh was not attached as Mesh % Next % Next nobody else will free it.
      IF(.NOT. DoIt(1) ) CALL FreeMesh(sMesh)
    END IF
    
  END SUBROUTINE SplitFEMOutput

       
END MODULE SplitFemUtils

!> \} ElmerLib


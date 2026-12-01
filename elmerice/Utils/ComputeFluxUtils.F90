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
!
!/******************************************************************************
! *
! *  Authors: fabien Gillet-Chaulet
! *  Email:   fabien.gillet-chaulet@univ-grenoble-alpes.fr
! *  Web:     http://elmerice.elmerfem.org
! *
! *  Original Date: May 2022
! *
! ******************************************************************************/
!--------------------------------------------------------------------------------
!>  Module containing utility routines to compute fluxes e.g. at the GL
!--------------------------------------------------------------------------------
      MODULE ComputeFluxUtils
      USE DefUtils

      IMPLICIT NONE
      CONTAINS
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!    Compute grounding line flux for 2D applications
!!    the mean flow velocity should be the main solver variable (e.g. ssavelocity) 
!!    required variable groundemask,H              
!!    output variable ligroundf: the element mean GL Flux
!!       
!!    GL flux is the sum of all fluxes from the GL_Edges of a partially
!!     grounded element, i.e. which contain the True GL.
!!    a GL_Edge has 2 Groundedmask==0 (so limited to linear elements for now)
!!    a partially grounded element has at least one GL_Edge and one floating node
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      SUBROUTINE ComputeGLFlux_2D(Solver,FillValue)
      USE SplitFEMUtils, ONLY : AddMeshOrigElement, CutInterp
      TYPE(Solver_t) :: Solver
      REAL(KIND=dp), OPTIONAL :: FillValue

      Type(Mesh_t), POINTER :: Mesh
      Type(Variable_t), POINTER :: GMask,FlowVar,HVar,EFluxVar,FluxVar
      Type(Element_t), POINTER ::  Element,Edge
      TYPE(Nodes_t),SAVE :: EdgeNodes,ElementNodes
      INTEGER :: tt,ii,jj,kk
      INTEGER :: M,n,nEdges
      INTEGER :: ngl
      INTEGER :: DIM
      INTEGER, POINTER :: NodeIndexes(:)
      LOGICAL, SAVE :: FirstTime=.TRUE.
      CHARACTER(LEN=MAX_NAME_LEN) :: Caller="ComputeGLFlux_2D"

      REAL(KIND=dp), ALLOCATABLE,SAVE :: NodalGM(:)
      REAL(KIND=dp), ALLOCATABLE,SAVE :: Basis(:)
      TYPE(GaussIntegrationPoints_t) :: IntegStuff
      REAL(KIND=dp) :: U,V,W,detJ
      REAL(KIND=dp),DIMENSION(3) :: Normal,Flow
      REAL(KIND=dp) :: Flux,area,H,tendligroundf,ParVal
      INTEGER :: EIndex
      LOGICAL :: stat
      LOGICAL, ALLOCATABLE :: CutElem(:)

      IF (FirstTime) THEN
         M = CurrentModel % MaxElementNodes
         ALLOCATE(NodalGM(M), Basis(M))
         FirstTime=.FALSE.
      END IF

      !! get required variables
      EFluxVar => VariableGet(Solver%Mesh%Variables,'ligroundf',UnfoundFatal=.TRUE.)
      IF (EFluxVar % TYPE /= Variable_on_elements) &
           CALL FATAL(Caller,"ligroundf type should be on_elements")

      !! min horizontal velocity; SSA velocity in general....
      FlowVar => Solver % Variable
      DIM = FlowVar % DOFs
      IF (DIM /= 2) &
         CALL Fatal(Caller,"Can't handle but 2D flow variable, sorry")
      !! grounded mask
      GMask =>  VariableGet(Solver%Mesh%Variables,'GroundedMask',UnfoundFatal=.TRUE.)

      !! thickness
      HVar =>  VariableGet(Solver%Mesh%Variables,'H',UnfoundFatal=.TRUE.)

      Mesh => Solver % Mesh

      ! Edges will be required....
      CALL FindMeshEdges(Mesh,FindFaces=.FALSE.)

      IF (PRESENT(FillValue)) THEN
        EFluxVar % Values = FillValue
      ELSE
        EFluxVar % Values = 0._dp
      END IF

      tendligroundf=0._dp
      DO tt=1,Solver % NumberOfActiveElements
        Element => GetActiveElement(tt)
        CALL ElementGLFlux(.FALSE.)
      END DO

      ! SplitFEM: cut elements are not active; visit them, counting only the part inside the ice.
      IF (Solver % SplitFEM .AND. Solver % SplitFEMActive) THEN
        IF (ASSOCIATED(AddMeshOrigElement)) THEN
          ALLOCATE(CutElem(Mesh % NumberOfBulkElements))
          CutElem = .FALSE.
          DO tt=1,SIZE(AddMeshOrigElement)
            kk = AddMeshOrigElement(tt)
            IF (kk > 0 .AND. kk <= Mesh % NumberOfBulkElements) CutElem(kk) = .TRUE.
          END DO
          DO tt=1,Mesh % NumberOfBulkElements
            IF (.NOT. CutElem(tt)) CYCLE
            Element => Mesh % Elements(tt)
            IF (ParEnv % myPe /= Element % partIndex) CYCLE
            CALL ElementGLFlux(.TRUE.)
          END DO
          DEALLOCATE(CutElem)
        END IF
      END IF

      FluxVar => VariableGet(Solver%Mesh%Variables,'tendligroundf')
      IF (ASSOCIATED(FluxVar)) THEN
        IF (FluxVar % TYPE /= Variable_global) &
            CALL FATAL(Caller,"tendligroundf type should be global")
        ParVal=ParallelReduction(tendligroundf,0)
        FluxVar % Values = ParVal
      END IF

      CONTAINS

      SUBROUTINE ElementGLFlux(InsideOnly)
        LOGICAL :: InsideOnly
        LOGICAL :: Inside(MAX_ELEMENT_NODES), FloatInside
        INTEGER :: e, nn
        REAL(KIND=dp) :: r, GMcut

        IF (Element % TYPE % BasisFunctionDegree>1) &
           CALL Fatal(Caller,"Can't handle but linear elements, sorry.")

        n = GetElementNOFNodes(Element)
        NodeIndexes => Element % NodeIndexes

        NodalGM(1:n) = GMask % Values ( GMask % Perm ( NodeIndexes(1:n) ) )

        ! we have an edge GL if at least 2 nodes are GL
        ! and we have a least one floating node
        ngl=COUNT(NodalGM(1:n) == 0)
        IF (ngl < 2) RETURN
        IF (InsideOnly) THEN
          ! Floating ice inside: a floating node, or interpolated GM < 0 at a front cut point.
          Inside(1:n) = ( FlowVar % Perm ( NodeIndexes(1:n) ) > 0 )
          FloatInside = ANY( Inside(1:n) .AND. NodalGM(1:n).LT.0._dp )
          IF (.NOT.FloatInside) THEN
            nn = Mesh % NumberOfNodes
            DO ii=1,Element % Type % NumberOfEdges
              e = Element % EdgeIndexes(ii)
              IF (nn+e > SIZE(FlowVar % Perm)) CYCLE
              IF (FlowVar % Perm(nn+e) <= 0) CYCLE
              Edge => Mesh % Edges(e)
              r = CutInterp(e)
              GMcut = r * GMask % Values(GMask % Perm(Edge % NodeIndexes(1))) + &
                  (1-r) * GMask % Values(GMask % Perm(Edge % NodeIndexes(2)))
              IF (GMcut < 0._dp) THEN
                FloatInside = .TRUE.
                EXIT
              END IF
            END DO
          END IF
          IF (.NOT.FloatInside) RETURN
        ELSE
          IF (.NOT.ANY(NodalGM(1:n).LT.0._dp)) RETURN
        END IF

        !! compute total flux from edges
        nEdges = Element % Type % NumberOfEdges
        Flux = 0._dp
        DO ii=1,nEdges
          Edge => Mesh%Edges(Element % EdgeIndexes(ii))
          n = GetElementNOFNodes(Edge)
          NodeIndexes => Edge % NodeIndexes
          NodalGM(1:n) = GMask % Values ( GMask % Perm ( NodeIndexes(1:n) ) )
          ! Edge is GL if all GM=0
          IF ( ANY( abs(NodalGM(1:n)) .GT. AEPS ) ) CYCLE
          ! SplitFEM cut element: the GL edge must lie in the ice
          IF (InsideOnly) THEN
            IF ( ANY( FlowVar % Perm ( NodeIndexes(1:n) ) <= 0 ) ) CYCLE
          END IF

          CALL GetElementNodes(EdgeNodes, Edge)

          IntegStuff = GaussPoints( Edge )
          DO kk=1,IntegStuff % n
             U = IntegStuff % u(kk)
             V = IntegStuff % v(kk)
             W = IntegStuff % w(kk)
             stat = ElementInfo(Edge,EdgeNodes,U,V,W,detJ,Basis)

             ! normal will poingt ou of the parent
             Normal = -NormalVector(Edge,EdgeNodes,U,V,.FALSE.,Element)

             DO jj=1,DIM
                Flow(jj) = SUM( FlowVar % Values ( DIM*(FlowVar % Perm ( NodeIndexes(1:n) ) - 1) + jj ) * Basis(1:n))
             END DO
             H = SUM (HVar % Values ( HVar % Perm ( NodeIndexes(1:n) ) ) * Basis(1:n))

             Flux = Flux + detJ * IntegStuff % s(kk) * h * SUM(Normal(1:DIM)*Flow(1:DIM))
          END DO
        END DO
        tendligroundf=tendligroundf + Flux

        CALL GetElementNodes(ElementNodes, Element)
        ! compute element area
        IntegStuff = GaussPoints( Element )
        area=0._dp
        DO kk=1,IntegStuff % n
          U = IntegStuff % u(kk)
          V = IntegStuff % v(kk)
          W = IntegStuff % w(kk)
          stat = ElementInfo(Element,ElementNodes,U,V,W,detJ,Basis)
          area=area+IntegStuff % s(kk)*detJ
        END DO

        ! mean flux
        EIndex=Element % ElementIndex
        IF (ASSOCIATED(EFluxVar % Perm)) EIndex=EFluxVar % Perm (EIndex)
        IF (EIndex > 0) EFluxVar % Values ( EIndex ) = Flux / area

      END SUBROUTINE ElementGLFlux

      END SUBROUTINE ComputeGLFlux_2D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!    Compute Calving Front flux for 2D applications
!!    the mean flow velocity should be the main solver variable (e.g. ssavelocity)
!!    required variable H
!!    output variable : calving_front_flux the parent element mean Calving Front flux
!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      SUBROUTINE ComputeCalvingFrontFlux_2D(Solver,FillValue)
      USE SplitFEMUtils, ONLY : SplitFEMSetAddMesh, SplitFEMSetOrigMesh, AddMeshOrigElement
      TYPE(Solver_t) :: Solver
      REAL(KIND=dp), OPTIONAL :: FillValue

      Type(Variable_t), POINTER :: FlowVar,HVar,CFluxVar,FluxVar
      TYPE(ValueList_t), POINTER :: BC
      TYPE(GaussIntegrationPoints_t) :: IntegStuff
      TYPE(Element_t), POINTER :: Element,Parent
      TYPE(Mesh_t), POINTER :: OrigMesh
      TYPE(Nodes_t),SAVE :: ElementNodes,ParentNodes

      REAL(KIND=dp), ALLOCATABLE,SAVE :: Basis(:), NodalH(:)
      REAL(KIND=dp), ALLOCATABLE :: ParentFlux(:)
      REAL(KIND=dp) :: U,V,W,detJ
      REAL(KIND=dp) :: Normal(3),Flow(3)
      REAL(KIND=dp) :: CalvingFlux,H,ParVal,tendcff
      REAL(KIND=dp) :: area

      INTEGER,POINTER :: NodeIndexes(:)
      INTEGER :: t,i,j,k
      INTEGER :: n
      INTEGER :: M
      INTEGER :: EIndex,NofActive,OrigIndex
      INTEGER :: DIM

      LOGICAL :: CalvingFront
      LOGICAL :: Found
      LOGICAL :: stat
      LOGICAL :: SplitMesh
      LOGICAL,SAVE :: FirstTime=.TRUE.
      LOGICAL,ALLOCATABLE :: VisitedParent(:)

      CHARACTER(LEN=MAX_NAME_LEN) :: Caller="ComputeCalvingFrontFlux_2D"

      IF (FirstTime) THEN
         M = CurrentModel % MaxElementNodes
         ALLOCATE(Basis(M),NodalH(M))
         FirstTime=.FALSE.
      END IF


      !! get required variables
      CFluxVar => VariableGet(Solver%Mesh%Variables,'calving_front_flux',UnfoundFatal=.TRUE.)
      IF (CFluxVar % TYPE /= Variable_on_elements) &
       CALL FATAL(Caller,"calving_front_flux type should be on_elements")

      IF (PRESENT(FillValue)) THEN
        CFluxVar % Values = FillValue
      ELSE
        CFluxVar % Values = 0._dp
      END IF

      OrigMesh => Solver % Mesh
      NofActive = OrigMesh % NumberOfBulkElements
      ALLOCATE(VisitedParent(NofActive),ParentFlux(NofActive))
      VisitedParent=.FALSE.
      ParentFlux=0._dp

      !! min horizontal velocity; SSA velocity in general....
      FlowVar => Solver % Variable
      DIM = FlowVar % DOFs
      IF (DIM /= 2) &
         CALL Fatal(Caller,"Can't handle but 2D flow variable, sorry")

      !! thickness
      HVar =>  VariableGet(Solver%Mesh%Variables,'H',UnfoundFatal=.TRUE.)

      tendcff=0._dp

      ! Calving front boundary elements of the mesh itself
      SplitMesh = .FALSE.
      CALL FrontLoop()

      ! SplitFEM: the front exists only in the AddMesh; flux goes to the original element.
      IF (Solver % SplitFEM .AND. Solver % SplitFEMActive) THEN
        IF (ASSOCIATED(AddMeshOrigElement)) THEN
          CALL SplitFEMSetAddMesh(Solver)
          SplitMesh = .TRUE.
          CALL FrontLoop()
          CALL SplitFEMSetOrigMesh(Solver)
        END IF
      END IF

      ! mean flux over the (original) parent element
      DO t=1,NofActive
        IF (.NOT.VisitedParent(t)) CYCLE
        Parent => OrigMesh % Elements(t)

        CALL GetElementNodes(ParentNodes,Parent)
        ! compute element area
        IntegStuff = GaussPoints( Parent )
        area=0._dp
        DO k=1,IntegStuff % n
          U = IntegStuff % u(k)
          V = IntegStuff % v(k)
          W = IntegStuff % w(k)
          stat = ElementInfo(Parent,ParentNodes,U,V,W,detJ,Basis)
          area=area+IntegStuff % s(k)*detJ
        END DO

        EIndex=Parent % ElementIndex
        IF (ASSOCIATED(CFluxVar % Perm)) EIndex=CFluxVar % Perm (EIndex)
        IF (EIndex > 0) CFluxVar % Values ( EIndex ) = ParentFlux(t) / area
      END DO

      DEALLOCATE(VisitedParent,ParentFlux)

      FluxVar => VariableGet(Solver%Mesh%Variables,'tendcff')
      IF (ASSOCIATED(FluxVar)) THEN
        IF (FluxVar % TYPE /= Variable_global) &
            CALL FATAL(Caller,"tendcff type should be global")
        ParVal=ParallelReduction(tendcff,0)
        FluxVar % Values = ParVal
      END IF

      CONTAINS

      SUBROUTINE FrontLoop()

      DO t = 1,GetNOFBoundaryElements()
         Element => GetBoundaryElement(t)
         IF ( .NOT. ActiveBoundaryElement(Element,Solver) ) CYCLE
         IF ( GetElementFamily(Element) == 1 ) CYCLE

         BC => GetBC(Element)
         IF ( .NOT. ASSOCIATED(BC) ) CYCLE
         CalvingFront=.FALSE.
         CalvingFront=ListGetLogical(BC,'Calving Front', Found)
         IF (.NOT.CalvingFront) CYCLE

         n = GetElementNOFNodes(Element)
         NodeIndexes => Element % NodeIndexes
         CALL GetElementNodes( ElementNodes, Element )

         ! thickness; also at the additional SplitFEM nodes on cut edges
         CALL GetLocalSolution( NodalH, UElement=Element, UVariable=HVar )

         IntegStuff = GaussPoints( Element )
         CalvingFlux = 0._dp
         DO i=1,IntegStuff % n
           U = IntegStuff % u(i)
           V = IntegStuff % v(i)
           W = IntegStuff % w(i)
           stat = ElementInfo(Element,ElementNodes,U,V,W,detJ,Basis)

           Normal=0._dp
           Normal = NormalVector( Element,ElementNodes,u,v,.TRUE. )

           Flow=0._dp
           DO j=1,DIM
              Flow(j) = SUM( FlowVar % Values(DIM*(FlowVar % Perm(NodeIndexes(1:n))-1)+j) * Basis(1:n) )
           END DO

           H = SUM ( NodalH(1:n) * Basis(1:n) )

           CalvingFlux=CalvingFlux+&
                       H*SUM(Normal * Flow)*detJ*IntegStuff % s(i)
         END DO
         tendcff=tendcff+CalvingFlux

         ! attribute the flux to the active parent
         IF (SplitMesh) THEN
           OrigIndex = AddMeshOrigElement(Element % ElementIndex)
           IF (OrigIndex < 1 .OR. OrigIndex > NofActive) CYCLE
           Parent => OrigMesh % Elements(OrigIndex)
         ELSE
           Parent => Element % BoundaryInfo % Right
           IF (ASSOCIATED(Parent)) THEN
             ! we can have a passive/active BC=> we attribute the flux to
             ! the active parent
             IF (CheckPassiveElement( Parent )) &
               Parent => Element % BoundaryInfo % Left
           ELSE
             Parent => Element % BoundaryInfo % Left
           END IF
           IF (.NOT.ASSOCIATED(Parent)) CYCLE
         END IF
         IF (ParEnv % myPe .NE. Parent % partIndex) CYCLE

         OrigIndex = Parent % ElementIndex
         IF (OrigIndex > NofActive) &
            CALL FATAL(Caller,"Pb with VisitedParent allocated size")
         ParentFlux(OrigIndex) = ParentFlux(OrigIndex) + CalvingFlux
         VisitedParent(OrigIndex) = .TRUE.
      END DO

      END SUBROUTINE FrontLoop

      END SUBROUTINE ComputeCalvingFrontFlux_2D

      END MODULE

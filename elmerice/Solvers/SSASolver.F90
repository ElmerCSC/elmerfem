!/*****************************************************************************/
! *
! *  Elmer/Ice, a glaciological add-on to Elmer
! *  http://elmerice.elmerfem.org
! *
! * 
! *  This program is free software; you can redistribute it and/or
! *  modify it under the terms of the GNU General Public License
! *  as published by the Free Software Foundation; either version 2
! *  of the License, or (at your option) any later version.
! * 
! *  This program is distributed in the hope that it will be useful,
! *  but WITHOUT ANY WARRANTY; without even the implied warranty of
! *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! *  GNU General Public License for more details.
! *
! *  You should have received a copy of the GNU General Public License
! *  along with this program (in file fem/GPL-2); if not, write to the 
! *  Free Software Foundation, Inc., 51 Franklin Street, Fifth Floor, 
! *  Boston, MA 02110-1301, USA.
! *
! *****************************************************************************/
! ******************************************************************************
! *
! *  Authors: Olivier Gagliardini             
! *  Email:   gagliar@lgge.obs.ujf-grenoble.fr
! *  Web:     http://elmerice.elmerfem.org
! *
! *  Original Date: 30. April 2010
! * 
! *****************************************************************************
!> SSolver to inquire the velocity from the SSA solution            
  SUBROUTINE SSABasalSolver( Model,Solver,dt,TransientSimulation )
  !------------------------------------------------------------------------------
  !******************************************************************************
  !
  !  Solve the in-plane basal velocity with the SSA solution !
  !  To be computed only at the base. Use then the SSASolver to export vertically 
  !  the basal velocity and compute the vertical velocity and pressure (if needed)
  !
  !  ARGUMENTS:
  !
  !  TYPE(Model_t) :: Model,  
  !     INPUT: All model information (mesh, materials, BCs, etc...)
  !
  !  TYPE(Solver_t) :: Solver
  !     INPUT: Linear & nonlinear equation solver options
  !
  !  REAL(KIND=dp) :: dt,
  !     INPUT: Timestep size for time dependent simulations
  !
  !  LOGICAL :: TransientSimulation
  !     INPUT: Steady state or transient simulation
  !
  !******************************************************************************
  USE DefUtils
  USE SSAMaterialModels
  USE ComputeFluxUtils
  USE SplitFEMUtils
  
  IMPLICIT NONE
  !------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model

  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
  !------------------------------------------------------------------------------
  ! Local variables
  !------------------------------------------------------------------------------
  TYPE(Nodes_t)   :: ElementNodes
  TYPE(Element_t),POINTER :: CurrentElement, Element, ParentElement, BoundaryElement
  TYPE(Matrix_t),POINTER  :: StiffMatrix
  TYPE(ValueList_t), POINTER :: SolverParams, BodyForce, Material, BC, Constants
  TYPE(Variable_t), POINTER  :: PointerToVariable, HSol, BedSol, ZsSol, ZbSol, VeloSol, strbasemag, Ceff, GMSol

  LOGICAL :: AllocationsDone = .FALSE., Found, GotIt, CalvingFront, UnFoundFatal=.TRUE.
  LOGICAL :: stat
  LOGICAL :: Newton, Converged

  INTEGER :: i,j, n, m, t, istat, DIM, p, STDOFs, iLev
  INTEGER :: NonlinearIter, NewtonIter, iter, other_body_id

  INTEGER, POINTER :: Permutation(:), ZsPerm(:), ZbPerm(:), &
       NodeIndexes(:), NPerm(:)

  REAL(KIND=dp), POINTER :: ForceVector(:)
  REAL(KIND=dp), POINTER :: VariableValues(:), Zs(:), Zb(:), Nval(:)

  REAL(KIND=dp) :: UNorm, cn, dd, NonlinearTol, NewtonTol, MinSRInv, MinH, rhow, sealevel, &
        relativeChange, minv, h

  REAL(KIND=dp), ALLOCATABLE :: STIFF(:,:), LOAD(:), FORCE(:), &
       NodalGravity(:), NodalViscosity(:), NodalDensity(:), &
       NodalZs(:), NodalZb(:), NodalU(:), NodalV(:),Basis(:), NodalGM(:)

  REAL(KIND=dp) :: DetJ,UnLimit,un,un_max,FillValue

  INTEGER :: pass, OrigIndex
  TYPE(Variable_t), POINTER :: ESol
  LOGICAL :: UseStrain, StrainNow
  INTEGER :: nnOrig
  REAL(KIND=dp), ALLOCATABLE :: LagE(:)
  CHARACTER(LEN=MAX_NAME_LEN) :: LagName
  REAL(KIND=dp) :: PieceArea, PieceVal
  REAL(KIND=dp), ALLOCATABLE :: SplitSum(:), SplitArea(:)
  TYPE(Mesh_t), POINTER :: PostOrigMesh
  TYPE(GaussIntegrationPoints_t) :: PieceIP
  CHARACTER(LEN=MAX_NAME_LEN) :: ZsName, ZbName, MaskName
  REAL(KIND=dp) :: at, at0
  LOGICAL :: PartlyGroundedElement
  LOGICAL :: SEP ! Sub-element parametrization for Grounding line
  INTEGER :: GLnIP ! number of Integ. Points for GL Sub-element parametrization
  CHARACTER(*), PARAMETER :: SolverName = 'SSASolver-SSABasalSolver'

  SAVE rhow
  SAVE STIFF, LOAD, FORCE, AllocationsDone, DIM, ElementNodes
  SAVE NodalGravity, NodalViscosity, NodalDensity, &
       NodalZs, NodalZb, NodalU, NodalV, Basis, nodalGM

  !------------------------------------------------------------------------------


  ! We need this early on since Solver % Variable structures will be affected by SplitFEM stuff
  ! that is called within this slot. 
  CALL DefaultStart()

  VeloSol => Solver % Variable 
  STDOFs = VeloSol % DOfs
  VariableValues => VeloSol % Values

  iLev = 4
  IF(AllocationsDone) iLev=20

  
  !------------------------------------------------------------------------------
  !    Get variables needed for solution
  !------------------------------------------------------------------------------
  DIM = CoordinateSystemDimension()

  ! IF DIM = STDOFs+1  Normal-Tangential can not be used => trick temporary set Model Dimension to STDOFs
  IF (DIM == (STDOFs+1)) CurrentModel % Dimension = STDOFs

  SolverParams => GetSolverParams()

  ZbName = GetString(SolverParams, 'Bottom Surface Name', GotIt)
  IF (GotIt) THEN
    CALL INFO(SolverName, 'Bottom Surface Name found: '//TRIM(ZbName), level=iLev)            
  ELSE
    CALL INFO(SolverName, 'Bottom Surface Name not found - using default Zb', level=iLev) 
    WRITE(ZbName,'(A)') 'Zb'
  END IF
  ZbSol => VariableGet( Solver % Mesh % Variables, ZbName,UnFoundFatal=UnFoundFatal)
  Zb => ZbSol % Values
  ZbPerm => ZbSol % Perm

  ZsName = GetString(SolverParams, 'Top Surface Name', GotIt)
  IF (GotIt) THEN
    CALL INFO(SolverName, 'Top Surface Name found: '//TRIM(ZsName), level=iLev)            
  ELSE
    CALL INFO(SolverName, 'Top Surface Name not found - using default Zs', level=iLev) 
    WRITE(ZsName,'(A)') 'Zs'
  END IF
  ZsSol => VariableGet( Solver % Mesh % Variables, ZsName,UnFoundFatal=UnFoundFatal)
  Zs => ZsSol % Values
  ZsPerm => ZsSol % Perm

  ! SplitFEM: thickness and bed to get Zs and Zb on the front, see SplitFEMFlotation
  NULLIFY( HSol )
  IF( Solver % SplitFEM .AND. ListGetLogical( Model % Simulation, 'SplitFEM Polyline History', Found) ) THEN
    HSol => VariableGet( Solver % Mesh % Variables, 'H' )
    BedSol => VariableGet( Solver % Mesh % Variables, 'bedrock' )
    IF( ASSOCIATED(HSol) ) THEN
      IF( HSol % TYPE /= Variable_on_splitfem .OR. .NOT. ASSOCIATED(HSol % PrevValues) ) NULLIFY( HSol )
    END IF
  END IF

  ! Lagged strain rate: last converged nodal strain rate, used in the first nonlinear iteration for new nodes
  NULLIFY( ESol )
  LagName = ListGetString( SolverParams, 'SSA Lagged Strain Rate Variable', UseStrain )
  IF( UseStrain .AND. .NOT. (Solver % SplitFEM .AND. &
      ListGetLogical( Model % Simulation, 'SplitFEM Polyline History', Found )) ) THEN
    CALL Warn( SolverName, 'SSA Lagged Strain Rate needs SplitFEM and SplitFEM Polyline History, ignoring it' )
    UseStrain = .FALSE.
  END IF
  IF( UseStrain ) THEN
    IF( STDOFs /= 2 ) CALL Fatal( SolverName, 'SSA Lagged Strain Rate is only implemented for 2D SSA' )
    ESol => VariableGet( Solver % Mesh % Variables, TRIM(LagName), UnFoundFatal=.TRUE. )
    ! SplitFEM only carries the field to newly covered points if it is an isoline variable
    DO i=1,100
      IF( ListGetString( Model % Simulation, 'Isoline Variable '//I2S(i), Found) == TRIM(LagName) ) EXIT
      IF( .NOT. Found ) CALL Fatal( SolverName, &
          TRIM(LagName)//' should be an >Isoline Variable< when using the SSA lagged strain rate')
    END DO
    nnOrig = SIZE( ESol % Perm )
    ALLOCATE( LagE(Solver % Mesh % MaxElementNodes) )
  END IF

!  Sub - element GL parameterisation
  SEP=GetLogical( SolverParams , 'Sub-Element GL parameterization',GotIt)
  IF (SEP) THEN
    GLnIP=ListGetInteger(SolverParams, &
        'GL integration points number',Found)
  END IF
  IF (SEP) THEN
     IF (GLnIP == 0) THEN
       IF (.NOT. ListCheckPrefix(SolverParams,'Adaptive Integration') ) THEN
          CALL ListAddNewString(SolverParams,'Adaptive Integration Variable','haf0')
          CALL ListAddNewLogical(SolverParams,'Adaptive Integration Split', .True.)
          CALL ListAddConstReal(SolverParams,'Adaptive Integration Split Limit',0._dp)
       END IF
       CALL INFO(SolverName,'Using Sub-Element GL parameterization: SEP2',level=iLev)
     ELSE
       CALL INFO(SolverName,'Using Sub-Element GL parameterization: SEP3 with nIP='//I2S(GLnIP),level=iLev)
     END IF
  ELSE
       CALL INFO(SolverName,'No Sub-Element GL parameterization')     
  END IF

  sealevel = ListGetCReal( Model % Constants, 'Sea Level', Found )
  IF (.NOT.Found) THEN
    WRITE(Message,'(A)') 'Constant >Sea Level< not found. Setting to zero.'
    CALL INFO(SolverName, Message, level=iLev)
  END IF

  ! SplitFEM need to make sure SSAVelocity is added to isoline.
  IF( Solver % SplitFEM .AND. TransientSimulation .AND. .NOT. AllocationsDone ) THEN
    DO i=1,100
      IF( ListGetString( Model % Simulation, 'Isoline Variable '//I2S(i), Found) == VeloSol % Name ) EXIT
      IF( .NOT. Found ) EXIT
    END DO
    IF( .NOT. Found ) CALL Warn( SolverName, &
        TRIM(VeloSol % Name)//' should be an >Isoline Variable< when using SplitFEM')
  END IF

  !--------------------------------------------------------------
  !Allocate some permanent storage, this is done first time only:
  !--------------------------------------------------------------
  IF ( (.NOT. AllocationsDone) .OR. Solver % Mesh % Changed  ) THEN

    ! Get some constants
    rhow = ListGetConstReal( Model % Constants, 'Water Density', Found)
    If (.NOT.Found) Then
      rhow = 1.03225e-18_dp
      WRITE(Message,*) 'Constant Water Density not found. Setting to: ',rhow
      CALL INFO(SolverName, Message, level=iLev)
    End if

    ! Allocate

    N = Model % MaxElementNodes
    M = Model % Mesh % NumberOfNodes
    IF (AllocationsDone) DEALLOCATE(FORCE, LOAD, STIFF, NodalGravity, &
         NodalViscosity, NodalDensity,  &
         NodalZb, NodalZs,  NodalU, NodalV, NodalGM, &
         ElementNodes % x, &
         ElementNodes % y, ElementNodes % z ,Basis)

    ALLOCATE( FORCE(STDOFs*N), LOAD(N), STIFF(STDOFs*N,STDOFs*N), &
         NodalGravity(N), NodalDensity(N), NodalViscosity(N), &
         NodalZb(N), NodalZs(N), NodalU(N), NodalV(N), NodalGM(N), &
         ElementNodes % x(N), ElementNodes % y(N), ElementNodes % z(N), &
         Basis(N), &
         STAT=istat )
    IF ( istat /= 0 ) THEN
      CALL Fatal( SolverName, 'Memory allocation error.' )
    END IF

    AllocationsDone = .TRUE.
    CALL INFO( SolverName, 'Memory allocation done.',Level=5 )
  END IF

  StiffMatrix => Solver % Matrix
  ForceVector => StiffMatrix % RHS

  !------------------------------------------------------------------------------
  !    Do some additional initialization, and go for it
  !------------------------------------------------------------------------------

  !------------------------------------------------------------------------------
  NonlinearTol = GetConstReal( Solver % Values, &
       'Nonlinear System Convergence Tolerance' )

  NonlinearIter = GetInteger( Solver % Values, &
       'Nonlinear System Max Iterations',GotIt )
  IF ( .NOT.GotIt ) NonlinearIter = 1

  NewtonTol = ListGetConstReal( Solver % Values, &
       'Nonlinear System Newton After Tolerance', minv=0.0_dp )

  NewtonIter = ListGetInteger( Solver % Values, &
       'Nonlinear System Newton After Iterations', GotIt )
  if (.NOT.Gotit) NewtonIter = NonlinearIter + 1

  Newton=.FALSE.
  !------------------------------------------------------------------------------
  DO iter=1,NonlinearIter

    at  = CPUTime()
    at0 = RealTime()

    CALL Info( SolverName, ' ', Level=6 )
    CALL Info( SolverName, '----------------------------------------------',Level=4 )
    IF( Newton ) THEN
      WRITE( Message,'(A,I0)') 'SSA BASAL VELOCITY NON-LINEAR NEWTON ITERATION: ', iter
    ELSE
      WRITE( Message,'(A,I0)') 'SSA BASAL VELOCITY NON-LINEAR PICARD ITERATION: ', iter
    END IF
    CALL Info( SolverName, Message, Level=4 )
    CALL Info( SolverName, '----------------------------------------------',Level=6 )
    CALL Info( SolverName, ' ', Level=6 )


    !Initialize the system and do the assembly:
    !------------------------------------------
100 CALL DefaultInitialize()

    ! bulk assembly
200 DO t=1,Solver % NumberOfActiveElements
      Element => GetActiveElement(t)
      !IF (ParEnv % myPe  /=  Element % partIndex) CYCLE
      n = GetElementNOFNodes()

      NodeIndexes => Element % NodeIndexes

      ! set coords of highest occurring dimension to zero (to get correct path element)
      !-------------------------------------------------------------------------------
      ElementNodes % x(1:n) = Solver % Mesh % Nodes % x(NodeIndexes)
      IF (STDOFs == 1) THEN !1D SSA
        ElementNodes % y(1:n) = 0.0_dp
        ElementNodes % z(1:n) = 0.0_dp
      ELSE IF (STDOFs == 2) THEN !2D SSA
        ElementNodes % y(1:n) = Solver % Mesh % Nodes % y(NodeIndexes)
        ElementNodes % z(1:n) = 0.0_dp
      ELSE
        CALL Fatal( SolverName,'It is not possible to compute SSA problems WITH '//I2S(STDOFS)//' dofs!')
      END IF

      ! Read the gravity in the Body Force Section 
      BodyForce => GetBodyForce()
      NodalGravity = 0.0_dp
      IF ( ASSOCIATED( BodyForce ) ) THEN
        IF (STDOFs==1) THEN 
          NodalGravity(1:n) = ListGetReal( &
               BodyForce, 'Flow BodyForce 2', n, NodeIndexes, Found)
        ELSE 
          NodalGravity(1:n) = ListGetReal( &
               BodyForce, 'Flow BodyForce 3', n, NodeIndexes, Found)
        END IF
      END IF

      ! Read the Viscosity eta, density, and exponent m in MMaterial Section
      ! Same definition as NS Solver in Elmer - n=1/m , A = 1/ (2 eta^n) 
      Material => GetMaterial(Element)

      cn = ListGetConstReal( Material, 'Viscosity Exponent',Found)
      MinSRInv = ListGetConstReal( Material, 'Critical Shear Rate',Found)
      MinH = ListGetConstReal( Material, 'SSA Critical Thickness',Found)
      If (.NOT.Found) MinH = EPSILON(MinH)

      NodalDensity(1:n) = ListGetReal( Material, 'SSA Mean Density',n,NodeIndexes,Found,&
           UnFoundFatal=UnFoundFatal)

      NodalViscosity(1:n) = ListGetReal( Material, 'SSA Mean Viscosity',n, NodeIndexes,Found,&
           UnFoundFatal=UnFoundFatal)

      ! Get the Nodal value of Zb and Zs. For SplitFEM we need something special tricks. 
      CALL GetLocalSolution( NodalZb,UElement=Element,UVariable=ZbSol)
      CALL GetLocalSolution( NodalZs,UElement=Element,UVariable=ZsSol)
      IF( ASSOCIATED(HSol) ) CALL SplitFEMFlotation( Element )

      ! Previous Velocity 
      NodalU(1:n) = VeloSol % Values(STDOFs*(VeloSol % Perm(NodeIndexes(1:n))-1)+1)
      NodalV = 0.0_dp
      IF (STDOFs == 2) NodalV(1:n) = VeloSol % Values(STDOFs*(VeloSol % Perm(NodeIndexes(1:n))-1)+2)

      StrainNow = .FALSE.
      IF( UseStrain .AND. iter == 1 ) StrainNow = GetLaggedStrainRate( NodeIndexes, n )

      IF( StrainNow ) THEN
        CALL LocalMatrixUVSSA (  STIFF, FORCE, Element, n, ElementNodes, NodalGravity, &
             NodalDensity, NodalViscosity, NodalZb, NodalZs, NodalU, NodalV, &
             SEP,rhow, &
             cn, MinSRInv, MinH , STDOFs, Newton, LagE(1:n))
      ELSE
        CALL LocalMatrixUVSSA (  STIFF, FORCE, Element, n, ElementNodes, NodalGravity, &
             NodalDensity, NodalViscosity, NodalZb, NodalZs, NodalU, NodalV, &
             SEP,rhow, &
             cn, MinSRInv, MinH , STDOFs, Newton)
      END IF

      CALL DefaultUpdateEquations( STIFF, FORCE )

    END DO
    CALL DefaultFinishBulkAssembly()

    !  
    ! Neumann condition
    !
    DO t=1,GetNOFBoundaryElements()

      BoundaryElement => GetBoundaryElement(t)
      IF (STDOFS /= 1) then
        IF ( .NOT. ActiveBoundaryElement() ) CYCLE
      END IF
      IF ( GetElementFamily() == 1 ) CYCLE

      NodeIndexes => BoundaryElement % NodeIndexes
      !IF (ParEnv % myPe  /=  BoundaryElement % partIndex) CYCLE

      n = GetElementNOFNodes()
      FORCE = 0.0_dp
      STIFF = 0.0_dp

      ! set coords of highest occurring dimension to zero (to get correct path element)
      !-------------------------------------------------------------------------------
      ElementNodes % x(1:n) = Solver % Mesh % Nodes % x(NodeIndexes)
      IF (STDOFs == 1) THEN
        ElementNodes % y(1:n) = 0.0_dp
        ElementNodes % z(1:n) = 0.0_dp
      ELSE IF (STDOFs == 2) THEN
        ElementNodes % y(1:n) = Solver % Mesh % Nodes % y(NodeIndexes)
        ElementNodes % z(1:n) = 0.0_dp
      ELSE
        WRITE(Message,'(a,i1,a)')&
             'It is not possible to compute SSA with SSA var DOFs=',&
             STDOFs, '. Aborting'
        CALL Fatal( SolverName, Message)
      END IF


      BC => GetBC()
      IF (.NOT.ASSOCIATED( BC ) ) CYCLE

      ! Find the nodes for which 'Calving Front' = True             
      CalvingFront = ListGetLogical( BC, 'Calving Front', GotIt )
      IF (CalvingFront) THEN

        CALL GetLocalSolution( NodalZb,UElement=BoundaryElement,UVariable=ZbSol)
        CALL GetLocalSolution( NodalZs,UElement=BoundaryElement,UVariable=ZsSol)
        
        ! Need to access Parent Element to get Material properties
        other_body_id = BoundaryElement % BoundaryInfo % outbody
        IF (other_body_id < 1) THEN ! only one body in calculation
          ParentElement => BoundaryElement % BoundaryInfo % Right
          IF ( .NOT. ASSOCIATED(ParentElement) ) ParentElement => BoundaryElement % BoundaryInfo % Left
        ELSE ! we are dealing with a body-body boundary and assume that the normal is pointing outwards
          ParentElement => BoundaryElement %  BoundaryInfo % Right
          IF (ParentElement % BodyId == other_body_id) ParentElement =>  BoundaryElement % BoundaryInfo % Left
        END IF

        IF(ASSOCIATED(ParentElement)) THEN
          ! Read Density in the Material Section
          Material => GetMaterial(ParentElement)
          ! Read the gravity in the Body Force Section 
          BodyForce => GetBodyForce(ParentElement)
        ELSE
          ! This will happen in SplitFEM!
          IF( Solver % SplitFEM ) THEN
            i = LIstGetInteger( SolverParams,'SplitFEM inside body',Found )
            IF(.NOT. Found) i=1
            j = ListGetInteger( CurrentModel % Bodies(i) % Values,'Material')
            Material => CurrentModel % Materials(j) % Values
            j = ListGetInteger( CurrentModel % Bodies(i) % Values,'Body Force')
            BodyForce => CurrentModel % BodyForces(j) % Values
          ELSE
            CALL Fatal( SolverName,'ParentElement not associated!')
          END IF
        END IF
                  
        NodalDensity(1:n) = ListGetReal( Material, 'SSA Mean Density',n, NodeIndexes,Found,&
             UnFoundFatal=UnFoundFatal)

        MinH = ListGetConstReal( Material, 'SSA Critical Thickness',Found)
        If (.NOT.Found) MinH = EPSILON(MinH)

        NodalGravity = 0.0_dp
        IF ( ASSOCIATED( BodyForce ) ) THEN
          IF (STDOFs==1) THEN 
            NodalGravity(1:n) = ListGetReal( &
                 BodyForce, 'Flow BodyForce 2', n, NodeIndexes, Found)
          ELSE 
            NodalGravity(1:n) = ListGetReal( &
                 BodyForce, 'Flow BodyForce 3', n, NodeIndexes, Found)
          END IF
        END IF

        IF( ASSOCIATED(HSol) ) CALL SplitFEMFlotation( BoundaryElement )
        CALL LocalMatrixBCSSA(  STIFF, FORCE, BoundaryElement, n, ElementNodes,&
             NodalDensity, NodalGravity, NodalZb, NodalZs, rhow, sealevel,MinH )
        CALL DefaultUpdateEquations( STIFF, FORCE )
      END IF
    END DO

    ! Tentative code for dealing with calving front using SplitFEM. 
    IF(DefaultSplitFEM()) GOTO 200

    CALL DefaultFinishAssembly()

    ! Dirichlet 
    CALL DefaultDirichletBCs()

    !------------------------------------------------------------------------------
    !     Check stepsize for nonlinear iteration
    !------------------------------------------------------------------------------
    IF( DefaultLinesearch( Converged ) ) GOTO 100
    IF( Converged ) EXIT


    !------------------------------------------------------------------------------
    !     Solve the system and check for convergence
    !------------------------------------------------------------------------------
    UNorm = DefaultSolve()
    RelativeChange = Solver % Variable % NonlinChange

    IF ( RelativeChange < NewtonTol .OR. &
         iter > NewtonIter ) Newton = .TRUE.

    !------------------------------------------------------------------------------
    IF ( RelativeChange < NonLinearTol ) EXIT
    !------------------------------------------------------------------------------

  END DO ! Loop Non-Linear Iterations

  IF( UseStrain ) CALL SaveStrainRate()

  !!!! some post-processing... compute:
  !!  - element mean friction
  !!  - effective friction coefficient
  !!  - GL flux
  !!  - Calving front flux
  IF (ListGetLogical( Solver % Values,"Compute grounding line flux", Found)) THEN
    FillValue=ListGetConstReal(Solver % Values,"grounding line flux FillValue",Found)
    IF (Found) THEN
      CALL ComputeGLFlux_2D(Solver,FillValue)      
    ELSE
      CALL ComputeGLFlux_2D(Solver)
    END IF
  END IF

  IF (ListGetLogical( Solver % Values,"Compute calving front flux", Found)) THEN
    FillValue=ListGetConstReal(Solver % Values,"calving front flux FillValue",Found)
    IF (Found) THEN
      CALL ComputeCalvingFrontFlux_2D(Solver,FillValue)
    ELSE
      CALL ComputeCalvingFrontFlux_2D(Solver)
    END IF
  END IF

  strbasemag => VariableGet( Solver % Mesh % Variables,"strbasemag")
  IF (ASSOCIATED(strbasemag)) THEN
    ! sanity check
    IF (strbasemag % TYPE /= Variable_on_elements) &
        CALL FATAL(SolverName,"strbasemag type should be on_elements") 
    IF (.NOT.ASSOCIATED(strbasemag % Perm)) &
        CALL FATAL(SolverName,"strbasemag perm not associated")
    strbasemag % Values = 0._dp
  END IF

  Ceff => VariableGet( Solver % Mesh % Variables,"Ceff")
  IF (ASSOCIATED(Ceff))THEN
    Ceff % Values = 0._dp
  END IF

  IF (ASSOCIATED(strbasemag).OR.ASSOCIATED(Ceff)) THEN

  ! 1 the original background mesh; 2: SplitFEM add mesh values and areas
  PostOrigMesh => Solver % Mesh
  DO pass=1,2
   IF (pass == 2) THEN
     IF (.NOT. (Solver % SplitFEM .AND. Solver % SplitFEMActive)) EXIT
     IF (.NOT. ASSOCIATED(AddMeshOrigElement)) EXIT
     ALLOCATE(SplitSum(PostOrigMesh % NumberOfBulkElements), SplitArea(PostOrigMesh % NumberOfBulkElements))
     SplitSum = 0._dp
     SplitArea = 0._dp
     CALL SplitFEMSetAddMesh(Solver)
   END IF

   DO t=1,Solver % NumberOfActiveElements
      Element => GetActiveElement(t)
      n = GetElementNOFNodes()
      NodeIndexes => Element % NodeIndexes 
      ! set coords of highest occurring dimension to zero (to get correct path element)
      !-------------------------------------------------------------------------------
      ElementNodes % x(1:n) = Solver % Mesh % Nodes % x(NodeIndexes)
      IF (STDOFs == 1) THEN !1D SSA
        ElementNodes % y(1:n) = 0.0_dp
        ElementNodes % z(1:n) = 0.0_dp
      ELSE IF (STDOFs == 2) THEN !2D SSA
        ElementNodes % y(1:n) = Solver % Mesh % Nodes % y(NodeIndexes)
        ElementNodes % z(1:n) = 0.0_dp
      ELSE
        WRITE(Message,'(a,i1,a)')&
             'It is not possible to compute SSA problems with DOFs=',&
             STDOFs, ' . Aborting'
        CALL Fatal( SolverName, Message)
      END IF

      Material => GetMaterial(Element)

      MinH = ListGetConstReal( Material, 'SSA Critical Thickness',Found)
      If (.NOT.Found) MinH=EPSILON(MinH)

      NodalDensity(1:n) = ListGetReal( Material, 'SSA Mean Density',n,NodeIndexes,Found,&
           UnFoundFatal=UnFoundFatal)

      ! Get the Nodal value of Zb and Zs
      CALL GetLocalSolution( NodalZb,UElement=Element,UVariable=ZbSol)
      CALL GetLocalSolution( NodalZs,UElement=Element,UVariable=ZsSol)
      IF( ASSOCIATED(HSol) ) CALL SplitFEMFlotation( Element )

      NodalU(1:n) = VeloSol % Values(STDOFs*(VeloSol % Perm(NodeIndexes(1:n))-1)+1)
      NodalV = 0.0_dp
      IF (STDOFs == 2) NodalV(1:n) = VeloSol % Values(STDOFs*(VeloSol % Perm(NodeIndexes(1:n))-1)+2)

      IF (ASSOCIATED(strbasemag)) THEN
        IF (pass == 1) THEN
          IF (strbasemag % Perm(Element % ElementIndex) > 0) &
              strbasemag% Values(strbasemag % Perm(Element % ElementIndex))= &
              ComputeMeanFriction(Element,n,ElementNodes,STDOFs,NodalU,NodalV,&
              NodalZs,NodalZb,MinH,NodalDensity,SEP,GLnIP,sealevel,rhow)
        ELSE
          OrigIndex = AddMeshOrigElement(Element % ElementIndex)
          IF (OrigIndex > 0 .AND. OrigIndex <= SIZE(SplitSum)) THEN
            PieceVal = ComputeMeanFriction(Element,n,ElementNodes,STDOFs,NodalU,NodalV,&
                NodalZs,NodalZb,MinH,NodalDensity,SEP,GLnIP,sealevel,rhow)
            PieceIP = GaussPoints( Element )
            PieceArea = 0._dp
            DO i=1,PieceIP % n
              stat = ElementInfo( Element, ElementNodes, PieceIP % U(i), PieceIP % V(i), &
                  PieceIP % W(i), detJ, Basis )
              PieceArea = PieceArea + detJ * PieceIP % s(i)
            END DO
            SplitSum(OrigIndex) = SplitSum(OrigIndex) + PieceVal * PieceArea
            SplitArea(OrigIndex) = SplitArea(OrigIndex) + PieceArea
          END IF
        END IF
      END IF
 
      IF (ASSOCIATED(Ceff)) THEN
        Do i=1,n
          ! Additional SplitFEM nodes on cut edges have no entry in the original nodal field
          IF (NodeIndexes(i) > SIZE(Ceff % Perm)) CYCLE
          IF (Ceff % Perm(NodeIndexes(i)) <= 0) CYCLE
          stat = ElementInfo( Element, ElementNodes, Element % Type % NodeU(i) , Element % Type % NodeV(i),&
              Element % Type % NodeW(i),  detJ, Basis )
          un = 0._dp
          Do j=1,STDOFs
            un = un + VeloSol % Values(STDOFs*(VeloSol % Perm(NodeIndexes(i))-1)+j)**2
          End do
          un = SQRT(un)

          PartlyGroundedElement = .FALSE.
          IF (SEP) THEN
             Constants => GetConstants()
             MaskName = ListGetString(Constants,'Grounded Mask Variable Name',UnFoundFatal=.FALSE.,DefValue='GroundedMask')
             GMSol => VariableGet( CurrentModel % Variables, MaskName, UnFoundFatal=.TRUE. )
             CALL GetLocalSolution( NodalGM,UElement=Element,UVariable=GMSol)
             PartlyGroundedElement=(ANY(NodalGM(1:n).GE.0._dp).AND.ANY(NodalGM(1:n).LT.0._dp))
          END IF

          h=MAX(SUM(Basis(1:n)*(NodalZs(1:n)-NodalZb(1:n))),MinH)
          Ceff%Values(Ceff%Perm(NodeIndexes(i)))=  &
               SSAEffectiveFriction(Element,n,Basis,un,SEP,PartlyGroundedElement,h,SUM(NodalDensity(1:n)*Basis(1:n)),rhow,sealevel)
!     SSAEffectiveFriction(Element,n,Basis,un,SEP,.TRUE.,h,SUM(NodalDensity(1:n)*Basis(1:n)),rhow,sealevel)
       END DO
      End IF

    END DO

    IF (pass == 2) THEN
      CALL SplitFEMSetOrigMesh(Solver)
      IF (ASSOCIATED(strbasemag)) THEN
        ! area weighted mean over the ice covered part of the cut element
        DO t=1,SIZE(SplitSum)
          IF (SplitArea(t) <= 0._dp) CYCLE
          i = strbasemag % Perm(PostOrigMesh % Elements(t) % ElementIndex)
          IF (i > 0) strbasemag % Values(i) = SplitSum(t) / SplitArea(t)
        END DO
      END IF
      DEALLOCATE(SplitSum, SplitArea)
    END IF
  END DO
  END IF


  ! scale the results if a given limit is given... use with care?
  UnLimit = ListGetConstReal(SolverParams,'velocity norm limit',GotIt)
  IF (GotIt) THEN
    DO i=1,Solver%Mesh%NumberOfNodes
      un=0._dp
      DO j=1,STDOFs
        un=un+VariableValues(STDOFs*(i-1)+j)**2
      END DO
      un=SQRT(un)
      IF (un > 0._dp) THEN
        un_max=UnLimit/un
        IF (un_max < 1.0_dp) THEN
          DO j=1,STDOFs
            VariableValues(STDOFs*(i-1)+j)=VariableValues(STDOFs*(i-1)+j)*un_max
          END DO
        END IF
      END IF
    END DO
  END IF

  CALL DefaultFinish()
  
!!! reset Model Dimension to dim
  IF (DIM == (STDOFs+1)) CurrentModel % Dimension = DIM

  
CONTAINS
  !------------------------------------------------------------------------------------------
  ! Lagged strain rate at the nodes of an element, only where the front has advanced over it
  ! since the last timestep. Cut points interpolate it along their edge.
  !------------------------------------------------------------------------------------------
  FUNCTION GetLaggedStrainRate( Indexes, n ) RESULT( Got )
    INTEGER :: Indexes(:), n
    LOGICAL :: Got
    INTEGER :: i, j, ia, ib
    REAL(KIND=dp) :: r

    Got = .FALSE.
    IF( ANY( Indexes(1:n) <= 0 ) ) RETURN
    DO i=1,n
      IF( SplitFEMNewlyCovered( Solver % Mesh, nnOrig, Indexes(i) ) ) EXIT
    END DO
    IF( i > n ) RETURN

    DO i=1,n
      j = Indexes(i)
      IF( j <= 0 ) RETURN
      IF( j <= nnOrig ) THEN
        IF( ESol % Perm(j) == 0 ) RETURN
        LagE(i) = ESol % Values(ESol % Perm(j))
      ELSE
        ia = Solver % Mesh % Edges(j-nnOrig) % NodeIndexes(1)
        ib = Solver % Mesh % Edges(j-nnOrig) % NodeIndexes(2)
        IF( ESol % Perm(ia) == 0 .OR. ESol % Perm(ib) == 0 ) RETURN
        r = Model % CutInterp(j-nnOrig)
        LagE(i) = r * ESol % Values(ESol % Perm(ia)) + (1-r) * ESol % Values(ESol % Perm(ib))
      END IF
    END DO
    Got = ALL( LagE(1:n) > 0.0_dp )
  END FUNCTION GetLaggedStrainRate

  !------------------------------------------------------------------------------------------
  ! Save the converged strain rate at the nodes, area weighted over the elements and
  ! the ice covered SplitFEM pieces.
  !------------------------------------------------------------------------------------------
  SUBROUTINE SaveStrainRate()
    REAL(KIND=dp), ALLOCATABLE :: EAcc(:), EW(:)
    REAL(KIND=dp) :: EeEl, AEl
    INTEGER :: i, j, t, n, pass

    ALLOCATE( EAcc(nnOrig), EW(nnOrig) )
    EAcc = 0.0_dp
    EW = 0.0_dp
    DO pass=1,2
      IF( pass == 2 ) THEN
        IF( .NOT. (Solver % SplitFEM .AND. Solver % SplitFEMActive) ) EXIT
        CALL SplitFEMSetAddMesh(Solver)
      END IF
      DO t=1,Solver % NumberOfActiveElements
        Element => GetActiveElement(t)
        n = GetElementNOFNodes()
        NodeIndexes => Element % NodeIndexes
        ElementNodes % x(1:n) = Solver % Mesh % Nodes % x(NodeIndexes)
        ElementNodes % y(1:n) = Solver % Mesh % Nodes % y(NodeIndexes)
        ElementNodes % z(1:n) = 0.0_dp
        NodalU(1:n) = VeloSol % Values(STDOFs*(VeloSol % Perm(NodeIndexes(1:n))-1)+1)
        NodalV(1:n) = VeloSol % Values(STDOFs*(VeloSol % Perm(NodeIndexes(1:n))-1)+2)
        CALL ElementStrainRate( Element, n, ElementNodes, NodalU, NodalV, EeEl, AEl )
        DO i=1,n
          j = NodeIndexes(i)
          IF( j > nnOrig ) CYCLE
          EAcc(j) = EAcc(j) + EeEl * AEl
          EW(j) = EW(j) + AEl
        END DO
      END DO
      IF( pass == 2 ) CALL SplitFEMSetOrigMesh(Solver)
    END DO
    DO j=1,nnOrig
      IF( EW(j) > 0.0_dp .AND. ESol % Perm(j) > 0 ) ESol % Values(ESol % Perm(j)) = EAcc(j) / EW(j)
    END DO
    DEALLOCATE( EAcc, EW )
  END SUBROUTINE SaveStrainRate

  !------------------------------------------------------------------------------------------
  ! Element mean of the strain rate invariant Ee used in LocalMatrixUVSSA, and the element area.
  !------------------------------------------------------------------------------------------
  SUBROUTINE ElementStrainRate( Element, n, Nodes, LU, LV, EeEl, AEl )
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n
    TYPE(Nodes_t) :: Nodes
    REAL(KIND=dp) :: LU(:), LV(:), EeEl, AEl
    TYPE(GaussIntegrationPoints_t) :: IPs
    REAL(KIND=dp) :: B(n), dB(n,3), dJ, ex, ey, ez, exy
    LOGICAL :: st
    INTEGER :: k

    IPs = GaussPoints( Element )
    EeEl = 0.0_dp
    AEl = 0.0_dp
    DO k=1,IPs % n
      st = ElementInfo( Element, Nodes, IPs % U(k), IPs % V(k), IPs % W(k), dJ, B, dB )
      ex = SUM(LU(1:n)*dB(1:n,1))
      ey = SUM(LV(1:n)*dB(1:n,2))
      ez = -ex-ey
      exy = 0.5_dp*(SUM(LU(1:n)*dB(1:n,2)) + SUM(LV(1:n)*dB(1:n,1)))
      EeEl = EeEl + (0.5_dp*(ex*ex+ey*ey+ez*ez) + exy*exy) * dJ * IPs % s(k)
      AEl = AEl + dJ * IPs % s(k)
    END DO
    IF( AEl > 0.0_dp ) EeEl = EeEl / AEl
  END SUBROUTINE ElementStrainRate

  !------------------------------------------------------------------------------------------
  ! SplitFEM: Zs and Zb are only known at the mesh nodes. For the nodes on the front get them
  ! from the thickness there: the previous one, or the one that was solved in this timestep.
  !------------------------------------------------------------------------------------------
  SUBROUTINE SplitFEMFlotation( Elem )
    TYPE(Element_t), POINTER :: Elem
    REAL(KIND=dp) :: Bed(Elem % TYPE % NumberOfNodes), H
    INTEGER :: i, k

    IF( ALL( Elem % NodeIndexes <= Solver % Mesh % NumberOfNodes ) ) RETURN

    Bed = -HUGE(H)
    IF( ASSOCIATED(BedSol) ) CALL GetLocalSolution( Bed, UElement=Elem, UVariable=BedSol )

    DO i=1,Elem % TYPE % NumberOfNodes
      IF( Elem % NodeIndexes(i) <= Solver % Mesh % NumberOfNodes ) CYCLE
      k = HSol % Perm( Elem % NodeIndexes(i) )
      IF( HSol % Solver % SplitFEMActive ) THEN
        H = HSol % Values(k)
      ELSE
        H = HSol % PrevValues(k,1)
      END IF
      NodalZb(i) = MAX( Bed(i), sealevel - H * NodalDensity(i) / rhow )
      NodalZs(i) = NodalZb(i) + H
    END DO
  END SUBROUTINE SplitFEMFlotation


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !  bulk rigidity matrix
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  SUBROUTINE LocalMatrixUVSSA(  STIFF, FORCE, Element, n, Nodes, gravity, &
       Density, Viscosity, LocalZb, LocalZs, LocalU, LocalV, &
       SEP,rhow, &
       cm, MinSRInv, MinH, STDOFs , Newton, LagE )
    !------------------------------------------------------------------------------
    REAL(KIND=dp), OPTIONAL :: LagE(:)
    REAL(KIND=dp) :: STIFF(:,:), FORCE(:), gravity(:), Density(:), &
         Viscosity(:), LocalZb(:), LocalZs(:), &
         LocalU(:), LocalV(:)
    LOGICAL :: SEP,PartlyGroundedElement
    REAL(KIND=dp) :: rhow
    INTEGER :: n, cp , STDOFs
    REAL(KIND=dp) :: cm
    TYPE(Element_t), POINTER :: Element
    LOGICAL :: Newton
    !------------------------------------------------------------------------------
    TYPE(Variable_t),POINTER :: GMSol
    REAL(KIND=dp) :: NodalGM(n)
    REAL(KIND=dp) :: Basis(n), dBasisdx(n,3), ddBasisddx(n,3,3), detJ 
    REAL(KIND=dp) :: g, rho, eta, h, dhdx, dhdy , muder
    REAL(KIND=dp) :: Velo(2), ub
    REAL(KIND=dp) :: gradS(2), A(2,2), StrainA(2,2), StrainB(2,2), Exx, Eyy, Exy, Ezz, Ee, MinSRInv ,MinH                           
    REAL(KIND=dp) :: Jac(2*n,2*n), SOL(2*n), Slip, Slip2
    LOGICAL :: Stat, NewtonLin
    INTEGER :: i, j, t, p, q , dim
    TYPE(GaussIntegrationPoints_t) :: IP
    CHARACTER(LEN=MAX_NAME_LEN) :: MaskName
    TYPE(ValueList_t), POINTER :: Constants

    TYPE(Nodes_t) :: Nodes
    !------------------------------------------------------------------------------
    dim = CoordinateSystemDimension()

    STIFF = 0.0_dp
    FORCE = 0.0_dp
    Jac = 0.0_dp

    ! Use Newton Linearisation
    NewtonLin = (Newton.AND.(cm /= 1.0_dp))

    PartlyGroundedElement = .FALSE.
    IF (SEP) THEN
     IF( GLnIP == 0 ) THEN
       IP = GaussPointsAdapt( Element, Solver)
     ELSE
       Constants => GetConstants()
       MaskName = ListGetString(Constants,'Grounded Mask Variable Name',UnFoundFatal=.FALSE.,DefValue='GroundedMask')
       GMSol => VariableGet( CurrentModel % Variables, MaskName, UnFoundFatal=.TRUE. )
       CALL GetLocalSolution( NodalGM,UElement=Element,UVariable=GMSol)
       PartlyGroundedElement=(ANY(NodalGM(1:n).GE.0._dp).AND.ANY(NodalGM(1:n).LT.0._dp))
       IF (PartlyGroundedElement) THEN
          IP = GaussPoints( Element , np=GLnIP )
       ELSE
          IP = GaussPoints( Element )
       ENDIF
     ENDIF
   ELSE
     IP = GaussPoints( Element )
   ENDIF

    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
           IP % W(t),  detJ, Basis, dBasisdx, ddBasisddx, .FALSE. )

      ! Needed Integration Point value

      g = ABS(SUM( Gravity(1:n) * Basis(1:n) ))
      rho = SUM( Density(1:n) * Basis(1:n) )
      eta = SUM( Viscosity(1:n) * Basis(1:n) )
      gradS = 0.0_dp
      gradS(1) = SUM( LocalZs(1:n) * dBasisdx(1:n,1) )
      IF (STDOFs == 2) gradS(2) = SUM( LocalZs(1:n) * dBasisdx(1:n,2) )
      h = SUM( (LocalZs(1:n)-LocalZb(1:n)) * Basis(1:n) )
      h=max(h,MinH)

      Velo = 0.0_dp
      Velo(1) = SUM(LocalU(1:n) * Basis(1:n))
      IF (STDOFs == 2) Velo(2) = SUM(LocalV(1:n) * Basis(1:n))
      ub = SQRT(Velo(1)*Velo(1)+Velo(2)*Velo(2))
      Slip=SSAEffectiveFriction(Element,n,Basis,ub,SEP,PartlyGroundedElement,h,rho,rhow,sealevel,Slip2)

      !------------------------------------------------------------------------------
      ! In the non-linear case, effective viscosity       
      IF (cm /= 1.0_dp) THEN
        Exx = SUM(LocalU(1:n)*dBasisdx(1:n,1))
        Eyy = 0.0_dp
        Exy = 0.0_dp
        IF (STDOFs == 2) THEN
          Eyy = SUM(LocalV(1:n)*dBasisdx(1:n,2))
          Ezz = -Exx - Eyy
          Exy = SUM(LocalU(1:n)*dBasisdx(1:n,2))
          Exy = 0.5_dp*(Exy + SUM(LocalV(1:n)*dBasisdx(1:n,1)))
          Ee = 0.5_dp*(Exx*Exx + Eyy*Eyy + Ezz*Ezz) + Exy*Exy
        ELSE
          Ee = Exx*Exx
        END IF

        ! use last timestep's strain rate if present
        IF( PRESENT(LagE) ) Ee = SUM( LagE(1:n) * Basis(1:n) )

        muder = eta * 0.5_dp * (2.0_dp**cm) * ((cm-1.0_dp)/2.0_dp) *  Ee**((cm-1.0_dp)/2.0_dp - 1.0_dp)
        IF (sqrt(Ee) < MinSRInv) THEN
          Ee = MinSRInv*MinSRInv
          muder = 0.0_dp
        END IF
        eta = eta * 0.5_dp * (2.0_dp**cm) * Ee**((cm-1.0_dp)/2.0_dp)
      END IF

      StrainA=0.0_dp
      StrainB=0.0_dp
      IF (NewtonLin) THEN
        StrainA(1,1)=SUM(2.0_dp*dBasisdx(1:n,1)*LocalU(1:n))

        IF (STDOFs == 2) THEN
          StrainB(1,1)=SUM(0.5_dp*dBasisdx(1:n,2)*LocalU(1:n))

          StrainA(1,2)=SUM(dBasisdx(1:n,2)*LocalV(1:n))
          StrainB(1,2)=SUM(0.5_dp*dBasisdx(1:n,1)*LocalV(1:n))

          StrainA(2,1)=SUM(dBasisdx(1:n,1)*LocalU(1:n))
          StrainB(2,1)=SUM(0.5_dp*dBasisdx(1:n,2)*LocalU(1:n))

          StrainA(2,2)=SUM(2.0_dp*dBasisdx(1:n,2)*LocalV(1:n))
          StrainB(2,2)=SUM(0.5_dp*dBasisdx(1:n,1)*LocalV(1:n))
        END IF
      END IF

      A = 0.0_dp
      DO p=1,n
        DO q=1,n
          A(1,1) = 2.0_dp*dBasisdx(q,1)*dBasisdx(p,1)  
          IF (STDOFs == 2) THEN
            A(1,1) = A(1,1) + 0.5_dp*dBasisdx(q,2)*dBasisdx(p,2)
            A(1,2) = dBasisdx(q,2)*dBasisdx(p,1) + &
                 0.5_dp*dBasisdx(q,1)*dBasisdx(p,2)
            A(2,1) = dBasisdx(q,1)*dBasisdx(p,2) + &
                 0.5_dp*dBasisdx(q,2)*dBasisdx(p,1)
            A(2,2) = 2.0*dBasisdx(q,2)*dBasisdx(p,2) +&
                 0.5_dp*dBasisdx(q,1)*dBasisdx(p,1)  
          END IF
          A = 2.0_dp * h * eta * A
          DO i=1,STDOFs
            STIFF((STDOFs)*(p-1)+i,(STDOFs)*(q-1)+i) = STIFF((STDOFs)*(p-1)+i,(STDOFs)*(q-1)+i) +&
                 Slip * Basis(q) * Basis(p) * IP % S(t) * detJ
            DO j=1,STDOFs
              STIFF((STDOFs)*(p-1)+i,(STDOFs)*(q-1)+j) = STIFF((STDOFs)*(p-1)+i,(STDOFs)*(q-1)+j) +& 
                   A(i,j) * IP % S(t) * detJ 
            END DO
          END DO

          IF (Newton.AND.(abs(Slip2) > 0._dp)) THEN
            DO i=1,STDOFs
              Do j=1,STDOFs
                STIFF((STDOFs)*(p-1)+i,(STDOFs)*(q-1)+j) = STIFF((STDOFs)*(p-1)+i,(STDOFs)*(q-1)+j) +&
                     Slip2 * Velo(i) * Velo(j) * Basis(q) * Basis(p) * IP % S(t) * detJ
              End do
            END DO
          END IF

          IF (NewtonLin) then
            IF (STDOFs == 1) THEN
              Jac((STDOFs)*(p-1)+1,(STDOFs)*(q-1)+1) = Jac((STDOFs)*(p-1)+1,(STDOFs)*(q-1)+1) +&
                   IP % S(t) * detJ * 2.0_dp * h * StrainA(1,1)*dBasisdx(p,1) * &
                   muder * 2.0_dp * Exx*dBasisdx(q,1) 
            ELSE IF (STDOFs == 2) THEN
              Jac((STDOFs)*(p-1)+1,(STDOFs)*(q-1)+1) = Jac((STDOFs)*(p-1)+1,(STDOFs)*(q-1)+1) +&
                   IP % S(t) * detJ * 2.0_dp * h * ((StrainA(1,1)+StrainA(1,2))*dBasisdx(p,1)+ &
                   (StrainB(1,1)+StrainB(1,2))*dBasisdx(p,2)) * muder *((2.0_dp*Exx+Eyy)*dBasisdx(q,1)+Exy*dBasisdx(q,2)) 

              Jac((STDOFs)*(p-1)+1,(STDOFs)*(q-1)+2) = Jac((STDOFs)*(p-1)+1,(STDOFs)*(q-1)+2) +&
                   IP % S(t) * detJ * 2.0_dp * h * ((StrainA(1,1)+StrainA(1,2))*dBasisdx(p,1)+ & 
                   (StrainB(1,1)+StrainB(1,2))*dBasisdx(p,2)) * muder *((2.0_dp*Eyy+Exx)*dBasisdx(q,2)+Exy*dBasisdx(q,1)) 

              Jac((STDOFs)*(p-1)+2,(STDOFs)*(q-1)+1) = Jac((STDOFs)*(p-1)+2,(STDOFs)*(q-1)+1) +&
                   IP % S(t) * detJ * 2.0_dp * h * ((StrainA(2,1)+StrainA(2,2))*dBasisdx(p,2)+ & 
                   (StrainB(2,1)+StrainB(2,2))*dBasisdx(p,1)) * muder *((2.0_dp*Exx+Eyy)*dBasisdx(q,1)+Exy*dBasisdx(q,2)) 

              Jac((STDOFs)*(p-1)+2,(STDOFs)*(q-1)+2) = Jac((STDOFs)*(p-1)+2,(STDOFs)*(q-1)+2) +&
                   IP % S(t) * detJ * 2.0_dp * h * ((StrainA(2,1)+StrainA(2,2))*dBasisdx(p,2)+ &
                   (StrainB(2,1)+StrainB(2,2))*dBasisdx(p,1)) * muder *((2.0_dp*Eyy+Exx)*dBasisdx(q,2)+Exy*dBasisdx(q,1)) 
            END IF
          END IF

        END DO

        DO i=1,STDOFs
          FORCE((STDOFs)*(p-1)+i) =   FORCE((STDOFs)*(p-1)+i) - &   
               rho*g*h*gradS(i) * IP % s(t) * detJ * Basis(p) 
        END DO

        IF (Newton.AND.(abs(Slip2) > 0._dp)) THEN
          DO i=1,STDOFs
            FORCE((STDOFs)*(p-1)+i) =   FORCE((STDOFs)*(p-1)+i) + &   
                 Slip2 * Velo(i) * ub * ub * IP % s(t) * detJ * Basis(p) 
          END DO
        END IF

      END DO
    END DO

    IF (NewtonLin) THEN
      SOL(1:STDOFs*n:STDOFs)=LocalU(1:n)
      IF (STDOFs == 2) SOL(2:STDOFs*n:STDOFs)=LocalV(1:n)

      STIFF(1:STDOFs*n,1:STDOFs*n) = STIFF(1:STDOFs*n,1:STDOFs*n) + &
           Jac(1:STDOFs*n,1:STDOFs*n)
      FORCE(1:STDOFs*n) = FORCE(1:STDOFs*n) + &
           MATMUL(Jac(1:STDOFs*n,1:STDOFs*n),SOL(1:STDOFs*n))
    END IF
    !------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixUVSSA
  !------------------------------------------------------------------------------

  !------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixBCSSA(  STIFF, FORCE, Element, n, ENodes, Density, & 
       Gravity, LocalZb, LocalZs, rhow, sealevel, MinH)
    !------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t) ::  ENodes
    REAL(KIND=dp) :: STIFF(:,:), FORCE(:),  density(:), Gravity(:), LocalZb(:),&
         LocalZs(:),rhow, sealevel, MinH
    INTEGER :: n
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(n),dBasisdx(n,3),ddBasisddx(n,3,3), &
         DetJ,Normal(3), rhoi, g, alpha, h, h_im,norm
    LOGICAL :: Stat
    INTEGER :: t, i
    TYPE(GaussIntegrationPoints_t) :: IP

    !------------------------------------------------------------------------------
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    ! The front force is a concentrated nodal force in 1D-SSA and
    ! a force distributed along a line in 2D-SSA    

    ! 1D-SSA Case : concentrated force at each nodes
    IF (STDOFs==1) THEN  !1D SSA but should be 2D problem (does elmer work in 1D?)
      DO i = 1, n
        g = ABS( Gravity(i) )
        rhoi = Density(i)
        h = LocalZs(i)-LocalZb(i) 
        h = max(h,MinH)
        h_im = max(0.0_dp,sealevel-LocalZb(i))
        alpha=0.5_dp * g * (rhoi * h*h - rhow * h_im*h_im)
        FORCE(i) = FORCE(i) + alpha
      END DO

      ! 2D-SSA Case : force distributed along the line       
      ! This will work in DIM=3D only if working with Extruded Mesh and Preserve
      ! Baseline as been set to True to keep the 1D-BC 
    ELSE IF (STDOFs==2) THEN

      IP = GaussPoints( Element )
      DO t=1,IP % n
        stat = ElementInfo( Element, ENodes, IP % U(t), IP % V(t), &
             IP % W(t),  detJ, Basis, dBasisdx, ddBasisddx, .FALSE. )

        g = ABS(SUM( Gravity(1:n) * Basis(1:n) ))
        rhoi = SUM( Density(1:n) * Basis(1:n) )
        h = SUM( (LocalZs(1:n)-LocalZb(1:n)) * Basis(1:n))
        h_im = max(0.0_dp , SUM( (sealevel-LocalZb(1:n)) * Basis(1:n)) )
        alpha=0.5_dp * g * (rhoi * h*h - rhow * h_im*h_im)

        ! Normal in the (x,y) plane
        Normal = NormalVector( Element, ENodes, IP % U(t), IP % V(t), .TRUE.)
        norm=SQRT(normal(1)*normal(1) +normal(2)*normal(2))
        Normal(1) = Normal(1)/norm
        Normal(2) = Normal(2)/norm

        DO p=1,n
          DO i=1,STDOFs
            FORCE(STDOFs*(p-1)+i) =   FORCE(STDOFs*(p-1)+i) +&   
                 alpha * Normal(i) * IP % s(t) * detJ * Basis(p) 
          END DO
        END DO
      END DO

    ELSE   

      CALL FATAL(SolverName,'Do not work for STDOFs <> 1 or 2')

    END IF
    !------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixBCSSA

  !------------------------------------------------------------------------------
END SUBROUTINE SSABasalSolver
!------------------------------------------------------------------------------

! *****************************************************************************
!>   Compute the depth integrated viscosity = sum_zb^zs eta dz
!>     and the depth integrated density = sum_zb^zs rho dz
SUBROUTINE GetMeanValueSolver( Model,Solver,dt,TransientSimulation )
  !------------------------------------------------------------------------------
  !******************************************************************************
  !
  !
  !  ARGUMENTS:
  !
  !  TYPE(Model_t) :: Model,  
  !     INPUT: All model information (mesh, materials, BCs, etc...)
  !
  !  TYPE(Solver_t) :: Solver
  !     INPUT: Linear & nonlinear equation solver options
  !
  !  REAL(KIND=dp) :: dt,
  !     INPUT: Timestep size for time dependent simulations
  !
  !  LOGICAL :: TransientSimulation
  !     INPUT: Steady state or transient simulation
  !
  !******************************************************************************
  USE DefUtils

  IMPLICIT NONE
  !------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model

  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
  !------------------------------------------------------------------------------
  ! Local variables
  !------------------------------------------------------------------------------
  TYPE(Element_t),POINTER :: CurrentElement, Element, ParentElement, &
       BoundaryElement
  TYPE(Matrix_t),POINTER  :: StiffMatrix
  TYPE(ValueList_t), POINTER :: SolverParams, BodyForce, Material
  TYPE(Variable_t), POINTER :: PointerToVariable, IntViscoSol, IntDensSol,&
       DepthSol  

  LOGICAL :: AllocationsDone = .FALSE., Found,UnFoundFatal=.TRUE.

  INTEGER :: i, n, m, t, istat, DIM, COMP, other_body_id   
  INTEGER, POINTER :: Permutation(:), NodeIndexes(:), IntViscoPerm(:),&
       IntDensPerm(:), DepthPerm(:) 

  REAL(KIND=dp), POINTER :: ForceVector(:)
  REAL(KIND=dp), POINTER :: VariableValues(:), IntVisco(:), IntDens(:), Depth(:)
  REAL(KIND=dp) :: Norm, cn, dd 

  REAL(KIND=dp), ALLOCATABLE :: STIFF(:,:), LOAD(:), FORCE(:), &
       NodalVar(:) 

  CHARACTER(*), PARAMETER :: SolverName = 'SSASolver-IntValue'

  SAVE STIFF, LOAD, FORCE, AllocationsDone, DIM, NodalVar
  
  !------------------------------------------------------------------------------
  PointerToVariable => Solver % Variable
  Permutation  => PointerToVariable % Perm
  VariableValues => PointerToVariable % Values

  IntViscoSol => VariableGet( Solver % Mesh % Variables, 'Mean Viscosity',UnFoundFatal=UnFoundFatal)
  IntVisco => IntViscoSol % Values
  IntViscoPerm => IntViscoSol % Perm

  IntDensSol => VariableGet( Solver % Mesh % Variables, 'Mean Density',UnFoundFatal=UnFoundFatal)
  IntDens => IntDensSol % Values
  IntDensPerm => IntDensSol % Perm

  DepthSol => VariableGet( Solver % Mesh % Variables, 'Depth',UnFoundFatal=UnFoundFatal)
  Depth => DepthSol % Values
  DepthPerm => DepthSol % Perm

  !--------------------------------------------------------------
  !Allocate some permanent storage, this is done first time only:
  !--------------------------------------------------------------
  IF ( (.NOT. AllocationsDone) .OR. Solver % Mesh % Changed  ) THEN
    N = Solver % Mesh % MaxElementNodes ! just big enough for elemental arrays
    M = Model % Mesh % NumberOfNodes
    IF (AllocationsDone) DEALLOCATE(FORCE, LOAD, STIFF, NodalVar) 

    ALLOCATE( FORCE(N), LOAD(N), STIFF(N,N), NodalVar(N), &
         STAT=istat )
    IF ( istat /= 0 ) THEN
      CALL Fatal( SolverName, 'Memory allocation error.' )
    END IF
    AllocationsDone = .TRUE.
    CALL INFO( SolverName, 'Memory allocation done.',Level=5 )
  END IF

  StiffMatrix => Solver % Matrix
  ForceVector => StiffMatrix % RHS

  ! Loop for viscosity and density
  DO COMP=1, 2
    ! No non-linear iteration, no time dependency  
    VariableValues = 0.0_dp
    Norm = Solver % Variable % Norm

    !Initialize the system and do the assembly:
    !------------------------------------------
    CALL DefaultInitialize()
    ! bulk assembly
    DO t=1,Solver % NumberOfActiveElements
      Element => GetActiveElement(t)
      IF (ParEnv % myPe  /=  Element % partIndex) CYCLE
      n = GetElementNOFNodes()

      NodeIndexes => Element % NodeIndexes
      Material => GetMaterial(Element)

      IF (COMP==1) THEN
        ! Read the Viscosity eta, 
        ! Same definition as NS Solver in Elmer - n=1/m , A = 1/ (2 eta^n) 
        NodalVar(1:n) = ListGetReal( &
             Material, 'Viscosity', n, NodeIndexes, Found )
      ELSE IF (COMP==2) THEN
        NodalVar(1:n) = ListGetReal( &
             Material, 'Density', n, NodeIndexes, Found )
      END IF

      CALL LocalMatrix (  STIFF, FORCE, Element, n, NodalVar )
      CALL DefaultUpdateEquations( STIFF, FORCE )
    END DO

    ! Neumann conditions 
    DO t=1,Solver % Mesh % NUmberOfBoundaryElements
      BoundaryElement => GetBoundaryElement(t)
      IF ( GetElementFamily() == 1 ) CYCLE
      NodeIndexes => BoundaryElement % NodeIndexes
      IF (ParEnv % myPe  /=  BoundaryElement % partIndex) CYCLE
      n = GetElementNOFNodes()

      ! Find the Parent element     
      other_body_id = BoundaryElement % BoundaryInfo % outbody
      IF (other_body_id < 1) THEN ! only one body in calculation
        ParentElement => BoundaryElement % BoundaryInfo % Right
        IF ( .NOT. ASSOCIATED(ParentElement) ) ParentElement => BoundaryElement % BoundaryInfo % Left
      ELSE ! we are dealing with a body-body boundary and assume that the normal is pointing outwards
        ParentElement => BoundaryElement % BoundaryInfo % Right
        IF (ParentElement % BodyId == other_body_id) ParentElement => BoundaryElement % BoundaryInfo % Left
      END IF

      Material => GetMaterial(ParentElement)

      IF (COMP==1) THEN
        ! Read the Viscosity eta, 
        ! Same definition as NS Solver in Elmer - n=1/m , A = 1/ (2 eta^n) 
        NodalVar = 0.0D0
        NodalVar(1:n) = ListGetReal( &
             Material, 'Viscosity', n, NodeIndexes, Found )
      ELSE IF (COMP==2) THEN
        NodalVar = 0.0D0
        NodalVar(1:n) = ListGetReal( &
             Material, 'Density', n, NodeIndexes, Found )
      END IF
      CALL LocalMatrixBC(  STIFF, FORCE, BoundaryElement, n, NodalVar)
      CALL DefaultUpdateEquations( STIFF, FORCE )
    END DO

    CALL DefaultFinishAssembly()
    ! Dirichlet 
    IF (COMP==1) THEN
      CALL SetDirichletBoundaries( Model, StiffMatrix, ForceVector, &
           'Mean Viscosity', 1,1, Permutation )
    ELSE
      CALL SetDirichletBoundaries( Model, StiffMatrix, ForceVector, &
           'Mean Density', 1,1, Permutation )
    END IF
    Norm = DefaultSolve()

    ! Save the solution on the right variable
    IF (COMP==1) THEN
      DO i = 1, Model % Mesh % NumberOfNodes
        IF (IntViscoPerm(i)>0) THEN
          IntVisco(IntViscoPerm(i)) = VariableValues(Permutation(i)) 
          IF (Depth(DepthPerm(i))>0.0_dp) IntVisco(IntViscoPerm(i)) = &
               IntVisco(IntViscoPerm(i)) / Depth(DepthPerm(i))
        END IF
      END DO
    ELSE IF (COMP==2) THEN
      DO i = 1, Model % Mesh % NumberOfNodes
        IF (IntDensPerm(i)>0) THEN
          IntDens(IntDensPerm(i)) = VariableValues(Permutation(i)) 
          IF (Depth(DepthPerm(i))>0.0_dp) IntDens(IntDensPerm(i)) = &
               IntDens(IntDensPerm(i)) / Depth(DepthPerm(i))
        END IF
      END DO
    END IF

  END DO !COMP


CONTAINS

  !------------------------------------------------------------------------------
  SUBROUTINE LocalMatrix(  STIFF, FORCE, Element, n, var)
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: STIFF(:,:), FORCE(:), var(:)
    INTEGER :: n
    TYPE(Element_t), POINTER :: Element
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(n), dBasisdx(n,3), ddBasisddx(n,3,3), detJ, grad
    LOGICAL :: Stat
    INTEGER :: t, p,q ,dim
    TYPE(GaussIntegrationPoints_t) :: IP

    TYPE(Nodes_t) :: Nodes
    SAVE Nodes
    !------------------------------------------------------------------------------
    CALL GetElementNodes( Nodes )
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    dim = CoordinateSystemDimension()

    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
           IP % W(t),  detJ, Basis, dBasisdx, ddBasisddx, .FALSE. )

      grad  = SUM( var(1:n) * dBasisdx(1:n,dim) )
      FORCE(1:n) = FORCE(1:n) + grad * IP % s(t) * DetJ  * Basis(1:n)

      DO p=1,n
        DO q=1,n
          STIFF(p,q) = STIFF(p,q) + IP % S(t) * detJ * dBasisdx(q,dim)*dBasisdx(p,dim)
        END DO
      END DO
    END DO

    !------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrix
  !------------------------------------------------------------------------------

  !------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixBC(  STIFF, FORCE, Element, n, var ) 
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: STIFF(:,:), FORCE(:), var(:)
    INTEGER :: n
    TYPE(Element_t), POINTER :: Element
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(n),dBasisdx(n,3),ddBasisddx(n,3,3), &
         DetJ,Normal(3), eta, grad 
    LOGICAL :: Stat
    INTEGER :: t, dim
    TYPE(GaussIntegrationPoints_t) :: IP

    TYPE(Nodes_t) :: Nodes
    SAVE Nodes
    !------------------------------------------------------------------------------
    CALL GetElementNodes( Nodes )
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    dim = CoordinateSystemDimension()

    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
           IP % W(t),  detJ, Basis, dBasisdx, ddBasisddx, .FALSE. )

      grad  = SUM( var(1:n) * Basis(1:n) )

      Normal = NormalVector( Element, Nodes, IP % U(t), IP % V(t), .TRUE.)
      FORCE(1:n) = FORCE(1:n) - grad * IP % s(t) * DetJ * Normal(dim) * Basis(1:n)
    END DO
    !------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixBC
  !------------------------------------------------------------------------------
END SUBROUTINE GetMeanValueSolver
!------------------------------------------------------------------------------




! *****************************************************************************
SUBROUTINE SSASolver( Model,Solver,dt,TransientSimulation )
!DEC$ATTRIBUTES DLLEXPORT :: SSASolver
!------------------------------------------------------------------------------
!******************************************************************************
!
!  Export vertically the SSABasal Velocity (given as a Dirichlet Boundary condition)
!  Compute also the vertical SSAvelocity and the cryostatic pressure
!  If SSA Coupling = Logical True, then coupled the found SSA solution
!   (SSAmask = -1) to the FS solution (SSAmask = 1)
!   and FS solution also where SSAmask = 0 (interface),
!   using w_FS as Dirichlet BC for w_SSA.
!   NOTE: may be discontinuous in coupled vertical velocity since incompressibility only gives dw/dz
!   for w_SSA, so only known up to a constant. Therefore w_SSA cannot be used to update
!   the surface (with FreeSurfSolver), use ThicknessSolver and impose floatation criterium
!
!  ARGUMENTS:
!
!  TYPE(Model_t) :: Model,  
!     INPUT: All model information (mesh, materials, BCs, etc...)
!
!  TYPE(Solver_t) :: Solver
!     INPUT: Linear & nonlinear equation solver options
!
!  REAL(KIND=dp) :: dt,
!     INPUT: Timestep size for time dependent simulations
!
!  LOGICAL :: TransientSimulation
!     INPUT: Steady state or transient simulation
!
!******************************************************************************
!> Updates vertical velocity from horizontal SSA solution
  
  USE DefUtils
  USE SolverUtils !necessary for SetSinglePoint

  IMPLICIT NONE
  !------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model

  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
  !------------------------------------------------------------------------------
  ! Local variables
  !------------------------------------------------------------------------------
  TYPE(Element_t),POINTER :: CurrentElement, Element
  TYPE(Matrix_t),POINTER  :: StiffMatrix
  TYPE(ValueList_t), POINTER :: SolverParams, BodyForce, Material
  TYPE(Variable_t), POINTER :: PointerToVariable, Grad1Sol, Grad2Sol, &
       DepthSol, VeloSol, MaskSol, CoupledSol

  LOGICAL :: AllocationsDone = .FALSE., Found,UnFoundFatal=.TRUE., GotIt, &
       SSACoupling

  INTEGER :: i, j, n, m, t, istat, DIM, p, Indexes(128), COMP
  INTEGER, POINTER :: Permutation(:), VeloPerm(:), &
       DepthPerm(:), GradSurface1Perm(:), GradSurface2Perm(:), &
       NodeIndexes(:), MaskPerm(:), CoupledPerm(:)

  REAL(KIND=dp), POINTER :: ForceVector(:)
  REAL(KIND=dp), POINTER :: VariableValues(:), Depth(:), GradSurface1(:), &
       GradSurface2(:), Velocity(:), PrevVelo(:,:), Mask(:), Coupled(:)
  REAL(KIND=dp) :: Norm, cn, dd

  REAL(KIND=dp), ALLOCATABLE :: STIFF(:,:), LOAD(:), FORCE(:), &
       NodalGravity(:), NodalDensity(:), &
       NodalDepth(:), NodalSurfGrad1(:), NodalSurfGrad2(:), &
       NodalU(:), NodalV(:)


  !added for glueing, remove all timing if complains, not interesting now
  !REAL(KIND=dp) :: gluetime, CPUTime
  INTEGER :: NSDOFs
  INTEGER, POINTER :: FlowPerm(:)
  TYPE(Variable_t), POINTER :: FlowSol
  REAL(KIND=dp), POINTER :: FlowSolution(:)

  CHARACTER(LEN=MAX_NAME_LEN) :: FreeSurfGradName, MaskName, FSName
  CHARACTER(*), PARAMETER :: SolverName = 'SSASolver'


  SAVE STIFF, LOAD, FORCE, AllocationsDone, DIM
  SAVE NodalGravity, NodalDensity, &
       NodalDepth, NodalSurfGrad1, NodalSurfGrad2, &
       NodalU, NodalV
  !------------------------------------------------------------------------------
  PointerToVariable => Solver % Variable
  Permutation  => PointerToVariable % Perm
  VariableValues => PointerToVariable % Values
  !------------------------------------------------------------------------------
  !    Get variables needed for solution
  !------------------------------------------------------------------------------
  DIM = CoordinateSystemDimension()

  SolverParams => GetSolverParams()

  SSACoupling = GetLogical(SolverParams, 'SSA Coupling', GotIt)
  IF (.NOT.GotIt .OR. .NOT.SSACoupling) THEN
    SSACoupling = .FALSE.
    CALL INFO(SolverName,'No FS - SSA coupling',Level=4)
  ELSE
    CALL INFO(SolverName,'FS - SSA coupling active',Level=1)
  END IF


  VeloSol => VariableGet( Solver % Mesh % Variables, 'SSAFlow',UnFoundFatal=UnFoundFatal)
  Velocity => VeloSol % Values
  VeloPerm => VeloSol % Perm
  PrevVelo => veloSol % PrevValues

  IF (SSACoupling) THEN
    CoupledSol => VariableGet( Solver % Mesh % Variables, 'CoupledFlow',UnFoundFatal=UnFoundFatal)
    Coupled => CoupledSol % Values
    CoupledPerm => CoupledSol % Perm
  END IF

  DepthSol => VariableGet( Solver % Mesh % Variables, 'Depth',UnFoundFatal=UnFoundFatal)
  Depth => DepthSol % Values
  DepthPerm => DepthSol % Perm


  FreeSurfGradName = GetString(SolverParams, 'Free Surface Grad 1 name', GotIt)
  IF (GotIt) THEN
    CALL INFO(SolverName, 'Free Surface Grad 1 name found', level=8)
    Grad1Sol => VariableGet(Model % Mesh % Variables, FreeSurfGradName,UnFoundFatal=UnFoundFatal)
  ELSE
    !original implementation
    Grad1Sol => VariableGet( Solver % Mesh % Variables, 'FreeSurfGrad1',UnFoundFatal=UnFoundFatal)
  END IF
  GradSurface1 => Grad1Sol % Values
  GradSurface1Perm => Grad1Sol % Perm

  IF (dim > 2) THEN
    FreeSurfGradName = GetString(SolverParams, 'Free Surface Grad 2 name', GotIt)
    IF (GotIt) THEN
      CALL INFO(SolverName, 'Free Surface Grad 2 name found', level=8)
      Grad2Sol => VariableGet(Model % Mesh % Variables, FreeSurfGradName,UnFoundFatal=UnFoundFatal)
    ELSE
      !original implementation
      Grad2Sol => VariableGet( Solver % Mesh % Variables, 'FreeSurfGrad2',UnFoundFatal=UnFoundFatal)
    END IF
    GradSurface2 => Grad2Sol % Values
    GradSurface2Perm => Grad2Sol % Perm
  END IF

  !>>>> start coupling added by eef
  ! mask value geq 0: use FS, mask value -1; compute w_ssa, p_ssa and glue to fs
  IF (SSACoupling) THEN
    MaskName = GetString(SolverParams, 'Mask name', GotIt)
    IF (GotIt) THEN
      CALL info(SolverName, 'Mask found', level=8)
      MaskSol => VariableGet(Model % Mesh % Variables, MaskName,UnFoundFatal=UnFoundFatal)
      Mask => MaskSol % Values
      MaskPerm => MaskSol % Perm 
    ELSE
      print *, 'Warning: mask not found'
    END IF

    FSName = GetString(SolverParams, 'Full Stokes name', GotIt)
    IF (GotIt) THEN
      CALL info(SolverName, 'FS name found', level=8)
      FlowSol => VariableGet(Model % Mesh % Variables, FSName,UnFoundFatal=.FALSE.)
    ELSE
      CALL info(SolverName, 'Warning: FS name not found',level=3)
      FlowSol => VariableGet(Model % Mesh % Variables, 'Flow Solution',UnFoundFatal=UnFoundFatal)
      !take Flow Solution as default!
    END IF
    NSDOFs = FlowSol % DOFs
    FlowPerm => FlowSol % Perm
    FlowSolution  => FlowSol % Values
  END IF

  !--------------------------------------------------------------
  !Allocate some permanent storage, this is done first time only:
  !--------------------------------------------------------------
  IF ( (.NOT. AllocationsDone) .OR. Solver % Mesh % Changed  ) THEN
    N = Solver % Mesh % MaxElementNodes ! just big enough for elemental arrays
    M = Model % Mesh % NumberOfNodes
    IF (AllocationsDone) DEALLOCATE(FORCE, LOAD, STIFF, NodalGravity, &
         NodalDensity, NodalDepth, &
         NodalSurfGrad1, NodalSurfGrad2, NodalU, NodalV)

    ALLOCATE( FORCE(N), LOAD(N), STIFF(N,N), &
         NodalGravity(N), NodalDensity(N), &
         NodalDepth(N), NodalSurfGrad1(N), NodalSurfGrad2(N), &
         NodalU(N), NodalV(N), STAT=istat )
    IF ( istat /= 0 ) THEN
      CALL Fatal( SolverName, 'Memory allocation error.' )
    END IF


    AllocationsDone = .TRUE.
    CALL INFO( SolverName, 'Memory allocation done.',Level=10 )
  END IF



  StiffMatrix => Solver % Matrix
  ForceVector => StiffMatrix % RHS

  ! Loop over the velocity components and pressure
  ! If DIM = 2 u, w, p
  ! If DIM = 3 u, v, w, p
  !-----------------------------------------------
  DO  COMP = 1, DIM +1 !temporary hack since problem with pressureDIM+1

    ! No non-linear iteration, no time dependency
    VariableValues = 0.0_dp
    Norm = Solver % Variable % Norm

    !Initialize the system and do the assembly:
    !------------------------------------------
    CALL DefaultInitialize()
    ! bulk assembly
    DO t=1,Solver % NumberOfActiveElements
      Element => GetActiveElement(t)
      !below for testing purpose, having problems with setting passive!
      IF (ParEnv % myPe  /=  Element % partIndex) CYCLE
      n = GetElementNOFNodes()

      NodeIndexes => Element % NodeIndexes

      ! Read the gravity in the Body Force Section
      BodyForce => GetBodyForce()
      NodalGravity = 0.0_dp
      IF ( ASSOCIATED( BodyForce ) ) THEN
        IF (DIM==2) THEN
          NodalGravity(1:n) = ListGetReal( &
               BodyForce, 'Flow BodyForce 2', n, NodeIndexes, Found)
        ELSE
          NodalGravity(1:n) = ListGetReal( &
               BodyForce, 'Flow BodyForce 3', n, NodeIndexes, Found)
        END IF
      END IF

      ! Read the Viscosity eta, density, and exponent m in Material Section
      ! Same definition as NS Solver in Elmer - n=1/m , A = 1/ (2 eta^n)
      Material => GetMaterial()

      NodalDensity(1:n) = ListGetReal( &
           Material, 'Density', n, NodeIndexes, Found )

      ! Get the Nodal value of Depth, FreeSurfGrad1 and FreeSurfGrad2
      NodalDepth(1:n) = Depth(DepthPerm(NodeIndexes(1:n)))
      NodalSurfGrad1(1:n) = GradSurface1(GradSurface1Perm(NodeIndexes(1:n)))
      NodalSurfGrad2 = 0.0_dp
      IF (DIM==3) NodalSurfGrad2(1:n) = GradSurface2(GradSurface2Perm(NodeIndexes(1:n)))

      IF (COMP==1) THEN     ! u
        CALL LocalMatrixUV (  STIFF, FORCE, Element, n )

      ELSE IF (COMP==DIM) THEN  ! w
        NodalU(1:n) = Velocity((DIM+1)*(VeloPerm(NodeIndexes(1:n))-1)+1)
        NodalV = 0.0_dp
        IF (DIM==3) NodalV(1:n) = Velocity((DIM+1)*(VeloPerm(NodeIndexes(1:n))-1)+2)
        CALL LocalMatrixW (  STIFF, FORCE, Element, n, NodalU, NodalV )

      ELSE IF (COMP==DIM+1) THEN ! p
        CALL LocalMatrixP (  STIFF, FORCE, Element, n )

      ELSE               ! v if dim=3
        CALL LocalMatrixUV (  STIFF, FORCE, Element, n )

      END IF

      CALL DefaultUpdateEquations( STIFF, FORCE )
    END DO

    ! Neumann conditions only for w and p
    IF (COMP >= DIM) THEN
      DO t=1,Solver % Mesh % NUmberOfBoundaryElements
        Element => GetBoundaryElement(t)
        IF ( GetElementFamily() == 1 ) CYCLE
        NodeIndexes => Element % NodeIndexes
        IF (ParEnv % myPe  /=  Element % partIndex) CYCLE
        n = GetElementNOFNodes()
        STIFF = 0.0_dp
        FORCE = 0.0_dp

        IF (COMP==DIM) THEN
          ! only for the surface nodes
          dd = SUM(ABS(Depth(Depthperm(NodeIndexes(1:n)))))
          IF (dd < 1.0e-6) THEN
            NodalU(1:n) = Velocity((DIM+1)*(VeloPerm(NodeIndexes(1:n))-1)+1)
            NodalV = 0.0_dp
            IF (DIM==3) NodalV(1:n) = Velocity((DIM+1)*(VeloPerm(NodeIndexes(1:n))-1)+2)
            CALL LocalMatrixBCW (  STIFF, FORCE, Element, n, NodalU, NodalV )
          END IF
        ELSE IF (COMP==DIM+1) THEN
          CALL LocalMatrixBCP(  STIFF, FORCE, Element, n, NodalDensity, &
               NodalGravity )
        END IF
        CALL DefaultUpdateEquations( STIFF, FORCE )
      END DO
    END IF

    CALL DefaultFinishAssembly()

    ! Dirichlet
    CALL SetDirichletBoundaries( Model, StiffMatrix, ForceVector, &
         ComponentName('SSAFlow',COMP), 1,1, Permutation )

    IF (SSACoupling .AND. (COMP==DIM)) THEN
      DO i = 1, Model % Mesh % NumberOfNodes
        IF (Mask(MaskPerm(i))==0) THEN 
          CALL SetDirichletPoint(StiffMatrix,ForceVector,1,1,Permutation,i,FlowSolution(NSDOFs*(FlowPerm(i)-1)+DIM))
          !setting w_FS as dirichlet for vertical component of SSAFlow
        END IF
      END DO
    END IF

    !Solve the system
    Norm = DefaultSolve()
    ! Save the solution on the right variable
    DO i = 1, Model % Mesh % NumberOfNodes 
      IF (VeloPerm(i)>0) THEN
        Velocity ((DIM+1)*(VeloPerm(i)-1) + COMP) = VariableValues(Permutation(i))
      END IF

    END DO

  END DO ! Loop p

  IF (SSACoupling) THEN
    !Glue solution together with fs-solution
    CALL Info( SolverName, 'Glue FS-solution and SSA-solution together', Level=6 )
    j=0

    DO i = 1, SIZE(Coupled)/NSDOFs !goes through rows in flowsolution
      IF (Mask(MaskPerm(i)) ==  -1) THEN !SSA
        DO j=1,NSDOFs
          Coupled(NSDOFs*(CoupledPerm(i)-1)+j)= Velocity(NSDOFs*(VeloPerm(i)-1)+j)
        END DO
      ELSE ! Full Stokes
        DO j=1,NSDOFs
          Coupled(NSDOFs*(CoupledPerm(i)-1)+j) = FlowSolution(NSDOFs*(FlowPerm(i)-1)+j)
        END DO
      END IF
    END DO

  END IF
CONTAINS

  !------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixUV(  STIFF, FORCE, Element, n )
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: STIFF(:,:), FORCE(:)
    INTEGER :: n
    TYPE(Element_t), POINTER :: Element
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(n), dBasisdx(n,3), ddBasisddx(n,3,3), detJ
    LOGICAL :: Stat
    INTEGER :: t, p, q , dim
    TYPE(GaussIntegrationPoints_t) :: IP

    TYPE(Nodes_t) :: Nodes
    SAVE Nodes
    !------------------------------------------------------------------------------
    CALL GetElementNodes( Nodes )
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    dim = CoordinateSystemDimension()

    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
           IP % W(t),  detJ, Basis, dBasisdx, ddBasisddx, .FALSE. )

      DO p=1,n
        DO q=1,n
          STIFF(p,q) = STIFF(p,q) + IP % S(t) * detJ * dBasisdx(q,dim)*dBasisdx(p,dim)
        END DO
      END DO

    END DO
    !------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixUV
  !------------------------------------------------------------------------------

  !------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixW(  STIFF, FORCE, Element, n, VeloU, VeloV)
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: STIFF(:,:), FORCE(:), VeloU(:), VeloV(:)
    INTEGER :: n
    TYPE(Element_t), POINTER :: Element
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(n), dBasisdx(n,3), ddBasisddx(n,3,3), detJ, &
         dU2dxz, dV2dyz
    LOGICAL :: Stat
    INTEGER :: t, p,q , DIM
    TYPE(GaussIntegrationPoints_t) :: IP

    TYPE(Nodes_t) :: Nodes
    SAVE Nodes
    !------------------------------------------------------------------------------
    CALL GetElementNodes( Nodes )
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    DIM = CoordinateSystemDimension()

    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
           IP % W(t),  detJ, Basis, dBasisdx, ddBasisddx, .TRUE. )

      DO p=1,n
        DO q=1,n
          STIFF(p,q) = STIFF(p,q) + IP % S(t) * detJ * dBasisdx(q,dim)*dBasisdx(p,dim)
        END DO
      END DO

      dU2dxz = SUM(VeloU(1:n)*ddBasisddx(1:n,1,dim))
      dV2dyz = 0.0_dp
      IF (DIM==3) dV2dyz = SUM(VeloV(1:n)*ddBasisddx(1:n,2,3))


      FORCE(1:n) = FORCE(1:n) + (dU2dxz + dV2dyz) * IP % s(t) * detJ * Basis(1:n)

    END DO

    !------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixW

  !------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixP(  STIFF, FORCE, Element, n)
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: STIFF(:,:), FORCE(:)
    INTEGER :: n
    TYPE(Element_t), POINTER :: Element
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(n), dBasisdx(n,3), ddBasisddx(n,3,3), detJ
    LOGICAL :: Stat
    INTEGER :: t, p,q ,dim
    TYPE(GaussIntegrationPoints_t) :: IP

    TYPE(Nodes_t) :: Nodes
    SAVE Nodes
    !------------------------------------------------------------------------------
    CALL GetElementNodes( Nodes )
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    dim = CoordinateSystemDimension()

    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
           IP % W(t),  detJ, Basis, dBasisdx, ddBasisddx, .FALSE. )

      DO p=1,n
        DO q=1,n
          STIFF(p,q) = STIFF(p,q) + IP % S(t) * detJ * dBasisdx(q,dim)*dBasisdx(p,dim)
        END DO
      END DO
    END DO

    !------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixP
  !------------------------------------------------------------------------------

  !------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixBCW(  STIFF, FORCE, Element, n, VeloU, VeloV )
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: STIFF(:,:), FORCE(:), veloU(:), veloV(:)
    INTEGER :: n
    TYPE(Element_t), POINTER :: Element
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(n),dBasisdx(n,3),ddBasisddx(n,3,3), &
         DetJ, Normal(3), grad, dUdx, dVdy
    LOGICAL :: Stat
    INTEGER :: t, DIM
    TYPE(GaussIntegrationPoints_t) :: IP

    TYPE(Nodes_t) :: Nodes
    SAVE Nodes
    !------------------------------------------------------------------------------
    CALL GetElementNodes( Nodes )
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    DIM = CoordinateSystemDimension()

    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
           IP % W(t),  detJ, Basis, dBasisdx, ddBasisddx, .FALSE. )

      dUdx = SUM( VeloU(1:n) * dBasisdx(1:n,1) )
      dVdy = 0.0e0
      IF (DIM==3) dVdy = SUM( VeloV(1:n) * dBasisdx(1:n,2) )

      grad = - (dUdx + dVdy)

      Normal = NormalVector( Element, Nodes, IP % U(t), IP % V(t), .TRUE.)
      FORCE(1:n) = FORCE(1:n) + grad * IP % s(t) * DetJ * Normal(dim) * Basis(1:n)
    END DO
    !------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixBCW
  !------------------------------------------------------------------------------

  !------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixBCP(  STIFF, FORCE, Element, n, Density, &
       Gravity)
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: STIFF(:,:), FORCE(:), density(:), Gravity(:)
    INTEGER :: n
    TYPE(Element_t), POINTER :: Element
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(n),dBasisdx(n,3),ddBasisddx(n,3,3), &
         DetJ,Normal(3), rho, g, grad
    LOGICAL :: Stat
    INTEGER :: t, dim
    TYPE(GaussIntegrationPoints_t) :: IP

    TYPE(Nodes_t) :: Nodes
    SAVE Nodes
    !------------------------------------------------------------------------------
    CALL GetElementNodes( Nodes )
    STIFF = 0.0_dp
    FORCE = 0.0_dp

    dim = CoordinateSystemDimension()

    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
           IP % W(t),  detJ, Basis, dBasisdx, ddBasisddx, .FALSE. )

      g = ABS(SUM( Gravity(1:n) * Basis(1:n) ))
      rho = SUM( Density(1:n) * Basis(1:n) )

      grad = - rho * g

      Normal = NormalVector( Element, Nodes, IP % U(t), IP % V(t), .TRUE.)
      FORCE(1:n) = FORCE(1:n) + grad * IP % s(t) * DetJ * Normal(dim) * Basis(1:n)
    END DO
    !------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixBCP
  !------------------------------------------------------------------------------
END SUBROUTINE SSASolver
!------------------------------------------------------------------------------


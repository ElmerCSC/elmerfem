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
! *  Authors: Thomas Zwinger, Denis Cohen, Juha Hartikainen
! *  Email:  thomas Zwinger [at] csc.fi 
! *  Web:     http://elmerice.elmerfem.org
! *  Address: CSC - Scientific Computing Ltd.  
! *               Keilaranta 14                    
! *               02101 Espoo, Finland             
! *                                                 
! *       Original Date:  January 2017  -               
! * 
! *****************************************************************************
!>  Solver for saturated gorundwater flux including solutes and phase change
!---------------------------------------------------------------------------------------------
SUBROUTINE PermafrostGroundwaterFlow_Init( Model,Solver,dt,TransientSimulation )
  USE DefUtils
  USE PermaFrostMaterials
  IMPLICIT NONE

  TYPE(Model_t)  :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: DT
  LOGICAL :: TransientSimulation
  !------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: SolverParams
  CHARACTER(LEN=MAX_NAME_LEN), PARAMETER :: SolverName='PermafrostGroundwaterFlow_init'
  TYPE(Variable_t), POINTER :: ReferenceVar
  
  LOGICAL :: OffsetDensity = .FALSE. , Found
  !------------------------------------------------------------------------------

  CALL INFO( SolverName, '-------------------------------------------',Level=4 )
  CALL INFO( SolverName, '  Initializing Permafrost Groundwater Flow ',Level=4 )
  CALL INFO( SolverName, '-------------------------------------------',Level=4 )
  SolverParams => GetSolverParams()
  
  IF ( .NOT. ListCheckPresent( SolverParams,'Variable') ) THEN
    CALL ListAddString( SolverParams, 'Variable', 'GWPressure' )
    CALL WARN( SolverName, 'Variable not found. Adding default "GWPressure"')
  END IF

  ! Add linear system defaults: BCGStab+ILU0
  CALL ListAddNewString(SolverParams,'Linear System Solver','Iterative')
  CALL ListAddNewString(SolverParams,'Linear System Iterative Method','BiCGStab')
  CALL ListAddNewString(SolverParams,'Linear System Preconditioning','ILU0')
  CALL ListAddNewInteger(SolverParams,'Linear System Max Iterations',500)
  CALL ListAddNewInteger(SolverParams,'Linear System Residual Output',10)
  CALL ListAddNewConstReal(SolverParams,'Linear System Convergence Tolerance',1.0e-08_dp)
  ! Add Nonlinear system defaults
  CALL ListAddnewConstReal(SolverParams,'Nonlinear System Convergence Tolerance',1.0e-05_dp)
  CALL ListAddNewInteger(SolverParams,'Nonlinear System Max Iterations',50) 

  ! Integration rule: see SetPermafrostIntegrationRule. Shared with the other
  ! permafrost _init routines, because they share integration point variables.
  CALL SetPermafrostIntegrationRule( SolverParams )
  
  CALL INFO( SolverName, '  Done Initialization',Level=4)
  CALL INFO( SolverName, '-------------------------------------------',Level=4 )
END SUBROUTINE PermafrostGroundwaterFlow_Init
!------------------------------------------------------------------------------
SUBROUTINE PermafrostGroundwaterFlow( Model,Solver,dt,TransientSimulation )
  !------------------------------------------------------------------------------
  USE DefUtils
  USE PermaFrostMaterials
  IMPLICIT NONE
  !------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
  !------------------------------------------------------------------------------
  ! Local variables
  !------------------------------------------------------------------------------
  TYPE(Element_t),POINTER :: Element
  TYPE(ValueList_t), POINTER :: Params, Material
  TYPE(Variable_t), POINTER :: TemperatureVar,PressureVar,PorosityVar,SalinityVar,&
       TemperatureDtVar, DummyDtVar,SalinityDtVar,&
       DummyGWfluxVar,StressInvVar, LoadsVar
  TYPE(SoluteMaterial_t), POINTER :: CurrentSoluteMaterial
  TYPE(SolventMaterial_t), POINTER :: CurrentSolventMaterial
  INTEGER :: i,j,k,l,n,nb, nd,t, DIM, ok, NumberOfRockRecords, Active,iter, maxiter, istat,StressInvDOFs
  INTEGER,PARAMETER :: io=22
  INTEGER,POINTER :: PressurePerm(:), TemperaturePerm(:),PorosityPerm(:),SalinityPerm(:),&
       TemperatureDtPerm(:), DummyDtPerm(:),SalinityDtPerm(:),&
       StressInvPerm(:),DummyGWfluxPerm(:)
  REAL(KIND=dp) :: Norm, meanfactor, relax
  REAL(KIND=dp),POINTER :: Pressure(:), Temperature(:), Porosity(:), Salinity(:),&
       TemperatureDt(:), DummyDt(:),SalinityDt(:),Loads0(:),GwFlux0(:), &
       DummyGWflux(:),StressInv(:)
  LOGICAL :: Found, FirstTime=.TRUE., AllocationsDone=.FALSE.,&
       ConstantPorosity=.FALSE., NoSalinity=.FALSE.,GivenGWFlux,ElementWiseRockMaterial, DummyLog=.FALSE.,&
       InitializeSteadyState=.FALSE., ActiveMassMatrix=.TRUE., ComputeDeformation=.FALSE.,DeformationExists=.FALSE.,&
       StressInvAllocationsDone=.FALSE.,StressInvDtAllocationsDone=.FALSE.,&
       HydroGeo=.FALSE.,ComputeDt=.FALSE.,FluxOutput=.FALSE.,&
       TemperatureTimeDerExists=.FALSE.,SalinityTimeDerExists=.FALSE., OffsetDensity=.FALSE., &
       ComputeFreshwaterHead=.FALSE., LocalRelax
  CHARACTER(LEN=MAX_NAME_LEN), ALLOCATABLE :: VariableBaseName(:)
  CHARACTER(LEN=MAX_NAME_LEN), PARAMETER :: SolverName='PermafrostGroundWaterFlow'
  !CHARACTER(LEN=MAX_NAME_LEN) :: TemperatureName, PorosityName, SalinityName, StressInvName, &
  CHARACTER(LEN=MAX_NAME_LEN) ::    VarName,PhaseChangeModel,ElementRockMaterialName,DeformationName
  TYPE(ValueHandle_t) :: Load_h, Temperature_h, Pressure_h, Salinity_h, Porosity_h,&
       TemperatureBC_h, PressureBC_h, SalinityBC_h, PorosityBC_h, Recharge_h, GWFlux_h,&
       TemperatureDt_h, SalinityDt_h, StressInv_h,StressInvDt_h,Vstar1_h, Vstar2_h, Vstar3_h
  TYPE(VariableHandle_t) :: NormalVar_h
  

  ! Additional variables to output salinity at BCs with conditional dirichlet 
  INTEGER, POINTER :: BCFluxPerm(:)
  INTEGER, SAVE :: BCFluxNodes 
  TYPE(Variable_t), POINTER :: BCFluxVar
    
  
  SAVE DIM,FirstTime,AllocationsDone,CurrentSoluteMaterial,CurrentSolventMaterial,&
       ElementWiseRockMaterial, ComputeDeformation, FluxOutput,&
       StressInvAllocationsDone, StressInvDtAllocationsDone, OffsetDensity, &
       Load_h, Temperature_h, Pressure_h, Salinity_h, Porosity_h,&
       TemperatureDt_h, SalinityDt_h, StressInv_h, StressInvDt_h, &
       Vstar1_h, Vstar2_h, Vstar3_h, NormalVar_h, Recharge_h, GWFlux_h,&
       TemperatureBC_h, PressureBC_h, SalinityBC_h, PorosityBC_h,&
       ActiveMassMatrix, InitializeSteadyState, HydroGeo, ComputeDt, &
       ComputeFreshwaterHead
  !------------------------------------------------------------------------------
  CALL DefaultStart()

  Params => GetSolverParams()

  ! Initial settings
  !---------------------------------------------------------------  
  IF (FirstTime) THEN
    ! check, whether we assume steady state (despite transient run)
    ! this can come handy to produce a balance-pressure field at the
    ! start of the simulation
    InitializeSteadyState = GetLogical(Params,'Initialize Steady State',Found)
    ! inquire whether to include time-derivative terms in force vector
    IF (TransientSimulation) ComputeDt = GetLogical(Params,'Compute Time Derivatives',Found)
    IF (ComputeDt) THEN
      CALL INFO(SolverName,"Computing time derivatives in force vector",Level=4)
    ELSE
      CALL INFO(SolverName,"Omitting time derivatives in force vector",Level=4)
    END IF
    ! inquire whether to compute deformation force term
    ComputeDeformation = GetLogical(Params,'Compute Deformation',Found)
    IF (ComputeDeformation) THEN
      CALL INFO(SolverName,"Including stress invariant derivative in force vector",Level=4)
    ELSE
      CALL INFO(SolverName,"Omitting stress invariant derivative in force vector",Level=4)
    END IF
    ComputeFreshwaterHead = GetLogical(Params,'Compute Freshwater Head',Found)
      IF (ComputeFreshwaterHead) &
           CALL INFO(SolverName,'Computing freshwater head',Level=4)
  END IF

  IF (TransientSimulation) THEN
    IF (InitializeSteadyState) THEN
      IF (GetTimeStep() == 1) THEN
        CALL INFO(SolverName,"Initializing with steady state (no mass matrix)",Level=5)
        ActiveMassMatrix = .FALSE.
      ELSE 
        CALL INFO(SolverName,"Switching mass matrix to active after initializing with steady state",Level=5)
        ActiveMassMatrix = .TRUE.
        InitializeSteadyState = .FALSE.
      END IF
    END IF
  ELSE
    CALL INFO(SolverName,"Running steady state simulation of the permafrost Darcy problem",Level=3)
    ActiveMassMatrix = .FALSE.
  END IF
  
  
  maxiter = ListGetInteger( Params, &
       'Nonlinear System Max Iterations',Found,minv=1)
  IF(.NOT. Found ) maxiter = 1
  
  !FluxOutput = GetLogical(Params,'Groundwater Flux Output',Found)
  !StressInvName =  ListGetString(params,'Ground Stress Invariant Variable Name',ComputeDeformation)
  !DeformationName = ListGetString(params,'Ground Deformation Variable Name ',DeformationExists)
  
  ! solver variable
  Pressure => Solver % Variable % Values
  PressurePerm => Solver % Variable % Perm
  VarName = Solver % Variable % Name

  
  IF (FirstTime) THEN
    DIM = CoordinateSystemDimension()
    ! Handles to all variables    
    CALL ListInitElementKeyword( Temperature_h, 'Material', 'Temperature Variable' )
    CALL ListInitElementKeyword( Pressure_h, 'Material', 'Pressure Variable' )
    CALL ListInitElementKeyword( Salinity_h, 'Material', 'Salinity Variable' )
    CALL ListInitElementKeyword( Porosity_h, 'Material', 'Porosity Variable' )
    ! Handles to all variables at BC's
    CALL ListInitElementKeyword( PressureBC_h, 'Boundary Condition', 'Pressure Variable' )
    CALL ListInitElementKeyword( SalinityBC_h, 'Boundary Condition', 'Salinity Variable' )
    CALL ListInitElementKeyword( PorosityBC_h, 'Boundary Condition', 'Porosity Variable' )
    CALL ListInitElementKeyword( TemperatureBC_h, 'Boundary Condition','Temperature Variable' )
    !Handles to values on boundaries
    CALL ListInitElementKeyword( Recharge_h, 'Boundary Condition', 'Freshwater Recharge' )
    CALL ListInitElementKeyword( GWFlux_h, 'Boundary Condition', 'Groundwater Flux' )
    !CALL ListInitElementKeyword( StressInv_h, 'Material', 'Stress Invariant Variable' )
    ! Handles to advection velocities
    CALL ListInitElementKeyword( Vstar1_h,'Material','Convection Velocity 1')
    CALL ListInitElementKeyword( Vstar2_h,'Material','Convection Velocity 2')
    IF (DIM > 2) &
         CALL ListInitElementKeyword( Vstar3_h,'Material','Convection Velocity 3')
    ! Handles to time-derivatives
    IF (ComputeDt) THEN
      CALL ListInitElementKeyword( TemperatureDt_h, 'Material', 'Temperature Velocity Variable' )
      CALL ListInitElementKeyword( SalinityDt_h, 'Material', 'Salinity Velocity Variable' )
    END IF
    IF (ComputeDeformation) THEN
      CALL ListInitElementKeyword( StressInvDt_h, 'Material', 'Stress Invariant Velocity Variable' )
    END IF
    ! Handle for surface normal
    CALL ListInitElementVariable( NormalVar_h, 'Normal Vector' )
  END IF
  


  IF (FirstTime) THEN
    OffsetDensity = GetLogical(Model % Constants,'Permafrost Offset Density', Found)
    IF (.NOT.Found) THEN
      OffsetDensity = .FALSE.
    END IF
  END IF
  
  ! check, whether an output variable for groundwater flux exists
  !--------------------------------------------------------------
  IF (FirstTime) THEN
    DO I=1,DIM
      DummyGWfluxVar => VariableGet( Solver % Mesh % Variables, 'Groundwater Flux '//I2S(i))
      FluxOutput = ASSOCIATED(DummyGWfluxVar)
      IF (.NOT.FluxOutput) EXIT
    END DO
    IF (FluxOutput) THEN
      CALL INFO(SolverName,'Groundwater flow will be written to: Groundwater Flux {1..'&
          //I2S(DIM)//'}',Level=4)
    END IF
  END IF

  LoadsVar => VariableGet( Solver % Mesh % Variables, TRIM(Solver % Variable % Name)//' Loads' )

  relax = ListGetCReal( Params,'Flux Relaxation Factor',LocalRelax ) 
  IF( LocalRelax ) THEN
    WRITE(Message,'(A,ES12.3)') 'Using flux relaxation factor: ',relax
    CALL Info(SolverName,Message,Level=8)
    IF(ASSOCIATED(LoadsVar)) THEN
      ALLOCATE(Loads0(SIZE(LoadsVar % Values)))
      Loads0 = LoadsVar % Values
    END IF
    IF(ASSOCIATED(DummyGwFluxVar)) THEN
      ALLOCATE(GWFlux0(SIZE(DummyGWFluxVar % Values)))
      GWFlux0 = DummyGWFluxVar % Values
    END IF
  END IF
  
  ! Nonlinear iteration loop:
  !--------------------------
  DO iter=1,maxiter
    CALL DefaultInitialize()
    !------------------------------------------------------------------------------
    Active = Solver % NumberOfActiveElements
    DO t=1,Active
      Element => GetActiveElement(t)
      IF (.NOT.ASSOCIATED(Element)) CYCLE      
      ! cycle halo elements
      !-------------------
      IF (ParEnv % myPe .NE. Element % partIndex) CYCLE
      
      Material => GetMaterial(Element)
      IF (.NOT.ASSOCIATED(Material)) THEN
        WRITE (Message,'(A,I0)') 'No Material found for element no. ',Element % ElementIndex
        CALL FATAL(SolverName,Message)
      END IF

      
      ! inquire whether to use hydro-geo simplifications
      HydroGeo = GetLogical(Material,'Hydrogeological Model',Found)
      IF(HydroGeo) THEN
        ComputeDt = .FALSE.
        IF (FirstTime) THEN
          CALL INFO(SolverName,"Using hydro-geo simplifications.",Level=9)
          CALL INFO(SolverName,"Switching time derivatives in force vector off",Level=9)
        END IF
      END IF
      
      PhaseChangeModel = ReadPermafrostPhaseChangeModel(Material,SolverName)
      IF (PhaseChangeModel == 'lunardini1988_threezone_linear') &
           CALL FATAL(SolverName,'Phase model "lunardini1988_threezone_linear" '//&
           'is limited to conductive heat-equation verification')
      
      IF (FirstTime) THEN
        ! check, whether we have globally or element-wise defined values of rock-material parameters
        ElementRockMaterialName = GetString(Material,'Element Rock Material File',ElementWiseRockMaterial)
        IF (ElementWiseRockMaterial) THEN
          WRITE (Message,*) 'Found "Element Rock Material File"'
          CALL INFO(SolverName,Message,Level=5)
          CALL INFO(SolverName,'Using element-wise rock material definition',Level=5)
        END IF
        IF (ElementWiseRockMaterial) THEN
          ! read element-wise material parameter (GlobalRockMaterial will have one entry each element)
          NumberOfRockRecords = &
               ReadPermafrostElementRockMaterial(ElementRockMaterialName,Solver,DIM)
        ELSE
          NumberOfRockRecords = ReadPermafrostRockMaterial( Material )
        END IF
        IF (NumberOfRockRecords < 1) THEN
          PRINT *, "NumberOfRockRecords=", NumberOfRockRecords
          CALL FATAL(SolverName,'No Rock Material specified')
        ELSE
          CALL INFO(SolverName,'Permafrost Rock Material read',Level=5)
          FirstTime = .FALSE.
        END IF
        CALL ReadPermafrostSolventMaterial( Material, CurrentSolventMaterial )
        IF (.NOT.ASSOCIATED(CurrentSolventMaterial)) &
             CALL FATAL(Solvername,'Solvent Material not associated')
        CALL ReadPermafrostSoluteMaterial( Material,Model % Constants,CurrentSoluteMaterial )
        IF (.NOT.ASSOCIATED(CurrentSoluteMaterial)) &
             CALL FATAL(Solvername,'Solute Material not associated')
      END IF

      N  = GetElementNOFNodes()
      ND = GetElementNOFDOFs()
      NB = GetElementNOFBDOFs()

      ! compose element-wise contributions to matrix and R.H.S

      CALL LocalMatrixDarcy( Model, Element, Element % ElementIndex, N, ND+NB, Active,  &
           CurrentSoluteMaterial,CurrentSolventMaterial,&
           PhaseChangeModel,ElementWiseRockMaterial, ActiveMassMatrix, &
           ComputeDt,ComputeDeformation,HydroGeo, OffsetDensity,FluxOutput, &
           ComputeFreshwaterHead)
    END DO
    OffsetDensity = .FALSE. ! make sure to not read after first time
    CALL DefaultFinishBulkAssembly()
    Active = GetNOFBoundaryElements()
    DO t=1,Active
      Element => GetBoundaryElement(t)
      IF (ParEnv % myPe .NE. Element % partIndex) CYCLE
      IF(ActiveBoundaryElement()) THEN
        n  = GetElementNOFNodes()
        nd = GetElementNOFDOFs()
        nb = GetElementNOFBDOFs()
        CALL LocalMatrixBCDarcy(  Element, t, n, nd+nb, CurrentSoluteMaterial)
      END IF
    END DO
    CALL DefaultFinishBoundaryAssembly()
    CALL DefaultFinishAssembly()
    CALL DefaultDirichletBCs()

    !Solve the system:
    !--------------------
    Norm = DefaultSolve()
    IF( Solver % Variable % NonlinConverged == 1 ) EXIT


  END DO

  CALL DefaultFinish()

  IF( ListGetLogical( Params,'Compute BC Flux',Found ) ) THEN
    CALL Info(Solvername,'Computing flux for Dirichlet BCs for salinity',Level=6)
    DummyGWfluxVar => VariableGet( Solver % Mesh % Variables, 'Groundwater Flux')
    IF(.NOT. ASSOCIATED(DummyGWFluxVar) ) THEN
      CALL Fatal(SolverName,'Groundwater Flux not available!')
    END IF
    BCFluxVar => VariableGet( Solver % Mesh % Variables,'BC Flux')
    IF(.NOT. ASSOCIATED( BCFluxVar ) ) THEN
      CALL Info(SolverName,'Creating permutation for boundary flux',Level=12)
      ALLOCATE( BCFluxPerm( Solver % Mesh % NumberOfNodes ) )
      BCFluxPerm = 0
      CALL MakePermUsingMask( Model, Solver, Solver % Mesh,'Salinity',.FALSE.,&
          BCFluxPerm, BCFluxNodes )
      CALL Info(SolverName,'Creating variable for boundary flux of size: '&
          //I2S(BCFluxNodes),Level=12)
      CALL VariableAddVector( Solver % Mesh % Variables,Solver % Mesh,Solver,&
          'BC Flux', DummyGWFluxVar % DOFs, Perm = BCFluxPerm )
    END IF
    BCFluxVar => VariableGet( Solver % Mesh % Variables,'BC Flux')
    CALL Ip2DgSwapper( Solver % Mesh, DummyGWFluxVar, BCFluxVar )
  END IF


  
  BLOCK
    REAL(KIND=dp) :: NegSum, PosSum, loadc

    IF( LocalRelax ) THEN
      IF(ASSOCIATED(DummyGwFluxVar)) THEN
        ALLOCATE(GWFlux0(SIZE(DummyGWFluxVar % Values)))
        DummyGWFluxVar % Values = relax * DummyGWFluxVar % Values + (1-relax) * GWflux0
        DEALLOCATE( GWflux0 )
      END IF
      IF(ASSOCIATED(LoadsVar)) THEN
        ALLOCATE(Loads0(SIZE(LoadsVar % Values)))
        LoadsVar % Values = relax * LoadsVar % Values + (1-relax) * Loads0
        DEALLOCATE( Loads0 )
      END IF
    END IF
      
    IF( ASSOCIATED(LoadsVar) ) THEN
      NegSum = SUM( LoadsVar % Values, LoadsVar % Values < 0.0_dp )
      PosSum = SUM( LoadsVar % Values, LoadsVar % Values > 0.0_dp )      
      IF( ParEnv % PEs > 1 ) THEN
        NegSum = ParallelReduction(NegSum)
        PosSum = ParallelReduction(PosSum)
      END IF
      loadc = ( PosSum + NegSum ) / (PosSum - NegSum) 
        
      IF(InfoActive(10)) THEN
        PRINT *,TRIM(LoadsVar % Name)//' negative sum:',NegSum
        PRINT *,TRIM(LoadsVar % Name)//' positive sum:',PosSum
        PRINT *,TRIM(LoadsVar % Name)//' disbalance:',loadc
      END IF
      
      IF( ListGetLogical( Solver % Values,'Normalize Loads',Found ) ) THEN
        WHERE( LoadsVar % Values > 0 )
          LoadsVar % Values = (1-loadc) * LoadsVar % Values 
        ELSEWHERE 
          LoadsVar % Values = (1+loadc) * LoadsVar % Values 
        ENDWHERE
      END IF
    END IF
  END BLOCK
  

CONTAINS
  ! PermafrostGroundWaterFlow : Assembly of the matrix entries arising from the bulk elements 

  !------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixDarcy( Model, Element, ElementID, n, nd, NoElements,&
       CurrentSoluteMaterial,CurrentSolventMaterial,&
       PhaseChangeModel, ElementWiseRockMaterial, ActiveMassMatrix,&
       ComputeDt,ComputeDeformation,HydroGeo,OffsetDensity,FluxOutput,ComputeFreshwaterHead)
    IMPLICIT NONE
    !------------------------------------------------------------------------------
    TYPE(Model_t) :: Model
    INTEGER, INTENT(IN) :: n, nd, ElementID, NoElements
    TYPE(Element_t), POINTER :: Element
    TYPE(SoluteMaterial_t), POINTER :: CurrentSoluteMaterial
    TYPE(SolventMaterial_t), POINTER :: CurrentSolventMaterial
    LOGICAL :: ElementWiseRockMaterial,ActiveMassMatrix,ComputeDt,&
         ComputeDeformation,HydroGeo,OffsetDensity,FluxOutput,&
         ComputeFreshwaterHead
    CHARACTER(LEN=MAX_NAME_LEN) :: PhaseChangeModel
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: CgwppAtIP,CgwpTAtIP,CgwpYcAtIP,CgwpI1AtIP,KgwAtIP(3,3),KgwppAtIP(3,3),KgwpTAtIP(3,3),&
         meanfactor,gradTAtIP(3),gradPAtIP(3),gradYcAtIP(3),fluxTAtIP(3),fluxgAtIP(3),vstarAtIP(3) ! needed in equation
    REAL(KIND=dp) :: JgwDAtIP(3),JcFAtIP(3), DmAtIP, r12AtIP(2), KcAtIP(3,3), KcYcYcAtIP(3,3),&
         fcAtIP(3), DispersionCoefficient, MolecularDiffusionCoefficient ! from salinity transport
    REAL(KIND=dp) :: Xi0Tilde,XiTAtIP,XiPAtIP,XiYcAtIP,XiEtaAtIP,ksthAtIP  ! function values needed for KGTT  XiAtIP,
    REAL(KIND=dp) :: B1AtIP,B2AtIP,DeltaGAtIP,bijAtIP(2,2),bijYctIP(2,2),&
         gwaAtIP,giaAtIP,gwaTAtIP,giaTAtIP,gwapAtIP,giapAtIP !needed by XI
    REAL(KIND=dp) :: fwAtIP, mugwAtIP !  JgwD stuff
    REAL(KIND=dp) :: deltaInElement,D1AtIP,D2AtIP
    REAL(KIND=dp) :: ks0th,e1,bs,rhos0,cs0,Xi0,eta0,alphaL,alphaT,RadGen,acs(0:5),&
         as0,aas(0:5),ks0,cks(0:5)  ! stuff coming from RockMaterial
    INTEGER :: acsl,aasl,cksl       ! stuff coming from RockMaterial
    REAL(KIND=dp) :: EGAtIP,nuGAtIP,kappaGAtIP ! bedrock deformation
    REAL(KIND=dp) :: GasConstant, N0, DeltaT, T0, p0,eps,Gravity(3)! real constants read only once
    REAL(KIND=dp) :: rhosAtIP,rhowAtIP,rhoiAtIP,rhocAtIP,rhogwAtIP,&
         rhospAtIP,rhosTAtIP,&
         rhowTAtIP,rhowPAtIP,rhowYcAtIP,&
         rhoiPAtIP,rhoiTAtIP,&
         rhocPAtIP,rhocTAtIP,rhocYcAtIP,&
         rhogwPAtIP,rhogwTAtIP,rhogwYcAtIP, rhoGAtIP, rhow0
    REAL(KIND=dp) :: Basis(nd),dBasisdx(nd,3),DetJ,Weight,LoadAtIP,StiffPQ,&
         elevationAtIp,FlowBalanceWeight
    REAL(KIND=dp) :: TemperatureAtIP,PorosityAtIP,KPorosityAtIP,SalinityAtIP,PressureAtIP
    REAL(KIND=dp) :: TemperatureDtAtIP,SalinityDtAtIP,PressureDtAtIP,StressInvDtAtIP
    REAL(KIND=dp) :: Swres=1.0_dp, IFdeltaT=0.5_dp
    REAL(KIND=dp) :: MASS(nd,nd), STIFF(nd,nd), FORCE(nd), LOAD(n)
    REAL(KIND=dp) , POINTER :: gWork(:,:)
    !REAL(KIND=dp) , ALLOCATABLE :: CgwpI1AtNodes(:)
    INTEGER :: i,t,p,q,DIM, RockMaterialID, FluxDOFs,IPPerm,IPPermRhogw,IPPermFreshwaterHead
    LOGICAL :: Stat,Found, ConstantsRead=.FALSE., ConstVal=.FALSE., ConstantDispersion=.FALSE.,&
         ConstantDiffusion=.FALSE., CryogenicSuction=.FALSE., swaptensor=.FALSE., &
         SolutePhaseForces=.FALSE.,DirectFickian=.FALSE.,Boussinesq=.FALSE.,&
         Linear=.FALSE.,Exponential=.FALSE., ConstantElasticProperties=.FALSE.
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(ValueList_t), POINTER :: BodyForce, Material
    TYPE(ExponentialParameters_t) :: ExponentialParams
    TYPE(GroundwaterMobilityLimit_t) :: MobilityLimit
    TYPE(Nodes_t) :: Nodes
    CHARACTER(LEN=MAX_NAME_LEN), PARAMETER :: SolverName='PermafrostGroundWaterFlow', &
         FunctionName='Permafrost (LocalMatrixDarcy)'
    TYPE(Variable_t), POINTER :: XiAtIPVar, RhoOffsetAtIPVar,GWfluxVar1,GWfluxVar2,GWfluxVar3,FreshwaterHeadAtIPVar
    INTEGER, POINTER :: XiAtIPPerm(:), RhoOffsetAtIPPerm(:),GWfluxPerm(:),FreshwaterHeadAtIPPerm(:)
    REAL(KIND=dp), POINTER :: XiAtIP(:), RhoOffsetAtIP(:),GWFluxVal(:),FreshwaterHeadAtIP(:)
    
    SAVE Nodes, ConstantsRead, ConstVal, ConstantElasticProperties, DIM, GasConstant, N0, DeltaT, T0, p0, eps, Gravity
    !------------------------------------------------------------------------------
    Material => GetMaterial(Element)    ! Get stuff from SIF Material section
    Exponential = .FALSE.
    Linear = .FALSE.
    IF (PhaseChangeModel == 'exponential') THEN
      CALL ReadExponentialParameters(Material,ExponentialParams,FunctionName)
      Exponential = .TRUE.
    END IF
    IF(.NOT.ConstantsRead) THEN
      ConstantsRead = &
           ReadPermafrostConstants(Model, FunctionName, DIM, GasConstant, N0, DeltaT, T0, p0, eps, Gravity)
      ConstVal = GetLogical(Material,'Constant Permafrost Properties',Found)
      ConstantElasticProperties = GetLogical(Material,'Constant Elastic Properties',Found)
      IF (ConstVal) &
           CALL INFO(FunctionName,'"Constant Permafrost Properties" set to true',Level=9)
    END IF

    ! These are only assigned inside the conditionals below, and they are
    ! declared without initialisation -- so ASSOCIATED() on them is undefined
    ! until they are given a value. Nullify explicitly (rather than "=> NULL()"
    ! at the declaration, which would imply SAVE) so the CheckIPVarSize calls
    ! below, and the ASSOCIATED tests already in this routine, are well defined.
    NULLIFY( RhoOffsetAtIPVar, FreshwaterHeadAtIPVar, GWfluxVar1, GWfluxVar2, GWfluxVar3 )
    XiAtIPVar => VariableGet( Solver % Mesh % Variables, 'Xi')
    IF (.NOT.ASSOCIATED(XiAtIPVar)) THEN
      WRITE(Message,*) 'Variable Xi is not associated'
      CALL FATAL(SolverName,Message)
    END IF
    XiAtIPPerm => XiAtIPVar % Perm   
    XiAtIP => XiAtIPVar % Values

    ! find needed variables
    IF (ComputeFreshwaterHead) THEN
      FreshwaterHeadAtIPVar => VariableGet( Model % Mesh % Variables, 'Freshwater Head')
      IF (.NOT.ASSOCIATED(FreshwaterHeadAtIPVar)) THEN
        WRITE(Message,*) '"Compute Freshwater Head" set but variable "Freshwater Head" is not associated'
      END IF
      FreshwaterHeadAtIPPerm => FreshwaterHeadAtIPVar % Perm  
      FreshwaterHeadAtIP => FreshwaterHeadAtIPVar % Values
    END IF
    IF (OffsetDensity) THEN
      RhoOffsetAtIPVar => VariableGet( Model % Mesh % Variables, 'Reference Offset Density')
      IF (.NOT.ASSOCIATED(RhoOffsetAtIPVar)) THEN
        WRITE(Message,*) '"Permafrost Offset Density" is set, but variable "Reference Offset Density" is not associated'
        CALL FATAL(SolverName,Message)
      END IF
      RhoOffsetAtIPPerm => RhoOffsetAtIPVar % Perm  
      RhoOffsetAtIP => RhoOffsetAtIPVar % Values
    END IF
    IF (FluxOutput) THEN
      GWfluxVar1 => VariableGet( Solver % Mesh % Variables, 'Groundwater Flux 1')
      GWfluxPerm => GWfluxVar1 % Perm
      GWfluxVar2 => VariableGet( Solver % Mesh % Variables, 'Groundwater Flux 2')
      IF (DIM == 3) THEN
        GWfluxVar3 => VariableGet( Solver % Mesh % Variables, 'Groundwater Flux 3')
      END IF
    END IF
      
    CALL GetElementNodes( Nodes )
    MASS  = 0._dp
    STIFF = 0._dp
    FORCE = 0._dp
    LOAD = 0._dp

    ! Get stuff from SIF BodyForce section
    BodyForce => GetBodyForce(Element)
    IF ( ASSOCIATED(BodyForce) ) THEN
      LOAD(1:n) = GetReal( BodyForce,'Groundwater source', Found )   
    END IF



    !meanfactor = GetConstReal(Material,"Conductivity Arithmetic Mean Weight",Found)
    !IF (.NOT.Found) THEN
    !  CALL INFO(FunctionName,'"Conductivity Arithmetic Mean Weight" not found. Using default unity value.',Level=9)
    !  meanfactor = 1.0_dp
    !END IF
    MobilityLimit = ReadGroundwaterMobilityLimit(Material,FunctionName)

    swaptensor = GetLogical(Material,'Swap Tensor',Found)
    
    NoSalinity = GetLogical(Material,'No Salinity',Found)
    ! Use the same material switch as the solute solver so both equations
    ! evaluate the same diffusive solute flux JcF.
    SolutePhaseForces = GetLogical(Material,'Compute Solute Phase Forces',Found)
    DirectFickian = GetLogical(Material,'Direct Fickian Solute Transport',Found)
    Boussinesq = GetLogical(Material,'Boussinesq Groundwater Flow',Found)
    
 
    DispersionCoefficient = GetConstReal(Material,"Dispersion Coefficient", ConstantDispersion)
    MolecularDiffusionCoefficient = GetConstReal(Material,"Molecular Diffusion Coefficient", ConstantDiffusion)
    CryogenicSuction = GetLogical(Material,"Compute Cryogenic Suction", Found)

    ! check, whether we have globally or element-wise defined values of rock-material parameters
    IF (ElementWiseRockMaterial) THEN
      RockMaterialID = ElementID  ! each element has it's own set of parameters
    ELSE      
      RockMaterialID = ListGetInteger(Material,'Rock Material ID', Found,UnfoundFatal=.TRUE.)
    END IF

    deltaInElement = delta(CurrentSolventMaterial,eps,DeltaT,T0,GasConstant)

    ! Numerical integration:
    !-----------------------
    IP = GaussPointsAdapt( Element )   

    ! The IP variables written below are indexed Perm(ElementID)+t, so their
    ! slices must be exactly IP % n long. See CheckIPVarSize.
    CALL CheckIPVarSize( XiAtIPVar, ElementID, IP % n, SolverName )
    CALL CheckIPVarSize( RhoOffsetAtIPVar, ElementID, IP % n, SolverName )
    CALL CheckIPVarSize( FreshwaterHeadAtIPVar, ElementID, IP % n, SolverName )
    CALL CheckIPVarSize( GWfluxVar1, ElementID, IP % n, SolverName )
    CALL CheckIPVarSize( GWfluxVar2, ElementID, IP % n, SolverName )
    CALL CheckIPVarSize( GWfluxVar3, ElementID, IP % n, SolverName )
    IF( Element % ElementIndex == 1 ) THEN
      CALL INFO(SolverName,'Number of Gauss points for 1st element:'&
          //I2S(IP % n),Level=31)
      CALL Info(SolverName,'Elemental n:'//I2S(n)//' nd:'&
          //I2S(nd)//' nd:'//I2S(nb),Level=31)
    END IF

    
    DO t=1,IP % n
      IPPerm = XiAtIPPerm(ElementID) + t
      
      ! Basis function values & derivatives at the integration point:
      !--------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
           IP % W(t), detJ, Basis, dBasisdx )

      ! The source term at the integration point:
      !------------------------------------------
      LoadAtIP = SUM( Basis(1:N) * LOAD(1:N) )

      ! from coordinate system
      Weight = IP % s(t) * DetJ

      ! Variables (Temperature, Porosity, Pressure, Salinity) at IP
      TemperatureAtIP = ListGetElementReal( Temperature_h, Basis, Element, Found, GaussPoint=t)
      IF (.NOT.Found) CALL FATAL(SolverName,'Temperature not found')
      PorosityAtIP = ListGetElementReal( Porosity_h, Basis, Element, Found, GaussPoint=t)
      IF (.NOT.Found) CALL FATAL(SolverName,'Porosity not found')
      PressureAtIP = ListGetElementReal( Pressure_h, Basis, Element, Found, GaussPoint=t)
      IF (.NOT.Found) CALL FATAL(SolverName,'Pressure not found')
      IF (NoSalinity) THEN
        SalinityAtIP = 0.0_dp
      ELSE
        SalinityAtIP = ListGetElementReal( Salinity_h, Basis, Element, Found, GaussPoint=t)
        IF (.NOT.Found) THEN
          CALL INFO(SolverName,'Salinity not found - setting to zero',Level=7)
          NoSalinity=.TRUE.
        END IF
      END IF
      IF (ComputeDeformation) THEN
        StressInvDtAtIP = ListGetElementReal( StressInvDt_h, Basis, Element, Found, GaussPoint=t)
        IF (.NOT.Found) &
             CALL WARN(SolverName,'"Stress Invariant Velocity" not found - setting to zero')
      END IF
             

      ! Variable gradients at IP
      gradTAtIP = ListGetElementRealGrad( Temperature_h,dBasisdx,Element,Found)
      IF (.NOT.Found) CALL FATAL(SolverName,'Unable to find Temperature gradient')
      gradYcAtIP = 0.0_dp
      IF (.NOT.NoSalinity) THEN
        gradYcAtIP = ListGetElementRealGrad( Salinity_h,dBasisdx,Element,Found)
        IF (.NOT.Found) CALL FATAL(SolverName,'Unable to find Salinity gradient')
      END IF
      gradpAtIP = ListGetElementRealGrad( Pressure_h,dBasisdx,Element,Found)
      IF (.NOT.Found) CALL FATAL(SolverName,'Unable to find Pressure gradient')

      ! Time derivatives of other variables
      SalinityDtAtIP = 0.0_dp
      IF (ComputeDt) THEN
        TemperatureDtAtIP = ListGetElementReal( TemperatureDt_h,Basis,Element, Found, GaussPoint=t)
        IF (.NOT.Found)  CALL FATAL(SolverName,'Temperature Velocity variable not found')
        IF (.NOT.NoSalinity) THEN
          SalinityDtAtIP = ListGetElementReal( SalinityDt_h,Basis,Element, Found, GaussPoint=t)
          IF (.NOT.Found)  CALL FATAL(SolverName,'Salinity Velocity variable not found')
        END IF
      END IF


      ! Materialproperties (basically densities and derivatives of it)
      ! needed at IP for Xi computation (anything ELSE thereafter)
      rhosAtIP = rhos(RockMaterialID,T0,p0,TemperatureAtIP,PressureAtIP,ConstVal)
      IF (ConstVal) THEN
        rhospAtIP = 0.0_dp
        rhosTAtIP = 0.0_dp
      ELSE
        rhospAtIP =rhosp(RockMaterialID,rhosAtIP,p0,PressureAtIP)
        rhosTAtIP =rhosT(RockMaterialID,rhosAtIP,T0,TemperatureAtIP)
      END IF
      rhowAtIP = rhow(CurrentSolventMaterial,T0,p0,TemperatureAtIP,PressureAtIP,ConstVal)      
      rhoiAtIP = rhoi(CurrentSolventMaterial,T0,p0,TemperatureAtIP,PressureAtIP,ConstVal)
      Xi0Tilde = GetXi0Tilde(RockMaterialID,PorosityAtIP)

      ! unfrozen pore-water content at IP
      XiPAtIP = 0.0_dp ! zero for most phase-cahnge models
      SELECT CASE(PhaseChangeModel)
      CASE('powerlaw') ! classic simplified Powerlaw model
        XiAtIP(IPPerm) = &
             GetXiPowerlaw(0.011_dp,-0.66_dp,9.8d-08,&
             CurrentSolventMaterial % rhow0,GlobalRockMaterial % rhos0(RockMaterialID),&
             T0,TemperatureAtIP,PressureAtIP,PorosityAtIP)
        CALL ValidateLiquidFraction(XiAtIP(IPPerm),Material,FunctionName)
        XiTAtIP = &
             XiPowerlawT(XiAtIP(IPPerm),0.011_dp,-0.66_dp,9.8d-08,&
             CurrentSolventMaterial % rhow0,GlobalRockMaterial % rhos0(RockMaterialID),&
             T0,TemperatureAtIP,PressureAtIP,PorosityAtIP)
        XiPAtIP   = &
             XiPowerlawP(XiAtIp(IPPerm),0.011_dp,-0.66_dp,9.8d-08,&
             CurrentSolventMaterial % rhow0,GlobalRockMaterial % rhos0(RockMaterialID),&
             T0,TemperatureAtIP,PressureAtIP,PorosityAtIP)
      CASE('exponential') ! simple exponential law (used in some INTERFROST cases)
        XiAtIP(IPPerm) = GetXiExponential(T0,TemperatureAtIP,&
             ExponentialParams % Swres,ExponentialParams % DeltaT)
        CALL ValidateLiquidFraction(XiAtIP(IPPerm),Material,FunctionName)
        XiTAtIP = XiExponentialT(T0,TemperatureAtIP,&
             ExponentialParams % Swres,ExponentialParams % DeltaT)
      CASE('linear') ! generic linear saturation law
        !xi0 = GetConstReal( Material, "Linear Xi0", Found)
        !XiAtIP(IPPerm) = GetXiLinear(T0,TemperatureAtIP,Swres,Xi0,IFdeltaT)
        Swres = GetConstReal( Material, "Linear Swres", Found)
        IFdeltaT = GetConstReal( Material, "Linear deltaT", Found)
        XiAtIP(IPPerm) = GetXiLinear(T0,TemperatureAtIP,Swres,IFdeltaT)
        CALL ValidateLiquidFraction(XiAtIP(IPPerm),Material,FunctionName)
        !XiTAtIP = XiLinearT(T0,TemperatureAtIP,Swres,Xi0,IFdeltaT)
        XiTAtIP = XiLinearT(T0,TemperatureAtIP,Swres,IFdeltaT)
        Linear = .TRUE.
      CASE('hartikainen') ! Hartikainen model
        CALL  GetXiHartikainen(RockMaterialID,Material,&
             CurrentSoluteMaterial,CurrentSolventMaterial,&
             TemperatureAtIP,PressureAtIP,SalinityAtIP,PorosityAtIP,&
             Xi0tilde,deltaInElement,rhowAtIP,rhoiAtIP,&
             GasConstant,p0,T0,&
             XiAtIP(IPPerm),XiTAtIP,XiYcAtIP,XiPAtIP,XiEtaAtIP,&
             .TRUE.,.FALSE.,.TRUE.,.FALSE.)
        IF (XiAtIP(IPPerm) .NE. XiAtIP(IPPerm)) THEN
          PRINT *, "Darcy: XiAtIP", B1AtIP,D1AtIP,Xi0Tilde
          PRINT *, "Darcy:  XiAtIP", deltaInElement, GlobalRockMaterial % e1(RockMaterialID), bijAtIP
          PRINT *, "Darcy:  XiAtIP", Xi0tilde,SalinityAtIP
          PRINT *, "Darcy: XiAtIP", B1AtIP*B1AtIP + D1AtIP !1.0/(1.0 + 0.5*B1AtIP + SQRT(B1AtIP*B1AtIP + D1AtIP)
          CALL FATAL(SolverName,"XiAtIP is NaN")
        END IF
      CASE('none')
        XiTAtIP = 1.0_dp
      CASE DEFAULT
        CALL FATAL(FunctionName,'Unsupported phase change model: '//TRIM(PhaseChangeModel))
      END SELECT

      ! on Xi (directly or indirectly) dependent material parameters (incl. updates) at IP
      CALL ValidateSalinity(SalinityAtIP,XiAtIP(IPPerm),FunctionName)
      rhowAtIP  = rhowupdate(CurrentSolventMaterial,rhowAtIP,XiAtIP(IPPerm),SalinityAtIP,ConstVal) ! update

      IF (ConstVal) THEN
        rhowPAtIP = 0.0_dp
        rhowTAtIP = 0.0_dp
        rhoiPAtIP = 0.0_dp
        rhoiTAtIP = 0.0_dp    
      ELSE
        rhowPAtIP = rhowP(CurrentSolventMaterial,rhowAtIP,p0,PressureAtIP) ! update with new rhowAtIP
        rhowTAtIP = rhowT(CurrentSolventMaterial,rhowAtIP,T0,TemperatureAtIP)
        rhoiPAtIP = rhoiP(CurrentSolventMaterial,rhoiAtIP,p0,PressureAtIP)
        rhoiTAtIP = rhoiT(CurrentSolventMaterial,rhoiAtIP,T0,TemperatureAtIP)
      END IF
      IF (NoSalinity) THEN
        rhocAtIP    = 0.0_dp
        rhocPAtIP   = 0.0_dp
        rhocTAtIP   = 0.0_dp
        rhocYcAtIP  = 0.0_dp
        rhowYcAtIP  = 0.0_dp
        rhogwYcAtIP = 0.0_dp      
      ELSE
        rhocAtIP    = rhoc(CurrentSoluteMaterial,T0,p0,XiAtIP(IPPerm),TemperatureAtIP,PressureAtIP,SalinityAtIP,ConstVal)
        rhocPAtIP   = rhocP(CurrentSoluteMaterial,rhocAtIP,ConstVal)
        rhocTAtIP   = rhocT(CurrentSoluteMaterial,rhocAtIP,T0,TemperatureAtIP,ConstVal)
        rhocYcAtIP  = rhocYc(CurrentSoluteMaterial,rhocAtIP,XiAtIP(IPPerm),SalinityAtIP,ConstVal)
        IF (ConstVal) THEN
          rhowYcAtIP = 0.0_dp
        ELSE
          rhowYcAtIP = rhowYc(CurrentSolventMaterial,rhowAtIP,XiAtIP(IPPerm),SalinityAtIP)
        END IF
        rhogwYcAtIP = rhogwYc(rhowAtIP, rhocAtIP, rhowYcAtIP,rhocYcAtIP,XiAtIP(IPPerm),SalinityAtIP)
      END IF
      rhogwAtIP = rhogw(rhowAtIP,rhocAtIP,XiAtIP(IPPerm),SalinityAtIP)
      ! The general model conserves groundwater mass. The optional Henry
      ! benchmark mode instead assembles div(JgwD)=0.
      FlowBalanceWeight = MERGE(1.0_dp,rhogwAtIP,Boussinesq)
      !PRINT *, "rhogwAtIP", rhogwAtIP,rhocAtIP,XiAtIP(IPPerm),SalinityAtIP
      IF (OffsetDensity) THEN

        IPPermRhogw = RhoOffsetAtIPPerm(ElementID) + t
        ! density of whole ground (rock + water + ice + solutes)
        rhoGAtIP = rhoG(rhosAtIP,rhogwAtIP,rhoiAtIP,PorosityAtIP,SalinityAtIP,XiAtIP(IPPerm))
        IF (rhoGAtIP .NE. rhoGAtIP) THEN
          PRINT *,rhosAtIP,rhogwAtIP,rhoiAtIP,PorosityAtIP,SalinityAtIP,XiAtIP
          CALL FATAL(FunctionName,'rhoGAtIP is NaN')
        END IF
        RhoOffsetAtIP(IPPermRhoGW) = rhoGAtIP - rhogwAtIP
      END IF


      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! NEW !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      IF (ComputeFreshwaterHead) THEN
        IPPermFreshwaterHead = FreshwaterHeadAtIPPerm(ElementID) + t
        SELECT CASE(DIM)
        CASE(1)
          elevationAtIp = SUM( Basis(1:N)*Solver % Mesh % Nodes % x(1:N) )
        CASE(2)
          elevationAtIp = SUM( Basis(1:N)*Solver % Mesh % Nodes % y(1:N) )
        CASE DEFAULT
          elevationAtIp = SUM( Basis(1:N)*Solver % Mesh % Nodes % z(1:N) )
        END SELECT
        rhow0 = CurrentSolventMaterial % rhow0
        FreshwaterHeadAtIP(IPPermFreshwaterHead) = &
             (rhow0/rhogwAtIP)*(PressureAtIP/(rhow0*SQRT(SUM(gravity(1:DIM)*gravity(1:DIM)))) + elevationAtIp) &
             + ((rhogwAtIP - rhow0)/rhow0) * elevationAtIP
      END IF

      rhogwPAtIP = rhogwP(rhowPAtIP,rhocPAtIP,XiAtIP(IPPerm),SalinityAtIP)
      rhogwTAtIP = rhogwT(rhowTAtIP,rhocTAtIP,XiAtIP(IPPerm),SalinityAtIP)

      !IF ((rhogwAtIP .NE. rhogwAtIP) THEN ! sanity check
      !  PRINT *,"rhowgAtIP:",rhogwAtIP,XiAtIP(IPPerm),SalinityAtIP
      !  STOP
      !END IF

      ! conductivities at IP
      mugwAtIP = mugw(CurrentSolventMaterial,CurrentSoluteMaterial,&
           XiAtIP(IPPerm),T0,SalinityAtIP,TemperatureAtIP,ConstVal)
      IF (Exponential) THEN
        KgwAtIP = GetKgw(RockMaterialID,CurrentSolventMaterial,&
             mugwAtIP,XiAtIP(IPPerm),PorosityAtIP,MobilityLimit,Exponential,&
             impedancefactor=ExponentialParams % Impedance)
      ELSE
        KgwAtIP = GetKgw(RockMaterialID,CurrentSolventMaterial,&
             mugwAtIP,XiAtIP(IPPerm),PorosityAtIP,MobilityLimit,Exponential)
      END IF
      KgwpTAtIP = 0.0_dp
      KgwppAtIP = 0.0_dp
      IF (CryogenicSuction) THEN
        fwAtIP = fw(RockMaterialID,CurrentSolventMaterial,&
             Xi0Tilde,rhowAtIP,XiAtIP(IPPerm),GasConstant,TemperatureAtIP)
        KgwppAtIP = GetKgwpp(fwAtIP,XiPAtIP,KgwAtIP)
        KgwpTAtIP = GetKgwpT(fwAtIP,XiTAtIP,KgwAtIP)
      ELSE
        KgwppAtIP = KgwAtIP
        fwAtIP = 0.0_dp
        KgwpTAtIP = 0.0_dp
      END IF

      IF (ConstantElasticProperties) THEN
        ! constant properties
        EGAtIP = (GlobalRockMaterial % Es0(RockMaterialID))&
             /(1.0_dp - (GlobalRockMaterial % eta0(RockMaterialID)))
        nuGAtIP = GlobalRockMaterial % nuS0(RockMaterialID)        
      ELSE
        ! Elastic properties at IP
        EGAtIP = EG(CurrentSolventMaterial,RockMaterialID,XiAtIP(IPPerm),PorosityAtIP)
        nuGAtIP = nuG(CurrentSolventMaterial,RockMaterialID,XiAtIP(IPPerm),PorosityAtIP)
      END IF
      kappaGAtIP = kappaG(EGAtIP,nuGAtIP)
      !PRINT *,"kappaGAtIP",kappaGAtIP
      
      ! capacities at IP
      IF (HydroGeo) THEN   ! Simplifications: Xip=0 Xi=1 kappas=0
        CgwppAtIP = PorosityAtIP * rhogwPAtIP + rhogwAtIP * kappaGAtIP
      ELSE IF (Exponential) THEN
        CgwppAtIP = PorosityAtIP * rhogwAtIP * ExponentialParams % Beta * XiAtIP(IPPerm)
      ELSE IF (ConstantElasticProperties) THEN
        CgwppAtIP = rhogwAtIP*kappaGAtIP
        !PRINT *,"CgwppAtIP",CgwppAtIP
      ELSE
        CgwppAtIP = GetCgwpp(rhogwAtIP,rhoiAtIP,rhosAtIP,rhogwPAtIP,rhoiPAtIP,rhosPAtIP,&
             kappaGAtIP,XiAtIP(IPPerm),XiPAtIP,&
             RockMaterialID,PorosityAtIP)
        !PRINT *,"CgwppAtIP:",CgwppAtIP," KgwppAtIP", KgwppAtIP
      END IF
      CgwpTAtIP = GetCgwpT(rhogwAtIP,rhoiAtIP,rhosAtIP,rhogwTAtIP,rhoiTAtIP,rhosTAtIP,XiAtIP(IPPerm),XiTAtIP,PorosityAtIP)
      IF (.NOT.NoSalinity) THEN
        CgwpYcAtIP = GetCgwpYc(rhogwAtIP,rhoiAtIP,rhogwYcAtIP,XiAtIP(IPPerm),XiYcAtIP,PorosityAtIP)     
      END IF
      IF (ComputeDeformation) THEN
        IF(ConstantElasticProperties) THEN
          CgwpI1AtIP = rhogwAtIP*kappaGAtIP/3.0_dp
        ELSE
          CgwpI1AtIP = GetCgwpI1(rhogwAtIP,rhoiAtIP,XiAtIP(IPPerm),&
               kappaGAtIP,RockMaterialID)       
          IF (CgwpI1AtIP > 1.0d-03) THEN ! sanity check
            PRINT *,"CgwpI1AtIP", CgwpI1AtIP,&
               XiAtIP(IPPerm),rhogwAtIP,rhoiAtIP,kappaGAtIP, EGAtIP, nuGAtIP
            STOP
          END IF
        END IF
      END IF

 

      
      ! Darcy flux is needed by velocity-dependent solute dispersion even
      ! when the optional projected groundwater-flux output is absent.
      IF (FluxOutput .OR. ((.NOT.NoSalinity) .AND. (.NOT.ConstantDispersion))) THEN
        JgwDAtIP = GetJgwD(KgwppAtIP,KgwpTAtIP,KgwAtIP,gradpAtIP,gradTAtIP,&
            Gravity,rhogwAtIP,DIM,CryogenicSuction)
        !PRINT *, "JgwDAtIP", JgwDAtIP
        IF (FluxOutput) THEN
          GWfluxVar1 % Values(GWfluxPerm(ElementID) + t) = JgwDAtIP(1)
          GWfluxVar2 % Values(GWfluxPerm(ElementID) + t) = JgwDAtIP(2)
          IF (DIM == 3) GWfluxVar3 % Values(GWfluxPerm(ElementID) + t) = JgwDAtIP(3)
        END IF
      END IF
      
      JcFAtIP = 0._dp
      IF (.NOT.NoSalinity) THEN  
        IF (ConstantDispersion) THEN
          KcAtIP = GetConstKC(DispersionCoefficient)
        ELSE
          IF (ConstantDiffusion) THEN
            DmAtIP = MolecularDiffusionCoefficient
          ELSE
            DmAtIP = Dm(CurrentSoluteMaterial,N0,GasConstant,rhocAtIP,mugwAtIP,TemperatureAtIP)
          END IF
          KcAtIP = GetKc(RockMaterialID,DmAtIP,XiAtIP(IPPerm),JgwDAtIP,PorosityAtIP)
        END IF
        ! parameters for diffusion-dispersion flow
        r12AtIP = GetR(CurrentSoluteMaterial,CurrentSolventMaterial,GasConstant,&
             rhowAtIP,rhocAtIP,XiAtIP(IPPerm),TemperatureAtIP,SalinityAtIP)
        fcAtIP = 0.0_dp
        IF (SolutePhaseForces) &
             fcAtIP = GetFc(rhocAtIP,rhowAtIP,Gravity,r12AtIP,XiTAtIP,XiPAtIP,&
             XiAtIP(IPPerm),gradPAtIP,gradTAtIP)
        KcYcYcAtIP = GetKcYcYc(KcAtIP,r12AtIP,DirectFickian)
        JcFAtIP = GetJcF(KcYcYcAtIP,KcAtIP,fcAtIP,gradYcAtIP,SalinityAtIP)        
      END IF

      ! bedrock deformation velocity at IP
      vstarAtIP = 0.0_dp
      vstarAtIP(1) = ListGetElementReal( Vstar1_h, Basis, Element, Found, GaussPoint=t)
      vstarAtIP(2) = ListGetElementReal( Vstar2_h, Basis, Element, Found, GaussPoint=t)
      IF (DIM > 2) &
           vstarAtIP(3) = ListGetElementReal( Vstar3_h, Basis, Element, Found, GaussPoint=t)
      
      ! fluxes other than pressure induced at IP
      DO i=1,DIM
        fluxTAtIP(i) =  SUM(KgwpTAtIP(i,1:DIM)*gradTAtIP(1:DIM))
        fluxgAtIP(i) = rhogwAtIP * SUM(KgwAtIP(i,1:DIM)*Gravity(1:DIM))   !!
        IF ((fluxgAtIP(i) .NE. fluxgAtIP(i)) .OR. (fluxTAtIP(i) .NE. fluxTAtIP(i))) THEN
          PRINT *, "NaN in r.h.s. of Darcy fluxes"
          PRINT *, "flux(",i,")= Jgwg",fluxgAtIP(i),"+ JgwpT", fluxTAtIP(i)
          PRINT *, "KgwAtIP=",KgwAtIP(i,1:DIM)
          PRINT *, "KgwpTAtIP=",KgwpTAtIP(i,1:DIM)
          PRINT *, "gradTAtIP(1:DIM):", gradTAtIP(1:DIM)
          IF (KgwpTAtIP(i,1) .NE. KgwpTAtIP(i,1)) PRINT *,CryogenicSuction,fwAtIP,XiPAtIP,KgwAtIP
          PRINT *, "rhowAtIP=",rhowAtIP," rhocAtIP=",rhocAtIP
          PRINT *, "XiAtIP(",IPPerm,")=",XiAtIP(IPPerm)
          STOP
        END IF
      END DO

      ! composition of the matrix:
      ! -----------------------------------
      ! this term can be switched off
      ! time derivative (Cgwpp*dp/dt,v):
      IF (ActiveMassMatrix) THEN
        DO p=1,nd
          DO q=1,nd
            MASS(p,q) = MASS(p,q) + Weight * CgwppAtIP * Basis(q) * Basis(p)
          END DO
        END DO
      END IF
      
      DO p=1,nd
        DO q=1,nd
          ! advection term due to bedrock velocity (Cgwpp * (vstar.grad(u)),v)
          ! --------------------------------------------------------------------
          STIFF (p,q) = STIFF(p,q) + Weight * &
             CgwppAtIP * SUM(vstarAtIP(1:dim)*dBasisdx(q,1:dim)) * Basis(p)

          ! diffusion term ( Kgwpp * grad(p),grad(v))
          ! div(J_gwp) = d(Kgwpp_i,j dp/dx_j)/dx_i
          ! -----------------------------------
          StiffPQ = 0.0
          DO i=1,DIM
            DO j=1,DIM
              StiffPQ = StiffPQ + FlowBalanceWeight * KgwppAtIP(i,j) *&
                   dBasisdx(p,j)*dBasisdx(q,i)
            END DO
          END DO
          STIFF(p,q) = STIFF(p,q) + Weight * StiffPQ
        END DO
      END DO
      
      ! body forces
      !--------------------------------------
      DO p=1,nd     
        FORCE(p) = FORCE(p) + Weight * FlowBalanceWeight *&
             SUM(fluxgAtIP(1:DIM)*dBasisdx(p,1:DIM))
        ! The known JcF term is moved from the left-hand side of weak form
        ! (4.8) to the pressure right-hand side; no extra Basis(p) occurs.
        IF (.NOT.Boussinesq) &
          FORCE(p) = FORCE(p) + &
               Weight * GlobalRockMaterial % etak(RockMaterialID) *&
               (rhocAtIP - rhowAtIP)*SUM(JcFAtIP(1:DIM)*dBasisdx(p,1:DIM))
        FORCE(p) = FORCE(p) + Weight * LoadAtIP * Basis(p)
        IF (CryogenicSuction) &
             FORCE(p) = FORCE(p) + Weight * FlowBalanceWeight *&
             SUM(fluxTAtIP(1:DIM)*dBasisdx(p,1:DIM))
        IF (ComputeDt) THEN
          ! Move the thermal part of water mass storage to the right-hand side.
          FORCE(p) = FORCE(p) - Weight * CgwpTAtIP * Basis(p) * TemperatureDtAtIP
          IF (.NOT. NoSalinity) &
               FORCE(p) = FORCE(p) + Weight * CgwpYcAtIP * Basis(p) * SalinityDtAtIP ! dyc/dt + v* grad yc
        END IF
        IF (ComputeDeformation)  THEN       
          FORCE(p) = FORCE(p) &
               - Weight*CgwpI1AtIP* Basis(p)* StressInvDtAtIP
          !IF (GetTimeStep() > 2) &
          !     PRINT *,"CgwpI1AtIP:",CgwpI1AtIP,"NodalStressInvDt(1:N):",NodalStressInvDt(1:N)
        END IF

      END DO
    END DO

    IF(TransientSimulation) CALL Default1stOrderTime(MASS,STIFF,FORCE)
    CALL CondensateP( nd-nb, nb, STIFF, FORCE )
    CALL DefaultUpdateEquations(STIFF,FORCE)
    !------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixDarcy
  !------------------------------------------------------------------------------


  ! Assembly of the matrix entries arising from the Neumann and Robin conditions
  !------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixBCDarcy( Element,  element_id, n, nd, CurrentSoluteMaterial)

    IMPLICIT NONE
    !------------------------------------------------------------------------------
    INTEGER :: n, nd, element_id
    TYPE(Element_t), POINTER :: Element
    TYPE(SoluteMaterial_t), POINTER :: CurrentSoluteMaterial
    !------------------------------------------------------------------------------
    !REAL(KIND=dp) :: Flux(n), Coeff(n), Pressure(n), FluxAtIP, Weight
    REAL(KIND=dp) :: FluxAtIP, Weight
    REAL(KIND=dp) :: Basis(nd),dBasisdx(nd,3),DetJ,LoadAtIP,WeakPressure(nd),PressureCond(n),&
         BoundarySalinity(n),InflowSalinity(n)
    REAL(KIND=dp) :: MASS(nd,nd),STIFF(nd,nd), FORCE(nd), LOAD(nd),C
    REAL(KIND=dp) :: GasConstant, N0, DeltaT, T0, p0, eps, Gravity(3) ! constants read only once
    REAL(KIND=dp) :: fluxgAtIP(3), rhowAtIP, rhoiAtIP, rhocAtIP, rhogwAtIP,&
         KgwAtIP(3,3), XiAtIP, Xi0Tilde, XiTAtIP, XiPAtIP, XiYcAtIP, XiEtaAtIP,&
         mugwAtIP, deltaInElement, Swres, IFdeltaT

    REAL(KIND=dp) :: PressureAtIP, PorosityAtIP, SalinityAtIP, TemperatureAtIP, NormalAtIP(3)
    !REAL(KIND=dp), POINTER :: Nvector(:)
    LOGICAL :: Stat,Found,FluxCondition,WeakDirichletCond,ConstVal,ConstantsRead,Recharge,Boussinesq,&
         BoundaryNoSalinity,BoundarySalinityCondition,InflowSalinityCondition
    INTEGER :: i,t,p,q,DIM,body_id, other_body_id, material_id, RockMaterialID
    INTEGER, POINTER :: NodeIndexes(:)!, NPerm(:)
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(ValueList_t), POINTER :: BoundaryCondition, ParentMaterial
    TYPE(ExponentialParameters_t) :: ExponentialParams
    TYPE(Nodes_t) :: Nodes
    TYPE(Element_t), POINTER ::  ParentElement
    CHARACTER(LEN=MAX_NAME_LEN) :: BoundaryPhaseChangeModel
    !TYPE(Variable_t), POINTER :: NormalSolution
    
    CHARACTER(LEN=MAX_NAME_LEN), PARAMETER :: FunctionName='PermafrostGroundwaterFlow (LocalMatrixBCDarcy)'

    SAVE Nodes,DIM,ConstantsRead,GasConstant, N0, DeltaT, T0, p0, eps, Gravity
    !------------------------------------------------------------------------------
    BoundaryCondition => GetBC()
    IF (.NOT.ASSOCIATED(BoundaryCondition) ) RETURN
    
    FluxCondition = .FALSE.
    Recharge = .FALSE.

    ! If we have dirichlet condition active do not do anything here.
    IF( ListCheckPresent( BoundaryCondition,TRIM(VarName) ) ) THEN
      PressureCond(1:n) = GetReal(BoundaryCondition, TRIM(VarName)//" Condition", Found)
      IF(Found) THEN
        IF (ALL(PressureCond(1:n) > 0.0_dp) ) RETURN
      ELSE
        RETURN
      END IF
    END IF
    
    WeakPressure(1:n) = GetReal( BoundaryCondition,'Imposed '// TRIM(VarName), WeakDirichletCond)

    IF(.NOT.ConstantsRead) THEN
      ConstantsRead = &
           ReadPermafrostConstants(Model, FunctionName, DIM, GasConstant, N0, DeltaT, T0, p0, eps, Gravity)
      IF(InfoActive(30)) THEN
        PRINT *, "BCSolute: (Constantsread) ", GasConstant, N0, DeltaT, T0, p0, eps, Gravity, ConstantsRead
      END IF
    END IF
    
    IF (WeakDirichletCond) THEN
      CALL INFO(FunctionName,'Setting weak condition (ignoring recharge and flux)',Level=12)
      C = ListGetCReal( BoundaryCondition,TRIM(VarName)//' Transfer coefficient',UnfoundFatal=.TRUE.) 
    ELSE
      FluxCondition = (GetElementDim(Element) == DIM-1)       
    END IF
    
    IF (FluxCondition) THEN
      body_id = GetInteger(BoundaryCondition,'Permafrost Target Body', Found)

      ! inquire parent element and material
      IF (Found) THEN
        ParentElement => Element % BoundaryInfo % Right
        IF(ASSOCIATED(ParentElement) ) THEN
          IF ( (body_id /= ParentElement % BodyId) ) ParentElement => NULL()
        END IF
        IF(.NOT. ASSOCIATED(ParentElement) ) THEN
          ParentElement => Element % BoundaryInfo % Left
          IF( ASSOCIATED(ParentElement)) THEN
            IF ( (body_id /= ParentElement % BodyId) ) CALL FATAL(FunctionName, "Could not find parent element body")
          ELSE
            RETURN
          END IF
        END IF
      ELSE    
        other_body_id = Element % BoundaryInfo % outbody      
        IF (other_body_id < 1) THEN ! only one body in calculation
          ParentElement => Element % BoundaryInfo % Right
          IF ( .NOT. ASSOCIATED(ParentElement) ) ParentElement => Element % BoundaryInfo % Left
        ELSE ! we are dealing with a body-body boundary and assume that the normal is pointing outwards
          ParentElement => Element % BoundaryInfo % Right
          IF (ParentElement % BodyId == other_body_id) ParentElement => Element % BoundaryInfo % Left
        END IF
        body_id = ParentElement % BodyId
      END IF
        
      ! all the above was just so we can get the material properties of the parent element...      
      material_id = ListGetInteger(Model % Bodies(body_id) % Values, 'Material', Found)
      IF (.NOT.Found) CALL FATAL(FunctionName,'Parent Material ID in BC not found')
      !PRINT *,"Parent Material ID",  body_id,  material_id
      ParentMaterial => Model % Materials(material_id) % Values
      IF (.NOT. ASSOCIATED(ParentMaterial)) THEN
        WRITE(Message,*)&
             'No material values found for body no ', body_id,&
             ' under material id ', material_id
        CALL FATAL(FunctionName,Message)
      END IF

      ! Get stuff from SIF Material section
      Material => GetMaterial(ParentElement)
      IF (ElementWiseRockMaterial) THEN
        RockMaterialID = ParentElement % ElementIndex  ! each element has it's own set of parameters
      ELSE
        !RockMaterialID = ListGetInteger(ParentMaterial,'Rock Material ID', Found,UnfoundFatal=.TRUE.)
        RockMaterialID = ListGetInteger(Material,'Rock Material ID', Found)
        IF (.NOT.Found) THEN
          WRITE (Message,*) 'ParentElement % ElementIndex',ParentElement % ElementIndex
          CALL FATAL(FunctionName, Message)
          !PRINT *,"Rock Material ID",RockMaterialID
          !STOP
        END IF
      END IF

      ConstVal = GetLogical(ParentMaterial,'Constant Permafrost Properties',Found)
      IF (ConstVal) &
           CALL INFO(FunctionName,'"Constant Permafrost Properties" set toPermafrost_HTEQ.F90: true',Level=9)
      Boussinesq = GetLogical(ParentMaterial,'Boussinesq Groundwater Flow',Found)
      BoundaryNoSalinity = GetLogical(ParentMaterial,'No Salinity',Found)
      BoundaryPhaseChangeModel = &
           ReadPermafrostPhaseChangeModel(ParentMaterial,FunctionName)
      IF (BoundaryPhaseChangeModel == 'exponential') &
           CALL ReadExponentialParameters(ParentMaterial,ExponentialParams,FunctionName)
    END IF

    CALL GetElementNodes( Nodes )
    STIFF = 0._dp
    FORCE = 0._dp
    LOAD = 0._dp

    InflowSalinity(1:n) = &
         GetReal(BoundaryCondition,'Advective Inflow Salinity',InflowSalinityCondition)
    BoundarySalinity(1:n) = &
         GetReal(BoundaryCondition,'Salinity',BoundarySalinityCondition)
    IF (InflowSalinityCondition .AND. BoundarySalinityCondition) &
         CALL FATAL(FunctionName,'Use either "Salinity" or '//&
         '"Advective Inflow Salinity", not both')

 
    ! Numerical integration:
    !-----------------------
    IF (FluxCondition .OR. WeakDirichletCond) THEN ! spare us, if natural BC
      IP = GaussPoints( Element )
      DO t=1,IP % n
        ! Basis function values & derivatives at the integration point:
        !--------------------------------------------------------------
        stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
             IP % W(t), detJ, Basis, dBasisdx )
        Weight = IP % s(t) * DetJ
        !NodeIndexes => Element % NodeIndexes
        FluxAtIP = ListGetElementReal(Recharge_h, Basis, Element, Recharge)

        IF (Recharge) THEN
          FluxCondition = .TRUE.
          ! Variables (Temperature, Porosity, Pressure, Salinity) at IP
          !TemperatureAtIP = ListGetElementReal( TemperatureBC_h, Basis=Basis, Element=Element, Found=Found, GaussPoint=t)
          !IF (FluxAtIP > 0.0) PRINT *, "Recharge=", FluxAtIP
          TemperatureAtIP = ListGetElementRealParent( Temperature_h, Basis=Basis, Element=Element, Found=Found )
          IF (.NOT.Found) CALL FATAL(SolverName,'Temperature in BC not found')
          PorosityAtIP = ListGetElementRealParent( Porosity_h, Basis=Basis, Element=Element, Found=Found)
          IF (.NOT.Found) CALL FATAL(SolverName,'Porosity in BC not found')
          PressureAtIP = ListGetElementRealParent( Pressure_h, Basis=Basis, Element=Element, Found=Found)
          !SalinityAtIP = ListGetElementReal( SalinityBC_h, Basis, Element, Found, GaussPoint=t)

          SalinityAtIP = 0.0_dp ! WE ASSUME FRESHWATER INFLOW!!!
          rhogwAtIP =  rhow(CurrentSolventMaterial,T0,p0,TemperatureAtIP,PressureAtIP,ConstVal)! WE ASSUME FRESHWATER INFLOW!!!
          IF (.NOT.Boussinesq) FluxAtIP = FluxAtIP*rhogwAtIP
        ELSE
          FluxAtIP = ListGetElementReal(GWFlux_h, Basis, Element, FluxCondition)
          IF (FluxCondition) THEN
            TemperatureAtIP = &
                 ListGetElementRealParent(Temperature_h,Basis,Element,Found)
            IF (.NOT.Found) CALL FATAL(FunctionName,'Temperature not found')
            PorosityAtIP = &
                 ListGetElementRealParent(Porosity_h,Basis,Element,Found)
            IF (.NOT.Found) CALL FATAL(FunctionName,'Porosity not found')
            PressureAtIP = &
                 ListGetElementRealParent(Pressure_h,Basis,Element,Found)
            IF (.NOT.Found) CALL FATAL(FunctionName,'Pressure not found')
            IF (BoundaryNoSalinity) THEN
              SalinityAtIP = 0.0_dp
            ELSE
              SalinityAtIP = &
                   ListGetElementRealParent(Salinity_h,Basis,Element,Found)
              IF (.NOT.Found) CALL FATAL(FunctionName,'Salinity not found')
              ! Use the upwind composition when converting volume flux to
              ! mass flux: exterior salinity at inflow, interior at outflow.
              IF (FluxAtIP > 0.0_dp) THEN
                IF (InflowSalinityCondition) THEN
                  SalinityAtIP = SUM(Basis(1:n)*InflowSalinity(1:n))
                ELSE IF (BoundarySalinityCondition) THEN
                  SalinityAtIP = SUM(Basis(1:n)*BoundarySalinity(1:n))
                ELSE
                  CALL FATAL(FunctionName,'Groundwater enters through a boundary; '//&
                       'set "Advective Inflow Salinity" or "Salinity" on that boundary')
                END IF
              END IF
            END IF

            rhowAtIP = rhow(CurrentSolventMaterial,T0,p0,&
                 TemperatureAtIP,PressureAtIP,ConstVal)
            rhoiAtIP = rhoi(CurrentSolventMaterial,T0,p0,&
                 TemperatureAtIP,PressureAtIP,ConstVal)
            Xi0Tilde = GetXi0Tilde(RockMaterialID,PorosityAtIP)
            deltaInElement = delta(CurrentSolventMaterial,eps,DeltaT,T0,GasConstant)

            SELECT CASE(BoundaryPhaseChangeModel)
            CASE('powerlaw')
              XiAtIP = GetXiPowerlaw(0.011_dp,-0.66_dp,9.8d-08,&
                   CurrentSolventMaterial % rhow0,&
                   GlobalRockMaterial % rhos0(RockMaterialID),&
                   T0,TemperatureAtIP,PressureAtIP,PorosityAtIP)
              CALL ValidateLiquidFraction(XiAtIP,ParentMaterial,FunctionName)
            CASE('exponential')
              XiAtIP = GetXiExponential(T0,TemperatureAtIP,&
                   ExponentialParams % Swres,ExponentialParams % DeltaT)
              CALL ValidateLiquidFraction(XiAtIP,ParentMaterial,FunctionName)
            CASE('linear')
              Swres = GetConstReal(ParentMaterial,'Linear Swres',Found)
              IFdeltaT = GetConstReal(ParentMaterial,'Linear deltaT',Found)
              XiAtIP = GetXiLinear(T0,TemperatureAtIP,Swres,IFdeltaT)
              CALL ValidateLiquidFraction(XiAtIP,ParentMaterial,FunctionName)
            CASE('hartikainen')
              CALL GetXiHartikainen(RockMaterialID,ParentMaterial,&
                   CurrentSoluteMaterial,CurrentSolventMaterial,&
                   TemperatureAtIP,PressureAtIP,SalinityAtIP,PorosityAtIP,&
                   Xi0Tilde,deltaInElement,rhowAtIP,rhoiAtIP,&
                   GasConstant,p0,T0,&
                   XiAtIP,XiTAtIP,XiYcAtIP,XiPAtIP,XiEtaAtIP,&
                   .FALSE.,.FALSE.,.FALSE.,.FALSE.)
            CASE('none')
              XiAtIP = 1.0_dp
            CASE DEFAULT
              CALL FATAL(FunctionName,'Unsupported phase change model: '//&
                   TRIM(BoundaryPhaseChangeModel))
            END SELECT

            CALL ValidateSalinity(SalinityAtIP,XiAtIP,FunctionName)
            rhowAtIP = rhowupdate(CurrentSolventMaterial,rhowAtIP,&
                 XiAtIP,SalinityAtIP,ConstVal)
            IF (BoundaryNoSalinity) THEN
              rhocAtIP = 0.0_dp
            ELSE
              rhocAtIP = rhoc(CurrentSoluteMaterial,T0,p0,XiAtIP,&
                   TemperatureAtIP,PressureAtIP,SalinityAtIP,ConstVal)
            END IF
            rhogwAtIP = rhogw(rhowAtIP,rhocAtIP,XiAtIP,SalinityAtIP)

            ! The prescribed value is an inward-positive volumetric flux.
            ! The general mass balance converts it to groundwater mass flux;
            ! the Boussinesq volume balance retains the prescribed value.
            IF (.NOT.Boussinesq) FluxAtIP = FluxAtIP*rhogwAtIP
          END IF
        END IF
        
       
        IF (Fluxcondition) THEN
          FORCE(1:nd) = FORCE(1:nd) + Weight * FluxAtIP * Basis(1:nd)
          !PRINT *,"FluxCondition", body_id, material_id
          ! Given pressure, weakly imposed
          !----------------------------------------------------------------------
        ELSE IF (WeakDirichletCond) THEN
          PressureAtIP = SUM(WeakPressure(1:n)*Basis(1:n))
          DO p=1,nd
            DO q=1,nd
              STIFF(p,q) = STIFF(p,q) + Weight * C * Basis(q) * Basis(p)
            END DO
          END DO
          FORCE(1:nd) = FORCE(1:nd) + Weight * C * PressureAtIP * Basis(1:nd)
        END IF
      END DO
      CALL DefaultUpdateEquations(STIFF,FORCE)
    END IF
    !------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixBCDarcy
  !------------------------------------------------------------------------------

END SUBROUTINE PermafrostGroundwaterFlow
!------------------------------------------------------------------------------

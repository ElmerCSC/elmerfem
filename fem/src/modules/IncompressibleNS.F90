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
!/******************************************************************************
! *
! *  Module for the solution of incompressible Navier-Stokes equation.
! *  Utilizes multithreading and vectorization features initially introduced by Mikko Byckling.
! *  Replaces partly the legacy solver FlowSolve which is not optimized.
! *
! *  Named "IncompressibleNS" -- formerly "IncompressibleNSVec"; that name now
! *  fronts this file (see IncompressibleNSVec.F90) purely so sifs naming it
! *  directly keep working.
! *
! *  Authors: Mika Malinen, Juhani Kataja, Juha Ruokolainen, Peter Råback, Thomas Zwinger
! *  Email:   elmeradm@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Created: 28.01.2019
! *
!/*****************************************************************************/

MODULE IncompressibleLocalForms

  USE DefUtils
  USE MaterialModels, ONLY : TurbulentViscosityVec

  ! The condensed velocity bubble coefficients, current and previous timestep,
  ! for every BULK element of the mesh -- LCondensate addresses them (via
  ! BubbleHistoryGetPrev/BubbleHistorySetCur, MatrixAssembly.F90) by
  ! Element % ElementIndex, which is a mesh index and not a running count of
  ! the elements this solver happens to be active on. They live on
  ! Solver % Variable's own BubbleValues/BubblePrevValues/BubbleStride
  ! (Types.F90), not a separate array here, since a condensed bubble's value
  ! is conceptually part of this same Flow Solution field.
  !
  ! BubbleStride (set via DefaultBubbleHistoryUpdate, in IncompressibleNSSolver)
  ! is the distance between two elements' blocks, and it is
  ! dim*MAX(MaxBDOFs,MaxElementNodes) and NOT dim*nb. Keying the stride on
  ! the element's own nb misplaces every block
  ! after the first element whose nb differs from the mesh maximum: on a
  ! mixed tri/quad mesh ("-tri b:1 -quad b:3") the blocks then overlap and
  ! elements read each other's bubbles. Only nb of the MaxBDOFs slots in a
  ! block are written; the rest stay zero.

  ! Per-thread handle/cache storage for LocalBulkMatrix and EffectiveViscosityVec.
  ! NOT THREADPRIVATE (Windows/GCC emutls bug inherits master's ALLOCATABLE/POINTER
  ! THREADPRIVATE data into workers instead of giving independent copies). Instead,
  ! this is a plain module-level array indexed by omp_get_thread_num()+1; each thread
  ! only ever touches its own slot in the parallel bulk-assembly loop. Slot 1 is filled
  ! by the serial InitHandles=.TRUE. pass (element 1); IncompressibleNSSolver then
  ! broadcasts slot 1 to all other slots before the parallel region starts, so every
  ! thread enters with identical resolved handle configuration.
  TYPE :: NSHandles_t
    TYPE(ValueHandle_t) :: Dens_h, Load_h(3)
    TYPE(ValueHandle_t) :: PorousRes_h, PorousResC_h(3)
    TYPE(ValueHandle_t) :: Visc_h, ViscModel_h, ViscExp_h, ViscCritical_h, &
        ViscNominal_h, ViscDiff_h, ViscTrans_h, ViscYasuda_h, ViscGlenExp_h, ViscGlenFactor_h, &
        ViscArrSet_h, ViscArr_h, ViscTLimit_h, ViscRate1_h, ViscRate2_h, ViscEne1_h, ViscEne2_h, &
        ViscTemp_h, ViscSmag_h
    ! "Compressibility Model" = "Thermal": Boussinesq-type rho(T), see LocalBulkMatrix.
    TYPE(ValueHandle_t) :: CompressModel_h, HeatExpansionCoeff_h, CompressRefTemp_h
    ! Body Force "Boussinesq": the plain buoyancy-only approximation, exactly as
    ! in FlowSolve.F90 -- rho stays constant everywhere except this one load term.
    TYPE(ValueHandle_t) :: Boussinesq_h
    ! "Compressibility Model" = "Perfect Gas": rho(p,T) = (p+p0)/(R*T), same
    ! keywords and formula as HeatSolve.F90's own Perfect Gas branch.
    TYPE(ValueHandle_t) :: SpecHeatRatio_h, HeatCapacity_h, RefPressure_h
    REAL(KIND=dp) :: R = 8.314_dp, NewtonRelax = 0.0_dp
    LOGICAL :: ConstantVisc = .FALSE., Visited = .FALSE., GotRelax = .FALSE.
    LOGICAL :: SaveShear = .FALSE., SaveVisc = .FALSE., SaveWeight = .FALSE.
    TYPE(Variable_t), POINTER :: ShearVar => NULL(), ViscVar => NULL(), WeightVar => NULL()
    TYPE(Variable_t), POINTER :: CompressTempVar => NULL()
    ! ALE: "Mesh Velocity" (MeshSolve's "Compute Mesh Velocity"), if present.
    ! Subtracted from the convecting velocity, as FlowSolve.F90 does.
    TYPE(Variable_t), POINTER :: MeshVeloVar => NULL()
  END TYPE NSHandles_t
  TYPE(NSHandles_t), ALLOCATABLE :: NSHandles(:)

  ! The exported Shearrate/Viscosity/Viscosity Weight fields are GLOBAL mesh
  ! variables that the assembly accumulates into, so they must be zeroed exactly
  ! once per solve -- not once per thread, which would let a late starting thread
  ! wipe what the others had already summed. Handle resolution is per thread;
  ! this is not. Set .FALSE. before the serial first element and raised by it, so
  ! every thread in the parallel region afterwards only ever reads it.
  LOGICAL :: ViscVarsZeroed = .FALSE.
  ! The integration rule probe. Module scope and not one slot per thread on
  ! purpose: the probe re-enters LocalBulkMatrix in a SERIAL sweep of its own
  ! after the threaded assembly loop, so neither this state nor the re-entered
  ! assembly needs locking. The bookkeeping half is IntegRuleProbe_t in
  ! SolverBasics; what is here is the assembly, and the state the assembly must
  ! not disturb while NSProbe % Override is set -- the glue to the global matrix,
  ! the bubble coefficients (Solver % Variable's BubbleValues/BubblePrevValues),
  ! and the saved shearrate/viscosity fields.
  TYPE(IntegRuleProbe_t), SAVE :: NSProbe

  ! Rotating frame of reference: Body Force "Angular Velocity(3)", resolved per
  ! BODY in IncompressibleNSSolver (serially, before the threaded assembly) so
  ! that LocalBulkMatrix only ever reads a plain array. Same keyword and
  ! semantics as FlowSolve.F90: only the array form selects a rotating frame.
  ! The component form "Angular Velocity 1..3" means a rotating conductor in
  ! the lab frame to MagnetoDynamics and is deliberately not read here.
  LOGICAL :: NSRotating = .FALSE.
  REAL(KIND=dp), ALLOCATABLE :: NSAngVel(:,:)

  ! Porous media (Material "Porous Media" + "Porous Resistivity"), as
  ! FlowSolve.F90: a Darcy drag mu*R_i*u_i in momentum equation i. Resolved per
  ! BODY in IncompressibleNSSolver: NSPorousMode = 0 none, 1 constant array
  ! "Porous Resistivity(n)" (values in NSPorousR), 2 components
  ! "Porous Resistivity 1..3", 3 scalar "Porous Resistivity" for all
  ! components. Modes 2 and 3 are read through handles at the integration
  ! points, so they may vary in space or depend on variables.
  LOGICAL :: NSPorous = .FALSE.

  ! "Stabilization Method = VMS": residual-based variational multiscale
  ! stabilisation, see the VMS block in LocalBulkMatrix. Set in
  ! IncompressibleNSSolver before the (threaded) assembly.
  LOGICAL :: NSVMS = .FALSE.
  INTEGER, ALLOCATABLE :: NSPorousMode(:)
  REAL(KIND=dp), ALLOCATABLE :: NSPorousR(:,:)

CONTAINS

!------------------------------------------------------------------------------
! Assemble local finite element matrix for a single bulk element and glue
! it to the global matrix. Routine is vectorized and multithreaded.
!------------------------------------------------------------------------------
  SUBROUTINE LocalBulkMatrix(Element, n, nd, ntot, dim, &
       DivCurlForm, GradPVersion, SpecificLoad, StokesFlow, &
       dt, LinearAssembly, nb, Newton, Transient, InitHandles, SchurSolver, &
       PStab, PStabCoeff, PStabHmode )
!------------------------------------------------------------------------------
    USE LinearForms
    IMPLICIT NONE

    TYPE(Element_t), POINTER, INTENT(IN) :: Element
    INTEGER, INTENT(IN) :: n, nd, ntot, dim, nb
    LOGICAL, INTENT(IN) :: DivCurlForm, GradPVersion, SpecificLoad, StokesFlow
    REAL(KIND=dp), INTENT(IN) :: dt
    LOGICAL, INTENT(IN) :: LinearAssembly, Newton, Transient
    LOGICAL, INTENT(INOUT) :: InitHandles
    TYPE(Solver_t), POINTER :: SchurSolver
    LOGICAL, INTENT(IN) :: PStab
    REAL(KIND=dp), INTENT(IN) :: PStabCoeff
    INTEGER, INTENT(IN) :: PStabHmode
!------------------------------------------------------------------------------
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes

    LOGICAL :: Stat, Found

    ! Axisymmetric (no swirl): CurrentCoordinateSystem() reads a plain
    ! immutable module integer (see CoordinateSystems.F90), so calling it
    ! straight from every thread's copy of this routine, rather than caching
    ! it once outside the parallel loop as e.g. HeatSolve.F90 does, is safe.
    LOGICAL :: IsAxiSymmetric

    REAL(KIND=dp), TARGET :: MASS(ntot*(dim+1),ntot*(dim+1)), &
        STIFF(ntot*(dim+1),ntot*(dim+1)), FORCE(ntot*(dim+1))
    REAL(KIND=dp) :: NodalSol(dim+1,ntot)
    REAL(KIND=dp) :: PrevNodalSol(dim+1,ntot)
    REAL(KIND=dp) :: s, rho

    ! "Compressibility Model" = "Thermal": rho = rho0*(1-beta*(T-Tref)), see the
    ! rho(T) block below and the extra (dofs,i) stiffness term after the
    ! continuity/pressure coupling. NodalTemp/NodalTempPrev are sized "n", the
    ! same node count "Density" itself is read on -- Temperature is assumed P1.
    ! "Perfect Gas" shares that same (dofs,i) term -- see drhodx below -- but
    ! its own rho(p,T) additionally depends on the solver's own pressure DOF,
    ! frozen at the previous (Picard) iterate via VeloPresVec(:,dofs). Its
    ! transient d(rho)/dt splits into a genuine MASS(dofs,dofs) term (the
    ! pressure half) and a two-time-level load (the temperature half) -- see
    ! both next to "PerfectGasCompressible" below.
    LOGICAL :: ThermalCompressible, BoussinesqOn, PerfectGasCompressible
    CHARACTER(LEN=MAX_NAME_LEN) :: CompressModelStr
    REAL(KIND=dp) :: HeatExpansionCoeffVal, CompressRefTempVal, GravityVec(3)
    REAL(KIND=dp) :: SpecHeatRatioVal, HeatCapacityVal, RefPressureVal, GasConstantVal
    REAL(KIND=dp) :: NodalTemp(n), NodalTempPrev(n)
    ! ALE mesh velocity w: VeloVec below holds the convecting velocity u - w.
    LOGICAL :: MeshVeloOn
    REAL(KIND=dp) :: NodalMeshVelo(3,n)
    REAL(KIND=dp), ALLOCATABLE :: MeshVeloVec(:,:)
    ! Rotating frame (Body Force "Angular Velocity(3)"): Omega of this body and
    ! the Coriolis matrix C, (Omega x u)_i = C_ij u_j.
    LOGICAL :: Rotating
    REAL(KIND=dp) :: Omega(3), CoriolisC(3,3)
    ! Porous media: DragVec(:,i) = mu*R_i at the integration points.
    LOGICAL :: Porous
    REAL(KIND=dp), ALLOCATABLE :: DragVec(:,:)
    ! VMS: the body force without the Newton load, and the VMS parts of the
    ! mass matrix and load, see the VMS block.
    REAL(KIND=dp), ALLOCATABLE :: LoadPhys(:,:), VMSMass(:,:,:,:), VMSLoad(:,:)
    REAL(KIND=dp), ALLOCATABLE :: CoordAtIp(:,:)
    REAL(KIND=dp), ALLOCATABLE :: drhodx(:,:), rhoPrevVec(:), TempAtIp(:), TempPrevAtIp(:), &
        dTempdx(:,:), dPressuredx(:,:), CompressWeight(:)
    REAL(KIND=dp), POINTER :: GravityWork(:,:)

    REAL(KIND=dp), ALLOCATABLE :: BasisVec(:,:), dBasisdxVec(:,:,:), DetJVec(:), &
        rhoVec(:), VeloPresVec(:,:), loadAtIpVec(:,:), VelocityMass(:,:), &
        PressureMass(:,:), ForcePart(:), &
        PlainWeightVec(:), RadiusVec(:), HoopWeightVec(:), &
        weight_a(:), weight_b(:), weight_c(:), tauVec(:), PrevTempVec(:), PrevPressureVec(:), &
        VeloVec(:,:), PresVec(:), GradVec(:,:,:), ConvVec(:,:), MassPart(:,:)
    REAL(KIND=dp), POINTER :: muVec(:), LoadVec(:)
    REAL(KIND=dp), ALLOCATABLE :: muDerVec0(:),g(:,:,:),StrainRateVec(:,:,:)
    REAL(KIND=dp), ALLOCATABLE :: gN(:,:,:), GradVecN(:,:,:)
    ! Trial basis of the Newton terms: BasisVec without its bubble columns.
    ! See the comment where it is set.
    REAL(KIND=dp), ALLOCATABLE :: NewtonTrialVec(:,:)
    ! Caller-owned scratch for the viscosity vector; see EffectiveViscosityVec.
    REAL(KIND=dp), ALLOCATABLE, TARGET :: ViscWork(:)
    REAL(kind=dp) :: stifford(ntot,ntot,dim+1,dim+1), jacord(ntot,ntot,dim+1,dim+1), &
        JAC(ntot*(dim+1),ntot*(dim+1) )

    INTEGER :: t, i, j, k, p, q, ngp, allocstat, elemdim
    INTEGER :: DOFs, tid, nProbe
    REAL(KIND=dp) :: Kfam, hStab, VNorm, PeStab
    ! Set by LCondensate when the candidate rule the probe is walking cannot
    ! integrate the bubble block; see there.
    LOGICAL :: ProbeReject
    CHARACTER(*), PARAMETER :: Caller = 'IncompressibleNSSolver::LocalBulkMatrix'

!DIR$ ATTRIBUTES ALIGN:64 :: BasisVec, dBasisdxVec, DetJVec, rhoVec, VeloPresVec, loadAtIpVec
!DIR$ ATTRIBUTES ALIGN:64 :: MASS, STIFF, FORCE, weight_a, weight_b, weight_c
!------------------------------------------------------------------------------

    ! Dens_h/Load_h and (inside EffectiveViscosityVec) the viscosity handles live in
    ! NSHandles(tid) — a per-thread slot, not SAVE/THREADPRIVATE. See NSHandles_t above.
    tid = 1
    !$ tid = OMP_GET_THREAD_NUM() + 1

    ASSOCIATE( Dens_h => NSHandles(tid) % Dens_h, Load_h => NSHandles(tid) % Load_h, &
        PorousRes_h => NSHandles(tid) % PorousRes_h, PorousResC_h => NSHandles(tid) % PorousResC_h, &
        CompressModel_h => NSHandles(tid) % CompressModel_h, &
        HeatExpansionCoeff_h => NSHandles(tid) % HeatExpansionCoeff_h, &
        CompressRefTemp_h => NSHandles(tid) % CompressRefTemp_h, &
        Boussinesq_h => NSHandles(tid) % Boussinesq_h, &
        SpecHeatRatio_h => NSHandles(tid) % SpecHeatRatio_h, &
        HeatCapacity_h => NSHandles(tid) % HeatCapacity_h, &
        RefPressure_h => NSHandles(tid) % RefPressure_h )

    CALL GetElementNodesVec( Nodes )
    STIFF = 0._dp
    MASS  = 0._dp
    FORCE = 0._dp
    JAC   = 0._dp
    JacOrd = 0._dp
    stifford = 0._dp

    DOFs = dim + 1

    ! The size of the block that reaches the global matrix, which is the only
    ! thing the probe may judge a rule on: where there are bubbles they are
    ! condensed out below, so their rows are assembled but never glued.
    nProbe = ntot*DOFs
    IF( nb > 0 ) nProbe = nd*DOFs
    ProbeReject = .FALSE.

    ! Numerical integration:
    !-----------------------
    ! While the probe is walking its ladder it dictates the rule, so that the
    ! re-assembly differs from the real one in the quadrature and nothing else.
    IF( NSProbe % Override ) THEN
      IP = IntegRuleProbeRule( NSProbe, Element )
    ELSE
      IP = GaussPointsAdapt(Element)
    END IF
    ngp = IP % n

    ElemDim = Element % Type % Dimension

    ! Storage size depending ngp
    !-------------------------------------------------------------------------------

    ALLOCATE(BasisVec(ngp,ntot), dBasisdxVec(ngp,ntot,3), DetJVec(ngp), &
        rhoVec(ngp), VeloVec(ngp, dim), PresVec(ngp), velopresvec(ngp,dofs), LoadAtIpVec(ngp,dim+1), &
        weight_a(ngp), weight_b(ngp), weight_c(ngp), tauVec(ngp), PrevTempVec(ngp), &
        PrevPressureVec(ngp), GradVec(ngp,dim,dim), ConvVec(ngp,ntot), &
        MassPart(ntot,ntot), PlainWeightVec(ngp), RadiusVec(ngp), HoopWeightVec(ngp), &
        drhodx(ngp,dim), rhoPrevVec(ngp), TempAtIp(ngp), TempPrevAtIp(ngp), CompressWeight(ngp), &
        dTempdx(ngp,dim), dPressuredx(ngp,dim), MeshVeloVec(ngp,dim), CoordAtIp(ngp,3), &
        DragVec(ngp,3), STAT=allocstat)
    IF (allocstat /= 0) CALL Fatal('IncompressibleNSSolver::LocalBulkMatrix','Local storage allocation failed')

    ALLOCATE(VelocityMass(ntot,ntot), PressureMass(ntot, ntot), ForcePart(ntot))

    IF (Newton) THEN
      ALLOCATE(muDerVec0(ngp), g(ngp,ntot,dim), StrainRateVec(ngp,dim,dim), &
          gN(ngp,ntot,dim), GradVecN(ngp,dim,dim))
      muDerVec0 = 0._dp
    END IF

    IF( InitHandles ) THEN
      CALL ListInitElementKeyword( Dens_h,'Material','Density')
      CALL ListInitElementKeyword( PorousRes_h,'Material','Porous Resistivity')
      DO i=1,3
        CALL ListInitElementKeyword( PorousResC_h(i),'Material','Porous Resistivity '//I2S(i))
      END DO
      CALL ListInitElementKeyword( Load_h(1),'Body Force','Flow Bodyforce 1')
      CALL ListInitElementKeyword( Load_h(2),'Body Force','Flow Bodyforce 2')
      CALL ListInitElementKeyword( Load_h(3),'Body Force','Flow Bodyforce 3')
      CALL ListInitElementKeyword( CompressModel_h,'Material','Compressibility Model')
      CALL ListInitElementKeyword( HeatExpansionCoeff_h,'Material','Heat Expansion Coefficient')
      CALL ListInitElementKeyword( CompressRefTemp_h,'Material','Reference Temperature')
      CALL ListInitElementKeyword( Boussinesq_h,'Body Force','Boussinesq',DefLValue=.FALSE.)
      CALL ListInitElementKeyword( SpecHeatRatio_h,'Material','Specific Heat Ratio',DefRValue=5._dp/3._dp)
      CALL ListInitElementKeyword( HeatCapacity_h,'Material','Heat Capacity')
      CALL ListInitElementKeyword( RefPressure_h,'Material','Reference Pressure',DefRValue=0._dp)
      NSHandles(tid) % CompressTempVar => &
          VariableGet( CurrentModel % Mesh % Variables,'Temperature',ThisOnly=.TRUE.)
      NSHandles(tid) % MeshVeloVar => &
          VariableGet( CurrentModel % Mesh % Variables,'Mesh Velocity',ThisOnly=.TRUE.)
    END IF

    ! We assume constant density so far:
    !-----------------------------------
    rho = ListGetElementReal( Dens_h, Element = Element )

    ! "Compressibility Model": opt-in only, so every sif that never sets the
    ! keyword keeps the constant-density path above byte-for-byte. "Thermal"
    ! and "Perfect Gas" are the only models implemented -- see the rho(T) /
    ! rho(p,T) blocks below and the shared continuity source term after the
    ! pressure/velocity coupling. Anything else named is a promise this solver
    ! cannot keep yet (legacy FlowSolve.F90 and HeatSolve.F90 both support
    ! more), so it is Fatal rather than silently falling back to incompressible.
    CompressModelStr = ListGetElementString( CompressModel_h, Element, Found )
    ThermalCompressible = Found .AND. ( TRIM(CompressModelStr) == 'thermal' )
    PerfectGasCompressible = Found .AND. ( TRIM(CompressModelStr) == 'perfect gas' .OR. &
        TRIM(CompressModelStr) == 'perfect gas equation 1' )
    IF( Found .AND. .NOT. ( ThermalCompressible .OR. PerfectGasCompressible ) .AND. &
        TRIM(CompressModelStr) /= 'incompressible' ) THEN
      CALL Fatal(Caller,'Compressibility Model "'//TRIM(CompressModelStr)// &
          '" is not implemented in IncompressibleNS')
    END IF

    ! Kept off the PStab (equal-order PSPG/SUPG) path deliberately: that scheme's
    ! residual is built assuming div(u)=0 (see the PRESSURE STABILISATION note
    ! below), and folding the compressibility source into it as well is future
    ! work, not this one. Use velocity bubbles (or an inf-sup stable pair)
    ! together with either compressibility model instead.
    IF( ( ThermalCompressible .OR. PerfectGasCompressible ) .AND. PStab ) THEN
      CALL Fatal(Caller,'"Compressibility Model = '//TRIM(CompressModelStr)//'" cannot '// &
          'currently be combined with "Pressure Stabilization" -- use velocity bubbles instead')
    END IF

    ! Unlike "Thermal", rho(p,T) here depends on the solver's OWN pressure DOF,
    ! not just the externally-coupled temperature, so its time derivative needs
    ! a genuine (dofs,dofs) MASS term (the "acoustic" compressibility of the gas,
    ! d(rho)/dp at fixed T) rather than the two-time-level load
    ! FlowSolve.F90/"Thermal" use for the whole of d(rho)/dt -- see the MASS(dofs,
    ! dofs) block below (mirroring NavierStokes.F90's own MassMatrixTrabsp(c,c)
    ! for CASE(PerfectGas1)) and the temperature-only load next to "Thermal"'s.

    ! Body Force "Boussinesq", exactly as in FlowSolve.F90: the plain buoyancy
    ! approximation, where rho stays the constant read above EVERYWHERE and the
    ! only change is one extra load term below. Independent of "Compressibility
    ! Model" -- and of PStab, since it never touches the continuity row -- so it
    ! is the cheap default for buoyancy-driven flow; "Thermal" above is for when
    ! the density variation itself needs to be seen by the continuity equation.
    BoussinesqOn = ListGetElementLogical( Boussinesq_h, Element, Found )

    ! Get the previous elementwise velocity-pressure iterate:
    !--------------------------------------------------------
    IF ( LinearAssembly ) THEN
      VeloPresVec = 0._dp
    ELSE
      CALL GetLocalSolution( NodalSol )
      ! Also needed, regardless of StokesFlow, whenever LCondensate below is
      ! about to see a genuine pressure-row MASS entry -- currently only
      ! "Compressibility Model = Perfect Gas" puts one there (its dp/dt term) --
      ! since LCondensate forms M*xlprev/dt over the WHOLE retained+bubble
      ! block from this xlprev, not just its own (StokesFlow-gated) velocity rows.
      IF (nb > 0 .AND. Transient .AND. ( .NOT. StokesFlow .OR. PerfectGasCompressible )) &
         CALL GetLocalSolution(PrevNodalSol, tStep=-1)
    END IF

    VelocityMass = 0.0d0

    ! Vectorized basis functions
    stat = ElementInfoVec(Element, nodes, ngp, IP % U, IP % V, &
        IP % W, detJvec, SIZE(basisVec, 2), BasisVec, dBasisdxVec)

    ! Weights at integration points
    DO t = 1, ngp
      DetJVec(t) = DetJVec(t) * IP % s(t)
    END DO

    ! Axisymmetric (no swirl): the integration measure is r dr dz instead of
    ! dr dz. PlainWeightVec keeps the measure WITHOUT that factor -- the extra
    ! "hoop stress" terms below (e_theta_theta = u_r/r, present purely from the
    ! geometry even without a swirl velocity component) come out with one
    ! fewer power of r than the rest of the operator, down to none for the
    ! continuity/pressure coupling term and down to -1 for the viscous one, so
    ! they are built from PlainWeightVec/RadiusVec rather than from the
    ! r-scaled DetJVec.
    IsAxiSymmetric = ( CurrentCoordinateSystem() == AxisSymmetric )
    IF( IsAxiSymmetric ) THEN
      PlainWeightVec(1:ngp) = DetJVec(1:ngp)
      RadiusVec(1:ngp) = MATMUL( BasisVec(1:ngp,1:n), Nodes % x(1:n) )
      DetJVec(1:ngp) = DetJVec(1:ngp) * RadiusVec(1:ngp)
    END IF

    ! Velocity and pressure from previous iteration at integration points
    IF(.NOT. LinearAssembly) THEN
      CALL DGEMM('N', 'T', ngp, DOFs, n, 1._dp, BasisVec, ngp, NodalSol, &
          dofs, 0._dp, VeloPresVec, ngp)
      ! The pressure is on the n vertices, but the velocity has nd dofs (the
      ! edge/face dofs of a p:2 element, say): the convecting velocity u0 is
      ! the whole of it, bubbles excepted (those are not kept in NodalSol).
      IF( nd > n ) THEN
        DO i = 1, dim
          VeloPresVec(1:ngp,i) = MATMUL( BasisVec(1:ngp,1:nd), NodalSol(i,1:nd) )
        END DO
      END IF
    END IF

    ! The convecting velocity, u - w. In ALE form the time derivative Elmer
    ! forms (nodal values that move with the mesh) is the one at fixed MESH
    ! points, d/dt|_x = d/dt|_mesh - w.grad, so the convection term becomes
    ! ((u-w).grad)u. Only the Picard half of the linearisation changes: the
    ! Newton half (du.grad)u0 and its load (u0.grad)u0 do not involve w.
    ! Nothing to do when convection is off -- FlowSolve.F90 likewise drops the
    ! mesh velocity together with the rest of the convection term.
    MeshVeloOn = .FALSE.
    VeloVec = 0._dp
    IF( .NOT. LinearAssembly ) VeloVec(1:ngp,1:dim) = VeloPresVec(1:ngp,1:dim)
    IF( .NOT. StokesFlow .AND. ASSOCIATED( NSHandles(tid) % MeshVeloVar ) ) THEN
      ASSOCIATE( MVar => NSHandles(tid) % MeshVeloVar )
        NodalMeshVelo = 0._dp
        DO i = 1, n
          k = MVar % Perm( Element % NodeIndexes(i) )
          IF( k > 0 ) NodalMeshVelo(1:dim,i) = MVar % Values( MVar % Dofs*(k-1)+1 : MVar % Dofs*(k-1)+dim )
        END DO
      END ASSOCIATE
      IF( ANY( NodalMeshVelo /= 0._dp ) ) THEN
        MeshVeloOn = .TRUE.
        DO i = 1, dim
          MeshVeloVec(1:ngp,i) = MATMUL( BasisVec(1:ngp,1:n), NodalMeshVelo(i,1:n) )
          VeloVec(1:ngp,i) = VeloVec(1:ngp,i) - MeshVeloVec(1:ngp,i)
        END DO
      END IF
    END IF

    ! Return the effective viscosity. Non-newtonian and turbulence models supported.
    muvec => EffectiveViscosityVec( ngp, BasisVec, dBasisdxVec, Element, NodalSol, &
              muDerVec0, Newton,  InitHandles, DetJVec, ViscWork, rho )

    ! This thread's handles are resolved now -- both the ones above and the
    ! viscosity ones inside EffectiveViscosityVec, which is why the flag is
    ! cleared here and not next to the ListInitElementKeyword calls.
    InitHandles = .FALSE.

    ! Rho
    rhovec(1:ngp) = rho

    ! "Compressibility Model" = "Thermal": rho0 (= "Density", read as "rho" just
    ! above) times a linear Boussinesq-type factor in the LOCAL temperature, so
    ! rho genuinely varies across the element instead of the one broadcast value
    ! above. Everything downstream (mass matrix, convection, PStab's own tau
    ! estimate) already reads only rhoVec, never the scalar "rho" again, so
    ! overriding it here is the only hook this needs.
    ! "Compressibility Model = Thermal"/"Perfect Gas" and Body Force
    ! "Boussinesq" all need the local temperature, so that part is shared;
    ! what each does with it (and, for Perfect Gas, with dTempdx too) differs
    ! below.
    IF( ThermalCompressible .OR. BoussinesqOn .OR. PerfectGasCompressible ) THEN
      IF( .NOT. ASSOCIATED( NSHandles(tid) % CompressTempVar ) ) THEN
        CALL Fatal(Caller,'"Compressibility Model = Thermal"/"Perfect Gas" and Body Force '// &
            '"Boussinesq" require a solved "Temperature" field')
      END IF

      HeatExpansionCoeffVal = ListGetElementReal( HeatExpansionCoeff_h, Element = Element )
      CompressRefTempVal = ListGetElementReal( CompressRefTemp_h, Element = Element )

      ASSOCIATE( TempVar => NSHandles(tid) % CompressTempVar )
        DO i = 1, n
          k = TempVar % Perm( Element % NodeIndexes(i) )
          IF( k > 0 ) THEN
            NodalTemp(i) = TempVar % Values(k)
          ELSE
            NodalTemp(i) = CompressRefTempVal
          END IF
        END DO

        TempAtIp(1:ngp) = MATMUL( BasisVec(1:ngp,1:n), NodalTemp(1:n) )
        IF( ThermalCompressible .OR. PerfectGasCompressible ) THEN
          DO i = 1, dim
            dTempdx(1:ngp,i) = MATMUL( dBasisdxVec(1:ngp,1:n,i), NodalTemp(1:n) )
          END DO

          IF( ( ThermalCompressible .OR. PerfectGasCompressible ) .AND. Transient ) THEN
            DO i = 1, n
              k = TempVar % Perm( Element % NodeIndexes(i) )
              IF( k > 0 ) THEN
                NodalTempPrev(i) = TempVar % PrevValues(k,1)
              ELSE
                NodalTempPrev(i) = CompressRefTempVal
              END IF
            END DO
            TempPrevAtIp(1:ngp) = MATMUL( BasisVec(1:ngp,1:n), NodalTempPrev(1:n) )
          END IF
        END IF
      END ASSOCIATE
    END IF

    IF( ThermalCompressible ) THEN
      rhoVec(1:ngp) = rho * ( 1._dp - HeatExpansionCoeffVal * ( TempAtIp(1:ngp) - CompressRefTempVal ) )
      ! d(rho)/dx_i = rho0 * d/dx_i[ 1 - beta*(T-Tref) ] = -rho0*beta*dT/dx_i
      drhodx(1:ngp,1:dim) = -rho * HeatExpansionCoeffVal * dTempdx(1:ngp,1:dim)

      IF( Transient ) THEN
        rhoPrevVec(1:ngp) = rho * ( 1._dp - HeatExpansionCoeffVal * ( TempPrevAtIp(1:ngp) - CompressRefTempVal ) )
      END IF
    END IF

    ! "Compressibility Model = Perfect Gas": rho(p,T) = (p+p0)/(R*T), same
    ! formula and keywords as HeatSolve.F90's own Perfect Gas branch. Unlike
    ! "Thermal", rho depends on the solver's OWN pressure DOF -- frozen at the
    ! previous (Picard) iterate, same as the convective term's own velocity is
    ! (see ConvVec below), rather than linearised any further. VeloPresVec(:,dofs)
    ! is that previous-iterate pressure already interpolated to the Gauss
    ! points; its gradient needs a MATMUL of its own, same as any nodal field's.
    IF( PerfectGasCompressible ) THEN
      IF( LinearAssembly ) THEN
        CALL Fatal(Caller,'"Compressibility Model = Perfect Gas" needs the previous '// &
            'iterate''s pressure, so it cannot be used with "Linear Equation = True"')
      END IF

      SpecHeatRatioVal = ListGetElementReal( SpecHeatRatio_h, Element = Element )
      HeatCapacityVal = ListGetElementReal( HeatCapacity_h, Element = Element )
      RefPressureVal = ListGetElementReal( RefPressure_h, Element = Element )
      GasConstantVal = ( SpecHeatRatioVal - 1._dp ) / SpecHeatRatioVal * HeatCapacityVal

      DO i = 1, dim
        dPressuredx(1:ngp,i) = MATMUL( dBasisdxVec(1:ngp,1:ntot,i), NodalSol(dofs,1:ntot) )
      END DO

      rhoVec(1:ngp) = ( VeloPresVec(1:ngp,dofs) + RefPressureVal ) / &
          ( GasConstantVal * TempAtIp(1:ngp) )

      ! d(rho)/dx_i = rho/(p+p0) * dp/dx_i - rho/T * dT/dx_i
      DO i = 1, dim
        drhodx(1:ngp,i) = rhoVec(1:ngp) / ( VeloPresVec(1:ngp,dofs) + RefPressureVal ) * &
            dPressuredx(1:ngp,i) - rhoVec(1:ngp) / TempAtIp(1:ngp) * dTempdx(1:ngp,i)
      END DO
    END IF

    ! Flow bodyforce if present
    LoadAtIpVec = 0._dp
    DO i=1,dim
      LoadVec => ListGetElementRealVec( Load_h(i), ngp, BasisVec, Element, Found )
      IF( Found ) THEN
        IF (SpecificLoad) THEN
          LoadAtIpVec(1:ngp,i) = LoadVec(1:ngp)
        ELSE
          LoadAtIpVec(1:ngp,i) = rhoVec(1:ngp) * LoadVec(1:ngp)
        END IF
      END IF
    END DO

    ! Body Force "Boussinesq" (FlowSolve.F90 style): rho stays "rho" (constant)
    ! everywhere else, and only this load term sees the density perturbation --
    ! that substitution, not any change to the continuity equation, is what
    ! makes it "the Boussinesq approximation" rather than a real compressible
    ! model. Gravity is Constants' "Gravity", a 4-vector (direction, magnitude),
    ! same convention and same default as FlowSolve.F90.
    IF( BoussinesqOn ) THEN
      GravityWork => ListGetConstRealArray( CurrentModel % Constants,'Gravity',Found )
      IF( Found ) THEN
        GravityVec(1:3) = GravityWork(1:3,1) * GravityWork(4,1)
      ELSE
        GravityVec = 0._dp
        GravityVec(2) = -9.81_dp
      END IF

      DO i = 1, dim
        LoadAtIpVec(1:ngp,i) = LoadAtIpVec(1:ngp,i) - rho * GravityVec(i) * &
            HeatExpansionCoeffVal * ( TempAtIp(1:ngp) - CompressRefTempVal )
      END DO
    END IF

    ! Rotating frame of reference, as FlowSolve.F90: in a frame rotating at a
    ! constant Omega the momentum equation picks up rho*(2 Omega x u) on the
    ! left (Coriolis, assembled below as a velocity coupling) and
    ! -rho*Omega x (Omega x x) = rho*( |Omega|^2 x - Omega (Omega.x) ) on the
    ! right (centrifugal, a load). Both are inertial, so rho-weighted whatever
    ! "Specific Load" says. Omega is resolved per body in IncompressibleNSSolver.
    Rotating = .FALSE.
    IF( NSRotating ) THEN
      Omega = NSAngVel(1:3, Element % BodyId)
      Rotating = ANY( Omega /= 0._dp )
    END IF
    IF( Rotating ) THEN
      CoordAtIp(1:ngp,1) = MATMUL( BasisVec(1:ngp,1:n), Nodes % x(1:n) )
      CoordAtIp(1:ngp,2) = MATMUL( BasisVec(1:ngp,1:n), Nodes % y(1:n) )
      CoordAtIp(1:ngp,3) = MATMUL( BasisVec(1:ngp,1:n), Nodes % z(1:n) )
      weight_c(1:ngp) = MATMUL( CoordAtIp(1:ngp,1:3), Omega(1:3) )
      DO i = 1, dim
        LoadAtIpVec(1:ngp,i) = LoadAtIpVec(1:ngp,i) + rhoVec(1:ngp) * &
            ( SUM(Omega**2) * CoordAtIp(1:ngp,i) - Omega(i) * weight_c(1:ngp) )
      END DO

      ! (Omega x u)_i = C_ij u_j. NavierStokes.F90's 3D block writes its last
      ! entry, commented A(3,1), into the A(1,3) slot, cancelling A(1,3) and
      ! leaving A(3,1) out, so legacy FlowSolve has no Omega_2 coupling in 3D.
      ! This is the plain cross product.
      CoriolisC = 0._dp
      CoriolisC(1,2) = -Omega(3); CoriolisC(1,3) =  Omega(2)
      CoriolisC(2,1) =  Omega(3); CoriolisC(2,3) = -Omega(1)
      CoriolisC(3,1) = -Omega(2); CoriolisC(3,2) =  Omega(1)
    END IF

    ! Porous media, as FlowSolve.F90: Darcy drag mu*R_i*u_i on the left of
    ! momentum equation i, with the (effective) viscosity mu. Linear in u for a
    ! given mu, so the same for Picard and Newton (the shear dependence of mu is
    ! not differentiated, as in FlowSolve), and kept for "Stokes Flow" too.
    Porous = .FALSE.
    IF( NSPorous ) THEN
      SELECT CASE( NSPorousMode( Element % BodyId ) )
      CASE( 1 )
        Porous = .TRUE.
        DO i = 1, dim
          DragVec(1:ngp,i) = NSPorousR(i, Element % BodyId)
        END DO
      CASE( 2 )
        Porous = .TRUE.
        DO i = 1, dim
          LoadVec => ListGetElementRealVec( PorousResC_h(i), ngp, BasisVec, Element, Found )
          IF( Found ) THEN
            DragVec(1:ngp,i) = LoadVec(1:ngp)
          ELSE
            DragVec(1:ngp,i) = 0._dp
          END IF
        END DO
      CASE( 3 )
        Porous = .TRUE.
        LoadVec => ListGetElementRealVec( PorousRes_h, ngp, BasisVec, Element, Found )
        DO i = 1, dim
          DragVec(1:ngp,i) = LoadVec(1:ngp)
        END DO
      END SELECT
      IF( Porous ) THEN
        DO i = 1, dim
          DragVec(1:ngp,i) = muVec(1:ngp) * DragVec(1:ngp,i)
        END DO
      END IF
    END IF

    ! The continuity equation's own source term, div(rho u) = 0 divided through
    ! by rho: -div(u) - (1/rho)(d rho/dt + u.grad(rho)) = 0. The u.grad(rho) half
    ! is a genuine (dofs,i) STIFFNESS coupling -- see below, next to the other
    ! continuity/pressure terms -- because it multiplies the unknown velocity;
    ! this half is the d(rho)/dt half, which does not, so it is a load instead.
    IF( ThermalCompressible .AND. Transient ) THEN
      LoadAtIpVec(1:ngp,dofs) = ( rhoVec(1:ngp) - rhoPrevVec(1:ngp) ) / ( rhoVec(1:ngp) * dt )
    END IF

    ! "Compressibility Model = Perfect Gas", Transient: (1/rho)(d rho/dt) =
    ! (1/(p+p0))(dp/dt) - (1/T)(dT/dt), from rho=(p+p0)/(R T). The dp/dt half
    ! multiplies the solver's OWN unknown (pressure), so -- unlike "Thermal",
    ! where the whole of d(rho)/dt is external and hence a load -- it cannot be
    ! turned into a two-time-level load; it has to stay a genuine (dofs,dofs)
    ! MASS entry, differenced by whichever of Default1stOrderTime/LCondensate
    ! forms the time derivative for this element (see near the end of this
    ! routine), exactly as NavierStokes.F90's own CASE(PerfectGas1) does with
    ! MassMatrixTrabsp(c,c). The dT/dt half IS fully external (Temperature is
    ! solved by a separate equation, at both time levels already), so that part
    ! is a load, same treatment as "Thermal"'s own -- with the opposite sign,
    ! since rho falls with rising T where it rises with rising p.
    IF( PerfectGasCompressible .AND. Transient ) THEN
      LoadAtIpVec(1:ngp,dofs) = -( TempAtIp(1:ngp) - TempPrevAtIp(1:ngp) ) / ( TempAtIp(1:ngp) * dt )

      weight_a(1:ngp) = -detJVec(1:ngp) / ( VeloPresVec(1:ngp,dofs) + RefPressureVal )
      MassPart = 0._dp
      CALL LinearForms_UdotV(ngp, ntot, elemdim, BasisVec, BasisVec, weight_a, MassPart)
      MASS(dofs::dofs,dofs::dofs) = MASS(dofs::dofs,dofs::dofs) + MassPart(1:ntot,1:ntot)
    END IF

    ! ALE, continuity row: the d(rho)/dt both models form above (the loads and
    ! the Perfect Gas pressure MASS term) is again the mesh-point derivative,
    ! d(rho)/dt|_x = d(rho)/dt|_mesh - w.grad(rho). The (dofs,i) stiffness term
    ! below keeps the full u.grad(rho); the -w.grad(rho) half is a load, with
    ! drhodx frozen at the current Picard iterate exactly as that term's is.
    IF( MeshVeloOn .AND. Transient .AND. ( ThermalCompressible .OR. PerfectGasCompressible ) ) THEN
      LoadAtIpVec(1:ngp,dofs) = LoadAtIpVec(1:ngp,dofs) - &
          SUM( MeshVeloVec(1:ngp,1:dim) * drhodx(1:ngp,1:dim), 2 ) / rhoVec(1:ngp)
    END IF

    ! The physical body force, for the VMS residual, before the Newton load is
    ! added below: the VMS residual operator is the Picard one, so the Newton
    ! load in it would keep the residual from vanishing at the solution.
    IF( NSVMS ) THEN
      ALLOCATE( LoadPhys(ngp,dim) )
      LoadPhys(1:ngp,1:dim) = LoadAtIpVec(1:ngp,1:dim)
    END IF

    IF ( Newton ) THEN

      ! u0 of the Newton terms with the bubble part of the iterate added, the
      ! one LCondensate stored at the previous assembly (one iterate behind).
      ! This changes the Jacobian only: the Newton matrix term and its load
      ! (u0.grad)u0 both use this GradVec and cancel at convergence whatever
      ! the bubble part is, so the converged solution stays the Picard one
      ! (see NewtonTrialVec below). Without it the Jacobian lacks
      ! (du.grad)u_bubble and Newton converges only linearly.
      BLOCK
        REAL(KIND=dp) :: NodalSolN(dim+1,ntot)
        INTEGER :: boff
        NodalSolN = NodalSol
        IF( nb > 0 .AND. ntot == nd + nb ) THEN
          IF( ASSOCIATED( CurrentModel % Solver % Variable % BubbleValues ) ) THEN
            boff = (Element % ElementIndex-1) * CurrentModel % Solver % Variable % BubbleStride
            DO p = 1, nb
              DO i = 1, dim
                NodalSolN(i,nd+p) = CurrentModel % Solver % Variable % BubbleValues(boff+(p-1)*dim+i)
              END DO
            END DO
          END IF
        END IF
        DO i = 1,dim
          DO j = 1,dim
            GradVec(1:ngp, i, j) = MATMUL(dBasisdxVec(1:ngp,1:ntot,j),NodalSolN(i,1:ntot))
            ! Without the bubble part: what the shear rate of mu is made of.
            GradVecN(1:ngp, i, j) = MATMUL(dBasisdxVec(1:ngp,1:ntot,j),NodalSol(i,1:ntot))
          END DO
        END DO
      END BLOCK

      ! The Newton terms must linearise the problem the Picard terms define,
      ! or the two iterations converge to different solutions. That problem
      ! takes the convecting velocity u0 (VeloPresVec, dofs 1:nd) and the
      ! shear rate of a non-newtonian viscosity from the non-bubble part of the
      ! iterate: the condensed bubble DOFs are never written back to the
      ! solution (NodalSol(:,nd+1:ntot) is zero here), so u0 has no bubble part.
      ! Its derivative in a direction du is then (du_nodal.grad)u0 + ..., i.e.
      ! the Newton terms see only the nodal trial functions. Letting them see
      ! the bubble ones as well left (u_bubble.grad)u0 uncancelled by the load
      ! (u0.grad)u0 at convergence: Newton then solved a different discrete
      ! problem from Picard (a lid-driven cavity at Re 1000 differed by 0.12
      ! in max|u|), with Picard and Newton identical only without bubbles.
      ALLOCATE( NewtonTrialVec(ngp,ntot) )
      NewtonTrialVec = BasisVec(1:ngp,1:ntot)
      IF( ntot > nd ) NewtonTrialVec(:,nd+1:ntot) = 0._dp

      IF( .NOT. StokesFlow ) THEN
        DO i = 1,dim
          LoadAtIpVec(1:ngp, i) = LoadAtIpVec(1:ngp, i) + rhovec(1:ngp) * &
               SUM(gradvec(1:ngp,i,1:dim)*velopresvec(1:ngp,1:dim),2)
        END DO
      END IF

      IF (ANY(muDerVec0(1:ngp)/=0)) THEN
        ! d/du of 2*mu(ss)*eps(u0) in direction du is 2*mu'*d(ss)[du]*eps(u0):
        ! the stress factor eps(u0) (test side, g) is the full strain, bubble
        ! part included, while d(ss)[du] = 4 eps(u0):eps(du) (trial side, gN)
        ! comes from the shear rate mu is a function of, the nodal part only.
        ! Using the full strain on both sides is not the derivative of
        ! anything, and with mu' < 0 (shear thinning) made Newton diverge.
        DO i = 1,dim
          DO j = 1,dim
            StrainRateVec(1:ngp,i,j) = ( GradVec(1:ngp,i,j) + GradVec(1:ngp,j,i) ) / 2
          END DO
        END DO
        muDerVec0(1:ngp) = muderVec0(1:ngp)*detJVec(1:ngp)*8
        DO i=1,dim
          DO q = 1,ntot
            g(1:ngp,q,i) = SUM(StrainRateVec(1:ngp,i,:)*dBasisdxvec(1:ngp,q,1:dim),2)
          END DO
        END DO
        DO i = 1,dim
          DO j = 1,dim
            StrainRateVec(1:ngp,i,j) = ( GradVecN(1:ngp,i,j) + GradVecN(1:ngp,j,i) ) / 2
          END DO
        END DO
        DO i=1,dim
          DO q = 1,ntot
            gN(1:ngp,q,i) = SUM(StrainRateVec(1:ngp,i,:)*dBasisdxvec(1:ngp,q,1:dim),2)
          END DO
        END DO

        DO i=1,dim
          DO j=1,dim
            CALL LinearForms_udotv(ngp,ntot,dim,g(:,:,j),gN(:,:,i),mudervec0,jacord(:,:,j,i))
          END DO
        END DO
        ! The shear rate, hence mu, is a function of the nodal DOFs only, see
        ! NewtonTrialVec above: no derivative with respect to a bubble DOF.
        IF( ntot > nd ) jacord(:,nd+1:ntot,:,:) = 0._dp
      END IF
    END IF

    weight_a(1:ngp) = muVec(1:ngp) * detJVec(1:ngp)
    IF (DivCurlForm) THEN
      weight_b(1:ngp) = -weight_a(1:ngp)
      ! The following assumes that the bulk viscosity of the fluid vanishes:
      weight_c(1:ngp) =  4.0_dp / 3.0_dp * weight_a(1:ngp)

      DO i = 1, dim
        DO j = 1, dim
          ! Div-Div term
          CALL LinearForms_UdotV(ngp, ntot, elemdim, &
              dbasisdxvec(:,:,i), dbasisdxvec(:,:,j), weight_c, stifford(:,:,i,j))

          IF (i == j) THEN
            ! Diagonal terms for curl-curl
            DO k = 1, dim
              IF (k /= i) THEN
                CALL LinearForms_UdotV(ngp, ntot, elemdim, &
                    dbasisdxvec(:,:,k), dbasisdxvec(:,:,k), weight_a, stifford(:,:,i,j))
              END IF
            END DO
          ELSE
            ! Off-diagonal terms: Cross derivatives for curl-curl
            CALL LinearForms_UdotV(ngp, ntot, elemdim, &
                dbasisdxvec(:,:,j), dbasisdxvec(:,:,i), weight_b, stifford(:,:,i,j))
          END IF
        END DO
      END DO

    ELSE ! Standard Grad-U Form (Non-DivCurlForm)
      DO i=1,dim
        DO j=1,dim
          CALL LinearForms_UdotV(ngp, ntot, elemdim, &
              dBasisdxVec(:,:,j), dBasisdxVec(:,:,j), weight_a, stifford(:,:,i,i))

          CALL LinearForms_UdotV(ngp, ntot, elemdim, &
              dBasisdxVec(:,:,j), dBasisdxVec(:,:,i), weight_a, stifford(:,:,i,j))
        END DO
      END DO

      ! Axisymmetric (no swirl) hoop stress: e_theta_theta(u) = u_r/r,
      ! e_theta_theta(v) = v_r/r, and 2*mu*e_theta_theta(u)*e_theta_theta(v)*r
      ! dr dz = 2*mu*u_r*v_r/r dr dz -- a genuine (integrable) 1/r term, added
      ! only to the radial (component 1) diagonal block, component 1 being
      ! "Coordinate 1" == r by the same convention every other axisymmetric
      ! solver in Elmer uses.
      IF( IsAxiSymmetric ) THEN
        HoopWeightVec(1:ngp) = 2._dp * muVec(1:ngp) * PlainWeightVec(1:ngp) / RadiusVec(1:ngp)
        CALL LinearForms_UdotV(ngp, ntot, elemdim, &
            BasisVec, BasisVec, HoopWeightVec, stifford(:,:,1,1))
      END IF
    END IF

    IF (GradPVersion) THEN
       ! b(u,q) = (u, grad q) part
      DO i = 1, dim
        CALL LinearForms_UdotV(ngp, ntot, elemdim, &
            BasisVec, dbasisdxvec(:,:,i), detJVec, stifford(:,:,i,dofs))
        StiffOrd(:,:,dofs,i) = transpose(stifford(:,:,i,dofs))
      END DO
    ELSE
       DO i = 1, dim
         CALL LinearForms_UdotV(ngp, ntot, elemdim, &
            dBasisdxVec(:, :, i), BasisVec, -detJVec, StiffOrd(:,:,i,dofs))

        ! Axisymmetric (no swirl): div(v)*r = r*dv_r/dr + v_r + r*dv_z/dz, so
        ! the radial component's contribution to the pressure/velocity
        ! coupling picks up an extra "-p*v_r" term alongside the "-p*dv_r/dr"
        ! one just assembled -- with NO r factor of its own, since the one
        ! power in the measure exactly cancels the 1/r in div(v)'s own u_r/r
        ! term. Added before the transpose below so the continuity row
        ! (dofs,i) -- the "-q*u_r" companion term -- picks it up too.
        IF( IsAxiSymmetric .AND. i == 1 ) THEN
          CALL LinearForms_UdotV(ngp, ntot, elemdim, &
              BasisVec, BasisVec, -PlainWeightVec, StiffOrd(:,:,i,dofs))
        END IF

        StiffOrd(:,:,dofs,i) = transpose(stifford(:,:,i,dofs))
      END DO
    END IF

    ! "Compressibility Model = Thermal"/"Perfect Gas": the u.grad(rho) half of
    ! the continuity equation's own source term (the d(rho)/dt half, where
    ! implemented, is a load, added with the body forces above). Unlike the
    ! -(div u, q) term just assembled, this one multiplies the unknown velocity
    ! by a coefficient frozen at the current Picard iterate's density field, so
    ! it is a genuine (dofs,i) stiffness coupling and not a load:
    ! (-(1/rho) d(rho)/dx_i * u_i, q). Both models feed it the same way --
    ! only how drhodx(i) itself was built above differs.
    IF( ThermalCompressible .OR. PerfectGasCompressible ) THEN
      DO i = 1, dim
        CompressWeight(1:ngp) = -detJVec(1:ngp) * drhodx(1:ngp,i) / rhoVec(1:ngp)
        CALL LinearForms_UdotV(ngp, ntot, elemdim, &
            BasisVec, BasisVec, CompressWeight, StiffOrd(:,:,dofs,i))
      END DO
    END IF

    !---------------------------------------------------------------------------
    ! PRESSURE STABILISATION, the equal-order alternative to the bubble.
    !
    ! The pressure/pressure block is empty in every inf-sup stable pair above --
    ! that is what a saddle point matrix looks like -- and here it is filled with
    !
    !   -tau * (grad q, grad p)
    !
    ! the Brezzi-Pitkaranta term, plus the load part of the momentum residual on
    ! the right. The sign is negative because the constraint row assembled just
    ! above is -(div u, q), so the system stays [A B^T; B -C] with C positive
    ! semi-definite rather than turning the saddle point into something indefinite
    ! in the wrong direction.
    !
    ! tau is built AT THE INTEGRATION POINTS, not once per element, because muVec
    ! is a shear-rate dependent viscosity here: a non-Newtonian element can span a
    ! decade in mu, and a single element value would over-stabilise the stiff end
    ! of it and under-stabilise the soft end.
    !
    ! The load term is kept, which is where this departs from the same scheme in
    ! ElasticSolve. There the load is a surface traction and dropping the volume
    ! residual is the classical Brezzi-Pitkaranta simplification, consistent to
    ! O(h^2). Here the load is typically gravity, and the whole pressure field is
    ! the response to it -- grad p balances rho*g to leading order -- so dropping
    ! it would leave the stabilisation fighting the hydrostatic gradient itself.
    ! With it, the term vanishes identically on the exact hydrostatic solution.
    !
    ! What is deliberately NOT in the residual is -mu*div(grad u), which for the
    ! equal-order linear basis this path forces is zero on simplices anyway, and
    ! the convective and transient terms -- see the Stokes-only guard in the
    ! solver. Adding those is what turns this into a full PSPG/SUPG scheme.
    !---------------------------------------------------------------------------
    IF ( PStab ) THEN
      ! Per element family. The starting point is the same scheme in ElasticSolve,
      ! whose incompressible limit IS Stokes with the shear modulus in place of
      ! the viscosity, so the constants transfer in principle. Simplices need far
      ! less than tensor elements of the same size, consistent with hK being a
      ! diameter and so overstating a simplex.
      !
      ! MEASURED HERE, on the backward facing step of Step_stokes_vec, as the
      ! value at which the stabilised pair reproduces the default MINI answer.
      ! The optimum is a real minimum -- the error changes sign through it -- and
      ! it is mesh independent, which is what says the h^2/mu scaling is right:
      !
      !   quad      500 / 2000 / 8000 elements, optimum at 0.63x the elastic
      !             constant on all three; at 1x the error is -0.434 / -0.128 /
      !             -0.033 %, so it also SHRINKS under refinement rather than
      !             converging to something merely close
      !   triangle  1062 / 4012 elements, optimum at 0.92x, i.e. the elastic
      !             constant already
      !
      ! The quadrilateral has since been RE-CHECKED with "Mesh Levels", which
      ! refines the one mesh uniformly instead of regenerating three, and it
      ! holds: against the restated constant the optimum lands on 1.00 at every
      ! level and the error there falls by about four per level,
      !
      !   Mesh Levels    1         2         3
      !   error at 1x   -0.012 %  -0.002 %  -0.0006 %
      !
      ! which is second order convergence to the MINI answer. That check matters
      ! because it is the one constant here that was actually CHANGED on measured
      ! evidence, and because the same check demolished the glacier slab figure
      ! below. The difference is that these three quadrilateral meshes refine
      ! isotropically, so varying resolution by regenerating happened to vary the
      ! dimension that mattered; the slab's did not.
      !
      ! So the quadrilateral is restated at 0.0417*0.63 and the triangle at
      ! 0.0104*0.92. That the two families moved by different factors is the
      ! point: the discrepancy is NOT a global difference between the elastic and
      ! flow references that could be absorbed into the coefficient. It is the
      ! problem sensitivity ElasticSolve's own note flags as untested, now
      ! measured once -- tens of percent on a quadrilateral, nothing on a
      ! triangle.
      !
      ! The hexahedron is measured too, on FlowResNoslip -- flow around a hole,
      ! a native 3D brick mesh -- where the optimum is 1.1x, so the inherited
      ! value stands as it is.
      !
      ! A glacier slab, Friction_WeertmanNewton3D, appears to want 4.6x instead --
      ! but that is a RESOLUTION artefact, not a property of the problem, and the
      ! way it was first measured is the trap. Refining that case by hand gave
      ! 4.8, 4.2 and 4.9 at 10x10x3, 20x20x3 and 40x40x5, which reads as mesh
      ! independent. It is not: those meshes refine the HORIZONTAL divisions while
      ! the vertical stays at three levels and then five. The slab is thin and its
      ! velocity gradient is vertical, so the vertical spacing is what limits it,
      ! and that was very nearly held fixed across all three.
      !
      ! "Mesh Levels", which splits the same mesh uniformly, refines the direction
      ! that matters and the crossing walks straight down:
      !
      !   Mesh Levels    1      2      3
      !   optimum       4.2    2.0    1.6
      !
      ! heading for the same order as every other family. The error at coefficient
      ! one falls with it, 0.32 -> 0.12 -> 0.086 %, so a refined glacier case needs
      ! no special coefficient at all.
      !
      ! The lesson for anyone measuring one of these constants again: refine with
      ! "Mesh Levels" rather than by regenerating meshes. Regenerating changes
      ! element shape and resolution together, and a constant fitted that way can
      ! look settled across three meshes while tracking whichever dimension was
      ! not being refined.
      !
      ! Much of that factor is the LENGTH SCALE rather than the physics, and it is
      ! worth knowing that hK is not one measure. ElementDiameter returns the
      ! SHORTEST EDGE for every family in its default branch -- hexahedron,
      ! tetrahedron, prism, pyramid -- an area based quantity for the triangle,
      ! and a harmonic mean of two edges for the quadrilateral. So part of the
      ! spread between the per-family constants above is the measure changing
      ! under them, not the elements differing.
      !
      ! "Pressure Stabilization Element Size" exists because of what happens when
      ! the measure is varied, at coefficient one:
      !
      !                    long/short   shortest    longest     volume
      !   glacier slab        2.0        +0.323 %   +0.015 %   +0.147 %
      !   flow past hole      2.95       +0.038 %   -0.828 %   -0.326 %
      !
      ! Each problem is best on a DIFFERENT measure, and the more anisotropic of
      ! the two is the one happy with the shortest edge -- so this is not a
      ! geometric correction waiting to be derived. Taking the longest edge on
      ! the slab reproduces MINI outright, which is where its 4.6x went: long
      ! over short is 2 there and tau goes as h^2. The same substitution on the
      ! hole would predict 8.7x and the truth is 1.1x.
      !
      ! Hence a keyword and not a cleverer default. The default stays hK, which
      ! is what every constant above was measured against.
      !
      ! THE TETRAHEDRON AND PYRAMID REMAIN UNMEASURED for this solver -- there is
      ! no incompressible case of either to take a measurement from, exactly as
      ! in ElasticSolve. Note also that extruding a 2D case is not a shortcut to
      ! measuring anything: see the hK guard in the solver.
      SELECT CASE( Element % TYPE % ElementCode / 100 )
      CASE( 3 )
        Kfam = 0.0096_dp
      CASE( 4 )
        Kfam = 0.0263_dp
      CASE( 5 )
        Kfam = 0.0029_dp
      CASE( 6 )
        Kfam = 0.005_dp
      CASE( 7 )
        Kfam = 0.0090_dp
      CASE DEFAULT
        Kfam = 0.0232_dp
      END SELECT

      ! The length scale. hK is the default and is what the constants above were
      ! measured with, but it is not one measure -- see the note above -- so the
      ! keyword lets a case pick a consistent one instead. The volume form is the
      ! only genuinely family independent choice of the three.
      SELECT CASE( PStabHmode )
      CASE( 1 )
        hStab = ElementDiameter( Element, Nodes, UseLongEdge = .TRUE. )
      CASE( 2 )
        hStab = SUM( DetJVec(1:ngp) ) ** ( 1.0_dp / elemdim )
      CASE DEFAULT
        hStab = Element % hK
      END SELECT

      ! An element size of zero makes tau vanish, and that does not fail -- it
      ! quietly returns the unstabilised equal-order system, whose pressure has a
      ! null space. The answer is then wherever round-off points, and it does not
      ! move when the coefficient is changed, which is the signature to know it
      ! by. So it is checked here, against the value actually used, rather than
      ! once at start-up against element one.
      !
      ! That distinction is the whole point. MeshStabParams fills hK when a mesh
      ! is loaded, but meshes get BUILT later too, and the low level builders do
      ! not call it: CreateExtrudedMesh does not, nor do RemeshMMG3D,
      ! SequentialRemeshParMMG or ParallelRemesh. Their callers all do today --
      ! the calving and adaptive paths call MeshStabParams on the way out -- so
      ! nothing is broken, but a mesh replaced MID RUN by adaptation would sail
      ! past a start-up test, and a new caller that forgot would too. It does not
      ! follow that every extruded or remeshed case is affected either: anything
      ! that later moves the mesh repairs hK on the way past, DisplaceMesh
      ! recomputing it per element, which is why FixTangentVelo never sees this.
      IF( hStab <= 0.0_dp ) CALL Fatal('IncompressibleNSSolver::LocalBulkMatrix', &
          'Stabilization element size is zero, so the stabilisation would '// &
          'silently vanish. This mesh has not been through MeshStabParams -- a '// &
          'freshly extruded or remeshed one is how that happens')

      ! tau. The diffusive expression Kfam*h^2/mu is what the constants were
      ! measured against and is exact for Stokes. With advection it becomes the
      ! interpolating form NavierStokes uses, scaled so that the weak advection
      ! limit returns that same expression rather than merely resembling it --
      ! the identical construction as in ElasticSolve, so a case moving between
      ! the two solvers sees one scheme.
      !
      ! Per integration point, since both |u| and mu vary within an element.
      IF( StokesFlow ) THEN
        tauVec(1:ngp) = PStabCoeff * Kfam * hStab**2 / muVec(1:ngp)
      ELSE
        DO t = 1, ngp
          VNorm = SQRT( SUM( VeloVec(t,1:dim)**2 ) )
          IF( rhoVec(t) * VNorm * hStab > 0.0_dp ) THEN
            PeStab = MIN( 1.0_dp, 2.0_dp * Kfam * rhoVec(t) * VNorm * hStab / muVec(t) )
            tauVec(t) = hStab * PeStab / ( 2.0_dp * rhoVec(t) * VNorm )
          ELSE
            tauVec(t) = Kfam * hStab**2 / muVec(t)
          END IF
        END DO
        tauVec(1:ngp) = PStabCoeff * tauVec(1:ngp)
      END IF

      ! The convective operator applied to each basis function, rho*(u.grad)phi_q.
      ! It is both the convective part of the residual SU and, tested against
      ! itself, the SUPG weight SW -- so it is built once and used four ways.
      ConvVec = 0.0_dp
      IF( .NOT. StokesFlow ) THEN
        DO k = 1, dim
          DO q = 1, ntot
            ConvVec(1:ngp,q) = ConvVec(1:ngp,q) + &
                rhoVec(1:ngp) * VeloVec(1:ngp,k) * dBasisdxVec(1:ngp,q,k)
          END DO
        END DO
      END IF

      ! In LinearForms_UdotV the FIRST basis argument indexes the row (the test
      ! function) and the second the column, which matters for every term below
      ! but not for the symmetric one this started as.
      !
      ! -tau * (grad q, grad p) into the pressure/pressure block
      weight_a(1:ngp) = -tauVec(1:ngp) * detJVec(1:ngp)
      DO i = 1, dim
        CALL LinearForms_UdotV(ngp, ntot, elemdim, &
            dBasisdxVec(:,:,i), dBasisdxVec(:,:,i), weight_a, StiffOrd(:,:,dofs,dofs))
      END DO

      ! The Coriolis force is part of the momentum residual too (and present
      ! even for Stokes flow): PSPG -tau*(grad q, rho*2 Omega x u). The
      ! centrifugal half is a load and enters with the other loads further down.
      IF( Rotating ) THEN
        DO i = 1, dim
          DO j = 1, dim
            IF( CoriolisC(i,j) == 0._dp ) CYCLE
            CALL LinearForms_UdotV(ngp, ntot, elemdim, &
                dBasisdxVec(:,:,i), BasisVec, weight_a, StiffOrd(:,:,dofs,j), &
                2._dp*CoriolisC(i,j)*rhoVec)
          END DO
        END DO
      END IF

      ! Likewise the porous drag: PSPG -tau*(grad q, mu*R_i*u_i).
      IF( Porous ) THEN
        DO i = 1, dim
          CALL LinearForms_UdotV(ngp, ntot, elemdim, &
              dBasisdxVec(:,:,i), BasisVec, weight_a, StiffOrd(:,:,dofs,i), DragVec(:,i))
        END DO
      END IF

      IF( .NOT. StokesFlow ) THEN
        ! The rest of the residual, and the SUPG weight. Writing R for
        ! rho*(u.grad)u + grad p - f, the scheme is
        !
        !   momentum_i  +=  tau * ( rho*(u.grad)v_i , R_i )      SUPG
        !   constraint  += -tau * ( grad q          , R   )      PSPG
        !
        ! and the four matrix blocks below are those two weights against the two
        ! operators in R. The load half of each goes in with the other forces.
        !
        ! The viscous part of R, -div(mu grad u), is NOT included. On the linear
        ! equal-order basis this path forces it vanishes on simplices, and the
        ! vectorized ElementInfoVec returns no second derivatives to build it from
        ! on the others -- which is the classical simplification, consistent to
        ! the order of the discretisation, not an oversight.

        ! PSPG against convection: -tau * (grad q, rho*(u.grad)u)
        DO j = 1, dim
          CALL LinearForms_UdotV(ngp, ntot, elemdim, &
              dBasisdxVec(:,:,j), ConvVec, weight_a, StiffOrd(:,:,dofs,j))
        END DO

        weight_b(1:ngp) = tauVec(1:ngp) * detJVec(1:ngp)

        ! SUPG against convection, diagonal in the velocity components
        DO i = 1, dim
          CALL LinearForms_UdotV(ngp, ntot, elemdim, &
              ConvVec, ConvVec, weight_b, StiffOrd(:,:,i,i))
        END DO

        ! SUPG against the pressure gradient
        DO i = 1, dim
          CALL LinearForms_UdotV(ngp, ntot, elemdim, &
              ConvVec, dBasisdxVec(:,:,i), weight_b, StiffOrd(:,:,i,dofs))
        END DO

        ! SUPG against Coriolis, tau*(rho*(u.grad)v_i, rho*2 C_ij u_j)
        IF( Rotating ) THEN
          DO i = 1, dim
            DO j = 1, dim
              IF( CoriolisC(i,j) == 0._dp ) CYCLE
              CALL LinearForms_UdotV(ngp, ntot, elemdim, &
                  ConvVec, BasisVec, weight_b, StiffOrd(:,:,i,j), &
                  2._dp*CoriolisC(i,j)*rhoVec)
            END DO
          END DO
        END IF

        ! SUPG against the porous drag, tau*(rho*(u.grad)v_i, mu*R_i*u_i)
        IF( Porous ) THEN
          DO i = 1, dim
            CALL LinearForms_UdotV(ngp, ntot, elemdim, &
                ConvVec, BasisVec, weight_b, StiffOrd(:,:,i,i), DragVec(:,i))
          END DO
        END IF

        ! THE TRANSIENT TERM. rho*du/dt is part of the momentum residual whenever
        ! the assembly carries a time derivative, so it must be part of what the
        ! two weights are applied to, or the scheme stabilises an operator the
        ! solver is not solving.
        !
        ! It goes into MASS rather than STIFF, and is then integrated by the same
        ! Default1stOrderTime call as the Galerkin mass -- the derivative of the
        ! unknown is the solver's to form, not this routine's. That is how
        ! NavierStokes does it too. MASS carries no pressure row until now; the
        ! PSPG half gives it one, which is correct: the constraint equation
        ! genuinely acquires a time dependence through -tau*(grad q, rho*du/dt).
        IF( Transient ) THEN
          MassPart = 0.0_dp
          CALL LinearForms_UdotV(ngp, ntot, elemdim, &
              ConvVec, BasisVec, weight_b, MassPart, rhoVec)
          DO i = 1, dim
            MASS(i::dofs,i::dofs) = MASS(i::dofs,i::dofs) + MassPart(1:ntot,1:ntot)
          END DO

          DO i = 1, dim
            MassPart = 0.0_dp
            CALL LinearForms_UdotV(ngp, ntot, elemdim, &
                dBasisdxVec(:,:,i), BasisVec, weight_a, MassPart, rhoVec)
            MASS(dofs::dofs,i::dofs) = MASS(dofs::dofs,i::dofs) + MassPart(1:ntot,1:ntot)
          END DO
        END IF

        ! The Newton term of the residual, rho*(v.grad)u linearised, so that the
        ! Jacobian matches the operator the stabilisation actually applies.
        IF( Newton ) THEN
          DO i = 1, dim
            DO j = 1, dim
              CALL LinearForms_UdotV(ngp, ntot, elemdim, &
                  ConvVec, NewtonTrialVec, weight_b, StiffOrd(:,:,i,j), &
                  rhoVec*GradVec(:,i,j))
              CALL LinearForms_UdotV(ngp, ntot, elemdim, &
                  dBasisdxVec(:,:,i), NewtonTrialVec, weight_a, StiffOrd(:,:,dofs,j), &
                  rhoVec*GradVec(:,i,j))
            END DO
          END DO
        END IF
      END IF
    END IF

    ! Masses (use symmetry)
    ! Compute bilinear form G=G+(alpha u, u) = u .dot. (grad u)
    IF( NSVMS ) CALL VMSTerms()

    IF ( .NOT. StokesFlow ) THEN
      CALL LinearForms_UdotU(ngp, ntot, elemdim, BasisVec, DetJVec, VelocityMass, rhovec)

      ! Scatter to the usual local mass matrix
      DO i = 1, dim
        mass(i::dofs, i::dofs) = mass(i::dofs, i::dofs) + VelocityMass(1:ntot, 1:ntot)
      END DO

      ! Accumulate convection block once, then scatter to diagonal velocity blocks
      VelocityMass = 0._dp
      DO k = 1, dim
        weight_a(1:ngp) = rhovec(1:ngp) * VeloVec(1:ngp,k)
        CALL LinearForms_UdotV(ngp, ntot, elemdim, &
            basisvec, dbasisdxvec(:,:,k), detJvec, VelocityMass, weight_a)
      END DO
      DO i = 1, dim
        stifford(1:ntot,1:ntot,i,i) = stifford(1:ntot,1:ntot,i,i) + VelocityMass(1:ntot,1:ntot)
      END DO

      IF ( Newton ) THEN
        DO i = 1, dim
          DO j = 1, dim
            CALL LinearForms_UdotV(ngp, ntot, elemdim, &
                basisvec, NewtonTrialVec, detJvec, stifford(:,:,i,j), rhovec*gradvec(:,i,j))
          END DO
        END DO
      END IF
    END IF

    ! Coriolis, rho*(2 Omega x u): linear in u, so the same for Picard and
    ! Newton, and kept for "Stokes Flow" too, as in FlowSolve.F90.
    IF( Rotating ) THEN
      DO i = 1, dim
        DO j = 1, dim
          IF( CoriolisC(i,j) == 0._dp ) CYCLE
          CALL LinearForms_UdotV(ngp, ntot, elemdim, &
              BasisVec, BasisVec, detJVec, StiffOrd(:,:,i,j), 2._dp*CoriolisC(i,j)*rhoVec)
        END DO
      END DO
    END IF

    ! Porous drag mu*R_i*u_i, see its setup above.
    IF( Porous ) THEN
      DO i = 1, dim
        CALL LinearForms_UdotV(ngp, ntot, elemdim, &
            BasisVec, BasisVec, detJVec, StiffOrd(:,:,i,i), DragVec(:,i))
      END DO
    END IF

    ! add loads
    DO i = 1,dim+1
      ForcePart = 0._dp
      CALL LinearForms_UdotF(ngp, ntot, basisVec, detJVec, LoadAtIpVec(:,i), ForcePart)
      FORCE(i::dofs) = ForcePart(1:ntot)
    END DO

    ! The load half of the stabilised constraint equation, -tau*(grad q, f). The
    ! matrix half sits in the pressure/pressure block far above; this is the same
    ! term with grad p replaced by the load it balances, so the two cancel on a
    ! hydrostatic field and the stabilisation costs nothing there.
    !
    ! weight_a is rebuilt rather than carried down from that block: the convection
    ! assembly between here and there overwrites it. tauVec is untouched.
    IF( NSVMS ) THEN
      DO i = 1, dofs
        FORCE(i::dofs) = FORCE(i::dofs) + VMSLoad(1:ntot,i)
        DO j = 1, dofs
          MASS(i::dofs,j::dofs) = MASS(i::dofs,j::dofs) + VMSMass(1:ntot,1:ntot,i,j)
        END DO
      END DO
    END IF

    IF ( PStab ) THEN
      weight_a(1:ngp) = -tauVec(1:ngp) * detJVec(1:ngp)
      ForcePart = 0._dp
      DO i = 1,dim
        CALL LinearForms_UdotF(ngp, ntot, dBasisdxVec(:,:,i), weight_a, &
            LoadAtIpVec(:,i), ForcePart)
      END DO
      FORCE(dofs::dofs) = FORCE(dofs::dofs) + ForcePart(1:ntot)

      ! The SUPG half of the same load, this one per velocity component and with
      ! the opposite sign, the momentum rows carrying the load on the right.
      IF( .NOT. StokesFlow ) THEN
        weight_b(1:ngp) = tauVec(1:ngp) * detJVec(1:ngp)
        DO i = 1,dim
          ForcePart = 0._dp
          CALL LinearForms_UdotF(ngp, ntot, ConvVec, weight_b, &
              LoadAtIpVec(:,i), ForcePart)
          FORCE(i::dofs) = FORCE(i::dofs) + ForcePart(1:ntot)
        END DO
      END IF
    END IF

    DO i = 1, DOFS
      DO j = 1, DOFS
        Stiff(i::DOFS, j::DOFS) = StiffOrd(1:ntot, 1:ntot, i,j)
      END DO
    END DO

    IF ( Newton ) THEN
      BLOCK
        REAL(KIND=dp) :: SOL(ntot*(dim+1))

        SOL=0._dp
        DO i = 1, DOFS
          DO j = 1, DOFS
            JAC(i::DOFS, j::DOFS) = JacOrd(1:ntot, 1:ntot, i,j)
          END DO
          SOL(i::DOFs) = NodalSol(i,1:ntot)
        END DO

        STIFF = STIFF + JAC
        FORCE = FORCE + MATMUL(JAC,SOL)
      END BLOCK
    END IF

    IF(StokesFlow) THEN
      IF ( nb>0 ) THEN
        IF( Newton ) THEN
          ! Keep the bubble part of this iterate for the next Newton
          ! assembly, see NewtonTrialVec.
          CALL LCondensate(nd, nb, dim, MASS, STIFF, FORCE, &
              x=NodalSol, Element_id=Element % ElementIndex)
        ELSE
          CALL LCondensate(nd, nb, dim, MASS, STIFF, FORCE)
        END IF
      ELSE IF ( .NOT. PStab ) THEN
        DO p = n+1,ntot
          i = DOFs * p
          FORCE(i)   = 0._dp
          STIFF(i,:) = 0._dp
          STIFF(:,i) = 0._dp
          STIFF(i,i) = 1._dp
        END DO
      END IF

    ELSE IF (nb > 0 .AND. nd==n .AND. Transient) THEN
      !-------------------------------------------------------------------------
      ! This branch is primarily intended to handle the (enhanced) MINI element
      ! approximation together with the static condensation for the velocity
      ! bubbles. The subroutine LCondensate constructs the time derivative of
      ! the bubble-augmented part and performs the static condensation.
      !-------------------------------------------------------------------------
      CALL LCondensate(nd, nb, dim, MASS, STIFF, FORCE, PrevNodalSol, &
                   NodalSol, Element % ElementIndex)
    ELSE
      !-------------------------------------------------------------------------
      ! The cases handled here include the MINI element approximation with the
      ! velocity bubbles left in the global system and P2/Q2-P1/Q1 approximation.
      ! First, enforce P1/Q1 pressure approximation by setting Dirichlet
      ! constraints for unused dofs -- unless "Pressure Stabilization" is on, in
      ! which case the stabilisation block above (StiffOrd(:,:,dofs,dofs), sized
      ! to ntot, not n) already covers every pressure dof, making the pair
      ! genuinely equal order rather than P(k)/P1 with a redundant term added.
      !-------------------------------------------------------------------------
      IF ( .NOT. PStab ) THEN
        DO p = n+1,ntot
          i = DOFs * p
          FORCE(i)   = 0._dp
          MASS(:,i)  = 0._dp
          MASS(i,:)  = 0._dp
          STIFF(i,:) = 0._dp
          STIFF(:,i) = 0._dp
          STIFF(i,i) = 1._dp
        END DO
      END IF

      ! The time derivative is formed ONCE, and which routine forms it depends on
      ! whether there is a bubble to condense.
      !
      ! With one, LCondensate does it: it needs the bubble-augmented system, so it
      ! adds M/dt to K and M*xlprev/dt to F over the WHOLE local block, bubble rows
      ! included, before eliminating them. Default1stOrderTime cannot do that part
      ! -- the previous bubble coefficients are not in the global solution it reads,
      ! being condensed away -- and calling it as well ADDED M/dt A SECOND TIME to
      ! the retained rows. Reachable with nb > 0 and nd /= n, that is a bubble on
      ! top of a P2/Q2 velocity, which is not a combination that gets used in
      ! practice; it is fixed here because it was arithmetic and not a choice.
      !
      ! With no bubble this is the P2/Q2-P1/Q1 element and Default1stOrderTime is
      ! the right routine: it carries the scheme the solver was asked for rather
      ! than LCondensate's BDF(1), which is all the recovery of a condensed bubble
      ! has ever supported.
      !
      ! Not while probing: with "Use Global Mass Matrix" Default1stOrderTime writes
      ! straight into the global mass matrix, and the probe must leave the global
      ! system untouched. The mass matrix goes to the probe as a block of its own
      ! instead, so the term is still measured.
      IF (nb > 0) THEN
        IF (Transient) THEN
          CALL LCondensate(nd, nb, dim, MASS, STIFF, FORCE, &
              PrevNodalSol, NodalSol, Element % ElementIndex)
        ELSE IF( Newton ) THEN
          CALL LCondensate(nd, nb, dim, MASS, STIFF, FORCE, &
              x=NodalSol, Element_id=Element % ElementIndex)
        ELSE
          CALL LCondensate(nd, nb, dim, MASS, STIFF, FORCE)
        END IF
      ELSE IF ( Transient .AND. .NOT. NSProbe % Override ) THEN
        CALL Default1stOrderTime( MASS, STIFF, FORCE )
      END IF
    END IF

    ! Hand the assembled local system to the probe instead of the global matrix,
    ! and leave before the Schur block, which is a global write too. Stiffness
    ! first, since its diagonal is the metric the candidates are compared in --
    ! and this is a saddle point system, so some of that diagonal is zero and the
    ! scaling has to be guarded; then mass, then the force vector.
    !
    ! POST-condensation, so that what is compared is what the solve is handed. A
    ! candidate whose bubble block could not be inverted simply reports nothing
    ! and drops out of the comparison.
    IF( NSProbe % Override ) THEN
      IF( .NOT. ProbeReject ) &
          CALL IntegRuleProbeValue( NSProbe, nProbe, &
          [ RESHAPE( STIFF(1:nProbe,1:nProbe), [nProbe*nProbe] ), &
            RESHAPE( MASS(1:nProbe,1:nProbe), [nProbe*nProbe] ), &
            FORCE(1:nProbe) ] )
      RETURN
    END IF

    CALL DefaultUpdateEquations( STIFF, FORCE, UElement=Element, VecAssembly=.TRUE.)

    IF( ASSOCIATED( SchurSolver ) ) THEN
      ! Preconditioner for pressure block when using block preconditioning
      weight_a(1:ngp) = -1.0_dp / muvec(1:ngp) * detJVec(1:ngp)
      PressureMass = 0.0_dp
      FORCE = 0.0_dp
      CALL LinearForms_UdotU(ngp, nd, elemdim, BasisVec, weight_a, PressureMass)
      CALL DefaultUpdateEquations( PressureMass, FORCE, UElement=Element, &
                 Usolver = SchurSolver, VecAssembly = .TRUE.)
    END IF

    END ASSOCIATE

!------------------------------------------------------------------------------

  CONTAINS

!------------------------------------------------------------------------------
!> Residual-based variational multiscale (VMS) terms, "Stabilization Method =
!> VMS": the formulation of FlowSolve's NavierStokes.F90 (after its fixes, see
!> test FlowSolveVMS), in the same per integration point form. Fine scales
!> u' = -tau_M*R, p' = -tau_C*div(u), R the momentum residual; added to the
!> Galerkin terms assembled elsewhere:
!>   continuity  -(grad q, u')                       (PSPG-like)
!>   momentum    ((u.grad)v, -u') + (v, (u'.grad)u)  (SUPG + cross stress)
!>               - (grad v, u'(x)u')                 (Reynolds stress)
!>               + (div v, tau_C div u)              (grad-div)
!> with tau_M = (u.G u + C1^2 nu^2 G:G/dim [+ 4/dt^2])^-1/2 and tau_C =
!> 1/(tau_M g.g), G and g from the element metric. Products of two residuals
!> are linearised with one of them frozen at the previous iterate, halves
!> taken both ways. The viscous part of R uses the recovered second
!> derivatives (gradients evaluated at the nodes and interpolated).
!>
!> As in FlowSolve the terms are built in kinematic form (nu = mu/rho, R and
!> the force per unit mass, pressure p/rho). The momentum rows are then scaled
!> by rho, the continuity row by -1 (this solver's continuity row is -(q,
!> div u), FlowSolve's +(q, div u)) and the pressure enters as p/rho, so the
!> unknown is the physical pressure here -- FlowSolve's VMS gives p/rho.
!>
!> The residual operator includes the Coriolis and porous drag terms (it did
!> not in FlowSolve, which has neither in VMS). Picard in u: the Newton terms
!> of this solver act on the Galerkin part only, and the VMS residual uses the
!> physical force (LoadPhys), so Newton and Picard share the solution.
!------------------------------------------------------------------------------
    SUBROUTINE VMSTerms()
      REAL(KIND=dp) :: dNod(n,n,3), GradNod(n,3,3), LC(3,n), Gmat(3,3), Gvec(3)
      REAL(KIND=dp) :: RM(n,4,4), P(4), F(3), PV(3), Velo(3), Grad(3,3), Rx(3,3)
      REAL(KIND=dp) :: U0(3), LapB(n), LapU(3), PrevV(dim+1,n), PrevV2(dim+1,n), dtV(3,n)
      REAL(KIND=dp) :: Kloc(n,n,4,4), Mloc(n,n,4,4), Floc(n,4)
      REAL(KIND=dp) :: rho, nu, w, wm, wc, tauM, tauC, tau2, C1, minl, maxl, detJ, u, v, ww
      REAL(KIND=dp) :: Bas(n), dBas(n,3)
      INTEGER :: tt, pp, qq, ii, jj, kk, rr, c, Order
      LOGICAL :: st

      IF( nb > 0 .OR. nd /= n .OR. ntot /= n ) CALL Fatal(Caller, &
          '"Stabilization Method = VMS" is for the equal-order linear element "n:1": '// &
          'no bubbles, no higher-order dofs')
      IF( ThermalCompressible .OR. PerfectGasCompressible ) CALL Fatal(Caller, &
          '"Stabilization Method = VMS" is for incompressible flow only')
      IF( IsAxiSymmetric .OR. GradPVersion .OR. DivCurlForm ) CALL Fatal(Caller, &
          '"Stabilization Method = VMS" is implemented for the Cartesian default '// &
          '(Grad-U, divergence pressure) form only')

      c = dim + 1
      ALLOCATE( VMSMass(ntot,ntot,dofs,dofs), VMSLoad(ntot,dofs) )
      VMSMass = 0._dp; VMSLoad = 0._dp
      Kloc = 0._dp; Mloc = 0._dp; Floc = 0._dp

      ! Gradients of the basis and of the iterate at the nodes, for the
      ! recovered second derivatives.
      DO pp = 1, n
        st = ElementInfo( Element, Nodes, Element % TYPE % NodeU(pp), &
            Element % TYPE % NodeV(pp), Element % TYPE % NodeW(pp), detJ, Bas, dBas )
        dNod(1:n,pp,1:3) = dBas(1:n,1:3)
        DO ii = 1, dim
          DO jj = 1, 3
            GradNod(pp,ii,jj) = SUM( NodalSol(ii,1:n) * dBas(1:n,jj) )
          END DO
        END DO
      END DO

      ! Reference coordinates scaled to [-1,1], for the element metric G.
      LC(1,1:n) = Element % TYPE % NodeU(1:n)
      LC(2,1:n) = Element % TYPE % NodeV(1:n)
      LC(3,1:n) = Element % TYPE % NodeW(1:n)
      DO ii = 1, Element % TYPE % DIMENSION
        minl = MINVAL(LC(ii,1:n)); maxl = MAXVAL(LC(ii,1:n))
        LC(ii,1:n) = 2*(LC(ii,1:n)-minl)/(maxl-minl)-1
      END DO
      C1 = 2._dp / Element % StabilizationMK

      ! Time derivative of the iterate, by the BDF the solver uses.
      dtV = 0._dp
      IF( Transient ) THEN
        Order = MIN( CurrentModel % Solver % DoneTime, CurrentModel % Solver % Order )
        CALL GetLocalSolution( PrevV, tStep=-1 )
        IF( Order < 2 ) THEN
          dtV(1:dim,1:n) = ( NodalSol(1:dim,1:n) - PrevV(1:dim,1:n) ) / dt
        ELSE
          CALL GetLocalSolution( PrevV2, tStep=-2 )
          dtV(1:dim,1:n) = ( 1.5_dp*NodalSol(1:dim,1:n) - 2*PrevV(1:dim,1:n) + &
              0.5_dp*PrevV2(1:dim,1:n) ) / dt
        END IF
      END IF

      DO tt = 1, ngp
        w = detJVec(tt)
        rho = rhoVec(tt)
        ! Momentum rows times rho, the continuity row times -1, see above.
        wm = w * rho
        wc = -w
        nu = muVec(tt) / rho
        Bas(1:n) = BasisVec(tt,1:n)
        dBas(1:n,1:3) = dBasisdxVec(tt,1:n,1:3)

        Velo = 0._dp
        IF( .NOT. StokesFlow ) Velo(1:dim) = VeloVec(tt,1:dim)
        U0 = 0._dp; Grad = 0._dp; PV = 0._dp; F = 0._dp
        DO ii = 1, dim
          U0(ii) = SUM( NodalSol(ii,1:n) * Bas(1:n) )
          DO jj = 1, dim
            Grad(ii,jj) = SUM( NodalSol(ii,1:n) * dBas(1:n,jj) )
          END DO
          PV(ii) = SUM( dtV(ii,1:n) * Bas(1:n) )
          F(ii) = LoadPhys(tt,ii) / rho
        END DO

        ! Reaction terms of the residual (kinematic): Coriolis 2 Omega x u
        ! and the porous drag mu*R_i*u_i/rho.
        Rx = 0._dp
        IF( Rotating ) Rx(1:dim,1:dim) = 2*CoriolisC(1:dim,1:dim)
        IF( Porous ) THEN
          DO ii = 1, dim
            Rx(ii,ii) = Rx(ii,ii) + DragVec(tt,ii) / rho
          END DO
        END IF

        ! Recovered Laplacians of the basis and of the iterate.
        DO qq = 1, n
          LapB(qq) = 0._dp
          DO jj = 1, dim
            LapB(qq) = LapB(qq) + SUM( dNod(qq,1:n,jj) * dBas(1:n,jj) )
          END DO
        END DO
        LapU = 0._dp
        DO ii = 1, dim
          DO jj = 1, dim
            LapU(ii) = LapU(ii) + SUM( GradNod(1:n,ii,jj) * dBas(1:n,jj) )
          END DO
        END DO

        ! The residual operator RM(q,eq,var) and the residual P of the iterate.
        RM = 0._dp
        DO qq = 1, n
          DO ii = 1, dim
            RM(qq,ii,ii) = SUM( Velo(1:dim) * dBas(qq,1:dim) ) - nu * LapB(qq)
            DO jj = 1, dim
              RM(qq,ii,jj) = RM(qq,ii,jj) + Rx(ii,jj) * Bas(qq)
            END DO
            RM(qq,ii,c) = dBas(qq,ii) / rho
            RM(qq,c,ii) = dBas(qq,ii)
          END DO
        END DO
        P = 0._dp
        DO ii = 1, dim
          P(ii) = SUM( Velo(1:dim) * Grad(ii,1:dim) ) - nu * LapU(ii) + &
              SUM( NodalSol(c,1:n) * dBas(1:n,ii) ) / rho + SUM( Rx(ii,1:dim) * U0(1:dim) )
          P(c) = P(c) + Grad(ii,ii)
        END DO

        ! tau_M and tau_C from the element metric.
        Gmat = 0._dp; Gvec = 0._dp
        DO ii = 1, dim
          DO jj = 1, dim
            Gvec(ii) = Gvec(ii) + SUM( LC(jj,1:n) * dBas(1:n,ii) )
            DO kk = 1, dim
              Gmat(ii,jj) = Gmat(ii,jj) + SUM( LC(kk,1:n) * dBas(1:n,ii) ) * &
                  SUM( LC(kk,1:n) * dBas(1:n,jj) )
            END DO
          END DO
        END DO
        IF( Transient ) THEN
          tauM = 1._dp / SQRT( SUM( Velo*MATMUL(Gmat,Velo) ) + &
              C1**2 * nu**2 * SUM(Gmat*Gmat) / dim + 4/dt**2 )
        ELSE
          tauM = 1._dp / SQRT( SUM( Velo*MATMUL(Gmat,Velo) ) + &
              C1**2 * nu**2 * SUM(Gmat*Gmat) / dim )
        END IF
        tauC = 1._dp / ( tauM * SUM( Gvec*Gvec ) )
        tau2 = tauM**2

        ! The kinematic contributions of FlowSolve, weighted to this solver's rows.
        DO ii = 1, dim
          DO pp = 1, n
            DO qq = 1, n
              Mloc(pp,qq,c,ii) = Mloc(pp,qq,c,ii) + wc * tauM * Bas(qq) * dBas(pp,ii)
              DO kk = 1, c
                Kloc(pp,qq,c,kk) = Kloc(pp,qq,c,kk) + wc * tauM * RM(qq,ii,kk) * dBas(pp,ii)
              END DO
            END DO
            Floc(pp,c) = Floc(pp,c) + wc * tauM * F(ii) * dBas(pp,ii)
          END DO

          DO jj = 1, dim
            DO pp = 1, n
              DO qq = 1, n
                Kloc(pp,qq,ii,jj) = Kloc(pp,qq,ii,jj) + wm * ( &
                    tauM * P(ii) * Bas(qq) * dBas(pp,jj) / 2 &
                  - tauM * F(ii) * Bas(qq) * dBas(pp,jj) &
                  + tauC * RM(qq,c,jj) * dBas(pp,ii) )
                Kloc(pp,qq,ii,ii) = Kloc(pp,qq,ii,ii) + wm * ( &
                  - tauM * P(jj) * dBas(qq,jj) * Bas(pp) / 2 &
                  + tauM * F(jj) * dBas(qq,jj) * Bas(pp) )

                Mloc(pp,qq,ii,jj) = Mloc(pp,qq,ii,jj) + wm * ( &
                  - tauM * Bas(qq) * Grad(ii,jj) * Bas(pp) &
                  - tau2 * P(ii) * Bas(qq) * dBas(pp,jj) &
                  + tau2 * Bas(qq) * F(ii) * dBas(pp,jj) &
                  - tau2 * PV(ii) * Bas(qq) * dBas(pp,jj) / 2 )
                Mloc(pp,qq,ii,ii) = Mloc(pp,qq,ii,ii) + wm * ( &
                    tauM * Bas(qq) * Velo(jj) * dBas(pp,jj) &
                  - tau2 * Bas(qq) * P(jj) * dBas(pp,jj) &
                  + tau2 * Bas(qq) * F(jj) * dBas(pp,jj) &
                  - tau2 * Bas(qq) * PV(jj) * dBas(pp,jj) / 2 )

                DO kk = 1, c
                  Kloc(pp,qq,ii,kk) = Kloc(pp,qq,ii,kk) + wm * ( &
                    - tauM * RM(qq,jj,kk) * Grad(ii,jj) * Bas(pp) / 2 &
                    + tauM * RM(qq,ii,kk) * Velo(jj) * dBas(pp,jj) / 2 &
                    - tau2 * RM(qq,ii,kk) * P(jj) * dBas(pp,jj) / 2 &
                    - tau2 * P(ii) * RM(qq,jj,kk) * dBas(pp,jj) / 2 &
                    + tau2 * RM(qq,ii,kk) * F(jj) * dBas(pp,jj) &
                    + tau2 * F(ii) * RM(qq,jj,kk) * dBas(pp,jj) )
                END DO
              END DO
              ! Reynolds stress, force-force part, on the right hand side.
              Floc(pp,ii) = Floc(pp,ii) + wm * tau2 * F(ii) * F(jj) * dBas(pp,jj)
            END DO
          END DO
        END DO
      END DO

      DO ii = 1, c
        DO kk = 1, c
          StiffOrd(1:n,1:n,ii,kk) = StiffOrd(1:n,1:n,ii,kk) + Kloc(1:n,1:n,ii,kk)
          VMSMass(1:n,1:n,ii,kk) = Mloc(1:n,1:n,ii,kk)
        END DO
        VMSLoad(1:n,ii) = Floc(1:n,ii)
      END DO
    END SUBROUTINE VMSTerms



    FUNCTION EffectiveViscosityVec( ngp, BasisVec, dBasisdxVec, Element, NodalSol, &
        ViscDerVec, ViscNewton, InitHandles, DetJVec, ViscWork, Density ) RESULT ( EffViscVec )

      INTEGER :: ngp
      REAL(KIND=dp) :: BasisVec(:,:), dBasisdxVec(:,:,:)
      TYPE(Element_t), POINTER :: Element
      REAL(KIND=dp) :: NodalSol(:,:)
      REAL(KIND=dp), ALLOCATABLE :: ViscDerVec(:)
      LOGICAL :: InitHandles , ViscNewton
      REAL(KIND=dp), POINTER  :: EffViscVec(:)
      REAL(KIND=dp), ALLOCATABLE :: DetJVec(:)
      ! Element-constant density (this solver assumes constant density so far,
      ! see LocalBulkMatrix), needed by the turbulence-model viscosity cases.
      REAL(KIND=dp) :: Density
      ! ViscWork is supplied by the caller so that the vector this function returns a
      ! pointer to is owned by the caller's frame: a local of a routine called inside
      ! the parallel region, hence per-thread by construction and released on return.
      ! It was POINTER+SAVE+THREADPRIVATE before; as a plain local pointer it leaked
      ! ngp reals per call, and routing it through a module-level per-thread struct
      ! ended up shared between threads.
      REAL(KIND=dp), ALLOCATABLE, TARGET :: ViscWork(:)

      LOGICAL :: Found
      CHARACTER(LEN=MAX_NAME_LEN) :: ViscModel
      REAL(KIND=dp) :: c1, c2, c3, c4, Ehf, Tlimit, ArrheniusFactor, A1, A2, Q1, Q2, ViscCond
      REAL(KIND=dp), ALLOCATABLE :: ss(:), s(:), ArrheniusFactorVec(:), DensVec(:)
      REAL(KIND=dp), POINTER :: ViscVec0(:), ViscVec(:), TempVec(:), EhfVec(:), SmagVec(:)
      REAL(KIND=dp) :: hSmag
      CHARACTER(*), PARAMETER :: Caller = 'EffectiveViscosityVec'

      ! All handle/cache state lives in NSHandles(tid) (see NSHandles_t, module scope)
      ! — not SAVE/THREADPRIVATE. "tid" is host-associated from LocalBulkMatrix.
      ASSOCIATE( &
          Visc_h => NSHandles(tid) % Visc_h, ViscModel_h => NSHandles(tid) % ViscModel_h, &
          ViscExp_h => NSHandles(tid) % ViscExp_h, ViscCritical_h => NSHandles(tid) % ViscCritical_h, &
          ViscNominal_h => NSHandles(tid) % ViscNominal_h, ViscDiff_h => NSHandles(tid) % ViscDiff_h, &
          ViscTrans_h => NSHandles(tid) % ViscTrans_h, ViscYasuda_h => NSHandles(tid) % ViscYasuda_h, &
          ViscSmag_h => NSHandles(tid) % ViscSmag_h, &
          ViscGlenExp_h => NSHandles(tid) % ViscGlenExp_h, ViscGlenFactor_h => NSHandles(tid) % ViscGlenFactor_h, &
          ViscArrSet_h => NSHandles(tid) % ViscArrSet_h, ViscArr_h => NSHandles(tid) % ViscArr_h, &
          ViscTLimit_h => NSHandles(tid) % ViscTLimit_h, ViscRate1_h => NSHandles(tid) % ViscRate1_h, &
          ViscRate2_h => NSHandles(tid) % ViscRate2_h, ViscEne1_h => NSHandles(tid) % ViscEne1_h, &
          ViscEne2_h => NSHandles(tid) % ViscEne2_h, ViscTemp_h => NSHandles(tid) % ViscTemp_h, &
          R => NSHandles(tid) % R, NewtonRelax => NSHandles(tid) % NewtonRelax, &
          ConstantVisc => NSHandles(tid) % ConstantVisc, Visited => NSHandles(tid) % Visited, &
          GotRelax => NSHandles(tid) % GotRelax, &
          SaveShear => NSHandles(tid) % SaveShear, SaveVisc => NSHandles(tid) % SaveVisc, &
          SaveWeight => NSHandles(tid) % SaveWeight )
      ! ShearVar/ViscVar/WeightVar are reassigned (=>) below, so they cannot be ASSOCIATE
      ! names (Fortran does not let an associate-name for a POINTER component be
      ! re-pointed) — referenced via NSHandles(tid)%... directly instead.

      IF(InitHandles ) THEN
        CALL Info(Caller,'Initializing handles for viscosity models',Level=8)

        CALL ListInitElementKeyword( Visc_h,'Material','Viscosity')
        CALL ListInitElementKeyword( ViscModel_h,'Material','Viscosity Model')

        IF( ListGetElementSomewhere( ViscModel_h) ) THEN
          ViscCond = ListGetCReal( CurrentModel % Solver % Values,&
              'Newtonian Viscosity Condition',Found )
          ConstantVisc = ( Found .AND. ViscCond > 0.0_dp )

          IF( ListGetLogical( CurrentModel % Solver % Values,&
              'Constant-Viscosity Start', Found) ) ConstantVisc = (.NOT. Visited )

          CALL ListInitElementKeyword( ViscExp_h,'Material','Viscosity Exponent')
          CALL ListInitElementKeyword( ViscCritical_h,'Material','Critical Shear Rate')
          CALL ListInitElementKeyword( ViscNominal_h,'Material','Nominal Shear Rate')
          CALL ListInitElementKeyword( ViscDiff_h,'Material','Viscosity Difference')
          CALL ListInitElementKeyword( ViscTrans_h,'Material','Viscosity Transition')
          CALL ListInitElementKeyword( ViscYasuda_h,'Material','Yasuda Exponent')
          CALL ListInitElementKeyword( ViscSmag_h,'Material','Smagorinsky Constant')

          ! Do these initializations for glen's model only
          IF ( ListCompareElementAnyString( ViscModel_h,'glen') ) THEN
            CALL ListInitElementKeyword( ViscGlenExp_h,'Material','Glen Exponent',DefRValue=3.0_dp)
            CALL ListInitElementKeyword( ViscGlenFactor_h,'Material','Glen Enhancement Factor',DefRValue=1.0_dp)
            CALL ListInitElementKeyword( ViscArrSet_h,'Material','Set Arrhenius Factor',DefLValue=.FALSE.)
            CALL ListInitElementKeyword( ViscArr_h,'Material','Arrhenius Factor')
            CALL ListInitElementKeyword( ViscTLimit_h,'Material','Limit Temperature',DefRValue=-10.0_dp)
            CALL ListInitElementKeyword( ViscRate1_h,'Material','Rate Factor 1',DefRValue=3.985d-13)
            CALL ListInitElementKeyword( ViscRate2_h,'Material','Rate Factor 2',DefRValue=1.916d3)
            CALL ListInitElementKeyword( ViscEne1_h,'Material','Activation Energy 1',DefRValue=60.0d03)
            CALL ListInitElementKeyword( ViscEne2_h,'Material','Activation Energy 2',DefRValue=139.0d03)
            CALL ListInitElementKeyword( ViscTemp_h,'Material','Relative Temperature')

            IF (.NOT.ListCheckPresentAnyMaterial( CurrentModel,'Glen Allow Old Keywords')) THEN
              IF( ListCheckPresentAnyMaterial( CurrentModel,'Constant Temperature') ) THEN
                CALL Warn(Caller,'Replace >Constant Temperature< with >Relative Temperature<')
              END IF
              IF( ListCheckPresentAnyMaterial( CurrentModel,'Temperature Field Variable') ) THEN
                CALL Warn(Caller,'Replace >Temperature Field Variable< with >Relative Temperature = Equals ...<')
              END IF
            END IF
            IF (ViscArrSet_h % NotPresentAnywhere .AND. ViscTemp_h % NotPresentAnywhere ) THEN
              CALL Fatal(Caller,'>Relative Temperature< not given for viscosity model "glen"')
            END IF

            IF( ListCheckPresentAnyMaterial( CurrentModel,'Glen Enhancement Factor Function')  ) THEN
              CALL Fatal(Caller,'No Glen function API yet!')
            END IF
            R = GetConstReal( CurrentModel % Constants,'Gas Constant',Found)
            IF (.NOT.Found) R = 8.314_dp

            NewtonRelax = ListGetCReal( CurrentModel % Solver % Values,&
                'Viscosity Newton Relaxation Factor',GotRelax )
          END IF
        END IF

        NSHandles(tid) % ShearVar => VariableGet( CurrentModel % Mesh % Variables,'Shearrate',ThisOnly=.TRUE.)
        SaveShear = ASSOCIATED(NSHandles(tid) % ShearVar)
        Found = .FALSE.
        IF(SaveShear) THEN
          IF(NSHandles(tid) % ShearVar % TYPE == Variable_on_gauss_points ) THEN
            CALL Info(Caller,'Saving "Shearrate" on ip points!',Level=10)
          ELSE IF( NSHandles(tid) % ShearVar % TYPE == Variable_on_elements ) THEN
            CALL Info(Caller,'Saving "Shearrate" on elements!',Level=10)
          ELSE IF( NSHandles(tid) % ShearVar % TYPE == Variable_on_nodes ) THEN
            CALL Info(Caller,'Saving "Shearrate" on nodes!',Level=10)
            Found = .TRUE.
          ELSE
            CALL Fatal(Caller,'Invalid field type for "Shearrate"!')
          END IF
          IF(.NOT. ViscVarsZeroed) NSHandles(tid) % ShearVar % Values = 0.0_dp
        END IF

        NSHandles(tid) % ViscVar => VariableGet( CurrentModel % Mesh % Variables,'Viscosity',ThisOnly=.TRUE.)
        SaveVisc = ASSOCIATED(NSHandles(tid) % ViscVar)
        IF(SaveVisc) THEN
          IF(NSHandles(tid) % ViscVar % TYPE == Variable_on_gauss_points ) THEN
            CALL Info(Caller,'Saving "Viscosity" on ip points!',Level=10)
          ELSE IF( NSHandles(tid) % ViscVar % TYPE == Variable_on_elements ) THEN
            CALL Info(Caller,'Saving "Viscosity" on elements!',Level=10)
          ELSE IF( NSHandles(tid) % ViscVar % TYPE == Variable_on_nodes ) THEN
            CALL Info(Caller,'Saving "Viscosity" on nodes!',Level=10)
            Found = .TRUE.
          ELSE
            CALL Fatal(Caller,'Invalid field type for "Shearrate"!')
          END IF
          IF(.NOT. ViscVarsZeroed) NSHandles(tid) % ViscVar % Values = 0.0_dp
        END IF

        SaveWeight = .FALSE.
        IF( Found ) THEN
          NSHandles(tid) % WeightVar => VariableGet( CurrentModel % Mesh % Variables,'Viscosity Weight',ThisOnly=.TRUE.)
          IF( ASSOCIATED( NSHandles(tid) % WeightVar ) ) THEN
            IF( NSHandles(tid) % WeightVar % TYPE /= Variable_on_nodes ) THEN
              CALL Fatal(Caller,'Invalid field type for "Viscosity Weight"!')
            END IF
            SaveWeight = .TRUE.
            IF(.NOT. ViscVarsZeroed) NSHandles(tid) % WeightVar % Values = 0.0_dp
          END IF
        END IF

        Visited = .TRUE.
      END IF

      ViscVec0 => ListGetElementRealVec( Visc_h, ngp, BasisVec, Element )

      ViscModel = ListGetElementString( ViscModel_h, Element, Found )
      IF( .NOT. Found ) THEN
        ! Return the plain viscosity
        EffViscVec => ViscVec0
        RETURN
      END IF

      ! Initialize derivative of viscosity for when newtonian linearization is used
      IF( ViscNewton ) THEN
        ViscDerVec(1:ngp) = 0.0_dp
      END IF

      ! This reverts the viscosity model to linear
      IF( ConstantVisc ) THEN
        EffViscVec => ViscVec0
        RETURN
      END IF

      ALLOCATE(ss(ngp), s(ngp), ArrheniusFactorVec(ngp), DensVec(ngp))
      DensVec(1:ngp) = Density
      IF( .NOT. ALLOCATED( ViscWork ) ) THEN
        ALLOCATE( ViscWork(ngp) )
      ELSE IF( SIZE( ViscWork ) < ngp ) THEN
        DEALLOCATE( ViscWork )
        ALLOCATE( ViscWork(ngp) )
      END IF
      ViscVec => ViscWork(1:ngp)

      ! For non-newtonian models compute the viscosity here
      EffViscVec => ViscVec

      ! Calculate the strain rate velocity at all integration points
      ss(1:ngp) = 0.0_dp
      DO i=1,dim
        DO j=1,dim
          s(1:ngp) = MATMUL( dBasisdxVec(1:ngp,1:ntot,i), nodalsol(j,1:ntot) ) + &
              MATMUL( dBasisdxVec(1:ngp,1:ntot,j), nodalsol(i,1:ntot) )
          ss(1:ngp) = ss(1:ngp) + s(1:ngp)**2
        END DO
      END DO
      ss(1:ngp) = 0.5_dp * ss(1:ngp)

      ! Never while probing. On nodes and on elements these accumulate, so a
      ! re-assembly would add a second contribution; on gauss points the storage
      ! IS the rule -- CreateIpPerm sized the slices from the rule in force --
      ! and the count check below would fatal on the probe's first candidate.
      ! That guard is doing its job; the probe simply must not reach it.
      IF(SaveShear .AND. .NOT. NSProbe % Override ) THEN
        IF( NSHandles(tid) % ShearVar % TYPE == Variable_on_nodes ) THEN
          DO i=1,n
            NSHandles(tid) % ShearVar % Values(NSHandles(tid) % ShearVar % Perm(Element % NodeIndexes(i))) = &
                NSHandles(tid) % ShearVar % Values(NSHandles(tid) % ShearVar % Perm(Element % NodeIndexes(i))) + &
                SUM(BasisVec(1:ngp,i)*ss(1:ngp)*DetJVec(1:ngp))
          END DO
        ELSE
          i = Element % ElementIndex
          IF( NSHandles(tid) % ShearVar % TYPE == Variable_on_gauss_points ) THEN
            j = NSHandles(tid) % ShearVar % Perm(i+1) - NSHandles(tid) % ShearVar % Perm(i)
            IF(j /= ngp) THEN
              CALL Fatal(Caller,'Expected '//I2S(j)//' gauss point for "Shearrate" got '//I2S(ngp))
            END IF
            NSHandles(tid) % ShearVar % Values( &
                NSHandles(tid) % ShearVar % Perm(i)+1 : NSHandles(tid) % ShearVar % Perm(i+1) ) = ss(1:ngp)
          ELSE IF( NSHandles(tid) % ShearVar % TYPE == Variable_on_elements ) THEN
            NSHandles(tid) % ShearVar % Values(NSHandles(tid) % ShearVar % Perm(i)) = SUM(ss(1:ngp)) / ngp
          END IF
        END IF
      END IF


      SELECT CASE( ViscModel )

      CASE('glen')
        c2 = ListGetElementReal( ViscGlenExp_h,Element=Element,Found=Found)

        ! the second invariant is not taken from the strain rate tensor,
        ! but rather 2*strain rate tensor (that's why we divide by 4 = 2**2)
        s(1:ngp) = ss(1:ngp)/4.0_dp

        c3 = ListGetElementReal( ViscCritical_h,Element=Element,Found=Found)
        IF( Found ) THEN
          c3 = c3**2
          WHERE( s(1:ngp) < c3 ) s(1:ngp) = c3
        END IF

        IF( ListGetElementLogical( ViscArrSet_h,Element,Found=Found) ) THEN
          ArrheniusFactor = ListGetElementReal( ViscArr_h,Element=Element)
          ViscVec(1:ngp) = 0.5_dp * (ArrheniusFactor)**(-1.0_dp/c2) * s(1:ngp)**(((1.0_dp/c2)-1.0_dp)/2.0_dp);

          IF( ViscNewton ) THEN
            WHERE( s(1:ngp) > c3 ) ViscDerVec(1:ngp) = 0.5_dp * ArrheniusFactor**(-1.0_dp/c2) &
                * ((1.0_dp/c2)-1.0_dp)/2.0_dp * s(1:ngp)**(((1.0_dp/c2)-1.0_dp)/2.0_dp - 1.0_dp)/4.0_dp
          END IF
        ELSE
          ! lets for the time being have this hardcoded
          Tlimit = ListGetElementReal( ViscTlimit_h,Element=Element)
          A1 = ListGetElementReal( ViscRate1_h,Element=Element)
          A2 = ListGetElementReal( ViscRate2_h,Element=Element)
          Q1 = ListGetElementReal( ViscEne1_h,Element=Element)
          Q2 = ListGetElementReal( ViscEne2_h,Element=Element)

          ! WHERE is faster than DO + IF
          TempVec => ListGetElementRealVec( ViscTemp_h, ngp, BasisVec, Element )

          WHERE( TempVec(1:ngp ) < Tlimit )
            ArrheniusFactorVec(1:ngp) = A1 * EXP( -Q1/(R * (273.15_dp + TempVec(1:ngp))))
          ELSE WHERE( TempVec(1:ngp) > 0.0_dp )
            ArrheniusFactorVec(1:ngp) = A2 * EXP( -Q2/(R * (273.15_dp)))
          ELSE WHERE
            ArrheniusFactorVec(1:ngp) = A2 * EXP( -Q2/(R * (273.15_dp + TempVec(1:ngp))))
          END WHERE

          EhfVec => ListGetElementRealVec( ViscGlenFactor_h, ngp, BasisVec,Element=Element )
          ViscVec(1:ngp) = 0.5_dp * (EhFVec(1:ngp) * ArrheniusFactorVec(1:ngp))**(-1.0_dp/c2) * &
              s(1:ngp)**(((1.0_dp/c2)-1.0_dp)/2.0_dp);

          IF( ViscNewton ) THEN
            WHERE( s(1:ngp) > c3 )
              ViscDerVec(1:ngp) = 0.5_dp * (  EhFVec(1:ngp) * ArrheniusFactorVec(1:ngp))**(-1.0_dp/c2) &
                    * ((1.0_dp/c2)-1.0_dp)/2.0_dp * s(1:ngp)**(((1.0_dp/c2)-1.0_dp)/2.0_dp - 1.0_dp)/4.0_dp
            END WHERE
          END IF
        END IF


      CASE('power law')
        c2 = ListGetElementReal( ViscExp_h,Element=Element)

        c3 = ListGetElementReal( ViscCritical_h,Element=Element,Found=Found)
        IF( Found ) THEN
          c3 = c3**2
          WHERE( ss(1:ngp) < c3 ) ss(1:ngp) = c3
        END IF

        ViscVec(1:ngp) = ViscVec0(1:ngp) * ss(1:ngp)**((c2-1)/2)

        IF (ViscNewton ) THEN
          WHERE(ss(1:ngp) /= 0) ViscDerVec(1:ngp) = &
              ViscVec0(1:ngp) * (c2-1)/2 * ss(1:ngp)**((c2-1)/2-1)
        END IF

        c4 = ListGetElementReal( ViscNominal_h,Element=Element,Found=Found)
        IF( Found ) THEN
          ViscVec(1:ngp) = ViscVec(1:ngp) / c4**(c2-1)
          IF (ViscNewton ) THEN
            ViscDerVec(1:ngp) = ViscDerVec(1:ngp) / c4**(c2-1)
          END IF
        END IF

      CASE('power law too')
        c2 = ListGetElementReal( ViscExp_h,Element=Element)
        ViscVec(1:ngp) = ViscVec0(1:ngp)**(-1/c2)* ss(1:ngp)**(-(c2-1)/(2*c2)) / 2

        IF (ViscNewton ) THEN
          ViscDerVec(1:ngp) = ViscVec0(1:ngp)**(-1/c2)*(-(c2-1)/(2*c2))*ss(1:ngp)**(-(c2-1)/(2*c2)-1) / 2
        END IF

      CASE ('carreau')
        c1 = ListGetElementReal( ViscDiff_h,Element=Element)
        c2 = ListGetElementReal( ViscExp_h,Element=Element)
        c3 = ListGetElementReal( ViscTrans_h,Element=Element)
        c4 = ListGetElementReal( ViscYasuda_h,Element=Element,Found=Found)
        IF( Found ) THEN
          ViscVec(1:ngp) = ViscVec0(1:ngp) + c1 * (1 + c3**c4*ss(1:ngp)**(c4/2))**((c2-1)/c4)

          IF( ViscNewton ) THEN
            ViscDerVec(1:ngp) = c1*(1+c3**c4*ss(1:ngp)**(c4/2))**((c2-1)/c4-1)*(c2-1)/2*c3**c4*&
                ss(1:ngp)**(c4/2-1)
          END IF
        ELSE
          ViscVec(1:ngp) = ViscVec0(1:ngp) + c1 * (1 + c3*c3*ss(1:ngp))**((c2-1)/2)

          IF( ViscNewton ) THEN
            ViscDerVec(1:ngp) = c1*(c2-1)/2*c3**2*(1+c3**2*ss(1:ngp))**((c2-1)/2-1)
          END IF
        END IF

      CASE ('cross')
        c1 = ListGetElementReal( ViscDiff_h,Element=Element)
        c2 = ListGetElementReal( ViscExp_h,Element=Element)
        c3 = ListGetElementReal( ViscTrans_h,Element=Element)

        ViscVec(1:ngp) = ViscVec0(1:ngp) + c1 / (1 + c3*ss(1:ngp)**(c2/2))

        IF( ViscNewton ) THEN
          ViscDerVec(1:ngp) = -c1*c3*ss(1:ngp)**(c2/2)*c2 / (2*(1+c3*ss(1:ngp)**(c2/2))**2*ss(1:ngp))
        END IF

      CASE ('powell eyring')
        c1 = ListGetElementReal( ViscDiff_h,Element=Element)
        c2 = ListGetElementReal( ViscTrans_h,Element=Element)

        s(1:ngp) = SQRT(ss(1:ngp))

        IF( ViscNewton ) THEN
          WHERE( c2*s(1:ngp) < 1.0d-5 )
            ViscVec(1:ngp) = ViscVec0(1:ngp) + c1
            ViscDerVec(1:ngp) = 0.0_dp
          ELSE WHERE
            ! mu0 + c1*asinh(c2*s)/(c2*s), s = sqrt(ss), and d mu / d ss
            ViscVec(1:ngp) = ViscVec0(1:ngp) + c1 * LOG(c2*s(1:ngp)+SQRT(c2*c2*ss(1:ngp)+1))/(c2*s(1:ngp))
            ViscDerVec(1:ngp) = c1/(2*ss(1:ngp)*SQRT(1+c2**2*ss(1:ngp))) - &
                c1*LOG(c2*s(1:ngp)+SQRT(c2**2*ss(1:ngp)+1))/(c2*s(1:ngp)**3)/2
          END WHERE
        ELSE
          WHERE( c2*s(1:ngp) < 1.0d-5 )
            ViscVec(1:ngp) = ViscVec0(1:ngp) + c1
          ELSE WHERE
            ViscVec(1:ngp) = ViscVec0(1:ngp) + c1 * LOG(c2*s(1:ngp)+SQRT(c2*c2*ss(1:ngp)+1))/(c2*s(1:ngp))
          END WHERE
        END IF

      CASE( 'smagorinsky' )
        ! As the scalar EffectiveViscosity in MaterialModels.F90 (FlowSolve):
        ! mu = mu0 + rho*C*h^2*sqrt(2*ss)/2, with h the element diameter and
        ! C = "Smagorinsky Constant" (it is c in this formula, not the textbook
        ! Cs: c = 2*Cs^2 when h is taken as the filter width).
        SmagVec => ListGetElementRealVec( ViscSmag_h, ngp, BasisVec, Element, Found )
        IF( .NOT. Found ) CALL Fatal(Caller, &
            '"Viscosity Model = Smagorinsky" needs "Smagorinsky Constant"')
        hSmag = ElementDiameter( Element, Nodes )
        ViscVec(1:ngp) = ViscVec0(1:ngp) + &
            DensVec(1:ngp) * SmagVec(1:ngp) * hSmag**2 * SQRT(2*ss(1:ngp)) / 2
        IF( ViscNewton ) THEN
          ! d mu / d ss, singular at ss = 0 where it is left at zero.
          WHERE( ss(1:ngp) > 0._dp ) ViscDerVec(1:ngp) = &
              DensVec(1:ngp) * SmagVec(1:ngp) * hSmag**2 * SQRT(2._dp) / (4*SQRT(ss(1:ngp)))
        END IF

      CASE('ke','k-epsilon','rng k-epsilon','spalart-allmaras','k-omega','sst k-omega')
        ! Shared with the scalar EffectiveViscosity in MaterialModels.
        CALL TurbulentViscosityVec( ViscModel, Element, n, ngp, BasisVec, &
            ViscVec0(1:ngp), DensVec(1:ngp), ss(1:ngp), ViscVec(1:ngp), Found )
        IF( .NOT. Found ) CALL Fatal(Caller,'Unknown turbulence model: ['//TRIM(ViscModel)//']')

      CASE DEFAULT
        CALL Fatal(Caller,'Unknown material model: ['//TRIM(ViscModel)//']')

      END SELECT

      IF( ViscNewton ) THEN
        IF(GotRelax) ViscDerVec(1:ngp) = NewtonRelax * ViscDerVec(1:ngp)
      END IF

      ! If requested, save viscosity field (on nodes, ip points or elements).
      IF(SaveVisc .AND. .NOT. NSProbe % Override ) THEN
        IF( NSHandles(tid) % ViscVar % TYPE == Variable_on_nodes ) THEN
          DO i=1,n
            NSHandles(tid) % ViscVar % Values(NSHandles(tid) % ViscVar % Perm(Element % NodeIndexes(i))) = &
                NSHandles(tid) % ViscVar % Values(NSHandles(tid) % ViscVar % Perm(Element % NodeIndexes(i))) + &
                SUM(BasisVec(1:ngp,i)*ViscVec(1:ngp)*detJVec(1:ngp))
          END DO
        ELSE
          i = Element % ElementIndex
          IF( NSHandles(tid) % ViscVar % TYPE == Variable_on_gauss_points ) THEN
            j = NSHandles(tid) % ViscVar % Perm(i+1) - NSHandles(tid) % ViscVar % Perm(i)
            IF(j /= ngp) THEN
              CALL Fatal(Caller,'Expected '//I2S(j)//' gauss point for "Viscosity" got '//I2S(ngp))
            END IF
            NSHandles(tid) % ViscVar % Values( &
                NSHandles(tid) % ViscVar % Perm(i)+1 : NSHandles(tid) % ViscVar % Perm(i+1) ) = ViscVec(1:ngp)
          ELSE
            NSHandles(tid) % ViscVar % Values(NSHandles(tid) % ViscVar % Perm(i)) = SUM(ViscVec(1:ngp)) / ngp
          END IF
        END IF
      END IF

      ! If requested, save normalization weight associated to viscosity (and shearrate).
      IF(SaveWeight .AND. .NOT. NSProbe % Override ) THEN
        DO i=1,n
          NSHandles(tid) % WeightVar % Values(NSHandles(tid) % WeightVar % Perm(Element % NodeIndexes(i))) = &
              NSHandles(tid) % WeightVar % Values(NSHandles(tid) % WeightVar % Perm(Element % NodeIndexes(i))) + &
              SUM(BasisVec(1:ngp,i)*detJVec(1:ngp))
        END DO
      END IF

      END ASSOCIATE

    END FUNCTION EffectiveViscosityVec



    !------------------------------------------------------------------------------
    ! A special subroutine for performing static condensation when the velocity
    ! (the first dim components of the solution) is augmented by a bubble part.
    ! The speciality is that the bubble part at the previous time level
    ! is retrieved to approximate the first time derivative in a consistent manner.
    ! This version works only with the BDF(1) method, as higher-order versions have
    ! not yet been implemented.
    !------------------------------------------------------------------------------
    SUBROUTINE LCondensate( N, nb, dim, M, K, F, xprev, x, Element_id )
      !------------------------------------------------------------------------------
      USE LinearAlgebra
      IMPLICIT NONE

      INTEGER, INTENT(IN) :: N   ! The number of retained DOFs per scalar field
      INTEGER, INTENT(IN) :: nb  ! The number of eliminated DOFs per scalar field
      INTEGER, INTENT(IN) :: dim ! The number of bubble-augmented fields
      REAL(KIND=dp), INTENT(IN) :: M(:,:)
      REAL(KIND=dp), INTENT(INOUT) :: K(:,:), F(:)
      REAL(KIND=dp), INTENT(IN), OPTIONAL :: x(:,:)     ! The solution without
      ! bubbles
      REAL(KIND=dp), INTENT(IN), OPTIONAL :: xprev(:,:) ! The previous solution
      ! without bubbles
      INTEGER, INTENT(IN), OPTIONAL :: Element_id       ! The element identifier

      ! This subroutine accesses the current solution's bubble history --
      ! CurrentModel % Solver % Variable % BubbleValues/BubblePrevValues
      ! (Types.F90) -- through BubbleHistoryGetPrev/BubbleHistorySetCur
      ! (MatrixAssembly.F90), keyed by Element_id.

  !------------------------------------------------------------------------------
      LOGICAL :: ComputeBubblePart, StoreBubblePart
      REAL(KIND=dp) :: Kbb(nb*dim,nb*dim), Fb(nb*dim)
      REAL(KIND=dp) :: BubblePrevSlice(nb*dim), BubbleCurSlice(nb*dim)
      REAL(KIND=dp) :: Kbl(nb*dim,n*(dim+1)), Klb(n*(dim+1), nb*dim)

      REAL(KIND=dp) :: xl(n*(dim+1)), xlprev((n+nb)*(dim+1))

      INTEGER :: DOFs
      INTEGER :: p, q, Cdofs((dim+1)*n), Bdofs(dim*nb)
  !------------------------------------------------------------------------------
      ! StoreBubblePart: recover and store the bubble part for the current
      ! iterate x (also steady, for the Newton terms, see NewtonTrialVec).
      ! ComputeBubblePart: in addition, form the BDF(1) time derivative.
      StoreBubblePart = PRESENT(x) .AND. PRESENT(Element_id)
      ComputeBubblePart = StoreBubblePart .AND. PRESENT(xprev)

      DOFs = dim + 1

      ! Vectorize the input array x and
      ! create xlprev that contains the full previous solution including
      ! the bubble DOFs. First insert the DOFs that are retained:
      q = 0
      DO p = 1,n
        DO i = 1,DOFs
          q = q + 1
          Cdofs(q) = DOFs*(p-1) + i
        END DO
      END DO

      ! Then the DOFs of the bubble part:
      q = 0
      DO p = 1,nb
        DO i = 1,dim
          q = q + 1
          Bdofs(q) = DOFs*(p-1) + i + n*DOFs
        END DO
      END DO

      IF (StoreBubblePart) THEN
        q = 0
        DO p = 1,n
          DO i = 1,DOFs
            q = q + 1
            xl(q) = x(i,p)
          END DO
        END DO
      END IF

      ! The following only works for the BDF(1) method:
      IF (ComputeBubblePart) THEN
        xlprev = 0
        q = 0
        DO p = 1,n
          DO i = 1,DOFs
            q = q + 1
            xlprev(cdofs(q)) = xprev(i,p) ! cdofs identity mapping?
          END DO
        END DO

        CALL BubbleHistoryGetPrev( CurrentModel % Solver % Variable, Element_id, dim*nb, BubblePrevSlice )
        q = 0
        DO p = 1,nb
          DO i = 1,dim
            q = q + 1
            xlprev(bdofs(q)) = BubblePrevSlice(q)
          END DO
        END DO

        K = K + M / dt
        F = F + MATMUL(M,xlprev) / dt
      END IF

      Kbb = K(Bdofs,Bdofs)
      Kbl = K(Bdofs,Cdofs)
      Klb = K(Cdofs,Bdofs)
      Fb  = F(Bdofs)

      ! The coarse end of the probe's ladder is a rule that cannot integrate the
      ! bubble block: on a quad with b:4 the four point rule leaves Kbb singular,
      ! and InvertMatrix ends the run rather than returning an answer. Such a
      ! rule is not a usable rule at all, so the candidate is DISCARDED -- not
      ! compared, and not compared uncondensed either, since the bubble rows are
      ! never glued and judging a rule on them only over-states it.
      IF( NSProbe % Override ) THEN
        BLOCK
          REAL(KIND=dp) :: KbbLU(nb*dim,nb*dim)
          INTEGER :: ipiv(nb*dim), LUinfo
          KbbLU = Kbb
          CALL DGETRF( nb*dim, nb*dim, KbbLU, nb*dim, ipiv, LUinfo )
          IF( LUinfo /= 0 ) THEN
            ProbeReject = .TRUE.
            RETURN
          END IF
        END BLOCK
      END IF

      CALL InvertMatrix( Kbb,Nb*dim )

      F(cdofs) = F(cdofs) - MATMUL( Klb, MATMUL( Kbb, Fb ) )
      K(cdofs,cdofs) = &
          K(cdofs,cdofs) - MATMUL( Klb, MATMUL( Kbb,Kbl ) )

      ! The bubble part evaluated for the current solution candidate. Not while
      ! probing: the bubble history is state kept per element -- the same
      ! class of thing as an integration point history -- and a re-assembly
      ! at another rule would leave the wrong one behind for the next
      ! timestep to read.
      IF (StoreBubblePart .AND. .NOT. NSProbe % Override) THEN
        BubbleCurSlice = MATMUL(Kbb,Fb-MATMUL(Kbl,xl))
        CALL BubbleHistorySetCur( CurrentModel % Solver % Variable, Element_id, dim*nb, BubbleCurSlice )
      END IF
      !------------------------------------------------------------------------------
    END SUBROUTINE LCondensate
    !------------------------------------------------------------------------------

  END SUBROUTINE LocalBulkMatrix


!------------------------------------------------------------------------------
! Assemble local finite element matrix for a single boundary element and glue
! it to the global matrix.
!------------------------------------------------------------------------------
  SUBROUTINE LocalBoundaryMatrix( Element, n, nd, dim, dt, SpecificLoad, InitHandles, &
      FrictionNewton)
!------------------------------------------------------------------------------
    IMPLICIT NONE

    TYPE(Element_t), POINTER, INTENT(IN) :: Element
    INTEGER, INTENT(IN) :: n, nd, dim
    REAL(KIND=dp), INTENT(IN) :: dt
    LOGICAL, INTENT(IN) :: SpecificLoad, FrictionNewton
    LOGICAL, INTENT(INOUT) :: InitHandles
!------------------------------------------------------------------------------
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp), TARGET :: STIFF(nd*(dim+1),nd*(dim+1)), FORCE(nd*(dim+1))
    REAL(KIND=dp), ALLOCATABLE :: Basis(:)
    CHARACTER(LEN=MAX_NAME_LEN) :: str, FSSAFlag
    INTEGER :: c,i,j,k,l,p,q,t,ngp,norm_comp,no_slip_comp
    LOGICAL :: NormalTangential, HaveSlip, HaveForce, HavePres, HaveFrictionW, HaveFrictionU, &
        HaveFriction, HaveNormal, FrictionNormal, Found, Stat, HaveFSSA, HaveWallLaw, VMSWall, &
        FoundLoad, GotRelax, LocalNewton, HaveNormalSlip
    REAL(KIND=dp) :: ExtPressure, s, detJ, FSSAtheta, wut0, wexp, wcoeff, un, ut, rho, mu, &
        WallDist, WallRoughness, FrictionVelocity, DFX
    REAL(KIND=dp) :: SlipCoeff(3), NormalSlipCoeff, SurfaceTraction(3), Normal(3), Tangent(3), Tangent2(3), &
        Vect(3), Velo(3), TanFrictionCoeff, DummyVals(1), LoadVec(dim), FSSAaccum, &
        NewtonRelax
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(ValueHandle_t), SAVE :: MassFlux_h
    REAL(KIND=dp) :: MassFlux, rhoB
    LOGICAL :: HaveMassFlux
    TYPE(ValueHandle_t), SAVE :: ExtPressure_h, SurfaceTraction_h, SlipCoeff_h, NormalSlipCoeff_h, &
        NormalTangential_h, NormalTangentialVelo_h, WeertmanCoeff_h, WeertmanExp_h, &
        FrictionUt0_h, FrictionNormal_h, FrictionCoeff_h, &
        WallLayerThickness_h, WallRoughness_h, Visc_h, &
        FSSAtheta_h, Dens_h, Load_h(3), FSSAaccum_h
    INTERFACE
      SUBROUTINE SOLVE_UFRIC(DENSIT,VISCOS,DIST,ROUGH,UT,UFRIC,DFX)
        USE Types, ONLY : dp
        REAL(KIND=dp) :: DENSIT,VISCOS,DIST,ROUGH,UT,UFRIC,DFX
      END SUBROUTINE SOLVE_UFRIC
    END INTERFACE
    TYPE(VariableHandle_t), SAVE :: Velo_v
    TYPE(Variable_t), POINTER, SAVE :: NrmSol, VeloSol
    TYPE(ValueList_t), POINTER :: BC
    REAL(KIND=dp) :: TanFder,JAC(nd*(dim+1),nd*(dim+1)),SOL(nd*(dim+1)),NodalSol(dim+1,nd)
    TYPE(Variable_t), POINTER, SAVE :: SlipCoeffVar, SlipSpeedVar, SlipWeightVar
    LOGICAL, SAVE :: SaveSlipSpeed, SaveSlipCoeff, SaveSlipWeight

    SAVE Basis, HaveNormal, GotRelax, NewtonRelax

!------------------------------------------------------------------------------

    IF( InitHandles ) THEN
      CALL ListInitElementKeyword( ExtPressure_h,'Boundary Condition','Normal Surface Traction')
      IF( .NOT. ListGetElementSomewhere( ExtPressure_h) ) THEN
        CALL ListInitElementKeyword( ExtPressure_h,'Boundary Condition','External Pressure')
      END IF
      ! FlowSolve's alias of "External Pressure".
      IF( .NOT. ListGetElementSomewhere( ExtPressure_h) ) THEN
        CALL ListInitElementKeyword( ExtPressure_h,'Boundary Condition','Normal Pressure')
      END IF
      CALL ListInitElementKeyword( MassFlux_h,'Boundary Condition','Mass Flux')
      CALL ListInitElementKeyword( SurfaceTraction_h,'Boundary Condition','Surface Traction',InitVec3D=.TRUE.)
      CALL ListInitElementKeyword( SlipCoeff_h,'Boundary Condition','Slip Coefficient',InitVec3D=.TRUE.)
      CALL ListInitElementKeyword( NormalSlipCoeff_h,'Boundary Condition','Normal Slip Coefficient')

      CALL ListInitElementKeyword( FrictionCoeff_h,'Boundary Condition','Friction Coefficient',&
          EvaluateAtIp=.TRUE., DummyCount=1)
      CALL ListInitElementKeyword( FrictionNormal_h,'Boundary Condition','Friction Normal Velocity Zero')
      CALL ListInitElementKeyword( FrictionUt0_h,'Boundary Condition','Friction Linear Velocity')
      IF(FrictionUt0_h % NotPresentAnywhere) THEN
        CALL ListInitElementKeyword( FrictionUt0_h,'Boundary Condition','Weertman Linear Velocity')
      END IF

      CALL ListInitElementKeyword( WeertmanCoeff_h,'Boundary Condition','Weertman Friction Coefficient')
      CALL ListInitElementKeyword( WeertmanExp_h,'Boundary Condition','Weertman Exponent')

      CALL ListInitElementKeyword( NormalTangentialVelo_h,'Boundary Condition',&
          'Normal-Tangential Velocity' )
      CALL ListInitElementKeyword( NormalTangential_h,'Boundary Condition',&
          'Normal-Tangential '//GetVarName(CurrentModel % Solver % Variable) )
      CALL ListInitElementKeyword( FSSAtheta_h, 'Boundary Condition',&
           'FSSA Theta')
      str = ListGetString( CurrentModel % Solver % Values,'Normal Vector Name',Found )
      IF(.NOT. Found) str = 'Normal Vector'
      NrmSol => VariableGet( CurrentModel % Solver % Mesh % Variables, str, ThisOnly = .TRUE.)

      VeloSol => CurrentModel % Solver % Variable

      !CALL ListInitElementVariable( Normal_v, str, Found=HaveNormal)

      CALL ListInitElementKeyword( WallLayerThickness_h,'Boundary Condition','Boundary Layer Thickness')
      CALL ListInitElementKeyword( WallRoughness_h,'Boundary Condition','Surface Roughness')

      CALL ListInitElementVariable( Velo_v )
      CALL ListInitElementKeyword( Dens_h,'Material','Density')
      CALL ListInitElementKeyword( Visc_h,'Material','Viscosity')
      DO i=1,dim
        CALL ListInitElementKeyword( Load_h(i),'Body Force','Flow Bodyforce '//I2S(i))
      END DO
      CALL ListInitElementKeyword( FSSAaccum_h,'Boundary Condition','FSSA Accumulation')

      NewtonRelax = ListGetCReal( CurrentModel % Solver % Values,&
          'Friction Newton Relaxation Factor',GotRelax )
      IF(.NOT. GotRelax) NewtonRelax = 1.0_dp

      SlipCoeffVar => VariableGet( CurrentModel % Mesh % Variables,'Slip Coefficient',ThisOnly=.TRUE.)
      SaveSlipCoeff = ASSOCIATED(SlipCoeffVar)
      IF(SaveSlipCoeff) SlipCoeffVar % Values = 0.0_dp

      SaveSlipSpeed = .FALSE.
      IF( SaveSlipCoeff ) THEN
        SlipSpeedVar => VariableGet( CurrentModel % Mesh % Variables,'Slip Speed',ThisOnly=.TRUE.)
        SaveSlipSpeed = ASSOCIATED(SlipSpeedVar)
        IF(SaveSlipSpeed) SlipSpeedVar % Values = 0.0_dp

        SlipWeightVar => VariableGet( CurrentModel % Mesh % Variables,'Slip Weight',ThisOnly=.TRUE.)
        SaveSlipWeight = ASSOCIATED(SlipWeightVar)
        IF(SaveSlipWeight) SlipWeightVar % Values = 0.0_dp
      END IF

      InitHandles = .FALSE.
    END IF

    BC => GetBC()
    IF( ALLOCATED( Basis ) ) THEN
      IF( SIZE( Basis ) < nd ) THEN
        DEALLOCATE( Basis )
      END IF
    END IF

    IF( .NOT. ALLOCATED( Basis ) ) THEN
      ALLOCATE( Basis(nd) )
    END IF

    CALL GetElementNodes( Nodes )
    STIFF = 0.0d0
    JAC = 0.0d0
    FORCE = 0.0d0
    c = dim + 1

    ! Numerical integration:
    !-----------------------
    IP = GaussPoints( Element )
    ngp = IP % n

    LocalNewton = .FALSE.
    NormalTangential = ListGetElementLogical( NormalTangentialVelo_h, Element, Found )
    IF (.NOT.Found) THEN
      NormalTangential = ListGetElementLogical( NormalTangential_h, Element, Found )
    END IF

    FrictionNormal = .FALSE.
    TanFder=0._dp
    no_slip_comp = 0

    ! There is no elemental routine for this.
    ! So whereas this breaks the beauty it does not cost too much.
    FSSAFlag = GetString(BC, 'FSSA Flag', Found)
    IF (.NOT.Found) FSSAFlag = 'none'

    HaveFrictionW = ListCheckPresent( BC,'Weertman Friction Coefficient')
    HaveFrictionU = ListCheckPresent( BC,'Friction Coefficient')
    HaveFriction = HaveFrictionU .OR. HaveFrictionW

    ! Turbulent boundary-layer log-law wall function, as used by FlowSolve's
    ! "Wall Law" BC and by the turbulence-model solvers' own wall treatment
    ! (KESolver's EpsilonWall, Komega/SSTKomega's OmegaWall). Treated as just
    ! another nonlinear friction law feeding the slip-coefficient mechanism
    ! below, Picard-linearized like the generic "Friction Coefficient" case.
    !
    ! "VMS Wall" (FlowSolve's wall BC for its VMS) is the same wall law here.
    ! FlowSolve's version applied rho*u_tau^2 itself as the coefficient of u.v
    ! on all velocity components (its consistency terms, built from the
    ! boundary element's own tangential derivatives, vanish): this is the
    ! dimensionally right friction rho*u_tau^2/|u_t| on the tangential
    ! components, i.e. the wall function. As with "Wall Law", the wall-normal
    ! velocity is the case's own Dirichlet condition (e.g. "Velocity 2 = 0").
    VMSWall = ListGetLogical( BC, 'VMS Wall', Found )
    HaveWallLaw = ( ListGetLogical( BC, 'Wall Law', Found ) .OR. VMSWall ) .AND. .NOT. HaveFriction

    IF( HaveFriction .OR. HaveWallLaw ) THEN
      wut0 = ListGetElementReal( FrictionUt0_h, Element = Element )
      FrictionNormal = ListGetElementLogical( FrictionNormal_h, Element )
    END IF

    DO t=1,ngp
!------------------------------------------------------------------------------
!    Basis function values & derivatives at the integration point
!------------------------------------------------------------------------------
      stat = ElementInfo( Element,Nodes,IP % u(t),IP % v(t),IP % w(t), detJ, Basis )

      s = detJ * IP % s(t)

      ! Axisymmetric (no swirl): the integration measure is r ds instead of
      ! ds -- boundary integrals need only this, no extra "hoop" term (that is
      ! purely a bulk viscous-stress-divergence artefact; see LocalBulkMatrix).
      IF( CurrentCoordinateSystem() == AxisSymmetric ) THEN
        s = s * SUM( Nodes % x(1:n) * Basis(1:n) )
      END IF

      ! Given force on a boundary componentwise
      !----------------------------------------
      SurfaceTraction = ListGetElementReal3D( SurfaceTraction_h, Basis, Element, HaveForce, GaussPoint = t )

      ! Given force to the normal direction
      !------------------------------------
      ExtPressure = ListGetElementReal( ExtPressure_h, Basis, Element, HavePres, GaussPoint = t )

      ! Slip coefficient
      !----------------------------------
      SlipCoeff = ListGetElementReal3D( SlipCoeff_h, Basis, Element, HaveSlip, GaussPoint = t )
      NormalSlipCoeff = ListGetElementReal( NormalSlipCoeff_h, Basis, Element, HaveNormalSlip, GaussPoint = t )

      FSSAtheta = ListGetElementReal( FSSAtheta_h, Basis, Element, HaveFSSA, GaussPoint = t )
      IF (HaveFSSA) THEN
        IF (FSSAtheta == 0.0) HaveFSSA = .FALSE.
        rho = ListGetElementRealParent( Dens_h, Basis, Element, Found )
        IF (.NOT.Found .AND. t==1) THEN
          CALL WARN('IncompressibleNSSolver (FSSA)','"Density" in Parent element not found!')
          HaveFSSA = .FALSE.
        END IF
      END IF

      IF (HaveFSSA) THEN
        ! Flow bodyforce if present
        LoadVec = 0._dp
        FoundLoad = .FALSE.
        DO i=1,dim
          LoadVec(i) = ListGetElementRealParent( Load_h(i), Basis, Element, Found )
          FoundLoad = FoundLoad .OR. Found
          IF( Found .AND. .NOT.SpecificLoad) THEN
            LoadVec(i) = rho * LoadVec(i)
          END IF
        END DO
        IF (.NOT.FoundLoad) THEN
          CALL WARN('IncompressibleNSSolver (FSSA)','No component of "Flow Body Force" in Parent element found!')
          HaveFSSA = .FALSE.
        END IF
      END IF

      ! Nothing to do, exit the routine
      !---------------------------------
      HaveMassFlux = ListGetElementSomewhere( MassFlux_h )
      IF( HaveMassFlux ) HaveMassFlux = ListCheckPresent( BC, 'Mass Flux' )
      IF(.NOT. (HaveForce .OR. HavePres .OR. HaveSlip .OR. HaveNormalSlip .OR. &
          HaveFriction .OR. HaveWallLaw .OR. HaveFSSA .OR. HaveMassFlux)) RETURN

      ! Calculate normal vector only if needed, which is almost always...
      IF( HavePres .OR. NormalTangential .OR. HaveFriction .OR. HaveWallLaw .OR. HaveFSSA .OR. HaveNormalSlip ) THEN
        Normal = ConsistentNormalVector( CurrentModel % Solver, NrmSol, Element, Found, Basis = Basis )
        IF(.NOT. Found) Normal = NormalVector( Element, Nodes, IP % u(t), IP % v(t),.TRUE. )

        ! Define normal component so we can differentiate the treatment of normal and tangent directions
        ! if needed. If n-t coordinates are not used we take the dominating direction assuming cartesian system.
        norm_comp = 1
        IF( .NOT. NormalTangential) THEN
          DO i=2,dim
            IF(ABS(Normal(i)) > ABS(Normal(norm_comp))) norm_comp = i
          END DO
        END IF

        ! If we have normal slip given we now now to which component it affects.
        ! This overwrites potential "slip coefficient" if given for this component!
        IF(HaveNormalSlip) THEN
          SlipCoeff(norm_comp) = NormalSlipCoeff
        END IF
      END IF

      ! Create friction model if "slip coefficient" is not given.
      ! Because of backward compatibility we cannot allow for both slip and
      ! friction at the same time.
      !---------------------------------------------------------------------
      IF( (HaveFriction .OR. HaveWallLaw) .AND. .NOT. HaveSlip ) THEN
        ! Velocity at integration point for nonlinear friction laws
        Velo = ListGetElementVectorSolution( Velo_v, Basis, Element, dofs = dim )

        ! It seems futile to take normal component away as it is usually zero by construction!
        ! We include here the option not to remove it.
        IF(.NOT. FrictionNormal ) THEN
          un = SUM( Normal(1:dim) * Velo(1:dim) )
          velo(1:dim) = velo(1:dim)-un*normal(1:dim)
        END IF
        ut = MAX(wut0, SQRT(SUM(Velo(1:dim)**2)))

        IF( HaveFrictionW ) THEN
          ! Weertman friction law computed internally
          wcoeff = ListGetElementReal( WeertmanCoeff_h, Basis, Element, GaussPoint = t )
          wexp = ListGetElementReal( WeertmanExp_h, Basis, Element, GaussPoint = t )
          TanFrictionCoeff = MIN(wcoeff * ut**(wexp-1.0_dp),1.0d20)
          ! dTanFrictionCoeff/dut for Newton
          IF(FrictionNewton ) THEN
            TanFder=0._dp
            IF ((ut > wut0).AND.(TanFrictionCoeff < 1.0d20)) &
                TanFder = (wexp-1.0_dp) * wcoeff * ut**(wexp-2.0_dp)
            LocalNewton = .TRUE.
          END IF
        ELSE IF( HaveFrictionU ) THEN
          ! Else, user defined friction law
          DummyVals(1) = ut
          TanFrictionCoeff = ListGetElementReal( FrictionCoeff_h, Basis, Element, &
              GaussPoint = t, DummyVals = DummyVals )
        ELSE
          ! HaveWallLaw: turbulent boundary-layer log-law (Reichardt's wall law,
          ! same Solve_UFric root-find FlowSolve's NavierStokesWallLaw and the
          ! turbulence solvers' own wall functions use). ut is floored to
          ! MAX(wut0, ...) above, i.e. at least the 1.d-9 default, so Solve_UFric
          ! never sees ut==0. Picard-linearized: no analytic d(TanFrictionCoeff)/dut.
          rho = ListGetElementRealParent( Dens_h, Basis, Element, Found )
          mu  = ListGetElementRealParent( Visc_h, Basis, Element, Found )
          WallDist = ListGetElementReal( WallLayerThickness_h, Basis, Element, GaussPoint = t, Found = Found )
          ! "VMS Wall" without "Boundary Layer Thickness": the height of the
          ! parent element over this face, as FlowSolve's VMS wall did.
          IF( (.NOT. Found .OR. WallDist <= 0._dp) .AND. VMSWall ) WallDist = ParentHeight( Element )
          IF( WallDist <= 0._dp ) CALL Fatal('IncompressibleNSSolver::LocalBoundaryMatrix', &
              '"Wall Law"/"VMS Wall" needs a positive "Boundary Layer Thickness"')
          WallRoughness = ListGetElementReal( WallRoughness_h, Basis, Element, GaussPoint = t, Found = Found )
          IF( .NOT. Found ) WallRoughness = 0._dp

          CALL Solve_UFric( rho, mu, WallDist, WallRoughness, MAX(ut,1.0d-9), FrictionVelocity, DFX )
          TanFrictionCoeff = rho * FrictionVelocity**2 / MAX(ut,1.0d-9)
        END IF

        ! We Do not set the slip in normal direction if given by friction model only.
        DO i=1,dim
          IF(i /= norm_comp) SlipCoeff(i) = TanFrictionCoeff
        END DO

        IF(.NOT. HaveNormalSlip) THEN
          no_slip_comp = norm_comp
        END IF

        ! We initially have friction given and translate it to terms of slip coefficient.
        ! The code is then continued as if we would have slip coefficients.
        HaveSlip = .TRUE.

        IF(SaveSlipSpeed) THEN
          DO i=1,n
            j = SlipSpeedVar % Perm(Element % NodeIndexes(i))
            IF(j>0) THEN
              SlipSpeedVar % Values(j) = SlipSpeedVar % Values(j) + &
                  Basis(i) * IP % s(t) * ut
            END IF
          END DO
        END IF
      END IF

      IF(SaveSlipCoeff) THEN
        DO i=1,n
          j = SlipCoeffVar % Perm(Element % NodeIndexes(i))
          IF(j>0) THEN
            SlipCoeffVar % Values(j) = SlipCoeffVar % Values(j) + &
                Basis(i) * IP % s(t) * MAXVAL(SlipCoeff(1:dim))
          END IF
        END DO
        IF(SaveSlipWeight) THEN
          DO i=1,n
            j = SlipWeightVar % Perm(Element % NodeIndexes(i))
            IF(j>0) SlipWeightVar % Values(j) = SlipWeightVar % Values(j) + Basis(i) * IP % s(t)
          END DO
        END IF
      END IF

      ! Project external pressure to the normal direction
      IF( HavePres ) THEN
        IF( NormalTangential ) THEN
          SurfaceTraction(1) = SurfaceTraction(1) + ExtPressure
        ELSE
          SurfaceTraction = SurfaceTraction + ExtPressure * Normal
        END IF
        HaveForce = .TRUE.
      END IF

      ! Calculate directions for N-T system
      IF( NormalTangential ) THEN
        SELECT CASE( dim )
        CASE(2)
          Tangent(1) =  Normal(2)
          Tangent(2) = -Normal(1)
          Tangent(3) =  0.0_dp
          Tangent2   =  0.0_dp
        CASE(3)
          CALL TangentDirections( Normal, Tangent, Tangent2 )
        END SELECT
      END IF

      ! Assemble the slip coefficients to the stiffness matrix
      IF( HaveSlip ) THEN
        IF ( NormalTangential ) THEN
          DO i=1,dim
            ! We know by construction that if only friction models are given there is no normal slip.
            IF(i==no_slip_comp) CYCLE
            SELECT CASE(i)
            CASE(1)
              Vect = Normal
            CASE(2)
              Vect = Tangent
            CASE(3)
              Vect = Tangent2
            END SELECT

            DO p=1,nd
              DO q=1,nd
                DO j=1,dim
                  DO k=1,dim
                    STIFF( (p-1)*c+j,(q-1)*c+k ) = &
                        STIFF( (p-1)*c+j,(q-1)*c+k ) + &
                        s * SlipCoeff(i) * Basis(q) * Basis(p) * Vect(j) * Vect(k)

                    IF(LocalNewton) THEN
                      ! Only tangential directions have Newton linearization
                      IF(i==norm_comp) CYCLE
                      JAC((p-1)*c+j,(q-1)*c+k ) = JAC((p-1)*c+j,(q-1)*c+k ) + &
                          s * TanFder * Basis(q) * Basis(p) * Vect(j) * velo(k) * SUM(velo(1:dim)*Vect(1:dim))/ut
                    END IF

                  END DO
                END DO
              END DO
            END DO
          END DO
        ELSE
          DO p=1,nd
            DO q=1,nd
              DO i=1,dim
                IF(i == no_slip_comp) CYCLE
                STIFF( (p-1)*c+i,(q-1)*c+i ) = &
                    STIFF( (p-1)*c+i,(q-1)*c+i ) + &
                    s * SlipCoeff(i) * Basis(q) * Basis(p)

               IF(LocalNewton) THEN
                 DO j=1,dim
                  IF(i==norm_comp) CYCLE
                  JAC((p-1)*c+i,(q-1)*c+j ) = JAC((p-1)*c+i,(q-1)*c+j ) + &
                        s * TanFder * Basis(q) * Basis(p) * velo(i) * velo(j) / ut
                 END DO
               END IF

              END DO
            END DO
          END DO
        END IF
      END IF


      ! Assemble given forces to r.h.s.
      IF( HaveForce .OR. HavePres .OR. HaveFSSA ) THEN
        FSSAaccum = ListGetElementReal( FSSAaccum_h, Basis, Element, GaussPoint = t )
        IF ( NormalTangential ) THEN
          DO i=1,dim
            SELECT CASE(i)
            CASE(1)
              Vect = Normal
            CASE(2)
              Vect = Tangent
            CASE(3)
              Vect = Tangent2
            END SELECT

            DO q=1,nd
              DO j=1,dim
                l = (q-1)*c + j
                FORCE(l) = FORCE(l) + s * Basis(q) * SurfaceTraction(i) * Vect(j)
                IF(HaveFSSA) THEN
                  IF (i==1) FORCE(l) = FORCE(l) + s * FSSAtheta * dt * FSSAaccum * Basis(q) * LoadVec(j)
                END IF
              END DO
            END DO
          END DO
        ELSE
          DO i=1,dim
            DO q=1,nd
              k = (q-1)*c + i
              FORCE(k) = FORCE(k) + s * Basis(q) * SurfaceTraction(i)
              IF(HaveFSSA) THEN
                FORCE(k) = FORCE(k) + s * FSSAtheta * dt *  FSSAaccum * Basis(q) * LoadVec(i)
              END IF
            END DO
          END DO
        END IF
      END IF

      ! "Mass Flux" m (as FlowSolve): mass flux INTO the domain through the
      ! boundary, rho*u.n = -m. With "GradP Discretization" the continuity row
      ! is (u, grad q) = -(div u, q) + <u.n, q>, so u.n is natural there and
      ! is given by the load <u.n, q> = -<m/rho, q> (the solver refuses "Mass
      ! Flux" without it, where it would be a source on the boundary instead).
      MassFlux = ListGetElementReal( MassFlux_h, Basis, Element, Found, GaussPoint = t )
      IF( Found ) THEN
        rhoB = ListGetElementRealParent( Dens_h, Basis, Element, Found )
        IF( .NOT. Found ) rhoB = 1.0_dp
        DO q=1,nd
          FORCE(q*c) = FORCE(q*c) - s * MassFlux / rhoB * Basis(q)
        END DO
      END IF

      !FSSA stabilization: sum_i <u_i*n_i*v_z> * StabCoeff, i=1,..,dim
      !---------------------------------------------------------------

      IF ( HaveFSSA ) THEN
        SELECT CASE(FSSAFlag)
          ! version 1,  approximation with normal pointing into z-direction
        CASE ('normal')
          DO p=1,nd
            DO q=1,nd
              STIFF( (p-1)*c+dim,(q-1)*c+dim ) = &
                  STIFF( (p-1)*c+dim,(q-1)*c+dim )  &
                  - s * FSSAtheta * dt * LoadVec(dim) * Basis(q) * Basis(p) * Normal(dim)
            END DO
          END DO
          ! version 2, transposed
        CASE ('transposed')
          DO p=1,nd
            DO q=1,nd
              DO i=1,dim
                STIFF( (p-1)*c+i,(q-1)*c+dim ) = &
                     STIFF( (p-1)*c+i,(q-1)*c+dim )  &
                     - s * FSSAtheta * dt * LoadVec(dim) * Basis(q) * Basis(p) * Normal(i)
              END DO
            END DO
          END DO
        CASE ('full') ! full entry matrix FSSA
          DO p=1,nd
            DO q=1,nd
              DO i=1,dim
                DO j=1,dim
                  STIFF( (p-1)*c+j,(q-1)*c+i ) = &
                     STIFF( (p-1)*c+j,(q-1)*c+i )  &
                     - s * FSSAtheta * dt * LoadVec(j) * Basis(q) * Basis(p) * Normal(i)
                !PRINT *, "K(",p,q,i,")=", s * FSSAtheta * Basis(q) * Basis(p) * Normal(i), STIFF( (p-1)*c+dim,(q-1)*c+i )
                END DO
              END DO
            END DO
          END DO
        CASE DEFAULT

        END SELECT

      END IF
    END DO


    IF(LocalNewton) THEN
      CALL GetLocalSolution( NodalSol )
      SOL=0._dp
      DO i = 1, c
        SOL(i::c) = NodalSol(i,1:nd)
      END DO

      IF(GotRelax) JAC = NewtonRelax * JAC

      STIFF=STIFF+JAC
      FORCE=FORCE + MATMUL(JAC,SOL)
    END IF

    CALL DefaultUpdateEquations( STIFF, FORCE )

  CONTAINS

!------------------------------------------------------------------------------
!> Height of the parent element over a boundary face: distance from the face
!> centroid to the centroid of the parent's nodes not on the face (FlowSolve's
!> VMS wall used this as the wall distance when none was given).
!------------------------------------------------------------------------------
    FUNCTION ParentHeight( Face ) RESULT( h )
      TYPE(Element_t), POINTER :: Face
      REAL(KIND=dp) :: h
      TYPE(Element_t), POINTER :: Parent
      TYPE(Mesh_t), POINTER :: Mesh
      REAL(KIND=dp) :: c(3), cf(3)
      INTEGER :: i, k, m

      h = 0._dp
      Mesh => CurrentModel % Solver % Mesh
      Parent => Face % BoundaryInfo % Left
      IF( .NOT. ASSOCIATED( Parent ) ) Parent => Face % BoundaryInfo % Right
      IF( .NOT. ASSOCIATED( Parent ) ) RETURN
      cf = 0._dp
      m = Face % TYPE % NumberOfNodes
      DO i = 1, m
        k = Face % NodeIndexes(i)
        cf = cf + [ Mesh % Nodes % x(k), Mesh % Nodes % y(k), Mesh % Nodes % z(k) ]
      END DO
      cf = cf / m
      c = 0._dp; m = 0
      DO i = 1, Parent % TYPE % NumberOfNodes
        k = Parent % NodeIndexes(i)
        IF( ANY( Face % NodeIndexes == k ) ) CYCLE
        c = c + [ Mesh % Nodes % x(k), Mesh % Nodes % y(k), Mesh % Nodes % z(k) ]
        m = m + 1
      END DO
      IF( m > 0 ) h = SQRT( SUM( (c/m - cf)**2 ) )
    END FUNCTION ParentHeight

  END SUBROUTINE LocalBoundaryMatrix


END MODULE IncompressibleLocalForms


!------------------------------------------------------------------------------
SUBROUTINE IncompressibleNSSolver_Init0(Model, Solver, dt, Transient)
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  LOGICAL :: Found, Serendipity

  ! Equal-order stabilisation asks for the opposite element to everything below:
  ! a plain "p:1" with no bubble at all, the velocity and the pressure carried on
  ! the same nodal basis and the pressure mode held by the Brezzi-Pitkaranta term
  ! in LocalBulkMatrix rather than by an inf-sup stable pair.
  !
  ! It has to be settled HERE and not in _Init. Def_Dofs is filled from the
  ! "Element" string while the sif is read, before the mesh is loaded, and _Init0
  ! is the only entry point that runs earlier (ModelDescription: the _Init0 sweep
  ! precedes PrepareMesh). Adding the bubble string and removing it later would be
  ! too late -- the bubble dofs are already counted into the mesh by then, which
  ! is visible as EnlargeCoordinates growing the node array by nb per element.
  !
  ! ListAddNewString throughout, so an explicit sif "Element" still wins over
  ! either branch. What that can produce -- stabilisation on top of a bubble -- is
  ! refused in the solver, where the element is known.
  !
  ! "n:1" and not "p:1". Both give one dof per node and no bubble, but "p:1"
  ! makes it a p-element, and then every basis evaluation goes through the
  ! hierarchic path and GaussPointsAdapt through the p-element rule -- paid on
  ! every element, every iteration, for a degree-one basis that the nodal path
  ! already describes exactly. Reaching "n:1" needs the PDefs guard on the
  ! GaussPointsAdapt call in the solver; without it this segfaults.
  !
  ! "Stabilize"/"Stabilization Method" (GetStabilizeFlag) is a synonym for
  ! "Pressure Stabilization" here: the same equal-order keyword pair legacy
  ! solvers like HeatSolve/FlowSolve already use, so a case migrating from one
  ! of those need not learn a second spelling. Neither keyword collides with
  ! anything else this solver reads.
  IF( GetLogical( GetSolverParams(), 'Pressure Stabilization', Found ) .OR. &
      GetStabilizeFlag( GetSolverParams() ) ) THEN
    CALL ListAddNewString(GetSolverParams(),'Element','n:1')
    RETURN
  END IF
  ! VMS is an equal-order method too (see VMSTerms in LocalBulkMatrix).
  IF( ListGetString( GetSolverParams(), 'Stabilization Method', Found ) == 'vms' ) THEN
    CALL ListAddNewString(GetSolverParams(),'Element','n:1')
    RETURN
  END IF

  Serendipity = GetLogical( GetSimulation(), 'Serendipity P Elements', Found)
  IF(.NOT.Found) Serendipity = .TRUE.

  IF(Serendipity) THEN
    ! The brick is b:7, not the complete set b:4: Q1 pressure has a
    ! checkerboard mode whose elementwise gradient (yz,xz,xy) is odd in two
    ! coordinates, and none of the four bubbles of b:4 is, so condensation can
    ! not see it and with velocity given on the whole boundary the pressure
    ! is singular (arbitrary +-amplitude around the right mean). b:7 is
    ! bubble*{1,x,y,z,xy,xz,yz}, which spans the gradient of any trilinear
    ! function (see H1Basis_SD_BrickBubbleIndices), and integrates with the
    ! same 4^3 rule as b:4. In 2D the quad b:3 already holds bubbles odd in
    ! one coordinate, which is all the 2D checkerboard (gradient (y,x)) needs.
    CALL ListAddNewString(GetSolverParams(),'Element', &
      'p:1 -tri b:1 -tetra b:1 -quad b:3 -brick b:7 -prism b:4 -pyramid b:4')
    ! The pyramid entry here CANNOT BE BUILT, and stays anyway. ElementInfoVec
    ! refuses a p-pyramid under the serendipity scheme outright -- "p-Pyramid not
    ! available for serendipity scheme, please use full polynomial scheme
    ! instead" -- so a MINI element is unavailable on any mesh holding a pyramid
    ! unless the sif also sets "Serendipity P Elements = False". A mixed mesh
    ! with a hex-to-tet transition layer meets this.
    !
    ! Removing the entry would not make a serendipity pyramid possible, since
    ! nothing can. It would only leave that pyramid with no bubble at all, which
    ! trades a Fatal naming the remedy for a bubbleless equal-order element with
    ! no stabilisation behind it -- a silent singularity instead of an error. So
    ! it stays, and 4 is on the pyramid's ladder (1, 4, 10) in any case:
    ! getBubbleDOFs has no serendipity branch for that family, so this entry is
    ! exactly what makes the full basis string below work.
    !
    ! "Pressure Stabilization" avoids the whole question: "n:1" is not a
    ! p-element, so the restriction does not reach it. See StokesUnitElements.
  ELSE
    ! The prism is b:9, not b:4 as the serendipity string above uses, because the
    ! two bases have different bubble ladders and 4 is not on this one. The full
    ! basis prism runs (p-1)^2*(p-2)/2 -- 0, 2, 9, 24 -- so asking for 4 sends
    ! getEffectiveBubbleP to p=4, which yields NINE bubble functions while nb
    ! stays 4. The basis routine then writes nine into space sized for four and
    ! corrupts the heap: "Serendipity P Elements = False" on a prism mesh
    ! segfaulted, and had done since this string was written. 9 is what p=4
    ! actually delivers, so it is the count that string was reaching for.
    !
    ! The other five entries were checked against their own ladders and are all
    ! on them: tri 1, tetra 1, quad 4 of (1,4,9), brick 8 of (1,8,27), pyramid 4
    ! of (1,4,10). (Any count now works for the brick; 8 holds all the
    ! Phi(2)/Phi(3) products, i.e. the b:7 set of the serendipity string.)
    CALL ListAddNewString(GetSolverParams(),'Element', &
      'p:1 -tri b:1 -tetra b:1 -quad b:4 -brick b:8 -prism b:9 -pyramid b:4')
  END IF
!------------------------------------------------------------------------------
END SUBROUTINE IncompressibleNSSolver_Init0
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
SUBROUTINE IncompressibleNSSolver_init(Model, Solver, dt, Transient)
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: Params
  LOGICAL :: Found, GotIt
  INTEGER :: dim
  CHARACTER(:), ALLOCATABLE :: str
  CHARACTER(*), PARAMETER :: Caller = 'IncompressibleNSSolver_init'
!------------------------------------------------------------------------------
  Params => GetSolverParams()

  IF( ListCheckPresentAnyBC( Model, 'Pressure 1' ) ) THEN
    CALL Fatal( Caller,'Use >Surface Traction 1< instead of >Pressure 1<')
  END IF
  IF( ListCheckPresentAnyBC( Model, 'Pressure 2' ) ) THEN
    CALL Fatal( Caller,'Use >Surface Traction 2< instead of >Pressure 2<')
  END IF
  IF( ListCheckPresentAnyBC( Model, 'Pressure 3' ) ) THEN
    CALL Fatal( Caller,'Use >Surface Traction 3< instead of >Pressure 3<')
  END IF

  dim = CoordinateSystemDimension()

  IF ( dim == 2 ) THEN
    CALL ListAddNewString(Params, 'Variable', &
        'Flow Solution[Velocity:2 Pressure:1]')
  ELSE
    CALL ListAddNewString(Params, 'Variable', &
        'Flow Solution[Velocity:3 Pressure:1]')
  END IF

  ! Study only velocity components in linear system
  CALL ListAddNewInteger(Params, 'Nonlinear System Norm DOFs', dim )

  ! This should be true to incompressible flows where pressure level is not uniquely determined
  CALL ListAddNewLogical(Params, 'Relative Pressure Relaxation', .TRUE. )

  ! Automate the choice for the variational formulation:
  CALL ListAddNewLogical(Params, 'GradP Discretization', .FALSE.)
  CALL ListAddNewLogical(Params, 'Div-Curl Discretization', .FALSE.)


  ! It makes sense to eliminate the bubbles to save memory and time
  CALL ListAddNewLogical(Params, 'Bubbles in Global System', .FALSE.)

  ! Backward compatibility with old FlowSolver
  str = GetString( Params, 'Flow Model', Found )
  IF( Found ) THEN
    SELECT CASE(str)
    CASE('no convection')
      CALL Warn(Caller,'Option "Flow Model = no convection" not used in this Solver!')
    CASE('stokes')
      CALL ListAddNewLogical( Params,'Stokes Flow',.TRUE.)
    CASE DEFAULT
    END SELECT
  END IF

  ! The integration rule for the MINI element, per family, measured as the
  ! smallest rule that leaves the answer BIT IDENTICAL to the element's own
  ! default. ElasticSolve does the same for its incompressible MINI, and the two
  ! agree exactly where they overlap -- 24 on the tetrahedron, 85 on the prism --
  ! which is a reassuring cross-check of both, the elements being the same even
  ! though the integrands are not.
  !
  ! They do NOT agree everywhere, and copying that solver's string verbatim would
  ! have been a bug. It also carries "-tri 7", measured bit-identical there; here
  ! seven points on a triangle makes the linear system DIVERGE. The smallest exact
  ! triangle rule for this integrand is 11 against a default of 12, so it stays at
  ! 12. The tensor families get nothing either, both already sitting on the
  ! smallest exact rule they have: the quadrilateral defaults to 16 and 9 is close
  ! but not exact, the hexahedron defaults to 64 and 27 likewise. That is the same
  ! conclusion ElasticSolve reaches for those two, by the same argument.
  !
  ! So only the two that pay:
  !
  !   tetrahedron  150 -> 24
  !   prism        125 -> 85
  !
  ! Gated on a bubble appearing in the element definition, which is what _Init0
  ! supplies unless "Pressure Stabilization" is on. The equal-order element wants
  ! none of this -- it integrates a linear basis over four points already, and
  ! forcing 24 there would be twenty-four times the work for nothing.
  !
  ! ListAddNew, so a sif stating its own rule still wins. GaussPointsAdapt reads
  ! the keyword itself, so nothing in the assembly changes.
  str = ListGetString( Params,'Element', Found )
  IF( Found ) THEN
    IF( INDEX( str, 'b:' ) > 0 ) THEN
      CALL ListAddNewString( Params,'Element Integration Points', &
          '-tetra 24 -prism 85' )

      ! The recovery of the transient bubble DOFs needs at least TWO solves
      ! within one timestep. LCondensate writes the current bubble history
      ! for the nodal iterate it was handed, which on the first iteration is
      ! still the solution of the PREVIOUS timestep, and the previous bubble
      ! history -- from which the BDF(1) time derivative of the next step is
      ! formed -- is that same current one. One iteration per step therefore
      ! feeds the next step a bubble belonging to the step before, and the
      ! error accumulates as a slow drift rather than showing up as a wrong
      ! answer anywhere.
      !
      ! Only where a bubble is actually condensed out: with bubbles left in
      ! the global system they are solved for like any other DOF, the
      ! equal-order stabilised element has none, and a steady iteration has
      ! no previous bubble history to be consistent with. The Stokes branch
      ! of LocalBulkMatrix condenses without recovering, so it needs nothing
      ! either.
      !
      ! Max Iterations as well: its default here is ONE, so a floor of two on
      ! its own would be a floor the loop bound cannot reach. Both ListAddNew,
      ! so a sif stating either still wins.
      IF( Transient .AND. .NOT. ListGetLogical(Params,'Stokes Flow',GotIt) .AND. &
          .NOT. ListGetLogical(Params,'Bubbles In Global System',GotIt) ) THEN
        CALL ListAddNewInteger(Params, 'Nonlinear System Min Iterations', 2)
        CALL ListAddNewInteger(Params, 'Nonlinear System Max Iterations', 2)
      END IF
    END IF
  END IF

  IF( GetLogical( Params,'Save Viscosity', Found ) ) THEN
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),'Viscosity')
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),'Shearrate')
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),'-nooutput Viscosity Weight')
  END IF

  IF( GetLogical( Params,'Save Slip', Found ) ) THEN
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),'Slip Coefficient')
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),'Slip Speed')
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),'-nooutput Slip Weight')
  END IF

  CALL ListAddNewLogical(Params,'schur: Variable Output',.FALSE.)


!------------------------------------------------------------------------------
END SUBROUTINE IncompressibleNSSolver_Init
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
SUBROUTINE IncompressibleNSSolver(Model, Solver, dt, Transient)
!------------------------------------------------------------------------------
  USE DefUtils
  USE IncompressibleLocalForms
  USE MainUtils


  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
! Local variables
!------------------------------------------------------------------------------
  TYPE(Element_t), POINTER :: Element
  TYPE(ValueList_t), POINTER :: Params
  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(GaussIntegrationPoints_t) :: IP

  INTEGER :: Element_id
  INTEGER :: i, n, nb, nd, dim, Active, maxiter, miniter, iter, nthr

  REAL(KIND=dp) :: Norm

  LOGICAL :: Found, StokesFlow, BlockPrec, Converged
  LOGICAL :: GradPVersion, DivCurlForm, SpecificLoad, InitBCHandles, InitHandles
  LOGICAL :: PStab
  REAL(KIND=dp) :: PStabCoeff
  INTEGER :: PStabHmode
  CHARACTER(LEN=MAX_NAME_LEN) :: PStabStr

  TYPE(Solver_t), POINTER, SAVE :: SchurSolver => Null()

  CHARACTER(*), PARAMETER :: Caller = 'IncompressibleNSSolver'

!------------------------------------------------------------------------------
! Local variables to be accessed by the contained subroutines:
!------------------------------------------------------------------------------
  LOGICAL :: LinearAssembly, Newton
!------------------------------------------------------------------------------

  CALL DefaultStart()

  dim = CoordinateSystemDimension()
  Mesh => GetMesh()

  ! Expand "Noslip Wall BC" into explicit zero Dirichlet velocity components,
  ! same mechanism FlowSolve.F90 uses ("IMPLEMENT NOSLIP WALL BC CODE"): this
  ! solver has no code of its own for the keyword, so without this a BC that
  ! only sets "Noslip Wall BC = True" is silently left unconstrained.
  BLOCK
    TYPE(ValueList_t), POINTER :: WallBC
    LOGICAL :: NoslipGot
    INTEGER :: bc_i, dof_j
    CHARACTER(LEN=MAX_NAME_LEN) :: VarName

    VarName = GetVarName(Solver % Variable)
    DO bc_i = 1, Model % NumberOfBCs
      WallBC => Model % BCs(bc_i) % Values
      IF ( GetLogical( WallBC, 'Noslip Wall BC', NoslipGot ) ) THEN
        IF ( VarName == 'flow solution' ) THEN
          CALL ListAddConstReal( WallBC, 'Velocity 1', 0.0_dp )
          CALL ListAddConstReal( WallBC, 'Velocity 2', 0.0_dp )
          IF ( dim == 3 ) CALL ListAddConstReal( WallBC, 'Velocity 3', 0.0_dp )
        ELSE
          DO dof_j = 1, dim
            CALL ListAddConstReal( WallBC, ComponentName( Solver % Variable % Name, dof_j ), 0.0_dp )
          END DO
        END IF
      END IF
    END DO
  END BLOCK

  ! Per-thread ValueHandle_t/cache storage for LocalBulkMatrix and
  ! EffectiveViscosityVec (see NSHandles_t, IncompressibleLocalForms module scope).
  ! Not called concurrently from more than one thread, so no locking needed here.
  IF (.NOT. ALLOCATED(NSHandles)) THEN
    nthr = 1
    !$ nthr = OMP_GET_MAX_THREADS()
    ALLOCATE(NSHandles(nthr))
  END IF

  !-----------------------------------------------------------------------------
  ! Allocate the velocity bubble history (current and previous timestep, on
  ! Solver % Variable % BubbleValues/BubblePrevValues, Types.F90) the first
  ! time only, and shift the previous solve's recovered bubble part into
  ! "previous" once per timestep -- DefaultBubbleHistoryUpdate itself guards
  ! on both; Mesh % MaxBDOFs > 0 additionally rules out even trying on a
  ! mesh with no p-bubble at all. Dofs=dim, since there is no pressure
  ! bubble, so only the velocity components are bubble-augmented.
  !-----------------------------------------------------------------------------
  ! Also steady: the Newton terms read the bubble part of the iterate from the
  ! same storage (see NewtonTrialVec in LocalBulkMatrix).
  IF (Mesh % MaxBDOFs > 0) CALL DefaultBubbleHistoryUpdate( Dofs=dim )

  Params => GetSolverParams()

  ! The integration rule probe. Reporting only -- see IntegRuleProbeReport for
  ! why it may not simply adopt what it finds.
  CALL IntegRuleProbeStart( NSProbe, Params )

  !-----------------------------------------------------------------------------
  ! Output the number of integration points as information.
  ! This in not fully informative if several element types are present.
  !-----------------------------------------------------------------------------
  Element => Mesh % Elements( Solver % ActiveElements(1) )
  ! PReferenceElement only where there is a p-element to take the reference from.
  ! Asking for it unconditionally reads Element % PDefs, which a plain nodal
  ! element does not have, and segfaults in GaussPoints. It never showed because
  ! _Init0 always handed this solver a "p:1 ..." definition; an explicit
  ! "Element = n:1" in a sif is enough to reach it.
  IP = GaussPointsAdapt( Element, PReferenceElement = isActivePElement(Element) )
  CALL Info('IncompressibleNSSolver', &
      'Number of 1st integration points: '//I2S(IP % n), Level=5)

  !-----------------------------------------------------------------------------
  ! Set the flags/parameters which define how the system is assembled:
  !-----------------------------------------------------------------------------
  LinearAssembly = GetLogical(Params, 'Linear Equation', Found )
  StokesFlow = GetLogical(Params, 'Stokes Flow', Found )
  GradPVersion = GetLogical(Params, 'GradP Discretization', Found)
  ! "Mass Flux" prescribes u.n, which is a natural condition only when the
  ! continuity equation is integrated by parts; in the default form the same
  ! load would be a mass source on the boundary, not a flux.
  IF( ListCheckPresentAnyBC( Model, 'Mass Flux' ) .AND. .NOT. GradPVersion ) &
      CALL Fatal(Caller, '"Mass Flux" needs "GradP Discretization = True"')
  DivCurlForm = GetLogical(Params, 'Div-Curl Discretization', Found)
  SpecificLoad = GetLogical(Params,'Specific Load',Found)

  ! This solver assembles the Cartesian equations, and now also the plain
  ! "Axi Symmetric" case (no swirl velocity component): LocalBulkMatrix scales
  ! the integration measure by r and adds the extra "hoop stress" terms that
  ! come with it (e_theta_theta = u_r/r contributing to the viscous stress and
  ! to the velocity/pressure coupling), which together are exactly equivalent
  ! to the full metric/Christoffel-symbol treatment when there is no swirl and
  ! no theta-dependence -- see the comments there.
  !
  ! "Cylindric Symmetric" (a genuine swirl velocity component, still 2D mesh)
  ! and general "Cylindric" (full 3D, theta-dependent) are NOT attempted: both
  ! need the full metric/Christoffel-symbol machinery FlowSolve's
  ! NavierStokesCylindricalCompose has and this solver does not. Nothing about
  ! the sif makes that visible -- the run simply produces a number -- so it is
  ! refused here rather than discovered later.
  IF( CurrentCoordinateSystem() /= Cartesian .AND. &
      CurrentCoordinateSystem() /= AxisSymmetric ) CALL Fatal(Caller, &
      'This solver assembles the Cartesian and Axi Symmetric equations only. '// &
      'Cylindric/Cylindric Symmetric coordinates need a genuine swirl velocity '// &
      'component and the full metric terms, which are not here: use FlowSolve, '// &
      'which dispatches to NavierStokesCylindrical for them')

  ! Rotating frame: Omega per body, see NSAngVel in IncompressibleLocalForms.
  BLOCK
    TYPE(ValueList_t), POINTER :: BF
    REAL(KIND=dp), POINTER :: OmegaWrk(:,:)
    INTEGER :: ib, bf_id

    IF( ALLOCATED( NSAngVel ) ) DEALLOCATE( NSAngVel )
    ALLOCATE( NSAngVel(3, Model % NumberOfBodies) )
    NSAngVel = 0._dp
    NSRotating = .FALSE.
    DO ib = 1, Model % NumberOfBodies
      bf_id = ListGetInteger( Model % Bodies(ib) % Values, 'Body Force', Found )
      IF( .NOT. Found ) CYCLE
      BF => Model % BodyForces(bf_id) % Values
      OmegaWrk => ListGetConstRealArray( BF, 'Angular Velocity', Found )
      IF( .NOT. Found ) CYCLE
      IF( SIZE(OmegaWrk,1) /= 3 ) CALL Fatal(Caller, &
          'Body Force "Angular Velocity" must be given as a 3-vector, "Angular Velocity(3)"')
      NSAngVel(1:3,ib) = OmegaWrk(1:3,1)
      IF( ALL( NSAngVel(1:3,ib) == 0._dp ) ) CYCLE
      NSRotating = .TRUE.
      IF( CurrentCoordinateSystem() /= Cartesian ) CALL Fatal(Caller, &
          'Body Force "Angular Velocity" (rotating frame) is implemented for Cartesian coordinates only')
      ! In 2D only rotation about the z-axis keeps the flow in the plane.
      IF( dim == 2 .AND. ANY( NSAngVel(1:2,ib) /= 0._dp ) ) CALL Fatal(Caller, &
          'In 2D "Angular Velocity" must be about the z-axis: its x/y components '// &
          'would give out-of-plane Coriolis forces')
    END DO
  END BLOCK

  ! Porous media: mode and constant array per body, see NSPorousMode.
  BLOCK
    TYPE(ValueList_t), POINTER :: Mat
    TYPE(ValuelistEntry_t), POINTER :: ptr
    INTEGER :: ib, mat_id, nr

    IF( ALLOCATED( NSPorousMode ) ) DEALLOCATE( NSPorousMode, NSPorousR )
    ALLOCATE( NSPorousMode(Model % NumberOfBodies), NSPorousR(3, Model % NumberOfBodies) )
    NSPorousMode = 0
    NSPorousR = 0._dp
    NSPorous = .FALSE.
    DO ib = 1, Model % NumberOfBodies
      mat_id = ListGetInteger( Model % Bodies(ib) % Values, 'Material', Found )
      IF( .NOT. Found ) CYCLE
      Mat => Model % Materials(mat_id) % Values
      IF( .NOT. ListGetLogical( Mat, 'Porous Media', Found ) ) CYCLE
      NSPorous = .TRUE.
      ptr => ListFind( Mat, 'Porous Resistivity', Found )
      nr = 1
      IF( Found ) THEN
        ! Nested: FValues is not associated for every keyword type, and
        ! Fortran does not short-circuit .AND.
        IF( ASSOCIATED( ptr % FValues ) ) nr = SIZE( ptr % FValues, 1 )
      END IF
      IF( .NOT. Found ) THEN
        NSPorousMode(ib) = 2
      ELSE IF( nr > 1 ) THEN
        ! Array form: constant only, the varying case has the component form.
        IF( ptr % TYPE /= LIST_TYPE_CONSTANT_TENSOR ) CALL Fatal(Caller, &
            'An array "Porous Resistivity(n)" must be constant: give a varying '// &
            'resistivity as "Porous Resistivity 1..3" (or a scalar "Porous Resistivity")')
        NSPorousMode(ib) = 1
        NSPorousR(1:MIN(3,SIZE(ptr % FValues,1)),ib) = &
            ptr % FValues(1:MIN(3,SIZE(ptr % FValues,1)),1,1)
      ELSE IF( ptr % TYPE == LIST_TYPE_CONSTANT_TENSOR .AND. nr == 1 ) THEN
        ! "Porous Resistivity(1) = r": the same r for every component.
        NSPorousMode(ib) = 1
        NSPorousR(1:3,ib) = ptr % FValues(1,1,1)
      ELSE
        NSPorousMode(ib) = 3
      END IF
    END DO
  END BLOCK

  IF( CurrentCoordinateSystem() == AxisSymmetric ) THEN
    IF( GradPVersion ) CALL Fatal(Caller, &
        '"Axi Symmetric" is not implemented together with "GradP Discretization": '// &
        'the extra hoop term is only derived for the default (divergence) pressure form')
    IF( DivCurlForm ) CALL Fatal(Caller, &
        '"Axi Symmetric" is not implemented together with "Div-Curl Discretization": '// &
        'the extra hoop term is only derived for the default (Grad-U) viscous form')
  END IF

  !-----------------------------------------------------------------------------
  ! Equal-order velocity/pressure held by a stabilised pressure block instead of
  ! an inf-sup stable pair. Opt-in per solver and never selected by default: it
  ! is a different discretisation, not an optimisation, and the element it needs
  ! was already chosen back in _Init0 on the strength of this same keyword.
  !-----------------------------------------------------------------------------
  ! "Stabilize"/"Stabilization Method" is an accepted synonym -- see the
  ! matching comment in IncompressibleNSSolver_Init0.
  PStab = GetLogical(Params, 'Pressure Stabilization', Found) .OR. GetStabilizeFlag(Params)
  ! "Stabilization Method = VMS": residual-based VMS, see VMSTerms.
  NSVMS = ( ListGetString(Params, 'Stabilization Method', Found) == 'vms' )
  IF( NSVMS ) THEN
    IF( PStab ) CALL Fatal(Caller, &
        '"Stabilization Method = VMS" and "Pressure Stabilization" are alternatives, not a combination')
    IF( Mesh % NumberOfBulkElements > 0 ) THEN
      IF( Mesh % Elements(1) % StabilizationMK <= 0.0_dp ) CALL Fatal(Caller, &
          '"Stabilization Method = VMS" needs the element stabilization parameters '// &
          '(MeshStabParams), which this mesh has not got')
    END IF
    CALL Info(Caller, 'Using residual-based VMS stabilization', Level=5)
  END IF
  PStabCoeff = GetConstReal(Params, 'Pressure Stabilization Coefficient', Found)
  IF (.NOT. Found) PStabCoeff = 1.0_dp

  ! Which element size enters tau ~ h^2/mu. The default reproduces the constants
  ! as they were measured; the other two exist because hK is not one quantity
  ! across families, so a case spanning several of them -- or one whose elements
  ! are far from cubic -- may want a measure it can reason about.
  PStabHmode = 0
  PStabStr = ListGetString(Params, 'Pressure Stabilization Element Size', Found)
  IF (Found) THEN
    SELECT CASE( PStabStr )
    CASE( 'shortest edge' )
      PStabHmode = 0
    CASE( 'longest edge' )
      PStabHmode = 1
    CASE( 'volume' )
      PStabHmode = 2
    CASE DEFAULT
      CALL Fatal(Caller, 'Unknown "Pressure Stabilization Element Size": '// &
          TRIM(PStabStr)//'. Use "shortest edge", "longest edge" or "volume"')
    END SELECT
    IF (PStab) CALL Info(Caller, 'Stabilization element size: '//TRIM(PStabStr), Level=5)
  END IF

  IF (PStab) THEN
    CALL Info(Caller, 'Using pressure stabilisation instead of bubbles', Level=5)
    ! Both together would stabilise an already stable pair, which is not a
    ! sharper answer but a softer one -- the bubble supplies the inf-sup
    ! condition and the tau then only adds a consistent but unnecessary
    ! perturbation. It can only arise from a sif overriding the _Init0 element.
    IF ( GetElementNOFBDOFs( Mesh % Elements( Solver % ActiveElements(1) ) ) > 0 ) &
        CALL Fatal(Caller, '"Pressure Stabilization" is the equal-order alternative '// &
        'to the bubble: remove the "b:" from "Element", or the keyword')
    ! Stage-limited on purpose. The residual assembled in LocalBulkMatrix carries
    ! the pressure gradient and the load, not the convective or transient terms,
    ! so it is a consistent scheme for Stokes and an inconsistent one for
    ! Navier-Stokes -- and it stabilises the pressure only, never the advection.
    ! All three regimes this solver has are now covered, and it is worth naming
    ! them because one flag separates them. A single IF(.NOT. StokesFlow) guard in
    ! LocalBulkMatrix covers the mass matrix and the convection block together:
    !
    !   Stokes Flow, steady or transient   no convection, no du/dt
    !   not Stokes, steady                 convection, no du/dt
    !   not Stokes, transient              convection and du/dt
    !
    ! The stabilised residual holds rho*(u.grad)u + grad p - f in every case, and
    ! rho*du/dt as well in the third, that last part entering through MASS so the
    ! solver's own time integration forms the derivative. Convection was never the
    ! difficulty -- SUPG and PSPG carry it -- and the time derivative is no longer
    ! one either, so nothing here is refused on these grounds any more.
  END IF

  Maxiter = GetInteger(Params, 'Nonlinear system max iterations', Found)
  IF (.NOT.Found) Maxiter = 1

  ! "Nonlinear System Min Iterations" is honoured HERE, unconditionally, and not
  ! left to the generic convergence test. ComputeChange does read the keyword,
  ! but its guard sits inside IF( NonlinConverged > 1 ) -- that is, it only ever
  ! enforces a floor on the paths that mean DIVERGED or "exit condition", never
  ! on NonlinConverged == 1, which is the ordinary converged-to-tolerance exit.
  ! So the one case a floor is asked for is the one case it was never applied.
  ! With a small timestep the very first iterate is already within tolerance of
  ! the previous step, so the loop left after a single solve however the keyword
  ! was set. ElasticSolve and StressSolve carry the same local guard, for the
  ! same reason.
  !
  ! What the floor buys is the transient bubble part: see the _Init routine, which
  ! is where the default of two comes from and where the reason is written down.
  Miniter = GetInteger(Params, 'Nonlinear system min iterations', Found)
  IF (.NOT.Found) Miniter = 1
  IF( Miniter > Maxiter ) THEN
    CALL Warn(Caller,'"Nonlinear System Min Iterations" exceeds max, using: '//I2S(Maxiter))
    Miniter = Maxiter
  END IF
  !-----------------------------------------------------------------------------

  IF (DivCurlForm) CALL Info(Caller, 'The div-curl form is used for the viscous terms')
  IF (GradPVersion) CALL Info(Caller, 'The pressure gradient is not integrated by parts')

  BlockPrec = GetLogical(Params,'Block Preconditioner',Found )
  IF(BlockPrec) THEN
    ! Do not create the Schur complement approximation if some other means are used.
    IF( ListGetLogical( Params,'Create Schur Matrix Approximation',Found ) ) THEN
      CALL Info(Caller,'Schur complement not created, matrix approximation used instead!')
      BlockPrec = .FALSE.
    END IF
    IF( ListCheckPrefix( Params,'Schur Operator' ) ) THEN
      CALL Info(Caller,'Schur complement not created, matrix operations used instead!')
      BlockPrec = .FALSE.
    END IF
  END IF
  IF(BlockPrec ) THEN
    CALL Info(Caller,'Creating pressure block for block preconditioner')

    ! Create solver related to variable "schur" when using block preconditioning
    ! These keywords ensure that the matrix is truly used in the library version of the
    ! block solver.
    CALL ListAddNewString( Params,'Block Matrix Schur Variable','schur')

    ! Create solver that only acts as a container for the schur complement
    ! matrix used in the block preconditioning solver of the library.
    IF( .NOT. ASSOCIATED( SchurSolver ) ) THEN
      SchurSolver => CreateChildSolver( Solver,'schur', 1,'schur:')
    END IF
  END IF



  DO iter=1,maxiter

    CALL Info(Caller,'--------------------------------------------------------', Level=4)
    WRITE( Message,'(A,I4)') 'Nonlinear iteration:', Iter
    CALL Info(Caller, Message, Level=4)
    CALL Info(Caller,'--------------------------------------------------------', Level=4)

100 CONTINUE

    Active = GetNOFActive()
    CALL DefaultInitialize()
    IF (ASSOCIATED(SchurSolver)) THEN
      CALL DefaultInitialize(USolver=SchurSolver)
    END IF

    Newton = GetNewtonActive( Solver )

    ! Zeroing happens in this serial pass and nowhere else; see ViscVarsZeroed.
    ViscVarsZeroed = .FALSE.
    InitHandles = .TRUE.
    DO Element_id=1,1
      Element => GetActiveElement(Element_id)
      n  = GetElementNOFNodes(Element)
      !
      ! When the number of bubbles is obtained with the Update=.TRUE. flag,
      ! we need to call GetElementNOFBDOFs before calling GetElementNOFDOFs.
      !
      nb = GetElementNOFBDOFs(Element)
      nd = GetElementNOFDOFs(Element)

      ! Get element local matrix and rhs vector:
      !-----------------------------------------
      CALL LocalBulkMatrix(Element, n, nd, nd+nb, dim,  DivCurlForm, GradPVersion, &
          SpecificLoad, StokesFlow, dt, LinearAssembly, nb, Newton, Transient, InitHandles, &
          SchurSolver, PStab, PStabCoeff, PStabHmode )
    END DO

    ViscVarsZeroed = .TRUE.

    ! EACH THREAD RESOLVES ITS OWN HANDLES. This used to broadcast the serially
    ! resolved NSHandles(1) into every other slot, and that is a shallow copy of a
    ! derived type whose components are POINTERS -- ValuesVec, Values, ParValues,
    ! ParUsed, RTensor, and the Element/Nodes/Indexes "same element as last time"
    ! caches. After the copy every thread's handle addressed ONE set of buffers.
    !
    ! ListGetElementRealVec grows its buffer by DEALLOCATE/ALLOCATE when an
    ! element wants more integration points than the last, so on a mesh whose
    ! elements differ in point count one thread frees the array the others are
    ! still reading, and the run aborts in malloc. On a single family mesh the
    ! grow branch fires once and the aliased writes all carry the same values, so
    ! it stayed invisible: of 300 test meshes here, 283 are single family.
    !
    ! HeatSolveVec has had the right shape all along -- a per thread slot plus a
    ! PRIVATE InitHandles set inside the parallel region -- and this now matches
    ! it. The cost is one keyword resolution per thread instead of one per solve,
    ! which is nothing beside an assembly.
    InitHandles = .TRUE.

    !$OMP PARALLEL SHARED(Active, dim, SpecificLoad, StokesFlow, &
    !$OMP                 DivCurlForm, GradPVersion, &
    !$OMP                 dt, LinearAssembly, Newton, Transient, SchurSolver, &
    !$OMP                 PStab, PStabCoeff, PStabHmode ) &
    !$OMP PRIVATE(Element, Element_id, n, nd, nb) FIRSTPRIVATE(InitHandles) DEFAULT(None)
    !$OMP DO
    DO Element_id=2,Active
      Element => GetActiveElement(Element_id)
      n  = GetElementNOFNodes(Element)
      nb = GetElementNOFBDOFs(Element, Update=.TRUE.)
      nd = GetElementNOFDOFs(Element)

      ! Get element local matrix and rhs vector:
      !-----------------------------------------
      CALL LocalBulkMatrix(Element, n, nd, nd+nb, dim,  DivCurlForm, GradPVersion, &
          SpecificLoad, StokesFlow, dt, LinearAssembly, nb, Newton, Transient, InitHandles,&
          SchurSolver, PStab, PStabCoeff, PStabHmode )
    END DO
    !$OMP END DO
    !$OMP END PARALLEL

    ! The probe, in a serial sweep of its own once the threaded assembly has
    ! finished. Late and serial deliberately: it re-enters LocalBulkMatrix, so
    ! from inside the parallel loop the probe's bookkeeping would need locking
    ! and the sample would be whatever elements a thread happened to be handed.
    !
    ! First nonlinear iteration only. The effective viscosity at iteration 30 is
    ! a different material, and the answer wanted is a rule to state in a sif,
    ! which has to hold for the whole run.
    IF( NSProbe % Active .AND. iter == 1 ) THEN
      DO Element_id=1,Active
        Element => GetActiveElement(Element_id)
        n  = GetElementNOFNodes(Element)
        ! Update=.TRUE. and in this order, exactly as the assembly loop above
        ! does it: GetElementNOFDOFs reads the bubble count back off the mesh
        ! element, and only the updating call puts it there. Ask for the counts
        ! any other way and the probe assembles a system of a different SHAPE
        ! from the real one -- the bubble block then lands on rows that were
        ! never filled, and every candidate rule is rejected as singular.
        nb = GetElementNOFBDOFs(Element, Update=.TRUE.)
        nd = GetElementNOFDOFs(Element)
        CALL ProbeThisElement()
      END DO
    END IF

    CALL DefaultFinishBulkAssembly()

    Active = GetNOFBoundaryElements()
    InitBCHandles = .TRUE.

    DO Element_id=1,Active
      Element => GetBoundaryElement(Element_id)
      IF (ActiveBoundaryElement()) THEN
        n  = GetElementNOFNodes()
        nd = GetElementNOFDOFs()

        ! Skip 101 elements in 2D, and additionally 202's in 3D.
        IF ( GetElementFamily() < dim ) CYCLE

        ! Get element local matrix and rhs vector:
        !-----------------------------------------
        CALL LocalBoundaryMatrix(Element, n, nd, dim, dt, SpecificLoad, InitBCHandles, Newton)
        InitBCHandles = .FALSE.
      END IF
    END DO

    CALL DefaultFinishBoundaryAssembly()

    ! This is a matrix level routine for setting friction such that tangential
    ! traction is the normal traction multiplied by a coefficient.
    CALL SetImplicitFriction(Model, Solver,'Implicit Friction Coefficient')

    CALL DefaultFinishAssembly()
    CALL DefaultDirichletBCs()
    IF(ASSOCIATED(SchurSolver)) CALL DefaultDirichletBCs(USolver=SchurSolver)

    ! Check stepsize for nonlinear iteration
    !------------------------------------------------------------------------------
    IF( DefaultLinesearch( Converged ) ) GOTO 100
    IF( Converged .AND. iter >= Miniter ) EXIT

    Norm = DefaultSolve()

    IF ( Solver % Variable % NonlinConverged == 1 .AND. iter >= Miniter ) EXIT
  END DO

  BLOCK
    TYPE(Variable_t), POINTER, SAVE :: pVar, wVar
    REAL(KIND=dp) :: minw
    minw = 1.0d-20
    DO i=1,4
      SELECT CASE(i)
      CASE( 1 )
        wVar => VariableGet( CurrentModel % Mesh % Variables,'Slip Weight',ThisOnly=.TRUE.)
        pVar => VariableGet( CurrentModel % Mesh % Variables,'Slip Coefficient',ThisOnly=.TRUE.)
      CASE( 2 )
        pVar => VariableGet( CurrentModel % Mesh % Variables,'Slip Speed',ThisOnly=.TRUE.)
      CASE( 3 )
        wVar => VariableGet( CurrentModel % Mesh % Variables,'Viscosity Weight',ThisOnly=.TRUE.)
        pVar => VariableGet( CurrentModel % Mesh % Variables,'Viscosity',ThisOnly=.TRUE.)
      CASE( 4 )
        pVar => VariableGet( CurrentModel % Mesh % Variables,'Strainrate',ThisOnly=.TRUE.)
      END SELECT
      IF(ASSOCIATED(wVar) .AND. ASSOCIATED(pVar) ) THEN
        CALL Info('IncompressibleNSSolver','Normalizing field number: '//I2S(i),Level=15)
        WHERE(wVar % Values > minw )
          pVar % Values = pVar % Values / wVar % Values
        END WHERE
      END IF
    END DO
  END BLOCK

  CALL IntegRuleProbeReport( NSProbe, Caller )

  CALL DefaultFinish()

  CALL Info( Caller,'All done',Level=10)

CONTAINS

!------------------------------------------------------------------------------
!> Re-assemble THIS element at each rule the probe asks for. The ladder, the
!> comparison and the report are IntegRuleProbe_t's; what belongs here is the
!> assembly.
!>
!> A NON-NEWTONIAN viscosity is probed as it stands, and the answer is then a
!> LOWER bound: the effective viscosity varies within the element, so the
!> integrand is not the polynomial the quadrature is exact for and the ladder is
!> asymptotic rather than convergent. The report says which families never
!> settled and by how much, which is the honest form of that answer.
!------------------------------------------------------------------------------
  SUBROUTINE ProbeThisElement()
    ! Never .TRUE.: the handles were resolved by the assembly this probe runs
    ! after, and re-resolving them here would be resolution inside a sweep whose
    ! whole purpose is to leave the assembly's state alone. A variable and not a
    ! literal because LocalBulkMatrix clears it on the way out.
    LOGICAL :: ProbeInitHandles
!------------------------------------------------------------------------------
    ! What this element is assembled at today, so the report reads as a
    ! comparison. GaussPointsAdapt and not the probe's own rule: this is the
    ! keyword path the real assembly takes.
    IP = GaussPointsAdapt( Element )
    IF( .NOT. IntegRuleProbeBegin( NSProbe, Element, IP % n ) ) RETURN

    DO WHILE( IntegRuleProbeNext( NSProbe, Element ) )
      ProbeInitHandles = .FALSE.
      ! The stabilisation arguments are passed exactly as the assembly loop
      ! passes them: the rule being sought has to be the rule for the integrand
      ! the solver actually integrates, stabilisation included.
      CALL LocalBulkMatrix(Element, n, nd, nd+nb, dim, DivCurlForm, GradPVersion, &
          SpecificLoad, StokesFlow, dt, LinearAssembly, nb, Newton, Transient, &
          ProbeInitHandles, SchurSolver, PStab, PStabCoeff, PStabHmode )
    END DO

    CALL IntegRuleProbeEnd( NSProbe )
!------------------------------------------------------------------------------
  END SUBROUTINE ProbeThisElement
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
END SUBROUTINE IncompressibleNSSolver
!------------------------------------------------------------------------------

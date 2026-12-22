!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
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
! *  along with this program; if not, write to the Free Software
! *  Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
! *
! *****************************************************************************/
!/******************************************************************************
! *
! *  Coupled superconducting electrothermal thin-film model.
! *
! *  Solves
! *    div(sigma(T) grad V) = 0
! *    rho c_p dT/dt - div(k grad T) = sigma(T) |grad V|^2 + Q
! *        - h_v (T - T_bath) - beta (T^4 - T_bath^4)
! *  with a smooth normal fraction
! *    f_n(T) = 1/2 (1 + tanh((T - T_c) / w)).
! *  Conductivity is interpolated as
! *    sigma(T) = sigma_n f_n + sigma_s (1 - f_n)              (Conductivity)
! *  or as linear resistivity, harmonic conductivity,
! *    sigma(T) = [(1 - f_n) / sigma_s + f_n / sigma_n]^(-1)  (Resistivity).
! *  The Resistivity law places the 50-percent Joule midpoint at T_c for
! *  high conductivity contrast; the Conductivity default is retained for
! *  existing input files.
! *
! *  The system is solved as a strongly coupled two-field problem
! *  (Temperature, Potential) with a Newton tangent including the Joule
! *  coupling; the outer Elmer nonlinear iteration controls convergence.
! *
! *  The diffuse normal-fraction transition regularizes the moving-front
! *  hotspot model of superconducting nanowires, for example Kerman et al.,
! *  Phys. Rev. B 79, 100509 (2009), arXiv:0812.0290. The sharp-interface
! *  steady hotspot theory is in Skocpol et al., J. Low Temp. Phys. 16, 145
! *  (1974), and thermal bistability and propagation criteria are reviewed by
! *  Gurevich and Mints, Rev. Mod. Phys. 59, 941 (1987). The model has no
! *  current-dependent critical temperature, two-temperature electron-phonon
! *  split, or kinetic-inductance circuit coupling.
! *
! *  Material properties are evaluated at the current nodal solution, but
! *  only the transition conductivity derivative is included in the Newton
! *  tangent. Constant scalar material properties give the full Newton
! *  convergence of this version. Substrate Thermal Conductance is volumetric
! *  (the areal film-substrate conductance divided by film thickness) and
! *  Substrate Radiation Coefficient is its quartic phonon-radiation analogue.
! *
! *****************************************************************************/

!------------------------------------------------------------------------------
SUBROUTINE SuperconductingThermoElectricSolver_Init( Model, Solver, dt, TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: Params
!------------------------------------------------------------------------------
  Params => GetSolverParams()
  CALL ListAddNewInteger( Params, 'Time derivative order', 1 )
  CALL ListAddNewString( Params, 'Nonlinear System Convergence Measure', 'solution' )
!------------------------------------------------------------------------------
END SUBROUTINE SuperconductingThermoElectricSolver_Init
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
SUBROUTINE SuperconductingThermoElectricSolver( Model, Solver, dt, TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils
  USE ThermoElectricUtils
  USE, INTRINSIC :: ieee_arithmetic, ONLY : ieee_is_nan
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
  TYPE(Element_t), POINTER :: Element
  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(ValueList_t), POINTER :: Params
  LOGICAL :: Found, Converged, Diverged, NonCartesian, VecAsm, InitHandles, &
      HasTransition, HasSubstrate, HasRadiation, HasHeatSource, HasVolumetricSource, &
      HasBoundaryLoad, HasThermalCond, HasHeatCond, HasNormalCond, HasElectricCond, &
      NodalOnly, UseResistivity
  INTEGER :: iter, NonlinIter, n, nd, t, active, col, nColours, nthr, allocstat, tid
  INTEGER :: TimeOrder
  REAL(KIND=dp) :: Norm, NonlinTol, RelativeChange
  CHARACTER(LEN=64) :: Interp, InterpIn
  CHARACTER(*), PARAMETER :: Caller = 'SuperconductingThermoElectricSolver'

  TYPE :: ElectrothermalWork_t
    REAL(KIND=dp), ALLOCATABLE :: Basis(:,:), dBasisdx(:,:,:), DetJVec(:), Sol(:,:)
    REAL(KIND=dp), ALLOCATABLE :: B(:), dB(:,:), gB(:)
    REAL(KIND=dp), ALLOCATABLE :: MASS(:,:), STIFF(:,:), FORCE(:), Zero(:)
    INTEGER, ALLOCATABLE :: DofIndexes(:)
    INTEGER :: ngp = 0, nd = 0
    TYPE(ElementType_t), POINTER :: IPType => NULL()
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp), POINTER :: IPu(:) => NULL(), IPv(:) => NULL(), &
        IPw(:) => NULL(), IPs(:) => NULL()
  END TYPE ElectrothermalWork_t
  TYPE(ElectrothermalWork_t), ALLOCATABLE, TARGET, SAVE :: Work(:)
  TYPE(ThermoElectricBoundaryWork_t), ALLOCATABLE, SAVE :: BWork(:)

  TYPE(ValueHandle_t), ALLOCATABLE, SAVE :: &
      TK_h(:), TK_ALT_h(:), CP_h(:), RHO_h(:), SIG_N_h(:), SIG_ALT_h(:), &
      SIG_S_h(:), TC_h(:), W_h(:), HV_h(:), TB_h(:), HS_h(:), VOLHS_h(:), RAD_h(:)
!------------------------------------------------------------------------------

  Mesh => Solver % Mesh
  Params => GetSolverParams()
  NonCartesian = ( CurrentCoordinateSystem() /= Cartesian )
  NodalOnly = .FALSE.
  IF (ALLOCATED(Solver % Def_Dofs)) THEN
    NodalOnly = ALL(Solver % Def_Dofs(:,:,1) == 1) .AND. &
        .NOT. ANY(Solver % Def_Dofs(:,:,2:) >= 0)
  END IF
  HasTransition = ListCheckPresentAnyMaterial(Model, 'Critical Temperature') .OR. &
      ListCheckPresentAnyMaterial(Model, 'Superconducting Electric Conductivity') .OR. &
      ListCheckPresentAnyMaterial(Model, 'Transition Width')
  HasRadiation = ListCheckPresentAnyMaterial(Model, 'Substrate Radiation Coefficient')
  HasSubstrate = ListCheckPresentAnyMaterial(Model, 'Substrate Thermal Conductance') .OR. &
      ListCheckPresentAnyMaterial(Model, 'Bath Temperature') .OR. HasRadiation
  IF (ListCheckPresentAnyMaterial(Model, 'Bath Temperature') .AND. &
      .NOT. ListCheckPresentAnyMaterial(Model, 'Substrate Thermal Conductance') .AND. &
      .NOT. HasRadiation) CALL Warn(Caller, &
          'Bath Temperature given without Substrate Thermal Conductance')
  HasHeatSource = ListCheckPresentAnyBodyForce(Model, 'Heat Source')
  HasVolumetricSource = ListCheckPresentAnyBodyForce(Model, 'Volumetric Heat Source')
  HasThermalCond = ListCheckPresentAnyMaterial(Model, 'Thermal Conductivity')
  HasHeatCond = ListCheckPresentAnyMaterial(Model, 'Heat Conductivity')
  HasNormalCond = ListCheckPresentAnyMaterial(Model, 'Normal Electric Conductivity')
  HasElectricCond = ListCheckPresentAnyMaterial(Model, 'Electric Conductivity')
  HasBoundaryLoad = HasThermoElectricBoundaryLoad( Model )
  UseResistivity = .FALSE.
  InterpIn = ListGetString( Params, 'Conductivity Interpolation', Found )
  IF (Found) THEN
    n = StringToLowerCase( Interp, InterpIn )
    SELECT CASE (TRIM(Interp))
    CASE ('conductivity', 'linear conductivity')
      UseResistivity = .FALSE.
    CASE ('resistivity', 'harmonic', 'linear resistivity')
      UseResistivity = .TRUE.
    CASE DEFAULT
      CALL Fatal(Caller, 'Unknown Conductivity Interpolation: '//TRIM(InterpIn))
    END SELECT
  END IF
  IF ( Solver % Variable % DOFs /= 2 ) CALL Fatal(Caller, &
      'Variable must have two degrees of freedom: Temperature and Potential')
  IF ( Solver % DG ) CALL Fatal(Caller, &
      'Discontinuous Galerkin elements are not supported')
  IF ( Mesh % MaxBDOFs > 0 ) CALL Fatal(Caller, &
      'Bubble elements are not supported; use nodal Lagrange elements')

  nthr = 1
  !$ nthr = omp_get_max_threads()
  IF (ALLOCATED(TK_h)) THEN
    IF (SIZE(TK_h) /= nthr) THEN
      CALL ResetHandleArrays()
      DEALLOCATE(TK_h, TK_ALT_h, CP_h, RHO_h, SIG_N_h, SIG_ALT_h, SIG_S_h, &
          TC_h, W_h, HV_h, TB_h, HS_h, VOLHS_h, RAD_h, Work, BWork)
    END IF
  END IF
  IF (.NOT. ALLOCATED(TK_h)) THEN
    ALLOCATE(TK_h(nthr), TK_ALT_h(nthr), CP_h(nthr), RHO_h(nthr), &
        SIG_N_h(nthr), SIG_ALT_h(nthr), SIG_S_h(nthr), TC_h(nthr), W_h(nthr), &
        HV_h(nthr), TB_h(nthr), HS_h(nthr), VOLHS_h(nthr), RAD_h(nthr), &
        Work(nthr), BWork(nthr), STAT=allocstat)
    IF (allocstat /= 0) CALL Fatal(Caller, 'Handler allocation failed')
  END IF
  IF (Solver % MeshChanged) CALL ResetHandleArrays()

  TimeOrder = ListGetInteger( Params, 'Time derivative order', Found, minv=1 )
  IF (Found .AND. TimeOrder /= 1) CALL Fatal(Caller, &
      'Only first-order time integration is supported')
  NonlinIter = ListGetInteger( Params, 'Nonlinear System Max Iterations', Found, minv=1 )
  IF (.NOT. Found) NonlinIter = 20
  NonlinTol = ListGetConstReal( Params, 'Nonlinear System Convergence Tolerance', Found, minv=0.0_dp )
  IF (.NOT. Found) NonlinTol = 1.0e-6_dp
  VecAsm = ListGetLogical( Params, 'Vector Assembly', Found )
  IF (.NOT. Found) VecAsm = (nthr > 1)
  Converged = .FALSE.
  Diverged = .FALSE.
  CALL DefaultStart()

  DO iter = 1, NonlinIter
    CALL DefaultInitialize()

    nColours = GetNOFColours(Solver)
    !$OMP PARALLEL SHARED(Solver, active, nColours, VecAsm, TransientSimulation, &
    !$OMP   NonCartesian, Work, TK_h, TK_ALT_h, CP_h, RHO_h, SIG_N_h, SIG_ALT_h, &
    !$OMP   SIG_S_h, TC_h, W_h, HV_h, TB_h, HS_h, VOLHS_h, HasTransition, &
    !$OMP   HasSubstrate, HasHeatSource, HasVolumetricSource, HasThermalCond, &
    !$OMP   HasHeatCond, HasNormalCond, HasElectricCond, NodalOnly, &
    !$OMP   HasRadiation, UseResistivity, RAD_h) &
    !$OMP PRIVATE(t, Element, n, nd, col, InitHandles) DEFAULT(NONE)
    ! Reinitialize once per iteration for handles that change between iterations.
    InitHandles = .TRUE.
    DO col = 1, nColours
      !$OMP SINGLE
      active = GetNOFActive(Solver)
      !$OMP END SINGLE
      !$OMP DO
      DO t = 1, active
        Element => GetActiveElement(t)
        n = GetElementNOFNodes(Element)
        CALL LocalMatrix( Element, n, VecAsm, InitHandles )
      END DO
      !$OMP END DO
    END DO
    !$OMP END PARALLEL
    CALL DefaultFinishBulkAssembly()

    IF (HasBoundaryLoad) THEN
      nColours = GetNOFBoundaryColours(Solver)
      !$OMP PARALLEL SHARED(Solver, BWork, active, nColours, VecAsm, NonCartesian, &
      !$OMP   TransientSimulation) &
      !$OMP PRIVATE(t, Element, n, nd, col, tid) DEFAULT(NONE)
      tid = 1
      !$ tid = omp_get_thread_num() + 1
      CALL InitThermoElectricBoundaryHandles( BWork(tid) )
      DO col = 1, nColours
        !$OMP SINGLE
        active = GetNOFBoundaryActive(Solver)
        !$OMP END SINGLE
        !$OMP DO
        DO t = 1, active
          Element => GetBoundaryElement(t)
          IF (ActiveBoundaryElement(Element)) THEN
            n = GetElementNOFNodes(Element)
            nd = GetElementNOFDOFs(Element)
            CALL AssembleThermoElectricBoundary( Element, n, nd, BWork(tid), &
                VecAsm=VecAsm, Metric=NonCartesian, &
                TimeDerivative=TransientSimulation )
          END IF
        END DO
        !$OMP END DO
      END DO
      !$OMP END PARALLEL
    END IF
    CALL DefaultFinishBoundaryAssembly()
    CALL DefaultFinishAssembly()
    CALL DefaultDirichletBCs()

    Norm = DefaultSolve()
    RelativeChange = Solver % Variable % NonlinChange
    IF (ieee_is_nan(RelativeChange)) CALL Fatal(Caller, &
        'Nonlinear convergence measure is NaN')
    IF (Solver % Variable % NonlinConverged == 2) THEN
      Diverged = .TRUE.
      EXIT
    END IF
    IF (DefaultConverged(Solver) .OR. RelativeChange < NonlinTol) THEN
      Converged = .TRUE.
      EXIT
    END IF
  END DO

  IF (.NOT. Converged) THEN
    IF (Diverged) THEN
      CALL Warn(Caller, 'Nonlinear iteration diverged')
    ELSE
      CALL Warn(Caller, 'Nonlinear iteration did not converge')
    END IF
  END IF
  CALL DefaultFinish(Solver)

CONTAINS

!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrix( Element, n, VecAsm, InitHandles )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n
    LOGICAL, INTENT(IN) :: VecAsm
    LOGICAL, INTENT(INOUT) :: InitHandles
!------------------------------------------------------------------------------
    TYPE(ElectrothermalWork_t), POINTER :: WS
    TYPE(Nodes_t) :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    INTEGER, POINTER :: DofPtr(:)
    REAL(KIND=dp), POINTER :: TkPtr(:), CpPtr(:), RhoPtr(:), SigNPtr(:), SigSPtr(:), &
         TcPtr(:), WidthPtr(:), HVPtr(:), TBPtr(:), SrcPtr(:), RadPtr(:)
    REAL(KIND=dp) :: weight, x, y, zcoord, temp, gradV(3), gradv_dot, &
         k, rho_cp, h, htb, qsrc, sig_n, sig_s, sigma, sigma_prime, fn, z, wv, &
         th, denom, rad, tb, tb4, bp, bq, gp, gpq
    LOGICAL :: Stat, FoundTk, FoundCp, FoundRho, FoundSigN, FoundSigS, &
         FoundTc, FoundW, FoundHv, FoundTb, FoundHs, FoundRad, MassSource
    INTEGER :: tid, t, p, q, i, j, ngp, allocstat, nd
!------------------------------------------------------------------------------

    IF (NodalOnly) THEN
      nd = n
    ELSE
      nd = GetElementNOFDOFs(Element, Solver)
      IF (nd /= n) CALL Fatal(Caller, 'Only nodal Lagrange elements are supported')
    END IF
    tid = 1
    !$ tid = omp_get_thread_num() + 1
    WS => Work(tid)

    ASSOCIATE( &
        TK_h => TK_h(tid), TK_ALT_h => TK_ALT_h(tid), CP_h => CP_h(tid), &
        RHO_h => RHO_h(tid), SIG_N_h => SIG_N_h(tid), SIG_ALT_h => SIG_ALT_h(tid), &
        SIG_S_h => SIG_S_h(tid), TC_h => TC_h(tid), W_h => W_h(tid), &
        HV_h => HV_h(tid), TB_h => TB_h(tid), HS_h => HS_h(tid), VOLHS_h => VOLHS_h(tid), &
        RAD_h => RAD_h(tid) )

    IF (InitHandles) THEN
      CALL ListInitElementKeyword( TK_h, 'Material', 'Thermal Conductivity' )
      CALL ListInitElementKeyword( TK_ALT_h, 'Material', 'Heat Conductivity' )
      CALL ListInitElementKeyword( CP_h, 'Material', 'Heat Capacity' )
      CALL ListInitElementKeyword( RHO_h, 'Material', 'Density' )
      CALL ListInitElementKeyword( SIG_N_h, 'Material', 'Normal Electric Conductivity' )
      CALL ListInitElementKeyword( SIG_ALT_h, 'Material', 'Electric Conductivity' )
      CALL ListInitElementKeyword( SIG_S_h, 'Material', 'Superconducting Electric Conductivity' )
      CALL ListInitElementKeyword( TC_h, 'Material', 'Critical Temperature' )
      CALL ListInitElementKeyword( W_h, 'Material', 'Transition Width' )
      CALL ListInitElementKeyword( HV_h, 'Material', 'Substrate Thermal Conductance' )
      CALL ListInitElementKeyword( TB_h, 'Material', 'Bath Temperature' )
      CALL ListInitElementKeyword( HS_h, 'Body Force', 'Heat Source' )
      CALL ListInitElementKeyword( VOLHS_h, 'Body Force', 'Volumetric Heat Source' )
      CALL ListInitElementKeyword( RAD_h, 'Material', 'Substrate Radiation Coefficient' )
      InitHandles = .FALSE.
    END IF

    CALL GetElementNodesVec( Nodes, UElement=Element )
    IF (ASSOCIATED(Element % PDefs)) THEN
      IP = GaussPoints( Element )
    ELSE IF (ASSOCIATED(WS % IPType, Element % Type)) THEN
      IP = WS % IP
    ELSE IF (.NOT. ASSOCIATED(WS % IPType)) THEN
      IP = GaussPoints( Element )
      ngp = IP % n
      IF (ASSOCIATED(WS % IPu)) THEN
        IF (SIZE(WS % IPu) /= ngp) DEALLOCATE(WS % IPu, WS % IPv, WS % IPw, WS % IPs)
      END IF
      IF (.NOT. ASSOCIATED(WS % IPu)) THEN
        ALLOCATE(WS % IPu(ngp), WS % IPv(ngp), WS % IPw(ngp), WS % IPs(ngp), STAT=allocstat)
        IF (allocstat /= 0) CALL Fatal(Caller, 'Gauss rule storage allocation failed')
      END IF
      WS % IPu(1:ngp) = IP % u(1:ngp)
      WS % IPv(1:ngp) = IP % v(1:ngp)
      WS % IPw(1:ngp) = IP % w(1:ngp)
      WS % IPs(1:ngp) = IP % s(1:ngp)
      WS % IP % N = ngp
      WS % IP % u => WS % IPu
      WS % IP % v => WS % IPv
      WS % IP % w => WS % IPw
      WS % IP % s => WS % IPs
      WS % IPType => Element % Type
      IP = WS % IP
    ELSE
      IP = GaussPoints( Element )
    END IF
    ngp = IP % n

    IF (.NOT. ALLOCATED(WS % MASS) .OR. WS % ngp /= ngp .OR. WS % nd /= nd) THEN
      IF (ALLOCATED(WS % MASS)) THEN
        DEALLOCATE(WS % Basis, WS % dBasisdx, WS % DetJVec, WS % Sol, &
            WS % B, WS % dB, WS % gB, WS % MASS, WS % STIFF, WS % FORCE, WS % Zero, &
            WS % DofIndexes)
      END IF
      ALLOCATE(WS % Basis(ngp,nd), WS % dBasisdx(ngp,nd,3), WS % DetJVec(ngp), &
          WS % Sol(2,nd), WS % B(nd), WS % dB(nd,3), WS % gB(nd), &
          WS % MASS(2*nd,2*nd), WS % STIFF(2*nd,2*nd), &
          WS % FORCE(2*nd), WS % Zero(ngp), WS % DofIndexes(nd), STAT=allocstat)
      IF (allocstat /= 0) CALL Fatal(Caller, 'Local storage allocation failed')
      WS % Zero = 0.0_dp
      WS % ngp = ngp
      WS % nd = nd
    END IF

    stat = ElementInfoVec( Element, Nodes, ngp, IP % U, IP % V, IP % W, &
        WS % DetJVec, nd, WS % Basis, WS % dBasisdx )
    IF (.NOT. stat) THEN
      CALL Warn(Caller, 'Element integration failed for element '// &
          I2S(Element % ElementIndex))
      RETURN
    END IF
    IF (Mesh % MaxNDOFs == 1) THEN
      DofPtr => Element % NodeIndexes
    ELSE
      nd = GetElementDOFs(WS % DofIndexes, Element, Solver)
      DofPtr => WS % DofIndexes
    END IF
    CALL GetVectorLocalSolution( WS % Sol, UElement=Element, &
        DofIndexes=DofPtr, NDofs=nd )

    FoundTk = .FALSE.
    IF (HasThermalCond) THEN
      TkPtr => ListGetElementRealVec( TK_h, ngp, WS % Basis, Element, FoundTk )
    END IF
    IF (.NOT. FoundTk .AND. HasHeatCond) THEN
      TkPtr => ListGetElementRealVec( TK_ALT_h, ngp, WS % Basis, Element, FoundTk )
    END IF
    IF (.NOT. FoundTk) CALL Fatal(Caller, &
        'Thermal Conductivity or Heat Conductivity missing in material')

    CpPtr => ListGetElementRealVec( CP_h, ngp, WS % Basis, Element, FoundCp )
    IF (.NOT. FoundCp) CALL Fatal(Caller, 'Heat Capacity missing in material')
    RhoPtr => ListGetElementRealVec( RHO_h, ngp, WS % Basis, Element, FoundRho )
    IF (.NOT. FoundRho) CALL Fatal(Caller, 'Density missing in material')

    FoundSigN = .FALSE.
    IF (HasNormalCond) THEN
      SigNPtr => ListGetElementRealVec( SIG_N_h, ngp, WS % Basis, Element, FoundSigN )
    END IF
    IF (.NOT. FoundSigN .AND. HasElectricCond) THEN
      SigNPtr => ListGetElementRealVec( SIG_ALT_h, ngp, WS % Basis, Element, FoundSigN )
    END IF
    IF (.NOT. FoundSigN) CALL Fatal(Caller, &
        'Normal Electric Conductivity or Electric Conductivity missing in material')

    IF (HasTransition) THEN
      SigSPtr => ListGetElementRealVec( SIG_S_h, ngp, WS % Basis, Element, FoundSigS )
      TcPtr => ListGetElementRealVec( TC_h, ngp, WS % Basis, Element, FoundTc )
      WidthPtr => ListGetElementRealVec( W_h, ngp, WS % Basis, Element, FoundW )
      IF (FoundTc .AND. .NOT. FoundSigS) CALL Fatal(Caller, &
          'Superconducting Electric Conductivity required with Critical Temperature')
      IF (FoundSigS .AND. .NOT. FoundTc) CALL Fatal(Caller, &
          'Superconducting Electric Conductivity requires Critical Temperature')
      IF (FoundTc .AND. .NOT. FoundW) CALL Fatal(Caller, &
          'Transition Width required with Critical Temperature')
      IF (FoundW .AND. .NOT. FoundTc) CALL Fatal(Caller, &
          'Transition Width requires Critical Temperature')
    ELSE
      FoundSigS = .FALSE.
      FoundTc = .FALSE.
      FoundW = .FALSE.
    END IF

    IF (HasSubstrate) THEN
      HVPtr => ListGetElementRealVec( HV_h, ngp, WS % Basis, Element, FoundHv )
      TBPtr => ListGetElementRealVec( TB_h, ngp, WS % Basis, Element, FoundTb )
      IF (.NOT. FoundHv) HVPtr => WS % Zero
      IF (.NOT. FoundTb) TBPtr => WS % Zero
      FoundRad = .FALSE.
      RadPtr => WS % Zero
      IF (HasRadiation) THEN
        RadPtr => ListGetElementRealVec( RAD_h, ngp, WS % Basis, Element, FoundRad )
        IF (.NOT. FoundRad) RadPtr => WS % Zero
      END IF
      IF (.NOT. FoundTb) THEN
        DO t = 1, ngp
          IF (HVPtr(t) > 0.0_dp) CALL Fatal(Caller, &
              'Bath Temperature required with positive Substrate Thermal Conductance')
          IF (RadPtr(t) > 0.0_dp) CALL Fatal(Caller, &
              'Bath Temperature required with positive Substrate Radiation Coefficient')
        END DO
      END IF
    ELSE
      FoundHv = .FALSE.
      FoundTb = .FALSE.
      FoundRad = .FALSE.
      HVPtr => WS % Zero
      TBPtr => WS % Zero
      RadPtr => WS % Zero
    END IF

    MassSource = .FALSE.
    FoundHs = .FALSE.
    IF (HasHeatSource) THEN
      SrcPtr => ListGetElementRealVec( HS_h, ngp, WS % Basis, Element, FoundHs )
      IF (FoundHs) MassSource = .TRUE.
    END IF
    IF (HasVolumetricSource .AND. .NOT. FoundHs) THEN
      SrcPtr => ListGetElementRealVec( VOLHS_h, ngp, WS % Basis, Element, FoundHs )
    END IF
    IF (.NOT. FoundHs) SrcPtr => WS % Zero

    DO t = 1, ngp
      IF (TkPtr(t) <= 0.0_dp) CALL Fatal(Caller, &
          'Thermal Conductivity must be positive')
      IF (HVPtr(t) < 0.0_dp) CALL Fatal(Caller, &
          'Substrate Thermal Conductance must be non-negative')
      IF (RadPtr(t) < 0.0_dp) CALL Fatal(Caller, &
          'Substrate Radiation Coefficient must be non-negative')
      IF (CpPtr(t) <= 0.0_dp) CALL Fatal(Caller, &
          'Heat Capacity must be positive')
      IF (RhoPtr(t) <= 0.0_dp) CALL Fatal(Caller, &
          'Density must be positive')
      IF (SigNPtr(t) <= 0.0_dp) CALL Fatal(Caller, &
          'Normal Electric Conductivity must be positive')
      IF (FoundTc) THEN
        IF (SigSPtr(t) <= 0.0_dp) CALL Fatal(Caller, &
            'Superconducting Electric Conductivity must be positive')
        IF (WidthPtr(t) <= 0.0_dp) CALL Fatal(Caller, &
            'Transition Width must be positive')
      END IF
    END DO

    IF (TransientSimulation) WS % MASS = 0.0_dp
    WS % STIFF = 0.0_dp
    WS % FORCE = 0.0_dp

    DO t = 1, ngp
      !$OMP SIMD
      DO q = 1, nd
        WS % B(q) = WS % Basis(t,q)
        WS % dB(q,1) = WS % dBasisdx(t,q,1)
        WS % dB(q,2) = WS % dBasisdx(t,q,2)
        WS % dB(q,3) = WS % dBasisdx(t,q,3)
      END DO

      weight = IP % s(t) * WS % DetJVec(t)
      IF (NonCartesian) THEN
        x = SUM(WS % B(1:n) * Nodes % x(1:n))
        y = SUM(WS % B(1:n) * Nodes % y(1:n))
        zcoord = SUM(WS % B(1:n) * Nodes % z(1:n))
        weight = weight * CoordinateSqrtMetric(x, y, zcoord)
      END IF

      temp = 0.0_dp
      gradV = 0.0_dp
      DO q = 1, nd
        temp = temp + WS % B(q) * WS % Sol(1,q)
        gradV(1) = gradV(1) + WS % Sol(2,q) * WS % dB(q,1)
        gradV(2) = gradV(2) + WS % Sol(2,q) * WS % dB(q,2)
        gradV(3) = gradV(3) + WS % Sol(2,q) * WS % dB(q,3)
      END DO
      gradv_dot = gradV(1)*gradV(1) + gradV(2)*gradV(2) + gradV(3)*gradV(3)
      !$OMP SIMD
      DO q = 1, nd
        WS % gB(q) = gradV(1) * WS % dB(q,1) + gradV(2) * WS % dB(q,2) + &
            gradV(3) * WS % dB(q,3)
      END DO
      k = TkPtr(t)
      rho_cp = RhoPtr(t) * CpPtr(t)
      h = HVPtr(t)
      tb = TBPtr(t)
      htb = h * tb
      tb4 = tb**4
      rad = RadPtr(t)
      qsrc = SrcPtr(t)
      IF (MassSource) qsrc = qsrc * RhoPtr(t)

      sig_n = SigNPtr(t)
      sigma = sig_n
      sigma_prime = 0.0_dp
      IF (FoundTc) THEN
        sig_s = SigSPtr(t)
        wv = WidthPtr(t)
        z = (temp - TcPtr(t)) / wv
        th = TANH(z)
        fn = 0.5_dp * (1.0_dp + th)
        IF (UseResistivity) THEN
          denom = (1.0_dp - fn) / sig_s + fn / sig_n
          sigma = 1.0_dp / denom
          IF (ABS(z) < 40.0_dp) THEN
            sigma_prime = -(1.0_dp/sig_n - 1.0_dp/sig_s) / (denom*denom) * &
                0.5_dp / wv * (1.0_dp - th**2)
          END IF
        ELSE
          sigma = sig_n * fn + sig_s * (1.0_dp - fn)
          IF (ABS(z) < 40.0_dp) THEN
            sigma_prime = (sig_n - sig_s) * 0.5_dp / wv * (1.0_dp - th**2)
          END IF
        END IF
      END IF

      DO p = 1, nd
        i = 2*(p-1)
        bp = WS % B(p)
        gp = WS % gB(p)
        !$OMP SIMD PRIVATE(j,bq,gpq)
        DO q = 1, nd
          j = 2*(q-1)
          bq = WS % B(q)
          gpq = WS % dB(q,1) * WS % dB(p,1) + WS % dB(q,2) * WS % dB(p,2) + &
              WS % dB(q,3) * WS % dB(p,3)
          ! Use |T|^3 T for the quartic term so the radiation loss and tangent
          ! stay monotone when a trial iterate is negative. For T >= 0 it is T^4.
          WS % STIFF(i+1,j+1) = WS % STIFF(i+1,j+1) + weight * ( &
              k * gpq + h * bq * bp - sigma_prime * gradv_dot * bq * bp + &
              4.0_dp * rad * ABS(temp)**3 * bq * bp )
          IF (TransientSimulation) WS % MASS(i+1,j+1) = WS % MASS(i+1,j+1) + &
              weight * rho_cp * bq * bp
          WS % STIFF(i+1,j+2) = WS % STIFF(i+1,j+2) - weight * 2.0_dp * sigma * &
              WS % gB(q) * bp
          WS % STIFF(i+2,j+1) = WS % STIFF(i+2,j+1) + weight * sigma_prime * gp * bq
          WS % STIFF(i+2,j+2) = WS % STIFF(i+2,j+2) + weight * sigma * gpq
        END DO

        WS % FORCE(i+1) = WS % FORCE(i+1) + weight * ( &
            -sigma_prime * temp * gradv_dot - sigma * gradv_dot + htb + qsrc + &
            3.0_dp * rad * ABS(temp)**3 * temp + rad * tb4) * bp
        WS % FORCE(i+2) = WS % FORCE(i+2) + weight * sigma_prime * temp * gp
      END DO
    END DO

    IF (TransientSimulation) CALL Default1stOrderTime( WS % MASS, WS % STIFF, WS % FORCE, &
        UElement=Element )
    CALL DefaultUpdateEquations( WS % STIFF, WS % FORCE, UElement=Element, &
        VecAssembly=VecAsm )
    END ASSOCIATE
!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrix

!------------------------------------------------------------------------------
  SUBROUTINE ResetHandleArrays()
!------------------------------------------------------------------------------
    INTEGER :: k
!------------------------------------------------------------------------------
    DO k = 1, SIZE(TK_h)
      CALL ResetThermoElectricHandle(TK_h(k))
      CALL ResetThermoElectricHandle(TK_ALT_h(k))
      CALL ResetThermoElectricHandle(CP_h(k))
      CALL ResetThermoElectricHandle(RHO_h(k))
      CALL ResetThermoElectricHandle(SIG_N_h(k))
      CALL ResetThermoElectricHandle(SIG_ALT_h(k))
      CALL ResetThermoElectricHandle(SIG_S_h(k))
      CALL ResetThermoElectricHandle(TC_h(k))
      CALL ResetThermoElectricHandle(W_h(k))
      CALL ResetThermoElectricHandle(HV_h(k))
      CALL ResetThermoElectricHandle(TB_h(k))
      CALL ResetThermoElectricHandle(HS_h(k))
      CALL ResetThermoElectricHandle(VOLHS_h(k))
      CALL ResetThermoElectricHandle(RAD_h(k))
    END DO
    DO k = 1, SIZE(BWork)
      CALL ResetThermoElectricBoundaryHandles(BWork(k))
    END DO
    IF (ALLOCATED(Work)) THEN
      DO k = 1, SIZE(Work)
        NULLIFY(Work(k) % IPType)
      END DO
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE ResetHandleArrays

!------------------------------------------------------------------------------
END SUBROUTINE SuperconductingThermoElectricSolver
!------------------------------------------------------------------------------

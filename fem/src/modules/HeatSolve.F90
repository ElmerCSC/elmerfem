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
! *  Module for solving heating equation.
! *  Partly vectorized version with handles.
! *
! *  Authors: Peter Råback & Juha Ruokolainen
! *  Email:   Peter.Raback@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Created: 20.01.2020
! *
! *****************************************************************************/


!------------------------------------------------------------------------------
!> Whether this solver should run the original scalar-element assembly
!> (HeatSolveLegacy.F90) instead of this file's own implementation. Shared by
!> HeatSolve's and HeatSolveVec's entry points, both of which front for
!> HeatSolveLegacy through this same keyword.
!------------------------------------------------------------------------------
MODULE HeatSolveFront
  USE DefUtils
  USE LoadMod, ONLY: ExecSolver
  IMPLICIT NONE

CONTAINS

  FUNCTION LegacyAssembly( Solver ) RESULT( Legacy )
    TYPE(Solver_t) :: Solver
    LOGICAL :: Legacy, Found

    Legacy = ListGetLogical( Solver % Values, 'Legacy Assembly', Found )
  END FUNCTION LegacyAssembly

!------------------------------------------------------------------------------
!> Call one of HeatSolveLegacy's entry points with this solver. The name is
!> resolved at run time, as the core resolves any solver, so this file and
!> HeatSolveLegacy.so stay independent of one another.
!------------------------------------------------------------------------------
  SUBROUTINE DelegateToHeatLegacy( Entry, Model, Solver, dt, Transient )
    CHARACTER(LEN=*) :: Entry
    TYPE(Model_t) :: Model
    TYPE(Solver_t) :: Solver
    REAL(KIND=dp) :: dt
    LOGICAL :: Transient

    TYPE(C_FUNPTR) :: Proc

    Proc = GetProcAddr( 'HeatSolveLegacy '//TRIM(Entry), abort = .FALSE. )
    IF ( .NOT. C_ASSOCIATED( Proc ) ) CALL Fatal( 'HeatSolver', &
        '"Legacy Assembly" was requested but "'//TRIM(Entry)//'" could not be found. '// &
        'Is HeatSolveLegacy.so installed beside this solver?' )

    CALL ExecSolver( Proc, Model, Solver, dt, Transient )
  END SUBROUTINE DelegateToHeatLegacy

END MODULE HeatSolveFront


!------------------------------------------------------------------------------
!> Initialization of the primary solver, i.e. HeatSolver. Skipped under
!> "Legacy Assembly", since that mode never uses the p-bubble/SUPG element
!> string this sets up.
!> \ingroup Solvers
!------------------------------------------------------------------------------
SUBROUTINE HeatSolver_Init0(Model, Solver, dt, Transient)
!------------------------------------------------------------------------------
  USE HeatSolveFront
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: Params
  LOGICAL :: Found, Serendipity, Stabilize

  IF ( LegacyAssembly( Solver ) ) RETURN

  Params => GetSolverParams()

  ! Resolve whether convection, if present, will be stabilized by SUPG
  ! (equal-order, no bubble) or by a residual-free bubble (the default).
  Stabilize = GetStabilizeFlag( Params )

  IF( ListCheckPresentAnyEquation( Model,'Convection' ) .OR. &
      ListCheckPresentAnyEquation( Model,'Draw Velocity') .OR. &
      ListGetLogical( Params,'Bubbles',Found) ) THEN
    IF( .NOT. ListCheckPresent( Params,'Element') ) THEN
      IF( Stabilize ) THEN
        ! SUPG is the equal-order alternative to the bubble (the same role
        ! "Pressure Stabilization" plays in IncompressibleNSVec): a plain
        ! linear nodal element on every family, no bubble to condense at all.
        CALL ListAddNewString(Params,'Element','n:1')
      ELSE
        Serendipity = GetLogical( GetSimulation(), 'Serendipity P Elements', Found)
        IF(.NOT.Found) Serendipity = .TRUE.
        IF(Serendipity) THEN
          CALL ListAddString(Params,'Element', &
              'p:1 -tri b:1 -tetra b:1 -quad b:3 -brick b:4 -prism b:4 -pyramid b:4')
        ELSE
          CALL ListAddString(Params,'Element', &
              'p:1 -tri b:1 -tetra b:1 -quad b:4 -brick b:8 -prism b:4 -pyramid b:4')
        END IF
        CALL ListAddNewLogical(Params,'Bubbles in Global System',.FALSE.)
      END IF
    END IF
  END IF

!------------------------------------------------------------------------------
END SUBROUTINE HeatSolver_Init0
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
SUBROUTINE HeatSolver_init( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE HeatSolveFront
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  CHARACTER(*), PARAMETER :: Caller = 'HeatSolver_init'
  TYPE(ValueList_t), POINTER :: Params
  LOGICAL :: Found
  INTEGER :: dim
  LOGICAL :: DB, DG

  IF ( LegacyAssembly( Solver ) ) THEN
    CALL DelegateToHeatLegacy( 'HeatSolverLegacy_Init', Model, Solver, dt, Transient )
    RETURN
  END IF

  Params => GetSolverParams()
  dim = CoordinateSystemDimension()

  ! Default variable name
  CALL ListAddNewString( Params,'Variable','Temperature')

  ! Tell the matrix structure creation about the need of view factor coupling
  CALL ListAddNewLogical( Params,'Radiation Solver',.TRUE.)

  DG = GetLogical( Params,'Discontinuous Galerkin',Found )
  DB = GetLogical( Params,'DG Reduced Basis',Found )

  IF( DG .OR. DB ) THEN
    ! Enforcing indirect nodal connections in parallel for DG just to be sure
    ! The special BCs may require this.
    CALL ListAddLogical( Params,'DG Indirect Connections',.TRUE.)
  END IF

  CALL ListWarnUnsupportedKeyword('body force','Smart Heater Control',FatalFound=.TRUE.)
  CALL ListWarnUnsupportedKeyword('body force','Integral Heat Source',FatalFound=.TRUE.)
  CALL ListWarnUnsupportedKeyword('body force','Friction Heat',FatalFound=.TRUE.)
  ! "Phase Change Model" itself ("Spatial 2", "Spatial 1", "Temporal") along
  ! with "Effective Heat Capacity" and "Enthalpy Fraction" are now supported
  ! -- see LocalMatrixVec/LocalMatrix, which Fatal-guard any other model
  ! value themselves. The BC-level "Phase Change" latent-heat interface flux
  ! is now supported too -- see LocalMatrixBC.
  ! "Check Latent Heat Release" (adaptive substepping on a crossed "Phase
  ! Change Intervals" boundary) -- see HeatSolver's own CheckLatentHeatVec.

  IF(.NOT. ( DG .OR. DB ) ) THEN
    CALL ListWarnUnsupportedKeyword('boundary condition','Heat Gap',Found)
    IF( Found ) THEN
      CALL Fatal(Caller,'Keyword supported only with DG active: "Heat Gap"')
    END IF
  END IF

  ! These use one flag to call library features to compute automatically
  ! a conductivity matrix.
  IF( ListGetLogical(Params,'Calculate Conductance Matrix',Found ) ) THEN
    CALL ListAddNewLogical( Params,'Constraint Modes Analysis',.TRUE.)
    CALL ListAddNewLogical( Params,'Constraint Modes Lumped',.TRUE.)
    CALL ListAddNewLogical( Params,'Constraint Modes Fluxes',.TRUE.)
    CALL ListAddNewLogical( Params,'Constraint Modes Matrix Symmetric',.TRUE.)
    CALL ListAddNewString( Params,'Constraint Modes Matrix Filename',&
        'ThermalConductanceMatrix.dat',.FALSE.)
    CALL ListRenameAllBC( Model,'Conductivity Body','Constraint Mode Temperature')
  END IF

  ! If library adaptivity is compiled with, use that by default.
#ifdef LIBRARY_ADAPTIVITY
  CALL ListAddNewLogical(Params,'Library Adaptivity',.TRUE.)
#endif

  BLOCK
    CHARACTER(:), ALLOCATABLE :: ElementStr
    LOGICAL :: PBubble, GotIt

    ! Everything below is specific to a p-element bubble ("Element = p:.. b:..")
    ! that HeatSolver_Init0 adds whenever Convection/Draw Velocity/Bubbles asks
    ! for one. The recovery of such a transient condensed bubble (see bx/bxprev
    ! and CondensatePTransient in HeatSolver, mirroring IncompressibleNSVec's
    ! own bx/bxprev, and the identical logic in KESolver_Init and
    ! SpalartAllmaras_Init) needs at least TWO solves within one timestep: the
    ! bubble value recovered on the first solve of a new timestep is still
    ! consistent with the previous timestep's nodal solution, not this one's.
    ! Only relevant where the bubble is actually condensed out locally --
    ! never gated on it if left in the global system.
    !
    ! ListAddNew, so an explicit sif setting still wins -- and one that pins
    ! "Nonlinear System Max Iterations" below 2 silently reintroduces the
    ! one-timestep bubble lag this exists to prevent (confirmed: a scratch
    ! case pinned to 1 iteration showed a spurious factor-of-3 transient
    ! overshoot on a bounded [0,1] problem that vanished once left at 2).
    ElementStr = ListGetString( Params,'Element', Found )
    PBubble = Found .AND. INDEX( ElementStr, 'b:' ) > 0

    IF( PBubble .AND. Transient .AND. &
        .NOT. ListGetLogical( Params,'Bubbles in Global System', GotIt ) ) THEN
      CALL ListAddNewInteger( Params,'Nonlinear System Min Iterations', 2 )
      CALL ListAddNewInteger( Params,'Nonlinear System Max Iterations', 2 )
    END IF
  END BLOCK

END SUBROUTINE HeatSolver_Init


!-----------------------------------------------------------------------------
!> A modern version for the heat equation supporting multi-threading and
!> SIMD friendly ElmerSolver kernels. This tries to be backward compatible
!> with the legacy HeatSolver but some rarely used features are missing.
!------------------------------------------------------------------------------
SUBROUTINE HeatSolver( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  USE Radiation
  USE Adaptive
  USE HeatSolveFront
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
! Local variables
!------------------------------------------------------------------------------
  TYPE(Element_t),POINTER :: Element
  INTEGER :: n, nb, nd, t, active, dim
  INTEGER :: iter, maxiter, nColours, col, totelem, nthr
  LOGICAL :: Found, VecAsm, InitHandles, InitDiscontHandles, AxiSymmetric, &
      DG, DB, Newton, HaveFactors, DiffuseGray, Radiosity, Spectral, &
      HaveRadNewtonRelax, Converged, PostCalc = .FALSE., Stabilize, RadRankOne, RankOneActive, &
      RankOneGiven
  TYPE(Variable_t), POINTER :: PostWeight, PostFlux, PostAbs, PostEmis, PostTemp
  TYPE(ValueList_t), POINTER :: Params
  TYPE(Mesh_t), POINTER :: Mesh
  REAL(KIND=dp), POINTER :: Temperature(:)
  INTEGER, POINTER :: TempPerm(:)
  REAL(KIND=dp), ALLOCATABLE :: Temps4(:), Emiss(:), Absorp(:), Reflect(:),RadiatorPowers(:)
  REAL(KIND=dp) :: Norm, StefBoltz, RadNewtonRelax, RadSumAD
  REAL(KIND=dp), ALLOCATABLE :: RadU(:), RadV(:)
  CHARACTER(LEN=MAX_NAME_LEN) :: EqName
  CHARACTER(LEN=MAX_NAME_LEN) :: Msg
  CHARACTER(*), PARAMETER :: Caller = 'HeatSolver'

  ! "Check Latent Heat Release" adaptive substepping: HeatSolve.F90's own
  ! internal DO-WHILE(CumulativeTime<Timestep) loop, subdividing the
  ! nominal step whenever CheckLatentHeatVec() finds a node that jumped a
  ! "Phase Change Intervals" boundary between the substep's start
  ! (PrevSolution) and the just-solved iterate. "dt" (the dummy arg) is this
  ! call's NOMINAL step, saved once as Timestep; CurrentDt is the mutable
  ! per-substep size legacy calls "dt" internally.
  REAL(KIND=dp) :: Timestep, CurrentDt, CumulativeTime, PrevNorm, Relax
  REAL(KIND=dp), ALLOCATABLE :: PrevSolution(:)
  INTEGER :: LocalNodes
  LOGICAL :: HaveCheckLatentHeat, FirstSubstep

  ! Thread-local handle storage indexed 1..nthr for LocalMatrixVec, LocalMatrix,
  ! and LocalMatrixBC. Replaces SAVE+THREADPRIVATE; accessed via ASSOCIATE(tid).
  ! VecConvVelo_h: 3-component per thread for LocalMatrixVec (Vec path).
  ! LM_ConvVelo_h: scalar per thread for LocalMatrix (non-Vec path).
  ! SAVEd on purpose: each ValueHandle_t owns a scratch ValueList_t that
  ! ListInitElementKeyword allocates on first use and reuses afterwards. If the
  ! arrays are re-created on every visit to this solver, that list is dropped
  ! unfreed -- a leak of one list per handle per timestep. They are rebound to
  ! the current solver's keywords through InitHandles on every visit, so keeping
  ! them is also what the SAVE+THREADPRIVATE version effectively did.
  ! CondScalar_h is a SEPARATE handle from Cond_h even though both are bound to
  ! the same "Heat Conductivity" keyword: ListGetElementReal (the nodal Rdim/
  ! Rtensor rank probe used in LocalMatrixVec for the anisotropic case) and
  ! ListGetElementRealVec (the batched isotropic fast path) each cache their
  ! own result keyed only by Handle % Element -- calling both on one shared
  ! handle for the same element makes the second call see "already cached for
  ! this element" and return the FIRST call's (wrong-shaped) storage instead
  ! of recomputing its own. Same class of bug as ConvField_h/PressureField_h
  ! above, just between these two ListGetElementReal* accessors instead of two
  ! ListGetElementVectorSolutionVec/ScalarSolutionVec ones. See
  ! StatCurrentSolve.F90's CondScalarCoeff_h/CondCoeff_h split for precedent.
  TYPE(ValueHandle_t), ALLOCATABLE, SAVE :: &
      Source_h(:), Cond_h(:), CondScalar_h(:), Cp_h(:), Rho_h(:), ConvFlag_h(:), &
      VecConvVelo_h(:,:), PerfRate_h(:), PerfDens_h(:), PerfCp_h(:), &
      PerfRefTemp_h(:), VolSource_h(:), OrigMesh_h(:), &
      LM_ConvVelo_h(:), PlateSpeed_h(:), HTMult_h(:), &
      HeatFlux_h(:), HeatTrans_h(:), ExtTemp_h(:), Farfield_h(:), &
      RadFlag_h(:), RadExtTemp_h(:), EmisBC_h(:), EmisMat_h(:), TorBC_h(:), &
      InfBCFlag_h(:), InfBCText_h(:), &
      CompressModel_h(:), SpecHeatRatio_h(:), RefTemp_h(:), HeatExpCoeff_h(:), &
      RefPressure_h(:), PhaseModelEq_h(:), PhaseModelMat_h(:), Enthalpy_h(:), &
      SpecEnthalpy_h(:), EnthRho_h(:), PhaseChangeFlag_h(:), PhaseVel1_h(:), &
      PhaseVel2_h(:), PhaseVel3_h(:), PhaseLatentHeat_h(:), PhaseDensity_h(:)
  ! PressureField_h is a SEPARATE handle from ConvField_h even though both are
  ! bound to the same "Flow Solution" variable: ListGetElementVectorSolutionVec
  ! and ListGetElementScalarSolutionVec each cache their own result under
  ! Handle % Element (the last element the HANDLE was queried for), keyed only
  ! by element identity, not by which of the two functions asked. Calling
  ! both on one shared handle for the same element would make the second call
  ! see "already cached for this element" and return the FIRST call's (wrong
  ! kind of) storage instead of recomputing its own -- so velocity (vector)
  ! and pressure (scalar) need their own handle each, even though they read
  ! the same underlying variable.
  TYPE(VariableHandle_t), ALLOCATABLE, SAVE :: ConvField_h(:), TempField_h(:), PrevFlowField_h(:), &
      PressureField_h(:), MeshVeloField_h(:)

  ! Per-thread work arrays of LocalMatrixVec, kept between elements. They stay
  ! at the exact (ngp,nd) shape because LinearForms takes leading dimensions
  ! from SIZE().
  TYPE VecScratch_t
    INTEGER :: ngp = -1, nd = -1
    REAL(KIND=dp), ALLOCATABLE :: Basis(:,:), dBasisdx(:,:,:), DetJVec(:), &
        MASS(:,:), STIFF(:,:), FORCE(:), ConvVelo(:,:), TmpVec(:), TmpVec2(:), &
        StreamVec(:,:), TauVec(:), CompRhoAtIpVec(:), PcoeffVec(:), GradPVec(:,:), &
        CondScalarVec(:), CondGvec(:,:)
  END TYPE VecScratch_t
  TYPE(VecScratch_t), ALLOCATABLE, SAVE :: VecScratch(:)

  ! EnthalpyPrev_h/SpecEnthalpyPrev_h are the SAME gotcha as PressureField_h
  ! above, but for ListGetElementReal's own "same element as last time, reuse
  ! ParValues" cache (Lists.F90, "IF (Handle % EvaluateAtIp)" branch): it is
  ! keyed only on Handle % Element, blind to a call-to-call change in the
  ! optional "tstep" argument. Phase Change Model "Temporal" needs BOTH the
  ! current AND previous-timestep Enthalpy at the same node in quick
  ! succession (tstep absent, then tstep=-1) -- on one shared handle the
  ! second call would silently reuse the first's (current-timestep) cached
  ! values instead of re-evaluating at tstep=-1, making the previous value
  ! equal the current one and the secant's numerator zero. Separate handles,
  ! each only ever called with one fixed tstep, avoid this entirely.
  TYPE(ValueHandle_t), ALLOCATABLE, SAVE :: EnthalpyPrev_h(:), SpecEnthalpyPrev_h(:)

  ! Per-element bubble history (current and previous timestep), needed to
  ! form a consistent BDF(1) time derivative for a condensed p-bubble: see
  ! CondensatePTransientH in MatrixAssembly.F90 and the BubbleValues/
  ! BubblePrevValues/BubbleStride fields on Variable_t (Types.F90) -- it
  ! lives on Solver % Variable itself, not a separate module-level type,
  ! since a condensed bubble's value is conceptually part of this same
  ! field's solution. Dofs=1 for a scalar temperature, so its Stride =
  ! MAX(Mesh % MaxBDOFs, Mesh % MaxElementNodes), not nb of any one element,
  ! so blocks stay aligned on a mesh with mixed bubble counts.

  INTERFACE
    SUBROUTINE HeatSolver_Boundary_Residual( Model,Edge,Mesh,Quant,Perm,Gnorm,Indicator)
      USE Types
      TYPE(Element_t) :: Edge
      TYPE(Model_t) :: Model
      TYPE(Mesh_t) :: Mesh
      REAL(KIND=dp) :: Quant(:), Indicator(2), Gnorm
      INTEGER :: Perm(:)
    END SUBROUTINE HeatSolver_Boundary_Residual

    SUBROUTINE HeatSolver_Edge_Residual( Model,Edge,Mesh,Quant,Perm,Indicator)
      USE Types
      TYPE(Element_t) :: Edge
      TYPE(Model_t) :: Model
      TYPE(Mesh_t) :: Mesh
      REAL(KIND=dp) :: Quant(:), Indicator(2)
      INTEGER :: Perm(:)
    END SUBROUTINE HeatSolver_Edge_Residual

    SUBROUTINE HeatSolver_Inside_Residual( Model,Element,Mesh,Quant,Perm, Fnorm,Indicator)
      USE Types
      TYPE(Element_t) :: Element
      TYPE(Model_t) :: Model
      TYPE(Mesh_t) :: Mesh
      REAL(KIND=dp) :: Quant(:), Indicator(2), Fnorm
      INTEGER :: Perm(:)
    END SUBROUTINE HeatSolver_Inside_Residual
  END INTERFACE

  IF ( LegacyAssembly( Solver ) ) THEN
    CALL DelegateToHeatLegacy( 'HeatSolverLegacy', Model, Solver, dt, Transient )
    RETURN
  END IF

  IF (.NOT. ASSOCIATED(Solver % Matrix)) RETURN

  CALL Info(Caller,'------------------------------------------------')
  CALL Info(Caller,'Solving energy equation for temperature')

  ! The View and Gebhart factors may change if the shape and/or emissivities
  ! have changed. The routine may also affect matrix topology.
  !---------------------------------------------------------------------------
  Mesh => GetMesh()
  AxiSymmetric = ( CurrentCoordinateSystem() /= Cartesian )
  dim = CoordinateSystemDimension()
  Params => GetSolverParams()
  EqName = ListGetString( Params,'Equation', Found )

  ! Same resolution as HeatSolver_Init0: whether a convected element is to be
  ! SUPG-stabilized (equal-order, no bubble) rather than bubble-stabilized.
  Stabilize = GetStabilizeFlag( Params )

  Radiosity = GetLogical( Params, 'Radiosity Model', Found )
  Spectral = GetLogical( Params,'Spectral Model',Found )
  IF( Spectral ) Radiosity = .TRUE.
  RadNewtonRelax = ListGetCReal( Params,&
      'Radiosity Newton Relaxation Factor',HaveRadNewtonRelax)
  ! Newton linearization of radiosity with a rank-one correction, see RankOneSolve
  ! This is the default since it converges much faster than the lumped linearization.
  RadRankOne = ListGetLogical( Params,'Radiosity Newton Rank One',RankOneGiven)
  IF(.NOT. RankOneGiven) RadRankOne = .TRUE.
  RadRankOne = RadRankOne .AND. Radiosity
  RankOneActive = .FALSE.

  IF(.NOT.Radiosity) CALL RadiationFactors( Solver, .FALSE.,.FALSE.)

  HaveFactors = ListCheckPresentAnyBC( Model,'Radiation')

  HaveCheckLatentHeat = ListCheckPresentAnyEquation( Model,'Check Latent Heat Release')

  IF( HaveFactors ) THEN
    StefBoltz = ListGetConstReal( Model % Constants,&
        'Stefan Boltzmann',UnfoundFatal=HaveFactors)
  END IF

  Temperature => Solver % Variable % Values
  TempPerm => Solver % Variable % Perm

  DB = GetLogical( Params,'DG Reduced Basis',Found )
  DG = GetLogical( Params,'Discontinuous Galerkin',Found )

  maxiter = ListGetInteger( Params, &
      'Nonlinear System Max Iterations',Found,minv=1)
  IF(.NOT. Found ) maxiter = 1

  nthr = 1
  !$ nthr = omp_get_max_threads()

  ! Allocated once, or again only if the thread count ever changes.
  IF( .NOT. ALLOCATED( Source_h ) ) THEN
    ALLOCATE( Source_h(nthr), Cond_h(nthr), CondScalar_h(nthr), Cp_h(nthr), Rho_h(nthr), &
        ConvFlag_h(nthr), VecConvVelo_h(3,nthr), PerfRate_h(nthr), &
        PerfDens_h(nthr), PerfCp_h(nthr), PerfRefTemp_h(nthr), &
        VolSource_h(nthr), OrigMesh_h(nthr), ConvField_h(nthr), &
        LM_ConvVelo_h(nthr), PlateSpeed_h(nthr), HTMult_h(nthr), &
        HeatFlux_h(nthr), HeatTrans_h(nthr), ExtTemp_h(nthr), Farfield_h(nthr), &
        RadFlag_h(nthr), RadExtTemp_h(nthr), EmisBC_h(nthr), EmisMat_h(nthr), &
        TorBC_h(nthr), InfBCFlag_h(nthr), InfBCText_h(nthr), &
        CompressModel_h(nthr), SpecHeatRatio_h(nthr), RefTemp_h(nthr), &
        HeatExpCoeff_h(nthr), RefPressure_h(nthr), TempField_h(nthr), &
        PrevFlowField_h(nthr), PressureField_h(nthr), MeshVeloField_h(nthr), &
        PhaseModelEq_h(nthr), PhaseModelMat_h(nthr), Enthalpy_h(nthr), &
        SpecEnthalpy_h(nthr), EnthRho_h(nthr), EnthalpyPrev_h(nthr), SpecEnthalpyPrev_h(nthr), &
        PhaseChangeFlag_h(nthr), PhaseVel1_h(nthr), PhaseVel2_h(nthr), PhaseVel3_h(nthr), &
        PhaseLatentHeat_h(nthr), PhaseDensity_h(nthr) )
  ELSE IF( SIZE( Source_h ) /= nthr ) THEN
    DEALLOCATE( Source_h, Cond_h, CondScalar_h, Cp_h, Rho_h, ConvFlag_h, VecConvVelo_h, &
        PerfRate_h, PerfDens_h, PerfCp_h, PerfRefTemp_h, VolSource_h, &
        OrigMesh_h, ConvField_h, LM_ConvVelo_h, PlateSpeed_h, HTMult_h, &
        HeatFlux_h, HeatTrans_h, ExtTemp_h, Farfield_h, RadFlag_h, RadExtTemp_h, &
        EmisBC_h, EmisMat_h, TorBC_h, InfBCFlag_h, InfBCText_h, &
        CompressModel_h, SpecHeatRatio_h, RefTemp_h, HeatExpCoeff_h, &
        RefPressure_h, TempField_h, PrevFlowField_h, PressureField_h, MeshVeloField_h, &
        PhaseModelEq_h, PhaseModelMat_h, Enthalpy_h, SpecEnthalpy_h, EnthRho_h, &
        EnthalpyPrev_h, SpecEnthalpyPrev_h, &
        PhaseChangeFlag_h, PhaseVel1_h, PhaseVel2_h, PhaseVel3_h, &
        PhaseLatentHeat_h, PhaseDensity_h )
    ALLOCATE( Source_h(nthr), Cond_h(nthr), CondScalar_h(nthr), Cp_h(nthr), Rho_h(nthr), &
        ConvFlag_h(nthr), VecConvVelo_h(3,nthr), PerfRate_h(nthr), &
        PerfDens_h(nthr), PerfCp_h(nthr), PerfRefTemp_h(nthr), &
        VolSource_h(nthr), OrigMesh_h(nthr), ConvField_h(nthr), &
        LM_ConvVelo_h(nthr), PlateSpeed_h(nthr), HTMult_h(nthr), &
        HeatFlux_h(nthr), HeatTrans_h(nthr), ExtTemp_h(nthr), Farfield_h(nthr), &
        RadFlag_h(nthr), RadExtTemp_h(nthr), EmisBC_h(nthr), EmisMat_h(nthr), &
        TorBC_h(nthr), InfBCFlag_h(nthr), InfBCText_h(nthr), &
        CompressModel_h(nthr), SpecHeatRatio_h(nthr), RefTemp_h(nthr), &
        HeatExpCoeff_h(nthr), RefPressure_h(nthr), TempField_h(nthr), &
        PrevFlowField_h(nthr), PressureField_h(nthr), MeshVeloField_h(nthr), &
        PhaseModelEq_h(nthr), PhaseModelMat_h(nthr), Enthalpy_h(nthr), &
        SpecEnthalpy_h(nthr), EnthRho_h(nthr), EnthalpyPrev_h(nthr), SpecEnthalpyPrev_h(nthr), &
        PhaseChangeFlag_h(nthr), PhaseVel1_h(nthr), PhaseVel2_h(nthr), PhaseVel3_h(nthr), &
        PhaseLatentHeat_h(nthr), PhaseDensity_h(nthr) )
  END IF

  IF( ALLOCATED( VecScratch ) ) THEN
    IF( SIZE( VecScratch ) /= nthr ) DEALLOCATE( VecScratch )
  END IF
  IF( .NOT. ALLOCATED( VecScratch ) ) ALLOCATE( VecScratch(nthr) )

  ! Per-element bubble history for the transient condensed-bubble case:
  ! allocate once (a no-op on every later call, done via DefaultBubbleHistoryUpdate
  ! -- Dofs=1, a scalar temperature -- which also covers the mesh-sizing and
  ! once-per-timestep "shift into previous" bookkeeping below). No
  ! Solver % GlobalBubbles check here -- see the matching block and its
  ! rationale there; a global p-bubble already surfaces as nb == 0 to this
  ! solver (see GetElementNOFBDOFs), so it never touches this history at all.
  !
  ! Shifting the previous solve's recovered bubble part into "previous" must
  ! happen only once per timestep, not once per call -- this solver may be
  ! called several times per timestep by an outer (Steady State) coupled
  ! iteration, and only the first such call should shift the history;
  ! DefaultBubbleHistoryUpdate itself guards on GetTimestep() for this.
  IF( Transient ) CALL DefaultBubbleHistoryUpdate( Dofs=1 )

  nColours = GetNOFColours(Solver)

  VecAsm = ListGetLogical( Params,'Vector Assembly',Found )
  IF(.NOT. Found ) VecAsm = .TRUE. ! nColours > 1

  IF( VecAsm ) THEN
    CALL Info(Caller,'Performing vectorized bulk element assembly',Level=7)
  ELSE
    CALL Info(Caller,'Performing non-vectorized bulk element assembly',Level=7)
  END IF

  ! See the CheckLatentHeatVec declaration comment above: this outer loop is
  ! legacy HeatSolve.F90's own substep wrapper, always present there (a
  ! single pass when "Check Latent Heat Release" is inactive, exactly as
  ! this loop is too -- CurrentDt is never halved, so CumulativeTime jumps
  ! straight to Timestep after one pass).
  Timestep = dt
  CurrentDt = dt
  CumulativeTime = 0._dp
  FirstSubstep = .TRUE.
  Relax = GetCReal( Params,'Nonlinear System Relaxation Factor',Found )
  IF(.NOT. Found ) Relax = 1._dp
  LocalNodes = COUNT( TempPerm > 0 )
  IF( SIZE(Temperature) < LocalNodes ) LocalNodes = SIZE(Temperature)
  ALLOCATE( PrevSolution(LocalNodes) )

  DO WHILE( CumulativeTime < Timestep - 1.0d-12 .OR. .NOT. Transient )
    IF( Transient .AND. .NOT. FirstSubstep ) CALL InitializeTimestep(Solver)
    FirstSubstep = .FALSE.

    PrevSolution = Temperature(1:LocalNodes)

  CALL DefaultStart()


  ! Nonlinear iteration loop:
  !--------------------------
  DO iter=1,maxiter
    CALL Info(Caller,'Heat solver iteration: '//I2S(iter))

    Newton = GetNewtonActive()

100 CONTINUE
    IF(Radiosity) CALL RadiationFactors( Solver, .FALSE., Newton)

    ! Initialize the matrix equation to zero.
    !---------------------------------------
    CALL DefaultInitialize()
    CALL CalculateRadiosityFields(Pre=.TRUE.)

    ! For speed compute averaged emissivity and temperature over boundary elements
    ! for diffuse gray radiation.
    !-----------------------------------------------------------------------------
    IF( HaveFactors ) THEN
      CALL TabulateBoundaryAverages(Mesh, Temps4, Emiss, Absorp, Reflect)
    END IF

    totelem = 0

    !$OMP PARALLEL &
    !$OMP SHARED(Solver, Active, nColours, VecAsm) &
    !$OMP PRIVATE(t, Element, n, nd, nb,col, InitHandles) &
    !$OMP REDUCTION(+:totelem) DEFAULT(NONE)
    InitHandles = .TRUE.

    DO col=1,nColours

      !$OMP SINGLE
      CALL Info( Caller,'Assembly of colour: '//I2S(col),Level=15)
      Active = GetNOFActive(Solver)
      !$OMP END SINGLE

      !$OMP DO
      DO t=1,Active
        Element => GetActiveElement(t)
        totelem = totelem + 1
        n  = GetElementNOFNodes(Element)
        nd = GetElementNOFDOFs(Element)
        nb = GetElementNOFBDOFs(Element)
        IF( VecAsm ) THEN
          CALL LocalMatrixVec(  Element, n, nd+nb, nb, VecAsm, InitHandles )
        ELSE
          CALL LocalMatrix(  Element, n, nd+nb, nb, InitHandles )
        END IF
      END DO
      !$OMP END DO
    END DO
    !$OMP END PARALLEL

    CALL DefaultFinishBulkAssembly()

    IF( RadRankOne .AND. DG ) THEN
      IF( RankOneGiven ) CALL Fatal(Caller,'"Radiosity Newton Rank One" not implemented for DG!')
      CALL Info(Caller,'Rank-one radiosity Newton not available for DG, using the lumped one',Level=6)
      RadRankOne = .FALSE.
    END IF
    RankOneActive = RadRankOne .AND. Newton
    IF( RankOneActive ) THEN
      IF(.NOT. ALLOCATED(RadU)) ALLOCATE( RadU(SIZE(Solver % Matrix % RHS)), &
          RadV(SIZE(Solver % Matrix % RHS)) )
      RadU = 0.0_dp; RadV = 0.0_dp; RadSumAD = 0.0_dp
    END IF

    nColours = GetNOFBoundaryColours(Solver)

    CALL Info(Caller,'Performing boundary element assembly',Level=12)

    BLOCK
      REAL(KIND=dp), POINTER :: RadiatorCoords(:,:)
      TYPE(ValueList_t), POINTER :: RadList

      ! If radiator is in body force section then use it:
      ! This will make it easier to make GUIs etc.
      IF( .NOT. ListCheckPresentAnyBodyForce( Model,'Radiator Coordinates',RadList ) ) &
          RadList => Params

      CALL GetConstRealArray( RadList, RadiatorCoords, 'Radiator Coordinates', Found)

      IF(Found) THEN
        n = SIZE(RadiatorCoords,1)
        ALLOCATE( RadiatorPowers(n))
        DO t=1,n
          RadiatorPowers(t)=GetCReal(RadList, 'Radiator Power '//I2S(t), Found)
        END DO
      END IF
    END BLOCK

    ! Was serialized (or fully disabled) pending investigation of intermittent
    ! norm mismatches (radiation_viewfactor_methods, radiation2dAA,
    ! radiation2d_spectral -- a different one each time, only under heavy batch
    ! CPU contention). Root cause found and fixed 2026-09-17: it was not a
    ! genuine data race in this loop, but ListCompareElementString (Lists.F90)
    ! still calling ListGetString internally on a cache miss -- the gfortran
    ! <=15.2 -fopenmp bug where a CHARACTER(:), ALLOCATABLE function result's
    ! hidden length is emitted as file-scope static storage shared across
    ! threads (see GetStringThreadSafe's comment in DefUtils.F90 for the full
    ! mechanism). Fixed at the source in ListCompareElementString itself, so no
    ! serialization is needed here.
    !$OMP PARALLEL &
    !$OMP SHARED(Active, Solver, nColours, VecAsm, RadiatorPowers ) &
    !$OMP PRIVATE(t, Element, n, nd, nb, col, InitHandles, DiffuseGray) &
    !$OMP DEFAULT(NONE)
    InitHandles = .TRUE.
    DO col=1,nColours
      !$OMP SINGLE
      CALL Info(Caller,'Assembly of boundary colour: '//I2S(col),Level=10)
      Active = GetNOFBoundaryActive(Solver)
      !$OMP END SINGLE
      !$OMP DO
      DO t=1,Active
        Element => GetBoundaryElement(t)
        IF(ActiveBoundaryElement(Element)) THEN
          n  = GetElementNOFNodes(Element)
          nd = GetElementNOFDOFs(Element)
          nb = GetElementNOFBDOFs(Element)

          CALL LocalMatrixBC(  Element, n, nd+nb, nb, VecAsm, DiffuseGray, InitHandles )
          IF( DiffuseGray ) THEN
            CALL LocalMatrixDiffuseGray(  Element, n, nd+nb, nb )
          END IF
        END IF
      END DO
      !$OMP END DO
    END DO
    !$OMP END PARALLEL

    IF( DG ) THEN
      BLOCK
        INTEGER :: ElemCount, n1, n2
        TYPE(Element_t), POINTER :: ElemList(:), Parent1, Parent2
        LOGICAL :: BcDone

        IF( dim == 2 ) THEN
          ElemCount = Mesh % NumberOfEdges
          ElemList => Mesh % Edges
        ELSE
          ElemCount = Mesh % NumberOfFaces
          ElemList => Mesh % Faces
        END IF

        InitDiscontHandles = .TRUE.
        DO t = 1, ElemCount
          Element => ElemList(t)
          IF ( .NOT. ActiveBoundaryElement(Element, DGBoundary=.TRUE.) ) CYCLE

          n = GetElementNOFnodes(Element)

          Parent1  => Element % BoundaryInfo % Left
          IF(.NOT. ASSOCIATED( Parent1 ) ) CYCLE

          Parent2 => Element  % BoundaryInfo % Right
          IF(.NOT. ASSOCIATED( Parent2 ) ) CYCLE

          n1 = GetElementNOFDOFs(Parent1)
          n2 = GetElementNOFDOFs(Parent2)

          BCDone = .FALSE.
          CALL LocalJumpsDiscontBC( Element, n, Parent1, &
              n1, Parent2, n2, InitDiscontHandles, BCDone )

          IF( .NOT. ( BCDone .OR. DB ) ) THEN
            CALL LocalJumps( Element, n, Parent1, n1, Parent2, n2 )
          END IF
        END DO
      END BLOCK
    END IF

    IF (ALLOCATED(RadiatorPowers)) DEALLOCATE( RadiatorPowers)


    BLOCK
      CHARACTER(:), ALLOCATABLE :: str
      TYPE(ValueList_t), POINTER :: BC

      str = GetVarName(Solver % Variable)//' Nitsche'

      IF( ListCheckPresentAnyBC(Model, str) ) THEN
        CALL Info(Caller,"Setting BC's weakly using the Nitshce method!",Level=6)

        Active = GetNOFBoundaryElements()
        DO t=1,Active
          Element => GetBoundaryElement(t)
          n  = GetElementNOFNodes()
          nd = GetElementNOFDOFs()

          BC => GetBC(Element)
          IF (.NOT.ASSOCIATED(BC)) CYCLE

          CALL LocalNitscheBC( Element, n, BC, str )
        END DO
      END IF
    END BLOCK



    CALL DefaultFinishBoundaryAssembly()

    CALL DefaultFinishAssembly()

    CALL DefaultDirichletBCs()

    ! Check stepsize for nonlinear iteration
    !------------------------------------------------------------------------------
    IF( DefaultLinesearch( Converged ) ) GOTO 100
    IF( Converged ) EXIT

    ! And finally, solve:
    !--------------------
    PrevNorm = Norm
    IF( RankOneActive ) THEN
      Norm = RankOneSolve()
    ELSE
      Norm = DefaultSolve()
    END IF

    ! If modelling phase change (and if requested by the user), check if any
    ! node has jumped over the phase change interval, and if so, reduce
    ! timestep and/or relaxation and recompute -- mirrors legacy HeatSolve's
    ! own check at exactly this point (after DefaultSolve, before its own
    ! convergence check), CYCLE-ing this SAME nonlinear iteration loop (not
    ! restarting the substep) so DefaultStart/the mesh-level "nonlin iter"
    ! counter continue exactly as they would for any other retried iteration.
    IF( HaveCheckLatentHeat ) THEN
      IF( CheckLatentHeatVec() ) THEN
        Temperature(1:LocalNodes) = PrevSolution
        Norm = PrevNorm

        IF( Transient ) THEN
          CurrentDt = CurrentDt / 2
          Solver % dt = CurrentDt
          WRITE( Msg,* ) 'Latent heat release check: reducing timestep to: ',CurrentDt
          CALL Info(Caller,Msg,Level=4)
        ELSE
          Relax = Relax / 2
          CALL ListAddConstReal( Params,'Nonlinear System Relaxation Factor', Relax )
          WRITE( Msg,* ) 'Latent heat release check: reducing relaxation to: ',Relax
          CALL Info(Caller,Msg,Level=4)
        END IF

        CYCLE
      END IF
    END IF

    IF( DefaultConverged(Solver) ) EXIT
  END DO

    IF( .NOT. Transient ) EXIT
    CumulativeTime = CumulativeTime + CurrentDt
    CurrentDt = Timestep - CumulativeTime
  END DO
  Solver % dt = Timestep

  CALL DefaultFinish()
  CALL CalculateRadiosityFields(Pre=.FALSE.)

 IF ( ListGetLogical( Solver % Values, 'Adaptive Mesh Refinement', Found ) ) THEN
   IF( .NOT. ListGetLogical(Params,'Library Adaptivity',Found) ) THEN
     CALL RefineMesh( Model,Solver,Temperature,TempPerm, &
         HeatSolver_Inside_Residual, HeatSolver_Edge_Residual, &
         HeatSolver_Boundary_Residual )
   END IF
 END IF

CONTAINS

!------------------------------------------------------------------------------
!> "Check Latent Heat Release": has any node crossed a "Phase Change
!> Intervals" boundary between this substep's start (PrevSolution) and the
!> just-solved Temperature? Mirrors legacy HeatSolve.F90's CheckLatentHeat()
!> function verbatim (same per-element Equation/Material keyword lookups,
!> same interval-crossing test), just renamed to avoid clashing with the
!> unrelated "PhaseChange"-prefixed identifiers already used elsewhere in
!> this file (DoPhaseChange etc., a different, unrelated per-element flag in
!> LocalMatrixVec/LocalMatrix).
!------------------------------------------------------------------------------
  FUNCTION CheckLatentHeatVec() RESULT(Failure)
!------------------------------------------------------------------------------
    LOGICAL :: Failure, PhaseChange, CheckLatentHeatRelease, Found
    INTEGER :: elem, i, j, k, eq_id, body_id, nn
    CHARACTER(LEN=MAX_NAME_LEN) :: PhaseModel
    TYPE(Element_t), POINTER :: PCElement
    INTEGER, POINTER :: PCNodeIndexes(:)
    REAL(KIND=dp), POINTER :: PhaseChangeIntervals(:,:)
!------------------------------------------------------------------------------
    Failure = .FALSE.

    DO elem=1,Solver % Mesh % NumberOfBulkElements
      PCElement => Solver % Mesh % Elements(elem)
      PCNodeIndexes => PCElement % NodeIndexes

      IF ( ANY( TempPerm( PCNodeIndexes ) <= 0 ) ) CYCLE

      body_id = PCElement % BodyId
      eq_id = ListGetInteger( Model % Bodies(body_id) % Values, &
          'Equation', minv=1, maxv=Model % NumberOfEquations )

      PhaseModel = ListGetString( Model % Equations(eq_id) % Values, &
          'Phase Change Model',Found )
      PhaseChange = Found .AND. (PhaseModel(1:4) /= 'none')

      IF ( PhaseChange ) THEN
        CheckLatentHeatRelease = ListGetLogical( Model % Equations(eq_id) % &
            Values, 'Check Latent Heat Release',Found )
      END IF
      IF ( .NOT. ( PhaseChange .AND. CheckLatentHeatRelease ) ) CYCLE

      nn = PCElement % TYPE % NumberOfNodes

      k = ListGetInteger( Model % Bodies(body_id) % Values,'Material', &
          minv=1, maxv=Model % NumberOfMaterials )
      PhaseChangeIntervals => ListGetConstRealArray( Model % Materials(k) % Values, &
          'Phase Change Intervals' )

      DO k=1,nn
        i = TempPerm( PCNodeIndexes(k) )
        DO j=1,SIZE(PhaseChangeIntervals,2)
          IF ( ( Temperature(i)  < PhaseChangeIntervals(1,j) .AND. &
                 PrevSolution(i) > PhaseChangeIntervals(2,j) ) .OR. &
               ( Temperature(i)  > PhaseChangeIntervals(2,j) .AND. &
                 PrevSolution(i) < PhaseChangeIntervals(1,j) )  ) THEN
            Failure = .TRUE.
            EXIT
          END IF
        END DO
        IF ( Failure ) EXIT
      END DO
      IF ( Failure ) EXIT
    END DO
!------------------------------------------------------------------------------
  END FUNCTION CheckLatentHeatVec
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Diagnostic-only: dump an element's bubble-condensation submatrix to a log
!> file when ELMER_DEBUG_CONDENSATE=1 is set in the environment. Used to
!> compare a passing vs. a failing run's bubble matrix bit-for-bit and confirm
!> whether the intermittent Windows InvertMatrix failure in Step_stokes_heat_vec
!> stems from floating-point summation-order noise rather than a data race.
!>
!> Every call overwrites 'condensate_last_element.log' with the element index
!> about to be condensed, so that after a run crashes (InvertMatrix aborts the
!> process on a singular matrix) the culprit element can still be identified
!> from disk. A second, targeted pass can then set
!> ELMER_DEBUG_CONDENSATE_ELEMENT=<that index> to record only that one
!> element's matrix (tiny log) and wait for a run where it succeeds.
!>
!> Remove once that investigation is closed out.
!------------------------------------------------------------------------------
  SUBROUTINE DebugDumpCondensate( Tag, Element, nd, nb, K, F )
!------------------------------------------------------------------------------
    CHARACTER(*), INTENT(IN) :: Tag
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: nd, nb
    REAL(KIND=dp), INTENT(IN) :: K(:,:), F(:)
!------------------------------------------------------------------------------
    INTEGER :: i, j, dbgunit, EnvLen, EnvStat, TargetElem, TargetLen, TargetStat
    CHARACTER(LEN=8) :: EnvVal
    CHARACTER(LEN=16) :: TargetVal
!------------------------------------------------------------------------------
    IF ( nb <= 0 ) RETURN
    CALL GET_ENVIRONMENT_VARIABLE( 'ELMER_DEBUG_CONDENSATE', EnvVal, EnvLen, EnvStat )
    IF ( EnvStat /= 0 .OR. TRIM(EnvVal) /= '1' ) RETURN

    TargetElem = 0
    CALL GET_ENVIRONMENT_VARIABLE( 'ELMER_DEBUG_CONDENSATE_ELEMENT', TargetVal, TargetLen, TargetStat )
    IF ( TargetStat == 0 .AND. TargetLen > 0 ) READ( TargetVal, * ) TargetElem
    IF ( TargetElem > 0 .AND. Element % ElementIndex /= TargetElem ) RETURN

    !$OMP CRITICAL (DebugDumpCondensateWrite)
    OPEN( NEWUNIT=dbgunit, FILE='condensate_last_element.log', ACCESS='SEQUENTIAL', &
        FORM='FORMATTED', STATUS='REPLACE' )
    WRITE(dbgunit,'(I0)') Element % ElementIndex
    CLOSE(dbgunit)

    OPEN( NEWUNIT=dbgunit, FILE='condensate_debug.log', ACCESS='SEQUENTIAL', &
        FORM='FORMATTED', POSITION='APPEND', STATUS='UNKNOWN' )
    WRITE(dbgunit,'(A,1X,A,1X,I0,1X,A,1X,I0,1X,A,1X,I0)') 'ELEM', TRIM(Tag), &
        Element % ElementIndex, 'ND', nd, 'NB', nb
    DO i = nd-nb+1, nd
      WRITE(dbgunit,'(100ES25.16)') ( K(i,j), j=nd-nb+1,nd )
    END DO
    WRITE(dbgunit,'(100ES25.16)') ( F(i), i=nd-nb+1,nd )
    FLUSH(dbgunit)
    CLOSE(dbgunit)
    !$OMP END CRITICAL (DebugDumpCondensateWrite)
!------------------------------------------------------------------------------
  END SUBROUTINE DebugDumpCondensate
!------------------------------------------------------------------------------


  SUBROUTINE LocalNitscheBC(Element,n,BC,str)
    TYPE(Element_t), TARGET :: Element
    INTEGER :: n
    TYPE(ValueList_t), POINTER :: BC
    CHARACTER(:), ALLOCATABLE :: str

    TYPE(Element_t), POINTER :: Parent
    REAL(KIND=dp), ALLOCATABLE :: STIFF(:,:), FORCE(:), Basis(:), pBasis(:), pdBasisdx(:,:), Dnodal(:)
    REAL(KIND=dp) :: DetJ, D, Esize, Gamma, nrm(3), weight, u, v, w
    LOGICAL :: Stat
    INTEGER, ALLOCATABLE :: Indexes(:), pIndexes(:), Ind(:)
    INTEGER :: i,j,t,m,nd,pnd,ii
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes, PNodes

    m = Mesh % MaxElementDofs
    ALLOCATE(STIFF(m,m),FORCE(m),Basis(m),pBasis(m),pdBasisdx(m,3),Dnodal(m),Indexes(m),pIndexes(m),Ind(m))

    Dnodal(1:n) = GetReal(BC,str,Found)
    IF (.NOT. Found) RETURN

    Gamma = ListGetCReal(BC,'Nitsche Penalty')

    CALL GetElementNodes( Nodes, Element )
    Esize = ElementDiameter(Element, Nodes)

    Parent => Element % BoundaryInfo % Left
    CALL GetElementNodes( PNodes, Parent )

    nd  = GetElementDOFs(Indexes, Element)
    pnd = GetElementDOFs(pIndexes, Parent )

    DO i=1,nd
      DO ii=1,pnd
        IF ( Indexes(i) == pIndexes(ii) ) THEN
           Ind(i) = ii; EXIT
        END IF
      END DO
    END DO

    STIFF = 0.0_dp
    FORCE = 0.0_dp

    ! Numerical integration:
    !----------------------
    IP = GaussPoints( Element )
    DO t=1,IP % n
      ! Basis function values & derivatives at the integration point:
      !--------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
                 IP % W(t), detJ, Basis )
      weight = DetJ * IP % s(t)

      ! Normal vector of the surface
      CALL GetParentUVW( Element, nd, Parent, pnd, U, V, W, Basis )
      stat = ElementInfo(Parent,PNodes,U,V,W,detJ,pBasis,pdBasisdx)

      Nrm = NormalVector( Element, Nodes, IP % u(t), IP % v(t), .TRUE. )

      ! Target value at integration point
      D = SUM(Dnodal(1:n) * Basis(1:n))

      DO i=1,nd
        DO j=1,nd
          STIFF(i,j) = STIFF(i,j) + weight * SUM(pdBasisdx(Ind(j),:)*Nrm) * Basis(i)
          STIFF(i,j) = STIFF(i,j) + weight * SUM(pdBasisdx(Ind(i),:)*Nrm) * Basis(j)
          STIFF(i,j) = STIFF(i,j) + weight * Basis(i) * Basis(j) / Esize / Gamma
        END DO
        FORCE(i) = FORCE(i) + weight * d * SUM(pdBasisdx(Ind(i),:)*Nrm)
        FORCE(i) = FORCE(i) + weight * d * Basis(i) / Esize / Gamma
      END DO
    END DO

    CALL DefaultUpdateEquations(STIFF,FORCE,UElement=Element)

  END SUBROUTINE LocalNitscheBC



!------------------------------------------------------------------------------
! Assembly of the matrix entries arising from the bulk elements. SIMD version.
!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixVec( Element, n, nd, nb, VecAsm, InitHandles )
!------------------------------------------------------------------------------
    USE LinearForms
    USE Differentials, ONLY: JouleHeat, JouleHeatActive
    USE MaterialModels, ONLY: Incompressible, PerfectGas1, Thermal
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n, nd, nb
    TYPE(Element_t), POINTER :: Element
    LOGICAL, INTENT(IN) :: VecAsm
    LOGICAL, INTENT(INOUT) :: InitHandles
!------------------------------------------------------------------------------
    REAL(KIND=dp), ALLOCATABLE :: Basis(:,:),dBasisdx(:,:,:), DetJVec(:)
    REAL(KIND=dp), ALLOCATABLE :: MASS(:,:), STIFF(:,:), FORCE(:)

    ! These are aliases into storage owned by the value handles, so they must
    ! stay pointers.
    REAL(KIND=dp), POINTER  :: CondAtIpVec(:), CpAtIpVec(:), &
        SourceAtIpVec(:), RhoAtIpVec(:),VeloAtIpVec(:,:),ConvVelo_i(:), &
        TemperatureAtIpVec(:), RefTempAtIpVec(:), HeatExpAtIpVec(:), &
        PressAtIpVec(:), PrevPressAtIpVec(:), MeshVeloAtIpVec(:,:)
    ! These two are work arrays that this routine allocates itself. As locals
    ! without SAVE they used to be pointers, and nothing released them on return:
    ! a leak of (1+3)*ngp reals per element per assembly. Allocatables are freed
    ! automatically. ConvVelo needs TARGET because VeloAtIpVec is pointer
    ! assigned to it below.
    REAL(KIND=dp), ALLOCATABLE :: TmpVec(:), TmpVec2(:)
    REAL(KIND=dp), ALLOCATABLE, TARGET :: ConvVelo(:,:)

    ! Compressibility Model work arrays: CompRhoAtIpVec is the overridden
    ! density (ideal gas / linearized thermal expansion) that RhoAtIpVec gets
    ! pointed to instead of the plain "Density" handle's storage; PcoeffVec
    ! and GradPVec support the reversible pressure-work source term
    ! Pcoeff*(dp/dt + u.grad p) -- see HeatSolve.F90's CompressibilityModel
    ! handling and DiffuseConvectiveCompose's "Compressible" branch, which
    ! this mirrors. NodalPressure is the flow solution's own pressure DOF
    ! (last component) at this element's n corner nodes, needed to form
    ! grad(p) via dBasisdx (a solved field, not a keyword, so it isn't
    ! available through the ValueHandle_t machinery like the other nodal
    ! arrays here).
    REAL(KIND=dp), ALLOCATABLE, TARGET :: CompRhoAtIpVec(:), PcoeffVec(:), GradPVec(:,:)
    REAL(KIND=dp) :: NodalPressure(n)
    INTEGER :: CompressModel
    REAL(KIND=dp) :: SpecHeatRatio, ReferencePressure

    ! SUPG (equal-order) stabilization work arrays: StreamVec(gp,p) is the
    ! streamline-weighted test/trial "basis", rho*cp*(velo.grad basis_p), at
    ! each integration point -- both the convective part of the residual and,
    ! tested against itself, the SUPG weight, exactly as IncompressibleNSVec's
    ! ConvVec is used four ways for its own (PSPG/SUPG) stabilization. TauVec
    ! is the per-point Franca stabilization parameter.
    REAL(KIND=dp), ALLOCATABLE :: StreamVec(:,:), TauVec(:)

    ! Anisotropic "Heat Conductivity": ListGetElementRealVec (the batched SIMD
    ! fetch used below) only ever returns a scalar per Gauss point, so a
    ! tensor-valued conductivity needs the nodal ListGetElementReal accessor's
    ! Rdim/Rtensor probe instead, one Gauss point at a time -- same pattern as
    ! StatCurrentSolve.F90's "Electric Conductivity" handling. CondTauVec feeds
    ! the SUPG tau below: CondAtIpVec itself when isotropic, or the tensor's
    ! own (1,1) component (mirroring LocalMatrix's CondScalar) when not.
    REAL(KIND=dp), POINTER :: CondTensor(:,:), CondTauVec(:)
    REAL(KIND=dp), ALLOCATABLE, TARGET :: CondScalarVec(:)
    REAL(KIND=dp), ALLOCATABLE :: CondGvec(:,:)
    REAL(KIND=dp) :: CondScalarDummy, A
    INTEGER :: CondRank

    ! Phase Change Model ("Spatial 2" / "Spatial 1" / "Temporal"): resolving
    ! which model is active and this element's nodal Enthalpy/Temperature/
    ! FallbackCp is shared with LocalMatrix via PhaseChangeElementSetup;
    ! turning those into a per-Gauss-point-vector TmpVec contribution (either
    ! Spatial 2's own |grad Enthalpy|/|grad Temperature| ratio, or an
    ! interpolated FallbackCp) is PhaseChangeAddVec's (LocalMatrix's scalar
    ! equivalent is PhaseChangeCL). See those subroutines for the derivation.
    REAL(KIND=dp) :: NodalEnthalpy(n), NodalTemp(n), FallbackCp(n)
    LOGICAL :: DoPhaseChange, UseGradient

    LOGICAL :: Stat,Found,ConvComp,ConvConst,HaveCond
    INTEGER :: i,p,q,j,t,k,ngp,tid
    CHARACTER(LEN=MAX_NAME_LEN) :: str
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes
    REAL(KIND=dp) :: hK, mK, VNorm, JouleH, HTMultAtIp
    ! Handles now live in parent scope as thread-indexed arrays; see ASSOCIATE below.
    !DIR$ ATTRIBUTES ALIGN:64 :: Basis, dBasisdx, DetJVec
    !DIR$ ATTRIBUTES ALIGN:64 :: MASS, STIFF, FORCE
!------------------------------------------------------------------------------

    tid = 1
    !$ tid = omp_get_thread_num() + 1

    ASSOCIATE( &
        Source_h      => Source_h(tid),     Cond_h        => Cond_h(tid),      &
        CondScalar_h  => CondScalar_h(tid), &
        Cp_h          => Cp_h(tid),         Rho_h         => Rho_h(tid),       &
        ConvFlag_h    => ConvFlag_h(tid),   ConvVelo_h    => VecConvVelo_h(:,tid), &
        PerfRate_h    => PerfRate_h(tid),   PerfDens_h    => PerfDens_h(tid),   &
        PerfCp_h      => PerfCp_h(tid),     PerfRefTemp_h => PerfRefTemp_h(tid),&
        VolSource_h   => VolSource_h(tid),  OrigMesh_h    => OrigMesh_h(tid),   &
        ConvField_h   => ConvField_h(tid),  HTMult_h      => HTMult_h(tid),     &
        CompressModel_h => CompressModel_h(tid), SpecHeatRatio_h => SpecHeatRatio_h(tid), &
        RefTemp_h     => RefTemp_h(tid),    HeatExpCoeff_h => HeatExpCoeff_h(tid), &
        RefPressure_h => RefPressure_h(tid), TempField_h  => TempField_h(tid),  &
        PrevFlowField_h => PrevFlowField_h(tid), PressureField_h => PressureField_h(tid), &
        MeshVeloField_h => MeshVeloField_h(tid), &
        PhaseModelEq_h => PhaseModelEq_h(tid), PhaseModelMat_h => PhaseModelMat_h(tid), &
        Enthalpy_h => Enthalpy_h(tid), SpecEnthalpy_h => SpecEnthalpy_h(tid), &
        EnthRho_h => EnthRho_h(tid), EnthalpyPrev_h => EnthalpyPrev_h(tid), &
        SpecEnthalpyPrev_h => SpecEnthalpyPrev_h(tid) )

    ! This InitHandles flag might be false on threaded 1st call
    IF( InitHandles ) THEN
      CALL ListInitElementKeyword( Source_h,'Body Force','Heat Source')
      CALL ListInitElementKeyword( VolSource_h,'Body Force','Volumetric Heat Source')
      CALL ListInitElementKeyword( Cond_h,'Material','Heat Conductivity')
      CALL ListInitElementKeyword( CondScalar_h,'Material','Heat Conductivity')
      CALL ListInitElementKeyword( Cp_h,'Material','Heat Capacity')
      CALL ListInitElementKeyword( Rho_h,'Material','Density')
      CALL ListInitElementKeyword( HTMult_h,'Material','Heat Transfer Multiplier')
      CALL ListInitElementKeyword( CompressModel_h,'Material','Compressibility Model')
      CALL ListInitElementKeyword( SpecHeatRatio_h,'Material','Specific Heat Ratio')
      CALL ListInitElementKeyword( RefTemp_h,'Material','Reference Temperature')
      CALL ListInitElementKeyword( HeatExpCoeff_h,'Material','Heat Expansion Coefficient')
      CALL ListInitElementKeyword( RefPressure_h,'Material','Reference Pressure')

      IF( ListCheckPresentAnyMaterial( Model,'Draw Velocity' ) ) THEN
        CALL Fatal(Caller,'Vectorized assembly not implemented for "Draw Velocity"')
      END IF

      CALL ListInitElementKeyword( ConvFlag_h,'Equation','Convection')
      DO i=1,3
        CALL ListInitElementKeyword( ConvVelo_h(i),'Material','Convection Velocity '//I2S(i))
      END DO

      ! GetStringThreadSafe, not GetString: this InitHandles block runs once
      ! per thread, concurrently, near the start of the parallel region (see
      ! the note on GetStringThreadSafe in DefUtils.F90 -- GetString's
      ! ALLOCATABLE deferred-length result races on gfortran's file-scope
      ! static hidden length under concurrent calls).
      CALL GetStringThreadSafe( Params, 'Temperature Convection Field', str, Found )
      IF(.NOT. Found ) str = 'Flow Solution'
      CALL ListInitElementVariable( ConvField_h, str )
      CALL ListInitElementVariable( PrevFlowField_h, str, tStep=-1 )
      CALL ListInitElementVariable( PressureField_h, str )
      CALL ListInitElementVariable( TempField_h, UVariable=Solver % Variable )

      ! ALE: the convective transport (and the pressure-work term below) is
      ! relative to the moving mesh, not the lab frame -- HeatSolve.F90
      ! subtracts "Mesh Velocity" from the convection velocity for exactly
      ! this reason (AddHeatFluxBC/bulk assembly both use Velo = U - MeshVelo,
      ! see DiffuseConvectiveCompose). May legitimately not exist (no mesh
      ! motion in this case), in which case the subtraction below is skipped.
      CALL ListInitElementVariable( MeshVeloField_h, 'Mesh Velocity' )

      CALL ListInitElementKeyword( PerfRate_h,'Body Force','Perfusion Rate')
      CALL ListInitElementKeyword( PerfDens_h,'Body Force','Perfusion Density')
      CALL ListInitElementKeyword( PerfRefTemp_h,'Body Force','Perfusion Reference Temperature')
      CALL ListInitElementKeyword( PerfCp_h,'Body Force','Perfusion Heat Capacity')

      CALL ListInitElementKeyword( OrigMesh_h,'Equation','Convection Original Mesh')

      ! Phase Change Model "Spatial 2" (DiffuseConvectiveAnisotropic.F90's
      ! PhaseChange branch): checked at Equation level first, then Material,
      ! matching HeatSolve.F90's own two-tier lookup. Enthalpy_h/SpecEnthalpy_h
      ! are evaluated at element NODES (not Gauss points, unlike every other
      ! handle here) via a one-hot Basis trick below, since the model needs a
      ! piecewise-linear nodal Enthalpy field to form its gradient the same
      ! way Temperature's own gradient is formed -- an IP-interpolated value
      ! would not support that. EnthRho_h is a dedicated Density handle for
      ! that same nodal use: sharing Rho_h (already used at Gauss-point
      ! resolution elsewhere in this routine) would hit the same handle-
      ! caching hazard as the ConvField_h/PressureField_h split above, since
      ! it is keyed only by element identity, blind to the point count/Basis
      ! shape a given call asks for.
      CALL ListInitElementKeyword( PhaseModelEq_h,'Equation','Phase Change Model')
      CALL ListInitElementKeyword( PhaseModelMat_h,'Material','Phase Change Model')
      CALL ListInitElementKeyword( Enthalpy_h,'Material','Enthalpy')
      CALL ListInitElementKeyword( SpecEnthalpy_h,'Material','Specific Enthalpy')
      CALL ListInitElementKeyword( EnthRho_h,'Material','Density')
      CALL ListInitElementKeyword( EnthalpyPrev_h,'Material','Enthalpy')
      CALL ListInitElementKeyword( SpecEnthalpyPrev_h,'Material','Specific Enthalpy')

      InitHandles = .FALSE.
    END IF

    IP = GaussPointsAdapt(Element)
    ngp = IP % n

    !-----------------------------------------------------------------------------
    ! Output the number of integration points as information.
    ! This in not fully informative if several element types are present.
    !-----------------------------------------------------------------------------
    IF( Element % ElementIndex == 1 ) THEN
      CALL Info(Caller,'Number of 1st integration points: '//I2S(IP % n), Level=10)
    END IF

    ! Borrow this thread's work arrays. MOVE_ALLOC keeps them allocatable, so
    ! the compiler still knows they do not alias.
    CALL VecScratchPrepare( VecScratch(tid), ngp, nd )
    CALL MOVE_ALLOC( VecScratch(tid) % Basis, Basis )
    CALL MOVE_ALLOC( VecScratch(tid) % dBasisdx, dBasisdx )
    CALL MOVE_ALLOC( VecScratch(tid) % DetJVec, DetJVec )
    CALL MOVE_ALLOC( VecScratch(tid) % MASS, MASS )
    CALL MOVE_ALLOC( VecScratch(tid) % STIFF, STIFF )
    CALL MOVE_ALLOC( VecScratch(tid) % FORCE, FORCE )
    CALL MOVE_ALLOC( VecScratch(tid) % ConvVelo, ConvVelo )
    CALL MOVE_ALLOC( VecScratch(tid) % TmpVec, TmpVec )
    CALL MOVE_ALLOC( VecScratch(tid) % TmpVec2, TmpVec2 )
    CALL MOVE_ALLOC( VecScratch(tid) % StreamVec, StreamVec )
    CALL MOVE_ALLOC( VecScratch(tid) % TauVec, TauVec )
    CALL MOVE_ALLOC( VecScratch(tid) % CompRhoAtIpVec, CompRhoAtIpVec )
    CALL MOVE_ALLOC( VecScratch(tid) % PcoeffVec, PcoeffVec )
    CALL MOVE_ALLOC( VecScratch(tid) % GradPVec, GradPVec )
    CALL MOVE_ALLOC( VecScratch(tid) % CondScalarVec, CondScalarVec )
    CALL MOVE_ALLOC( VecScratch(tid) % CondGvec, CondGvec )

    ! DefaultUpdateEquations copies the stored local system into STIFF and
    ! FORCE, so they must be allocated before this jump.
    IF( UseLocalMatrixCopy( Solver, Element % ElementIndex ) ) GOTO 10

    IF( ListGetElementLogical( OrigMesh_h ) ) THEN
      CALL GetElementNodesOrigVec( Nodes, UElement=Element )
    ELSE
      CALL GetElementNodesVec( Nodes, UElement=Element )
    END IF

    ! Initialize
    MASS  = 0._dp
    STIFF = 0._dp
    FORCE = 0._dp

    ConvConst = ListCompareElementString( ConvFlag_h,'constant',Element, Found )
    ConvComp = ListCompareElementString( ConvFlag_h,'computed',Element, Found )

    ! Numerical integration:
    ! Compute basis function values and derivatives at integration points
    !--------------------------------------------------------------
    stat = ElementInfoVec( Element, Nodes, ngp, IP % U, IP % V, IP % W, detJvec, &
        SIZE(Basis,2), Basis, dBasisdx )

    ! Compute actual integration weights (recycle the memory space of DetJVec)
    DetJVec(1:ngp) = IP % s(1:ngp) * DetJVec(1:ngp)

    ! Axisymmetric/cylindric-symmetric: the integration measure is r dr dz
    ! instead of dr dz -- mirrors LocalMatrix's own "Weight = Weight * r"
    ! (the scalar path, e.g. line ~2101), just batched over all Gauss points
    ! at once. No other term needs a metric correction: for an isotropic (or
    ! diagonal) material the axisymmetric weak form of the diffusion/
    ! convection/mass terms is identical to the plane Cartesian one once the
    ! measure is scaled this way.
    IF( AxiSymmetric ) THEN
      DetJVec(1:ngp) = DetJVec(1:ngp) * MATMUL( Basis(1:ngp,1:n), Nodes % x(1:n) )
    END IF

    ! Get pointer to vector including density on all integration points
    RhoAtIpVec => ListGetElementRealVec( Rho_h, ngp, Basis, Element, Found )

    ! thermal conductivity term: STIFF=STIFF+(kappa*grad(u),grad(v))
    ! Probe the rank at the 1st Gauss point: it is a structural property of how
    ! the "Heat Conductivity" keyword was given (scalar vs. tensor) and cannot
    ! change from one integration point to the next within the same
    ! element/material. Uses the dedicated CondScalar_h handle, NOT Cond_h --
    ! see its declaration comment for why the two accessor styles need
    ! separate handles on the same keyword.
    CondScalarDummy = ListGetElementReal( CondScalar_h, Basis(1,:), Element, Found, &
        GaussPoint=1, Rdim=CondRank, Rtensor=CondTensor )
    HaveCond = Found
    IF( Found ) THEN
      IF( CondRank == 0 ) THEN
        CondAtIpVec => ListGetElementRealVec( Cond_h, ngp, Basis, Element, Found )
        CALL LinearForms_GradUdotGradU(ngp, nd, dim, dBasisdx, DetJVec, STIFF, CondAtIpVec )
        CondTauVec => CondAtIpVec
      ELSE
        ! Anisotropic conductivity: the SIMD form above only takes a scalar
        ! coefficient, so fall back to an explicit per-Gauss-point tensor
        ! contraction, reusing the basis/derivative/Jacobian data already
        ! computed by ElementInfoVec.
        DO t=1,ngp
          CondScalarDummy = ListGetElementReal( CondScalar_h, Basis(t,:), Element, Found, &
              GaussPoint=t, Rdim=CondRank, Rtensor=CondTensor )
          CondScalarVec(t) = CondTensor(1,1)
          ! C^T dB(p) does not depend on q. Inline since dBasisdx(t,:,:) is strided.
          IF( CondRank /= 1 ) THEN
            DO j=1,dim
              DO p=1,nd
                CondGvec(p,j) = 0._dp
                DO i=1,dim
                  CondGvec(p,j) = CondGvec(p,j) + CondTensor(i,j) * dBasisdx(t,p,i)
                END DO
              END DO
            END DO
          END IF
          DO q=1,nd
            DO p=1,nd
              A = 0._dp
              IF( CondRank == 1 ) THEN
                DO i=1,dim
                  A = A + CondTensor(i,1) * dBasisdx(t,p,i) * dBasisdx(t,q,i)
                END DO
              ELSE
                DO j=1,dim
                  A = A + CondGvec(p,j) * dBasisdx(t,q,j)
                END DO
              END IF
              STIFF(p,q) = STIFF(p,q) + DetJVec(t) * A
            END DO
          END DO
        END DO
        CondTauVec => CondScalarVec
      END IF
    END IF

    ! We need heat capacity only if the case is transient or we have convection
    IF( ConvConst .OR. ConvComp .OR. Transient ) THEN
      CpAtIpVec => ListGetElementRealVec( Cp_h, ngp, Basis, Element, Found )
      TmpVec(1:ngp) = CpAtIpVec(1:ngp) * RhoAtIpVec(1:ngp)
    END IF

    ! Compressibility Model: override density from an ideal-gas law or a
    ! linearized thermal expansion coefficient -- mirrors HeatSolve.F90's
    ! CompressibilityModel handling. "Perfect Gas" needs the coupled flow
    ! solution's pressure and so, as in legacy, only applies with computed
    ! convection; "Thermal" only needs temperature and applies regardless.
    ! "User Defined" (density from its own solved field) is not implemented.
    CompressModel = Incompressible
    IF( ListCompareElementString( CompressModel_h,'perfect gas',Element,Found ) .OR. &
        ListCompareElementString( CompressModel_h,'perfect gas equation 1',Element,Found ) ) THEN
      CompressModel = PerfectGas1
    ELSE IF( ListCompareElementString( CompressModel_h,'thermal',Element,Found ) ) THEN
      CompressModel = Thermal
    ELSE IF( ListCompareElementString( CompressModel_h,'user defined',Element,Found ) ) THEN
      CALL Fatal(Caller,'Compressibility Model "User Defined" is not implemented in HeatSolveVec')
    END IF

    IF( CompressModel == Thermal ) THEN
      TemperatureAtIpVec => ListGetElementScalarSolutionVec( TempField_h, ngp, Basis, Element, Found )
      RefTempAtIpVec => ListGetElementRealVec( RefTemp_h, ngp, Basis, Element, Found )
      HeatExpAtIpVec => ListGetElementRealVec( HeatExpCoeff_h, ngp, Basis, Element, Found )
      CompRhoAtIpVec(1:ngp) = RhoAtIpVec(1:ngp) * ( 1._dp - HeatExpAtIpVec(1:ngp) * &
          ( TemperatureAtIpVec(1:ngp) - RefTempAtIpVec(1:ngp) ) )
      RhoAtIpVec => CompRhoAtIpVec
      IF( ConvConst .OR. ConvComp .OR. Transient ) TmpVec(1:ngp) = CpAtIpVec(1:ngp) * RhoAtIpVec(1:ngp)
    ELSE IF( CompressModel == PerfectGas1 ) THEN
      IF( .NOT. ConvComp ) THEN
        CALL Fatal(Caller,'Compressibility Model "Perfect Gas" requires computed convection')
      END IF
      SpecHeatRatio = ListGetElementReal( SpecHeatRatio_h, Basis(1,1:n), Element, Found )
      IF(.NOT. Found ) SpecHeatRatio = 5._dp/3._dp
      ReferencePressure = ListGetElementReal( RefPressure_h, Basis(1,1:n), Element, Found )
      IF(.NOT. Found ) ReferencePressure = 0._dp
      TemperatureAtIpVec => ListGetElementScalarSolutionVec( TempField_h, ngp, Basis, Element, Found )
      PressAtIpVec => ListGetElementScalarSolutionVec( PressureField_h, ngp, Basis, Element, Found, dof=dim+1 )
      CompRhoAtIpVec(1:ngp) = ( PressAtIpVec(1:ngp) + ReferencePressure ) / &
          ( (SpecHeatRatio-1._dp)/SpecHeatRatio * CpAtIpVec(1:ngp) * TemperatureAtIpVec(1:ngp) )
      RhoAtIpVec => CompRhoAtIpVec
      TmpVec(1:ngp) = CpAtIpVec(1:ngp) * RhoAtIpVec(1:ngp)
    END IF

    ! Phase Change Model: "Spatial 2" (DiffuseConvectiveAnisotropic.F90's
    ! PhaseChange branch -- a per-Gauss-point CL = sqrt(|grad Enthalpy|^2/
    ! |grad Temperature|^2) latent-heat capacitance), "Spatial 1" (a nodal,
    ! numerically-differentiated -- or "Effective Heat Capacity"-overridden,
    ! optionally "Enthalpy Fraction"-weighted -- effective heat capacity;
    ! also what Spatial 2 itself falls back to on a near-isothermal element,
    ! where its own gradient ratio would be ill-conditioned), and "Temporal"
    ! (the same shape as Spatial 1, but a secant slope from the actual
    ! previous-timestep Enthalpy/Temperature instead of a small numerical
    ! perturbation -- itself falling back to Spatial 1's formula wherever a
    ! node's temperature hasn't moved since the last timestep). This adds
    ! into TmpVec, which plays BOTH legacy's CT (mass/time-derivative
    ! coefficient, always incremented when active) and C1 (convection
    ! coefficient, only ever consumed below when convection is on) roles, so
    ! incrementing it once here -- before either consumer runs -- reproduces
    ! both without a separate CT/C1 split. PhaseChangeElementSetup (which
    ! model, this element's nodal Enthalpy/Temperature/FallbackCp) and
    ! PhaseChangeAddVec (turning those into the TmpVec contribution) are
    ! shared with LocalMatrix's scalar equivalent -- see those subroutines
    ! for the full derivation.
    IF( ConvConst .OR. ConvComp .OR. Transient ) THEN
      CALL PhaseChangeElementSetup( Element, n, nd, tid, DoPhaseChange, UseGradient, &
          NodalTemp, NodalEnthalpy, FallbackCp )
      IF( DoPhaseChange ) THEN
        CALL PhaseChangeAddVec( ngp, n, dim, Basis, dBasisdx, UseGradient, &
            NodalTemp, NodalEnthalpy, FallbackCp, TmpVec )
      END IF
    END IF

    ! convection, either constant or computed
    ! STIFF=STIFF+(C*grad(u),v)
    IF( ConvConst .OR. ConvComp ) THEN
      IF( ConvConst ) THEN
        ! A component with no "Convection Velocity i" keyword of its own
        ! (e.g. only "Convection Velocity 3" given) must default to zero,
        ! not whatever the ConvVelo work array held from the previous element.
        ConvVelo(1:ngp,1:dim) = 0._dp
        DO i=1,dim
          ConvVelo_i => ListGetElementRealVec( ConvVelo_h(i), ngp, Basis, Element, Found )
          IF( Found ) ConvVelo(1:ngp,i) = ConvVelo_i(1:ngp)
        END DO
        VeloAtIpVec => ConvVelo
      ELSE
        VeloAtIpVec => ListGetElementVectorSolutionVec( ConvField_h, ngp, dim, Basis, Element )
      END IF

      ! ALE: convection is relative to the moving mesh -- see the matching
      ! comment by MeshVeloField_h's initialization.
      MeshVeloAtIpVec => ListGetElementVectorSolutionVec( MeshVeloField_h, ngp, dim, Basis, Element, Found )
      IF( Found ) THEN
        VeloAtIpVec(1:ngp,1:dim) = VeloAtIpVec(1:ngp,1:dim) - MeshVeloAtIpVec(1:ngp,1:dim)
      END IF

      CALL LinearForms_GradUdotU(ngp, nd, dim, dBasisdx, Basis, DetJVec, STIFF, &
          TmpVec, VeloAtIpVec )

      ! Compressibility Model, continued: the reversible pressure-work
      ! source term Force += Pcoeff*(dp/dt + u.grad p), only meaningful
      ! with computed convection (Pressure/PrevPressure come from the
      ! coupled flow solution) -- matches DiffuseConvectiveCompose's
      ! "Compressible" branch (DiffuseConvectiveAnisotropic.F90).
      IF( ConvComp .AND. CompressModel /= Incompressible ) THEN
        IF( CompressModel == PerfectGas1 ) THEN
          PcoeffVec(1:ngp) = 1._dp
        ELSE
          PcoeffVec(1:ngp) = TemperatureAtIpVec(1:ngp) * HeatExpAtIpVec(1:ngp) / &
              ( 1._dp - HeatExpAtIpVec(1:ngp) * &
              ( TemperatureAtIpVec(1:ngp) - RefTempAtIpVec(1:ngp) ) )
        END IF

        PressAtIpVec => ListGetElementScalarSolutionVec( PressureField_h, ngp, Basis, Element, Found, dof=dim+1 )

        IF( Transient ) THEN
          PrevPressAtIpVec => ListGetElementScalarSolutionVec( PrevFlowField_h, ngp, Basis, Element, Found, dof=dim+1 )
          TmpVec2(1:ngp) = PcoeffVec(1:ngp) * ( PressAtIpVec(1:ngp) - PrevPressAtIpVec(1:ngp) ) / dt
          CALL LinearForms_UdotF(ngp, nd, Basis, DetJVec, TmpVec2, FORCE )
        END IF

        ! grad(p): the flow solution's pressure is a solved field, not a
        ! keyword, so its gradient is formed directly from its own nodal
        ! (n corner nodes, not the bubble-augmented nd) values and dBasisdx,
        ! same idiom as the SUPG StreamVec construction below.
        DO p=1,n
          k = ConvField_h % Variable % Perm( Element % NodeIndexes(p) )
          IF( k > 0 ) THEN
            NodalPressure(p) = ConvField_h % Variable % Values( ConvField_h % Variable % Dofs*(k-1) + dim + 1 )
          ELSE
            NodalPressure(p) = 0._dp
          END IF
        END DO

        GradPVec(1:ngp,1:dim) = 0._dp
        DO i=1,dim
          DO p=1,n
            GradPVec(1:ngp,i) = GradPVec(1:ngp,i) + NodalPressure(p) * dBasisdx(1:ngp,p,i)
          END DO
        END DO

        TmpVec2(1:ngp) = 0._dp
        DO i=1,dim
          TmpVec2(1:ngp) = TmpVec2(1:ngp) + VeloAtIpVec(1:ngp,i) * GradPVec(1:ngp,i)
        END DO
        TmpVec2(1:ngp) = PcoeffVec(1:ngp) * TmpVec2(1:ngp)
        CALL LinearForms_UdotF(ngp, nd, Basis, DetJVec, TmpVec2, FORCE )
      END IF

      ! SUPG (equal-order) stabilization: adds tau*(rho*cp*v.grad u, rho*cp*v.grad v)
      ! to the standard Galerkin convection term above, and the matching
      ! streamline-weighted mass term below. This is the same Franca et al. tau
      ! legacy HeatSolve's "Stabilize" uses (DiffuseConvectiveAnisotropic.F90),
      ! less its C0 (reaction/perfusion, not supported in this Vec path) and
      ! second-derivative-of-basis diffusion residual pieces -- both are zero
      ! on the plain linear no-bubble element. Same simplification
      ! IncompressibleNSVec's own equal-order stabilization makes for its dropped
      ! viscous residual.
      IF( Stabilize .AND. HaveCond ) THEN
        hK = Element % hK
        mK = Element % StabilizationMK

        StreamVec(1:ngp,1:nd) = 0._dp
        DO i=1,dim
          DO p=1,nd
            StreamVec(1:ngp,p) = StreamVec(1:ngp,p) + &
                TmpVec(1:ngp) * VeloAtIpVec(1:ngp,i) * dBasisdx(1:ngp,p,i)
          END DO
        END DO

        DO j=1,ngp
          VNorm = SQRT( SUM( VeloAtIpVec(j,1:dim)**2 ) )
          IF( VNorm > 0._dp .AND. CondTauVec(j) /= 0._dp ) THEN
            TauVec(j) = MIN( 1._dp, mK*hK*TmpVec(j)*VNorm / (2._dp*ABS(CondTauVec(j))) )
            TauVec(j) = hK * TauVec(j) / ( 2._dp * TmpVec(j) * VNorm )
          ELSE
            TauVec(j) = 0._dp
          END IF
        END DO

        TmpVec2(1:ngp) = TauVec(1:ngp) * DetJVec(1:ngp)
        CALL LinearForms_UdotV( ngp, nd, dim, StreamVec, StreamVec, TmpVec2, STIFF )

        IF( Transient ) THEN
          TmpVec2(1:ngp) = TauVec(1:ngp) * TmpVec(1:ngp) * DetJVec(1:ngp)
          CALL LinearForms_UdotV( ngp, nd, dim, StreamVec, Basis, TmpVec2, MASS )
        END IF
      END IF
    END IF

    ! time derivative term: MASS=MASS+(rho*cp*dT/dt,v)
    IF( Transient ) THEN
      CALL LinearForms_UdotU(ngp, nd, dim, Basis, DetJVec, MASS, TmpVec )
    END IF

    ! source term: FORCE=FORCE+(u,f)
    SourceAtIpVec => ListGetElementRealVec( VolSource_h, ngp, Basis, Element, Found )
    IF( Found ) THEN
      CALL LinearForms_UdotF(ngp, nd, Basis, DetJVec, SourceAtIpVec, FORCE)
      IF( Stabilize .AND. HaveCond .AND. ( ConvConst .OR. ConvComp ) ) THEN
        TmpVec2(1:ngp) = TauVec(1:ngp) * DetJVec(1:ngp)
        CALL LinearForms_UdotF(ngp, nd, StreamVec, TmpVec2, SourceAtIpVec, FORCE)
      END IF
    ELSE
      SourceAtIpVec => ListGetElementRealVec( Source_h, ngp, Basis, Element, Found )
      IF( Found ) THEN
        TmpVec(1:ngp) = SourceAtIpVec(1:ngp) * RhoAtIpVec(1:ngp)
        CALL LinearForms_UdotF(ngp, nd, Basis, DetJVec, TmpVec, FORCE)
        IF( Stabilize .AND. HaveCond .AND. ( ConvConst .OR. ConvComp ) ) THEN
          TmpVec2(1:ngp) = TauVec(1:ngp) * DetJVec(1:ngp)
          CALL LinearForms_UdotF(ngp, nd, StreamVec, TmpVec2, TmpVec, FORCE)
        END IF
      END IF
    END IF

    ! Joule heating from a coupled electric/magnetic solver ("Joule Heat = True"
    ! on this element's body force).
    IF( JouleHeatActive( Element ) ) THEN
      DO t=1,ngp
        JouleH = JouleHeat( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), n )
        IF( JouleH /= 0._dp ) THEN
          FORCE(1:nd) = FORCE(1:nd) + DetJVec(t) * JouleH * Basis(t,1:nd)
        END IF
      END DO
    END IF

    ! The heat equation may have lower dimensional elements active also.
    ! For example, heat transfer through a pipe could be expressed by 1d
    ! elements. Then the multiplier should be the area of the pipe when
    ! included in a 3D mesh. Applied to the whole local system, as in
    ! HeatSolve.F90.
    HTMultAtIp = ListGetElementReal( HTMult_h, Basis(1,1:nd), Element, Found )
    IF( Found ) THEN
      MASS  = HTMultAtIp * MASS
      STIFF = HTMultAtIp * STIFF
      FORCE = HTMultAtIp * FORCE
    END IF

    ! A condensed bubble's own value from the previous timestep is not in the
    ! global solution vector (it was eliminated from it), so Default1stOrderTime's
    ! ordinary path cannot form its time derivative -- it would silently treat
    ! that history as zero. Passing it Nb switches it to the path that forms
    ! M/dt and M*xprev/dt over the FULL bubble-augmented block instead, using
    ! Solver % Variable's own recorded bubble history, and eliminates the
    ! bubble rows/columns itself -- so, unlike the ELSE branch, no separate
    ! CondensateP call follows here. nb == 0 whenever the bubble is left in
    ! the global system (Solver % GlobalBubbles), so the
    ! ".NOT. Solver % GlobalBubbles" guard is belt-and-braces, matching
    ! KESolver.F90/Spalart-Allmaras.F90.
    IF( Transient .AND. nb > 0 .AND. .NOT. Solver % GlobalBubbles ) THEN
      CALL DebugDumpCondensate( 'Vec', Element, nd, nb, STIFF, FORCE )
      CALL Default1stOrderTime( MASS, STIFF, FORCE, UElement=Element, Nb=nb )
    ELSE
      IF(Transient) CALL Default1stOrderTime(MASS,STIFF,FORCE,UElement=Element)
      CALL DebugDumpCondensate( 'Vec', Element, nd, nb, STIFF, FORCE )
      CALL CondensateP( nd-nb, nb, STIFF, FORCE )
    END IF

10  CALL DefaultUpdateEquations(STIFF,FORCE,UElement=Element, VecAssembly=VecAsm)

    CALL MOVE_ALLOC( Basis, VecScratch(tid) % Basis )
    CALL MOVE_ALLOC( dBasisdx, VecScratch(tid) % dBasisdx )
    CALL MOVE_ALLOC( DetJVec, VecScratch(tid) % DetJVec )
    CALL MOVE_ALLOC( MASS, VecScratch(tid) % MASS )
    CALL MOVE_ALLOC( STIFF, VecScratch(tid) % STIFF )
    CALL MOVE_ALLOC( FORCE, VecScratch(tid) % FORCE )
    CALL MOVE_ALLOC( ConvVelo, VecScratch(tid) % ConvVelo )
    CALL MOVE_ALLOC( TmpVec, VecScratch(tid) % TmpVec )
    CALL MOVE_ALLOC( TmpVec2, VecScratch(tid) % TmpVec2 )
    CALL MOVE_ALLOC( StreamVec, VecScratch(tid) % StreamVec )
    CALL MOVE_ALLOC( TauVec, VecScratch(tid) % TauVec )
    CALL MOVE_ALLOC( CompRhoAtIpVec, VecScratch(tid) % CompRhoAtIpVec )
    CALL MOVE_ALLOC( PcoeffVec, VecScratch(tid) % PcoeffVec )
    CALL MOVE_ALLOC( GradPVec, VecScratch(tid) % GradPVec )
    CALL MOVE_ALLOC( CondScalarVec, VecScratch(tid) % CondScalarVec )
    CALL MOVE_ALLOC( CondGvec, VecScratch(tid) % CondGvec )

    END ASSOCIATE
!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixVec
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
! Size one thread's work arrays to exactly ngp x nd, unless they already are.
!------------------------------------------------------------------------------
  SUBROUTINE VecScratchPrepare( S, ngp, nd )
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(VecScratch_t), INTENT(INOUT) :: S
    INTEGER, INTENT(IN) :: ngp, nd
!------------------------------------------------------------------------------
    INTEGER :: allocstat
    CHARACTER(LEN=256) :: errmsg
!------------------------------------------------------------------------------
    IF( S % ngp == ngp .AND. S % nd == nd .AND. ALLOCATED( S % Basis ) ) RETURN

    ! Assigning the default constructor frees every component at once.
    S = VecScratch_t()

    ALLOCATE( S % Basis(ngp,nd), S % dBasisdx(ngp,nd,3), S % DetJVec(ngp), &
        S % MASS(nd,nd), S % STIFF(nd,nd), S % FORCE(nd), S % ConvVelo(ngp,3), &
        S % TmpVec(ngp), S % TmpVec2(ngp), S % StreamVec(ngp,nd), S % TauVec(ngp), &
        S % CompRhoAtIpVec(ngp), S % PcoeffVec(ngp), S % GradPVec(ngp,3), &
        S % CondScalarVec(ngp), S % CondGvec(nd,3), STAT=allocstat, ERRMSG=errmsg )
    IF( allocstat /= 0 ) CALL Fatal('HeatSolver','Local storage allocation failed: '//TRIM(errmsg))

    S % ngp = ngp
    S % nd = nd
!------------------------------------------------------------------------------
  END SUBROUTINE VecScratchPrepare
!------------------------------------------------------------------------------


  ! Phase Change Model: resolves which of "Spatial 2" (DiffuseConvective-
  ! Anisotropic.F90's PhaseChange branch), "Spatial 1" (a nodal, numerically-
  ! differentiated -- or "Effective Heat Capacity"-overridden, optionally
  ! "Enthalpy Fraction"-weighted -- effective heat capacity; also what
  ! Spatial 2 itself falls back to on a near-isothermal element, where its
  ! own gradient ratio would be ill-conditioned), or "Temporal" (the same
  ! shape as Spatial 1, but a secant slope from the actual previous-timestep
  ! Enthalpy/Temperature instead of a small numerical perturbation -- itself
  ! falling back to Spatial 1's formula wherever a node's temperature hasn't
  ! moved since the last timestep) is active on this element, at Equation
  ! level first, then Material, matching HeatSolve.F90's own two-tier
  ! lookup, and computes this element's nodal inputs to it: either
  ! NodalEnthalpy/NodalTemp (Spatial 2 away from a near-isothermal element,
  ! for the caller to form a gradient ratio from) or FallbackCp (every other
  ! case, including Spatial 2's own near-isothermal fallback -- an
  ! interpolable per-node effective heat capacity). UseGradient tells the
  ! caller which of the two applies. Shared between LocalMatrixVec
  ! (PhaseChangeAddVec turns these into a TmpVec contribution) and
  ! LocalMatrix (PhaseChangeCL turns them into a per-Gauss-point CL) since
  ! the two are otherwise identical. PhaseMaterial needs the element's own
  ! Material list directly, legacy-style, since ListGetDerivValue/ListGetReal
  ! predate and bypass the ValueHandle_t system. OneHot is the one-node-at-
  ! a-time Basis vector used to fetch a truly nodal (not element-interpolated)
  ! value out of the ValueHandle_t machinery; sized nd (not n) since that is
  ! what ListGetElementReal expects as a Basis argument.
  !------------------------------------------------------------------------------
  SUBROUTINE PhaseChangeElementSetup( Element, n, nd, tid, DoPhaseChange, UseGradient, &
      NodalTemp, NodalEnthalpy, FallbackCp )
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n, nd, tid
    LOGICAL, INTENT(OUT) :: DoPhaseChange, UseGradient
    REAL(KIND=dp), INTENT(OUT) :: NodalTemp(n), NodalEnthalpy(n), FallbackCp(n)
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: PhaseMaterial
    LOGICAL :: PhaseSpatial2, PhaseSpatial1, PhaseTemporal, GotPhaseEq, GotPhaseMat, &
        FoundSpec, NeedSpatialOneFallback, FoundOverride, GotFraction, Found
    CHARACTER(LEN=MAX_NAME_LEN) :: PhaseModelStr
    REAL(KIND=dp) :: dT0, OneHot(nd)
    REAL(KIND=dp) :: NodalPrevTemp(n), NodalEnthalpyPrev(n), NodalRho(n), EnthFracNodal(n)
    INTEGER :: p, k
!------------------------------------------------------------------------------
    ASSOCIATE( &
        PhaseModelEq_h => PhaseModelEq_h(tid), PhaseModelMat_h => PhaseModelMat_h(tid), &
        Enthalpy_h => Enthalpy_h(tid), SpecEnthalpy_h => SpecEnthalpy_h(tid), &
        EnthRho_h => EnthRho_h(tid), EnthalpyPrev_h => EnthalpyPrev_h(tid), &
        SpecEnthalpyPrev_h => SpecEnthalpyPrev_h(tid), TempField_h => TempField_h(tid) )

    DoPhaseChange = .FALSE.
    UseGradient = .FALSE.

    PhaseSpatial2 = ListCompareElementString( PhaseModelEq_h,'spatial 2',Element,GotPhaseEq )
    IF( GotPhaseEq ) THEN
      PhaseModelStr = PhaseModelEq_h % CValue(1:PhaseModelEq_h % CValueLen)
    ELSE
      PhaseSpatial2 = ListCompareElementString( PhaseModelMat_h,'spatial 2',Element,GotPhaseMat )
      IF( GotPhaseMat ) PhaseModelStr = PhaseModelMat_h % CValue(1:PhaseModelMat_h % CValueLen)
    END IF

    PhaseSpatial1 = .FALSE.
    PhaseTemporal = .FALSE.
    IF( (GotPhaseEq .OR. GotPhaseMat) .AND. .NOT. PhaseSpatial2 ) THEN
      IF( PhaseModelStr == 'spatial 1' ) THEN
        PhaseSpatial1 = .TRUE.
      ELSE IF( PhaseModelStr == 'temporal' ) THEN
        PhaseTemporal = .TRUE.
      ELSE IF( PhaseModelStr /= 'none' ) THEN
        CALL Fatal(Caller,'Phase Change Model "'//TRIM(PhaseModelStr)// &
            '" is not recognized (valid values: "Spatial 2", "Spatial 1", '// &
            '"Temporal", "None")')
      END IF
    END IF

    IF( .NOT. ( PhaseSpatial2 .OR. PhaseSpatial1 .OR. PhaseTemporal ) ) RETURN
    DoPhaseChange = .TRUE.

    PhaseMaterial => GetMaterial( Element )

    ! Nodal temperature straight from the solved field, not a keyword.
    DO p=1,n
      k = TempField_h % Variable % Perm( Element % NodeIndexes(p) )
      IF( k > 0 ) THEN
        NodalTemp(p) = TempField_h % Variable % Values( TempField_h % Variable % Dofs*(k-1) + 1 )
      ELSE
        NodalTemp(p) = 0._dp
      END IF
    END DO

    IF( PhaseSpatial2 ) THEN
      IF( ListCheckPresent( PhaseMaterial,'Enthalpy Fraction' ) ) THEN
        CALL Warn(Caller,'"Enthalpy Fraction" is not treated by Phase Change Model "Spatial 2"')
      END IF

      ! Guard against an ill-conditioned (tiny-over-tiny) gradient ratio on a
      ! near-isothermal element (legacy's EffectiveHeatCapacity element-level
      ! MAXVAL-MINVAL check). Legacy falls back to the Spatial 1 formula
      ! there -- not an optional accuracy nicety: with no Initial Condition
      ! (Temperature = 0 everywhere), every element is exactly isothermal on
      ! the first nonlinear iteration, so this branch is what supplies the
      ! phase change contribution through the whole domain at startup.
      ! Matches legacy's own gap here: no "Effective Heat Capacity" override,
      ! no "Enthalpy Fraction" weighting (legacy's own Spatial 2 case doesn't
      ! check for either).
      UseGradient = ( MAXVAL(NodalTemp(1:n)) - MINVAL(NodalTemp(1:n)) > AEPS )

      IF( UseGradient ) THEN
        DO p=1,n
          OneHot = 0._dp
          OneHot(p) = 1._dp
          NodalEnthalpy(p) = ListGetElementReal( SpecEnthalpy_h, OneHot, Element, FoundSpec )
          IF( FoundSpec ) THEN
            NodalEnthalpy(p) = NodalEnthalpy(p) * ListGetElementReal( EnthRho_h, OneHot, Element, Found )
          ELSE
            NodalEnthalpy(p) = ListGetElementReal( Enthalpy_h, OneHot, Element, Found )
          END IF
        END DO
      ELSE
        dT0 = ListGetCReal( PhaseMaterial,'Enthalpy Temperature Differential',Found )
        IF(.NOT. Found ) dT0 = 1.0d-3

        IF( ListCheckPresent( PhaseMaterial,'Specific Enthalpy' ) ) THEN
          FallbackCp(1:n) = ListGetReal( PhaseMaterial,'Density',n,Element % NodeIndexes ) * &
              ListGetDerivValue( PhaseMaterial,'Specific Enthalpy',n,Element % NodeIndexes,dT0 )
        ELSE
          FallbackCp(1:n) = ListGetDerivValue( PhaseMaterial,'Enthalpy',n,Element % NodeIndexes,dT0 )
        END IF
      END IF

    ELSE
      ! PhaseSpatial1 .OR. PhaseTemporal
      NeedSpatialOneFallback = PhaseSpatial1

      IF( PhaseTemporal ) THEN
        ! Previous-timestep temperature, straight from the solved field's
        ! own history -- same field TempField_h already wraps.
        DO p=1,n
          k = TempField_h % Variable % Perm( Element % NodeIndexes(p) )
          IF( k > 0 .AND. ASSOCIATED( TempField_h % Variable % PrevValues ) ) THEN
            NodalPrevTemp(p) = TempField_h % Variable % PrevValues( &
                TempField_h % Variable % Dofs*(k-1) + 1, 1 )
          ELSE
            NodalPrevTemp(p) = NodalTemp(p)
          END IF
        END DO

        ! Legacy falls back to the Spatial 1 formula wherever a node's
        ! temperature hasn't moved since the last timestep (the secant below
        ! would divide by ~zero there).
        NeedSpatialOneFallback = ANY( ABS(NodalTemp(1:n)-NodalPrevTemp(1:n)) < AEPS )
      END IF

      IF( NeedSpatialOneFallback ) THEN
        dT0 = ListGetCReal( PhaseMaterial,'Enthalpy Temperature Differential',Found )
        IF(.NOT. Found ) dT0 = 1.0d-3

        FallbackCp(1:n) = ListGetReal( PhaseMaterial,'Effective Heat Capacity', &
            n,Element % NodeIndexes,FoundOverride )
        IF(.NOT. FoundOverride ) THEN
          IF( ListCheckPresent( PhaseMaterial,'Specific Enthalpy' ) ) THEN
            FallbackCp(1:n) = ListGetReal( PhaseMaterial,'Density',n,Element % NodeIndexes ) * &
                ListGetDerivValue( PhaseMaterial,'Specific Enthalpy',n,Element % NodeIndexes,dT0 )
          ELSE
            FallbackCp(1:n) = ListGetDerivValue( PhaseMaterial,'Enthalpy',n,Element % NodeIndexes,dT0 )
          END IF
        END IF
      ELSE
        ! Temporal proper: a secant slope using the actual previous-timestep
        ! Enthalpy/Temperature (tstep=-1 threads through ListGetElementReal/
        ! VarsToValuesOnNodes in Lists.F90 to the driving Temperature
        ! variable's own PrevValues) instead of a small numerical
        ! perturbation. Density is this element's current-timestep nodal
        ! density -- matches legacy: fetched once and multiplying the
        ! finished difference, not each term separately (legacy fetches it
        ! before ever swapping to the previous temperature).
        DO p=1,n
          OneHot = 0._dp
          OneHot(p) = 1._dp
          NodalEnthalpy(p) = ListGetElementReal( SpecEnthalpy_h, OneHot, Element, FoundSpec )
          IF( FoundSpec ) THEN
            NodalEnthalpyPrev(p) = ListGetElementReal( SpecEnthalpyPrev_h, OneHot, Element, Found, tstep=-1 )
            NodalRho(p) = ListGetElementReal( EnthRho_h, OneHot, Element, Found )
          ELSE
            NodalEnthalpy(p) = ListGetElementReal( Enthalpy_h, OneHot, Element, Found )
            NodalEnthalpyPrev(p) = ListGetElementReal( EnthalpyPrev_h, OneHot, Element, Found, tstep=-1 )
          END IF
        END DO

        FallbackCp(1:n) = ( NodalEnthalpy(1:n) - NodalEnthalpyPrev(1:n) ) / &
            ( NodalTemp(1:n) - NodalPrevTemp(1:n) )
        IF( FoundSpec ) FallbackCp(1:n) = FallbackCp(1:n) * NodalRho(1:n)
      END IF

      EnthFracNodal(1:n) = ListGetReal( PhaseMaterial,'Enthalpy Fraction',n,Element % NodeIndexes,GotFraction )
      IF( GotFraction ) FallbackCp(1:n) = FallbackCp(1:n) * EnthFracNodal(1:n)
    END IF

    END ASSOCIATE
!------------------------------------------------------------------------------
  END SUBROUTINE PhaseChangeElementSetup
!------------------------------------------------------------------------------


  ! Turns PhaseChangeElementSetup's per-element output into a per-Gauss-
  ! point-vector contribution, added into TmpVec: either Spatial 2's own
  ! CL = sqrt(|grad Enthalpy|^2/|grad Temperature|^2) latent-heat
  ! capacitance (UseGradient), or an interpolated FallbackCp (every other
  ! case). EnthGradSq/TempGradSq accumulate |grad Enthalpy|^2 and
  ! |grad Temperature|^2 per Gauss point (GradAccum is scratch for one
  ! dimension's gradient component at a time). LocalMatrix's scalar
  ! equivalent is PhaseChangeCL.
  !------------------------------------------------------------------------------
  SUBROUTINE PhaseChangeAddVec( ngp, n, dim, Basis, dBasisdx, UseGradient, &
      NodalTemp, NodalEnthalpy, FallbackCp, TmpVec )
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ngp, n, dim
    REAL(KIND=dp), INTENT(IN) :: Basis(:,:), dBasisdx(:,:,:)
    LOGICAL, INTENT(IN) :: UseGradient
    REAL(KIND=dp), INTENT(IN) :: NodalTemp(n), NodalEnthalpy(n), FallbackCp(n)
    REAL(KIND=dp), INTENT(INOUT) :: TmpVec(:)
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: EnthGradSq(ngp), TempGradSq(ngp), GradAccum(ngp)
    INTEGER :: i, p
!------------------------------------------------------------------------------
    IF( UseGradient ) THEN
      EnthGradSq(1:ngp) = 0._dp
      TempGradSq(1:ngp) = 0._dp
      DO i=1,dim
        GradAccum(1:ngp) = 0._dp
        DO p=1,n
          GradAccum(1:ngp) = GradAccum(1:ngp) + NodalEnthalpy(p) * dBasisdx(1:ngp,p,i)
        END DO
        EnthGradSq(1:ngp) = EnthGradSq(1:ngp) + GradAccum(1:ngp)**2

        GradAccum(1:ngp) = 0._dp
        DO p=1,n
          GradAccum(1:ngp) = GradAccum(1:ngp) + NodalTemp(p) * dBasisdx(1:ngp,p,i)
        END DO
        TempGradSq(1:ngp) = TempGradSq(1:ngp) + GradAccum(1:ngp)**2
      END DO

      WHERE( TempGradSq(1:ngp) > TINY(1._dp) )
        TmpVec(1:ngp) = TmpVec(1:ngp) + SQRT( EnthGradSq(1:ngp) / TempGradSq(1:ngp) )
      END WHERE
    ELSE
      TmpVec(1:ngp) = TmpVec(1:ngp) + MATMUL( Basis(1:ngp,1:n), FallbackCp(1:n) )
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE PhaseChangeAddVec
!------------------------------------------------------------------------------


  ! LocalMatrix's scalar equivalent of PhaseChangeAddVec: turns
  ! PhaseChangeElementSetup's per-element output into a single Gauss point's
  ! latent heat capacitance CL, to be added into that point's EffCp.
  !------------------------------------------------------------------------------
  FUNCTION PhaseChangeCL( n, dim, Basis, dBasisdx, UseGradient, NodalTemp, NodalEnthalpy, FallbackCp ) &
      RESULT( PhaseCL )
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n, dim
    REAL(KIND=dp), INTENT(IN) :: Basis(:), dBasisdx(:,:)
    LOGICAL, INTENT(IN) :: UseGradient
    REAL(KIND=dp), INTENT(IN) :: NodalTemp(n), NodalEnthalpy(n), FallbackCp(n)
    REAL(KIND=dp) :: PhaseCL
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: dEnth, dTemp
    INTEGER :: i
!------------------------------------------------------------------------------
    PhaseCL = 0._dp
    IF( UseGradient ) THEN
      dEnth = 0._dp
      dTemp = 0._dp
      DO i=1,dim
        dEnth = dEnth + SUM( NodalEnthalpy(1:n) * dBasisdx(1:n,i) )**2
        dTemp = dTemp + SUM( NodalTemp(1:n) * dBasisdx(1:n,i) )**2
      END DO
      IF( dTemp > TINY(dTemp) ) PhaseCL = SQRT( dEnth/dTemp )
    ELSE
      PhaseCL = SUM( FallbackCp(1:n) * Basis(1:n) )
    END IF
!------------------------------------------------------------------------------
  END FUNCTION PhaseChangeCL
!------------------------------------------------------------------------------


  ! We have a special type of velocity implemented that follows thin regions
  ! assuming that convection is aligned with the elements, and the elements
  ! are structural ones. Either 404 or 808 type of elements are ok as for now.
  !------------------------------------------------------------------------------
  FUNCTION CalculatePlateTangent(n,Nodes) RESULT ( PlateTan )
    INTEGER :: n
    TYPE(Nodes_t) :: Nodes
    REAL(KIND=dp) :: PlateTan(3)

    INTEGER, SAVE :: ActiveCoord = -1
    INTEGER :: i, sgn
    REAL(KIND=dp), POINTER :: x(:)
    REAL(KIND=dp) :: xmean

    IF( ActiveCoord < 1 ) THEN
      ActiveCoord = ListGetInteger( Params,'Active Coordinate',Found )
      IF(.NOT. Found ) THEN
        CALL Fatal('CalculatePlateTangent','Keyword "Draw Velocity" requires "Active Coordinate" to be given!')
      END IF
    END IF

    IF(ActiveCoord==1) THEN
      x => Nodes % x
    ELSE IF(ActiveCoord==2) THEN
      x => Nodes % y
    ELSE IF(ActiveCoord==3) THEN
      x => Nodes % z
    ELSE
      CALL Fatal('CalculatePlateTangent','"Active Coordinate" must be either 1, 2 or 3!')
    END IF

    IF( n /= 4 .AND. n /= 8 ) THEN
      CALL Warn('CalculatePlateTangent',&
          'Heuristics is well suited only for structural meshes: '//I2S(n))
    END IF

    xmean = SUM(x(1:n)) / n

    PlateTan = 0.0_dp
    DO i=1,n
      IF(x(i) > xmean ) THEN
        sgn = 1
      ELSE
        sgn = -1
      END IF
      PlateTan(1) = PlateTan(1) + sgn * Nodes % x(i)
      PlateTan(2) = PlateTan(2) + sgn * Nodes % y(i)
      PlateTan(3) = PlateTan(3) + sgn * Nodes % z(i)
    END DO

    PlateTan = PlateTan / SQRT( SUM( PlateTan**2 ) )

  END FUNCTION CalculatePlateTangent


!------------------------------------------------------------------------------
! Assembly of the matrix entries arising from the bulk elements. Not vectorized.
!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrix( Element, n, nd, nb, InitHandles )
!------------------------------------------------------------------------------
    USE Differentials, ONLY: JouleHeat, JouleHeatActive
    USE MaterialModels, ONLY: Incompressible, PerfectGas1, Thermal
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n, nd, nb
    TYPE(Element_t), POINTER :: Element
    LOGICAL, INTENT(INOUT) :: InitHandles
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(nd),dBasisdx(nd,nd)
    REAL(KIND=dp) :: MASS(nd,nd), STIFF(nd,nd), FORCE(nd)
    REAL(KIND=dp) :: weight, SourceAtIp, CpAtIp, RhoAtIp, CondAtIp, DetJ, A, VeloAtIp(3), MeshVeloAtIp(3)
    REAL(KIND=dp) :: PerfRateAtIp, PerfDensAtIp, PerfCpAtIp, PerfRefTempAtIp, PerfCoeff
    REAL(KIND=dp) :: PlateTangent(3), PlateSpeed
    REAL(KIND=dp), POINTER :: CondTensor(:,:)
    REAL(KIND=dp) :: CondG(nd,3)
    LOGICAL :: Stat,Found,ConvComp,ConvConst
    INTEGER :: i,j,t,p,q,k,CondRank,tid
    ! Compressibility Model work: see the matching comment in LocalMatrixVec.
    ! NodalPressure/GradP support the reversible pressure-work source term;
    ! the flow solution's pressure is a solved field, not a keyword, so its
    ! nodal values come straight from the variable rather than a handle.
    INTEGER :: CompressModel
    REAL(KIND=dp) :: SpecHeatRatio, ReferencePressure, TemperatureAtIp, &
        RefTempAtIp, HeatExpAtIp, PressAtIp, PrevPressAtIp, Pcoeff, &
        NodalPressure(n), GradP(3)
    CHARACTER(LEN=MAX_NAME_LEN) :: str
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes
    ! SUPG (equal-order) stabilization work: StreamVec(p), the streamline
    ! weighted test/trial "basis" rho*cp*(velo.grad basis_p) at this
    ! integration point -- see the matching comment in LocalMatrixVec, whose
    ! ConvVec/StreamVec split this mirrors. Tau is the Franca et al.
    ! stabilization parameter.
    REAL(KIND=dp) :: StreamVec(nd), Tau, hK, mK, VNorm, CondScalar, JouleH, HTMultAtIp
    LOGICAL :: HTMultFound, JouleOn
    ! Phase Change Model: PhaseChangeElementSetup (shared with LocalMatrixVec)
    ! resolves which model is active and this element's nodal Enthalpy/
    ! Temperature/FallbackCp once, before the Gauss loop; PhaseChangeCL turns
    ! those into a per-Gauss-point latent heat capacitance CL. EffCp replaces
    ! the CpAtIp*RhoAtIp product everywhere it previously appeared, so that
    ! CL (added to EffCp once, right after CpAtIp is fetched) reaches the
    ! convection, SUPG and mass terms alike -- the scalar-path equivalent of
    ! TmpVec's dual CT/C1 role in LocalMatrixVec.
    REAL(KIND=dp) :: EffCp, PhaseCL, NodalEnthalpy(n), NodalTemp(n), FallbackCp(n)
    LOGICAL :: DoPhaseChange, UseGradient
    ! Handles live in parent scope as thread-indexed arrays; see ASSOCIATE below.
!------------------------------------------------------------------------------

    tid = 1
    !$ tid = omp_get_thread_num() + 1

    ASSOCIATE( &
        Source_h      => Source_h(tid),       Cond_h        => Cond_h(tid),          &
        Cp_h          => Cp_h(tid),           Rho_h         => Rho_h(tid),           &
        ConvFlag_h    => ConvFlag_h(tid),     ConvVelo_h    => LM_ConvVelo_h(tid),   &
        PlateSpeed_h  => PlateSpeed_h(tid),   PerfRate_h    => PerfRate_h(tid),       &
        PerfDens_h    => PerfDens_h(tid),     PerfCp_h      => PerfCp_h(tid),         &
        PerfRefTemp_h => PerfRefTemp_h(tid),  VolSource_h   => VolSource_h(tid),      &
        OrigMesh_h    => OrigMesh_h(tid),     ConvField_h   => ConvField_h(tid),      &
        HTMult_h      => HTMult_h(tid),       CompressModel_h => CompressModel_h(tid), &
        SpecHeatRatio_h => SpecHeatRatio_h(tid), RefTemp_h   => RefTemp_h(tid),       &
        HeatExpCoeff_h => HeatExpCoeff_h(tid), RefPressure_h => RefPressure_h(tid),   &
        TempField_h   => TempField_h(tid),    PrevFlowField_h => PrevFlowField_h(tid), &
        PressureField_h => PressureField_h(tid), MeshVeloField_h => MeshVeloField_h(tid), &
        PhaseModelEq_h => PhaseModelEq_h(tid), PhaseModelMat_h => PhaseModelMat_h(tid), &
        Enthalpy_h => Enthalpy_h(tid), SpecEnthalpy_h => SpecEnthalpy_h(tid), &
        EnthRho_h => EnthRho_h(tid), EnthalpyPrev_h => EnthalpyPrev_h(tid), &
        SpecEnthalpyPrev_h => SpecEnthalpyPrev_h(tid) )

    ! This InitHandles flag might be false on threaded 1st call
    IF( InitHandles ) THEN
      CALL ListInitElementKeyword( Source_h,'Body Force','Heat Source')
      CALL ListInitElementKeyword( VolSource_h,'Body Force','Volumetric Heat Source')
      CALL ListInitElementKeyword( Cond_h,'Material','Heat Conductivity')
      CALL ListInitElementKeyword( Cp_h,'Material','Heat Capacity')
      CALL ListInitElementKeyword( Rho_h,'Material','Density')
      CALL ListInitElementKeyword( HTMult_h,'Material','Heat Transfer Multiplier')
      CALL ListInitElementKeyword( CompressModel_h,'Material','Compressibility Model')
      CALL ListInitElementKeyword( SpecHeatRatio_h,'Material','Specific Heat Ratio')
      CALL ListInitElementKeyword( RefTemp_h,'Material','Reference Temperature')
      CALL ListInitElementKeyword( HeatExpCoeff_h,'Material','Heat Expansion Coefficient')
      CALL ListInitElementKeyword( RefPressure_h,'Material','Reference Pressure')

      CALL ListInitElementKeyword( ConvFlag_h,'Equation','Convection')

      CALL ListInitElementKeyword( ConvVelo_h,'Material','Convection Velocity',InitVec3D=.TRUE.)
      CALL ListInitElementKeyword( PlateSpeed_h,'Material','Draw Velocity')

      ! GetStringThreadSafe, not GetString: see the matching comment in
      ! LocalMatrixVec.
      CALL GetStringThreadSafe( Params, 'Temperature Convection Field', str, Found )
      IF(.NOT. Found ) str = 'Flow Solution'
      CALL ListInitElementVariable( ConvField_h, str )
      CALL ListInitElementVariable( PrevFlowField_h, str, tStep=-1 )
      CALL ListInitElementVariable( PressureField_h, str )
      CALL ListInitElementVariable( TempField_h, UVariable=Solver % Variable )

      ! ALE: see the matching comment in LocalMatrixVec.
      CALL ListInitElementVariable( MeshVeloField_h, 'Mesh Velocity' )

      CALL ListInitElementKeyword( PerfRate_h,'Body Force','Perfusion Rate')
      CALL ListInitElementKeyword( PerfDens_h,'Body Force','Perfusion Density')
      CALL ListInitElementKeyword( PerfRefTemp_h,'Body Force','Perfusion Reference Temperature')
      CALL ListInitElementKeyword( PerfCp_h,'Body Force','Perfusion Heat Capacity')

      CALL ListInitElementKeyword( OrigMesh_h,'Equation','Convection Original Mesh')

      ! Phase Change Model "Spatial 2" -- see the matching comment in
      ! LocalMatrixVec.
      CALL ListInitElementKeyword( PhaseModelEq_h,'Equation','Phase Change Model')
      CALL ListInitElementKeyword( PhaseModelMat_h,'Material','Phase Change Model')
      CALL ListInitElementKeyword( Enthalpy_h,'Material','Enthalpy')
      CALL ListInitElementKeyword( SpecEnthalpy_h,'Material','Specific Enthalpy')
      CALL ListInitElementKeyword( EnthRho_h,'Material','Density')
      CALL ListInitElementKeyword( EnthalpyPrev_h,'Material','Enthalpy')
      CALL ListInitElementKeyword( SpecEnthalpyPrev_h,'Material','Specific Enthalpy')

      InitHandles = .FALSE.
    END IF

    IF( UseLocalMatrixCopy( Solver, Element % ElementIndex ) ) GOTO 20

    IP = GaussPointsAdapt( Element )
    IF( Element % ElementIndex == 1 ) THEN
      CALL Info(Caller,'Number of 1st integration points: '//I2S(IP % n), Level=10)
    END IF

    IF( ListGetElementLogical( OrigMesh_h ) ) THEN
      CALL GetElementNodesOrig( Nodes, UElement=Element )
    ELSE
      CALL GetElementNodes( Nodes, UElement=Element )
    END IF

    ! Initialize
    MASS  = 0._dp
    STIFF = 0._dp
    FORCE = 0._dp

    ConvConst = ListCompareElementString( ConvFlag_h,'constant',Element, Found )
    ConvComp = ListCompareElementString( ConvFlag_h,'computed',Element, Found )

    HTMultFound = .FALSE.
    JouleOn = JouleHeatActive( Element )

    ! Phase Change Model: determined once per element, not per Gauss point --
    ! see PhaseChangeElementSetup (shared with LocalMatrixVec) for the full
    ! derivation. UseGradient selects Spatial 2's own per-Gauss-point
    ! gradient-ratio formula in PhaseChangeCL below; whenever it is false
    ! (Spatial 1 or Temporal, or Spatial 2 on a near-isothermal element),
    ! FallbackCp (precomputed here, interpolated per Gauss point below) is
    ! used instead.
    DoPhaseChange = .FALSE.
    UseGradient = .FALSE.
    IF( ConvConst .OR. ConvComp .OR. Transient ) THEN
      CALL PhaseChangeElementSetup( Element, n, nd, tid, DoPhaseChange, UseGradient, &
          NodalTemp, NodalEnthalpy, FallbackCp )
    END IF

    DO t=1,IP % n
      ! Basis function values & derivatives at the integration point:
      !--------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
          IP % W(t), detJ, Basis, dBasisdx )
      Weight = IP % s(t) * DetJ

      ! Evaluated once per element (at the 1st integration point), since
      ! this multiplier scales the whole local system after the loop --
      ! see the matching comment and application in LocalMatrixVec.
      IF( t == 1 ) THEN
        HTMultAtIp = ListGetElementReal( HTMult_h, Basis, Element, HTMultFound )
      END IF

      IF ( AxiSymmetric ) THEN
        Weight = Weight * SUM( Nodes % x(1:n)*Basis(1:n) )
      END IF

      RhoAtIp = ListGetElementReal( Rho_h, Basis, Element, Found )

      ! Compressibility Model: override density -- see the matching
      ! comment in LocalMatrixVec.
      CompressModel = Incompressible
      IF( ListCompareElementString( CompressModel_h,'perfect gas',Element,Found ) .OR. &
          ListCompareElementString( CompressModel_h,'perfect gas equation 1',Element,Found ) ) THEN
        CompressModel = PerfectGas1
      ELSE IF( ListCompareElementString( CompressModel_h,'thermal',Element,Found ) ) THEN
        CompressModel = Thermal
      ELSE IF( ListCompareElementString( CompressModel_h,'user defined',Element,Found ) ) THEN
        CALL Fatal(Caller,'Compressibility Model "User Defined" is not implemented in HeatSolveVec')
      END IF

      IF( CompressModel == Thermal ) THEN
        TemperatureAtIp = ListGetElementScalarSolution( TempField_h, Basis, Element )
        RefTempAtIp = ListGetElementReal( RefTemp_h, Basis, Element, Found )
        HeatExpAtIp = ListGetElementReal( HeatExpCoeff_h, Basis, Element, Found )
        RhoAtIp = RhoAtIp * ( 1._dp - HeatExpAtIp * ( TemperatureAtIp - RefTempAtIp ) )
      ELSE IF( CompressModel == PerfectGas1 ) THEN
        IF( .NOT. ConvComp ) THEN
          CALL Fatal(Caller,'Compressibility Model "Perfect Gas" requires computed convection')
        END IF
        SpecHeatRatio = ListGetElementReal( SpecHeatRatio_h, Basis, Element, Found )
        IF(.NOT. Found ) SpecHeatRatio = 5._dp/3._dp
        ReferencePressure = ListGetElementReal( RefPressure_h, Basis, Element, Found )
        IF(.NOT. Found ) ReferencePressure = 0._dp
        TemperatureAtIp = ListGetElementScalarSolution( TempField_h, Basis, Element )
        PressAtIp = ListGetElementScalarSolution( PressureField_h, Basis, Element, dof=dim+1 )
        CpAtIp = ListGetElementReal( Cp_h, Basis, Element, Found )
        RhoAtIp = ( PressAtIp + ReferencePressure ) / &
            ( (SpecHeatRatio-1._dp)/SpecHeatRatio * CpAtIp * TemperatureAtIp )
      END IF

      ! diffusion term (D*grad(u),grad(v)):
      ! -----------------------------------
      CondAtIp = ListGetElementReal( Cond_h, Basis, Element, Found, &
         GaussPoint = t, Rdim = CondRank, Rtensor = CondTensor )
      IF(.NOT. Found ) THEN
        CALL Fatal(Caller,'Required keyword: '//TRIM(Cond_h % Name))
      END IF

      IF( CondRank == 0 ) THEN
        STIFF(1:nd,1:nd) = STIFF(1:nd,1:nd) + Weight * &
            CondAtIp * MATMUL( dBasisdx(1:nd,:), TRANSPOSE( dBasisdx(1:nd,:) ) )
      ELSE
        IF( CondRank /= 1 ) CALL GradDotTensor( nd, dim, dBasisdx, CondTensor, CondG )
        DO p=1,nd
          DO q=1,nd
            A = 0.0_dp
            IF( CondRank == 1 ) THEN
              DO i=1,dim
                A = A + CondTensor(i,1) * dBasisdx(p,i) * dBasisdx(q,i)
              END DO
            ELSE
              DO j=1,dim
                A = A + CondG(p,j) * dBasisdx(q,j)
              END DO
            END IF
            STIFF(p,q) = STIFF(p,q) + Weight * A
          END DO
        END DO
      END IF

      IF( ConvConst .OR. ConvComp .OR. Transient ) THEN
        CpAtIp = ListGetElementReal( Cp_h, Basis, Element, Found )

        ! Phase Change: PhaseChangeCL turns the setup above the Gauss loop
        ! into this point's latent heat capacitance CL -- see that function
        ! for the derivation. Kept as its own PhaseCL (rather than folded
        ! silently into EffCp) because the Time derivative term below
        ! re-fetches CpAtIp/RhoAtIp independently (its own local product,
        ! not this EffCp) -- PhaseCL is added to both separately so this
        ! addition does not depend on, or change, that block's own density.
        PhaseCL = 0._dp
        IF( DoPhaseChange ) THEN
          PhaseCL = PhaseChangeCL( n, dim, Basis, dBasisdx, UseGradient, NodalTemp, NodalEnthalpy, FallbackCp )
        END IF

        EffCp = CpAtIp * RhoAtIp + PhaseCL
      END IF

      IF( ConvConst .OR. ConvComp ) THEN
        IF( ConvConst ) THEN
          PlateSpeed = ListGetElementReal( PlateSpeed_h, Basis, Element, Found )
          IF( Found ) THEN
            IF(t==1) PlateTangent = CalculatePlateTangent(n,Nodes)
            VeloAtIp = PlateTangent * PlateSpeed
          ELSE
            VeloAtIp = ListGetElementReal3D( ConvVelo_h, Basis, Element )
          END IF
        ELSE
          VeloAtIp = ListGetElementVectorSolution( ConvField_h, Basis, Element, dofs = dim )
        END IF

        ! ALE: see the matching comment in LocalMatrixVec.
        MeshVeloAtIp = ListGetElementVectorSolution( MeshVeloField_h, Basis, Element, Found = Found, dofs = dim )
        IF( Found ) VeloAtIp(1:dim) = VeloAtIp(1:dim) - MeshVeloAtIp(1:dim)

        ! advection term (C*grad(u),v)
        ! -----------------------------------
        DO p=1,nd
          DO q=1,nd
            STIFF (p,q) = STIFF(p,q) + Weight * &
                EffCp * SUM(VeloAtIp(1:dim)*dBasisdx(q,1:dim)) * Basis(p)
          END DO
        END DO

        ! Compressibility Model, continued: the reversible pressure-work
        ! source term Force += Pcoeff*(dp/dt + u.grad p) -- see the
        ! matching comment in LocalMatrixVec.
        IF( ConvComp .AND. CompressModel /= Incompressible ) THEN
          IF( CompressModel == PerfectGas1 ) THEN
            Pcoeff = 1._dp
          ELSE
            Pcoeff = TemperatureAtIp * HeatExpAtIp / &
                ( 1._dp - HeatExpAtIp * ( TemperatureAtIp - RefTempAtIp ) )
          END IF

          PressAtIp = ListGetElementScalarSolution( ConvField_h, Basis, Element, dof=dim+1 )

          IF( Transient ) THEN
            PrevPressAtIp = ListGetElementScalarSolution( PrevFlowField_h, Basis, Element, dof=dim+1 )
            FORCE(1:nd) = FORCE(1:nd) + Weight * Pcoeff * ( PressAtIp - PrevPressAtIp ) / dt * Basis(1:nd)
          END IF

          ! grad(p): the flow solution's pressure is a solved field, not a
          ! keyword, so its nodal values come straight from the variable.
          DO p=1,n
            k = ConvField_h % Variable % Perm( Element % NodeIndexes(p) )
            IF( k > 0 ) THEN
              NodalPressure(p) = ConvField_h % Variable % Values( ConvField_h % Variable % Dofs*(k-1) + dim + 1 )
            ELSE
              NodalPressure(p) = 0._dp
            END IF
          END DO

          GradP = 0._dp
          DO i=1,dim
            GradP(i) = SUM( NodalPressure(1:n) * dBasisdx(1:n,i) )
          END DO

          FORCE(1:nd) = FORCE(1:nd) + Weight * Pcoeff * SUM( VeloAtIp(1:dim) * GradP(1:dim) ) * Basis(1:nd)
        END IF

        ! SUPG (equal-order) stabilization: adds tau*(rho*cp*v.grad u,
        ! rho*cp*v.grad v) to the standard Galerkin convection term above, and
        ! the matching streamline-weighted mass/load terms further below. Same
        ! Franca et al. tau legacy HeatSolve's "Stabilize" uses
        ! (DiffuseConvectiveAnisotropic.F90).
        ! CondScalar mirrors that routine's own C2(1,1): the
        ! isotropic component even when the conductivity is a full tensor.
        IF( Stabilize ) THEN
          IF( CondRank == 0 ) THEN
            CondScalar = CondAtIp
          ELSE
            CondScalar = CondTensor(1,1)
          END IF

          hK = Element % hK
          mK = Element % StabilizationMK
          VNorm = SQRT( SUM( VeloAtIp(1:dim)**2 ) )

          IF( VNorm > 0._dp .AND. CondScalar /= 0._dp ) THEN
            Tau = MIN( 1._dp, mK*hK*EffCp*VNorm / (2._dp*ABS(CondScalar)) )
            Tau = hK * Tau / ( 2._dp * EffCp * VNorm )
          ELSE
            Tau = 0._dp
          END IF

          DO p=1,nd
            StreamVec(p) = EffCp * SUM( VeloAtIp(1:dim) * dBasisdx(p,1:dim) )
          END DO

          DO p=1,nd
            DO q=1,nd
              STIFF(p,q) = STIFF(p,q) + Weight * Tau * StreamVec(q) * StreamVec(p)
            END DO
          END DO
        END IF
      END IF

      ! reaction term (R*u,v) - perfusion
      ! -----------------------------------
      PerfRateAtIp = ListGetElementReal( PerfRate_h, Basis, Element, Found )
      IF( Found ) THEN
        PerfDensAtIp = ListGetElementReal( PerfDens_h, Basis, Element, Found )
        PerfCpAtIp = ListGetElementReal( PerfCp_h, Basis, Element, Found )
        PerfRefTempAtIp = ListGetElementReal( PerfRefTemp_h, Basis, Element, Found )
        PerfCoeff = PerfRateAtIp * PerfDensAtIp * PerfCpAtIp
        DO p=1,nd
          DO q=1,nd
            STIFF(p,q) = STIFF(p,q) + Weight * PerfCoeff
          END DO
        END DO
        FORCE(1:nd) = FORCE(1:nd) + Weight * PerfCoeff * PerfRefTempAtIp * Basis(1:nd)
      END IF

      ! Time derivative term
      ! -----------------------------------
      ! EffCp (Cp*Rho, with Rho already carrying any Compressibility Model
      ! override, plus PhaseCL) is the same quantity the convection/
      ! stabilization terms above use -- re-fetching plain Cp_h/Rho_h here
      ! would silently drop that override for the mass matrix (and for the
      ! "Heat Source" FORCE term below, which also relies on RhoAtIp still
      ! holding the overridden value), diverging from LocalMatrixVec's TmpVec,
      ! which is never un-overridden this way.
      IF( Transient ) THEN
        DO p=1,nd
          MASS(p,1:nd) = MASS(p,1:nd) + Weight * EffCp * Basis(p) * Basis(1:nd)
        END DO

        IF( Stabilize .AND. ( ConvConst .OR. ConvComp ) ) THEN
          DO p=1,nd
            MASS(p,1:nd) = MASS(p,1:nd) + Weight * Tau * &
                  EffCp * Basis(1:nd) * StreamVec(p)
          END DO
        END IF
      END IF

      SourceAtIP = ListGetElementReal( VolSource_h, Basis, Element, Found )
      IF( Found ) THEN
        FORCE(1:nd) = FORCE(1:nd) + Weight * SourceAtIP * Basis(1:nd)
        IF( Stabilize .AND. ( ConvConst .OR. ConvComp ) ) THEN
          FORCE(1:nd) = FORCE(1:nd) + Weight * Tau * SourceAtIP * StreamVec(1:nd)
        END IF
      ELSE
        SourceAtIP = ListGetElementReal( Source_h, Basis, Element, Found )
        IF( Found ) THEN
          FORCE(1:nd) = FORCE(1:nd) + Weight * SourceAtIP * RhoAtIp * Basis(1:nd)
          IF( Stabilize .AND. ( ConvConst .OR. ConvComp ) ) THEN
            FORCE(1:nd) = FORCE(1:nd) + Weight * Tau * SourceAtIP * RhoAtIp * StreamVec(1:nd)
          END IF
        END IF
      END IF

      ! Joule heating from a coupled electric/magnetic solver -- see the
      ! matching comment in LocalMatrixVec. JouleHeat() does its own
      ! ElementInfo call internally, so skip it unless this element's body
      ! force sets "Joule Heat".
      IF( JouleOn ) THEN
        JouleH = JouleHeat( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), n )
        IF( JouleH /= 0._dp ) THEN
          FORCE(1:nd) = FORCE(1:nd) + Weight * JouleH * Basis(1:nd)
        END IF
      END IF
    END DO

    ! The heat equation may have lower dimensional elements active also.
    ! For example, heat transfer through a pipe could be expressed by 1d
    ! elements. Then the multiplier should be the area of the pipe when
    ! included in a 3D mesh. Applied to the whole local system, as in
    ! HeatSolve.F90.
    IF( HTMultFound ) THEN
      MASS  = HTMultAtIp * MASS
      STIFF = HTMultAtIp * STIFF
      FORCE = HTMultAtIp * FORCE
    END IF

    ! See the matching comment in LocalMatrixVec: a condensed bubble's own
    ! value from the previous timestep is not in the global solution vector,
    ! so Nb switches Default1stOrderTime to the path that forms the time
    ! derivative over the full bubble-augmented block and eliminates the
    ! bubble rows/columns itself -- no separate CondensateP call follows here.
    IF( Transient .AND. nb > 0 .AND. .NOT. Solver % GlobalBubbles ) THEN
      CALL DebugDumpCondensate( 'Std', Element, nd, nb, STIFF, FORCE )
      CALL Default1stOrderTime( MASS, STIFF, FORCE, UElement=Element, Nb=nb )
    ELSE
      IF(Transient) CALL Default1stOrderTime(MASS,STIFF,FORCE,UElement=Element)
      CALL DebugDumpCondensate( 'Std', Element, nd, nb, STIFF, FORCE )
      CALL CondensateP( nd-nb, nb, STIFF, FORCE )
    END IF

20  CALL DefaultUpdateEquations(STIFF,FORCE,UElement=Element,VecAssembly=VecAsm)

    END ASSOCIATE
!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrix
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
! Compute the fraction to be assembled. In serial case it is always one,
! in parallel case only true parents result to assembly, mixed parents gives
! assembly fraction of 1/2.
!------------------------------------------------------------------------------
  FUNCTION BCAssemblyFraction( Element ) RESULT ( AssFrac )
!------------------------------------------------------------------------------
    TYPE(Element_t), TARGET :: Element
    REAL(KIND=dp) :: AssFrac

    INTEGER :: NoParents, NoOwners

    IF( ParEnv % PEs > 1 ) THEN
      NoParents = 0; NoOwners = 0
      IF( ASSOCIATED( Element % BoundaryInfo ) ) THEN
        IF( ASSOCIATED( Element % BoundaryInfo % Left ) ) THEN
          NoParents = NoParents + 1
          IF ( Element % BoundaryInfo % Left % PartIndex == ParEnv % myPE ) NoOwners = NoOwners + 1
        END IF
        IF(  ASSOCIATED( Element % BoundaryInfo % Right ) ) THEN
          NoParents = NoParents + 1
          IF ( Element % BoundaryInfo % Right % PartIndex == ParEnv % myPE ) NoOwners = NoOwners + 1
        END IF
      END IF
      AssFrac = 1.0_dp * NoOwners / NoParents
    ELSE
      AssFrac = 1.0_dp
    END IF

  END FUNCTION BCAssemblyFraction
 !------------------------------------------------------------------------------


!------------------------------------------------------------------------------
! Assembly of the matrix entries arising from the Neumann and Robin conditions.
! Also farfield condition and idealized radiation are treated here.
!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixBC( Element, n, nd, nb, VecAsm, DiffuseGray, InitHandles )
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: n, nd, nb
    TYPE(Element_t), POINTER :: Element
    LOGICAL :: VecAsm, DiffuseGray
    LOGICAL, INTENT(INOUT) :: InitHandles
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: F,C,Weight, T0, &
        RadC, RadF, RadText, Text, Emis, AssFrac
    REAL(KIND=dp) :: Basis(nd),DetJ,Coord(3),Normal(3)
    REAL(KIND=dp) :: STIFF(nd,nd), FORCE(nd), ElemWeight(nd)
    REAL(KIND=dp) :: PhaseVel(3), PhaseLatentHeatAtIp, PhaseDensityAtIp
    LOGICAL :: Stat,Found,RobinBC,RadIdeal,RadDiffuse,TorBC,InfBC,PhaseChangeBC
    INTEGER :: t,p,q,Indexes(n)
    CHARACTER(LEN=MAX_NAME_LEN) :: NameStr
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(ValueList_t), POINTER :: BC

    INTEGER :: tid
    TYPE(Nodes_t) :: Nodes
    ! Handles live in parent scope as thread-indexed arrays; see ASSOCIATE below.
!------------------------------------------------------------------------------
    ! Set before any early RETURN below: on those paths this element does no
    ! diffuse gray assembly, and the caller's OMP-private DiffuseGray must not
    ! be read uninitialised.
    DiffuseGray = .FALSE.

    BC => GetBC(Element)
    IF (.NOT.ASSOCIATED(BC) ) RETURN

    tid = 1
    !$ tid = omp_get_thread_num() + 1

    ASSOCIATE( &
        HeatFlux_h   => HeatFlux_h(tid),   HeatTrans_h  => HeatTrans_h(tid),  &
        ExtTemp_h    => ExtTemp_h(tid),     Farfield_h   => Farfield_h(tid),   &
        RadFlag_h    => RadFlag_h(tid),     RadExtTemp_h => RadExtTemp_h(tid),  &
        EmisBC_h     => EmisBC_h(tid),      EmisMat_h    => EmisMat_h(tid),    &
        TorBC_h      => TorBC_h(tid),       Cond_h       => Cond_h(tid),      &
        InfBCFlag_h  => InfBCFlag_h(tid),   InfBCText_h  => InfBCText_h(tid), &
        PhaseChangeFlag_h => PhaseChangeFlag_h(tid), PhaseVel1_h => PhaseVel1_h(tid), &
        PhaseVel2_h  => PhaseVel2_h(tid),   PhaseVel3_h  => PhaseVel3_h(tid), &
        PhaseLatentHeat_h => PhaseLatentHeat_h(tid), PhaseDensity_h => PhaseDensity_h(tid) )

    IF( InitHandles ) THEN
      CALL ListInitElementKeyword( HeatFlux_h,'Boundary Condition','Heat Flux')
      CALL ListInitElementKeyword( HeatTrans_h,'Boundary Condition','Heat Transfer Coefficient')
      CALL ListInitElementKeyword( ExtTemp_h,'Boundary Condition','External Temperature')
      CALL ListInitElementKeyword( Farfield_h,'Boundary Condition','Farfield Temperature')
      CALL ListInitElementKeyword( RadFlag_h,'Boundary Condition','Radiation')
      CALL ListInitElementKeyword( RadExtTemp_h,'Boundary Condition','Radiation External Temperature')
      CALL ListInitElementKeyword( EmisBC_h,'Boundary Condition','Emissivity')
      CALL ListInitElementKeyword( EmisMat_h,'Material','Emissivity')
      CALL ListInitElementKeyword( TorBC_h,'Boundary Condition','Radiator BC')

      ! "Infinity BC <variable>[ Offset]", e.g. "Infinity BC Temperature": a
      ! far-field Robin condition whose conductance is derived from the
      ! parent element's own conductivity and the boundary's distance from
      ! the coordinate origin -- see HeatSolve.F90's AddHeatFluxBC and
      ! DiffuseConvectiveBoundary (DiffuseConvectiveAnisotropic.F90).
      CALL ListInitElementKeyword( Cond_h,'Material','Heat Conductivity')
      CALL ListInitElementKeyword( InfBCFlag_h,'Boundary Condition', &
          'Infinity BC '//TRIM(GetVarName(Solver % Variable)))
      CALL ListInitElementKeyword( InfBCText_h,'Boundary Condition', &
          'Infinity BC '//TRIM(GetVarName(Solver % Variable))//' Offset')

      ! "Phase Change" BC: the boundary between a pulled solid/liquid marks a
      ! moving Stefan interface, and this adds the latent-heat flux carried
      ! across it, -k dT/dn = rho*L*(v.n) -- matching HeatSolveLegacy's own
      ! "Phase Change" AddHeatFluxBC branch. "Phase Velocity 1/2/3" default to
      ! zero when absent, so a sif that only sets "Phase Change" to mark the
      ! interface for another solver (e.g. SteadyPhaseChange, which supplies
      ! its own "Heat Flux" via a real MeltingHeat procedure instead) adds no
      ! extra term here.
      CALL ListInitElementKeyword( PhaseChangeFlag_h,'Boundary Condition','Phase Change')
      CALL ListInitElementKeyword( PhaseVel1_h,'Boundary Condition','Phase Velocity 1')
      CALL ListInitElementKeyword( PhaseVel2_h,'Boundary Condition','Phase Velocity 2')
      CALL ListInitElementKeyword( PhaseVel3_h,'Boundary Condition','Phase Velocity 3')
      ! Density and Latent Heat should come from the same (solid or liquid)
      ! parent side; ListGetElementRealParent's left/right search order is
      ! only a heuristic (it remembers which side last succeeded), same as
      ! Cond_h/EmisMat_h above, not an exact same-side guarantee.
      CALL ListInitElementKeyword( PhaseLatentHeat_h,'Material','Latent Heat')
      CALL ListInitElementKeyword( PhaseDensity_h,'Material','Density')

      InitHandles = .FALSE.
    END IF

    ! In parallel if we have halo the same BC element may occur several times.
    ! Fetch here the fraction of the assembly to be accounted in this occurrence.
    AssFrac = BCAssemblyFraction(Element)
    IF( AssFrac < TINY( AssFrac ) ) RETURN

    CALL GetElementNodes( Nodes, UElement=Element )
    STIFF = 0._dp
    FORCE = 0._dp
    ElemWeight = 0._dp

    RadIdeal = ListCompareElementString( RadFlag_h,'idealized',Element, Found )
    RadDiffuse = ListCompareElementString( RadFlag_h,'diffuse gray',Element, Found )

    IF( DG ) THEN
      CALL DgRadiationIndexes(Element,n,Indexes,.FALSE.)
    END IF

    ! This routine does not do diffuse gray radiation.
    ! Pass on the information to the routine that does.
    DiffuseGray = RadDiffuse

    ! Numerical integration:
    !-----------------------
    IP = GaussPoints( Element )

    ! Is this a radiator BC?
    TorBC = ListGetElementLogical( TorBC_h, Element, Found = Found )
    TorBC = TorBC .AND. .NOT. DiffuseGray
    TorBC = TorBC .AND. Element % PartIndex == ParEnv % myPE

    ! Is this an "Infinity BC" (far-field Robin condition, Cartesian only)?
    InfBC = ListGetElementLogical( InfBCFlag_h, Element, Found = Found )
    IF( InfBC .AND. CurrentCoordinateSystem() /= Cartesian ) THEN
      CALL Fatal(Caller,'Infinity BC only implemented for the Cartesian case!')
    END IF

    ! Is this a moving solid/liquid (Stefan) interface?
    PhaseChangeBC = ListGetElementLogical( PhaseChangeFlag_h, Element, Found = Found )

    DO t=1,IP % n
      ! Basis function values & derivatives at the integration point:
      !--------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
              IP % W(t), detJ, Basis )

      Weight = IP % s(t) * DetJ

      IF ( AxiSymmetric ) THEN
        Weight = Weight * SUM( Nodes % x(1:n)*Basis(1:n) )
      END IF
      ElemWeight(1:nd) = ElemWeight(1:nd) + Weight * Basis(1:nd)

      ! Evaluate terms at the integration point:
      !------------------------------------------

      ! Given flux:
      ! -----------

      F = ListGetElementReal( HeatFlux_h, Basis, Element, Found )
      IF( TorBC ) THEN
        IF(ALLOCATED(Element % Boundaryinfo % Radiators)) THEN
          Found = .TRUE.
          F = F + SUM(RadiatorPowers*Element % BoundaryInfo % Radiators)
        END IF
      END IF

      ! Phase Change flux at a moving solid/liquid interface:
      ! -k dT/dn = rho*L*(v.n), matching HeatSolveLegacy's own "Phase Change"
      ! branch. Zero when "Phase Velocity 1/2/3" are absent (e.g. a sif that
      ! only sets "Phase Change" to mark the interface for another solver,
      ! such as SteadyPhaseChange, to read).
      IF( PhaseChangeBC ) THEN
        PhaseVel(1) = ListGetElementReal( PhaseVel1_h, Basis, Element, Found )
        PhaseVel(2) = ListGetElementReal( PhaseVel2_h, Basis, Element, Found )
        PhaseVel(3) = ListGetElementReal( PhaseVel3_h, Basis, Element, Found )
        PhaseLatentHeatAtIp = ListGetElementRealParent( PhaseLatentHeat_h, Basis, Element = Element, Found = Found )
        PhaseDensityAtIp = ListGetElementRealParent( PhaseDensity_h, Basis, Element = Element, Found = Found )
        Normal = NormalVector( Element, Nodes, IP % u(t), IP % v(t), .TRUE. )
        F = F + PhaseLatentHeatAtIp * PhaseDensityAtIp * SUM( Normal * PhaseVel )
        Found = .TRUE.
      END IF

      IF( Found ) THEN
        FORCE(1:nd) = FORCE(1:nd) + Weight * F * Basis(1:nd)
      END IF

      ! Robin condition (c*(T-T_0)):
      ! ---------------------------
      IF( InfBC ) THEN
        ! Far-field conductance Alpha = k_parent*(Coord.Normal)/(Coord.Coord),
        ! Force = Alpha*Text -- matches DiffuseConvectiveBoundary's OpenBC
        ! branch exactly (legacy HeatSolve.F90's "Infinity BC" condition).
        Text = ListGetElementReal( InfBCText_h, Basis, Element, Found )
        Coord(1) = SUM( Nodes % x(1:n)*Basis(1:n) )
        Coord(2) = SUM( Nodes % y(1:n)*Basis(1:n) )
        Coord(3) = SUM( Nodes % z(1:n)*Basis(1:n) )
        Normal = NormalVector( Element, Nodes, IP % u(t), IP % v(t), .TRUE. )
        C = ListGetElementRealParent( Cond_h, Basis, Element = Element, Found = Found ) * &
            SUM( Coord * Normal ) / SUM( Coord * Coord )
        RobinBC = .TRUE.
      ELSE
        Text = ListGetElementReal( Farfield_h, Basis, Element, RobinBC )
        IF( RobinBC ) THEN
          Coord(1) = SUM( Nodes % x(1:n)*Basis(1:n) )
          Coord(2) = SUM( Nodes % y(1:n)*Basis(1:n) )
          Coord(3) = SUM( Nodes % z(1:n)*Basis(1:n) )
          Normal = NormalVector( Element, Nodes, IP % u(t), IP % v(t), .TRUE. )
          C = SUM( Coord * Normal ) / SUM( Coord * Coord )
        ELSE
          C = ListGetElementReal( HeatTrans_h, Basis, Element, RobinBC )
          IF(RobinBC) Text = ListGetElementReal( ExtTemp_h, Basis, Element, Found )
        END IF
      END IF

      IF( RadIdeal ) THEN
        RadText = ListGetElementReal( RadExtTemp_h, Basis, Element, Found )
        IF(.NOT. Found ) THEN
          RadText = ListGetElementReal( ExtTemp_h, Basis, Element, Found )
        END IF

        Emis = ListGetElementRealParent( EmisMat_h, Basis, Element = Element, Found = Found )
        IF( .NOT. Found ) THEN
          Emis = ListGetElementReal( EmisBC_h, Basis, Element = Element, Found = Found )
        END IF
        IF(.NOT. Found ) THEN
          ! GetStringThreadSafe, not ListGetString directly: this runs inside
          ! LocalMatrixBC, called per-element from the threaded boundary loop.
          CALL GetStringThreadSafe(BC,'name', NameStr, Found)
          CALL Warn(Caller,'Emissivity should be available for radiating BC: '&
              //TRIM(NameStr))
          CYCLE
        END IF

        IF( DG ) THEN
          T0 = SUM( Basis(1:n) * Temperature(TempPerm(Indexes(1:n))))
        ELSE
          T0 = SUM( Basis(1:n) * Temperature(TempPerm(Element % NodeIndexes)))
        END IF

        IF( Newton ) THEN
          RadC = StefBoltz * Emis * 4*T0**3
          RadF = StefBoltz * Emis * (3*T0**4+RadText**4)
        ELSE
          RadC = Emis * StefBoltz * (T0**3 + &
              T0**2*RadText+T0*RadText**2 + RadText**3)
          RadF = RadC * RadText
        END IF
      ELSE
        RadC = 0; RadF=0;
      END IF

      IF( RobinBC .OR. RadIdeal) THEN
        DO p=1,nd
          DO q=1,nd
            STIFF(p,q) = STIFF(p,q) + Weight * ( C + RadC ) * Basis(q) * Basis(p)
          END DO
        END DO
        FORCE(1:nd) = FORCE(1:nd) + Weight * ( C * Text + RadF ) * Basis(1:nd)
      END IF

    END DO

    ! Calculate fluxes on-the-fly
#if 0
    IF( PostCalc ) THEN
      BLOCK
        INTEGER :: ElemPerm(27)
        ElemPerm(1:n) = PostFlux % Perm(Element % NodeIndexes)
        IF(ALL(ElemPerm(1:n) > 0 )) THEN
          PostWeight % Values(ElemPerm(1:n)) = PostWeight % Values(ElemPerm(1:n)) + ElemWeight(1:n)
          PostFlux % Values(ElemPerm(1:n)) = PostFlux % Values(ElemPerm(1:n)) + FORCE(1:n)
        END IF
      END BLOCK
    END IF
#endif

    IF( ABS(AssFrac-1.0_dp) > TINY( AssFrac ) ) THEN
      FORCE(1:nd) = AssFrac * FORCE(1:nd)
      STIFF(1:nd,1:nd) = AssFrac * STIFF(1:nd,1:nd)
    END IF

    IF( DG ) THEN
      CALL UpdateGlobalEquations( Solver % Matrix, STIFF, &
          Solver % Matrix % Rhs, FORCE, n, 1, TempPerm(Indexes(1:n)), UElement=Element)
    ELSE
      CALL DefaultUpdateEquations(STIFF,FORCE,UElement=Element,VecAssembly=VecAsm)
    END IF

    END ASSOCIATE
!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixBC
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
! To save some time tabulate the data needed for the diffuse gray radiation.
! Temps4 is the ^4 averaged temperature over elements.
!------------------------------------------------------------------------------
  SUBROUTINE TabulateBoundaryAverages( Mesh, Temps4, Emiss, Absorp, Reflect )
!------------------------------------------------------------------------------
     TYPE(Mesh_t) :: Mesh
     REAL(KIND=dp), ALLOCATABLE :: Temps4(:)
     REAL(KIND=dp), ALLOCATABLE, OPTIONAL :: Emiss(:), Absorp(:), Reflect(:)
 !------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: BC
     INTEGER :: bindex, nb, n, j, noactive
     INTEGER :: ElemInds(12)
     REAL(KIND=dp) :: NodalVal(12), NodalTemp(12)

     nb = Mesh % NumberOfBoundaryElements
     NoActive = 0

     DO j=1,nb
!      bindex = j + Mesh % NumberOfBulkElements
!      Element => Mesh % Elements(bindex)
       Element => GetBoundaryElement(j)

       BC => GetBC(Element)
       IF(.NOT. ASSOCIATED( BC ) ) CYCLE

       IF( ListGetString( BC,'Radiation',Found) /= 'diffuse gray' ) CYCLE
       NoActive = NoActive + 1

       IF(.NOT. ALLOCATED( Temps4 ) ) THEN
         ALLOCATE( Temps4(nb), Emiss(nb), Absorp(nb), Reflect(nb) )
         Temps4 = 0.0_dp
         Emiss = 0.0_dp
         Absorp = 0.0_dp
         Reflect = 0.0_dp
       END IF

       n = GetElementNOFNodes(Element)

       IF( DG ) THEN
         CALL DgRadiationIndexes(Element,n,ElemInds,.TRUE.)
         NodalTemp(1:n) = Temperature(TempPerm(ElemInds(1:n)))
       ELSE
         NodalTemp(1:n) = Temperature(TempPerm(Element % NodeIndexes))
       END IF
       Temps4(j) = SUM( NodalTemp(1:n)**4 ) / n

       IF( PRESENT( Emiss ) ) THEN
         NodalVal(1:n) = GetReal(BC,'Emissivity',Found)
         IF (Found) THEN
           Emiss(j) = SUM(NodalVal(1:n)) / n
           NodalVal(1:n) = GetReal(BC,'Absorptivity',Found)
           IF(Found) THEN
             Absorp(j) = SUM(NodalVal(1:n)) / n
           ELSE
             Absorp(j) = Emiss(j)
           END IF
           NodalVal(1:n) = GetReal(BC,'Reflectivity',Found)
           IF(Found) THEN
             Reflect(j) = SUM(NodalVal(1:n)) / n
           ELSE
             Reflect(j) = 1-Absorp(j)
           END IF
         ELSE IF( ASSOCIATED(Element % BoundaryInfo % Left) .OR. &
             ASSOCIATED(Element % BoundaryInfo % Right) ) THEN
           ! In parallel the radiosity model keeps parentless copies of the radiation
           ! elements of other partitions; their material data is not available here
           ! and not needed either (see ParallelSurfaceData in RadiationFactors).
           NodalVal(1:n) = GetParentMatProp('Emissivity',Element)
           Emiss(j) = SUM(NodalVal(1:n)) / n
           NodalVal(1:n) = GetParentMatProp('Absorptivity',Element, Found)
           IF(Found) THEN
             Absorp(j) = SUM(NodalVal(1:n)) / n
           ELSE
             Absorp(j) = Emiss(j)
           END IF
           NodalVal(1:n) = GetParentMatProp('Reflectivity',Element, Found)
           IF(Found) THEN
             Reflect(j) = SUM(NodalVal(1:n)) / n
           ELSE
             Reflect(j) = 1-Absorp(j)
           END IF
         END IF
       END IF
     END DO

   END SUBROUTINE TabulateBoundaryAverages
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
! Assembly of the matrix entries arising diffuse gray radiation. All the terms
! are treated here. This is a special routine since the view factors create
! additional connections to the matrix.
!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixDiffuseGray( Element, n, nd, nb )
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: n, nd, nb
    TYPE(Element_t), TARGET :: Element
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: T0,Text, Fj, &
        RadLoadAtIp, AngleFraction, Topen, Emis1, Abso1, Refl1, AssFrac, cNewton
    REAL(KIND=dp) :: Basis(nd),DetJ,Atext(12),Base(12),S,RadCoeffAtIP
    REAL(KIND=dp) :: STIFF(nd,nd), FORCE(nd), TempAtIp, Beta, Fact1, Fact2, EmisR
    REAL(KIND=dp), POINTER :: Fact(:)
    TYPE(Element_t), POINTER :: RadElement
    LOGICAL :: Stat,Found,BCOpen,Radiators
    INTEGER :: j,t,p,q,bindex,k,k1,k2,nf,nf_imp
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(ValueList_t), POINTER :: BC
    TYPE(Nodes_t) :: Nodes
    INTEGER, POINTER :: ElementList(:),pIndexes(:)
    REAL(KIND=dp), POINTER :: ForceVector(:)
    REAL(KIND=dp) :: NodalTemp(12)
    INTEGER, TARGET :: ElemInds(12),ElemInds2(12)

!------------------------------------------------------------------------------
    IF(Element % PartIndex /= ParEnv % myPE ) RETURN

    BC => GetBC(Element)
    IF (.NOT.ASSOCIATED(BC) ) RETURN

    ! The caller (LocalMatrixBC) only invokes this subroutine when it has
    ! already established RadDiffuse == .TRUE. for this same Element, via
    ! the thread-safe RadFlag_h handle + ListCompareElementString. Re-checking
    ! the same condition here via the raw ListGetString(BC,'Radiation',Found)
    ! was both redundant and, per the note above, the actual source of the
    ! threaded non-determinism — removed rather than replaced.

    AssFrac = BCAssemblyFraction(Element)
    IF( AssFrac < TINY( AssFrac ) ) RETURN

    CALL GetElementNodes( Nodes, UElement=Element)
    n = Element % TYPE % NumberOfNodes

    IF( .NOT. ASSOCIATED( Element % BoundaryInfo % RadiationFactors ) ) THEN
      CALL Fatal(Caller,'Radiation factors not calculated for boundary!')
    END IF

    Fact => Element % BoundaryInfo % RadiationFactors % Factors
    ElementList => Element % BoundaryInfo % RadiationFactors % Elements

    bindex = Element % ElementIndex - Solver % Mesh % NumberOfBulkElements
    nf = Element % BoundaryInfo % RadiationFactors % NumberOfFactors

    nf_imp = Element % BoundaryInfo % RadiationFactors % NumberOfImplicitFactors
    IF( nf_imp == 0 ) nf_imp = nf

    ! Temperature/TempPerm are shared, host-associated pointers already set
    ! once (serially) at the top of HeatSolver — reassigning them here again
    ! on every call, from every thread, is a race on the shared pointer
    ! descriptor itself (not just its target). ForceVector is a local
    ! variable in this subroutine, so assigning it is thread-safe.
    ForceVector => Solver % Matrix % rhs

    Emis1 = Emiss(bindex)
    Refl1 = Reflect(bindex)
    Abso1 = Absorp(bindex)

    IP = GaussPoints( Element )

    BCOpen = GetLogical( BC, 'Radiation Boundary Open', Found)
    IF( BCOpen ) THEN
      AngleFraction = SUM( Fact(1:nf) ) / Emis1
    ELSE
      AngleFraction = 1.0_dp
    END IF

    STIFF(1:n,1:n) = 0.0_dp
    FORCE(1:n) = 0.0_dp

    IF( DG ) THEN
      CALL DgRadiationIndexes(Element,n,ElemInds,.TRUE.)
      NodalTemp(1:n) = Temperature( TempPerm( ElemInds(1:n) ) )
    ELSE
      NodalTemp(1:n) = Temperature( TempPerm( Element % NodeIndexes ) )
    END IF

    Text  = 0.0_dp

    Radiators = ALLOCATED(Element % BoundaryInfo % Radiators) .AND. &
             ALLOCATED(RadiatorPowers)

    IF(Radiosity) THEN
      IF( BCOpen ) THEN
        CALL Fatal(Caller,'Radiosity model not yet working with open boundaries!')
      END IF

      ! Fact(1) is the absorbed irradiation, the net flux is Fact(1) - e*sigma*T^4.
      ! For gray surfaces the part (a*e/r)*sigma*T^4 of the radiosity is added to
      ! both terms, so that it is linearized implicitly, which stabilizes the
      ! iteration. For black surfaces (r=0) this is not possible.
      Base = 0.0_dp
      TempAtIp = SUM(NodalTemp(1:n))/n

      Beta = 0.0_dp
      IF( .NOT. Spectral .AND. Refl1 > EPSILON(Refl1) ) Beta = Emis1 * Abso1 / Refl1
      EmisR = Emis1 + Beta
      Fact1 = Fact(1) + Beta * StefBoltz * TempAtIp**4

      IF(Newton) THEN
        IF( RankOneActive ) THEN
          ! Only the self term here, the coupling is the rank-one correction
          Fact2 = 4 * Beta * StefBoltz * TempAtIp**3
        ELSE
          Fact2 = Fact(2) + 4 * Beta * StefBoltz * TempAtIp**3
        END IF
        RadLoadAtIp =  (3 * EmisR * TempAtIp**3 * StefBoltz - Fact2) * TempAtIp &
             + Fact1
        RadCoeffAtIp = 4 * EmisR * TempAtIp**3 * StefBoltz - Fact2

        IF( HaveRadNewtonRelax ) THEN
          RadLoadAtIp = RadNewtonRelax * RadLoadAtIp + (1-RadNewtonRelax) * Fact1
          RadCoeffAtIp = RadNewtonRelax * RadCoeffAtIp + (1-RadNewtonRelax) * EmisR * StefBoltz * TempAtIp**3
        END IF
      ELSE
        RadLoadAtIp = Fact1
        RadCoeffAtIp = EmisR * StefBoltz * TempAtIp**3
      END IF

      DO t=1,IP % n
        stat = ElementInfo( Element,Nodes,IP % u(t),IP % v(t),IP % w(t),detJ,Basis )
        s = detJ * IP % s(t)
        IF ( AxiSymmetric ) THEN
          s = s * SUM( Nodes % x(1:n) * Basis(1:n) )
        END IF

        DO p=1,n
          FORCE(p) = FORCE(p) + s * Basis(p) * RadLoadAtIp
        END DO
        Base(1:n) = Base(1:n) + s * Basis(1:n)
      END DO

      ! The irradiation is constant over the element and depends on the element mean
      ! temperature Tm, while emission is local: q(x) = a*G(Tm) - e*sigma*Tm^4
      ! - 4*e*sigma*Tm^3*(T(x)-Tm). Hence only the local emission derivative acts on
      ! T(x) and the rest of the linearization on the mean temperature, so that the
      ! converged solution does not depend on the linearization.
      BLOCK
        REAL(KIND=dp) :: Dloc
        Dloc = 4 * Emis1 * StefBoltz * TempAtIp**3
        DO t=1,IP % n
          stat = ElementInfo( Element,Nodes,IP % u(t),IP % v(t),IP % w(t),detJ,Basis )
          s = detJ * IP % s(t)
          IF ( AxiSymmetric ) s = s * SUM( Nodes % x(1:n) * Basis(1:n) )
          DO p=1,n
            DO q=1,n
              STIFF(p,q) = STIFF(p,q) + s * Basis(p)*Basis(q) * Dloc
            END DO
          END DO
        END DO
        DO p=1,n
          DO q=1,n
            STIFF(p,q) = STIFF(p,q) + Base(p) * (RadCoeffAtIp - Dloc) / n
          END DO
        END DO
      END BLOCK

      ! Vectors of the rank-one correction u*v^T of the Jacobian where u is the lumped
      ! coupling Fact(2) and v is the weight A_j*D_j of the element mean temperature.
      IF( RankOneActive ) THEN
        BLOCK
          REAL(KIND=dp) :: Dself, Area
          INTEGER :: k
          Dself = 4 * Emis1 * StefBoltz * TempAtIp**3
          Area = SUM(Base(1:n))
          DO p=1,n
            k = TempPerm(Element % NodeIndexes(p))
            RadU(k) = RadU(k) + Fact(2) * Base(p)
            RadV(k) = RadV(k) + Area * Dself / n
          END DO
          !$OMP ATOMIC
          RadSumAD = RadSumAD + Area * Dself
        END BLOCK
      END IF

    ELSE ! .NOT. Radiosity )
      ! Go through surfaces (j) this surface (i) is getting radiated from.
      !------------------------------------------------------------------------------
      IF ( Newton ) THEN
        ! Linearization of T^4_i term
        !----------------------------------------------------------------------------
        Base = 0.0_dp

        DO t=1,IP % n
          stat = ElementInfo( Element,Nodes,IP % u(t),IP % v(t),IP % w(t),detJ,Basis )
          s = detJ * IP % s(t)
          IF ( AxiSymmetric ) THEN
            s = s * SUM( Nodes % x(1:n) * Basis(1:n) )
          END IF

          TempAtIp = SUM(NodalTemp(1:n))/n
          RadCoeffAtIp = 4 * Emis1 * TempAtIp**3 * StefBoltz
          RadLoadAtIp =  3 * Emis1 * TempAtIp**4 * StefBoltz

          DO p=1,n
            DO q=1,n
              STIFF(p,q) = STIFF(p,q) + s * Basis(p)*Basis(q)*RadCoeffAtIp
            END DO
            FORCE(p) = FORCE(p) + s * Basis(p) * RadLoadAtIp
          END DO
          Base(1:n) = Base(1:n) + s * Basis(1:n)
        END DO

        ! Linearization of the G_jiT^4_j term
        !------------------------------------------------------------------------------
        DO j=1,nf
          RadElement => Mesh % Elements(ElementList(j))
          k = RadElement % TYPE % NumberOfNodes
          Fj = Fact(j)

          ! Gebhart factors are given elementwise at the center
          ! of the element, so take average of nodal temperatures
          !-------------------------------------------------------------
          bindex = ElementList(j) - Solver % Mesh % NumberOfBulkElements
          Text = Temps4(bindex)**(0.25_dp)

          IF( j <= nf_imp ) THEN
            ! Linearization of the G_jiT^4_j term
            !------------------------------------------------------------------------------
            RadCoeffAtIp = -4 * Fj * Text**3 * StefBoltz
            RadLoadAtIp  = -3 * Fj * Text**4 * StefBoltz

            IF(Radiators) THEN
              IF(ALLOCATED(RadElement % BoundaryInfo % Radiators)) THEN
                RadLoadAtIp = RadLoadAtIp + &
                    Fj * SUM(RadElement % BoundaryInfo % Radiators * RadiatorPowers) * &
                    (1-Emiss(bindex)) / Emiss(bindex)
              END IF
            END IF

            ! Integrate the contribution of surface j over surface j and add to global matrix
            !------------------------------------------------------------------------------
            ! ForceVector is shared across boundary elements/threads (no
            ! coloring guarantees disjoint nodes here — RadElement can be
            ! anywhere in the mesh), and unlike DefaultUpdateEquations this
            ! manual scatter has no built-in atomic protection, so add it
            ! explicitly. AddToMatrixElement is already atomic internally
            ! (CRS_AddToMatrixElement uses !$OMP ATOMIC).
            IF( Dg ) THEN
              CALL DgRadiationIndexes(RadElement,k,ElemInds2,.TRUE.)

              DO p=1,n
                k1 = TempPerm( ElemInds(p))
                DO q=1,k
                  k2 = TempPerm( ElemInds2(q) )
                  CALL AddToMatrixElement( Solver % Matrix,k1,k2,RadCoeffAtIp*Base(p)/k )
                END DO
                !$OMP ATOMIC UPDATE
                ForceVector(k1) = ForceVector(k1) + RadLoadAtIp * Base(p)
              END DO
            ELSE
              DO p=1,n
                k1 = TempPerm( Element % NodeIndexes(p) )
                DO q=1,k
                  k2 = TempPerm( RadElement % NodeIndexes(q) )
                  CALL AddToMatrixElement( Solver % Matrix,k1,k2,RadCoeffAtIp*Base(p)/k )
                END DO
                !$OMP ATOMIC UPDATE
                ForceVector(k1) = ForceVector(k1) + RadLoadAtIp * Base(p)
              END DO
            END IF
          ELSE
            ! Explicit part, no linearization
            !------------------------------------------------------------------------
            RadLoadAtIp = Fj * Text**4 * StefBoltz
            DO p=1,n
              FORCE(p) = FORCE(p) + RadLoadAtIp * Base(p)
            END DO
          END IF
        END DO

        ! Add radiators in case the radiosity model is not used
        !----------------------------------------------------------------------------
        IF( Radiators ) THEN
          DO p=1,n
            FORCE(p) = FORCE(p) + Base(p) * Emis1 * SUM(Element % BoundaryInfo % &
                Radiators * RadiatorPowers )
          END DO
        END IF

      ELSE ! .NOT. Newton
        ! Compute the weighted sum of T^4

        Text = 0._dp
        DO j=1,nf
          Fj = Fact(j)

          RadElement => Mesh % Elements(ElementList(j))
          bindex = RadElement % ElementIndex - Solver % Mesh % NumberOfBulkElements
          Text = Text + Fj*Temps4(bindex) / Emis1

          IF(Radiators) THEN
            IF(ALLOCATED(RadElement % BoundaryInfo % Radiators)) THEN
              Text = Text + Fj * &
                  SUM(RadElement % BoundaryInfo % Radiators * RadiatorPowers) * &
                  (1-Emiss(bindex)) / Emiss(bindex) / Emis1 / StefBoltz
            END IF
          END IF
        END DO
      END IF


      ! Add the missing part of the incoming radiation in case the boundary is open
      !----------------------------------------------------------------------------
      IF( BCOpen ) THEN
        AText(1:n) = GetReal( BC, 'Radiation External Temperature',Found )
        IF(.NOT. Found) AText(1:n) = GetReal( BC, 'External Temperature' )

        IF( AngleFraction < 1.0_dp ) THEN
          Topen = (SUM( Atext(1:n)**4 ) )**0.25_dp
          IF( Newton ) THEN
            RadLoadAtIp = (1.0_dp-AngleFraction) * Emis1 * Topen**4 * StefBoltz
            DO p=1,n
              FORCE(p) = FORCE(p) + Base(p) * RadLoadAtIp
            END DO
          ELSE
            Text = Text + (1.0_dp-AngleFraction) * Topen**4
          END IF
        END IF
      END IF

      ! Because we split the product in T^4-T_ext^4 we cannot linearize it before
      ! having computed the complete T_ext^4. So this is done in the end.
      !----------------------------------------------------------------------------
      IF( .NOT. Newton ) THEN
        Base = 0.0_dp
        Text = Text**0.25_dp
        DO t=1,IP % n
          stat = ElementInfo( Element,Nodes,IP % u(t),IP % v(t),IP % w(t),detJ,Basis )
          s = detJ * IP % s(t)
          IF ( AxiSymmetric ) THEN
            s = s * SUM( Nodes % x(1:n) * Basis(1:n) )
          END IF

          T0 = SUM( Basis(1:n) * NodalTemp(1:n) )
          RadCoeffAtIp = Emis1 * StefBoltz*(T0**3 + T0**2*Text + T0*Text**2 + Text**3)

          DO p=1,n
            DO q=1,n
              STIFF(p,q) = STIFF(p,q) + s * Basis(p) * Basis(q) * RadCoeffAtIp
            END DO
            FORCE(p) = FORCE(p) + s * Basis(p) * RadCoeffAtIp * Text
          END DO
          Base(1:n) = Base(1:n) + s * Basis(1:n)
        END DO
      END IF
    END IF ! .NOT. Radiosity

    ! Calculate fluxes on-the-fly
    IF( PostCalc ) THEN
      BLOCK
        INTEGER :: ElemPerm(27)
        ElemPerm(1:n) = PostFlux % Perm(Element % NodeIndexes)
        IF(ALL(ElemPerm(1:n) > 0 )) THEN
          ! Nodes are shared between adjacent boundary elements/threads; these
          ! are array-section updates so ATOMIC doesn't apply — use CRITICAL.
          !$OMP CRITICAL (HeatSolveDiffuseGrayPostFields)
          PostWeight % Values(ElemPerm(1:n)) = PostWeight % Values(ElemPerm(1:n)) + Base(1:n)
          PostFlux % Values(ElemPerm(1:n)) = PostFlux % Values(ElemPerm(1:n)) + Fact(1) * Base(1:n)
          IF( Spectral ) THEN
            PostEmis % Values(ElemPerm(1:n)) = PostEmis % Values(ElemPerm(1:n)) + Emiss(bindex) * Base(1:n)
            PostAbs % Values(ElemPerm(1:n)) = PostAbs % Values(ElemPerm(1:n)) + Fact(3) * Base(1:n)
            PostTemp % Values(ElemPerm(1:n)) = PostTemp % Values(ElemPerm(1:n)) + Fact(4) * Base(1:n)
          END IF
          !$OMP END CRITICAL (HeatSolveDiffuseGrayPostFields)
        END IF
      END BLOCK
    END IF

    ! Glue standard local matrix equation to the global matrix
    ! The view factor part has already been glued.
    !-----------------------------------------------------------------

    IF( DG ) THEN
      pIndexes => ElemInds
    ELSE
      pIndexes => Element % NodeIndexes
    END IF

    DO p=1,n
      k1 = TempPerm( pIndexes(p) )
      DO q=1,n
        k2 = TempPerm( pIndexes(q) )
        CALL AddToMatrixElement( Solver % Matrix,k1,k2,STIFF(p,q))
      END DO
      ! Own element's nodes, but boundary colouring is not guaranteed to be
      ! active (nColours defaults to 1), so neighboring elements can still
      ! share nodes — atomic protection needed, same as UpdateGlobalForce.
      !$OMP ATOMIC UPDATE
      ForceVector(k1) = ForceVector(k1) + FORCE(p)
    END DO

  END SUBROUTINE LocalMatrixDiffuseGray
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
! This assembles the local jumps related to standard DG formulation.
! For fully reduced basis this is possibly never needed.
!------------------------------------------------------------------------------
  SUBROUTINE LocalJumps( Element,n,LeftParent,nl,RightParent,nr)
!------------------------------------------------------------------------------
    INTEGER :: n,nl,nr
    TYPE(Element_t) :: Element, LeftParent, RightParent
!------------------------------------------------------------------------------
    REAL(KIND=dp), ALLOCATABLE :: STIFF(:,:),FORCE(:)
    REAL(KIND=dp), ALLOCATABLE :: Basis(:), dBasisdx(:,:)
    REAL(KIND=dp) :: LeftBasis(nl), LeftdBasisdx(nl,3)
    REAL(KIND=dp) :: RightBasis(nr), RightdBasisdx(nr,3)
    REAL(KIND=dp) :: LeftdBasisdn(nl), RightdBasisdn(nr)
    REAL(KIND=dp) :: Jump(nl+nr), AverageFlux(nl+nr)
    REAL(KIND=dp) :: detJ, U, V, W, S
    LOGICAL :: Stat
    INTEGER :: i, k, p, q, m, allocstat
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: hE, Normal(3), LeftOut(3), Gamma
    TYPE(Nodes_t) ::Nodes, LeftParentNodes, RightParentNodes
    LOGICAL :: AllocationsDone = .FALSE.

    SAVE Nodes, LeftParentNodes, RightParentNodes, STIFF, FORCE, &
        Basis, dBasisdx, Gamma, AllocationsDone

    !------------------------------------------------------------------------------
    IF(.NOT. AllocationsDone ) THEN
      m = Mesh % MaxElementDofs
      ALLOCATE(Basis(m), dBasisdx(m,3),STIFF(2*m,2*m), FORCE(2*m), STAT=allocstat)
      IF (allocstat /= 0) THEN
        CALL Fatal(Caller,'Local storage allocation failed in LocalJumps')
      END IF

      gamma = ListGetCReal( Params,'Dg Continuity Penalty',Found )
      IF(.NOT. Found ) gamma = 0.001_dp

      AllocationsDone = .TRUE.
    END IF

    STIFF = 0.0_dp
    FORCE = 0.0_dp

    CALL GetElementNodes( Nodes, Element )
    CALL GetElementNodes( LeftParentNodes, LeftParent )
    CALL GetElementNodes( RightParentNodes, RightParent )

    hE = ElementDiameter( Element, Nodes )

    LeftOut(1) = SUM(LeftParentNodes % x(1:nl)) / nl
    LeftOut(2) = SUM(LeftParentNodes % y(1:nl)) / nl
    LeftOut(3) = SUM(LeftParentNodes % z(1:nl)) / nl

    LeftOut(1) = SUM(Nodes % x(1:n)) / n - LeftOut(1)
    LeftOut(2) = SUM(Nodes % y(1:n)) / n - LeftOut(2)
    LeftOut(3) = SUM(Nodes % z(1:n)) / n - LeftOut(3)

    !------------------------------------------------------------------------------
    !      Numerical integration over the edge
    !------------------------------------------------------------------------------
    IP = GaussPoints(Element)

    DO k=1,IP % n
      U = IP % u(k)
      V = IP % v(k)
      W = IP % w(k)
      S = IP % s(k)

      !------------------------------------------------------------------------------
      !        Basis function values & derivatives at the integration point
      !------------------------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, U, V, W, detJ, Basis, dBasisdx )

      S = S * detJ

      Normal = NormalVector( Element, Nodes, U, V, .FALSE. )
      IF ( SUM( LeftOut*Normal ) < 0 ) Normal = -Normal

      ! Find basis functions for the parent elements:
      !----------------------------------------------
      CALL GetParentUVW( Element, n, LeftParent, nl, U, V, W, Basis )

      stat = ElementInfo( LeftParent, LeftParentNodes, &
          U, V, W, detJ, LeftBasis, LeftdBasisdx )

      CALL GetParentUVW( Element, n, RightParent, nr, U, V, W, Basis )

      stat = ElementInfo( RightParent, RightParentNodes, &
          U, V, W, detJ, RightBasis, RightdBasisdx )

      ! Integrate jump terms:
      !-------------------------
      Jump(1:nl) = LeftBasis(1:nl)
      Jump(nl+1:nl+nr) = -RightBasis(1:nr)

      DO i = 1,nl
        LeftdBasisdn(i)  = SUM( LeftdBasisdx(i,:)  * Normal(:) )
      END DO

      DO i = 1,nr
        RightdBasisdn(i) = SUM( RightdBasisdx(i,:) * Normal(:) )
      END DO

      AverageFlux(1:nl) = LeftdBasisdn(1:nl) / 2.0d0
      AverageFlux(nl+1:nl+nr) = RightdBasisdn(1:nr) / 2.0d0

      DO p = 1,nl+nr
        DO q = 1,nl+nr
          STIFF(p,q) = STIFF(p,q) + (gamma/hE)*Jump(p)*Jump(q) * s
          STIFF(p,q) = STIFF(p,q) + AverageFlux(p) * Jump(q)   * s
          STIFF(p,q) = STIFF(p,q) - Jump(p) * AverageFlux(q)   * s
        END DO
      END DO
    END DO

    CALL DefaultUpdateEquations( STIFF, FORCE, Element )

!------------------------------------------------------------------------------
  END SUBROUTINE LocalJumps
!------------------------------------------------------------------------------


!-------------------------------------------------------------------------
! Swap parent elements of a boundary element such that always the Parent1
! belongs to the desired body.
!-------------------------------------------------------------------------
  FUNCTION SwapParentsOnFlag(Parent1, Parent2,FoundJump) RESULT ( Swapped )
!-------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Parent1, Parent2
    TYPE(Element_t), POINTER :: pElem
    LOGICAL :: FoundJump, Swapped
    TYPE(ValueList_t), POINTER :: Mat
    LOGICAL :: LeftActive, RightActive, HaveJump

    SAVE LeftActive, HaveJump

    HaveJump = .FALSE.
    Swapped = .FALSE.

    ! If we visit subroutine again with same body combination then use also the previous analysis.
    Mat => GetMaterial( Parent1 )
    LeftActive = ListGetLogical( Mat,'Heat Gap Parent',Found )
    Mat =>  GetMaterial( Parent2 )
    RightActive = ListGetLogical( Mat,'Heat Gap Parent',Found )

    IF( LeftActive .AND. RightActive ) THEN
      HaveJump = .FALSE.
    ELSE IF( LeftActive ) THEN
      HaveJump = .TRUE.
    ELSE IF( RightActive ) THEN
      HaveJump = .TRUE.
    ELSE
      HaveJump = .FALSE.
      LeftActive = .TRUE.
    END IF

    FoundJump = HaveJump
    IF( .NOT. FoundJump ) RETURN

    ! Switch the reference body always to Parent1
    IF(.NOT. LeftActive ) THEN
      pElem => Parent1
      Parent1 => Parent2
      Parent2 => pElem
      Swapped = .TRUE.
    END IF

  END FUNCTION SwapParentsOnFlag
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
! Add jump boundary conditions. These may only occur in conjunction with
! discontinuous Galerkin method.
!------------------------------------------------------------------------------
  SUBROUTINE LocalJumpsDiscontBC( Element,n,&
      Parent1,n1,Parent2,n2,InitHandles,BCDone)
!------------------------------------------------------------------------------
    INTEGER :: n, n1, n2
    TYPE(Element_t), TARGET :: Element
    TYPE(Element_t), POINTER :: Parent1, Parent2
    LOGICAL :: InitHandles, BCDone
!------------------------------------------------------------------------------
    REAL(KIND=dp), ALLOCATABLE :: STIFF(:,:), FORCE(:)
    REAL(KIND=dp) :: Basis(n), detJ, S, alpha, beta, AssFrac
    LOGICAL :: Stat
    INTEGER :: i, j, p, q, t, i1, i2, JumpOrder, ntmp
    INTEGER :: DgIndexes(2*n)
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes
    TYPE(ValueHandle_t) :: Beta_h, Cond_h, BetaParent_h, CondParent_h
    TYPE(ValueList_t), POINTER :: Mat
    TYPE(Element_t), POINTER :: pElem
    LOGICAL :: DiagJump, Swapped, FoundBodyJump, FoundBCJump
    REAL(KIND=dp) :: Alpha0, Beta0
    LOGICAL :: AllocationsDone = .FALSE.
    INTEGER :: allocstat, m

    SAVE Beta_h, Cond_h, BetaParent_h, CondParent_h, Nodes, JumpOrder, DiagJump, &
        Alpha0, Beta0, AllocationsDone, STIFF, FORCE

    !------------------------------------------------------------------------------

    BCDone = .FALSE.

    ! Both sides need to be active parent elements for a jump condition
    IF( .NOT. CheckElementEquation( Model, Parent1, EqName ) ) RETURN
    IF( .NOT. CheckElementEquation( Model, Parent2, EqName ) ) RETURN

    IF(.NOT. AllocationsDone ) THEN
      m = Mesh % MaxElementDofs
      ALLOCATE(STIFF(2*m,2*m), FORCE(2*m), STAT=allocstat)
      IF (allocstat /= 0) THEN
        CALL Fatal(Caller,'Local storage allocation failed in LocalJumps')
      END IF
      AllocationsDone = .TRUE.
    END IF


    IF( InitHandles ) THEN
      JumpOrder = ListGetInteger( Params,'Jump Integration Order',Found )

      DiagJump = ListGetLogical( Params,'Diagonal Jump Glue',Found )
      IF( DiagJump ) THEN
        CALL Info( Caller,'Setting gluing projector to be diagonal',Level=7)
      ELSE
        CALL Info( Caller,'Setting gluing projector to standard Galerkin',Level=7)
      END IF

      CALL ListInitElementKeyword( Cond_h,'Boundary Condition','Heat Gap Coefficient')
      CALL ListInitElementKeyword( Beta_h,'Boundary Condition','Heat Gap Flux')
      CALL ListInitElementKeyword( CondParent_h,'Material','Heat Gap Coefficient')
      CALL ListInitElementKeyword( BetaParent_h,'Material','Heat Gap Flux')

      Alpha0 = ListGetCReal( Params,'Heat Gap Coefficient',Found)
      Beta0 = ListGetCReal( Params,'Heat Gap Flux',Found)

      InitHandles = .FALSE.
    END IF

    ! Get the material parameters from the BC
    FoundBCJump = .FALSE.
    Mat => GetBC( Element )
    IF( ASSOCIATED(Mat) ) THEN
      FoundBCJump =  GetLogical( Mat,'Heat Gap', Found )
    END IF

    ! Or find body jump between two parents
    Swapped = SwapParentsOnFlag( Parent1, Parent2, FoundBodyJump )

    IF( .NOT. ( FoundBCJump .OR. FoundBodyJump ) ) RETURN

    AssFrac = BCAssemblyFraction(Element)
    IF( AssFrac < TINY( AssFrac ) ) RETURN

    IF( FoundBCJump ) THEN
      pElem => Element
    ELSE
      pElem => Parent1
    END IF

    IF( Swapped ) THEN
      ntmp = n1
      n1 = n2
      n2 = ntmp
    END IF

    ! Find the DG indexes for the local assembly
    !---------------------------------------------
    DgIndexes(1:2*n) = 0
    DO i=1,n
      j = Element % NodeIndexes(i)
      DO i1 = 1, n1
        IF( Parent1 % NodeIndexes( i1 ) == j ) THEN
          DgIndexes(i) = Parent1 % DGIndexes( i1 )
          EXIT
        END IF
      END DO
      DO i2 = 1, n2
        IF( Parent2 % NodeIndexes( i2 ) == j ) THEN
          DgIndexes(n+i) = Parent2 % DGIndexes( i2 )
          EXIT
        END IF
      END DO
    END DO

    IF( ANY( DgIndexes(1:2*n) == 0 ) ) THEN
      CALL Fatal(Caller,'There should not be zero DG indexes!')
    END IF

    DgIndexes(1:2*n) = TempPerm( DgIndexes(1:2*n) )

    STIFF = 0.0_dp
    FORCE = 0.0_dp

    CALL GetElementNodes( Nodes, Element )

    !------------------------------------------------------------------------------
    !      Numerical integration over the edge
    !------------------------------------------------------------------------------
    IP = GaussPoints(Element,RelOrder=JumpOrder)

    DO t=1,IP % n
      !------------------------------------------------------------------------------
      !        Basis function values & derivatives at the integration point
      !------------------------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), detJ, Basis )

      S = IP % s(t) * detJ
      IF ( AxiSymmetric ) THEN
        S = S * SUM( Nodes % x(1:n)*Basis(1:n) )
      END IF

      IF( FoundBCJump ) THEN
        alpha = ListGetElementReal( Cond_h, Basis, pElem, Found )
      ELSE
        alpha = ListGetElementReal( CondParent_h, Basis, pElem, Found )
      END IF
      IF(.NOT. Found ) alpha = alpha0

      IF( FoundBCJump ) THEN
        beta = ListGetElementReal( Beta_h, Basis, pElem, Found )
      ELSE
        beta = ListGetElementReal( BetaParent_h, Basis, pElem, Found )
      END IF
      IF(.NOT. Found ) beta = beta0

      DO p = 1,n
        IF( DiagJump ) THEN
          ! 1st side
          STIFF(p,p) = STIFF(p,p) + alpha * Basis(p) * s
          STIFF(p,n+p) = STIFF(p,n+p) - alpha * Basis(p) * s
          ! 2nd side
          STIFF(p+n,p) = STIFF(p+n,p) - alpha * Basis(p) * s
          STIFF(p+n,n+p) = STIFF(p+n,n+p) + alpha * Basis(p) * s
        ELSE
          DO q = 1,n
            STIFF(p,q) = STIFF(p,q) + alpha * Basis(p) * Basis(q) * s
            STIFF(p,n+q) = STIFF(p,n+q) - alpha * Basis(p) * Basis(q) * s
            STIFF(p+n,q) = STIFF(p+n,q) - alpha * Basis(p) * Basis(q) * s
            STIFF(p+n,n+q) = STIFF(p+n,n+q) + alpha * Basis(p) * Basis(q) * s
          END DO
        END IF
        FORCE(p) = FORCE(p) + beta/2 * Basis(p) * s
        FORCE(p+n) = FORCE(p+n) + beta/2 * Basis(p) * s
      END DO
    END DO

    ! In parallel case the contribution will come from both sides.
    ! Hence scale it by half and neglect pure halo contributions.
    IF( ABS(AssFrac-1.0_dp) > TINY( AssFrac ) ) THEN
      FORCE(1:2*n) = AssFrac * FORCE(1:2*n)
      STIFF(1:2*n,1:2*n) = AssFrac * STIFF(1:2*n,1:2*n)
    END IF

    ! We need our own caller since we may have switched order of parents
    ! This results to the need to have our own scaling in parallel.
    CALL UpdateGlobalEquations( Solver % Matrix, STIFF, Solver % Matrix % rhs, FORCE, &
        2*n, 1, DgIndexes(1:2*n), UElement=Element )

    BCDone = .TRUE.

!------------------------------------------------------------------------------
  END SUBROUTINE LocalJumpsDisContBC
!------------------------------------------------------------------------------

  ! Solve the Newton system (K0 - U*V^T) x = b - U*(V.T0) where K0 includes only the
  ! self-derivative of the radiation and U*V^T its coupling to the other surfaces,
  ! by Sherman-Morrison: x = K0^-1 (b' + s*U), s = V.y/(1-V.z), y = K0^-1 b', z = K0^-1 U.
  ! The final solve is the default one so that norms and relaxation are as usual.
  !------------------------------------------------------------------------------
  FUNCTION RankOneSolve() RESULT(Norm)
    REAL(KIND=dp) :: Norm
    TYPE(Matrix_t), POINTER :: A
    REAL(KIND=dp), ALLOCATABLE :: y(:), z(:), b(:)
    REAL(KIND=dp) :: SumAD, VT0, Vy, Vz, sc, Nrm
    INTEGER :: nrows
    LOGICAL :: Direct, Refact, HaveRefact

    A => Solver % Matrix
    nrows = A % NumberOfRows
    SumAD = ParallelReduction(RadSumAD)
    IF( SumAD <= TINY(SumAD) ) THEN
      Norm = DefaultSolve()
      RETURN
    END IF
    RadV(1:nrows) = RadV(1:nrows) / SumAD
    IF( ALLOCATED(A % ConstrainedDOF) ) THEN
      WHERE( A % ConstrainedDOF(1:nrows) ) RadU(1:nrows) = 0.0_dp
    END IF

    VT0 = ParallelReduction(SUM(RadV(1:nrows)*Temperature(1:nrows)))
    A % RHS(1:nrows) = A % RHS(1:nrows) - VT0 * RadU(1:nrows)

    ALLOCATE( y(nrows), z(nrows), b(nrows) )
    Direct = ( GetString(Params,'Linear System Solver',Found) == 'direct' )

    CALL ListPushNamespace('rankone:')
    CALL ListAddLogical( Params,'rankone: Skip Compute Nonlinear Change',.TRUE.)
    CALL ListAddLogical( Params,'rankone: Skip Advance Nonlinear iter',.TRUE.)
    b = RadU(1:nrows)
    z = 0.0_dp
    CALL SolveSystem(A,ParMatrix,b,z,Nrm,1,Solver)
    ! Same matrix, the factorization may be reused
    IF( Direct ) CALL ListAddLogical( Params,'rankone: Linear System Refactorize',.FALSE.)
    b = A % RHS(1:nrows)
    y = Temperature(1:nrows)
    CALL SolveSystem(A,ParMatrix,b,y,Nrm,1,Solver)
    CALL ListPopNamespace()
    CALL ListRemove( Params,'rankone: Skip Compute Nonlinear Change')
    CALL ListRemove( Params,'rankone: Skip Advance Nonlinear iter')
    IF( Direct ) CALL ListRemove( Params,'rankone: Linear System Refactorize')

    Vy = ParallelReduction(SUM(RadV(1:nrows)*y))
    Vz = ParallelReduction(SUM(RadV(1:nrows)*z))
    sc = Vy / (1.0_dp - Vz)
    WRITE(Msg,'(A,3ES12.4)') 'Rank-one correction (V.T0, V.T, V.z): ',VT0,sc,Vz
    CALL Info(Caller,Msg,Level=8)

    A % RHS(1:nrows) = A % RHS(1:nrows) + sc * RadU(1:nrows)
    IF( Direct ) THEN
      Refact = ListGetLogical( Params,'Linear System Refactorize',HaveRefact)
      CALL ListAddLogical( Params,'Linear System Refactorize',.FALSE.)
    END IF
    Norm = DefaultSolve()
    IF( Direct ) THEN
      IF( HaveRefact ) THEN
        CALL ListAddLogical( Params,'Linear System Refactorize',Refact)
      ELSE
        CALL ListRemove( Params,'Linear System Refactorize')
      END IF
    END IF
  END FUNCTION RankOneSolve


  SUBROUTINE CalculateRadiosityFields(Pre)
    LOGICAL :: Pre
    LOGICAL :: Visited = .FALSE., CalcRadiosityFields = .TRUE.
    INTEGER, POINTER :: Perm(:)
    INTEGER :: i,t,nsize = 0
    TYPE(ValueList_t), POINTER :: BC
    REAL(KIND=dp) :: c

    SAVE Perm, nsize, CalcRadiosityFields, Visited

    IF(.NOT. CalcRadiosityFields ) RETURN

    IF(.NOT. Visited ) THEN
      Visited = .TRUE.
      CalcRadiosityFields = ListGetLogical( Params,'Calculate Radiosity Fields',Found )
      IF( CalcRadiosityFields ) THEN
        IF(.NOT. Radiosity ) THEN
          CALL Warn('CalculateRadiosityFields','Radiosity Model is not active, fields omitted!')
          CalcRadiosityFields = .FALSE.
          RETURN
        END IF

        ALLOCATE(Perm(Solver % Mesh % NumberOfNodes))
        Perm = 0

        CALL Info(Caller,'Creating permutation for radiosity fields',Level=8)
        DO t=Mesh % NumberOfBulkElements+1,Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements
          Element => Mesh % Elements(t)
          BC => GetBC(Element)
          IF(.NOT. ASSOCIATED( BC ) ) CYCLE
          IF( ListCheckPresent( BC,'Radiation') .OR. &
              ListCheckPresent( BC,'Radiator') ) THEN
            Perm(Element % NodeIndexes) = 1
          END IF
        END DO

        nsize = 0
        DO i=1,Mesh % NumberOfNodes
          IF(Perm(i) > 0) THEN
            nsize = nsize+1
            Perm(i) = nsize
          END IF
        END DO
        CALL Info(Caller,'Number of active nodes for boundary fields: '//I2S(nsize),Level=10)

        CALL DefaultVariableAdd('Radiation Weight',Perm=Perm,Var=PostWeight,Output=.FALSE.)
        CALL DefaultVariableAdd('Radiation Flux',Perm=Perm,Var=PostFlux,Secondary=.TRUE.)
        IF( Radiosity ) THEN
          CALL DefaultVariableAdd('Absorptivity',Perm=Perm,Var=PostAbs,Secondary=.TRUE.)
          CALL DefaultVariableAdd('Emissivity',Perm=Perm,Var=PostEmis,Secondary=.TRUE.)
          CALL DefaultVariableAdd('Radiation Temperature',Perm=Perm,Var=PostTemp,Secondary=.TRUE.)
        END IF
        IF(nsize == 0) CalcRadiosityFields = .FALSE.
      END IF
      PostCalc = CalcRadiosityFields
    ELSE IF(Pre) THEN
      PostWeight % Values = 0.0_dp
      PostFlux % Values = 0.0_dp
      IF(Spectral) THEN
        PostAbs % Values = 0.0_dp
        PostEmis % Values = 0.0_dp
        PostTemp % Values = 0.0_dp
      END IF
    ELSE
      WHERE( PostWeight % Values > EPSILON(c) )
        PostFlux % Values = PostFlux % Values / PostWeight % Values
      END WHERE
      IF( Spectral ) THEN
        WHERE( PostWeight % Values > EPSILON(c) )
          PostAbs % Values = PostAbs % Values / PostWeight % Values
          PostEmis % Values = PostEmis % Values / PostWeight % Values
          PostTemp % Values = PostTemp % Values / PostWeight % Values
        END WHERE
      END IF
    END IF

  END SUBROUTINE CalculateRadiosityFields

!------------------------------------------------------------------------------
END SUBROUTINE HeatSolver
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE HeatSolver_Boundary_Residual( Model, Edge, Mesh, Quant, Perm,Gnorm, Indicator )
!------------------------------------------------------------------------------
     USE DefUtils
     USE Radiation

     IMPLICIT NONE
!------------------------------------------------------------------------------
     TYPE(Model_t) :: Model
     INTEGER :: Perm(:)
     REAL(KIND=dp) :: Quant(:), Indicator(2), Gnorm
     TYPE(Mesh_t) :: Mesh
     TYPE(Element_t) :: Edge
!------------------------------------------------------------------------------
     TYPE(Nodes_t) :: Nodes, EdgeNodes
     TYPE(Element_t), POINTER :: Element
     INTEGER :: i,j,k,l,t,dim,Pn,En,nd
     LOGICAL :: stat, Found
     INTEGER, ALLOCATABLE :: Indexes(:)
     REAL(KIND=dp), POINTER :: Hwrk(:,:,:)
     REAL(KIND=dp) :: SqrtMetric, Metric(3,3), Symb(3,3,3), dSymb(3,3,3,3)
     REAL(KIND=dp), ALLOCATABLE :: NodalConductivity(:), ExtTemperature(:), &
         TransferCoeff(:), EdgeBasis(:), Basis(:), x(:), y(:), z(:), &
         dBasisdx(:,:), Temperature(:), Flux(:), NodalEmissivity(:)
     REAL(KIND=dp) :: Conductivity, Emissivity, StefanBoltzmann
     REAL(KIND=dp) :: Normal(3), EdgeLength, gx, gy, gz
     REAL(KIND=dp) :: u, v, w, s, detJ
     REAL(KIND=dp) :: Residual, ResidualNorm
     TYPE(GaussIntegrationPoints_t), TARGET :: IntegStuff
     LOGICAL :: First = .TRUE., Dirichlet
     SAVE Hwrk, First
!------------------------------------------------------------------------------

!    Initialize:
!    -----------
     IF ( First ) THEN
        First = .FALSE.
        NULLIFY( Hwrk )
     END IF

     Indicator = 0.0d0
     Gnorm     = 0.0d0

     Metric = 0.0d0
     DO i=1,3
        Metric(i,i) = 1.0d0
     END DO

     SELECT CASE( CurrentCoordinateSystem() )
        CASE( AxisSymmetric, CylindricSymmetric )
           dim = 3
        CASE DEFAULT
           dim = CoordinateSystemDimension()
     END SELECT
!
!    ---------------------------------------------

     Element => Edge % BoundaryInfo % Left

     IF ( .NOT. ASSOCIATED( Element ) ) THEN
        Element => Edge % BoundaryInfo % Right
     ELSE IF ( ANY( Perm( Element % NodeIndexes ) <= 0 ) ) THEN
        Element => Edge % BoundaryInfo % Right
     END IF

     IF ( .NOT. ASSOCIATED( Element ) ) RETURN
     IF ( ANY( Perm( Element % NodeIndexes ) <= 0 ) ) RETURN

     en = Edge % TYPE % NumberOfNodes
     pn = Element % TYPE % NumberOfNodes

     ALLOCATE(EdgeNodes % x(en), EdgeNodes % y(en), EdgeNodes % z(en) )

     EdgeNodes % x = Mesh % Nodes % x(Edge % NodeIndexes)
     EdgeNodes % y = Mesh % Nodes % y(Edge % NodeIndexes)
     EdgeNodes % z = Mesh % Nodes % z(Edge % NodeIndexes)

     nd = GetElementNOFDOFs(Element)
     ALLOCATE( Temperature(nd), Basis(nd), ExtTemperature(nd), &
        TransferCoeff(en), x(en), y(en), z(en), EdgeBasis(nd), &
        dBasisdx(nd,3), NodalConductivity(nd), Flux(nd), &
        NodalEmissivity(nd), Indexes(nd) )

     nd = GetElementDOFs(Indexes,Element)

     ALLOCATE(Nodes % x(nd), Nodes % y(nd), Nodes % z(nd) )
     Nodes % x(1:nd) = Mesh % Nodes % x(Indexes(1:nd))
     Nodes % y(1:nd) = Mesh % Nodes % y(Indexes(1:nd))
     Nodes % z(1:nd) = Mesh % Nodes % z(Indexes(1:nd))


     DO l = 1,en
       DO k = 1,pn
          IF ( Edge % NodeIndexes(l) == Element % NodeIndexes(k) ) THEN
             x(l) = Element % TYPE % NodeU(k)
             y(l) = Element % TYPE % NodeV(k)
             z(l) = Element % TYPE % NodeW(k)
             EXIT
          END IF
       END DO
     END DO
!
!    Integrate square of residual over boundary element:
!    ---------------------------------------------------

     Indicator    = 0.0d0
     EdgeLength   = 0.0d0
     ResidualNorm = 0.0d0

     DO j=1,Model % NumberOfBCs
        IF ( Edge % BoundaryInfo % Constraint /= Model % BCs(j) % Tag ) CYCLE

!       IF ( .NOT. ListGetLogical( Model % BCs(j) % Values, &
!                 'Heat Flux BC', Found ) ) CYCLE

!
!       Check if dirichlet BC given:
!       ----------------------------
        s = ListGetConstReal( Model % BCs(j) % Values,'Temperature',Dirichlet )


!       Get various flux bc options:
!       ----------------------------

!       ...given flux:
!       --------------
        Flux(1:en) = ListGetReal( Model % BCs(j) % Values, &
          'Heat Flux', en, Edge % NodeIndexes, Found )

!       ...convective heat transfer:
!       ----------------------------
        TransferCoeff(1:en) =  ListGetReal( Model % BCs(j) % Values, &
          'Heat Transfer Coefficient', en, Edge % NodeIndexes, Found )

        ExtTemperature(1:En) = ListGetReal( Model % BCs(j) % Values, &
          'External Temperature', en, Edge % NodeIndexes, Found )

!       ...black body radiation:
!       ------------------------
        Emissivity      = 0.0d0
        StefanBoltzmann = 0.0d0

        SELECT CASE(ListGetString(Model % BCs(j) % Values,'Radiation',Found))
           !------------------
           CASE( 'idealized' )
           !------------------

              NodalEmissivity(1:en) = ListGetReal( Model % BCs(j) % Values, &
                   'Emissivity', en, Edge % NodeIndexes, Found)
              IF(.NOT. Found) THEN
                 NodalEmissivity(1:en) = GetParentMatProp( 'Emissivity', Edge)
              END IF
              Emissivity = SUM( NodalEmissivity(1:en)) / en

              StefanBoltzMann = &
                  ListGetConstReal( Model % Constants,'Stefan Boltzmann',UnfoundFatal=.TRUE. )

           !---------------------
           CASE( 'diffuse gray' )
           !---------------------

              NodalEmissivity(1:en) = ListGetReal( Model % BCs(j) % Values, &
                   'Emissivity', en, Edge % NodeIndexes, Found)
              IF(.NOT. Found) THEN
                 NodalEmissivity(1:en) = GetParentMatProp( 'Emissivity', Edge)
              END IF
              Emissivity = SUM( NodalEmissivity(1:en)) / en

              StefanBoltzMann = &
                    ListGetConstReal( Model % Constants,'Stefan Boltzmann' )

              ExtTemperature(1:en) =  ComputeRadiationLoad( Model, &
                      Mesh, Edge, Quant, Perm, Emissivity )
        END SELECT

!       get material parameters:
!       ------------------------
        k = ListGetInteger(Model % Bodies(Element % BodyId) % Values,'Material', &
                    minv=1, maxv=Model % NumberOFMaterials)

        CALL ListGetRealArray( Model % Materials(k) % Values, &
               'Heat Conductivity', Hwrk, en, Edge % NodeIndexes )
        NodalConductivity(1:en) = Hwrk(1,1,1:en)

!       elementwise nodal solution:
!       ---------------------------
        nd = GetElementDOFs(Indexes,Element)
        Temperature(1:nd) = Quant(Perm(Indexes(1:nd)))

!       do the integration:
!       -------------------
        EdgeLength   = 0.0d0
        ResidualNorm = 0.0d0

        IntegStuff = GaussPoints(Edge)

        DO t=1,IntegStuff % n
           u = IntegStuff % u(t)
           v = IntegStuff % v(t)
           w = IntegStuff % w(t)

           stat = ElementInfo( Edge, EdgeNodes, u, v, w, detJ, &
                    EdgeBasis, dBasisdx )
           Normal = NormalVector( Edge, EdgeNodes, u, v, .TRUE. )

           IF ( CurrentCoordinateSystem() == Cartesian ) THEN
              s = IntegStuff % s(t) * detJ
           ELSE
              gx = SUM( EdgeBasis(1:en) * EdgeNodes % x(1:en) )
              gy = SUM( EdgeBasis(1:en) * EdgeNodes % y(1:en) )
              gz = SUM( EdgeBasis(1:en) * EdgeNodes % z(1:en) )
              CALL CoordinateSystemInfo( Metric, SqrtMetric, &
                         Symb, dSymb, gx, gy, gz )
              s = IntegStuff % s(t) * detJ * SqrtMetric
           END IF

!
!          Integration point in parent element local
!          coordinates:
!          -----------------------------------------
           u = SUM( EdgeBasis(1:en) * x(1:en) )
           v = SUM( EdgeBasis(1:en) * y(1:en) )
           w = SUM( EdgeBasis(1:en) * z(1:en) )
           stat = ElementInfo(Element,Nodes, u, v, w, detJ,Basis,dBasisdx )

!
!          Heat conductivity at the integration point:
!          --------------------------------------------
           Conductivity = SUM( NodalConductivity(1:en) * EdgeBasis(1:en) )
!
!          given flux at integration point:
!          --------------------------------
           Residual = -SUM( Flux(1:en) * EdgeBasis(1:en) )

!          convective ...:
!          ----------------
           Residual = Residual + SUM(TransferCoeff(1:en) * EdgeBasis(1:en)) * &
                     ( SUM( Temperature(1:nd) * Basis(1:nd) ) - &
                       SUM( ExtTemperature(1:en) * EdgeBasis(1:en) ) )

!          black body radiation...:
!          -------------------------
           Residual = Residual + &
                Emissivity * StefanBoltzmann * &
                     ( SUM( Temperature(1:nd) * Basis(1:nd) ) ** 4 - &
                       SUM( ExtTemperature(1:en) * EdgeBasis(1:en) ) ** 4 )

!          flux given by the computed solution, and
!          force norm for scaling the residual:
!          -----------------------------------------
           IF ( CurrentCoordinateSystem() == Cartesian ) THEN
              DO k=1,dim
                 Residual = Residual + Conductivity  * &
                    SUM( dBasisdx(1:nd,k) * Temperature(1:nd) ) * Normal(k)

                 Gnorm = Gnorm + s * (Conductivity * &
                       SUM(dBasisdx(1:nd,k) * Temperature(1:nd)) * Normal(k))**2
              END DO
           ELSE
              DO k=1,dim
                 DO l=1,dim
                    Residual = Residual + Metric(k,l) * Conductivity  * &
                       SUM( dBasisdx(1:nd,k) * Temperature(1:nd) ) * Normal(l)

                    Gnorm = Gnorm + s * (Metric(k,l) * Conductivity * &
                      SUM(dBasisdx(1:nd,k) * Temperature(1:nd) ) * Normal(l))**2
                 END DO
              END DO
           END IF

           EdgeLength   = EdgeLength + s
           IF ( .NOT. Dirichlet ) THEN
              ResidualNorm = ResidualNorm + s * Residual ** 2
           END IF
        END DO
        EXIT
     END DO

     IF ( CoordinateSystemDimension() == 3 ) EdgeLength = SQRT(EdgeLength)

!    Gnorm = EdgeLength * Gnorm
     Indicator = EdgeLength * ResidualNorm
!------------------------------------------------------------------------------
   END SUBROUTINE HeatSolver_Boundary_Residual
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
  SUBROUTINE HeatSolver_Edge_Residual(Model,Edge,Mesh,Quant,Perm, Indicator )
!------------------------------------------------------------------------------
     USE DefUtils
     IMPLICIT NONE

     TYPE(Model_t) :: Model
     INTEGER :: Perm(:)
     REAL(KIND=dp) :: Quant(:), Indicator(2)
     TYPE(Mesh_t) :: Mesh
     TYPE(Element_t) :: Edge
!------------------------------------------------------------------------------
     TYPE(Nodes_t) :: Nodes, EdgeNodes
     TYPE(Element_t), POINTER :: Element
     INTEGER :: i,j,k,l,n,t,dim,En,Pn,nd
     INTEGER, ALLOCATABLE :: Indexes(:)
     LOGICAL :: stat
     REAL(KIND=dp), POINTER :: Hwrk(:,:,:)
     REAL(KIND=dp) :: SqrtMetric, Metric(3,3), Symb(3,3,3), dSymb(3,3,3,3)
     REAL(KIND=dp), ALLOCATABLE :: NodalConductivity(:), x(:), y(:), z(:), &
            EdgeBasis(:), Basis(:), dBasisdx(:,:), Temperature(:)
     REAL(KIND=dp) :: Grad(3,3), Normal(3), EdgeLength, Jump, Conductivity
     REAL(KIND=dp) :: u, v, w, s, detJ
     REAL(KIND=dp) :: ResidualNorm
     TYPE(GaussIntegrationPoints_t), TARGET :: IntegStuff

     LOGICAL :: First = .TRUE.
     SAVE Hwrk, First
!------------------------------------------------------------------------------

     !    Initialize:
     !    -----------
     IF ( First ) THEN
        First = .FALSE.
        NULLIFY( Hwrk )
     END IF

     SELECT CASE( CurrentCoordinateSystem() )
        CASE( AxisSymmetric, CylindricSymmetric )
           dim = 3
        CASE DEFAULT
           dim = CoordinateSystemDimension()
     END SELECT

     Metric = 0.0d0
     DO i = 1,3
        Metric(i,i) = 1.0d0
     END DO
     Grad = 0.0d0
!
!    ---------------------------------------------

     n = Mesh % MaxElementDOFs
     ALLOCATE( Nodes % x(n), Nodes % y(n), Nodes % z(n) )

     en = Edge % TYPE % NumberOfNodes
     ALLOCATE( EdgeNodes % x(en), EdgeNodes % y(en), EdgeNodes % z(en) )

     EdgeNodes % x = Mesh % Nodes % x(Edge % NodeIndexes)
     EdgeNodes % y = Mesh % Nodes % y(Edge % NodeIndexes)
     EdgeNodes % z = Mesh % Nodes % z(Edge % NodeIndexes)

     ALLOCATE( NodalConductivity(en), EdgeBasis(en), Basis(n), &
        dBasisdx(n,3), x(en), y(en), z(en), Temperature(n), Indexes(n) )

!    Integrate square of jump over edge:
!    -----------------------------------
     ResidualNorm = 0.0d0
     EdgeLength   = 0.0d0
     Indicator    = 0.0d0

     IntegStuff = GaussPoints( Edge )

     DO t=1,IntegStuff % n

        u = IntegStuff % u(t)
        v = IntegStuff % v(t)
        w = IntegStuff % w(t)

        stat = ElementInfo( Edge, EdgeNodes, u, v, w, detJ, &
             EdgeBasis, dBasisdx )

        Normal = NormalVector( Edge, EdgeNodes, u, v, .FALSE. )

        IF ( CurrentCoordinateSystem() == Cartesian ) THEN
           s = IntegStuff % s(t) * detJ
        ELSE
           u = SUM( EdgeBasis(1:en) * EdgeNodes % x(1:en) )
           v = SUM( EdgeBasis(1:en) * EdgeNodes % y(1:en) )
           w = SUM( EdgeBasis(1:en) * EdgeNodes % z(1:en) )

           CALL CoordinateSystemInfo( Metric, SqrtMetric, &
                      Symb, dSymb, u, v, w )
           s = IntegStuff % s(t) * detJ * SqrtMetric
        END IF

        !
        ! Compute flux over the edge as seen by elements
        ! on both sides of the edge:
        ! ----------------------------------------------
        DO i = 1,2
           SELECT CASE(i)
              CASE(1)
                 Element => Edge % BoundaryInfo % Left
              CASE(2)
                 Element => Edge % BoundaryInfo % Right
           END SELECT
!
!          Can this really happen (maybe it can...)  ?
!          -------------------------------------------
           IF ( ANY( Perm( Element % NodeIndexes ) <= 0 ) ) CYCLE
!
!          Next, get the integration point in parent
!          local coordinates:
!          -----------------------------------------
           pn = Element % TYPE % NumberOfNodes

           DO j = 1,en
              DO k = 1,pn
                 IF ( Edge % NodeIndexes(j) == Element % NodeIndexes(k) ) THEN
                    x(j) = Element % TYPE % NodeU(k)
                    y(j) = Element % TYPE % NodeV(k)
                    z(j) = Element % TYPE % NodeW(k)
                    EXIT
                 END IF
              END DO
           END DO

           u = SUM(EdgeBasis(1:en) * x(1:en))
           v = SUM(EdgeBasis(1:en) * y(1:en))
           w = SUM(EdgeBasis(1:en) * z(1:en))
!
!          Get parent element basis & derivatives at the integration point:
!          -----------------------------------------------------------------
           nd = GetElementDOFs(Indexes,Element)
           Nodes % x(1:nd) = Mesh % Nodes % x(Indexes(1:nd))
           Nodes % y(1:nd) = Mesh % Nodes % y(Indexes(1:nd))
           Nodes % z(1:nd) = Mesh % Nodes % z(Indexes(1:nd))

           stat = ElementInfo(Element,Nodes,u,v,w,detJ,Basis,dBasisdx)
!
!          Material parameters:
!          --------------------
           k = ListGetInteger( Model % Bodies( &
                    Element % BodyId) % Values, 'Material', &
                     minv=1, maxv=Model % NumberOFMaterials )

           CALL ListGetRealArray( Model % Materials(k) % Values, &
                   'Heat Conductivity', Hwrk,en, Edge % NodeIndexes )

           NodalConductivity(1:en) = Hwrk( 1,1,1:en )
           Conductivity = SUM(NodalConductivity(1:en) * EdgeBasis(1:en))
!
!          Temperature at element nodal points:
!          ------------------------------------
           Temperature(1:nd) = Quant( Perm(Indexes(1:nd)) )
!
!          Finally, the flux:
!          ------------------
           DO j=1,dim
              Grad(j,i) = Conductivity * SUM( dBasisdx(1:nd,j) * Temperature(1:nd) )
           END DO
        END DO

!       Compute squre of the flux jump:
!       -------------------------------
        EdgeLength  = EdgeLength + s
        Jump = 0.0d0
        DO k=1,dim
           IF ( CurrentCoordinateSystem() == Cartesian ) THEN
              Jump = Jump + (Grad(k,1) - Grad(k,2)) * Normal(k)
           ELSE
              DO l=1,dim
                 Jump = Jump + &
                       Metric(k,l) * (Grad(k,1) - Grad(k,2)) * Normal(l)
              END DO
           END IF
        END DO
        ResidualNorm = ResidualNorm + s * Jump ** 2
     END DO

     IF (dim==3) EdgeLength = SQRT(EdgeLength)
     Indicator = EdgeLength * ResidualNorm
!------------------------------------------------------------------------------
   END SUBROUTINE HeatSolver_Edge_Residual
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
   SUBROUTINE HeatSolver_Inside_Residual( Model, Element, Mesh, &
        Quant, Perm, Fnorm, Indicator )
!------------------------------------------------------------------------------
     USE DefUtils
!------------------------------------------------------------------------------
     IMPLICIT NONE
!------------------------------------------------------------------------------
     TYPE(Model_t) :: Model
     INTEGER :: Perm(:)
     REAL(KIND=dp) :: Quant(:), Indicator(2), Fnorm
     TYPE(Mesh_t) :: Mesh
     TYPE(Element_t) :: Element
!------------------------------------------------------------------------------

     TYPE(Nodes_t) :: Nodes

     INTEGER :: i,j,k,l,n,t,dim,nd
     INTEGER, ALLOCATABLE :: Indexes(:)

     LOGICAL :: stat, Found, Compressible, VolSource
     TYPE( Variable_t ), POINTER :: Var

     REAL(KIND=dp), POINTER :: Hwrk(:,:,:)

     REAL(KIND=dp) :: SqrtMetric, Metric(3,3), Symb(3,3,3), dSymb(3,3,3,3)

     REAL(KIND=dp), ALLOCATABLE :: NodalDensity(:)
     REAL(KIND=dp), ALLOCATABLE :: NodalCapacity(:)
     REAL(KIND=dp), ALLOCATABLE :: NodalConductivity(:)
     REAL(KIND=dp), ALLOCATABLE :: Velo(:,:), Pressure(:)
     REAL(KIND=dp), ALLOCATABLE :: NodalSource(:), Temperature(:), PrevTemp(:)
     REAL(KIND=dp), ALLOCATABLE :: Basis(:), dBasisdx(:,:), ddBasisddx(:,:,:)

     REAL(KIND=dp) :: u, v, w, s, detJ, Density, Capacity

     REAL(KIND=dp) :: SpecificHeatRatio, ReferencePressure, dt
     REAL(KIND=dp) :: Residual, ResidualNorm, Area, Conductivity

     TYPE( ValueList_t ), POINTER :: Material

     TYPE(GaussIntegrationPoints_t), TARGET :: IntegStuff

     LOGICAL :: First = .TRUE.
     SAVE Hwrk, First
!------------------------------------------------------------------------------

!    Initialize:
!    -----------
     Indicator = 0.0d0
     Fnorm     = 0.0d0
!
!    Check if this eq. computed in this element:
!    -------------------------------------------
     IF (ANY(Perm(Element % NodeIndexes) <= 0)) RETURN

     IF ( First ) THEN
        First = .FALSE.
        NULLIFY( Hwrk )
     END IF

     Metric = 0.0d0
     DO i=1,3
        Metric(i,i) = 1.0d0
     END DO

     SELECT CASE( CurrentCoordinateSystem() )
        CASE( AxisSymmetric, CylindricSymmetric )
           dim = 3
        CASE DEFAULT
           dim = CoordinateSystemDimension()
     END SELECT

!    Alllocate local arrays
!    ----------------------
     nd = GetElementNOFDOFs(Element)
     n = GetElementNOFNodes(Element)
     ALLOCATE( NodalDensity(nd), NodalCapacity(nd), NodalConductivity(nd),      &
         Velo(3,nd), Pressure(nd), NodalSource(nd), Temperature(nd), PrevTemp(nd), &
         Basis(nd), dBasisdx(nd,3), ddBasisddx(nd,3,3), Indexes(nd) )
!
!    Element nodal points:
!    ---------------------
     ALLOCATE( Nodes % x(nd), Nodes % y(nd), Nodes % z(nd) )

     nd = GetElementDOFs(Indexes,Element)
     Nodes % x = Mesh % Nodes % x(Indexes(1:nd))
     Nodes % y = Mesh % Nodes % y(Indexes(1:nd))
     Nodes % z = Mesh % Nodes % z(Indexes(1:nd))
!
!    Elementwise nodal solution:
!    ---------------------------
     Temperature(1:nd) = Quant(Perm(Indexes(1:nd)))
!
!    Check for time dep.
!    -------------------
     PrevTemp(1:nd) = Temperature(1:nd)
     dt = Model % Solver % dt
     IF ( ListGetString( Model % Simulation, 'Simulation Type') == 'transient' ) THEN
        Var => VariableGet( Model % Variables, 'Temperature', .TRUE. )
        PrevTemp(1:nd) = Var % PrevValues(Var % Perm(Indexes(1:nd)),1)
     END IF
!
!    Material parameters: conductivity, heat capacity and density
!    -------------------------------------------------------------
     k = ListGetInteger( Model % Bodies(Element % BodyId) % Values, 'Material', &
                     minv=1, maxv=Model % NumberOfMaterials )

     Material => Model % Materials(k) % Values

     CALL ListGetRealArray(Material,'Heat Conductivity',Hwrk,n,Element % NodeIndexes)
     NodalConductivity(1:n) = Hwrk( 1,1,1:n)
     NodalDensity(1:n) = GetReal(Material, 'Density', Found )
     NodalCapacity(1:n) = GetReal(Material, 'Heat Capacity', Found )
!
!    Check for compressible flow equations:
!    --------------------------------------
     Compressible = .FALSE.

     IF (  ListGetString( Material, 'Compressibility Model', Found ) == &
                 'perfect gas equation 1' ) THEN

        Compressible = .TRUE.

        Pressure = 0.0d0
        Var => VariableGet( Mesh % Variables, 'Pressure', .TRUE. )
        IF ( ASSOCIATED( Var ) ) THEN
           Pressure(1:n) = Var % Values(Var % Perm(Indexes(1:n)))
        END IF

        ReferencePressure = GetConstReal( Material, 'Reference Pressure' )
        SpecificHeatRatio = GetConstReal( Material, 'Specific Heat Ratio' )
        NodalDensity(1:n) =  (Pressure(1:n) + ReferencePressure) * SpecificHeatRatio / &
              ( (SpecificHeatRatio - 1) * NodalCapacity(1:n) * Temperature(1:n) )
     END IF
!
!    Get (possible) convection velocity at the nodes of the element:
!    ----------------------------------------------------------------
     k = ListGetInteger( Model % Bodies(Element % BodyId) % Values, 'Equation', &
                minv=1, maxv=Model % NumberOFEquations )

     Velo = 0.0d0
     SELECT CASE( ListGetString( Model % Equations(k) % Values, &
                         'Convection', Found ) )

        !-----------------
        CASE( 'constant' )
        !-----------------

           Velo(1,1:n) = GetReal( Material, 'Convection Velocity 1',Found )
           Velo(2,1:n) = GetReal( Material, 'Convection Velocity 2',Found )
           Velo(3,1:n) = GetReal( Material, 'Convection Velocity 3',Found )

        !-----------------
        CASE( 'computed' )
        !-----------------

           Var => VariableGet( Mesh % Variables, 'Velocity 1', .TRUE. )
           IF ( ASSOCIATED( Var ) ) THEN
              IF ( ALL(Var % Perm(Indexes(1:n)) > 0 ) ) THEN
                 Velo(1,1:n) = Var % Values(Var % Perm(Indexes(1:n)))
                 Var => VariableGet( Mesh % Variables, 'Velocity 2', .TRUE. )
                 IF ( ASSOCIATED( Var ) ) &
                    Velo(2,1:n) = Var % Values(Var % Perm(Indexes(1:n)) )
                 Var => VariableGet( Mesh % Variables, 'Velocity 3', .TRUE. )
                 IF ( ASSOCIATED( Var ) ) &
                    Velo(3,1:n) = Var % Values(Var % Perm(Indexes(1:n)))
              END IF
           END IF
     END SELECT

!
!    Heat source:
!    ------------
!
     k = ListGetInteger( &
         Model % Bodies(Element % BodyId) % Values,'Body Force',Found, &
                 1, Model % NumberOFBodyForces)

     NodalSource = 0.0d0
     IF( k > 0 ) THEN
       NodalSource(1:n) = GetReal( Model % BodyForces(k) % Values, &
           'Volumetric Heat Source',VolSource )
       IF( .NOT. VolSource ) THEN
         NodalSource(1:n) = GetReal( Model % BodyForces(k) % Values, &
             'Heat Source',  Found )
       END IF
     END IF

!
!    Integrate square of residual over element:
!    ------------------------------------------

     ResidualNorm = 0.0d0
     Area = 0.0d0

     IntegStuff = GaussPoints( Element )
     ddBasisddx = 0

     DO t=1,IntegStuff % n
        u = IntegStuff % u(t)
        v = IntegStuff % v(t)
        w = IntegStuff % w(t)

        stat = ElementInfo( Element, Nodes, u, v, w, detJ, &
            Basis, dBasisdx, ddBasisddx, .TRUE., .FALSE. )

        IF ( CurrentCoordinateSystem() == Cartesian ) THEN
           s = IntegStuff % s(t) * detJ
        ELSE
           u = SUM(Basis(1:nd) * Nodes % x(1:nd))
           v = SUM(Basis(1:nd) * Nodes % y(1:nd))
           w = SUM(Basis(1:nd) * Nodes % z(1:nd))

           CALL CoordinateSystemInfo( Metric, SqrtMetric, &
                       Symb, dSymb, u, v, w )
           s = IntegStuff % s(t) * detJ * SqrtMetric
        END IF

        Capacity     = SUM(NodalCapacity(1:n) * Basis(1:n))
        Density      = SUM(NodalDensity(1:n) * Basis(1:n))
        Conductivity = SUM(NodalConductivity(1:n) * Basis(1:n))
!
!       Residual of the convection-diffusion (heat) equation:
!        R = \rho * c_p * (@T/@t + u.grad(T)) - &
!            div(C grad(T)) + p div(u) - h,
!       ---------------------------------------------------
!
!       or more generally:
!
!        R = \rho * c_p * (@T/@t + u^j T_{,j}) - &
!          g^{jk} (C T_{,j}}_{,k} + p div(u) - h
!       ---------------------------------------------------
!

        IF( VolSource ) THEN
          Residual = -SUM( NodalSource(1:n) * Basis(1:n) )
        ELSE
          Residual = -Density * SUM( NodalSource(1:n) * Basis(1:n) )
        END IF

        IF ( CurrentCoordinateSystem() == Cartesian ) THEN
           DO j=1,dim
!
!             - grad(C).grad(T):
!             --------------------
!
              Residual = Residual - &
                 SUM( Temperature(1:nd) * dBasisdx(1:nd,j) ) * &
                 SUM( NodalConductivity(1:n) * dBasisdx(1:n,j) )

!
!             - C div(grad(T)):
!             -------------------
!
              Residual = Residual - Conductivity * &
                 SUM( Temperature(1:nd) * ddBasisddx(1:nd,j,j) )
           END DO
        ELSE
           DO j=1,dim
              DO k=1,dim
!
!                - g^{jk} C_{,k}T_{j}:
!                ---------------------
!
                 Residual = Residual - Metric(j,k) * &
                    SUM( Temperature(1:nd) * dBasisdx(1:nd,j) ) * &
                    SUM( NodalConductivity(1:n) * dBasisdx(1:n,k) )

!
!                - g^{jk} C T_{,jk}:
!                -------------------
!
                 Residual = Residual - Metric(j,k) * Conductivity * &
                    SUM( Temperature(1:nd) * ddBasisddx(1:nd,j,k) )
!
!                + g^{jk} C {_jk^l} T_{,l}:
!                ---------------------------
                 DO l=1,dim
                    Residual = Residual + Metric(j,k) * Conductivity * &
                      Symb(j,k,l) * SUM( Temperature(1:nd) * dBasisdx(1:nd,l) )
                 END DO
              END DO
           END DO
        END IF

!       + \rho * c_p * (@T/@t + u.grad(T)):
!       -----------------------------------
        Residual = Residual + Density * Capacity *  &
           SUM((Temperature(1:nd)-PrevTemp(1:nd))*Basis(1:nd)) / dt

        DO j=1,dim
           Residual = Residual + &
              Density * Capacity * SUM(Velo(j,1:n) * Basis(1:n)) * &
                    SUM( Temperature(1:nd) * dBasisdx(1:nd,j) )
        END DO


        IF ( Compressible ) THEN
!
!          + p div(u) or p u^j_{,j}:
!          -------------------------
!
           DO j=1,dim
              Residual = Residual + &
                 SUM( Pressure(1:n) * Basis(1:n) ) * &
                      SUM( Velo(j,1:n) * dBasisdx(1:n,j) )

              IF ( CurrentCoordinateSystem() /= Cartesian ) THEN
                 DO k=1,dim
                    Residual = Residual + &
                       SUM( Pressure(1:n) * Basis(1:n) ) * &
                           Symb(j,k,j) * SUM( Velo(k,1:n) * Basis(1:n) )
                 END DO
              END IF
           END DO
        END IF

!
!       Compute also force norm for scaling the residual:
!       -------------------------------------------------
        DO i=1,dim
           Fnorm = Fnorm + s * (Density *SUM(NodalSource(1:n)*Basis(1:n)))**2
        END DO

        Area = Area + s
        ResidualNorm = ResidualNorm + s *  Residual ** 2
     END DO

!    Fnorm = Element % hk**2 * Fnorm
     Indicator = Element % hK**2 * ResidualNorm
!------------------------------------------------------------------------------
   END SUBROUTINE HeatSolver_Inside_Residual
!------------------------------------------------------------------------------

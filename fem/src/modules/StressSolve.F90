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
! *  Module containing a solver for linear stress equations.
! *
! ******************************************************************************
! *
! *  Authors: Juha Ruokolainen, Mikko Lyly, Peter Råback
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 08 Jun 1997
! *
! *****************************************************************************/


!------------------------------------------------------------------------------
!> Initialization for the primary solver: StressSolver.
!------------------------------------------------------------------------------
!> THE FRONT.
!>
!> This solver's assembly has moved into ElasticSolve, which now contains it as a
!> verified special case: with "Large Deflection = False" the two agree to round-off
!> on every test of this one, the swap survey having been the instrument for saying
!> so. What is left here is a front. It sets that kinematic default, carries the few
!> keywords the two solvers spell differently, and hands the same Solver_t to
!> ElasticSolve's entry points.
!>
!> The delegation goes through GetProcAddr and ExecSolver, which is how the core
!> itself invokes a solver, so nothing links StressSolve.so against ElasticSolve.so
!> and either can be rebuilt alone.
!>
!> Old sifs keep working unchanged, which is the whole point: a sif naming
!> "StressSolve" "StressSolver", and one naming the built-in equation
!> "Stress Analysis" that the core maps to the same pair, both arrive here.
!>
!> "Legacy Assembly = Logical True" in the solver section runs the old assembly
!> instead, which is what makes the change reversible one sif at a time and lets the
!> two be compared without rebuilding anything. The code it reaches is untouched.
!------------------------------------------------------------------------------
MODULE StressSolveFront
  USE DefUtils
  USE LoadMod, ONLY: ExecSolver
  IMPLICIT NONE

CONTAINS

!------------------------------------------------------------------------------
!> Whether this sif asks for the old assembly rather than the front.
!------------------------------------------------------------------------------
  FUNCTION LegacyAssembly( Solver ) RESULT( Legacy )
    TYPE(Solver_t) :: Solver
    LOGICAL :: Legacy, Found

    Legacy = ListGetLogical( Solver % Values, 'Legacy Assembly', Found )
  END FUNCTION LegacyAssembly

!------------------------------------------------------------------------------
!> Call one of ElasticSolve's entry points with this solver. The name is resolved
!> at run time, as the core resolves any solver, so the two shared objects stay
!> independent of one another.
!------------------------------------------------------------------------------
  SUBROUTINE DelegateToElasticSolve( Entry, Model, Solver, dt, Transient )
    CHARACTER(LEN=*) :: Entry
    TYPE(Model_t) :: Model
    TYPE(Solver_t) :: Solver
    REAL(KIND=dp) :: dt
    LOGICAL :: Transient

    TYPE(C_FUNPTR) :: Proc

    Proc = GetProcAddr( 'ElasticSolve '//TRIM(Entry), abort = .FALSE. )
    IF ( .NOT. C_ASSOCIATED( Proc ) ) CALL Fatal( 'StressSolver', &
        'This solver is a front for ElasticSolve and "'//TRIM(Entry)//'" could not '// &
        'be found. Is ElasticSolve.so installed beside StressSolve.so?' )

    CALL ExecSolver( Proc, Model, Solver, dt, Transient )
  END SUBROUTINE DelegateToElasticSolve

!------------------------------------------------------------------------------
!> The keywords the two solvers do not share, mapped once before ElasticSolve's own
!> initialization reads them.
!------------------------------------------------------------------------------
  SUBROUTINE MapStressSolveKeywords( Solver )
    TYPE(Solver_t) :: Solver

    TYPE(ValueList_t), POINTER :: Params
    LOGICAL :: Found

    Params => Solver % Values

    ! THE KINEMATICS, and the one mapping that decides whether any of the rest
    ! matters: this solver is a small strain one and ElasticSolve defaults to finite
    ! strain. ListAddNew rather than ListAdd, so a sif that asks for the geometrically
    ! nonlinear kinematics through this front is taken at its word.
    CALL ListAddNewLogical( Params, 'Large Deflection', .FALSE. )

    ! The stress projection shares the "stress:" keyword namespace in both solvers,
    ! and this is the one default the old initialization set for it.
    CALL ListAddNewLogical( Params, 'stress: Linear System Save', .FALSE. )

    ! Superseded rather than ported: the library computes the velocity of any
    ! solver's own variable from "Calculate Velocity", so the solver level keyword
    ! and its "Displacement Velocity" have no work left to do. Said out loud because
    ! the variable NAME differs, which a sif may depend on.
    IF ( ListGetLogical( Params, 'Calculate Velocities', Found ) ) CALL Warn( 'StressSolver', &
        '"Calculate Velocities" is superseded by the library keyword '// &
        '"Calculate Velocity", which computes the velocity of this solver''s own '// &
        'variable. The variable is then named after it rather than '// &
        '"Displacement Velocity".' )

    ! The block preconditioner's Schur variable was set up here for a Maxwell
    ! material only, and no sif in the tree combines the two. Warned rather than
    ! carried, so that a sif which does combine them is not left wondering.
    IF ( ListGetLogical( Params, 'Block Preconditioner', Found ) .AND. &
        ListGetLogicalAnyMaterial( CurrentModel, 'Maxwell material' ) ) &
        CALL Warn( 'StressSolver', 'The "elast schur" block preconditioner variable '// &
        'this solver used to declare for a Maxwell material is not set up by the '// &
        'front; declare "Block Matrix Schur Variable" in the sif if it is wanted.' )
  END SUBROUTINE MapStressSolveKeywords

END MODULE StressSolveFront


!------------------------------------------------------------------------------
!> The front's three entry points. Each either delegates or, when the sif asks for
!> it, runs the old assembly it shares this file with.
!------------------------------------------------------------------------------
SUBROUTINE StressSolver_Init0( Model,Solver,dt,Transient )
  USE StressSolveFront
  IMPLICIT NONE
  TYPE(Model_t)  :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  INTERFACE
    SUBROUTINE StressSolverLegacy_Init0( Model,Solver,dt,Transient )
      USE Types
      TYPE(Model_t)  :: Model
      TYPE(Solver_t) :: Solver
      REAL(KIND=dp) :: dt
      LOGICAL :: Transient
    END SUBROUTINE StressSolverLegacy_Init0
  END INTERFACE

  IF ( LegacyAssembly( Solver ) ) THEN
    CALL StressSolverLegacy_Init0( Model, Solver, dt, Transient )
    RETURN
  END IF

  CALL MapStressSolveKeywords( Solver )
  CALL DelegateToElasticSolve( 'ElasticSolver_Init0', Model, Solver, dt, Transient )
END SUBROUTINE StressSolver_Init0


SUBROUTINE StressSolver_Init( Model,Solver,dt,Transient )
  USE StressSolveFront
  IMPLICIT NONE
  TYPE(Model_t)  :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  INTERFACE
    SUBROUTINE StressSolverLegacy_Init( Model,Solver,dt,Transient )
      USE Types
      TYPE(Model_t)  :: Model
      TYPE(Solver_t) :: Solver
      REAL(KIND=dp) :: dt
      LOGICAL :: Transient
    END SUBROUTINE StressSolverLegacy_Init
  END INTERFACE

  IF ( LegacyAssembly( Solver ) ) THEN
    CALL StressSolverLegacy_Init( Model, Solver, dt, Transient )
    RETURN
  END IF

  ! Also here, and not only in _Init0: a sif that names the built-in equation
  ! "Stress Analysis" instead of a Procedure gets its Procedure keyword from the core
  ! AFTER the _Init0 pass has been and gone, so _Init0 never runs for it. This is the
  ! entry point both routes reach.
  CALL MapStressSolveKeywords( Solver )
  CALL DelegateToElasticSolve( 'ElasticSolver_Init', Model, Solver, dt, Transient )
END SUBROUTINE StressSolver_Init


SUBROUTINE StressSolver( Model,Solver,dt,Transient )
  USE StressSolveFront
  IMPLICIT NONE
  TYPE(Model_t)  :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  INTERFACE
    SUBROUTINE StressSolverLegacy( Model,Solver,dt,Transient )
      USE Types
      TYPE(Model_t)  :: Model
      TYPE(Solver_t), TARGET :: Solver
      REAL(KIND=dp) :: dt
      LOGICAL :: Transient
    END SUBROUTINE StressSolverLegacy
  END INTERFACE

  IF ( LegacyAssembly( Solver ) ) THEN
    CALL StressSolverLegacy( Model, Solver, dt, Transient )
    RETURN
  END IF

  CALL MapStressSolveKeywords( Solver )
  CALL DelegateToElasticSolve( 'ElasticSolver', Model, Solver, dt, Transient )
END SUBROUTINE StressSolver


!------------------------------------------------------------------------------
SUBROUTINE StressSolverLegacy_Init0( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
    USE DefUtils
    IMPLICIT NONE

    TYPE(Model_t)  :: Model
    TYPE(Solver_t) :: Solver
    REAL(KIND=dp) :: dt
    LOGICAL :: Transient
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: SolverParams
!------------------------------------------------------------------------------

    SolverParams => GetSolverParams()

    CALL ListAddLogical( SolverParams,'Solid Solver',.TRUE.)

!------------------------------------------------------------------------------
  END SUBROUTINE StressSolverLegacy_Init0
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Initialization for the primary solver: StressSolver.
!------------------------------------------------------------------------------
SUBROUTINE StressSolverLegacy_Init( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
    USE DefUtils
    USE StressLocal, ONLY: SymTensorComponents, StressFieldDefinition
    IMPLICIT NONE

    TYPE(Model_t)  :: Model
    TYPE(Solver_t) :: Solver
    REAL(KIND=dp) :: DT
    LOGICAL :: Transient
!------------------------------------------------------------------------------
    INTEGER :: dim,i
    TYPE(ValueList_t), POINTER :: SolverParams
    LOGICAL :: Found, CalculateStrains, CalcPrincipalAngle, CalcPrincipalAll, &
         CalcStressAll, CalcPrincipalStrain, CalcVelocities, MaxwellMaterial, &
         CSymmetry
    CHARACTER :: DimensionString

!------------------------------------------------------------------------------
    CALL Info( 'StressSolve_init', '--------------------------------------------------',Level=4 )
    CALL Info( 'StressSolve_init', 'Solving displacements from linear elasticity model',Level=4 )
    CALL Info( 'StressSolve_init', '--------------------------------------------------',Level=4 )
    SolverParams => GetSolverParams()

    dim = CoordinateSystemDimension()
    CALL ListAddNewString( SolverParams, 'Variable', '-dofs '//I2S(dim)//' Displacement' )

    MaxwellMaterial = ListGetLogicalAnyMaterial(Model, 'Maxwell material')
    IF (.NOT.MaxwellMaterial) THEN
      MaxwellMaterial = GetLogical(SolverParams, 'Maxwell material', Found )
      IF( MaxwellMaterial ) THEN
        DO i=1,Model % NumberOfMaterials
          CALL ListAddLogical( Model % Materials(i) % Values, 'Maxwell material', .TRUE.)
        END DO
      END IF
    END IF

    IF( MaxwellMaterial ) THEN
      CALL ListAddString(SolverParams, 'Timestepping Method', 'BDF' )
      CALL ListAddInteger(SolverParams, 'BDF Order', 1 )
      CALL ListAddInteger(SolverParams, 'Time derivative Order', 1)

      ! The lag stress is a symmetric tensor, so only its independent components
      ! are stored. In the axisymmetric case that is what makes room for the hoop
      ! component at all: the full 2x2 layout used before had no slot for it.
      ! StressCompose sizes its indexing by the same rule and checks the two agree.
      CSymmetry = CurrentCoordinateSystem() == AxisSymmetric .OR. &
          CurrentCoordinateSystem() == CylindricSymmetric

      ! Axisymmetry is the case that has to carry the hoop component of the lag
      ! stress, and carrying it makes the incompressible formulation diverge: the
      ! pressure reaches the hoop equation both through the lag stress and through
      ! the mixed formulation. While the components were stored as a full block
      ! there was no room for the hoop term, so it was quietly dropped and the
      ! scheme stayed stable by solving a different model instead. Neither answer
      ! is worth handing back, so refuse the combination rather than pick one.
      IF( CSymmetry .AND. GetLogical( SolverParams, 'Incompressible', Found ) ) THEN
        CALL Fatal( 'StressSolve_init', 'Maxwell material with "Incompressible" is not '// &
            'supported in axisymmetric coordinates' )
      END IF

      CALL ListAddString( SolverParams, &
          NextFreeKeyword('Exported Variable ',SolverParams), &
          '-dofs '//i2s(SymTensorComponents(dim,CSymmetry))//' -ip ve_stress' )

      i = GetInteger( SolverParams, 'Nonlinear System Min Iterations', Found )
      CALL ListAddInteger( SolverParams, 'Nonlinear System Min Iterations', MAX(i,2) )

      i = GetInteger( SolverParams, 'Nonlinear System Max Iterations', Found )
      CALL ListAddInteger( SolverParams, 'Nonlinear System Max Iterations', MAX(i,2) )

      ! Create solver related to variable "elast schur" when using block preconditioning
      ! These keywords ensure that the matrix is truly used in the library version of the
      ! block solver.
      IF( ListGetLogical( SolverParams,'Block Preconditioner',Found ) ) THEN
        CALL ListAddNewString( SolverParams,'Block Matrix Schur Variable','elast schur')
        CALL ListAddNewLogical(SolverParams,'elast schur: Variable Output',.FALSE.)
      END IF
    END IF

    CALL ListAddNewInteger( SolverParams, 'Time derivative order', 2 )

    CALL ListAddNewLogical( SolverParams,'Displace Mesh At Init',.TRUE.)
    ! The rigid body modes are the near null space here: the parallel coarse
    ! correction ('Linear System Coarse Correction') uses them unless told not to.
    CALL ListAddNewLogical( SolverParams,'Linear System Coarse Rigid Body Modes',.TRUE.)

    CalculateStrains = GetLogical(SolverParams, 'Calculate Strains', Found)
    CalcPrincipalAngle = GetLogical(SolverParams, 'Calculate PAngle', Found)
    CalcPrincipalAll = GetLogical(SolverParams, 'Calculate Principal', Found)
    CalcStressAll = GetLogical( SolverParams, 'Calculate Stresses',Found )
    IF(CalcPrincipalAngle) CalcPrincipalAll = .TRUE. ! can't calculate angle without principal
    IF(CalcPrincipalAll)   CalcStressAll = .TRUE. ! can't calculate principal without components
    CalcPrincipalStrain = CalculateStrains .AND. CalcPrincipalAll
    IF (CalculateStrains) CalcStressAll = .TRUE. ! TO DO: Strain computation shouldn't trigger stress

    IF (Transient) THEN
      CalcVelocities = GetLogical(SolverParams, 'Calculate Velocities', Found)
    ELSE
      CalcVelocities = .FALSE.
    END IF

    ! If stress computation is requested somewhere then enforce it
    IF( .NOT. ( CalcStressAll .OR. CalculateStrains) ) THEN
      CalcStressAll = ListGetLogicalAnyEquation( Model,'Calculate Stresses')
      IF( CalcStressAll ) CALL ListAddLogical( SolverParams,'Calculate Stresses',.TRUE.)
    END IF

    IF ( CalcStressAll ) THEN
      ! The 23 and 13 shears are identically zero in two dimensions and are not
      ! stored there; zz is, being nonzero under plane strain. See
      ! SymTensorOutputComponents, which the assembly indexes with.
      CALL ListAddString( SolverParams,&
          NextFreeKeyword('Exported Variable ',SolverParams), &
          TRIM(StressFieldDefinition('Stress',dim)) )
      CALL ListAddString( SolverParams,&
          NextFreeKeyword('Exported Variable ',SolverParams), &
          'vonMises' )

      IF(CalcPrincipalAll) THEN
        CALL ListAddString( SolverParams,&
            NextFreeKeyword('Exported Variable ',SolverParams), &
            'Principal Stress[Principal Stress:3]' )
        CALL ListAddString( SolverParams,&
            NextFreeKeyword('Exported Variable ',SolverParams), &
            'Tresca' )

        IF(CalcPrincipalAngle) THEN
          CALL ListAddString( SolverParams,&
              NextFreeKeyword('Exported Variable ',SolverParams), &
              '-dofs 9 Principal Angle' )
        END IF ! PrincipalAngle
      END IF !CalcPrincipalAll
    END IF ! CalcStressAll

    IF (CalculateStrains) THEN
      CALL ListAddString( SolverParams,&
          NextFreeKeyword('Exported Variable ',SolverParams), &
          TRIM(StressFieldDefinition('Strain',dim)) )
      IF (CalcPrincipalStrain) THEN
        CALL ListAddString( SolverParams,&
            NextFreeKeyword('Exported Variable ',SolverParams), &
            'Principal Strain[Principal Strain:3]' )
      END IF
    END IF

    IF (CalcVelocities) THEN
      CALL ListAddString( SolverParams,&
            NextFreeKeyword('Exported Variable ',SolverParams), &
            '-dofs '//I2S(dim)//' Displacement Velocity')
    END IF

    CALL ListAddLogical( SolverParams, 'stress: Linear System Save', .FALSE. )



!------------------------------------------------------------------------------
  END SUBROUTINE StressSolverLegacy_Init
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solves the elastic displacement assuming linear stress-strain relationship.
!> The solver is burdened with a plethora of different options. For example,
!> various kinds of stresses may be computed. Also some basic features for
!> model lumping and contact analysis exist.
!------------------------------------------------------------------------------
   SUBROUTINE StressSolverLegacy( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------

    USE CoordinateSystems
    USE StressLocal
    USE StressGeneral
    USE ModelLumping
    USE Adaptive
    USE DefUtils
    USE MainUtils

    IMPLICIT NONE
!------------------------------------------------------------------------------
     TYPE(Model_t)  :: Model
     TYPE(Solver_t), TARGET :: Solver
     LOGICAL ::  Transient
     REAL(KIND=dp) :: dt
!------------------------------------------------------------------------------
!    Local variables
!------------------------------------------------------------------------------
     INTEGER :: i,j,k,l,n,ntot,t,iter,STDOFs,istat, body_id

     TYPE(ValueList_t),POINTER :: SolverParams, Equation, Material, BodyForce, BC
     TYPE(Nodes_t) :: ElementNodes
     TYPE(Element_t),POINTER :: Element
     TYPE(Mesh_t),POINTER :: Mesh

     TYPE(Variable_t), POINTER :: ReferenceSol,DisplacementVelVar
     REAL(KIND=dp), POINTER :: DispValues(:)
     REAL(KIND=dp), ALLOCATABLE :: UpdateRef(:), Ref_rhs(:), NodalRefD(:)
     INTEGER :: RefDofs, indx
     LOGICAL, ALLOCATABLE :: UpdatePresent(:), UpdateActive(:)

     REAL(KIND=dp) :: UNorm,s, UzawaParameter

     INTEGER ::  MaxIter, MinIter, NoModes, DisplacementVelDOFs
     TYPE(Variable_t), POINTER :: StressSol, Var, TimeVar

     CHARACTER(LEN=MAX_NAME_LEN) :: TemperatureName

     REAL(KIND=dp), POINTER :: Temperature(:),Work(:,:,:), &
       VonMises(:), NodalStress(:), NodalStrain(:), StressComp(:), StrainComp(:), ContactPressure(:), &
       PrincipalStress(:), PrincipalStrain(:), Tresca(:), &   ! needed for principal strain calculation
       PrincipalAngle(:), PrincipalAngleComp(:), &            ! needed for principal angle calculation
       PrincipalStressComp(:), PrincipalStrainComp(:), &
       NormalDisplacement(:), TransformMatrix(:,:), UWrk(:,:), &
       RayleighAlpha(:), RayleighBeta(:), DisplacementVel(:)
     REAL(KIND=dp), POINTER CONTIG :: SaveRHS(:)

     REAL(KIND=dp), POINTER :: Displacement(:)

     REAL(KIND=dp) :: UnitNorm, Prevdt=-1, PrevTime=-1

     INTEGER, POINTER :: TempPerm(:),DisplPerm(:),StressPerm(:),&
          DisplacementVelPerm(:), NodeIndexes(:)

     LOGICAL :: Found,RayleighDamping, NormalSpring, NormalDamp
     LOGICAL :: PlaneStress, CalcStress, CalcStressAll, &
        CalcPrincipalAll, CalcPrincipalAngle, CalculateStrains, &
        CalcPrincipalStrain, CalcVelocities, Isotropic(2) = .TRUE.
     LOGICAL :: Contact = .FALSE.
     LOGICAL :: stat, stat2, stat3, RotateC, MeshDisplacementActive, &
                ConstantBulkSystem, ConstantBulkMatrix, ConstantBulkMatrixInUse, ConstantSystem, &
                UpdateSystem, GotHeatExp, Converged,&
                EvaluateAtIP(3) = .FALSE., EvaluateLoadAtIp = .FALSE., QuasiStationary = .FALSE.
     LOGICAL :: AllocationsDone = .FALSE., NormalTangential, HarmonicAnalysis
     LOGICAL :: StabilityAnalysis = .FALSE., UseModelLumping
     LOGICAL :: GeometricStiffness = .FALSE., EigenAnalysis=.FALSE., OrigEigenAnalysis, &
           Refactorize = .TRUE., Incompr

     TYPE(Solver_t), POINTER, SAVE :: SchurSolver => NULL()
     REAL(KIND=dp), ALLOCATABLE :: SchurMass(:,:), SchurForce(:)
     REAL(KIND=dp) :: ShearEff, SchurDiag, detJ
     REAL(KIND=dp), ALLOCATABLE :: SchurBasis(:), SchurdBasisdx(:,:)
     TYPE(GaussIntegrationPoints_t) :: IP
     LOGICAL :: BlockPrec, SchurMaxwell
     REAL(KIND=dp), ALLOCATABLE :: SchurVisc(:)

     REAL(KIND=dp),ALLOCATABLE:: MASS(:,:),STIFF(:,:),&
       DAMP(:,:), LOAD(:,:),LOAD_im(:,:),FORCE(:),FORCE_im(:), &
       LocalTemperature(:),ElasticModulus(:,:,:),PoissonRatio(:), &
       HeatExpansionCoeff(:,:,:),DampCoeff(:,:,:),SpringCoeff(:,:,:),Beta(:), &
       ReferenceTemperature(:), Density(:), Damping(:), Beta_im(:), &
       NodalDisplacement(:,:), ContactLimit(:), LocalNormalDisplacement(:), &
       LocalContactPressure(:), PreStress(:,:), PreStrain(:,:), &
       StressLoad(:,:), StrainLoad(:,:), NodalMeshVelo(:,:)

     SAVE MASS,DAMP, STIFF,LOAD,LOAD_im,FORCE_im,Beta_im, &
       FORCE,ElementNodes,DampCoeff,SpringCoeff,Beta,Density, Damping, &
       LocalTemperature,AllocationsDone,ReferenceTemperature, &
       ElasticModulus, PoissonRatio,HeatExpansionCoeff, VonMises, NodalStress, &
       CalcStress, CalcStressAll, CalcVelocities, NodalDisplacement, Contact, ContactPressure, &
       NormalDisplacement, ContactLimit, LocalNormalDisplacement, &
       LocalContactPressure, PreStress, PreStrain, StressLoad, StrainLoad, Work, &
       RotateC, TransformMatrix, body_id, NodalMeshVelo, PrevTime, &
       ReferenceSol, UpdateRef, NodalRefD, Ref_rhs, UpdatePresent, UpdateActive, &
       RayleighAlpha, RayleighBeta, RayleighDamping, &
       NodalStrain, PrincipalStress, PrincipalStrain, Tresca, &
       PrincipalAngle, PrincipalAngleComp, CalcPrincipalAngle, &
       CalcPrincipalAll, CalculateStrains, CalcPrincipalStrain, TemperatureName,&
       DisplacementVel, DisplacementVelPerm, DisplacementVelVar,&
       DisplacementVelDOFs
!------------------------------------------------------------------------------
     INTEGER :: dim
     REAL(KIND=dp) :: at,at0
     TYPE(ModelLumping_t) :: Lump

     INTERFACE
        SUBROUTINE StressSolver_Boundary_Residual( Model,Edge,Mesh,Quant,Perm, Gnorm,Indicator)
          USE Types
          TYPE(Element_t) :: Edge
          TYPE(Model_t) :: Model
          TYPE(Mesh_t) :: Mesh
          REAL(KIND=dp) :: Quant(:), Indicator(2), Gnorm
          INTEGER :: Perm(:)
        END SUBROUTINE StressSolver_Boundary_Residual

        SUBROUTINE StressSolver_Edge_Residual( Model,Edge,Mesh,Quant,Perm,Indicator)
          USE Types
          TYPE(Element_t) :: Edge
          TYPE(Model_t) :: Model
          TYPE(Mesh_t) :: Mesh
          REAL(KIND=dp) :: Quant(:), Indicator(2)
          INTEGER :: Perm(:)
        END SUBROUTINE StressSolver_Edge_Residual

        SUBROUTINE StressSolver_Inside_Residual( Model,Element,Mesh,Quant,Perm, Fnorm,Indicator)
          USE Types
          TYPE(Element_t) :: Element
          TYPE(Model_t) :: Model
          TYPE(Mesh_t) :: Mesh
          REAL(KIND=dp) :: Quant(:), Indicator(2), Fnorm
          INTEGER :: Perm(:)
        END SUBROUTINE StressSolver_Inside_Residual
     END INTERFACE
!------------------------------------------------------------------------------

     CALL Info( 'StressSolve', ' ', Level=4 )
     CALL Info( 'StressSolve', '--------------------------------------------------',Level=4 )
     CALL Info( 'StressSolve', 'Solving displacements from linear elasticity model',Level=4 )
     CALL Info( 'StressSolve', '--------------------------------------------------',Level=4 )

     CALL DefaultStart()

     DIM = CoordinateSystemDimension()
!------------------------------------------------------------------------------
!    Get variables needed for solution
!------------------------------------------------------------------------------
     IF ( .NOT. ASSOCIATED( Solver % Matrix ) ) RETURN
     IF ( COUNT( Solver % Variable % Perm > 0 ) <= 0 ) RETURN

     SolverParams => GetSolverParams()
     Mesh => Solver % Mesh

     StressSol => Solver % Variable
     DisplPerm      => StressSol % Perm
     STDOFs         =  StressSol % DOFs
     Displacement   => StressSol % Values

     IF( STDOFs < Mesh % MeshDim ) THEN
       CALL Fatal('StressSolver','Number of Dofs smaller than dim: '&
           //I2S(STDOFs)//' vs. '//I2S(Mesh % MeshDim))
     END IF
     QuasiStationary = GetLogical( SolverParams, 'Quasi Stationary',Found)

     Incompr = GetLogical( SolverParams, 'Incompressible', Found )
     IF( Incompr ) THEN
       IF( STDOFs /= dim+1 ) THEN
         CALL Fatal('StressSolver','Invalid size for incompressible displacement solution!')
       END IF
     END IF

     MeshDisplacementActive = ListGetLogical( SolverParams,  &
               'Displace Mesh', Found )

     IF ( .NOT. Found ) &
       MeshDisplacementActive = .NOT.EigenOrHarmonicAnalysis()

     IF ( AllocationsDone .AND. MeshDisplacementActive ) THEN
        IF(Incompr ) THEN
          CALL DisplaceMesh( Mesh, Displacement, -1, DisplPerm, STDOFs, UpdateDirs=STDOFs-1 )
        ELSE
          CALL DisplaceMesh( Mesh, Displacement, -1, DisplPerm, STDOFs )
        END IF
     END IF

!------------------------------------------------------------------------------
!     Allocate some permanent storage, this is done first time only
!------------------------------------------------------------------------------
     IF ( .NOT. AllocationsDone .OR. Solver % MeshChanged) THEN
       N = Mesh % MaxElementDOFs

       IF ( AllocationsDone ) THEN
         DEALLOCATE( Density,                &
                     Damping,                &
                     RayleighAlpha,          &
                     RayleighBeta,           &
                     DampCoeff,              &
                     SpringCoeff,            &
                     ReferenceTemperature,   &
                     HeatExpansionCoeff,     &
                     LocalTemperature,       &
                     ElasticModulus,         &
                     PoissonRatio,           &
                     PreStress, PreStrain,   &
                     StressLoad, StrainLoad, &
                     NodalDisplacement,      &
                     NodalMeshVelo,          &
                     FORCE_im, LOAD_im, Beta_im, &
                     FORCE, MASS, DAMP, STIFF, LOAD, Beta, &
                     ContactLimit, LocalNormalDisplacement, LocalContactPressure, &
                     TransformMatrix ,       &
                     UpdateRef, NodalRefD, Ref_rhs,        &
                     UpdatePresent, UpdateActive )
       END IF

       ALLOCATE( Density( N ),              &
                 Damping( N ),              &
                 RayleighAlpha( N ),        &
                 RayleighBeta( N ),         &
                 DampCoeff( N,3,3 ),        &
                 PreStress( 6,N ),          &
                 PreStrain( 6,N ),          &
                 StressLoad( 6,N ),         &
                 StrainLoad( 6,N ),         &
                 SpringCoeff( N,3,3 ),        &
                 ReferenceTemperature( N ), &
                 HeatExpansionCoeff( 3,3,N ), &
                 LocalTemperature( N ),       &
                 ElasticModulus(6,6,N),       &
                 PoissonRatio( N ),           &
                 FORCE( STDOFs*N ),           &
                 FORCE_im( STDOFs*N ),        &
                 MASS(  STDOFs*N,STDOFs*N ),  &
                 DAMP(  STDOFs*N,STDOFs*N ),  &
                 STIFF( STDOFs*N,STDOFs*N ),  &
                 NodalDisplacement( 4, N ),   &
                 NodalMeshVelo( 3, N ),       &
                 LOAD( 4,N ), Beta( N ),      &
                 LOAD_im( 4,N ), Beta_im( N ),      &
                 ContactLimit(N), LocalNormalDisplacement(N), &
                 LocalContactPressure(N),     &
                 UpdateRef(N),                &
                 NodalRefD(STDOFs*N),       &
                 Ref_rhs(STDOFs*N),           &
                 UpdatePresent( Model % NumberOfBodies ), &
                 UpdateActive( Model % NumberOfBodies ), &
                 TransformMatrix(3,3),  STAT=istat )

       IF ( istat /= 0 ) THEN
         CALL Fatal( 'StressSolve', 'Memory allocation error.' )
       END IF

       NULLIFY( Work )
       TransformMatrix = 0.0d0

       CalculateStrains = GetLogical(SolverParams, 'Calculate Strains', Found)
       CalcPrincipalAngle = GetLogical(SolverParams, 'Calculate PAngle', Found)
       CalcPrincipalAll = GetLogical(SolverParams, 'Calculate Principal', Found)
       CalcStressAll = GetLogical( SolverParams, 'Calculate Stresses',Found )
       IF(CalcPrincipalAngle) CalcPrincipalAll = .TRUE. ! can't calculate angle without principal
       IF(CalcPrincipalAll)   CalcStressAll = .TRUE. ! can't calculate principal without components
       CalcPrincipalStrain = CalculateStrains .AND. CalcPrincipalAll
       IF (CalculateStrains) CalcStressAll = .TRUE. ! TO DO: Strain computation shouldn't trigger stress

       IF (Transient) THEN
         CalcVelocities = GetLogical(SolverParams, 'Calculate Velocities', Found)
         IF (Found) THEN
           DisplacementVelVar => VariableGet( Mesh % Variables, 'Displacement Velocity' )
           IF (ASSOCIATED(DisplacementVelVar)) THEN
             DisplacementVel => DisplacementVelVar % Values
             DisplacementVelPerm => DisplacementVelVar % Perm
             DisplacementVelDOFs = DisplacementVelVar % DOFs
           ELSE
             CALL FATAL('StressSolver',&
                  ' "Calculate Velocities" set but variable "Displacement Velocity" not found')
           END IF
         END IF
       ELSE
         CalcVelocities = .FALSE.
       END IF

       Contact = GetLogical( SolverParams, 'Contact', Found )
       IF( Contact ) THEN
         n = SIZE( Displacement ) / STDOFs
         ALLOCATE( ContactPressure( n ), NormalDisplacement( n ) )
         ContactPressure = 0.0d0
         NormalDisplacement = 0.0d0
         CALL VariableAdd(Mesh % Variables, Mesh, Solver, &
             'Contact Pressure', 1, ContactPressure, DisplPerm )
       END IF

!------------------------------------------------------------------------------
!      Check if reference displacement present
!------------------------------------------------------------------------------
       UpdatePresent = .FALSE.
       ReferenceSol => VariableGet( Mesh % Variables, 'Reference Displacement' )
       IF ( ASSOCIATED( ReferenceSol ) ) THEN
         DO i = 1, Model % NumberOfBodies
           j = GetInteger( Model % Bodies(i) % Values, 'Body Force', Found )
           IF ( .NOT. Found )  CYCLE

           UpdatePresent(i) = ListCheckPresent( Model % BodyForces(j) % Values, &
               'Update Reference Displacement' )
         END DO
       END IF
!------------------------------------------------------------------------------

       AllocationsDone = .TRUE.
     END IF

!------------------------------------------------------------------------------
!    Stuff for Schur complement preconditioning.
!------------------------------------------------------------------------------
     SchurSolver => NULL()
     BlockPrec = Incompr .AND. GetLogical(SolverParams,'Block Preconditioner',Found )
     IF(BlockPrec ) THEN
       CALL Info('StressSolve','Creating Schur complement approximation',Level=7)
       IF(.NOT. ASSOCIATED( SchurSolver ) ) THEN
         SchurSolver => CreateChildSolver( Solver,'elast schur', 1,'elast schur:')
       END IF
       k = Mesh % MaxElementDOFs
       ALLOCATE(SchurMass(k,k),SchurForce(k),SchurBasis(k),SchurdBasisdx(k,3),SchurVisc(k))
     END IF

!------------------------------------------------------------------------------
!    Do some additional initialization, and go for it
!------------------------------------------------------------------------------

     IF ( CalcStressAll ) THEN
       Var => VariableGet( Mesh % Variables, 'Stress',.TRUE. )
       IF ( ASSOCIATED( Var ) ) THEN
         StressPerm  => Var % Perm
         NodalStress => Var % Values
       ELSE
         CALL Fatal('StressSolver','Variable > Stress < does not exits!')
       END IF

       Var => VariableGet( Mesh % Variables, 'VonMises',.TRUE. )
       IF ( ASSOCIATED( Var ) ) THEN
         VonMises => Var % Values
       ELSE
         CALL Fatal('StressSolver','Variable > vonMises < does not exits!')
       END IF

       IF(CalcPrincipalAll) THEN
         Var => VariableGet( Mesh % Variables, 'Principal Stress',.TRUE. )
         IF ( ASSOCIATED( Var ) ) THEN
           PrincipalStress => Var % Values
         ELSE
           CALL Fatal('StressSolver','Variable > Principal Stress < does not exits!')
         END IF

         Var => VariableGet( Mesh % Variables, 'Tresca',.TRUE. )
         IF ( ASSOCIATED( Var ) ) THEN
           Tresca => Var % Values
         ELSE
           CALL Fatal('StressSolver','Variable > Tresca < does not exits!')
         END IF

         IF(CalcPrincipalAngle) THEN
           Var => VariableGet( Mesh % Variables, 'Principal Angle' )
           IF ( ASSOCIATED( Var ) ) THEN
             PrincipalAngle => Var % Values
           ELSE
             CALL Fatal('StressSolver','Variable > Principal Angle < does not exits!')
           END IF
         END IF ! PrincipalAngle
       END IF !CalcPrincipalAll
     END IF ! CalcStress or CalcStressAll

     IF (CalculateStrains) THEN
       Var => VariableGet( Mesh % Variables, 'Strain' )
       IF ( ASSOCIATED( Var ) ) THEN
         NodalStrain => Var % Values
       ELSE
         CALL Fatal('StressSolver','Variable > Strain < does not exits!')
       END IF
       IF (CalcPrincipalStrain) THEN
         Var => VariableGet( Mesh % Variables, 'Principal Strain' )
         IF ( ASSOCIATED( Var ) ) THEN
           PrincipalStrain => Var % Values
         ELSE
           CALL Fatal('StressSolver','Variable > Principal Strain < does not exits!')
         END IF
       END IF
     END IF !Calculate strains

     IF ( ANY( UpdatePresent ) ) THEN
       RefDofs = ReferenceSol % DOFs
       UpdateActive = .FALSE.
       DispValues => ReferenceSol % Values
     END IF

!------------------------------------------------------------------------------
     MaxIter = GetInteger( SolverParams, &
         'Nonlinear System Max Iterations',Found )
     IF ( .NOT.Found ) MaxIter = 1

     MinIter = GetInteger( SolverParams, &
         'Nonlinear System Min Iterations',Found )

     EigenAnalysis = GetLogical( SolverParams, 'Eigen Analysis', Found )
     OrigEigenAnalysis = EigenAnalysis

     StabilityAnalysis = GetLogical( SolverParams, 'Stability Analysis', Found )

     IF( StabilityAnalysis .AND. (CurrentCoordinateSystem() /= Cartesian) ) &
         CALL Fatal( 'StressSolve', &
          'Only cartesian coordinate system is allowed in stability analysis.' )

     GeometricStiffness = GetLogical( SolverParams, 'Geometric Stiffness', Found )

     IF( GeometricStiffness .AND. (CurrentCoordinateSystem() /= Cartesian) ) &
          CALL Fatal( 'StressSolve', &
          'Only cartesian coordinates are allowed with geometric stiffness.' )

     IF ( StabilityAnalysis .AND. GeometricStiffness )  &
         CALL Fatal( 'StressSolve', &
         'Stability analysis and geometric stiffening can not be activated simultaneously.' )

     IF ( StabilityAnalysis .OR. GeometricStiffness ) THEN
       MinIter = 2
       MaxIter = 2
     END IF

     HarmonicAnalysis = getLogical( SolverParams, 'Harmonic Analysis', Found ) .OR. &
         getLogical( SolverParams,'Harmonic Mode',Found )
!------------------------------------------------------------------------------
     Refactorize = GetLogical( SolverParams, 'Linear System Refactorize', Found, DefValue = .TRUE. )

     IF ( Transient .AND. .NOT. Refactorize .AND. dt /= Prevdt ) THEN
       CALL ListAddLogical( SolverParams, 'Linear System Refactorize', .TRUE. )
       CALL ListAddLogical( SolverParams, &
             'Linear System Free Factorization',.FALSE.)
     END IF

     ConstantSystem = GetLogical( SolverParams, 'Constant System', Found )
     ConstantBulkSystem = GetLogical( SolverParams, 'Constant Bulk System', Found )
     ConstantBulkMatrix = GetLogical( SolverParams, 'Constant Bulk Matrix', Found )
!------------------------------------------------------------------------------

     UpdateSystem = .FALSE.
     IF( .NOT. ListGetString( CurrentModel % Simulation,'Simulation Type') == 'steady state') THEN
       UpdateSystem = GetLogical( SolverParams, 'Update Transient System', Found )
       IF(UpdateSystem) THEN
         TimeVar => VariableGet( Mesh % Variables, 'Time' )
         IF (ABS(TimeVar % Values(1) - PrevTime) > AEPS) THEN
           PrevTime = TimeVar % Values(1)
         ELSE
           UpdateSystem = .FALSE.
         END IF
       END IF
     END IF

     UseModelLumping = GetLogical( SolverParams, 'Model Lumping', Found )
     IF ( UseModelLumping ) THEN
       IF(DIM /= 3) CALL Fatal('StressSolve','Model Lumping implemented only for 3D')
       MinIter = 6
       MaxIter = 6
       ConstantBulkSystem = .TRUE.
       CALL ModelLumpingInit( Lump, Solver, Model )
     END IF


     DO iter=1,MaxIter

       IF( StabilityAnalysis .OR. GeometricStiffness ) THEN
          SELECT CASE( iter )
          CASE( 1 )
            EigenAnalysis = .FALSE.
          CASE DEFAULT
            EigenAnalysis = OrigEigenAnalysis
          END SELECT
          CALL ListAddLogical( SolverParams, 'Eigen Analysis', EigenAnalysis )
       END IF

       at  = CPUTime()
       at0 = RealTime()

       IF( MaxIter > 1 ) THEN
         CALL Info( 'StressSolve','Displacement iteration: '//I2S(iter),Level=4)
       END IF
       CALL Info( 'StressSolve', 'Starting assembly...',Level=5 )
!------------------------------------------------------------------------------
500    CALL DefaultInitialize()
       IF (ASSOCIATED(SchurSolver)) THEN
         CALL DefaultInitialize(USolver=SchurSolver)
       END IF

       ConstantBulkMatrixInUse = ConstantBulkMatrix .AND. &
           ASSOCIATED(Solver % Matrix % BulkValues)

       IF ( ASSOCIATED(Solver % Matrix % BulkValues) .AND. .NOT. UpdateSystem) THEN
         IF ( ConstantBulkMatrix .OR. ConstantBulkSystem .OR. ConstantSystem ) THEN
           Solver % Matrix % DampValues = 0.0d0
           Solver % Matrix % Values = Solver % Matrix % BulkValues
         END IF

         IF ( ConstantBulkSystem .OR. ConstantSystem ) THEN
           Solver % Matrix % RHS  = Solver % Matrix % BulkRHS
         ELSE IF ( ConstantBulkMatrix ) THEN
           Solver % Matrix % RHS = 0.0_dp
         END IF

         IF ( ConstantBulkMatrix ) GO TO 1000
         IF ( ConstantBulkSystem ) GO TO 2000
         IF ( ConstantSystem )     GO TO 3000
       END IF

!       CALL DefaultInitialize()

1000   CALL BulkAssembly()
       CALL DefaultFinishBulkAssembly()

2000   CALL BCAssembly()
       CALL DefaultFinishBoundaryAssembly()

3000   IF ( Transient .AND.(ConstantBulkMatrix .OR. &
           ConstantBulkSystem .OR. ConstantSystem) ) CALL AddGlobalTime()

       ! This is a matrix level routine for setting friction such that tangential
       ! traction is the normal traction multiplied by a coefficient.
       CALL SetImplicitFriction(Model, Solver,'Implicit Friction Coefficient',&
           'Friction Direction')

       CALL DefaultFinishAssembly()

       IF( UseModelLumping .AND. Lump % FixDisplacement) THEN
         CALL ModelLumpingDisplacements( Lump, Solver, Model, iter )
       END IF

       CALL DefaultDirichletBCS()
       IF(ASSOCIATED(SchurSolver)) CALL DefaultDirichletBCs(USolver=SchurSolver)

       !------------------------------------------------------------------------------
       !     Check stepsize for nonlinear iteration
       !------------------------------------------------------------------------------
       IF( DefaultLinesearch( Converged ) ) GOTO 500

       IF( Converged ) EXIT

       ! Solve the system and check for convergence:
       !--------------------------------------------
       UNorm = DefaultSolve()


       IF ( Transient .AND. .NOT. Refactorize .AND. dt /= Prevdt ) THEN
         Prevdt = dt
         CALL ListRemove( SolverParams, 'Linear System Free Factorization' )
         CALL ListAddLogical(SolverParams,'Linear System Refactorize',.FALSE.)
       END IF

       ! Update contact pressure:
       !-------------------------
       IF ( Contact ) THEN
         CALL ComputeNormalDisplacement( Displacement, &
            NormalDisplacement, DisplPerm, STDOFs )

         UzawaParameter = GetConstReal( SolverParams, 'Uzawa Parameter', Found )
         IF( .NOT.Found ) THEN
            WRITE( Message, * ) 'Using default value 1.0 for Uzawa parameter'
            CALL Info( 'StressSolve', Message, Level=5 )
            UzawaParameter = 1.0d0
         END IF

         ContactPressure = MAX( 0.0d0, ContactPressure &
              + UzawaParameter * NormalDisplacement )
       END IF


       IF ( Iter > MinIter .AND. Solver % Variable % NonlinConverged == 1 ) EXIT

       IF ( ( CalcStressAll ) .AND. StabilityAnalysis ) THEN
         IF( Iter == 1 ) THEN
           CALL ComputeStress( Displacement, NodalStress,  &
               VonMises, DisplPerm, StressPerm, &
               NodalStrain, PrincipalStress, PrincipalStrain, Tresca, PrincipalAngle, &
               EvaluateAtIP=EvaluateAtIP, EvaluateLoadAtIP=EvaluateLoadAtIP )

           CALL InvalidateVariable( Model % Meshes, Mesh, 'Stress' )
           CALL InvalidateVariable( Model % Meshes, Mesh, 'VonMises' )
           CALL InvalidateVariable( Model % Meshes, Mesh, 'Strain' )
           CALL InvalidateVariable( Model % Meshes, Mesh, 'Principal Stress' )
           CALL InvalidateVariable( Model % Meshes, Mesh, 'Principal Strain' )
           CALL InvalidateVariable( Model % Meshes, Mesh, 'Tresca' )
           CALL InvalidateVariable( Model % Meshes, Mesh, 'Principal Angle' )
         END IF
       END IF

       IF( UseModelLumping ) THEN
         CALL ModelLumpingSprings( Lump, Solver, Model, iter )
       END IF
     END DO ! of nonlinear iter
!------------------------------------------------------------------------------

     IF (CalcVelocities) THEN
       CALL ComputeDisplacementVelocity(Displacement,StressSol % PrevValues,DisplPerm,&
           DisplacementVel,DisplacementVelPerm,StressSol % DOFs, DisplacementVelDOFs, dt)
     END IF

     IF ( CalcStressAll .AND. .NOT. StabilityAnalysis ) THEN

       IF ( EigenAnalysis ) THEN

         nomodes = Solver % NOFEigenValues

         DO i=1,nomodes

           WRITE (Message,'(A,I0)') 'Computing stresses for eigenmode: ',i
           CALL INfo('StressSolver', Message )

           Displacement = Solver % Variable % EigenVectors(i,:)

           CALL ComputeStress( Displacement, NodalStress,  &
               VonMises, DisplPerm, StressPerm, &
               NodalStrain, PrincipalStress, PrincipalStrain, Tresca, PrincipalAngle, &
               EvaluateAtIP=EvaluateAtIP, EvaluateLoadAtIP=EvaluateLoadAtIP)

           CALL ElasticityStoreEigenmode( Solver, Mesh, i, .FALSE. )
         END DO

       ELSE IF ( HarmonicAnalysis ) THEN

         nomodes = Solver % NOFEigenValues

         DO i=1,nomodes

           WRITE (Message,'(A,I0)') 'Computing stresses for eigenmode: ',i
           CALL INfo('StressSolver', Message,Level=5 )

           DO l=1,2
            IF ( l==1 ) THEN
              Displacement = REAL( Solver % Variable % EigenVectors(i,:) )
            ELSE
              Displacement = AIMAG( Solver % Variable % EigenVectors(i,:) )
            END IF

            CALL ComputeStress( Displacement, NodalStress,  &
               VonMises, DisplPerm, StressPerm, &
               NodalStrain, PrincipalStress, PrincipalStrain, Tresca, PrincipalAngle, &
               EvaluateAtIP=EvaluateAtIP, EvaluateLoadAtIP=EvaluateLoadAtIP)


            CALL ElasticityStoreEigenmode( Solver, Mesh, i, l == 2 )
           END DO
         END DO
       ELSE
         CALL ComputeStress( Displacement, NodalStress,  &
             VonMises, DisplPerm, StressPerm, &
             NodalStrain, PrincipalStress, PrincipalStrain, Tresca, PrincipalAngle, &
             EvaluateAtIP=EvaluateAtIP, EvaluateLoadAtIP=EvaluateLoadAtIP)
       END IF

       CALL InvalidateVariable( Model % Meshes, Mesh, 'Stress' )
       CALL InvalidateVariable( Model % Meshes, Mesh, 'VonMises' )
       CALL InvalidateVariable( Model % Meshes, Mesh, 'Strain' )
       CALL InvalidateVariable( Model % Meshes, Mesh, 'Principal Stress' )
       CALL InvalidateVariable( Model % Meshes, Mesh, 'Principal Strain' )
       CALL InvalidateVariable( Model % Meshes, Mesh, 'Tresca' )
       CALL InvalidateVariable( Model % Meshes, Mesh, 'Principal Angle' )
     END IF



     IF ( GetLogical( SolverParams, 'Adaptive Mesh Refinement', Found) ) THEN
       IF ( .NOT. GetLogical( SolverParams, 'Library Adaptivity', Found) ) THEN
         CALL RefineMesh( Model, Solver, Displacement, DisplPerm, &
             StressSolver_Inside_Residual, StressSolver_Edge_Residual, StressSolver_Boundary_Residual )

         IF ( MeshDisplacementActive ) THEN
           StressSol => Solver % Variable
           IF ( .NOT.ASSOCIATED( Mesh, Model % Mesh ) ) &
             CALL DisplaceMesh( Mesh, StressSol % Values, 1, &
               StressSol % Perm, StressSol % DOFs,.FALSE.)
         END IF
       END IF
     END IF

     IF ( MeshDisplacementActive ) THEN
       IF (Incompr ) THEN
         CALL DisplaceMesh(Model % Mesh, Displacement, 1, &
             DisplPerm, STDOFs, .FALSE., STDOFs-1 )
       ELSE
         CALL DisplaceMesh(Model % Mesh, Displacement, 1, &
             DisplPerm, STDOFs, .FALSE. )
       END IF
     END IF

!------------------------------------------------------------------------------
!    Check where reference solution should be updated
!    Note: update determined by bodies
!------------------------------------------------------------------------------

     IF ( ANY( UpdatePresent ) ) THEN
       DO i = 1, Solver % NumberOfActiveElements
         Element => GetActiveElement(i)

         IF ( UpdateActive( Element % BodyId ) ) THEN
           n = GetElementNOFNodes( Element )
           DO j = 1, n
             indx = StressSol % Perm( Element % NodeIndexes(j) )
             DispValues( RefDofs * (indx - 1) + 1:  RefDofs * indx ) = &
                 StressSol % Values( RefDofs * (indx - 1) + 1:  RefDofs * indx )
           END DO
         END IF
       END DO
     END IF

     CALL DefaultFinish()

     CALL Info('StressSolver','All done',Level=5)
     CALL Info('StressSolver','------------------------------------------',Level=5)

!------------------------------------------------------------------------------

CONTAINS

!------------------------------------------------------------------------------
  SUBROUTINE BulkAssembly()
!------------------------------------------------------------------------------
    INTEGER :: RelIntegOrder, NoActive
    LOGICAL :: AnyDamping, NeedMass, NeedDensity, AnyPre, AnyStress
    LOGICAL :: LocalMatrixIdentical
    REAL(KIND=dp) :: tFORCE(SIZE(FORCE))

    AnyDamping = ListCheckPresentAnyMaterial( Model,"Damping" ) .OR. &
        ListCheckPrefixAnyMaterial( Model,"Rayleigh" )
    Damping = 0.0_dp
    RayleighDamping = .FALSE.

    NeedDensity = Transient .OR. EigenOrHarmonicAnalysis()
    NeedMass = .NOT. QuasiStationary

    AnyPre = ListCheckPrefixAnyMaterial( Model, 'Pre' )
    AnyStress = ListCheckPrefixAnyBodyForce( Model,'Stress')

    LocalMatrixIdentical = ListGetLogical( Solver % Values,'Local Matrix Identical', Found )
    IF( LocalMatrixIdentical ) THEN
      IF( NeedDensity ) CALL Fatal('StressSolve','"Local Matrix Identical" applicable only for steady cases!')
    END IF

     CALL StartAdvanceOutput( 'StressSolve', 'Assembly:')
     body_id = -1

     RelIntegOrder = ListGetInteger( SolverParams,'Relative Integration Order',Found)
     ! This might be a good idea!
     !IF(.NOT. Found .AND. Incompr ) RelIntegOrder = 1

     NoActive = GetNOFActive()

     DO t=1,NoActive

!------------------------------------------------------------------------------
       CALL AdvanceOutput(t,NoActive)
!------------------------------------------------------------------------------

       Element => GetActiveElement(t)

       ! If elements are similar skip the other similar elements.
       IF( UseLocalMatrixCopy( Solver, activeind = t) ) GOTO 100

       n = GetElementNOFNOdes()
       IF( STDOFs > dim ) THEN
         ntot = GetElementNOFDOFs() + GetElementNOFBDOFs()
       ELSE
         ntot = GetElementNOFDOFs()
       END IF

       NodeIndexes => Element % NodeIndexes
       CALL GetElementNodes( ElementNodes )

       IF( Element % BodyId /= body_id ) THEN
         Equation => GetEquation()
         Material => GetMaterial()

         PlaneStress = GetLogical( Equation, 'Plane Stress',Found )
         TemperatureName = ListGetString( Equation,'Temperature Name', Found)
         IF (.NOT.Found) TemperatureName = 'Temperature'

         ! inquire if material parameters shall be replaced by handles
         EvaluateAtIP(1) = GetLogical( Material, 'Youngs Modulus at IP',Found)
         EvaluateAtIP(2) = GetLogical( Material, 'Heat Expansion Coefficient IP',Found)
         EvaluateAtIP(3) = GetLogical( Material, 'Poisson Ratio at IP',Found)
       END IF

       Density(1:n) = GetReal( Material, 'Density', Found )
       IF( NeedDensity .AND. .NOT. Found ) THEN
         CALL Fatal('StressSolve','Transient and harmonic analysis needs "Density"')
       END IF

       IF( AnyDamping ) THEN
         Damping(1:n) = GetReal( Material, 'Damping', Found )
         RayleighDamping = ListCheckPrefix( Material, 'Rayleigh damping' )
         IF( RayleighDamping ) THEN
           RayleighAlpha(1:N) = GetReal( Material, 'Rayleigh Damping alpha', Found )
           RayleighBeta(1:N) = GetReal( Material, 'Rayleigh Damping beta', Found )
         ELSE
           RayleighAlpha = 0.0d0
           RayleighBeta = 0.0d0
         END IF
       END IF

       IF  (EvaluateAtIP(2)) THEN
         HeatExpansionCoeff = 0.0_dp
         Isotropic(2) = .TRUE. ! we assume isotropy for function, at the moment
         !CALL ListInitElementKeyword(BetaIP_h,'Material','Heat Expansion Coefficient')
       ELSE
         CALL InputTensor( HeatExpansionCoeff, Isotropic(2),  &
              'Heat Expansion Coefficient', Material, n, NodeIndexes, GotHeatExp )
       END IF

       IF  (EvaluateAtIP(1)) THEN
         ElasticModulus = 0.0_dp
         Isotropic(1) = .TRUE. ! we assume isotropy for function, at the moment
       ELSE
         CALL InputTensor( ElasticModulus, Isotropic(1), &
              'Youngs Modulus', Material, n, NodeIndexes )
       END IF

       PoissonRatio = 0.0d0
       IF ( Isotropic(1) .AND. (.NOT. Incompr ) .AND. (.NOT.EvaluateAtIP(3)) )  THEN
         PoissonRatio(1:n) = GetReal( Material, 'Poisson Ratio' )
       END IF

       IF( GotHeatExp ) THEN
         ReferenceTemperature(1:n) = GetReal(Material, &
              'Reference Temperature', Found )

         CALL GetScalarLocalSolution( LocalTemperature, TemperatureName)
         LocalTemperature(1:n) = LocalTemperature(1:n) - &
             ReferenceTemperature(1:n)
       ELSE
         LocalTemperature(1:ntot) = 0.0_dp
       END IF

       IF (.NOT. ConstantBulkMatrixInUse ) THEN
         PreStress = 0.0d0
         PreStrain = 0.0d0
         IF( AnyPre .AND. (StabilityAnalysis .OR. GeometricStiffness)) THEN
           CALL ListGetRealArray( Material, 'Pre Stress', Work, n, NodeIndexes, Found )
           IF ( Found ) THEN
             k = SIZE(Work,1)
             PreStress(1:k,1:n) = Work(1:k,1,1:n)
           END IF
           CALL ListGetRealArray( Material, 'Pre Strain', Work, n, NodeIndexes, Found )
           IF ( Found ) THEN
             k = SIZE(Work,1)
             PreStrain(1:k,1:n) = Work(1:k,1,1:n)
           END IF
         END IF
       END IF

       ! Check need for elasticity matrix rotation:
       !-------------------------------------------
       IF ( Element % BodyId /= body_id ) THEN
         body_id = Element % BodyId
         RotateC = GetLogical( Material, 'Rotate Elasticity Tensor', stat )

         IF ( RotateC ) THEN
           RotateC = .FALSE.
           DO i=1,3
             IF( i == 1 ) THEN
               CALL GetConstRealArray( Material, UWrk, &
                   'Material Coordinates Unit Vector 1', stat, Element )
             ELSE IF( i == 2 ) THEN
               CALL GetConstRealArray( Material, UWrk, &
                   'Material Coordinates Unit Vector 2', stat, Element )
             ELSE
               CALL GetConstRealArray( Material, UWrk, &
                   'Material Coordinates Unit Vector 3', stat, Element )
             END IF

             IF( stat ) THEN
               UnitNorm = SQRT( SUM( Uwrk(1:3,1)**2 ) )
               IF( UnitNorm < EPSILON( UnitNorm ) ) THEN
                 CALL Fatal('StressSolver','Given > Materia Coordinate Unit Vector < too short!')
               END IF
               TransformMatrix(i,1:3) = Uwrk(1:3,1) / UnitNorm
               RotateC = .TRUE.
             ELSE
               TransformMatrix(i,1:3) = 0.0_dp
               TransformMatrix(i,i) = 1.0_dp
             END IF
           END DO

           IF( .NOT. RotateC  ) THEN
             CALL Fatal( 'StressSolver', &
                 'No unit vectors found but > Rotate Elasticity Tensor < set True?' )
           END IF
         END IF
       END IF

       ! Set body forces:
       !-----------------
       BodyForce => GetBodyForce()
       LOAD = 0.0D0; LOAD_im=0._dp
       StressLoad = 0.0d0
       StrainLoad = 0.0d0
       IF ( ASSOCIATED( BodyForce ) ) THEN
         IF( AnyStress ) THEN
           EvaluateLoadAtIP= &
               GetLogical( BodyForce, 'Stress Bodyforce at IP',Found)

           IF (.NOT.EvaluateLoadAtIP) THEN
             LOAD(1,1:n)  = GetReal( BodyForce, 'Stress Bodyforce 1', Found )
             LOAD(2,1:n)  = GetReal( BodyForce, 'Stress Bodyforce 2', Found )
             LOAD(3,1:n)  = GetReal( BodyForce, 'Stress Bodyforce 3', Found )
             LOAD(4,1:n)  = GetReal( BodyForce, 'Stress Pressure', Found )

             IF ( HarmonicAnalysis ) THEN
               LOAD_im(1,1:n)  = GetReal( BodyForce, 'Stress Bodyforce 1 im', Found )
               LOAD_im(2,1:n)  = GetReal( BodyForce, 'Stress Bodyforce 2 im', Found )
               LOAD_im(3,1:n)  = GetReal( BodyForce, 'Stress Bodyforce 3 im', Found )
               LOAD_im(4,1:n)  = GetReal( BodyForce, 'Stress Pressure im', Found )
             END IF
           END IF

           IF( ListCheckPrefix( BodyForce,'Stress Load' ) ) THEN
             CALL ListGetRealArray( BodyForce, 'Stress Load', Work, n, NodeIndexes, Found )
             IF ( Found ) THEN
               k = SIZE(Work,1)
               StressLoad(1:k,1:n) = Work(1:k,1,1:n)
             END IF
             IF(.NOT. Found ) THEN
               StressLoad(1,1:n) = GetReal( BodyForce,'Stress Load 1', Found )
               StressLoad(2,1:n) = GetReal( BodyForce,'Stress Load 2', Found )
               StressLoad(3,1:n) = GetReal( BodyForce,'Stress Load 3', Found )
               StressLoad(4,1:n) = GetReal( BodyForce,'Stress Load 4', Found )
               StressLoad(5,1:n) = GetReal( BodyForce,'Stress Load 5', Found )
               StressLoad(6,1:n) = GetReal( BodyForce,'Stress Load 6', Found )
             END IF
           END IF
         END IF

         CALL ListGetRealArray( BodyForce, 'Strain Load', Work, n, NodeIndexes, Found )
         IF ( Found ) THEN
            k = SIZE(Work,1)
            StrainLoad(1:k,1:n) = Work(1:k,1,1:n)
         END IF
       END IF

       ! Get element local stiffness & mass matrices:
       !---------------------------------------------

       IF ( .NOT. ConstantBulkMatrixInUse ) THEN
         CALL GetVectorLocalSolution( NodalDisplacement )
         IF ( Transient ) THEN
           NodalMeshVelo(3,1:n) = GetReal( Material, 'Mesh Velocity 3', Found)
           NodalMeshVelo(2,1:n) = GetReal( Material, 'Mesh Velocity 2', Found)
           NodalMeshVelo(1,1:n) = GetReal( Material, 'Mesh Velocity 1', Found)
           IF ( .NOT. Found ) THEN
             CALL GetVectorLocalSolution( NodalMeshVelo, 'Mesh Velocity' )
           END IF
         ELSE
           NodalMeshVelo   = 0.0d0
         END IF
       END IF

       SELECT CASE( CurrentCoordinateSystem() )
       CASE( Cartesian, AxisSymmetric, CylindricSymmetric )
          IF ( ConstantBulkMatrixInUse ) THEN
            CALL StressForceCompose( FORCE, FORCE_im, LOAD, LOAD_im, ElasticModulus, PoissonRatio, &
              PlaneStress, Isotropic,StressLoad, StrainLoad, HeatExpansionCoeff,         &
              LocalTemperature, Element, n, ntot, ElementNodes, RelIntegOrder, RotateC, TransformMatrix )
          ELSE
            CALL StressCompose( MASS, DAMP, STIFF, FORCE, FORCE_im, LOAD, LOAD_im, ElasticModulus,  &
               PoissonRatio, Density, PlaneStress, Isotropic,              &
               PreStress, PreStrain, StressLoad, StrainLoad, HeatExpansionCoeff,    &
               LocalTemperature, Element, n, ntot, ElementNodes, RelIntegOrder, StabilityAnalysis  &
               .AND. iter>1, GeometricStiffness .AND. iter>1, NodalDisplacement,    &
               RotateC, TransformMatrix, NodalMeshVelo, Damping, RayleighDamping,            &
               RayleighAlpha, RayleighBeta,EvaluateAtIP,EvaluateLoadAtIp,NeedMass)
          END IF

       CASE DEFAULT
          CALL StressGeneralCompose( MASS, STIFF,FORCE, LOAD, ElasticModulus, &
             PoissonRatio,Density,PlaneStress,Isotropic,HeatExpansionCoeff,   &
             LocalTemperature, Element,n,ElementNodes )
       END SELECT

!------------------------------------------------------------------------------
! Add approximation for the Schur complement of the incompressible system. It is
! proportional to the pressure mass matrix scaled by the inverse of the effective
! shear modulus, S ~ -M_p / G, with G = E / (2(1+nu)) (nu = 1/2 if incompressible).
!------------------------------------------------------------------------------
       IF( ASSOCIATED( SchurSolver ) ) THEN
         SchurMass = 0.0_dp
         SchurForce = 0.0_dp
         ! Viscous (Maxwell) term: the relaxed shear modulus seen by the increment
         ! over a timestep is G/(1+G*dt/eta), as in Stress.F90 (xPhi*G).
         SchurMaxwell = GetLogical( Material, 'Maxwell material', Found )
         IF( SchurMaxwell ) THEN
           SchurVisc(1:n) = GetReal( Material, 'Viscosity', Found )
           IF( .NOT. Found ) CALL Fatal('StressSolver', &
               '"Maxwell material" needs a "Viscosity" for the Schur complement')
         END IF
         IP = GaussPoints( Element, RelOrder = RelIntegOrder )
         DO l=1,IP % n
           stat = ElementInfo( Element, ElementNodes, IP % U(l), IP % V(l), &
               IP % W(l), detJ, SchurBasis, SchurdBasisdx )
           s = detJ * IP % s(l)
           IF( CurrentCoordinateSystem() == AxisSymmetric .OR. &
               CurrentCoordinateSystem() == CylindricSymmetric ) &
               s = s * SUM( ElementNodes % x(1:n) * SchurBasis(1:n) )
           ShearEff = SUM( ElasticModulus(1,1,1:n) * SchurBasis(1:n) ) / 3.0_dp
           IF( .NOT. Incompr ) THEN
             ShearEff = SUM( ElasticModulus(1,1,1:n) / (2*(1+PoissonRatio(1:n))) * &
                 SchurBasis(1:n) )
           END IF
           IF( SchurMaxwell ) THEN
             ShearEff = ShearEff / ( 1.0_dp + ShearEff * dt / &
                 SUM( SchurVisc(1:n) * SchurBasis(1:n) ) )
           END IF
           DO i=1,n
             DO j=1,n
               SchurMass(i,j) = SchurMass(i,j) - s * SchurBasis(i)*SchurBasis(j) / ShearEff
             END DO
           END DO
         END DO
         CALL DefaultUpdateEquations( SchurMass, SchurForce, UElement=Element, &
             Usolver = SchurSolver )
       END IF

!------------------------------------------------------------------------------
!      If time dependent simulation, add mass matrix to global
!      matrix and global RHS vector
!------------------------------------------------------------------------------
       IF( STDOFs > dim ) THEN
         tForce = 0._dp
         IF (Transient) tForce = FORCE
       END IF

       IF ( .NOT. (ConstantBulkMatrix .OR. ConstantBulkSystem .OR. ConstantSystem) ) THEN
         IF ( Transient .AND. .NOT. EigenOrHarmonicAnalysis() ) THEN
            IF( GetInteger( GetSolverParams(), 'Time derivative order', Found) == 2 ) THEN
              CALL Default2ndOrderTime( MASS, DAMP, STIFF, FORCE )
            ELSE
              CALL Default1stOrderTime( DAMP, STIFF, FORCE )
            END IF
         END IF
       END IF

        BLOCK
          INTEGER :: nb
          nb = GetElementNOFBDOFS(Element)
          ! Stabilization is needed if there are bubbles .AND. some addititional dof!
          ! Otherwise the NSCondensate is not a fitting method!!!
          IF(nb>0 .AND. STDOFs > dim ) THEN
            ! Or should the 1st argument be ntot????
            CALL NSCondensate(n,nb,dim,STIFF,FORCE,tFORCE)
          END IF
        END BLOCK
!------------------------------------------------------------------------------
!      Check if reference of displacement has been changed
!------------------------------------------------------------------------------
       IF ( ANY( UpdatePresent ) ) THEN
         IF ( ASSOCIATED( BodyForce ) ) THEN

           UpdateRef(1:n) = GetReal( BodyForce, 'Update Reference Displacement', Found )
           IF ( Found ) THEN
             UpdateActive(body_id) = .TRUE.
             IF ( COUNT( UpdateRef(1:n) < 0.0) > COUNT( UpdateRef(1:n) >= 0) )  THEN
               UpdateActive(body_id) = .FALSE.
               Ref_rhs = 0.0d0

               DO i = 1, n
                 DO j = 1, RefDofs
                   NodalRefD((i-1)*RefDofs+j) = ReferenceSol % Values &
                       ( RefDofs*(ReferenceSol % Perm(NodeIndexes(i))-1)+j)
                 END DO
               END DO

               DO i = 1, n*RefDofs
                 Ref_rhs(i) = SUM( STIFF(i,1:RefDofs*n) * NodalRefD(1:RefDofs*n) )
               END DO
               Force = Force + Ref_rhs
             END IF
           END IF
         END IF
       END IF

!------------------------------------------------------------------------------
!      Update global matrices from local matrices
!------------------------------------------------------------------------------
100    IF ( ConstantBulkMatrixInUse ) THEN
         CALL DefaultUpdateForce( FORCE )
         IF ( HarmonicAnalysis ) THEN
           SaveRHS => Solver % Matrix % RHS
           Solver % Matrix % RHS => Solver % Matrix % RHS_im
           CALL DefaultUpdateForce( FORCE_im )
           Solver % Matrix % RHS => SaveRHS
         END IF
       ELSE
         CALL DefaultUpdateEquations( STIFF, FORCE )
         IF ( HarmonicAnalysis ) THEN
           SaveRHS => Solver % Matrix % RHS
           Solver % Matrix % RHS => Solver % Matrix % RHS_im
           CALL DefaultUpdateForce( FORCE_im )
           Solver % Matrix % RHS => SaveRHS
         END IF

         IF ( EigenOrHarmonicAnalysis() .OR. HarmonicAnalysis .OR. &
           ConstantBulkMatrix .OR. ConstantBulkSystem .OR. ConstantSystem ) THEN
           CALL DefaultUpdateMass( MASS )
           CALL DefaultUpdateDamp( DAMP )
         END IF


       END IF

!------------------------------------------------------------------------------
     END DO
!------------------------------------------------------------------------------
   END SUBROUTINE BulkAssembly
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!     Neumann & Newton boundary conditions
!------------------------------------------------------------------------------
   SUBROUTINE BCAssembly()
!------------------------------------------------------------------------------
     DO t = 1, Mesh % NumberOfBoundaryElements

       Element => GetBoundaryElement(t)
       IF ( .NOT. ActiveBoundaryElement() ) CYCLE

       i = GetElementDim(Element)
       IF( i >= Mesh % MeshDim ) THEN
         CALL Warn('StressSolve','Invalid dimension '//I2S(i)//' for BC element '//I2S(t))
         CYCLE
       END IF
       IF( i < Mesh % MeshDim - 1) THEN
         ! Note this might not be always what you want!
         CALL Info('StressSolve','Skipping lower dimensional element!',Level=30)
         CYCLE
       END IF

       n = GetElementNOFNodes()
       ntot = GetElementNOFDOFs()

       BC => GetBC()
       IF ( ASSOCIATED( BC ) ) THEN
!------------------------------------------------------------------------------
          CALL GetElementNodes( ElementNodes )

          LOAD  = 0.0d0
          Beta  = 0.0d0
          DampCoeff   = 0.0d0
          SpringCoeff = 0.0d0

          IF( HarmonicAnalysis ) THEN
            LOAD_im=0._dp
            Beta_im=0._dp
          END IF

          ! Force in given direction BC: \tau\cdot n = F:
          !----------------------------------------------
          IF(ListCheckPrefix( BC,'Force') ) THEN
            LOAD(1,1:n) = GetReal( BC, 'Force 1',Found )
            LOAD(2,1:n) = GetReal( BC, 'Force 2',Found )
            LOAD(3,1:n) = GetReal( BC, 'Force 3',Found )

            IF ( HarmonicAnalysis ) THEN
              LOAD_im(1,1:n) = GetReal( BC, 'Force 1 im',Found )
              LOAD_im(2,1:n) = GetReal( BC, 'Force 2 im',Found )
              LOAD_im(3,1:n) = GetReal( BC, 'Force 3 im',Found )
            END IF
          END IF

          Beta(1:n) =  GetReal( BC, 'Normal Force',Found )
          IF ( HarmonicAnalysis ) THEN
            Beta_im(1:n) =  GetReal( BC, 'Normal Force im',Found )
          END IF

          StressLoad = 0.0d0
          IF( ListCheckPrefix( BC,'Stress Load' ) ) THEN
            CALL ListGetRealArray( BC, 'Stress Load', Work, n, NodeIndexes, Found )
            IF ( Found ) THEN
              k = SIZE(Work,1)
              StressLoad(1:k,1:n) = Work(1:k,1,1:n)
            END IF
            IF(.NOT. Found ) THEN
              StressLoad(1,1:n) = GetReal( BC,'Stress Load 1', Found )
              StressLoad(2,1:n) = GetReal( BC,'Stress Load 2', Found )
              StressLoad(3,1:n) = GetReal( BC,'Stress Load 3', Found )
              StressLoad(4,1:n) = GetReal( BC,'Stress Load 4', Found )
              StressLoad(5,1:n) = GetReal( BC,'Stress Load 5', Found )
              StressLoad(6,1:n) = GetReal( BC,'Stress Load 6', Found )
            END IF
          END IF

          NormalSpring = .FALSE.
          IF( ListCheckPrefix( BC,'Spring' ) ) THEN
            SpringCoeff(1:n,1,1) =  GetReal( BC, 'Spring', NormalSpring )
            IF ( .NOT. NormalSpring ) THEN
              DO i=1,dim
                SpringCoeff(1:n,i,i) = GetReal( BC, ComponentName('Spring',i), Found)
                IF(Found) CYCLE
                DO j=1,dim
                  IF (ListCheckPresent(BC,'Spring '//i2s(i)//i2s(j) )) &
                      SpringCoeff(1:n,i,j)=GetReal( BC, 'Spring '//i2s(i)//i2s(j), Found)
                END DO
              END DO
            END IF
          END IF

          NormalDamp = .FALSE.
          IF( ListCheckPrefix( BC,'Damping' ) ) THEN
            DampCoeff(1:n,1,1) =  GetReal( BC, 'Damping', NormalDamp )
            IF ( .NOT. NormalDamp ) THEN
              DO i=1,dim
                DampCoeff(1:n,i,i) = GetReal( BC, ComponentName('Damping',i), Found)
                IF(Found) CYCLE
                DO j=1,dim
                  IF (ListCheckPresent(BC,'Damping '//i2s(i)//i2s(j) )) &
                      DampCoeff(1:n,i,j)=GetReal( BC, 'Damping '//i2s(i)//i2s(j), Found)
                END DO
              END DO
            END IF
          END IF

          ContactLimit(1:n) =  GetReal( BC, 'Contact Limit', Found )

          IF(UseModelLumping .AND. .NOT. Lump % FixDisplacement) THEN
            IF(GetLogical( BC, 'Model Lumping Boundary',Found )) THEN
              CALL ModelLumpingLoads( Lump, iter, ElementNodes, n, Load )
            END IF
          END IF

!---------------------------------------------------------------------------
          IF( Contact ) THEN
             CALL GetScalarLocalSolution( LocalContactPressure, 'Contact Pressure' )
             Beta = Beta - LocalContactPressure
          END IF

          NormalTangential = GetLogical( BC, 'Normal-Tangential ' // &
                   GetVarName(Solver % Variable), Found )

          SELECT CASE( CurrentCoordinateSystem() )
          CASE( Cartesian, AxisSymmetric, CylindricSymmetric )
             CALL StressBoundary( STIFF,DAMP,FORCE,FORCE_im, LOAD, LOAD_im,   &
               SpringCoeff,NormalSpring,DampCoeff,NormalDamp,Beta, Beta_im, StressLoad, &
                   NormalTangential, Element,n,ntot,ElementNodes )
          CASE DEFAULT
             DAMP = 0.0d0
             CALL StressGeneralBoundary( STIFF,FORCE, LOAD, SpringCoeff(1:n,1,1),Beta, &
                              Element,n,ElementNodes )
          END SELECT

          IF ( .NOT. (ConstantSystem .OR. ConstantBulkSystem .OR. ConstantBulkMatrix ) ) THEN
            IF ( Transient .AND. .NOT.EigenOrHarmonicAnalysis() )  THEN
              IF( GetInteger( GetSolverParams(), 'Time derivative order', Found) == 2 ) THEN
                 MASS = 0.0d0
                 CALL Default2ndOrderTime( MASS, DAMP, STIFF, FORCE )
              ELSE
                 CALL Default1stOrderTime( DAMP, STIFF, FORCE )
              END IF
            END IF
          END IF

          ! Update global matrices from local matrices:;
          !---------------------------------------------
          CALL DefaultUpdateEquations( STIFF, FORCE )
          IF ( HarmonicAnalysis ) THEN
            SaveRHS => Solver % Matrix % RHS
            Solver % Matrix % RHS => Solver % Matrix % RHS_im
            CALL DefaultUpdateForce( FORCE_im )
            Solver % Matrix % RHS => SaveRHS
          END IF
          IF ( EigenOrHarmonicAnalysis() .OR. ConstantSystem.AND.Transient ) &
             CALL DefaultUpdateDamp( DAMP )
!------------------------------------------------------------------------------
         END IF
      END DO
!------------------------------------------------------------------------------
   END SUBROUTINE BCAssembly
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE AddGlobalTime()
!------------------------------------------------------------------------------
     INTEGER :: i,j,k,l,n
     REAL(KIND=dp) :: FORCE(1)
     REAL(KIND=dp), POINTER :: SaveValues(:) => NULL()
     REAL(KIND=dp), ALLOCATABLE :: STIFF(:,:),MASS(:,:),DAMP(:,:),X(:),V(:),A(:), A2(:)
     SAVE STIFF, MASS, DAMP, X, V, A

     IF ( .NOT.ASSOCIATED(Solver % Variable % Values, SaveValues) ) THEN
        IF ( ALLOCATED(STIFF) ) DEALLOCATE( STIFF,MASS,DAMP,V,X,A )

        n = 0
        DO i=1,Solver % Matrix % NumberOfRows
          n = MAX( n,Solver % Matrix % Rows(i+1)-Solver % Matrix % Rows(i) )
        END DO
        ALLOCATE( STIFF(1,n),MASS(1,n),DAMP(1,n),V(n),X(n),A(n),A2(n) )

        SaveValues => Solver % Variable % Values
     END IF

     DO i=1,Solver % Matrix % NumberOFRows
       n = 0
       DO j=Solver % Matrix % Rows(i),Solver % Matrix % Rows(i+1)-1
         n = n + 1
         STIFF(1,n) = Solver % Matrix % Values(j)
         MASS(1,n)  = Solver % Matrix % MassValues(j)
         DAMP(1,n)  = Solver % Matrix % DampValues(j)

         X(n) = Solver % Variable % PrevValues(Solver % Matrix % Cols(j),3)
         V(n) = Solver % Variable % PrevValues(Solver % Matrix % Cols(j),4)
         A(n) = Solver % Variable % PrevValues(Solver % Matrix % Cols(j),5)
         A2(n) = Solver % Variable % PrevValues(Solver % Matrix % Cols(j),7)
       END DO
       FORCE(1) = Solver % Matrix % RHS(i)
       Solver % Matrix % Force(i,1) = FORCE(1)
       CALL Time2ndOrder( n,dt,MASS,DAMP,STIFF,FORCE,X,V,A,A2,Solver % Alpha, Solver % Beta )
       n = 0
       DO j=Solver % Matrix % Rows(i),Solver % Matrix % Rows(i+1)-1
         n = n + 1
         Solver % Matrix % Values(j) = STIFF(1,n)
       END DO
       Solver % Matrix % RHS(i) = FORCE(1)
     END DO
!------------------------------------------------------------------------------
  END SUBROUTINE AddGlobalTime
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE ComputeNormalDisplacement( Displacement, NormalDisplacement, &
       DisplPerm, STDOfs )
!------------------------------------------------------------------------------
    INTEGER :: DisplPerm(:), STDOfs
    REAL(KIND=dp) :: Displacement(:), NormalDisplacement(:)
!------------------------------------------------------------------------------
    INTEGER, PARAMETER :: MaxNodes = 100
    TYPE( Element_t ), POINTER :: Element
    TYPE( ValueList_t ), POINTER :: BC
    REAL( KIND=dp ) :: Normal(3), LocalDisplacement(3), U, V
    REAL( KIND=dp ) :: ContactLimit( MaxNodes )
    INTEGER :: i, j, k, t, n
    LOGICAL :: ContactBoundary, Found
    INTEGER, POINTER :: Visited(:)

    TYPE( Nodes_t ) :: ElementNodes
    SAVE ElementNodes

    ALLOCATE( Visited(SIZE(DisplPerm)) )
    Visited = 0

    NormalDisplacement = 0.0d0

    DO t = 1, Mesh % NumberOfBoundaryElements
       Element => GetBoundaryElement(t)
       IF ( .NOT. ActiveBoundaryElement() ) CYCLE

       n = GetElementNOFNodes()
       BC => GetBC()

       IF ( ASSOCIATED( BC ) ) THEN
          ContactBoundary = GetLogical( BC, 'Contact Boundary', Found )
          IF( .NOT.Found .OR. .NOT.ContactBoundary ) CYCLE
!------------------------------------------------------------------------------
          ContactLimit(1:n) =  GetReal( BC, 'Contact Limit', Found )
          IF( .NOT.Found ) ContactLimit = 9.9d9

          CALL GetElementNodes( ElementNodes )

          DO i = 1,n
             U = Element % TYPE % NodeU(i)
             V = Element % TYPE % NodeV(i)

             Normal = NormalVector( Element, ElementNodes, U, V, .TRUE. )
             k = DisplPerm( Element % NodeIndexes(i) )

             LocalDisplacement = 0.0d0
             DO j = 1,STDOFs
                LocalDisplacement( j ) = Displacement( STDOFs*(k-1)+j )
             END DO

             NormalDisplacement( k ) = NormalDisplacement( k ) &
                  + SUM( Normal(1:3) * LocalDisplacement(1:3) ) - ContactLimit(i)

             Visited( k ) = Visited( k ) + 1

          END DO
!------------------------------------------------------------------------------
       END IF
    END DO
!------------------------------------------------------------------------------
    WHERE( Visited >= 1 ) NormalDisplacement = NormalDisplacement / Visited

    DEALLOCATE( Visited )
!------------------------------------------------------------------------------
  END SUBROUTINE ComputeNormalDisplacement
!------------------------------------------------------------------------------
  SUBROUTINE ComputeDisplacementVelocity(Displ,PrevDispl,DisplPerm,&
       DisplVelo,DisplVeloPerm,DispDofs,VeloDofs,dt)

    USE DefUtils

    IMPLICIT NONE

    REAL(KIND=dp), POINTER :: Displ(:),PrevDispl(:,:),DisplVelo(:)
    REAL(KIND=dp) :: dt
    INTEGER, POINTER :: DisplPerm(:),DisplVeloPerm(:)
    INTEGER :: DispDofs, VeloDofs
    !---------------------------------
    INTEGER :: i, di, j, k

    DO i=1,SIZE( DisplPerm )
      di = DisplPerm(i)
      IF(di==0) CYCLE
      DO j=1,VeloDofs
        k = DispDofs*(di-1)+j
        DisplVelo(VeloDofs*(di-1)+j) = (Displ(k) - PrevDispl(k,1))/dt
      END DO
    END DO

  END SUBROUTINE ComputeDisplacementVelocity

!------------------------------------------------------------------------------
   SUBROUTINE ComputeStress( Displacement, NodalStress, &
              VonMises, DisplPerm, StressPerm, &
              NodalStrain, PrincipalStress, PrincipalStrain, Tresca, PrincipalAngle,&
              EvaluateAtIP,EvaluateLoadAtIp)
!------------------------------------------------------------------------------
     INTEGER :: DisplPerm(:)
     INTEGER, POINTER :: StressPerm(:)
     REAL(KIND=dp) :: VonMises(:), NodalStress(:), Displacement(:), &
                      NodalStrain(:), PrincipalStress(:), PrincipalStrain(:), &
                      Tresca(:), PrincipalAngle(:)
     LOGICAL, OPTIONAL  :: EvaluateAtIP(3),EvaluateLoadAtIp
!------------------------------------------------------------------------------
     TYPE(Nodes_t) :: Nodes
     INTEGER :: n,nd
     TYPE(Element_t), POINTER :: Element

     INTEGER :: i,j,k,l,p,q, t, dim,sdim,elem, IND(9), BodyId,EqId, ncomp
     LOGICAL :: stat, CSymmetry, Isotropic(2), UseMask, ContactOn
     INTEGER, POINTER :: Visited(:), Indexes(:), Permutation(:)
     REAL(KIND=dp) :: u,v,w,x,y,z,Strain(3,3),Stress(3,3),LGrad(3,3),detJ, &
          Young, Poisson, Ident(3,3), C(6,6), S(6), weight, st, Work(9), Principal(3), Relax
     REAL(KIND=dp), ALLOCATABLE :: Basis(:),dBasisdx(:,:),  FORCE(:), ForceG(:), &
        SBasis(:,:), LocalDisplacement(:,:), MASS(:,:), SFORCE(:), SForceG(:)

     TYPE(Solver_t), POINTER :: StSolver

     LOGICAL :: FirstTime = .TRUE., OptimizeBW, GlobalBubbles, &
          LimiterOn

     TYPE(GaussIntegrationPoints_t), TARGET :: IntegStuff
     CHARACTER(LEN=MAX_NAME_LEN) :: eqname

     TYPE(NodalProjector_t), SAVE :: Proj
     LOGICAL :: Rebuilt

     SAVE Nodes, ForceG, SForceG

     ! These variables are needed for Principal stress calculation
     ! they are quite small and allocated even if principal stress calculation
     ! is not requested
     REAL(KIND=dp) :: PriCache(3,3), PriTmp, PriW(3),PriWork(102)
     INTEGER       :: PriN=3, PriLWork=102, PriInfo=0
     REAL(KIND=dp) :: PriAngT1=0, PriAngT2=0, PriAngV(3)=0
!------------------------------------------------------------------------------

     dim = CoordinateSystemDimension()

     ! Components stored per node, 4 in two dimensions and 6 in three. IND maps a
     ! tensor index pair onto a slot in either, the 2D layout being the 3D one
     ! truncated, so a slot beyond ncomp is one that is identically zero here and
     ! simply not stored.
     ncomp = SymTensorOutputComponents( dim )

     CALL Info('StressSolver','------------------------------------------',Level=5)
     CALL Info('StressSolver','Starting Stress Computation',Level=5)

     CALL ListSetNameSpace('stress:')

     n = MAX( Mesh % MaxElementDOFs, Mesh % MaxElementNodes )
     ALLOCATE( Indexes(n), LocalDisplacement(4,n), &
         MASS(n,n), FORCE(ncomp*n), &
         SFORCE(ncomp*n), &
         Basis(n), dBasisdx(n,3) )

     ! Derived rather than assumed true: SetGlobalBubblesFlag falls back to the
     ! solver's "Element" definition, and then to the Equation section's, so a case
     ! with no bubbles no longer gets a projection matrix built as though it had.
     GlobalBubbles = SetGlobalBubblesFlag( Solver )

     CALL NodalProjectorSetup( Proj, Solver, 'stress:', 'Calculate Stresses', &
         'StressTemp', GlobalBubbles, Rebuilt, VarPerm = StressPerm, &
         ReuseExisting = .TRUE. )

     StSolver => Proj % PSolver
     Permutation => Proj % Perm
     UseMask = Proj % UseMask
     eqname = Proj % EqName

     IF ( Rebuilt ) THEN
       IF ( ALLOCATED(ForceG) ) DEALLOCATE( ForceG )
       IF ( ALLOCATED(SForceG) ) DEALLOCATE( SForceG )
       ALLOCATE( ForceG(StSolver % Matrix % NumberOfRows*ncomp) )
       ALLOCATE( SForceG(StSolver % Matrix % NumberOfRows*ncomp) )
     END IF

     ! Limiters, contact conditions, residual mode, eigen/harmonic settings and the
     ! relaxation factor are put aside here and given back by NodalProjectorEnd.
     CALL NodalProjectorBegin( Proj, Solver )

     Ident = 0.0d0
     DO i=1,3
        Ident(i,i) = 1.0d0
     END DO

     CSymmetry = CurrentCoordinateSystem() == AxisSymmetric .OR. &
                 CurrentCoordinateSystem() == CylindricSymmetric

     IND = (/ 1, 4, 6, 4, 2, 5, 6, 5, 3 /)

     NodalStress  = 0.0d0
     ForceG       = 0.0d0
     SForceG      = 0.0d0
     IF(CalculateStrains) THEN
       NodalStrain  = 0.0d0
     END IF

     !CALL DefaultInitialize()

     CALL InitializeToZero( StSolver % Matrix, StSolver % Matrix % RHS )
     IF( ALLOCATED(StSolver % Matrix % ConstrainedDOF) ) THEN
       StSolver % Matrix % ConstrainedDOF = .FALSE.
     END IF
     IF( ALLOCATED(StSolver % Matrix % Dvalues) ) THEN
       StSolver % Matrix % Dvalues = 0._dp
     END IF

     DO elem = 1,Solver % NumberOfActiveElements
        Element => GetActiveElement(elem, Solver)
        n  = GetElementNOFNodes()
        nd = GetElementDOFs( Indexes )

        Equation => GetEquation()

        ! Check if stresses wanted for this body:
        ! ---------------------------------------
        IF( UseMask ) THEN
          IF(.NOT. GetLogical( Equation, eqname, Found )) CYCLE
        END IF

        ! Get material parameters:
        ! ------------------------
        Material => GetMaterial()

        IF  (EvaluateAtIP(2)) THEN
          HeatExpansionCoeff = 0.0_dp
          Isotropic(2) = .TRUE. ! we assume isotropy for function, at the moment
          !CALL ListInitElementKeyword(BetaIP_h,'Material','Heat Expansion Coefficient')
        ELSE
          CALL InputTensor( HeatExpansionCoeff, Isotropic(2),  &
               'Heat Expansion Coefficient', Material, n, Element % NodeIndexes, GotHeatExp )
        END IF

        !EvaluateAtIP(1)= &
        !     GetLogical( Material, 'Youngs Modulus at IP',Found)
        IF  (EvaluateAtIP(1)) THEN
          ElasticModulus = 0.0_dp
          Isotropic(1) = .TRUE. ! we assume isotropy for function, at the moment
        ELSE
          CALL InputTensor( ElasticModulus, Isotropic(1), &
               'Youngs Modulus', Material, n, Element % NodeIndexes )
        END IF

        PoissonRatio = 0.0d0
        IF ( Isotropic(1)   .AND. (.NOT.EvaluateAtIP(3))) &
             PoissonRatio(1:n) = GetReal( Material, 'Poisson Ratio' )

!!$        CALL InputTensor( HeatExpansionCoeff, Isotropic(2),  &
!!$            'Heat Expansion Coefficient', Material, n, Element % NodeIndexes, GotHeatExp )
!!$
!!$        CALL InputTensor( ElasticModulus, Isotropic(1), &
!!$                'Youngs Modulus', Material, n, Element % NodeIndexes )
        PlaneStress = ListGetLogical( Equation, 'Plane Stress', stat )
        !PoissonRatio(1:n) = GetReal( Material, 'Poisson Ratio', Stat )

        ! Element nodal points:
        ! ---------------------
        CALL GetElementNodes( Nodes )

        ! Displacement field at element nodal points:
        ! -------------------------------------------
        CALL GetVectorLocalSolution( LocalDisplacement, USolver=Solver )

        IF( GotHeatExp ) THEN
          ReferenceTemperature(1:n) = GetReal(Material, 'Reference Temperature', Found )
          CALL GetScalarLocalSolution( LocalTemperature, 'Temperature', USolver=Solver )
          LocalTemperature(1:n) = LocalTemperature(1:n) - ReferenceTemperature(1:n)
        ELSE
          LocalTemperature(1:nd) = 0.0_dp
        END IF

        ! Integrate local stresses:
        ! -------------------------
        IntegStuff = GaussPoints( Element )
        Stress = 0.0d0
        Strain  = 0.0d0
        MASS   = 0.0d0
        FORCE  = 0.0d0
        SFORCE = 0.0d0

        DO t=1,IntegStuff % n
          u = IntegStuff % u(t)
          v = IntegStuff % v(t)
          w = IntegStuff % w(t)
          Weight = IntegStuff % s(t)

          stat = ElementInfo( Element, Nodes, u, v, w, detJ, &
             Basis, dBasisdx )

          Weight = Weight * detJ
          IF ( CSymmetry ) Weight = Weight * SUM( Basis(1:n) * Nodes % x(1:n) )

          CALL LocalStress( Stress, Strain, PoissonRatio, &
              ElasticModulus, HeatExpansionCoeff, LocalTemperature, &
              Isotropic, CSymmetry, PlaneStress, LocalDisplacement, &
              Basis, dBasisdx, Nodes, dim, n, nd, .TRUE.,&
              argEvaluateAtIP=EvaluateAtIP, argEvaluateLoadAtIP=EvaluateLoadAtIP,GaussPoint=t )

          CALL NodalProjectorMass( MASS, Basis, nd, Weight )
          CALL NodalProjectorTensor( FORCE, Basis, nd, ncomp, Weight, Stress )
          CALL NodalProjectorTensor( SFORCE, Basis, nd, ncomp, Weight, Strain )
        END DO

        CALL DefaultUpdateEquations( MASS, FORCE )

        CALL NodalProjectorGlue( ForceG, FORCE, Permutation, Indexes, nd, ncomp )
        CALL NodalProjectorGlue( SForceG, SFORCE, Permutation, Indexes, nd, ncomp )
      END DO

      CALL NodalProjectorSolve( Proj, 'Stress', ncomp, ForceG, NodalStress, StressPerm )
      IF( CalculateStrains ) &
          CALL NodalProjectorSolve( Proj, 'Strain', ncomp, SForceG, NodalStrain, StressPerm )

      ! Von Mises stress from the component nodal values:
      ! -------------------------------------------------
      VonMises = 0
      DO i=1,SIZE( StressPerm )
         IF ( StressPerm(i) <= 0 ) CYCLE

         q = ncomp * (StressPerm(i)-1)
         CALL OutputVector2Tensor( NodalStress(q+1:q+ncomp), ncomp, Stress )

         Stress(:,:) = Stress(:,:) - TRACE(Stress(:,:),3) * Ident/3

         DO j=1,3
            DO k=1,3
              VonMises(StressPerm(i)) = VonMises(StressPerm(i)) + Stress(j,k)**2
            END DO
         END DO
      END DO

      VonMises = SQRT( 3.0d0 * VonMises / 2.0d0 )

      !Principal stresses and Tresca
      IF(CalcPrincipalAll) THEN
        DO i=1,SIZE( StressPerm )
          IF ( StressPerm(i) <= 0 ) CYCLE
          !Stresses:
          sdim=3
          IF (dim==2.AND.PlaneStress) sdim=2

          q = ncomp * (StressPerm(i)-1)
          CALL OutputVector2Tensor( NodalStress(q+1:q+ncomp), ncomp, PriCache )

          !Use lapack function to do solve eigenvalues (i.e. principal stresses)
          CALL DSYEV( 'N', 'U', sdim, PriCache, 3, PriW, PriWork, PriLWork, PriInfo )
          IF (PriInfo /= 0) THEN !error in dsyev
            PriW = 0; !we probably should put NaN in error
          END IF

          DO l=1,sdim
            ! eigenvalues are returned in opposite order
            PrincipalStress(3 * (StressPerm(i)-1 )+l) = PriW(sdim+1-l)
          END DO

          IF(CalcPrincipalAngle) THEN
            !DSYEV has changed the vector, so well copy it again from NodalStress
            q = ncomp * (StressPerm(i)-1)
            CALL OutputVector2Tensor( NodalStress(q+1:q+ncomp), ncomp, PriCache )

            DO k=1,3 ! for all principal stresses
              ! This is where things get _very_ heary. The code below
              ! solves the following equation system:
              !   (s11-p)v1 + s12*v2 + s13*v3=0
              !   s12*v1    + (s22-p)*v2 + s23*v3=0
              !   v1**2 + v2**2 + v3**2 = 1
              !   where v1...3 are the directional cosines of the primary stresses,
              !   sij are the stress matrix components and
              !   p   is the primary stress in question
              ! The code is practically unreadable.
              ! This code unit has been tested with the non-trivial
              ! known solutions from following textbooks:
              !   Pennala, E. 1992. Lujuusopin Perusteet
              !   Shames, I. H., Cozzarelli, F., A. Elastic and inelastic stress analysis
              PriAngT1 =( PriCache(1,2) + &
                 ((PriCache(2,2)-PriW(4-k)) * (PriCache(1,1)-PriW(4-k))) / &
                 (-PriCache(1,2) ) ) / &
                (((PriCache(2,2)-PriW(4-k))*PriCache(1,3))/&
                  PriCache(1,2) - PriCache(2,3) )
              PriAngT2 =(PriCache(1,1)-PriW(4-k))/(PriCache(1,2)) + &
                     PriAngT1*PriCache(1,3)/PriCache(1,2)
              PriAngV(1) = (1/(1+PriAngT1**2 + PriAngT2**2))**0.5_dp
              PriAngV(2) = -PriAngT2 * PriAngV(1)
              PriAngV(3) =  PriAngT1 * PriAngV(1)

              PrincipalAngle(9 * (StressPerm(i)-1 ) +3*(k-1) + 1)    = &
                          (ACOS(PriAngV(1)) ) !angle in radians *360/6.28
              PrincipalAngle(9 * (StressPerm(i)-1 ) +3*(k-1) + 2) = &
                          (ACOS(PriAngV(2)) ) !angle in radians *360/6.28
              PrincipalAngle(9 * (StressPerm(i)-1 ) +3*(k-1) + 3) = &
                          (ACOS(PriAngV(3)) ) !angle in radians *360/6.28
            END DO
          END IF

          !Tresca
          Tresca(StressPerm(i)) = (PrincipalStress(3*(StressPerm(i)-1) +1) - &
                       PrincipalStress(3*(StressPerm(i)-1) +2))/2
          PriTmp = (PrincipalStress(3*(StressPerm(i)-1) +2) - &
                       PrincipalStress(3*(StressPerm(i)-1) +3))/2
          IF (PriTmp > Tresca(StressPerm(i)) ) Tresca(StressPerm(i)) = PriTmp

          PriTmp = (PrincipalStress(3*(StressPerm(i)-1) +1) - &
                       PrincipalStress(3*(StressPerm(i)-1) +3))/2
          IF (PriTmp > Tresca(StressPerm(i)) ) Tresca(StressPerm(i)) = PriTmp

          !Strain:
          IF (CalcPrincipalStrain) THEN
            q = ncomp * (StressPerm(i)-1)
            CALL OutputVector2Tensor( NodalStrain(q+1:q+ncomp), ncomp, PriCache )

            sdim=3; IF(dim==2.AND..NOT.PlaneStress) sdim=2

            !Use lapack function to do solve eigenvalues
            CALL DSYEV( 'N', 'U', sdim, PriCache, 3, PriW, PriWork, PriLWork, PriInfo )
            IF(PriInfo /= 0) PriW = 0;
            DO l=1,sdim
              ! eigenvalues are returned in opposite order
              PrincipalStrain(3 * (StressPerm(i)-1 )+l) = PriW(sdim+1-l)
            END DO
          END IF ! CalculatePrincipalStrain
        END DO
      END IF ! Calculate Principal

      DEALLOCATE( Basis, dBasisdx )
      DEALLOCATE( Indexes, LocalDisplacement, MASS, FORCE )

      CALL NodalProjectorEnd( Proj, Solver )

      CALL Info('StressSolver','Finished Stress Computation',Level=7)
      CALL Info('StressSolver','------------------------------------------',Level=7)

!------------------------------------------------------------------------------
   END SUBROUTINE ComputeStress
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
! Model lumping lives in fem/src/ModelLumping.F90. Nothing in it depended on this
! solver beyond the solved displacement and the bulk matrix, so it is not one
! solver's private property any more.
!------------------------------------------------------------------------------


  END SUBROUTINE StressSolverLegacy
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
   SUBROUTINE StressSolver_Boundary_Residual( Model, Edge, Mesh, Quant, Perm, Gnorm, Indicator )
     USE StressLocal
     USE DefUtils
     IMPLICIT NONE
     TYPE(Model_t) :: Model
     INTEGER :: Perm(:)
     TYPE( Mesh_t )    :: Mesh
     TYPE( Element_t ) :: Edge
     REAL(KIND=dp) :: Quant(:), Indicator(2), Gnorm
     CALL ElasticityBoundaryResidual( Model, Edge, Mesh, Quant, Perm, Gnorm, Indicator, &
         LargeDeflection = .FALSE. )
   END SUBROUTINE StressSolver_Boundary_Residual
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE StressSolver_Edge_Residual( Model,Edge,Mesh,Quant,Perm, Indicator )
     USE StressLocal
     USE DefUtils
     IMPLICIT NONE
     TYPE(Model_t) :: Model
     INTEGER :: Perm(:)
     TYPE(Mesh_t) :: Mesh
     TYPE(Element_t) :: Edge
     REAL(KIND=dp) :: Quant(:), Indicator(2)
     CALL ElasticityEdgeResidual( Model, Edge, Mesh, Quant, Perm, Indicator, &
         LargeDeflection = .FALSE. )
   END SUBROUTINE StressSolver_Edge_Residual
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
   SUBROUTINE StressSolver_Inside_Residual( Model, Element,  &
        Mesh, Quant, Perm, Fnorm, Indicator )
     USE StressLocal
     USE DefUtils
     IMPLICIT NONE
     TYPE(Model_t) :: Model
     INTEGER :: Perm(:)
     TYPE( Mesh_t )    :: Mesh
     TYPE( Element_t ) :: Element
     REAL(KIND=dp) :: Quant(:), Indicator(2), Fnorm
     CALL ElasticityInsideResidual( Model, Element, Mesh, Quant, Perm, Fnorm, Indicator, &
         LargeDeflection = .FALSE. )
   END SUBROUTINE StressSolver_Inside_Residual
!------------------------------------------------------------------------------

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
! *  Original Date: 31 Dec 2026
! *
! ****************************************************************************/

!> \ingroup ElmerLib
!> \{

!------------------------------------------------------------------------------
!>  Phase change on a fixed mesh for the heat equation. The latent heat is
!>  included in the enthalpy H(T), and enters the equation as an effective heat
!>  capacity that is added to rho*c_p. "Phase Change Model" selects how it is
!>  computed:
!>
!>    Enthalpy Derivative:  dH/dT, the slope of the enthalpy curve at the nodes
!>    Enthalpy Gradient:    |grad H| / |grad T| at the integration points
!>    Temporal:             (H-H_prev) / (T-T_prev) at the nodes
!>
!>  The first two are also known by their original names "Spatial 1" and "Spatial 2".
!>
!>  The enthalpy is given by "Enthalpy" (per volume), or by "Specific Enthalpy"
!>  (per mass), as a function of temperature.
!>
!>  The module also has the control of the timestep by "Check Latent Heat
!>  Release", and the heat flux of a moving interface for the "Phase Change"
!>  boundary condition.
!>
!>  PhaseChangeInit and PhaseChangeInitBC are called in serial on each visit of
!>  the solver. The element routines may then be called from threads.
!------------------------------------------------------------------------------
MODULE PhaseChangeUtils

  USE DefUtils

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: PhaseChangeInit, PhaseChangeElement, PhaseChangeAddCapacityVec, &
      PhaseChangeCapacity
  PUBLIC :: PhaseChangeInitBC, IsPhaseChangeBC, PhaseChangeFlux, PhaseChangePullFlux, &
      PhaseChangeNode, InterfaceNormal
  PUBLIC :: PhaseStepStart, PhaseStepNext, PhaseStepRejected

  INTEGER, PARAMETER :: PHASE_UNKNOWN = -1, PHASE_NONE = 0, PHASE_SPATIAL_1 = 1, &
      PHASE_SPATIAL_2 = 2, PHASE_TEMPORAL = 3

  !> What the capacity of one element is computed from: the nodal enthalpy and
  !> temperature if UseGradient, otherwise the nodal capacity.
  TYPE, PUBLIC :: PhaseChangeElement_t
    LOGICAL :: Active = .FALSE., UseGradient = .FALSE.
    INTEGER :: n = 0
    REAL(KIND=dp), ALLOCATABLE :: Temp(:), Enthalpy(:), Capacity(:)
  END TYPE PhaseChangeElement_t

  !> State of the substepping by "Check Latent Heat Release"
  TYPE, PUBLIC :: PhaseStep_t
    PRIVATE
    LOGICAL :: Check = .FALSE., Transient = .FALSE., First = .TRUE.
    REAL(KIND=dp) :: Timestep, dt, Time, Relax
    REAL(KIND=dp), ALLOCATABLE :: PrevTemp(:)
  END TYPE PhaseStep_t

  ! The model of each body
  INTEGER, ALLOCATABLE, SAVE :: BodyModel(:)

  TYPE(Variable_t), POINTER, SAVE :: TempVar => NULL()

  ! The handles cache the values of the latest element. Hence the enthalpies of the
  ! current and previous timestep have handles of their own.
  TYPE(ValueHandle_t), SAVE :: Enthalpy_h, SpecEnthalpy_h, EnthalpyPrev_h, &
      SpecEnthalpyPrev_h, Density_h
  TYPE(ValueHandle_t), SAVE :: Flag_h, Velo_h(3), LatentHeat_h, BCDensity_h

CONTAINS

!------------------------------------------------------------------------------
!> Find the model of each body, and initialize the handles of the bulk assembly.
!------------------------------------------------------------------------------
  SUBROUTINE PhaseChangeInit( Solver )
    TYPE(Solver_t) :: Solver

    INTEGER :: i
    LOGICAL :: Found

    TempVar => Solver % Variable

    IF( ALLOCATED( BodyModel ) ) DEALLOCATE( BodyModel )
    ALLOCATE( BodyModel( CurrentModel % NumberOfBodies ) )

    ! The equation has the priority over the material
    DO i=1,CurrentModel % NumberOfBodies
      BodyModel(i) = EquationModel( i, Found )
      IF( .NOT. Found ) BodyModel(i) = MaterialModel( i )
    END DO

    CALL ListInitElementKeyword( Enthalpy_h,'Material','Enthalpy')
    CALL ListInitElementKeyword( SpecEnthalpy_h,'Material','Specific Enthalpy')
    CALL ListInitElementKeyword( EnthalpyPrev_h,'Material','Enthalpy')
    CALL ListInitElementKeyword( SpecEnthalpyPrev_h,'Material','Specific Enthalpy')
    CALL ListInitElementKeyword( Density_h,'Material','Density')
  END SUBROUTINE PhaseChangeInit


!------------------------------------------------------------------------------
!> The model given in the equation of the body.
!------------------------------------------------------------------------------
  FUNCTION EquationModel( BodyId, Found ) RESULT( PhaseModel )
    INTEGER, INTENT(IN) :: BodyId
    LOGICAL, INTENT(OUT) :: Found
    INTEGER :: PhaseModel, k

    PhaseModel = PHASE_NONE
    k = ListGetInteger( CurrentModel % Bodies(BodyId) % Values,'Equation',Found )
    IF( Found ) PhaseModel = ListModel( CurrentModel % Equations(k) % Values, Found )
  END FUNCTION EquationModel


!------------------------------------------------------------------------------
!> The model given in the material of the body.
!------------------------------------------------------------------------------
  FUNCTION MaterialModel( BodyId ) RESULT( PhaseModel )
    INTEGER, INTENT(IN) :: BodyId
    LOGICAL :: Found
    INTEGER :: PhaseModel, k

    PhaseModel = PHASE_NONE
    k = ListGetInteger( CurrentModel % Bodies(BodyId) % Values,'Material',Found )
    IF( Found ) PhaseModel = ListModel( CurrentModel % Materials(k) % Values, Found )
  END FUNCTION MaterialModel


  FUNCTION ListModel( List, Found ) RESULT( PhaseModel )
    TYPE(ValueList_t), POINTER :: List
    LOGICAL, INTENT(OUT) :: Found
    INTEGER :: PhaseModel
    CHARACTER(LEN=MAX_NAME_LEN) :: str

    PhaseModel = PHASE_NONE
    str = ListGetString( List,'Phase Change Model',Found )
    IF( .NOT. Found ) RETURN

    SELECT CASE( str )
    CASE('none')
      PhaseModel = PHASE_NONE
    CASE('spatial 1','enthalpy derivative')
      PhaseModel = PHASE_SPATIAL_1
    CASE('spatial 2','enthalpy gradient')
      PhaseModel = PHASE_SPATIAL_2
    CASE('temporal')
      PhaseModel = PHASE_TEMPORAL
    CASE DEFAULT
      ! The body may belong to some other solver, so this is not fatal yet
      PhaseModel = PHASE_UNKNOWN
    END SELECT
  END FUNCTION ListModel


!------------------------------------------------------------------------------
!> Compute what is needed for the capacity of an element, once per element.
!------------------------------------------------------------------------------
  SUBROUTINE PhaseChangeElement( Element, n, PC )
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n                      !< Number of nodes
    TYPE(PhaseChangeElement_t), INTENT(OUT) :: PC

    TYPE(ValueList_t), POINTER :: Material
    REAL(KIND=dp) :: PrevTemp(n), Fraction(n)
    INTEGER :: PhaseModel
    LOGICAL :: Found

    PhaseModel = BodyModel( Element % BodyId )
    IF( PhaseModel == PHASE_NONE ) RETURN
    IF( PhaseModel == PHASE_UNKNOWN ) THEN
      CALL Fatal('PhaseChangeElement','"Phase Change Model" of body '//I2S(Element % BodyId)//&
          ' should be "Enthalpy Derivative" (or "Spatial 1"), "Enthalpy Gradient" '//&
          '(or "Spatial 2"), "Temporal" or "None"')
    END IF

    PC % Active = .TRUE.
    PC % n = n
    ALLOCATE( PC % Temp(n) )
    CALL NodalTemperature( Element, n, PC % Temp )

    Material => GetMaterial( Element )

    SELECT CASE( PhaseModel )

    CASE( PHASE_SPATIAL_2 )
      IF( ListCheckPresent( Material,'Enthalpy Fraction' ) ) THEN
        CALL Warn('PhaseChangeElement','"Enthalpy Fraction" is not used by "Enthalpy Gradient"')
      END IF

      ! The ratio of the gradients is not defined if the temperature is constant
      PC % UseGradient = MAXVAL( PC % Temp ) - MINVAL( PC % Temp ) > AEPS
      IF( PC % UseGradient ) THEN
        ALLOCATE( PC % Enthalpy(n) )
        CALL NodalEnthalpy( Element, n, PC % Enthalpy )
        RETURN
      END IF
      PC % Capacity = EnthalpyDerivative( Element, n, Material )

    CASE( PHASE_SPATIAL_1 )
      PC % Capacity = GivenCapacity( Element, n, Material )

    CASE( PHASE_TEMPORAL )
      CALL NodalTemperature( Element, n, PrevTemp, Previous = .TRUE. )
      IF( ANY( ABS( PC % Temp - PrevTemp ) < AEPS ) ) THEN
        PC % Capacity = GivenCapacity( Element, n, Material )
      ELSE
        PC % Capacity = EnthalpySecant( Element, n, PC % Temp - PrevTemp )
      END IF
    END SELECT

    Fraction = ListGetReal( Material,'Enthalpy Fraction',n,Element % NodeIndexes,Found )
    IF( Found .AND. PhaseModel /= PHASE_SPATIAL_2 ) PC % Capacity = Fraction * PC % Capacity
  END SUBROUTINE PhaseChangeElement


!------------------------------------------------------------------------------
!> Temperature at the nodes on the current or on the previous timestep. If there is
!> no previous timestep, as in steady state, the current values are returned.
!------------------------------------------------------------------------------
  SUBROUTINE NodalTemperature( Element, n, Temp, Previous )
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n
    REAL(KIND=dp), INTENT(OUT) :: Temp(n)
    LOGICAL, OPTIONAL :: Previous

    REAL(KIND=dp), POINTER :: Values(:)
    INTEGER :: i, k

    Values => TempVar % Values
    IF( PRESENT( Previous ) ) THEN
      IF( Previous .AND. ASSOCIATED( TempVar % PrevValues ) ) Values => TempVar % PrevValues(:,1)
    END IF

    DO i=1,n
      k = TempVar % Perm( Element % NodeIndexes(i) )
      IF( k > 0 ) THEN
        Temp(i) = Values( TempVar % Dofs*(k-1) + 1 )
      ELSE
        Temp(i) = 0.0_dp
      END IF
    END DO
  END SUBROUTINE NodalTemperature


!------------------------------------------------------------------------------
!> Values of a keyword at the nodes. The handles evaluate at a point given by the
!> basis functions, and these are 0 or 1 at the nodes.
!------------------------------------------------------------------------------
  SUBROUTINE NodalValues( Handle, Element, n, Values, Found, tstep )
    TYPE(ValueHandle_t) :: Handle
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n
    REAL(KIND=dp), INTENT(OUT) :: Values(n)
    LOGICAL, INTENT(OUT) :: Found
    INTEGER, OPTIONAL :: tstep

    REAL(KIND=dp) :: Basis(n)
    INTEGER :: i

    DO i=1,n
      Basis = 0.0_dp
      Basis(i) = 1.0_dp
      Values(i) = ListGetElementReal( Handle, Basis, Element, Found, tstep=tstep )
    END DO
  END SUBROUTINE NodalValues


!------------------------------------------------------------------------------
!> Enthalpy per volume at the nodes.
!------------------------------------------------------------------------------
  SUBROUTINE NodalEnthalpy( Element, n, Enthalpy )
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n
    REAL(KIND=dp), INTENT(OUT) :: Enthalpy(n)

    REAL(KIND=dp) :: Density(n)
    LOGICAL :: Found

    CALL NodalValues( SpecEnthalpy_h, Element, n, Enthalpy, Found )
    IF( Found ) THEN
      CALL NodalValues( Density_h, Element, n, Density, Found )
      Enthalpy = Enthalpy * Density
    ELSE
      CALL NodalValues( Enthalpy_h, Element, n, Enthalpy, Found )
    END IF
  END SUBROUTINE NodalEnthalpy


!------------------------------------------------------------------------------
!> Capacity from the change of the enthalpy during the timestep.
!> With specific enthalpy the density is that of the current timestep.
!------------------------------------------------------------------------------
  FUNCTION EnthalpySecant( Element, n, dTemp ) RESULT( Capacity )
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n
    REAL(KIND=dp), INTENT(IN) :: dTemp(n)
    REAL(KIND=dp) :: Capacity(n)

    REAL(KIND=dp) :: H(n), PrevH(n), Density(n)
    LOGICAL :: Found, Specific

    CALL NodalValues( SpecEnthalpy_h, Element, n, H, Specific )
    IF( Specific ) THEN
      CALL NodalValues( SpecEnthalpyPrev_h, Element, n, PrevH, Found, tstep=-1 )
      CALL NodalValues( Density_h, Element, n, Density, Found )
      Capacity = ( H - PrevH ) / dTemp * Density
    ELSE
      CALL NodalValues( Enthalpy_h, Element, n, H, Found )
      CALL NodalValues( EnthalpyPrev_h, Element, n, PrevH, Found, tstep=-1 )
      Capacity = ( H - PrevH ) / dTemp
    END IF
  END FUNCTION EnthalpySecant


!------------------------------------------------------------------------------
!> Capacity from "Effective Heat Capacity", or if not given, from dH/dT.
!------------------------------------------------------------------------------
  FUNCTION GivenCapacity( Element, n, Material ) RESULT( Capacity )
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n
    TYPE(ValueList_t), POINTER :: Material
    REAL(KIND=dp) :: Capacity(n)

    LOGICAL :: Found

    Capacity = ListGetReal( Material,'Effective Heat Capacity',n,Element % NodeIndexes,Found )
    IF( .NOT. Found ) Capacity = EnthalpyDerivative( Element, n, Material )
  END FUNCTION GivenCapacity


!------------------------------------------------------------------------------
!> Capacity from dH/dT at the nodes. The derivative is known for a table. For a
!> function it is a difference over "Enthalpy Temperature Differential".
!------------------------------------------------------------------------------
  FUNCTION EnthalpyDerivative( Element, n, Material ) RESULT( Capacity )
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: n
    TYPE(ValueList_t), POINTER :: Material
    REAL(KIND=dp) :: Capacity(n)

    REAL(KIND=dp) :: dT
    LOGICAL :: Found

    dT = ListGetCReal( Material,'Enthalpy Temperature Differential',Found )
    IF( .NOT. Found ) dT = 1.0d-3

    IF( ListCheckPresent( Material,'Specific Enthalpy' ) ) THEN
      Capacity = ListGetReal( Material,'Density',n,Element % NodeIndexes ) * &
          ListGetDerivValue( Material,'Specific Enthalpy',n,Element % NodeIndexes,dT )
    ELSE
      Capacity = ListGetDerivValue( Material,'Enthalpy',n,Element % NodeIndexes,dT )
    END IF
  END FUNCTION EnthalpyDerivative


!------------------------------------------------------------------------------
!> Add the capacity of the phase change to rho*c_p at all integration points.
!------------------------------------------------------------------------------
  SUBROUTINE PhaseChangeAddCapacityVec( PC, ngp, dim, Basis, dBasisdx, RhoCp )
    TYPE(PhaseChangeElement_t), INTENT(IN) :: PC
    INTEGER, INTENT(IN) :: ngp, dim
    REAL(KIND=dp), INTENT(IN) :: Basis(:,:), dBasisdx(:,:,:)
    REAL(KIND=dp), INTENT(INOUT) :: RhoCp(:)

    REAL(KIND=dp) :: GradH2(ngp), GradT2(ngp), dH(ngp), dT(ngp)
    INTEGER :: i, p, n

    IF( .NOT. PC % Active ) RETURN
    n = PC % n

    IF( .NOT. PC % UseGradient ) THEN
      RhoCp(1:ngp) = RhoCp(1:ngp) + MATMUL( Basis(1:ngp,1:n), PC % Capacity )
      RETURN
    END IF

    GradH2 = 0.0_dp
    GradT2 = 0.0_dp
    DO i=1,dim
      dH = 0.0_dp
      dT = 0.0_dp
      DO p=1,n
        dH = dH + PC % Enthalpy(p) * dBasisdx(1:ngp,p,i)
        dT = dT + PC % Temp(p) * dBasisdx(1:ngp,p,i)
      END DO
      GradH2 = GradH2 + dH**2
      GradT2 = GradT2 + dT**2
    END DO

    WHERE( GradT2 > TINY( 1.0_dp ) )
      RhoCp(1:ngp) = RhoCp(1:ngp) + SQRT( GradH2 / GradT2 )
    END WHERE
  END SUBROUTINE PhaseChangeAddCapacityVec


!------------------------------------------------------------------------------
!> The capacity of the phase change at one integration point.
!------------------------------------------------------------------------------
  FUNCTION PhaseChangeCapacity( PC, dim, Basis, dBasisdx ) RESULT( Capacity )
    TYPE(PhaseChangeElement_t), INTENT(IN) :: PC
    INTEGER, INTENT(IN) :: dim
    REAL(KIND=dp), INTENT(IN) :: Basis(:), dBasisdx(:,:)
    REAL(KIND=dp) :: Capacity

    REAL(KIND=dp) :: GradH2, GradT2
    INTEGER :: i, n

    Capacity = 0.0_dp
    IF( .NOT. PC % Active ) RETURN
    n = PC % n

    IF( PC % UseGradient ) THEN
      GradH2 = 0.0_dp
      GradT2 = 0.0_dp
      DO i=1,dim
        GradH2 = GradH2 + SUM( PC % Enthalpy * dBasisdx(1:n,i) )**2
        GradT2 = GradT2 + SUM( PC % Temp * dBasisdx(1:n,i) )**2
      END DO
      IF( GradT2 > TINY( GradT2 ) ) Capacity = SQRT( GradH2 / GradT2 )
    ELSE
      Capacity = SUM( PC % Capacity * Basis(1:n) )
    END IF
  END FUNCTION PhaseChangeCapacity


!------------------------------------------------------------------------------
!> Initialize the handles of the "Phase Change" boundary condition.
!------------------------------------------------------------------------------
  SUBROUTINE PhaseChangeInitBC()
    INTEGER :: i

    CALL ListInitElementKeyword( Flag_h,'Boundary Condition','Phase Change')
    DO i=1,3
      CALL ListInitElementKeyword( Velo_h(i),'Boundary Condition','Phase Velocity '//I2S(i))
    END DO
    CALL ListInitElementKeyword( LatentHeat_h,'Material','Latent Heat')
    CALL ListInitElementKeyword( BCDensity_h,'Material','Density')
  END SUBROUTINE PhaseChangeInitBC


  FUNCTION IsPhaseChangeBC( Element ) RESULT( IsBC )
    TYPE(Element_t), POINTER :: Element
    LOGICAL :: IsBC, Found

    IsBC = ListGetElementLogical( Flag_h, Element, Found = Found )
  END FUNCTION IsPhaseChangeBC


!------------------------------------------------------------------------------
!> Heat flux of a solid/liquid interface that moves with "Phase Velocity i",
!> -k dT/dn = rho*L*(v.n). It is zero without the velocity, so that "Phase Change"
!> may be used also just to mark the interface for some other solver.
!> The latent heat and the density are those of the parent where they are found.
!------------------------------------------------------------------------------
  FUNCTION PhaseChangeFlux( Element, Nodes, u, v, Basis ) RESULT( Flux )
    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t) :: Nodes
    REAL(KIND=dp), INTENT(IN) :: u, v
    REAL(KIND=dp) :: Basis(:)
    REAL(KIND=dp) :: Flux

    REAL(KIND=dp) :: Velo(3), Normal(3), LatentHeat, Density
    INTEGER :: i
    LOGICAL :: Found

    DO i=1,3
      Velo(i) = ListGetElementReal( Velo_h(i), Basis, Element, Found )
    END DO
    LatentHeat = ListGetElementRealParent( LatentHeat_h, Basis, Element = Element, Found = Found )
    Density = ListGetElementRealParent( BCDensity_h, Basis, Element = Element, Found = Found )
    Normal = InterfaceNormal( Element, Nodes, u, v )

    Flux = LatentHeat * Density * SUM( Normal * Velo )
  END FUNCTION PhaseChangeFlux


!------------------------------------------------------------------------------
!> The same flux at a node when the interface stays in place and the material is pulled
!> through it. The velocity is "res: Pull Velocity i" of the simulation, or the convection
!> velocity of the material of the interface. The density is that of the solid.
!> This is for the user function MeltingHeat, and may be called from threads.
!------------------------------------------------------------------------------
  FUNCTION PhaseChangePullFlux( Model, Node ) RESULT( Flux )
    TYPE(Model_t) :: Model
    INTEGER, INTENT(IN) :: Node
    REAL(KIND=dp) :: Flux

    TYPE(Element_t), POINTER :: Element
    TYPE(ValueList_t), POINTER :: Material
    REAL(KIND=dp) :: RhoL, Normal(3), Velo(3)
    INTEGER :: i
    LOGICAL :: Found

    Element => GetCurrentElement()
    Material => BodyMaterial( Element % BodyId )
    DO i=1,3
      Velo(i) = ListGetConstReal( Model % Simulation,'res: Pull Velocity '//CHAR(48+i),Found )
      IF( .NOT. Found ) Velo(i) = ListGetConstReal( Material,'Convection Velocity '//CHAR(48+i),Found )
    END DO

    CALL PhaseChangeNode( Model, Element, Node, RhoL, Normal )
    Flux = RhoL * SUM( Normal * Velo )
  END FUNCTION PhaseChangePullFlux


!------------------------------------------------------------------------------
!> The latent heat of a volume, and the normal, at a node of an element of the interface.
!------------------------------------------------------------------------------
  SUBROUTINE PhaseChangeNode( Model, Element, Node, RhoL, Normal )
    TYPE(Model_t) :: Model
    TYPE(Element_t), POINTER :: Element
    INTEGER, INTENT(IN) :: Node
    REAL(KIND=dp), INTENT(OUT) :: RhoL, Normal(3)

    CHARACTER(*), PARAMETER :: Caller = 'MeltingHeat'
    TYPE(Element_t), POINTER :: Parent
    TYPE(ValueList_t), POINTER :: Material
    TYPE(Variable_t), POINTER :: NormalVar
    TYPE(Nodes_t) :: Nodes
    REAL(KIND=dp), TARGET :: x(27), y(27), z(27)
    REAL(KIND=dp) :: LatentHeat(27), Density, u, v
    INTEGER :: i, n, inode
    LOGICAL :: Found, IsSolid

    n = Element % TYPE % NumberOfNodes

    inode = 0
    DO i=1,n
      IF( Element % NodeIndexes(i) == Node ) inode = i
    END DO
    IF( inode == 0 ) CALL Fatal(Caller,'Node not found')

    Material => BodyMaterial( Element % BodyId )
    LatentHeat(1:n) = ListGetReal( Material,'Latent Heat',n,Element % NodeIndexes )

    ! The solid is on the right if it is not on the left
    Parent => Element % BoundaryInfo % Left
    IsSolid = .FALSE.
    IF( ASSOCIATED( Parent ) ) THEN
      Material => BodyMaterial( Parent % BodyId )
      IsSolid = ListGetLogical( Material,'Solid',Found )
    END IF
    IF( .NOT. IsSolid ) THEN
      Parent => Element % BoundaryInfo % Right
      IF( ASSOCIATED( Parent ) ) THEN
        Material => BodyMaterial( Parent % BodyId )
      ELSE IF( ParEnv % PEs > 1 ) THEN
        ! The solid is in another partition, use the material of the interface
        Material => BodyMaterial( Element % BodyId )
      ELSE
        CALL Fatal(Caller,'Parent not found')
      END IF
    END IF
    Density = ListGetConstReal( Material,'Density' )

    Found = .FALSE.
    NormalVar => VariableGet( Model % Variables,'Normals',ThisOnly=.TRUE. )
    IF( ASSOCIATED( NormalVar ) ) THEN
      Normal = ConsistentNormalVector( CurrentModel % Solver, NormalVar, Element, Found, Node = Node )
    END IF
    IF( .NOT. Found ) THEN
      x(1:n) = Model % Nodes % x( Element % NodeIndexes )
      y(1:n) = Model % Nodes % y( Element % NodeIndexes )
      z(1:n) = Model % Nodes % z( Element % NodeIndexes )
      Nodes % x => x(1:n)
      Nodes % y => y(1:n)
      Nodes % z => z(1:n)
      ! For line segments the normal in the center is usually sufficient
      u = 0.0_dp
      v = 0.0_dp
      IF( Element % TYPE % DIMENSION == 2 ) THEN
        u = Element % TYPE % NodeU(inode)
        v = Element % TYPE % NodeV(inode)
      END IF
      Normal = InterfaceNormal( Element, Nodes, u, v )
    END IF

    RhoL = LatentHeat(inode) * Density
  END SUBROUTINE PhaseChangeNode


  FUNCTION BodyMaterial( BodyId ) RESULT( Material )
    INTEGER, INTENT(IN) :: BodyId
    TYPE(ValueList_t), POINTER :: Material

    Material => CurrentModel % Materials( ListGetInteger( &
        CurrentModel % Bodies( BodyId ) % Values,'Material' ) ) % Values
  END FUNCTION BodyMaterial


!------------------------------------------------------------------------------
!> Normal vector of an interface between two bodies. When the partitions are divided along
!> the interface, only one of the bodies is known here. Then the direction is the same in all
!> partitions only if it is set by "Normal Target Body".
!------------------------------------------------------------------------------
  FUNCTION InterfaceNormal( Element, Nodes, u, v ) RESULT( Normal )
    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t) :: Nodes
    REAL(KIND=dp), INTENT(IN) :: u, v
    REAL(KIND=dp) :: Normal(3)

    Normal = NormalVector( Element, Nodes, u, v, .TRUE. )
    IF( ParEnv % PEs <= 1 ) RETURN
    IF( Element % BoundaryInfo % OutBody > 0 ) RETURN

    IF( .NOT. ( ASSOCIATED( Element % BoundaryInfo % Left ) .AND. &
        ASSOCIATED( Element % BoundaryInfo % Right ) ) ) CALL Fatal('InterfaceNormal', &
        'The partitions are divided along the interface, give "Normal Target Body" for it!')
  END FUNCTION InterfaceNormal


!------------------------------------------------------------------------------
!> The timestep may be divided so that no node jumps over a phase change ("Check
!> Latent Heat Release"). Without the check there is just one step. The use is:
!>
!>   CALL PhaseStepStart( Step, Solver, dt, Transient )
!>   DO WHILE( PhaseStepNext( Step, Solver ) )
!>     DO iter=1,maxiter
!>       ... assemble and solve ...
!>       IF( PhaseStepRejected( Step, Solver ) ) CYCLE
!>       ... check convergence ...
!>     END DO
!>   END DO
!------------------------------------------------------------------------------
  SUBROUTINE PhaseStepStart( Step, Solver, dt, Transient )
    TYPE(PhaseStep_t), INTENT(OUT) :: Step
    TYPE(Solver_t) :: Solver
    REAL(KIND=dp), INTENT(IN) :: dt
    LOGICAL, INTENT(IN) :: Transient

    LOGICAL :: Found

    Step % Check = ListCheckPresentAnyEquation( CurrentModel,'Check Latent Heat Release')
    Step % Transient = Transient
    Step % Timestep = dt
    Step % dt = dt
    Step % Time = 0.0_dp
    Step % Relax = GetCReal( Solver % Values,'Nonlinear System Relaxation Factor',Found )
    IF( .NOT. Found ) Step % Relax = 1.0_dp
  END SUBROUTINE PhaseStepStart


!------------------------------------------------------------------------------
!> Proceed to the next step. Returns false when the whole timestep has been done.
!------------------------------------------------------------------------------
  FUNCTION PhaseStepNext( Step, Solver ) RESULT( Continue )
    TYPE(PhaseStep_t), INTENT(INOUT) :: Step
    TYPE(Solver_t) :: Solver
    LOGICAL :: Continue

    Continue = Step % First
    IF( .NOT. Step % First .AND. Step % Transient ) THEN
      Step % Time = Step % Time + Step % dt
      Step % dt = Step % Timestep - Step % Time
      Continue = Step % Time < Step % Timestep - 1.0d-12
      IF( Continue ) THEN
        Solver % dt = Step % dt
        CALL InitializeTimestep( Solver )
      END IF
    END IF
    Step % First = .FALSE.

    IF( .NOT. Continue ) THEN
      Solver % dt = Step % Timestep
    ELSE IF( Step % Check ) THEN
      Step % PrevTemp = Solver % Variable % Values
    END IF
  END FUNCTION PhaseStepNext


!------------------------------------------------------------------------------
!> If some node has jumped over a phase change then return to the temperature at the
!> start of the step, and halve the timestep, or in steady state the relaxation factor.
!------------------------------------------------------------------------------
  FUNCTION PhaseStepRejected( Step, Solver ) RESULT( Rejected )
    TYPE(PhaseStep_t), INTENT(INOUT) :: Step
    TYPE(Solver_t) :: Solver
    LOGICAL :: Rejected

    Rejected = .FALSE.
    IF( .NOT. Step % Check ) RETURN

    ! All partitions must take the same steps
    Rejected = PhaseChangeJumped( Solver, Step % PrevTemp )
    IF( ParEnv % PEs > 1 ) Rejected = ParallelReduction( MERGE( 1, 0, Rejected ), 2 ) > 0
    IF( .NOT. Rejected ) RETURN

    Solver % Variable % Values = Step % PrevTemp

    IF( Step % Transient ) THEN
      Step % dt = Step % dt / 2
      Solver % dt = Step % dt
      WRITE( Message,* ) 'Latent heat release check: reducing timestep to: ',Step % dt
    ELSE
      Step % Relax = Step % Relax / 2
      CALL ListAddConstReal( Solver % Values,'Nonlinear System Relaxation Factor',Step % Relax )
      WRITE( Message,* ) 'Latent heat release check: reducing relaxation to: ',Step % Relax
    END IF
    CALL Info('PhaseStepRejected',Message,Level=4)
  END FUNCTION PhaseStepRejected


!------------------------------------------------------------------------------
!> Has any node jumped from one side of "Phase Change Intervals" to the other?
!------------------------------------------------------------------------------
  FUNCTION PhaseChangeJumped( Solver, PrevTemp ) RESULT( Jumped )
    TYPE(Solver_t) :: Solver
    REAL(KIND=dp), INTENT(IN) :: PrevTemp(:)
    LOGICAL :: Jumped

    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp), POINTER :: Intervals(:,:), Temp(:)
    INTEGER, POINTER :: Perm(:)
    LOGICAL :: CheckBody( CurrentModel % NumberOfBodies )
    LOGICAL :: Found
    INTEGER :: t, i, j, k

    Jumped = .FALSE.
    Temp => Solver % Variable % Values
    Perm => Solver % Variable % Perm

    ! The check is done if also the model is given in the equation
    DO i=1,CurrentModel % NumberOfBodies
      CheckBody(i) = EquationModel( i, Found ) /= PHASE_NONE
      IF( .NOT. CheckBody(i) ) CYCLE
      k = ListGetInteger( CurrentModel % Bodies(i) % Values,'Equation' )
      CheckBody(i) = ListGetLogical( CurrentModel % Equations(k) % Values, &
          'Check Latent Heat Release',Found )
    END DO

    DO t=1,Solver % Mesh % NumberOfBulkElements
      Element => Solver % Mesh % Elements(t)
      IF( .NOT. CheckBody( Element % BodyId ) ) CYCLE
      IF( ANY( Perm( Element % NodeIndexes ) <= 0 ) ) CYCLE

      k = GetMaterialId( Element )
      Intervals => ListGetConstRealArray( CurrentModel % Materials(k) % Values, &
          'Phase Change Intervals',UnfoundFatal=.TRUE. )

      DO i=1,Element % TYPE % NumberOfNodes
        k = Perm( Element % NodeIndexes(i) )
        DO j=1,SIZE( Intervals,2 )
          Jumped = ( Temp(k) < Intervals(1,j) .AND. PrevTemp(k) > Intervals(2,j) ) .OR. &
              ( Temp(k) > Intervals(2,j) .AND. PrevTemp(k) < Intervals(1,j) )
          IF( Jumped ) RETURN
        END DO
      END DO
    END DO
  END FUNCTION PhaseChangeJumped

!------------------------------------------------------------------------------
END MODULE PhaseChangeUtils
!------------------------------------------------------------------------------

!> \}

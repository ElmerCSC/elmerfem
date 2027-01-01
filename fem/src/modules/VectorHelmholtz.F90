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
! *  Authors: Juhani Kataja, Juha Ruokolainen, Mika Malinen and Peter Råback
! *  Email:   juhani.kataja@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 26 Sep 2014
! *  Heavily inspired from the MagnetoDynamics module.
! *****************************************************************************/

!------------------------------------------------------------------------------
!> Solve the time-harmonic Maxwell equations using the curl-curl equation at a
!> relatively high frequency using curl-conforming edge elements. Also a low-
!> frequency model is available. Alternative formulations which require using
!> additional unknowns can be activated as follows:
!> Giving Use Lagrange Multiplier = True switches to a mixed formulation where
!> a Lagrange multiplier is used to enforce Gauss's law. Other alternatives
!> employ the Helmholtz decomposition, so that the field approximated by using
!> edge elements is the vector potential. If Use Gauss Law = True is given,
!> the Gauss law is used to solve V, whereas in the case of Lorenz Condition =
!> True the vector potential and scalar potential are required to satisfy
!> the Lorenz condition. Finally, with Gauged A-V Formulation = True the Coulomb
!> gauge is enforced by using a Lagrange multiplier to ensure the unique
!> decomposition of the electric field. This necessitates introducing two scalar
!> fields.
!> \ingroup Solvers
!-------------------------------------------------------------------------------


!> \ingroup Solvers
!------------------------------------------------------------------------------
SUBROUTINE VectorHelmholtzSolver_Init0(Model,Solver,dt,Transient)
!------------------------------------------------------------------------------
  USE DefUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: SolverParams
  LOGICAL :: Found, PiolaVersion, SecondFamily, WithNDOFs
  LOGICAL :: UseGaussLaw, UseMultiplier, LorenzCondition, GaugedAV
  INTEGER :: k, NodalDofs
  CHARACTER(LEN=MAX_NAME_LEN) :: EdgeDef, ElementDef
!------------------------------------------------------------------------------
  SolverParams => GetSolverParams()

  IF (ListCheckPresent(SolverParams, 'Use Lagrange Gauge')) THEN
    CALL Warn('VectorHelmholtzSolver_Init0', &
        'Keyword "Use Lagrange Gauge" is deprecated, use "Use Lagrange Multiplier" instead')
    CALL ListRename(SolverParams, 'Use Lagrange Gauge', 'Use Lagrange Multiplier', Found)
  END IF

  UseGaussLaw = GetLogical(SolverParams, 'Use Gauss Law', Found)
  UseMultiplier = GetLogical(SolverParams, 'Use Lagrange Multiplier', Found)
  LorenzCondition = GetLogical(SolverParams, 'Lorenz Condition', Found)
  GaugedAV = GetLogical(SolverParams, 'Gauged A-V Formulation', Found)
  
  IF (GaugedAV .AND. (UseGaussLaw .OR. UseMultiplier .OR. LorenzCondition)) &
      CALL Fatal('VectorHelmholtzSolver_Init0', &
      '"Gauged A-V Formulation" cannot be combined with "Use Gauss Law", ' // &
      '"Use Lagrange Multiplier" or "Lorenz Condition"')

  ! Check whether the element definition will contain a nontrivial nodal part (n:1 or n:2):
  WithNDOFs = UseGaussLaw .OR. UseMultiplier .OR. LorenzCondition .OR. GaugedAV

  ! With "Use Lagrange Multiplier" alone Kikuchi's mixed formulation is used: the unknown
  ! is E and the nodal DOF is a Lagrange multiplier which imposes Gauss's law:
  UseMultiplier = UseMultiplier .AND. .NOT. (UseGaussLaw .OR. LorenzCondition)

  IF ( .NOT.ListCheckPresent(SolverParams, "Element") ) THEN
    ! We use one place where all the edge element keywords are defined and checked.
    CALL EdgeElementStyle(SolverParams, PiolaVersion, SecondFamily, BasisDegree = k, Check = .TRUE. )

    ! The number of nodal DOFs depends only on the formulation, the DOFs related to the edge
    ! element basis can be added by catenation
    IF (GaugedAV) THEN
      NodalDofs = 2
    ELSE IF (WithNDOFs) THEN
      NodalDofs = 1
    ELSE
      NodalDofs = 0
    END IF

    SELECT CASE(k)
    CASE(3)
      IF (SecondFamily) THEN
        CALL Fatal('VectorHelmholtzSolver_Init0', 'No ready support for the cubic element of the second kind' )
      ELSE
        EdgeDef = "e:3 -tri b:6 -tetra b:3 -tri_face b:6"
        CALL Fatal('VectorHelmholtzSolver_Init0', 'The use of cubic elements is not yet possible' )
      END IF
    CASE(2)
      IF (SecondFamily) THEN
        EdgeDef = "e:3 -tri b:3 -tri_face b:3"
      ELSE
        EdgeDef = "e:2 -tri b:2 -quad b:4 -brick b:6 -pyramid b:3 -prism b:2 -quad_face b:4 -tri_face b:2"
      END IF
    CASE DEFAULT
      IF (SecondFamily) THEN
        EdgeDef = "e:2"
      ELSE IF( PiolaVersion ) THEN
        EdgeDef = "e:1 -quad b:2 -brick b:3 -quad_face b:2"
      ELSE
        EdgeDef = "e:1"
      END IF
    END SELECT

    WRITE(ElementDef, '(A,I0,A)') 'n:', NodalDofs, ' '//TRIM(EdgeDef)
    CALL Info('VectorHelmholtzSolver_Init0', 'Using Element = "'//TRIM(ElementDef)//'"', Level=6)
    CALL ListAddString(SolverParams, "Element", TRIM(ElementDef))
  END IF

  CALL ListAddNewLogical(SolverParams, 'Bubbles in Global System', .TRUE.)

  !CALL ListAddNewLogical( SolverParams,'Hcurl Basis',.TRUE.)
  ! The applicability of eigen analysis is checked in the assembly where the nodal DOFs are known.
  IF (WithNDOFs .AND. .NOT. UseMultiplier) THEN
    CALL ListAddNewLogical(SolverParams,'Variable Output',.TRUE.)
    CALL ListAddNewString(SolverParams,'Variable','AV[AV re:1 AV im:1]')
  ELSE
    CALL ListAddNewLogical( SolverParams,'Variable Output',.FALSE.)
    CALL ListAddNewString( SolverParams,'Variable','E[E re:1 E im:1]')
  END IF
  CALL ListAddNewLogical( SolverParams, "Linear System Complex", .TRUE.)


  ! These use one flag to call library features to compute automatically
  ! S-parameters.
  IF( ListGetLogical( SolverParams,'Calculate S Matrix',Found ) ) THEN
    CALL Info('VectorHelmholtz_init','Using Constraint Modes functionality for S Matrix')
    CALL ListAddNewLogical( SolverParams,'Constraint Modes Analysis',.TRUE.)
  END IF

  IF( ListGetLogical( SolverParams,'Constraint Modes Analysis', Found ) ) THEN
    CALL ListAddNewLogical( SolverParams,'Constraint Modes Constant Matrix',.TRUE.)
    CALL ListAddNewLogical( SolverParams,'Constraint Modes Lumped',.TRUE.)
    CALL ListAddNewLogical( SolverParams,'Constraint Modes Fluxes',.TRUE.)
    !CALL ListAddNewLogical( SolverParams,'Constraint Modes Matrix Results',.TRUE.)
    CALL ListAddNewLogical( SolverParams,'Constraint Modes EM Wave',.TRUE.)
    IF( ListCheckPresent( SolverParams,'S Matrix Filename') ) THEN
      CALL ListRename( SolverParams,'S Matrix Filename',&
          'Constraint Modes Matrix Filename', Found )
    ELSE
      CALL ListAddNewString( SolverParams,'Constraint Modes Matrix Filename',&
          'SMatrix.dat',.FALSE.)
    END IF
    IF( ListCheckPresent( SolverParams,'S Matrix Symmetric' ) ) THEN
      CALL ListRename( SolverParams,'S Matrix Symmetric','Constraint Modes Fluxes Symmetric')
    END IF

    CALL ListRenameAllBC( Model,'S Matrix Port','Constraint Mode')
    !CALL ListAddLogical( Params,'Optimize Bandwidth',.FALSE.)
    !CALL Info('VectorHelmoltz_init','Suppressing bandwidth optimization in S-Matrix computation!')
  END IF

  IF( ListGetString( SolverParams,'Linear System Preconditioning', Found ) == "auxiliary space solver" ) THEN
    ! Create the residual and update fields unless the user has named ones of
    ! their own. The primary variable is complex-valued, i.e. it has two dofs,
    ! and the auxiliary space preconditioner requires these to match it.
    IF( .NOT. ListCheckPresent( SolverParams,'Preconditioning Residual') ) THEN
      CALL ListAddString( SolverParams, NextFreeKeyword('Exported Variable', SolverParams), &
          "-dofs 2 ams res")
      CALL ListAddString( SolverParams,'Preconditioning Residual',"ams res")
    END IF
    IF( .NOT. ListCheckPresent( SolverParams,'Preconditioning Update') ) THEN
      CALL ListAddString( SolverParams, NextFreeKeyword('Exported Variable', SolverParams), &
          "-dofs 2 ams update")
      CALL ListAddString( SolverParams,'Preconditioning Update',"ams update")
    END IF
  END IF

!------------------------------------------------------------------------------
END SUBROUTINE VectorHelmholtzSolver_Init0
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
SUBROUTINE VectorHelmholtzSolver_Init(Model,Solver,dt,Transient)
!------------------------------------------------------------------------------
  USE DefUtils
  USE VectorHelmholtzUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: SolverParams
  LOGICAL :: Found, FindEigen
  INTEGER :: i, j, soln
  CHARACTER(LEN=MAX_NAME_LEN) :: sname
!------------------------------------------------------------------------------
  SolverParams => GetSolverParams()

  ! A parallel run needs an early allocation of precvalues. Create a flag to
  ! inform the function CreateMatrix.
  IF (ListCheckPrefix(SolverParams, 'Linear System Preconditioning Damp Coefficient')) THEN
    CALL ListAddNewLogical(SolverParams, 'Allocate Preconditioning Matrix', .TRUE.)
  END IF

  ! The coupling of port DOFs due to the modal projection is not symmetric:
  IF (ListGetLogical(SolverParams, 'Port Mode Projection', Found)) THEN
    IF (ListGetLogical(SolverParams, 'Linear System Symmetric', Found)) THEN
      CALL Info('VectorHelmholtzSolver_Init', 'Port Mode Projection: setting Linear System Symmetric = False')
    END IF
    CALL ListAddLogical(SolverParams, 'Linear System Symmetric', .FALSE.)
  END IF

  !
  ! The following is for creating sources from pre-computed eigenfunctions:
  !
  FindEigen = .FALSE.
  DO i=1,Model % NumberOfBCs
    IF( ListGetString( Model % BCs(i) % Values,'Port Type', Found ) == 'eigenmode' ) THEN
      FindEigen = .TRUE.
      EXIT
    END IF
  END DO

  IF ( FindEigen ) THEN
    soln = 0
    DO i=1,Model % NumberOfSolvers
      sname = GetString(Model % Solvers(i) % Values, 'Procedure', Found)
      j = INDEX(sname, 'EMPortSolver')
      IF (j > 0) THEN
        soln = i
        EXIT
      END IF
    END DO

    IF( soln == 0 ) THEN
      CALL Fatal('VectorHelmholtzSolver_Init','Eigenfunction BC given without solving a port model')
    ELSE
      CALL Info('VectorHelmholtzSolver_Init','The eigensolver index is: '//I2S(soln), Level=12)
      CALL ListAddInteger(SolverParams, 'Eigensolver Index', soln)
    END IF
  END IF

  CALL DefinePortParameters(Model, Solver % Mesh)


!------------------------------------------------------------------------------
END SUBROUTINE VectorHelmholtzSolver_Init
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Solve the electric field E from the curl-curl equation
!> curl (1/mu) curl E - i \omega \sigma E - \omega^2 epsilon E = i omega J
!> using edge elements (vector-valued basis of first or second degree).
!> For the equations in the case of the A-V representation, see the manual.
!> \ingroup Solvers
!------------------------------------------------------------------------------
SUBROUTINE VectorHelmholtzSolver( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  USE VectorHelmholtzUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t), TARGET :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
! Local variables
!------------------------------------------------------------------------------
  LOGICAL :: Found, PrecMatrix, HasPrecDampCoeff, MassProportional, CurlCurlPrec
  REAL(KIND=dp) :: Omega, mu0inv, eps0, rob0
  INTEGER :: i, NoIterationsMax, EdgeBasisDegree
  TYPE(Mesh_t), POINTER :: Mesh
  COMPLEX(KIND=dp) :: PrecDampCoeff
  LOGICAL :: PiolaVersion, LowFrequencyModel, LorenzCondition
  LOGICAL :: UseGaussLaw, ChargeConservation
  LOGICAL :: EigenProblem, ZeroShift, ModeProjection
  TYPE(ValueList_t), POINTER :: SolverParams
  TYPE(Solver_t), POINTER :: pSolver

  LOGICAL :: AmsAny
  TYPE(Matrix_t), POINTER :: AmsMat, AmsScalMat
  TYPE(Solver_t), POINTER :: AmsSolver, AmsScalSolver
  LOGICAL :: AmsCurlCurlForm, AmsMonolithic

  CHARACTER(*), PARAMETER :: Caller = 'VectorHelmholtzSolver'
!------------------------------------------------------------------------------

  CALL Info(Caller,'',Level=6 )
  CALL Info(Caller,'-------------------------------------------------',Level=6 )
  CALL Info(Caller,'Solving harmonic electromagnetic wave equation!',Level=5 )

  SolverParams => GetSolverParams()
  CALL EdgeElementStyle(Solver % Values, PiolaVersion, BasisDegree = EdgeBasisDegree )

  IF(CoordinateSystemDimension() == 2 .AND. .NOT. PiolaVersion ) THEN
    CALL Fatal(Caller, 'A 2D model needs "Use Piola Transform = True"')
  END IF

  ! Allocate some permanent storage, this is done first time only:
  !---------------------------------------------------------------
  Mesh => GetMesh()
  pSolver => Solver

  IF( Solver % Variable % dofs /= 2) THEN
    CALL Fatal (Caller, &
        'Variable is not of size two ('//I2S(Solver % Variable % dofs)//'), &
        Use: Variable = E[E re:1 E im:1]')
  ENDIF

  ! If we use our own AMS preconditioner where actually the scalar and vector preconditioning equations
  ! are solved for, lets get information needed for the assembly i.e. pointers to the solvers and matrices.
  CALL GetAuxSolverInfo()

  PrecDampCoeff = GetCReal(SolverParams, 'Linear System Preconditioning Damp Coefficient', HasPrecDampCoeff )
  PrecDampCoeff = CMPLX(REAL(PrecDampCoeff), &
      GetCReal(SolverParams, 'Linear System Preconditioning Damp Coefficient im', Found ), kind=dp)
  HasPrecDampCoeff = HasPrecDampCoeff .OR. Found
  IF (HasPrecDampCoeff) THEN
    MassProportional = GetLogical(SolverParams, 'Mass-proportional Damping', Found)
  ELSE
    MassProportional = .FALSE.
  END IF

  CurlCurlPrec = GetLogical(SolverParams, 'Curl-Curl Preconditioning', Found)
  PrecMatrix = HasPrecDampCoeff .OR. CurlCurlPrec

  IF(PrecMatrix) THEN
    IF(ASSOCIATED(AmsMat)) THEN
      CALL Info(Caller,'Incorporating damping coefficient to AMS matrix directly',Level=7)
      PrecMatrix = .FALSE.
    ELSE IF(ListGetString(SolverParams,'Linear System Solver',Found ) == 'direct') THEN
      CALL Warn(Caller,'Generating preconditioning matrix does not make sense for direct methods, canceling!')
      PrecMatrix = .FALSE.
    ELSE
      CALL Info(Caller,'Generating special preconditioning matrix',Level=12)
    END IF
  END IF

  Found = .FALSE.
  IF( ASSOCIATED( Model % Constants ) ) THEN
    mu0inv = GetConstReal( Model % Constants, 'Permeability of Vacuum', Found )
    IF(mu0inv/=0) mu0inv=1/mu0inv
  END IF
  IF(.NOT. Found ) mu0inv = 1.0_dp / ( PI * 4.0d-7 )

  Found = .FALSE.
  IF( ASSOCIATED( Model % Constants ) ) THEN
    eps0 = GetConstReal ( Model % Constants, 'Permittivity of Vacuum', Found )
  END IF
  IF(.NOT. Found ) eps0 = 8.854187817d-12

  EigenProblem = GetLogical(SolverParams, 'Eigen Analysis', Found)
  IF (.NOT. EigenProblem) THEN
    Omega = GetAngularFrequency(Found=Found)
    IF(.NOT. Found ) THEN
      CALL Fatal(Caller,'Harmonic wave equation requires angular frequency!')
    END IF
    rob0 = Omega * SQRT( eps0 / mu0inv )
    ZeroShift = .FALSE.
  ELSE
    rob0 = 0.0_dp
    ! The formulation with two nodal DOFs requires a nonzero shift, cf. LocalMatrix
    ZeroShift = ABS(ListGetConstReal(SolverParams, 'Eigen System Shift', Found)) < TINY(1.0_dp) .AND. &
        ABS(ListGetConstReal(SolverParams, 'Eigen System Shift Im', Found)) < TINY(1.0_dp)
  END IF

  LowFrequencyModel = GetLogical(SolverParams, 'Low Frequency Model', Found)
  LorenzCondition = GetLogical(SolverParams, 'Lorenz Condition', Found)
  UseGaussLaw = GetLogical(SolverParams, 'Use Gauss Law', Found)
  ChargeConservation = GetLogical(SolverParams, 'Apply Conservation of Charge', Found)
  ModeProjection = GetLogical(SolverParams, 'Port Mode Projection', Found)

  ! Resolve internal nonlinearities, if requested:
  ! ----------------------------------------------
  NoIterationsMax = GetInteger( SolverParams, &
      'Nonlinear System Max Iterations',Found)
  IF(.NOT. Found) NoIterationsMax = 1

  CALL DefaultStart()

  DO i=1,NoIterationsMax
    IF( DoSolve() ) EXIT
  END DO

  CALL DefaultFinish()

  ! This is now just for testing.
  i = ListGetInteger( SolverParams, 'Circulation BC', Found )
  IF( Found ) THEN
    BLOCK
      REAL(KIND=dp) :: Circ(2)
      CALL  BoundaryCirculation( Circ, i, pSolver, pSolver % Variable )
      PRINT *,'Circulation around BC:',Circ
    END BLOCK
  END IF

  CALL Info(Caller,'All done',Level=12)

CONTAINS

  SUBROUTINE GetAuxSolverInfo()

    INTEGER, POINTER :: SolverIndexes(:)
    INTEGER :: i,j

    AmsAny = .FALSE.
    NULLIFY(AmsMat); NULLIFY(AmsScalMat)
    NULLIFY(AmsSolver); NULLIFY(AmsScalSolver)

    SolverIndexes => ListGetIntegerArray( SolverParams,'prec solvers',Found )
    IF(Found) THEN
      DO i=1,SIZE(SolverIndexes)
        j = SolverIndexes(i)
        IF(ListGetLogical(Model % Solvers(j) % Values,'AMS Vector Solver', Found ) ) THEN
          AmsSolver => Model % Solvers(j)
          AmsMat => AmsSolver % Matrix
          ! For monolithic AMS matrix we may use curl-curl form.
          AmsCurlCurlForm = .FALSE.
          AmsMonolithic = ListGetLogical( AmsSolver % Values,'Monolithic Solver',Found)
          IF( AmsMonolithic ) THEN
            AmsCurlCurlForm = ListGetLogical( AmsSolver % Values,'curl-curl Form',Found )
          END IF
          IF(AmsCurlCurlForm) THEN
            CALL Info(Caller,'Using curl-curl form for AMS preconditioner',Level=7)
          END IF
          AmsAny = .TRUE.
        END IF
        IF(ListGetLogical(Model % Solvers(j) % Values,'AMS Scalar Solver', Found ) ) THEN
          AmsScalSolver => Model % Solvers(j)
          AmsScalMat => AmsScalSolver % Matrix
          AmsAny = .TRUE.
        END IF
      END DO
    END IF

    IF(ASSOCIATED(AmsMat)) THEN
      CALL Info(Caller,'Assembling nodal AMS vector matrix on the side!',Level=7)
    END IF
    IF(ASSOCIATED(AmsScalMat)) THEN
      CALL Info(Caller,'Assembling nodal AMS scalar matrix on the side!',Level=7)
    END IF

  END SUBROUTINE GetAuxSolverInfo


!---------------------------------------------------------------------------------------------
  FUNCTION DoSolve() RESULT(Converged)
!---------------------------------------------------------------------------------------------
    LOGICAL :: Converged
!---------------------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    TYPE(ValueList_t), POINTER :: BC
    REAL(KIND=dp), POINTER CONTIG:: SavedValues(:) => NULL()
    REAL(KIND=dp) :: Norm
    INTEGER :: Active,k,n,nd,nb,t
    LOGICAL :: InitHandles
!---------------------------------------------------------------------------------------------
    ! System assembly:
    !-----------------
    CALL Info(Caller,'Starting bulk assembly',Level=12)

    IF (ModeProjection .AND. .NOT. EigenProblem) CALL PortModeProjection(.FALSE.)

    CALL DefaultInitialize()
    IF(ASSOCIATED(AmsMat)) AmsMat % Values = 0.0_dp
    IF(ASSOCIATED(AmsScalMat)) AmsScalMat % Values = 0.0_dp

    Active = GetNOFActive()
    InitHandles = .TRUE.

    DO t=1,active
      Element => GetActiveElement(t)
      n  = GetElementNOFNodes()
      nd = GetElementNOFDOFs()
      nb = GetElementNOFBDOFs()

      ! Glue local element matrix and rhs vector:
      !----------------------------------------
      CALL LocalMatrix( Element, n, nd+nb, nb, InitHandles )
    END DO
    CALL DefaultFinishBulkAssembly()


    ! Robin type of BC in terms of E:
    !--------------------------------
    CALL Info(Caller,'Starting boundary assembly',Level=12)

    IF (EigenProblem) THEN
      ! Currently the eigenvalue problem is implemented for a combination of Dirichlet
      ! and homogeneous Neumann BCs
      Active = 0
    ELSE
      Active = GetNOFBoundaryElements()
      InitHandles = .TRUE.
    END IF

    DO t=1,Active
       Element => GetBoundaryElement(t)
       BC => GetBC()
       IF (.NOT. ASSOCIATED(BC) ) CYCLE

       SELECT CASE(GetElementFamily())
       CASE(1)
         CYCLE
       CASE(2)
         k = GetBoundaryEdgeIndex(Element,1); Element => Mesh % Edges(k)
       CASE(3,4)
         k = GetBoundaryFaceIndex(Element)  ; Element => Mesh % Faces(k)
       END SELECT
       IF (.NOT. ActiveBoundaryElement(Element)) CYCLE

       BLOCK
         TYPE(Element_t), POINTER :: tmp_Element
         tmp_Element => SetCurrentElement(Element)
       END BLOCK

       nd = GetElementNOFDOFs(Element)
       n  = GetElementNOFNodes(Element)

       CALL LocalMatrixBC(BC,Element,n,nd,InitHandles )
     END DO

    IF (ModeProjection .AND. .NOT. EigenProblem) CALL PortModeProjection(.TRUE.)

    CALL Info(Caller,'Local assembly done',Level=12)

    CALL DefaultFinishBoundaryAssembly()
    CALL DefaultFinishAssembly()

    ! Dirichlet BCs in terms of electric field E (or the potentials)
    ! --------------------------------------------------------------
    CALL DefaultDirichletBCs()

    ! Call DefaultDirichletBCs another time to apply BCs to PrecValues:
    IF (ASSOCIATED(Solver % Matrix % PrecValues)) THEN
      SavedValues => Solver % Matrix % Values
      Solver % Matrix % Values => Solver % Matrix % PrecValues
      CALL DefaultDirichletBCs()
      Solver % Matrix % Values => SavedValues
    END IF

    IF (.NOT. EigenProblem) CALL SingleDipoleLoad()

    ! Linear system solution:
    ! -----------------------

    Norm = DefaultSolve()
    Converged = ( Solver % Variable % NonlinConverged == 1 )
!------------------------------------------------------------------------------
  END FUNCTION DoSolve
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> This subroutine sets a single dipole load.
!> It is mainly intended for testing purposes only.
!------------------------------------------------------------------------------

  SUBROUTINE SingleDipoleLoad()

    TYPE(ValueList_t), POINTER :: DList
    REAL(KIND=dp), POINTER :: WrkArray(:,:)
    REAL(KIND=dp) :: Source(3),Coord(3),Coord0(3),EdgeVec(3),MinCoord(3)
    REAL(KIND=dp) :: MinDist,Dist, DotProd,MaxDotProd,EdgeLen,MaxEdgeLen,ParMinDist
    INTEGER :: MinInd,MaxEdgeInd,i,j,t
    TYPE(Nodes_t) :: Nodes
    TYPE(Element_t), POINTER :: Element
    LOGICAL :: Found

    SAVE Nodes


    DList => Solver % Values

    WrkArray => ListGetConstRealArray(DList,'Dipole Coordinates',Found)
    IF(.NOT. Found ) RETURN

    CALL Info('DipoleSource','>Dipole Coordinates< given, setting up single edge source!')
    IF( SIZE( WrkArray, 1 ) /= 3 .OR. SIZE( WrkArray, 2 ) /= 1 ) THEN
      CALL Fatal('DipoleSource','>Dipole Coordinates< of wrong size!')
    END IF
    Coord0(1:3) = WrkArray(1:3,1)

    WrkArray => ListGetConstRealArray(DList,'Dipole Current',Found)
    IF(.NOT. Found) CALL Fatal('DipoleSource','>Dipole Current< not given!')
    IF( SIZE( WrkArray, 1 ) /= 3 .OR. SIZE( WrkArray, 2 ) /= 1 ) THEN
      CALL Fatal('DipoleSource','>Dipole Current< of wrong size!')
    END IF
    Source(1:3) = WrkArray(1:3,1)

    MinDist = HUGE( MinDist )
    DO t=1,Mesh % NumberOfNodes
      Coord(1) = Mesh % Nodes % x(t)
      Coord(2) = Mesh % Nodes % y(t)
      Coord(3) = Mesh % Nodes % z(t)
      Dist = SQRT( SUM( (Coord-Coord0)**2)  )
      IF( Dist < MinDist ) THEN
        MinDist = Dist
        MinInd = t
        MinCoord = Coord
      END IF
    END DO

    PRINT *,'Minimum distance at node:',MinInd,MinDist
    PRINT *,'Dipole moment point:',Coord0
    PRINT *,'Nearest mesh point:',MinCoord

    IF( ParEnv % PEs > 1 ) THEN
      ParMinDist = ParallelReduction( MinDist, 1)
      IF( ParMinDist < MinDist ) RETURN
      PRINT *,'Minimum distance node found in partition:',ParEnv % MyPe
    END IF


    MaxDotProd = 0.0_dp

    DO t=1,Mesh % NumberOfEdges
      Element => Mesh % Edges(t)

      IF( ALL( Element % NodeIndexes /= MinInd ) ) CYCLE

      CALL GetElementNodes( Nodes, Element )

      EdgeVec(1) = Nodes % x(1) - Nodes % x(2)
      EdgeVec(2) = Nodes % y(1) - Nodes % y(2)
      EdgeVec(3) = Nodes % z(1) - Nodes % z(2)

      EdgeLen = SQRT( SUM( EdgeVec**2 ) )


      DotProd = SUM(EdgeVec*Source) / EdgeLen

      !PRINT *,'candidate:',t,EdgeLen,DotProd

      IF( ABS( DotProd ) > ABS( MaxDotProd ) ) THEN
        !PRINT *,'found better'
        MaxDotProd = DotProd
        MaxEdgeLen = EdgeLen
        MaxEdgeInd = t
      END IF
    END DO

    PRINT *,'Edge with best orientation:',MaxEdgeInd,maxDotProd,MaxEdgeLen

    i = Mesh % NumberOfNodes + MaxEdgeInd
    j = Solver % Variable % Perm(i)

    PRINT *,'set source at rhs:',i,j,MaxDotProd
    IF( j > 0 ) THEN
      ! Component in real valued system is: im*omega*Source
      ! i.e. real dipole source results to imaginary source
      Solver % Matrix % Rhs( 2*j ) = Omega * MaxDotProd / MaxEdgeLen
    END IF

  END SUBROUTINE SingleDipoleLoad



!-----------------------------------------------------------------------------
  SUBROUTINE LocalMatrix( Element, n, nd, nb, InitHandles )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n, nd, nb
    LOGICAL :: InitHandles
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp) :: eps, muinv, Cond, L(3), EpsC, cw
    REAL(KIND=dp) :: DetJ, weight
    COMPLEX(KIND=dp), ALLOCATABLE :: STIFF(:,:), FORCE(:), MASS(:,:), Gauge(:,:), PREC(:,:)
    COMPLEX(KIND=dp), ALLOCATABLE :: AmsSTIFF(:,:), AmsSTIFF2(:,:), AmsFORCE(:)
    COMPLEX(KIND=dp), ALLOCATABLE, SAVE :: CurlMat(:,:)
    REAL(KIND=dp), ALLOCATABLE :: Basis(:),dBasisdx(:,:),WBasis(:,:),RotWBasis(:,:)
    LOGICAL :: Stat, WithNDOFs, ConductorBody
    LOGICAL :: AllocationsDone = .FALSE.
    INTEGER :: t, i, j, m, np, p, q, ndofs
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(ValueHandle_t), SAVE :: CondCoeff_h, EpsCoeff_h, CurrDens_h, MuCoeff_h

    SAVE AllocationsDone, WBasis, RotWBasis, Basis, dBasisdx, &
        MASS, STIFF, Gauge, PREC, FORCE, AmsSTIFF, AmsSTIFF2, AmsFORCE

    IF(.NOT. AllocationsDone ) THEN
      m = Mesh % MaxElementDOFs
      ALLOCATE( WBasis(m,3), RotWBasis(m,3), Basis(m), dBasisdx(m,3), &
          MASS(m,m), STIFF(m,m), Gauge(m,m), PREC(m,m), CurlMat(m,m), FORCE(m) )
     IF(AmsAny) THEN
       ALLOCATE(AmsSTIFF(3*m,3*m), AmsFORCE(3*m), AmsStiff2(m,m))
       AmsFORCE = 0.0_dp
     END IF
     AllocationsDone = .TRUE.
    END IF

    ! This InitHandles flag might be false on threaded 1st call
    IF( InitHandles ) THEN
      CALL Info(Caller,'Initializing handles in LocalMatrix',Level=25)
      CALL ListInitElementKeyword( CondCoeff_h,'Material','Electric Conductivity',InitIm=.TRUE.)
      CALL ListInitElementKeyword( EpsCoeff_h,'Material','Relative Permittivity',InitIm=.TRUE.)
      CALL ListInitElementKeyword( MuCoeff_h,'Material','Relative Reluctivity',InitIm=.TRUE.)
      CALL ListInitElementKeyword( CurrDens_h,'Body Force','Current Density', InitIm=.TRUE.,InitVec3D=.TRUE.)
      InitHandles = .FALSE.
    END IF

    CALL GetElementNodes( Nodes, Element )

    STIFF(1:nd,1:nd) = 0.0_dp
    MASS(1:nd,1:nd)  = 0.0_dp
    CurlMat = 0.0_dp
    FORCE(1:nd) = 0.0_dp
    IF(AmsAny) THEN
      AmsSTIFF = 0.0_dp
      AmsSTIFF2 = 0.0_dp
    END IF

    ndofs = MAXVAL(Solver % Def_Dofs(GetElementFamily(Element),:,1))
    np = n * ndofs

    WithNDOFs = ( ndofs > 0 )
    IF (WithNDOFs) THEN
      ! Eigen analysis is possible with the Coulomb gauge (n:2) and Kikuchi's mixed
      ! formulation (n:1, without Gauss's law and the Lorenz condition):
      IF (EigenProblem) THEN
        IF (ndofs == 1 .AND. (UseGaussLaw .OR. LorenzCondition)) CALL Fatal(Caller, &
            'Eigenvalue problem with one nodal DOF needs "Use Lagrange Multiplier" alone')
        IF (ndofs == 2 .AND. ZeroShift) CALL Fatal(Caller, &
            'Eigenvalue problem with two nodal DOFs needs a nonzero "Eigen System Shift"')
      END IF
      Gauge(1:nd,1:nd)  = 0.0_dp
    END IF

    IF (PrecMatrix) PREC = 0.0_dp

    ! Numerical integration:
    !----------------------
    IP = GaussPoints(Element, PReferenceElement=PiolaVersion, &
        EdgeBasisDegree = EdgeBasisDegree)

    DO t=1,IP % n

      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
          IP % W(t), detJ, Basis, dBasisdx, EdgeBasis = Wbasis, &
          RotBasis = RotWBasis, USolver = pSolver )
      weight = detJ * IP % s(t)

      ! Compute element stiffness matrix and force vector:
      ! --------------------------------------------------
      muinv = ListGetElementComplex( MuCoeff_h, Basis, Element, Found, GaussPoint = t )
      IF( Found ) THEN
        muinv = muinv * mu0inv
      ELSE
        muinv = mu0inv
      END IF

      ! This is present always
      DO p = 1,nd-np
        i = p+np
        DO q = 1,nd-np
          j = q+np
          ! the mu^-1 curl E . curl v
          CurlMat(i,j) = CurlMat(i,j) + muinv * &
              SUM(RotWBasis(p,:) * RotWBasis(q,:)) * weight
        END DO
      END DO

      ! Conductivity may also be accounted for
      Cond = ListGetElementComplex( CondCoeff_h, Basis, Element, Found, GaussPoint = t )
      ConductorBody = Found .AND. ABS(Cond) > AEPS
      IF( ConductorBody ) THEN
        IF (EigenProblem) CALL Fatal(Caller, 'Eigenvalue problem does not support electric conductivity')
        DO p = 1,nd-np
          i = p+np
          DO q = 1,nd-np
            j = q+np
            ! the term i\omega\sigma E.v
            STIFF(i,j) = STIFF(i,j) - im * Omega * Cond * &
                SUM(WBasis(q,:) * WBasis(p,:)) * weight
          END DO

          IF (WithNdofs) THEN
            DO q = 1,n
              j = (q-1)*ndofs + 1
              STIFF(i,j) = STIFF(i,j) + im * Omega * Cond * &
                  SUM(dBasisdx(q,:) * WBasis(p,:)) * weight
            END DO
          END IF
        END DO
      END IF

      ! If not low frequency model, assemble the term that makes this the wave equation
      IF(.NOT. LowFrequencyModel ) THEN
        Eps = ListGetElementComplex( EpsCoeff_h, Basis, Element, Found, GaussPoint = t )
        IF( Found ) THEN
          Eps = Eps0 * Eps
        ELSE
          Eps = Eps0
        END IF

        DO p = 1,nd-np
          i = p+np
          DO q = 1,nd-np
            j = q+np
            ! the term \omega^2 \epsilon E.v
            MASS(i,j) = MASS(i,j) + Eps * &
                SUM(WBasis(q,:) * WBasis(p,:)) * weight
          END DO
        END DO
      END IF

      ! Potential current source
      L = ListGetElementComplex3D( CurrDens_h, Basis, Element, Found, GaussPoint = t )
      IF( Found .AND. .NOT. EigenProblem) THEN
        DO p = 1,nd-np
          i = p+np
          FORCE(i) = FORCE(i) + im * Omega * (SUM(L*WBasis(p,:))) * weight
        END DO
      END IF

      ! Additional terms related to using the Gauss law or a gauge condition
      IF (WithNDOFs) THEN
        IF (ndofs == 2) THEN
          !
          ! Using more than one nodal field is experimental and may break some
          ! generic functionality. In principle, the idea is to use the A-V representation
          ! together with a gauge constraint.
          !
          IF (ConductorBody .AND. ChargeConservation) THEN
            ! Use an implied equation about the conservation of charge
            DO p = 1,n
              i = (p-1)*ndofs + 1
              DO q = 1,nd-np
                j = q+np
                Gauge(i,j) = Gauge(i,j) - im * Omega * Cond * SUM(WBasis(q,:) * dBasisdx(p,:)) * weight
                Gauge(j,i) = Gauge(j,i) + Omega**2 * Eps * SUM(WBasis(q,:) * dBasisdx(p,:)) * weight
              END DO

              DO q = 1,n
                j = (q-1)*ndofs + 1
                Gauge(i,j) = Gauge(i,j) + im * Omega * Cond * SUM(dBasisdx(p,:) * dBasisdx(q,:)) * weight
              END DO
            END DO
          ELSE
            DO p = 1,n
              ! If two nodal DOFs per node, the first DOF is the scalar potential V related to
              ! the A-V representation. We add -w^2 div D = -w^2 rho in a weak form when
              ! E = A - grad V. In the case of eigen analysis these terms are proportional
              ! to the eigenvalue w^2 and hence belong to the mass matrix.
              i = (p-1)*ndofs + 1
              DO q = 1,nd-np
                j = q+np
                cw = Eps * SUM(WBasis(q,:) * dBasisdx(p,:)) * weight
                IF (EigenProblem) THEN
                  MASS(i,j) = MASS(i,j) - cw
                  MASS(j,i) = MASS(j,i) - cw
                ELSE
                  Gauge(i,j) = Gauge(i,j) + Omega**2 * cw
                  Gauge(j,i) = Gauge(j,i) + Omega**2 * cw
                END IF
              END DO

              DO q = 1,n
                j = (q-1)*ndofs + 1
                cw = Eps * SUM(dBasisdx(q,:) * dBasisdx(p,:)) * weight
                IF (EigenProblem) THEN
                  MASS(i,j) = MASS(i,j) + cw
                ELSE
                  Gauge(i,j) = Gauge(i,j) - Omega**2 * cw
                END IF
              END DO
            END DO
          END IF

          DO p = 1,n
            ! The second DOF is related to the gauge condition div A =  0 (TO DO: Add
            ! Lorenz condition as an alternative)
            i = p*ndofs
            DO q = 1,nd-np
              j = q+np
              Gauge(i,j) = Gauge(i,j) - SUM(WBasis(q,:) * dBasisdx(p,:)) * weight
              Gauge(j,i) = Gauge(j,i) - SUM(WBasis(q,:) * dBasisdx(p,:)) * weight
            END DO
          END DO
        ELSE
          IF (UseGaussLaw) THEN
            IF (ConductorBody .AND. ChargeConservation) THEN
              ! Use an implied equation about the conservation of charge
              DO i = 1,np
                DO q = 1,nd-np
                  j = q+np
                  Gauge(i,j) = Gauge(i,j) - im * Omega * Cond * SUM(WBasis(q,:) * dBasisdx(i,:)) * weight
                  Gauge(j,i) = Gauge(j,i) + Omega**2 * Eps * SUM(WBasis(q,:) * dBasisdx(i,:)) * weight
                END DO
                DO j = 1,np
                  Gauge(i,j) = Gauge(i,j) + im * Omega * Cond * SUM(dBasisdx(i,:) * dBasisdx(j,:)) * weight
                END DO
              END DO
            ELSE
              ! Add -w^2 div D = -w^2 rho in a weak form when E = A - grad V:
              DO i = 1,np
                DO q = 1,nd-np
                  j = q+np
                  Gauge(i,j) = Gauge(i,j) + Omega**2 * Eps * SUM(WBasis(q,:) * dBasisdx(i,:)) * weight
                  Gauge(j,i) = Gauge(j,i) + Omega**2 * Eps * SUM(WBasis(q,:) * dBasisdx(i,:)) * weight
                END DO
                DO j = 1,np
                  Gauge(i,j) = Gauge(i,j) - Omega**2 * Eps * SUM(dBasisdx(i,:) * dBasisdx(j,:)) * weight
                END DO
              END DO
            END IF
          ELSE IF (LorenzCondition) THEN
            ! Here Gauss's law is not employed, only the Lorenz gauge is introduced
            DO i = 1,np
              DO q = 1,nd-np
                j = q+np
                Gauge(i,j) = Gauge(i,j) - SUM(WBasis(q,:) * dBasisdx(i,:)) * weight
                Gauge(j,i) = Gauge(j,i) + Omega**2 * Eps * SUM(WBasis(q,:) * dBasisdx(i,:)) * weight
              END DO
              DO j = 1,np
                Gauge(i,j) = Gauge(i,j) + Omega**2 * Eps / muinv * Basis(i) * Basis(j) * weight
              END DO
            END DO
          ELSE
            ! Kikuchi's mixed formulation: the unknown is E and the nodal DOF is a Lagrange
            ! multiplier p which imposes Gauss's law div(eps E) = 0 in the weak form
            ! (eps E, grad q) = 0. The symmetric augmentation term is (eps grad p, v).
            ! For eigenpairs with finite eigenvalues p = 0 and spurious modes with
            ! eigenvalue zero are absent. In the harmonic case the constraint is scaled
            ! similarly to the mass term, with the conductivity included.
            IF (EigenProblem) THEN
              EpsC = Eps
            ELSE
              EpsC = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
              IF (.NOT. LowFrequencyModel) EpsC = Omega**2 * Eps
              IF (ConductorBody) EpsC = EpsC + im * Omega * Cond
            END IF
            DO i = 1,np
              DO q = 1,nd-np
                j = q+np
                cw = EpsC * SUM(WBasis(q,:) * dBasisdx(i,:)) * weight
                Gauge(i,j) = Gauge(i,j) + cw
                Gauge(j,i) = Gauge(j,i) + cw
              END DO
            END DO
          END IF
        END IF
      END IF

      IF(AmsANY) THEN
        BLOCK
          COMPLEX(KIND=dp) :: am, aw, ac, atot(3,3), cm, cc
          INTEGER :: idim, jdim

          ! Scale the AMS matrices like the damped preconditioner matrix PREC:
          ! the mass term gets (1-PDC) and, unless the damping is mass-proportional,
          ! the curl, grad-div and conductivity terms get (1+PDC).
          cm = 1.0_dp
          cc = 1.0_dp
          IF (HasPrecDampCoeff .AND. .NOT. CurlCurlPrec) THEN
            cm = 1.0_dp - PrecDampCoeff
            IF (.NOT. MassProportional) cc = 1.0_dp + PrecDampCoeff
          END IF

          aw = 0.0_dp
          ac = 0.0_dp
          am = 0.0_dp
          atot = 0.0_dp
          
          DO p = 1,n
            DO q = 1,n
              IF(.NOT. LowFrequencyModel ) THEN
                aw = -Omega**2 * Eps * Basis(q) * Basis(p) * cm
              END IF
              IF(ConductorBody) THEN
                ac = -im * Omega * Cond * Basis(p) * Basis(q) * cc
              END IF
              
              IF( ASSOCIATED( AmsMat ) ) THEN
                IF(AmsCurlCurlForm) THEN
                  ! The grad-div operator is now zero.
                  atot(1,1) = dBasisdx(q,3) * dBasisdx(p,3) + dBasisdx(q,2) * dBasisdx(p,2)
                  atot(1,2) = -dBasisdx(q,1) * dBasisdx(p,2)
                  atot(1,3) = -dBasisdx(q,1) * dBasisdx(p,3)

                  atot(2,1) = -dBasisdx(q,2) * dBasisdx(p,1)
                  atot(2,2) = dBasisdx(q,1) * dBasisdx(p,1) + dBasisdx(q,3) * dBasisdx(p,3)
                  atot(2,3) = -dBasisdx(q,2) * dBasisdx(p,3)

                  atot(3,1) = -dBasisdx(q,3) * dBasisdx(p,1)
                  atot(3,2) = -dBasisdx(q,3) * dBasisdx(p,2)
                  atot(3,3) = dBasisdx(q,1) * dBasisdx(p,1) + dBasisdx(q,2) * dBasisdx(p,2)

                  ! Multiply after creating the curl-curl because of so many terms...
                  atot = weight * muinv * cc * atot
                ELSE
                  ! grad-div operator
                  am = muinv * cc * SUM(dBasisdx(p,:)*dBasisdx(q,:))
                  atot = 0.0_dp
                END IF

                IF( AmsMonolithic ) THEN
                  DO idim=1,3
                    atot(idim,idim) = atot(idim,idim) + weight * ( am + aw + ac )
                  END DO
                  DO idim=1,3
                    DO jdim=1,3
                      AmsSTIFF(3*(p-1)+idim,3*(q-1)+jdim) = AmsSTIFF(3*(p-1)+idim,3*(q-1)+jdim) + atot(idim,jdim)
                    END DO
                  END DO
                ELSE
                  atot(1,1) = atot(1,1) + weight * ( am + aw + ac )
                  AmsSTIFF(p,q) = AmsSTIFF(p,q) + atot(1,1)
                END IF
              END IF

              IF( ASSOCIATED( AmsScalMat ) ) THEN
                am = 0.0_dp
                ac = 0.0_dp
                IF(.NOT. LowFrequencyModel ) &
                    am = -omega**2 * eps * cm * SUM(dBasisdx(p,:)*dBasisdx(q,:))
                IF(ConductorBody) &
                    ac = -im * Omega * Cond * cc * SUM(dBasisdx(p,:)*dBasisdx(q,:))
                AmsSTIFF2(p,q) = AmsSTIFF2(p,q) + weight * ( am + ac )
              END IF
            END DO
          END DO
        END BLOCK
      END IF

    END DO

    IF (.NOT. EigenProblem) THEN
      MASS(1:nd,1:nd) = -Omega**2 * MASS(1:nd,1:nd)
    END IF

    IF( PrecMatrix ) THEN
      IF (CurlCurlPrec) THEN
        PREC = STIFF(1:nd,1:nd) + CurlMat(1:nd,1:nd)
        IF (WithNDOFs) THEN
          PREC(1:nd,1:nd) = PREC(1:nd,1:nd) + Gauge(1:nd,1:nd)
        END IF
      ELSE IF (MassProportional) THEN
        PREC = -PrecDampCoeff * (MASS(1:nd,1:nd))
      ELSE
        PREC = PrecDampCoeff * (STIFF(1:nd,1:nd) + CurlMat(1:nd,1:nd) - MASS(1:nd,1:nd))
      END IF
    END IF



    IF (EigenProblem) THEN
      STIFF(1:nd,1:nd) = STIFF(1:nd,1:nd) + CurlMat(1:nd,1:nd)
    ELSE
      STIFF(1:nd,1:nd) = STIFF(1:nd,1:nd) + CurlMat(1:nd,1:nd) + MASS(1:nd, 1:nd)
    END IF
    IF (WithNDOFs) THEN
      STIFF(1:nd,1:nd) = STIFF(1:nd,1:nd) + Gauge(1:nd,1:nd)
    END IF

    IF( PrecMatrix ) THEN
      IF (.NOT. CurlCurlPrec) THEN
        PREC(1:nd,1:nd) = STIFF(1:nd,1:nd) + PREC(1:nd,1:nd)
      END IF
      IF (nb > 0) CALL CondensateP(nd-nb, nb, PREC)
      CALL DefaultUpdatePrec(PREC(1:nd,1:nd))
    END IF

    ! Update global matrix and rhs vector from local matrix & vector:
    !---------------------------------------------------------------
    IF (nb > 0) CALL CondensateP(nd-nb, nb, STIFF, FORCE)
    CALL DefaultUpdateEquations( STIFF, FORCE, Element )
    IF (EigenProblem) CALL DefaultUpdateMass(MASS)


    IF( AmsAny ) THEN
      IF(ASSOCIATED(AmsMat)) THEN
        CurrentModel % Solver => AmsSolver
        CALL DefaultUpdateEquations(AmsSTIFF,AmsFORCE,UElement=Element,USolver=AmsSolver)
        CurrentModel % Solver => pSolver
      END IF
      IF(ASSOCIATED(AmsScalMat)) THEN
        CurrentModel % Solver => AmsScalSolver
        CALL DefaultUpdateEquations(AmsSTIFF2,AmsFORCE,UElement=Element,USolver=AmsScalSolver)
        CurrentModel % Solver => pSolver
      END IF
    END IF

!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrix
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The standard BC of an "eigenmode" port, (n x curl E)_T = -i beta E_T + 2 i beta e_t,
!> is exact only if the port mode has no component along the direction of propagation
!> and the field E_T on the port is a multiple of the port mode e_t.
!> For a hybrid mode e_t + e_p p (e.g. a quasi-TEM mode)
!> the tangential trace of the magnetic field of the mode is proportional to
!> i beta Etil, with Etil = e_t - grad(e_p)/(i beta).
!> A field on the port that is not the port mode (e.g. an evanescent mode of a nearby
!> discontinuity) is absorbed by the term -i beta E_T, while the S-parameters count only
!> the modal amplitude. Then power is lost, and the S-matrix of a lossless structure is
!> not unitary.
!>
!> With "Port Mode Projection = True" the BC is
!> (n x curl E)_T = -i beta c Etil + 2 i beta e_t, with c the modal amplitude of E_T,
!> i.e. the sum of the amplitudes of the source-generated and reflected modes. Only the
!> modal amplitude is absorbed, and the rest of the port face is lossless (a magnetic
!> wall). The Robin term is therefore omitted from the boundary assembly of the
!> port (LocalMatrixBC) and assembled here.
!>
!> By default ("Port Mode Projection Augmented = True") the modal amplitude of each
!> port is introduced as an additional (complex) unknown c.
!> Then the coupling stays sparse and is represented by the augmented system
!>
!>          K e - Gv c      = f
!>         -Qv^T e + d c    = 0
!>
!> with Gv = <i beta nu Etil x n, W x n> = i beta Qv, Qv = <nu Etil x n, W x n> and 
!> d = <nu e_t x n, Etil x n>. The extra rows and columns are given as
!> the AddMatrix of the system matrix, so the system is solved by
!> SolveWithLinearRestriction. The amplitude equation is scaled to make its diagonal
!> entry comparable with those of the port DOFs, which avoids excessive fill-in in
!> direct solvers. The scaling does not affect c whose values may be obtained by
!> giving "Export Lagrange Multiplier = True".
!>
!> In parallel the amplitudes are global unknowns shared by all partitions (as the
!> circuit unknowns). Each partition adds its own contributions to the rows and
!> columns of the amplitudes and these are summed by the parallel matrix. Hence the
!> scaling of the amplitude equation must be the same in all partitions.
!>
!> Otherwise the rank-one term -Gv Qv^T / D is written into the matrix itself. Then
!> the sparsity pattern of the matrix is first extended (Assemble = .FALSE.) and the
!> coupling is added after the standard boundary assembly (Assemble = .TRUE.).
!> This couples all DOFs of the port and the solution of the linear system may be
!> expensive. This alternative is available in serial only.
!------------------------------------------------------------------------------
  SUBROUTINE PortModeProjection(Assemble)
!------------------------------------------------------------------------------
    LOGICAL, INTENT(IN) :: Assemble
!------------------------------------------------------------------------------
    TYPE(Matrix_t), POINTER :: A, AM
    TYPE(Matrix_t), POINTER, SAVE :: ExtendedA => NULL()
    TYPE(Element_t), POINTER :: Element, Face, Parent
    TYPE(ValueList_t), POINTER :: BC
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(ValueHandle_t), SAVE :: MuCoeff_h
    INTEGER, ALLOCATABLE :: PortKey(:), Keys(:), Loc(:), PortDofs(:), Indexes(:), ColInd(:), ColPos(:)
    INTEGER, SAVE :: ExtendedNnz = -1
    INTEGER :: bc_id, nkeys, port, ndp, Active, t, i, j, k, ip_ind, m, n, nd, np, ndofs, p, q, r, s, c, &
        n0, e, ndpTot
    REAL(KIND=dp), ALLOCATABLE :: Basis(:), dBasisdx(:,:), WBasis(:,:), RotWBasis(:,:), RowVals(:,:)
    REAL(KIND=dp) :: DetJ, weight, scl
    COMPLEX(KIND=dp), ALLOCATABLE :: Gv(:), Qv(:)
    COMPLEX(KIND=dp) :: B, L(3), Et(3), Etil(3), mur, muinv, Nrm, NrmTot, val
    LOGICAL :: Found, GotPort, stat, Augmented
!------------------------------------------------------------------------------
    A => Solver % Matrix
    Augmented = ListGetLogical(SolverParams, 'Port Mode Projection Augmented', Found)
    IF (.NOT. Found) Augmented = .TRUE.
    IF (.NOT. Augmented .AND. ParEnv % PEs > 1) CALL Fatal(Caller, &
        '"Port Mode Projection Augmented = False" is not available in parallel')

    IF (.NOT. Assemble) THEN
      ! With the additional amplitude unknowns the matrix structure need not be extended
      IF (Augmented) RETURN
      ! The pattern is extended only once for each matrix
      IF (ASSOCIATED(ExtendedA, A) .AND. SIZE(A % Values) == ExtendedNnz) RETURN
    END IF

    ! Identify the eigenmode ports: BCs sharing the same "Port Index" form one port
    ALLOCATE(PortKey(Model % NumberOfBCs), Keys(Model % NumberOfBCs))
    PortKey = 0
    nkeys = 0
    DO bc_id=1,Model % NumberOfBCs
      BC => Model % BCs(bc_id) % Values
      IF (ListGetInteger(BC, 'Port Type Index', Found) /= 3) CYCLE
      k = ListGetInteger(BC, 'Port Index', Found)
      IF (.NOT. Found) k = -bc_id
      PortKey(bc_id) = k
      IF (ALL(Keys(1:nkeys) /= k)) THEN
        nkeys = nkeys + 1
        Keys(nkeys) = k
      END IF
    END DO
    IF (nkeys == 0) RETURN

    m = Mesh % MaxElementDOFs
    ALLOCATE(Loc(A % NumberOfRows/2), PortDofs(A % NumberOfRows/2), Indexes(m), &
        ColInd(A % NumberOfRows+2), ColPos(A % NumberOfRows))
    IF (Assemble) THEN
      ALLOCATE(Basis(m), dBasisdx(m,3), WBasis(m,3), RotWBasis(m,3), &
          Gv(A % NumberOfRows/2), Qv(A % NumberOfRows/2))
      CALL ListInitElementKeyword(MuCoeff_h, 'Material', 'Relative Reluctivity', InitIm=.TRUE.)
      IF (Augmented) THEN
        ! The additional matrix contains the rows and columns of the amplitude unknowns.
        ! It is created anew at each assembly.
        IF (ASSOCIATED(A % AddMatrix)) CALL FreeMatrix(A % AddMatrix)
        n0 = A % NumberOfRows
        AM => AllocateMatrix()
        AM % FORMAT = MATRIX_LIST
        ! Add the extreme entry first since otherwise the ListMatrix operations may be slow:
        CALL List_AddToMatrixElement(AM % ListMatrix, n0 + 2*nkeys, n0 + 2*nkeys, 0.0_dp)
        ALLOCATE(RowVals(A % NumberOfRows+2,0:1))
        ! The partitions owning the rows of the amplitudes, cf. SetupExtraDOFs
        IF (ParEnv % PEs > 1) THEN
          ALLOCATE(AM % RowOwner(n0 + 2*nkeys))
          AM % RowOwner = ParEnv % MyPE
        END IF
      END IF
    ELSE
      CALL Info(Caller, 'Extending the matrix structure for coupling port DOFs', Level=6)
      CALL List_ToListMatrix(A)
    END IF

    Active = GetNOFBoundaryElements()

    DO port=1,nkeys
      Loc = 0
      ndp = 0
      Nrm = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
      IF (Assemble) THEN
        Gv = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
        Qv = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
      END IF

      DO t=1,Active
        Element => GetBoundaryElement(t)
        bc_id = GetBCId(Element)
        IF (bc_id < 1) CYCLE
        IF (PortKey(bc_id) /= Keys(port) .OR. ListGetInteger(Model % BCs(bc_id) % Values, &
            'Port Type Index', Found) /= 3) CYCLE
        IF (GetElementFamily(Element) < 3) CYCLE
        k = GetBoundaryFaceIndex(Element)
        Face => Mesh % Faces(k)
        IF (.NOT. ActiveBoundaryElement(Face)) CYCLE
        Face => SetCurrentElement(Face)

        n = Face % TYPE % NumberOfNodes
        ndofs = MAXVAL(Solver % Def_Dofs(GetElementFamily(Face),:,1))
        np = n * ndofs
        nd = GetElementDOFs(Indexes, Face)

        DO i=np+1,nd
          j = Solver % Variable % Perm(Indexes(i))
          IF (j < 1) CYCLE
          IF (Loc(j) == 0) THEN
            ndp = ndp + 1
            Loc(j) = ndp
            PortDofs(ndp) = j
          END IF
        END DO

        IF (.NOT. Assemble) CYCLE

        CALL GetElementNodes(Nodes, Face)
        Parent => GetBulkElementAtBoundary(Face)
        CALL ElectricPortModel(2, Solver, Face, GotPort)
        IF (.NOT. GotPort) CYCLE

        IP = GaussPoints(Face, PReferenceElement=PiolaVersion, EdgeBasisDegree=EdgeBasisDegree)
        DO ip_ind=1,IP % n
          stat = ElementInfo(Face, Nodes, IP % U(ip_ind), IP % V(ip_ind), IP % W(ip_ind), detJ, Basis, dBasisdx, &
              EdgeBasis = WBasis, RotBasis = RotWBasis, USolver = pSolver)
          weight = detJ * IP % s(ip_ind)

          mur = CMPLX(1.0_dp, 0.0_dp, KIND=dp)
          IF (ASSOCIATED(Parent)) THEN
            mur = ListGetElementComplex(MuCoeff_h, Basis, Parent, Found, GaussPoint = ip_ind)
            IF (.NOT. Found) mur = 1.0_dp
          END IF
          muinv = mur * mu0inv

          L = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
          CALL ElectricPortModel(3, Solver, Face, GotPort, B, L, Basis, dBasisdx, WBasis, Et, Etil, muinv)

          Nrm = Nrm + muinv * SUM(Et * Etil) * weight
          DO i=np+1,nd
            j = Solver % Variable % Perm(Indexes(i))
            IF (j < 1) CYCLE
            p = Loc(j)
            Gv(p) = Gv(p) + muinv * B * SUM(Etil * WBasis(i-np,:)) * weight
            Qv(p) = Qv(p) + muinv * SUM(Etil * WBasis(i-np,:)) * weight
          END DO
        END DO
      END DO

      IF (Assemble) THEN
        ! In parallel Nrm is the contribution of this partition while NrmTot is
        ! the norm of the whole port:
        NrmTot = ParallelReduction(Nrm)
        IF (ABS(NrmTot) < TINY(1.0_dp)) CALL Fatal(Caller, 'Port mode with vanishing norm')
        ! The DOFs on the interfaces of the partitions are counted more than once:
        ndpTot = ParallelReduction(ndp)
        WRITE(Message,'(A,I0,A,I0,A,2ES12.4)') 'Port ', Keys(port), ' with ', ndpTot, &
            ' DOFs coupled by modal projection, norm: ', REAL(NrmTot), AIMAG(NrmTot)
        CALL Info(Caller, Message, Level=6)
      END IF

      ! The columns related to the port in increasing order. ColPos tells the
      ! position in the unsorted list: 2*q-1 for the real and 2*q for the imaginary part
      ! of the q:th port DOF.
      DO q=1,ndp
        ColInd(2*q-1) = 2*PortDofs(q)-1
        ColPos(2*q-1) = 2*q-1
        ColInd(2*q) = 2*PortDofs(q)
        ColPos(2*q) = 2*q
      END DO
      CALL SortI(2*ndp, ColInd, ColPos)

      IF (Augmented) THEN
        ! The unknowns of the amplitude (2 real DOFs) are numbered after the field DOFs.
        e = n0 + 2*port - 1

        ! The coupling -Gv(p) c in the rows of the field DOFs:
        DO p=1,ndp
          r = 2*PortDofs(p)-1
          val = -Gv(p)
          CALL List_AddToMatrixElement(AM % ListMatrix, r, e, REAL(val))
          CALL List_AddToMatrixElement(AM % ListMatrix, r, e+1, -AIMAG(val))
          CALL List_AddToMatrixElement(AM % ListMatrix, r+1, e, AIMAG(val))
          CALL List_AddToMatrixElement(AM % ListMatrix, r+1, e+1, REAL(val))
        END DO

        ! The equation -Qv^T E + Nrm c = 0 for the amplitude. The equation is scaled
        ! so that its diagonal entry is of the size of the diagonal entries of the field
        ! DOFs on the port. Without the scaling the entries of the row are small compared
        ! with those of the column and the direct solver (UMFPACK) may resort to pivoting
        ! that causes a lot of fill-in. The columns are in increasing order so that each
        ! row can be added at one go.
        ! In parallel the partitions add their own contributions to the same row,
        ! so the scaling factor must be the same in all partitions.
        scl = 0.0_dp
        DO p=1,ndp
          r = 2*PortDofs(p)-1
          IF (A % Diag(r) > 0) scl = MAX(scl, ABS(A % Values(A % Diag(r))))
        END DO
        scl = ParallelReduction(scl, 2)
        IF (scl > 0.0_dp) THEN
          scl = scl / ABS(NrmTot)
        ELSE
          scl = 1.0_dp
        END IF

        DO c=1,2*ndp
          q = (ColPos(c)+1)/2
          val = -scl * Qv(q)
          IF (MOD(ColPos(c),2) == 1) THEN
            RowVals(c,0) = REAL(val)
            RowVals(c,1) = AIMAG(val)
          ELSE
            RowVals(c,0) = -AIMAG(val)
            RowVals(c,1) = REAL(val)
          END IF
        END DO
        ColInd(2*ndp+1) = e
        ColInd(2*ndp+2) = e+1
        val = scl * Nrm
        RowVals(2*ndp+1,0) = REAL(val)
        RowVals(2*ndp+2,0) = -AIMAG(val)
        RowVals(2*ndp+1,1) = AIMAG(val)
        RowVals(2*ndp+2,1) = REAL(val)
        DO s=0,1
          CALL List_AddMatrixRow(AM % ListMatrix, e+s, 2*ndp+2, ColInd(1:2*ndp+2), &
              RowVals(1:2*ndp+2,s), SortedInput=.TRUE.)
        END DO

        ! In parallel the rows of the amplitude are owned by the partition of the
        ! lowest rank having DOFs on the port:
        IF (ParEnv % PEs > 1) THEN
          k = ParEnv % PEs
          IF (ndp > 0) k = ParEnv % MyPE
          k = ParallelReduction(k, 1)
          IF (k >= ParEnv % PEs) k = ParEnv % PEs - 1
          AM % RowOwner(e:e+1) = k
        END IF
      ELSE IF (.NOT. Assemble) THEN
        ! Merge the sorted column list into the rows at once. Adding the entries one by
        ! one would traverse the linked list of the row each time, giving O(ndp^3) cost.
        DO p=1,ndp
          CALL List_AddMatrixIndexes(A % ListMatrix, 2*PortDofs(p)-1, 2*ndp, ColInd)
          CALL List_AddMatrixIndexes(A % ListMatrix, 2*PortDofs(p), 2*ndp, ColInd)
        END DO
      ELSE
        ! Add the coupling -Gv(p) Qv(q) / Nrm in terms of the real-valued 2x2 blocks.
        ! The (sorted) CRS rows are traversed simultaneously with the sorted column list.
        DO p=1,ndp
          DO s=0,1
            r = 2*PortDofs(p)-1+s
            k = A % Rows(r)
            DO c=1,2*ndp
              DO WHILE (k < A % Rows(r+1)-1 .AND. A % Cols(k) < ColInd(c))
                k = k + 1
              END DO
              IF (A % Cols(k) /= ColInd(c)) CALL Fatal(Caller, &
                  'Matrix structure does not contain the port coupling')
              q = (ColPos(c)+1)/2
              val = -Gv(p) * Qv(q) / NrmTot
              IF (MOD(ColPos(c),2) == 1) THEN
                ! The column of the real part
                IF (s == 0) THEN
                  A % Values(k) = A % Values(k) + REAL(val)
                ELSE
                  A % Values(k) = A % Values(k) + AIMAG(val)
                END IF
              ELSE
                ! The column of the imaginary part
                IF (s == 0) THEN
                  A % Values(k) = A % Values(k) - AIMAG(val)
                ELSE
                  A % Values(k) = A % Values(k) + REAL(val)
                END IF
              END IF
            END DO
          END DO
        END DO
      END IF
    END DO

    IF (Augmented) THEN
      ! Here Assemble = .TRUE. since the augmented case returns early otherwise
      CALL List_ToCRSMatrix(AM)
      A % AddMatrix => AM
      CALL Info(Caller, 'Number of additional unknowns for the port amplitudes: '//I2S(2*nkeys), Level=6)
    ELSE IF (.NOT. Assemble) THEN
      CALL List_ToCRSMatrix(A)
      ExtendedA => A
      ExtendedNnz = SIZE(A % Values)
      CALL Info(Caller, 'Number of matrix entries after the extension: '//I2S(ExtendedNnz), Level=6)
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE PortModeProjection
!------------------------------------------------------------------------------

!-----------------------------------------------------------------------------
  SUBROUTINE LocalMatrixBC( BC, Element, n, nd, InitHandles )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: BC
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n, nd
    LOGICAL :: InitHandles
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp), ALLOCATABLE :: STIFF(:,:), MASS(:,:), FORCE(:), &
        AmsSTIFF(:,:), AmsSTIFF2(:,:), AmsForce(:)
    COMPLEX(KIND=dp) :: ElSurfCurr(3), B, L(3), muinv, TemGrad(3), MagLoad(3), BetaPar, &
        PortBeta, jn, Cond, SurfImp, epsr, mur, ep
    REAL(KIND=dp), ALLOCATABLE :: Basis(:),dBasisdx(:,:),WBasis(:,:),RotWBasis(:,:)
    REAL(KIND=dp) :: th, DetJ, weight, TestVec(3), TrialVec(3), Normal(3)
    LOGICAL :: Stat, Found, UpdateStiff, WithNdofs, Multiplier, ThinSheet, GoodConductor, Absorb
    LOGICAL :: LineElement, DegenerateElement, Regularize, Consistent
    LOGICAL :: AllocationsDone = .FALSE.
    TYPE(GaussIntegrationPoints_t) :: IP
    INTEGER :: t, i, j, m, np, p, q, ndofs, dim
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(Element_t), POINTER :: Parent
    TYPE(ValueHandle_t), SAVE :: ElSurfCurr_h, MagLoad_h, ElRobin_h, MuCoeff_h, EpsCoeff_h, Absorb_h, TemRe_h, TemIm_h, ExtPot_h
    TYPE(ValueHandle_t), SAVE :: TransferCoeff_h, ElCurrent_h, Thickness_h, RelNu_h, CondCoeff_h
    TYPE(ValueHandle_t), SAVE :: GoodConductor_h, ChargeConservation_h
    LOGICAL :: GotPort, ModalPort


    SAVE AllocationsDone, WBasis, RotWBasis, Basis, dBasisdx, FORCE, STIFF, MASS, &
        AmsSTIFF, AmsSTIFF2, AmsForce

    IF(.NOT. AllocationsDone ) THEN
      m = Mesh % MaxElementDOFs
      ALLOCATE( WBasis(m,3), RotWBasis(m,3), Basis(m), dBasisdx(m,3),&
          FORCE(m),STIFF(m,m),MASS(m,m))
      IF(AmsAny) THEN
        ALLOCATE(AmsSTIFF(3*m,3*m),AmsSTIFF2(m,m), AmsForce(3*m))
        AmsForce = 0.0_dp
      END IF
      AllocationsDone = .TRUE.
    END IF

    IF( InitHandles ) THEN
      CALL Info(Caller,'Initializing handles in LocalMatrixBC',Level=25)

      CALL DefinePortParameters(Model, Mesh)

      CALL ListInitElementKeyword( ElRobin_h,'Boundary Condition','Electric Robin Coefficient',InitIm=.TRUE.)
      CALL ListInitElementKeyword( MagLoad_h,'Boundary Condition','Magnetic Boundary Load', InitIm=.TRUE.,InitVec3D=.TRUE.)
      CALL ListInitElementKeyword( ElSurfCurr_h, 'Boundary Condition', 'Electric Surface Current', &
        InitIm = .TRUE., InitVec3D=.TRUE.)
      CALL ListInitElementKeyword( Absorb_h,'Boundary Condition','Absorbing BC')
      CALL ListInitElementKeyword( GoodConductor_h,'Boundary Condition','Good Conductor BC')
      CALL ListInitElementKeyword( ChargeConservation_h,'Boundary Condition','Apply Conservation of Charge')
      CALL ListInitElementKeyword( TemRe_h,'Boundary Condition','TEM Potential')
      CALL ListInitElementKeyword( TemIm_h,'Boundary Condition','TEM Potential Im')
      CALL ListInitElementKeyword( MuCoeff_h,'Material','Relative Reluctivity',InitIm=.TRUE.)
      CALL ListInitElementKeyword( EpsCoeff_h,'Material','Relative Permittivity',InitIm=.TRUE.)

      CALL ListInitElementKeyword( TransferCoeff_h,'Boundary Condition','Electric Transfer Coefficient',InitIm=.TRUE.)
      CALL ListInitElementKeyword( ElCurrent_h,'Boundary Condition','Electric Current Density',InitIm=.TRUE.)
      CALL ListInitElementKeyword( ExtPot_h,'Boundary Condition','Incident Voltage',InitIm=.TRUE.)

      CALL ListInitElementKeyword( Thickness_h,'Boundary Condition','Layer Thickness')
      CALL ListInitElementKeyword( RelNu_h,'Boundary Condition','Layer Relative Reluctivity',InitIm=.TRUE.)
      CALL ListInitElementKeyword( CondCoeff_h,'Boundary Condition','Layer Electric Conductivity',InitIm=.TRUE.)

      ! Lumped ports
      CALL ElectricPortModel(1,Solver)
      InitHandles = .FALSE.
    END IF

    CALL GetElementNodes( Nodes, Element )

    Parent => GetBulkElementAtBoundary(Element)

    STIFF = 0.0_dp
    MASS = 0.0_dp
    FORCE = 0.0_dp
    IF(ASSOCIATED(AmsMat)) AmsSTIFF = 0.0_dp
    IF(ASSOCIATED(AmsScalMat)) AmsSTIFF2 = 0.0_dp

    ndofs = MAXVAL(Solver % Def_Dofs(GetElementFamily(Element),:,1))
    WithNdofs = ndofs > 0
    ! In Kikuchi's mixed formulation the nodal DOF is a Lagrange multiplier, not a potential:
    Multiplier = ndofs == 1 .AND. .NOT. (UseGaussLaw .OR. LorenzCondition)
    np = n * ndofs

    GoodConductor = ListGetElementLogical(GoodConductor_h, Element, Found)
    Absorb = ListGetElementLogical(Absorb_h, Element, Found)

    CALL ElectricPortModel(2,Solver,Element,GotPort)

    ! With the modal projection the Robin term of an eigenmode port is assembled
    ! by PortModeProjection, which handles face elements and the field E only:
    ModalPort = .FALSE.
    IF (GotPort .AND. ModeProjection) THEN
      ModalPort = ListGetInteger(BC, 'Port Type Index', Found) == 3
      IF (ModalPort .AND. GetElementFamily(Element) < 3) CALL Fatal(Caller, &
          '"Port Mode Projection" is available for 3D ports only')
      IF (ModalPort .AND. WithNdofs .AND. .NOT. Multiplier) CALL Fatal(Caller, &
          '"Port Mode Projection" is not available with the potential formulation')
    END IF

    ! Numerical integration:
    !-----------------------
    IP = GaussPoints(Element, PReferenceElement=PiolaVersion, &
        EdgeBasisDegree=EdgeBasisDegree )

    IF (WithNdofs) THEN
      Regularize = UseGaussLaw .AND. ListGetElementLogical( ChargeConservation_h, Element, Found )
    END IF

    LineElement = GetElementFamily(Element) == 2
    DegenerateElement = (CoordinateSystemDimension() == 3) .AND. LineElement
    UpdateStiff = .FALSE.

    DO t=1,IP % n
      !
      ! We need to branch as the only way to get the traces of 2D vector finite elements
      ! is to call EdgeElementInfo:
      !
      IF (LineElement) THEN
        ! TO DO: Call ElementInfo instead
        stat = EdgeElementInfo(Element, Nodes, IP % U(t), IP % V(t), IP % W(t), detF = detJ, &
            Basis = Basis, EdgeBasis = Wbasis, RotBasis = RotWBasis, dBasisdx = dBasisdx, &
            BasisDegree = EdgeBasisDegree, ApplyPiolaTransform = .TRUE.)
      ELSE
        stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
            IP % W(t), detJ, Basis, dBasisdx, &
            EdgeBasis = Wbasis, RotBasis = RotWBasis, USolver = pSolver )
      END IF

      weight = detJ * IP % s(t)

      th = ListGetElementReal(Thickness_h, Basis, Element, ThinSheet, GaussPoint = t)

      IF (DegenerateElement .AND. ThinSheet .AND. UseGaussLaw) THEN
        !
        ! If a degenerate (1-D) element, perform only simplified assembly by assuming that
        ! a given thickness is associated with the degenerate element
        !
        jn = ListGetElementComplex(ElCurrent_h, Basis, Element, Found, GaussPoint = t)

        BetaPar = ListGetElementComplex(TransferCoeff_h, Basis, Element, Found, GaussPoint = t)
        IF(Found) THEN
          ep = ListGetElementComplex(ExtPot_h, Basis, Element, Found, GaussPoint = t)
          IF(Found) jn = jn + 2 * BetaPar * ep
        END IF

        IF (ABS(BetaPar) < AEPS .AND. ABS(jn) < AEPS) CYCLE
        DO p = 1,n
          i = (p-1)*ndofs + 1
          FORCE(i) = FORCE(i) - im * omega * jn * th * Basis(p) * weight
          DO q = 1,n
            j = (q-1)*ndofs + 1
            STIFF(i,j) = STIFF(i,j) - im * omega * BetaPar * th * Basis(p) * Basis(q) * weight
          END DO
        END DO
        UpdateStiff = .TRUE.
        CYCLE
      END IF

      IF( ASSOCIATED( Parent ) ) THEN
        mur = ListGetElementComplex( MuCoeff_h, Basis, Parent, Found, GaussPoint = t )
        IF( .NOT. Found ) mur = 1.0_dp
        epsr = ListGetElementComplex( EpsCoeff_h, Basis, Parent, Found, GaussPoint = t )
        IF( .NOT. Found ) epsr = 1.0_dp
      ELSE
        epsr = 1.0_dp
        mur = 1.0_dp
      END IF
      muinv = mur * mu0inv

      IF( COUNT([GoodConductor,ThinSheet,Absorb,GotPort]) > 1) THEN
        CALL Fatal(Caller,'Boundary condition not uniquely defined!')
      END IF

      L = CMPLX(0.0_dp, 0.0_dp, kind=dp)
      IF( Absorb ) THEN
        B = im * rob0 * SQRT( epsr / mur )
      ELSE IF (ThinSheet) THEN
        Cond = ListGetElementComplex(CondCoeff_h, Basis, Element, Found, GaussPoint = t)
        B = im * (omega/muinv) * th * Cond
      ELSE IF(GoodConductor) THEN
        Cond = ListGetElementComplex(CondCoeff_h, Basis, Element, Found, GaussPoint = t)
        muinv = ListGetElementComplex(RelNu_h, Basis, Element, Found, GaussPoint = t)
        IF ( Found ) THEN
          muinv = muinv * mu0inv
        ELSE
          muinv = mu0inv
        END IF
        SurfImp = CMPLX(1.0_dp, -1.0_dp, KIND=dp) * SQRT(omega/(2.0_dp * Cond * muinv))
        B = im * (omega/muinv) / SurfImp
      ELSE IF(GotPort) THEN
        CALL ElectricPortModel(3,Solver,Element,GotPort,B,L,Basis,dBasisdx,WBasis,muinv=muinv)
        IF (ModalPort) B = CMPLX(0.0_dp, 0.0_dp, KIND=dp)

        !IF(t==1 .AND. MODULO(Element % ElementIndex,20) == 1) &
        !    PRINT *,'B11:',Element % ElementIndex,B,SUM(L),Element % BoundaryInfo % Constraint
      ELSE
        B = ListGetElementComplex( ElRobin_h, Basis, Element, Found, GaussPoint = t )

        MagLoad = ListGetElementComplex3D( MagLoad_h, Basis, Element, Found, GaussPoint = t )
        TemGrad = CMPLX( ListGetElementRealGrad( TemRe_h,dBasisdx,Element,Found), &
            ListGetElementRealGrad( TemIm_h,dBasisdx,Element,Found), KIND=dp )

        ElSurfCurr = ListGetElementComplex3D( ElSurfCurr_h, Basis, Element, Found, GaussPoint = t)

        L = MagLoad + TemGrad - (0_dp, 1_dp)*omega/muinv*ElSurfCurr

        !IF(t==1 .AND. MODULO(Element % ElementIndex,20) == 1) &
        !    PRINT *,'B22:',Element % ElementIndex,B,SUM(L),Element % BoundaryInfo % Constraint
      END IF

      IF (.NOT. WithNdofs) THEN
        IF (ABS(B) < AEPS .AND. ABS(DOT_PRODUCT(L,L)) < AEPS) CYCLE
      END IF
      UpdateStiff = .TRUE.

      DO i = 1,nd-np
        p = i+np
        FORCE(p) = FORCE(p) - muinv * SUM(L*WBasis(i,:)) * weight
        DO j = 1,nd-np
          q = j+np
          STIFF(p,q) = STIFF(p,q) - muinv * B * &
              SUM(WBasis(i,:)*WBasis(j,:)) * weight
        END DO
      END DO

      IF(AmsAny) THEN
        BLOCK
          COMPLEX(KIND=dp) :: ar, atot, cc

          ! The boundary terms enter PREC scaled by (1+PDC) unless the damping
          ! is mass-proportional or the curl-curl preconditioner is used.
          cc = 1.0_dp
          IF (PrecMatrix .AND. .NOT. (MassProportional .OR. CurlCurlPrec)) cc = 1.0_dp + PrecDampCoeff

          IF( AmsCurlCurlForm ) THEN
            Normal = Normalvector(Element, Nodes, IP % U(t), IP % V(t), .TRUE.)
          END IF
            
          DO p = 1,n
            DO q = 1,n
              ar = -muinv * B * cc * Basis(q) * Basis(p)
              atot = ar * weight

              IF( ASSOCIATED( AmsMat ) ) THEN
                IF( AmsMonolithic ) THEN
                  IF( AmsCurlCurlForm ) THEN
                    dim = 3
                    DO j=1,dim
                      TestVec = 0.0d0
                      TestVec(j) = Basis(p)
                      TestVec = CrossProduct(TestVec, Normal)
                      DO i=1,dim
                        TrialVec = 0.0d0
                        TrialVec(i) = Basis(q)
                        TrialVec = CrossProduct(TrialVec, Normal)
                        AmsSTIFF(dim*(p-1)+j, dim*(q-1)+i) = AmsSTIFF(dim*(p-1)+j, dim*(q-1)+i)  &
                            - muinv * B * cc * SUM(TestVec(:) * TrialVec(:)) * Weight
                      END DO
                    END DO
                  ELSE
                    AmsSTIFF(3*p-2,3*q-2) = AmsSTIFF(3*p-2,3*q-2) + atot
                    AmsSTIFF(3*p-1,3*q-1) = AmsSTIFF(3*p-1,3*q-1) + atot
                    AmsSTIFF(3*p-0,3*q-0) = AmsSTIFF(3*p-0,3*q-0) + atot
                  END  IF
                ELSE
                  AmsSTIFF(p,q) = AmsSTIFF(p,q) + atot
                END IF
              END IF

              IF(ASSOCIATED(AmsScalMat)) THEN
                ! On a boundary element dBasisdx is the surface gradient, i.e. already tangential.
                AmsSTIFF2(p,q) = AmsSTIFF2(p,q) - weight * muinv * B * cc * SUM( dBasisdx(p,:) * dBasisdx(q,:) )
              END IF

            END DO
          END DO
        END BLOCK
      END IF


      IF (WithNdofs .AND. .NOT. Multiplier) THEN
        ! The following term arises if the decomposition E = A - grad V is applied:
        IF (ABS(B) > AEPS) THEN
          DO i = 1,nd-np
            p = i+np
            DO j=1,n
              q = (j-1)*ndofs + 1
              STIFF(p,q) = STIFF(p,q) + muinv * B * &
                  SUM(WBasis(i,:)*dBasisdx(j,:)) * weight
            END DO
          END DO

          IF (Regularize) THEN
            ! Apply the conservation of surface charge (not sure whether this is beneficial):
            DO p = 1,n
              i = (p-1)*ndofs + 1
              DO q = 1,n
                j = (q-1)*ndofs + 1
                STIFF(i,j) = STIFF(i,j) + muinv * B * &
                    SUM(dBasisdx(p,:) * dBasisdx(q,:)) * weight
              END DO

              DO q = 1,nd-np
                j = q+np
                STIFF(i,j) = STIFF(i,j) - muinv * B * &
                    SUM(dBasisdx(p,:) * WBasis(q,:)) * weight
              END DO
            END DO
            ! TO DO: If a distribution of surface charge were also given, we would need to
            !        add an additional term in order to be consistent
          END IF
        END IF

        IF (UseGaussLaw) THEN
          IF (Regularize .AND. ABS(DOT_PRODUCT(L,L)) > AEPS) THEN
            ! Apply the conservation of surface charge (not sure whether this is beneficial):
            DO p = 1,n
              i = (p-1)*ndofs + 1
              FORCE(i) = FORCE(i) - muinv * SUM(L*dBasisdx(p,:)) * weight
            END DO
          END IF

          jn = ListGetElementComplex(ElCurrent_h, Basis, Element, Found, GaussPoint = t)
          BetaPar = ListGetElementComplex(TransferCoeff_h, Basis, Element, Found, GaussPoint = t)
          IF( Found ) THEN
            ep = ListGetElementComplex(ExtPot_h, Basis, Element, Found, GaussPoint = t)
            IF(Found) jn = jn + 2 * BetaPar * ep
          END IF

          DO p = 1,n
            i = (p-1)*ndofs + 1
            FORCE(i) = FORCE(i) - im * omega * jn * Basis(p) * weight
            DO q = 1,n
              j = (q-1)*ndofs + 1
              STIFF(i,j) = STIFF(i,j) - im * omega * BetaPar * Basis(p) * Basis(q) * weight
            END DO
          END DO
        END IF
      END IF
    END DO

    IF (UpdateStiff) THEN
      IF (PrecMatrix) THEN
        IF (MassProportional .OR. CurlCurlPrec) THEN
          CALL DefaultUpdatePrec(STIFF)
        ELSE
          CALL DefaultUpdatePrec(PrecDampCoeff*STIFF + STIFF)
        END IF
      END IF
      CALL DefaultUpdateEquations(STIFF,FORCE,Element)
    END IF

    IF(ASSOCIATED(AmsMat)) THEN
      CurrentModel % Solver => AmsSolver
      CALL DefaultUpdateEquations(AmsSTIFF,AmsFORCE,UElement=Element,USolver=AmsSolver)
      CurrentModel % Solver => pSolver
    END IF
    IF(ASSOCIATED(AmsScalMat)) THEN
      CurrentModel % Solver => AmsScalSolver
      CALL DefaultUpdateEquations(AmsSTIFF2,AmsFORCE,UElement=Element,USolver=AmsScalSolver)
      CurrentModel % Solver => pSolver
    END IF

!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixBC
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
 END SUBROUTINE VectorHelmholtzSolver
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
SUBROUTINE VectorHelmholtz_Dummy(Model,Solver,dt,Transient)
!------------------------------------------------------------------------------
  USE DefUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
END SUBROUTINE VectorHelmholtz_Dummy
!------------------------------------------------------------------------------


!> \ingroup Solvers
!> Solver for computing derived fields from the electric field.
!> As the initial field is computed in H(curl) space, even the electric field
!> needs to be mapped to H0.
!------------------------------------------------------------------------------
SUBROUTINE VectorHelmholtzCalcFields_Init0(Model,Solver,dt,Transient)
!------------------------------------------------------------------------------
  USE DefUtils
!  USE VectorHelmholtzUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t), TARGET :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  CHARACTER(LEN=MAX_NAME_LEN) :: sname,pname
  LOGICAL :: Found, ElementalFields
  INTEGER, POINTER :: Active(:)
  INTEGER :: mysolver,i,j,n,m,soln
  TYPE(ValueList_t), POINTER :: SolverParams
  TYPE(Solver_t), POINTER :: Solvers(:), PSolver

  SolverParams => GetSolverParams()

  ! Find the solver index of the primary solver by the known procedure name.
  ! (the solver is defined here in the same module so not that dirty...)
  soln = ListGetInteger( SolverParams,'Primary Solver index', Found )

  IF( soln == 0 ) THEN
    DO i=1,Model % NumberOfSolvers
      sname = GetString(Model % Solvers(i) % Values, 'Procedure', Found)
      j = INDEX( sname,'VectorHelmholtzSolver')
      IF( j > 0 ) THEN
        soln = i
        EXIT
      END IF
    END DO
  END IF

  IF( soln == 0 ) THEN
    pname = GetString(SolverParams, 'Potential variable', Found)
    IF( Found ) THEN
      DO i=1,Model % NumberOfSolvers
        sname = GetString(Model % Solvers(i) % Values, 'Variable', Found)

        J=INDEX(sname,'[')-1
        IF ( j<=0 ) j=LEN_TRIM(sname)
        IF ( sname(1:j) == pname(1:LEN_TRIM(pname)) )THEN
          soln = i
          EXIT
        END IF
      END DO
    END IF
  END IF

  IF( soln == 0 ) THEN
    CALL Fatal('VectorHelmholtzCalcFields_Init0','Cannot locate the primary solver: '//I2S(soln))
  ELSE
    CALL Info('VectorHelmholtzCalcFields_Init0','The primary solver index is: '//I2S(soln),Level=12)
    CALL ListAddInteger( SolverParams,'Primary Solver Index',soln )
  END IF

  ! If the primary solver computed DG fields, then we don't need to create DG solver on-the-fly.
  ! We only need it if we have both nodal and DG solvers needed at the same time.
  !--------------------------------------------------------------------------------------------
  IF( GetLogical(SolverParams,'Discontinuous Galerkin',Found)) RETURN

  ElementalFields = GetLogical( SolverParams, 'Calculate Elemental Fields', Found)
  IF(Found .AND. .NOT. ElementalFields) RETURN

  PSolver => Solver
  DO mysolver=1,Model % NumberOfSolvers
    IF ( ASSOCIATED(PSolver,Model % Solvers(mysolver)) ) EXIT
  END DO

  n = Model % NumberOfSolvers
  DO i=1,Model % NumberOFEquations
    Active => ListGetIntegerArray(Model % Equations(i) % Values, &
                'Active Solvers', Found)
    m = SIZE(Active)
    IF ( ANY(Active==mysolver) ) &
      CALL ListAddIntegerArray( Model % Equations(i) % Values,  &
           'Active Solvers', m+1, [Active, n+1] )
  END DO

  ALLOCATE(Solvers(n+1))
  Solvers(1:n) = Model % Solvers
  SolverParams => NULL()
  CALL ListAddLogical( SolverParams, 'Discontinuous Galerkin', .TRUE. )
  Solvers(n+1) % DG = .TRUE.
  Solvers(n+1) % Values => SolverParams
  Solvers(n+1) % PROCEDURE = C_NULL_FUNPTR
  Solvers(n+1) % ActiveElements => NULL()
  CALL ListAddString( SolverParams, 'Exec Solver', 'never' )
  CALL ListAddLogical( SolverParams, 'No Matrix',.TRUE.)
  CALL ListAddString( SolverParams, 'Equation', 'never' )
  CALL ListAddString( SolverParams, 'Procedure', &
              'VectorHelmholtz VectorHelmholtz_Dummy',.FALSE. )
  CALL ListAddString( SolverParams, 'Variable', '-nooutput cf_dummy' )

  pname = ListGetString( Model % Solvers(soln) % Values, 'Mesh', Found )
  IF(Found) THEN
    CALL ListAddString( SolverParams, 'Mesh', pname )
  END IF

  IF (GetLogical(Solver % Values,'Calculate Magnetic Flux Density',Found)) THEN
    CALL ListAddString( SolverParams,&
        NextFreeKeyword('Exported Variable', SolverParams), &
        "Magnetic Flux Density E[Magnetic Flux Density re E:3 Magnetic Flux Density im E:3]" )
  END IF

  IF (GetLogical(Solver % Values,'Calculate Electric field',Found)) THEN
    CALL ListAddString( SolverParams,&
        NextFreeKeyword('Exported Variable', SolverParams), &
        "Electric field E[Electric field re E:3 Electric field im E:3]" )
  END IF

  IF (GetLogical(Solver % Values,'Calculate Magnetic Field Strength',Found)) THEN
    CALL ListAddString( SolverParams,&
        NextFreeKeyword('Exported Variable', SolverParams), &
        "Magnetic Field Strength E[Magnetic Field Strength re E:3 Magnetic Field Strength im E:3]" )
  END IF

  IF ( GetLogical( Solver % Values, 'Calculate Poynting vector', Found ) ) THEN
    CALL ListAddString( SolverParams,&
        NextFreeKeyword('Exported Variable', SolverParams), &
        "Poynting vector E[Poynting vector re E:3 Poynting vector im E:3]" )
  END IF

  IF ( GetLogical( Solver % Values, 'Calculate Div of Poynting Vector', Found ) ) THEN
    CALL ListAddString( SolverParams,&
        NextFreeKeyword('Exported Variable', SolverParams), &
        "Div Poynting Vector E[Div Poynting Vector re E:1 Div Poynting Vector im E:1]" )
    CALL ListAddString( SolverParams,&
        NextFreeKeyword('Exported Variable', SolverParams), &
        "Joule Heating E[Joule Heating re E:1 Joule Heating im E:1]")
  END IF

  DEALLOCATE(Model % Solvers)
  Model % Solvers => Solvers
  Model % NumberOfSolvers = n+1
!------------------------------------------------------------------------------
END SUBROUTINE VectorHelmholtzCalcFields_Init0
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
!> \ingroup Solvers
!------------------------------------------------------------------------------
SUBROUTINE VectorHelmholtzCalcFields_Init(Model,Solver,dt,Transient)
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  LOGICAL :: Found, NodalFields
  TYPE(ValueList_t), POINTER :: SolverParams

  SolverParams => GetSolverParams()

  CALL ListAddString( SolverParams, 'Variable', '-nooutput vectorhelmholtz_dummy' )

  CALL ListAddLogical( SolverParams, 'Linear System refactorize', .FALSE.)

  ! add these in the beginning, so that SaveScalars sees these existing, even
  ! if executed before the actual computations...
  ! -----------------------------------------------------------------------
  IF (GetLogical( SolverParams, 'Calculate Energy Functional', Found)) THEN
    CALL ListAddConstReal(Model % Simulation,'res: Energy Functional', 0._dp)
    CALL ListAddConstReal(Model % Simulation,'res: Energy Functional im', 0._dp)
  END IF

  IF (GetLogical(SolverParams,'Show Angular Frequency',Found)) &
    CALL ListAddConstReal(Model % Simulation,'res: Angular Frequency',0._dp)

  IF ( GetLogical( SolverParams, 'Calculate Electric Potential', Found ) ) THEN
    CALL ListAddString( SolverParams,&
        NextFreeKeyword('Exported Variable', SolverParams), &
        "Electric Potential[Electric Potential re:1 Electric Potential im:1]")
  END IF

  NodalFields = GetLogical( SolverParams, 'Calculate Nodal Fields', Found)
  IF(.NOT. Found) NodalFields = .TRUE.

  IF(.NOT. NodalFields) RETURN

  IF (GetLogical(SolverParams,'Calculate Magnetic Flux Density',Found)) THEN
    CALL ListAddString( SolverParams,&
      NextFreeKeyword('Exported Variable', SolverParams), &
      "Magnetic Flux Density[Magnetic Flux Density re:3 Magnetic Flux Density im:3]" )
  END IF

  IF (GetLogical(SolverParams,'Calculate Electric field',Found)) THEN
    CALL ListAddString( SolverParams,&
      NextFreeKeyword('Exported Variable', SolverParams), &
      "Electric field[Electric field re:3 Electric field im:3]")
  END IF

  IF (GetLogical(SolverParams,'Calculate Magnetic Field Strength',Found)) THEN
    CALL ListAddString( SolverParams,&
      NextFreeKeyword('Exported Variable', SolverParams), &
      "Magnetic Field Strength[Magnetic Field Strength re:3 Magnetic Field Strength im:3]")
  END IF

  IF ( GetLogical( SolverParams, 'Calculate Poynting vector', Found ) ) THEN
    CALL ListAddString( SolverParams,&
      NextFreeKeyword('Exported Variable', SolverParams), &
      "Poynting vector[Poynting vector re:3 Poynting vector im:3]" )
  END IF

  IF ( GetLogical( SolverParams, 'Calculate Div of Poynting Vector', Found ) ) THEN
    CALL ListAddString( SolverParams,&
      NextFreeKeyword('Exported Variable', SolverParams), &
      "Div Poynting Vector[Div Poynting Vector re:1 Div Poynting Vector im:1]" )
    CALL ListAddString( SolverParams,&
      NextFreeKeyword('Exported Variable', SolverParams), &
      "Joule Heating[Joule Heating re:1 Joule Heating im:1]")
  END IF

!------------------------------------------------------------------------------
END SUBROUTINE VectorHelmholtzCalcFields_Init
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Calculate fields resulting from the edge element formulation
!> \ingroup Solvers
!------------------------------------------------------------------------------
 SUBROUTINE VectorHelmholtzCalcFields(Model,Solver,dt,Transient)
!------------------------------------------------------------------------------
   USE DefUtils
   USE VectorHelmholtzUtils

   IMPLICIT NONE
!------------------------------------------------------------------------------
   TYPE(Solver_t) :: Solver
   TYPE(Model_t) :: Model
   REAL(KIND=dp) :: dt
   LOGICAL :: Transient
!------------------------------------------------------------------------------
   REAL(KIND=dp), ALLOCATABLE :: WBasis(:,:), SOL(:,:), RotWBasis(:,:), Basis(:), &
       dBasisdx(:,:)
   REAL(KIND=dp) :: s,u,v,w,Norm
   REAL(KIND=dp) :: detJ, Omega, Energy, Energy_im
   ! REAL(KIND=dp) :: C_ip
   COMPLEX(KIND=dp) :: H(3), ExHc(3), PR_ip, divS, J_ip(3), &
       EdotJ, EF_ip(3), R_ip, B(3)

   TYPE(Variable_t), POINTER :: TargetVar, MFD, MFS, EF, PV, DIVPV, EW, ELPOT
   TYPE(Variable_t), POINTER :: EL_MFD, EL_MFS, EL_EF, EL_PV, EL_DIVPV, EL_EW

   INTEGER :: i,j,k,l,n,nd,np,p,q,fields,efields,nfields,vDOFs,ndofs
   INTEGER :: soln, EdgeBasisDegree

   TYPE(Solver_t), POINTER :: pSolver
   REAL(KIND=dp), POINTER :: xx(:), bb(:), TempVector(:), TempRHS(:)
   REAL(KIND=dp) :: hdotE_r, hdotE_i, mu0inv, eps0

   CHARACTER(LEN=MAX_NAME_LEN) :: Pname

   LOGICAL :: Found, stat, DoAve

   TYPE(GaussIntegrationPoints_t) :: IP
   TYPE(Nodes_t), SAVE :: Nodes
   TYPE(Element_t), POINTER :: Element

   INTEGER, ALLOCATABLE :: Pivot(:)

   REAL(KIND=dp), POINTER CONTIG :: Fsave(:)
   TYPE(Mesh_t), POINTER :: Mesh
   REAL(KIND=dp), ALLOCATABLE, TARGET :: Gforce(:,:), MASS(:,:), FORCE(:,:)

   LOGICAL :: PiolaVersion, ElementalFields, NodalFields
   LOGICAL :: UseGaussLaw, LorenzCondition, EigenAnalysis, WithPotential
   INTEGER :: NOFEigen, iEigen
   TYPE(ValueList_t), POINTER :: SolverParams
   TYPE(ValueHandle_t), SAVE :: EpsCoeff_h, CurrDens_h, MuCoeff_h
   ! TYPE(ValueHandle_t), SAVE :: CondCoeff_h
   CHARACTER(*), PARAMETER :: Caller = 'VectorHelmholtzCalcFields'

!-------------------------------------------------------------------------------------------

   CALL Info(Caller,'',Level=6 )
   CALL Info(Caller,'----------------------------------------------------------',Level=6 )
   CALL Info(Caller,'Computing derived fields for electromagnetic wave equation!',Level=4 )

   SolverParams => GetSolverParams()

   soln = ListGetInteger( SolverParams,'Primary Solver Index', Found)
   IF( soln == 0 ) THEN
     CALL Fatal(Caller,'We should know > Primary Solver Index <')
   END IF

   ! Pointer to primary solver
   pSolver => Model % Solvers(soln)

   Pname = ListGetString( SolverParams,'Potential Variable', Found )
   IF(Found ) THEN
     TargetVar => VariableGet( pSolver % Mesh % Variables, Pname )
   ELSE
     TargetVar => pSolver % Variable
     Pname = getVarName(pSolver % Variable)
   END IF

   CALL Info(Caller,'Name of potential variable: '//TRIM(pName),Level=10)

   ! Inherit the solution basis from the primary solver
   vDOFs = TargetVar % DOFs
   IF( vDofs /= 2 ) THEN
     CALL Fatal(Caller,'Primary variable should have 2 dofs: '//I2S(vDofs))
   END IF

   CALL EdgeElementStyle(pSolver % Values, PiolaVersion, BasisDegree = EdgeBasisDegree )
   IF (PiolaVersion) CALL Info(Caller,'Using Piola transformed finite elements',Level=5)

   UseGaussLaw = GetLogical(pSolver % Values, 'Use Gauss Law', Found)
   LorenzCondition = GetLogical(pSolver % Values, 'Lorenz Condition', Found)

   ! In the case of eigen analysis the fields are computed for each eigenmode in turn,
   ! with the angular frequency obtained from the eigenvalue. The derived fields are
   ! stored as complex eigenvectors of the field variables so that they can be saved
   ! similarly to the eigenmodes of the primary variable.
   EigenAnalysis = GetLogical(pSolver % Values, 'Eigen Analysis', Found)
   IF (EigenAnalysis) THEN
     NOFEigen = pSolver % NOFEigenValues
     IF (NOFEigen < 1 .OR. .NOT. ASSOCIATED(TargetVar % EigenVectors)) THEN
       CALL Fatal(Caller, 'No eigenvectors available for variable: '//TRIM(Pname))
     END IF
     ! The eigenvectors are expected to be complex-valued with one entry per a pair of
     ! real and imaginary components:
     IF (SIZE(TargetVar % EigenVectors,2) /= SIZE(TargetVar % Values)/2) THEN
       CALL Fatal(Caller, 'Unexpected size of eigenvectors for variable: '//TRIM(Pname))
     END IF
     CALL Info(Caller,'Computing fields for '//I2S(NOFEigen)//' eigenmodes',Level=7)
   ELSE
     NOFEigen = 1
     Omega = GetAngularFrequency(pSolver % Values)
   END IF

   Found = .FALSE.
   IF( ASSOCIATED( Model % Constants ) ) THEN
     mu0inv = GetConstReal( Model % Constants,  'Permeability of Vacuum', Found )
     IF(mu0inv /= 0) mu0inv = 1/mu0inv;
   END IF
   IF(.NOT. Found ) mu0inv = 1.0_dp / ( PI * 4.0d-7 )

   Found = .FALSE.
   IF( ASSOCIATED( Model % Constants ) ) THEN
     eps0 = GetConstReal ( Model % Constants, 'Permittivity of Vacuum', Found )
   END IF
   IF(.NOT. Found ) eps0 = 8.854187817d-12

   Mesh => GetMesh()

   MFD => VariableGet( Mesh % Variables, 'Magnetic Flux Density' )
   EL_MFD => VariableGet( Mesh % Variables, 'Magnetic Flux Density E' )

   MFS => VariableGet( Mesh % Variables, 'Magnetic Field Strength')
   EL_MFS => VariableGet( Mesh % Variables, 'Magnetic Field Strength E')

   EF => VariableGet( Mesh % Variables, 'Electric field')
   EL_EF => VariableGet( Mesh % Variables, 'Electric field E')

   PV => VariableGet( Mesh % Variables, 'Poynting vector')
   EL_PV => VariableGet( Mesh % Variables, 'Poynting vector E')

   DIVPV => VariableGet( Mesh % Variables, 'Div Poynting Vector')
   EL_DIVPV => VariableGet( Mesh % variables, 'Div Poynting Vector E')

   EW => VariableGet( Mesh % Variables, 'Joule Heating')
   EL_EW => VariableGet( Mesh % Variables, 'Joule Heating E')

   nfields = 0
   IF ( ASSOCIATED(MFD) ) nfields=nfields+3
   IF ( ASSOCIATED(MFS) ) nfields=nfields+3
   IF ( ASSOCIATED(EF)  ) nfields=nfields+3
   IF ( ASSOCIATED(PV) ) nfields=nfields+3
   IF ( ASSOCIATED(DIVPV) ) nfields=nfields+1
   IF ( ASSOCIATED(EW) ) nfields=nfields+1
   nfields = nfields*2  ! complex problem
   NodalFields = ( nfields > 0 )

   IF(NodalFields) THEN
     ALLOCATE(GForce(SIZE(Solver % Matrix % RHS),nfields)); Gforce=0._dp
   END IF

   efields = 0
   IF ( ASSOCIATED(EL_MFD) ) efields=efields+3
   IF ( ASSOCIATED(EL_MFS) ) efields=efields+3
   IF ( ASSOCIATED(EL_EF)  ) efields=efields+3
   IF ( ASSOCIATED(EL_PV) )  efields=efields+3
   IF ( ASSOCIATED(EL_DIVPV) ) efields=efields+1
   IF ( ASSOCIATED(EL_EW) ) efields=efields+1
   efields = efields*2 ! complex problem
   ElementalFields = ( efields > 0 )

   fields = MAX( efields, nfields )
   n = Mesh % MaxElementDOFs

   ALLOCATE( MASS(n,n), FORCE(n,fields), Pivot(n) )
   ALLOCATE( WBasis(n,3), SOL(2,n), RotWBasis(n,3), Basis(n), dBasisdx(n,3) )

   SOL = 0._dp
   Energy = 0._dp; Energy_im = 0._dp

   xx => TargetVar % Values

   hdotE_r = 0._dp
   hdotE_i = 0._dp

   ! This piece of code effectively does what keyword "Calculate Energy Norm" would but
   ! it treats the system complex valued.
   IF (GetLogical( SolverParams, 'Calculate Energy Functional', Found) .AND. EigenAnalysis) THEN
     CALL Warn(Caller, 'Energy functional is not computed in the case of eigen analysis')
   ELSE IF (GetLogical( SolverParams, 'Calculate Energy Functional', Found)) THEN
     IF( pSolver % Variable % dofs /= 2 ) THEN
       CALL Fatal(Caller,'Cannot compute energy norm if dofs not 2!')
     END IF

     bb => pSolver % Matrix % RHS
     ALLOCATE(TempVector(pSolver % Matrix % NumberOfRows))
     IF ( ParEnv % PEs > 1 ) THEN
       ALLOCATE(TempRHS(SIZE(bb)))
       TempRHS = bb
       CALL ParallelInitSolve( pSolver % Matrix, xx, TempRHS, Tempvector )
       CALL ParallelMatrixVector( pSolver % Matrix, xx, TempVector, .TRUE. )
     ELSE
       CALL MatrixVectorMultiply( pSolver % Matrix, xx, TempVector )
     END IF

     DO i = 1, size(xx,1)/2
       IF ( ParEnv % Pes>1 ) THEN
         IF ( pSolver % Matrix % ParMatrix % ParallelInfo % &
           NeighbourList(2*(i-1)+1) % Neighbours(1) /= ParEnv % MyPE ) CYCLE
       END IF
       hdotE_r = hdotE_r + xx(2*(i-1)+1) * Tempvector(2*(i-1)+1) - xx(2*(i-1)+2) * Tempvector(2*(i-1)+2)
       hdotE_i = hdotE_i + xx(2*(i-1)+1) * Tempvector(2*(i-1)+2) + xx(2*(i-1)+2) * Tempvector(2*(i-1)+1)
     END DO

     hdotE_r = ParallelReduction(hdotE_r)
     hdotE_i = ParallelReduction(hdotE_i)
     write (Message,*) 'Energy Functional value:', hdotE_r, hdotE_i
     CALL Info(Caller,Message)
     CALL ListAddConstReal(Model % Simulation, 'res: Energy Functional', hdotE_r)
     CALL ListAddConstReal(Model % Simulation, 'res: Energy Functional im', hdotE_i)

     DEALLOCATE(TempVector)
     IF ( ParEnv % PEs > 1 ) DEALLOCATE(TempRHS)
   END IF

   ! CALL ListInitElementKeyword( CondCoeff_h,'Material','Electric Conductivity')
   CALL ListInitElementKeyword( EpsCoeff_h,'Material','Relative Permittivity',InitIm=.TRUE.)
   CALL ListInitElementKeyword( MuCoeff_h,'Material','Relative Reluctivity',InitIm=.TRUE.)
   CALL ListInitElementKeyword( CurrDens_h,'Body Force','Current Density', InitIm=.TRUE.,InitVec3D=.TRUE.)

   ! Without eigen analysis this loop is taken just once
   EIGEN_MODES: DO iEigen = 1, NOFEigen

   IF (EigenAnalysis) THEN
     CALL SetEigenmodeFrequency()
     Energy = 0._dp; Energy_im = 0._dp
     IF (NodalFields) GForce = 0._dp
   END IF

   CALL DefaultInitialize()

   DO i = 1, GetNOFActive()
     Element => GetActiveElement(i)
     n = GetElementNOFNodes()
     ndofs = pSolver % Def_Dofs(GetElementFamily(Element),Element % BodyId,1)
     np = n*ndofs
     ! The first nodal DOF is the scalar potential V such that E = A - grad V, except
     ! in Kikuchi's mixed formulation where it is a Lagrange multiplier:
     WithPotential = ndofs == 2 .OR. (ndofs == 1 .AND. (UseGaussLaw .OR. LorenzCondition))
     IF (UseGaussLaw .OR. LorenzCondition) THEN
       IF (ndofs < 1) CALL Fatal(Caller, 'Nodal DOFs needed')
     END IF

     CALL CalcFieldsLocalAssembly()

     IF(NodalFields) THEN
       CALL DefaultUpdateEquations( MASS,FORCE(:,1))
       Fsave => Solver % Matrix % RHS
       DO l=1,fields
         Solver % Matrix % RHS => GForce(:,l)
         CALL DefaultUpdateForce(FORCE(:,l))
       END DO
       Solver % Matrix % RHS => Fsave
     END IF

     IF(ElementalFields) THEN
       nfields = 0
       CALL LUdecomp(MASS,n,pivot)
       CALL LocalSol(EL_MFD,  6, n, MASS, FORCE, pivot, nfields) ! 2*3 components
       CALL LocalSol(EL_MFS,  6, n, MASS, FORCE, pivot, nfields)
       CALL LocalSol(EL_EF,   6, n, MASS, FORCE, pivot, nfields)
       CALL LocalSol(EL_PV,   6, n, MASS, FORCE, pivot, nfields)
       CALL LocalSol(EL_DIVPV,2, n, MASS, FORCE, pivot, nfields)
       CALL LocalSol(EL_EW,   2, n, MASS, FORCE, pivot, nfields)
     END IF
   END DO

   Energy = ParallelReduction(Energy)
   Energy_im = ParallelReduction(Energy_im)

   ! Assembly of the face terms:
   !----------------------------

   DoAve = GetLogical( SolverParams,'Average Within Materials',Found)

   IF (GetLogical( SolverParams,'Discontinuous Galerkin',Found)) THEN
     IF (DoAve ) THEN
       FORCE = 0.0_dp
       CALL AddLocalFaceTerms( MASS, FORCE(:,1) )
     END IF
   END IF

   IF(NodalFields .OR. DoAve) THEN
     Fsave => NULL()
     IF(ASSOCIATED(Solver % Matrix)) Fsave => Solver % Matrix % RHS
     nfields = 0
     CALL GlobalSol(MFD,  6, Gforce, nfields, EL_MFD)
     CALL GlobalSol(MFS,  6, Gforce, nfields, EL_MFS)
     CALL GlobalSol(EF ,  6, Gforce, nfields, EL_EF)
     CALL GlobalSol(PV,   6, Gforce, nfields, EL_PV)
     CALL GlobalSol(DIVPV,2, Gforce, nfields, EL_DIVPV)
     CALL GlobalSol(EW,   2, Gforce, nfields, EL_EW)
     IF(ASSOCIATED(FSave)) Solver % Matrix % RHS => Fsave
   END IF

   WRITE(Message,*) '(Electro) Integral of Divergence of Poynting Vector: ', Energy, Energy_im
   CALL Info(Caller, Message )
   CALL ListAddConstReal(Model % Simulation,'res: Integral of Div Poynting Vector',Energy)
   CALL ListAddConstReal(Model % Simulation,'res: Integral of Div Poynting Vector im',Energy_im)

   IF (GetLogical(SolverParams,'Show Angular Frequency',Found)) THEN
     WRITE(Message,*) 'Angular Frequency: ', Omega
     CALL Info(Caller, Message )
     CALL ListAddConstReal(Model % Simulation,'res: Angular Frequency', Omega)
   END IF

   ELPOT => VariableGet( Mesh % Variables,'Electric Potential' )
   IF( ASSOCIATED( ElPot ) ) THEN
     CALL Info(Caller,'Calculating complex valued electric potential')
     IF(.NOT. ASSOCIATED(Solver % Matrix)) THEN
       CALL Fatal(Caller,'Solver % Matrix not associated!')
     END IF

     CALL DefaultInitialize()
     Fsave => Solver % Matrix % RHS

     IF(.NOT. ALLOCATED(GForce) ) THEN
       ALLOCATE(GForce(SIZE(Solver % Matrix % RHS),2))
     END IF
     Gforce = 0._dp

     DO i = 1, GetNOFActive()
       Element => GetActiveElement(i)
       n = GetElementNOFNodes()
       ndofs = pSolver % Def_Dofs(GetElementFamily(Element),Element % BodyId,1)
       np = n*ndofs
       WithPotential = ndofs == 2 .OR. (ndofs == 1 .AND. (UseGaussLaw .OR. LorenzCondition))

       CALL ElPotLocalAssembly()

       Solver % Matrix % rhs => GForce(:,1)
       CALL DefaultUpdateEquations( MASS,FORCE(:,1))

       Solver % Matrix % RHS => GForce(:,2)
       CALL DefaultUpdateForce(FORCE(:,2))
     END DO

     nfields = 0
     CALL GlobalSol(ElPot, 2, Gforce, nfields )
     Solver % Matrix % RHS => Fsave
   END IF

   IF (EigenAnalysis) THEN
     CALL StoreEigenmode(MFD)
     CALL StoreEigenmode(MFS)
     CALL StoreEigenmode(EF)
     CALL StoreEigenmode(PV)
     CALL StoreEigenmode(DIVPV)
     CALL StoreEigenmode(EW)
     CALL StoreEigenmode(EL_MFD)
     CALL StoreEigenmode(EL_MFS)
     CALL StoreEigenmode(EL_EF)
     CALL StoreEigenmode(EL_PV)
     CALL StoreEigenmode(EL_DIVPV)
     CALL StoreEigenmode(EL_EW)
     CALL StoreEigenmode(ELPOT)
   END IF

   END DO EIGEN_MODES

   IF(ALLOCATED(Gforce)) DEALLOCATE(Gforce)
   DEALLOCATE( MASS,FORCE,Pivot)

   CALL Info(Caller,'All done for now!',Level=20)


CONTAINS


!------------------------------------------------------------------------------
!> Set the angular frequency of the current eigenmode. The eigenproblem is
!> curl(mu^-1 curl E) = lambda eps E, so that lambda = omega^2.
!------------------------------------------------------------------------------
  SUBROUTINE SetEigenmodeFrequency()
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp) :: EigenValue
!------------------------------------------------------------------------------
    EigenValue = pSolver % Variable % EigenValues(iEigen)
    IF (REAL(EigenValue) > 0.0_dp) THEN
      Omega = SQRT(REAL(EigenValue))
    ELSE
      Omega = 0.0_dp
      CALL Warn(Caller, 'Eigenvalue '//I2S(iEigen)//' is not positive, magnetic fields are set to zero')
    END IF
    WRITE(Message,'(A,I0,A,ES12.5)') 'Computing fields for eigenmode ',iEigen,' with angular frequency: ',Omega
    CALL Info(Caller, Message, Level=6)
!------------------------------------------------------------------------------
  END SUBROUTINE SetEigenmodeFrequency
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Get the real and imaginary parts of the solution in the current element.
!> In the case of eigen analysis the current eigenmode is returned.
!------------------------------------------------------------------------------
  SUBROUTINE GetLocalMode()
!------------------------------------------------------------------------------
    IF (EigenAnalysis) THEN
      CALL GetScalarLocalEigenmode(SOL(1,:), Pname, USolver=pSolver, NoEigen=iEigen)
      CALL GetScalarLocalEigenmode(SOL(2,:), Pname, USolver=pSolver, NoEigen=iEigen, &
          ComplexPart=.TRUE.)
    ELSE
      CALL GetVectorLocalSolution(SOL,Pname,uSolver=pSolver)
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE GetLocalMode
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Copy the field computed for the current eigenmode to the eigenvectors of
!> the field variable. A field with 2*m components [re_1,...,re_m,im_1,...,im_m]
!> gets complex eigenvectors with m components, which is the convention used by
!> the eigenmode output of ElmerSolver. The scalar components of the real and
!> imaginary parts (such as "Electric field re 1") get real-valued eigenvectors
!> similarly to the components of the primary variable, as these are what the
!> vtu output writes.
!------------------------------------------------------------------------------
  SUBROUTINE StoreEigenmode(Var)
!------------------------------------------------------------------------------
    TYPE(Variable_t), POINTER :: Var
!------------------------------------------------------------------------------
    TYPE(Variable_t), POINTER :: CompVar
    CHARACTER(:), ALLOCATABLE :: BaseName, Suffix, PartName, CompName
    INTEGER :: k, l, m, nn, Part
!------------------------------------------------------------------------------
    IF (.NOT. ASSOCIATED(Var)) RETURN

    m = Var % DOFs / 2
    nn = SIZE(Var % Values) / Var % DOFs

    IF (.NOT. ASSOCIATED(Var % EigenVectors)) THEN
      ALLOCATE(Var % EigenValues(NOFEigen), Var % EigenVectors(NOFEigen, m*nn))
      Var % EigenValues = pSolver % Variable % EigenValues
      Var % EigenVectors = 0.0_dp
    END IF

    DO k=1,nn
      DO l=1,m
        Var % EigenVectors(iEigen,m*(k-1)+l) = CMPLX( Var % Values(2*m*(k-1)+l), &
            Var % Values(2*m*(k-1)+m+l), KIND=dp )
      END DO
    END DO

    ! The parts of an elemental field "X E" are named as "X re E" and "X im E"
    BaseName = TRIM(ComponentName(Var % Name))
    k = LEN(BaseName)
    Suffix = ''
    IF (Var % TYPE == Variable_on_nodes_on_elements .AND. k > 2) THEN
      IF (BaseName(k-1:k) == ' e') THEN
        BaseName = BaseName(1:k-2)
        Suffix = ' e'
      END IF
    END IF

    DO Part=1,2
      IF (Part == 1) THEN
        PartName = BaseName//' re'//Suffix
      ELSE
        PartName = BaseName//' im'//Suffix
      END IF

      DO l=1,m
        IF (m > 1) THEN
          CompName = ComponentName(PartName, l)
        ELSE
          CompName = PartName
        END IF
        CompVar => VariableGet(Mesh % Variables, CompName, ThisOnly=.TRUE.)
        IF (.NOT. ASSOCIATED(CompVar)) CYCLE

        IF (.NOT. ASSOCIATED(CompVar % EigenVectors)) THEN
          ALLOCATE(CompVar % EigenVectors(NOFEigen, nn))
          CompVar % EigenVectors = 0.0_dp
          CompVar % EigenValues => Var % EigenValues
        END IF
        IF (Part == 1) THEN
          CompVar % EigenVectors(iEigen,:) = REAL(Var % EigenVectors(iEigen,l::m))
        ELSE
          CompVar % EigenVectors(iEigen,:) = AIMAG(Var % EigenVectors(iEigen,l::m))
        END IF
      END DO
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE StoreEigenmode
!------------------------------------------------------------------------------


  SUBROUTINE CalcFieldsLocalAssembly()

    nd = GetElementNOFDOFs(uSolver=pSolver)
    CALL GetElementNodes( Nodes )
    CALL GetLocalMode()

    ! Calculate nodal fields:
    ! -----------------------
    IP = GaussPoints(Element, PReferenceElement=PiolaVersion, &
        EdgeBasisDegree = EdgeBasisDegree)

    MASS  = 0._dp
    FORCE = 0._dp

    ! Loop over Gaussian integration points
    !---------------------------------------
    DO j = 1,IP % n
      u = IP % U(j)
      v = IP % V(j)
      w = IP % W(j)

      stat = ElementInfo(Element,Nodes,u,v,w,detJ,Basis,dBasisdx, &
          EdgeBasis = Wbasis, RotBasis = RotWBasis, USolver = pSolver )

      IF (Omega > 0.0_dp) THEN
        B = CMPLX(MATMUL( SOL(2,np+1:nd), RotWBasis(1:nd-np,:) ) / (Omega), &
            MATMUL( SOL(1,np+1:nd), RotWBasis(1:nd-np,:)) / (-Omega), KIND=dp)
      ELSE
        ! An eigenmode without a positive eigenvalue has no well-defined frequency
        B = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
      END IF

      ! The conductivity as a tensor not implemented yet
      !C_ip = ListGetElementReal( CondCoeff_h, Basis, Element, Found, GaussPoint = j )

      J_ip = ListGetElementComplex3D( CurrDens_h, Basis, Element, Found, GaussPoint = j )

      R_ip = ListGetElementComplex( MuCoeff_h, Basis, Element, Found, GaussPoint = j )
      IF( .NOT. Found ) THEN
        R_ip = mu0inv
      ELSE
        R_ip = R_ip * mu0inv
      END IF
      H = R_ip*B

      PR_ip = ListGetElementComplex( EpsCoeff_h, Basis, Element, Found, GaussPoint = j )
      IF( Found ) THEN
        PR_ip = Eps0 * PR_ip
      ELSE
        PR_ip = Eps0
      END IF

      EF_ip=CMPLX(MATMUL(SOL(1,np+1:nd),WBasis(1:nd-np,:)), MATMUL(SOL(2,np+1:nd),WBasis(1:nd-np,:)),KIND=dp)
      IF (WithPotential) THEN
        DO k=1,3
          EF_ip(k) = EF_ip(k) - &
              CMPLX(SUM(SOL(1,1:np:ndofs)*dBasisdx(1:n,k)), SUM(SOL(2,1:np:ndofs)*dBasisdx(1:n,k)),KIND=dp)
        END DO
      END IF
      ExHc = ComplexCrossProduct(EF_ip, CONJG(H))

      EdotJ = SUM(EF_ip*CONJG(J_ip))
      divS = 0.5_dp*(im * Omega * (SUM(B*CONJG(H)) + SUM(EF_ip * CONJG(PR_ip * EF_ip))) - EdotJ)

      s = IP % s(j) * detJ

      Energy = Energy + REAL(divS)*s
      Energy_im = Energy_im + AIMAG(divS)*s
      DO p=1,n
        DO q=1,n
          MASS(p,q)=MASS(p,q)+s*Basis(p)*Basis(q)
        END DO
        k = 0
        IF (ASSOCIATED(MFD) .OR. ASSOCIATED(EL_MFD)) THEN
          FORCE(p,k+1:k+3) = FORCE(p,k+1:k+3)+s*REAL(B)*Basis(p)
          k = k+3
          FORCE(p,k+1:k+3) = FORCE(p,k+1:k+3)+s*AIMAG(B)*Basis(p)
          k = k+3
        END IF
        IF ( ASSOCIATED(MFS).OR.ASSOCIATED(EL_MFS)) THEN
          FORCE(p,k+1:k+3) = FORCE(p,k+1:k+3)+s*REAL(H)*Basis(p)
          k = k+3
          FORCE(p,k+1:k+3) = FORCE(p,k+1:k+3)+s*AIMAG(H)*Basis(p)
          k = k+3
        END IF
        IF ( ASSOCIATED(EF).OR.ASSOCIATED(EL_EF)) THEN
          FORCE(p,k+1:k+3) = FORCE(p,k+1:k+3)+s*REAL(EF_ip)*Basis(p)
          k = k+3
          FORCE(p,k+1:k+3) = FORCE(p,k+1:k+3)+s*AIMAG(EF_ip)*Basis(p)
          k = k+3
        END IF
        IF ( ASSOCIATED(PV).OR.ASSOCIATED(EL_PV)) THEN
          FORCE(p,k+1:k+3) = FORCE(p,k+1:k+3)+0.5_dp*s*REAL(ExHc)*Basis(p)
          k = k+3
          FORCE(p,k+1:k+3) = FORCE(p,k+1:k+3)+0.5_dp*s*AIMAG(ExHc)*Basis(p)
          k = k+3
        END IF
        IF ( ASSOCIATED(DIVPV) .OR. ASSOCIATED(EL_DIVPV)) THEN
          FORCE(p,k+1) = FORCE(p,k+1) + s*REAL(divS)*Basis(p)
          k=k+1
          FORCE(p,k+1) = FORCE(p,k+1) + s*AIMAG(divS)*Basis(p)
          k=k+1
          FORCE(p,k+1) = FORCE(p,k+1) + 0.5_dp*s*REAL(EdotJ)*Basis(p)
          k=k+1
          FORCE(p,k+1) = FORCE(p,k+1) + 0.5_dp*s*AIMAG(EdotJ)*Basis(p)
          k=k+1
        END IF

      END DO
    END DO

  END SUBROUTINE CalcFieldsLocalAssembly


  SUBROUTINE ElPotLocalAssembly()

    nd = GetElementNOFDOFs(uSolver=pSolver)
    CALL GetElementNodes( Nodes )
    CALL GetLocalMode()

    ! Calculate nodal fields:
    ! -----------------------
    IP = GaussPoints(Element, PReferenceElement=PiolaVersion, &
        EdgeBasisDegree = EdgeBasisDegree)

    MASS  = 0._dp
    FORCE = 0._dp

    ! Loop over Gaussian integration points
    !---------------------------------------
    DO j = 1,IP % n
      u = IP % U(j)
      v = IP % V(j)
      w = IP % W(j)

      stat = ElementInfo(Element,Nodes,u,v,w,detJ,Basis,dBasisdx, &
          EdgeBasis = Wbasis, RotBasis = RotWBasis, USolver = pSolver )

      EF_ip = CMPLX(MATMUL(SOL(1,np+1:nd),WBasis(1:nd-np,:)), MATMUL(SOL(2,np+1:nd),WBasis(1:nd-np,:)),KIND=dp)
      IF (WithPotential) THEN
        DO k=1,3
          EF_ip(k) = EF_ip(k) - &
              CMPLX(SUM(SOL(1,1:np:ndofs)*dBasisdx(1:n,k)), SUM(SOL(2,1:np:ndofs)*dBasisdx(1:n,k)),KIND=dp)
        END DO
      END IF

      s = IP % s(j) * detJ
      DO p=1,n
        DO q=1,n
          MASS(p,q) = MASS(p,q)+s * SUM(dBasisdx(p,:)*dBasisdx(q,:))
        END DO
        FORCE(p,1) = FORCE(p,1) + s * SUM(REAL(EF_ip(:)*dBasisdx(p,:)))
        FORCE(p,2) = FORCE(p,2) + s * SUM(AIMAG(EF_ip(:)*dBasisdx(p,:)))
      END DO
    END DO

  END SUBROUTINE ElPotLocalAssembly



!------------------------------------------------------------------------------
 SUBROUTINE GlobalSol(Var, m, b, dofs,EL_Var )
!------------------------------------------------------------------------------
   USE MeshBasics, ONLY : CalculateBodyAverage
   IMPLICIT NONE
   REAL(KIND=dp), TARGET CONTIG :: b(:,:)
   INTEGER :: m, dofs
   TYPE(Variable_t), POINTER :: Var
   TYPE(Variable_t), POINTER, OPTIONAL :: EL_Var
!------------------------------------------------------------------------------
   INTEGER :: i
!------------------------------------------------------------------------------

   IF(PRESENT(EL_Var)) THEN
     IF(ASSOCIATED(El_Var)) THEN
       El_Var % DgAveraged = .FALSE.
       IF( DoAve ) THEN
         CALL Info(Caller,'Averaging for field: '//TRIM(El_Var % Name),Level=10)
         CALL CalculateBodyAverage(Mesh, El_Var, .FALSE.)
       END IF
       IF(.NOT. (ASSOCIATED(var) .AND. NodalFields) ) THEN
         dofs = dofs+m
         RETURN
       END IF
     END IF
   END IF

   IF(.NOT. ASSOCIATED(Var) ) RETURN

   CALL Info('VectorHelmholtz','Solving for field: '//TRIM(Var % Name),Level=6)
   DO i=1,m
     dofs = dofs+1
     Solver % Matrix % RHS => b(:,dofs)
     Solver % Variable % Values=0
     Norm = DefaultSolve()
     var % Values(i::m) = Solver % Variable % Values
   END DO
!------------------------------------------------------------------------------
 END SUBROUTINE GlobalSol
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
 SUBROUTINE LocalSol(Var, m, n, A, b, pivot, dofs )
!------------------------------------------------------------------------------
   TYPE(Variable_t), POINTER :: Var
   INTEGER :: pivot(:), m,n,dofs
   REAL(KIND=dp) :: b(:,:), A(:,:)
!------------------------------------------------------------------------------
   INTEGER :: ind(n), i
   REAL(KIND=dp) :: x(n)
!------------------------------------------------------------------------------
   IF(.NOT. ASSOCIATED(var)) RETURN

   ind = Var % dofs*(Var % Perm(Element % DGIndexes(1:n))-1)
   DO i=1,m
      dofs = dofs+1
      x = b(1:n,dofs)
      CALL LUSolve(n,MASS,x,pivot)
      Var % Values(ind(1:n)+i) = x
   END DO
!------------------------------------------------------------------------------
 END SUBROUTINE LocalSol
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE AddLocalFaceTerms(STIFF,FORCE)
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: STIFF(:,:), FORCE(:)

     TYPE(Element_t),POINTER :: P1,P2,Face,Faces(:)
     INTEGER ::t,n,n1,n2,NumberOfFaces,dim

     dim = CoordinateSystemDimension()

     IF (dim==2) THEN
       Faces => Solver % Mesh % Edges
       NumberOfFaces = Solver % Mesh % NumberOfEdges
     ELSE
       Faces => Solver % Mesh % Faces
       NumberOfFaces = Solver % Mesh % NumberOfFaces
     END IF

     DO t=1,NumberOfFaces
       Face => Faces(t)
       IF ( .NOT. ActiveBoundaryElement(Face) ) CYCLE

       P1 => Face % BoundaryInfo % Left
       P2 => Face % BoundaryInfo % Right
       IF ( ASSOCIATED(P2) .AND. ASSOCIATED(P1) ) THEN
          IF(.NOT.ASSOCIATED(GetMaterial(P1),GetMaterial(P2))) CYCLE

          n  = GetElementNOFNodes(Face)
          n1 = GetElementNOFNodes(P1)
          n2 = GetElementNOFNodes(P2)

          CALL LocalJumps( STIFF,Face,n,P1,n1,P2,n2)
          CALL DefaultUpdateEquations( STIFF, FORCE, Face )
       END IF
     END DO
!------------------------------------------------------------------------------
  END SUBROUTINE AddLocalFaceTerms
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
    SUBROUTINE LocalJumps( STIFF,Face,n,P1,n1,P2,n2)
!------------------------------------------------------------------------------
      IMPLICIT NONE
      REAL(KIND=dp) :: STIFF(:,:)
      INTEGER :: n,n1,n2
      TYPE(Element_t), TARGET :: Face, P1, P2
!------------------------------------------------------------------------------
      REAL(KIND=dp) :: FaceBasis(n), P1Basis(n1), P2Basis(n2)
      REAL(KIND=dp) :: Jump(n1+n2), detJ, U, V, W, S
      LOGICAL :: Stat
      INTEGER ::  p, q, t
      TYPE(GaussIntegrationPoints_t) :: IntegStuff

      TYPE(Nodes_t) :: FaceNodes, P1Nodes, P2Nodes
      SAVE FaceNodes, P1Nodes, P2Nodes
!------------------------------------------------------------------------------
      STIFF = 0._dp

      CALL GetElementNodes(FaceNodes, Face)
      CALL GetElementNodes(P1Nodes, P1)
      CALL GetElementNodes(P2Nodes, P2)
!------------------------------------------------------------------------------
!     Numerical integration over the edge
!------------------------------------------------------------------------------
      IntegStuff = GaussPoints( Face )

      DO t=1,IntegStuff % n
        U = IntegStuff % u(t)
        V = IntegStuff % v(t)
        W = IntegStuff % w(t)
        S = IntegStuff % s(t)

        ! Basis function values & derivatives at the integration point:
        !--------------------------------------------------------------
        stat = ElementInfo(Face, FaceNodes, U, V, W, detJ, FaceBasis)

        S = S * detJ

        ! Find basis functions for the parent elements:
        ! ---------------------------------------------
        CALL GetParentUVW(Face, n, P1, n1, U, V, W, FaceBasis)
        stat = ElementInfo(P1, P1Nodes, U, V, W, detJ, P1Basis)

        CALL GetParentUVW(Face, n, P2, n2, U, V, W, FaceBasis)
        stat = ElementInfo(P2, P2Nodes, U, V, W, detJ, P2Basis)

        ! Integrate jump terms:
        ! ---------------------
        Jump(1:n1) = P1Basis(1:n1)
        Jump(n1+1:n1+n2) = -P2Basis(1:n2)

        DO p=1,n1+n2
          DO q=1,n1+n2
            STIFF(p,q) = STIFF(p,q) + s * Jump(q)*Jump(p)
          END DO
        END DO
      END DO
!------------------------------------------------------------------------------
    END SUBROUTINE LocalJumps
!------------------------------------------------------------------------------

!------------------------------------------------------------------------
END SUBROUTINE VectorHelmholtzCalcFields
!------------------------------------------------------------------------


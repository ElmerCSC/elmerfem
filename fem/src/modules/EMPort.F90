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
! *  Module for computing eigen modes from a special wave equation model
! *
! *             curl (nu curl E) - w^2 eps E + nu grad P_z = lambda * E,
! *                                - div (eps E) - eps P_z = 0
! *
! *  in a 2-D region corresponding to an electromagnetic port. Here P_z and
! *  the component of the electric field corresponding to the perpendicular
! *  direction to the plane are related in terms of the eigenvalue lambda
! *  by the equation P_z = sqrt(lambda) E_z
! *
! *  This has been modified to be able to deal with multiple ports within the
! *  same solver, and to combine them into one single field.
! *
! *  Authors: Mika Malinen & Peter Råback
! *  Email:   mika.malinen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Created: Sep 9, 2024
! *
! *****************************************************************************/


!------------------------------------------------------------------------------
!> Initialization of the primary solver
!> \ingroup Solvers
!------------------------------------------------------------------------------
SUBROUTINE EMPortSolver_Init0(Model, Solver, dt, Transient)
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  INTEGER :: i,j,soln
  TYPE(ValueList_t), POINTER :: Params, BC, PrimaryParams
  LOGICAL :: Found, PiolaVersion, SecondFamily, SecondOrder
  LOGICAL :: UseV, Ground, UnitVoltage
  REAL(KIND=dp) :: c
  CHARACTER(:), ALLOCATABLE :: sname, ndef
  CHARACTER(*), PARAMETER :: Caller = 'EMPortSolver_Init0'

  Params => GetSolverParams()

  UseV = GetLogical(Params, 'Use Potential', Found)

  CALL ListAddNewLogical(Params, 'Linear System Complex', .TRUE.)
  CALL ListAddNewInteger(Params, 'Variable DOFs', 2)
  CALL ListAddNewLogical(Params, 'Eigen Analysis', .TRUE.)
  CALL ListAddNewInteger(Params, 'Nonlinear System Max Iterations', 1)

  soln = ListGetInteger( Params,'Primary Solver index', Found )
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
  IF(soln > 0) THEN
    CALL Info(Caller,'Copying edge element definitions from primary solver '//I2S(soln),Level=8)
    PrimaryParams => Model % Solvers(soln) % Values
    CALL ListCompareAndCopy(PrimaryParams, Params,'Use Piola Transform')
    CALL ListCompareAndCopy(PrimaryParams, Params,'Quadratic Approximation')
    CALL ListCompareAndCopy(PrimaryParams, Params,'Second Kind Basis')
    CALL ListCompareAndCopy(PrimaryParams, Params,'Gradient Basis Functions')
  END IF

  IF (.NOT. ListCheckPresent(Params, "Element") ) THEN
    CALL EdgeElementStyle(Params, PiolaVersion, SecondFamily, SecondOrder, Check = .TRUE.)

    ! The scalar variable must be approximated by the Lagrange basis of degree k+1 when
    ! the vector field is approximated by the Nedelec element NED2_k of the second family.
    ! Otherwise the variational formulation does not control all gradient fields
    ! and spurious eigenvalues are obtained. Presently the case NED2_1 is supported by using
    ! a background mesh of 6-node triangles and/or 8-node quadrilaterals (in the case of
    ! quadrilaterals the gradients of the 8-node serendipity basis span the gradient
    ! subspace of the lowest-order edge element of the second kind).
    IF (SecondFamily .AND. SecondOrder) THEN
      CALL Warn(Caller, 'The formulation for Second Kind Basis of degree 2 is not well-posed')
    END IF

    ! The formulation in terms of potentials has two nodal fields, otherwise one nodal
    ! approximation is employed. The DOFs for the H(curl) part are the same in both cases.
    IF (UseV) THEN
      ndef = "n:2"
    ELSE
      ndef = "n:1"
    END IF

    ! Share the DOFs definition with the vector Helmholtz model so that the solution might be
    ! utilized by the vector Helmholtz model:
    IF (SecondOrder) THEN
      IF (SecondFamily) THEN
        sname = ndef//" e:3 -tri b:3 -tri_face b:3"
      ELSE
        sname = ndef//" e:2 -tri b:2 -quad b:4 -brick b:6 -pyramid b:3 -prism b:2 -quad_face b:4 -tri_face b:2"
      END IF
    ELSE IF( SecondFamily ) THEN
      ! A background mesh of 6-node triangles or 8-node quads is needed to have
      ! quadratic nodal DOFs
      sname = ndef//" e:2"
    ELSE IF (PiolaVersion) THEN
      sname = ndef//" e:1 -quad_face b:2 -quad b:2 -brick b:3"
    ELSE
      sname = ndef//" e:1"
    END IF
    CALL Info(Caller, 'Setting element type: '//TRIM(sname), Level=5)
    CALL ListAddString(Params, "Element", TRIM(sname) )
  END IF

  ! Set the port field to zero at BCs which are defined as port ground
  DO i = 1,Model % NumberOfBCs
    BC => Model % BCs(i) % Values
    Ground = ListGetLogical(BC, "Port Ground", Found)
    UnitVoltage = ListGetLogical(BC, "Unit Voltage", Found)
    IF (Ground .OR. UnitVoltage) THEN
      IF (Ground) THEN
        CALL Info(Caller,'Enforcing zero tangential electric field where "Port Ground" is True',Level=10)
        IF (UseV) THEN
          CALL Info(Caller,'Enforcing zero scalar potential where "Port Ground" is True',Level=10)
          c = 0.0_dp
        END IF
      ELSE
        CALL Info(Caller,'Enforcing zero tangential electric field where "Unit Voltage" is True',Level=10)
        CALL Info(Caller,'Enforcing unit scalar potential where "Unit Voltage" is True',Level=10)
        c = 1.0_dp
      END IF

      IF (UseV) THEN
        CALL ListAddConstReal(BC, 'Eport re {n} 1', 0.0_dp)
        CALL ListAddConstReal(BC, 'Eport re {n} 2', c)
        CALL ListAddConstReal(BC, 'Eport im {n} 1', 0.0_dp)
        CALL ListAddConstReal(BC, 'Eport im {n} 2', 0.0_dp)
      ELSE
        CALL ListAddConstReal(BC, 'Eport re', 0.0_dp)
        CALL ListAddConstReal(BC, 'Eport im', 0.0_dp)
      END IF
      CALL ListAddConstReal(BC, 'Eport re {e}', 0.0_dp)
      CALL ListAddConstReal(BC, 'Eport im {e}', 0.0_dp)
    END IF
  END DO

  CALL ListAddNewString(Params, 'Variable', 'Eport[Eport re:1 Eport im:1]')
  CALL ListAddLogical(Params, 'Linear System refactorize', .TRUE.)

  ! Skip change computation since we want to store the Norm and there is
  ! nothing really changing.
  CALL ListAddNewLogical( Params,'Skip Compute Nonlinear Change',.TRUE.)
  CALL ListAddNewLogical( Params,'Skip Compute Steady State Change',.TRUE.)
  CALL ListAddNewLogical( Params,'Variable Output',.FALSE.)
  CALL ListAddNewLogical( Params,'post: Skip Compute Nonlinear Change',.TRUE.)
  CALL ListAddNewLogical( Params,'post: Linear System Complex',.FALSE.)
  CALL ListAddNewLogical( Params,'post: Variable Output',.FALSE.)

  CALL Info(Caller, 'Setting default sorting and normalization for eigenmodes!', Level=7)
  CALL ListAddNewString( Params,'Eigen System Sorting','smallest real part')
  CALL ListAddNewLogical( Params,'Eigenvector Normalization by Power',.TRUE.)
  IF (.NOT. ListCheckPresent(Params, 'Eigen System Shift')) &
      CALL ListAddNewLogical( Params,'Eigen System Shift Automatic',.TRUE.)

  CALL ListAddNewLogical(Params, 'Linear System Nullify Guess', .TRUE.)
!-----------------------------------------------------------------------------
END SUBROUTINE EMPortSolver_Init0
!-----------------------------------------------------------------------------

!-----------------------------------------------------------------------------
!> A special solver for finding a propagation parameter as an eigenvalue
!------------------------------------------------------------------------------
SUBROUTINE EMPortSolver(Model, Solver, dt, Transient)
!------------------------------------------------------------------------------
  USE DefUtils
  USE CoordinateSystems, ONLY : CoordinateSystemDimension
  USE GeneralUtils, ONLY : ComplexVariableValues
  USE LinearAlgebra, ONLY : ComplexInvertMatrix
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t), TARGET :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
! Local variables
!------------------------------------------------------------------------------
  TYPE(Solver_t), POINTER :: SolverPtr
  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(ValueList_t), POINTER :: Params, BC
  TYPE(Element_t), POINTER :: Element
  LOGICAL :: PiolaVersion, SecondFamily, EigenProblem, CalculateNodal, Found, MeActive
  LOGICAL :: Output_Z, UseV
  INTEGER :: DOFs, EdgeBasisDegree, QuadDegree, Active, i, j, k, l, t, m, n, nd, &
      EFamily, MaxPort, PortInd, t1, t2, ModeIndex, Ierr, nev, ncl
  COMPLEX(KIND=dp), PARAMETER :: im = (0._dp,1._dp)
  COMPLEX(KIND=dp) :: Beta
  COMPLEX(KIND=dp), POINTER :: SaveEigenVectors(:,:)
  COMPLEX(KIND=dp), POINTER :: cValues(:)
  COMPLEX(KIND=dp), ALLOCATABLE :: OrigVecs(:,:), Gram(:,:), GramInv(:,:), Coeff(:)
  INTEGER, ALLOCATABLE :: Cluster(:)
  LOGICAL, ALLOCATABLE :: Handled(:)
  REAL(KIND=dp) :: mu0inv, eps0, omega, maxeps, maxmu, betalim, Norm, BetaSum, ClusterTol
  COMPLEX(KIND=dp) :: E2, Power

  TYPE(Variable_t), POINTER :: EMVar
  INTEGER, ALLOCATABLE :: SavePerm(:)
  CHARACTER(*), PARAMETER :: Caller = 'EMPortSolver'

  ! The parallel state given to this solver: when some partitions have no elements of
  ! the port model, they do not call this solver at all, so that all the collective
  ! operations here must be over ParentComm instead of ELMER_COMM_WORLD. PortComm is
  ! the communicator of the partitions which take part in the solution of a single port.
  INTEGER :: ParentComm, ParentOutputPE, PortComm
  LOGICAL :: HasPortComm
  LOGICAL, ALLOCATABLE :: ParentActive(:)

  ! Let contained routines use the same handles for material parameters:
  TYPE(ValueHandle_t), SAVE :: EpsCoeff_h, NuCoeff_h

  SAVE :: SavePerm, SaveEigenVectors
!------------------------------------------------------------------------------


  CALL Info(Caller,'',Level=6)
  CALL Info(Caller,'-----------------------------------------------------',Level=6)
  CALL Info(Caller,'Solving electromagnetic port equations over a surface',Level=4)
  CALL Info(Caller,'-----------------------------------------------------',Level=6)

  CALL ListInitElementKeyword(NuCoeff_h, 'Material', 'Relative Reluctivity', InitIm=.TRUE.)
  CALL ListInitElementKeyword(EpsCoeff_h, 'Material', 'Relative Permittivity', InitIm=.TRUE.)

  SolverPtr => Solver
  Mesh => GetMesh()
  Params => GetSolverParams()

  HasPortComm = .FALSE.
  IF (ParEnv % PEs > 1) THEN
    ParentComm = ParEnv % ActiveComm
    ParentOutputPE = OutputPE
    ALLOCATE(ParentActive(ParEnv % PEs))
    IF (ASSOCIATED(ParEnv % Active)) THEN
      ParentActive = ParEnv % Active
    ELSE
      ParentActive = .TRUE.
    END IF
  END IF

  IF ( CurrentCoordinateSystem() /= Cartesian ) THEN
    CALL Fatal(Caller,'Implemented only for Cartesian problems!')
  END IF

  DOFs = Solver % Variable % Dofs
  IF (DOFs /= 2) THEN
    CALL Fatal(Caller, 'Complex field, specify two DOFs instead of '//I2S(DOFs))
  END IF

  UseV = GetLogical(Params, 'Use Potential', Found)

  MaxPort = 0
  BetaSum = 0.0_dp
  DO i = 1,Model % NumberOfBCs
    BC => Model % BCs(i) % Values
    j = ListGetInteger( BC,"Port Index", Found )
    IF(.NOT. Found ) THEN
      IF(ListGetString( BC,'Port Type',Found) == 'eigenmode' ) THEN
        j = ListGetInteger( BC,"Constraint Mode", Found )
        IF(j>0) CALL ListAddInteger( BC,"Port Index", j)
      END IF
    END IF
    IF( j > 0 ) THEN
      ! We add the labels so that we can use the CreateMatrix to include several ports.
      CALL ListAddLogical( Model % BCs(i) % Values,"Port Label "//I2S(j),.TRUE.)
      MaxPort = MAX(MaxPort,j)
    END IF
  END DO

  EMVar => Solver % Variable
  IF( MaxPort > 1) THEN
    CALL Info(Caller,'Creating separate matrices for each of '//I2S(MaxPort)//' ports!', Level=5)
    ! We cannot really use the original matrix that solves all ports together.
    CALL FreeMatrix(Solver % Matrix)
    Solver % Matrix => Null()

    ! Let's store the original permutation vector.
    ALLOCATE( SavePerm(SIZE(EMVar % Perm)))
    SavePerm = EMVar % Perm

    ! Allocate a collector for the several BCs
    n = SIZE(EMVar % EigenVectors,1)
    m = SIZE(EMVar % EigenVectors,2)
    ALLOCATE(SaveEigenVectors(n,m))
    SaveEigenVectors = 0.0_dp
  END IF

  CALL EdgeElementStyle(Params, PiolaVersion, SecondFamily, BasisDegree = EdgeBasisDegree )

  ! The scalar variable of NED2_1 approximation is quadratic, so the products of
  ! nodal basis functions need a quadrature for integrands of degree 4
  QuadDegree = EdgeBasisDegree
  IF (SecondFamily .AND. EdgeBasisDegree == 1) QuadDegree = 2

  EigenProblem = EigenOrHarmonicAnalysis(Solver)

  CALL DefaultStart()
  CALL InitStuff()

  maxmu = 0.0_dp
  maxeps = 0.0_dp

  Active = GetNOFActive(Solver)

  PORTWISE_SOLUTION: DO PortInd=1,MAX(MaxPort,1)
    CALL Info(Caller,'Solving for port: '//I2S(PortInd),Level=10)
    IF( MaxPort > 1 ) THEN
      EMVar % Perm = 0
      Solver % Matrix => CreateMatrix( Model, Solver, Solver % Mesh, EMVar % Perm, &
          EMVar % Dofs, MATRIX_CRS, .FALSE.,"Port Label "//I2S(PortInd), &
          GlobalBubbles = Solver % GlobalBubbles, BcMode = .TRUE.)

      IF(ParEnv % PEs > 1 ) THEN
        MeActive = .FALSE.
        IF(ASSOCIATED(Solver % Matrix)) THEN
          MeActive = ( Solver % Matrix % NumberOfRows > 0 )
        END IF

        IF ( MeActive ) THEN
          ALLOCATE(Solver % Matrix % MassValues(SIZE(Solver % Matrix % Values)))
          Solver % Matrix % MassValues = 0
        END IF

        CALL ParallelActiveSubset(MeActive)

        IF(.NOT. MeActive) THEN
           !CALL MPI_BARRIER(ELMER_COMM_WORLD, ierr)
           CYCLE
        END IF
      END IF

      n = MAXVAL(EMVar % Perm) * EMVar % Dofs
      ALLOCATE(Solver % Matrix % rhs(n))
      Solver % Matrix % rhs = 0.0_dp
    END IF

    CALL DefaultInitialize()

    maxmu = 0.0_dp
    maxeps = 0.0_dp

    IF(MaxPort==0) THEN
      ModeIndex = ListGetInteger(Params, 'Eigenfunction Index', Found, DefValue = 1)
    END IF

    DO t=1,Active
      Element => GetActiveElement(t,Solver)

      ! When we have several ports, then assemble only the correct one.
      IF(MaxPort>0) THEN
        BC => GetBC(Element)
        IF(ListGetInteger(BC,'Port Index',Found ) /= PortInd) CYCLE
        ModeIndex = ListGetInteger(BC, 'Eigenfunction Index', Found, DefValue = 1)
      END IF

      EFamily = GetElementFamily(Element)
      IF (EFamily > 4) CYCLE

      n  = GetElementNOFNodes(Element)
      nd = GetElementNOFDOFs(Element)

      IF (SecondFamily .AND. EdgeBasisDegree == 1) THEN
        SELECT CASE(EFamily)
        CASE(3)
          IF (n /= 6) CALL Fatal(Caller, &
              'Second Kind Basis needs a background mesh of 6-node triangles')
        CASE(4)
          IF (n /= 8) CALL Fatal(Caller, &
              'Second Kind Basis needs a background mesh of 8-node quadrilaterals')
        CASE DEFAULT
          CALL Fatal(Caller, 'Second Kind Basis needs a background mesh of triangles or quadrilaterals')
        END SELECT
      ELSE IF (EdgeBasisDegree == 1) THEN
        IF (n /= EFamily) CALL Fatal(Caller, 'A background mesh must have linear elements!')
      ELSE
        SELECT CASE(EFamily)
        CASE(3)
          IF (n < 6) CALL Fatal(Caller, 'A background mesh needs 6-node triangles')
        CASE(4)
          IF (n < 9) CALL Fatal(Caller, 'A background mesh needs 9-node quads')
        END SELECT
      END IF

      IF (UseV) THEN
        CALL LocalMatrix_With_Potentials(Element, n, nd)
      ELSE
        CALL LocalMatrix(Element, n, nd)
      END IF
    END DO

    CALL DefaultFinishBulkAssembly()

    CALL DefaultFinishAssembly()
    CALL DefaultDirichletBCs()

    IF(ListGetLogical( Params,'Eigen System Shift Automatic',Found ) ) THEN
      maxeps = ParallelReduction(maxeps, 2)
      maxmu = ParallelReduction(maxmu, 2)

      betalim = Omega * SQRT(maxeps*maxmu)
      ! All eigenvalues lambda corresponding to propagating modes satisfy lambda > -betalim^2.
      ! Here the shift is placed somewhat beyond -betalim**2, since with the shift paramemeter
      ! sigma = -betalim**2 the diagonal entries of A - sigma*M vanish for gradient basis
      ! functions within the region where eps is maximal, which spoils the diagonal scaling applied
      ! in the eigen solution.
      CALL ListAddConstReal( Params,'Eigen System Shift', -1.1_dp * betalim**2 )
      WRITE(Message,'(A,ES15.6)') 'Eigen System Shift set to ', -1.1_dp * betalim**2
      CALL Info(Caller, Message, Level=7)
    END IF

    ! Solve the eigenmodes

    Norm = DefaultSolve()

    Beta = SQRT(-Solver % Variable % EigenValues(ModeIndex))
    WRITE(Message,'(A,2ES15.6)') 'Propagation constant beta: ',REAL(Beta),AIMAG(Beta)
    CALL Info(Caller,Message,Level=5)
    CALL ListAddConstReal( Model % Simulation,'res: Port Beta '//I2S(PortInd),REAL(Beta))

    ! Use the sum of all propagation constants as a reference value for consistency
    BetaSum = BetaSum + REAL(Beta)

    ! Assign the propagation constant to all BCs associated with this port.
    DO i = 1,Model % NumberOfBCs
      BC => Model % BCs(i) % Values
      IF(ListGetString( BC,'Port Type',Found) == 'eigenmode' ) THEN
        j = ListGetInteger( BC,"Port Index", Found )
        IF(j==PortInd .OR. MaxPort == 0) THEN
          CALL ListAddConstReal( BC,'Port Beta',REAL(Beta))
          CALL ListAddConstReal( BC,'Port Beta Im',AIMAG(Beta))
        END IF
      END IF
      j = ListGetInteger( BC,"Port Beta Parent", Found )
      IF(Found .AND. j==PortInd) THEN
        CALL ListAddConstReal( BC,'Port Beta',REAL(Beta))
        CALL ListAddConstReal( BC,'Port Beta Im',AIMAG(Beta))
      END IF
    END DO

    ! Integrations to normalize the eigenvector of special interest:
    !
    IF (ListGetLogical(Params, 'Eigenvector Normalization by Power', Found)) THEN

      Power = CMPLX(0.0_dp, 0.0_dp, KIND=dp)

      DO t=1,Active
        Element => GetActiveElement(t,Solver)
        EFamily = GetElementFamily(Element)
        IF (EFamily > 4) CYCLE

        IF (CoordinateSystemDimension() == 2) THEN
          CONTINUE
        ELSE
          ! If we have several ports, then handle the correct one.
          IF (MaxPort>0) THEN
            BC => GetBC(Element)
            IF (ListGetInteger(BC,'Port Index',Found ) /= PortInd) CYCLE
          END IF
        END IF

        n  = GetElementNOFNodes(Element)
        nd = GetElementNOFDOFs(Element)

        CALL CalculatePortPower(Element, n, nd, ModeIndex, Beta, Power)
      END DO

      Power = ParallelReduction(Power)

      WRITE(Message,'(A,2ES15.6)') 'Scaling by (average) port power: ', 0.5_dp*REAL(Power)
      CALL Info(Caller, Message, Level=5)

      Solver % Variable % EigenVectors(ModeIndex,:) = Solver % Variable % EigenVectors(ModeIndex,:)/ &
          CMPLX(SQRT(REAL(Power)/2.0_dp), 0.0_dp, KIND=dp)
    END IF

    ! The standard eigenmodes always satisfy homogeneous BCs. Solving a nonhomogeneous
    ! problem needs an additional step.
    !
    i = ListGetInteger(Params, 'Number of Nonhomogeneous Modes', Found, &
        maxv = SIZE(Solver % Variable % EigenValues))
    IF (i > 0) THEN
      CALL Info(Caller, 'Creating solutions which satisfy nonhomogeneous BCs', Level=5)
      CALL ListAddLogical(Params, 'Eigen Analysis', .FALSE.)

      ! Eigenvalues which agree within the following relative tolerance are treated as a cluster
      ! (a repeated eigenvalue up to a discretization error):
      ClusterTol = ListGetConstReal(Params, 'Eigenvalue Cluster Tolerance', Found, DefValue = 1.0d-3)

      nev = SIZE(Solver % Variable % EigenValues)
      m = Solver % Matrix % NumberOfRows/2

      ! The eigenvectors are overwritten below, so save the homogeneous modes:
      ALLOCATE(OrigVecs(nev,m), Cluster(nev), Handled(nev), Coeff(nev), Gram(nev+1,nev+1))
      OrigVecs(1:nev,1:m) = Solver % Variable % EigenVectors(1:nev,1:m)
      Handled = .FALSE.

      DO j=1,i
        CALL Info(Caller, 'Generating a particular solution associated with the mode '//I2S(j), Level=5)

        ! Identify the indices k of the eigenvectors which are associated with the same eigenvalue:
        ncl = 0
        DO k=1,nev
          IF (ABS(Solver % Variable % EigenValues(k) - Solver % Variable % EigenValues(j)) <= &
              ClusterTol * ABS(Solver % Variable % EigenValues(j))) THEN
            ncl = ncl + 1
            Cluster(ncl) = k
          END IF
        END DO

        ! The particular solution related to a cluster is the same for all its members.
        ! If it has already been obtained, keep this mode homogeneous.
        IF (ANY(Handled(Cluster(1:ncl)))) THEN
          CALL Info(Caller, 'Mode '//I2S(j)//' belongs to an eigenvalue cluster already handled, '//&
              'keeping it homogeneous', Level=5)
          CYCLE
        END IF

        IF (ncl > 1) CALL Info(Caller, 'The eigenvalue cluster of mode '//I2S(j)//' has size '//I2S(ncl), Level=5)
        IF (Cluster(ncl) == nev) CALL Warn(Caller, 'The eigenvalue cluster of mode '//I2S(j)//&
            ' may be incomplete: increase Eigen System Values')

        Solver % Matrix % Values = Solver % Matrix % Values - &
            Solver % Variable % EigenValues(j) * Solver % Matrix % MassValues

        Solver % Variable % Values = 0.0_dp
        Norm = DefaultSolve()

        cValues => ComplexVariableValues( Solver % Variable )

        ! The particular solution is determined only up to a field in the span of the eigenfunctions
        ! associated with the cluster. Obtain uniqueness by making the particular solution orthogonal to
        ! this span with respect to the Nu-weighted L2 inner product of the vector fields expressed 
        ! in terms of the edge basis functions, i.e. the inner product corresponds to that associated
        ! with the (1,1)-block of the mass matrix. This inner product does not depend on the mesh in
        ! the way the Euclidean product of discrete solution vectors does. The Gram matrix of the cluster
        ! eigenfunctions is generated in Gram(1:ncl,1:ncl) and their inner products with the current
        ! particular solution given by the linear solver in Gram(1:ncl,ncl+1).
        
        Gram = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
        DO t=1,Active
          Element => GetActiveElement(t,Solver)
          EFamily = GetElementFamily(Element)
          IF (EFamily > 4) CYCLE

          IF (CoordinateSystemDimension() /= 2 .AND. MaxPort>0) THEN
            BC => GetBC(Element)
            IF (ListGetInteger(BC,'Port Index',Found ) /= PortInd) CYCLE
          END IF

          n  = GetElementNOFNodes(Element)
          nd = GetElementNOFDOFs(Element)

          CALL EigenfieldInnerProducts(Element, n, nd, ncl, Cluster, OrigVecs, cValues, Gram)
        END DO

        DO k=1,ncl
          DO l=1,ncl+1
            Gram(k,l) = ParallelReduction(Gram(k,l))
          END DO
        END DO

        ALLOCATE(GramInv(ncl,ncl))
        GramInv(1:ncl,1:ncl) = Gram(1:ncl,1:ncl)
        CALL ComplexInvertMatrix(GramInv, ncl)
        Coeff(1:ncl) = MATMUL(GramInv(1:ncl,1:ncl), Gram(1:ncl,ncl+1))
        DEALLOCATE(GramInv)

        DO k=1,ncl
          WRITE(Message,'(A,I0,A,2ES15.6)') 'Component along homogeneous mode ', Cluster(k), &
              ' removed: ', REAL(Coeff(k)), AIMAG(Coeff(k))
          CALL Info(Caller, Message, Level=7)
        END DO

        ! Overwrite the standard eigenvector by inserting the particular solution which is
        ! orthogonal to the eigenfunctions associated with the cluster:
        Solver % Variable % EigenVectors(j,1:m) = cValues(1:m)
        DO k=1,ncl
          Solver % Variable % EigenVectors(j,1:m) = Solver % Variable % EigenVectors(j,1:m) - &
              Coeff(k) * OrigVecs(Cluster(k),1:m)
        END DO
        Handled(j) = .TRUE.

        Solver % Matrix % Values = Solver % Matrix % Values + &
            Solver % Variable % EigenValues(j) * Solver % Matrix % MassValues
      END DO

      DEALLOCATE(OrigVecs, Cluster, Handled, Coeff, Gram)
      CALL ListAddLogical(Params, 'Eigen Analysis', .TRUE.)
    END IF

    ! Integrations to evaluate the impedance:
    !
    IF (ListCheckPresentAnyBC(Model, 'Calculate Impedance') .OR. &
        (CoordinateSystemDimension() == 2 .AND. ListGetLogical(Params, 'Calculate Impedance', Found))) THEN

      E2 = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
      Power = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
      Output_Z = .FALSE.
      DO t=1,Active
        Element => GetActiveElement(t,Solver)
        EFamily = GetElementFamily(Element)
        IF (EFamily > 4) CYCLE

        IF (CoordinateSystemDimension() == 2) THEN
          CONTINUE
        ELSE
          IF (MaxPort>0) THEN
            BC => GetBC(Element)
            IF (ListGetInteger(BC,'Port Index',Found ) /= PortInd) CYCLE
          END IF

          IF (.NOT. ListGetLogical(BC, 'Calculate Impedance', Found)) CYCLE
        END IF

        n  = GetElementNOFNodes(Element)
        nd = GetElementNOFDOFs(Element)

        CALL CalculatePortPower(Element, n, nd, ModeIndex, Beta, Power, E2)
        IF (.NOT. Output_Z) Output_Z = .TRUE.
      END DO

      Power = ParallelReduction(Power)
      E2 = ParallelReduction(E2)

      IF (Output_Z) THEN

        WRITE(Message,'(A,2ES15.6)') 'Port power (average): ', 0.5_dp*REAL(Power)
        CALL Info(Caller, Message, Level=5)
        WRITE(Message,'(A,2ES15.6)') 'Port power Im (average): ', 0.5_dp*AIMAG(Power)
        CALL Info(Caller, Message, Level=5)
        WRITE(Message,'(A,2ES15.6)') 'Modal (wave) impedance: ', REAL(E2) / REAL(Power)
        CALL Info(Caller, Message, Level=5)
        WRITE(Message,'(A,2ES15.6)') 'Port impedance (Re): ', REAL(1.0_dp /CONJG(Power))
        CALL Info(Caller, Message, Level=5)
        WRITE(Message,'(A,2ES15.6)') 'Port impedance (Im): ', AIMAG(1.0_dp /CONJG(Power))
        CALL Info(Caller, Message, Level=5)

        CALL ListAddConstReal(Model % Simulation,'res: Port Power '//I2S(PortInd), 0.5_dp*REAL(Power))
        CALL ListAddConstReal(Model % Simulation,'res: Port Power Im '//I2S(PortInd), 0.5_dp*AIMAG(Power))
        CALL ListAddConstReal(Model % Simulation,'res: Port Impedance '//I2S(PortInd), REAL(1.0_dp /CONJG(Power)))
        CALL ListAddConstReal(Model % Simulation,'res: Port Impedance Im '//I2S(PortInd), AIMAG(1.0_dp /CONJG(Power)))

      END IF
    END IF

    CalculateNodal = ListGetLogical( Params,'Calculate Nodal Field', Found )
    IF(CalculateNodal) THEN
      CALL EMPortPost(PortInd, MaxPort)
    END IF

    IF( MaxPort > 1 ) THEN
      CALL FreeMatrix(Solver % Matrix)
      Solver % Matrix => Null()

      ! Copy only the values that were actually computed for this port
      n = SIZE(EMVar % Perm)
      DO i=1,n
        IF(SavePerm(i) > 0 .AND. EMVar % Perm(i) > 0) THEN
          SaveEigenVectors(:,SavePerm(i)) = EMVar % EigenVectors(:,EMVar % Perm(i))
        END IF
      END DO
    END IF

!    CALL MPI_BARRIER(ELMER_COMM_WORLD, ierr)
  END DO PORTWISE_SOLUTION

  ! Restore the parallel state of the partitions which called this solver. Note that
  ! ParallelActive(.TRUE.) cannot be used here: it is collective over ELMER_COMM_WORLD,
  ! so it would deadlock if some partitions have no elements of the port model.
  IF (ParEnv % PEs > 1) THEN
    ! FreeMatrix applied to a port matrix may have released ParEnv % Active:
    IF (.NOT. ASSOCIATED(ParEnv % Active)) ALLOCATE(ParEnv % Active(ParEnv % PEs))
    ParEnv % Active = ParentActive
    ParEnv % ActiveComm = ParentComm
    OutputPE = ParentOutputPE
    IF (HasPortComm) THEN
      CALL MPI_Comm_free(PortComm, ierr)
      HasPortComm = .FALSE.
    END IF
    DEALLOCATE(ParentActive)
  END IF


  CALL DefaultFinish()

  IF(MaxPort > 1) THEN
    EMVar % Perm = SavePerm
    ! Eigenvectors are most likely of different sizes.
    ! Use the original full eigenvectors.
    DEALLOCATE(EMVar % EigenVectors)
    EMVar % EigenVectors => SaveEigenVectors
    NULLIFY(SaveEigenVectors)
    DEALLOCATE(SavePerm)
  END IF

  Solver % Variable % Norm = BetaSum

  CALL Info(Caller, 'All done', Level=12)


CONTAINS


  !-----------------------------------------------------------------------------
  !> Set the partitions which take part in the solution of the current port active
  !> and create a communicator for them. Only the partitions of ParentComm call
  !> this solver (a partition without contributing to the port model is skipped by the
  !> solver framework), so all the collective operations are over ParentComm.
  !-----------------------------------------------------------------------------
  SUBROUTINE ParallelActiveSubset(MeActive)

    LOGICAL :: MeActive
    INTEGER :: n, nparent, color, comm_active, ierr
    LOGICAL, ALLOCATABLE :: MyActive(:)
    TYPE(Matrix_t), POINTER :: M

    IF(ParEnv % PEs == 1 ) RETURN

    ! The communicator of the previous port is not needed any more:
    IF (HasPortComm) THEN
      CALL MPI_Comm_free(PortComm, ierr)
      HasPortComm = .FALSE.
    END IF

    IF (.NOT. ASSOCIATED(ParEnv % Active)) ALLOCATE(ParEnv % Active(ParEnv % PEs))
    ALLOCATE(MyActive(ParEnv % PEs))
    MyActive = .FALSE.
    MyActive(ParEnv % MyPE+1) = MeActive
    CALL MPI_ALLREDUCE(MyActive, ParEnv % Active, ParEnv % PEs, MPI_LOGICAL, &
        MPI_LOR, ParentComm, ierr)
    DEALLOCATE(MyActive)

    n = COUNT( ParEnv % Active )
    CALL MPI_Comm_size(ParentComm, nparent, ierr)

    IF ( n>0 .AND. n<nparent ) THEN
      ! The partitions without this port get a communicator of their own, which
      ! is never used (avoids MPI_UNDEFINED that the serial MPI stubs lack):
      color = MERGE(1, 0, MeActive)
      CALL MPI_Comm_split(ParentComm, color, ParEnv % MyPE, PortComm, ierr)
      HasPortComm = .TRUE.

      IF (MeActive) THEN
        comm_active = PortComm
      ELSE
        comm_active = ParentComm
      END IF

      M => Solver % Matrix
      DO WHILE(ASSOCIATED(M))
        M % Comm = comm_active
        M => M % Parent
      END DO
      ParEnv % ActiveComm = comm_active


      IF( ANY( ParEnv % Active(MinOutputPE+1:MIN(MaxOutputPE+1,ParEnv % PEs)) ) ) THEN
        ! If any of the active output partitions in active just use it.
        ! Typically the 1st one. Others are passive.
        IF( ParEnv % MyPe >= MinOutputPE .AND. ParEnv % MyPe <= MaxOutputPE ) THEN
          OutputPE = ParEnv % MyPE
        ELSE
          OutputPE = -1
        END IF
      ELSE
        ! Otherwise find the 1st active partition and if found use it.
        ! Otherwise use the 0:th partition.
        DO i=1,ParEnv % PEs
          IF ( ParEnv % Active(i) ) EXIT
        END DO

        OutputPE = -1
        IF ( i-1 == ParEnv % MyPE ) THEN
          OutputPE = i-1
        ELSE IF( i > ParEnv % PEs .AND. ParEnv % myPE == 0 ) THEN
          OutputPE = 0
        END IF
      END IF
    ELSE
      ! All the partitions of ParentComm (or none of them) take part:
      M => Solver % Matrix
      DO WHILE( ASSOCIATED(M) )
        M % Comm = ParentComm
        M => M % Parent
      END DO
      ParEnv % ActiveComm = ParentComm

       IF (n == 0) ParEnv % Active = ParentActive
      OutputPE = ParentOutputPE
    END IF

    IF ( ASSOCIATED(Solver % Matrix) ) THEN
      IF ( Solver % Parallel .AND. MeActive ) THEN
        IF ( ASSOCIATED(Solver % Mesh % ParallelInfo % GInterface) ) THEN
          ParEnv % ActiveComm = Solver % Matrix % Comm

          IF (.NOT. ASSOCIATED(Solver % Matrix % ParMatrix) ) then
            CALL ParallelInitMatrix(Solver, Solver % Matrix )
          END IF
          ParEnv % ActiveComm = Solver % Matrix % Comm
        END IF
     END IF
   END IF


  END SUBROUTINE ParallelActiveSubset


  ! Initialization of some parameters
  !--------------------------------------------------------------------
  SUBROUTINE InitStuff()

    Found = .FALSE.
    IF( ASSOCIATED( Model % Constants ) ) THEN
      IF (ListCheckPresent(Model % Constants, 'Permeability of Vacuum')) &
          mu0inv = 1.0_dp / GetConstReal( Model % Constants, 'Permeability of Vacuum', Found )
    END IF
    IF (.NOT. Found ) mu0inv = 1.0_dp / ( PI * 4.0d-7 )

    Found = .FALSE.
    IF( ASSOCIATED( Model % Constants ) ) THEN
      IF (ListCheckPresent(Model % Constants, 'Permittivity of Vacuum')) &
          eps0 = GetConstReal ( Model % Constants, 'Permittivity of Vacuum', Found )
    END IF
    IF(.NOT. Found ) eps0 = 8.854187817d-12

    Omega = GetAngularFrequency(Found=Found)
    IF (.NOT. Found) CALL Fatal(Caller, 'Angular frequency required')

  END SUBROUTINE InitStuff


!------------------------------------------------------------------------------
! Non-vectorized assembly of the matrix entries arising from the bulk elements
!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrix(Element, n, nd)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t), POINTER, INTENT(IN) :: Element
    INTEGER, INTENT(IN) :: n, nd
!------------------------------------------------------------------------------
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    INTEGER :: m, allocstat, t
    INTEGER :: i, j, p, q, vdofs
    LOGICAL :: Stat, Found, GotNu, GotEps
    REAL(KIND=dp), ALLOCATABLE, SAVE :: Basis(:), dBasisdx(:,:), WBasis(:,:), CurlWBasis(:,:)
    COMPLEX(KIND=dp), ALLOCATABLE, SAVE :: Stiff(:,:), Mass(:,:), Force(:)
    REAL(KIND=dp) :: weight, DetJ, CondAtIp
    COMPLEX(KIND=dp) :: Nu, Eps
!------------------------------------------------------------------------------

    IP = GaussPoints(Element, EdgeBasis=.TRUE., PReferenceElement=PiolaVersion, &
        EdgeBasisDegree = QuadDegree)

    ! Allocate storage if needed
    IF (.NOT. ALLOCATED(Basis)) THEN
      m = Mesh % MaxElementDofs
      ALLOCATE(WBasis(m,3), CurlWBasis(m,3), Basis(m), dBasisdx(m,3), Stiff(m,m), Mass(m,m), &
          Force(m), STAT=allocstat)
      IF (allocstat /= 0) CALL Fatal(Caller, 'Local storage allocation failed')
    END IF

    CALL GetElementNodes(Nodes, Element)

    Stiff = CMPLX(0.0_dp, 0.0_dp, kind=dp)
    Mass = CMPLX(0.0_dp, 0.0_dp, kind=dp)
    Force = CMPLX(0.0_dp, 0.0_dp, kind=dp)
    GotNu = .FALSE.
    GotEps = .FALSE.

    ! The number of DOFs for one vector FE field
    vdofs = nd - n

    DO t=1,IP % n
      !--------------------------------------------------------------
      ! Basis function values & derivatives at the integration point:
      !--------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), &
          detJ, Basis, dBasisdx, EdgeBasis = Wbasis, RotBasis = CurlWBasis, USolver = SolverPtr)
      Weight = IP % s(t) * DetJ

      ! This is a little strange since we may have the parameters defined either in the material
      ! related to the boundary or its parent.
      ! For the 2nd etc. integration points we should be consistent.
      IF(t==1 .OR. GotNu) THEN
        Nu = ListGetElementComplex(NuCoeff_h, Basis, Element, GotNu, GaussPoint = t)
      END IF
      IF(.NOT. GotNu) Nu = ListGetElementRealParent(NuCoeff_h, Basis, Element, Found )
      IF( GotNu .OR. Found ) THEN
        Nu = mu0inv * Nu
      ELSE
        Nu = mu0inv
      END IF

      IF(t==1 .OR. GotEps) THEN
        Eps = ListGetElementComplex(EpsCoeff_h, Basis, Element, GotEps, GaussPoint = t)
      END IF
      IF(.NOT. GotEps ) Eps = ListGetElementRealParent( EpsCoeff_h, Basis, Element, Found )
      IF( GotEps .OR. Found ) THEN
        Eps = Eps0 * Eps
      ELSE
        Eps = Eps0
      END IF

      maxmu = MAX(maxmu, REAL(1/Nu))
      maxeps = MAX(maxeps, REAL(eps))

      DO p = 1,n
        DO q = 1,n
          ! The operator -eps I for the scalar variable:
          Stiff(p,q) = Stiff(p,q) - weight * Eps * &
              Basis(p) * Basis(q)
        END DO

        ! The coupling between E_T and the scalar variable
        i = p
        DO q = 1,vdofs
          j = n + q
          Stiff(i,j) = Stiff(i,j) + Eps * SUM(WBasis(q,:) * dBasisdx(p,:)) * weight
          Stiff(j,i) = Stiff(j,i) + Nu * SUM(WBasis(q,:) * dBasisdx(p,:)) * weight
        END DO
      END DO

      DO p = 1,vdofs
        i = n + p
        DO q = 1,vdofs
          j = n + q
          ! The vector wave equation operator:
          Stiff(i,j) = Stiff(i,j) + weight * (Nu * SUM(CurlWBasis(q,:) * CurlWBasis(p,:)) - &
              Omega**2 * Eps * SUM(WBasis(q,:) * WBasis(p,:)))
          ! NOTE the selection of sign (to obtain a semidefinite matrix):
          Mass(i,j) = Mass(i,j) + weight * Nu * SUM(WBasis(q,:) * WBasis(p,:))
        END DO
      END DO
    END DO

    !Mass = -Mass

    CALL DefaultUpdateEquations(Stiff, Force)
    CALL DefaultUpdateMass(Mass)
!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrix
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
! This assembly routine corresponds to the case where the tangential electric
! field is decomposed by using potentials as E_T = A_T - grad V.
!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrix_With_Potentials(Element, n, nd)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t), POINTER, INTENT(IN) :: Element
    INTEGER, INTENT(IN) :: n, nd
!------------------------------------------------------------------------------
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    INTEGER :: m, allocstat, t
    INTEGER :: i, j, p, q, vdofs
    LOGICAL :: Stat, Found, GotNu, GotEps
    REAL(KIND=dp), ALLOCATABLE, SAVE :: Basis(:), dBasisdx(:,:), WBasis(:,:), CurlWBasis(:,:)
    COMPLEX(KIND=dp), ALLOCATABLE, SAVE :: Stiff(:,:), Mass(:,:), Force(:)
    REAL(KIND=dp) :: weight, DetJ, CondAtIp
    COMPLEX(KIND=dp) :: Nu, Eps

    INTEGER :: ndofs, np
!------------------------------------------------------------------------------

    IP = GaussPoints(Element, EdgeBasis=.TRUE., PReferenceElement=PiolaVersion, &
        EdgeBasisDegree = QuadDegree)

    ! Allocate storage if needed
    IF (.NOT. ALLOCATED(Basis)) THEN
      m = Mesh % MaxElementDofs
      ALLOCATE(WBasis(m,3), CurlWBasis(m,3), Basis(m), dBasisdx(m,3), Stiff(m,m), Mass(m,m), &
          Force(m), STAT=allocstat)
      IF (allocstat /= 0) CALL Fatal(Caller, 'Local storage allocation failed')
    END IF

    CALL GetElementNodes(Nodes, Element)

    Stiff = CMPLX(0.0_dp, 0.0_dp, kind=dp)
    Mass = CMPLX(0.0_dp, 0.0_dp, kind=dp)
    Force = CMPLX(0.0_dp, 0.0_dp, kind=dp)
    GotNu = .FALSE.
    GotEps = .FALSE.

    ndofs = MAXVAL(Solver % Def_Dofs(GetElementFamily(Element),:,1))
    np = n * ndofs

    ! The number of DOFs for one vector FE field
    vdofs = nd - np

    DO t=1,IP % n
      !--------------------------------------------------------------
      ! Basis function values & derivatives at the integration point:
      !--------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), &
          detJ, Basis, dBasisdx, EdgeBasis = Wbasis, RotBasis = CurlWBasis, USolver = SolverPtr)
      Weight = IP % s(t) * DetJ

      ! This is a little strange since we may have the parameters defined either in the material
      ! related to the boundary or its parent.
      ! For the 2nd etc. integration points we should be consistent.
      IF(t==1 .OR. GotNu) THEN
        Nu = ListGetElementComplex(NuCoeff_h, Basis, Element, GotNu, GaussPoint = t)
      END IF
      IF(.NOT. GotNu) Nu = ListGetElementRealParent(NuCoeff_h, Basis, Element, Found )
      IF( GotNu .OR. Found ) THEN
        Nu = mu0inv * Nu
      ELSE
        Nu = mu0inv
      END IF

      IF(t==1 .OR. GotEps) THEN
        Eps = ListGetElementComplex(EpsCoeff_h, Basis, Element, GotEps, GaussPoint = t)
      END IF
      IF(.NOT. GotEps ) Eps = ListGetElementRealParent( EpsCoeff_h, Basis, Element, Found )
      IF( GotEps .OR. Found ) THEN
        Eps = Eps0 * Eps
      ELSE
        Eps = Eps0
      END IF

      maxmu = MAX(maxmu, REAL(1/Nu))
      maxeps = MAX(maxeps, REAL(eps))

      DO p = 1,n
        i = (p-1)*ndofs + 1
        DO q = 1,n
          j = (q-1)*ndofs + 1

          ! The scalar wave equation operator for the scaled E_z:
          Stiff(i,j) = Stiff(i,j) + (Nu * SUM(dBasisdx(q,:) * dBasisdx(p,:)) - &
              Omega**2 * Eps * Basis(q) * Basis(p)) * weight

          ! The operator -eps I for the scalar variable related to E_z
          !Mass(i,j) = Mass(i,j) + weight * Eps * &
          !    Basis(p) * Basis(q)

        END DO

        ! The coupling between the vector field and the scalar variable E_z
        DO q = 1,vdofs
          j = np + q
          Stiff(i,j) = Stiff(i,j) - Nu * SUM(WBasis(q,:) * dBasisdx(p,:)) * weight
        END DO

        DO q = 1,n
          j = (q-1)*ndofs + 2
          Stiff(i,j) = Stiff(i,j) + Nu * SUM(dBasisdx(q,:) * dBasisdx(p,:)) * weight
        END DO


        ! The rest of this loop is given by the Lorenz condition:
        i = (p-1)*ndofs + 2
        DO q = 1,n
          j = (q-1)*ndofs + 2
          Stiff(i,j) = Stiff(i,j) - weight * Omega**2 * Eps / Nu * &
              Basis(p) * Basis(q)
        END DO

        DO q = 1,vdofs
          j = np + q
          Stiff(i,j) = Stiff(i,j) + SUM(WBasis(q,:) * dBasisdx(p,:)) * weight
        END DO

      END DO

      DO p = 1,vdofs
        i = np + p
        DO q = 1,vdofs
          j = np + q
          ! The vector wave equation operator:
          Stiff(i,j) = Stiff(i,j) + weight * (Nu * SUM(CurlWBasis(q,:) * CurlWBasis(p,:)) - &
              Omega**2 * Eps * SUM(WBasis(q,:) * WBasis(p,:)))
          ! NOTE the selection of sign (to obtain a semidefinite matrix):
          Mass(i,j) = Mass(i,j) + weight * Nu * SUM(WBasis(q,:) * WBasis(p,:))
        END DO

        DO q = 1,n
          j = (q-1)*ndofs + 1
          Mass(i,j) = Mass(i,j) - weight * Nu * SUM(dBasisdx(q,:) * WBasis(p,:))

          j = (q-1)*ndofs + 2
          Stiff(i,j) = Stiff(i,j) + weight * Omega**2 * Eps * SUM(dBasisdx(q,:) * WBasis(p,:))
          Mass(i,j) = Mass(i,j) - weight * Nu * SUM(dBasisdx(q,:) * WBasis(p,:))
        END DO
      END DO
    END DO

    !Mass = -Mass

    CALL DefaultUpdateEquations(Stiff, Force)
    CALL DefaultUpdateMass(Mass)
!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrix_With_Potentials
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
! Calculate integrals over an element lying on a port surface so that impedance
! can be evaluated.
!------------------------------------------------------------------------------
  SUBROUTINE CalculatePortPower(Element, n, nd, ModeIndex, Beta, P, E2, A)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t), POINTER, INTENT(IN) :: Element
    INTEGER, INTENT(IN) :: n, nd, ModeIndex
    COMPLEX(KIND=dp), INTENT(IN) :: Beta
    COMPLEX(KIND=dp), INTENT(INOUT) :: P   ! The integral of -[E x conjg(H)].n
    COMPLEX(KIND=dp), OPTIONAL, INTENT(INOUT) :: E2
    REAL(KIND=dp), OPTIONAL, INTENT(INOUT) :: A      ! Area
!------------------------------------------------------------------------------
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t), SAVE :: Nodes
    LOGICAL :: Stat, Found, GotNu
    INTEGER :: m, allocstat, vdofs, np, ndofs
    INTEGER :: t, i, j
    REAL(KIND=dp), ALLOCATABLE, SAVE :: WBasis(:,:), CurlWBasis(:,:), Basis(:), dBasisdx(:,:)
    REAL(KIND=dp), ALLOCATABLE, SAVE :: Re_local_field(:), Im_local_field(:)
    REAL(KIND=dp) :: weight, DetJ
    COMPLEX(KIND=dp) :: Nu, EF(3), gradEz(3), V
!------------------------------------------------------------------------------

    IP = GaussPoints(Element, EdgeBasis=.TRUE., PReferenceElement=PiolaVersion, &
        EdgeBasisDegree = QuadDegree)

    ! Allocate storage if needed
    IF (.NOT. ALLOCATED(Basis)) THEN
      m = Mesh % MaxElementDofs
      ALLOCATE(WBasis(m,3), CurlWBasis(m,3), Basis(m), dBasisdx(m,3), &
          Re_local_field(m), Im_local_field(m), STAT=allocstat)
      IF (allocstat /= 0) CALL Fatal(Caller, 'Local storage allocation failed')
    END IF

    CALL GetElementNodes(Nodes, Element)

    ndofs = MAXVAL(Solver % Def_Dofs(GetElementFamily(Element),:,1))
    np = n * ndofs

    ! The number of DOFs for one vector FE field
    vdofs = nd - np

    CALL GetScalarLocalEigenmode(Re_local_field, UElement = Element, &
          USolver = SolverPtr, NoEigen = ModeIndex, ComplexPart=.FALSE.)
    CALL GetScalarLocalEigenmode(Im_local_field, UElement = Element, &
        USolver = Solver, NoEigen = ModeIndex, ComplexPart=.TRUE.)

    GotNu = .FALSE.

    DO t=1,IP % n
      !--------------------------------------------------------------
      ! Basis function values & derivatives at the integration point:
      !--------------------------------------------------------------
      stat = ElementInfo(Element, Nodes, IP % U(t), IP % V(t), IP % W(t), &
          detJ, Basis, dBasisdx, EdgeBasis = Wbasis, RotBasis = CurlWBasis, USolver = SolverPtr)
      Weight = IP % s(t) * DetJ

      IF(t==1 .OR. GotNu) THEN
        Nu = ListGetElementComplex(NuCoeff_h, Basis, Element, GotNu, GaussPoint = t)
      END IF
      IF(.NOT. GotNu) Nu = ListGetElementRealParent(NuCoeff_h, Basis, Element, Found )
      IF( GotNu .OR. Found ) THEN
        Nu = mu0inv * Nu
      ELSE
        Nu = mu0inv
      END IF

      EF = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
      DO i=1,vdofs
        EF(:) = EF(:) + CMPLX(Re_local_field(np+i), Im_local_field(np+i), KIND=dp) * WBasis(i,:)
      END DO

      IF (UseV) THEN
        DO j=1,3
          EF(j) = EF(j) - CMPLX(SUM(Re_local_field(2:np:ndofs)*dBasisdx(1:n,j)), &
              SUM(Im_local_field(2:np:ndofs)*dBasisdx(1:n,j)), KIND=dp)
        END DO
        V = CMPLX(SUM(Re_local_field(2:np:ndofs)*Basis(1:n)), &
            SUM(Im_local_field(2:np:ndofs)*Basis(1:n)), KIND=dp)
      END IF

      gradEz = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
      IF (UseV) THEN
        DO j=1,3
          gradEz(j) = gradEz(j) + CMPLX(SUM(Re_local_field(1:np:ndofs) * dBasisdx(1:n,j)), &
              SUM(Im_local_field(1:np:ndofs) * dBasisdx(1:n,j)), KIND=dp)
        END DO
        gradEz(:) =  gradEz(:) * im * Beta
      ELSE
        DO i=1,n
          gradEz(:) = gradEz(:) + CMPLX(Re_local_field(i), Im_local_field(i), KIND=dp) * dBasisdx(i,:)
        END DO
        gradEz(:) = gradEz(:) / (im * Beta)
      END IF

      P = P + Nu/Omega * (Beta * SUM(EF*CONJG(EF)) - im * SUM(EF*CONJG(gradEz))) * weight
      IF (PRESENT(E2)) E2 = E2 + SUM(EF*CONJG(EF)) * weight
      IF (PRESENT(A)) A = A + weight
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CalculatePortPower
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Add the element contributions to the Gram matrix H of the cluster eigenfunctions,
!> with the inner product defined by <u,v> = <Re(Nu) u*,v>. The inner products with
!> the current particular solution described by u are saved in H(1:ncl,ncl+1).
!> Note that only the part expressed in terms of edge basis functions contributes
!> to the inner products. The array Cluster describes which of the available
!> eigenfunctions Vecs contribute to the Gram matrix.
!------------------------------------------------------------------------------
  SUBROUTINE EigenfieldInnerProducts(Element, n, nd, ncl, Cluster, Vecs, u, H)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t), POINTER, INTENT(IN) :: Element
    INTEGER, INTENT(IN) :: n, nd, ncl
    INTEGER, INTENT(IN) :: Cluster(:)
    COMPLEX(KIND=dp), INTENT(IN) :: Vecs(:,:), u(:)
    COMPLEX(KIND=dp), INTENT(INOUT) :: H(:,:)
!------------------------------------------------------------------------------
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t), SAVE :: Nodes
    LOGICAL :: Stat, Found, GotNu
    INTEGER :: m, allocstat, vdofs, np, ndofs, nind
    INTEGER :: t, i, j, p, r, s
    INTEGER, ALLOCATABLE, SAVE :: Indexes(:)
    REAL(KIND=dp), ALLOCATABLE, SAVE :: WBasis(:,:), CurlWBasis(:,:), Basis(:), dBasisdx(:,:)
!    REAL(KIND=dp), ALLOCATABLE, SAVE :: WBasis(:,:), Basis(:)
    REAL(KIND=dp) :: weight, DetJ
    COMPLEX(KIND=dp) :: Nu
    COMPLEX(KIND=dp), ALLOCATABLE :: LocalVals(:,:), EF(:,:)
!------------------------------------------------------------------------------

    IP = GaussPoints(Element, EdgeBasis=.TRUE., PReferenceElement=PiolaVersion, &
        EdgeBasisDegree = QuadDegree)

    ! Allocate storage if needed
    IF (.NOT. ALLOCATED(Basis)) THEN
      m = Mesh % MaxElementDofs
      ALLOCATE(WBasis(m,3), CurlWBasis(m,3), Basis(m), dBasisdx(m,3), Indexes(m), STAT=allocstat)
!      ALLOCATE(WBasis(m,3), Basis(m), Indexes(m), STAT=allocstat)
      IF (allocstat /= 0) CALL Fatal(Caller, 'Local storage allocation failed')
    END IF
    ALLOCATE(LocalVals(nd,ncl+1), EF(3,ncl+1))

    CALL GetElementNodes(Nodes, Element)

    ndofs = MAXVAL(Solver % Def_Dofs(GetElementFamily(Element),:,1))
    np = n * ndofs

    ! The number of DOFs for one vector FE field
    vdofs = nd - np

    ! Gather the local values of the vectors:
    LocalVals = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
    nind = GetElementDOFs(Indexes, Element, Solver)
    IF (nind /= nd) CALL Fatal(Caller, 'Inconsistent element DOF counts: '//I2S(nind)//' vs '//I2S(nd))
    DO i=1,nd
      j = Indexes(i)
      p = Solver % Variable % Perm(j)
      DO r=1,ncl
        LocalVals(i,r) = Vecs(Cluster(r),p)
      END DO
      LocalVals(i,ncl+1) = u(p)
    END DO

    GotNu = .FALSE.

    DO t=1,IP % n
      !--------------------------------------------------------------
      ! Basis function values & derivatives at the integration point:
      !--------------------------------------------------------------
      stat = ElementInfo(Element, Nodes, IP % U(t), IP % V(t), IP % W(t), &
          detJ, Basis, dBasisdx, EdgeBasis = Wbasis, RotBasis = CurlWBasis, USolver = SolverPtr)
!
! TO DO: We cannot use the following simple call, since without Use Piola Transform = True 
!        this leads to an error
!      
!      stat = ElementInfo(Element, Nodes, IP % U(t), IP % V(t), IP % W(t), &
!          detJ, Basis, EdgeBasis = Wbasis, USolver = SolverPtr)
!
      Weight = IP % s(t) * DetJ

      IF(t==1 .OR. GotNu) THEN
        Nu = ListGetElementComplex(NuCoeff_h, Basis, Element, GotNu, GaussPoint = t)
      END IF
      IF(.NOT. GotNu) Nu = ListGetElementRealParent(NuCoeff_h, Basis, Element, Found )
      IF( GotNu .OR. Found ) THEN
        Nu = mu0inv * Nu
      ELSE
        Nu = mu0inv
      END IF

      ! The real part of Nu is used to obtain a Hermitian inner product:
      Weight = Weight * REAL(Nu)

      DO r=1,ncl+1
        EF(:,r) = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
        DO i=1,vdofs
          EF(:,r) = EF(:,r) + LocalVals(np+i,r) * WBasis(i,:)
        END DO
      END DO

      DO r=1,ncl
        DO s=1,ncl+1
          H(r,s) = H(r,s) + SUM(CONJG(EF(:,r)) * EF(:,s)) * weight
        END DO
      END DO
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE EigenfieldInnerProducts
!------------------------------------------------------------------------------

!-----------------------------------------------------------------------------
!> A postprocessing solver for EMPortSolver
!> Create the mass matrix on-the-fly and computes one component at a time.
!------------------------------------------------------------------------------
  SUBROUTINE EMPortPost(PortInd, MaxPort)
    !------------------------------------------------------------------------------
    USE DefUtils
    IMPLICIT NONE

    INTEGER :: PortInd, MaxPort

    TYPE(Variable_t), POINTER :: EF, ReVar, ImVar, Var
    TYPE(Element_t), POINTER :: Element
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t), SAVE :: Nodes
    INTEGER :: i, j, k, n, p, q, nd, normal_ind(1), DOFs, vdofs, np, ndofs
    INTEGER :: Active, t
    REAL(KIND=dp), ALLOCATABLE, TARGET :: Mass(:,:), LForce(:,:), GForce(:,:)
    REAL(KIND=dp), ALLOCATABLE :: WBasis(:,:), CurlWBasis(:,:), Basis(:), dBasisdx(:,:)
    REAL(KIND=dp), ALLOCATABLE :: re_local_field(:), im_local_field(:)
    REAL(KIND=dp), POINTER :: FSave(:) => NULL()
    CHARACTER(:), ALLOCATABLE :: eqname
    REAL(KIND=dp) :: u, v, w, detJ, s, xq, Norm, TotNorm
    REAL(KIND=dp) :: ReEz, ImEz, ReE(3), ImE(3), Normal(3), ReL(3), ImL(3)
    REAL(KIND=dp) :: ReV, ImV
    REAL(KIND=dp) :: mu0inv, eps0, omega
    COMPLEX(KIND=dp) :: Ez, EigVal
    LOGICAL :: Found, Stat
    COMPLEX(KIND=dp), PARAMETER :: im = (0._dp,1._dp)
    INTEGER, POINTER :: NodalPerm(:) => NULL()
    TYPE(Solver_t), POINTER :: pSolver=>NULL(), PostSolver=>NULL()
    INTEGER, ALLOCATABLE :: PermIndexes(:)
    LOGICAL :: AllocDone = .FALSE.

    SAVE PostSolver, MASS, LFORCE, WBasis, CurlWBasis, Basis, dBasisdx, PermIndexes, &
        Re_local_field, Im_local_field, dofs, EF, GForce, FSave, AllocDone, NodalPerm

    !------------------------------------------------------------------------------

!   IF(PortInd > 1) GOTO 10

    IF(.NOT. AllocDone ) THEN
      ALLOCATE(PostSolver)
      CALL ListCopyPrefixedKeywords( Solver % Values, PostSolver % Values,'post:')

      PostSolver % Mesh => Mesh
      i = SIZE(Solver % Def_Dofs,1)
      j = SIZE(Solver % Def_Dofs,2)
      k = SIZE(Solver % Def_Dofs,3)
      ALLOCATE(PostSolver % Def_Dofs(i,j,k))
      PostSolver % Def_Dofs = 0
      PostSolver % Def_Dofs(:,:,1) = 1

      n = Mesh % MaxElementDOFs
      IF (UseV) THEN
        dofs = 8
      ELSE
        dofs = 6
      END IF

      ALLOCATE(MASS(n,n), LFORCE(n,DOFs), WBasis(n,3), &
          CurlWBasis(n,3), Basis(n), dBasisdx(n,3), PermIndexes(n), &
          Re_Local_field(n), Im_Local_field(n))
    END IF

    ! If allocations are done and mesh is unchanged no need to do anything.
    IF(AllocDone ) THEN
      IF( SIZE( NodalPerm) == SIZE( Solver % Variable % Perm ) ) THEN
        GOTO 10
      ELSE
        DEALLOCATE(NodalPerm)
        CALL FreeMatrix( PostSolver % Matrix )
      END IF
    END IF
    AllocDone = .TRUE.

    ALLOCATE(NodalPerm(SIZE(Solver % Variable % Perm)))

    ! Creating matrix structure using the mask of the primary equation.
    ! Note that this matrix only has nodal dofs.
    NodalPerm = 0
    eqname = ListGetString( Params,'Equation')
    CALL ListAddString( PostSolver % Values,'Equation',TRIM(eqname)//'_post')
    PostSolver % Matrix => CreateMatrix( Model, PostSolver, Mesh, NodalPerm, &
        1, MATRIX_CRS,.FALSE., eqname, NodalDofsOnly = .TRUE.)

    PostSolver % Matrix % Values = 0.0_dp

    ! Temporal vector for solving one nodal component at a time.
    CALL VariableAddVector( Mesh % Variables,Mesh,PostSolver,&
        'EM2D tmp',1,Perm = NodalPerm, Output = .FALSE. )
    PostSolver % Variable => VariableGet( Mesh % Variables,'EM2D tmp')
    IF(.NOT. ASSOCIATED(PostSolver % Variable)) CALL Fatal(Caller,'Post solver field not found!')

    ! Field including all the nodal components.
    IF (UseV) THEN
      CALL VariableAddVector( Mesh % Variables,Mesh,PostSolver,&
          'EF2D[EF2D Re:3 EF2D Im:3 Re V:1 Im V:1]',8,Perm = NodalPerm, Secondary = .TRUE., Output = .TRUE. )
    ELSE
      CALL VariableAddVector( Mesh % Variables,Mesh,PostSolver,&
          'EF2D[EF2D Re:3 EF2D Im:3]',6,Perm = NodalPerm, Secondary = .TRUE., Output = .TRUE. )
    END IF
    EF => VariableGet( Mesh % Variables,'EF2D')
    IF(.NOT. ASSOCIATED(EF) ) CALL Fatal(Caller,'Could not find field: EF2D!')

    ! Allocate the rhs vectors for each component
    n = PostSolver % Matrix % NumberOfRows
    ALLOCATE( PostSolver % Matrix % RHS(n) )
    Fsave => PostSolver % Matrix % RHS
    PostSolver % Matrix % rhs = 0.0_dp

    ! Use the original communicator
    PostSolver % Matrix % Comm = Solver % Matrix % Comm

    ! The default mode is the 1st mode because of default ordering it should be ok
10  pSolver => Solver
    Active = GetNOFActive(Solver)

    n = PostSolver % Matrix % NumberOfRows
    IF(.NOT. ALLOCATED(GForce)) THEN
      ALLOCATE( GForce(n,dofs-1))
      GForce = 0.0_dp
    END IF

    DO k=1, Active
      Element => GetActiveElement(k,Solver)

      IF(MaxPort>0) THEN
        BC => GetBC(Element)
        IF(ListGetInteger(BC,'Port Index',Found ) /= PortInd) CYCLE
      END IF

      n = GetElementNOFNodes()
      nd = GetElementNOFDOFs(USolver=Solver)

      ndofs = MAXVAL(Solver % Def_Dofs(GetElementFamily(Element),:,1))
      np = n * ndofs

      ! The number of DOFs for one vector FE field
      vdofs = nd - np
      CALL GetElementNodes( Nodes, Element, Solver )

      ! At the moment we assume that the wave propagates in the direction of some
      ! coordinate axis. Then the following check should be enough to get the positive
      ! direction of wave propagation:
      Normal = NormalVector(Element, Nodes)
      normal_ind = MAXLOC(ABS(Normal))
      IF (Normal(normal_ind(1)) < 0.0_dp) Normal = -Normal

      CALL GetScalarLocalEigenmode(re_local_field, UElement = Element, &
          USolver = Solver, NoEigen = ModeIndex, ComplexPart=.FALSE.)
      CALL GetScalarLocalEigenmode(im_local_field, UElement = Element, &
          USolver = Solver, NoEigen = ModeIndex, ComplexPart=.TRUE.)

      Mass = 0.0_dp
      LForce = 0.0_dp

      IP = GaussPoints(Element, EdgeBasis=.TRUE., PReferenceElement=PiolaVersion, &
          EdgeBasisDegree = QuadDegree)

      DO i=1, IP % n
        u = IP % U(i)
        v = IP % V(i)
        w = IP % W(i)

        stat = ElementInfo(Element, Nodes, u, v, w, detJ, Basis, dBasisdx, &
            EdgeBasis = Wbasis, RotBasis = CurlWBasis, USolver = pSolver)

        s = IP % s(i) * detJ

        ReEz = SUM( Re_local_field(1:np:ndofs) * Basis(1:n) )
        ImEz = SUM( Im_local_field(1:np:ndofs) * Basis(1:n) )
        IF (UseV) THEN
          Ez = CMPLX(ReEz, ImEz, kind=dp) * im * Beta
        ELSE
          Ez = CMPLX(ReEz, ImEz, kind=dp) / (im * Beta)
        END IF
        ReEz = REAL(Ez)
        ImEz = AIMAG(Ez)

        ReE(:) = 0.0_dp
        ImE(:) = 0.0_dp
        DO p=1,vdofs
          ReE(:) = ReE(:) + Re_local_field(np+p) * WBasis(p,:)
          ImE(:) = ImE(:) + Im_local_field(np+p) * WBasis(p,:)
        END DO

        IF (UseV) THEN
          DO j=1,3
            ReE(j) = ReE(j) - SUM(Re_local_field(2:np:ndofs)*dBasisdx(1:n,j))
            ImE(j) = ImE(j) - SUM(Im_local_field(2:np:ndofs)*dBasisdx(1:n,j))
          END DO
          ReV = SUM(Re_local_field(2:np:ndofs)*Basis(1:n))
          ImV = SUM(Im_local_field(2:np:ndofs)*Basis(1:n))
        END IF

        ReL = ReE + Normal * ReEz
        IML = ImE + Normal * ImEz

        DO p=1,n
          DO q=1,n
            Mass(p,q) = Mass(p,q) + s * Basis(p) * Basis(q)
          END DO
          LForce(p,1:3) = LForce(p,1:3) + s * ReL * Basis(p)
          LForce(p,4:6) = LForce(p,4:6) + s * ImL * Basis(p)
          IF (UseV) THEN
            LForce(p,7) = LForce(p,7) + s * ReV * Basis(p)
            LForce(p,8) = LForce(p,8) + s * ImV * Basis(p)
          END IF
        END DO
      END DO

      IF (UseV) THEN
        PermIndexes(1:n) = PostSolver % Variable % Perm(2*Element % NodeIndexes-1)
      ELSE
        PermIndexes(1:n) = PostSolver % Variable % Perm(Element % NodeIndexes)
      END IF

      ! Assemble mass matrix and the 1st component
      CALL UpdateGlobalEquations( PostSolver % Matrix, Mass, PostSolver % Matrix % rhs, &
          LForce(1:n,1),n,1,PermIndexes(1:n), UElement=Element)

      ! Assemble the remaining r.h.s. vectors
      DO j=2,Dofs
        CALL UpdateGlobalForce( GForce(:,j-1), &
            LForce(1:n,j), n, 1, PermIndexes(1:n), UElement=Element)
      END DO

    END DO

    ! We will assemble until the last mode has been added.
    IF(PortInd < MaxPort) RETURN

    TotNorm = 0.0_dp
    DO j=1,Dofs
      CALL Info(Caller,'Solving for component: '//I2S(j),Level=10)
      IF(j==1) THEN
        FSave => PostSolver % Matrix % RHS
      ELSE
        PostSolver % Matrix % rhs => GForce(:,j-1)
      END IF
      PostSolver % Variable % Values = 0.0_dp

      Norm = DefaultSolve(PostSolver)
      TotNorm = TotNorm + Norm**2

      EF % Values(j::dofs) = PostSolver % Variable % Values
      CALL ListAddLogical(PostSolver % Values, 'Linear System refactorize', .FALSE.)
    END DO
    PostSolver % Variable % Norm = SQRT(TotNorm)

    PostSolver % Matrix % RHS => FSave
    TotNorm = SQRT(TotNorm)
    PostSolver % Variable % Norm = TotNorm

    PostSolver % Matrix % rhs => FSave
    DEALLOCATE(GForce)

  END SUBROUTINE EMPortPost

!------------------------------------------------------------------------------
END SUBROUTINE EMPortSolver
!------------------------------------------------------------------------------

! This solver is called instead of EMPortSolver if we are dealing with passive
! solver in some partition that does not have anything going on. We may still
! want to allocate variable handles since some output routines like that things
! are available everywhere. 
!------------------------------------------------------------------------------
SUBROUTINE EMPortSolver_passive(Model, Solver, dt, Transient)
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------

  TYPE(Mesh_t), POINTER :: Mesh
  INTEGER, POINTER :: NodalPerm(:)
  INTEGER :: n
  LOGICAL :: Found, UseV, Visited = .FALSE.

  SAVE Visited 
  
  IF(Visited) RETURN
  Visited = .TRUE.
  
  CALL Info('EMPortSolver_passive','Parallel passive Port solver for dummy allocation!')

  IF(.NOT. ListGetLogical( Solver % Values,'Calculate Nodal Field', Found ) ) THEN
    CALL Info('EMPortSolver_passive','No nodal fields is calculated in primary solver!')
    RETURN
  END IF
          
  Mesh => Solver % Mesh

  n = SIZE(Solver % Variable % Perm)
  ALLOCATE(NodalPerm(n))
  NodalPerm = 0

  ! This logic is copied one-to-one from the primary solver.
  UseV = GetLogical(Solver % Values, 'Use Potential', Found)
  IF (UseV) THEN
    CALL VariableAddVector( Mesh % Variables,Mesh,Solver,&
        'EF2D[EF2D Re:3 EF2D Im:3 Re V:1 Im V:1]',8,Perm = NodalPerm, Output = .TRUE. )
  ELSE
    CALL VariableAddVector( Mesh % Variables,Mesh,Solver,&
        'EF2D[EF2D Re:3 EF2D Im:3]',6,Perm = NodalPerm, Output = .TRUE. )
  END IF
  
END SUBROUTINE EMPortSolver_passive
  


!/******************************************************************************
! *
! *  Subroutine for computing 2D electrostatic equation for port.
! *  It is assumed that the equation is real valued with real valued permittivity
! *  as the only material parameter. The only special feature of the solver is that
! *  it looks for the material parameter in the parent elements if it does not find
! *  it in the boudary element. This is derived from thet StatElecSolverVec.
! *
! *  Authors: Peter Råback
! *  Email:   peter.raback@csc.fi
! *
! *  Created: 23.4.2026
! *
! *****************************************************************************/

!------------------------------------------------------------------------------
!> Initialization of the primary solver, i.e. EMPortPotential.
!> \ingroup Solvers
!------------------------------------------------------------------------------
SUBROUTINE EMPortPotential_init( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: Params, BC
  LOGICAL :: Found
  INTEGER :: i
  CHARACTER(:), ALLOCATABLE :: varname
  CHARACTER(*), PARAMETER :: Caller = 'EMPortPotential_init'

  Params => GetSolverParams()
  CALL ListAddNewString( Params,'Variable','Port Potential')

  ! Set the port field to zero at BCs which are defined as port ground
  ! and to one where there is a port feed.
  varname = ListGetString( Params,'Variable', Found )
  DO i = 1,Model % NumberOfBCs
    BC => Model % BCs(i) % Values
    IF( ListGetLogical( BC,"Port Ground", Found ) ) THEN
      CALL Info(Caller,'Setting "Port Potential" to zero where "Port Ground" is True',Level=10)
      CALL ListAddConstReal( BC,TRIM(VarName),0.0_dp)
    ELSE IF( ListGetLogical( BC,"Port Feed", Found ) ) THEN
      CALL Info(Caller,'Setting "Port Potential" to one where "Port Feed" is True',Level=10)
      CALL ListAddConstReal( BC,TRIM(VarName),1.0_dp)
    END IF
  END DO

END SUBROUTINE EMPortPotential_Init
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
SUBROUTINE EMPortPotential( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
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
  REAL(KIND=dp) :: Norm
  INTEGER :: n, nb, nd, t, active
  LOGICAL :: Found, InitHandles
  TYPE(ValueList_t), POINTER :: Params
  TYPE(Mesh_t), POINTER :: Mesh
  CHARACTER(*), PARAMETER :: Caller = 'EMPortPotential'
!------------------------------------------------------------------------------

  CALL Info(Caller,'------------------------------------------------',Level=7)
  CALL Info(Caller,'Solving static electric field for port boundaries',Level=4)

  Mesh => GetMesh()
  Params => GetSolverParams()

  CALL DefaultStart()
  CALL DefaultInitialize()

  InitHandles = .TRUE.

  Active = GetNOFActive(Solver)
  DO t=1,Active
    Element => GetActiveElement(t)
    n  = GetElementNOFNodes(Element)
    nd = GetElementNOFDOFs(Element)
    nb = GetElementNOFBDOFs(Element)
    CALL LocalMatrix(  Element, n, nd+nb, nb, InitHandles )
  END DO

  CALL DefaultFinishBulkAssembly()
  CALL DefaultFinishBoundaryAssembly()
  CALL DefaultFinishAssembly()
  CALL DefaultDirichletBCs()

  ! And finally, solve:
  !--------------------
  Norm = DefaultSolve()

  CALL DefaultFinish()

  CALL Info(Caller,'------------------------------------------------',Level=7)

CONTAINS

!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrix( Element, n, nd, nb, InitHandles )
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: n, nd, nb
    TYPE(Element_t), POINTER :: Element
    LOGICAL, INTENT(INOUT) :: InitHandles
!------------------------------------------------------------------------------
    REAL(KIND=dp), ALLOCATABLE, SAVE :: Basis(:),dBasisdx(:,:),ParentBasis(:)
    REAL(KIND=dp), ALLOCATABLE, SAVE :: STIFF(:,:), FORCE(:)
    TYPE(Element_t), POINTER :: Parent
    REAL(KIND=dp) :: eps0, weight
    REAL(KIND=dp) :: SourceAtIp, EpsAtIp, DetJ
    LOGICAL :: Stat,Found
    INTEGER :: i,j,t,m,allocstat
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(ValueHandle_t), SAVE :: SourceCoeff_h, EpsCoeff_h
    SAVE Eps0
!------------------------------------------------------------------------------

    ! This InitHandles flag might be false on threaded 1st call
    IF( InitHandles ) THEN
      CALL ListInitElementKeyword( SourceCoeff_h,'Body Force','Charge Density')
      CALL ListInitElementKeyword( EpsCoeff_h,'Material','Relative Permittivity')

      Found = .FALSE.
      IF( ASSOCIATED( Model % Constants ) ) THEN
        Eps0 = ListGetCReal( Model % Constants,'Permittivity Of Vacuum',Found )
      END IF
      IF( .NOT. Found ) Eps0 = 8.854187817d-12
      InitHandles = .FALSE.


      ! Allocate storage if needed
      IF (.NOT. ALLOCATED(Basis)) THEN
        m = Mesh % MaxElementDofs
        ALLOCATE(Basis(m), dBasisdx(m,3), ParentBasis(m), STIFF(m,m), FORCE(m), STAT=allocstat)
        IF (allocstat /= 0) CALL Fatal(Caller,'Local storage allocation failed')
      END IF
    END IF

    IP = GaussPoints( Element )
    CALL GetElementNodes( Nodes, UElement=Element )

    STIFF = 0._dp
    FORCE = 0._dp

    Parent => NULL()
    IF(ASSOCIATED(Element % BoundaryInfo)) THEN
      Parent => Element % BoundaryInfo % Left
      IF(.NOT. ASSOCIATED(Parent)) THEN
        Parent => Element % BoundaryInfo % Right
      END IF
    END IF

    DO t=1,IP % n
      ! Basis function values & derivatives at the integration point:
      !--------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
          IP % W(t), detJ, Basis, dBasisdx )
      Weight = IP % s(t) * DetJ

      EpsAtIp = ListGetElementReal( EpsCoeff_h, Basis, Element, Found, GaussPoint = t )
      IF(.NOT. Found) THEN
        IF( ASSOCIATED(Parent) ) THEN
          CALL SetParentBasis( Element, n, Basis, Parent, Parent % TYPE % NumberOfNodes, ParentBasis)
          EpsAtIp = ListGetElementReal( EpsCoeff_h, ParentBasis, Parent, Found )
        END IF
        IF(.NOT. Found) THEN
          CALL Warn('EMPortPotential','Relative Permittivity not found, using 1.')
          EpsAtIp = 1.0_dp
        END IF
      END IF

      STIFF(1:nd,1:nd) = STIFF(1:nd,1:nd) + Weight * &
          Eps0 * EpsAtIp * MATMUL( dBasisdx(1:nd,:), TRANSPOSE( dBasisdx(1:nd,:) ) )

      SourceAtIP = ListGetElementReal( SourceCoeff_h, Basis, Element, Found )
      IF( Found ) THEN
        FORCE(1:nd) = FORCE(1:nd) + Weight * SourceAtIP * Basis(1:nd)
      END IF
    END DO

    CALL CondensateP( nd-nb, nb, STIFF, FORCE )
    CALL DefaultUpdateEquations(STIFF,FORCE,UElement=Element)

!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrix
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
END SUBROUTINE EMPortPotential
!------------------------------------------------------------------------------



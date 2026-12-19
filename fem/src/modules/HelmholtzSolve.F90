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
! *  Authors: Juha Ruokolainen
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 04 Oct 2000
! *
! ****************************************************************************/

SUBROUTINE HelmholtzSolver_init( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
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
  TYPE(ValueList_t), POINTER :: Params

  Params => GetSolverParams()
  CALL ListAddNewLogical( Params,'Linear System Complex',.TRUE.)

  IF (ListCheckPrefix(Params, 'Linear System Preconditioning Damp Coefficient')) THEN
    CALL ListAddNewLogical(Params, 'Allocate Preconditioning Matrix', .TRUE.)
  END IF

END SUBROUTINE HelmholtzSolver_init



!------------------------------------------------------------------------------
!> Solver for the Helmholtz equation accounting also for variable density and
!> convection field. Also includes a built-in interface for coupling with harmonic
!> velocity or displacement fields at the boundary.
!> \ingroup Solvers
!------------------------------------------------------------------------------
SUBROUTINE HelmholtzSolver( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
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
  TYPE(Element_t),POINTER :: Element

  LOGICAL :: AllocationsDone = .FALSE., Bubbles, Found, UseConvection, &
      UseDensity, PlaneWave, UsePrecShift

  INTEGER :: iter, i, j, k, l, n, nd, t, istat, eq, LocalNodes
  REAL(KIND=dp) :: Norm, AngularFrequency, s

  TYPE(ValueList_t), POINTER :: Equation, Material, BodyForce, &
             BC, SolverParams, Simulation

  INTEGER :: NonlinearIter

  ! The keywords are read with handles that are initialized in serial and shared by the threads.
  ! The element arrays of the threaded assembly are local to each thread. The arrays STIFF and FORCE
  ! are used only by the serial assembly of the interface conditions.
  TYPE(ValueHandle_t), SAVE :: Sound_h, Dens_h, Damp_h, ConvVelo_h, Src_h(2)
  TYPE(ValueHandle_t), SAVE :: Flux_h(2), Imp_h(2), PlaneWave_h

  COMPLEX(KIND=dp), ALLOCATABLE :: STIFF(:,:), FORCE(:)
  COMPLEX(KIND=dp) :: ShiftCoeff

  REAL(KIND=dp) :: at,at0,totat,st,totst,t1

  SAVE STIFF, FORCE, AllocationsDone

!-----------------------------------------------------------------------------
! Local variables for performing analyses with harmonic interfaces
!-----------------------------------------------------------------------------
  TYPE(Variable_t), POINTER :: FlowSol, DispSol, DispSolIm
  LOGICAL :: FlowInterface, StructureInterface, stat
  LOGICAL :: AnyFlowInterface, AnyStructureInterface, GotFrequency
  REAL(KIND=dp), POINTER :: Flow(:), Disp(:), DispIm(:)
  COMPLEX(KIND=dp), POINTER :: DispEigen(:)
  INTEGER, POINTER ::  FlowPerm(:), DispPerm(:), PresPerm(:)
  INTEGER :: dim, FlowDofs, DispDofs, NoEigen, DispMode
  TYPE(Element_t),POINTER :: Parent
  COMPLEX(KIND=dp), ALLOCATABLE :: WallVelocity(:,:)
  COMPLEX(KIND=dp) :: ImUnit, cu
  CHARACTER(LEN=MAX_NAME_LEN) :: VarName

  SAVE WallVelocity

!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
! Allocate some permanent storage, this is done first time only
!------------------------------------------------------------------------------
  IF ( .NOT. AllocationsDone .OR. Solver % MeshChanged ) THEN
     N = Solver % Mesh % MaxElementDOFs

     IF ( AllocationsDone ) THEN
        DEALLOCATE( FORCE, STIFF, WallVelocity )
     END IF

     ALLOCATE( &
          FORCE( 2*N ),        &
          STIFF( 2*N,2*N ),    &
          WallVelocity(3,N), STAT=istat )

     IF ( istat /= 0 ) THEN
        CALL Fatal( 'HelmholtzSolve', 'Memory allocation error.' )
     END IF

     AllocationsDone = .TRUE.
  END IF
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
! Do some additional initialization, and go for it
!------------------------------------------------------------------------------
  SolverParams => GetSolverParams()
  NonlinearIter = GetInteger( SolverParams, &
       'Nonlinear System Max Iterations', Found )

  IF ( .NOT.Found ) NonlinearIter = 1
  Bubbles = GetLogical( SolverParams, 'Bubbles', Found )

! Initially density was not used in the Helmholtz equation. However, if there
! are several different densities, it must be used and hence it was added later.
! Now, a Fatal is returned if not given.
!---------------------------------------------------------------------------------------
  UseDensity = .TRUE.

  ! This flag could be needed in FSI iterations, for example. This is for historical reasons.
  CALL ListAddLogical( SolverParams,'Use Density', UseDensity )

  n = GetElementNOFNodes()
  Simulation => GetSimulation()
  dim = CoordinateSystemDimension()
  GotFrequency = .FALSE.

  ! Check for flow or structure interface
  !--------------------------------------------------------
  WallVelocity = 0.0_dp
  ImUnit = CMPLX(0.0d0,1.0d0,KIND=dp)
  PresPerm => Solver % Variable % Perm

  AnyFlowInterface = ListCheckPresentAnyBC(Model,'Flow Interface')
  AnyStructureInterface = ListCheckPresentAnyBC(Model,'Structure Interface')

  IF( AnyFlowInterface ) THEN
    VarName = GetString( SolverParams,'Velocity Variable Name',Found)
    IF(.NOT. Found ) VarName = 'flow'
    FlowSol => VariableGet( Solver % Mesh % Variables,VarName )
    IF ( ASSOCIATED(FlowSol) ) THEN
      Flow => FlowSol % Values
      FlowPerm => FlowSol % Perm
      FlowDofs = FlowSol % Dofs
    ELSE
      CALL Fatal('HelmholtzSolver','No flow variable associated:'//TRIM(VarName))
    END IF
    IF( FlowDofs /= 2*dim ) THEN
      CALL Fatal('HelmholtzSolver','Harmonic flow field should have 2*dim components')
    END IF
  END IF

  IF( AnyStructureInterface ) THEN
    VarName = GetString( SolverParams,'Displacement Variable Name',Found)
    IF(.NOT. Found ) VarName = 'displacement'
    DispSol => VariableGet( Solver % Mesh % Variables,VarName )
    IF ( ASSOCIATED(DispSol) ) THEN
      Disp => DispSol % Values
      DispPerm => DispSol % Perm
      DispDofs = DispSol % Dofs
    ELSE
      CALL Fatal('HelmholtzSolver','No displacement variable associated:'//TRIM(VarName))
    END IF

    DispMode = -1
    NoEigen = GetInteger( SolverParams,'Displacement Variable EigenMode',Found)
    IF( NoEigen > 0 ) THEN
      IF( NoEigen > SIZE(DispSol % EigenValues)) THEN
        CALL Fatal('HelmholtzSolver','Requested eigenmode does not exist')
      END IF
      DispEigen => DispSol % EigenVectors(NoEigen,:)
      IF( GetLogical( SolverParams,'Displacement Variable Frequency',Found) ) THEN
        AngularFrequency = SQRT( DispSol % EigenValues(NoEigen))
        GotFrequency = .TRUE.
      END IF
      IF( DispDofs < dim ) THEN
        CALL Fatal('HelmholtzSolver','Eigenmode displacement field should have at least 1*dim components')
      END IF
      DispMode = 1
    ELSE
      IF( DispDofs == 2*dim ) THEN
        DispMode = 2
        CONTINUE
      ELSE IF( DispDofs == dim ) THEN
        DispSolIm => VariableGet( Solver % Mesh % Variables,TRIM(VarName)//' im' )
        DispMode = 3
        IF ( ASSOCIATED(DispSolIm) ) THEN
          DispIm => DispSolIm % Values
          DispMode = 4
        END IF
      ELSE
        CALL Fatal('HelmholtzSolver','Harmonic displacement field should have n*dim components')
      END IF
    END IF
    IF( DispMode == -1 ) THEN
      CALL Fatal('HelmholtzSolver','Could not determine displacement mode!')
    END IF

  END IF


  ! Figure out angular frequency and save it for SaveScalars:
  !----------------------------------------------------------
  IF(.NOT. GotFrequency ) THEN
    AngularFrequency = GetAngularFrequency(Found = GotFrequency )
  END IF

  IF(.NOT. GotFrequency ) THEN
    CALL Fatal('HelmholtzSolver','Could not figure out Frequency!')
  END IF

  CALL ListAddConstReal( Model % Simulation, 'res: Frequency', AngularFrequency /(2*PI) )


  ! Check if a special preconditioner is applied in an iterative strategy:
  !-----------------------------------------------------------------------
  ShiftCoeff = GetCReal(SolverParams, 'Linear System Preconditioning Damp Coefficient', UsePrecShift)
  ShiftCoeff = CMPLX(REAL(ShiftCoeff), &
      GetCReal(SolverParams, 'Linear System Preconditioning Damp Coefficient Im', Found),KIND=dp)
  UsePrecShift = UsePrecShift .OR. Found

  IF(UsePrecShift) THEN
    IF(ListGetString(SolverParams,'Linear System Solver',Found ) /= 'iterative') THEN
      CALL Warn('HelmholtzSolver','Damped preconditioning makes sence only for iterative methods, canceling!')
      UsePrecShift = .FALSE.
    ELSE
      CALL Info('HelmholtzSolver','Generating special precondining matrix',Level=12)
    END IF
  END IF


  ! Check whether the equation lives on a convection field
  !-------------------------------------------------------
  UseConvection = ListCheckPrefixAnyMaterial( Model,'Convection Velocity')

  ! Initialize the handles in serial. They are shared by the threads of the assembly.
  !----------------------------------------------------------------------------------
  ! No UnfoundFatal as the same handles are used for the parents of the boundary elements. 
  ! The parent may be in a body where there is no such material property.
  CALL ListInitElementKeyword( Sound_h,'Material','Sound Speed')
  CALL ListInitElementKeyword( Dens_h,'Material','Density')
  CALL ListInitElementKeyword( Damp_h,'Material','Sound Damping')
  CALL ListInitElementKeyword( Src_h(1),'Body Force','Pressure Source 1')
  CALL ListInitElementKeyword( Src_h(2),'Body Force','Pressure Source 2')
  CALL ListInitElementKeyword( Flux_h(1),'Boundary Condition','Wave Flux 1')
  CALL ListInitElementKeyword( Flux_h(2),'Boundary Condition','Wave Flux 2')
  CALL ListInitElementKeyword( Imp_h(1),'Boundary Condition','Wave Impedance 1')
  CALL ListInitElementKeyword( Imp_h(2),'Boundary Condition','Wave Impedance 2')
  CALL ListInitElementKeyword( PlaneWave_h,'Boundary Condition','Plane Wave BC')
  CALL ListInitElementKeyword( ConvVelo_h,'Material','Convection Velocity',InitVec3D=.TRUE.)


!------------------------------------------------------------------------------
! Iterate over any nonlinearity of material or source
!------------------------------------------------------------------------------
  Norm = Solver % Variable % Norm
  totat = 0.0d0
  totst = 0.0d0

  CALL DefaultStart()

  DO iter=1,NonlinearIter
!------------------------------------------------------------------------------
     at  = CPUTime()
     at0 = RealTime()

     CALL Info( 'HelmholtzSolve', ' ', Level=4 )
     CALL Info( 'HelmholtzSolve', '-------------------------------------', Level=4 )
     WRITE( Message, * ) 'Helmholtz iteration', iter
     CALL Info( 'HelmholtzSolve', Message, Level=4 )
     WRITE( Message, * ) 'Frequency (Hz): ', AngularFrequency/(2*PI)
     CALL Info( 'HelmholtzSolve', Message, Level=4 )
     CALL Info( 'HelmholtzSolve', '-------------------------------------', Level=4 )
     CALL Info( 'HelmholtzSolve', ' ', Level=4 )
     CALL Info( 'HelmholtzSolve', 'Starting Assembly', Level=4 )

     CALL DefaultInitialize()
!
!    Do the bulk assembly:
!    ---------------------

     ! The element matrices are computed by the threads. The gluing to the global matrix
     ! is done one thread at a time, as the glueing of complex matrices is not thread safe.
     !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(t, Element, n, nd)
     DO t=1,Solver % NumberOfActiveElements
        Element => GetActiveElement(t)
        n  = GetElementNOFNodes(Element)
        nd = GetElementNOFDOFs(Element)
        CALL BulkElement( Element, n, nd )
     END DO
     !$OMP END PARALLEL DO

     CALL DefaultFinishBulkAssembly()

!---------------------------------------------------------------------------
! Standard Neumann & Newton BCs:
!---------------------------------------------------------------------------

     !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(t, Element, n, nd, BC)
     DO t=1, Solver % Mesh % NumberOfBoundaryElements
        Element => GetBoundaryElement(t)
        BC => GetBC(Element)
        IF ( ASSOCIATED( BC ) ) THEN
          IF ( .NOT.ActiveBoundaryElement(Element) ) CYCLE
          n  = GetElementNOFNodes(Element)
          nd = GetElementNOFDOFs(Element)
          CALL BCElement( Element, n, nd )
        END IF
     END DO
     !$OMP END PARALLEL DO

!-----------------------------------------------------------------------------
! Boundary conditions on harmonic flow or structure interfaces
!-----------------------------------------------------------------------------

     IF( AnyStructureInterface .OR. AnyFlowInterface ) THEN
       DO t=1, Solver % Mesh % NumberOfBoundaryElements
         Element => GetBoundaryElement(t)
         IF ( .NOT.ActiveBoundaryElement() ) CYCLE
         n = GetElementNOFNodes()
         IF ( GetElementFamily() == 1 ) CYCLE
         BC => GetBC()
         IF( .NOT. ASSOCIATED( BC ) ) CYCLE

         FlowInterface = ListGetLogical( BC, 'Flow Interface', Found )
         StructureInterface = ListGetLogical( BC, 'Structure Interface', Found )

         IF ( .NOT. (FlowInterface .OR. StructureInterface) ) CYCLE

         IF( FlowInterface ) THEN
           IF ( ANY( FlowPerm( Element % NodeIndexes(1:n) ) == 0 ) ) THEN
             CALL Fatal( 'HelmholtzSolve', 'Flow solution is not available on boundary')
           END IF
           DO j=1,n
             k = FlowPerm( Element % NodeIndexes(j) )
             DO l=1,dim
               WallVelocity(l,j) = Flow( (k-1)*FlowDofs + 2*l-1 ) + &
                   ImUnit * Flow( (k-1)*FlowDofs + 2*l )
             END DO
           END DO
         ELSE IF( StructureInterface ) THEN
           IF ( ANY( DispPerm( Element % NodeIndexes(1:n) ) == 0 ) ) THEN
             CALL Fatal( 'HelmholtzSolve', 'Displacement solution is not available on boundary')
           END IF

           DO j=1,n
             k = DispPerm( Element % NodeIndexes(j) )
             DO l=1,dim
               IF( DispMode == 1 ) THEN
                 cu = DispEigen( (k-1)*DispDofs + l )
               ELSE IF( DispMode == 2 ) THEN
                 cu = CMPLX( Disp( (k-1)*DispDofs + 2*l-1 ), Disp( (k-1)*DispDofs + 2*l ),KIND=dp )
               ELSE IF( DispMode == 3 ) THEN
                 cu = CMPLX( Disp( (k-1)*DispDofs + l ), 0.0_dp,KIND=dp )
               ELSE
                 cu = CMPLX( Disp( (k-1)*DispDofs + l ),  DispIm( (k-1)*DispDofs + l ),KIND=dp )
               END IF

               WallVelocity(l,j) = cu
             END DO
           END DO
           WallVelocity = ImUnit * AngularFrequency * WallVelocity
         END IF

         ! As the density is used everywhere, then it is actually eliminated here.
         !------------------------------------------------------------------------
         CALL LocalInterfaceMatrix(  STIFF, FORCE, AngularFrequency, &
             Element, n, WallVelocity )

         CALL DefaultUpdateEquations( STIFF, FORCE )
       END DO
     END IF


!------------------------------------------------------------------------------

     CALL DefaultFinishAssembly()
     CALL Info( 'HelmholtzSolve', 'Assembly done', Level=4 )

     CALL DefaultDirichletBCs()
!
!    Solve the system and we are done:
!    ---------------------------------
     at = RealTime() - at0   ! wall clock, so that the threading shows
     st = CPUTime()
     Norm = DefaultSolve()

     st = CPUTIme()-st
     totat = totat + at
     totst = totst + st
     WRITE( Message, '(a,i4,a,F8.2,F8.2)') 'iter: ',iter,' Assembly: (s)', at, totat
     CALL Info( 'HelmholtzSolve', Message, Level=4 )
     WRITE( Message, '(a,i4,a,F8.2,F8.2)') 'iter: ',iter,' Solve:    (s)', st, totst
     CALL Info( 'HelmholtzSolve', Message, Level=4 )

!------------------------------------------------------------------------------

     IF( Solver % Variable % NonlinConverged == 1 ) EXIT

!------------------------------------------------------------------------------
  END DO ! of nonlinear iteration
!------------------------------------------------------------------------------

  CALL DefaultFinish()


CONTAINS


!------------------------------------------------------------------------------
!> The element matrix of a bulk element. This is called by the threads, so everything that
!> is needed is allocated here. The glueing to the global matrix is done one thread at a time.
!------------------------------------------------------------------------------
  SUBROUTINE BulkElement( Element, n, nd )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n, nd
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp), ALLOCATABLE :: BSTIFF(:,:), BPREC(:,:), BFORCE(:)
    INTEGER :: nm

    nm = MAX( nd, 2*n )
    ALLOCATE( BSTIFF(nm,nm), BFORCE(nm) )
    IF( UsePrecShift ) THEN
      ALLOCATE( BPREC(nm,nm) )
    ELSE
      ALLOCATE( BPREC(1,1) )
    END IF

    CALL LocalMatrix( BSTIFF, BPREC, BFORCE, Element, n, nd )

    !$OMP CRITICAL (HelmholtzGlue)
    CALL DefaultUpdateEquations( BSTIFF, BFORCE, UElement=Element )
    !$OMP END CRITICAL (HelmholtzGlue)

  END SUBROUTINE BulkElement


!------------------------------------------------------------------------------
!> The element matrix of a boundary element, for the threads.
!------------------------------------------------------------------------------
  SUBROUTINE BCElement( Element, n, nd )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n, nd
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp), ALLOCATABLE :: BSTIFF(:,:), BFORCE(:)

    ALLOCATE( BSTIFF(nd,nd), BFORCE(nd) )

    CALL LocalMatrixBoundary( BSTIFF, BFORCE, Element, n, nd )

    !$OMP CRITICAL (HelmholtzGlue)
    CALL DefaultUpdateEquations( BSTIFF, BFORCE, UElement=Element )
    !$OMP END CRITICAL (HelmholtzGlue)

  END SUBROUTINE BCElement


!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrix( STIFF, PREC, FORCE, Element, n, nd )
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp) :: STIFF(:,:), PREC(:,:), FORCE(:)
    INTEGER :: n, nd
    TYPE(Element_t), POINTER :: Element
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(2*nd),dBasisdx(2*nd,3)
    REAL(KIND=dp) :: SqrtElementMetric,U,V,W,S,WaveNumber,M,D,L1,L2
    REAL(KIND=dp) :: DiffCoef(3,3), Velo(3), Rho, SoundSpeed
    COMPLEX(KIND=dp) :: A, B, ConvCoef
    LOGICAL :: Stat, Found
    INTEGER :: i,j,k,p,q,t,dim, NBasis, CoordSys
    TYPE(GaussIntegrationPoints_t) :: IntegStuff
    REAL(KIND=dp) :: X,Y,Z,Metric(3,3),SqrtMetric,Symb(3,3,3),dSymb(3,3,3,3)
    TYPE(Nodes_t) :: Nodes
!------------------------------------------------------------------------------
    dim = CoordinateSystemDimension()
    CoordSys = CurrentCoordinateSystem()

    Metric = 0.0_dp
    Metric(1,1) = 1.0_dp
    Metric(2,2) = 1.0_dp
    Metric(3,3) = 1.0_dp

    STIFF = 0.0_dp
    FORCE = 0.0_dp
    IF (UsePrecShift) PREC = 0.0_dp
    DiffCoef = 0.0_dp

    CALL GetElementNodes( Nodes, UElement=Element )

    IF ( Bubbles ) THEN
       IntegStuff = GaussPoints( Element, Element % TYPE % GaussPoints2 )
       NBasis = 2*n
    ELSE
       NBasis = nd
       IntegStuff = GaussPoints( Element )
    END IF

    DO t=1,IntegStuff % n
       U = IntegStuff % u(t)
       V = IntegStuff % v(t)
       W = IntegStuff % w(t)
       S = IntegStuff % s(t)

       stat = ElementInfo( Element, Nodes, U, V, W, SqrtElementMetric, &
            Basis, dBasisdx, Bubbles=Bubbles )

       s = s * SqrtElementMetric

       IF ( CoordSys /= Cartesian ) THEN
          X = SUM( Nodes % X(1:n) * Basis(1:n) )
          Y = SUM( Nodes % Y(1:n) * Basis(1:n) )
          Z = SUM( Nodes % Z(1:n) * Basis(1:n) )
          CALL CoordinateSystemInfo( Metric,SqrtMetric,Symb,dSymb,X,Y,Z )
          s = s * SqrtMetric
       END IF

       SoundSpeed = ListGetElementReal( Sound_h, Basis, Element, Found, GaussPoint=t )
       IF( .NOT. Found ) CALL Fatal('HelmholtzSolve','Sound Speed not found in material')
       WaveNumber = AngularFrequency / SoundSpeed

       D  =  WaveNumber * ListGetElementReal( Damp_h, Basis, Element, Found, GaussPoint=t )
       M  = -WaveNumber**2

       L1 = ListGetElementReal( Src_h(1), Basis, Element, Found, GaussPoint=t )
       L2 = ListGetElementReal( Src_h(2), Basis, Element, Found, GaussPoint=t )

       Rho = ListGetElementReal( Dens_h, Basis, Element, Found, GaussPoint=t )
       IF( .NOT. Found ) CALL Fatal('HelmholtzSolve','Density not found in material')

       DO i = 1,dim
         DiffCoef(i,i) = 1.0_dp
       END DO

       IF( UseConvection ) THEN
         ConvCoef = 2.0_dp * SQRT((-1.0_dp,0.0_dp)) * WaveNumber
         Velo = ListGetElementReal3D( ConvVelo_h, Basis, Element, Found, GaussPoint=t )
         Velo = Velo / SoundSpeed

         DO i = 1,dim
           DO j = 1,dim
             DiffCoef(i,j) = DiffCoef(i,j) - Velo(i)*Velo(j)
           END DO
         END DO
       END IF

       DO p=1,NBasis
          DO q=1,NBasis
             A = CMPLX( M, D,KIND=dp ) * Basis(q) * Basis(p)

             IF (UsePrecShift) THEN
               B = -M * ShiftCoeff * Basis(q) * Basis(p)
               PREC(p,q) = PREC(p,q) + s * B / Rho
             END IF

             DO i=1,dim
               IF( UseConvection ) THEN
                 A = A + ConvCoef * Velo(i) * dBasisdx(q,i) * Basis(p)
               END IF
               DO j=1,dim
                 DO k = 1,dim
                   A = A + Metric(i,j) * DiffCoef(i,k) * dBasisdx(q,k) * dBasisdx(p,j)
                 END DO
               END DO
             END DO

             A = A / Rho
             STIFF(p,q) = STIFF(p,q) + s * A
          END DO

          B = Basis(p) * CMPLX( L1,L2,KIND=dp )
          B = B / Rho
          FORCE(p) = FORCE(p) + s * B
       END DO
    END DO

    IF (UsePrecShift) THEN
      PREC = STIFF + PREC
      !$OMP CRITICAL (HelmholtzGlue)
      IF (Bubbles) THEN
        CALL CondensateP(n, n, PREC)
        CALL DefaultUpdatePrec(PREC(1:n,1:n), UElement=Element)
      ELSE
        CALL DefaultUpdatePrec(PREC(1:NBasis,1:NBasis), UElement=Element)
      END IF
      !$OMP END CRITICAL (HelmholtzGlue)
    END IF

    IF ( Bubbles ) THEN
       CALL CondensateP( n, n, STIFF, FORCE )
    END IF

!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrix
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE LocalMatrixBoundary( STIFF, FORCE, Element, n, nd )
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp) :: STIFF(:,:), FORCE(:)
    INTEGER :: n,nd
    TYPE(Element_t), POINTER :: Element
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: SqrtElementMetric,U,V,W,S,Impedance1,Impedance2,L1,L2
    REAL(KIND=dp) :: Basis(nd),dBasisdx(nd,3),X,Y,Z
    REAL(KIND=dp) :: Normal(3), Velo(3), NormVelo, TangVelo(3), Rho, SoundSpeed
    REAL(KIND=dp) :: Metric(3,3),SqrtMetric,Symb(3,3,3),dSymb(3,3,3,3)
    COMPLEX(KIND=dp) :: A, B, Admittance
    LOGICAL :: Stat, Found, PlaneWave
    INTEGER :: i,p,q,t,dim,CoordSys
    TYPE(GaussIntegrationPoints_t) :: IntegStuff
    TYPE(Nodes_t) :: Nodes
!------------------------------------------------------------------------------
    dim = CoordinateSystemDimension()
    CoordSys = CurrentCoordinateSystem()

    STIFF = 0.0d0
    FORCE = 0.0d0

    CALL GetElementNodes( Nodes, UElement=Element )

    PlaneWave = ListGetElementLogical( PlaneWave_h, Element, Found )

    ! The material properties are taken from the parents. The handles remember the values
    ! of the previous element, which may have the same parent but different nodes.
    CALL ListRefreshHandle( Dens_h )
    CALL ListRefreshHandle( Sound_h )
    IF( UseConvection ) THEN
      CALL ListRefreshHandle( ConvVelo_h )
    END IF

    IntegStuff = GaussPoints( Element )

    DO t=1,IntegStuff % n
       U = IntegStuff % u(t)
       V = IntegStuff % v(t)
       W = IntegStuff % w(t)
       S = IntegStuff % s(t)

       stat = ElementInfo( Element, Nodes, U, V, W, SqrtElementMetric, &
              Basis, dBasisdx )

       s = s * SqrtElementMetric

       IF ( CoordSys /= Cartesian ) THEN
          X = SUM( Nodes % X(1:n) * Basis(1:n) )
          Y = SUM( Nodes % Y(1:n) * Basis(1:n) )
          Z = SUM( Nodes % Z(1:n) * Basis(1:n) )
          CALL CoordinateSystemInfo( Metric,SqrtMetric,Symb,dSymb,X,Y,Z )
          s = s * SqrtMetric
       END IF

       Normal = Normalvector(Element, Nodes, U, V, .TRUE.)

       Impedance1 = ListGetElementReal( Imp_h(1), Basis, Element, Found, GaussPoint=t )
       Impedance2 = ListGetElementReal( Imp_h(2), Basis, Element, Found, GaussPoint=t )
       IF( PlaneWave ) THEN
         Impedance1 = ListGetElementRealParent( Sound_h, Basis, Element, Found )
         Impedance2 = 0.0_dp
       END IF

       IF ( ABS(Impedance1) < AEPS .AND. ABS(Impedance2) < AEPS) THEN
         Admittance = CMPLX(0.0d0,0.0d0,KIND=dp)
       ELSE
         Admittance = CMPLX(0.0d0,1.0d0,KIND=dp) * AngularFrequency / CMPLX(Impedance1, Impedance2,KIND=dp)
       END IF

       Rho = ListGetElementRealParent( Dens_h, Basis, Element, Found )
       IF( .NOT. Found ) THEN
         CALL Fatal('HelmholtzSolve','Density is needed in the material of the parent of a boundary element')
       END IF

       IF( UseConvection ) THEN
         SoundSpeed = ListGetElementRealParent( Sound_h, Basis, Element, Found )
         Velo = ListGetElementReal3DParent( ConvVelo_h, Basis, Element, Found, GaussPoint=t )
         Velo = Velo / SoundSpeed
         NormVelo = SUM( Normal(1:dim) * Velo(1:dim) )
         TangVelo = Velo - Normal * NormVelo
       END IF

       L1 = ListGetElementReal( Flux_h(1), Basis, Element, Found, GaussPoint=t )
       L2 = ListGetElementReal( Flux_h(2), Basis, Element, Found, GaussPoint=t )

       DO p=1,nd
          DO q=1,nd
             A = Admittance * Basis(q)*Basis(p)
             IF( UseConvection ) THEN
               A = A - NormVelo * Admittance * Basis(q)*Basis(p)
               A = A + SUM( TangVelo(1:dim) * dBasisdx(q,1:dim) ) * Basis(p)
             END IF
             A = A / Rho
             STIFF(p,q) = STIFF(p,q) + s * A
          END DO

          B = Basis(p) * CMPLX(L1,L2,KIND=dp)
          B = B / Rho
          FORCE(p) = FORCE(p) + s * B
       END DO
    END DO

    IF (UsePrecShift) THEN
      !$OMP CRITICAL (HelmholtzGlue)
      CALL DefaultUpdatePrec(STIFF(1:nd,1:nd), UElement=Element)
      !$OMP END CRITICAL (HelmholtzGlue)
    END IF

!------------------------------------------------------------------------------
  END SUBROUTINE LocalMatrixBoundary
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE LocalInterfaceMatrix(  STIFF, FORCE, AngularFrequency, &
              Element, n, WallVelo )
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp) :: STIFF(:,:), FORCE(:)
    REAL(KIND=dp) :: AngularFrequency
    COMPLEX(KIND=dp) :: WallVelo(:,:)
    INTEGER :: n
    TYPE(Element_t), TARGET :: Element
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: SqrtElementMetric,U,V,W,S,Impedance1,Impedance2,L1,L2
    REAL(KIND=dp) :: Basis(n),dBasisdx(n,3),X,Y,Z
    REAL(KIND=dp) :: Metric(3,3),SqrtMetric,Symb(3,3,3),dSymb(3,3,3,3)
    REAL(KIND=dp) :: Normal(3)
    COMPLEX(KIND=dp) :: A, Admittance, NormVelo
    LOGICAL :: Stat
    INTEGER :: i,p,q,t,dim,CoordSys
    TYPE(GaussIntegrationPoints_t) :: IntegStuff

    TYPE(Nodes_t) :: Nodes
    SAVE Nodes
!------------------------------------------------------------------------------
    dim = CoordinateSystemDimension()
    CoordSys = CurrentCoordinateSystem()

    STIFF = 0.0d0
    FORCE = 0.0d0
!------------------------------------------------------------------------------
!   Numerical integration
!------------------------------------------------------------------------------
    CALL GetElementNodes( Nodes )
    IntegStuff = GaussPoints( Element )
!------------------------------------------------------------------------------
    DO t=1,IntegStuff % n
       U = IntegStuff % u(t)
       V = IntegStuff % v(t)
       W = IntegStuff % w(t)
       S = IntegStuff % s(t)
!------------------------------------------------------------------------------
!      Basis function values & derivatives at the integration point
!------------------------------------------------------------------------------
       stat = ElementInfo( Element, Nodes, U, V, W, SqrtElementMetric, &
              Basis, dBasisdx )

       s = s * SqrtElementMetric

       IF ( CoordSys /= Cartesian ) THEN
          X = SUM( Nodes % X(1:n) * Basis(1:n) )
          Y = SUM( Nodes % Y(1:n) * Basis(1:n) )
          Z = SUM( Nodes % Z(1:n) * Basis(1:n) )
          CALL CoordinateSystemInfo( Metric,SqrtMetric,Symb,dSymb,X,Y,Z )
          s = s * SqrtMetric
       END IF

       Normal = Normalvector(Element, Nodes, U, V, .TRUE.)

       NormVelo = 0.0_dp
       DO i=1,dim
         NormVelo = NormVelo + Normal(i) * SUM( WallVelo(i,1:n) * Basis(1:n) )
       END DO

!------------------------------------------------------------------------------
       DO p=1,n
         FORCE(p) = FORCE(p) - s * Basis(p) * &
             ImUnit * AngularFrequency * NormVelo
       END DO
!------------------------------------------------------------------------------
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE LocalInterfaceMatrix
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
END SUBROUTINE HelmholtzSolver
!------------------------------------------------------------------------------

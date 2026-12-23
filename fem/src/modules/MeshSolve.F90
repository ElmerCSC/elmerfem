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
! *  Original Date: 10 May 2000
! *
! *****************************************************************************/

!------------------------------------------------------------------------------
!> Initialization for the primary solver i.e. MeshSolver.
!------------------------------------------------------------------------------
 SUBROUTINE MeshSolver_Init( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t)  :: Model
  TYPE(Solver_t) :: Solver
  LOGICAL ::  TransientSimulation
  REAL(KIND=dp) :: dt
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: Params
  INTEGER :: dim
  LOGICAL :: Found, Calculate

  Params => GetSolverParams()
  dim = CoordinateSystemDimension()

  Calculate = ListGetLogical( Params,'Compute Mesh Velocity',Found )
  IF(.NOT. Found ) Calculate = .TRUE.

  IF( Calculate ) THEN
    IF( TransientSimulation ) THEN
      IF( dim == 2 ) THEN
        CALL ListAddString( Params,&
            NextFreeKeyword('Exported Variable',Params),&
            '-dofs 2 Mesh Velocity')
      ELSE
        CALL ListAddString( Params,&
            NextFreeKeyword('Exported Variable',Params),&
            '-dofs 3 Mesh Velocity')
      END IF
    END IF
  END IF

END SUBROUTINE MeshSolver_Init


!------------------------------------------------------------------------------
!> Subroutine for extending displacement in mesh smoothly over
!> the domain. The intended use of the solver is in fluid-structure interaction,
!> for example. In transient cases the solver also computes the mesh velocity.
!> This is a dynamically loaded solver with a standard interface.
!> May be also loaded internally to mimic the old static implementation.
!> \ingroup Solvers
!------------------------------------------------------------------------------
 SUBROUTINE MeshSolver( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t)  :: Model
  TYPE(Solver_t) :: Solver
  LOGICAL ::  TransientSimulation
  REAL(KIND=dp) :: dt
!------------------------------------------------------------------------------
!    Local variables
!------------------------------------------------------------------------------
  INTEGER :: i,j,k,l,m,n,nd,nb,t,DOFs,STDOFs,LocalNodes,istat,iter,maxIter

  TYPE(Element_t),POINTER :: Element
  TYPE(ValueList_t),POINTER :: Material, BC
  REAL(KIND=dp) :: maxu, Unorm
  TYPE(Variable_t), POINTER :: StressSol, MeshSol
  REAL(KIND=dp), POINTER :: MeshUpdate(:),Displacement(:), &
       MeshVelocity(:)

  INTEGER, POINTER :: MeshPerm(:), StressPerm(:), MeshVeloPerm(:)
  INTEGER, ALLOCATABLE :: TPerm(:)

  LOGICAL :: GotForceBC, Found, ComputeMeshVelocity, DisplaceFirst, &
      SkipFirstMeshVelocity, FirstTime, &
      SkipDisplace, DoIt
  REAL(KIND=dp),ALLOCATABLE:: STIFF(:,:),&
       LOAD(:,:),FORCE(:), Alpha(:,:), Beta(:)
  TYPE(ValueHandle_t), SAVE :: Young_h, MeshYoung_h, Poisson_h, MeshPoisson_h
  INTEGER :: dim
  REAL(KIND=dp) :: at,at0

  ! The SAVEd work arrays are shared by all instances of this solver, so they
  ! are resized as needed. Per-instance "first call" is Solver % TimesVisited.
  ! STIFF, FORCE, LOAD, Alpha and Beta are used by the serial boundary loop only.
  SAVE STIFF, LOAD, FORCE, MeshVelocity, MeshVeloPerm, TPerm, Alpha, Beta

!------------------------------------------------------------------------------
! Get variables needed for solution
!------------------------------------------------------------------------------
  IF ( .NOT. ASSOCIATED( Solver % Matrix ) ) RETURN

  FirstTime = ( Solver % TimesVisited == 0 )

  NULLIFY( MeshVelocity )
  IF ( TransientSimulation ) THEN
    MeshSol      => VariableGet( Solver % Mesh % Variables, 'Mesh Velocity' )
    IF( ASSOCIATED( MeshSol ) ) THEN
      MeshVelocity => MeshSol % Values
      MeshVeloPerm => MeshSol % Perm
    END IF
  END IF

  MeshSol => Solver % Variable
  MeshPerm      => MeshSol % Perm
  STDOFs        =  MeshSol % DOFs
  MeshUpdate    => MeshSol % Values

  LocalNodes = COUNT( MeshPerm > 0 )
  IF ( LocalNodes <= 0 ) RETURN

  dim = CoordinateSystemDimension()
  IF( STDOFs < dim ) THEN
    CALL Warn('MeshSolve','Displacement dofs smaller than dim, assuming reduced dimension!')

    ! We can solve the equation also on a DIM-1 dimensional boundary of DIM dimensional object
    dim = STDOFs
  END IF


!------------------------------------------------------------------------------

  StressSol => VariableGet( Solver % Mesh % Variables, 'Displacement' )
  IF( ListGetLogical( Solver % Values,'Ignore Displacement',Found) ) THEN
    NULLIFY( StressSol )
  END IF

  DisplaceFirst = ListGetLogical( Solver % Values,'First Time Non-Zero', Found)
  SkipDisplace = ListGetLogical( Solver % Values,'Skip Displace Mesh',Found )

  IF( SkipDisplace ) THEN
    CALL Info('MeshSolver','Skipping the displacement of mesh!',Level=5)
  ELSE IF ( ASSOCIATED( StressSol ) )  THEN
     StressPerm   => StressSol % Perm
     STDOFs       =  StressSol % DOFs
     Displacement => StressSol % Values

     IF( ALLOCATED(TPerm) ) THEN
        IF( SIZE(TPerm) /= SIZE(MeshPerm) ) DEALLOCATE( TPerm )
     END IF
     IF( .NOT. ALLOCATED(TPerm) ) THEN
        ALLOCATE( TPerm( SIZE(MeshPerm) ), STAT=istat )
        IF ( istat /= 0 ) THEN
           CALL Fatal( 'MeshSolve', 'Memory allocation error.' )
        END IF
     END IF

     TPerm = MeshPerm
     DO i=1,SIZE( MeshPerm )
        IF ( StressPerm(i) /= 0 .AND. MeshPerm(i) /= 0 ) TPerm(i) = 0
     END DO

     IF ( .NOT. FirstTime .OR. DisplaceFirst ) THEN
        CALL DisplaceMesh( Solver % Mesh, MeshUpdate, -1, TPerm,   STDOFs )
     END IF
     CALL DisplaceMesh( Solver % Mesh, Displacement,  -1, StressPerm, STDOFs )
  ELSE
     IF ( .NOT. FirstTime .OR. DisplaceFirst ) THEN
        CALL DisplaceMesh( Solver % Mesh, MeshUpdate, -1, MeshPerm, STDOFs )
     END IF
  END IF

!------------------------------------------------------------------------------
! Allocate some permanent storage, this is done first time only
!------------------------------------------------------------------------------
  N = Solver % Mesh % MaxElementDOFs
  IF( ALLOCATED(STIFF) ) THEN
     IF( SIZE(Beta) /= N .OR. SIZE(FORCE) /= STDOFs*N ) THEN
        DEALLOCATE( FORCE, Alpha, Beta, STIFF, LOAD, STAT=istat )
     END IF
  END IF

  IF ( .NOT. ALLOCATED(STIFF) ) THEN
     ALLOCATE( &
          Alpha(3,N), Beta(N), &
          FORCE( STDOFs*N ), STIFF( STDOFs*N,STDOFs*N ),  &
          LOAD( 4,N ),STAT=istat )

     IF ( istat /= 0 ) THEN
        CALL Fatal( 'MeshSolve', 'Memory allocation error.' )
     END IF
  END IF
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
! Do some additional initialization, and go for it
!------------------------------------------------------------------------------
  at  = CPUTime()
  at0 = RealTime()

  CALL Info( 'MeshSolve', ' ', Level=4 )
  CALL Info( 'MeshSolve', '-------------------------------------', Level=4 )
  CALL Info( 'MeshSolve', 'MESH UPDATE SOLVER:', Level=4 )
  CALL Info( 'MeshSolve', '-------------------------------------', Level=4 )
  CALL Info( 'MeshSolve', ' ', Level=4 )
  CALL Info( 'MeshSolve', 'Starting assembly...', Level=4 )
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------

  MaxIter = GetInteger(Solver % Values,'Nonlinear System Max Iterations',Found)
  IF(.NOT.Found) MaxIter = 1

  ! In some rare case we may have contact and then we need nonlinear iterations.
  !----------------------------------------------------------------------------
  CALL ListInitElementKeyword( MeshYoung_h,'Material','Mesh Elastic Modulus')
  CALL ListInitElementKeyword( Young_h,'Material','Youngs Modulus')
  CALL ListInitElementKeyword( MeshPoisson_h,'Material','Mesh Poisson Ratio')
  CALL ListInitElementKeyword( Poisson_h,'Material','Poisson Ratio')

  DO iter=1,MaxIter

    CALL DefaultInitialize()

    ! The element matrices are computed by the threads. The glueing to the global
    ! matrix is done one thread at a time.
    !$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(t, Element, n, nd, nb)
    DO t=1,Solver % NumberOfActiveElements
      Element => GetActiveElement(t)
      n  = GetElementNOFNodes(Element)
      nd = GetElementNOFDOFs(Element)
      nb = GetElementNOFBDOFs(Element)
      CALL BulkElement( Element, n, nd, nb )
    END DO
    !$OMP END PARALLEL DO

    CALL DefaultFinishBulkAssembly()


!------------------------------------------------------------------------------
!     Neumann & Newton boundary conditions
!------------------------------------------------------------------------------

    DoIt = ListCheckPresentAnyBC( Model,'Mesh Normal Force' ) .OR. &
        ListCheckPrefixAnyBC( Model,'Mesh Force' )

    IF( DoIt ) THEN
      DO t = 1, Solver % Mesh % NumberOfBoundaryElements

        Element => GetBoundaryElement(t)
        IF ( .NOT.ActiveBoundaryElement() ) CYCLE

        BC => GetBC()
        IF ( .NOT. ASSOCIATED(BC) ) CYCLE

!------------------------------------------------------------------------------
!        Force in given direction BC: \tau\cdot n = F
!------------------------------------------------------------------------------
        nd = GetElementNOFDOFs()
        n  = GetElementNOFNodes()
        nb = GetElementNOFBDOFs()

        LOAD = 0.0D0
        Alpha =  0.0D0
        DO i = 1, DIM
          Alpha(i,1:n) =  ListGetReal( BC, 'Mesh Penalty Factor '//TRIM(I2S(i)), n, Element % NodeIndexes, Found)
          IF (Found) THEN
            WRITE(Message,*) 'Mesh Penalty Factor '//TRIM(I2S(i))//' =', Alpha(i,1)
            CALL INFO("MeshSolve", Message, Level=20)
            !CALL INFO("MeshSolve"
          END IF
        END DO
        Beta       =  0.0D0

        GotForceBC = .FALSE.
        LOAD(1,1:n) =  GetReal( BC, 'Mesh Force 1', Found )
        GotForceBC = GotForceBC.OR.Found
        LOAD(2,1:n) =  GetReal( BC, 'Mesh Force 2', Found )
        GotForceBC = GotForceBC.OR.Found
        LOAD(3,1:n) =  GetReal( BC, 'Mesh Force 3', Found )
        GotForceBC = GotForceBC.OR.Found

        Beta(1:n) = GetReal( BC, 'Mesh Normal Force',Found )
        GotForceBC = GotForceBC.OR.Found

        IF ( .NOT.GotForceBC ) CYCLE

        CALL MeshBoundary( STIFF,FORCE, LOAD,Alpha,Beta,Element,n,nd,nb )

        CALL DefaultUpdateEquations( STIFF, FORCE )
      END DO
    END IF

!------------------------------------------------------------------------------

    CALL DefaultFinishBoundaryAssembly()

    CALL DefaultFinishAssembly()
    CALL Info( 'MeshSolve', 'Assembly done', Level=4 )

!------------------------------------------------------------------------------
! Dirichlet boundary conditions
!------------------------------------------------------------------------------
    CALL DefaultDirichletBCs()

!------------------------------------------------------------------------------
    CALL Info( 'MeshSolve', 'Set boundaries done', Level=4 )
!------------------------------------------------------------------------------
! Solve the system and check for convergence
!------------------------------------------------------------------------------
    UNorm = DefaultSolve()

    IF( DefaultConverged() ) EXIT
  END DO


  IF ( TransientSimulation ) THEN
    ComputeMeshVelocity = ListGetLogical( Solver % Values, 'Compute Mesh Velocity', Found )
    IF ( .NOT. Found ) ComputeMeshVelocity = .TRUE.
    SkipFirstMeshVelocity = .FALSE.
    IF (ComputeMeshVelocity .AND. FirstTime) THEN
       SkipFirstMeshVelocity = ListGetLogical( Solver % Values, 'Skip First Mesh Velocity', Found )
       IF (.NOT. Found ) THEN
          SkipFirstMeshVelocity = .FALSE.
       ELSE
          CALL INFO('MeshSolve', 'Skipping computation of initial Mesh Velocity', Level=3)
       END IF
    END IF

    IF ( ComputeMeshVelocity .AND. (.NOT.(SkipFirstMeshVelocity)) ) THEN
      k = MIN( SIZE(Solver % Variable % PrevValues,2), Solver % TimeLevels )

      j = ListGetInteger( Solver % Values,'Compute Mesh Velocity Order', Found)
      IF( Found ) THEN
        k = MIN( k, j )
      ELSE
        k = 1
      END IF

      DOFs = MeshSol % DOFs

      DO i=1,Solver % Mesh % NumberOfNodes
         IF(MeshVeloPerm(i) <= 0) CYCLE

         j = MeshPerm(i)*DOFs
         l = MeshVeloPerm(i)*DOFs

         SELECT CASE(k)
         CASE(0)
            MeshVelocity = 0._dp
         CASE(1)
            DO m=0,DOFs-1
               MeshVelocity(l-m) = ( MeshUpdate(j-m) - &
                    Solver % Variable % PrevValues(j-m,1) ) / dt
            END DO
         CASE(2)
            DO m=0,DOFs-1
               MeshVelocity(l-m) = ( &
                    MeshUpdate(j-m) - (4.0d0/3.0d0)*Solver % Variable % PrevValues(j-m,1) &
                    + (1.0d0/3.0d0)*Solver % Variable % PrevValues(j-m,2) ) / dt
            END DO
         CASE DEFAULT
            DO m=0,DOFs-1
               MeshVelocity(l-m) = ( &
                    MeshUpdate(j-m) - (18.0d0/11.0d0)*Solver % Variable % PrevValues(j-m,1) &
                    + ( 9.0d0/11.0d0)*Solver % Variable % PrevValues(j-m,2) &
                    - ( 2.0d0/11.0d0)*Solver % Variable % PrevValues(j-m,3) ) / dt
            END DO
         END SELECT
      END DO
    ELSE IF( ASSOCIATED( MeshVelocity ) .AND. (.NOT.(SkipFirstMeshVelocity)) ) THEN
      MeshVelocity = 0.0d0
    END IF
  END IF


  IF( SkipDisplace ) THEN
    CONTINUE
  ELSE IF ( ASSOCIATED( StressSol ) ) THEN
    CALL DisplaceMesh( Solver % Mesh, MeshUpdate,   1, TPerm,      STDOFs )
    CALL DisplaceMesh( Solver % Mesh, Displacement, 1, StressPerm, STDOFs, .FALSE.)
  ELSE
    CALL DisplaceMesh( Solver % Mesh, MeshUpdate,   1, MeshPerm,   STDOFs )
  END IF

  CONTAINS

!------------------------------------------------------------------------------
!> The element matrix of a bulk element. This is called by the threads, so everything that
!> is needed is allocated here. The glueing to the global matrix is done one thread at a time.
!------------------------------------------------------------------------------
   SUBROUTINE BulkElement( Element, n, nd, nb )
!------------------------------------------------------------------------------
     TYPE(Element_t), POINTER :: Element
     INTEGER :: n, nd, nb
!------------------------------------------------------------------------------
     REAL(KIND=dp), ALLOCATABLE :: BSTIFF(:,:), BFORCE(:)

     ALLOCATE( BSTIFF(dim*nd,dim*nd), BFORCE(dim*nd) )

     CALL LocalMatrix( BSTIFF, BFORCE, Element, n, nd, nb )

     !$OMP CRITICAL (MeshSolveGlue)
     CALL DefaultUpdateEquations( BSTIFF, BFORCE, UElement=Element )
     !$OMP END CRITICAL (MeshSolveGlue)

   END SUBROUTINE BulkElement


!------------------------------------------------------------------------------
   SUBROUTINE LocalMatrix( STIFF, FORCE, Element, n, nd, nb )
!------------------------------------------------------------------------------
     IMPLICIT NONE

     REAL(KIND=dp), TARGET :: STIFF(:,:), FORCE(:)
     INTEGER :: n,nd,nb
     TYPE(Element_t), POINTER :: Element
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: Basis(nd)
     REAL(KIND=dp) :: dBasisdx(nd,3),detJ

     REAL(KIND=dp) :: Lame1,Lame2,Poisson,Young

     REAL(KIND=dp), POINTER :: A(:,:)
     REAL(KIND=dp) :: s
     INTEGER :: i,j,p,q,t

     LOGICAL :: stat, Found
     TYPE(GaussIntegrationPoints_t) :: IntegStuff

     TYPE(Nodes_t) :: Nodes
!------------------------------------------------------------------------------

     CALL GetElementNodes( Nodes, Element )

     STIFF = 0.0d0
     FORCE = 0.0d0

     ! Integration stuff:
     ! ------------------
     IntegStuff = GaussPoints( Element )

     ! Now we start integrating:
     ! -------------------------
     DO t=1,IntegStuff % n

       ! Basis function values & derivatives at the integration point:
       !--------------------------------------------------------------
       stat = ElementInfo( Element,Nodes, IntegStuff % u(t), IntegStuff % v(t), &
             IntegStuff % w(t), detJ, Basis, dBasisdx )

       s = detJ * IntegStuff % s(t)

       ! Material parameters at the integration point:
       ! ---------------------------------------------
       Young = ListGetElementReal( MeshYoung_h, Basis, Element, Found, GaussPoint = t )
       IF( .NOT. Found ) Young = ListGetElementReal( Young_h, Basis, Element, Found, GaussPoint = t )
       IF( .NOT. Found ) Young = 1.0_dp

       Poisson = ListGetElementReal( MeshPoisson_h, Basis, Element, Found, GaussPoint = t )
       IF( .NOT. Found ) Poisson = ListGetElementReal( Poisson_h, Basis, Element, Found, GaussPoint = t )
       IF( .NOT. Found ) Poisson = 0.25_dp

       Lame1 = Young * Poisson / ((1.0d0 + Poisson) * (1.0d0 - 2.0d0*Poisson))
       Lame2 = Young / (2* (1.0d0 + Poisson))

       ! Loop over basis functions (of both unknowns and weights):
       ! ---------------------------------------------------------
       DO p=1,nd
       DO q=p,nd
          A => STIFF( dim*(p-1)+1:dim*p,dim*(q-1)+1:dim*q )
          DO i=1,dim
             DO j = 1,dim
                A(i,j) = A(i,j) + s * Lame1 * dBasisdx(q,j) * dBasisdx(p,i)
                A(i,i) = A(i,i) + s * Lame2 * dBasisdx(q,j) * dBasisdx(p,j)
                A(i,j) = A(i,j) + s * Lame2 * dBasisdx(q,i) * dBasisdx(p,j)
             END DO
          END DO
       END DO
       END DO
     END DO

     ! Assign the symmetric block:
     ! ---------------------------
     DO p=1,dim*nd
       DO q=1,p-1
         STIFF(p,q)=STIFF(q,p)
       END DO
     END DO

     IF ( nb == 0 ) THEN
       DO p=MAX(n+1,nd-Element % BDOFs+1),nd
         DO i=1,dim
            j = (p-1)*dim + i
            STIFF( j,: ) = 0.0d0
            STIFF( :,j ) = 0.0d0
            STIFF( j,j ) = 1.0d0
            FORCE( j )   = 0.0d0
         END DO
       END DO
     END IF
!------------------------------------------------------------------------------
 END SUBROUTINE LocalMatrix
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
 SUBROUTINE MeshBoundary( STIFF,FORCE,LOAD,NodalAlpha,NodalBeta,Element,n,nd,nb )
!------------------------------------------------------------------------------
   REAL(KIND=dp) :: STIFF(:,:),FORCE(:)
   REAL(KIND=dp) :: NodalAlpha(:,:),NodalBeta(:),LOAD(:,:)
   TYPE(Element_t), TARGET  :: Element
   INTEGER :: n,nd,nb
!------------------------------------------------------------------------------
   REAL(KIND=dp) :: Basis(nd)
   REAL(KIND=dp) :: dBasisdx(nd,3),detJ

   REAL(KIND=dp) :: u,v,w,s
   REAL(KIND=dp) :: Alpha(3),Beta,Normal(3),LoadAtIP(3)

   INTEGER :: i,t,q,p

   LOGICAL :: stat

   TYPE(GaussIntegrationPoints_t), TARGET :: IntegStuff

   TYPE(Nodes_t)    :: Nodes
   SAVE Nodes
!------------------------------------------------------------------------------

   CALL GetElementNodes( Nodes )

   FORCE = 0.0D0
   STIFF = 0.0D0
!
!  Integration stuff
!
   IntegStuff = GaussPoints( Element )
!
!  Now we start integrating
!
   DO t=1,IntegStuff % n

     u = IntegStuff % u(t)
     v = IntegStuff % v(t)
     w = IntegStuff % w(t)

!------------------------------------------------------------------------------
!     Basis function values & derivatives at the integration point
!------------------------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, u, v, w, detJ, &
                 Basis, dBasisdx )

      s = detJ * IntegStuff % s(t)
!------------------------------------------------------------------------------
     LoadAtIP = 0.0D0
     DO i=1,dim
       LoadAtIP(i) = SUM( LOAD(i,1:n)*Basis )
       Alpha(i) = SUM( NodalAlpha(i,1:n)*Basis )
     END DO

     Normal = NormalVector( Element,Nodes,u,v,.TRUE. )
     LoadAtIP = LoadAtIP + SUM( NodalBeta(1:n)*Basis ) * Normal

     DO p=1,nd
       DO q=1,nd
         DO i=1,dim
           STIFF((p-1)*dim+i,(q-1)*dim+i) =  &
             STIFF((p-1)*dim+i,(q-1)*dim+i) + &
               s * Alpha(i) * Basis(q) * Basis(p)
         END DO
       END DO
     END DO

     DO q=1,nd
       DO i=1,dim
         FORCE((q-1)*dim+i) = FORCE((q-1)*dim+i) + &
                   s * Basis(q) * LoadAtIP(i)
       END DO
     END DO

   END DO

   IF ( nb == 0 ) THEN
     DO p=MAX(n+1,nd-Element % BDOFs+1),nd
       DO i=1,dim
          j = (p-1)*dim + i
          STIFF( j,: ) = 0.0d0
          STIFF( :,j ) = 0.0d0
          STIFF( j,j ) = 1.0d0
          FORCE( j )   = 0.0d0
       END DO
     END DO
   END IF

!------------------------------------------------------------------------------
 END SUBROUTINE MeshBoundary
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
END SUBROUTINE MeshSolver
!------------------------------------------------------------------------------

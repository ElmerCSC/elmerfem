!------------------------------------------------------------------------------
!> Utility for testing the projectors of nonconforming interfaces.
!> For each BC with the keyword "Check Target" create the projector and apply it
!> to functions for which the result is known to be exactly zero.
!> The norm is one plus the sum of errors.
!>
!> Keywords of the BC:
!>   Check Target  = Integer  : the master boundary
!>   Slave Function, Master Function = Real : function on both sides
!>   Edge Vector(3) = Real    : constant vector field on both sides, for edge dofs
!>   Check Sum     = Real     : optional sum of slave entries i.e. area for the weak, and
!>                              number of dofs for the strong projector.
!>   Check Child   = Logical  : there should also be a biorthogonal projector
!>   Check Dual    = Logical  : there should also be a dual projector
!------------------------------------------------------------------------------
SUBROUTINE MortarProjectorCheck( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  USE MortarUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t), TARGET :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(Matrix_t), POINTER :: P
  TYPE(ValueList_t), POINTER :: BC
  TYPE(Element_t), POINTER :: Element
  INTEGER :: i,k,t,trgt,n,nn,ne,nparents
  INTEGER, POINTER :: Inds(:)
  LOGICAL, ALLOCATABLE :: IsSlave(:)
  REAL(KIND=dp), ALLOCATABLE :: f(:), fm(:)
  REAL(KIND=dp) :: TotErr, SumRef
  LOGICAL :: Found, GotSum, Galerkin
!------------------------------------------------------------------------------
  Mesh => GetMesh()
  nn = Mesh % NumberOfNodes
  ne = Mesh % NumberOfEdges
  n = MAX( SIZE( Mesh % Nodes % x ), nn + ne * MAX( 1, Mesh % MaxEdgeDOFs ) + &
      Mesh % NumberOfFaces * Mesh % MaxFaceDOFs )
  ALLOCATE( IsSlave(n), f(n), fm(Mesh % MaxElementNodes) )

  TotErr = 0.0_dp
  DO i=1,Model % NumberOfBCs
    BC => Model % BCs(i) % Values
    trgt = ListGetInteger( BC,'Check Target',Found )
    IF(.NOT. Found ) CYCLE

    IsSlave = .FALSE.
    f = 0.0_dp
    DO k=1,2
      DO t=Mesh % NumberOfBulkElements+1, Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements
        Element => Mesh % Elements(t)
        IF( Element % BoundaryInfo % Constraint /= &
            Model % BCs( MERGE(trgt,i,k==1) ) % Tag ) CYCLE
        Inds => Element % NodeIndexes
        n = Element % TYPE % NumberOfNodes
        Model % CurrentElement => Element
        IF( k == 1 ) THEN
          fm(1:n) = ListGetReal( BC,'Master Function',n,Inds,Found )
        ELSE
          fm(1:n) = ListGetReal( BC,'Slave Function',n,Inds,Found )
          IsSlave( Inds ) = .TRUE.
        END IF
        IF( Found ) f( Inds ) = fm(1:n)
      END DO
    END DO
    CALL SetEdgeDofs()

    nparents = NumberOfParents()
    ! Give the type explicitly as for the mortar BCs. If not given, then the projector is
    ! assumed to be for "Periodic BC" and > Level Projector < is ignored.
    Galerkin = ListGetLogical( BC,'Galerkin Projector',Found )
    P => PeriodicProjector( Model, Mesh, i, trgt, Solver % Mesh % MeshDim, Galerkin, Solver )
    IF( NumberOfParents() /= nparents ) CALL AddError(i,'Parents of the mesh altered',1.0_dp)

    SumRef = ListGetConstReal( BC,'Check Sum',GotSum )
    CALL CheckMatrix( 'projector', P, P, IsSlave )
    IF( ListGetLogical( BC,'Check Child',Found ) ) CALL CheckMatrix( 'child', Child(P), P, IsSlave )
    IF( ListGetLogical( BC,'Check Dual',Found ) ) THEN
      CALL CheckMatrix( 'dual', Dual(P), Dual(P), .NOT. IsSlave )
    END IF
    IF( ASSOCIATED(P) ) CALL FreeMatrix(P)
  END DO

  Solver % Variable % Norm = 1.0_dp + ParallelReduction(TotErr)
  Solver % Variable % Values = Solver % Variable % Norm

CONTAINS

  FUNCTION Child(P) RESULT(Q)
    TYPE(Matrix_t), POINTER :: P,Q
    Q => NULL()
    IF( ASSOCIATED(P) ) Q => P % Child
  END FUNCTION Child

  FUNCTION Dual(P) RESULT(Q)
    TYPE(Matrix_t), POINTER :: P,Q
    Q => NULL()
    IF( ASSOCIATED(P) ) Q => P % EMatrix
  END FUNCTION Dual

  SUBROUTINE AddError(bc_ind,str,err)
    INTEGER :: bc_ind
    CHARACTER(*) :: str
    REAL(KIND=dp) :: err
    WRITE( Message,'(A,I0,A,ES12.3)') 'BC ',bc_ind,' '//str//': ',err
    CALL Info('MortarProjectorCheck',Message)
    TotErr = TotErr + ABS(err)
  END SUBROUTINE AddError

  ! The dof of the lowest order edge element is the line integral of the field
  SUBROUTINE SetEdgeDofs()
    REAL(KIND=dp), POINTER :: Vec(:,:)
    REAL(KIND=dp) :: s
    INTEGER :: i1,i2
    LOGICAL :: Found

    Vec => ListGetConstRealArray( BC,'Edge Vector',Found )
    IF(.NOT. Found ) RETURN
    DO k=1,ne
      i1 = Mesh % Edges(k) % NodeIndexes(1)
      i2 = Mesh % Edges(k) % NodeIndexes(2)
      s = 1.0_dp
      IF( i1 > i2 ) s = -1.0_dp
      f(nn+k) = s * ( Vec(1,1) * ( Mesh % Nodes % x(i2) - Mesh % Nodes % x(i1) ) + &
          Vec(2,1) * ( Mesh % Nodes % y(i2) - Mesh % Nodes % y(i1) ) + &
          Vec(3,1) * ( Mesh % Nodes % z(i2) - Mesh % Nodes % z(i1) ) )
      IsSlave(nn+k) = IsSlave(i1) .AND. IsSlave(i2)
    END DO
  END SUBROUTINE SetEdgeDofs

  FUNCTION NumberOfParents() RESULT(n)
    INTEGER :: n,t
    n = 0
    DO t=Mesh % NumberOfBulkElements+1, Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements
      IF( ASSOCIATED( Mesh % Elements(t) % BoundaryInfo % Left ) ) n = n+1
      IF( ASSOCIATED( Mesh % Elements(t) % BoundaryInfo % Right ) ) n = n+1
    END DO
  END FUNCTION NumberOfParents

  ! "Pown" is the matrix that has the numbering of the rows
  SUBROUTINE CheckMatrix( str, Q, Pown, Own )
    CHARACTER(*) :: str
    TYPE(Matrix_t), POINTER :: Q, Pown
    LOGICAL :: Own(:)
    REAL(KIND=dp) :: r,a,rmax,own_sum,s
    INTEGER :: j,k

    IF( .NOT. ASSOCIATED(Q) ) THEN
      IF( ParEnv % PEs == 1 ) CALL AddError(i,str//' missing',1.0_dp)
      RETURN
    END IF
    rmax = 0.0_dp; own_sum = 0.0_dp
    DO k=1,Q % NumberOfRows
      r = 0.0_dp; a = 0.0_dp; s = 0.0_dp
      DO j=Q % Rows(k),Q % Rows(k+1)-1
        r = r + Q % Values(j) * f(Q % Cols(j))
        a = a + ABS( Q % Values(j) )
        IF( Own( Q % Cols(j) ) ) s = s + Q % Values(j)
      END DO
      IF( a <= 0.0_dp ) CYCLE
      ! Nodal projector does not include the slave dof itself
      IF( Pown % InvPerm(k) == 0 ) THEN
        CALL AddError(i,str//' row without a dof',1.0_dp)
      ELSE IF( ABS(s) <= 0.0_dp ) THEN
        r = r - f(Pown % InvPerm(k)); s = 1.0_dp
      END IF
      own_sum = own_sum + s
      rmax = MAX( rmax, ABS(r) / ( a * MAXVAL(ABS(f)) ) )
    END DO
    CALL AddError(i,str//' residual',rmax)
    own_sum = ParallelReduction(own_sum)
    IF( GotSum ) CALL AddError(i,str//' sum',( own_sum - SumRef ) / ( SumRef * ParEnv % PEs ) )
  END SUBROUTINE CheckMatrix

!------------------------------------------------------------------------------
END SUBROUTINE MortarProjectorCheck
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Check the permutation created by "Conforming BC": nobody may depend on a dof
!> that is itself eliminated. The numbers of eliminated and flipped nodes are
!> given in the solver section. The norm is one plus the number of errors.
!------------------------------------------------------------------------------
SUBROUTINE ConformingPermCheck( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t), TARGET :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(Mesh_t), POINTER :: Mesh
  INTEGER :: i,j,n,m,nerr

  Mesh => GetMesh()
  nerr = 0; n = 0; m = 0
  DO i=1,Mesh % NumberOfNodes
    j = Mesh % PeriodicPerm(i)
    IF( j == 0 ) CYCLE
    n = n + 1
    IF( Mesh % PeriodicPerm(j) /= 0 ) nerr = nerr + 1
    IF( Mesh % PeriodicFlip(i) ) m = m + 1
  END DO
  CALL Info('ConformingPermCheck','Eliminated, flipped, and invalid nodes: '//&
      I2S(n)//' '//I2S(m)//' '//I2S(nerr))
  nerr = nerr + ABS( n - ListGetInteger( Solver % Values,'Check Eliminated') )
  nerr = nerr + ABS( m - ListGetInteger( Solver % Values,'Check Flipped') )

  Solver % Variable % Norm = 1.0_dp + nerr
  Solver % Variable % Values = Solver % Variable % Norm
!------------------------------------------------------------------------------
END SUBROUTINE ConformingPermCheck
!------------------------------------------------------------------------------

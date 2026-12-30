!------------------------------------------------------------------------------
!> Laplace equation for each component of a vector.
!------------------------------------------------------------------------------
SUBROUTINE VectorLaplace( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(Element_t), POINTER :: Element
  TYPE(GaussIntegrationPoints_t) :: IP
  TYPE(Nodes_t) :: Nodes
  REAL(KIND=dp), ALLOCATABLE :: STIFF(:,:), FORCE(:), Basis(:), dBasisdx(:,:)
  REAL(KIND=dp) :: detJ, Norm
  INTEGER :: t,i,j,k,ip_i,n,dofs
  LOGICAL :: Stat

  dofs = Solver % Variable % Dofs
  n = Solver % Mesh % MaxElementNodes
  ALLOCATE( STIFF(dofs*n,dofs*n), FORCE(dofs*n), Basis(n), dBasisdx(n,3) )

  CALL DefaultInitialize()
  DO t=1,GetNOFActive()
    Element => GetActiveElement(t)
    n = GetElementNOFNodes()
    CALL GetElementNodes( Nodes )
    STIFF = 0.0_dp
    FORCE = 0.0_dp
    IP = GaussPoints( Element )
    DO ip_i=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % u(ip_i), IP % v(ip_i), IP % w(ip_i), &
          detJ, Basis, dBasisdx )
      DO i=1,n
        DO j=1,n
          DO k=1,dofs
            STIFF(dofs*(i-1)+k,dofs*(j-1)+k) = STIFF(dofs*(i-1)+k,dofs*(j-1)+k) + &
                IP % s(ip_i) * detJ * SUM( dBasisdx(i,:) * dBasisdx(j,:) )
          END DO
        END DO
      END DO
    END DO
    CALL DefaultUpdateEquations( STIFF, FORCE )
  END DO
  CALL DefaultFinishAssembly()
  CALL DefaultDirichletBCs()
  Norm = DefaultSolve()
!------------------------------------------------------------------------------
END SUBROUTINE VectorLaplace
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Norm is one plus the maximum nodal error to the exact solution (y,1-2y,3y).
!------------------------------------------------------------------------------
SUBROUTINE NodalError( Model,Solver,dt,Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Model_t) :: Model
  TYPE(Solver_t), TARGET :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(Variable_t), POINTER :: Var
  TYPE(Mesh_t), POINTER :: Mesh
  REAL(KIND=dp) :: MaxErr, y, u(3)
  INTEGER :: i,j

  Mesh => GetMesh()
  Var => VariableGet( Mesh % Variables,'Velo' )
  MaxErr = 0.0_dp
  DO i=1,Mesh % NumberOfNodes
    y = Mesh % Nodes % y(i)
    u = [ y, 1.0_dp-2*y, 3*y ]
    j = 3*(Var % Perm(i)-1)
    MaxErr = MAX( MaxErr, MAXVAL( ABS( Var % Values(j+1:j+3) - u ) ) )
  END DO
  WRITE( Message,'(A,ES12.3)') 'Maximum nodal error: ',MaxErr
  CALL Info('NodalError',Message)

  Solver % Variable % Norm = 1.0_dp + MaxErr
  Solver % Variable % Values = Solver % Variable % Norm
!------------------------------------------------------------------------------
END SUBROUTINE NodalError
!------------------------------------------------------------------------------

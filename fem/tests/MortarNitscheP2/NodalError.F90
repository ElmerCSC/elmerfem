!------------------------------------------------------------------------------
!> Norm is one plus the maximum nodal error to the exact solution T=y^2.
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
  REAL(KIND=dp) :: MaxErr
  INTEGER :: i

  Mesh => GetMesh()
  Var => VariableGet( Mesh % Variables,'Temperature' )
  MaxErr = 0.0_dp
  DO i=1,Mesh % NumberOfNodes
    MaxErr = MAX( MaxErr, ABS( Var % Values( Var % Perm(i) ) - Mesh % Nodes % y(i)**2 ) )
  END DO
  WRITE( Message,'(A,ES12.3)') 'Maximum nodal error: ',MaxErr
  CALL Info('NodalError',Message)

  Solver % Variable % Norm = 1.0_dp + MaxErr
  Solver % Variable % Values = Solver % Variable % Norm
!------------------------------------------------------------------------------
END SUBROUTINE NodalError
!------------------------------------------------------------------------------

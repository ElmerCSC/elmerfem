!------------------------------------------------------------------------------
!> Set a nodal field without a matrix. The field is only in some bodies.
!------------------------------------------------------------------------------
SUBROUTINE MatrixFreeField_Init( Model,Solver,dt,Transient )
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  CALL ListAddNewLogical( Solver % Values,'No Matrix',.TRUE. )
END SUBROUTINE MatrixFreeField_Init


SUBROUTINE MatrixFreeField( Model,Solver,dt,Transient )
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient

  TYPE(Variable_t), POINTER :: Var
  INTEGER :: i, j, k

  Var => Solver % Variable
  IF( .NOT. ASSOCIATED( Var ) ) RETURN
  IF( .NOT. ASSOCIATED( Var % Perm ) ) RETURN

  DO i=1,Solver % Mesh % NumberOfNodes
    j = Var % Perm(i)
    IF( j == 0 ) CYCLE
    DO k=1,Var % Dofs
      Var % Values( Var % Dofs*(j-1)+k ) = k + Solver % Mesh % Nodes % x(i) + &
          Solver % Mesh % Nodes % y(i)**2
    END DO
  END DO
END SUBROUTINE MatrixFreeField

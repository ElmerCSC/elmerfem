!------------------------------------------------------------------------------
!> Check the eigenpairs of a damped problem solved by the first solver. With the
!> sign convention of the state equations in SolveEigenSystem they satisfy
!>
!>     (lambda^2 M + lambda B + K) x = 0.
!>
!> The norm is 1 + the largest relative residual, i.e. one for correct eigenpairs.
!------------------------------------------------------------------------------
SUBROUTINE EigenResidual( Model, Solver, dt, Transient )
!------------------------------------------------------------------------------
  USE DefUtils
  USE CRSMatrix
  USE ParallelUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(KIND=dp) :: dt
  LOGICAL :: Transient
!------------------------------------------------------------------------------
  TYPE(Matrix_t), POINTER :: A
  TYPE(Variable_t), POINTER :: Var
  COMPLEX(KIND=dp), ALLOCATABLE :: x(:), Kx(:), r(:)
  COMPLEX(KIND=dp) :: lambda
  REAL(KIND=dp) :: res, maxres
  INTEGER :: i, n
!------------------------------------------------------------------------------
  Var => Model % Solvers(1) % Variable
  A => Model % Solvers(1) % Matrix
  n = A % NumberOfRows
  ALLOCATE( x(n), Kx(n), r(n) )

  maxres = 0.0_dp
  DO i=1,SIZE(Var % EigenValues)
    lambda = Var % EigenValues(i)
    x = Var % EigenVectors(i,1:n)
    Kx = Product( A % Values )
    r = lambda**2 * Product( A % MassValues ) + lambda * Product( A % DampValues ) + Kx

    res = SQRT( ParallelReduction( SUM( ABS(r)**2 ) ) / ParallelReduction( SUM( ABS(Kx)**2 ) ) )
    WRITE( Message,'(A,I0,A,2ES14.5,A,ES12.3)') 'Eigenpair ', i, ': ', lambda, ' residual: ', res
    CALL Info( 'EigenResidual', Message, Level=4 )
    maxres = MAX( maxres, res )
  END DO

  Solver % Variable % Values = 1.0_dp + maxres
  Solver % Variable % Norm = 1.0_dp + maxres

CONTAINS

  FUNCTION Product( Values ) RESULT( y )
    REAL(KIND=dp), POINTER CONTIG :: Values(:)
    COMPLEX(KIND=dp) :: y(n)
    REAL(KIND=dp) :: yr(n), yi(n)

    CALL CRS_MatrixVectorMultiply( A, REAL(x), yr, UseValues = Values )
    CALL CRS_MatrixVectorMultiply( A, AIMAG(x), yi, UseValues = Values )
    IF ( ParEnv % PEs > 1 ) THEN
      CALL ParallelSumVector( A, yr )
      CALL ParallelSumVector( A, yi )
    END IF
    y = CMPLX( yr, yi, KIND=dp )
  END FUNCTION Product
!------------------------------------------------------------------------------
END SUBROUTINE EigenResidual
!------------------------------------------------------------------------------

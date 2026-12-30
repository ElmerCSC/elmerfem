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
!
!/******************************************************************************
! *
! *  This module provides various solution techniques for eigenvalue problems.
! *  The module is based on the ARPACK example driver dndrv3 that has been modified
! *  to fit the needs of ElmerSolver.
! *
! *
! *  FILE: ndrv3.F   SID: 2.4   DATE OF SID: 4/22/96   RELEASE: 2
! *
! *  Example Authors: Richard Lehoucq, Danny Sorensen and Chao Yang
! *                   Dept. of Computational & Applied Mathematics
! *                   Rice University
! *                   Houston, Texas
! *
! ******************************************************************************
! *
! *  Authors: Juha Ruokolainen
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 21 Oct 2000
! *
! *****************************************************************************/


!----------------------------------------------------------------------------
!> Module containing ARPACK routines for the solution of Eigenvalue problems.
!----------------------------------------------------------------------------
!> \ingroup ElmerLib
!> \{

MODULE EigenSolve

  USE Types
  USE Messages
  USE Lists
  USE CRSMatrix
  USE IterSolve, ONLY : IterSolver
  USE DirectSolve, ONLY : DirectSolver
  USE Multigrid, ONLY : MultigridSolve
  USE MatrixScaling, ONLY : ScaleLinearSystem, BackScaleLinearSystem
  USE ParallelUtils, ONLY : ParallelReduction, ParallelIter
  IMPLICIT NONE

  PRIVATE

  ! The solvers and the postprocessing of their eigenvectors:
  PUBLIC :: ArpackEigenSolve, ArpackEigenSolveComplex, ScaleEigenVectors, ExpandEigenVectors

  ! Utilities shared with the module ParallelEigenSolve:
  PUBLIC :: LinsysFlags_t, InitLinsysFlags, ReuseLinsysSetup, RestoreLinsysFlags
  PUBLIC :: ArpackSetWhich, ArpackParameters, ArpackTolerance, EigenScalingActive, ILULevel
  PUBLIC :: SolveEigenLinsys, ShiftComplexMatrix, GetRitzVector, StandardToOriginalEigenvalues, EigenSystemSorting
  PUBLIC :: ShowArpackProgress, CheckArpackStatus, CheckArpackExtraction, ShowArpackSummary, ShowEigenvalue

  !> The user's values for the keywords that control the reuse of the factorization and
  !> of the preconditioner. The eigen solvers change these keywords temporarily.
  TYPE LinsysFlags_t
    LOGICAL :: Refactorize, FreeFactorization, NoPrecRecompute
    LOGICAL :: FoundRefactorize, FoundFreeFactorization, FoundNoPrecRecompute
  END TYPE LinsysFlags_t

  INTERFACE
    SUBROUTINE BlockSolveExt(A,x,b,Solver)
      USE Types
      TYPE(Matrix_t), POINTER :: A
      TYPE(Solver_t) :: Solver
      REAL(KIND=dp) :: x(:), b(:)
    END SUBROUTINE BlockSolveExt
  END INTERFACE

  ! The ARPACK solvers below share the same structure. The generalized eigenvalue problem
  !
  !     A x = lambda M x
  !
  ! is solved by the implicitly restarted Arnoldi (Lanczos) method. The ARPACK routine
  ! *AUPD is called repeatedly, and it tells by the parameter ido what to do next with
  ! the vectors stored in the array WORKD. The vectors start from the positions given by IPNTR:
  !
  !     ido = -1 :  y = OP*x,  x = WORKD(IPNTR(1):), y = WORKD(IPNTR(2):)
  !     ido =  1 :  as above, but the product z = M*x is available as WORKD(IPNTR(3):)
  !     ido =  2 :  y = M*x
  !     ido = 99 :  finished
  !
  ! The operator OP depends on the mode:
  !
  !     mode 1 :  OP = inv(A-sigma*M)*M, as a standard eigenvalue problem
  !     mode 2 :  OP = inv(M)*A          (a lumped mass matrix)
  !     mode 3 :  OP = inv(A-sigma*M)*M  (shift-and-invert)
  !
  ! Finally *EUPD gives the eigenvalues and eigenvectors. The number of Lanczos vectors
  ! NCV must satisfy NEIG < NCV <= N. See the documentation of ARPACK for the details.

CONTAINS

!==============================================================================
! Utilities shared by the eigen solvers
!==============================================================================

!------------------------------------------------------------------------------
!> Set ARPACK Which/Mode from "Eigen System Select" keyword.
!> Lumped (mode 2): natural ordering; shift-invert (mode 3): ordering inverts.
!------------------------------------------------------------------------------
  SUBROUTINE ArpackSetWhich( Params, Lumped, Mode, Which )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Params
    LOGICAL,          INTENT(IN)  :: Lumped
    INTEGER,          INTENT(OUT) :: Mode
    CHARACTER(LEN=2), INTENT(OUT) :: Which
!------------------------------------------------------------------------------
    LOGICAL :: Found
!------------------------------------------------------------------------------
    IF ( Lumped ) THEN
      Mode = 2
      SELECT CASE( ListGetString( Params, 'Eigen System Select', Found ) )
      CASE( 'smallest magnitude' ); Which = 'SM'
      CASE( 'largest magnitude'  ); Which = 'LM'
      CASE( 'smallest real part' ); Which = 'SR'
      CASE( 'largest real part'  ); Which = 'LR'
      CASE( 'smallest imag part' ); Which = 'SI'
      CASE( 'largest imag part'  ); Which = 'LI'
      CASE DEFAULT;                 Which = 'SM'
      END SELECT
    ELSE
      Mode = 3
      SELECT CASE( ListGetString( Params, 'Eigen System Select', Found ) )
      CASE( 'smallest magnitude' ); Which = 'LM'
      CASE( 'largest magnitude'  ); Which = 'SM'
      CASE( 'smallest real part' ); Which = 'LR'
      CASE( 'largest real part'  ); Which = 'SR'
      CASE( 'smallest imag part' ); Which = 'LI'
      CASE( 'largest imag part'  ); Which = 'SI'
      CASE DEFAULT;                 Which = 'LM'
      END SELECT
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE ArpackSetWhich
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The parameter array IPARAM of ARPACK: exact shifts, the maximum number of
!> Arnoldi update iterations, and the mode.
!------------------------------------------------------------------------------
  FUNCTION ArpackParameters( Params, Mode ) RESULT( IPARAM )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Params
    INTEGER, INTENT(IN) :: Mode
    INTEGER :: IPARAM(11)
!------------------------------------------------------------------------------
    LOGICAL :: Found
!------------------------------------------------------------------------------
    IPARAM = 0
    IPARAM(1) = 1
    IPARAM(3) = ListGetInteger( Params, 'Eigen System Max Iterations', Found, DefValue = 300 )
    IPARAM(7) = Mode
!------------------------------------------------------------------------------
  END FUNCTION ArpackParameters
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The stopping criterion of ARPACK. If zero, machine precision is used.
!------------------------------------------------------------------------------
  FUNCTION ArpackTolerance( Params ) RESULT( Tol )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Params
    REAL(KIND=dp) :: Tol
!------------------------------------------------------------------------------
    LOGICAL :: Found
!------------------------------------------------------------------------------
    Tol = ListGetConstReal( Params, 'Eigen System Convergence Tolerance', Found )
    IF ( .NOT. Found ) THEN
      Tol = 100 * ListGetConstReal( Params, 'Linear System Convergence Tolerance' )
    END IF
!------------------------------------------------------------------------------
  END FUNCTION ArpackTolerance
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The number of Lanczos vectors for the serial solvers.
!------------------------------------------------------------------------------
  FUNCTION NumberOfLanczosVectors( Params, Caller, n, NEIG ) RESULT( NCV )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Params
    CHARACTER(LEN=*), INTENT(IN) :: Caller
    INTEGER, INTENT(IN) :: n, NEIG
    INTEGER :: NCV
!------------------------------------------------------------------------------
    LOGICAL :: Found
!------------------------------------------------------------------------------
    NCV = ListGetInteger( Params, 'Eigen System Lanczos Vectors', Found )
    IF ( .NOT. Found ) NCV = MIN( 3*NEIG + 1, n )

    IF ( NCV <= NEIG ) THEN
      CALL Fatal( Caller, 'Number of Lanczos vectors must exceed the number of eigenvalues.' )
    END IF
!------------------------------------------------------------------------------
  END FUNCTION NumberOfLanczosVectors
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Should the system be scaled for the eigen solution?
!------------------------------------------------------------------------------
  FUNCTION EigenScalingActive( Params, Caller ) RESULT( ScaleSystem )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Params
    CHARACTER(LEN=*), INTENT(IN) :: Caller
    LOGICAL :: ScaleSystem
!------------------------------------------------------------------------------
    LOGICAL :: Found
!------------------------------------------------------------------------------
    IF ( ListGetLogical( Params, 'Linear System Skip Scaling', Found ) ) THEN
      CALL Info( Caller, 'This time skipping scaling', Level=20 )
      ScaleSystem = .FALSE.
      RETURN
    END IF

    ScaleSystem = ListGetLogical( Params, 'Linear System Scaling', Found, DefValue = .TRUE. )

    ! Row equilibration would not scale the mass matrix, and it would not preserve
    ! the symmetry (or the Hermitian property) of the matrices
    IF ( ListGetLogical( Params, 'Linear System Row Equilibration', Found ) ) THEN
      CALL Fatal( Caller, 'Set Linear System Row Equilibration = False for the eigen solution' )
    END IF
!------------------------------------------------------------------------------
  END FUNCTION EigenScalingActive
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The direct methods that are not listed here use the LU factors of the CRS
!> matrix, which the eigen solver has to compute beforehand.
!------------------------------------------------------------------------------
  FUNCTION NeedsCRSFactors( Params ) RESULT( Needed )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Params
    LOGICAL :: Needed
!------------------------------------------------------------------------------
    LOGICAL :: Found
!------------------------------------------------------------------------------
    Needed = ListGetString( Params, 'Linear System Solver', Found ) == 'direct'
    IF ( .NOT. Needed ) RETURN

    SELECT CASE( ListGetString( Params, 'Linear System Direct Method', Found ) )
    CASE( 'umfpack', 'big umfpack', 'mumps', 'mumpslocal', 'zmumps', 'superlu', 'pardiso', 'cholmod' )
      Needed = .FALSE.
    END SELECT
!------------------------------------------------------------------------------
  END FUNCTION NeedsCRSFactors
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The fill level n given by the preconditioner name "ILUn", zero by default.
!------------------------------------------------------------------------------
  FUNCTION ILULevel( Name ) RESULT( Level )
!------------------------------------------------------------------------------
    CHARACTER(LEN=*), INTENT(IN) :: Name
    INTEGER :: Level
!------------------------------------------------------------------------------
    Level = 0
    IF ( LEN(Name) >= 4 ) Level = ICHAR( Name(4:4) ) - ICHAR('0')
    IF ( Level < 0 .OR. Level > 9 ) Level = 0
!------------------------------------------------------------------------------
  END FUNCTION ILULevel
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The same matrix is used in all the linear solutions of the eigen solver. Make
!> the first solution create the factorization or the preconditioner, and keep it.
!> The original values of the keywords are saved for RestoreLinsysFlags.
!------------------------------------------------------------------------------
  SUBROUTINE InitLinsysFlags( Params, Flags )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Params
    TYPE(LinsysFlags_t), INTENT(OUT) :: Flags
!------------------------------------------------------------------------------
    LOGICAL :: Found
!------------------------------------------------------------------------------
    Flags % Refactorize = ListGetLogical( Params, &
        'Linear System Refactorize', Flags % FoundRefactorize )
    CALL ListAddLogical( Params, 'Linear System Refactorize', .TRUE. )

    Flags % FreeFactorization = ListGetLogical( Params, &
        'Linear System Free Factorization', Flags % FoundFreeFactorization )
    CALL ListAddLogical( Params, 'Linear System Free Factorization', .FALSE. )

    Flags % NoPrecRecompute = ListGetLogical( Params, &
        'No Precondition Recompute', Flags % FoundNoPrecRecompute )
    IF ( Flags % NoPrecRecompute ) THEN
      IF ( ListGetString( Params, 'Linear System Solver', Found ) == 'iterative' ) THEN
        CALL ListAddLogical( Params, 'No Precondition Recompute', .FALSE. )
      END IF
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE InitLinsysFlags
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> After the first linear solution: reuse the factorization or the preconditioner.
!------------------------------------------------------------------------------
  SUBROUTINE ReuseLinsysSetup( Params )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Params
!------------------------------------------------------------------------------
    LOGICAL :: Found
!------------------------------------------------------------------------------
    IF ( ListGetString( Params, 'Linear System Solver', Found ) == 'iterative' ) THEN
      CALL ListAddLogical( Params, 'No Precondition Recompute', .TRUE. )
    ELSE
      CALL ListAddLogical( Params, 'Linear System Refactorize', .FALSE. )
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE ReuseLinsysSetup
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Restore the keywords changed by InitLinsysFlags and ReuseLinsysSetup.
!------------------------------------------------------------------------------
  SUBROUTINE RestoreLinsysFlags( Params, Flags )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Params
    TYPE(LinsysFlags_t), INTENT(IN) :: Flags
!------------------------------------------------------------------------------
    CALL RestoreFlag( 'Linear System Refactorize', &
        Flags % Refactorize, Flags % FoundRefactorize )
    CALL RestoreFlag( 'Linear System Free Factorization', &
        Flags % FreeFactorization, Flags % FoundFreeFactorization )
    CALL RestoreFlag( 'No Precondition Recompute', &
        Flags % NoPrecRecompute, Flags % FoundNoPrecRecompute )

  CONTAINS

    SUBROUTINE RestoreFlag( Name, Val, WasGiven )
      CHARACTER(LEN=*), INTENT(IN) :: Name
      LOGICAL, INTENT(IN) :: Val, WasGiven

      IF ( WasGiven ) THEN
        CALL ListAddLogical( Params, Name, Val )
      ELSE
        CALL ListRemove( Params, Name )
      END IF
    END SUBROUTINE RestoreFlag
!------------------------------------------------------------------------------
  END SUBROUTINE RestoreLinsysFlags
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solve the linear system A x = b by the given method.
!------------------------------------------------------------------------------
  SUBROUTINE SolveEigenLinsys( Method, A, x, b, Solver, NewSystem, Parallel, Caller )
!------------------------------------------------------------------------------
    CHARACTER(LEN=*), INTENT(IN) :: Method
    TYPE(Matrix_t), POINTER :: A
    REAL(KIND=dp), TARGET CONTIG :: x(:), b(:)
    TYPE(Solver_t) :: Solver
    LOGICAL :: NewSystem
    LOGICAL, INTENT(IN) :: Parallel
    CHARACTER(LEN=*), INTENT(IN) :: Caller
!------------------------------------------------------------------------------
    REAL(KIND=dp), POINTER CONTIG :: SaveRhs(:)
    INTEGER :: Dofs
!------------------------------------------------------------------------------
    Dofs = Solver % Variable % Dofs

    ! Some strategies (such as 'block') may depend on that the right-hand side of
    ! the matrix is set properly to reflect the linear problem under study.
    SaveRhs => A % rhs
    A % rhs => b

    SELECT CASE( Method )
    CASE( 'multigrid' )
      CALL MultiGridSolve( A, x, b, Dofs, Solver, Solver % MultiGridLevel, NewSystem )
    CASE( 'iterative' )
      IF ( Parallel ) THEN
        CALL ParallelIter( A, A % ParallelInfo, Dofs, x, b, Solver, A % ParMatrix )
      ELSE
        CALL IterSolver( A, x, b, Solver )
      END IF
    CASE( 'block' )
      CALL BlockSolveExt( A, x, b, Solver )
    CASE( 'direct' )
      CALL DirectSolver( A, x, b, Solver )
    CASE DEFAULT
      CALL Fatal( Caller, 'Unknown linear system method: '//TRIM(Method) )
    END SELECT

    A % rhs => SaveRhs
!------------------------------------------------------------------------------
  END SUBROUTINE SolveEigenLinsys
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Compute y = M x with the mass matrix M of the matrix structure A.
!------------------------------------------------------------------------------
  SUBROUTINE MassMatrixVector( A, x, y )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), POINTER :: A
    REAL(KIND=dp), INTENT(IN) :: x(*)
    REAL(KIND=dp), INTENT(OUT) :: y(*)
!------------------------------------------------------------------------------
    CALL CRS_MatrixVectorMultiply( A, x, y, UseValues = A % MassValues )
!------------------------------------------------------------------------------
  END SUBROUTINE MassMatrixVector
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Compute y = M x with the complex-valued mass matrix M of the matrix structure A.
!------------------------------------------------------------------------------
  SUBROUTINE ComplexMassMatrixVector( A, x, y )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), POINTER :: A
    COMPLEX(KIND=dp), INTENT(IN) :: x(*)
    COMPLEX(KIND=dp), INTENT(OUT) :: y(*)
!------------------------------------------------------------------------------
    REAL(KIND=dp), POINTER CONTIG :: SaveValues(:)
!------------------------------------------------------------------------------
    SaveValues => A % Values
    A % Values => A % MassValues
    CALL CRS_ComplexMatrixVectorMultiply( A, x, y )
    A % Values => SaveValues
!------------------------------------------------------------------------------
  END SUBROUTINE ComplexMassMatrixVector
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Compute A % Values = A % Values + s * A % MassValues for a complex-valued
!> matrix in the real-valued storage where the complex entry a = ar + i ai
!> is represented by the block [ar -ai; ai ar].
!------------------------------------------------------------------------------
  SUBROUTINE ShiftComplexMatrix( A, s )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), POINTER :: A
    COMPLEX(KIND=dp), INTENT(IN) :: s
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp) :: c, m
    INTEGER :: i, j
!------------------------------------------------------------------------------
    DO i=1,A % NumberOfRows,2
      DO j=A % Rows(i),A % Rows(i+1)-1,2
        c = CMPLX( A % Values(j), -A % Values(j+1), KIND=dp )
        m = CMPLX( A % MassValues(j), -A % MassValues(j+1), KIND=dp )
        c = c + s * m
        A % Values(j) = REAL(c)
        A % Values(j+1) = -AIMAG(c)
      END DO
    END DO
    DO i=2,A % NumberOfRows,2
      DO j=A % Rows(i),A % Rows(i+1)-1,2
        c = CMPLX( A % Values(j+1), A % Values(j), KIND=dp )
        m = CMPLX( A % MassValues(j+1), A % MassValues(j), KIND=dp )
        c = c + s * m
        A % Values(j) = AIMAG(c)
        A % Values(j+1) = REAL(c)
      END DO
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE ShiftComplexMatrix
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Get the p:th eigenvector of a real-valued problem from the array V given by ARPACK.
!> A complex conjugate pair of eigenvalues shares two columns of V: v = V(:,k) + i*V(:,k+1)
!> is the eigenvector of the first one of the pair, and CONJG(v) that of the second one.
!------------------------------------------------------------------------------
  SUBROUTINE GetRitzVector( D, V, p, Vr, Vi )
!------------------------------------------------------------------------------
    REAL(KIND=dp), INTENT(IN) :: D(:,:)       !< Real and imaginary parts of the eigenvalues
    REAL(KIND=dp), INTENT(IN) :: V(:,:)
    INTEGER, INTENT(IN) :: p
    REAL(KIND=dp), INTENT(OUT) :: Vr(:), Vi(:) !< Real and imaginary parts of the eigenvector
!------------------------------------------------------------------------------
    INTEGER :: j
!------------------------------------------------------------------------------
    IF ( D(p,2) == 0.0_dp ) THEN
      Vr = V(:,p)
      Vi = 0.0_dp
      RETURN
    END IF

    ! Go through the eigenvalues to see which one of the pair p is:
    j = 1
    DO WHILE( j < p )
      IF ( D(j,2) == 0.0_dp ) THEN
        j = j + 1
      ELSE
        j = j + 2
      END IF
    END DO

    IF ( j == p ) THEN
      Vr = V(:,p)
      Vi = V(:,p+1)
    ELSE
      Vr = V(:,p-1)
      Vi = -V(:,p)
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE GetRitzVector
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Transform the eigenvalues theta of OP = inv(A-sigma*M)*M to those of the
!> original problem, lambda = sigma + 1/theta.
!------------------------------------------------------------------------------
  SUBROUTINE StandardToOriginalEigenvalues( D, Sigma )
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp), INTENT(INOUT) :: D(:)
    COMPLEX(KIND=dp), INTENT(IN) :: Sigma
!------------------------------------------------------------------------------
    INTEGER :: i
!------------------------------------------------------------------------------
    DO i=1,SIZE(D)
      IF ( ABS(D(i)) > TINY(1.0_dp) ) THEN
        D(i) = Sigma + 1.0_dp / D(i)
      ELSE
        D(i) = CMPLX( HUGE(1.0_dp), 0.0_dp, KIND=dp )
      END IF
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE StandardToOriginalEigenvalues
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Sort the eigenvalues as given by the keyword "Eigen System Sorting". On return
!> Perm gives the original positions of the sorted eigenvalues.
!------------------------------------------------------------------------------
  SUBROUTINE EigenSystemSorting( Params, NEIG, Perm, EigValues )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: Params
    INTEGER :: NEIG
    INTEGER :: Perm(:)
    COMPLEX(KIND=dp) :: EigValues(:)
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: Measure(NEIG)
    LOGICAL :: Found
    INTEGER :: i
!------------------------------------------------------------------------------
    Perm = [ (i, i=1,NEIG) ]

    ! SortR sorts to decreasing order, hence the minus sign for "smallest first"
    SELECT CASE ( ListGetString( Params, 'Eigen System Sorting', Found ) )
    CASE( 'largest magnitude' );  Measure =  ABS( EigValues )
    CASE( 'smallest real part' ); Measure = -REAL( EigValues )
    CASE( 'largest real part' );  Measure =  REAL( EigValues )
    CASE( 'smallest imag part' ); Measure = -AIMAG( EigValues )
    CASE( 'largest imag part' );  Measure =  AIMAG( EigValues )
    CASE DEFAULT;                 Measure = -ABS( EigValues )
    END SELECT

    CALL SortR( NEIG, Perm, Measure )
    IF ( MINVAL( Perm ) < 1 .OR. MAXVAL( Perm ) > NEIG ) THEN
      CALL Fatal( 'EigenSystemSorting', 'Reordering of EigenValues failed' )
    END IF

    EigValues = EigValues(Perm)
!------------------------------------------------------------------------------
  END SUBROUTINE EigenSystemSorting
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Count the applications of the operator OP, and show that something happens.
!------------------------------------------------------------------------------
  SUBROUTINE ShowArpackProgress( Caller, Iter, Level )
!------------------------------------------------------------------------------
    CHARACTER(LEN=*), INTENT(IN) :: Caller
    INTEGER, INTENT(INOUT) :: Iter
    INTEGER, OPTIONAL :: Level
!------------------------------------------------------------------------------
    Iter = Iter + 1
    IF ( InfoActive(20) ) THEN
      CALL Info( Caller, 'Arpack reverse communication call: '//I2S(Iter) )
    ELSE
      CALL Info( Caller, '.', .TRUE., Level )
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE ShowArpackProgress
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Check the status of the iteration, i.e. the info parameter of *AUPD.
!> The value 2 is not an error according to the documentation of ARPACK.
!------------------------------------------------------------------------------
  SUBROUTINE CheckArpackStatus( Caller, Routine, Status )
!------------------------------------------------------------------------------
    CHARACTER(LEN=*), INTENT(IN) :: Caller, Routine
    INTEGER, INTENT(IN) :: Status
!------------------------------------------------------------------------------
    SELECT CASE( Status )
    CASE( 0, 2 )
      CONTINUE
    CASE( 1 )
      CALL Fatal( Caller, 'Maximum number of iterations reached.' )
    CASE( 3 )
      CALL Fatal( Caller, 'No shifts could be applied during implicit Arnoldi update, try increasing NCV.' )
    CASE DEFAULT
      CALL Fatal( Caller, 'Error with '//Routine//', info = '//I2S(Status) )
    END SELECT
!------------------------------------------------------------------------------
  END SUBROUTINE CheckArpackStatus
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Check the status of extracting the eigenpairs, i.e. the info parameter of *EUPD.
!------------------------------------------------------------------------------
  SUBROUTINE CheckArpackExtraction( Caller, Routine, Status )
!------------------------------------------------------------------------------
    CHARACTER(LEN=*), INTENT(IN) :: Caller, Routine
    INTEGER, INTENT(IN) :: Status
!------------------------------------------------------------------------------
    IF ( Status /= 0 ) CALL Fatal( Caller, 'Error with '//Routine//', info = '//I2S(Status) )
!------------------------------------------------------------------------------
  END SUBROUTINE CheckArpackExtraction
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Show information on the finished ARPACK iteration.
!------------------------------------------------------------------------------
  SUBROUTINE ShowArpackSummary( Caller, NEIG, Tol, Iter, IPARAM )
!------------------------------------------------------------------------------
    CHARACTER(LEN=*), INTENT(IN) :: Caller
    INTEGER, INTENT(IN) :: NEIG, Iter, IPARAM(11)
    REAL(KIND=dp), INTENT(IN) :: Tol
!------------------------------------------------------------------------------
    CALL Info( Caller, ' ', Level=4 )
    CALL Info( Caller, 'Eigen system solution complete: ', Level=4 )
    CALL Info( Caller, ' ', Level=4 )
    WRITE( Message,'(A,ES12.3)') 'Convergence criterion is: ', Tol
    CALL Info( Caller, Message, Level=7 )
    CALL Info( Caller, 'Number of eigensystem iterations is: '//I2S(Iter), Level=4 )
    CALL Info( Caller, 'Number of converged Ritz values is: '//I2S(IPARAM(5)), Level=4 )
    CALL Info( Caller, 'Number of update iterations taken: '//I2S(IPARAM(3)), Level=4 )
    CALL Info( Caller, 'Computed '//I2S(NEIG)//' Eigen Values', Level=4 )
!------------------------------------------------------------------------------
  END SUBROUTINE ShowArpackSummary
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE ShowEigenvalue( Caller, i, EigValue )
!------------------------------------------------------------------------------
    CHARACTER(LEN=*), INTENT(IN) :: Caller
    INTEGER, INTENT(IN) :: i
    COMPLEX(KIND=dp), INTENT(IN) :: EigValue
!------------------------------------------------------------------------------
    WRITE( Message,'(I0,A,2ES15.6)') i, ': ', EigValue
    CALL Info( Caller, Message, Level=4 )
!------------------------------------------------------------------------------
  END SUBROUTINE ShowEigenvalue
!------------------------------------------------------------------------------


!==============================================================================
! The eigen solvers
!==============================================================================

!------------------------------------------------------------------------------
!> Solution of eigenvalue problems using ARPACK library.
!------------------------------------------------------------------------------
  SUBROUTINE ArpackEigenSolve( Solver, Matrix, N, NEIG, EigValues, EigVectors )
!------------------------------------------------------------------------------
    TYPE(Solver_t), TARGET :: Solver
    TYPE(Matrix_t), POINTER :: Matrix
    INTEGER :: N, NEIG
    COMPLEX(KIND=dp) :: EigValues(:), EigVectors(:,:)
!------------------------------------------------------------------------------
    CHARACTER(*), PARAMETER :: Caller = 'EigenSolve'
#ifdef USE_ARPACK
    ! Variables of ARPACK
    CHARACTER(LEN=1) :: BMAT
    CHARACTER(LEN=2) :: Which
    INTEGER :: IDO, NEV, NCV, lWORKL, kinfo, IERR, Mode, IPARAM(11), IPNTR(14)
    REAL(KIND=dp) :: SigmaR, SigmaI, TOL, s
    REAL(KIND=dp), ALLOCATABLE, TARGET :: WORKD(:)
    REAL(KIND=dp), ALLOCATABLE :: RESID(:), WORKL(:), WORKEV(:), D(:,:), V(:,:)
    LOGICAL, ALLOCATABLE :: Choose(:)

    TYPE(ValueList_t), POINTER :: Params
    TYPE(LinsysFlags_t) :: Flags
    CHARACTER(:), ALLOCATABLE :: Method
    REAL(KIND=dp), POINTER CONTIG :: x(:), y(:), b(:)
    REAL(KIND=dp), ALLOCATABLE :: Vr(:), Vi(:)
    INTEGER :: i, iter, istat, Perm(NEIG)
    LOGICAL :: Found, NewSystem, ScaleSystem
!------------------------------------------------------------------------------
    Params => Solver % Values

    ! The damped and the stability problems have their own solvers:
    IF ( ListGetLogical( Params, 'Eigen System Damped', Found ) ) THEN
      CALL ArpackDampedEigenSolve( Solver, Matrix, 2*N, 2*NEIG, EigValues, EigVectors )
      RETURN
    END IF

    IF ( ListGetLogical( Params, 'stability analysis', Found ) ) THEN
      CALL ArpackStabEigenSolve( Solver, Matrix, N, NEIG, EigValues, EigVectors )
      RETURN
    END IF

    ! Set up ARPACK:
    ! --------------
    NCV = NumberOfLanczosVectors( Params, Caller, N, NEIG )
    lWORKL = 3*NCV**2 + 6*NCV
    TOL = ArpackTolerance( Params )
    CALL ArpackSetWhich( Params, Matrix % Lumped, Mode, Which )
    IPARAM = ArpackParameters( Params, Mode )
    BMAT = 'G'
    ! ARPACK may increase NEV in order not to split a complex conjugate pair:
    NEV = NEIG

    ALLOCATE( WORKD(3*N), RESID(N), WORKL(lWORKL), D(NCV,2), &
        WORKEV(3*NCV), V(N,NCV), Choose(NCV), Vr(N), Vi(N), STAT=istat )
    IF ( istat /= 0 ) CALL Fatal( Caller, 'Memory allocation error.' )

    ! Set up the linear system (A-sigma*M), not needed with a lumped mass matrix:
    ! ---------------------------------------------------------------------------
    CALL InitLinsysFlags( Params, Flags )

    SigmaR = 0.0_dp
    SigmaI = 0.0_dp
    ScaleSystem = .FALSE.

    IF ( .NOT. Matrix % Lumped ) THEN
      ! The back scaling is applied to the solver's eigenvectors, so scale here only
      ! when the matrix is the solver's own matrix. Otherwise the caller takes care of the scaling.
      ScaleSystem = EigenScalingActive( Params, Caller )
      IF ( .NOT. ASSOCIATED( Matrix, Solver % Matrix ) ) ScaleSystem = .FALSE.

      SigmaR = ListGetConstReal( Params, 'Eigen System Shift', Found )
      IF ( SigmaR /= 0.0_dp ) THEN
        Matrix % Values = Matrix % Values - SigmaR * Matrix % MassValues
      END IF

      IF ( ScaleSystem ) THEN
        CALL ScaleLinearSystem( Solver, Matrix, Shift = CMPLX(SigmaR, 0.0_dp, KIND=dp) )
      END IF

      Method = ListGetString( Params, 'Linear System Solver', Found )
      IF ( NeedsCRSFactors( Params ) ) Found = CRS_ILUT( Matrix, 0.0_dp )
    END IF

    ! Main loop (reverse communication):
    ! ----------------------------------
    IDO = 0
    kinfo = 0     ! start from a random vector
    iter = 0
    NewSystem = .TRUE.

    DO WHILE( ido /= 99 )

      IF ( Matrix % Symmetric ) THEN
        CALL DSAUPD( ido, BMAT, N, Which, NEV, TOL, RESID, NCV, V, N, &
            IPARAM, IPNTR, WORKD, WORKL, lWORKL, kinfo )
      ELSE
        CALL DNAUPD( ido, BMAT, N, Which, NEV, TOL, RESID, NCV, V, N, &
            IPARAM, IPNTR, WORKD, WORKL, lWORKL, kinfo )
      END IF

      SELECT CASE( ido )
      CASE( -1, 1 )
        ! y = OP*x
        CALL ShowArpackProgress( Caller, iter )
        x => WORKD( IPNTR(1) : IPNTR(1)+N-1 )
        y => WORKD( IPNTR(2) : IPNTR(2)+N-1 )

        IF ( Matrix % Lumped ) THEN
          CALL CRS_MatrixVectorMultiply( Matrix, x, y )
          x = y       ! required by DSAUPD in mode 2
          ! The rows of Dirichlet conditions have no mass, and the values are zero:
          y = 0.0_dp
          DO i=1,N
            s = Matrix % MassValues( Matrix % Diag(i) )
            IF ( s /= 0.0_dp ) y(i) = x(i) / s
          END DO
        ELSE
          IF ( ido == -1 ) THEN
            CALL MassMatrixVector( Matrix, x, y )
            x = y
            b => x
          ELSE
            b => WORKD( IPNTR(3) : IPNTR(3)+N-1 )
          END IF

          ! y is for output only, so it is free to be used as the initial guess:
          IF ( ListGetLogical( Params, 'Linear System Nullify Guess', Found ) ) y = 0.0_dp

          CALL SolveEigenLinsys( Method, Matrix, y, b, Solver, NewSystem, .FALSE., Caller )
        END IF

      CASE( 2 )
        ! y = M*x
        x => WORKD( IPNTR(1) : IPNTR(1)+N-1 )
        y => WORKD( IPNTR(2) : IPNTR(2)+N-1 )

        IF ( Matrix % Lumped ) THEN
          DO i=1,N
            y(i) = x(i) * Matrix % MassValues( Matrix % Diag(i) )
          END DO
        ELSE
          CALL MassMatrixVector( Matrix, x, y )
        END IF
      END SELECT

      IF ( NewSystem .AND. ido /= 2 ) THEN
        CALL ReuseLinsysSetup( Params )
        NewSystem = .FALSE.
      END IF
    END DO

    CALL RestoreLinsysFlags( Params, Flags )

    ! Extract the eigenvalues to D and the eigenvectors to V:
    ! -------------------------------------------------------
    D = 0.0_dp
    IF ( Matrix % Symmetric ) THEN
      CALL CheckArpackStatus( Caller, 'DSAUPD', kinfo )
      CALL DSEUPD( .TRUE., 'A', Choose, D, V, N, SigmaR, &
          BMAT, N, Which, NEV, TOL, RESID, NCV, V, N, &
          IPARAM, IPNTR, WORKD, WORKL, lWORKL, IERR )
      CALL CheckArpackExtraction( Caller, 'DSEUPD', IERR )
    ELSE
      CALL CheckArpackStatus( Caller, 'DNAUPD', kinfo )
      CALL DNEUPD( .TRUE., 'A', Choose, D, D(1,2), V, N, SigmaR, SigmaI, WORKEV, &
          BMAT, N, Which, NEV, TOL, RESID, NCV, V, N, &
          IPARAM, IPNTR, WORKD, WORKL, lWORKL, IERR )
      CALL CheckArpackExtraction( Caller, 'DNEUPD', IERR )
    END IF

    CALL ShowArpackSummary( Caller, NEIG, TOL, iter, IPARAM )

    ! Sort the eigenvalues, and copy the eigenpairs to Elmer structures. The
    ! eigenvectors are normalized later in ScaleEigenVectors.
    ! ----------------------------------------------------------------------
    EigValues(1:NEIG) = CMPLX( D(1:NEIG,1), D(1:NEIG,2), KIND=dp )
    CALL EigenSystemSorting( Params, NEIG, Perm, EigValues )

    CALL Info( Caller, 'Copying Eigenvectors to solution', Level=12 )
    DO i=1,NEIG
      CALL ShowEigenvalue( Caller, i, EigValues(i) )

      CALL GetRitzVector( D, V, Perm(i), Vr, Vi )
      EigVectors(i,1:N) = CMPLX( Vr, Vi, KIND=dp )
    END DO

    ! Return to the original matrix:
    ! ------------------------------
    IF ( ScaleSystem ) CALL BackScaleLinearSystem( Solver, Matrix, EigenVectors = EigVectors )

    IF ( SigmaR /= 0.0_dp ) THEN
      Matrix % Values = Matrix % Values + SigmaR * Matrix % MassValues
    END IF

    IF ( ListGetLogical( Params, 'Eigen System Compute Residuals', Found ) ) THEN
      CALL Info( Caller, 'Computing eigen system residuals', Level=8 )
      CALL CheckResiduals( Matrix, NEIG, EigValues, EigVectors )
    END IF
    CALL Info( Caller, '--------------------------------', Level=4 )
#else
    CALL Fatal( Caller, 'Arpack Eigen System Solver not available!' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE ArpackEigenSolve
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solution of stability (buckling) problems using ARPACK library. The roles of the
!> matrices are changed: the problem M x = mu A x is solved, with M the geometric
!> stiffness matrix stored as the mass matrix, and the eigenvalues are lambda = 1/mu.
!------------------------------------------------------------------------------
  SUBROUTINE ArpackStabEigenSolve( Solver, Matrix, N, NEIG, EigValues, EigVectors )
!------------------------------------------------------------------------------
    TYPE(Solver_t), TARGET :: Solver
    TYPE(Matrix_t), POINTER :: Matrix
    INTEGER :: N, NEIG
    COMPLEX(KIND=dp) :: EigValues(:), EigVectors(:,:)
!------------------------------------------------------------------------------
    CHARACTER(*), PARAMETER :: Caller = 'StabEigenSolve'
#ifdef USE_ARPACK
    ! Variables of ARPACK
    CHARACTER(LEN=1) :: BMAT
    CHARACTER(LEN=2) :: Which
    INTEGER :: IDO, NCV, lWORKL, kinfo, IERR, Mode, IPARAM(11), IPNTR(14)
    REAL(KIND=dp) :: Sigma, TOL
    REAL(KIND=dp), ALLOCATABLE, TARGET :: WORKD(:)
    REAL(KIND=dp), ALLOCATABLE :: RESID(:), WORKL(:), D(:), V(:,:)
    LOGICAL, ALLOCATABLE :: Choose(:)

    TYPE(ValueList_t), POINTER :: Params
    TYPE(LinsysFlags_t) :: Flags
    CHARACTER(:), ALLOCATABLE :: Method
    REAL(KIND=dp), POINTER CONTIG :: x(:), y(:)
    INTEGER :: i, iter, istat, Perm(NEIG)
    LOGICAL :: Found, NewSystem
!------------------------------------------------------------------------------
    IF ( Matrix % Lumped ) THEN
      CALL Error( Caller, 'Lumped matrices are not allowed in stability analysis.' )
    END IF

    Params => Solver % Values

    ! Set up ARPACK:
    ! --------------
    NCV = MIN( 3*NEIG + 1, N )
    lWORKL = NCV*(NCV+8)
    TOL = ArpackTolerance( Params )

    ! The eigenvalues are inverted as in mode 3, although the problem is given in mode 2
    CALL ArpackSetWhich( Params, .FALSE., Mode, Which )
    SELECT CASE( ListGetString( Params, 'Eigen System Select', Found ) )
    CASE( 'smallest algebraic' ); Which = 'LA'
    CASE( 'largest algebraic' );  Which = 'SA'
    END SELECT
    Mode = 2
    IPARAM = ArpackParameters( Params, Mode )
    BMAT = 'G'
    Sigma = 0.0_dp

    ALLOCATE( WORKD(3*N), RESID(N), WORKL(lWORKL), D(NCV), V(N,NCV), Choose(NCV), STAT=istat )
    IF ( istat /= 0 ) CALL Fatal( Caller, 'Memory allocation error.' )
    V = 0.0_dp

    ! Set up the linear system:
    ! -------------------------
    CALL InitLinsysFlags( Params, Flags )

    IF ( ListGetString( Params, 'Linear System Solver', Found ) == 'direct' ) THEN
      Method = 'direct'
      IF ( NeedsCRSFactors( Params ) ) Found = CRS_ILUT( Matrix, 0.0_dp )
    ELSE IF ( Solver % MultiGridSolver ) THEN
      Method = 'multigrid'
    ELSE
      Method = 'iterative'
    END IF

    ! Main loop (reverse communication):
    ! ----------------------------------
    IDO = 0
    kinfo = 0     ! start from a random vector
    iter = 0
    NewSystem = .TRUE.

    DO WHILE( ido /= 99 )

      CALL DSAUPD( ido, BMAT, N, Which, NEIG, TOL, RESID, NCV, V, N, &
          IPARAM, IPNTR, WORKD, WORKL, lWORKL, kinfo )

      SELECT CASE( ido )
      CASE( -1, 1 )
        ! y = inv(A)*M*x
        CALL ShowArpackProgress( Caller, iter )
        x => WORKD( IPNTR(1) : IPNTR(1)+N-1 )
        y => WORKD( IPNTR(2) : IPNTR(2)+N-1 )

        CALL MassMatrixVector( Matrix, x, y )
        x = y         ! required by DSAUPD in mode 2
        CALL SolveEigenLinsys( Method, Matrix, y, x, Solver, NewSystem, .FALSE., Caller )

      CASE( 2 )
        ! y = A*x
        CALL CRS_MatrixVectorMultiply( Matrix, WORKD(IPNTR(1)), WORKD(IPNTR(2)) )
      END SELECT

      IF ( NewSystem .AND. ido /= 2 ) THEN
        CALL ReuseLinsysSetup( Params )
        NewSystem = .FALSE.
      END IF
    END DO

    CALL RestoreLinsysFlags( Params, Flags )
    CALL CheckArpackStatus( Caller, 'DSAUPD', kinfo )

    ! Extract the eigenvalues to D and the eigenvectors to V:
    ! -------------------------------------------------------
    D = 0.0_dp
    CALL DSEUPD( .TRUE., 'A', Choose, D, V, N, Sigma, &
        BMAT, N, Which, NEIG, TOL, RESID, NCV, V, N, &
        IPARAM, IPNTR, WORKD, WORKL, lWORKL, IERR )
    CALL CheckArpackExtraction( Caller, 'DSEUPD', IERR )

    CALL ShowArpackSummary( Caller, NEIG, TOL, iter, IPARAM )

    ! Sort the eigenvalues, and copy the eigenpairs to Elmer structures. The
    ! eigenvectors are normalized later in ScaleEigenVectors.
    ! ----------------------------------------------------------------------
    EigValues(1:NEIG) = CMPLX( 1.0_dp / D(1:NEIG), 0.0_dp, KIND=dp )
    CALL EigenSystemSorting( Params, NEIG, Perm, EigValues )

    DO i=1,NEIG
      CALL ShowEigenvalue( Caller, i, EigValues(i) )

      EigVectors(i,1:N) = CMPLX( V(:,Perm(i)), 0.0_dp, KIND=dp )
      IF ( REAL( EigValues(i) ) < 0.0_dp ) THEN
        EigVectors(i,:) = EigVectors(i,:) * CMPLX( 0.0_dp, 1.0_dp, KIND=dp )
      END IF
    END DO
    CALL Info( Caller, '--------------------------------', Level=4 )
#else
    CALL Fatal( Caller, 'Arpack Eigen System Solver not available!' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE ArpackStabEigenSolve
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solution of eigenvalue problems using ARPACK library, complex-valued version.
!------------------------------------------------------------------------------
  SUBROUTINE ArpackEigenSolveComplex( Solver, Matrix, N, NEIG, EigValues, EigVectors )
!------------------------------------------------------------------------------
    TYPE(Solver_t), TARGET :: Solver
    TYPE(Matrix_t), POINTER :: Matrix
    INTEGER :: N, NEIG                      !< N is the number of complex-valued unknowns
    COMPLEX(KIND=dp) :: EigValues(:), EigVectors(:,:)
!------------------------------------------------------------------------------
    CHARACTER(*), PARAMETER :: Caller = 'EigenSolveComplex'
#ifdef USE_ARPACK
    ! Variables of ARPACK
    CHARACTER(LEN=1) :: BMAT
    CHARACTER(LEN=2) :: Which
    INTEGER :: IDO, NCV, lWORKL, kinfo, IERR, Mode, IPARAM(11), IPNTR(14)
    COMPLEX(KIND=dp) :: Sigma
    REAL(KIND=dp) :: TOL
    COMPLEX(KIND=dp), ALLOCATABLE, TARGET :: WORKD(:)
    COMPLEX(KIND=dp), ALLOCATABLE :: RESID(:), WORKL(:), WORKEV(:), D(:), V(:,:)
    REAL(KIND=dp), ALLOCATABLE :: RWORK(:)
    LOGICAL, ALLOCATABLE :: Choose(:)

    TYPE(ValueList_t), POINTER :: Params
    TYPE(LinsysFlags_t) :: Flags
    CHARACTER(:), ALLOCATABLE :: Method
    COMPLEX(KIND=dp), POINTER CONTIG :: x(:), y(:), z(:)
    REAL(KIND=dp), ALLOCATABLE, TARGET :: Solution(:), ForceVector(:)
    INTEGER :: i, iter, istat, Perm(NEIG)
    LOGICAL :: Found, NewSystem, ScaleSystem, StandardForm
!------------------------------------------------------------------------------
    CALL Info( Caller, 'Starting eigen system solution with complex matrices!', Level=6 )

    Params => Solver % Values

    IF ( Matrix % Lumped ) THEN
      CALL Warn( Caller, 'No implementation for a lumped matrix in Mode 2' )
    END IF

    ! Set up ARPACK:
    ! --------------
    NCV = NumberOfLanczosVectors( Params, Caller, N, NEIG )
    lWORKL = 3*NCV**2 + 6*NCV
    TOL = ArpackTolerance( Params )
    CALL ArpackSetWhich( Params, .FALSE., Mode, Which )
    BMAT = 'G'

    ! The generalized mode of ARPACK uses the M-inner product and so needs M to be
    ! Hermitian positive semidefinite. If this cannot be guaranteed, use instead the
    ! Euclidean inner product and apply ARPACK to the standard eigenvalue problem
    ! for OP = inv(A-sigma*M)*M.
    StandardForm = ListGetLogical( Params, 'Eigen System Standard Form', Found )
    IF ( StandardForm ) THEN
      BMAT = 'I'
      Mode = 1
    END IF
    CALL Info( Caller, 'The ARPACK routine znaupd will be called in mode '//I2S(Mode), Level=12 )
    IPARAM = ArpackParameters( Params, Mode )

    ! ZNEUPD can return more than NEIG values, if there is a tie in the selection criterion
    ! at the boundary (e.g. a split complex conjugate pair), so D must be larger than NEIG:
    ALLOCATE( WORKD(3*N), RESID(N), WORKL(lWORKL), WORKEV(2*NCV), D(NCV), V(N,NCV), &
        RWORK(NCV), Choose(NCV), Solution(2*N), ForceVector(2*N), STAT=istat )
    IF ( istat /= 0 ) CALL Fatal( Caller, 'Memory allocation error.' )

    ! Set up the linear system (A-sigma*M):
    ! -------------------------------------
    CALL InitLinsysFlags( Params, Flags )

    ScaleSystem = EigenScalingActive( Params, Caller )

    Sigma = CMPLX( ListGetConstReal( Params, 'Eigen System Shift', Found ), &
        ListGetConstReal( Params, 'Eigen System Shift Im', Found ), KIND=dp )
    IF ( ABS(Sigma) > AEPS ) CALL ShiftComplexMatrix( Matrix, -Sigma )

    IF ( ScaleSystem ) CALL ScaleLinearSystem( Solver, Matrix, Shift = Sigma )

    Method = ListGetString( Params, 'Linear System Solver', Found )
    IF ( NeedsCRSFactors( Params ) ) Found = CRS_ComplexILUT( Matrix, 0.0_dp )

    ! Main loop (reverse communication):
    ! ----------------------------------
    IDO = 0
    kinfo = 0     ! start from a random vector
    iter = 0
    NewSystem = .TRUE.

    DO WHILE( ido /= 99 )

      CALL ZNAUPD( ido, BMAT, N, Which, NEIG, TOL, RESID, NCV, V, N, &
          IPARAM, IPNTR, WORKD, WORKL, lWORKL, RWORK, kinfo )

      SELECT CASE( ido )
      CASE( -1, 1 )
        ! y = OP*x
        CALL ShowArpackProgress( Caller, iter )
        x => WORKD( IPNTR(1) : IPNTR(1)+N-1 )
        y => WORKD( IPNTR(2) : IPNTR(2)+N-1 )

        IF ( ido == -1 .OR. StandardForm ) THEN
          CALL ComplexMassMatrixVector( Matrix, x, y )
          z => y
        ELSE
          z => WORKD( IPNTR(3) : IPNTR(3)+N-1 )
        END IF

        ! The linear solvers use real-valued vectors:
        ForceVector(1::2) = REAL( z )
        ForceVector(2::2) = AIMAG( z )

        IF ( ListGetLogical( Params, 'Linear System Nullify Guess', Found ) ) THEN
          Solution = 0.0_dp
        ELSE
          Solution(1::2) = REAL( y )
          Solution(2::2) = AIMAG( y )
        END IF

        CALL SolveEigenLinsys( Method, Matrix, Solution, ForceVector, Solver, &
            NewSystem, .FALSE., Caller )

        y = CMPLX( Solution(1::2), Solution(2::2), KIND=dp )

      CASE( 2 )
        ! y = M*x
        CALL ComplexMassMatrixVector( Matrix, WORKD(IPNTR(1)), WORKD(IPNTR(2)) )
      END SELECT

      IF ( NewSystem .AND. ido /= 2 ) THEN
        CALL ReuseLinsysSetup( Params )
        NewSystem = .FALSE.
      END IF
    END DO

    CALL RestoreLinsysFlags( Params, Flags )
    CALL CheckArpackStatus( Caller, 'ZNAUPD', kinfo )

    ! Extract the eigenvalues to D and the eigenvectors to V:
    ! -------------------------------------------------------
    D = 0.0_dp
    CALL ZNEUPD( .TRUE., 'A', Choose, D, V, N, Sigma, WORKEV, &
        BMAT, N, Which, NEIG, TOL, RESID, NCV, V, N, &
        IPARAM, IPNTR, WORKD, WORKL, lWORKL, RWORK, IERR )
    CALL CheckArpackExtraction( Caller, 'ZNEUPD', IERR )

    IF ( StandardForm ) CALL StandardToOriginalEigenvalues( D(1:NEIG), Sigma )

    CALL ShowArpackSummary( Caller, NEIG, TOL, iter, IPARAM )

    ! Sort the eigenvalues, and copy the eigenpairs to Elmer structures:
    ! ------------------------------------------------------------------
    EigValues(1:NEIG) = D(1:NEIG)
    CALL EigenSystemSorting( Params, NEIG, Perm, EigValues )

    EigVectors = CMPLX( 0.0_dp, 0.0_dp, KIND=dp )
    DO i=1,NEIG
      CALL ShowEigenvalue( Caller, i, EigValues(i) )
      EigVectors(i,1:N) = V(:,Perm(i))
    END DO

    ! Return to the original matrix:
    ! ------------------------------
    IF ( ScaleSystem ) CALL BackScaleLinearSystem( Solver, Matrix, EigenVectors = EigVectors )

    IF ( ABS(Sigma) > AEPS ) CALL ShiftComplexMatrix( Matrix, Sigma )

    IF ( ListGetLogical( Params, 'Eigen System Compute Residuals', Found ) ) THEN
      CALL Info( Caller, 'Computing eigen system residuals', Level=8 )
      CALL CheckResidualsComplex( Matrix, NEIG, EigValues, EigVectors )
    END IF
    CALL Info( Caller, '--------------------------------', Level=4 )

    CALL Info( Caller, 'Finished eigen system solution!', Level=8 )
#else
    CALL Fatal( Caller, 'Arpack Eigen System Solver not available!' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE ArpackEigenSolveComplex
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Solution of damped (quadratic) eigenvalue problems using ARPACK library,
!>
!>     lambda^2 M x + lambda B x + K x = 0.
!>
!> The problem is written as a first order system of double size for (x, lambda x),
!>
!>     |  0   M | |    x     |          | M  0 | |    x     |
!>     | -K  -B | | lambda x | = lambda | 0  M | | lambda x |
!>
!> By default the mass matrix is replaced on the first row by the identity matrix
!> scaled by IScale, see the keyword "Eigen System Use Identity".
!------------------------------------------------------------------------------
  SUBROUTINE ArpackDampedEigenSolve( Solver, KMatrix, N, NEIG, EigValues, EigVectors )
!------------------------------------------------------------------------------
    USE ElementUtils, ONLY : FreeMatrix

    TYPE(Solver_t), TARGET :: Solver
    TYPE(Matrix_t), POINTER :: KMatrix
    INTEGER :: N, NEIG                      !< Size and number of eigenvalues for the double system
    COMPLEX(KIND=dp) :: EigValues(:), EigVectors(:,:)
!------------------------------------------------------------------------------
    CHARACTER(*), PARAMETER :: Caller = 'DampedEigenSolve'
#ifdef USE_ARPACK
    ! Variables of ARPACK
    CHARACTER(LEN=1) :: BMAT
    CHARACTER(LEN=2) :: Which
    INTEGER :: IDO, NEV, NCV, lWORKL, kinfo, IERR, Mode, IPARAM(11), IPNTR(14)
    REAL(KIND=dp) :: SigmaR, SigmaI, TOL
    REAL(KIND=dp), ALLOCATABLE, TARGET :: WORKD(:)
    REAL(KIND=dp), ALLOCATABLE :: RESID(:), WORKL(:), WORKEV(:), D(:,:), V(:,:)
    LOGICAL, ALLOCATABLE :: Choose(:)

    TYPE(ValueList_t), POINTER :: Params
    TYPE(Matrix_t), POINTER :: MMatrix, BMatrix
    REAL(KIND=dp), POINTER CONTIG :: x(:), y(:), z(:)
    COMPLEX(KIND=dp) :: s, EigTemp(NEIG)
    INTEGER :: i, j, k, l, m, iter, istat, MaxIter, ILU, Perm(NEIG)
    REAL(KIND=dp), ALLOCATABLE :: Vr(:), Vi(:)
    REAL(KIND=dp) :: LinTol, IScale
    LOGICAL :: Found, UseI
!------------------------------------------------------------------------------
    Params => Solver % Values

    ! So far only the iterative solver and non-lumped matrices are allowed
    IF ( KMatrix % Lumped ) THEN
      CALL Error( Caller, 'Lumped matrixes are not allowed' )
    END IF

    IF ( ListGetString( Params, 'Linear System Solver', Found ) == 'direct' ) THEN
      CALL Error( Caller, 'Direct solver is not allowed' )
    END IF

    IF ( Solver % MultiGridSolver ) THEN
      CALL Error( Caller, 'MultiGrid solver is not allowed' )
    END IF

    m = N/2       ! the size of the original problem

    ! Set up ARPACK:
    ! --------------
    NCV = MIN( 3*NEIG + 1, N )
    lWORKL = 3*NCV**2 + 6*NCV
    TOL = ArpackTolerance( Params )
    CALL ArpackSetWhich( Params, .FALSE., Mode, Which )
    IPARAM = ArpackParameters( Params, Mode )
    BMAT = 'G'
    ! ARPACK may increase NEV in order not to split a complex conjugate pair:
    NEV = NEIG
    SigmaR = 0.0_dp
    SigmaI = 0.0_dp

    ALLOCATE( WORKD(3*N), RESID(N), WORKL(lWORKL), D(NCV,2), &
        WORKEV(3*NCV), V(N,NCV), Choose(NCV), Vr(m), Vi(m), STAT=istat )
    IF ( istat /= 0 ) CALL Fatal( Caller, 'Memory allocation error.' )

    Choose = .FALSE.
    WORKL = 0.0_dp
    WORKEV = 0.0_dp
    V = 0.0_dp

    ! Set up the linear system:
    ! -------------------------
    MaxIter = ListGetInteger( Params, 'Linear System Max Iterations', Found, 1 )
    IF ( .NOT. Found ) MaxIter = 100

    LinTol = ListGetConstReal( Params, 'Linear System Convergence Tolerance', Found )
    IF ( .NOT. Found ) LinTol = TOL / 100

    UseI = ListGetLogical( Params, 'Eigen System Use Identity', Found )
    IF ( .NOT. Found ) UseI = .TRUE.

    MMatrix => ShareStructure( KMatrix, KMatrix % MassValues )
    BMatrix => ShareStructure( KMatrix, KMatrix % DampValues )
    IScale = MAXVAL( ABS( MMatrix % Values ) )

    ILU = PreconditionerLevel()
    KMatrix % Cholesky = ListGetLogical( Params, 'Linear System Symmetric ILU', Found )
    Found = CRS_IncompleteLU( KMatrix, ILU, Params )
    IF ( .NOT. UseI ) Found = CRS_IncompleteLU( MMatrix, ILU, Params )

    ! Main loop (reverse communication):
    ! ----------------------------------
    IDO = 0
    kinfo = 0     ! start from a random vector
    iter = 0

    DO WHILE( ido /= 99 )

      CALL DNAUPD( ido, BMAT, N, Which, NEV, TOL, RESID, NCV, V, N, &
          IPARAM, IPNTR, WORKD, WORKL, lWORKL, kinfo )

      SELECT CASE( ido )
      CASE( -1 )
        ! y = inv(A)*M*x
        x => WORKD( IPNTR(1) : IPNTR(1)+N-1 )
        y => WORKD( IPNTR(2) : IPNTR(2)+N-1 )
        CALL StateMassVector( m, MMatrix, x, y, UseI, IScale )
        x = y
        CALL EigenBiCG( N, KMatrix, MMatrix, BMatrix, y, x, MaxIter, LinTol, UseI, IScale )

      CASE( 1 )
        ! y = inv(A)*z
        CALL ShowArpackProgress( Caller, iter )
        y => WORKD( IPNTR(2) : IPNTR(2)+N-1 )
        z => WORKD( IPNTR(3) : IPNTR(3)+N-1 )
        CALL EigenBiCG( N, KMatrix, MMatrix, BMatrix, y, z, MaxIter, LinTol, UseI, IScale )

      CASE( 2 )
        ! y = M*x
        x => WORKD( IPNTR(1) : IPNTR(1)+N-1 )
        y => WORKD( IPNTR(2) : IPNTR(2)+N-1 )
        CALL StateMassVector( m, MMatrix, x, y, UseI, IScale )
      END SELECT
    END DO

    CALL CheckArpackStatus( Caller, 'DNAUPD', kinfo )

    ! Extract the eigenvalues to D and the eigenvectors to V:
    ! -------------------------------------------------------
    D = 0.0_dp
    CALL DNEUPD( .TRUE., 'A', Choose, D, D(1,2), V, N, SigmaR, SigmaI, WORKEV, &
        BMAT, N, Which, NEV, TOL, RESID, NCV, V, N, &
        IPARAM, IPNTR, WORKD, WORKL, lWORKL, IERR )
    CALL CheckArpackExtraction( Caller, 'DNEUPD', IERR )

    CALL ShowArpackSummary( Caller, NEIG, TOL, iter, IPARAM )

    ! Sort the eigenvalues:
    ! ---------------------
    EigTemp = CMPLX( D(1:NEIG,1), D(1:NEIG,2), KIND=dp )
    CALL EigenSystemSorting( Params, NEIG, Perm, EigTemp )

    ! Copy the eigenpairs to Elmer structures, one of each complex conjugate pair:
    ! ----------------------------------------------------------------------------
    l = 1
    DO i=1,NEIG/2
      IF ( i > 1 ) THEN
        ! Skip the conjugate of the previous one
        IF ( AIMAG( EigValues(i-1) ) /= 0 ) THEN
          IF ( ABS( AIMAG( EigTemp(l) ) ) == ABS( AIMAG( EigValues(i-1) ) ) ) l = l + 1
        END IF
      END IF

      EigValues(i) = EigTemp(l)
      CALL GetRitzVector( D, V(1:m,:), Perm(l), Vr, Vi )
      IF ( i > 1 .AND. AIMAG( EigValues(i) ) < 0 ) THEN
        EigValues(i) = CONJG( EigValues(i) )
        Vi = -Vi
      END IF
      CALL ShowEigenvalue( Caller, i, EigValues(i) )
      EigVectors(i,1:m) = CMPLX( Vr, Vi, KIND=dp )
      l = l + 1
    END DO

    ! Normalize the eigenvectors with respect to the mass matrix:
    ! -----------------------------------------------------------
    DO i=1,NEIG/2
      s = 0.0_dp
      DO j=1,m
        DO k=MMatrix % Rows(j), MMatrix % Rows(j+1)-1
          s = s + MMatrix % Values(k) * &
              CONJG( EigVectors(i,j) ) * EigVectors(i,MMatrix % Cols(k))
        END DO
      END DO
      IF ( ABS(s) > 0 ) EigVectors(i,:) = EigVectors(i,:) / SQRT(s)
    END DO

    CALL Warn( Caller, 'Check that the scaling is not done twice if you call this!' )
    CALL Info( Caller, '--------------------------------', Level=4 )

    CALL FreeSharedStructure( MMatrix )
    CALL FreeSharedStructure( BMatrix )

  CONTAINS

    !> Create a matrix with the structure of A and the given values.
    FUNCTION ShareStructure( A, Values ) RESULT( B )
      TYPE(Matrix_t), POINTER :: A, B
      REAL(KIND=dp), POINTER CONTIG :: Values(:)

      B => AllocateMatrix()
      B % NumberOfRows = A % NumberOfRows
      B % Rows => A % Rows
      B % Cols => A % Cols
      B % Diag => A % Diag
      B % Values => Values
    END FUNCTION ShareStructure

    SUBROUTINE FreeSharedStructure( A )
      TYPE(Matrix_t), POINTER :: A

      NULLIFY( A % Rows, A % Cols, A % Diag, A % Values )
      CALL FreeMatrix( A )
    END SUBROUTINE FreeSharedStructure

    !> Only the ILUn preconditioners are available.
    FUNCTION PreconditionerLevel() RESULT( Level )
      INTEGER :: Level
      CHARACTER(:), ALLOCATABLE :: str

      Level = 0
      str = ListGetString( Params, 'Linear System Preconditioning', Found )
      IF ( .NOT. Found ) THEN
        CALL Warn( Caller, 'Using ILU0 preconditioning' )
      ELSE IF ( str == 'none' .OR. str == 'diagonal' .OR. &
          str == 'ilut' .OR. str == 'multigrid' ) THEN
        CALL Warn( Caller, 'Using ILU0 preconditioning' )
      ELSE IF ( SEQL( str, 'ilu' ) ) THEN
        Level = ILULevel( str )
      ELSE
        CALL Warn( Caller, 'Unknown preconditioner type, using ILU0' )
      END IF
    END FUNCTION PreconditionerLevel
#else
    CALL Fatal( Caller, 'Arpack Eigen System Solver not available!' )
#endif
!------------------------------------------------------------------------------
  END SUBROUTINE ArpackDampedEigenSolve
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Preconditioned BiCGStab iteration for the first order system of the damped
!> eigenvalue problem, see ArpackDampedEigenSolve.
!------------------------------------------------------------------------------
  SUBROUTINE EigenBiCG( n, KMatrix, MMatrix, BMatrix, x, b, Rounds, TOL, UseI, IScale )
!------------------------------------------------------------------------------
    INTEGER :: n                            !< Size of the first order system
    TYPE(Matrix_t), POINTER :: KMatrix, MMatrix, BMatrix
    REAL(KIND=dp) CONTIG :: x(:), b(:)
    INTEGER :: Rounds
    REAL(KIND=dp) :: TOL, IScale
    LOGICAL :: UseI
!------------------------------------------------------------------------------
    INTEGER :: i, m
    REAL(KIND=dp) :: alpha, beta, omega, rho, oldrho, bnorm
    REAL(KIND=dp), ALLOCATABLE :: r(:), Ri(:), P(:), V(:), S(:), T(:), T1(:), T2(:)
    CHARACTER(*), PARAMETER :: Caller = 'EigenBiCG'
!------------------------------------------------------------------------------
    m = n/2
    ALLOCATE( r(n), Ri(n), P(n), V(n), S(n), T(n), T1(n), T2(n) )

    CALL StateMatrixVector( m, KMatrix, MMatrix, BMatrix, x, r, UseI, IScale )
    r = b(1:n) - r

    Ri = r
    P = 0.0_dp
    V = 0.0_dp
    omega  = 1
    alpha  = 0
    oldrho = 1
    bnorm = DOT_PRODUCT( b(1:n), b(1:n) )

    CALL Info( Caller, '--------------------' )
    CALL Info( Caller, 'Begin BiCG iteration' )
    CALL Info( Caller, '--------------------' )

    DO i=1,Rounds
      rho = DOT_PRODUCT( r, Ri )
      beta = alpha * rho / ( oldrho * omega )
      P = r + beta * (P - omega*V)

      CALL Precondition( P, T1 )
      CALL StateMatrixVector( m, KMatrix, MMatrix, BMatrix, T1, V, UseI, IScale )
      alpha = rho / DOT_PRODUCT( Ri, V )
      S = r - alpha * V

      CALL Precondition( S, T2 )
      CALL StateMatrixVector( m, KMatrix, MMatrix, BMatrix, T2, T, UseI, IScale )
      omega = DOT_PRODUCT( T, S ) / DOT_PRODUCT( T, T )
      oldrho = rho

      r = S - omega*T
      x(1:n) = x(1:n) + alpha*T1 + omega*T2

      WRITE(*,*) i, DOT_PRODUCT( r, r ) / bnorm

      IF ( DOT_PRODUCT( r, r ) / bnorm < TOL ) THEN
        ! Check the convergence with the true residual
        CALL StateMatrixVector( m, KMatrix, MMatrix, BMatrix, x, r, UseI, IScale )
        r = b(1:n) - r

        WRITE( Message,* ) 'Correct residual:', DOT_PRODUCT( r, r ) / bnorm
        CALL Info( Caller, Message )

        IF ( DOT_PRODUCT( r, r ) / bnorm < TOL ) EXIT
      END IF
    END DO

    IF ( DOT_PRODUCT( r, r ) / bnorm >= TOL ) CALL Fatal( Caller, 'Failed to converge' )

  CONTAINS

    !> Apply the preconditioner that neglects the damping matrix, z = inv(P) u with
    !> P = [ 0 M; -K 0 ], using the incomplete factors of the matrices.
    SUBROUTINE Precondition( u, z )
      REAL(KIND=dp), INTENT(IN) :: u(:)
      REAL(KIND=dp), INTENT(OUT) :: z(:)
      REAL(KIND=dp) :: Tmp(m)

      Tmp = u(1:m)
      IF ( UseI ) THEN
        Tmp = Tmp / IScale
      ELSE
        CALL CRS_LUSolve( m, MMatrix, Tmp )
      END IF
      z(m+1:n) = Tmp

      Tmp = u(m+1:n)
      CALL CRS_LUSolve( m, KMatrix, Tmp )
      z(1:m) = -Tmp
    END SUBROUTINE Precondition
!------------------------------------------------------------------------------
  END SUBROUTINE EigenBiCG
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Compute b = [ 0 M; -K -B ] x for the damped eigenvalue problem.
!------------------------------------------------------------------------------
  SUBROUTINE StateMatrixVector( n, KMatrix, MMatrix, BMatrix, x, b, UseI, IScale )
!------------------------------------------------------------------------------
    INTEGER :: n                            !< Size of the original problem
    TYPE(Matrix_t), POINTER :: KMatrix, MMatrix, BMatrix
    REAL(KIND=dp) CONTIG :: x(:), b(:)
    LOGICAL :: UseI                         !< Use IScale*I in place of M
    REAL(KIND=dp) :: IScale
!------------------------------------------------------------------------------
    REAL(KIND=dp), ALLOCATABLE :: Tmp(:)
!------------------------------------------------------------------------------
    ALLOCATE( Tmp(n) )

    IF ( UseI ) THEN
      b(1:n) = x(n+1:2*n) * IScale
    ELSE
      CALL CRS_MatrixVectorMultiply( MMatrix, x(n+1:2*n), b(1:n) )
    END IF

    CALL CRS_MatrixVectorMultiply( KMatrix, x(1:n), Tmp )
    b(n+1:2*n) = -Tmp

    CALL CRS_MatrixVectorMultiply( BMatrix, x(n+1:2*n), Tmp )
    b(n+1:2*n) = b(n+1:2*n) - Tmp
!------------------------------------------------------------------------------
  END SUBROUTINE StateMatrixVector
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Compute b = [ M 0; 0 M ] x for the damped eigenvalue problem.
!------------------------------------------------------------------------------
  SUBROUTINE StateMassVector( n, MMatrix, x, b, UseI, IScale )
!------------------------------------------------------------------------------
    INTEGER :: n                            !< Size of the original problem
    TYPE(Matrix_t), POINTER :: MMatrix
    REAL(KIND=dp) CONTIG :: x(:), b(:)
    LOGICAL :: UseI                         !< Use IScale*I in place of the first M
    REAL(KIND=dp) :: IScale
!------------------------------------------------------------------------------
    IF ( UseI ) THEN
      b(1:n) = x(1:n) * IScale
    ELSE
      CALL CRS_MatrixVectorMultiply( MMatrix, x(1:n), b(1:n) )
    END IF
    CALL CRS_MatrixVectorMultiply( MMatrix, x(n+1:2*n), b(n+1:2*n) )
!------------------------------------------------------------------------------
  END SUBROUTINE StateMassVector
!------------------------------------------------------------------------------


!==============================================================================
! Postprocessing of the eigenvectors
!==============================================================================

!------------------------------------------------------------------------------
!> Scale both real and complex valued eigenvectors so that x^H(M x) = 1. This is
!> probably already done, but there is no harm in redoing. Optionally scale so
!> that the maximum amplitude is one.
!------------------------------------------------------------------------------
  SUBROUTINE ScaleEigenVectors( Matrix, EigVectors, NoEigen, NormalizeToUnity )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), TARGET :: Matrix
    COMPLEX(KIND=dp) :: EigVectors(:,:)
    INTEGER :: NoEigen
    LOGICAL :: NormalizeToUnity
!------------------------------------------------------------------------------
    INTEGER :: i, n
    REAL(KIND=dp) :: r
    COMPLEX(KIND=dp) :: s
    CHARACTER(*), PARAMETER :: Caller = 'ScaleEigenVectors'
!------------------------------------------------------------------------------
    CALL Info( Caller, 'Scaling eigen vectors', Level=10 )

    n = Matrix % NumberOfRows
    IF ( Matrix % Complex ) n = n / 2
    ! The matrix may have more rows than the stored vectors, e.g. a collection
    ! matrix with the rows of constraints, which carry no mass.
    n = MIN( n, SIZE( EigVectors, 2 ) )

    DO i=1,NoEigen
      IF ( Matrix % Complex ) THEN
        IF ( NormalizeToUnity ) THEN
          s = ParallelReduction( LargestComponent( EigVectors(i,1:n) ), 2 )
        ELSE
          s = ComplexMassProduct( EigVectors(i,1:n) )
          s = CMPLX( ParallelReduction( REAL(s) ), ParallelReduction( AIMAG(s) ), KIND=dp )
          s = SQRT(s)
        END IF

        IF ( ABS(s - 1) < EPSILON( r ) ) THEN
          CALL Info( Caller, 'Eigenmode already normalized!', Level=12 )
        ELSE IF ( ABS(s) > 0 ) THEN
          s = 1.0_dp / s
          WRITE( Message,'(A,2ES12.3)') 'Normalizing Eigenvector with: ', REAL(s), AIMAG(s)
          CALL Info( Caller, Message, Level=12 )
          EigVectors(i,1:n) = EigVectors(i,1:n) * s
        ELSE
          CALL Warn( Caller, 'Eigenmode has zero amplitude!' )
        END IF
      ELSE
        IF ( NormalizeToUnity ) THEN
          r = ParallelReduction( MAXVAL( ABS( EigVectors(i,1:n) ) ), 2 )
        ELSE
          r = SQRT( ParallelReduction( MassProduct( EigVectors(i,1:n) ) ) )
        END IF

        IF ( ABS(r - 1) < EPSILON( r ) ) THEN
          CALL Info( Caller, 'Eigenmode already normalized!', Level=12 )
        ELSE IF ( ABS(r) > 0 ) THEN
          r = 1.0_dp / r
          WRITE( Message,'(A,ES12.3)') 'Normalizing Eigenvector with: ', r
          CALL Info( Caller, Message, Level=12 )
          EigVectors(i,:) = EigVectors(i,:) * r
        ELSE
          CALL Warn( Caller, 'Eigenmode has zero amplitude!' )
        END IF
      END IF
    END DO

  CONTAINS

    !> The component with the largest absolute value.
    FUNCTION LargestComponent( x ) RESULT( s )
      COMPLEX(KIND=dp), INTENT(IN) :: x(:)
      COMPLEX(KIND=dp) :: s
      INTEGER :: j

      s = 0.0_dp
      DO j=1,n
        IF ( ABS( x(j) ) > ABS( s ) ) s = x(j)
      END DO
    END FUNCTION LargestComponent

    !> Compute x^H(M x) for a real-valued mass matrix.
    FUNCTION MassProduct( x ) RESULT( r )
      COMPLEX(KIND=dp), INTENT(IN) :: x(:)
      REAL(KIND=dp) :: r
      INTEGER :: j, l

      r = 0.0_dp
      IF ( Matrix % Lumped ) THEN
        DO j=1,n
          r = r + ABS( x(j) )**2 * Matrix % MassValues( Matrix % Diag(j) )
        END DO
      ELSE
        DO j=1,n
          DO l=Matrix % Rows(j), Matrix % Rows(j+1)-1
            IF ( Matrix % Cols(l) > n ) CYCLE
            r = r + CONJG( x(j) ) * Matrix % MassValues(l) * x( Matrix % Cols(l) )
          END DO
        END DO
      END IF
    END FUNCTION MassProduct

    !> Compute x^H(M x) for a complex-valued mass matrix.
    FUNCTION ComplexMassProduct( x ) RESULT( s )
      COMPLEX(KIND=dp), INTENT(IN) :: x(:)
      COMPLEX(KIND=dp) :: s, mass
      INTEGER :: j, k, l

      s = 0.0_dp
      IF ( Matrix % Lumped ) THEN
        DO j=1,n
          s = s + ABS( x(j) )**2 * Matrix % MassValues( Matrix % Diag(2*j-1) )
        END DO
      ELSE
        DO j=1,n
          DO l=Matrix % Rows(2*j-1), Matrix % Rows(2*j)-1, 2
            k = (Matrix % Cols(l)-1)/2 + 1
            IF ( k > n ) CYCLE
            mass = CMPLX( Matrix % MassValues(l), -Matrix % MassValues(l+1), KIND=dp )
            s = s + mass * CONJG( x(j) ) * x(k)
          END DO
        END DO
      END IF
    END FUNCTION ComplexMassProduct
!------------------------------------------------------------------------------
  END SUBROUTINE ScaleEigenVectors
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Expand complex valued eigenvector to a real that is actually the same vector ;-)
!------------------------------------------------------------------------------
  SUBROUTINE ExpandEigenVectors( Matrix, EigVectors, NoEigen, dofs )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), TARGET :: Matrix
    COMPLEX(KIND=dp) :: EigVectors(:,:)
    INTEGER :: NoEigen
    INTEGER :: dofs
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp), ALLOCATABLE :: EigTmp(:)
    COMPLEX(KIND=dp) :: s
    INTEGER :: i, j, k, n, cdofs
!------------------------------------------------------------------------------
    IF ( .NOT. Matrix % Complex ) RETURN

    CALL Info( 'ExpandEigenVectors', 'Expanding eigen vectors', Level=10 )

    n = Matrix % NumberOfRows / dofs
    cdofs = dofs / 2

    ALLOCATE( EigTmp( SIZE(EigVectors,2) ) )

    DO i=1,NoEigen
      EigTmp = EigVectors(i,:)
      DO j=1,n
        DO k=1,cdofs
          s = EigTmp(cdofs*(j-1)+k)
          EigVectors(i,dofs*(j-1)+k) = REAL(s)
          EigVectors(i,dofs*(j-1)+k+cdofs) = AIMAG(s)
        END DO
      END DO
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE ExpandEigenVectors
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Check the consistency of eigenpairs (lambda,x) of the eigenvalue problem
!> A x = lambda M x, with real-valued matrices A and M. The relative residual
!> ||A x - lambda M x||/||x|| depends on the choice units in obtaining A and M,
!> so report also the normwise relative backward error
!> err = ||A x - lambda M x|| / ( ||A|| + |lambda| ||M||) ||x|| ),
!> which is independent of scaling. For nonsymmetric problems the eigenpairs
!> may be complex, so both the real and imaginary parts are considered.
!------------------------------------------------------------------------------
  SUBROUTINE CheckResiduals( Matrix, n, Eigs, EigVectors )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), POINTER :: Matrix
    INTEGER :: n
    COMPLEX(KIND=dp) :: Eigs(:), EigVectors(:,:)
!------------------------------------------------------------------------------
    REAL(KIND=dp), ALLOCATABLE :: xr(:), xi(:), Axr(:), Axi(:), Mxr(:), Mxi(:)
    REAL(KIND=dp) :: NormA, NormM, NormX, NormR, lr, li
    INTEGER :: i, sz
    CHARACTER(*), PARAMETER :: Caller = 'CheckResiduals'
!------------------------------------------------------------------------------
    sz = Matrix % NumberOfRows
    ALLOCATE( xr(sz), xi(sz), Axr(sz), Axi(sz), Mxr(sz), Mxi(sz) )

    ! The Frobenius norm of the real-valued matrices:
    NormA = SQRT( SUM( Matrix % Values**2 ) )
    NormM = SQRT( SUM( Matrix % MassValues**2 ) )
    CALL ShowResidualHeader( Caller, NormA, NormM )

    DO i=1,n
      xr = REAL( EigVectors(i,1:sz) )
      xi = AIMAG( EigVectors(i,1:sz) )
      lr = REAL( Eigs(i) )
      li = AIMAG( Eigs(i) )

      CALL CRS_MatrixVectorMultiply( Matrix, xr, Axr )
      CALL MassMatrixVector( Matrix, xr, Mxr )

      IF ( li /= 0.0_dp .OR. ANY( xi /= 0.0_dp ) ) THEN
        CALL CRS_MatrixVectorMultiply( Matrix, xi, Axi )
        CALL MassMatrixVector( Matrix, xi, Mxi )
      ELSE
        Axi = 0.0_dp
        Mxi = 0.0_dp
      END IF

      ! The real and imaginary parts of the residual A x - lambda M x:
      Axr = Axr - lr * Mxr + li * Mxi
      Axi = Axi - lr * Mxi - li * Mxr

      NormX = SQRT( SUM(xr**2) + SUM(xi**2) )
      NormR = SQRT( SUM(Axr**2) + SUM(Axi**2) )
      CALL ShowResidual( Caller, i, NormR, NormX, NormA + ABS(Eigs(i)) * NormM )
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CheckResiduals
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> The same as CheckResiduals, but for complex-valued matrices A and M.
!------------------------------------------------------------------------------
  SUBROUTINE CheckResidualsComplex( Matrix, n, Eigs, EigVectors )
!------------------------------------------------------------------------------
    TYPE(Matrix_t), POINTER :: Matrix
    INTEGER :: n
    COMPLEX(KIND=dp) :: Eigs(:), EigVectors(:,:)
!------------------------------------------------------------------------------
    COMPLEX(KIND=dp), ALLOCATABLE :: x(:), Ax(:), Mx(:), r(:)
    REAL(KIND=dp) :: NormA, NormM, NormX, NormR
    INTEGER :: i, sz
    CHARACTER(*), PARAMETER :: Caller = 'CheckResidualsComplex'
!------------------------------------------------------------------------------
    sz = Matrix % NumberOfRows/2
    ALLOCATE( x(sz), Ax(sz), Mx(sz), r(sz) )

    ! The Frobenius norm of the complex-valued matrices:
    NormA = SQRT( SUM( Matrix % Values**2 )/2 )
    NormM = SQRT( SUM( Matrix % MassValues**2 )/2 )
    CALL ShowResidualHeader( Caller, NormA, NormM )

    DO i=1,n
      x = EigVectors(i,1:sz)
      CALL CRS_ComplexMatrixVectorMultiply( Matrix, x, Ax )
      CALL ComplexMassMatrixVector( Matrix, x, Mx )
      r = Ax - Eigs(i) * Mx

      NormX = SQRT( REAL( SUM( CONJG(x)*x ) ) )
      NormR = SQRT( REAL( SUM( CONJG(r)*r ) ) )
      CALL ShowResidual( Caller, i, NormR, NormX, NormA + ABS(Eigs(i)) * NormM )
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CheckResidualsComplex
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE ShowResidualHeader( Caller, NormA, NormM )
!------------------------------------------------------------------------------
    CHARACTER(LEN=*), INTENT(IN) :: Caller
    REAL(KIND=dp), INTENT(IN) :: NormA, NormM
!------------------------------------------------------------------------------
    WRITE( Message, '(A,2ES12.3)' ) 'Frobenius norms of A and M: ', NormA, NormM
    CALL Info( Caller, Message, Level=5 )
    WRITE( Message, '(A9,3X,A17,3X,A14)' ) 'Eigenpair', '||Ax-L*Mx||/||x||', 'backward error'
    CALL Info( Caller, Message, Level=3 )
!------------------------------------------------------------------------------
  END SUBROUTINE ShowResidualHeader
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE ShowResidual( Caller, i, NormR, NormX, MatrixScale )
!------------------------------------------------------------------------------
    CHARACTER(LEN=*), INTENT(IN) :: Caller
    INTEGER, INTENT(IN) :: i
    REAL(KIND=dp), INTENT(IN) :: NormR, NormX
    REAL(KIND=dp), INTENT(IN) :: MatrixScale   !< ||A|| + |lambda| ||M||
!------------------------------------------------------------------------------
    WRITE( Message, '(I9,3X,ES17.6,3X,ES14.5)' ) i, NormR / NormX, NormR / (MatrixScale * NormX)
    CALL Info( Caller, Message, Level=3 )
!------------------------------------------------------------------------------
  END SUBROUTINE ShowResidual
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
END MODULE EigenSolve
!------------------------------------------------------------------------------

!> \} ElmerLib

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
SUBROUTINE CheckLinearField(Model, Solver, dt, Transient)
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(dp) :: dt
  LOGICAL :: Transient

  CALL CheckDrivenField(Solver, .TRUE.)
END SUBROUTINE CheckLinearField

SUBROUTINE CheckFieldNorm(Model, Solver, dt, Transient)
  USE DefUtils
  IMPLICIT NONE
  TYPE(Model_t) :: Model
  TYPE(Solver_t) :: Solver
  REAL(dp) :: dt
  LOGICAL :: Transient

  CALL CheckDrivenField(Solver, .FALSE.)
END SUBROUTINE CheckFieldNorm

SUBROUTINE CheckDrivenField(Solver, CheckLinear)
  USE DefUtils
  USE Interpolation, ONLY: PointInElement
  USE ElementDescription, ONLY: ElementInfo
  USE SingularEdgeBasis, ONLY: SB_ActivateSolver
  USE VectorHelmholtzUtils, ONLY: PhiLocalDOFCount
  USE ParallelUtils, ONLY: ParallelReduction
  USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
  IMPLICIT NONE
  TYPE(Solver_t) :: Solver
  LOGICAL, INTENT(IN) :: CheckLinear
  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(Solver_t), POINTER :: Primary
  TYPE(Variable_t), POINTER :: Var
  TYPE(Element_t), POINTER :: Element
  TYPE(Nodes_t) :: Nodes
  ! Each point lies strictly inside one tetrahedron.
  REAL(dp), PARAMETER :: Points(3,4) = RESHAPE([ &
      0.60_dp, 0.70_dp, 0.40_dp, 0.25_dp, 0.75_dp, 0.65_dp, &
      0.80_dp, 0.45_dp, 0.30_dp, 0.35_dp, 0.55_dp, 0.80_dp ], [3,4])
  REAL(dp), PARAMETER :: tolerance = 1.0e-5_dp
  REAL(dp) :: uvw(3), Basis(4), dBasis(4,3), detJ, Field(2,3), Exact(3), Total
  REAL(dp), ALLOCATABLE :: Coeff(:,:), Edges(:,:), Curls(:,:)
  INTEGER :: i, j, np, nd, nE, hits
  LOGICAL :: Found
  CHARACTER(LEN=MAX_NAME_LEN) :: name

  Mesh => Solver % Mesh
  name = GetString(Solver % Values, 'Potential Variable', Found)
  Var => VariableGet(Mesh % Variables, name)
  IF (.NOT. ASSOCIATED(Var)) CALL Fatal('CheckDrivenField', 'Missing electric field')
  Primary => Var % Solver
  CALL SB_ActivateSolver(Primary % SolverId, Mesh)
  nd = Mesh % MaxElementDOFs
  ALLOCATE(Coeff(2,nd), Edges(nd,3), Curls(nd,3))
  Total = 0.0_dp
  DO i = 1, SIZE(Points,2)
    hits = 0
    DO j = 1, Mesh % NumberOfBulkElements
      Element => Mesh % Elements(j)
      CALL GetElementNodes(Nodes, Element)
      IF (.NOT. PointInElement(Element, Nodes, Points(:,i), uvw, EdgeBasis=.TRUE., USolver=Primary)) CYCLE
      hits = hits + 1
      IF (.NOT. ElementInfo(Element, Nodes, uvw(1), uvw(2), uvw(3), detJ, Basis, dBasis, &
          EdgeBasis=Edges, RotBasis=Curls, USolver=Primary)) CALL Fatal('CheckDrivenField', 'Invalid element')
      CALL GetVectorLocalSolution(Coeff, UElement=Element, USolver=Primary)
      ! The scalar multiplier occupies both nodal and trailing entries.
      np = Element % Type % NumberOfNodes * Primary % Def_Dofs(GetElementFamily(Element),Element % BodyId,1)
      nE = GetElementNOFDOFs(Element, Primary) - np - PhiLocalDOFCount(Element, Mesh, Primary)
      IF (nE <= 0 .OR. np+nE > nd) CALL Fatal('CheckDrivenField', 'Invalid edge block')
      Field = MATMUL(Coeff(:,np+1:np+nE), Edges(:nE,:))
      IF (.NOT. ALL(ieee_is_finite(Field))) CALL Fatal('CheckDrivenField', 'Nonfinite field')
      IF (CheckLinear) THEN
        ASSOCIATE(x => Points(1,i), y => Points(2,i), z => Points(3,i))
          Exact = [0.3_dp + 0.3_dp*y + 0.4_dp*z, -0.2_dp - 0.3_dp*x - 0.2_dp*z, 0.5_dp - 0.4_dp*x + 0.2_dp*y]
        END ASSOCIATE
        IF (MAXVAL(ABS(Field(1,:)-Exact)) > tolerance .OR. MAXVAL(ABS(Field(2,:))) > tolerance) THEN
          WRITE(*,*) 'Point', i, 'expected', Exact, 'real', Field(1,:), 'imaginary', Field(2,:)
          CALL Fatal('CheckDrivenField', 'Wrong electric field')
        END IF
      END IF
      Total = Total + SUM(Field**2)
    END DO
    IF (ParEnv % PEs > 1) hits = ParallelReduction(hits)
    IF (hits /= 1) CALL Fatal('CheckDrivenField', 'Expected one element per point')
  END DO
  IF (ParEnv % PEs > 1) Total = ParallelReduction(Total)
  Solver % Variable % Values(1) = Total
END SUBROUTINE CheckDrivenField

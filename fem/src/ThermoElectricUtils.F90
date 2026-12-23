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
! *  Shared material and boundary utilities for coupled thermoelectric
! *  solvers.
! *
! *****************************************************************************/

!> Shared material and boundary utilities for coupled thermoelectric solvers.
!------------------------------------------------------------------------------
!> \ingroup ElmerLib
!> \{

MODULE ThermoElectricUtils
  USE DefUtils
  IMPLICIT NONE

  !> Per-thread work area for boundary assembly in coupled (T, V) solvers.
  TYPE, PUBLIC :: ThermoElectricBoundaryWork_t
    REAL(KIND=dp), ALLOCATABLE :: Basis(:,:), dBasisdx(:,:,:), DetJVec(:), B(:)
    REAL(KIND=dp), ALLOCATABLE :: STIFF(:,:), FORCE(:), Zero(:), MASS(:,:)
    REAL(KIND=dp), ALLOCATABLE :: EFV_n(:,:), ETC_n(:,:,:)
    TYPE(ValueHandle_t) :: HF_h, HT_h, ET_h, EF_h, EP_h
  END TYPE ThermoElectricBoundaryWork_t

CONTAINS

!------------------------------------------------------------------------------
!> Return true when any boundary condition contains a supported thermal or
!> electric flux or Robin term.
!------------------------------------------------------------------------------
  FUNCTION HasThermoElectricBoundaryLoad( Model ) RESULT(HasLoad)
!------------------------------------------------------------------------------
    TYPE(Model_t), INTENT(IN) :: Model
    LOGICAL :: HasLoad
!------------------------------------------------------------------------------
    HasLoad = ListCheckPresentAnyBC(Model, 'Heat Flux') .OR. &
        ListCheckPresentAnyBC(Model, 'Heat Transfer Coefficient') .OR. &
        ListCheckPresentAnyBC(Model, 'Electric Flux') .OR. &
        ListCheckPresentAnyBC(Model, 'Electric Flux Vector') .OR. &
        ListCheckPresentAnyBC(Model, 'Electric Flux Vector 1') .OR. &
        ListCheckPresentAnyBC(Model, 'Electric Flux Vector 2') .OR. &
        ListCheckPresentAnyBC(Model, 'Electric Flux Vector 3') .OR. &
        ListCheckPresentAnyBC(Model, 'External Potential') .OR. &
        ListCheckPresentAnyBC(Model, 'Electric Transfer Coefficient')
!------------------------------------------------------------------------------
  END FUNCTION HasThermoElectricBoundaryLoad

!------------------------------------------------------------------------------
!> Read a scalar or tensor property from a material or boundary condition list.
!------------------------------------------------------------------------------
  SUBROUTINE GetThermoElectricTensor( List, Tensor, IsScalar, Name, n, NodeIndexes, Found )
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER, INTENT(IN) :: List
    REAL(KIND=dp), INTENT(OUT) :: Tensor(:,:,:)
    LOGICAL, INTENT(OUT) :: IsScalar
    CHARACTER(LEN=*), INTENT(IN) :: Name
    INTEGER, INTENT(IN) :: n
    INTEGER, INTENT(IN) :: NodeIndexes(:)
    LOGICAL, INTENT(OUT), OPTIONAL :: Found
!------------------------------------------------------------------------------
    REAL(KIND=dp), POINTER :: Hwrk(:,:,:)
    LOGICAL :: Stat
    INTEGER :: i, j
!------------------------------------------------------------------------------
    NULLIFY(Hwrk)
    Tensor = 0.0_dp
    IsScalar = .TRUE.
    IF (PRESENT(Found)) Found = .FALSE.
    IF (.NOT. ASSOCIATED(List)) RETURN

    CALL ListGetRealArray( List, Name, Hwrk, n, NodeIndexes, Stat )
    IF (PRESENT(Found)) Found = Stat
    IF (.NOT. Stat) THEN
      IF (ASSOCIATED(Hwrk)) DEALLOCATE(Hwrk)
      RETURN
    END IF

    IsScalar = SIZE(Hwrk,1) == 1 .AND. SIZE(Hwrk,2) == 1
    IF (IsScalar) THEN
      DO i = 1, SIZE(Tensor,1)
        Tensor(i,i,1:n) = Hwrk(1,1,1:n)
      END DO
    ELSE IF (SIZE(Hwrk,1) == 1) THEN
      DO i = 1, MIN(SIZE(Tensor,1),SIZE(Hwrk,2))
        Tensor(i,i,1:n) = Hwrk(1,i,1:n)
      END DO
    ELSE IF (SIZE(Hwrk,2) == 1) THEN
      DO i = 1, MIN(SIZE(Tensor,1),SIZE(Hwrk,1))
        Tensor(i,i,1:n) = Hwrk(i,1,1:n)
      END DO
    ELSE
      DO i = 1, MIN(SIZE(Tensor,1),SIZE(Hwrk,1))
        DO j = 1, MIN(SIZE(Tensor,2),SIZE(Hwrk,2))
          Tensor(i,j,1:n) = Hwrk(i,j,1:n)
        END DO
      END DO
    END IF
    DEALLOCATE(Hwrk)
!------------------------------------------------------------------------------
  END SUBROUTINE GetThermoElectricTensor

!------------------------------------------------------------------------------
!> Initialize the scalar boundary condition handles for one thread.
!------------------------------------------------------------------------------
  SUBROUTINE InitThermoElectricBoundaryHandles( Work )
!------------------------------------------------------------------------------
    TYPE(ThermoElectricBoundaryWork_t), INTENT(INOUT) :: Work
!------------------------------------------------------------------------------
    CALL ListInitElementKeyword( Work % HF_h, 'Boundary Condition', 'Heat Flux' )
    CALL ListInitElementKeyword( Work % HT_h, 'Boundary Condition', 'Heat Transfer Coefficient' )
    CALL ListInitElementKeyword( Work % ET_h, 'Boundary Condition', 'External Temperature' )
    CALL ListInitElementKeyword( Work % EF_h, 'Boundary Condition', 'Electric Flux' )
    CALL ListInitElementKeyword( Work % EP_h, 'Boundary Condition', 'External Potential' )
!------------------------------------------------------------------------------
  END SUBROUTINE InitThermoElectricBoundaryHandles

!------------------------------------------------------------------------------
!> Release allocations owned by a value handle before reusing it.
!------------------------------------------------------------------------------
  RECURSIVE SUBROUTINE ResetThermoElectricHandle( Handle )
!------------------------------------------------------------------------------
    TYPE(ValueHandle_t), INTENT(INOUT) :: Handle
!------------------------------------------------------------------------------
    IF (ASSOCIATED(Handle % Ptr)) DEALLOCATE(Handle % Ptr)
    IF (ALLOCATED(Handle % CValue)) DEALLOCATE(Handle % CValue)
    IF (ASSOCIATED(Handle % ValuesVec)) DEALLOCATE(Handle % ValuesVec)
    IF (ASSOCIATED(Handle % Values)) DEALLOCATE(Handle % Values)
    IF (ASSOCIATED(Handle % ParValues)) DEALLOCATE(Handle % ParValues)
    IF (ASSOCIATED(Handle % ParUsed)) THEN
      DEALLOCATE(Handle % ParUsed)
      NULLIFY(Handle % ParUsed)
    END IF
    IF (ASSOCIATED(Handle % RTensor)) DEALLOCATE(Handle % RTensor)
    IF (ASSOCIATED(Handle % RTensorValues)) DEALLOCATE(Handle % RTensorValues)
    IF (ASSOCIATED(Handle % HandleIm)) THEN
      CALL ResetThermoElectricHandle( Handle % HandleIm )
      DEALLOCATE(Handle % HandleIm)
    END IF
    IF (ASSOCIATED(Handle % Handle2)) THEN
      CALL ResetThermoElectricHandle( Handle % Handle2 )
      DEALLOCATE(Handle % Handle2)
    END IF
    IF (ASSOCIATED(Handle % Handle3)) THEN
      CALL ResetThermoElectricHandle( Handle % Handle3 )
      DEALLOCATE(Handle % Handle3)
    END IF
    CALL ListInitHandle( Handle )
!------------------------------------------------------------------------------
  END SUBROUTINE ResetThermoElectricHandle

!------------------------------------------------------------------------------
!> Release the boundary handles in one per-thread work area.
!------------------------------------------------------------------------------
  SUBROUTINE ResetThermoElectricBoundaryHandles( Work )
!------------------------------------------------------------------------------
    TYPE(ThermoElectricBoundaryWork_t), INTENT(INOUT) :: Work
!------------------------------------------------------------------------------
    CALL ResetThermoElectricHandle( Work % HF_h )
    CALL ResetThermoElectricHandle( Work % HT_h )
    CALL ResetThermoElectricHandle( Work % ET_h )
    CALL ResetThermoElectricHandle( Work % EF_h )
    CALL ResetThermoElectricHandle( Work % EP_h )
!------------------------------------------------------------------------------
  END SUBROUTINE ResetThermoElectricBoundaryHandles

!------------------------------------------------------------------------------
!> Assemble the coupled thermal and electric Robin and flux boundary terms.
!------------------------------------------------------------------------------
  SUBROUTINE AssembleThermoElectricBoundary( Element, n, nd, Work, VecAsm, Metric, TimeDerivative )
!------------------------------------------------------------------------------
    TYPE(Element_t), POINTER, INTENT(IN) :: Element
    INTEGER, INTENT(IN) :: n, nd
    TYPE(ThermoElectricBoundaryWork_t), TARGET, INTENT(INOUT) :: Work
    LOGICAL, INTENT(IN), OPTIONAL :: VecAsm
    LOGICAL, INTENT(IN), OPTIONAL :: Metric
    LOGICAL, INTENT(IN), OPTIONAL :: TimeDerivative
!------------------------------------------------------------------------------
    TYPE(Nodes_t) :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(ValueList_t), POINTER :: BC
    REAL(KIND=dp), POINTER :: HFPtr(:), HTPtr(:), ETPtr(:), EFPtr(:), EPPtr(:)
    REAL(KIND=dp) :: HTe, EFV(3), Normal(3), ETC(3,3), &
        weight, x, y, zcoord, hf, ht, et, ef, ep, bp
    LOGICAL :: Stat, FoundHf, FoundHt, FoundEt, FoundEf, FoundEp, IsScalarEbc, &
        EFVFound, AnisoElecBC, UseMetric, UseVecAsm
    INTEGER :: i, j, p, q, t, ngp, allocstat
!------------------------------------------------------------------------------
    IF (nd /= n) CALL Fatal('AssembleThermoElectricBoundary', &
        'Only nodal Lagrange boundary elements are supported')
    BC => GetBC( Element )
    IF (.NOT. ASSOCIATED(BC)) RETURN

    CALL GetElementNodesVec( Nodes, UElement=Element )
    IP = GaussPoints( Element )
    ngp = IP % n

    IF (.NOT. ALLOCATED(Work % STIFF)) THEN
      ALLOCATE(Work % Basis(ngp,nd), Work % dBasisdx(ngp,nd,3), Work % DetJVec(ngp), &
          Work % B(nd), Work % STIFF(2*nd,2*nd), Work % MASS(2*nd,2*nd), &
          Work % FORCE(2*nd), Work % Zero(ngp), Work % EFV_n(3,n), &
          Work % ETC_n(3,3,n), STAT=allocstat)
    ELSE IF (SIZE(Work % Basis,1) /= ngp .OR. SIZE(Work % Basis,2) /= nd .OR. &
             SIZE(Work % dBasisdx,1) /= ngp .OR. SIZE(Work % dBasisdx,2) /= nd .OR. &
             SIZE(Work % DetJVec) /= ngp .OR. SIZE(Work % STIFF,1) /= 2*nd .OR. &
             SIZE(Work % MASS,1) /= 2*nd .OR. SIZE(Work % FORCE) /= 2*nd .OR. &
             SIZE(Work % B) /= nd .OR. SIZE(Work % Zero) /= ngp .OR. &
             SIZE(Work % EFV_n,2) /= n .OR. SIZE(Work % ETC_n,3) /= n) THEN
      DEALLOCATE(Work % Basis, Work % dBasisdx, Work % DetJVec, Work % B, &
          Work % STIFF, Work % MASS, Work % FORCE, Work % Zero, Work % EFV_n, Work % ETC_n)
      ALLOCATE(Work % Basis(ngp,nd), Work % dBasisdx(ngp,nd,3), Work % DetJVec(ngp), &
          Work % B(nd), Work % STIFF(2*nd,2*nd), Work % MASS(2*nd,2*nd), &
          Work % FORCE(2*nd), Work % Zero(ngp), Work % EFV_n(3,n), &
          Work % ETC_n(3,3,n), STAT=allocstat)
    ELSE
      allocstat = 0
    END IF
    IF (allocstat /= 0) CALL Fatal('AssembleThermoElectricBoundary', 'Local storage allocation failed')
    Work % Zero = 0.0_dp
    Work % MASS = 0.0_dp

    Stat = ElementInfoVec( Element, Nodes, ngp, IP % U, IP % V, IP % W, &
        Work % DetJVec, nd, Work % Basis, Work % dBasisdx )
    IF (.NOT. Stat) THEN
      CALL Warn('AssembleThermoElectricBoundary', &
          'Boundary element integration failed for element '//I2S(Element % ElementIndex))
      RETURN
    END IF

    HFPtr => ListGetElementRealVec( Work % HF_h, ngp, Work % Basis, Element, FoundHf )
    IF (.NOT. FoundHf) HFPtr => Work % Zero
    HTPtr => ListGetElementRealVec( Work % HT_h, ngp, Work % Basis, Element, FoundHt )
    IF (.NOT. FoundHt) HTPtr => Work % Zero
    ETPtr => ListGetElementRealVec( Work % ET_h, ngp, Work % Basis, Element, FoundEt )
    IF (.NOT. FoundEt) ETPtr => Work % Zero
    EFPtr => ListGetElementRealVec( Work % EF_h, ngp, Work % Basis, Element, FoundEf )
    IF (.NOT. FoundEf) EFPtr => Work % Zero
    EPPtr => ListGetElementRealVec( Work % EP_h, ngp, Work % Basis, Element, FoundEp )
    IF (.NOT. FoundEp) EPPtr => Work % Zero

    CALL GetRealVector( BC, Work % EFV_n, 'Electric Flux Vector', EFVFound, Element )
    AnisoElecBC = ListCheckPresent(BC, 'Electric Transfer Coefficient')
    IF (AnisoElecBC) THEN
      CALL GetThermoElectricTensor( BC, Work % ETC_n, IsScalarEbc, &
          'Electric Transfer Coefficient', n, Element % NodeIndexes )
    ELSE
      Work % ETC_n = 0.0_dp
    END IF

    UseMetric = .FALSE.
    IF (PRESENT(Metric)) UseMetric = Metric
    UseVecAsm = .FALSE.
    IF (PRESENT(VecAsm)) UseVecAsm = VecAsm

    Work % STIFF = 0.0_dp
    Work % FORCE = 0.0_dp

    DO t = 1, ngp
      !$OMP SIMD
      DO q = 1, nd
        Work % B(q) = Work % Basis(t,q)
      END DO
      weight = IP % s(t) * Work % DetJVec(t)
      IF (UseMetric) THEN
        x = SUM(Work % B(1:n) * Nodes % x(1:n))
        y = SUM(Work % B(1:n) * Nodes % y(1:n))
        zcoord = SUM(Work % B(1:n) * Nodes % z(1:n))
        weight = weight * CoordinateSqrtMetric(x, y, zcoord)
      END IF

      hf = HFPtr(t)
      ht = HTPtr(t)
      et = ETPtr(t)
      ef = EFPtr(t)
      ep = EPPtr(t)

      HTe = 0.0_dp
      IF (EFVFound .OR. AnisoElecBC) THEN
        Normal = NormalVector( Element, Nodes, IP % U(t), IP % V(t), .TRUE. )
      END IF

      IF (EFVFound) THEN
        DO i = 1, 3
          EFV(i) = SUM(Work % EFV_n(i,1:n) * Work % B(1:n))
        END DO
        ef = ef + SUM(EFV * Normal)
      END IF

      IF (AnisoElecBC) THEN
        DO i = 1, 3
          DO j = 1, 3
            ETC(i,j) = SUM(Work % ETC_n(i,j,1:n) * Work % B(1:n))
          END DO
        END DO
        HTe = SUM(Normal * MATMUL(ETC, Normal))
      END IF

      DO p = 1, nd
        i = 2*(p-1)
        bp = Work % B(p)
        !$OMP SIMD PRIVATE(j)
        DO q = 1, nd
          j = 2*(q-1)
          Work % STIFF(i+1,j+1) = Work % STIFF(i+1,j+1) + weight * ht * Work % B(q) * bp
          Work % STIFF(i+2,j+2) = Work % STIFF(i+2,j+2) + weight * HTe * Work % B(q) * bp
        END DO
        Work % FORCE(i+1) = Work % FORCE(i+1) + weight * (hf + ht * et) * bp
        Work % FORCE(i+2) = Work % FORCE(i+2) + weight * (ef + HTe * ep) * bp
      END DO
    END DO

    IF (PRESENT(TimeDerivative)) THEN
      IF (TimeDerivative) CALL Default1stOrderTime( Work % MASS, Work % STIFF, &
          Work % FORCE, UElement=Element )
    END IF
    CALL DefaultUpdateEquations( Work % STIFF, Work % FORCE, UElement=Element, &
        VecAssembly=UseVecAsm )
!------------------------------------------------------------------------------
  END SUBROUTINE AssembleThermoElectricBoundary

END MODULE ThermoElectricUtils

!> \}

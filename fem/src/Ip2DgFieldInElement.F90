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
! *  Authors: Juha Ruokolainen, Peter Råback, Joe Todd, Mika Malinen
! *  Email:   Juha.Ruokolainen@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *
! ******************************************************************************/

  !------------------------------------------------------------------------------
  !> When we have a field defined on IP points we may temporarily swap it to be a field
  !> defined on DG points. This is done by solving small linear system for each element.
  !------------------------------------------------------------------------------------
!
!> Sample an integration point field and return it as elementwise DG dofs.
!>
!> This has to remain an external procedure: it needs Integration and
!> ElementDescription, while one of its callers is Lists.F90, which is below
!> both in the module hierarchy. Its interface is therefore declared by hand,
!> but only once -- in module IpFieldInterface, which every caller USEs.
!> Change the dummy arguments here and you must change that module too.
!------------------------------------------------------------------------------
  SUBROUTINE Ip2DgFieldInElement( Mesh, Element, nip, fip, ndg, fdg )
    !------------------------------------------------------------------------------
    USE Types
    USE Integration
    USE ElementDescription
    IMPLICIT NONE

    TYPE(Mesh_t) :: Mesh
    TYPE(Element_t), TARGET :: Element
    INTEGER :: nip, ndg
    REAL(KIND=dp) :: fip(:), fdg(:)
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: Weight, DetJ
    INTEGER :: i,t,p,q,n,tid,nthr
    TYPE(GaussIntegrationPoints_t) :: IP
    LOGICAL :: Stat
    CHARACTER(*), PARAMETER :: Caller = 'Ip2DgFieldInElement'

    ! Per-thread scratch state — NOT THREADPRIVATE (Windows/GCC emutls bug,
    ! see no-threadprivate branch). Used to be a single SAVE'd workspace
    ! (Nodes/Basis/MASS/LOAD/PrevElement) shared by all callers; harmless
    ! while this routine was only ever reached serially, but as soon as a
    ! caller (e.g. a "-ip" exported variable used in a boundary condition)
    ! runs from a parallel element loop, threads race on the same Basis/MASS
    ! allocation and on each other's element data.
    TYPE :: Ip2DgState_t
      TYPE(Nodes_t) :: Nodes
      REAL(KIND=dp), ALLOCATABLE :: Basis(:), MASS(:,:), LOAD(:)
      LOGICAL :: CSymmetry = .FALSE.
      LOGICAL :: AllocationsDone = .FALSE.
      TYPE(Element_t), POINTER :: PrevElement => NULL()
    END TYPE Ip2DgState_t
    TYPE(Ip2DgState_t), ALLOCATABLE, TARGET, SAVE :: States(:)
    !------------------------------------------------------------------------------

    tid = 1
    !$ tid = omp_get_thread_num() + 1

    ! Unlike bulk assembly, boundary assembly has no serial "warm-up" element
    ! that resolves shared setup before the parallel loop starts, so every
    ! thread can reach this function's very first call at once. The unguarded
    ! "IF (.NOT. ALLOCATED(States))" fast-path read this used to have (before
    ! ever entering the critical section) is a classic double-checked-locking
    ! race: one thread can observe States as allocated, from another thread's
    ! write, before that allocation's contents are actually visible to it —
    ! especially under -O3 reordering. Always taking the critical section here
    ! is the safe fix; the cost is negligible next to the ElementInfo/LuSolve
    ! work this routine already does per call.
    !$OMP CRITICAL (Ip2DgFieldInElementInit)
    IF( .NOT. ALLOCATED( States ) ) THEN
      nthr = 1
      !$ nthr = omp_get_max_threads()
      ALLOCATE( States(nthr) )
    END IF
    !$OMP END CRITICAL (Ip2DgFieldInElementInit)

    ! Basis/MASS/LOAD are whole-allocatable components that get allocated
    ! below (first touch per thread) — an ASSOCIATE name never inherits the
    ! ALLOCATABLE attribute from its selector, and gfortran does not
    ! reliably track the allocation status through such a name when the
    ! allocation happens later via a different alias to the same variable,
    ! so they're referenced as States(tid) % ... directly throughout instead
    ! of through ASSOCIATE. Nodes/CSymmetry/AllocationsDone are fine to
    ! ASSOCIATE: Nodes is a plain (non-allocatable) derived-type variable,
    ! and CSymmetry/AllocationsDone are plain scalars.
    ASSOCIATE( Nodes => States(tid) % Nodes, &
        CSymmetry => States(tid) % CSymmetry, &
        AllocationsDone => States(tid) % AllocationsDone )

    IF( .NOT. AllocationsDone ) THEN
      n = Mesh % MaxElementNodes
      ALLOCATE( States(tid) % Basis(n), States(tid) % LOAD(n), States(tid) % MASS(n,n) )
      CSymmetry = CurrentCoordinateSystem() == AxisSymmetric .OR. &
          CurrentCoordinateSystem() == CylindricSymmetric
      ALLOCATE( Nodes % x(n), Nodes % y(n), Nodes % z(n) )
      AllocationsDone = .TRUE.
    END IF

    IF(nip == 0) THEN
      CALL Warn(Caller,'No IP variables given')
      fdg(1:ndg) = 0.0_dp
      RETURN
    END IF

    n = Element % TYPE % NumberOfNodes
    IF( n /= ndg ) CALL Fatal(Caller,'Mismatch in sizes!')

    ! We could probably do more to utilize the previous visit to save resources...
    IF(.NOT. ASSOCIATED( States(tid) % PrevElement, Element ) ) THEN
      Nodes % x(1:n) = Mesh % Nodes % x(Element % NodeIndexes)
      Nodes % y(1:n) = Mesh % Nodes % y(Element % NodeIndexes)
      Nodes % z(1:n) = Mesh % Nodes % z(Element % NodeIndexes)
      States(tid) % PrevElement => Element
    END IF

    States(tid) % MASS = 0._dp
    States(tid) % LOAD = 0._dp

    ! Numerical integration:
    !-----------------------
    IP = GaussPoints( Element, nip )

    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), IP % W(t), detJ, States(tid) % Basis )
      Weight = IP % s(t) * DetJ

      IF( CSymmetry ) THEN
        Weight = Weight * SUM( States(tid) % Basis(1:n) * Nodes % x(1:n) )
      END IF

      DO p=1,n
        States(tid) % LOAD(p) = States(tid) % LOAD(p) + Weight * States(tid) % Basis(p) * fip(t)
        DO q=1,n
          States(tid) % MASS(p,q) = States(tid) % MASS(p,q) + &
              Weight * States(tid) % Basis(q) * States(tid) % Basis(p)
        END DO
      END DO
    END DO

    CALL LuSolve(n, States(tid) % MASS, States(tid) % LOAD)

    fdg(1:n) = States(tid) % LOAD(1:n)

    END ASSOCIATE
!------------------------------------------------------------------------------
  END SUBROUTINE Ip2DgFieldInElement
!------------------------------------------------------------------------------

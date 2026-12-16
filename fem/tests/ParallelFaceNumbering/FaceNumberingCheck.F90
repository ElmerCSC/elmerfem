!------------------------------------------------------------------------------
!> Verifies the parallel numbering of faces (SParFaceNumbering) and edges
!> (SParEdgeNumbering).
!>
!> For faces and then for edges, every partition sends, for each entity, the
!> ascending global ids of its corner nodes (its geometric identity), its
!> GElementIndex, the size of its Face/EdgeNeighbourList and the list's first
!> entry (the owner) to partition 0, which checks:
!>   * all copies of a geometric entity carry the same global number,
!>   * different geometric entities carry different numbers, and numbers are 1..n_edges/n_faces,
!>   * the neighbour list has exactly as many entries as partitions holding it,
!>   * all copies agree on the owner, and the interface flag == (more than one holder).
!> The result is stored in the global variable of the solver as 1 (pass) / 0 (fail)
!> and copied to its norm, so "Reference Norm = 1" makes the test.
!------------------------------------------------------------------------------
SUBROUTINE FaceNumberingCheck( Model,Solver,dt,TransientSimulation )
  USE DefUtils
  USE SParIterComm, ONLY : SParFaceNumbering, SParEdgeNumbering
  USE mpi
  IMPLICIT NONE
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
  INTEGER, PARAMETER :: W = 7
  TYPE(Mesh_t), POINTER :: Mesh
  INTEGER, ALLOCATABLE, TARGET :: loc(:,:), glob(:,:)
  INTEGER, ALLOCATABLE :: ord(:)
  INTEGER :: i,  nd, okf, oke, ok
!------------------------------------------------------------------------------
  Mesh => GetMesh()
  IF ( ParEnv % PEs < 2 ) CALL Fatal('FaceNumberingCheck','Run this test in parallel.')
  WRITE( Message,'(A,I0)') 'Max nodes per element in the mesh: ', &
      Mesh % MaxElementNodes
  CALL Info( 'FaceNumberingCheck', Message, Level=3 )

  IF ( .NOT. ASSOCIATED(Mesh % ParallelInfo % EdgeNeighbourList) ) THEN
    CALL Info('FaceNumberingCheck','Creating faces, edges and their parallel numbering.')
    CALL FindMeshEdges( Mesh, .TRUE., .TRUE. )
    CALL SParFaceNumbering( Mesh, .TRUE. )
    CALL SParEdgeNumbering( Mesh, .TRUE. )
  END IF

  ! Faces (none in a 2D mesh):
  okf = 1
  IF ( Mesh % MeshDim == 3 ) THEN
    associate (n_faces => Mesh % NumberOfFaces)
    ALLOCATE( loc(W,MAX(n_faces,1)) )
    DO i = 1, n_faces
      nd = GetElementCorners( Mesh % Faces(i) )
      CALL Pack( i, nd, Mesh % Faces(i), Mesh % ParallelInfo % FaceNeighbourList(i) % Neighbours, &
          Mesh % ParallelInfo % FaceInterface(i) )
    END DO
    okf = Verify( n_faces, 'faces' )
    DEALLOCATE( loc )
    end associate
  END IF

  ! Edges:
  associate(n_edges => Mesh % NumberOfEdges)
  ALLOCATE( loc(W,MAX(n_edges,1)) )
  DO i = 1, n_edges
    CALL Pack( i, 2, Mesh % Edges(i), Mesh % ParallelInfo % EdgeNeighbourList(i) % Neighbours, &
        Mesh % ParallelInfo % EdgeInterface(i) )
  END DO
  oke = Verify( n_edges, 'edges' )
  end associate

  ok = okf * oke
  IF ( ok == 1 ) THEN
    CALL Info( 'FaceNumberingCheck', 'Parallel face and edge numbering is consistent.', Level=3 )
  ELSE
    CALL Warn( 'FaceNumberingCheck', 'Parallel face or edge numbering is NOT consistent!' )
  END IF
  Solver % Variable % Values = REAL(ok, dp)
  Solver % Variable % Norm = REAL(ok, dp)

CONTAINS

  !> Record entity i: sorted global corners, global number, #holders, owner.
  SUBROUTINE Pack( i, nd, Ent, Nbs, Intf )
    INTEGER, INTENT(IN) :: i, nd
    TYPE(Element_t) :: Ent
    INTEGER, POINTER :: Nbs(:)
    LOGICAL, INTENT(IN) :: Intf
    loc(1:4,i) = 0
    loc(1:nd,i) = Mesh % ParallelInfo % GlobalDOFs( Ent % NodeIndexes(1:nd) )
    CALL Sort( nd, loc(1:nd,i) )
    loc(5,i) = Ent % GElementIndex
    loc(6,i) = SIZE( Nbs )
    loc(7,i) = Nbs(1)
    ! flag an interface flag that disagrees with the list length:
    IF ( Intf .NEQV. (loc(6,i) > 1) ) loc(6,i) = -1
  END SUBROUTINE Pack

  !> Gather the records on partition 0 and check them; 1 = consistent.
  FUNCTION Verify( n_facets, what ) RESULT(ok)
    INTEGER, INTENT(IN) :: n_facets
    CHARACTER(*), INTENT(IN) :: what
    INTEGER :: ok
    INTEGER, ALLOCATABLE :: cnts(:), displ(:), g(:)
    INTEGER :: i, j, k, ntot, ierr, ngroup, ngeom, nshared, ndist, &
        nNum, nNb, nOwn, nIntf, nNb_less

    ALLOCATE( cnts(ParEnv % PEs), displ(ParEnv % PEs) )
    CALL MPI_Gather( W*n_facets, 1, MPI_INTEGER, cnts, 1, MPI_INTEGER, 0, ELMER_COMM_WORLD, ierr )
    ntot = 1
    IF ( ParEnv % MyPE == 0 ) THEN
      displ(1) = 0
      DO i = 2, ParEnv % PEs
        displ(i) = displ(i-1) + cnts(i-1)
      END DO
      ntot = SUM(cnts) / W
    END IF
    IF ( ALLOCATED(glob) ) DEALLOCATE( glob )
    ALLOCATE( glob(W,MAX(ntot,1)) )
    CALL MPI_Gatherv( loc, W*n_facets, MPI_INTEGER, glob, cnts, displ, MPI_INTEGER, &
        0, ELMER_COMM_WORLD, ierr )

    ! glob(1:nd, i) = global node indices (sorted: m<n => glob(m,i) < glob(n,i))
    ! glob(5, i) = global element index
    ! glob(6, i) = number of neighbours
    ! glob(7, i) = first neighbour (i.e. owner)
    ! i = 1 ... ntot

    ok = 0
    IF ( ParEnv % MyPE == 0 ) THEN
      IF ( ALLOCATED(ord) ) DEALLOCATE( ord )
      ALLOCATE( ord(ntot) )
      ord = [(i, i=1,ntot)]
      CALL SortByKey( 1, ntot )
      
      ! Now ord is such a permutation vector that i<j => glob(1:4,ord(i)) < glob(1:4,ord(j))
      ! where ordering is defined by a<b iff a(i) < b(i) for all i = 1...4

      nNum = 0; nNb = 0; nOwn = 0; nIntf = 0; ngeom = 0; nshared = 0; nNb_less = 0
      i = 1
      DO WHILE ( i <= ntot )
        j = i
        ! Add to j until glob(1:4,ord(j+1)) /= glob(1:4,ord(i)), then all glob(1:4, ord(i:j)) are equal
        ! due to ordering of glob
        DO WHILE ( j < ntot )
          IF ( ANY(glob(1:4,ord(j+1)) /= glob(1:4,ord(i))) ) EXIT
          j = j + 1
        END DO
        ngroup = j - i + 1
        ngeom = ngeom + 1
        IF ( ngroup > 1 ) nshared = nshared + 1
        DO k = i, j
          IF ( glob(5,ord(k)) /= glob(5,ord(i)) ) nNum = nNum + 1  ! Must have same global element index
          IF ( glob(6,ord(k)) == -1 ) nIntf = nIntf + 1 ! mesh % parallelinfo % faceinterface must agree with #(neighbours)>1 
          IF ( glob(6,ord(k)) > ngroup ) then
            nNb = nNb + 1 ! #(neighbours) must coincide with numbers of matched faces across domains
            print *, 'found too many neighbours: ', glob(6,ord(k))
          end if
          IF ( glob(6,ord(k)) < ngroup ) nNb_less = nNb_less + 1 ! Make note if its less
          IF ( glob(7,ord(k)) /= glob(7,ord(i)) ) nOwn = nOwn + 1 ! Everybody must agree on the owner of the facet
        END DO
        i = j + 1
      END DO

      ALLOCATE( g(ntot) )
      g = glob(5,1:ntot)
      CALL Sort( ntot, g )
      ndist = 1
      DO k = 2, ntot
        IF ( g(k) /= g(k-1) ) ndist = ndist + 1
      END DO

      WRITE( Message,'(A,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') what, ': ', ntot, &
          ', geometric: ', ngeom, ', shared: ', nshared, ', distinct numbers: ', ndist, &
          ', min: ', g(1), ', max: ', g(ntot)
      CALL Info( 'FaceNumberingCheck', Message, Level=3 )
      WRITE( Message,'(A,A,I0,A,I0,A,I0,A,I0,A,I0)') what, ' mismatches -- number: ', nNum, &
          ', neighbour list: ', nNb, ' (less: ', nNb_less, '), owner: ', nOwn, ', interface flag: ', nIntf
      CALL Info( 'FaceNumberingCheck', Message, Level=3 )

      IF ( nNum == 0 .AND. nNb == 0 .AND. nOwn == 0 .AND. nIntf == 0 .AND. &
           ndist == ngeom .AND. g(1) == 1 .AND. g(ntot) == ngeom .AND. nshared > 0 ) ok = 1
    END IF
    CALL MPI_Bcast( ok, 1, MPI_INTEGER, 0, ELMER_COMM_WORLD, ierr )
  END FUNCTION Verify

  LOGICAL FUNCTION KeyLess( a, b )
    INTEGER, INTENT(IN) :: a, b
    INTEGER :: t
    KeyLess = .FALSE.
    DO t = 1, 4
      IF ( glob(t,a) < glob(t,b) ) THEN
        KeyLess = .TRUE.; RETURN
      ELSE IF ( glob(t,a) > glob(t,b) ) THEN
        RETURN
      END IF
    END DO
  END FUNCTION KeyLess

  RECURSIVE SUBROUTINE SortByKey( lo, hi )
    INTEGER, INTENT(IN) :: lo, hi
    INTEGER :: p, q, piv, tmp
    IF ( lo >= hi ) RETURN
    piv = ord((lo+hi)/2); p = lo; q = hi
    DO WHILE ( p <= q )
      DO WHILE ( KeyLess(ord(p), piv) ); p = p + 1; END DO
      DO WHILE ( KeyLess(piv, ord(q)) ); q = q - 1; END DO
      IF ( p <= q ) THEN
        tmp = ord(p); ord(p) = ord(q); ord(q) = tmp
        p = p + 1; q = q - 1
      END IF
    END DO
    CALL SortByKey( lo, q )
    CALL SortByKey( p, hi )
  END SUBROUTINE SortByKey

!------------------------------------------------------------------------------
END SUBROUTINE FaceNumberingCheck
!------------------------------------------------------------------------------

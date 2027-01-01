!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
! *
! *  This program is free software; you can redistribute it and/or
! *  modify it under the terms of the GNU General Public License
! *  as published by the Free Software Foundation; either version 2
! *  of the License, or (at your option) any later version.
! *
! *  This program is distributed in the hope that it will be useful,
! *  but WITHOUT ANY WARRANTY; without even the implied warranty of
! *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! *  GNU General Public License for more details.
! *
! *  You should have received a copy of the GNU General Public License
! *  along with this program (in file fem/GPL-2); if not, write to the
! *  Free Software Foundation, Inc., 51 Franklin Street, Fifth Floor,
! *  Boston, MA 02110-1301, USA.
! *
! *****************************************************************************/
!
!/******************************************************************************
! *
! * ELMER/FEM Viewfactor computation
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
! *  Original Date: 02 Jun 1997
! *
! *****************************************************************************/

!> \ingroup ElmerLib
!> \{

!------------------------------------------------------------------------------
!> Computation of the view factors and radiator factors. Used by the program
!> ViewFactors, and by the radiation solver.
!------------------------------------------------------------------------------
MODULE ViewFactorUtils

  USE ViewUtils
  USE DefUtils
  USE MeshTransform, ONLY : RigidMeshMapping

  IMPLICIT NONE

  PRIVATE
  PUBLIC :: ComputeViewFactors, ViewFactorThreads, ViewFactorRows, GatherRadiationMesh, &
      FreeRadiationMesh, FactorsInfoSize, FactorsFileHasInfo

  !> How the factors in a file were computed: names and values, in the order of the file.
  TYPE FactorsInfo_t
    INTEGER :: n = 0
    CHARACTER(LEN=64) :: Name(64)
    CHARACTER(LEN=256) :: Value(64)
  END TYPE FactorsInfo_t

  INTERFACE AddInfo
    MODULE PROCEDURE AddInfoStr, AddInfoInt, AddInfoReal, AddInfoLogical, AddInfoArray
  END INTERFACE AddInfo

  !> Increase this when the same keywords and geometry start to give different factors.
  !> Then the files computed earlier are not used any more.
  INTEGER, PARAMETER :: FactorsVersion = 1

  !> A binary file ends with the information as text, its length as a 64 bit integer, and this.
  CHARACTER(LEN=8), PARAMETER :: InfoTag = 'ELMERVFI'

CONTAINS

!------------------------------------------------------------------------------
!> Routines to add a value to the information on the factors.
!------------------------------------------------------------------------------
  SUBROUTINE AddInfoStr( Info, Name, Value )
!------------------------------------------------------------------------------
    TYPE(FactorsInfo_t) :: Info
    CHARACTER(*) :: Name, Value
!------------------------------------------------------------------------------
    IF ( Info % n >= SIZE(Info % Name) ) CALL Fatal('AddInfo','Too many values')
    Info % n = Info % n + 1
    Info % Name(Info % n) = Name
    Info % Value(Info % n) = ADJUSTL(Value)
  END SUBROUTINE AddInfoStr

  SUBROUTINE AddInfoInt( Info, Name, Value )
    TYPE(FactorsInfo_t) :: Info
    CHARACTER(*) :: Name
    INTEGER :: Value
    CALL AddInfoStr( Info, Name, I2S(Value) )
  END SUBROUTINE AddInfoInt

  SUBROUTINE AddInfoReal( Info, Name, Value )
    TYPE(FactorsInfo_t) :: Info
    CHARACTER(*) :: Name
    REAL(KIND=dp) :: Value
    CHARACTER(LEN=32) :: Str
    WRITE( Str,'(ES16.8E3)' ) Value
    CALL AddInfoStr( Info, Name, Str )
  END SUBROUTINE AddInfoReal

  SUBROUTINE AddInfoLogical( Info, Name, Value )
    TYPE(FactorsInfo_t) :: Info
    CHARACTER(*) :: Name
    LOGICAL :: Value
    IF ( Value ) THEN
      CALL AddInfoStr( Info, Name, 'True' )
    ELSE
      CALL AddInfoStr( Info, Name, 'False' )
    END IF
  END SUBROUTINE AddInfoLogical

  SUBROUTINE AddInfoArray( Info, Name, Value )
    TYPE(FactorsInfo_t) :: Info
    CHARACTER(*) :: Name
    REAL(KIND=dp) :: Value(:)
    CHARACTER(LEN=256) :: Str
    WRITE( Str,'(6ES25.16E3)' ) Value
    ! The slash is for reading, there may be less values than are asked for
    CALL AddInfoStr( Info, Name, TRIM(Str)//' /' )
  END SUBROUTINE AddInfoArray
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Next pseudorandom number between -1 and 1, the same ones in every computer.
!------------------------------------------------------------------------------
  FUNCTION NextWeight( Seed ) RESULT( w )
!------------------------------------------------------------------------------
    INTEGER(KIND=8) :: Seed
    REAL(KIND=dp) :: w
!------------------------------------------------------------------------------
    Seed = MOD( 16807_8*Seed, 2147483647_8 )
    w = 2.0_dp * Seed / 2147483647.0_dp - 1.0_dp
!------------------------------------------------------------------------------
  END FUNCTION NextWeight
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  PURE FUNCTION CrossProd( a, b ) RESULT( c )
!------------------------------------------------------------------------------
    REAL(KIND=dp), INTENT(IN) :: a(3), b(3)
    REAL(KIND=dp) :: c(3)
!------------------------------------------------------------------------------
    c = [ a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), a(1)*b(2)-a(2)*b(1) ]
!------------------------------------------------------------------------------
  END FUNCTION CrossProd
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Tell about a difference between the file and the current case.
!------------------------------------------------------------------------------
  SUBROUTINE Differs( Status, FileName, Str )
!------------------------------------------------------------------------------
    INTEGER :: Status
    CHARACTER(*) :: FileName, Str
!------------------------------------------------------------------------------
    IF ( Status == 1 ) CALL Warn( 'ViewFactors','The factors in the file are out of date: '//FileName )
    CALL Warn( 'ViewFactors','  '//Str )
    Status = -1
!------------------------------------------------------------------------------
  END SUBROUTINE Differs
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Compare value i of one and value j of another, both written by AddInfoArray.
!------------------------------------------------------------------------------
  FUNCTION ArraysDiffer( A, i, B, j, Eps ) RESULT( Differ )
!------------------------------------------------------------------------------
    TYPE(FactorsInfo_t) :: A, B
    INTEGER :: i, j
    REAL(KIND=dp) :: Eps
    LOGICAL :: Differ
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: x(6), y(6)
    INTEGER :: stat
!------------------------------------------------------------------------------
    Differ = .TRUE.
    IF ( j == 0 ) RETURN
    ! The slash ends the reading, leaving the rest as zeros
    x = 0.0_dp; y = 0.0_dp
    READ( A % Value(i), *, IOSTAT=stat ) x
    IF ( stat /= 0 ) RETURN
    READ( B % Value(j), *, IOSTAT=stat ) y
    IF ( stat /= 0 ) RETURN
    Differ = .NOT. ALL( ABS(x-y) <= Eps )
!------------------------------------------------------------------------------
  END FUNCTION ArraysDiffer
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Index of the given name in the information, or zero.
!------------------------------------------------------------------------------
  PURE FUNCTION FindInfo( Info, Name ) RESULT( i )
!------------------------------------------------------------------------------
    TYPE(FactorsInfo_t), INTENT(IN) :: Info
    CHARACTER(*), INTENT(IN) :: Name
    INTEGER :: i
!------------------------------------------------------------------------------
    DO i=1,Info % n
      IF ( Info % Name(i) == Name ) RETURN
    END DO
    i = 0
!------------------------------------------------------------------------------
  END FUNCTION FindInfo
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Read the information on how the factors in a text or binary file were computed.
!> There is none in the files of older versions, or if the file is incomplete.
!------------------------------------------------------------------------------
  SUBROUTINE ReadFactorsInfo( FileName, Info )
!------------------------------------------------------------------------------
    CHARACTER(*) :: FileName
    TYPE(FactorsInfo_t) :: Info
!------------------------------------------------------------------------------
    CHARACTER(:), ALLOCATABLE :: Text
    CHARACTER(LEN=512) :: Line
    INTEGER(KIND=8) :: InfoSize, FileSize
    INTEGER :: Unit, stat, first, last
!------------------------------------------------------------------------------
    Info % n = 0

    InfoSize = FactorsInfoSize( FileName )
    IF ( InfoSize > 0 ) THEN
      OPEN( NEWUNIT=Unit, FILE=FileName, FORM='unformatted', ACCESS='stream', &
          STATUS='old', ACTION='read', IOSTAT=stat )
      IF ( stat /= 0 ) RETURN
      INQUIRE( UNIT=Unit, SIZE=FileSize )
      ALLOCATE( CHARACTER(LEN=InfoSize-16) :: Text )
      READ( Unit, POS=FileSize-InfoSize+1, IOSTAT=stat ) Text
      CLOSE( Unit )
      IF ( stat /= 0 ) RETURN
      first = 1
      DO WHILE( first <= LEN(Text) )
        last = INDEX( Text(first:), CHAR(10) )
        IF ( last == 0 ) EXIT
        CALL AddLine( Text(first:first+last-2) )
        first = first + last
      END DO
      RETURN
    END IF

    OPEN( NEWUNIT=Unit, FILE=FileName, STATUS='old', ACTION='read', IOSTAT=stat )
    IF ( stat /= 0 ) RETURN
    DO WHILE( .TRUE. )
      READ( Unit, '(A)', IOSTAT=stat ) Line
      IF ( stat /= 0 ) EXIT
      IF ( Line(1:1) /= '#' ) EXIT
      CALL AddLine( Line(2:) )
    END DO
    CLOSE( Unit )
!------------------------------------------------------------------------------
  CONTAINS

    SUBROUTINE AddLine( Line )
      CHARACTER(*) :: Line
      INTEGER :: i
      i = INDEX( Line, ' = ' )
      IF ( i == 0 .OR. Info % n >= SIZE(Info % Name) ) RETURN
      CALL AddInfoStr( Info, ADJUSTL(Line(1:i)), Line(i+3:) )
    END SUBROUTINE AddLine
!------------------------------------------------------------------------------
  END SUBROUTINE ReadFactorsInfo
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Size of the information, in bytes, at the end of a binary file of factors. It is
!> zero for text files, and for binary files without the information.
!------------------------------------------------------------------------------
  FUNCTION FactorsInfoSize( FileName ) RESULT( InfoSize )
!------------------------------------------------------------------------------
    CHARACTER(*) :: FileName
    INTEGER(KIND=8) :: InfoSize
!------------------------------------------------------------------------------
    CHARACTER(LEN=8) :: Tag
    INTEGER(KIND=8) :: TextLen, FileSize
    INTEGER :: Unit, stat
!------------------------------------------------------------------------------
    InfoSize = 0
    OPEN( NEWUNIT=Unit, FILE=FileName, FORM='unformatted', ACCESS='stream', &
        STATUS='old', ACTION='read', IOSTAT=stat )
    IF ( stat /= 0 ) RETURN
    INQUIRE( UNIT=Unit, SIZE=FileSize )
    IF ( FileSize >= 16 ) THEN
      READ( Unit, POS=FileSize-15, IOSTAT=stat ) TextLen, Tag
      IF ( stat == 0 ) THEN
        IF ( Tag == InfoTag .AND. TextLen >= 0 .AND. TextLen <= FileSize-16 ) InfoSize = TextLen + 16
      END IF
    END IF
    CLOSE( Unit )
!------------------------------------------------------------------------------
  END FUNCTION FactorsInfoSize
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Does the file tell how the factors were computed?
!------------------------------------------------------------------------------
  FUNCTION FactorsFileHasInfo( FileName ) RESULT( HasInfo )
!------------------------------------------------------------------------------
    CHARACTER(*) :: FileName
    LOGICAL :: HasInfo
!------------------------------------------------------------------------------
    TYPE(FactorsInfo_t) :: Info
!------------------------------------------------------------------------------
    CALL ReadFactorsInfo( FileName, Info )
    HasInfo = Info % n > 0
!------------------------------------------------------------------------------
  END FUNCTION FactorsFileHasInfo
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The number of OpenMP threads for the view factor computation: that given by the
!> keyword "Viewfactor Number of Threads", or by default the current one.
!------------------------------------------------------------------------------
  FUNCTION ViewFactorThreads( Params ) RESULT( n )
!------------------------------------------------------------------------------
     TYPE(ValueList_t), POINTER :: Params
     INTEGER :: n
!------------------------------------------------------------------------------
     LOGICAL :: Found
     INTEGER :: nCores
     !$ INTEGER, EXTERNAL :: omp_get_max_threads, omp_get_num_procs
!------------------------------------------------------------------------------
     n = ListGetInteger( Params, 'Viewfactor Number of Threads', Found, minv=1 )
     IF ( .NOT. Found ) THEN
       n = 1
       !$ n = omp_get_max_threads()
       RETURN
     END IF

     nCores = n
     !$ nCores = omp_get_num_procs()
     IF ( n > nCores ) CALL Warn( 'ViewFactors', 'Using '//I2S(n)//' threads, but this task may use only '//&
         I2S(nCores)//' processors. Check how the MPI tasks are bound to the processors.' )
!------------------------------------------------------------------------------
  END FUNCTION ViewFactorThreads
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Compute the view factors, or the radiator factors, of all the radiation
!> bodies of a mesh, and save them to files in the mesh directory.
!>
!> The mesh is not modified. Every MPI task must have the whole mesh. The work
!> is shared between the tasks of Comm, whose first task saves the files. By
!> default these are the tasks and the number of OpenMP threads of the caller.
!> NoThreads affects only the threaded parts of the computation.
!>
!> No task has the whole matrix: each computes and keeps the rows given by
!> ViewFactorRows, and the result does not depend on the number of tasks. These
!> rows are returned if Store is given, "Save View Factors = False" then leaves
!> out the files.
!>
!> With CheckStatus nothing is computed. The information in the existing files is just
!> compared to what would now be written there. This is not parallel: call it in one task.
!------------------------------------------------------------------------------
  SUBROUTINE ComputeViewFactors( Model, Params, InputMesh, DoRadiators, &
      MeshDirName, FactorsSuffix, DoMapping, Comm, NoThreads, Store, &
      CheckStatus, CheckGeometry )
!------------------------------------------------------------------------------
     TYPE(Model_t), POINTER :: Model
     TYPE(ValueList_t), POINTER :: Params       !< Keywords of the radiation solver
     TYPE(Mesh_t), POINTER :: InputMesh
     LOGICAL :: DoRadiators                     !< Radiator factors instead of view factors
     CHARACTER(*) :: MeshDirName                !< Directory for the files
     CHARACTER(*) :: FactorsSuffix              !< Added to the file names, if not empty
     LOGICAL :: DoMapping                       !< Has the mesh been mapped: map the shadow mesh too
     INTEGER, OPTIONAL :: Comm                  !< MPI communicator
     INTEGER, OPTIONAL :: NoThreads             !< Number of OpenMP threads
     TYPE(FactorsStore_t), OPTIONAL :: Store(:) !< Rows of this task, for each radiation body
     INTEGER, OPTIONAL :: CheckStatus           !< 1: the files are up to date, -1: they are not, 0: not known
     LOGICAL, OPTIONAL :: CheckGeometry         !< Compare the geometry too when checking, by default true
!------------------------------------------------------------------------------
     TYPE(Mesh_t), POINTER :: Mesh              ! InputMesh, or a mirrored copy of it
     TYPE(Mesh_t), POINTER :: SurfMesh, RT_Mesh
     TYPE(Element_t),POINTER :: Element, SaveElement
     TYPE(Nodes_t) :: ElementNodes
     TYPE(ValueList_t), POINTER :: BC, RadList

     ! parameters for the actual vf/radiator computations
     !---------------------------------------------------
     INTEGER :: divide, LineFlag, LineInteg, TriInteg, QuadInteg, NSymmetry
     REAL(KIND=dp) :: AreaEPS, RayEPS, FactEPS, RelAreaEPS
     INTEGER :: NRays, CombineInt, ClosedFormInt, ShaftStatInt, ClipInt, RayCullInt, MaxSubLevel
     LOGICAL :: Combine, Combine3D, ElimBB
     REAL(KIND=dp), POINTER :: Coord(:)
     INTEGER, POINTER :: Type(:)
     INTEGER, ALLOCATABLE ::  Surf(:)
     REAL(KIND=dp), ALLOCATABLE :: Normals(:),Areas(:)
     REAL(KIND=dp), ALLOCATABLE :: Factors(:,:)  ! (column,row), only rows FirstRow:LastRow

     ! mesh for the shadowing
     !-----------------------
     INTEGER ::  RT_n
     REAL(KIND=dp), ALLOCATABLE :: RT_Data(:)
     INTEGER, POINTER :: RT_Type(:)
     REAL(KIND=dp), POINTER :: RT_Coord(:)
     INTEGER, ALLOCATABLE ::  RT_Surf(:), RT_Perm(:)
     INTEGER :: FlattenBody, FlattenDir
     LOGICAL :: StopNow

     ! misc variables
     ! --------------
     CHARACTER(:), ALLOCATABLE :: str
     LOGICAL :: CylindricSymmetry, GotIt, Found

     REAL(KIND=dp) :: MinFactor, Direction, Nrm(3), Plane

     LOGICAL, ALLOCATABLE :: RadiationBC(:)
     LOGICAL :: RadiationOpen, UseSymmetry
     INTEGER :: RadiationBody, MaxRadiationBody
     TYPE(Element_t), ALLOCATABLE, TARGET :: RadElements(:)

     REAL(KIND=dp) :: at, rt, at2, rt2
     INTEGER :: i,j,k,t,n,n2,Ni,istat
     INTEGER :: SaveCoordinates, SaveThreads

     ! MPI distribution of the view factor computation
     INTEGER :: nLocal, myRank, nProcs, vf_comm, mpiErr
     INTEGER :: FirstRow, LastRow
     LOGICAL :: SaveFile, Lumping, OnlyCheck
     TYPE(FactorsInfo_t) :: FInfo

     ! Largest number of values in one message, as the MPI counts are 32 bit integers
     INTEGER, PARAMETER :: MaxCount = 2**27

     ! Radiators
     !------------------------------
     INTEGER :: NofRadiators
     REAL(KIND=dp), POINTER :: Radiators(:,:)

     CHARACTER(*), PARAMETER :: Caller = 'ViewFactors'

     !$ INTEGER, EXTERNAL :: omp_get_max_threads
!------------------------------------------------------------------------------
     ! Dummy names differ from the host variables since nvfortran confuses them
     INTERFACE
        SUBROUTINE RadiatorFactors3D(n_c, Surf_c, Type_c, Coord_c, Normals_c, &
           RT_n_c, RT_Surf_c, RT_Data_c, RT_Perm_c, RT_Type_c, RT_Coord_c, &
               NofRadiators_c, RadiatorCoord, LineFlag_c, Factors, Feps, &
                 Aeps, Reps, Nr, NInteg2, NInteg3, NInteg4, CombineFlag, ClosedForm, ShaftStat, Clip, RayCull, &
                   RelAeps, MaxLev) BIND(C)

          USE, INTRINSIC :: ISO_C_BINDING
          IMPLICIT NONE
          INTEGER, PARAMETER :: dp = 8
          INTEGER  :: n_c, NofRadiators_c
          INTEGER :: Surf_c(*), Type_c(*)
          REAL(KIND=dp) :: Coord_c(*), Normals_c(*), RadiatorCoord(*)

          INTEGER :: RT_n_c
          INTEGER :: RT_Surf_c(*), RT_Type_c(*), RT_Perm_c(*)
          REAL(KIND=dp) :: RT_Data_c(*), RT_Coord_c(*), Factors(*)

          REAL(KIND=dp) :: Feps, Aeps, Reps
          INTEGER :: Nr, NInteg2, NInteg3, NInteg4, CombineFlag, LineFlag_c
          INTEGER :: ClosedForm, ShaftStat, Clip, RayCull, MaxLev
          REAL(KIND=dp) :: RelAeps
        END SUBROUTINE RadiatorFactors3D


        SUBROUTINE ViewFactors3D(n_c, Surf_c, Type_c, Coord_c, Normals_c, &
          RT_n_c, RT_Surf_c, RT_Data_c, RT_Perm_c, RT_Type_c, RT_Coord_c, &
              Factors, Feps, Aeps, Reps, Nr, NInteg2, NInteg3, NInteg4, CombineFlag, &
              nLocal_c, mpiRank, nTasks, ClosedForm, ShaftStat, Clip, RayCull, RelAeps, MaxLev) BIND(C)

            USE, INTRINSIC :: ISO_C_BINDING
            IMPLICIT NONE
            INTEGER, PARAMETER :: dp = 8
            INTEGER :: n_c
            INTEGER :: Surf_c(*), Type_c(*)
            REAL(KIND=dp) :: Coord_c(*), Normals_c(*)

            INTEGER :: RT_n_c
            INTEGER :: RT_Surf_c(*), RT_Type_c(*), RT_Perm_c(*)
            REAL(KIND=dp) :: RT_Coord_c(*), Factors(*), RT_data_c(*)

            REAL(KIND=dp) :: Feps, Aeps, Reps
            INTEGER :: Nr, NInteg2, NInteg3, NInteg4, CombineFlag
            INTEGER :: nLocal_c, mpiRank, nTasks, ClosedForm, ShaftStat, Clip, RayCull, MaxLev
            REAL(KIND=dp) :: RelAeps
        END SUBROUTINE ViewFactors3D


        ! Number of rows ViewFactors3D computes on the given MPI rank
        FUNCTION ViewFactorsLocalRows(n_c, mpiRank, nTasks) RESULT(nLocal_c) BIND(C)
            IMPLICIT NONE
            INTEGER :: n_c, mpiRank, nTasks, nLocal_c
        END FUNCTION ViewFactorsLocalRows


        ! Copy the entries computed by the rank src for the rows first <= i < last (from
        ! zero) from Packed to Buf, or from Buf to the full rows. See ViewFactors.c.
        FUNCTION ViewFactorsExchange(n_c, src, nTasks, first, last, Packed, Buf, Rows) &
            RESULT(cnt) BIND(C)
            USE, INTRINSIC :: ISO_C_BINDING
            IMPLICIT NONE
            INTEGER, PARAMETER :: dp = 8
            INTEGER :: n_c, src, nTasks, first, last
            REAL(KIND=dp), OPTIONAL :: Packed(*), Buf(*), Rows(*)
            INTEGER(KIND=C_LONG_LONG) :: cnt
        END FUNCTION ViewFactorsExchange


        SUBROUTINE ViewFactorsAxis(n_c, surf_c, crd, vf, idiv, fast) BIND(C)
            USE, INTRINSIC :: ISO_C_BINDING
            IMPLICIT NONE
            INTEGER, PARAMETER :: dp = 8
            REAL(KIND=dp) :: crd(*), vf(*)
            INTEGER :: n_c, surf_c(*), idiv, fast
        END SUBROUTINE ViewFactorsAxis

        ! Free what the two kernels keep between the calls
        SUBROUTINE ViewFactorsFree() BIND(C)
        END SUBROUTINE ViewFactorsFree
     END INTERFACE
!------------------------------------------------------------------------------
     at = CPUTime(); rt = RealTime()

     myRank  = ParEnv % MyPE
     nProcs  = ParEnv % PEs
     vf_comm = ParEnv % ActiveComm
     IF ( PRESENT(Comm) ) THEN
       vf_comm = Comm
       CALL MPI_Comm_rank( vf_comm, myRank, mpiErr )
       CALL MPI_Comm_size( vf_comm, nProcs, mpiErr )
     END IF

     OnlyCheck = PRESENT(CheckStatus)
     IF ( OnlyCheck ) THEN
       CheckStatus = 1
       myRank = 0
       nProcs = 1
     END IF

     ! Radiator factors are not computed in parallel: the first task does it
     IF ( DoRadiators .AND. nProcs > 1 ) THEN
       IF ( myRank > 0 ) RETURN
       nProcs = 1
     END IF

     SaveFile = .TRUE.
     IF ( PRESENT(Store) ) THEN
       SaveFile = ListGetLogical( Params, 'Save View Factors', Found )
       IF ( .NOT. Found ) SaveFile = .TRUE.
     END IF

     ! Check if computing radiator factors (as opposed to view factors)
     NofRadiators = 0
     IF ( DoRadiators ) THEN
       IF( .NOT. ListCheckPresentAnyBodyForce(Model,'Radiator Coordinates',RadList) ) &
           RadList => Params

       CALL GetConstRealArray(RadList, Radiators, 'Radiator Coordinates', Found)
       IF(.NOT. Found ) CALL Fatal( 'RadiatorFactors', 'No radiators present, quitting' )

       NofRadiators = SIZE(Radiators,1)
       LineFlag = SIZE(Radiators,2) / 6
       IF( .NOT. OnlyCheck ) CALL Info(Caller, 'Computing flux coefficients for ' // &
               I2S(NofRadiators) // ' radiative sources', LEVEL=5 )
     END IF

     IF( InputMesh % NumberOfBoundaryElements == 0) THEN
       CALL Warn(Caller,'There are no boundary elements at all!')
       RETURN
     END IF

     ! These are changed below, and restored in the end
     SaveCoordinates = Coordinates
     SaveElement => Model % CurrentElement
     SaveThreads = 1
     !$ SaveThreads = omp_get_max_threads()

     ! Mirror the mesh at the symmetry planes, if any
     Mesh => InputMesh
     DO i=1,6
       IF ( SymmetryPlane(i,Plane) ) THEN
         Mesh => CopyMeshForMirroring( InputMesh )
         EXIT
       END IF
     END DO
     CALL SymmetryDuplication(Mesh,Nsymmetry)
     CALL Info( Caller,'Number of nodes in mesh: '//&
           I2S(Mesh % NumberOfNodes),Level=7)

!------------------------------------------------------------------------------
!    Figure out requested coordinate system
!------------------------------------------------------------------------------
     CALL CheckCoordinateSystem(Coordinates)
     CylindricSymmetry = (Coordinates == AxisSymmetric) .OR. &
             (Coordinates==CylindricSymmetric)
!------------------------------------------------------------------------------

     n = Mesh % MaxElementNodes
     ALLOCATE( ElementNodes % x(n), ElementNodes % y(n), ElementNodes % z(n), &
         RadElements(Mesh % NumberOfBoundaryElements), &
         RadiationBC(Model % NumberOfBCs), STAT=istat )
     IF ( istat /= 0 ) CALL Fatal(Caller, 'Memory allocation error. Aborting' )
     RadiationBC = .FALSE.

     Coord => NULL()
     IF ( CylindricSymmetry ) THEN
       ALLOCATE( Coord(2 * Mesh % NumberOfNodes), STAT=istat )
       IF ( istat /= 0 ) CALL Fatal(Caller, 'Memory allocation error. Aborting' )
       DO i=1,Mesh % NumberOfNodes
         Coord(2*(i-1)+1) = Mesh % Nodes % x(i)
         Coord(2*(i-1)+2) = Mesh % Nodes % y(i)
       END DO
     END IF

!------------------------------------------------------------------------------
     MinFactor = ListGetConstReal(Params,'Minimum View Factor',GotIt)
     IF(.NOT. GotIt) MinFactor = 1.0d-20

     ! Check the maximum radiation body
     MaxRadiationBody = 0

     DO i= 1, Mesh % NumberOfBoundaryElements
       Element => Mesh % Elements( Mesh % NumberOfBulkElements + i )
       IF ( GetElementFamily(Element) == 1 ) CYCLE
       BC => GetBC(Element)
       IF ( .NOT. ASSOCIATED( BC ) ) CYCLE

       str = GetString( BC, 'Radiation',GotIt )
       IF ( GotIt .AND. str == 'diffuse gray' ) THEN
         t = MAX(1, GetInteger( BC, 'Radiation Boundary', GotIt ) )
         MaxRadiationBody = MAX(t, MaxRadiationBody)
       END IF
     END DO
     IF ( MaxRadiationBody==0 ) MaxRadiationBody=1
!------------------------------------------------------------------------------

     StopNow = .FALSE.

     DO RadiationBody = 1, MaxRadiationBody

       IF( MaxRadiationBody > 1 .AND. .NOT. OnlyCheck ) THEN
         CALL Info(Caller,'Computing view factors for radiation body' // I2S(RadiationBody), Level=3)
       END IF
       at2 = CPUTime(); rt2 = RealTime()

       ! loop to get the surfaces participating in radiation, discard the rest
       ! of the elements...
       !------------------------------------------------------------------------------
       n = ExtractSurfaces(Mesh,DoRadiators,RadElements,RadiationBC, &
                     RadiationBody,RadiationOpen)

       IF ( n==0 ) THEN
         CALL Warn( Caller, 'No surfaces participating in radiation?' )
         CYCLE
       END IF
       CALL Info(Caller,'Number of surfaces participating in radiation: '//I2S(N))

       ! The rows to compute, without those of the mirror images
       Ni = N / 2**NSymmetry
       IF ( DoRadiators ) Ni = NofRadiators
       CALL ViewFactorRows( Ni, myRank, nProcs, FirstRow, LastRow )
       UseSymmetry = .FALSE.

       ! Allocate arrays
       ! ---------------
       IF ( CylindricSymmetry ) THEN
         ALLOCATE( Areas(n), Surf(2*n), STAT=istat )
       ELSE
         ! Factors are allocated later
         ALLOCATE( Areas(n), Normals(3*n), Surf(4*n), STAT=istat )
       END IF
       IF ( istat /= 0 ) THEN
         CALL Fatal( Caller, 'Memory allocation error. Aborting' )
       END IF

       ! go through all surfaces participating in radiation for normal direction:
       ! ------------------------------------------------------------------------
       DO i=1,n
         Element => RadElements(i)
         Model % CurrentElement => Element

         k = Element % TYPE % NumberOfNodes
         ElementNodes % x = 0.0_dp
         ElementNodes % y = 0.0_dp
         ElementNodes % z = 0.0_dp
         ElementNodes % x(1:k) = Mesh % Nodes % x(Element % NodeIndexes(1:k))
         ElementNodes % y(1:k) = Mesh % Nodes % y(Element % NodeIndexes(1:k))
         ElementNodes % z(1:k) = Mesh % Nodes % z(Element % NodeIndexes(1:k))

         Areas(i) = ElementArea(Mesh, Element, k)

         ! Figure out normal direction
         ! ---------------------------

         Nrm = NormalVector( Element, ElementNodes )
         Direction = DirectedNormalVector(Element, Nrm)

         IF ( CylindricSymmetry ) THEN
           IF ( Direction > 0 ) THEN
             Surf(2*(i-1)+1) = Element % NodeIndexes(2)-1
             Surf(2*(i-1)+2) = Element % NodeIndexes(1)-1
           ELSE
             Surf(2*(i-1)+1) = Element % NodeIndexes(1)-1
             Surf(2*(i-1)+2) = Element % NodeIndexes(2)-1
           END IF
         ELSE
           IF ( Direction>0) THEN
             Normals(3*(i-1)+1:3*(i-1)+3) =  Nrm
           ELSE
             Normals(3*(i-1)+1:3*(i-1)+3) = -Nrm
           END IF
         END IF
       END DO
       ! --------------------

       ! Keyword common to cyl symm & cartesian 2d (handled by different codes)
       ! ----------------------------------------------------------------------
       CombineInt = 0
       Combine3D = .FALSE.

       Combine = GetLogical( Params, 'Viewfactor combine elements',GotIt)
       IF( Mesh % MeshDim == 2 ) THEN
         IF ( .NOT. GotIt ) Combine = .TRUE.
         IF( Combine ) CombineInt = 1
       ELSE
         Combine3D = Combine
       END IF

       ElimBB = .NOT. GetLogical( Params,'Viewfactor BBox Shadow', GotIt)

       IF ( CylindricSymmetry ) THEN
         ! Axisymmetric case (radiators not implemented).
         divide = GetInteger( Params, 'Viewfactor divide',GotIt)
         IF ( .NOT. GotIt ) Divide = 1
       ELSE
         CALL GetCartParameters( AreaEPS, FactEPS, RayEps, Nrays, LineInteg, QuadInteg, &
                    TriInteg, UseSymmetry, ClosedFormInt, ShaftStatInt, ClipInt, RayCullInt, &
                    RelAreaEPS, MaxSubLevel )
       END IF

       ! This must be done before the computation, which may change the parameters
       CALL SetFactorsInfo( n, FInfo )

       IF ( OnlyCheck ) THEN
         CheckStatus = MIN( CheckStatus, CompareFactorsInfo( RadiationBody, FInfo ) )
         DEALLOCATE( Surf, Areas )
         IF ( ALLOCATED(Normals) ) DEALLOCATE( Normals )
         CYCLE
       END IF

       CALL Info( Caller, 'Computing viewfactors/radiator factors...', Level=4 )

       IF ( CylindricSymmetry ) THEN
         CALL AxisymmetricFactors()
       ELSE
         CALL CartesianFactors()
         IF ( StopNow ) EXIT
       END IF

       WRITE (Message,'(A,2F8.2)') 'View factors/radiator factors computed in time (s):',&
           CPUTime()-at2, Realtime()-rt2
       CALL Info( Caller,Message, Level=3 )
       at2 = CPUTime(); rt2 = RealTime()

       IF(.NOT. UseSymmetry) CALL SymmetryReduction(n)

       CALL FindInitialMinMax(Ni,N,Factors,RadiationOpen)
       CALL UseThreads( .TRUE. )
       CALL NormalizeFactors(Model,DoRadiators,n,Factors,RadiationOpen)
       CALL UseThreads( .FALSE. )
       CALL FindNormalizedMinMax(Ni,n,Factors)

       WRITE (Message,'(A,2F8.2)') 'View factors manipulated in time (s):',&
           CPUTime()-at2, realtime()-rt2
       CALL Info( Caller,Message, Level=3 )
       at2 = CPUTime(); rt2 = RealTime()

       ! Not all the tasks may show the information, but all must take part
       Lumping = InfoActive(12)
       IF ( nProcs > 1 ) CALL MPI_Bcast( Lumping, 1, MPI_LOGICAL, 0, vf_comm, mpiErr )
       IF ( Lumping ) CALL ViewFactorsLumping()

       IF ( SaveFile ) THEN
         CALL WriteOutputFile(DoRadiators,Ni,n,Factors,RadiationBody)

         WRITE (Message,'(A,2F8.2)') 'View factors saved in time (s):',&
             CPUTime()-at2, realtime()-rt2
         CALL Info( Caller,Message, Level=3 )
       END IF
       IF ( PRESENT(Store) ) CALL StoreFactors( n, Factors, Store(RadiationBody) )
       at2 = CPUTime(); rt2 = RealTime()

       DEALLOCATE( Surf, Areas )
       IF ( ALLOCATED(Factors) ) DEALLOCATE( Factors )
       IF ( ALLOCATED(Normals) ) DEALLOCATE( Normals )

     END DO  ! Of radiation RadiationBody

     DEALLOCATE( ElementNodes % x, ElementNodes % y, ElementNodes % z )
     IF ( ASSOCIATED(Coord) ) DEALLOCATE( Coord )
     IF ( .NOT. ASSOCIATED(Mesh,InputMesh) ) CALL FreeMeshCopy( Mesh, .TRUE. )

     Coordinates = SaveCoordinates
     Model % CurrentElement => SaveElement

     IF ( OnlyCheck ) RETURN

     WRITE (Message,'(A,2F8.2)') 'View factors all done in time (s):',&
         CPUTime()-at, realtime()-rt
     CALL Info( Caller,Message, Level=3 )

CONTAINS

!------------------------------------------------------------------------------
!> Take the requested number of threads in use, or restore that of the caller.
!> The storage reserved per thread elsewhere in the code, e.g. for the integration
!> points, may be allocated in its first use according to the current number of
!> threads. So this must be used only around code that does not call any of that.
!------------------------------------------------------------------------------
   SUBROUTINE UseThreads( Own )
!------------------------------------------------------------------------------
     LOGICAL :: Own
!------------------------------------------------------------------------------
     IF ( .NOT. PRESENT(NoThreads) ) RETURN
     IF ( Own ) THEN
       !$ CALL omp_set_num_threads( NoThreads )
     ELSE
       !$ CALL omp_set_num_threads( SaveThreads )
     END IF
!------------------------------------------------------------------------------
   END SUBROUTINE UseThreads
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Cartesian 2d & 3d, both view factors & radiator factors computed, as needed.
!> Each MPI task gets its own rows of the matrix.
!------------------------------------------------------------------------------
   SUBROUTINE CartesianFactors()
!------------------------------------------------------------------------------
     REAL(KIND=dp), ALLOCATABLE :: Packed(:,:)
!------------------------------------------------------------------------------
     ! Extract the surfaces from given mesh to arrays passed to the view factor code.
     ! This renumbers the nodes, so work on a copy of the radiating surfaces.
     ! All ranks have the full mesh, so n is identical on all ranks — no geometry
     ! communication needed.
     ! -----------------------------------------------------------------------------
     SurfMesh => CopyMesh( Mesh, RadElements, n, 0 )
     CALL ExtractMeshInfo( SurfMesh, n, Coord, Surf, Type )

     ! --- MPI: share the element pairs between the ranks ---
     ! All ranks have identical geometry; only the C-kernel work is distributed.
     ! Each pair is computed once only, so a rank has n/2 entries on each of its rows.
     IF( nProcs > 1 ) THEN
       nLocal   = ViewFactorsLocalRows( n, myRank, nProcs )
       CALL Info(Caller,'MPI: '//I2S(nProcs)//' ranks, '// &
           I2S(nLocal)//' local rows of '//I2S(n), Level=5)
       ! Not implemented in parallel, where all the pairs are computed. The result is the same.
       UseSymmetry = .FALSE.
     ELSE
       IF(UseSymmetry) THEN
         ! When we use symmetry the only compute the n/2 first rows
         nLocal = n / 2
       ELSE
         nLocal = n
       END IF
     END IF

     ! In order to speed up shadowing checks, if requested, reduce the mesh complexity by finding
     ! simply connected planar areas, and replace the mesh within by few quads or triangles. Also
     ! potentially finds circular planar areas (disabled atm). Alternatively a surface or volume
     ! mesh may be given from disk.
     !-------------------------------------------------------------------------------------------
     RT_n = 0
     RT_Type  => Type
     RT_Coord => Coord

     IF (Combine3D) THEN
       ! All ranks have the full mesh, so PlanarReduce is available in MPI mode
       ! — every rank produces the same result.
       FlattenBody = ListGetInteger( Params,'Viewfactor Flatten Body', GotIt )
       FlattenDir = ListGetInteger( Params,'Viewfactor Flatten Direction', GotIt )
       IF(FlattenBody > 0 .AND. .NOT. GotIt ) THEN
         CALL Fatal(Caller,'Give "Viewfactor Flatten Direction" too!')
       END IF

       RT_Mesh => PlanarReduce(n, Normals, Coord, SurfMesh, FlattenBody, FlattenDir )

       ! The reduced mesh still has the nodes of SurfMesh
       IF ( ASSOCIATED(RT_Mesh) ) THEN
         RT_Mesh % Edges => NULL()
         RT_Mesh % NumberOfEdges = 0
         ALLOCATE( RT_Mesh % Nodes )
         CALL CopyNodes( RT_Mesh, SurfMesh % Nodes )
       END IF
     ELSE
       ! Given surface OR volume shadow mesh from disk
       ! ---------------------------------------------
       RT_Mesh => CheckShadowMeshGiven()
     END IF

     ! Extract possible shadowing surfaces
     ! -----------------------------------
     CALL ExtractMeshInfo( RT_Mesh, RT_n, RT_Coord, RT_Surf, RT_Type, RT_Data, RT_Perm, ElimBBox = ElimBB )

     ! ExtractMeshInfo returns immediately when there is no shadow mesh,
     ! leaving these three unallocated, and Data/Perm need not come back
     ! allocated even when there is one.
     ! They are passed to assumed-size dummies of ViewFactors3D and
     ! RadiatorFactors3d, which an unallocated allocatable must not be, so
     ! make sure they exist whether or not they carry anything.
     IF ( .NOT. ALLOCATED(RT_Surf) ) THEN
       ALLOCATE( RT_Surf(1) ); RT_Surf = 0
     END IF
     IF ( .NOT. ALLOCATED(RT_Perm) ) THEN
       ALLOCATE( RT_Perm(1) ); RT_Perm = 0
     END IF
     IF ( .NOT. ALLOCATED(RT_Data) ) THEN
       ALLOCATE( RT_Data(1) ); RT_Data = 0.0_dp
     END IF

     IF ( RT_n > 0 ) THEN
       CALL Info(Caller,'Using separate mesh for shadowing, #elements = '//I2S(RT_n),Level=5)

       WRITE (Message,'(A,2F8.2)') 'Shadow mesh defined in time (s):',&
           CPUTime()-at2, Realtime()-rt2
       CALL Info( Caller,Message, Level=3 )
       at2 = CPUTime(); rt2 = RealTime()

       ! This is mean mainly for debugging & creating pictures of the joining algorithm.
       ! End-users will use this probably very rarely.
       IF ( GetLogical( Params,'Shadow Mesh Save', GotIt) ) THEN
         str = "ShadowMesh"
         CALL MakeDirectory(TRIM(str) // CHAR(0))
         CALL WriteMeshToDisk2(Model, RT_Mesh, str )
         CALL Info(Caller,'Saved shadow mesh to file: '//TRIM(str))
         StopNow = GetLogical( Params,'Shadow Mesh Stop', GotIt)
       END IF
     END IF

     ! ... and finally the beef:
     ! -------------------------
     IF ( StopNow ) THEN
       CALL Info(Caller,'"Shadow Mesh Stop" given, not computing the factors')
     ELSE IF ( DoRadiators ) THEN
       ALLOCATE( Factors(n,NofRadiators), STAT=istat )
       IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for Factors')
       CALL RadiatorFactors3d( n, Surf, TYPE, Coord, Normals, RT_n, RT_Surf, &
            RT_Data, RT_Perm, RT_Type, RT_Coord, NofRadiators, Radiators, LineFlag, &
                 Factors, FactEPS, AreaEPS, RayEPS, Nrays, LineInteg, TriInteg, QuadInteg, CombineInt, &
                   ClosedFormInt, ShaftStatInt, ClipInt, RayCullInt, RelAreaEPS, MaxSubLevel )
     ELSE
       ! The C kernel gives full rows in serial, half rows in parallel
       ALLOCATE( Packed(MERGE(n/2,n,nProcs>1),nLocal), STAT=istat )
       IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for view factors')
       Packed = 0.0_dp

       CALL UseThreads( .TRUE. )
       CALL ViewFactors3D( n, Surf, Type, Coord, Normals, RT_n, RT_Surf, &
            RT_Data, RT_Perm, RT_Type, RT_Coord, Packed, FactEPS, AreaEPS, RayEPS, &
                Nrays, LineInteg, TriInteg, QuadInteg, CombineInt, &
                nLocal, myRank, nProcs, ClosedFormInt, ShaftStatInt, ClipInt, RayCullInt, &
                RelAreaEPS, MaxSubLevel )
       CALL UseThreads( .FALSE. )

       ! RayCullInt comes back as 0: never, 1: always, 2: decided pair by pair
       IF ( RayCullInt == 1 ) &
         CALL Info(Caller,'Culling the rays of each pair to its shaft candidates',Level=8)

       IF ( nProcs > 1 ) THEN
         CALL ExchangeRows( Packed )
       ELSE IF( UseSymmetry ) THEN
         ! Do not ever create the full matrix but directly reduce the size to half.
         n2 = n/2
         ALLOCATE( Factors(n2,n2), STAT=istat )
         IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for Factors')
         DO i=1,n2
           DO j=1,n2
             Factors(j,i) = Packed(j,i) + Packed(j+n2,i)
           END DO
         END DO
         n = n2
       ELSE
         ! Take over the storage, a copy would double the O(N^2) peak memory.
         CALL MOVE_ALLOC( Packed, Factors )
       END IF
       IF ( ALLOCATED(Packed) ) DEALLOCATE( Packed )
     END IF

     ! The exchange above still needs the data of the kernel
     CALL ViewFactorsFree()

     DEALLOCATE( RT_Surf, RT_Data, RT_Perm )
     IF ( ASSOCIATED(RT_Mesh) ) THEN
       DEALLOCATE( RT_Type, RT_Coord )
       IF ( Combine3D ) THEN
         CALL FreeMeshCopy( RT_Mesh, .FALSE. )
       ELSE
         ! All the elements were moved around: let it free any boundary info too
         RT_Mesh % NumberOfBulkElements = 0
         CALL FreeMesh( RT_Mesh )
       END IF
     END IF
     DEALLOCATE( Type, Coord )
     Coord => NULL()
     CALL FreeMeshCopy( SurfMesh, .FALSE. )
!------------------------------------------------------------------------------
   END SUBROUTINE CartesianFactors
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Form the full rows of this task from the half rows computed by all the tasks.
!> In each step data is sent to one task and received from another.
!------------------------------------------------------------------------------
   SUBROUTINE ExchangeRows( Packed )
!------------------------------------------------------------------------------
     REAL(KIND=dp), CONTIGUOUS :: Packed(:,:)
!------------------------------------------------------------------------------
     REAL(KIND=dp), ALLOCATABLE :: SendBuf(:), RecvBuf(:)
     INTEGER(KIND=8) :: ns, nr
     INTEGER :: step, dest, src, first, last
!------------------------------------------------------------------------------
     ALLOCATE( Factors(n,FirstRow:LastRow), STAT=istat )
     IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for Factors')
     Factors = 0.0_dp

     DO step=0,nProcs-1
       dest = MODULO( myRank+step, nProcs )
       src  = MODULO( myRank-step, nProcs )

       CALL ViewFactorRows( Ni, dest, nProcs, first, last )
       ns = ViewFactorsExchange( n, myRank, nProcs, first-1, last )
       nr = ViewFactorsExchange( n, src, nProcs, FirstRow-1, LastRow )

       ALLOCATE( SendBuf(ns), RecvBuf(nr), STAT=istat )
       IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for exchanging rows')

       ns = ViewFactorsExchange( n, myRank, nProcs, first-1, last, Packed=Packed, Buf=SendBuf )
       CALL SendReceive( SendBuf, ns, dest, RecvBuf, nr, src )
       nr = ViewFactorsExchange( n, src, nProcs, FirstRow-1, LastRow, Buf=RecvBuf, Rows=Factors )

       DEALLOCATE( SendBuf, RecvBuf )
     END DO
!------------------------------------------------------------------------------
   END SUBROUTINE ExchangeRows
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Send ns values to one task and receive nr from another, in pieces if needed.
!------------------------------------------------------------------------------
   SUBROUTINE SendReceive( SendBuf, ns, dest, RecvBuf, nr, src )
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: SendBuf(*), RecvBuf(*)
     INTEGER(KIND=8) :: ns, nr
     INTEGER :: dest, src
!------------------------------------------------------------------------------
     INTEGER(KIND=8) :: pos
     INTEGER :: cs, cr
!------------------------------------------------------------------------------
     IF ( dest == myRank .AND. src == myRank ) THEN
       RecvBuf(1:nr) = SendBuf(1:ns)
       RETURN
     END IF

     pos = 0
     DO WHILE( pos < MAX(ns,nr) )
       cs = INT( MAX( 0_8, MIN( ns-pos, INT(MaxCount,8) ) ) )
       cr = INT( MAX( 0_8, MIN( nr-pos, INT(MaxCount,8) ) ) )
       CALL MPI_Sendrecv( SendBuf(MIN(pos,ns)+1), cs, MPI_DOUBLE_PRECISION, &
           MERGE(dest,MPI_PROC_NULL,cs>0), 1200, RecvBuf(MIN(pos,nr)+1), cr, MPI_DOUBLE_PRECISION, &
           MERGE(src,MPI_PROC_NULL,cr>0), 1200, vf_comm, MPI_STATUS_IGNORE, mpiErr )
       pos = pos + MaxCount
     END DO
!------------------------------------------------------------------------------
   END SUBROUTINE SendReceive
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Collect a vector, of which each task has set the values of its own rows.
!------------------------------------------------------------------------------
   SUBROUTINE GatherRows( x )
!------------------------------------------------------------------------------
     REAL(KIND=dp), CONTIGUOUS :: x(:)
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: xloc(FirstRow:LastRow)
     INTEGER :: Counts(0:nProcs-1), Displs(0:nProcs-1), i, first, last
!------------------------------------------------------------------------------
     IF ( nProcs == 1 ) RETURN

     DO i=0,nProcs-1
       CALL ViewFactorRows( SIZE(x), i, nProcs, first, last )
       Counts(i) = last-first+1
       Displs(i) = first-1
     END DO
     xloc = x(FirstRow:LastRow)
     CALL MPI_Allgatherv( xloc, SIZE(xloc), MPI_DOUBLE_PRECISION, x, Counts, Displs, &
         MPI_DOUBLE_PRECISION, vf_comm, mpiErr )
!------------------------------------------------------------------------------
   END SUBROUTINE GatherRows
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Axisymmetric case. This is not parallel: the first task computes the factors
!> and sends the rows to the others.
!------------------------------------------------------------------------------
   SUBROUTINE AxisymmetricFactors()
!------------------------------------------------------------------------------
     REAL(KIND=dp), ALLOCATABLE :: Full(:,:)
     INTEGER :: i, k, m, rank, first, last
!------------------------------------------------------------------------------
     IF ( myRank == 0 ) THEN
       ALLOCATE( Full(n,n), STAT=istat )
       IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for Factors')
       CALL ViewFactorsAxis( N, Surf, Coord, Full, divide, CombineInt )
       IF ( nProcs == 1 ) THEN
         CALL MOVE_ALLOC( Full, Factors )
         RETURN
       END IF
     END IF

     ALLOCATE( Factors(n,FirstRow:LastRow), STAT=istat )
     IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for Factors')

     m = MAX( 1, MaxCount / n )
     IF ( myRank == 0 ) THEN
       Factors = Full(:,FirstRow:LastRow)
       DO rank=1,nProcs-1
         CALL ViewFactorRows( Ni, rank, nProcs, first, last )
         DO i=first,last,m
           k = MIN( m, last-i+1 )
           CALL MPI_Send( Full(1,i), n*k, MPI_DOUBLE_PRECISION, rank, 1201, vf_comm, mpiErr )
         END DO
       END DO
     ELSE
       DO i=FirstRow,LastRow,m
         k = MIN( m, LastRow-i+1 )
         CALL MPI_Recv( Factors(1,i), n*k, MPI_DOUBLE_PRECISION, 0, 1201, vf_comm, &
             MPI_STATUS_IGNORE, mpiErr )
       END DO
     END IF
!------------------------------------------------------------------------------
   END SUBROUTINE AxisymmetricFactors
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Give the rows of this task to the caller in sparse format. What is given is
!> the same as what may be read from the file.
!------------------------------------------------------------------------------
   SUBROUTINE StoreFactors( n, F, Store )
!------------------------------------------------------------------------------
     INTEGER :: n
     REAL(KIND=dp) :: F(:,FirstRow:)
     TYPE(FactorsStore_t) :: Store
!------------------------------------------------------------------------------
     INTEGER :: i,j,k
     LOGICAL :: SinglePrec, GotIt
     REAL(KIND=dp) :: Eps
!------------------------------------------------------------------------------
     IF ( ASSOCIATED( Store % VF ) ) DEALLOCATE( Store % VF )
     ALLOCATE( Store % VF(n), STAT=istat )
     IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for storing factors')

     Eps = MinFactor / 10.0_dp
     SinglePrec = ListGetLogical( Params,'Viewfactor Single Precision',GotIt )

     DO i=FirstRow,LastRow
       k = COUNT( F(1:n,i) > Eps )
       Store % VF(i) % NumberOfFactors = k
       ALLOCATE( Store % VF(i) % Elements(k), Store % VF(i) % Factors(k), STAT=istat )
       IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for storing factors')
       k = 0
       DO j=1,n
         IF ( F(j,i) > Eps ) THEN
           k = k + 1
           Store % VF(i) % Elements(k) = j
           Store % VF(i) % Factors(k) = F(j,i)
           IF ( SinglePrec ) Store % VF(i) % Factors(k) = REAL( REAL( F(j,i) ), dp )
         END IF
       END DO
     END DO
!------------------------------------------------------------------------------
   END SUBROUTINE StoreFactors
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE CheckCoordinateSystem(Coordinates)
!------------------------------------------------------------------------------
     INTEGER::  Coordinates
!------------------------------------------------------------------------------
     CHARACTER(:), ALLOCATABLE :: eq
!------------------------------------------------------------------------------
     eq = GetString( GetSimulation(), 'Coordinate System' )
     SELECT CASE(eq)
     CASE('cartesian','cartesian 2d','cartesian 3d')
       Coordinates = Cartesian
     CASE('axi symmetric')
       Coordinates = AxisSymmetric
     CASE('cylindric symmetric')
       Coordinates = CylindricSymmetric
     CASE DEFAULT
       CALL Error( Caller, &
         'Unknown Global Coordinate System for Viewfactor computation ')
       CALL Error( Caller, TRIM(eq) )
       CALL Fatal( Caller, &
         'Only Cartesian 3D or Axi/Cylindrical Symmetric coordinates allowed. Aborting' )
     END SELECT
!------------------------------------------------------------------------------
   END SUBROUTINE CheckCoordinateSystem
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
! Provide useful information on the boundary-to-boundary view factors that is
! obtained as the area-weigted average of elemental view factor sums.
! In case of radiators provide summed up radiator-to-boundary factors.
!------------------------------------------------------------------------------
   SUBROUTINE ViewFactorsLumping()
!------------------------------------------------------------------------------
     INTEGER :: i,j,m,MaxRadBC,bc_id,NoRows
     INTEGER, ALLOCATABLE :: BCNumbering(:), VFPerm(:)
     REAL(KIND=dp), ALLOCATABLE :: LumpedVF(:,:), LumpedAreas(:)
!------------------------------------------------------------------------------

     ALLOCATE(BCNumbering(Model % NumberOfBCs),VFPerm(N))
     BCNumbering = 0
     VFPerm = 0

     DO i=1,N
       Element => RadElements(i)
       bc_id = GetBCId( Element )
       IF(bc_id < 0 .OR. bc_id > Model % NumberOfBCs) THEN
         CALL Warn(Caller,'BC index out of bounds: '//I2S(bc_id))
         CYCLE
       END IF
       BCNumbering(bc_id) = BCNumbering(bc_id) + 1
       VFPerm(i) = bc_id
     END DO

     j = 0
     DO i=1,Model % NumberOfBCs
       m = BCNumbering(i)
       IF(m>0) THEN
         j = j+1
         BCNumbering(i) = j
         CALL Info(Caller,'BC '//I2S(i)//' with '//I2S(m)//' elems perm: '//I2S(j))
       END IF
     END DO
     MaxRadBC = j

     DO i=1,N
       VFPerm(i) = BCNumbering(VFPerm(i))
     END DO

     IF(DoRadiators) THEN
       CALL Info(Caller,'Printing lumped information on radiator factors')
       NoRows = NofRadiators
       ALLOCATE(LumpedVF(NoRows,MaxRadBC))
       LumpedVF = 0.0_dp

       DO i=1,NoRows
         DO j=1,N
           IF( VFPerm(j) > 0) THEN
             LumpedVF(i,VFPerm(j)) = LumpedVF(i,VFPerm(j)) + Factors(j,i)
           END IF
         END DO
       END DO
       CALL Info(Caller,'Lumped Radiator Matrix:')
     ELSE
       CALL Info(Caller,'Printing lumped information of view factors')
       NoRows = MaxRadBC
       ALLOCATE(LumpedVF(MaxRadBC,MaxRadBC),LumpedAreas(MaxRadBC))
       LumpedVF = 0.0_dp
       LumpedAreas = 0.0_dp

       DO i=1,N
         IF(VFPerm(i) > 0) THEN
           LumpedAreas(VFPerm(i)) = LumpedAreas(VFPerm(i)) + Areas(i)
         END IF
       END DO

       CALL Info(Caller,'Lumped areas:')
       WRITE(Message,*) LumpedAreas(:)
       CALL Info(Caller, Message )

       DO i=FirstRow,LastRow
         DO j=1,N
           IF( VFPerm(i) > 0 .AND. VFPerm(j) > 0) THEN
             LumpedVF(VFPerm(i),VFPerm(j)) = LumpedVF(VFPerm(i),VFPerm(j)) + Areas(i) * Factors(j,i)
           END IF
         END DO
       END DO
       IF( nProcs > 1 ) THEN
         BLOCK
           REAL(KIND=dp) :: Tmp(MaxRadBC,MaxRadBC)
           Tmp = LumpedVF
           CALL MPI_Allreduce( Tmp, LumpedVF, MaxRadBC**2, MPI_DOUBLE_PRECISION, MPI_SUM, vf_comm, mpiErr )
         END BLOCK
       END IF

       DO i=1,MaxRadBC
         DO j=1,MaxRadBC
           LumpedVF(i,j) = LumpedVF(i,j) / LumpedAreas(i)
         END DO
       END DO
       CALL Info(Caller,'Lumped View Factor Matrix:')
     END IF

     DO i=1,NoRows
       WRITE(Message,*) LumpedVF(i,:)
       CALL Info(Caller, Message )
     END DO
!------------------------------------------------------------------------------
   END SUBROUTINE ViewFactorsLumping
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> View factors are normalized in order to improve the numerical accuracy. With
!> normalization it is ensured that all boundary elements see exactly half
!> space.
!------------------------------------------------------------------------------
   SUBROUTINE NormalizeFactors( Model, DoRadiators, N, Factors, RadiationOpen )
     IMPLICIT NONE
!------------------------------------------------------------------------------
     TYPE(Model_t) :: Model
     INTEGER :: N
     REAL(KIND=dp), CONTIGUOUS :: Factors(:,FirstRow:)
     LOGICAL :: DoRadiators, RadiationOpen
!------------------------------------------------------------------------------
     INTEGER :: itmax,it,i,j
     REAL(KIND=dp), ALLOCATABLE :: RHS(:),SOL(:),FS(:),Y(:)
     REAL(KIND=dp) :: cum,s
     REAL(KIND=dp), PARAMETER :: eps=EPSILON(1._dp)
!------------------------------------------------------------------------------

     IF( RadiationOpen ) THEN
       CALL Info( Caller,'Symmetrizing Factors... ')
     ELSE
       CALL Info( Caller,'Normalizing Factors...')
     END IF

     IF ( DoRadiators ) THEN
       IF( .NOT. RadiationOpen ) THEN
!$omp parallel do private(s,i,j)
         DO i=FirstRow,LastRow
           s = 0.0_dp
           DO j=1,n
             s = s + Factors(j,i)
           END DO

           DO j=1,n
             Factors(j,i) = Factors(j,i) / s
           END DO
         END DO
!$omp end parallel do
       END IF
       RETURN
     END IF

     itmax = 20
     it = 0
     cum = 0.0_dp

!------------------------------------------------------------------------------
!    First force the matrix (before dividing by area) to be symmetric
!------------------------------------------------------------------------------

     CALL SymmetrizeFactors( n, Factors )

!------------------------------------------------------------------------------
!    Next we solve the equation DFD = A by Newton iteration (this is a very
!    well behaved equation (symmetric, diagonal dominant), no need for any
!    tricks...)
!------------------------------------------------------------------------------
     IF(.NOT. RadiationOpen ) THEN

       ALLOCATE( RHS(n),SOL(n),FS(n),Y(n),STAT=istat )
       IF ( istat /= 0 ) THEN
         CALL Fatal( Caller,'Memory allocation error in NormalizeFactors for RHS etc.' )
       END IF

       SOL = 1.0_dp
       cum = 1.0_dp

       DO it=1,itmax
         CALL FactorsMatVec( n,Factors,SOL,FS )
         RHS = Areas(1:n) - SOL*FS

         cum = SUM( RHS*RHS/Areas(1:n) ) / n

         WRITE (Message,'(A,ES12.3)') &
             'Normalization iteration '//I2S(it)//': ',cum;
         CALL Info( Caller,Message, Level=3 );

         IF ( cum <= eps ) EXIT

!------------------------------------------------------------------------------
!    The Jacobian J = diag(S)F + diag(FS) is not symmetric. With dS = diag(S)y
!    solve instead J diag(S) y = RHS, where J diag(S) = diag(S)Fdiag(S) +
!    diag(S*(FS)) is symmetric and diagonally dominant, i.e. suitable for CG.
!    CG only needs products with it, so it is never formed: it would take as
!    much memory as the factors themselves.
!------------------------------------------------------------------------------
         CALL NewtonStepCG( n,Factors,SOL,FS,RHS,Y )
         SOL = SOL + SOL*Y
       END DO

!------------------------------------------------------------------------------
!    Normalize the factors and (re)divide by areas
!------------------------------------------------------------------------------
!$omp parallel do private(i,j)
       DO i=FirstRow,LastRow
         DO j=1,N
           Factors(j,i) = Factors(j,i)*SOL(i)*SOL(j)/Areas(i)
         END DO
       END DO
!$omp end parallel do
       DEALLOCATE( SOL,RHS,FS,Y )
     ELSE
!$omp parallel do private(i,j)
       DO i=FirstRow,LastRow
         DO j=1,N
           Factors(j,i) = Factors(j,i)/Areas(i)
         END DO
       END DO
!$omp end parallel do
     END IF
!------------------------------------------------------------------------------
   END SUBROUTINE NormalizeFactors
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Multiply the factors by area, and average with the transpose. In parallel the
!> tasks go through all the pairs of tasks, exchanging the blocks they need.
!------------------------------------------------------------------------------
   SUBROUTINE SymmetrizeFactors( n, F )
!------------------------------------------------------------------------------
     INTEGER :: n
     REAL(KIND=dp), CONTIGUOUS :: F(:,FirstRow:)
!------------------------------------------------------------------------------
     REAL(KIND=dp), ALLOCATABLE :: SendBuf(:,:), RecvBuf(:,:)
     REAL(KIND=dp) :: s
     INTEGER :: i, j, step, other, first, last
!------------------------------------------------------------------------------
     DO step=0,nProcs-1
       ! The same pairs come up in both of the tasks
       other = MODULO( step-myRank, nProcs )

       IF( other == myRank ) THEN
!$omp parallel do private(s,i,j) schedule(dynamic,10)
         DO i=FirstRow,LastRow
           DO j=i,LastRow
             s = Average( Areas(i) * F(j,i), Areas(j) * F(i,j) )
             F(j,i) = s
             F(i,j) = s
           END DO
         END DO
!$omp end parallel do
         CYCLE
       END IF

       CALL ViewFactorRows( n, other, nProcs, first, last )
       ALLOCATE( SendBuf(first:last,FirstRow:LastRow), RecvBuf(FirstRow:LastRow,first:last), STAT=istat )
       IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error in SymmetrizeFactors')
       SendBuf = F(first:last,FirstRow:LastRow)
       CALL SendReceive( SendBuf, SIZE(SendBuf,KIND=8), other, RecvBuf, SIZE(RecvBuf,KIND=8), other )
!$omp parallel do private(i,j)
       DO i=FirstRow,LastRow
         DO j=first,last
           F(j,i) = Average( Areas(i) * F(j,i), Areas(j) * RecvBuf(i,j) )
         END DO
       END DO
!$omp end parallel do
       DEALLOCATE( SendBuf, RecvBuf )
     END DO
!------------------------------------------------------------------------------
   END SUBROUTINE SymmetrizeFactors
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Average of the finite ones of the two values
!------------------------------------------------------------------------------
   PURE FUNCTION Average( si, sj ) RESULT( s )
!------------------------------------------------------------------------------
     REAL(KIND=dp), INTENT(IN) :: si, sj
     REAL(KIND=dp) :: s
!------------------------------------------------------------------------------
     LOGICAL :: li, lj
!------------------------------------------------------------------------------
     li = (ABS(si) < HUGE(si))
     lj = (ABS(sj) < HUGE(sj))

     IF(li .AND. lj) THEN
       s = (si+sj)/2.0
     ELSE IF(li) THEN
       s = si
     ELSE IF(lj) THEN
       s = sj
     ELSE
       s = 0.0
     END IF
!------------------------------------------------------------------------------
   END FUNCTION Average
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The dof indexes belong to the element this one was copied from.
!------------------------------------------------------------------------------
   SUBROUTINE ForgetDofIndexes( Element )
!------------------------------------------------------------------------------
     TYPE(Element_t) :: Element
!------------------------------------------------------------------------------
     Element % EdgeIndexes   => NULL()
     Element % FaceIndexes   => NULL()
     Element % BubbleIndexes => NULL()
     Element % DGIndexes     => NULL()
!------------------------------------------------------------------------------
   END SUBROUTINE ForgetDofIndexes
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE SwapElements( Elements, i, j )
!------------------------------------------------------------------------------
     TYPE(Element_t) :: Elements(:)
     INTEGER :: i,j
!------------------------------------------------------------------------------
     TYPE(Element_t) :: Tmp
!------------------------------------------------------------------------------
     IF ( i == j ) RETURN
     Tmp = Elements(i)
     Elements(i) = Elements(j)
     Elements(j) = Tmp
!------------------------------------------------------------------------------
   END SUBROUTINE SwapElements
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> A mesh with the given elements, and with node coordinates and node indexes
!> of its own, such that these may be modified. All else is shared.
!------------------------------------------------------------------------------
   FUNCTION CopyMesh( Mesh, Elements, nBulk, nBoundary ) RESULT( NewMesh )
!------------------------------------------------------------------------------
     TYPE(Mesh_t) :: Mesh
     TYPE(Element_t) :: Elements(:)
     INTEGER :: nBulk, nBoundary
     TYPE(Mesh_t), POINTER :: NewMesh
!------------------------------------------------------------------------------
     INTEGER :: i,n
!------------------------------------------------------------------------------
     NewMesh => AllocateMesh()
     NewMesh % Name = Mesh % Name
     NewMesh % MeshDim = Mesh % MeshDim
     NewMesh % MaxElementNodes = Mesh % MaxElementNodes
     NewMesh % MaxElementDOFs  = Mesh % MaxElementDOFs

     NewMesh % NumberOfNodes = Mesh % NumberOfNodes
     NewMesh % NumberOfBulkElements = nBulk
     NewMesh % NumberOfBoundaryElements = nBoundary

     CALL CopyNodes( NewMesh, Mesh % Nodes )

     ALLOCATE( NewMesh % Elements(nBulk+nBoundary), STAT=istat )
     IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for mesh copy')
     DO i=1,nBulk+nBoundary
       NewMesh % Elements(i) = Elements(i)
       n = Elements(i) % TYPE % NumberOfNodes
       ALLOCATE( NewMesh % Elements(i) % NodeIndexes(n) )
       NewMesh % Elements(i) % NodeIndexes = Elements(i) % NodeIndexes(1:n)
       CALL ForgetDofIndexes( NewMesh % Elements(i) )
     END DO
!------------------------------------------------------------------------------
   END FUNCTION CopyMesh
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Give the mesh its own copy of the nodes. The node arrays may be longer than
!> the number of nodes, if there are bubble dofs.
!------------------------------------------------------------------------------
   SUBROUTINE CopyNodes( Mesh, Nodes )
!------------------------------------------------------------------------------
     TYPE(Mesh_t) :: Mesh
     TYPE(Nodes_t) :: Nodes
!------------------------------------------------------------------------------
     INTEGER :: n
!------------------------------------------------------------------------------
     n = Mesh % NumberOfNodes
     ALLOCATE( Mesh % Nodes % x(n), Mesh % Nodes % y(n), Mesh % Nodes % z(n), STAT=istat )
     IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for mesh nodes')
     Mesh % Nodes % x = Nodes % x(1:n)
     Mesh % Nodes % y = Nodes % y(1:n)
     Mesh % Nodes % z = Nodes % z(1:n)
!------------------------------------------------------------------------------
   END SUBROUTINE CopyNodes
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> A copy of the whole mesh to be mirrored, the parents of the boundary
!> elements being those in the copy.
!------------------------------------------------------------------------------
   FUNCTION CopyMeshForMirroring( Mesh ) RESULT( NewMesh )
!------------------------------------------------------------------------------
     TYPE(Mesh_t) :: Mesh
     TYPE(Mesh_t), POINTER :: NewMesh
!------------------------------------------------------------------------------
     TYPE(BoundaryInfo_t), POINTER :: BInfo
     INTEGER :: i,nb
!------------------------------------------------------------------------------
     nb = Mesh % NumberOfBulkElements
     NewMesh => CopyMesh( Mesh, Mesh % Elements, nb, Mesh % NumberOfBoundaryElements )

     DO i=nb+1,nb+Mesh % NumberOfBoundaryElements
       ALLOCATE( BInfo )
       IF ( ASSOCIATED(Mesh % Elements(i) % BoundaryInfo) ) THEN
         BInfo = Mesh % Elements(i) % BoundaryInfo
         BInfo % RadiationFactors => NULL()
         IF ( ASSOCIATED(BInfo % Left) ) &
             BInfo % Left => NewMesh % Elements(BInfo % Left % ElementIndex)
         IF ( ASSOCIATED(BInfo % Right) ) &
             BInfo % Right => NewMesh % Elements(BInfo % Right % ElementIndex)
       END IF
       NewMesh % Elements(i) % BoundaryInfo => BInfo
     END DO
!------------------------------------------------------------------------------
   END FUNCTION CopyMeshForMirroring
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE MirrorMesh(Mesh,c,Plane,NoDoubles)
!------------------------------------------------------------------------------
     IMPLICIT NONE

!------------------------------------------------------------------------------
     TYPE(Mesh_t) :: Mesh
     INTEGER :: c
     REAL(KIND=dp) :: Plane
     LOGICAL :: NoDoubles
!------------------------------------------------------------------------------
     TYPE(Element_t), POINTER :: el(:)
     INTEGER :: i,j,ne, nd, nn, nb, nv, ns, nd2
     REAL(KIND=dp), POINTER :: ox(:), oy(:), oz(:)
     INTEGER, ALLOCATABLE :: SymPerm(:)
     LOGICAL, ALLOCATABLE :: SymNode(:)
     REAL(KIND=dp) :: Eps
!------------------------------------------------------------------------------

     nv  = Mesh % NumberOfBulkElements
     nb  = Mesh % NumberOfBoundaryElements
     ne  = nb+nv

     nd = Mesh % NumberOfNodes
     ox => Mesh % Nodes % x
     oy => Mesh % Nodes % y
     oz => Mesh % Nodes % z

     CALL Info('MirrorMesh','Mirroring mesh aroud axsis: '//I2S(c),Level=12)

     ! Mirroring is easier when we don't need to eliminate the double nodes at the symmetry axis.
     ! However, if we don't eliminate them, the shadow mesh inverstigation fails to recognize
     ! continuity of elements over symmetry axis as they do not share any node.
     ! Hence this flag could save some resources.
     !---------------------------------------------------------------------------------------
     IF(NoDoubles) THEN
       ALLOCATE(SymNode(nd),SymPerm(nd))
       SymNode = .FALSE.
       Eps = 1.0d-8
       SELECT CASE(c)
       CASE(1,2)
         SymNode = ( ABS( ox(1:nd) - Plane) < eps )
       CASE(3,4)
         SymNode = ( ABS( oy(1:nd) - Plane) < eps )
       CASE(5,6)
         SymNode = ( ABS( oz(1:nd) - Plane) < eps )
       END SELECT

       ns = COUNT(SymNode)
       nd2 = nd - ns

       j = nd
       DO i=1,nd
         IF(SymNode(i)) THEN
           SymPerm(i) = i
         ELSE
           j = j+1
           SymPerm(i) = j
         END IF
       END DO

       CALL Info(Caller,'Number of symmetry nodes to eliminate: '//I2S(ns))
     ELSE
       nd2 = nd
     END IF

     ALLOCATE(Mesh % Nodes % x(nd+nd2), Mesh % Nodes % y(nd+nd2), Mesh % Nodes % z(nd+nd2), STAT=istat )
     IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation for MirroMesh nodes.')


     DO i=1,nd
       Mesh % Nodes % x(i) = ox(i)
       Mesh % Nodes % y(i) = oy(i)
       Mesh % Nodes % z(i) = oz(i)

       IF(NoDoubles) THEN
         j = SymPerm(i)
         IF(j==i) CYCLE
       ELSE
         j = i+nd
       END IF

       SELECT CASE(c)
       CASE(1,2)
         Mesh % Nodes % x(j) = 2*Plane - ox(i)
         Mesh % Nodes % y(j) = oy(i)
         Mesh % Nodes % z(j) = oz(i)
       CASE(3,4)
         Mesh % Nodes % x(j) = ox(i)
         Mesh % Nodes % y(j) = 2*Plane - oy(i)
         Mesh % Nodes % z(j) = oz(i)
       CASE(5,6)
         Mesh % Nodes % x(j) = ox(i)
         Mesh % Nodes % y(j) = oy(i)
         Mesh % Nodes % z(j) = 2*Plane - oz(i)
       END SELECT
     END DO

     el => Mesh % Elements
     ALLOCATE(Mesh % Elements(2*ne), STAT=istat)
     IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation for MirroMesh elements.')

     DO i=1,nv
       Mesh % Elements(i)    = el(i)
       Mesh % Elements(i+nv) = el(i)
       nn = el(i) % Type % NumberOfNodes
       ALLOCATE(Mesh % Elements(i+nv) % NodeIndexes(nn),STAT=istat)
       IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation for MirroMesh node indexes.')

       IF(NoDoubles) THEN
         Mesh % Elements(i+nv) % NodeIndexes = SymPerm(el(i) % NodeIndexes)
       ELSE
         Mesh % Elements(i+nv) % NodeIndexes = el(i) % NodeIndexes+nd
       END IF
       Mesh % Elements(i+nv) % ElementIndex = i+nv
       CALL ForgetDofIndexes( Mesh % Elements(i+nv) )
     END DO

     DO i=nv+1,ne
       j = i+nv
       Mesh % Elements(j)    = el(i)
       Mesh % Elements(j+nb) = el(i)
       nn = el(i) % TYPE % NumberOfNodes

       ALLOCATE(Mesh % Elements(j+nb) % NodeIndexes(nn),STAT=istat)
       IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation for MirroMesh NodeIndexes.')
       IF(NoDoubles) THEN
         Mesh % Elements(j+nb) % NodeIndexes = SymPerm(el(i) % NodeIndexes)
       ELSE
         Mesh % Elements(j+nb) % NodeIndexes = el(i) % NodeIndexes+nd
       END IF

       CALL ForgetDofIndexes( Mesh % Elements(j+nb) )

       ALLOCATE(Mesh % Elements(j) % BoundaryInfo)
       Mesh % Elements(j) % BoundaryInfo    = el(i) % BoundaryInfo

       ALLOCATE(Mesh % Elements(j+nb) % BoundaryInfo)
       Mesh % Elements(j+nb) % BoundaryInfo = el(i) % BoundaryInfo

       IF(ASSOCIATED(Mesh % Elements(j) % BoundaryInfo % Left)) THEN
         Mesh % Elements(j+nb) % BoundaryInfo % Left => &
             Mesh % Elements(el(i) % BoundaryInfo % Left % ElementIndex+nv)
         Mesh % Elements(j) % BoundaryInfo % Left => &
             Mesh % Elements(el(i) % BoundaryInfo % Left % ElementIndex)
       END IF

       IF(ASSOCIATED(Mesh % Elements(j) % BoundaryInfo % Right)) THEN
         Mesh % Elements(j+nb) % BoundaryInfo % Right => &
             Mesh % Elements(el(i) % BoundaryInfo % Right % ElementIndex+nv)
         Mesh % Elements(j) % BoundaryInfo % Right => &
             Mesh % Elements(el(i) % BoundaryInfo % Right % ElementIndex)
       END IF
     END DO

     DO i=nv+1,ne
       DEALLOCATE(el(i) % BoundaryInfo)
     END DO
     DEALLOCATE(el,ox,oy,oz)

     Mesh % NumberOfNodes = nd + nd2
     Mesh % NumberOfBulkElements = 2*Mesh % NumberOfBulkElements
     Mesh % NumberOfBoundaryElements = 2*Mesh % NumberOfBoundaryElements
!------------------------------------------------------------------------------
   END SUBROUTINE MirrorMesh
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Position of the i:th possible symmetry plane (x min, x max, y min, ...), if given.
!------------------------------------------------------------------------------
   FUNCTION SymmetryPlane(i,Plane) RESULT(Found)
!------------------------------------------------------------------------------
     INTEGER :: i
     REAL(KIND=dp) :: Plane
     LOGICAL :: Found
!------------------------------------------------------------------------------
     LOGICAL :: GotIt
!------------------------------------------------------------------------------
     ! Note that Plane is zero if only "Viewfactor Symmetry x|y|z" is given.
     SELECT CASE(i)
     CASE(1)
       Plane = GetCReal( Params, 'Viewfactor Symmetry x min', Found );
       IF(.NOT. Found ) Found = ListGetLogical( Params, 'Viewfactor Symmetry x', GotIt );
     CASE(2)
       Plane = GetCReal( Params, 'Viewfactor Symmetry x max', Found );
     CASE(3)
       Plane = GetCReal( Params, 'Viewfactor Symmetry y min', Found );
       IF(.NOT. Found ) Found = ListGetLogical( Params, 'Viewfactor Symmetry y', GotIt );
     CASE(4)
       Plane = GetCReal( Params, 'Viewfactor Symmetry y max', Found );
     CASE(5)
       Plane = GetCReal( Params, 'Viewfactor Symmetry z min', Found );
       IF(.NOT. Found ) Found = ListGetLogical( Params, 'Viewfactor Symmetry z', GotIt );
     CASE(6)
       Plane = GetCReal( Params, 'Viewfactor Symmetry z max', Found );
     END SELECT
!------------------------------------------------------------------------------
   END FUNCTION SymmetryPlane
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE SymmetryDuplication(Mesh,NSymmetry)
!------------------------------------------------------------------------------
     TYPE(Mesh_t) :: Mesh
     INTEGER, OPTIONAL :: NSymmetry
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: Plane
     INTEGER :: i
     LOGICAL :: Found, GotIt, NoDoubles
!------------------------------------------------------------------------------
     IF(PRESENT(NSymmetry)) Nsymmetry = 0

     DO i=1,6
       Found = SymmetryPlane( i, Plane )
       IF(.NOT. Found ) CYCLE

       NoDoubles = ListGetLogical( Params,'Viewfactor Symmetry Eliminate Nodes', GotIt )

       CALL Info(Caller,'Duplicating mesh in coordinate direction: '//I2S((i+1)/2))
       IF(PRESENT(NSymmetry)) NSymmetry = NSymmetry + 1

       CALL MirrorMesh(Mesh, i, Plane, NoDoubles )
     END DO
!------------------------------------------------------------------------------
   END SUBROUTINE SymmetryDuplication
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE SymmetryReduction(n)
!------------------------------------------------------------------------------
!    Add the factors to the mirror images. The rows are those of the original
!    elements only.
!------------------------------------------------------------------------------
     INTEGER :: n
!------------------------------------------------------------------------------
     REAL(KIND=dp), ALLOCATABLE :: Reduced(:,:)
     REAL(KIND=dp) :: Plane
     INTEGER :: i,j,l
!------------------------------------------------------------------------------
     IF( NSymmetry == 0 ) RETURN

     DO l=6,1,-1
       IF(.NOT. SymmetryPlane( l, Plane )) CYCLE
       CALL Info(Caller,'Symmetry reduction in coordinate direction: '//I2S((l+1)/2))

       n = n/2
       DO i=FirstRow,LastRow
         DO j=1,n
           Factors(j,i) = Factors(j,i) + Factors(j+n,i)
         END DO
       END DO
     END DO

     ALLOCATE( Reduced(n,FirstRow:LastRow), STAT=istat )
     IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error in SymmetryReduction')
     Reduced = Factors(1:n,FirstRow:LastRow)
     CALL MOVE_ALLOC( Reduced, Factors )
!------------------------------------------------------------------------------
   END SUBROUTINE SymmetryReduction
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   FUNCTION DirectedNormalVector(Element, Nrm) RESULT(dir)
!------------------------------------------------------------------------------
     TYPE(Element_t) :: Element
     REAL(KIND=dp) :: Nrm(3), dir
!------------------------------------------------------------------------------
     ! normal direction
     !-----------------
     REAL(KIND=dp) :: Normal_in, Nrm2(3), r1(3), r2(3)
     LOGICAL :: Lrad, Rrad
     INTEGER :: Lnode,Rnode,Lbody,Rbody,RadBody,Inode,BCId,Lid,Rid
     LOGICAL :: GotIt

     TYPE(ValueList_t), POINTER :: BC
!------------------------------------------------------------------------------
     CALL GetParentInfo(Element % BoundaryInfo % Left,  Element, Lbody, Lnode, Lrad)
     CALL GetParentInfo(Element % BoundaryInfo % Right, Element, Rbody, Rnode, Rrad)

     BC => GetBC( Element )

     ! Surface meshes without parent elements (e.g. an independent radiation mesh):
     ! the normal given by the node ordering points to the radiating side.
     IF( Lnode <= 0 .AND. Rnode <= 0 ) THEN
       dir = 1.0_dp
       IF( GetLogical( BC,'Radiation Normal Flip',GotIt ) ) dir = -1.0_dp
       RETURN
     END IF

     RadBody = GetInteger( BC, 'Radiation Target Body',GotIt )
     IF ( .NOT. GotIt ) RadBody = GetInteger( BC, 'Normal Target Body',GotIt )

     IF ( .NOT. Gotit ) THEN
       IF ( Lrad .AND. Rrad ) THEN
         WRITE(Message,'(A,I3,I3,A,I3,A,I5)') 'Bodies:',Rbody,Lbody,' BC:', &
                          GetBCId( Element ),' Ind:',i
         CALL Info(Caller,Message)
         CALL Fatal(Caller,'"Radiative Body" defined on both sides!')
       ELSE IF (Lrad) THEN
         RadBody = Rbody
       ELSE IF (Rrad) THEN
         RadBody = Lbody
       ELSE
         RadBody = 0
         CALL Info( Caller,"Radiation flux target on a boundary should be defined. " &
              // "Taking a meshed body as a default.", Level = 20)
       END IF
     END IF

     IF ( RadBody < 0 ) RadBody = 0
     IF ( RadBody>0 .AND. (RadBody /= Rbody .AND. RadBody /= Lbody) ) THEN
       BcId = GetBCId( Element )
       Message = 'BC: '//I2S(BCId)//', Target: '//I2S(RadBody)//', Left: '//I2S(Lbody)//', Right: '//I2S(Rbody)
       CALL Error( Caller, Message )
       Lid = 0; Rid = 0
       IF( ASSOCIATED( Element % BoundaryInfo % Left ) ) THEN
         Lid = Element % BoundaryInfo % Left % ElementIndex
       END IF
       IF( ASSOCIATED( Element % BoundaryInfo % Right ) ) THEN
         Rid = Element % BoundaryInfo % Right % ElementIndex
       END IF
       CALL Error( Caller, 'Element: '//I2S(Element % ElementIndex)//&
           ', Parent Elements: '//I2S(Lid)//', '//I2S(Rid) )
       CALL Fatal( Caller, 'Inconsistent direction information (Radiation Target Body)' )
     END IF

     IF ( Lnode<=0 .OR. (RadBody>0 .AND. RadBody==Rbody) ) THEN
       Inode = Lnode
       Lnode = Rnode
       Rnode = Inode
     END IF
     Normal_in = -1.0
     IF ( RadBody <= 0 ) Normal_in = 1.0

     ! All the above complicated stuff has been done to provide a "Lnode" that is in the body where
     ! we are radiating to. However, if we have mesh deformation it is more reliable to use the
     ! body that is radiating as it probably more rigid. So here we do the swap.
     IF(Lnode > 0 .AND. Rnode > 0 ) THEN
       Lnode = Rnode
       Normal_in = -Normal_in
     END IF

     ! The center of the boundary element
     r1(1) = SUM(ElementNodes % x)/k
     r1(2) = SUM(ElementNodes % y)/k
     r1(3) = SUM(ElementNodes % z)/k

     ! A presentative node of the radiation body
     r2(1) = Mesh % Nodes % x(Lnode)
     r2(2) = Mesh % Nodes % y(Lnode)
     r2(3) = Mesh % Nodes % z(Lnode)

     ! Direction to test the normal
     Nrm2 = r1 - r2
     dir = Normal_in*SUM(Nrm*Nrm2)
!------------------------------------------------------------------------------
   END FUNCTION DirectedNormalVector
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   FUNCTION CheckShadowMeshGiven() RESULT(RT_Mesh)
!------------------------------------------------------------------------------
     TYPE(Mesh_t), POINTER :: RT_Mesh
!------------------------------------------------------------------------------
     INTEGER :: i,j,i0
     TYPE(Mesh_t), POINTER :: SaveMesh
     LOGICAL :: UseShadowMesh, BoundaryOnly
     CHARACTER(256) :: ShadowMeshName
!------------------------------------------------------------------------------
     RT_Mesh => Null()

     ShadowMeshName = GetString( Params, 'Viewfactor Surface Shadow Mesh',  UseShadowMesh )
     IF ( UseShadowMesh ) THEN
       ! Surface mesh from disk, the "bodyid" for radiation surfaces should match some
       ! (any) of the radiation boundary condition(!) numbers. Otherwise self contained.
       ! -------------------------------------------------------------------------------
       RT_Mesh => LoadShadowMesh(ShadowMeshName)
       j = 0
       DO i=1,RT_Mesh % NumberOfBulkElements
         IF ( RadiationBC(RT_Mesh % Elements(i) % BodyId) ) THEN
           j=j+1
           CALL SwapElements( RT_Mesh % Elements, i, j )
         END IF
       END DO
       RT_Mesh % NumberOfBulkElements = j
     ELSE
       ShadowMeshName = GetString( Params, 'Viewfactor Volume Shadow Mesh',  UseShadowMesh )
       ! This may be a coarser version of the primary mesh, if feasible. Only boundaries
       ! are loaded.
       ! -------------------------------------------------------------------------------
       IF ( UseShadowMesh ) THEN
         BoundaryOnly = .NOT. DoMapping
         ! Load as non-distributed (1,0) so every MPI rank gets the complete
         ! shadow mesh independently — all ranks need it for ray testing.
         RT_Mesh => LoadMesh2( Model, "./", ShadowMeshName, BoundaryOnly, 1, 0 )

         ! For the shading mesh we will do rigid mesh mapping also if we use internal mapping
         ! since for this coarse mesh the mapping has not been performed.
         IF( DoMapping .OR. GetLogical( Model % Simulation,'Internal Rigid Mesh Mapping', Found ) ) THEN
           SaveMesh => Model % Mesh
           Model % Mesh => RT_Mesh
           CALL RigidMeshMapping( Model, RT_Mesh, .TRUE. )
           Model % Mesh => SaveMesh
         END IF

         CALL SymmetryDuplication(RT_Mesh)

         i0 = RT_Mesh % NumberOfBulkElements
         j = 0
         DO i=1,RT_Mesh % NumberOfBoundaryElements
           IF ( RadiationBC(RT_Mesh % Elements(i0+i) % BoundaryInfo % Constraint) ) THEN
             j=j+1
             CALL SwapElements( RT_Mesh % Elements, i0+i, j )
           END IF
         END DO
         RT_Mesh % NumberOfBulkElements = j
       END IF
     END IF
!------------------------------------------------------------------------------
   END FUNCTION CheckShadowMeshGiven
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE FindInitialMinMax(Ni,N,Factors,RadiationOpen)
!------------------------------------------------------------------------------
     INTEGER :: ni,n
     LOGICAL :: RadiationOpen
     REAL(KIND=dp) :: Factors(:,FirstRow:)
!------------------------------------------------------------------------------
     INTEGER :: nprob, i,j,k, nbad, kbad
     REAL(KIND=dp) :: RowSum(Ni)
     REAL(KIND=dp) :: s, Fmin, Fmax, Fave, RowTol, dev, devmax, sbad
     REAL(KIND=dp), ALLOCATABLE :: VF_cohorts(:)
     LOGICAL :: Closed, GotIt
!------------------------------------------------------------------------------
     ! In a closed enclosure every raw row sum is 1 up to the integration
     ! error, and the normalization that follows hides that error completely:
     ! a heat balance computed from the normalized factors closes whatever
     ! the raw ones were.  So this is the one place where it can be seen.
     Closed = .NOT. ( RadiationOpen .OR. DoRadiators )
     RowTol = GetConstReal( Params, 'Viewfactor Row Sum Tolerance', GotIt )
     IF ( .NOT. GotIt ) RowTol = 0.025_dp
     nbad = 0; kbad = 0; devmax = -1.0_dp; sbad = 0.0_dp

     nprob = 0
     Fave = 0.0_dp
     ALLOCATE(VF_cohorts(100))
     VF_cohorts = 0

     DO i=FirstRow,LastRow
       s = 0.0_dp
       DO j=1,N
         IF(Factors(j,i) < MinFactor) Factors(j,i) = 0.0d0
         s = s + Factors(j,i)
       END DO
       RowSum(i) = s
     END DO
     CALL GatherRows( RowSum )

     k = 0
     DO i=1,Ni
       s = RowSum(i)

       IF( .NOT. RadiationOpen .AND. s < 0.5 ) nprob = nprob + 1

       dev = ABS(s-1.0_dp)
       IF( dev > RowTol ) nbad = nbad + 1
       IF( dev > devmax ) THEN
         devmax = dev; kbad = i; sbad = s
       END IF

       IF(i == 1) THEN
         Fmin = s
         Fmax = s
         k = 1
       ELSE
         IF(s < Fmin) THEN
           Fmin = s
           k = i
         END IF
         FMax = MAX( FMax,s )
       END IF

       j = CEILING(100*s)
       j = MIN(100,MAX(1,j))
       VF_cohorts(j) = VF_cohorts(j) + 1

       Fave = Fave + s
     END DO
     Fave = Fave / Ni

     CALL Info( Caller, ' ', Level=3 )
     CALL info( Caller, 'Viewfactors before manipulation: ', Level=3 )
     WRITE( Message,'(A,ES14.6)') 'Minimum row sum: ',Fmin
     CALL Info( Caller, Message )
     WRITE( Message,'(A,ES14.6)') 'Maximum row sum: ',Fmax
     CALL Info( Caller, Message )
     WRITE( Message,'(A,ES14.6)') 'Average row sum: ',Fave
     CALL Info( Caller, Message )
     IF(nprob>0) CALL info( Caller, 'Number of rowsums below 0.5 is: '&
         //I2S(nprob)//' (out of '//I2S(n)//')')

     IF( Closed .AND. RowTol > 0.0_dp .AND. nbad > 0 ) THEN
       WRITE( Message,'(I0,A,I0,A,ES9.2,A)') nbad,' of ',Ni, &
           ' raw row sums of the closed enclosure differ from 1 by more than ',RowTol, &
           ' ("Viewfactor Row Sum Tolerance")'
       IF( myRank == 0 ) THEN
         CALL Warn( Caller, Message )
         CALL Warn( Caller, 'The view factors are inaccurate there: normalization only hides it. ' // &
             'Facets close to each other compared to their size need finer subdivision, ' // &
             'see "Viewfactor Relative Area Tolerance".' )
       END IF
       CALL ReportRow( kbad, sbad, 'Largest deviation' )
     END IF

     IF( InfoActive(10) ) THEN
       ! Report on the most problematic element which has too small viewfactors.
       IF( Fmin < 0.5 .AND. .NOT. RadiationOpen .OR. InfoActive(20) ) THEN
         CALL ReportRow( k, Fmin, 'Minimum' )
       END IF

       DO i=1,100
         j = VF_cohorts(i)
         IF(j==0) CYCLE
         CALL Info(Caller,'VF percentile '//I2S(i-1)//'-'//I2S(i)//' count: '//I2S(j))
       END DO
     END IF
!------------------------------------------------------------------------------
   END SUBROUTINE FindInitialMinMax
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Where a row of the view factor matrix lives. RadElements still have the
!> numbering of Mesh here, the kernels are given a renumbered copy of them.
!------------------------------------------------------------------------------
   SUBROUTINE ReportRow( k, s, What )
!------------------------------------------------------------------------------
     INTEGER :: k
     REAL(KIND=dp) :: s
     CHARACTER(*) :: What
!------------------------------------------------------------------------------
     TYPE(Element_t), POINTER :: Element
     INTEGER, POINTER :: Ind(:)
     INTEGER :: Tag, nn
     REAL(KIND=dp) :: c(3)
!------------------------------------------------------------------------------
     IF ( k < 1 .OR. k > SIZE(RadElements) ) RETURN
     Element => RadElements(k)
     Ind => Element % NodeIndexes
     nn = SIZE(Ind)
     c(1) = SUM( Mesh % Nodes % x(Ind) ) / nn
     c(2) = SUM( Mesh % Nodes % y(Ind) ) / nn
     c(3) = SUM( Mesh % Nodes % z(Ind) ) / nn

     Tag = 0
     IF ( ASSOCIATED( Element % BoundaryInfo ) ) Tag = Element % BoundaryInfo % Constraint

     WRITE( Message,'(A,A,ES12.5,A,I0,A,I0,A,3ES12.4)') What,' row sum ',s, &
         ' at surface ',k,', boundary condition ',Tag,', centre ',c
     CALL Info( Caller, Message, Level=3 )
!------------------------------------------------------------------------------
   END SUBROUTINE ReportRow
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE FindNormalizedMinMax(Ni,N,Factors)
!------------------------------------------------------------------------------
     INTEGER :: Ni,N
     REAL(KIND=dP) :: Factors(:,FirstRow:)
!------------------------------------------------------------------------------
     INTEGER :: i
     REAL(KIND=dp) :: s, Fmin,Fmax,RowSum(Ni)
!------------------------------------------------------------------------------

     DO i=FirstRow,LastRow
       s = 0.0_dp
       DO j=1,n
         s = s + Factors(j,i)
       END DO
       RowSum(i) = s
     END DO
     CALL GatherRows( RowSum )

     Fmin = HUGE(Fmin); Fmax = 0
     DO i=1,Ni
       Fmin = MIN(Fmin,RowSum(i))
       Fmax = MAX(Fmax,RowSum(i))
     END DO

     CALL Info( Caller, ' ', Level=3 )
     CALL info( Caller, 'Viewfactors/Radiator factors after manipulation: ')
     WRITE( Message,'(A,ES12.3)') 'Minimum row sum: ',Fmin
     CALL Info( Caller, Message )
     WRITE( Message,'(A,ES12.3)') 'Maximum row sum: ',Fmax
     CALL Info( Caller, Message )
     IF( Fmax > 1.001d0 ) THEN
       IF( myRank == 0 ) CALL Warn(Caller,'Rowsum of view factors/radiator factors should not be larger than one!')
     END IF
     IF( Fmin < 0.999_dp ) THEN
       ! For open BCs the view factor sum may be much less than one, otherwise not.
       IF(.NOT. ListCheckPresentAnyBC( Model,'Radiation Boundary Open') ) THEN
         IF( myRank == 0 ) CALL Warn(Caller,'Rowsum of view factors should not be smaller than one!')
       END IF
     END IF
!------------------------------------------------------------------------------
   END SUBROUTINE FindNormalizedMinMax
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   FUNCTION ExtractSurfaces(Mesh,DoRadiators,RadElements,RadiationBC, &
      RadiationBody,RadiationOpen) RESULT(RadiationSurf)
!------------------------------------------------------------------------------
     TYPE(Mesh_t), POINTER :: Mesh
     LOGICAL :: RadiationOpen, DoRadiators
     TYPE(Element_t) :: RadElements(:)
     LOGICAL :: RadiationBC(:)
     INTEGER :: RadiationBody, RadiationSurf
!------------------------------------------------------------------------------
     TYPE(Element_t), POINTER :: Element
     INTEGER :: i,j,t
     LOGICAL :: Found
     TYPE(ValueList_t), POINTER :: BC
     CHARACTER(:), ALLOCATABLE :: str
!------------------------------------------------------------------------------
     RadiationSurf = 0
     RadiationOpen = .FALSE.
     DO i=1,Mesh % NumberOfBoundaryElements
       j = i + Mesh % NumberOfBulkElements
       Element => Mesh % Elements(j)
       IF ( GetElementFamily(Element) == 1 ) CYCLE

       BC => GetBC(Element)
       IF ( .NOT. ASSOCIATED( BC ) ) CYCLE

       IF ( DoRadiators ) THEN
         IF (GetLogical( BC, 'Radiator BC', Found )) THEN
           RadiationBC(GetBCId(Element)) = .TRUE.
           RadiationOpen = RadiationOpen .OR. GetLogical(BC,'Radiation Boundary Open', Found)
           RadiationSurf = RadiationSurf + 1
           RadElements(RadiationSurf) = Element
         END IF
       ELSE
         str = GetString( BC, 'Radiation', Found )
         IF ( Found .AND. str == 'diffuse gray' ) THEN
           t = MAX(1, GetInteger( BC, 'Radiation Boundary', Found ))
           IF(t == RadiationBody) THEN
             RadiationBC(GetBCId(Element)) = .TRUE.
             RadiationOpen = RadiationOpen .OR. GetLogical(BC,'Radiation Boundary Open',Found)
             RadiationSurf = RadiationSurf + 1
             RadElements(RadiationSurf) = Element
           END IF
         END IF
       END IF
     END DO
!------------------------------------------------------------------------------
   END FUNCTION ExtractSurfaces
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE ExtractMeshInfo( Mesh, nActive, Coord, Surf, Type, Data, Perm, ElimBBox )
!------------------------------------------------------------------------------
    IMPLICIT NONE
!------------------------------------------------------------------------------
    TYPE(Mesh_t), POINTER :: Mesh
    INTEGER :: nActive

    REAL(KIND=dp), POINTER :: Coord(:)
    INTEGER, POINTER :: Type(:)
    INTEGER, ALLOCATABLE :: Surf(:)
    INTEGER, ALLOCATABLE, OPTIONAL :: Perm(:)
    REAL(KIND=dp), ALLOCATABLE, OPTIONAL :: DATA(:)
    LOGICAL, OPTIONAL :: ElimBBox
!------------------------------------------------------------
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n,i,j,k,l,cnt,m,mActive
    INTEGER, POINTER :: Ref(:)
    TYPE(ElementData_t), POINTER :: edata
    REAL(KIND=dp) :: minx, maxx, xeps
    LOGICAL :: SkipBBox
    LOGICAL, ALLOCATABLE :: NodeAtBBox(:,:)
    REAL(KIND=dp), POINTER :: pX(:), pY(:)
    REAL(KIND=dp), ALLOCATABLE :: pR(:)
!------------------------------------------------------------
    IF ( .NOT. ASSOCIATED(Mesh) ) RETURN

    n = Mesh % NumberOfBulkElements
    m = Mesh % NumberOfNodes
    nActive = n

    ! Compact renumbering of nodes.
    ALLOCATE( Ref(m) )
    Ref = 0

    ! We can save some extra time in checks when we eliminate the extremum elements
    ! that form the bounding box. They can never be shadowing elements.
    SkipBBox = .FALSE.
    IF(PRESENT(ElimBBox)) SkipBBox = ElimBBox
    IF(SkipBBox) THEN
      ALLOCATE(NodeAtBBox(m,7))
      NodeAtBBox = .FALSE.

      ! Mark initial node list:
      DO i=1,n
        Element => Mesh % Elements(i)
        Ref(Element % NodeIndexes) = Ref(Element % NodeIndexes)+1
      END DO

      ! Assume cartesian BB
      DO i=1,3
        SELECT CASE(i)
        CASE ( 1 )
          pX => Mesh % Nodes % x
        CASE ( 2 )
          pX => Mesh % Nodes % y
        CASE( 3 )
          pX => Mesh % Nodes % z
        END SELECT
        minx = MINVAL(pX(1:m),Ref>0)
        maxx = MAXVAL(pX(1:m),Ref>0)
        xeps = EPSILON(xeps) +  1.0d-8 * ( maxx - minx )

        ! Nodes need to be on the same boundary in order them to be applicable
        ! for being at bounding box boundary.
        WHERE(ABS(pX(1:m) - minx) < xeps)
          NodeAtBBox(:,i) = .TRUE.
        END WHERE
        WHERE(ABS(pX(1:m) - maxx) < xeps)
          NodeAtBBox(:,3+i) = .TRUE.
        END WHERE
      END DO

#if 0
      ! Assume cylindrical BB
      ! We give it a shot without playing with keywords...
      pX => Mesh % Nodes % x
      pY => Mesh % Nodes % y

      ALLOCATE(pR(m))
      pR = SQRT(pX(1:m)**2+pY(1:m)**2)

      maxx = MAXVAL(pR(1:m),Ref>0)
      xeps = EPSILON(xeps) +  1.0d-8 * maxx

      WHERE(ABS(pR - maxx) < xeps )
        NodeAtBBox(:,7) = .TRUE.
      END WHERE
      DEALLOCATE(pR)
#endif

      IF(InfoActive(10)) THEN
        DO i=1,7
          j = COUNT(NodeAtBBox(:,i))
          CALL Info(Caller,'Number of nodes at bounding box surface '//I2S(i)//': '//I2S(j))
        END DO
      END IF


      ! We skip the elements at bounding box boundaries from the active set.
      nActive = 0
      DO i=1,n
        Element => Mesh % Elements(i)
        IF(SkipBBox .AND. Element % TYPE % ElementCode > 200 ) THEN
          k = 0
          DO j=1,6
            IF(ALL(NodeAtBBox(Element % NodeIndexes,j))) k=k+1
          END DO
          IF(k>0) CYCLE
        END IF
        nActive = nActive + 1
      END DO
      IF(nActive < n) THEN
        CALL Info(Caller,'Number of shading elements: '//I2S(nActive)//' (vs. '//I2S(n)//')')
      END IF

      ! Set this to zero, next time the bounding box is not used.
      Ref = 0
    END IF

    ALLOCATE( TYPE(nActive) )
    Type = 0
    cnt = 0
    l = 0
    DO i=1,n
      Element => Mesh % Elements(i)
      IF ( SkipBBox .AND. Element % TYPE % ElementCode > 200 ) THEN
        k = 0
        DO j=1,6
          IF(ALL(NodeAtBBox(Element % NodeIndexes,j))) k=k+1
        END DO
        IF(k>0) CYCLE
      END IF
      l = l+1
      Element % ElementIndex = l
      Type(l) = Element % Type % ElementCode
      IF ( Type(l) == 101 ) cnt=cnt+1
      Ref(Element % NodeIndexes) = Ref(Element % NodeIndexes)+1
    END DO
    mActive = COUNT(Ref>0)
    IF(mActive < m) THEN
      CALL Info(Caller,'Number of shading nodes: '//I2S(mActive)//' (vs. '//I2S(m)//')')
    END IF
!    Mesh % NumberOfBulkElements = l



    IF ( .NOT.ALLOCATED(Surf) ) ALLOCATE(Surf(4*nActive))
    ALLOCATE(Coord(3*mActive))

    IF ( PRESENT(data) .AND. cnt>0 ) THEN
      ! if planar circles found ....
      ALLOCATE(data(8*cnt), Perm(n))
      Data = 0
      j = 0
      DO i=1,n
        IF ( Type(i)==101 ) THEN
          j = j+1
          Perm(i) = j
        END IF
      END DO
    END IF

    j = 0
    DO i=1,m
      IF ( Ref(i)>0 ) THEN
        j = j + 1
        Ref(i) = j
        Coord(3*(j-1)+1) = Mesh % Nodes % x(i)
        Coord(3*(j-1)+2) = Mesh % Nodes % y(i)
        Coord(3*(j-1)+3) = Mesh % Nodes % z(i)

        Mesh % Nodes % x(j) = Mesh % Nodes % x(i)
        Mesh % Nodes % y(j) = Mesh % Nodes % y(i)
        Mesh % Nodes % z(j) = Mesh % Nodes % z(i)
      END IF
    END DO

    l = 0
    DO i=1,n
      Element => Mesh % Elements(i)
      IF(SkipBBox .AND. Element % TYPE % ElementCode > 200) THEN
        k = 0
        DO j=1,6
          IF(ALL(NodeAtBBox(Element % NodeIndexes,j))) k=k+1
        END DO
        IF(k>0) CYCLE
      END IF
      l = l+1
      Element % NodeIndexes = Ref(Element % NodeIndexes)

      SELECT CASE(TYPE(l)/100)
      CASE(1)
        ! Circle code
        IF ( PRESENT(Data) ) THEN
          edata => Element % PropertyData
          IF ( ASSOCIATED(edata) ) THEN
            Surf(4*(i-1)+1:4*(i-1)+4) = 0
            SELECT CASE(edata % Name)
            CASE DEFAULT ! circle
              ! inner radius (0), outer radius, center, normal = 8
              k = 8*(Perm(i)-1)
              Data(k+1:k+8) = edata % Values(1:8)
            END SELECT
          END IF
        END IF
      CASE(2)
        Surf(2*(l-1)+1:2*(l-1)+2) = Element % NodeIndexes-1
      CASE(3)
        Surf(4*(l-1)+1:4*(l-1)+3) = Element % NodeIndexes-1
      CASE(4)
        Surf(4*(l-1)+1:4*(l-1)+4) = Element % NodeIndexes-1
      CASE DEFAULT
        CALL Fatal(Caller,'Uknown Element!')
      END SELECT

      ! Move the active elements first. Swap, so that no element is lost or
      ! duplicated, and all of them can be freed later on.
      CALL SwapElements( Mesh % Elements, i, l )

    END DO

    Mesh % NumberOfBulkElements = nActive
    DEALLOCATE( Ref )

!------------------------------------------------------------------------------
   END SUBROUTINE ExtractMeshInfo
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE GetParentInfo(Parent, Element, body, node, rad )
!------------------------------------------------------------------------------
     INTEGER :: body, node
     LOGICAL :: rad
     TYPE(Element_t), POINTER :: Parent
     TYPE(Element_t) :: Element
!------------------------------------------------------------------------------
     LOGICAL :: gotIt
     INTEGER i,j,k, matid
!------------------------------------------------------------------------------
     body =  0
     node = -1
     rad  = .FALSE.

     IF (.NOT. ASSOCIATED(Parent)) RETURN

     body = Parent % BodyId
     k = 0
     DO i=1,Parent % Type % NumberOfNodes
       gotIt =.TRUE.
       ! Find a node in parent element that is not a node in boundary element.
       DO j=1,Element % TYPE % NumberOfNodes
         IF ( Element % NodeIndexes(j) == Parent % NodeIndexes(i)) THEN
           k = k + 1
           gotIt=.FALSE.
           EXIT
         END IF
       END DO
       IF (gotIt) THEN
         node = Parent % NodeIndexes(i)
       END IF
     END DO

     IF(k /= Element % Type % NumberOfNodes ) THEN
       CALL Fatal(Caller,'Boundary element '//I2S(Element % ElementIndex - Mesh % NumberOfBulkElements)//&
             ' not included in parent '//I2S(parent % ElementIndex)//'!')
     END IF

     IF( body > 0 ) THEN
       rad  = ListGetLogical(Model % Bodies(body) % Values,'Radiative Body', GotIt )
       IF ( .NOT. GotIt ) THEN
         MatId = GetInteger( Model % Bodies(body) % Values,'Material', GotIt)
         IF( MatId == 0 ) THEN
            CALL Fatal(Caller,'Invalid material index in body, perhaps none')
         END IF
         rad = ListGetLogical(Model % Materials(MatId) % Values,'Radiative Body', GotIt)
         IF ( .NOT. GotIt ) THEN
           rad = ListCheckPresent(Model % Materials(MatId) % Values,'Emissivity')
         END IF
       END IF
     ELSE
       CALL Warn(Caller,'body not associated.')
     END IF
!------------------------------------------------------------------------------
   END SUBROUTINE GetParentInfo
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE GetCartParameters( AreaEPS, FactEPS, RayEPS, Nray, LineInteg, QuadInteg, &
       TriInteg, UseSymmetry, ClosedForm, ShaftStat, Clip, RayCull, RelAreaEPS, MaxSubLevel )
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: AreaEPS, FactEPS, RayEPS, RelAreaEPS
     INTEGER :: MaxSubLevel
     LOGICAL :: UseSymmetry
     INTEGER :: Nray, LineInteg, QuadInteg, TriInteg, ClosedForm, ShaftStat, Clip, RayCull
     LOGICAL :: ClosedFormGiven
!------------------------------------------------------------------------------
     LOGICAL :: GotIt
     CHARACTER(LEN=MAX_NAME_LEN) :: Str
!------------------------------------------------------------------------------
     AreaEPS = GetConstReal( Params, 'Viewfactor Area Tolerance',  GotIt )
     IF ( .NOT. GotIt ) AreaEPS = 1.0d-1

     ! The area tolerance above is absolute, in mesh units squared, so the
     ! same geometry gets refined differently depending on the length unit,
     ! and a mesh in metres with millimetre sized elements is never refined
     ! at all.  The relative tolerance replaces it with a scale free test:
     ! a patch is small enough when (sqrt(area)/distance)^2 of the pair, the
     ! distance being the one between the patch centroids, is below it.
     ! Touching patches never pass that test, so the bisection of an original
     ! element is capped at "Viewfactor Max Subdivision Levels" (each level
     ! halves the area).
     RelAreaEPS = GetConstReal( Params, 'Viewfactor Relative Area Tolerance', GotIt )
     IF ( .NOT. GotIt ) RelAreaEPS = 0.0_dp
     MaxSubLevel = GetInteger( Params, 'Viewfactor Max Subdivision Levels', GotIt )
     IF ( .NOT. GotIt ) MaxSubLevel = 8
     IF ( RelAreaEPS > 0.0_dp ) THEN
       WRITE( Message,'(A,ES10.3,A,I0)') 'Relative area tolerance ',RelAreaEPS, &
           ' replaces the absolute one, max subdivision levels ',MaxSubLevel
       CALL Info( Caller, Message )
     END IF

     FactEPS = GetConstReal( Params, 'Viewfactor Factor Tolerance ', GotIt )
     IF ( .NOT. GotIt ) FactEPS = 1.0d-2

     RayEPS = GetConstReal( Params, 'Viewfactor Raytrace Tolerance',  GotIt )
     IF ( .NOT. GotIt ) RayEPS = 1.0d-5

     Nrays = GetInteger( Params, 'Viewfactor Number of Rays ',  GotIt )
     IF ( .NOT. GotIt ) Nrays = 1

     LineInteg = GetInteger( Params, 'Viewfactor Line Integration Points ',  GotIt )
     IF ( .NOT. GotIt ) LineInteg = 2; ! ---> 1...12

     QuadInteg = GetInteger( Params, 'Viewfactor Quad Integration Points ',  GotIt )
     IF ( .NOT. GotIt ) QuadInteg = 4; ! ---> 1,2,4,9,16,... (square of 1...12)

     TriInteg = GetInteger( Params, 'Viewfactor Triangle Integration Points ',  GotIt )
     IF ( .NOT. GotIt ) TriInteg = 3;  ! ---> 1,3,6

     ! Evaluate the inner ("to area") integral in closed form rather than by
     ! quadrature.  Exact for planar patches, and much more accurate than the
     ! Gauss rule when the two patches are close together.  Warped quads and
     ! non-geometric normals fall back to quadrature automatically.
     ! Only the inner integral is exact: the outer one is still the Gauss
     ! rule over the (sub)patch, so for facets that are large against their
     ! distance the accuracy is set by the subdivision, i.e. the area
     ! tolerance (see "Viewfactor Relative Area Tolerance") and the
     ! "Viewfactor Quad/Triangle Integration Points".
     ClosedForm = 0
     IF ( GetLogical( Params, 'Viewfactor Closed Form Integration', GotIt ) ) ClosedForm = 1
     ClosedFormGiven = GotIt
     IF ( GotIt .AND. ClosedForm == 1 ) &
       CALL Info(Caller,'Using closed form evaluation of the inner view factor integral')

     ! Report how many patch pairs have no possible blocker between them, i.e.
     ! how much visibility work a clipping based scheme would actually face.
     ! Diagnostic only: it costs a shaft cull per pair on top of the ray casting.
     ShaftStat = 0
     IF ( GetLogical( Params, 'Viewfactor Shaft Cull Statistics', GotIt ) ) ShaftStat = 1

     ! How the blocking of the view between two patches is resolved.  Ray
     ! casting samples it; clipping removes the shadows of the blockers from
     ! the target and integrates what is left, which is exact for the pair
     ! and gets the penumbra right instead of scaling by a hit fraction.
     ! Needs the closed form integration, and turns it on when asked for.
     ! Cull the rays of a patch pair to that pair's shaft candidates instead
     ! of walking the whole element tree once per ray.  The answer is bit for
     ! bit the same; it just replaces one tree traversal per ray by one per
     ! pair.  Whether that pays depends on the size of the shadow mesh as
     ! much as on the ray count, so by default (-1) it is decided pair by pair.
     RayCull = -1
     IF ( ListCheckPresent( Params, 'Viewfactor Shaft Cull' ) ) THEN
       RayCull = 0
       IF ( GetLogical( Params, 'Viewfactor Shaft Cull', GotIt ) ) RayCull = 1
     END IF

     ClipInt = 0
     Str = ListGetString( Params, 'Viewfactor Shadowing', GotIt )
     IF ( GotIt ) THEN
       SELECT CASE( Str )
       CASE('ray casting')
         ClipInt = 0
       CASE('clipping')
         ClipInt = 1
         ! Clipping defaults to the closed form, which integrates a fragment
         ! natively.  It does not force it: asking for quadrature explicitly
         ! selects the fourth corner of the 2x2, where the same clipped
         ! fragments are fan triangulated and integrated by the triangle rule.
         ! That corner is a cross check -- it is slower and less accurate --
         ! but it is the only configuration that tells an error in the inner
         ! integral apart from an error in the shadowing.
         IF ( .NOT. ClosedFormGiven ) THEN
           ClosedForm = 1
         ELSE IF ( ClosedForm == 0 ) THEN
           CALL Info(Caller,'Clipping with numerical integration of the fragments')
         END IF
         CALL Info(Caller,'Resolving shadowing by clipping')
       CASE DEFAULT
         CALL Fatal(Caller,'Unknown "Viewfactor Shadowing": '//TRIM(Str))
       END SELECT
     END IF

     ! We may cheat with the symmetry by only counting the first half of the symmetric elements.
     UseSymmetry = .FALSE.
     IF(.NOT. DoRadiators) THEN
       UseSymmetry = GetLogical( Params, 'Viewfactor use symmetry',GotIt)
       IF(UseSymmetry) THEN
         IF(NSymmetry == 0) THEN
           UseSymmetry = .FALSE.
         ELSE IF(NSymmetry == 1 ) THEN
           CALL Info(Caller,'"Viewfactor use symmetry" activated!')
         ELSE IF(NSymmetry > 1 ) THEN
           CALL Fatal(Caller,'"Viewfactor use symmetry" only applicable for one symmetry plane!')
         END IF
       END IF
     END IF

!------------------------------------------------------------------------------
   END SUBROUTINE GetCartParameters
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Name of the file for the factors of the given radiation body.
!------------------------------------------------------------------------------
   FUNCTION FactorsFileName( RadiationBody ) RESULT( OutputName )
!------------------------------------------------------------------------------
     INTEGER :: RadiationBody
     CHARACTER(:), ALLOCATABLE :: OutputName
!------------------------------------------------------------------------------
     CHARACTER(:), ALLOCATABLE :: ViewFactorsFile, TempString
     LOGICAL :: GotIt
     INTEGER :: i
!------------------------------------------------------------------------------
     IF ( DoRadiators ) THEN
       ViewFactorsFile = GetString( GetSimulation(),'Radiator Factors',GotIt)
       IF ( .NOT.GotIt ) ViewFactorsFile = 'RadiatorFactors.dat'
     ELSE
       ViewFactorsFile = GetString( GetSimulation(),'View Factors',GotIt)
       IF ( .NOT.GotIt ) ViewFactorsFile = 'ViewFactors.dat'
     END IF

     IF( LEN(FactorsSuffix) > 0 ) THEN
       i = INDEX(ViewFactorsFile,'.',BACK=.TRUE.)
       IF( i > 0 ) THEN
         ViewFactorsFile = ViewFactorsFile(1:i-1)//FactorsSuffix//ViewFactorsFile(i:)
       ELSE
         ViewFactorsFile = ViewFactorsFile//FactorsSuffix
       END IF
     END IF

     IF(RadiationBody > 1) THEN
       TempString = ViewFactorsFile
       ViewFactorsFile = TRIM(TempString)//I2S(RadiationBody)
     END IF

     IF (LEN_TRIM(MeshDirName) > 0) THEN
       OutputName = TRIM(OutputPath)//'/'//TRIM(MeshDirName)//'/'//TRIM(ViewFactorsFile)
     ELSE
       OutputName = TRIM(ViewFactorsFile)
     END IF
!------------------------------------------------------------------------------
   END FUNCTION FactorsFileName
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Collect what determines the factors: the parameters in use, also when they have their
!> default values, and numbers that identify the geometry. Not included is what has no
!> effect on the result, as the number of threads, or "Viewfactor Shaft Cull".
!------------------------------------------------------------------------------
   SUBROUTINE SetFactorsInfo( n, Info )
!------------------------------------------------------------------------------
     INTEGER :: n
     TYPE(FactorsInfo_t) :: Info
!------------------------------------------------------------------------------
     CHARACTER(LEN=*), PARAMETER :: PlaneName(6) = [ 'x min', 'x max', 'y min', 'y max', 'z min', 'z max' ]
     CHARACTER(LEN=MAX_NAME_LEN) :: MeshName
     REAL(KIND=dp) :: Plane
     INTEGER :: i
     LOGICAL :: Found
!------------------------------------------------------------------------------
     Info % n = 0
     CALL AddInfo( Info, 'Version', FactorsVersion )
     CALL AddInfo( Info, 'Axisymmetric', CylindricSymmetry )
     CALL AddInfo( Info, 'Mesh mapped by ViewFactors', DoMapping )
     CALL AddInfo( Info, 'Minimum View Factor', MinFactor )
     CALL AddInfo( Info, 'Viewfactor Single Precision', &
         ListGetLogical( Params,'Viewfactor Single Precision',Found ) )
     CALL AddInfo( Info, 'Radiation Boundary Open', RadiationOpen )

     DO i=1,6
       IF ( SymmetryPlane(i,Plane) ) CALL AddInfo( Info, 'Viewfactor Symmetry '//PlaneName(i), Plane )
     END DO
     IF ( NSymmetry > 0 ) CALL AddInfo( Info, 'Viewfactor Symmetry Eliminate Nodes', &
         ListGetLogical( Params,'Viewfactor Symmetry Eliminate Nodes',Found ) )

     CALL AddInfo( Info, 'Viewfactor Combine Elements', Combine )
     IF ( CylindricSymmetry ) THEN
       CALL AddInfo( Info, 'Viewfactor Divide', divide )
     ELSE
       CALL AddInfo( Info, 'Viewfactor Area Tolerance', AreaEPS )
       CALL AddInfo( Info, 'Viewfactor Relative Area Tolerance', RelAreaEPS )
       CALL AddInfo( Info, 'Viewfactor Max Subdivision Levels', MaxSubLevel )
       CALL AddInfo( Info, 'Viewfactor Factor Tolerance', FactEPS )
       CALL AddInfo( Info, 'Viewfactor Raytrace Tolerance', RayEPS )
       CALL AddInfo( Info, 'Viewfactor Number of Rays', Nrays )
       CALL AddInfo( Info, 'Viewfactor Line Integration Points', LineInteg )
       CALL AddInfo( Info, 'Viewfactor Triangle Integration Points', TriInteg )
       CALL AddInfo( Info, 'Viewfactor Quad Integration Points', QuadInteg )
       CALL AddInfo( Info, 'Viewfactor Closed Form Integration', ClosedFormInt == 1 )
       IF ( ClipInt == 1 ) THEN
         CALL AddInfo( Info, 'Viewfactor Shadowing', 'clipping' )
       ELSE
         CALL AddInfo( Info, 'Viewfactor Shadowing', 'ray casting' )
       END IF
       CALL AddInfo( Info, 'Viewfactor BBox Shadow', .NOT. ElimBB )

       IF ( Combine3D ) THEN
         CALL AddInfo( Info, 'Viewfactor Flatten Body', &
             ListGetInteger( Params,'Viewfactor Flatten Body',Found ) )
         CALL AddInfo( Info, 'Viewfactor Flatten Direction', &
             ListGetInteger( Params,'Viewfactor Flatten Direction',Found ) )
       ELSE
         ! Only the names, the shadow meshes themselves are not checked
         MeshName = GetString( Params,'Viewfactor Surface Shadow Mesh',Found )
         IF ( Found ) THEN
           CALL AddInfo( Info, 'Viewfactor Surface Shadow Mesh', MeshName )
         ELSE
           MeshName = GetString( Params,'Viewfactor Volume Shadow Mesh',Found )
           IF ( Found ) CALL AddInfo( Info, 'Viewfactor Volume Shadow Mesh', MeshName )
         END IF
       END IF
     END IF

     CALL AddGeometryInfo( n, Info )
!------------------------------------------------------------------------------
   END SUBROUTINE SetFactorsInfo
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Numbers that identify the surfaces with their order and the side they radiate to:
!> sums over the surfaces with pseudorandom weights. Unlike with a checksum, a rounding
!> error in the coordinates makes only a similar change in these. The order of the nodes
!> in an element does not matter, as it may not be the same in a partitioned mesh.
!------------------------------------------------------------------------------
   SUBROUTINE AddGeometryInfo( n, Info )
!------------------------------------------------------------------------------
     INTEGER :: n
     TYPE(FactorsInfo_t) :: Info
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: Center(3,2), Shape(6), Side(3,2), RadSum(2), w(3), x(3,27), c(3), &
         m(3), Nrm(3), xmin(3), xmax(3), r
     INTEGER(KIND=8) :: Seed
     INTEGER :: i,j,k
!------------------------------------------------------------------------------
     Seed = 12345
     Center = 0.0_dp; Shape = 0.0_dp; Side = 0.0_dp
     xmin = HUGE(xmin); xmax = -HUGE(xmax)

     DO i=1,n
       DO j=1,3
         w(j) = NextWeight( Seed )
       END DO

       Element => RadElements(i)
       k = Element % TYPE % NumberOfNodes
       x(1,1:k) = Mesh % Nodes % x(Element % NodeIndexes(1:k))
       x(2,1:k) = Mesh % Nodes % y(Element % NodeIndexes(1:k))
       x(3,1:k) = Mesh % Nodes % z(Element % NodeIndexes(1:k))
       DO j=1,3
         xmin(j) = MIN( xmin(j), MINVAL(x(j,1:k)) )
         xmax(j) = MAX( xmax(j), MAXVAL(x(j,1:k)) )
         c(j) = SUM( x(j,1:k) ) / k
         x(j,1:k) = x(j,1:k) - c(j)
       END DO
       Center(:,1) = Center(:,1) + w(1)*c
       Center(:,2) = Center(:,2) + w(2)*c

       ! Second moments, scaled to have the dimension of length
       r = SQRT( SUM( x(:,1:k)**2 ) )
       IF ( r > 0.0_dp ) THEN
         DO j=1,3
           Shape(j) = Shape(j) + w(3) * SUM( x(j,1:k)**2 ) / r
           Shape(3+j) = Shape(3+j) + w(3) * SUM( x(j,1:k)*x(MODULO(j,3)+1,1:k) ) / r
         END DO
       END IF

       ! Normal from the corners, to the side found already
       SELECT CASE( Element % TYPE % ElementCode / 100 )
       CASE(2)
         m = [ x(2,2)-x(2,1), x(1,1)-x(1,2), 0.0_dp ]
       CASE(3)
         m = CrossProd( x(:,2)-x(:,1), x(:,3)-x(:,1) )
       CASE DEFAULT
         m = CrossProd( x(:,3)-x(:,1), x(:,4)-x(:,2) )
       END SELECT
       IF ( CylindricSymmetry ) THEN
         ! The nodes in Surf are ordered by the side
         j = Surf(2*i-1) + 1
         k = Surf(2*i) + 1
         Nrm = [ Mesh % Nodes % y(k) - Mesh % Nodes % y(j), &
             Mesh % Nodes % x(j) - Mesh % Nodes % x(k), 0.0_dp ]
       ELSE
         Nrm = Normals(3*i-2:3*i)
       END IF
       IF ( SUM(m*Nrm) < 0.0_dp ) m = -m
       r = SQRT( SUM(m**2) )
       IF ( r > 0.0_dp ) THEN
         Side(:,1) = Side(:,1) + w(1)*m/r
         Side(:,2) = Side(:,2) + w(2)*m/r
       END IF
     END DO

     CALL AddInfo( Info, 'Size', [ MAXVAL(xmax-xmin) ] )
     CALL AddInfo( Info, 'Centers', [ Center(:,1), Center(:,2) ] )
     CALL AddInfo( Info, 'Shapes', Shape )
     CALL AddInfo( Info, 'Normals', [ Side(:,1), Side(:,2) ] )

     IF ( DoRadiators ) THEN
       RadSum = 0.0_dp
       DO i=1,SIZE(Radiators,1)
         DO j=1,SIZE(Radiators,2)
           RadSum(1) = RadSum(1) + NextWeight( Seed ) * Radiators(i,j)
           RadSum(2) = RadSum(2) + NextWeight( Seed ) * Radiators(i,j)
         END DO
       END DO
       CALL AddInfo( Info, 'Radiators', I2S(SIZE(Radiators,1))//' x '//I2S(SIZE(Radiators,2)) )
       CALL AddInfo( Info, 'Radiator Coordinates', RadSum )
       ! Older versions gave pi/4 of the power for these. In a closed enclosure the
       ! normalization corrected it, so those files are still good.
       IF ( SIZE(Radiators,2) == 6 .AND. RadiationOpen ) &
           CALL AddInfo( Info, 'Line Radiators Scaled To Full Power', .TRUE. )
     END IF
!------------------------------------------------------------------------------
   END SUBROUTINE AddGeometryInfo
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Compare the information in the file to the current one, and tell the differences.
!> The result is 1 if they are the same, -1 if not, and 0 if the file has no information.
!------------------------------------------------------------------------------
   FUNCTION CompareFactorsInfo( RadiationBody, Now ) RESULT( Status )
!------------------------------------------------------------------------------
     INTEGER :: RadiationBody, Status
     TYPE(FactorsInfo_t) :: Now
!------------------------------------------------------------------------------
     TYPE(FactorsInfo_t) :: Old
     CHARACTER(:), ALLOCATABLE :: FileName
     REAL(KIND=dp) :: Tol, Scale
     INTEGER :: i,j
     LOGICAL :: WithGeometry, Moved, Turned, RadMoved, Found
!------------------------------------------------------------------------------
     FileName = FactorsFileName( RadiationBody )
     CALL ReadFactorsInfo( FileName, Old )
     Status = 0
     IF ( Old % n == 0 ) RETURN
     Status = 1

     WithGeometry = .TRUE.
     IF ( PRESENT(CheckGeometry) ) WithGeometry = CheckGeometry

     Tol = ListGetConstReal( Params,'View Factors Geometry Tolerance',Found )
     IF ( .NOT. Found ) Tol = 1.0d-8
     Scale = 0.0_dp
     i = FindInfo( Now, 'Size' )
     READ( Now % Value(i), * ) Scale

     Moved = .FALSE.; Turned = .FALSE.; RadMoved = .FALSE.
     DO i=1,Now % n
       j = FindInfo( Old, Now % Name(i) )
       SELECT CASE( Now % Name(i) )
       CASE( 'Size', 'Centers', 'Shapes' )
         Moved = Moved .OR. ArraysDiffer( Now, i, Old, j, Tol*Scale )
       CASE( 'Normals' )
         ! Small changes in the normals are due to those in the coordinates. A normal
         ! that has turned to the other side makes a large one.
         Turned = ArraysDiffer( Now, i, Old, j, 1.0d-4 )
       CASE( 'Radiator Coordinates' )
         RadMoved = ArraysDiffer( Now, i, Old, j, Tol*Scale )
       CASE DEFAULT
         IF ( j == 0 ) THEN
           CALL Differs( Status, FileName, TRIM(Now % Name(i))//': not in the file, now '//TRIM(Now % Value(i)) )
         ELSE IF ( Old % Value(j) /= Now % Value(i) ) THEN
           CALL Differs( Status, FileName, TRIM(Now % Name(i))//': '//TRIM(Old % Value(j))// &
               ' in the file, now '//TRIM(Now % Value(i)) )
         END IF
       END SELECT
     END DO

     DO j=1,Old % n
       IF ( FindInfo( Now, Old % Name(j) ) > 0 ) CYCLE
       CALL Differs( Status, FileName, TRIM(Old % Name(j))//': '//TRIM(Old % Value(j))//' in the file, now not used' )
     END DO

     IF ( WithGeometry ) THEN
       IF ( Moved ) THEN
         CALL Differs( Status, FileName, 'the coordinates or the order of the radiation surfaces have changed' )
       ELSE IF ( Turned ) THEN
         CALL Differs( Status, FileName, 'the side to which the surfaces radiate has changed' )
       END IF
     END IF
     IF ( RadMoved ) CALL Differs( Status, FileName, 'the coordinates of the radiators have changed' )
!------------------------------------------------------------------------------
   END FUNCTION CompareFactorsInfo
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE WriteOutputFile(DoRadiators,Ni,n,Factors,RadiationBody)
!------------------------------------------------------------------------------
     LOGICAL :: DoRadiators
     REAL(KIND=dp), CONTIGUOUS :: Factors(:,FirstRow:)
     INTEGER :: Ni, n, RadiationBody
!------------------------------------------------------------------------------
     CHARACTER(:), ALLOCATABLE :: OutputName, Text
     INTEGER(KIND=8) :: TextLen
     LOGICAL :: BinaryMode, SinglePrec
     INTEGER :: i,k,m,VFUnit,rank,first,last
     REAL(KIND=dp) :: Eps
     REAL(KIND=dp), ALLOCATABLE :: Rows(:,:)
!------------------------------------------------------------------------------

     ! The first task writes also the rows of the others, getting a bunch at a time
     m = MAX( 1, MaxCount / n )
     IF ( myRank > 0 ) THEN
       DO i=FirstRow,LastRow,m
         k = MIN( m, LastRow-i+1 )
         CALL MPI_Send( Factors(1,i), n*k, MPI_DOUBLE_PRECISION, 0, 1202, vf_comm, mpiErr )
       END DO
       RETURN
     END IF

     OutputName = FactorsFileName( RadiationBody )

     ! Use loser constraint for MinFactor as the errors can't be renormalized any more
     Eps = MinFactor / 10.0_dp

     BinaryMode = ListGetLogical( Params,'Viewfactor Binary Output',Found )
     SinglePrec = getLogical( Params,'Viewfactor single precision',GotIt)

     IF( BinaryMode ) THEN
       CALL Info(Caller,'Saving view factors in binary mode',Level=5)

       OPEN( NEWUNIT=VFUnit, FILE=TRIM(OutputName), FORM = 'unformatted', &
           ACCESS = 'stream', STATUS='replace', ACTION='write' )

       WRITE( VFUnit ) n
     ELSE
       CALL Info(Caller,'Saving view factors in ascii mode',Level=5)

       OPEN( NEWUNIT=VFUnit, FILE=TRIM(OutputName), STATUS='unknown', ACTION='write' )
       WRITE( VFUnit,'(A)' ) '# '//I2S(n)//' surfaces'
       DO i=1,FInfo % n
         WRITE( VFUnit,'(A)' ) '# '//TRIM(FInfo % Name(i))//' = '//TRIM(FInfo % Value(i))
       END DO
     END IF

     CALL WriteRows( n, FirstRow, LastRow, Factors, VFUnit, BinaryMode, SinglePrec, Eps )
     DO rank=1,nProcs-1
       CALL ViewFactorRows( Ni, rank, nProcs, first, last )
       DO i=first,last,m
         k = MIN( m, last-i+1 )
         IF( ALLOCATED(Rows) ) THEN
           IF( SIZE(Rows,2) < k ) DEALLOCATE( Rows )
         END IF
         IF( .NOT. ALLOCATED(Rows) ) ALLOCATE( Rows(n,k) )
         CALL MPI_Recv( Rows, n*k, MPI_DOUBLE_PRECISION, rank, 1202, vf_comm, &
             MPI_STATUS_IGNORE, mpiErr )
         CALL WriteRows( n, i, i+k-1, Rows, VFUnit, BinaryMode, SinglePrec, Eps )
       END DO
     END DO

     IF( BinaryMode ) THEN
       Text = ''
       DO i=1,FInfo % n
         Text = Text//TRIM(FInfo % Name(i))//' = '//TRIM(FInfo % Value(i))//CHAR(10)
       END DO
       TextLen = LEN(Text)
       WRITE( VFUnit ) Text, TextLen, InfoTag
     END IF
     CLOSE(VFUnit)
!------------------------------------------------------------------------------
   END SUBROUTINE WriteOutputFile
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Write the given rows, omitting the smallest values.
!------------------------------------------------------------------------------
   SUBROUTINE WriteRows( n, first, last, F, VFUnit, BinaryMode, SinglePrec, Eps )
     INTEGER :: n, first, last, VFUnit
     LOGICAL :: BinaryMode, SinglePrec
     REAL(KIND=dp) :: Eps
     REAL(KIND=dp) :: F(n,first:*)
     INTEGER :: i,j,k
     REAL :: sval

     DO i=first,last
       k = COUNT( F(1:n,i) > Eps )
       IF( BinaryMode ) THEN
         WRITE( VFUnit ) k
       ELSE
         WRITE( VFUnit,* ) k
       END IF
       DO j=1,n
         IF( F(j,i) <= Eps ) CYCLE
         IF( SinglePrec ) THEN
           sval = F(j,i)
           IF( BinaryMode ) THEN
             WRITE( VFUnit ) j,sval
           ELSE
             WRITE( VFUnit,* ) i,j,sval
           END IF
         ELSE
           IF( BinaryMode ) THEN
             WRITE( VFUnit ) j,F(j,i)
           ELSE
             WRITE( VFUnit,* ) i,j,F(j,i)
           END IF
         END IF
       END DO
     END DO
   END SUBROUTINE WriteRows
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Product y = Fx with the symmetric matrix of area scaled view factors.
!> Each entry is summed by one thread, so the result does not depend on the
!> number of threads.
!------------------------------------------------------------------------------
    SUBROUTINE FactorsMatVec( n,F,x,y )
      IMPLICIT NONE
      INTEGER :: n
      REAL(KIND=dp) :: F(n,FirstRow:LastRow),x(n),y(n)
!------------------------------------------------------------------------------
      INTEGER :: i,j
      REAL(KIND=dp) :: s
!------------------------------------------------------------------------------
!$omp parallel do private(i,j,s) schedule(static)
      DO i=FirstRow,LastRow
        s = 0.0_dp
!$omp simd reduction(+:s)
        DO j=1,n
          s = s + F(j,i) * x(j)
        END DO
        y(i) = s
      END DO
!$omp end parallel do
      CALL GatherRows( y )
    END SUBROUTINE FactorsMatVec
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Solve (diag(S)F diag(S) + diag(S*(FS))) x = b, i.e. one Newton step of the
!> view factor normalization, with diagonally preconditioned CG.
!------------------------------------------------------------------------------
    SUBROUTINE NewtonStepCG( n,F,S,FS,b,x )
      IMPLICIT NONE
      INTEGER :: n
      REAL(KIND=dp) :: F(n,FirstRow:LastRow),S(n),FS(n),b(n),x(n)
!------------------------------------------------------------------------------
      INTEGER, PARAMETER :: MaxIter = 100
      REAL(KIND=dp), PARAMETER :: Tol = 1.0d-6
      REAL(KIND=dp), ALLOCATABLE :: r(:),z(:),p(:),q(:),D(:)
      REAL(KIND=dp) :: rz,rzold,alpha,bnorm,rnorm
      INTEGER :: i,iter
!------------------------------------------------------------------------------
      ALLOCATE( r(n),z(n),p(n),q(n),D(n), STAT=istat )
      IF ( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error in NewtonStepCG.')

      DO i=FirstRow,LastRow
        D(i) = S(i)*F(i,i)*S(i) + S(i)*FS(i)
      END DO
      CALL GatherRows( D )

      x = 0.0_dp
      r = b
      z = r / D
      p = z
      rz = SUM(r*z)
      bnorm = SQRT(SUM(b*b))
      rnorm = bnorm

      DO iter=1,MaxIter
        CALL FactorsMatVec( n,F,S*p,q )
        q = S*q + S*FS*p

        alpha = rz / SUM(p*q)
        x = x + alpha*p
        r = r - alpha*q

        rnorm = SQRT(SUM(r*r))
        IF( rnorm <= Tol*bnorm ) EXIT

        z = r / D
        rzold = rz
        rz = SUM(r*z)
        p = z + (rz/rzold)*p
      END DO

      WRITE( Message,'(A,ES12.3)' ) 'Newton step: '//I2S(MIN(iter,MaxIter))// &
          ' CG iterations, relative residual: ',rnorm/bnorm
      CALL Info( Caller,Message, Level=6 )
    END SUBROUTINE NewtonStepCG
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  END SUBROUTINE ComputeViewFactors
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The rows of the view factor matrix of size n that the given task has.
!------------------------------------------------------------------------------
   PURE SUBROUTINE ViewFactorRows( n, rank, nProcs, FirstRow, LastRow )
!------------------------------------------------------------------------------
     INTEGER, INTENT(IN) :: n, rank, nProcs
     INTEGER, INTENT(OUT) :: FirstRow, LastRow
!------------------------------------------------------------------------------
     FirstRow = INT( INT(n,8) * rank / nProcs ) + 1
     LastRow  = INT( INT(n,8) * (rank+1) / nProcs )
!------------------------------------------------------------------------------
   END SUBROUTINE ViewFactorRows
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Create a mesh of the given boundary elements and their parents, for computing
!> the view factors. The parents tell to which side the elements radiate.
!>
!> With several tasks the elements are collected from all the tasks of Comm, and
!> each of these gets the whole mesh. Copies of the elements of other tasks have no
!> parents and are omitted. The boundary elements are sorted by the given keys, the
!> nodes by their (global) index, i.e. they are ordered as in the whole mesh.
!------------------------------------------------------------------------------
   FUNCTION GatherRadiationMesh( Mesh, Indexes, Keys, Comm ) RESULT( NewMesh )
!------------------------------------------------------------------------------
     TYPE(Mesh_t) :: Mesh
     INTEGER :: Indexes(:)            !< Indexes of the elements, zeros are skipped
     INTEGER :: Keys(:)               !< Order of the elements, the same in all tasks
     INTEGER, OPTIONAL :: Comm        !< Give only to collect the elements from several tasks
     TYPE(Mesh_t), POINTER :: NewMesh
!------------------------------------------------------------------------------
     TYPE(Element_t), POINTER :: Element, Parent
     INTEGER, ALLOCATABLE :: IData(:), NodeId(:), Start(:), Key(:), Perm(:), NodePerm(:)
     REAL(KIND=dp), ALLOCATABLE :: Crd(:)
     LOGICAL, ALLOCATABLE :: Needed(:)
     INTEGER :: i,j,k,m,n,ne,nb,nn,pos,side,step,istat
     CHARACTER(*), PARAMETER :: Caller = 'GatherRadiationMesh'
!------------------------------------------------------------------------------
     ! For each element: key, boundary condition and three times (the element and its
     ! parents) the element code, body and node indexes. The code of a missing parent is 0.
     ALLOCATE( Needed(Mesh % NumberOfNodes) )
     Needed = .FALSE.
     DO step=1,2
       n = 0
       DO i=1,SIZE(Indexes)
         IF( Indexes(i) <= 0 ) CYCLE
         Element => Mesh % Elements(Indexes(i))
         IF( PRESENT(Comm) .AND. .NOT. ASSOCIATED(Element % BoundaryInfo % Left) .AND. &
             .NOT. ASSOCIATED(Element % BoundaryInfo % Right) ) CYCLE

         IF( step == 2 ) THEN
           IData(n+1) = Keys(i)
           IData(n+2) = Element % BoundaryInfo % Constraint
         END IF
         n = n + 2

         DO side=0,2
           SELECT CASE(side)
           CASE(0)
             Parent => Element
           CASE(1)
             Parent => Element % BoundaryInfo % Left
           CASE(2)
             Parent => Element % BoundaryInfo % Right
           END SELECT

           IF( .NOT. ASSOCIATED(Parent) ) THEN
             IF( step == 2 ) IData(n+1:n+2) = 0
             n = n + 2
             CYCLE
           END IF

           m = Parent % TYPE % NumberOfNodes
           IF( step == 2 ) THEN
             IData(n+1) = Parent % TYPE % ElementCode
             IData(n+2) = Parent % BodyId
             DO j=1,m
               k = Parent % NodeIndexes(j)
               Needed(k) = .TRUE.
               IF( PRESENT(Comm) ) k = Mesh % ParallelInfo % GlobalDOFs(k)
               IData(n+2+j) = k
             END DO
           END IF
           n = n + 2 + m
         END DO
       END DO
       IF( step == 1 ) THEN
         ALLOCATE( IData(n), STAT=istat )
         IF( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for elements')
       END IF
     END DO

     n = COUNT( Needed )
     ALLOCATE( NodeId(n), Crd(3*n), STAT=istat )
     IF( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for nodes')
     n = 0
     DO i=1,Mesh % NumberOfNodes
       IF( .NOT. Needed(i) ) CYCLE
       n = n + 1
       NodeId(n) = i
       IF( PRESENT(Comm) ) NodeId(n) = Mesh % ParallelInfo % GlobalDOFs(i)
       Crd(3*n-2) = Mesh % Nodes % x(i)
       Crd(3*n-1) = Mesh % Nodes % y(i)
       Crd(3*n)   = Mesh % Nodes % z(i)
     END DO

     IF( PRESENT(Comm) ) CALL GatherToAll( IData, NodeId, Crd )

     ! Order the elements
     DO step=1,2
       ne = 0
       nb = 0
       pos = 1
       DO WHILE( pos <= SIZE(IData) )
         ne = ne + 1
         IF( step == 2 ) THEN
           Key(ne) = IData(pos)
           Start(ne) = pos
           Perm(ne) = ne
         END IF
         pos = pos + 2
         DO side=0,2
           IF( IData(pos) > 0 .AND. side > 0 ) nb = nb + 1
           pos = pos + 2 + NodesOfCode( IData(pos) )
         END DO
       END DO
       IF( step == 1 ) ALLOCATE( Key(ne), Start(ne), Perm(ne) )
     END DO
     CALL SortI( ne, Key, Perm )
     DO i=2,ne
       IF( Key(i) == Key(i-1) ) CALL Fatal(Caller,'Radiation element '//I2S(Key(i))// &
           ' is in several partitions, its parents should be in the same one!')
     END DO

     ! Order the nodes, and drop the duplicates. Then NodeId has the unique ones.
     n = SIZE( NodeId )
     ALLOCATE( NodePerm(n) )
     NodePerm = [(i,i=1,n)]
     CALL SortI( n, NodeId, NodePerm )
     nn = 0
     DO i=1,n
       IF( nn > 0 ) THEN
         IF( NodeId(i) == NodeId(nn) ) CYCLE
       END IF
       nn = nn + 1
       NodeId(nn) = NodeId(i)
       NodePerm(nn) = NodePerm(i)
     END DO

     ! And finally create the mesh
     NewMesh => AllocateMesh()
     NewMesh % Name = Mesh % Name
     NewMesh % MeshDim = Mesh % MeshDim
     NewMesh % NumberOfNodes = nn
     NewMesh % Nodes % NumberOfNodes = nn
     NewMesh % NumberOfBulkElements = nb
     NewMesh % NumberOfBoundaryElements = ne

     ALLOCATE( NewMesh % Nodes % x(nn), NewMesh % Nodes % y(nn), NewMesh % Nodes % z(nn), &
         NewMesh % Elements(nb+ne), STAT=istat )
     IF( istat /= 0 ) CALL Fatal(Caller,'Memory allocation error for mesh')
     DO i=1,nn
       NewMesh % Nodes % x(i) = Crd(3*NodePerm(i)-2)
       NewMesh % Nodes % y(i) = Crd(3*NodePerm(i)-1)
       NewMesh % Nodes % z(i) = Crd(3*NodePerm(i))
     END DO

     nb = 0
     DO i=1,ne
       pos = Start(Perm(i))
       Element => NewMesh % Elements(NewMesh % NumberOfBulkElements+i)
       Element % ElementIndex = NewMesh % NumberOfBulkElements+i
       ALLOCATE( Element % BoundaryInfo )
       Element % BoundaryInfo % Constraint = IData(pos+1)
       pos = pos + 2
       CALL SetElement( Element )
       DO side=1,2
         IF( IData(pos) == 0 ) THEN
           pos = pos + 2
           CYCLE
         END IF
         nb = nb + 1
         Parent => NewMesh % Elements(nb)
         Parent % ElementIndex = nb
         CALL SetElement( Parent )
         IF( side == 1 ) THEN
           Element % BoundaryInfo % Left => Parent
         ELSE
           Element % BoundaryInfo % Right => Parent
         END IF
       END DO
     END DO

   CONTAINS

     ! Element code is 100*family + number of nodes
     PURE FUNCTION NodesOfCode( Code ) RESULT( n )
       INTEGER, INTENT(IN) :: Code
       INTEGER :: n
       n = MODULO( Code, 100 )
     END FUNCTION NodesOfCode

     ! Set the type, body and nodes from the data at pos, and move to the next one
     SUBROUTINE SetElement( Elem )
       TYPE(Element_t) :: Elem
       INTEGER :: j,n,lo,hi,mid

       Elem % TYPE => GetElementType( IData(pos), .FALSE. )
       Elem % BodyId = IData(pos+1)
       n = NodesOfCode( IData(pos) )
       NewMesh % MaxElementNodes = MAX( n, NewMesh % MaxElementNodes )
       ALLOCATE( Elem % NodeIndexes(n) )
       DO j=1,n
         lo = 1
         hi = nn
         DO WHILE( lo < hi )
           mid = (lo+hi) / 2
           IF( NodeId(mid) < IData(pos+1+j) ) THEN
             lo = mid + 1
           ELSE
             hi = mid
           END IF
         END DO
         Elem % NodeIndexes(j) = lo
       END DO
       pos = pos + 2 + n
     END SUBROUTINE SetElement

     ! Replace the data by that of all the tasks
     ! The arrays are arguments since nvfortran misses MOVE_ALLOC on host variables
     SUBROUTINE GatherToAll( IData, NodeId, Crd )
       INTEGER, ALLOCATABLE :: IData(:), NodeId(:)
       REAL(KIND=dp), ALLOCATABLE :: Crd(:)
       INTEGER, ALLOCATABLE :: Counts(:,:), Displs(:), IAll(:)
       REAL(KIND=dp), ALLOCATABLE :: RAll(:)
       INTEGER :: i, np, ierr

       CALL MPI_Comm_size( Comm, np, ierr )
       ALLOCATE( Counts(np,2), Displs(np) )
       CALL MPI_Allgather( SIZE(IData), 1, MPI_INTEGER, Counts(:,1), 1, MPI_INTEGER, Comm, ierr )
       CALL MPI_Allgather( SIZE(NodeId), 1, MPI_INTEGER, Counts(:,2), 1, MPI_INTEGER, Comm, ierr )

       Displs(1) = 0
       DO i=2,np
         Displs(i) = Displs(i-1) + Counts(i-1,1)
       END DO
       ALLOCATE( IAll(SUM(Counts(:,1))) )
       CALL MPI_Allgatherv( IData, SIZE(IData), MPI_INTEGER, IAll, Counts(:,1), Displs, &
           MPI_INTEGER, Comm, ierr )
       CALL MOVE_ALLOC( IAll, IData )

       DO i=2,np
         Displs(i) = Displs(i-1) + Counts(i-1,2)
       END DO
       ALLOCATE( IAll(SUM(Counts(:,2))), RAll(3*SUM(Counts(:,2))) )
       CALL MPI_Allgatherv( NodeId, SIZE(NodeId), MPI_INTEGER, IAll, Counts(:,2), Displs, &
           MPI_INTEGER, Comm, ierr )
       CALL MOVE_ALLOC( IAll, NodeId )

       CALL MPI_Allgatherv( Crd, SIZE(Crd), MPI_DOUBLE_PRECISION, RAll, 3*Counts(:,2), 3*Displs, &
           MPI_DOUBLE_PRECISION, Comm, ierr )
       CALL MOVE_ALLOC( RAll, Crd )
     END SUBROUTINE GatherToAll
!------------------------------------------------------------------------------
   END FUNCTION GatherRadiationMesh
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Free a mesh made by GatherRadiationMesh.
!------------------------------------------------------------------------------
   SUBROUTINE FreeRadiationMesh( Mesh )
!------------------------------------------------------------------------------
     TYPE(Mesh_t), POINTER :: Mesh
!------------------------------------------------------------------------------
     CALL FreeMeshCopy( Mesh, .TRUE. )
!------------------------------------------------------------------------------
   END SUBROUTINE FreeRadiationMesh
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Free a mesh made by CopyMesh, or by PlanarReduce when given CopyNodes. The
!> boundary info is shared with the original, except in mirrored meshes.
!------------------------------------------------------------------------------
   SUBROUTINE FreeMeshCopy( Mesh, OwnBoundaryInfo )
!------------------------------------------------------------------------------
     TYPE(Mesh_t), POINTER :: Mesh
     LOGICAL :: OwnBoundaryInfo
!------------------------------------------------------------------------------
     TYPE(Element_t), POINTER :: Element
     INTEGER :: i
!------------------------------------------------------------------------------
     CALL ReleaseMeshEdgeTables( Mesh )

     DO i=1,SIZE( Mesh % Elements )
       Element => Mesh % Elements(i)
       IF ( ASSOCIATED(Element % NodeIndexes) ) DEALLOCATE( Element % NodeIndexes )
       IF ( OwnBoundaryInfo ) THEN
         IF ( ASSOCIATED(Element % BoundaryInfo) ) DEALLOCATE( Element % BoundaryInfo )
       END IF
     END DO

     DEALLOCATE( Mesh % Elements )
     DEALLOCATE( Mesh % Nodes % x, Mesh % Nodes % y, Mesh % Nodes % z )
     DEALLOCATE( Mesh % Nodes )
     DEALLOCATE( Mesh )
!------------------------------------------------------------------------------
   END SUBROUTINE FreeMeshCopy
!------------------------------------------------------------------------------

END MODULE ViewFactorUtils

!> \}

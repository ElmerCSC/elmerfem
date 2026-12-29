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
! *  Authors: Juha Ruokolainen, Peter Råback
! *  Email:   Peter.Raback@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 16.11.2005
! *
! *****************************************************************************/
! *  Modified by: Cruz Garcia Molina
! *  Email:   Cruz.Garcia-molina@univ-grenoble-alpes.fr
! *  Address: IGE - OSUG B
! *           460 rue de la Piscine
! *           Domaine universitaire
! *           38400 St Martin d'Hères, France
!------------------------------------------------------------------------------
!>  Renormalizes the level-set function using straight-forward geometric search.
!>  Also includes an option to do the convection at the same time as an alternative
!>  to using a separate solver for the advection.
!> \ingroup Solvers
!------------------------------------------------------------------------------
   SUBROUTINE LevelSetDistance( Model,Solver,Timestep,TransientSimulation )
!------------------------------------------------------------------------------
     USE DefUtils
     USE SolverBasics
     USE MaterialModels
     USE Integration
     USE SegmentSearch

     IMPLICIT NONE
!------------------------------------------------------------------------------
     TYPE(Model_t), TARGET :: Model
     TYPE(Solver_t) :: Solver
     REAL(KIND=dp) :: Timestep
     LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
!    Local variables
!------------------------------------------------------------------------------
     TYPE(Nodes_t)   :: ElementNodes
     TYPE(Element_t),POINTER :: CurrentElement, Element
     TYPE(ValueList_t), POINTER :: Material
     TYPE(Variable_t), POINTER :: SurfSol, DistanceSol

     INTEGER :: i,j,k,l,n,t,istat,body_id,mat_id,bf_id,&
          CoordinateSystem, TimesVisited = 0
     INTEGER, POINTER :: NodeIndexes(:)
     LOGICAL :: GotIt, Convect, ExtractAllocated = .FALSE., DistanceAllocated=.FALSE.
     INTEGER, POINTER :: SurfPerm(:)
     REAL(KIND=dp), POINTER :: Surface(:),Distance(:)
     REAL(KIND=dp), ALLOCATABLE :: Segments(:,:)  ! x0,y0,x1,y1,direction
     TYPE(SegmentTree_t) :: Tree
     INTEGER, POINTER :: DistancePerm(:)
     INTEGER :: ZeroLevels, ReinitializeInterval, ExtractInterval
     LOGICAL :: Reinitialize, Extrct
     LOGICAL :: Parallel
     REAL(KIND=dp) :: Relax, dt, r, NarrowBand, DsMax
     REAL(KIND=dp), ALLOCATABLE :: ElemVelo(:,:), SurfaceFlux(:)
     REAL(KIND=dp) :: at,totat,st,totst
     CHARACTER(LEN=MAX_NAME_LEN) :: LevelSetVariableName

     SAVE ElementNodes, ElemVelo, TimesVisited, &
         Distance, DistancePerm, ExtractAllocated, DistanceAllocated

!------------------------------------------------------------------------------
!    Get variables needed for solution
!------------------------------------------------------------------------------

     TimesVisited = TimesVisited + 1
     ReinitializeInterval = ListGetInteger(Solver % Values,&
          'Reinitialize Interval',GotIt)
     IF(.NOT. GotIt) ReinitializeInterval = 1

     ExtractInterval = ListGetInteger(Solver % Values,&
         'Extract Interval',GotIt)
     IF(.NOT. GotIt) ExtractInterval = ReinitializeInterval

     IF( ReinitializeInterval == 0) THEN
       Reinitialize = .FALSE.
     ELSE
       Reinitialize = ( MOD(TimesVisited, ReinitializeInterval) == 0 )
     END IF

     IF( ExtractInterval == 0) THEN
       Extrct = Reinitialize
     ELSE
       Extrct = Reinitialize .OR. ( MOD(TimesVisited, ExtractInterval) == 0 )
     END IF

     IF(.NOT. Extrct) THEN
       CALL Info( 'LevelSetDistance','--------------------------------------', Level=4 )
       CALL Info( 'LevelSetDistance','Doing nothing this time', Level=4 )
       CALL Info( 'LevelSetDistance','--------------------------------------', Level=4 )
       RETURN
     END IF

     ! The variable that should be reinitialized
     LevelSetVariableName = ListGetString(Solver % Values,'LevelSet Variable',GotIt)
     IF(.NOT. GotIT) LevelSetVariableName = 'Surface'
     SurfSol => VariableGet( Solver % Mesh % Variables, TRIM(LevelSetVariableName) )
     IF(ASSOCIATED(SurfSol)) THEN
       Surface  => SurfSol % Values
       SurfPerm => SurfSol % Perm
     ELSE
       CALL Warn('LevelSetDistance','SurfSol does not exist: '//TRIM(LevelSetVariableName))
       RETURN
     END IF

     CoordinateSystem = CurrentCoordinateSystem()
     Convect = ListGetLogical(Solver % Values,'Levelset Convect',GotIt)
     NarrowBand = ListGetConstReal(Solver % Values,'Narrow Band',GotIt)
     IF(.NOT. GotIt) NarrowBand = HUGE(NarrowBand)
     dsMax = 0.0d0
     dt = Timestep
     Parallel = ( ParEnv % PEs > 1 )


!------------------------------------------------------------------------------
!    Allocate some permanent storage, this is done first time only
!------------------------------------------------------------------------------
     IF ( .NOT. ExtractAllocated ) THEN
       N = Solver % Mesh % MaxElementNodes
       ALLOCATE( ElementNodes % x( N ), ElementNodes % y( N ), ElementNodes % z( N ),   &
           ElemVelo( 2, N), STAT=istat )
       IF ( istat /= 0 ) THEN
         CALL Fatal( 'LevelSetDistance', 'Memory allocation error 1.' )
       END IF
       ExtractAllocated = .TRUE.
     END IF

!------------------------------------------------------------------------------
!    Extract the zero levelset
!------------------------------------------------------------------------------

     CALL Info( 'LevelSetDistance','--------------------------------------', Level=4 )
     CALL Info( 'LevelSetDistance','Extracting the zero levelset', Level=4 )
     CALL Info( 'LevelSetDistance','--------------------------------------', Level=4 )

     st = CPUTime()

     ! A quad may include two segments
     ALLOCATE( Segments(5,2*Solver % Mesh % NumberOfBulkElements), STAT=istat )
     IF ( istat /= 0 ) CALL Fatal( 'LevelSetDistance', 'Memory allocation error 2.' )

     CALL ExtractZeroLevel()

     st = CPUTIme()-st
     WRITE(Message,'(a,F8.2)') 'Zero level extracted in time (s):',st
     CALL Info( 'LevelSetDistance',Message, Level=4 )

     ! The closest segment may be in any partition, hence everybody needs all of them.
     IF( Parallel ) THEN
       CALL GatherSegmentData( ZeroLevels, Segments )
       dsMax = ParallelReduction( dsMax, 2 )
     END IF

     IF( ZeroLevels == 0) THEN
       CALL Warn('LevelSetDistance','The does not seem to be a zero level-set present, exiting...')
       RETURN
     END IF

     IF(.NOT. Reinitialize) THEN
       CALL Info('LevelSetDistance','Exiting without reinitialization')
       RETURN
     END IF

     CALL Info( 'LevelSetDistance','--------------------------------------', Level=4 )
     CALL Info( 'LevelSetDistance','Computing the signed distance function', Level=4 )
     CALL Info( 'LevelSetDistance','--------------------------------------', Level=4 )

!------------------------------------------------------------------------------
!    Allocate some permanent storage for computing the signed distance
!------------------------------------------------------------------------------
     IF ( .NOT. DistanceAllocated ) THEN

       ! The variable for computing the distance
       DistanceSol => Solver % Variable
       IF(ASSOCIATED(DistanceSol)) THEN
         DistancePerm => DistanceSol % Perm
         Distance => DistanceSol % Values
       ELSE
         ALLOCATE(Distance (SIZE(Surface)),STAT=istat)
         IF ( istat /= 0 ) THEN
           CALL Fatal( 'LevelSetDistance', 'Memory allocation error 1.' )
         END IF
         DistancePerm => SurfPerm
       END IF
       DistanceAllocated = .TRUE.
     END IF

!------------------------------------------------------------------------------
!    Compute the signed distance
!------------------------------------------------------------------------------
     st = CPUTIme()
     CALL BuildSegmentTree( Tree, ZeroLevels, Segments )

     IF(Convect) THEN
       DO i=1,Solver % Mesh % NumberOfNodes
         IF( DistancePerm(i) == 0 .OR. SurfPerm(i) == 0 ) CYCLE
         Distance(DistancePerm(i)) =  ComputeDistanceWithDirection( Solver % Mesh % Nodes % x(i), &
             Solver % Mesh % Nodes % y(i), Surface(SurfPerm(i)) )
       END DO
     ELSE
       DO i=1,Solver % Mesh % NumberOfNodes
         IF( DistancePerm(i) == 0 ) CYCLE
         Distance(DistancePerm(i)) =  ComputeDistance( Solver % Mesh % Nodes % x(i), &
             Solver % Mesh % Nodes % y(i) )
       END DO
       ! The two fields may have different permutations
       DO i=1,Solver % Mesh % NumberOfNodes
         IF( DistancePerm(i) == 0 .OR. SurfPerm(i) == 0 ) CYCLE
         IF( Surface(SurfPerm(i)) < 0 ) Distance(DistancePerm(i)) = -Distance(DistancePerm(i))
       END DO
     END IF

     n = Solver % Mesh % NumberOfNodes
     Solver % Variable % Norm = SQRT( SUM(Distance**2)/n )

!------------------------------------------------------------------------------
!    Apply the reinitialization to the primary levelset field
!------------------------------------------------------------------------------

     IF( ListGetLogical(Solver % Values,'Reinitialize Passive',GotIt) ) THEN
       CALL Info('LevelSetDistance','Reinitialization not applied to Levelset function')
     ELSE
       ! Update also the previous timesteps so that the differentials remain
       ! unchanged. Otherwise spurious effects are introduced.
       j = 0
       IF(ASSOCIATED(SurfSol % PrevValues)) THEN
         j = MIN(2, SIZE(SurfSol % PrevValues,2) )
         IF( ReinitializeInterval <= j ) j = 0
       END IF
       DO i=1,Solver % Mesh % NumberOfNodes
         k = SurfPerm(i)
         l = DistancePerm(i)
         IF( k == 0 .OR. l == 0 ) CYCLE
         IF( j > 0 ) SurfSol % PrevValues(k,1:j) = &
             SurfSol % PrevValues(k,1:j) + Distance(l) - Surface(k)
         Surface(k) = Distance(l)
       END DO
     END IF

     st = CPUTIme()-st
     WRITE(Message,'(a,F8.2)') 'Reinitialization done in time (s):',st
     CALL Info( 'LevelSetDistance',Message, Level=4 )

     IF(Convect) THEN
       WRITE(Message,'(a,ES12.3)') 'Maximum Levelset Change',dsmax
       CALL Info( 'LevelSetDistance',Message, Level=4 )
       CALL ListAddConstReal(Model % Simulation,'res: LevelSet Max Change',dsmax)
     END IF

!------------------------------------------------------------------------------

CONTAINS


!------------------------------------------------------------------------------
!> Extract the zero levelset as defined by the levelset function.
!------------------------------------------------------------------------------
  SUBROUTINE ExtractZeroLevel()
!------------------------------------------------------------------------------

    INTEGER :: i,j,k,l,m,n,div,onetwo,corners, &
        TriangleIndexes(3), mat_id, body_id, LocalInd(3)
    TYPE(Variable_t), POINTER :: Var
    INTEGER, POINTER :: NodeIndexes(:)
    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp) :: x0,y0,x1,y1,t,nx(3),ny(3),nz(3),srf(3),w0(3),w1(3),fval, &
        r1x, r1y, r2x, r2y, aid, Maxsrf, ds1, ds2
    LOGICAL :: FileCreated = .FALSE., FileAppend, GotIt, FileSave, Found, FileNumber
    TYPE(ValueList_t),POINTER :: Material
    CHARACTER(LEN=MAX_NAME_LEN) :: Filename, Filename2
    INTEGER :: VisitedTimes = 0, NumberOfFields=0
    TYPE(ValueList_t), POINTER :: Params
    INTEGER :: IOUnit

    SAVE VisitedTimes, FileAppend, NumberOfFields
!------------------------------------------------------------------------------

    VisitedTimes = VisitedTimes + 1
    Params => GetSolverParams()
    Filename = ListGetString(Params,'Filename',FileSave )

    IF(FileSave) THEN
      ! Each partition saves its own part of the zero levelset
      IF( Parallel ) Filename = TRIM(Filename)//'.'//I2S(ParEnv % MyPe)
      FileNumber = ListGetLogical(Params,'Filename Numbering',GotIt)
      FileAppend = ListGetLogical(Params,'File Append',GotIt)

      IF( FileNumber ) THEN
        IF( Parallel ) Filename = TRIM(Filename)//'.'
        WRITE( Filename,'(A,I0)') TRIM(Filename),VisitedTimes
        OPEN (NEWUNIT=IOUnit,FILE=Filename)
      ELSE IF(FileAppend .AND. VisitedTimes > 1) THEN
        OPEN (NEWUNIT=IOUnit, FILE=Filename, POSITION='APPEND')
      ELSE
        OPEN (NEWUNIT=IOUnit,FILE=Filename)
      END IF
    END IF

    Surface => SurfSol % Values
    SurfPerm => SurfSol % Perm

    ZeroLevels = 0
    m = NumberOfFields
    DO i=1,Solver % Mesh % NumberOfBulkElements

      Element => Solver % Mesh % Elements(i)
      n = Element % TYPE % NumberOfNodes
      NodeIndexes => Element % NodeIndexes
      IF ( Element % PartIndex /= ParEnv % MyPE ) CYCLE !! ommit halo elements
      IF ( ALL( Surface(SurfPerm(NodeIndexes)) < 0) .OR. &
          ALL( Surface(SurfPerm(NodeIndexes)) > 0) ) CYCLE

      corners = Element % TYPE % ElementCode / 100
      IF(corners < 3 .OR. corners > 4) THEN
        CALL Warn('ExtractZeroLevel','Implemented only for triangles and quads')
      END IF

      IF( Convect ) THEN
        Model % CurrentElement => Element

        body_id = Element % BodyId
        mat_id = ListGetInteger( Model % Bodies(body_id) % Values, 'Material', &
            minv=1, maxv=Model % NumberOfMaterials )
        Material => Model % Materials(mat_id) % Values

        ElemVelo(1,1:n) = ListGetReal( Material,'Levelset Velocity 1',n,NodeIndexes,GotIt)
        ElemVelo(2,1:n) = ListGetReal( Material,'Levelset Velocity 2',n,NodeIndexes,GotIt)
      END IF


      DO div = 1,corners-2

        SELECT CASE (corners)
        CASE (3)
          LocalInd(1) = 1
          LocalInd(2) = 2
          LocalInd(3) = 3

        CASE(4)
          IF(div == 1) THEN
            LocalInd(1) = 1
            LocalInd(2) = 2
            LocalInd(3) = 4
          ELSE
            LocalInd(1) = 2
            LocalInd(2) = 3
            LocalInd(3) = 4
          END IF

        END SELECT

        TriangleIndexes = NodeIndexes(LocalInd)
        srf = Surface(SurfPerm(TriangleIndexes))
        IF ( ALL(srf < 0) .OR. ALL( srf > 0) ) CYCLE

        nx = Solver % Mesh % Nodes % x(TriangleIndexes)
        ny = Solver % Mesh % Nodes % y(TriangleIndexes)
        nz = Solver % Mesh % Nodes % z(TriangleIndexes)

        CALL TriangleIsoLineWeights( nx,ny,nz,srf,w0,w1,found)
        IF( .NOT. Found) CYCLE

        x0 = SUM(w0 * nx)
        y0 = SUM(w0 * ny)
        x1 = SUM(w1 * nx)
        y1 = SUM(w1 * ny)

        r1x = x1 - x0
        r1y = y1 - y0

        ds1 = SQRT( r1x*r1x + r1y*r1y)
        IF(ds1 < AEPS) CYCLE

        ZeroLevels = ZeroLevels + 1
        Segments(5,ZeroLevels) = 0.0_dp

        IF(Convect) THEN

          ! Find the value that differs most from the zero levelset
          j = 1
          MaxSrf = srf(1)
          DO k=2,3
            IF(ABS(srf(k)) > ABS(Maxsrf)) THEN
              Maxsrf = srf(k)
              j = k
            END IF
          END DO

          r2x = nx(j) - x0
          r2y = ny(j) - y0

          aid = r1x * r2y - r2x * r1y
          ds2 = SQRT( r2x*r2x + r2y*r2y)

          Segments(5,ZeroLevels) = aid / (ds1 * ds2)
          IF( Maxsrf < 0.0) THEN
            Segments(5,ZeroLevels) = -Segments(5,ZeroLevels)
          END IF

          r1x = SUM(w0 * ElemVelo(1,LocalInd)) * dt
          r1y = SUM(w0 * ElemVelo(2,LocalInd)) * dt
          r2x = SUM(w1 * ElemVelo(1,LocalInd)) * dt
          r2y = SUM(w1 * ElemVelo(2,LocalInd)) * dt

          ds1 = SQRT( r1x*r1x + r1y*r1y)
          ds2 = SQRT( r2x*r2x + r2y*r2y)
          dsmax = MAX(dsmax, MAX(ds1, ds2) )

          Segments(1,ZeroLevels) = x0 + r1x
          Segments(2,ZeroLevels) = y0 + r1y
          Segments(3,ZeroLevels) = x1 + r2x
          Segments(4,ZeroLevels) = y1 + r2y
        ELSE
          Segments(1,ZeroLevels) = x0
          Segments(2,ZeroLevels) = y0
          Segments(3,ZeroLevels) = x1
          Segments(4,ZeroLevels) = y1
        END IF


        IF(FileSave) THEN

          DO onetwo = 1,2

            IF( FileAppend ) THEN
              WRITE(IOUnit,'(I4)',ADVANCE='NO') Solver % DoneTime
            END IF

            m = 0
            Var => Model % Variables
            DO WHILE( ASSOCIATED( Var ) )

              IF ( .NOT. Var % Output .OR. SIZE(Var % Values) == 1 .OR. (Var % DOFs /= 1) ) THEN
                Var => Var % Next
                CYCLE
              END IF
              m = m + 1

              fval = 0.0d0
              DO k=1,3
                l = TriangleIndexes(k)
                IF ( ASSOCIATED(Var % Perm) ) l = Var % Perm(l)
                IF(l > 0) THEN
                  IF(onetwo == 1) THEN
                    fval = fval + w0(k) * (Var % Values(l))
                  ELSE
                    fval = fval + w1(k) * (Var % Values(l))
                  END IF
                END IF
              END DO

              WRITE(IOUnit,'(ES20.11E3)',ADVANCE='NO') fval
              Var => Var % Next
            END DO
            WRITE(IOUnit,'(A)') ' '

          END DO
        END IF

      END DO

    END DO ! of elements




    IF(FileSave) THEN
      CLOSE(IOUnit)

      IF( m /= NumberOfFields ) THEN
        IF( NumberOfFields > 0 ) THEN
          CALL Warn('ExtractZeroLevel','Mismacth in number of fields')
          PRINT *,m,' vs. ',NumberOfFields
        END IF
        NumberOfFields = m

        OPEN(NEWUNIT=IOUnit, FILE=TRIM(Filename)//TRIM(".names") )
        WRITE(IOUnit,'(A,A)') 'Variables in file: ',TRIM(Filename)
        j = 1
        WRITE(IOUnit,'(I3,": ",A)') j,'timestep'

        Var => Model % Variables
        DO WHILE( ASSOCIATED( Var ) )
          IF ( .NOT. Var % Output .OR. SIZE(Var % Values) == 1 .OR. (Var % DOFs /= 1) ) THEN
            Var => Var % Next
            CYCLE
          END IF
          j = j + 1
          WRITE(IOUnit,'(I3,": ",A)') j,TRIM(Var % Name)
          Var => Var % Next
        END DO
        CLOSE(IOUnit)
      END IF
    END  IF

!------------------------------------------------------------------------------
   END SUBROUTINE ExtractZeroLevel
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> This subroutine extracts the zero line of one triangular element.
!------------------------------------------------------------------------------
   SUBROUTINE TriangleIsoLineWeights( NX,NY,NZ,S,w0,w1,Found )
!------------------------------------------------------------------------------
      IMPLICIT NONE
      REAL(KIND=dp) :: NX(:),NY(:),NZ(:),S(:),w0(3),w1(3)
      LOGICAL :: Found
      REAL(KIND=dp) :: t
!------------------------------------------------------------------------------

      Found = .TRUE.

      w0 = 0.0d0
      w1 = 0.0d0

      IF ( ABS(S(1)) < AEPS .AND. ABS(S(2)) < AEPS ) THEN
        w0(1) = 1.0d0
        w1(2) = 1.0d0
      ELSE IF ( ABS(S(1)) < AEPS .AND. ABS(S(3)) < AEPS ) THEN
        w0(1) = 1.0d0
        w1(3) = 1.0d0
      ELSE IF ( ABS(S(2)) < AEPS .AND. ABS(S(3)) < AEPS ) THEN
        w0(2) = 1.0d0
        w1(3) = 1.0d0
      ELSE IF ( ALL(S <= 0) .OR. ALL( S >= 0) ) THEN
        Found = .FALSE.
      ELSE
        IF ( S(1) >= 0 .AND. S(2) >= 0 .OR. &
            S(1) <= 0 .AND. S(2) <= 0 ) THEN
          t = -S(1) / ( S(3) - S(1) )
          w0(3) = t
          w0(1) = 1-t
          t = -S(2) / ( S(3) - S(2) )
          w1(3) = t
          w1(2) = 1-t
        ELSE IF ( S(1) >= 0 .AND. S(3) >= 0 .OR. &
            S(1) <= 0 .AND. S(3) <= 0 ) THEN
          t = -S(1) / ( S(2) - S(1) )
          w0(2) = t
          w0(1) = 1-t
          t = -S(3) / ( S(2) - S(3) )
          w1(2) = t
          w1(3) = 1-t

        ELSE IF ( S(2) >= 0 .AND. S(3) >= 0 .OR. &
            S(2) <= 0 .AND. S(3) <= 0 ) THEN
          t = -S(2) / ( S(1) - S(2) )
          w0(1) = t
          w0(2) = 1-t
          t = -S(3) / ( S(1) - S(3) )
          w1(1) = t
          w1(3) = 1-t
        ELSE
          PRINT *,'TriangleIsoLineWeights: this should not occur'
          PRINT *,s(1),s(2),s(3)
          CALL Fatal('TriangleIsoLineWeights','This should not occur')
        END IF
      END IF
!------------------------------------------------------------------------------
    END SUBROUTINE TriangleIsoLineWeights
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Computes the distance from the zero levelset.
!------------------------------------------------------------------------------
   FUNCTION ComputeDistance(xp,yp) RESULT(dist)
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: xp,yp,dist
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: dist2,s
     INTEGER :: i
!------------------------------------------------------------------------------
     CALL NearestSegment(Tree,xp,yp,i,dist2,s)
     dist = SQRT(dist2)
!------------------------------------------------------------------------------
   END FUNCTION ComputeDistance
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Computes the signed distance from the zero levelset using the direction of the segments.
!------------------------------------------------------------------------------
   FUNCTION ComputeDistanceWithDirection(xp,yp,prevdist) RESULT(mindist)
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: xp,yp,prevdist,mindist
!------------------------------------------------------------------------------
     REAL(KIND=dp) :: s,dist2,angle
     INTEGER :: i
!------------------------------------------------------------------------------

     IF(prevdist - dsmax > narrowband) THEN
       mindist = prevdist - dsmax
       RETURN
     ELSE IF(prevdist + dsmax < -narrowband) THEN
       mindist = prevdist + dsmax
       RETURN
     END IF

     ! Favor parents with clear angles
     CALL NearestSegment(Tree,xp,yp,i,dist2,s,AEPS)
     mindist = SQRT(dist2)

     angle = (Segments(3,i)-Segments(1,i)) * (yp-Segments(2,i)) - &
         (xp-Segments(1,i)) * (Segments(4,i)-Segments(2,i))
     IF( Segments(5,i) * angle < 0.0_dp ) mindist = -mindist
!------------------------------------------------------------------------------
    END FUNCTION ComputeDistanceWithDirection
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
 END SUBROUTINE LevelSetDistance
!------------------------------------------------------------------------------


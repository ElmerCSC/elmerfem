!------------------------------------------------------------------------------
!> Compare keyword strategies with and without a Handle.
!> Here each thread introduces a handle of its own inside the parallel region (OwnerOnly).
!> This test for real valued keywords.
!------------------------------------------------------------------------------
SUBROUTINE KeywordCompare( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
! Local variables
!------------------------------------------------------------------------------
  TYPE(Element_t),POINTER :: Element
  LOGICAL :: Found
  INTEGER :: t, NoActive
  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(ValueList_t), POINTER :: Material, BodyForce
  TYPE(ValueHandle_t) :: RealVal_h
  INTEGER :: i, TimeSweeps, key
  REAL(KIND=dp) :: OldCounter(10),NewCounter(10)
  REAL(KIND=dp) :: RealVal_AtIp, OldTimes(10), NewTimes(10), PseudoNorm, Val


  REAL(KIND=dp), ALLOCATABLE :: Basis(:), RealVal(:)
  REAL(KIND=dp) :: DetJ
  TYPE(GaussIntegrationPoints_t) :: IP
  TYPE(Nodes_t) :: Nodes
  TYPE(Nodes_t) :: TNodes
  REAL(KIND=dp), ALLOCATABLE :: TBasis(:)
  INTEGER :: elem, n
  INTEGER, POINTER :: Indexes(:)
  LOGICAL :: Stat
  CHARACTER(LEN=20) :: KeywordName
  
  SAVE Nodes


  
  CALL Info( 'KeywordCompare','')
  CALL Info( 'KeywordCompare','----------------------------------------------------------')
  CALL Info( 'KeywordCompare','Comparing keyword strategies for real values')

  Mesh => GetMesh()

  n = 20
  ALLOCATE( Basis(n), RealVal(n) )
  
  
  NoActive = GetNOFActive()
  TimeSweeps = ListGetInteger( Solver % Values,'Timer Sweeps')

  OldTimes = 0.0_dp
  NewTimes = 0.0_dp
  OldCounter = 0.0_dp
  NewCounter = 0.0_dp


  CALL Info('KeywordCompare','Starting real value keyword comparision')
  OldTimes(1) = RealTime()

  DO key = 1, 10
    PRINT *,'Testing keyword number:',key
    KeywordName = 'Float Value '//I2S(key)
    
    OldTimes(key) = RealTime()  
    DO i=1,TimeSweeps
      DO elem=1,NoActive
        Element => GetActiveElement(elem)
        Material => GetMaterial()
        
        CALL GetElementNodes( Nodes )
        n  = GetElementNOFNodes()
        indexes => Element % NodeIndexes
        
        RealVal(1:n) = ListGetReal( Material,KeywordName,n,Indexes,Found )

        IP = GaussPoints( Element )
        DO t=1,IP % n
          stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
              IP % W(t), detJ, Basis )
          RealVal_AtIp = SUM( Basis(1:n) * RealVal(1:n) )
          OldCounter(key) = OldCounter(key) +  RealVal_AtIp * IP % s(t)
        END DO
      END DO
    END DO
    OldTimes(key) = RealTime() - OldTimes(key)
    

    NewTimes(key) = RealTime()  
    
    ! Here the handle is introduced inside the parallel region: each thread has a handle of
    ! its own, and with ThreadWork=.FALSE. it has no per-thread copies (OwnerOnly).
    ! The handle is a local variable of the routine that the threads call. A local variable
    ! has its default initialization on each entry, a private copy of a variable does not.
    !$OMP PARALLEL DEFAULT(SHARED)
    CALL ThreadIntegral( KeywordName, key )
    !$OMP END PARALLEL
    NewTimes(key) = RealTime() - NewTimes(key)

    PRINT *,'Compare integrals:', OldCounter(key), NewCounter(key), &
        NewCounter(key)/OldCounter(key)
    PRINT *,'Time consumptions:',OldTimes(key),NewTimes(key)
    PRINT *,'Speed-up for Real:', OldTimes(key)/NewTimes(key)

  END DO


  PseudoNorm = 1.0_dp * SUM(NewCounter) / SUM(OldCounter)
  PRINT *,'PseudoNorm:',PseudoNorm

  Solver % Variable % Values = PseudoNorm
  Solver % Variable % Norm = PseudoNorm
   
      
  CALL Info( 'KeywordCompare','Add done')
  CALL Info( 'KeywordCompare','----------------------------------------------------------')


CONTAINS

  !----------------------------------------------------------------------------
  !> Called by every thread inside the parallel region. The handle is initialized
  !> here, and is used only by the calling thread. The elements are shared with
  !> an orphaned work sharing loop.
  !----------------------------------------------------------------------------
  SUBROUTINE ThreadIntegral( KeywordName, key )
    CHARACTER(LEN=*) :: KeywordName
    INTEGER :: key

    TYPE(ValueHandle_t) :: Val_h
    TYPE(Nodes_t) :: TNodes
    TYPE(Element_t), POINTER :: Elem
    TYPE(GaussIntegrationPoints_t) :: IPt
    REAL(KIND=dp), ALLOCATABLE :: TBasis(:)
    REAL(KIND=dp) :: ThreadSum, ValAtIp, dJ
    INTEGER :: sweep, ie, it, nn
    LOGICAL :: Fnd, st

    CALL ListInitElementKeyword( Val_h,'Material',KeywordName,ThreadWork=.FALSE. )

    ALLOCATE( TBasis(20) )
    ThreadSum = 0.0_dp

    DO sweep=1,TimeSweeps
      !$OMP DO
      DO ie=1,NoActive
        Elem => GetActiveElement(ie)

        CALL GetElementNodes( TNodes, UElement=Elem )
        nn  = GetElementNOFNodes( Elem )

        IPt = GaussPoints( Elem )
        DO it=1,IPt % n
          st = ElementInfo( Elem, TNodes, IPt % U(it), IPt % V(it), &
              IPt % W(it), dJ, TBasis )
          ValAtIp = ListGetElementReal( Val_h, TBasis, Elem, Fnd )
          ThreadSum = ThreadSum + ValAtIp * IPt % s(it)
        END DO
      END DO
      !$OMP END DO
    END DO

    !$OMP ATOMIC
    NewCounter(key) = NewCounter(key) + ThreadSum

    DEALLOCATE( TBasis )
  END SUBROUTINE ThreadIntegral

END SUBROUTINE KeywordCompare

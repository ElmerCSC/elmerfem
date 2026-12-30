!------------------------------------------------------------------------------
!> Compare keyword strategies with and without a Handle. 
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
  REAL(KIND=dp) :: OldTimes(10), NewTimes(10), PseudoNorm, Val


  REAL(KIND=dp), ALLOCATABLE :: Basis(:), RealVal(:), DetJVec(:), BasisVec(:,:)
  REAL(KIND=dp) :: DetJ, RealVal_AtIp
  REAL(KIND=dp), POINTER :: RealValVec(:)
  TYPE(GaussIntegrationPoints_t) :: IP
  TYPE(Nodes_t) :: Nodes
  TYPE(Nodes_t) :: TNodes
  INTEGER :: elem, n, ngp, MaxGP, MaxN
  INTEGER, POINTER :: Indexes(:)
  LOGICAL :: Stat
  CHARACTER(LEN=20) :: KeywordName
  
  ! TNodes is SAVE since nvfortran -O2 fails to deallocate its private copies
  SAVE Nodes, TNodes


  
  CALL Info( 'KeywordCompare','')
  CALL Info( 'KeywordCompare','----------------------------------------------------------')
  CALL Info( 'KeywordCompare','Comparing keyword strategies for real vec values')

  Mesh => GetMesh()

  ! These allocations assume that each element has similar integration rule.
  ! Don't take this as generic!
  Element => GetActiveElement(1)
  IP = GaussPoints( Element )   
  ngp = IP % n
  n = GetElementNOFNodes( Element )

  ! Allocate for the old way
  ALLOCATE( Basis(n), RealVal(n) )

  ! The new way allocates the work space for each thread
  MaxGP = ngp
  MaxN = n
  
  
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

    
    CALL ListInitElementKeyword( RealVal_h,'Material',KeywordName )
      
    ! The handle is initialized above outside the parallel region, all threads share it.
    !$OMP PARALLEL DEFAULT(SHARED) &
    !$OMP     PRIVATE(i,elem,Element,Found,n,ngp,IP,stat,BasisVec,DetJVec,RealValVec,TNodes) &
    !$OMP     REDUCTION(+:NewCounter)
    ALLOCATE( BasisVec(MaxGP,MaxN), DetJVec(MaxGP) )
    ! A private copy has undefined pointers, and GetElementNodesVec looks at them
    NULLIFY( TNodes % x, TNodes % y, TNodes % z )
    DO i=1,TimeSweeps
      !$OMP DO
      DO elem=1,NoActive
        Element => GetActiveElement(elem)

        CALL GetElementNodesVec( TNodes, UElement=Element )
        n  = GetElementNOFNodes( Element )      
        IP = GaussPoints( Element )
        
        ! Number of gaussian integration points
        ngp = IP % n
        
        ! Compute values of all basis functions at all integration points
        stat = ElementInfoVec( Element, TNodes, ngp, &
            IP % U, IP % V, IP % W, DetJVec, n, BasisVec )
        
        RealValVec => ListGetElementRealVec( RealVal_h, ngp, BasisVec, Element, Found ) 
        NewCounter(key) = NewCounter(key) + SUM( RealValVec(1:ngp) * IP % s(1:ngp) )
      END DO
      !$OMP END DO
    END DO
    DEALLOCATE( BasisVec, DetJVec )
    !$OMP END PARALLEL
    NewTimes(key) = RealTime() - NewTimes(key)

    PRINT *,'Compare integrals:', OldCounter(key), NewCounter(key), &
        NewCounter(key)/OldCounter(key)
    PRINT *,'Compare time consumptions:',OldTimes(key),NewTimes(key)
    PRINT *,'Speed-up for RealVec:',OldTimes(key)/NewTimes(key)
  END DO

 
  PseudoNorm = 1.0_dp * SUM(NewCounter) / SUM(OldCounter)
  PRINT *,'PseudoNorm:',PseudoNorm

  Solver % Variable % Values = PseudoNorm
  Solver % Variable % Norm = PseudoNorm
   
      
  CALL Info( 'KeywordCompare','Add done')
  CALL Info( 'KeywordCompare','----------------------------------------------------------')


END SUBROUTINE KeywordCompare

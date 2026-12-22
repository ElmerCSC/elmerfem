!/*****************************************************************************/
! *
! *  Elmer/Ice, a glaciological add-on to Elmer
! *  http://elmerice.elmerfem.org
! *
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
! ******************************************************************************
! ******************************************************************************
! *
! *  Authors: F. Gillet-Chaulet
! *  Web:     http://elmerice.elmerfem.org
! *
! *  Original Date: 24/06/2024
! *
! *****************************************************************************
!***********************************************************************************************
! Compute a cost function from a background as Cost=0.5 * (x-x^b). B^-1 .(x-x^b)
!  x is the optimized variable; x^b the background
!  B^1 is the background error covariance matrix:
!    here B= S . C . S
!     with:
!        - S is a diagonal matrix with the standard deviation (assumed constant for now)
!        - C is a correlation matrix
!  Available choices for C "Covariance type = String ..."
!        - diagonal; i.e. C=I and B=S^2 is diagonal with the variances
!        - "full matrix" : C is computed from standard correlation
!            functions and inverted using Lapack routines
!        - "diffusion operator" : C is approximated with the diffusion operator approach
!  Current limitations :
!    - Serial for the full-matrix approach
!
! Rq.
!  - IF x has DOFs > 1 we apply independently the same B^-1
!  - IF 2 instances of the same solver are used in the same .sif make a
!      copy of the lib as things are initialized and saved....
!
! TODO:
!   - add mandatory keywords at init, e.g. variable, ...
!
!***********************************************************************************************
      SUBROUTINE BackgroundErrorCostSolver( Model,Solver,dt,TransientSimulation )
!***********************************************************************************************
      USE GeneralUtils
      USE CovarianceUtils
      IMPLICIT NONE
!------------------------------------------------------------------------------
      TYPE(Solver_t) :: Solver

      TYPE(Model_t) :: Model
      REAL(KIND=dp) :: dt
      LOGICAL :: TransientSimulation

      TYPE(ValueList_t), POINTER :: SolverParams

      TYPE(Variable_t), POINTER :: Var,Var_b,DJDVariable,CostVar
      REAL(KIND=dp), POINTER ::  Values(:), Values_b(:),DJDValues(:)
      INTEGER, POINTER :: Perm(:),Perm_b(:),DJDPerm(:)
      CHARACTER(LEN=MAX_NAME_LEN) :: Varname,VarbName,GradVarName,CostName
      INTEGER :: DOFs

      INTEGER :: i,j,k,l,t
      INTEGER :: ierr, SolComm, SolRank
      INTEGER :: MeshDim

      REAL(kind=dp) :: Cost,Cost_S

      CHARACTER(LEN=MAX_NAME_LEN) :: Ctype
      REAL(kind=dp) :: CRange,Cm
      INTEGER :: p
      REAL(kind=dp) :: sigma2
      INTEGER :: Op

      TYPE(CovarianceState_t), POINTER :: State
      LOGICAL :: Reset
      LOGICAL :: Found
      Logical :: Parallel

      CHARACTER(LEN=MAX_NAME_LEN) :: SolverName="CostCov"
      CHARACTER(LEN=MAX_NAME_LEN) :: CostFile

      ! check Parallel/Serial
      Parallel=(ParEnv % PEs > 1)
      ! The driver calls this solver only on the partitions where it has a
      ! matrix, and that matrix's communicator holds just these: talk over it.
      SolComm = ELMER_COMM_WORLD
      IF( ASSOCIATED(Solver % Matrix) ) THEN
        IF( Solver % Matrix % Comm >= 0 ) SolComm = Solver % Matrix % Comm
      END IF



      SolverParams => GetSolverParams()
      State => GetCovarianceState(Solver)

      VarName = ListGetString(SolverParams,"Variable name",UnFoundFatal=.TRUE.)
      GradVarName = ListGetString(SolverParams,"Gradient Variable name",UnFoundFatal=.TRUE.)
      VarbName = ListGetString(SolverParams,"Background Variable name",UnFoundFatal=.TRUE.)
      CostName = ListGetString(SolverParams,"Cost Variable name",UnFoundFatal=.TRUE.)

      CostFile = ListGetString(SolverParams,'Cost Filename',UnFoundFatal=.TRUE. )

      ! get handles on the variables
      Reset =  GetLogical( SolverParams,'Reset Cost Value', Found)
      IF(.NOT.Found) Reset=.True.

      Var => VariableGet( Solver % Mesh % Variables,TRIM(VarName), UnFoundFatal=.TRUE. )
      Values => Var % Values
      Perm => Var % Perm
      DOFs = Var % DOFs

      Var_b => VariableGet(Solver % Mesh % Variables,TRIM(VarbName),UnFoundFatal=.TRUE.)
      Values_b => Var_b % Values
      Perm_b => Var_b % Perm
      IF (Var_b % DOFs .NE. DOFs) &
              CALL FATAL(SolverName,"Var and Var_b have different dofs")

      DJDVariable => VariableGet( Solver % Mesh % Variables,TRIM(GradVarName), UnFoundFatal=.TRUE. )
      DJDValues => DJDVariable % Values
      DJDPerm => DJDVariable % Perm
      IF (DJDVariable  % DOFs .NE. DOFs) &
              CALL FATAL(SolverName,"Var and grad have different dofs")
      IF (Reset) DJDValues=0.0_dp

      CostVar => VariableGet( Solver % Mesh % Variables,TRIM(CostName),UnFoundFatal=.TRUE.)
      IF (Reset) CostVar % Values=0.0_dp

      !! some initialisation
      IF (.NOT. State % Initialized) THEN
        CALL GetActiveNodesSet(Solver,State % nn,State % ActiveNodes,State % InvPerm,State % PbDim)

        !! The covariance type
        State % CovType = ListGetString(SolverParams,"Covariance type",UnFoundFatal=.TRUE.)

       State % std = ListGetConstReal(SolverParams,"standard deviation",UnFoundFatal=.TRUE.)

       IF (ParEnv%MyPE.EQ.0) THEN
         open(10,file=TRIM(CostFile))
           write(10,*) '# Covariance type: ',TRIM(State % CovType)
           write(10,*) '# standard deviation: ',State % std
       END IF

        SELECT CASE (State % CovType)

          CASE('diagonal')
            CALL INFO(SolverName,"Using diagonal covariance",level=3)

          CASE('full matrix')
            CALL INFO(SolverName,"Using full matrix covariance",level=3)

            Op=3
            ALLOCATE(State % aap(State % nn*(State % nn+1)/2))
            CALL CovarianceInit(Solver,State % nn,State % InvPerm,State % aap,Op,State % PbDim)

            Ctype = ListGetString(SolverParams,"correlation type",UnFoundFatal=.TRUE.)
            IF (ParEnv%MyPE.EQ.0) &
              write(10,*) '# Correlation type: ',TRIM(Ctype)

            Crange = ListGetConstReal(SolverParams,"correlation range", UnFoundFatal=.TRUE.)

            IF (Ctype == 'maternp') THEN
              p = ListGetInteger(SolverParams,"MaternP polynomial order",UnFoundFatal=.TRUE.)
              IF (ParEnv%MyPE.EQ.0) &
               write(10,*) '# range, exponent: ',Crange,p
            ELSE IF (Ctype == 'materni') THEN
              p = ListGetInteger(SolverParams,"MaternI order",UnFoundFatal=.TRUE.)
              IF (ParEnv%MyPE.EQ.0) &
               write(10,*) '# range, exponent: ',Crange,p
            ELSE
               IF (ParEnv%MyPE.EQ.0) &
                 write(10,*) '# range:',Crange
            END IF

          CASE('diffusion operator')
            CALL INFO(SolverName,"Using diffusion operator covariance",level=3)

            CALL CovarianceInit(Solver,State % MSolver,State % KMSolver)

            Cm = ListGetInteger(SolverParams,"Matern exponent m",UnFoundFatal=.TRUE.)
            Crange = ListGetConstReal(SolverParams,"correlation range", UnFoundFatal=.TRUE.)

            IF (ParEnv%MyPE.EQ.0) &
              write(10,*) '# range, exponent: ',Crange,Cm

           CASE DEFAULT
             CALL FATAL(SolverName,"Covariance type not known")

        END SELECT

        IF (ParEnv%MyPE.EQ.0) &
         close(10)

       allocate(State % x(State % nn),State % y(State % nn),State % One(State % nn))
       ! normalisation vector; usefull for parallel
       State % One=1._dp
       IF (Parallel) CALL ParallelSumVector(Solver%Matrix, State % One)

       State % Initialized = .TRUE.
      END IF

      Cost=0._dp
      DO i=1,DOFS

        !(x-x_b)
         State % x(Solver%Variable%Perm(State % ActiveNodes(1:State % nn))) = &
                 Values(DOFs*(Perm(State % ActiveNodes(1:State % nn))-1)+i)- &
                 Values_b(DOFs*(Perm_b(State % ActiveNodes(1:State % nn))-1)+i)

        SELECT CASE (State % CovType)

          CASE('diagonal')
            sigma2=State % std**2
            State % y(1:State % nn) = State % x(1:State % nn)/sigma2

          CASE('full matrix')
            CALL InvCovarianceVectorMultiply(Solver,State % nn,State % aap,State % x,State % y)

          CASE('diffusion operator')
            ! y = SIGMA^1 C^1 SIGMA^1 . (x-x_b)
            CALL InvCovarianceVectorMultiply(Solver,State % MSolver,State % KMSolver,State % nn,State % x,State % y)

        END SELECT

       ! gradient = SIGMA^1 C^1 SIGMA^1 . (x-x_b)
       ! gradients are gathered in the optimisation step; so also normalize by One.
        DJDValues(DOFS*(DJDPerm(State % ActiveNodes(1:State % nn))-1)+i) = &
                 DJDValues(DOFS*(DJDPerm(State % ActiveNodes(1:State % nn))-1)+i)+ &
                 State % y(Solver%Variable%Perm(State % ActiveNodes(1:State % nn)))/ &
                 State % One(Solver%Variable%Perm(State % ActiveNodes(1:State % nn)))


        ! 1/2 (x-x_b) . SIGMA^1 C^1 SIGMA^1 . (x-x_b)
        ! normalisation by one insure that shared nodes are not counted twice...
        Cost=Cost+0.5*SUM(State % x(1:State % nn)*State % y(1:State % nn)/State % One(1:State % nn))

      END DO

       IF (Parallel) THEN
           CALL MPI_ALLREDUCE(Cost,Cost_S,1,&
                  MPI_DOUBLE_PRECISION,MPI_SUM,SolComm,ierr)
          CostVar % Values(1)=CostVar % Values(1)+Cost_S
          ! The first rank of the solver's partitions writes: rank 0 of the
          ! world may not be among them.
          CALL MPI_COMM_RANK(SolComm, SolRank, ierr)
          IF (SolRank == 0) then
                 OPEN (10, FILE=CostFile,POSITION='APPEND')
                 write(10,'(2(ES20.11E3))') GetTime(),Cost_S
                 CLOSE(10)
         End if
       ELSE
          CostVar % Values(1)=CostVar % Values(1)+Cost
          open(10,file=TRIM(CostFile),position='append')
           write(10,'(2(ES20.11E3))') GetTime(),Cost
          close(10)
       END IF

     END SUBROUTINE BackgroundErrorCostSolver
